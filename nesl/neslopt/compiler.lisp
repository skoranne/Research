;;; compiler.lisp -- overlays on the CMU NESL 3.1 compiler (Lisp) that make it emit less VCODE.
;;; Loaded by tests/nesl/run.lisp after the stock image and neslopt/opt.lnesl; VX_NESL_COPT=0
;;; disables it.  Each overlay must produce programs whose output is bit-identical to the stock
;;; compiler's (doc/OPTIMIZATION_REPORT.md, section "NESL compiler").
(in-package :nesl-lisp)

;;; VX_NESL_COPT=N enables overlays C1..CN (default all; 0 = none, run.lisp then skips this file).
(defparameter *vx-copt*
  (let ((e (sb-ext:posix-getenv "VX_NESL_COPT")))
    (or (and e (parse-integer e :junk-allowed t)) 99)))

;;; C1. [s:e] with unit stride.
;;; The parser turns [s:e] into (iseq s 1 e).  The stock iseq computes the length as
;;; (e - s - 1 + d) / d and checks (or (< d 1) (> s e)).  Inside an apply-to-each that is DIST 1,
;;; -, -, +, an integer division, and a flattened check over a distributed constant, for every
;;; element of every segment.  With d = 1 the length is e - s and the check is s > e, so
;;; iseq_unit (opt.lnesl) emits one -, MAKE_SEGDES and INDEX.  The message and the result are
;;; unchanged.  A literal stride of 1, [s:e:1], gets the same treatment.
(defun parse-integer-sequence (val1)
  (let ((val2 (parse 3))
	(val3 (if (check-token '|:|) (parse 3) 1))
	(c (force-token
	    ']
	    "Expected a ] instead of ~a to terminate an integer sequence.")))
    (declare (ignore c) (special *definitions*))
    (if (and (>= *vx-copt* 1) (eql val3 1) (get-binding-definition 'iseq_unit *definitions*))
	(list (get-pscode 'iseq_unit) `(pair ,val1 ,val2))
      (list (get-pscode 'iseq)
	    `(pair ,val1 (pair ,val3 ,val2))))))

;;; C2. Argument checks inside apply-to-each.
;;; argcheck-function (trace.lisp) wraps a checked function body in
;;;     (let (arg-check (if CHECK (let (x (print_string MSG)) (let (y (prim-exit 0)) t)) f)) BODY)
;;; In the parallel (flattened) version of the function conv-if flattens that IF like any other
;;; data-dependent IF: segment lengths, a segmented PRIM-COUNT of CHECK (B_TO_I and a segmented
;;; +_REDUCE that has to build segment ids), a subtraction, three serial tests and a DIST of F for
;;; the unused arg-check value.  The error branch never returns (prim-exit), so all that matters
;;; is whether CHECK holds anywhere in the flattened vector.  That is one unsegmented OR_REDUCE:
;;;     (if (any (vector (pair (make-segdes (prim_length c)) c))) THEN ELSE)
;;; THEN is converted exactly as before, so the message printed and the exit status are
;;; unchanged.  In the no-error case the value of the IF is the CHECK vector itself, which is
;;; all F there: the flattened F the stock ELSE built with a DIST, but with no DIST.  The value is
;;; bound to the unused arg-check variable and dropped either way.  An empty frontier gives
;;; any = F and an empty vector, where the stock compiler built an empty constant.
(defun tree-has-p (tree obj)
  (cond ((eq tree obj) t)
	((consp tree) (or (tree-has-p (car tree) obj) (tree-has-p (cdr tree) obj)))
	(t nil)))

(defun argcheck-if-p (expression)
  (and (eql (fourth expression) 'f)
       (tree-has-p (third expression) (get-pscode 'prim-exit))
       (tree-has-p (third expression) (get-pscode 'print_string))))

(unless (fboundp 'stock-conv-if)
  (setf (fdefinition 'stock-conv-if) (fdefinition 'conv-if)))

(defun conv-if (expression pflag env)
  (if (and (>= *vx-copt* 2) pflag (argcheck-if-p expression))
      (let ((cond (conv-exp (second expression) pflag env))
	    (then (conv-exp (third expression) pflag env)))
	`(let (argcheck-cond ,cond)
	   (if (,(get-pscode 'any)
		(,(get-pscode 'vector)
		 (pair (,(get-pscode 'make-segdes)
			(,(get-pscode 'prim_length) argcheck-cond))
		       argcheck-cond)))
	       ,then
	     argcheck-cond)))
    (stock-conv-if expression pflag env)))

;;; The library (vector-ops.lnesl, opt.lnesl) is compiled before this file is loaded, so the
;;; functions that carry an :argcheck are recompiled here to pick up C2.  "set arg_check" does
;;; the same thing.
(when (>= *vx-copt* 2) (checkall *definitions*))

;;; C3. Stack-code cleanup in the VCODE emitter.
;;; trans.lisp moves values with COPY/POP/CPOP one variable at a time, so a function body is
;;; full of runs such as "COPY 1 2 / COPY 1 2 / POP 1 0" or "CPOP 1 3 / CPOP 1 3 / CPOP 1 3".
;;; Each maximal run of stack ops is a permutation-with-copies-and-drops of the top of the stack.
;;; The pass:
;;;   1. drops a constant that is popped right away (VCONST; POP 1 0);
;;;   2. replays each run on a symbolic stack, rebuilds the same final stack greedily (CPOP for a
;;;      value's last use, COPY otherwise, one POP for the leftovers), merges adjacent ops of the
;;;      same kind (COPY 1 d; COPY 1 d = COPY 2 d-1), and keeps the result only if it is shorter
;;;      and replays to exactly the same stack.
;;; Runs never cross IF/ELSE/ENDIF/CALL/RET or a vector op, so the transformation is local and
;;; exact.  Work ops are left alone, so no vector op is added, removed or reordered.
(defparameter *stack-opt-depth*  ; symbolic stack size; runs deeper than 1/3 of it are skipped
  (let ((e (sb-ext:posix-getenv "VX_NESL_STACKDEPTH")))
    (or (and e (parse-integer e :junk-allowed t)) 96)))

(defun stack-op-p (p)
  (and (consp p) (member (car p) '(COPY POP CPOP))
       (integerp (second p)) (integerp (third p))))

(defun stack-sim (run &optional (depth *stack-opt-depth*))
  ;; top-first list; initial item k sits at depth k
  (let ((l (loop for k below depth collect k)))
    (dolist (p run l)
      (let* ((n (second p)) (d (third p))
	     (blk (subseq l d (+ d n)))
	     (rest (append (subseq l 0 d) (nthcdr (+ d n) l))))
	(setq l (ecase (car p)
		  (COPY (append blk l))
		  (POP rest)
		  (CPOP (append blk rest))))))))

(defun stack-merge (prog)
  ;; fuse adjacent ops of the same kind into one when some single op replays identically
  (let ((out nil))
    (dolist (p prog (nreverse out))
      (let ((q (car out)) (m nil))
	(when (and q (eql (car q) (car p)))
	  ;; every op here reaches at most depth/3 below its own top, so two ops reach at most
	  ;; 2*depth/3 + 1 items: a window that deep decides equality exactly as the full stack does
	  (let* ((w (+ 2 (* 2 (floor *stack-opt-depth* 3))))
		 (qp (stack-sim (list q p) w)))
	    (loop for d from 0 below (- (floor *stack-opt-depth* 3) (second q) (second p))
		  for c = (list (car p) (+ (second q) (second p)) d)
		  when (equal qp (stack-sim (list c) w))
		    do (setq m c) (return))))
	(if m (setf (car out) m) (push p out))))))

(defun stack-synth (final)
  ;; FINAL: top-first symbolic stack produced by a run.  Returns a stack-op program.
  (let* ((init (loop for k below *stack-opt-depth* collect k))
	 (rf (reverse final)) (ri (reverse init))
	 (k (loop for a in rf for b in ri while (eql a b) count t))
	 (target (subseq final 0 (- (length final) k)))
	 (old (subseq init 0 (- (length init) k)))
	 (suffix (nthcdr (length old) init))
	 (remaining (make-hash-table))
	 (built nil) (prog nil))
    (dolist (s target) (incf (gethash s remaining 0)))
    (dolist (s (reverse target))
      (decf (gethash s remaining))
      (let ((b (length built)) (po (position s old)) (pb (position s built)))
	(cond (po (if (zerop (gethash s remaining))
		      (progn (push (list 'CPOP 1 (+ b po)) prog)
			     (setq old (remove s old :count 1)))
		    (push (list 'COPY 1 (+ b po)) prog)))
	      (pb (push (list 'COPY 1 pb) prog))
	      (t (push (list 'COPY 1 (+ b (length old) (position s suffix))) prog))))
      (push s built))
    (when old (push (list 'POP (length old) (length built)) prog))
    (stack-merge (nreverse prog))))

(defun stack-opt-run (run)
  (handler-case (stack-opt-run-1 run)
    (error () run)))

(defun stack-opt-run-1 (run)
  (if (or (null run)
	  (some #'(lambda (p) (> (+ (second p) (third p)) (floor *stack-opt-depth* 3))) run)
	  (> (loop for p in run when (eql (car p) 'POP) sum (second p)) (floor *stack-opt-depth* 3)))
      run
    (let* ((final (stack-sim run))
	   (best (stack-merge run))
	   (new (stack-synth final)))
      (when (< (length new) (length best)) (setq best new))
      (if (and (< (length best) (length run)) (equal (stack-sim best) final))
	  best
	run))))

(defun stack-opt-code (code)
  (let ((changed t))
    (loop while changed do
      (setq changed nil)
      ;; 1. VCONST immediately popped
      (let ((out nil))
	(loop for (p . rest) on code do
	  (if (and (eql (car p) 'VCONST) (equal (car rest) '(POP 1 0)))
	      (progn (setq changed t) (setq code (cdr rest)) (return))
	    (push p out)))
	(when changed (setq code (append (nreverse out) code))))
      ;; 2. stack runs
      (let ((out nil) (run nil))
	(dolist (p code)
	  (if (stack-op-p p)
	      (push p run)
	    (progn (let ((r (stack-opt-run (reverse run))))
		     (unless (equal r (reverse run)) (setq changed t))
		     (setq out (append (reverse r) out)))
		   (setq run nil)
		   (push p out))))
	(let ((r (stack-opt-run (reverse run))))
	  (unless (equal r (reverse run)) (setq changed t))
	  (setq out (append (reverse r) out)))
	(setq code (nreverse out))))
    code))

(unless (fboundp 'stock-make-string-code)
  (setf (fdefinition 'stock-make-string-code) (fdefinition 'make-string-code)))

(defun make-string-code (funspec stypes code definitions)
  (stock-make-string-code funspec stypes
			  (if (>= *vx-copt* 3) (stack-opt-code code) code)
			  definitions))

;;; C4. Whole-program inlining of small functions (in write-code, on the finished VCODE text).
;;; A VCODE CALL runs the callee's body on the same stack, so replacing "CALL F" by F's body
;;; (without its final RET) is exact.  Small non-recursive functions (LENGTH, PRIM-DIST,
;;; GET_NOCHECK, the bodies of short NESL helpers) are inlined; this removes the CALL and RET and,
;;; more importantly, the argument shuffles on both sides of the call, which C3 can now merge
;;; because the CALL no longer splits the stack run.  Functions left uncalled are dropped.
;;; Recursive functions (every NESL loop) and the entry function are never inlined.
(defparameter *inline-max*  ; callee size limit in ops after its own inlining
  (let ((e (sb-ext:posix-getenv "VX_NESL_INLINE")))
    (or (and e (parse-integer e :junk-allowed t)) 40)))

(defun vc-split-lines (text)
  (loop with start = 0
	for p = (position #\Newline text :start start)
	collect (subseq text start p)
	while p do (setq start (1+ p))))

(defun vc-quotes (s)
  ;; number of unescaped double quotes
  (loop for i below (length s)
	count (and (char= (char s i) #\") (or (zerop i) (char/= (char s (1- i)) #\\)))))

(defun vc-items (lines)
  ;; join the lines of a multi-line CONST CHAR string into one item
  (let ((out nil) (cur nil))
    (dolist (l lines (nreverse out))
      (if cur
	  (progn (setq cur (concatenate 'string cur (string #\Newline) l))
		 (when (evenp (vc-quotes cur)) (push cur out) (setq cur nil)))
	(if (oddp (vc-quotes l)) (setq cur l) (push l out))))))

(defun vc-op (item) (let ((p (position #\Space item))) (subseq item 0 p)))

(defun vc-arg (item) (let ((p (position #\Space item))) (and p (string-trim " " (subseq item p)))))

(defun vc-parse (text)
  ;; -> (header-items . functions), function = (name header body); body excludes the final RET
  (let* ((items (remove "" (vc-items (vc-split-lines text)) :test #'string=))
	 (header nil) (funs nil) (cur nil))
    (dolist (it items)
      (cond ((string= (vc-op it) "FUNC")
	     (when cur (push cur funs))
	     (setq cur (list (vc-arg it) (list it) nil)))
	    ((null cur) (push it header))
	    ((and (null (third cur)) (member (vc-op it) '("I" "O") :test #'string=))
	     (setf (second cur) (append (second cur) (list it))))
	    (t (push it (third cur)))))
    (when cur (push cur funs))
    (cons (nreverse header)
	  (mapcar #'(lambda (f) (list (first f) (second f) (reverse (third f)))) (nreverse funs)))))

(defun vc-calls (body)
  (loop for it in body when (string= (vc-op it) "CALL") collect (vc-arg it)))

(defun vc-inlinable (body)
  ;; one RET, at the end
  (and body (string= (car (last body)) "RET")
       (= 1 (count "RET" body :test #'string=))))

(defvar *vc-stack-opt-memo* (make-hash-table :test #'equal))  ; body -> optimised body (all programs)

(defun vc-stack-opt (body)
  ;; C3 on a text body; library functions recur in every program NESL writes, so memoise
  (or (gethash body *vc-stack-opt-memo*)
      (setf (gethash body *vc-stack-opt-memo*) (vc-stack-opt-1 body))))

(defun vc-stack-opt-1 (body)
  (mapcar #'(lambda (p) (if (stringp (second p)) (second p) (format nil "~a ~d ~d" (first p) (second p) (third p))))
	  (stack-opt-code
	   (mapcar #'(lambda (it)
		       (let ((op (vc-op it)))
			 (cond ((and (member op '("COPY" "POP" "CPOP") :test #'string=)
				     (let ((a (vc-arg it))) (and a (= 2 (length (split-ws a))))))
				(let ((a (split-ws (vc-arg it))))
				  (list (intern op :nesl-lisp) (parse-integer (first a)) (parse-integer (second a)))))
			       ((string= op "CONST") (list 'VCONST it))
			       (t (list :raw it)))))
		   body))))

(defun split-ws (s)
  (let ((r nil) (start nil))
    (loop for i from 0 to (length s)
	  for c = (if (< i (length s)) (char s i) #\Space) do
	    (if (member c '(#\Space #\Tab))
		(when start (push (subseq s start i) r) (setq start nil))
	      (unless start (setq start i))))
    (nreverse r)))

(defun vc-inline-program (text)
  (let* ((parsed (vc-parse text))
	 (funs (cdr parsed))
	 (tab (make-hash-table :test #'equal))
	 (state (make-hash-table :test #'equal))   ; nil / :busy / :done
	 (expanded (make-hash-table :test #'equal))
	 (rec (make-hash-table :test #'equal))
	 (entry (first (first funs))))
    (dolist (f funs) (setf (gethash (first f) tab) f))
    (labels ((reaches (from to seen)
	       (let ((f (gethash from tab)))
		 (and f (some #'(lambda (c) (or (equal c to)
						(and (not (gethash c seen))
						     (progn (setf (gethash c seen) t) (reaches c to seen)))))
			      (vc-calls (third f))))))
	     (recursive-p (name)
	       (multiple-value-bind (v hit) (gethash name rec)
		 (if hit v (setf (gethash name rec) (reaches name name (make-hash-table :test #'equal))))))
	     (expand (name)
	       ;; body of NAME with small callees inlined (memoised)
	       (or (gethash name expanded)
		   (let ((f (gethash name tab)) (out nil))
		     (setf (gethash name state) :busy)
		     (dolist (it (third f))
		       (let ((callee (and (string= (vc-op it) "CALL") (vc-arg it))))
			 (if (and callee (gethash callee tab) (not (equal callee entry))
				  (not (eq (gethash callee state) :busy))
				  (not (recursive-p callee)))
			     (let ((cb (expand callee)))
			       (if (and (vc-inlinable cb) (<= (1- (length cb)) *inline-max*))
				   (setq out (append (reverse (butlast cb)) out))
				 (push it out)))
			   (push it out))))
		     (setf (gethash name state) :done)
		     (setf (gethash name expanded) (vc-stack-opt (nreverse out)))))))
      (dolist (f funs) (expand (first f)))
      ;; keep the functions still reachable from the entry, in the original order
      (let ((live (make-hash-table :test #'equal)))
	(labels ((mark (n) (unless (gethash n live)
			     (setf (gethash n live) t)
			     (mapc #'mark (vc-calls (gethash n expanded))))))
	  (mark entry))
	(with-output-to-string (s)
	  (dolist (h (car parsed)) (write-string h s) (terpri s))
	  (dolist (f funs)
	    (when (gethash (first f) live)
	      (terpri s)
	      (dolist (h (second f)) (write-string h s) (terpri s))
	      (dolist (it (gethash (first f) expanded)) (write-string it s) (terpri s)))))))))

(when (< (length *intlist*) 4096)
  (setq *max-push-pop* 4096 *intlist* (make-int-array 4096)))

(unless (fboundp 'stock-write-code)
  (setf (fdefinition 'stock-write-code) (fdefinition 'write-code)))

(defun write-code (name source-type ostream definitions)
  (if (< *vx-copt* 4)
      (stock-write-code name source-type ostream definitions)
    (let ((text (with-output-to-string (s) (stock-write-code name source-type s definitions))))
      (write-string (handler-case (vc-inline-program text) (error () text)) ostream)
      nil)))  ; write-func was compiled knowing that write-code returns NIL
