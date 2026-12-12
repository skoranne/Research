;; AT-NESL batch driver: sbcl --core nesl.image --noinform --non-interactive --load run.lisp
;; Environment: VX_NESL_DRIVER = NESL file to run (already prefixed with the backend config).
(in-package :nesl-lisp)
(load (merge-pathnames "nesl-sbcl-fix.lisp" *load-truename*))
(init-nesl *definitions*)
;; optimising library replacements (vcode-reimpl/neslopt), unless VX_NESL_OPT=0
(unless (equal (sb-ext:posix-getenv "VX_NESL_OPT") "0")
  (let ((*redefine-default* 'off))
    (declare (special *redefine-default*))
    (load-nesl (namestring (merge-pathnames "../../neslopt/opt.lnesl" *load-truename*)))))
;; compiler overlays (neslopt/compiler.lisp), unless VX_NESL_COPT=0
(unless (equal (sb-ext:posix-getenv "VX_NESL_COPT") "0")
  (handler-bind ((warning #'muffle-warning))
    (load (merge-pathnames "../../neslopt/compiler.lisp" *load-truename*))))
;; VCODE-X Fortran intrinsics in NESL surface syntax (neslopt/fortran.lnesl), unless VX_NESL_FORTRAN=0
(unless (equal (sb-ext:posix-getenv "VX_NESL_FORTRAN") "0")
  (load-nesl (namestring (merge-pathnames "../../neslopt/fortran.lnesl" *load-truename*)))
  (load-nesl (namestring (merge-pathnames "../../neslopt/fortran_array.nesl" *load-truename*))))
;; nesl-loop wraps every top-level form in IGNORE-ERRORS, so a Lisp error inside the compiler is
;; dropped without a message (NESL's own errors print and THROW, they are not conditions).  Print
;; it, and exit 2 at the end, so a broken compile is not mistaken for a finished one.
(defvar *vx-lisp-errors* 0)
;; The handler has to sit inside that IGNORE-ERRORS, so it wraps EVAL-TOPLEVEL.
(sb-int:encapsulate 'eval-toplevel 'vx-report-lisp-errors
  (lambda (f &rest args)
    (handler-bind ((error (lambda (c)
                            (incf *vx-lisp-errors*)
                            (format t "~%**** Lisp error inside the NESL compiler: ~a~%" c)
                            (when (sb-ext:posix-getenv "VX_NESL_BACKTRACE")
                              (sb-debug:print-backtrace :count 30))
                            (force-output))))
      (apply f args))))
(with-open-file (s (sb-ext:posix-getenv "VX_NESL_DRIVER"))
  (nesl-loop s :interactive nil :print t))
(terpri)
(sb-ext:exit :code (if (> *vx-lisp-errors* 0) 2 0))
