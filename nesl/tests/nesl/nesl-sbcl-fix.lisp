;;; Portability fix for NESL 3.1 on SBCL: read float literals as doubles.  The VCODE float-constant
;;; syntax fix (no d0/f0 exponent markers) now lives in cmu-nesl/neslsrc/output.lisp
;;; (CONVERT-ANYTHING); redefining that function here broke on SBCL >= 2.2.9, whose compiler had
;;; already inferred the old return type into its caller.
(in-package :nesl-lisp)
(setq *read-default-float-format* 'double-float)
