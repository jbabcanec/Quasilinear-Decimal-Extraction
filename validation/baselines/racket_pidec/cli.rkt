#lang racket/base
(require "upstream/main.rkt" racket/format)
(define args (current-command-line-arguments))
(unless (= (vector-length args) 1) (error 'pidec "usage: cli.rkt POSITION"))
(define position (string->number (vector-ref args 0)))
(unless (and (exact-positive-integer? position) (<= position 10000000))
  (error 'pidec "POSITION must be between 1 and 10000000"))
(define started (current-inexact-monotonic-milliseconds))
(define digits (main position))
(define seconds (/ (- (current-inexact-monotonic-milliseconds) started) 1000.0))
(displayln (~a digits #:min-width 9 #:align 'right #:pad-string "0"))
(fprintf (current-error-port)
         "{\"kernel_seconds\":~a,\"width\":9,\"position\":~a}\n"
         seconds position)
