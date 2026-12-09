# Initial runner status-format failure

The first root replay executed all five frozen mathematical programs. Four
were accepted by the wrapper. The OP program exited zero and emitted its
intended JSON status `ALL_CHECKS_PASSED`; the generic wrapper incorrectly
required the literal `PASS` for every program and stopped at:

    AssertionError: ('OP1-OP6', 'ALL_CHECKS_PASSED')

The wrapper was repaired to expect the exact documented success literal for
each program. No mathematical checker, assertion, quadrature tolerance or
source was modified. A final complete wrapper execution supplies the
machine-readable five-program replay and the independent byte checks.
This was a runner-format error, not a repaired mathematical test, and it
adds zero ETD events. The frozen author outputs remain separately preserved.
