# Scoped same-team cold review — PM3 hidden source memory

2026-12-08. Reviewer: band_source research agent. Read phase_message/REPORT.md
contract, the entire PM3 section, and its physical-scope conclusion; read
checks.py's definitions and PM3 continuous/exact-memory blocks. This is a
zero-count same-team analytical/code review, not a second model or a formal
proof. Root handles PM1/PM2; no claim of reviewing PM4/PM5 here. The complete
program was not independently rerun in this review; root replay remains a
separate evidence item.

**Verdict:** no blocking defect found in the stated PM3 scopes.

## Positive continuous law and its true marginals

For q_R(x,y)=exp(beta x dot R y)/F0(beta), orthogonality of left quaternion
multiplication R and Haar rotation invariance give integral1 in either
variable. Thus q_R is a genuine strictly positive continuous joint density
with exactly Haar marginals. There is no frozen-point mass, signed reference
probability or separately normalized exterior in this control. Simultaneous
center inversion preserves the kernel.

For R=left multiplication by i, (R^-1 x)_0=x1. Zonal covariance therefore
sends every odd function of y0 to an odd function of x1. Haar conditional on
x0 has a symmetric x1 coordinate, so conditional expectation onto x0 kills
the entire observed odd one-step source space. This proves P T_R P=0 beyond
just the checked low-degree examples.

For f=2x0, Haar norm is1 because E x0^2=1/4. Its actual uncompressed output
is2a2 x1, whose squared norm is a2^2. The adjoint-return composition obeys
P T_R* T_R P f=a2^2 f. In particular the real positive two-link conditional
composition keeps the intermediate Haar state once; replacing it by a new
projected state after the first step is a different law/composition.

Orientation clarification for readers: this positive return is T_R* T_R.
Two equally oriented steps T_R^2 instead send2x0 to -a2^2(2x0), because
R^2=-I. Their magnitude gives the same hidden-return obstruction, but their
sign differs. The report's displayed formula is correctly the adjoint return;
no equality of these two compositions is used.

## Operator identities and leakage

PM3.1 follows exactly from I=P+Q0 and equals (Q0TP)*(Q0TP), hence is positive.
The block recurrence follows by solving the hidden component's recurrence
with initial hidden component0; the summation exponents and M0=P are correct.
For n>=1, T^nP-A^n telescopes into terms T^(n-1-j)(Q0TP)A^j, yielding the
stated eta sum q^j. The n>=1 domain is implicit in the displayed positive-step
bound and should be retained when quoting it (A^0 on the full space is I,
whereas M0=P). The theorem uses one Hilbert space with an orthogonal P;
applications with different endpoint spaces must use corresponding domain
and range projections rather than silently identifying them.

The report correctly distinguishes complete physical Gauss projection,
which commutes with an intertwining physical transfer, from projection onto
a finite collection of loops or traces, which generally does not.

## Checks.py audit

The200-node Jacobi rule has alpha=beta=1/2, the correct S3 marginal weight
sqrt(1-t^2). Its exponential is scaled by exp(-beta), and normalization is
performed before moments. The first-moment diagnostic is compared against
I2/I1 over the actual beta values0.1 through128.

Conditional on x0=c, x1=sqrt(1-c^2) a with a uniform on[-1,1], correctly
represented by the80-node Legendre rule. The expansion of an odd monomial
uses binomial(degree,2j)/(2j+1), the even coordinate moments on the transverse
S2, with the correct factors t^(degree-2j)(1-t^2)^j. The continuous tests are
ordinary quadrature diagnostics, not certified enclosures.

The exact Fraction block checks18 rational four-by-four matrices, the
memory recurrence through step8 and the hidden squared term. These matrices
are algebra controls and are explicitly not claimed to be Wilson kernels.

## Physical and source scope

The continuous SU2 example is identified as a Wilson-type single-face control,
not a complete four-dimensional Wilson ensemble, a typical-exterior event,
a gauge-invariant initial physical source, or a general occupation theorem.
It supplies a counterexample to unpriced repeated message erasure. It does
not supply a physical mass-gap obstruction or prove any actual Wilson phase
occupation. Source time direction and admissibility are explicitly delegated
to the accompanying band_source argument. These limitations are essential
and are already present in the report.
