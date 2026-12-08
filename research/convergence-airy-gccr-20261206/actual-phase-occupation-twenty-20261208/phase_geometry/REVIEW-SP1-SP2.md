# Zero-count same-team review of SP1 and SP2

Reviewer: phase_geometry. Date: 2026-12-08. This is a separately tasked
same-model review, not outside independent verification or a Lean proof.

Reviewed the complete proofs in sibling files
`source_price/SP1-FUNDAMENTAL-GRAM.md` and
`source_price/SP2-ALL-FINITE-DEGREES.md` at the shared working state.

## SP2 reconstruction

No blocking mathematical error found in the stated finite-cutoff theorem.
I reconstructed the coefficient bound, including the normalization powers:

1. A polynomial restricted to S3 decomposes into transverse S2 harmonics
   of degree ell times `(1-t²)^(ell/2) p(t)`, with `deg p<=L-ell`.
   Different harmonics remain orthogonal under both Haar and the axial
   tilt. The complete polynomial space includes all degrees up to L;
   it is not restricted to one center parity or one irreducible spin.
2. With x=1-t and alpha=ell+1/2, the unnormalized radial quadratic form
   has weight `[x(2-x)]^alpha`. On 0<=x<=r<=1 this dominates x^alpha.
   Rescaling x=rs gives `r^(alpha+1) b* D_r C D_r b`. The positive
   matrix satisfies `lambda_min(C)>=1/trace(C^-1)` because the trace
   of its inverse includes the largest reciprocal eigenvalue. Since
   `||D_r b||²>=r^(2n)||b||²`, the displayed lower bound is valid.
3. On [0,2], `[x(2-x)]^alpha<=1`; coefficient Cauchy--Schwarz then
   yields exactly `U_n=sum_j 2^(2j+1)/(2j+1)`. No sign or cancellation
   assumption on the complex coefficients is needed.
4. The ratio of tilted to Haar component norms is the radial numerator
   divided by `z(h)` times the radial denominator. The common radial
   Haar factor 2/pi cancels; it must not be inserted again. With r=1/h,
   the resulting exponent is `alpha+1+2n-3/2=ell+2n=2L-ell`, at most
   2L. Thus the conservative common bound h^(-2L) is correct.
5. The h<=1 density estimate and the replacement of h by 1+h both go
   in the stated direction. The example `(1-u0)^L` has nonzero Haar
   norm and tilted moment of order h^(-2L), proving sharpness of the
   exponent for the *whole* finite degree space. It would not justify
   a claim of uniform constants in L; SP2 explicitly makes no such claim.

The exact Cauchy-matrix constant can be very small. This affects usefulness,
not validity. The theorem only prices a fixed finite source space; it supplies
no actual signed-cycle occupation by itself.

## SP1 reconstruction

The 2 by 2 block determinant is 4 Var(u0)=4A', its trace is <=5, and the
three transverse modes are 4A/h. The interval masses p1,p2 follow from
`2-x>=1/2` on [0,3/(2h)] and the stated upper bound on z(h). The
independent-copy variance formula gives `p1 p2/(4h²)`, with no missing
factor two: the two ordered cross-events cancel the formula's factor 1/2.
Consequently the block lower bound is `p1 p2/(5h²)`. The transverse
bound uses `x(2-x)>=1/(2h)` on the second interval. The large-h smallest
eigenvalue `6/(5h²)+O(h^-3)` follows from determinant/limiting trace and
is smaller than the transverse eigenvalues. No blocking error found.

Checks in this review count zero ETD cycles. The review does not assess the
separate SP3 source-price iteration or SP5 tree/chord support reduction.

## Additional zero-count SP4 cold review

Read the complete sibling `source_price/SP4-INTERNAL-SOURCE-MESSAGE.md`.
No blocking error found in its stated actual private-link setting.

- When every original plaquette contains at most one integrated link,
  the source-free conditional density factors exactly. Expanding the
  common source in the fixed tensor Haar basis and integrating its full
  squared modulus produces `c* (tensor G_e) c`; every cross term remains.
  No factorization assumption on F is needed. The C_m and F0 scalars
  are properly kept in the actual source kernel.
- On positive raw kernels and a nonzero common coefficient fiber, each
  source multiplier lies between `a_P ||c||²` and `D_P ||c||²`. Their
  ratio lies in `[a_P/D_P,D_P/a_P]`, so the log-odds increment is bounded
  by `log(D_P/a_P)`, with no missing factor two. Zero fibers are correctly
  excluded from log ratios, and the unsourced odds themselves are not
  bounded or canceled by this estimate.
- At a flat untwisted exterior all six staple vectors are I, hence h=L
  and D=0, while the original gauge-invariant plaquette source
  `F=1+Re U_p` restricts to `1+u0`. Its square expectation is exactly
  `M=1+2A+E u0²=2+2A-3A/h`. Since the source has no explicit lambda
  dependence and dh/dlambda=4, `R^F=-4 M'/M`. The derivative is the
  covariance of u0 with `(1+u0)²`, strictly positive for every finite h
  under the full-support continuous law. At h=0 the Haar moments give
  M=5/4 and M'=1/2, hence R^F=-8/5. This is a valid counterexample to
  extending source-free response positivity or `|R^F|<=C D` to arbitrary
  internal squared sources. It does not refute the source-free theorem.

The preceding mathematical reconstruction required no new test run and
adds zero ETD cycles. SP3 and SP5 remain outside this review's scope.
