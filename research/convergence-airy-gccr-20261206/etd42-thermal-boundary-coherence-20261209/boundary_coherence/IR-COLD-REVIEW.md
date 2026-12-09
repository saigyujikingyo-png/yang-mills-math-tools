# Cold review — IR3 complete deflation and IR5 resolvent construction

Date: 2026-12-09. Reviewer: separate `boundary_coherence` research agent.
Read all of `../infrared_dynamics/REPORT.md`, with independent derivations
of IR3 and IR5, and read the relevant constant, product, discarded-tail
and rational-construction code in `../infrared_dynamics/checks.py`.
This is an in-session cross-check, not external peer review, an independent
model review, or Lean verification. No other agent's files were changed.

## Verdict and exact scope

No error found in the IR3 or IR5 analytic conclusions under the stated
inherited fixed-graph SK1/SK2 limit. In particular the complete physical
deflation upper bound is stronger than a Gaussian-sector Rayleigh test:
it uses the known full physical Hermite spectrum. The finite-beta lift is
valid as a statement for each fixed graph followed by sufficiently large
beta. It supplies no uniform `beta_0(L)` and cannot be inserted into the
four-dimensional physical `beta~log L` limit.

Two presentation/computation details were sent to the author and root:
an explicit face-coordinate resolvent formula avoids a hidden coordinate
square-root cost; a truncated diagnostic field named `deflation_upper`
requires its displayed discarded-mode budget to become a full upper
bound. The latter does **not** invalidate IR2's lower bound or either
analytic IR3/IR5 proof.

## 1. Physical projection and the whole infinite Hermite complement

For a finite planar graph with `L^2` faces, the Gaussian limit is a product
of `3L^2` oscillator kernels before imposing **one common** SO(3)
rotation. Its ground state and the scalar Gaussian trials are invariant.
Projecting these vectors therefore leaves their norms, overlaps and
Rayleigh values unchanged; this does not assert independent physical
color sectors.

The complete unprojected Hermite eigenvalue ratios are products of
`r_jk` to the total excitation degrees of the modes. Every linear
excitation is a common-rotation vector and is removed from the invariant
space. The slowest mode's radial degree-two Hermite combination is an
invariant scalar with eigenvalue ratio `r_11^2`. Every other physical
nonvacuum state has at least two total quanta, hence ratio at most
`r_11^2`, since every `r_jk<=r_11<1`. This accounts for the entire
infinite Hermite tail, including all multiplicities. It confirms the
inherited `q_L=r_11^2` mechanism; no finite excitation truncation is
being silently used in IR3. The planar graph has no winding electric
sectors; importing this spectrum to the target torus would be invalid.

The physical operator satisfies
`T/lambda <= q I+(1-q)|Omega><Omega|`. Compressing to `v`-perpendicular
gives
`||P T P||/lambda <= q+(1-q)(1-O)=1-g O`,
where `O=|<Omega,v>|^2` and `g=1-q`. Dividing by the separately
calculated Rayleigh `R` yields `(1-gO)/R`; replacing `O` by `R` would
be unjustified and is not done in the proofs.

## 2. IR3 constants and all spatial modes

Write `ell=L+1>=2`, `h_jk=sqrt(j^2+k^2)`. From
`sin(pi j/(2ell))>=j/ell`,
`mu_jk>=4 h_jk^2/ell^2` and `mu_jk<=pi^2 h_jk^2/ell^2`.
Since `mu<=8` and `asinh(u)>=u/sqrt(1+u^2)`,
`h_jk/ell<=omega_jk<=pi h_jk/ell`. The minimum gap obeys

`g_L >= (2sqrt(2)/ell)/(1+2sqrt(2)/ell)
      >= (4-2sqrt(2))/ell > 7/(6ell)`.

For `N=2ell`, `t=4N+2>=8ell`, and
`exp(-t omega_jk)<=exp[-4sqrt(2)(j+k)]=a^(j+k)`.
With `a<1/250`, the complete finite spatial sums can be bounded by
the **larger infinite quadrant sums**:

`sum_(j,k>=1) a^(j+k)=a^2/(1-a)^2`,

`sum_(j,k>=1) (j+k)a^(j+k)=2a^2/(1-a)^3`.

Thus the claimed bounds
`-log O<1/40000` and `-log R<1/(3000ell)` follow with their stated
constants. No large-mode remainder is omitted. The exact rational
inequality
`(7/6)(39999/40000)-1/3000>1`
implies `gO-(1-R)>1/ell`; division by `R<=1` gives
`Q<=1-1/ell`. This is a complete compression-norm statement at the
cold graph, not merely a variational lower bound for its top root.

For each fixed `L`, normalized seed and finite power `A_beta^N` converge
by SK1. The limiting Rayleigh denominator is strictly positive; the
Perron projection is simple and isolated. Consequently the normalized
trial, compression norm and `Q` converge, leaving half the displayed
strict margin at sufficiently large beta. Although `N=2ell` varies in
the subsequent family, it is fixed during each individual beta limit.
Absolute operator convergence can pay a small Perron denominator at a
fixed graph; it gives no bound on how that price grows with `L`.

## 3. IR5 relative quadrature and construction cost

The scalar integral for `sqrt(x)` becomes the translated normalized
`sech(y-(log x)/2)/pi` integral. Poisson summation gives the infinite
trapezoid error bound
`4 s/(1-s)`, `s=exp(-pi^2/h)=epsilon/32`.
The two removed geometric tails together are bounded by
`4h exp(-B0)/(pi(1-exp(-h))) <=epsilon/(8pi)`.
The inequality `h/(1-exp(-h))<=1+h` follows directly from
`exp(h)>=1+h`. For `epsilon<=1/2`, the two errors total less than
`epsilon`. These are uniform **relative** bounds down to the actual
minimum eigenvalue; there is no hidden division of an additive error
by a vanishing eigenvalue afterward.

For `D=C(C+4I)`, its exact spectrum is contained in
`[32/ell^2,96]`. Let `S_tilde=R_epsilon(D)/2`. Since its ratio to the
true precision lies in `[1-epsilon,1+epsilon]`, every Gaussian squeeze
parameter has `|z_i|<=epsilon`. Both full-state logarithmic losses are
bounded independently by `2L^2 epsilon^2=1/(32ell)` for the chosen
`epsilon=1/(8L sqrt(ell))`. All spatial modes and all three color
coordinates are included; the physical projection leaves this trial
invariant. With `O>=63/64`,
`(7/6)(63/64)-1/32=429/384>1`
gives the claimed complete deflation margin. The full Hermite spectrum,
rather than the trial's finite parameter count, controls the residual.

The interval length in logarithmic scale is `O(log L)`, while
`h^-1=O(log L)` at the chosen error; the two end tails add the same
order. Hence `O(log^2 L)` counts the distinct **global shifted solves**.
It is not a count of local gates, total arithmetic operations, determinant
work or actual full-Wilson sampling. The manuscript already disclaims
those stronger interpretations.

For a completely explicit implementation, the precision in face
coordinates `x` can be written without ever constructing `C^(-1/2)`:

`S_tilde_face=C^(-1/2) S_tilde C^(-1/2)
 = (h/pi) sum_n exp(hn) (C+4I)(D+exp(2hn)I)^(-1)`.

Here all factors are functions of `C` and commute, and
`C^(-1)D=C+4I`. Thus the same shifted solves and a local multiplier
evaluate the quadratic form in known face coordinates. This is an
expository strengthening, not an additional event. The original-edge
`Q(Q+4I)` formula already has the corresponding gradient-null property.

## 4. Compact-group lift and order of limits

On a fixed free planar graph, tree gauge leaves finitely many group loop
coordinates and one common conjugation. A principal-log cutoff with
fixed radius below pi, a common-rotation invariant Gaussian, and the
exact Haar Jacobian give a legitimate physical SU(2) trial. After the
unitary `sqrt(beta)` scaling, the cutoff radius tends to infinity and
its Gaussian tail vanishes at each fixed `L`. Fixed invertible coordinate
changes and their determinants must be included, as the text states.
The Wilson operator itself is unchanged. This verifies the type of
construction claimed; quantitative SK1 remainder bounds uniform in `L`
are still entirely unpaid.

## 5. Numerical discarded-tail label

In the reviewed version of `products(...,truncate=True)`, let
`O_part,R_part` be products over the evaluated modes and let
`tau_O,tau_R` be the displayed positive upper bounds on their omitted
logarithmic losses. Then

`O_part exp(-tau_O)<=O_true<=O_part`,

`R_part exp(-tau_R)<=R_true<=R_part`.

The stored `(1-O_part)/R_part` is already a rigorous analytic lower
bound for the full `(1-O_true)/R_true`, ignoring numerical rounding;
IR2's asymptotic diagnostic uses this direction correctly. However the
stored `(1-g O_part)/R_part` is the **unpaid truncated** upper expression,
not automatically an upper bound for the complete compression norm.
A conservative paid upper expression is

`(1-g O_part exp(-tau_O))/(R_part exp(-tau_R))`.

It should be separately labeled, and even then its floating evaluation
is only a diagnostic, not an interval certificate. This issue concerns
the five truncated large-L diagnostic rows. IR3 uses complete products
and analytic infinite-sum bounds; IR5 uses every finite spatial mode
plus its complete physical spectral bound. Their conclusions do not
depend on the mislabeled truncated expression.

## Resolution checked after the author's update

The author added the direct face-coordinate formula as IR5.3a and changed
`deflation_upper` to the paid expression, retaining the old value only as
`deflation_upper_partial_diagnostic`. This reviewer re-read the changed
code and verified that all five truncated result rows contain both the
paid lower-product fields and the corrected upper field. The regenerated
`checks.json` reports `ALL_CHECKS_PASSED`, and its stored script SHA256
matches the current `checks.py` bytes. These two review findings are
therefore resolved in the current local packet. This is a verification of
the corrected output and its provenance, not a second independent replay
of the entire IR script.
