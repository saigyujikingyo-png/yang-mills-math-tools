# Actual continuous SU(2) cycle validation of PK1 and PK3

**EXACT-FINITE-CERTIFICATE WITH COMPLETE CONTINUOUS TAILS. Zero new ETD events.** This is the existing four-link Gauss cycle without a spatial magnetic plaquette. It has one true global electric Z2, with both even and odd sectors retained. It is not the full four-dimensional torus and does not test all eight torus sectors numerically.

## Exact object and source list

The actual physical class-function basis is chi_n, n>=0, orthonormal for probability SU(2) Haar. The normalized transfer eigenvalues are c_n^4 with c_n=I_{n+1}(beta)/I_1(beta). For the same N=2 physical step count used in ETD36 TC4, let L=A², a_n=c_n^8. Its full physical trace is Z=sum_n a_n: no extra (n+1)² multiplicity belongs in this Gauss space.

Choose the same nodes theta=pi/3,2pi/3, which form a center orbit. The exact chi_n(pi/3) pattern is 1,1,0,-1,-1,0,... . Thus each true parity sector has one independent native direction. With s=0,1,

\[
 T_s=\sum_{n\equiv s(2)}\chi_n(\pi/3)^2a_n,
 \quad B_s=\sum_{n\equiv s(2)}\chi_n(\pi/3)^2a_n^2,
 \quad J_s=\sum_{n\equiv s(2)}\chi_n(\pi/3)^2a_n^3.
\]

The native eigenvalues are mu_s=B_s/T_s. The complete positive residual has

\[
 \operatorname{Tr}E=Z-\mu_0-\mu_1,
 \quad\ell=J_0/B_0,
 \quad U_1=J_1/B_1-\mu_1\ge0.
\]

Let tau be a rigorous upper endpoint for Tr E. For x>tau the charged sharp pencil is the scalar

\[
 J_1+(x-\tau)B_1-B_1^2/T_1-x(x-\tau)T_1.
\]

Its upper root is

\[
 x_*={\mu_1+\tau+\sqrt{(\mu_1-\tau)^2+4\mu_1 U_1}\over2}.
\]

Outward intervals enclose this root. The code chooses x above its rigorous upper endpoint by 10^-30, then independently checks that the original charged pencil's entire interval is negative and ell's entire interval lies above x. The neutral retained matrix is one dimensional, so it has at most one positive eigenvalue automatically. MR1 therefore counts the entire infinite physical spectrum, including neutral modes with chi_n(pi/3)=0, through the complete residual bound.

## Complete tails and unchanged comparison

The checker imports the existing exact Fraction interval class and frozen Bessel coefficient enclosures from ETD36. Their SHA256 hashes are recorded in NATIVE-SU2-CYCLE.json. It separately adds the full all-spin tails for powers8,16,24, using

\[
 c_n\le { (\beta/2)^n\over(n+1)!}
\]

and the decreasing consecutive-ratio geometric bound. Each parity is given the whole tail upper bound, conservatively; no even split is assumed. Positive Bessel-series truncation and 90-digit outward rounding are inherited and not counted again. All certificate decisions use exact rational comparisons; floating values occur only in display fields.

| beta | TC4 two-node bound, display | Native + sharp Schur, display | Complete true ratio, display |
|---:|---:|---:|---:|
| 1 | 0.0000110788216 | 0.0000110788133 | 0.0000110788133 |
| 4 | 0.03545647 | 0.03516064 | 0.03516064 |
| 8 | 0.23189545 | 0.20295359 | 0.20292198 |
| 16 | 0.88112730 | 0.46938808 | 0.46129447 |
| 32 | 3.84261519, failed | **0.86809064, passed** | 0.68324594 |

These are rounded displays, not outward bounds by themselves; the exact interval endpoints are in the JSON. In particular the beta=32 result rigorously implies q<0.8681. The step count, nodes, beta and actual physical normalization match TC4; no extra propagation time is hidden in this comparison. The new third moment is an explicit integration input to the sharper certificate.

At beta=32 the old sufficient certificate's failure never established gaplessness. The new positive residual and sharp completion can certify this same control. Neither a finite beta grid nor this one-cycle geometry supplies the interacting four-dimensional heat budget or a refinement-uniform spectral margin.

Reproduce from the repository root:

```sh
python research/convergence-airy-gccr-20261206/etd39-positive-kernel-residual-20261209/positive_kernel/check_native_su2_cycle.py
```

The independent eigenvalue comparison checks all represented coefficients and the remaining analytic tail; it does not assume an unproved all-order Bessel monotonicity. The inherited input is read only, and the checker writes exclusively into this new packet.
