# BC2 — thermal charge probabilities do not pay the actual Rayleigh denominator

2026-12-09. **PROVED-DRAFT.** One substantive return; diagonal, banded and
finite-coherence corollaries are not counted separately. Exact graph and
normalization are BC1's continuous SU2 square. All character tails remain.

ETD39 rules out low charge support. BC1 supplies an actual coherent thermal
trial. The next obstacle is whether retaining its charge probability
distribution alone suffices. It does not.

## Actual coherence-cost theorem

Let rho be any density operator in the complete character Hilbert space.
Write C_l1(rho)=sum_(n!=m)|rho_nm|, allowed to be infinite, and
kappa_beta=e^(-beta)I0(beta). Then

    Tr(rho G_beta)<=kappa_beta[1+C_l1(rho)].             (BC2.1)

In particular any fully charge-diagonal density, even with precisely the
true vacuum's diagonal probabilities, obeys

    Tr(rho G_beta)/lambda0,beta
       <=kappa_beta/lambda0,beta=O(beta^(-1/2)).         (BC2.2)

For a density with rho_nm=0 whenever |n-m|>w,

    Tr(rho G_beta)/lambda0,beta
       <=(2w+1)kappa_beta/lambda0,beta.                  (BC2.3)

Thus coherence width w=o(sqrt(beta)) cannot recover a fixed positive
Rayleigh fraction, regardless of how high or broadly distributed the
diagonal charges are. If rho is block diagonal in consecutive charge
blocks of width at mostw, the factor2w+1 improves tow.

### Proof

The exact Bessel difference in BC1 gives

    0<=G_nn=c_n^4 e^(-beta)[I0-I_(2n+2)]<=kappa_beta.

Positivity gives |G_nm|<=sqrt(G_nn G_mm)<=kappa_beta. Absolute summation
proves (BC2.1) when C_l1 is finite; finite-rank approximation proves the
diagonal statement, and the infinite-right-side case is vacuous. Since
|rho_nm|<=sqrt(rho_nn rho_mm), for each offsetk the sum of its absolute
entries is at most1 by Cauchy--Schwarz. Summing offsets proves (BC2.3).
For disjoint blocks, sum_(n,m in block)|rho_nm|<=w Tr(rho_block).

The fixed-order Bessel limit kappa_beta~(2pi beta)^(-1/2), together with
the inherited actual lambda0,beta->(sqrt2-1)^3>0, proves the stated rates.
For every requested fractionc>0, a necessary coherence cost is therefore

    C_l1(rho)>=c lambda0,beta/kappa_beta-1
             ~c (sqrt2-1)^3 sqrt(2pi beta)-1.            (BC2.4)

This is not a claim that an arbitrary large coherence measure suffices;
wrong relative phases can still fail, as the actual4D IR chain shows.

## Same probabilities, sharply different actual action

For BC1's positive heat coefficients v_n, compare
rho_coh=|v><v| and rho_deph=sum_n |v_n|² |chi_n><chi_n|.
They have exactly identical boundary-charge probabilities. Nevertheless,
their actual Rayleigh fractions tend respectively to1 and0. The numerical
diagnostic at beta256 gives approximately0.9999990 and0.0637960. These
floating values illustrate the analytical dichotomy; they do not prove it.

For this explicit pure trial, Riemann sums also give

    [1+C_l1(rho_coh)]/sqrt(beta)
      ->2^(3/2)/(sqrt(pi) sqrt(s)), s=sqrt2.              (BC2.5)

It therefore pays the required coherence order. This is a basis-specific
physical boundary-charge statement, not a coordinate-gauge artifact.

## U1 and target-model boundary

On the complete U1 square, the charge basis is indexed by integers,
c_n=I_n/I0, and G_nm=c_n²c_m² e^(-beta)I_(n-m). Its diagonal is again
at mostkappa_beta. Therefore the same coherence obstruction applies.
It isolates an actual vacuum-construction requirement, not a property
unique to non-Abelian confinement. The filled disk has no target torus
winding sectors and this theorem asserts no growing-lattice gap.

## Source distillation

Baumgratz--Cramer--Plenio, arXiv:1311.0275v3, first two pages, equations
(2)--(3), defines charge-basis dephasing and the l1 coherence functional.
Only these definitions are used; no resource-monotonicity theorem is
imported into an infinite-dimensional Wilson claim. DLMF10.29.1 supplies
the exact telescoping recurrence; DLMF10.40.1 is used only at fixed order0.
All actual kernel and trace bounds are proved above.
