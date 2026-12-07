# PS2 — Time diffusion is not automatically a physical-slice observable

Status: **PROVED-DRAFT**; one explicit reflection-positivity violation also has an **EXACT-FINITE-CERTIFICATE** consisting of rational moment bounds. This is a free Maxwell control, not a statement that the underlying Wilson theory loses reflection positivity. Gate: `P2-PHYSICAL-SPECTRUM`, after PS1's slice-realization obstruction.

## Trigger and primary reading

A common four-dimensional flow is invertible on the finite field space, but an observable at a displayed time depends on original fields on both sides of a reflection plane. Can its correlator nevertheless be used as a positive physical transfer correlator without further work?

Read Lüscher–Weisz, arXiv:1101.0963v2, §3.2 Eqs. (3.6)–(3.9), for the flowed free propagator; Eller–Moore, arXiv:1802.04562v1, §2 Eqs. (2.3)–(2.5), for its coordinate-space heat representation. Their non-Abelian perturbative remainders are not imported; in the Abelian Gaussian control the linear formula is exact. The definition tested below is the two-point reflection form, a necessary condition, not a claim to reconstruct a QFT from two-point positivity alone. The original Osterwalder–Schrader 1973 E2 condition was found in its indexed p.88 passage; direct Project Euclid full-text retrieval was blocked. No unavailable proof or full reconstruction theorem is claimed read.

Sources:

- https://arxiv.org/pdf/1101.0963v2 , §3.2.
- https://arxiv.org/pdf/1802.04562v1 , §2.
- https://projecteuclid.org/journals/communications-in-mathematical-physics/volume-31/issue-2/Axioms-for-Euclidean-Greens-functions/cmp/1103858969.pdf , E2, p.88 (indexed statement only).

## PS2.1 — a general negative Hankel determinant

Take a real transverse magnetic Fourier mode of free four-dimensional Maxwell theory, at nonzero spatial momentum `|k|=omega`. Its unflowed time covariance is a positive multiple of `exp(-omega |s|)`. The magnetic field is gauge invariant; a cosine Fourier mode is real. Apply four-dimensional heat flow of depth `tau>0` to the original field. Up to a positive constant, its time covariance is

`C_tau(s)=int_R [dp/(2pi)] exp(i p s) exp[-2tau(p^2+omega^2)]/(p^2+omega^2)`.

The omitted multiplier is `e^2 omega^2>0` and cannot change positivity. This is an even analytic function near zero, with `C_tau(0)>0`, `C_tau'(0)=0` and

`C_tau''(0)=-int_R [dp/(2pi)] p^2 exp[-2tau(p^2+omega^2)]/(p^2+omega^2)<0`.

For the positive-time test points `h,2h`, the reflection matrix is

`H(h)=[[C_tau(2h),C_tau(3h)],[C_tau(3h),C_tau(4h)]]`.

Taylor expansion gives

`det H(h)=C_tau(0) C_tau''(0) h^2+O(h^4)<0`

for all sufficiently small `h>0`. Its negative eigenvalue gives a two-point reflection test with negative norm. Smooth compactly supported bumps near the two test times give the same sign by continuity, so this is not an artifact of delta-function time tests. At fixed spatial momentum on a finite spatial torus, the field test is legitimate; one may equally use narrow smooth Fourier wave packets.

The same violation occurs for the centered, charge-conjugation-even observable `Q_tau(s)=B_tau(s)^2-E B_tau(s)^2`. Wick's formula gives covariance `2 C_tau(s)^2`. Its two-point reflection determinant is

`4 [C_tau(2h) C_tau(4h)-C_tau(3h)^2] [C_tau(2h) C_tau(4h)+C_tau(3h)^2]`,

which is negative for small `h`, since all three `C_tau` values there are positive. Thus passing to an even quadratic gauge-invariant observable does not cure the time-support problem.

## PS2.2 — explicit rational certificate, no numerical tail

Choose `omega=1`, `2tau=1` and normalize by `C_tau(0)`. Then `c(s)=E_rho cos(sp)`, where `rho(dp)` is proportional to `exp(-p^2)/(1+p^2) dp`. Let `mu_j=E_rho p^j`.

Elementary Gaussian integrals and Cauchy–Schwarz give

`1/5 <= mu_2 <= 1`, `mu_4 <= 1`.

Details: `m0=int exp(-p^2)/(1+p^2) dp` lies in `[sqrt(pi)/2,sqrt(pi)]`, since `1/(1+x)>=1-x`. Also

`m2=int p^2 exp(-p^2)/(1+p^2) dp >= (int p^2 exp(-p^2) dp)^2 / int p^2(1+p^2)exp(-p^2)dp = sqrt(pi)/5`,

and `m4<=int p^2 exp(-p^2)dp=sqrt(pi)/2`. These imply the stated bounds after division by `m0`; the upper bound on `mu2` follows in the same way.

For every real `x`, `1-x^2/2 <= cos x <= 1-x^2/2+x^4/24`. Consequently, at `h=1/10`, all lower approximants are positive and

`c(2h)c(4h)-c(3h)^2 <= -h^2/5+(34/3)h^4+(64/9)h^8 < 0`.

To see the bound, multiply the two fourth-order upper approximants and subtract the square of the second-order lower approximant. The `h^2` term is `-mu2 h^2`; the additional `-17 mu2^2 h^4/4` and `h^6` terms are nonpositive and can be discarded. All operations in the final acceptance are rational. The checker records the exact negative fraction. Separate high-precision erfc evaluations are diagnostics only.

## What has and has not failed

The original Maxwell measure remains reflection positive. Its **time-diffused observable at nominal time `s` is not supported in the original positive-time half-space**, so the reflection axiom never promised the displayed correlator would remain positive. Reflection equivariance alone is insufficient; preservation of the positive-time observable algebra is the missing condition.

This failure also occurs for a massive free oscillator under positive time diffusion. Therefore it is a test of the flow-to-spectrum interface, not a purported non-Abelian confinement mechanism or an Abelian-only rejection criterion.

## PS2.3 — time-local repair lemma

Let `mu` be reflection positive on a field space and `Theta` its time reflection. If a measurable map `Phi` commutes with `Theta` **and pulls every positive-time output observable into the original positive-time algebra**, then `Phi_*mu` is reflection positive:

`E_(Phi_*mu)[overline{F(Theta V)}F(V)] = E_mu[overline{(F o Phi)(Theta U)}(F o Phi)(U)] >=0`.

A spatial-only flow run independently on each time slice has precisely this support property on a finite lattice. Its nonlocality within space is harmless for this time-reflection statement. This requires no newly fitted effective action and no new Gibbs comparison. It does not provide a mass gap. PS3 now asks whether the repaired, time-local energy observable itself controls the low-energy neutral spectrum.
