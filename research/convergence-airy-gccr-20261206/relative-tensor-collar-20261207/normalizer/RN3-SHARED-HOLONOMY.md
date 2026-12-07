# RN3 — a shared-holonomy Wilson integral with polynomial mixed-mark amplification

Base cd345b45b030d20de2c8f64762bc9dc0a29a729c; 2026-12-07. PROVED-DRAFT (finite anisotropic model and its beta asymptotic); checks distinguish exact rational full-integral certificates from numerical diagnostics. Physical mass gap OPEN.

## Trigger and source return
RN2 cancels all tree normalizers, but its retained chords share actual variables. Can single-loop relative ratios be multiplied after that cancellation? PB3 independently derives the one-commutator conditional; its result is reused here, not counted as a second discovery. The new attack integrates two or three commutators sharing A and keeps simultaneous center marks.

Actually read DLMF 2.3(ii)–(iii), especially 2.3.7–8 and the endpoint hypotheses for 2.3.13–15, and DLMF 5.9.1/3. Distilled mechanism: isolate different endpoint and interior saddles before dividing partition functions. The denominator here has an algebraic tail, so the exponential-decay hypothesis of DLMF 2.3.10 cannot simply be invoked; the elementary split-and-dominated-convergence proof below supplies the needed replacement. This is an independently derived finite Wilson result, not a theorem of DLMF about gauge theory.

## Model, exact actual marginal, and all marks
Take independent probability-Haar A,B_1,...,B_d in SU(2), with d=2 or 3. Let k of the d plaquettes carry a minus sign and the rest a plus sign:

Z_(d,k)(beta)=int exp[beta sum_i sigma_i Re(A B_i A^-1 B_i^-1)] dA product_i dB_i,
 sigma_i=-1 for exactly k entries.

This is the one-site anisotropic Wilson commutator star: the A–B_i planes have coupling beta and the B_i–B_j planes have zero coupling. For d<=3 it uses at most four directions. It is not the isotropic one-site model, an even-period transfer geometry, or a continuum/RG trajectory. Its purpose is an exact full-Haar calibration of shared-shape relative normalization.

Write x=Re(A), s=1-x^2. Under probability Haar, x has density (2/pi)sqrt(1-x^2) on [-1,1]. Rotating A's imaginary axis to e3, let U_i=|B_i,perp|^2. Each U_i is independent uniform[0,1] conditional on A and

Re([A,B_i])=1-2s U_i.

Define f_beta(s)=(1-exp(-2beta s))/(2beta s), extended by f_beta(0)=1. Exact one-loop integration gives

F_+(x)=exp(beta) f_beta(s),
F_-(x)=F_+(x) exp(-2beta x^2).

Consequently

D_d=(2/pi) int_-1^1 sqrt(s) f_beta(s)^d dx,
N_(d,k)=(2/pi) int_-1^1 sqrt(s) f_beta(s)^d exp(-2beta k x^2) dx,
Z_(d,0)=exp(d beta) D_d,
r_(d,k)=Z_(d,k)/Z_(d,0)=N_(d,k)/D_d
       = E_(mu_d) exp(-2beta k x^2),                              (RN3.1)

where dmu_d=(2/pi)D_d^-1 sqrt(s) f_beta(s)^d dx is the ACTUAL untwisted marginal. The d conditional loop factors cannot be replaced by independent copies of x.

## RN3.2 — different saddles give an exact asymptotic law
For any fixed integer d>=2 and 1<=k<=d, define the finite positive integral

I_d=int_0^infty z^(1/2-d)(1-exp(-z))^d dz.

Then

D_d ~ I_d/(pi sqrt(2)) beta^(-3/2),
N_(d,k) ~ 2^(1/2-d)/(sqrt(pi k)) beta^(-d-1/2),
r_(d,k) ~ c_d/sqrt(k) beta^(1-d),
c_d=sqrt(pi) 2^(1-d)/I_d.                                      (RN3.2)

Proof for D: changing x to s and then z=2beta s gives

D_d=(2/pi)(2beta)^(-3/2) int_0^(2beta)
 z^(1/2-d)(1-exp(-z))^d (1-z/(2beta))^(-1/2) dz.

The unweighted z integrand behaves as z^(1/2) at zero and z^(1/2-d) at infinity, so it is integrable for d>=2. On z<=beta, the extra factor is bounded by sqrt(2) and tends to1. On beta<=z<=2beta its integral is bounded by a constant times beta^(3/2-d), which tends to0. This proves the denominator limit without interchanging divergent separated exponentials.

Proof for N: fix 0<epsilon<1. On |x|>=epsilon, f_beta<=1 makes beta^(d+1/2) times the integral exponentially small. On |x|<=epsilon, use sqrt(s) f_beta(s)^d ~ (2beta)^(-d) s^(1/2-d) uniformly. With u=sqrt(2beta k)x, Gaussian domination yields the stated constant. These arguments are for fixed d,k; no growing-volume uniformity is asserted.

For d=2 and3, integration by parts ON THE COMBINED integrand gives

I_2=2sqrt(pi)(2-sqrt(2)),
I_3=(4sqrt(pi)/3)(-3+6sqrt(2)-3sqrt(3)),
c_2=(2+sqrt(2))/8,
c_3=3/[16(-3+6sqrt(2)-3sqrt(3))].

The boundary terms vanish. In d=3 two integrations by parts reduce to the convergent combination sqrt(pi)(-3+12/sqrt(2)-9/sqrt(3)); separate singular integrals before those cancellations would be invalid.

## RN3.3 — simultaneous marks are enhanced under the same common law
Since r_(d,2)=E_mu_d[Y^2] and r_(d,1)=E_mu_d[Y] with Y=exp(-2beta x^2),

r_(d,2)>=r_(d,1)^2,
r_(d,2)/r_(d,1)^2 ~ beta^(d-1)/(sqrt(2)c_d) -> infinity.         (RN3.3)

Thus sharing an actual non-Abelian holonomy produces a polynomially unbounded error in the independent-loop prescription, even after the common exponential free energy exp(d beta) has canceled exactly. This is more than a worst frozen tensor: the x integral is normalized by its true Wilson marginal. The untwisted denominator concentrates near the central values x=+-1, whereas the twisted numerator selects x near0.

For a common continuous positive class source w(x^2), bounded above and below, the same proof gives

r_(d,k)^w ~ [w(0)/w(1)] c_d/sqrt(k) beta^(1-d).

For a beta-dependent or internal B_i source, keep the full source integral; the displayed asymptotic does not apply automatically.

## Controls, scope and next target
For U(1), every commutator is1, so r_(d,k)=exp(-2beta k) exactly and the mixed-mark ratio equals1. Non-Abelian zero-action marked configurations improve the exponential suppression to a polynomial in this finite model; they do not make r approach1. These are finite anisotropic asymptotics, not the infrared class-balance limit. A massive Gaussian does not carry these center labels, and this calibration excludes no rare physical mode.

The new target is a joint source-relative class scalar after all shared holonomies and the outer law are retained. Multiplying individually improved tensor ratios, discarding common scalar factors only after separate normalization, or importing this anisotropic beta-limit as a physical continuum theorem are all disallowed.

## Executable certification method
The checker expands a positive shifted exponent X=beta sum_i(1+sigma_i Re([A,B_i])) in [0,2d beta]. Every moment is rational at rational beta:

X=2beta[(d-k)-s V], V=sum_(+)U_i-sum_(-)U_i,
E s^n=(3/2)_n/(2)_n, E U_i^n=1/(n+1).

Exact rational Taylor integration through N and the tail bound

E exp X - sum_(n=0)^N E X^n/n! <= (2d beta)^(N+1)/(N+1)! / [1-2d beta/(N+2)]

hold for N+2>2d beta. The common exp(-d beta) cancels in all ratios. This covers the entire compact integral, not a spin cutoff. Separate high-precision quadrature tests of RN3.2 are explicitly NUMERICAL-DIAGNOSTIC.
