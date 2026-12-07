# Cold review: ETD16 R7 ROT-INV and R8 ROT-COH-NOGO

Date: 2026-12-07. Reviewer: `/root/physical_source_cycles`, a separate internal agent in the present research group. **Review only; zero new ETD cycles.** No external Fable review or Lean replay is claimed.

Reviewed repository HEAD `1064ef31bcd721be5f645cee3dfb1bc98b969216`, file `research/convergence-airy-gccr-20261206/ETD16-CORRIDOR-COLLECTIVE-ROTOR.md`, SHA-256 `6a65967b085876106d73969ae9b0a88500b2f81427b1494340c892034ca6aa14`. Read the fixed-object contract, R6 decomposition and R7–R8, together with the relevant BARE-MIX/PM3 interface. The author file was not modified.

## Verdict

**SCOPED PASS for R7 and R8 as stated. No blocking mathematical correction was found.** The Bessel order, all-mode multiplicity, translated-convolution normalization, conditional martingale direction and constants are correct. R8 disproves a uniform all-background full-width mixing assertion; it does not establish a bad-event probability under the physical Wilson law. R7 controls all representation modes of the specified one-dimensional conditional rotor reference, not all physical Yang–Mills modes.

This review supplies the intermediate derivations below so that the scope and constants can be independently checked without interpreting the reported floating diagnostics as a proof.

## 1. R7: all-order Bessel ratio envelope

For real `r>0` and integer `nu>=1`, the integral in DLMF 10.32.2 gives the positive exponential family

`p_(nu,r)(w) proportional to exp(r w)(1-w^2)^(nu-1/2)`, `-1<w<1`.

Using the derivative identity in DLMF 10.29.2,

`A_nu(r)=I_(nu+1)(r)/I_nu(r)=E_(nu,r) w`,

so `A_nu'(r)=Var_(nu,r)(w)>=0`. The Bessel recurrence gives

`A_nu'=1-A_nu^2-(2nu+1) A_nu/r`.

Put `c=(2nu+1)/(2r)`. Nonnegativity of the derivative implies

`A_nu^2+2c A_nu<=1`,

and positivity of the ratio then gives

`A_nu<=sqrt(1+c^2)-c=exp(-asinh(c))`.

The direction of each subsequent bound is correct:

`asinh(c)>=log(1+c)>=c/(1+c)>=3/(2r+3)`.

The first inequality follows from `sqrt(1+c^2)>=1`; the second follows by differentiating `log(1+c)-c/(1+c)`; the last uses `2nu+1>=3`. Thus

`I_d(r)/I_1(r)=prod_(nu=1)^(d-1) A_nu(r) <= exp[-3(d-1)/(2r+3)]`.

The exponent contains exactly `d-1` factors. At `r=0`, the normalized SU(2) density is Haar and every nontrivial coefficient is zero; the continuous interpretation and the separately stated exact-Haar case are valid.

## 2. R7: translated kernels and the full Peter–Weyl sum

Write `H_z=|H_z| q_z`, `q_z in SU(2)`, when `H_z!=0`. The reference bond is exactly

`exp[r_z Re(g^-1 h q_z)]`, `r_z=beta |H_z|`.

Haar invariance makes its row integral `Z4(r_z)=2I_1(r_z)/r_z`, independent of the endpoint. Dividing by the actual product of these row normalizers gives a product of translated convolution kernels. No endpoint-dependent scalar is lost. The common transverse constants from R6 remain common factors of the unnormalized two-mark partitions.

In the irreducible representation of dimension `d`, central `f_r` has Fourier multiplier `k_d(r) I_d`, with `k_d(r)=I_d(r)/I_1(r)`. Translating inserts a unitary representation matrix. The product therefore has Fourier operator norm at most

`prod_z k_d(r_z) <= exp[-(d-1) S_B]`,

`S_B=sum_z 3/(2r_z+3)`.

Peter–Weyl inversion contributes one dimension factor outside the trace and at most another inside: `|Tr(U)|<=d`. Hence

`||k_B-1||_infinity <= sum_(d>=2) d^2 exp[-(d-1)S_B]`.

For a nonempty finite gap with finite stiffnesses, `S_B>0` and this series converges absolutely. This establishes an all-mode bound without a representation cutoff. With `q=exp(-S_B)`, summing the series gives

`U(S_B)=(1+q)/(1-q)^3-1`.

The rational evaluation is

`U(log20)=1541/6859<1/4`.

The translations may shift the central argument and introduce a product holonomy. Their matrices remain unitary, so the same uniform estimate applies. This does not require those translated convolution operators to be self-adjoint.

## 3. R7: two-mark ratio and ring normalization

For the reference chain, moving one central sign to the endpoint gives `K1(g,h)=K0(g,-h)`. The exact common positive normalization is the same for both. Once `U<1`, both normalized kernel values lie in `[1-U,1+U]`. Maximizing `(x-y)/(x+y)` over this rectangle gives exactly `U`, not `U/(1-U)`:

`|(K0-K1)/(K0+K1)|<=U`.

The same argument applies to the ring trace and center-inserted trace. In the left-invariant representation these are the normalized convolution kernel evaluated at `I` and `-I`, times the same scalar. If a single bond has zero stiffness, its Haar convolution annihilates all nontrivial modes and yields exact equality.

A source depending on integrated orientations can destroy this convolution form. Such a source must be invariant under the transformations and preserve the reference structure, or its transformed factors and relative comparison must be paid separately. The fixed-object source contract and subsequent R9/R10 distinctions correctly retain this limitation.

## 4. R8: mean and Hessian bounds

For `A(r)=I_2(r)/I_1(r)`, take `y(r)=r/(r+4)`. The differential residual is

`1-y^2-3y/r-y'=5r/(r+4)^2>=0`.

Near zero, `A(r)=r/4+O(r^3)` while `y(r)=r/4-r^2/16+O(r^3)`. A first-crossing comparison in the Riccati equation therefore proves `A>=y`; `A<=1` follows from its interpretation as a mean coordinate on the unit sphere.

The needed Turan inequality is the `nu=2`, `r>0` case `I_2(r)^2>=I_1(r)I_3(r)`. Combining it with `I_1-I_3=4I_2/r` yields

`A^2>=1-4A/r`,

and therefore

`A'=1-A^2-3A/r<=A/r`.

For `F(h)=log Z4(|h|)`, the radial and tangential Hessian eigenvalues are `A'(|h|)` and `A(|h|)/|h|`. They are nonnegative and at most `1/|h|`. No scalar covariance has been confused with the full Hessian.

For unit `v` and `|t|<=r/2`, every point on the segment from `r I` to `r I+t v` has norm at least `r/2`. Taylor's formula with integral remainder consequently gives

`log E_(f_r) exp[t v.(U-A I)] <= t^2/r`.

The factor is `t^2/r`: the segment Hessian bound is `2/r`, with the Taylor factor `1/2`. The estimate holds for both signs of `t`.

## 5. R8: adapted directions and the negative-projection tail

Let `X_j=U_1...U_j`, where the `U_j` are independent increments with central density `f_r`, and write

`epsilon_j=X_j-A X_(j-1)`.

Conditional on past increments, left multiplication by `X_(j-1)` is an orthogonal map on real quaternion space. Thus the direction in the one-increment mgf can depend on that past while remaining a unit vector, and the same conditional bound survives. This is an exact representation of an **open convolution density**, not an assertion of independent increments in the original closed Wilson conditional path law.

The decomposition

`X_(n-1)-A^(n-1)I=sum_(j=1)^(n-1) A^(n-1-j) epsilon_j`

has deterministic scalar coefficients of magnitude at most one. Iterated conditional expectation therefore gives the stronger weighted variance proxy

`log E exp[t v.(X_(n-1)-A^(n-1)I)] <= (t^2/r) sum_(j=1)^(n-1) A^(2(n-1-j)) <= (n-1)t^2/r`.

For `r>=16n`, Bernoulli's inequality yields

`A^(n-1)>=(r/(r+4))^(n-1)>=1-4(n-1)/(r+4)>=3/4`.

To bound `Re X_(n-1)<0`, use the **negative** projection in Chernoff's inequality. With positive magnitude `t=r/(4n)`, the exponent is at most

`-(3/4)t+(n-1)t^2/r = -r/(8n)-r/(16n^2) <= -r/(8n)`.

This confirms the manuscript's constant and sign. The case `n=1` has an empty increment product and zero negative-event probability, so it creates no exception.

## 6. R8: cap constant, antipodal density and sector ratio

Let `theta_0=(1+r)^(-1/2)<=1`. On the geodesic cap `theta<=theta_0`, `r cos(theta)>=r-1/2`. Probability Haar measure on `S^3` has radial density `(2/pi) sin(theta)^2`. Since `sin(theta)>=theta/2` for `theta<=1`, the cap probability is at least `theta_0^3/(6pi)`. Thus

`Z4(r)>=exp(r-1/2)/(6pi(1+r)^(3/2))`,

`||f_r||_infinity <= B_r=6pi exp(1/2)(1+r)^(3/2)`.

The antipodal convolution value is

`k_n(-I)=E f_r(X_(n-1)^-1(-I))`.

On `Re X_(n-1)>=0`, its integrand is at most `1/Z4(r)<=B_r exp(-r)`. On the complementary event it is at most `B_r`. Combining with the negative tail gives the displayed numerator bound.

For the coherent central chain, every Fourier multiplier is positive, and the convergent character expansion at the identity gives

`k_n(I)=sum_(d>=1) d^2 [I_d(r)/I_1(r)]^n>=1`.

Accordingly,

`Z_tw/Z_untw = k_n(-I)/k_n(I) <= B_r[exp(-r)+exp(-r/(8n))]`.

All bond normalizers and common transverse scalar factors cancel between these two literal conditional sector partitions. No truncated alternating character sum is needed for the proof. Rounded numerical sums cannot establish exact vanishing of the positive finite-volume twisted ratio, and the manuscript explicitly does not claim that.

## 7. What the scaling obstruction does and does not show

At `w` proportional to `a^(-2)`, `n` proportional to `a^(-1)`, and the stipulated logarithmic `beta(a)`, the coherent chain has `r=beta w`. Then `(r/n)/log(r)` tends to infinity, so the last upper bound tends to zero despite its polynomial prefactor. Equivalently its conditional center imbalance tends to one.

The coherent `A=B=I`, `v=I` values are allowed frozen configurations. At each finite cutoff, continuity of the finite positive integrals gives neighborhoods with the same qualitative obstruction, and these neighborhoods have positive finite-volume support. Their radius and probability may shrink with the cutoff. This is sufficient to exclude an all-background or essential-supremum uniform full-width mixing theorem; it does **not** supply a uniform lower bound on neighborhood probability, an actual-law expected bias, or a contradiction to confinement.

The statement is also specific to the coherent product holonomy. It is not a bound for every sequence of translated stiff kernels with the same `r_z`.

## 8. Interface with physical-source and time controls

- The all-mode sum in R7 covers all SU(2) representation dimensions of this rotor reference. It does not cover every source, electric sector, or rare low-energy mode of the full physical transfer operator.
- The rotor's `z` index belongs to the conditional decomposition. A contraction estimate in this auxiliary chain does not yet establish fixed-physical-time Perron contraction on the required centered Hilbert space.
- PS1 shows why a common finite invertible Wilson-flow change of variables cannot independently pay the missing physical relative scalar or information loss. A genuine projection and its original-law/source comparison remain necessary.
- PS2 prevents treating four-dimensional time-flowed observations as time-local physical transfer observables without an additional reflection-positivity argument. PS3 shows that even legal spatial smoothing and a bounded neutral local susceptibility do not remove the all-mode physical spectral gate.
- R8 strengthens the reason to seek actual conditional shape/tensor statistics, paid good-block probabilities, or relative scalar matching. It does not close that missing input.

## 9. Primary reading and execution record

For this cold review, directly reopened:

1. NIST DLMF, [10.29.1–10.29.2](https://dlmf.nist.gov/10.29), recurrence and derivative formulas.
2. NIST DLMF, [10.32.2](https://dlmf.nist.gov/10.32.E2), the positive integral representation with `Re(nu)>-1/2`.
3. A. Baricz, *Turan type inequalities for modified Bessel functions*, Bulletin of the Australian Mathematical Society 82 (2010), 254–264, [publisher PDF](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/4B0B426A0395CFF83D07657E126CA997/S000497271000002Xa.pdf/turan-type-inequalities-for-modified-bessel-functions.pdf), Theorem 2.1 and its proof on printed pp.255–257. Only the positive-real `nu=2` Turan input is needed here. The DOI redirect failed initially; the actual publisher PDF was then retrieved and read.

These reopens are review work and add zero ETD cycles. The conditional-mgf iteration, cap estimate, full-mode sum and normalizations were reconstructed directly above rather than borrowed as a physical theorem.

Executed a small independent Python/Fraction review control: exact `U(log20)=1541/6859<1/4`, and 192 rational cases `n=1,...,64`, `r in {16n,32n,128n}` checking the mean lower bound and exact Chernoff exponent algebra. Exit code zero. These finite checks supplement the displayed general proof and do not replace it.

This reviewer did not execute the author's ZIP package as part of this targeted spectral review and makes no claim about its absence or about another agent's replay. Author-reported archive checks retain their separately recorded provenance. No interacting-lattice simulation, physical source coverage test, or new continuum construction was performed.
