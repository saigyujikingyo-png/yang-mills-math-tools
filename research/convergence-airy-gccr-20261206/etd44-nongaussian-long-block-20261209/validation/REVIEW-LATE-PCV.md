# Late PCV intake: cold review and the two-cube R3 extension

Date: 2026-12-09. Reviewer: `window_audit`, same model team. Integration/public round: ETD44. The incoming parallel proof and already frozen subpackets retain their historical ETD43 identifiers.

Incoming source: `incoming/ETD43-PCV.md`, downloaded by the parent from parallel commit `66aee05806622036bd6eec2b56ee8e5b82d9145d`. Read R1–R5 and the complete contract/provenance text. This is the mathematical manuscript only: the parallel author's checker, logs and archive were not publicly supplied with this intake and were **not replayed**.

**Verdict: PASS within the stated physical-source and finite-geometry scope.** R3 can use the audited WA1 closed-cube theorem to replace its dyadic-period restriction by arbitrary even spatial periods at least four. The altered bound is proved below, including its weaker exponential decay rate and exact source law. This is a zero-count integration/cold review, not a new ETD event, external audit or proof of physical contraction.

## 1. R1: temporal cooling and endpoint source weighting

The proof correctly distinguishes two orders. Cooling original kinetic factors is a quadratic-form comparison because the two convolutions are simultaneously diagonal and their positive Bessel eigenvalues are monotone in beta. The restricted event kernel need not be positive semidefinite; its comparison is instead pointwise domination, followed by testing absolute values of functions. These facts give its operator-norm bound without an incorrect Loewner-order inference.

The normalization factor is correct. Writing `p_beta=e^(-beta d)/z(beta)`, its ratio to the cooled factor is

\[
 \frac{p_\beta}{p_{\beta/2}}
 =\frac{z(\beta/2)}{z(\beta)}e^{-\beta d/2}.
\]

The selected-edge event therefore produces exactly `2^(3|S|/2)e^(-u/2)`. The actual magnetic multiplier is unchanged. The symmetric endpoint identity is exact for complex sources, by interchanging the endpoints under the symmetric event and pair measure. Its remaining restricted squared difference is bounded by the single global `D_1(F)`, without a selected-edge or source-dimension factor.

The raw temporal-gauge pair is an allowed auxiliary realization of the actual physical pair for invariant sources. The temporal deficit is interpreted with its actual parallel transport when gauges are restored. It is not the difference of independently sampled link coordinates. This scope is explicitly respected in the incoming proof.

## 2. R2: one-sided overlap pays the covariance of conditional means

The likelihood-ratio oscillation is correct: normalization changes its logarithm only by a constant, and the range of each linear quaternion term on `S^3` is twice its coefficient norm. Thus the oscillation is at most `2 beta d_S` while the original positive base `M Omega` and all spatial interactions are retained.

The sharp TV bound from the oscillation gives overlap at least `2/(1+exp(beta d_S))`. For a common submeasure `kappa rho`, the displayed variance decomposition yields

\[
 |m_x-m_{x'}|^2
 \le(e^{\beta d_S(x,x')}-1)
 (\operatorname{Var}_{\nu_x}F+\operatorname{Var}_{\nu_{x'}}F).
\]

The factor one-half in the pairwise formula for the variance of means cancels the two symmetric terms. Adding the average within-component variance leaves exactly

\[
 C_S(x,R)=\int e^{\beta d_S(x,x')}w_R(dx'),
\]

rather than an exponential of an averaged distance. The resulting `e^(2 beta b)` worst-case price and the form inequality for `I-P^2` are correct. The arguments use squared Hilbert norms and also apply to complex F.

The coordinate-complement sigma field is stable under gauge and center transformations, and the true stationary measure is invariant. Its conditional expectation therefore preserves the physical subspace. Nested conditional variance gives the required comparison with `L_1(F)`. Finally `1-e^(-2aH)<=2aH` justifies the finite-mean-energy lower form bound. No uniform physical spectral gap is assumed.

The exclusion is local: one-link conditional variance bounded below forces large physical energy on the stipulated path because `2c<1`. It does not exclude normalized collective modes whose variance is spread over a growing number of links.

## 3. R3: the coherent-cap comparison is valid

Noncofacial S is the necessary hypothesis for the conditional middle-slice law to factor: after conditioning on both endpoints and the other middle links, each original spatial plaquette contains at most one private variable. The factor `M(Y)^2` supplies four spatial staples at coefficient beta; the two endpoint kernels supply the additional two temporal vectors. The latent endpoint law itself has not been factorized.

For `B=b n`, the exact algebra

\[
 2b\bigl(|B+T|-b-T\cdot n\bigr)
 =|T|^2-(|B+T|-b)^2
\]

gives the claimed field misalignment price. The geodesic cap of radius `1/beta` costs at most six in the exponent because `|H|<=6 beta`. The Bessel normalization upper bound, Haar cap lower bound and `|H|>=(s-2)beta` give precisely the displayed `k_s(beta)`, including its `beta^(-3/2)` power. The cap is common to all endpoint values at fixed R.

The common-minorization variance lemma has coefficient `k^(-1)`, not `k^(-2)`: total variance plus `Var(mean)<= (1-k)k^(-1) average Var` proves it. With product minorization the price is `k_s^(-b)`. The final average is bounded by the actual one-step `L_1(F)` through nested conditioning. This portion is valid without RP and with the stated static signs.

### 3.1 Two diagonal original cubes cover the full four-face star

Now restrict to the untwisted original unpinned model, as required by WA1. Let an original positive spatial edge be `e=(x,mu)`, and let nu and rho be the other two axes. Denote an unoriented original face based at y by `p_{mu,nu}(y)`. Its four incident faces are

\[
 \mathcal P_e=\{p_{\mu\nu}(x),p_{\mu\nu}(x-\hat\nu),
 p_{\mu\rho}(x),p_{\mu\rho}(x-\hat\rho)\}.
\]

Choose the closed unit cubes

\[
 C_1=x+[0,1]^3,\qquad
 C_2=x-\hat\nu-\hat\rho+[0,1]^3.
\]

The first contains exactly the two positive-side incident faces. The second contains the negative-nu face on its upper-rho side and the negative-rho face on its upper-nu side. The two cubes share exactly the edge e and share no face. All four incident faces are distinct when the periods are at least four. Every other face deficit is nonnegative. Thus the pointwise original-link inequality is

\[
 \boxed{D_{C_1}^\square+D_{C_2}^\square
 \ge\sum_{p\in\mathcal P_e}(1-W_p).} \tag{PCV-WA.1}
\]

This is independent of reflection meshes, sign conventions for oriented edges, or any independence assumption. The Wilson trace of a reversed face equals the trace of its inverse. The statement is understood modulo each actual spatial period.

Cube pairs for different selected edges may overlap, and their additional faces may involve other selected variables. Neither fact affects the pointwise comparison or the union bound below. Conditional independence is used only in the separate noncofacial two-sided vMF argument.

### 3.2 Correct physical source law for the cube moment

Let F lie in the complete `[0,E]` physical spectral window of the actual Doob Hamiltonian, with norm measured in `pi=Omega^2 dU`. Set

\[
 \psi=\Omega F,\qquad\theta=e^{-aE}.
\]

Multiplication by Omega is a unitary from `L^2(pi)` to `L^2(dU)` and conjugates P to `A_0/lambda`. Since F and Omega are physical, psi lies in the complete original physical `E_theta` window of A, and `||psi||=||F||_pi`. Hence WA1 applies to **this actual source**, including all coherent superpositions and all electric sectors in the global window.

The event `bad_e={|B_e(R)|<s beta}` is R measurable. For every completion of that R,

\[
 \sum_{p\in\mathcal P_e}(1-W_p)
 =4-Y_e\cdot B_e/\beta>4-s.
\]

By (PCV-WA.1) and the actual two-cube moment,

\[
 \begin{aligned}
 E_\pi[1_{bad_e}|F|^2]
 &\le e^{-\beta(4-s)/4}
 \langle\psi,e^{\beta(D_{C_1}^\square+D_{C_2}^\square)/4}\psi\rangle\\
 &\le\exp\{aE+2K_0-\beta(4-s)/4\}\,\|F\|_\pi^2.
 \end{aligned} \tag{PCV-WA.2}
\]

There are two distinct cubes, so the free-energy price is `2 K0`. No source-weighted RP, window-basis union, or rare-category denominator has been introduced. R3 requires a hard full spectral window here; R2's finite-mean-energy statement must not be substituted into this exponential source moment without a separate argument.

### 3.3 Extended R3 statement and the tradeoff

A union over the b selected edge neighborhoods and the R-measurable bad-variance bound give, on **every even spatial torus with periods at least four**,

\[
 \boxed{\frac{V_S(F)}{\|F\|_\pi^2}
 \le\min\!\left\{1,
 k_s(\beta)^{-b}(1-e^{-2aE})
 +b\exp\left[aE+2K_0-\frac{\beta(4-s)}4\right]\right\}.}
 \tag{PCV-WA.3}
\]

The new bound has a smaller fixed free-energy constant and broader period domain, but the bad-row exponential rate is `(4-s)/4`, compared with the old strict-interior `(4-s)/2`. It is not uniformly sharper at all beta on the original dyadic domain. On that common domain one may retain the smaller of the two established bad-row bounds.

For fixed b and E with `beta/log(1/a)->c`, the first term retains power `a^(1-2bc/s+o(1))` with logarithmic factors. The new bad term has power `a^(c(4-s)/4+o(1))`. Both still vanish when `2bc<s<4`. Hence the stated sufficient `b=5, s=3.9` example remains valid; `b=6` is not admitted by this particular estimate. None of this supports a size-independent entire-color comparison.

## 4. R4: first-order scores and the pair innovation

For unit left quaternion generators, Haar integration by parts gives the displayed score identity with the stated sign. The three vectors `i_j H` are mutually orthogonal and perpendicular to H. The radial vMF covariance therefore makes their scores centered, orthogonal, and of variance `h A(h)`. Conditional product structure makes different-edge scores orthogonal. Bessel's inequality, `h A(h)<=6 beta`, and nested conditioning give the stated complete conditional-averaged torque bound.

For transported holonomies with exterior-only stems, the imaginary covariance really has two orthogonal directions of variance `a(h)`. Its remaining eigenvalue is nonnegative, so `C>=a(h)P_2`. The Bessel recurrence gives `a(h)>=1/(h+4)`, with the h=0 limit included.

The independent cross-product second moment is exactly

\[
 E|r_e\times r_f|^2=\operatorname{tr}C_e\operatorname{tr}C_f-
 \operatorname{tr}(C_eC_f).
\]

This functional is monotone in each positive semidefinite argument because `tr(C)I-C` is positive semidefinite. The rank-two projector comparison yields the lower bound `2/(6 beta+4)^2`.

Distinct pair subspaces are orthogonal, including pairs sharing one edge, since the remaining independent centered factor averages to zero. They are also orthogonal to the single-edge scores. Even though the three components within one vector pair score need not be orthogonal, their covariance pairing divided by `E|Xi|^2` is bounded by the squared norm of the projection of F onto that pair subspace: sum the three scalar Cauchy–Schwarz inequalities. This verifies the combined budget without a hidden inverse covariance or number-of-pairs factor.

The non-Abelian cross product supplies actual conditional noise; it does not establish that every nonvacuum physical mode couples to that noise. Exterior contractions, root-frame transport and the actual latent law remain necessary for a complete physical source conclusion. The incoming report correctly preserves these restrictions.

## 5. R5: scale controls and collective obstruction

The local physical-energy exponent uses `c=11/(3pi^2)<1/2` correctly. A delocalized normalized Gaussian sum has conditional variance `1/d` per coordinate and global variance one, so local suppression alone cannot rule out collective slow modes.

For the two-component conditional family, the mean coordinate under `nu_+` is `A(sqrt(20) beta)/sqrt(5)`. Hoeffding for a variable in `[-1,1]` gives exactly `exp(-b m_beta^2/2)`; the sign observable's within-component variance is at most four times that tail. Symmetry makes the mixture variance one. This is a valid obstruction to deriving a dimension-free mixture comparison from the permitted field geometry alone.

It remains a control of the allowed conditional family, not a realization of that latent sign law in Wilson, and not a proof about all gauge-invariant physical sources on the target lattice. The incoming manuscript explicitly says so. The local R2/R3 mechanisms have Abelian analogues; the R4 Lie bracket distinguishes an actual local response but is not yet a non-Abelian infrared coupling theorem.

## 6. Actual verification performed for this intake

Executed only the independently written geometry connector:

```text
python etd43-work-20261209/validation/check_late_pcv_geometry.py
```

It checked **all 2,688 original spatial edges** on four tori: `(4,4,4)`, `(4,6,8)`, `(6,8,10)`, `(4,4,10)`. Each case verified distinct cubes, their exact edge-only intersection, two different incident faces per cube, complete four-face coverage, and nonnegative remaining face coefficients. Result: `ALL_CHECKS_PASS`, recorded in `late_pcv_geometry_results.json`.

The analytic proof above covers all even periods at least four; the finite check guards the implementation/geometry and is not its substitute. The parallel manuscript's reported numerical checks and SHA256 values were read as provenance assertions only. Its unpublished checker was not obtained or replayed. This collaboration intake, inherited-theorem splice, and finite check all receive **zero new ETD credit**. The frozen `window_audit/` packet was not modified.
