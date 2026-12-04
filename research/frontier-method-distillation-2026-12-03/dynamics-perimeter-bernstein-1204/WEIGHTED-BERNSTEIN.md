# DYN-02: Weighted SU(2) Bernstein inequality and volume-free Wilson derivative pricing

2026-12-04. Direct original-action result, not a proof of continuum mass gap. This uses classical orthogonal polynomial and Bochner methods (cf. Shen–Zhu–Zhu, https://arxiv.org/abs/2204.12737 for lattice gauge stochastic analysis; their global strong-coupling Poincaré result is not assumed), and the project's true physical [two-frequency price](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/075bad7ecf1adbb38c9a92b0b8db938b8d0e5406/research/chat-dynamics-review-2026-12-03/math_tools/handoffs/2026-12-03/chat-dynamics-review/creative-0026/README.md). Motivation: OpenAI Laughlin relative-energy transfer and RMC conditional block degree. Need independent novelty/analysis review. The key advantage is no exponential comparison with whole-layer Haar density and no assumption of global Gibbs mixing.

## 1. A coefficient-free one-link inequality for ALL bounded-degree polynomials

On S³ with unit round metric, dμ_r=Z_r^(-1)e^(r x)dHaar, x=q_0, r≥0. Rotate arbitrary staple direction into x by an isometry; quaternion polynomial degree unchanged. For any real or complex restriction f of a polynomial of total degree ≤D on R⁴, claim:
    ∫ |∇f|² dμ_r ≤ [D(D+2)+4rD] Var_μr(f).                 (WB)
Stronger degree-resolved form below enables tensorization without a link-count factor.

Decompose q=(x, sqrt(1−x²) n), n∈S². Restrictions of polynomials degree≤D decompose in angular spherical harmonics:
    f=Σ_(l,m) h_lm(q_vec) P_lm(x),   deg P_lm≤D−l,
where h_lm is homogeneous harmonic of degree l in R³ and angular harmonics orthonormal. This follows by harmonic decomposition of polynomials in q_vec and |q_vec|²=1−x². Orthogonality between l,m for the tilted measure is exact. The radial weight is
    ω_l(x)=(1−x²)^(l+1/2)e^(rx), −1<x<1.
Constants can be absorbed into normalization for each angular sector.

On this sector the positive weighted Laplacian is
    L_l P= L_l^0 P + [l(l+2)+r l x]P,
    L_l^0=−(1−x²)∂²+(2l+3)x∂−r(1−x²)∂.
Indeed Δ_S³ x=−3x, |∇x|²=1−x², Δ_S³ h_l=−l(l+2)h_l, ∇x·∇h_l=−l x h_l. The univariate operator is symmetric in ω_l by integration by parts; boundary term vanishes. Multiplication r l x is bounded above by r l.

Let p_n be the monic orthogonal polynomials for ω_l, p_n=x^n+b_n x^(n−1)+..., h_n=||p_n||²>0. Monic orthogonal polynomial minimizes the norm among monic polynomials of degree n. Thus h_(n+1)≤h_n by using x p_n. Multiplication by x has three-term recurrence; diagonal α_n=∫x p_n² ω_l / h_n∈[−1,1]. Comparison of leading coefficients gives b_(n+1)=b_n−α_n and |b_n|≤n (b_0=0).

Since L_l^0 increases polynomial degree by at most one and is symmetric, its orthonormal matrix is tridiagonal. The leading coefficient of L_l^0 p_n is r n, so the n,n+1 entry is r n sqrt(h_(n+1)/h_n)∈[0,r n]. Its diagonal is exactly
    d_n=n(n+2l+2)+r[(n−1)b_n−n b_(n+1)]
       =n(n+2l+2)+r[−b_n+nα_n]
       ≤n(n+2l+2)+2rn.
For n=0 it is zero, including its off-diagonal. In a finite polynomial block, estimate off-diagonal quadratic forms by 2|ab|≤|a|²+|b|². The resulting diagonal allowance at n is at most r(n−1)_+ + r n, so
    <P,L_l P> ≤ Σ_n [(n+l)(n+l+2)+4r(n+l)] |c_n|²
where c_n are coefficients in the orthonormal radial basis. This is a form inequality, not a claim the tilted Laplacian is diagonal. In l=n=0 the bound is zero; other sectors orthogonal to constants. This proves (WB). It holds also at r=0 and D=0 (both sides zero). In Haar case exact Casimir D(D+2) recovered.

No dependence on choice of polynomial coefficients, small Gram eigenvalues, or e^(r) factors. Dependence on β linear for fixed degree, unlike a generic Haar density comparison.

## 2. Conditional tensorization over one conflict color

In the true four-dimensional Wilson law, fix other-time links and central spatial links not in a color I of the central conflict graph (degree≤12, so ≤χ=13 colors). Every released link has the exact independent tilted S³ law with r_e≤6β. Conditional on the exterior, use tensor products of the orthonormal degree filtration from §1; rotations to each staple direction preserve degree. If f is polynomial of TOTAL degree ≤D over all central links, its expansion on released links has no multi-index whose sum of degrees exceeds D. This follows from triangular degree-preserving expansion of each monomial, with fixed exterior as coefficients. Summing (WB)'s degree-resolved bounds gives:
    Σ_(e∈I) ∫ |∇_e f|² dμ(.|exterior)
      ≤ B_D Var(f|exterior),
    B_D=D(D+2)+24βD.
Indeed Σ d_e(d_e+2)≤D(D+2), Σ4r_e d_e≤24βD, and the all-zero degree component is the conditional mean. This is genuinely volume-free for total degree D, even for a normalized sum of translates of a fixed local polynomial. Total degree is not maximum per-link degree; e.g. a product over M edges has total degree M. This distinction must be retained.

After averaging the actual exterior, and using that full-central release fixes less information than each color:
    T_full=J*(I−Π_outside_central)J,
    <f,T_full f> ≥ E_π ||∇ f||²/(χ B_D),  D≥1.
Here π is the actual one-slice marginal (or finite heat-circle marginal for the variance statement). Each conditional projection is the true Wilson one. T_full≥each color innovation, so ≥their average; no independence between colors.

In true ordinary Markov time vacuum use the project two-wall comparison T_full≤(I−P²)/(I+P²)=tanh(aH) (requires legitimate physical slice identification). Thus
    <f,tanh(aH) f> ≥ E_π ||∇ f||²/(χ B_D).              (DYN)
This is an original-action microscopic physical energy comparison, not an auxiliary heatbath spectral gap. If such a polynomial f lies entirely in H≤E_* physical band then
    E_π||∇ f||² ≤ χ B_D tanh(aE_*) ||f||².
At fixed D and β(a)=O(log(1/a)), the right side tends to zero for fixed E_*. Actual low-band states need not be bounded-degree polynomials; one needs a stable approximation to apply this. It does not follow that they are zero or that global Poincaré holds.

## 3. Explicit complete-score Bochner price, retaining the same wave

Let f be any such gauge-invariant smooth central polynomial. On the product of central unit 3-spheres, conditional on all exterior links, use density ρ∝exp(βΣ_{p touching central} B_p). Define original full score
    S_f=−Δ f−<∇logρ,∇f>,
which has conditional mean zero given the exterior and time support central±1 (f may read the whole finite central slice). Adjacent-time full scores and all cross terms follow the true vacuum hypotheses; no zero-covariance claim for disjoint spatial components of f is required. Y_f=E[S_f|X0]=L_π f, weighted positive marginal Laplacian via integration by parts. In particular
    <Y_f,w>=E_π <∇f,∇w>
for smooth physical w, and for general w define response by Y_f^*w.

For the original conditional potential V=−logρ, pointwise quadratic-form bound
    Hess V≤18β I.
Proof: along simultaneous unit-quaternion geodesic velocities v_e, second derivative of a plaquette half-trace has magnitude≤(Σ_{e active in p}|v_e|)^2. For each spatial plaquette this is≤4Σ |v_e|², for temporal plaquette≤|v_e|² (one active central spatial link). Each central spatial link has four spatial and two temporal plaquettes: 4·4+2=18. This estimate is on the full product and is independent of total number of links. It is an upper curvature bound, not a lower bound for a Poincaré theorem.

Weighted Bochner integration by parts on compact product S³, Ric=2I:
    E |S_f|² = E ||Hess f||_HS² + E (Ric+Hess V)(∇f,∇f).
For complex f use polarization/real+imag. The global sum E||∇h||²≤χ B_D E|h|² from §2 holds for any polynomial h of total degree≤D even without gauge invariance (ordinary full link law). Apply to each right/left invariant unit derivative X_{e,j}f, which preserves total degree. Summing gives
    E Σ_(e,j),(e',j') |X_{e',j'} X_{e,j}f|²≤χ B_D E||∇f||².
On unit round SU(2) the invariant-frame connection is antisymmetric with magnitude 1 (brackets ±2); cross terms with symmetric Hessian vanish. Therefore sum of squared second frame derivatives equals ||Hess f||²+2||∇f||² on the product. Combining,
    C_f=E|S_f|² ≤ (χ B_D+18β) E_π||∇f||².
This holds uniformly in spatial volume and arbitrary β≥0 for the stated total degree. No bound on marginal Hess logπ or global auxiliary gap assumed. The same result by applying to every column combination gives full Loewner C_F≤K_D A_∇, K_D=χ B_D+18β. All derivatives are of actual central polynomials, not arbitrary renormalized continuum fields.

For integer b≥2, use Codex's legitimate two-frequency score price:
    Y_F*(I−P^b)^(-1)Y_F ≤ (1−1/b)G+b^(-1)C_F,
    G=Y_F*Y_F.
Therefore with R=Y_F*W, and cost upper M=(1−1/b)G+(K_D/b) A_∇,
    W*(I−P^b)W ≥ R* M^† R.
Same range/kernel conditions as prior two-frequency bound, automatically for a valid complete-score joint Gram. For target itself f (scalar),
    <f,(I−P^b)f> ≥ (E_π||∇f||²)^2 /
        [(1−1/b)||L_π f||²+(K_D/b) E_π||∇f||²],
with zero response if denominator zero. The complete score cost now is paid in actual derivative energy, not bare coefficient norm, and b-scale saving preserved. G is the actual marginal generator norm, not auxiliary chain-noise variance. It can be read through independent opposite arms as previous project. This may help if a genuinely low-order coarse polynomial approximation has large enough gradient response. Need actual target W, renormalization, relative derivative budget and coherent finite-table/late-state coverage.

## 4. Important limitations and concrete handoff

At fixed physical width a raw loop may have D∼a^(-1), and B_D or K_D grows. DYN-01 independently shows raw long-loop low-energy obstruction. Do not use this estimate alone for growing loops, or claim it pays true physical time h. Explore a *coarse variable polynomial* with actual Wilson conditional law and degree bound in microscopic coordinates (not automatically same degree after blocking). For sums of local terms with bounded support, a derivative-locality alternative may improve constants; prove support and weighted comparisons rather than assume. 
- P0: Use exact conditional polynomial Gram, gradient and S_f cost for the latest fixed parent/weak-plane source at a=h. Compare original score cost and full G, not just the conservative upper.
- P0: Test whether same-source buffered/corrected low-energy responses can be represented with moderate total degree and controlled A_∇. If not, change representation, e.g. genuine physical-block variables with independently derived conditional law.
- P1: Seek a volume-uniform relative derivative coercivity on the actual late state or stable approximations. This is a genuine remaining nonperturbative input, not supplied by WB.
No new Wilson chains, no Lean replay. This is a finite original-action comparison and physical conditional implication, with no global uniqueness/mixing assumed.

## 5. Odd parent-shear symmetry, and what not to confuse with the new-band experiment

For the ordinary reflection-symmetric finite vacuum slice law, the marginal weighted Laplacian L_π commutes with spatial reflection and gauge transformations (the metric and π are invariant). A reflection-odd gauge-invariant polynomial f therefore gives odd Y_f=L_π f. For the actual fixed old plane with removable gauge hanging links from reflection-innovation/ODD, E[Y_f|A]=0 exactly. This supplies an odd complete-score family without a manually projected old dictionary. It is an **energy-response route on the full physical central slice**: even when f has local support, Y_f can be nonlocal via marginal conditioning; do not declare it readable in a prescribed narrower new band J. Directly replacing Y_f by E[Y_f|J] does not automatically preserve the two-frequency physical inverse-price. If a new-band certificate is required, its support and price must be independently paid. This symmetry observation complements DYN-03's exact low-band link derivative upper bound and the current parent-shear source.
