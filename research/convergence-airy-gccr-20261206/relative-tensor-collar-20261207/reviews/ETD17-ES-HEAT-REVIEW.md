# Independent scoped review: ETD17 R6–R9 heat-clock chain

2026-12-07. Repository review baseline `aa1ab7f2ee49fe6f4ecc0a6d21b187b2bb4f745b`.
Reviewer: `/root/endpoint_sewing_round`. This is **zero additional ETD cycles**, separate from the completed twelve-return packet. No Fable, external-model, Lean, physical Wilson simulation or original ETD17 script replay is claimed.

## Verdict

| Item | Verdict | Required boundary |
|---|---|---|
| R6 positive Hartman–Watson mixture | PASS | Original finite positive Wilson factors; auxiliary time; correct S3 metric convention |
| R7 actual posterior short-time bound | PASS | beta>=1, positive finite source mass, source independent of auxiliary clocks |
| R8 truncated positive prefix and source-relative error | PASS WITH NOTATION CLARIFICATION | Retain the discarded term; specify normalized/common-mass affinity; same source and observation map |
| R8 legal series sewing | PASS IN ITS EXPLICIT SERIES SCOPE | No unintegrated factor/source on eliminated private variables; no automatic 4D time addition |
| R9 heat parity and sign-resolved posterior moments | PASS | Actual conditional posterior, not prior clocks |
| R9 typed closed-circuit bound for arbitrary R6–R8 sources | **FALSE WITHOUT A SOURCE GUARD** | The inherited GR1/AC-TYPED conditional center law must be preserved; arbitrary private-center or mark-dependent sources inject open/source currents |

The last row is a real scope defect if the all-source assertion of R6–R8 is carried into R9. It does not invalidate the source-free or compatible-source R9 inequality. The repair is explicit below, including a counterexample inside the permitted conditional SU2 heat/Wilson sign algebra.

## Sources actually read

1. Matsumoto–Yor, *Exponential functionals of Brownian motion, I: Probability laws at fixed time*, Probability Surveys 2 (2005), arXiv:math/0511517v1, [primary PDF](https://arxiv.org/pdf/math/0511517), §2 printed pp. 315–317, especially the probability-law transform following (2.8), Eq. (2.10), and Remark 2.3. The PDF text was actually retrieved; the review does not depend on numerically integrating the oscillatory density in Eq. (2.9).
2. [NIST DLMF 10.25.2](https://dlmf.nist.gov/10.25#E2), the positive defining Bessel series.
3. Alonso-Orán, Chamizo, Martínez and Mas, [*Pointwise monotonicity of heat kernels*](https://pmc.ncbi.nlm.nih.gov/articles/PMC9852120/), Theorem 1, actually opened: radial strict monotonicity on spheres for fixed positive time. Changing Delta to Delta/2 only rescales time.
4. Repository MR3, GR1, AC-TYPED and SB3 source contract; same-round ES3's exact center-source Fourier ledger. Their statements were read locally. No source-free rank statement has been silently upgraded to arbitrary sources.

Transient web refs for parent reopening: `turn897595748view0` (Matsumoto–Yor full text), `turn310082401view1` (DLMF), `turn310082401view0` (heat monotonicity). The source URLs above are the stable provenance.

## 1. R6: normalization and absolute exchange are correct

The primary text defines a probability measure eta_beta on positive times with

\[
 \int e^{-u^2t/2}\,d\eta_\beta(t)=I_{|u|}(\beta)/I_0(\beta).
\]

Consequently

\[
 d\nu_\beta(t)=\frac{I_0(\beta)}{I_1(\beta)}e^{-t/2}d\eta_\beta(t)
\]

has mass one. For the unit S3 generator Delta/2, the representation of dimension d has decay exp[-(d²-1)t/2], so its nu_beta average is I_d(beta)/I1(beta). This matches the normalized Wilson density exp(beta Re g)/Z4(beta), Z4=2I1/beta.

The interchange does not need an unjustified positivity of individual characters: |chi_d|<=d and

\[
 \int\sum_{d\ge1}d^2e^{-(d^2-1)t/2}\,d\nu_\beta
 =\sum_{d\ge1}d^2I_d(\beta)/I_1(\beta)<\infty.
\]

Thus the mixture identity is pointwise, with full representation tails. Its augmented lattice measure is an exact disintegration of the original source-weighted Wilson law. Conditional on all original links and labels, clocks are independent; they are not independent after those fields are marginalized. O4-translated S3 pairs are covered because the sphere heat kernel is invariant under the full isometry group.

## 2. R7: the cutoff and exponent survive detailed checking

Put m=ceil(16 beta), lambda=m²/2 and t0=1/(16 beta). The tilted heat numerator has the exact full-series expression with orders sqrt(d²+m²). For the upper bound, order monotonicity follows directly from the positive eta_beta Laplace transform.

- For d<=m, sum d²<=m³ and I_sqrt(d²+m²)<=I_m.
- For d=m+j, the positive Bessel series gives I_(n+1)/I_n<=beta/[2(n+1)]<=1/32 for n>=m. Also (m+j)²<=m²(j+1)² and sum_(j>=1)(j+1)²/32^j<=1/7.
- Hence the transformed heat numerator is at most 2m³ I_m/I1.
- Multiplication of integer-order bounds gives I_m/I1<=(2/beta)(e beta/(2m))^m<=2·8^(-m).
- Since Z4(beta)<=e^beta, f_beta(g)>=e^(-2 beta), uniformly in g, including the antipode.

Exponential Markov therefore yields

\[
 \pi_g(T\le t_0)\le4m^3
 \exp\{m^2/(32\beta)+2\beta-m\log8\}
 \le4(17\beta)^3e^{-20\beta}=: \delta_\beta.
\]

The last step is conservative: m<=17 beta, m>=16 beta, log8>2 give coefficient 289/32+2-32=-671/32<-20. For beta>=1 this delta is already below one and decreases with beta. The posterior estimate is uniform in the original fields, so any fixed nonnegative clock-independent source, even a private-field source or one depending on labels, preserves it. Require 0<Z_W<infinity before normalizing.

For any specified face set S, conditional independence gives the joint bound delta_beta^|S|. At P=O(a^-4), the stipulated beta=(11/(3pi²)+o(1))log(1/a) gives P delta_beta=a^(20·11/(3pi²)-4+o(1)) ->0. This is a correct conditional statement about that tuning and these latent variables; it is not a physical RG construction or a small-field theorem.

## 3. Compatibility with MR3: the short-time remainder is indispensable

There is no conflict with MR3. The conventions obey t_MR3=4 t_ETD17; the positive-time obstruction is invariant under this rescaling. The exact mixture has no deterministic positive lower bound on its clock support. Indeed if nu_beta([0,tau))=0 for some tau>0, its representation coefficients would satisfy

\[
 I_d(\beta)/I_1(\beta)\le e^{-\tau(d^2-1)/2},
\]

contradicting the first positive Bessel term (beta/2)^d/(d! I1) as d grows. Thus every positive cutoff removes nonzero mass. Since H_t(g)>0, the removed function f_beta^B is positive at every g.

R8 correctly uses

\[
 f_\beta=f_\beta^G+f_\beta^B,\quad
 f_\beta^G=H_{t_0}*\rho_\beta,\quad
 0<f_\beta^B\le\delta_\beta f_\beta.
\]

Only f_beta^G has the displayed exact positive prefix. The full Wilson density still has factorial representation tails and fails every fixed-positive-time finite-measure deconvolution. Even a tiny pointwise remainder can carry the large-representation tail that causes that failure. Heat time here is auxiliary, and t0 itself tends to zero along refinement.

The independent checker gives an explicit compatibility control: at beta=2 and t0=1/32, the inverse-heat coefficient required of the **untruncated** Wilson density at d=512 is greater than 10^300 by rational lower bounds. This does not challenge the excellent pointwise approximation by the truncated positive-prefix density.

## 4. R8: precise scalar, TV and affinity meanings

Let mu_i be either of two unnormalized original pushforward measures under the same observation map, with the prescribed source retained; let mu_i^G be their truncated versions. Pointwise domination survives pushforward:

\[
 c\mu_i\le\mu_i^G\le\mu_i,\qquad c=(1-\delta_\beta)^P.
\]

Write Z_i=mu_i(1), Z_i^G=mu_i^G(1), with both original sector masses nonzero. Then Z_i^G/Z_i in [c,1], and

\[
 \left|\log\frac{Z_1^G/Z_0^G}{Z_1/Z_0}\right|\le-\log c.
\]

There is no extra factor two. On the augmented source law, truncation is conditioning on all clocks good. Its TV distance to the unconditioned law is 1-Pr(G)<=1-c; pushforward to links or observations cannot increase TV.

For clarity, three possible affinity conventions are:

\[
 B=\int\sqrt{d\mu_0d\mu_1},\qquad
 A_{\rm prob}=B/\sqrt{Z_0Z_1},\qquad
 A_{\rm common}=2B/(Z_0+Z_1).
\]

The exact consequences are

\[
 cB\le B^G\le B,
 \qquad cA_{\rm prob}\le A_{\rm prob}^G\le A_{\rm prob}/c,
 \qquad cA_{\rm common}\le A_{\rm common}^G\le A_{\rm common}/c.
\]

Thus ETD17's c..1/c bracket is valid for the normalized or common-mass affinity. For genuinely unnormalized B its upper bound can be sharpened to B. The document should define the symbol rather than call all three an unnormalized-density affinity. Class priors need not be equal; the Z_i remain in the definition.

## 5. R8 sewing is local in the incidence graph, not 4D RG

The heat semigroup composes a true two-factor/private-variable series. A fixed source on external endpoints can be carried along; an arbitrary source involving the eliminated internal group variable cannot. In a four-dimensional Wilson graph each link is shared by six faces, so generic repeated link integration does not reduce to a central convolution or add all face clocks into a physical block time.

The displayed center-even pinning countercontrol is correct. A normalized potential exp(r(Re u)²) concentrates on ±I, and its diagonal two-kernel integral tends to

\[
 \tfrac12[H_t(g)^2+H_t(-g)^2].
\]

Its Haar average is H_(2t)(I). At g=I the value is strictly larger: splitting the positive heat coefficients by representation parity gives extra same-parity cross terms and d^4-d² self terms for d>=2. A scalar multiple of a central endpoint convolution would have constant diagonal. The countercontrol therefore establishes the stated obstruction. It does not need to be a literal isotropic 4D marginal to show that an unretained positive shared factor invalidates free sewing.

## 6. R9: source-independent parity and posterior identities pass

At fixed q,t, every heat pair has the exact factorization

\[
 H_t(\pm g)=\sqrt{H_t(g)H_t(-g)}\,e^{\pm J_t(g)},
 \qquad J_t=\tfrac12\log[H_t(g)/H_t(-g)].
\]

The prefactor is center-even. The bound on R(t) is nonincreasing under heat convolution because the two pointwise inequalities H_t(g)-H_t(-g)<=R(t)[H_t(g)+H_t(-g)] and its negative convolve with a positive kernel. The heat-tail estimate for R is correct when its tail is <1.

For w=|Re g| and the positive-real representative, radial heat monotonicity gives 0<=B_t<1. Under the even clock law, E B_t=tanh(beta w)=m. Conditioning on the corrected sign ± gives density (1±B_t)/(1±m). Therefore

\[
 E_\pm B_t^k=(m_k\pm m_{k+1})/(1\pm m)
\]

and the stated bounds from m²<=m2<=m are correct, including w=0 by continuity. These posterior identities remain valid for arbitrary clock-independent original sources **after fixing the full original fields and labels**, because that source then cancels from the clock conditional. This validity does not extend the closed-circuit comparison to arbitrary erased-center sources.

## 7. R9's missing source guard and an exact counterexample

GR1/AC-TYPED conditions on q and sums uniform ordinary center spins sigma and the two seam bits. Its rank law and even-subgraph denominator rely on that binary measure. A factor W(sigma q,k,m) changes it unless W is independent of the erased signs and of the two averaged seam labels, or an exact transformation/source ledger supplies the same identities. Gauge invariance or global center neutrality alone is insufficient.

Take a four-cycle with one direction-3 seam on its last edge; the other center label is dummy. At fixed q,t let each heat factor's center expansion be c_i[1+theta_i sigma_i sigma_(i+1)], with a seam sign (-1)^m on the last factor and 0<theta_i<1. Put the positive, globally center-neutral source

\[
 W=1+\epsilon\sigma_0\sigma_3,\qquad0<\epsilon<1.
\]

Let L=theta_0 theta_1 theta_2 and theta_*=theta_3. Direct center summation gives

\[
 Z_m[W]/\prod_i c_i
  =1+\epsilon L+(-1)^m\theta_*(L+\epsilon),
 \quad b_W=\frac{\theta_*(L+\epsilon)}{1+\epsilon L}.
\]

The source-free typed closed-cycle expression is theta_* L, but

\[
 b_W-\theta_*L
 =\frac{\epsilon\theta_*(1-L^2)}{1+\epsilon L}>0.
\]

At theta_i=1/4 and epsilon=1/2, b_W=11/86 whereas the closed-cycle weight is 1/256. This inequality is independently certified by exact sign summation in `heat_review_checks.py`.

This is not restricted to an invented sign model. In the actual conditional SU2 slab take projective representatives q_x=I on the cycle and identity transports on its edges. Any chosen theta in (0,1) is attained by a positive heat time at g=I, by continuity of the antipodal heat ratio and its limits 1 and 0. Non-cycle edges can have frozen SU2 transport with half-trace zero, making H_t(g)=H_t(-g) exactly and their center amplitude zero. The cycle can wind direction 3 without winding direction 0, so the second mark remains dummy. The source is the positive trace source 1+epsilon Re of the seam plaquette in that frozen frame. It is gauge invariant as a plaquette observable and globally center-neutral, but not invariant under each private layer's center move. The failure is strict and persists in neighborhoods. All auxiliary times remain legitimate positive times.

### Exact repair retaining all source and mark components

At fixed retained q,t let a=(k,m) in F2². Write c_e=(H_t(g_e)+H_t(-g_e))/2 and signed theta_e=(H_t(g_e)-H_t(-g_e))/(H_t(g_e)+H_t(-g_e)). For A a vertex subset and r in F2², define

\[
 W_{A,r}=2^{-|V|-2}\sum_{\sigma,a}
  W(\sigma q,a)\,\sigma_A(-1)^{a\cdot r}.
\]

For an edge subset J let partial J be its odd-degree vertex set and t(J) its two seam parities. The **exact** projected source mass for label character r0 is

\[
 Z_{r_0}[W]=\prod_e c_e\sum_{J\subseteq E}
     W_{\partial J,t(J)+r_0}\prod_{e\in J}\theta_e. \tag{REPAIR}
\]

Thus a constant binary source recovers the closed-even typed sector; general sources create open currents and/or shifted label sectors. Their coefficients and actual denominator must be retained. This is the appropriate extension of ES3/SB3, and it cannot be replaced by simply averaging the old closed-cycle bound under a source-tilted q,t marginal.

Recommended R9 patch: explicitly restrict the typed-circuit display to W that is measurable in retained exterior/projective variables and compatible with both seam averages, or state (REPAIR) as the general-source interface. Keep the later sign-resolved clock-posterior formula in its broader clock-independent-source scope. This separates two genuinely different source claims.

## Reproduction and count discipline

`heat_review_checks.py` is newly written for this review and was actually executed with `OPENBLAS_NUM_THREADS=1`, assertions enabled. `ES-HEAT-CHECKS.json` records PASS: 512 geometric terms, 1,288 rational ceil/scale cases, 12 positive-series Bessel order controls, 256 nonuniform source retention/TV/affinity examples, 128 arbitrary-source two-label Fourier reconstructions, the exact 11/86 versus 1/256 counterexample, and 256 finite positive-clock posterior controls. The MR3 compatibility lower bound exceeds 10^300 at d=512 as stated. These are audit controls, not extra cycles.

The checker does not sample the Hartman–Watson density, simulate a Wilson lattice, or certify a finite Fourier truncation as an infinite theorem. The original `/mnt/data/etd17/checks.py` and its archive were not available for this review; their listed output and hash have **not** been independently replayed. Count increment: zero.
