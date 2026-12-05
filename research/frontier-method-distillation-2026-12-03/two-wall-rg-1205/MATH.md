# COL-54–56 — Positive two-wall kernel, normalized refinement comparison and projected action residual

2026-12-05 UTC. Fixed parent ba13614a07ae6f0bba58e14e1004d671c0fef095, upstream frontier ee18eb92830e295ea9f9a25190a1da08c7e5d9f8 and prior ordinary Wilson physical transfer construction, RMC-01, COL-20, COL-51–53. All statements at an individual finite ordinary isotropic SU(2) cutoff use the actual gauge-projected positive transfer. No new uniform RG bound, corner seed, collective physical response, continuum construction, or mass gap is proved. No priority claim.

## COL-54 — Actual two-wall probability encodes the full normalized heat spectrum

Let m be probability Haar pushed to the space of spatial gauge orbits. The physical Hilbert space is L²(m), identified with invariant functions of spatial links. For the ordinary untwisted Wilson theory the gauge-averaged transfer T has a symmetric strictly positive integral kernel on orbit representatives, and is a positive compact operator, with simple top t0. This follows from positive-type electric convolution and the two positive magnetic half weights; gauge integration in the physical trace implements the temporal-link integrations. Use the same Wilson normalization at all lengths. We do not replace the physical trace by the unprojected full link trace. For integer ell>=1 and adequate trace convergence, cut a periodic 2ell-step physical circle at opposite walls. The two half path integrals have the same kernel T^ell(x,y), one reversed. Thus the actual joint orbit-wall probability relative to m tensor m is
    p(x,y)=K(x,y)^2/Z_(2ell), K=T^ell, Z_n=Tr_phys T^n.
Its positive square root Psi=K/sqrt(Z_(2ell)) is a unit vector in the bipartite L² space, or a positive Hilbert-Schmidt operator on L²(m). Let
    A=Psi Psi*=T^(2ell)/Z_(2ell), q=Tr A²=Z_(4ell)/Z_(2ell)^2.
If the squared Schmidt coefficients (equivalently eigenvalues of A) are p0>=p1>=..., the physical first excited transfer ratio at b=2ell is p1/p0. This includes every ordinary physical sector. The scalar vacuum energy cancels.

This identity can be obtained without a globally smooth quotient section: perform the original gauge projections and integrals on spatial Haar, then descend invariant kernels to the compact orbit space. At finite cutoff the original full link thermal measure has two conditional independent interior halves when both raw spatial walls are fixed. Both half weights may include half of each boundary spatial action. Gauge averaging of the endpoints makes the resulting half kernel separately invariant, and time reversal exchanges the halves. Consequently the same joint orbit law is obtained after projecting the raw walls. These are TWO-wall statements; the one-wall iid assumption on finite circles remains false (COL-50 control).

### Purity as conditional row affinity, and a sufficient mutual-information bound

Let mu be the marginal of p on either wall. For mu-a.e. x define v_x(y)=sqrt(p(y|x)), a unit L²(m) vector. Directly,
    q=E_(x,x' iid mu) |<v_x,v_x'>|².
Equivalently 1-q=E[1-affinity(p(.|x),p(.|x'))²], a nonnegative deficit, no subtraction of extensive partition functions inside the integrand. This requires the actual two-wall conditional row densities, not arbitrary estimates or a claim of efficient conditional sampling.

If I=I_p(X;Y) is finite, affinity of p with mu tensor mu is
    a=<Psi,sqrt(mu) tensor sqrt(mu)> >= exp(-I/2)
by Jensen for the likelihood ratio. The largest singular value of Psi is at least a, so p0>=exp(-I). Hence
    p1/p0 <= (1-p0)/p0 <= exp(I)-1.
This sufficient condition concerns true opposite-wall mutual information on the physical orbit, not single-link decay or a scalar correlator. It can fail to be useful in a large thermal volume even for a massive theory. No upper bound on I in the actual refining Wilson law is proved. The ordinary purity criterion q>=q_* similarly gives ratio <=(1-q_*)/q_*.

## COL-55 — Refinement transport using normalized two-wall laws

### Isometric boundary lift, with explicit fine-detail price

Let c and f be two matched coarse/fine finite cutoffs, potentially different Hilbert spaces. Fix one measurable gauge-orbit map C:X_f->X_c such that the pushforward of probability base m_f is m_c, and disintegrate m_f(dx)=m_c(dc) m_f(dx|c). For commensurate spatial lattices one elementary example is coarse straight-link holonomy products on distinct fine edge paths, with disjoint path edge sets and the coarse gauge group inherited from fine transformations at coarse vertices. Independent product Haar gives product Haar for those products; quotient pushforward therefore agrees. This example establishes a valid map, NOT its usefulness for infrared information; earlier COL-18 warns that thin paths can be blind. Other maps need their own pushforward or an explicit base change.

Choose a conditional extension l(x|c)>=0 with integral 1 against m_f(dx|c). We may choose it to be the true fine wall marginal conditional density given C(x); choose the SAME extension on both walls. Define
    (U g)(x)=sqrt(l(x|C x)) g(C x).
This is an isometry from L²(m_c) into L²(m_f); the lifted coarse half kernel is
    Psi_c^up=U Psi_c U*,  p_c^up(x,y)=p_c(Cx,Cy) l(x|Cx) l(y|Cy).
The lift has exactly the coarse nonzero singular values, and q_c^up=q_c. The probability p_c^up is normalized even though the two original partition normalizations and the numbers of microscopic links differ.

Set e=||Psi_f-Psi_c^up||_HS=||sqrt(p_f)-sqrt(p_c^up)||_2. This is sqrt(2) times Hellinger distance under the convention H²=1-affinity. The usual singular value min-max inequality gives |s_j(Psi_f)-s_j(Psi_c)|<=e; in particular if sqrt(p0_c)>e,
    lambda_1(P_f^(2ell_f))
       <= [(sqrt(p1_c)+e)/(sqrt(p0_c)-e)]², capped at 1.
Here P_f=T_f/t0_f, and the same physical interval requires 2ell_f a_f approximately 2ell_c a_c. No common vacuum vector, multiplicative partition constant, or prior fine gap used. This is an alternative to the prior RMC-01 comparison of unnormalized partition functions: it requires control of the entire lifted two-wall law, which is not automatically easier or implied by normalizer control.

### Defect-amplitude transport, not an extensive free-energy difference

On two copies of a normalized bipartite vector Psi, let Pi_-=(I-Swap_X)/2 exchange only the first-wall factors. Then
    ||Pi_-(Psi tensor Psi)||²=(1-q)/2.
This is the ordinary swap/purity identity by direct four-kernel integration. If a=<Psi_f,Psi_c^up> in [0,1], the two-copy vector distance squared is 2(1-a²)<=2e². Projection contraction and the reverse triangle inequality imply
    |sqrt(1-q_f)-sqrt(1-q_c)| <= 2e.                 (55.1)
Positive kernels fix the otherwise ambiguous phase and give the stated affinity. There is no factor from spatial-link dimension. For a sequence of adjacent reference refinements with errors e_k (each actual step with its own isometric lift), telescoping gives
    sqrt(1-q_K) + 2 sum_(k>=K) e_k
as an upper on the defect amplitude at every finer cutoff. Isometries need not be composed to telescope the scalar q. For a target q_*<q_K, a sufficient total allowance is
    sum e_k <= [sqrt(1-q_*)-sqrt(1-q_K)]/2.
For example if a future genuine matched corner seed has q_K>=.995 and target q_*=63/64, sum e_k<=0.02714466094... suffices. This example is hypothetical, not a measured corner seed.

The older CORNER-PURITY theorem (pinned upstream) is a separate conditional all-axis positive-trace comparison at each cutoff. Its ordinary isotropic geometry is time N and spatial (2N)^3, with purity Q=Z(2N,(2N)^3)/Z(N,(2N)^3)^2. If the entire matched refining trajectory has that actual ordinary corner ratio >=63/64, its documented recurrence f(g³(u))<=40u² with u=1-Q gives the stated finite-lattice extension to larger even spatial boxes, and physical lower log(8/5)/(aN), subject to independent audit of that prior theorem and matching of the continuum/OS phase. Our two-wall identity uses the half-length ell=N/2 for this seed (N even); do not confuse ell with the CORNER time N or with its spatial side. We use the full ordinary transfer so no omitted electric sectors in this particular certificate. A different neutral/twisted positive direct-sum transfer requires its own kernel representation; in particular a signed twist sum need not have a nonnegative kernel across all labels. Do not transplant the square-root-of-positive-wall-law identity to that sum. RMC-01 signed unnormalized transport remains available separately.

### Exact decomposition of the normalized comparison

Let C=C(X), D=C(Y), let bar p_f be the actual fine joint law of the two coarse labels, and choose l from the fine marginal as above. Denote R_cd the conditional fine joint law given C=c,D=d and L_cd the product of the two fine marginal conditional laws l(.|c) tensor l(.|d). The squared root-distance identity is
    e² = ||sqrt(bar p_f)-sqrt(p_c)||²
         + integral sqrt(bar p_f(c,d) p_c(c,d))
                    ||sqrt(R_cd)-sqrt(L_cd)||² dm_c(c) dm_c(d).
Proof: disintegrate the affinity by both coarse labels, then use 2-2 affinity. The conditional cost is weighted by the true joint affinity weight, not by a uniform label measure. It is a positive decomposition retaining bad labels.

Where the following relative entropies are finite (or using the nonnegative conditional decomposition with extended values), the exact log-likelihood chain rule gives
    D_KL(p_f || p_c^up)
       = D_KL(bar p_f || p_c) + I_f(X;Y)-I_f(C;D).
The information difference means the nonnegative sum
    I_f(X;D|C) + I_f(C;Y|D) + I_f(X;Y|C,D).
Proof: first compare to the extension of bar p_f using the same conditional marginals; its log ratio is the full joint-to-product log ratio minus the coarse joint-to-product log ratio. Apply the mutual-information chain rule twice, then add coarse relative entropy. No subtraction of infinities in use. Jensen gives e²<=D_KL(p_f||p_c^up), with the root-distance convention above. Thus sufficient summable error can be paid either by the exact Hellinger decomposition or by square roots of these relative entropy budgets.

This is the new specific missing RG input: joint coarse WALL matching plus quantitative absence of cross-wall information in omitted fine variables. Matching normalized single-wall distributions, all local coarse observables, or even the exact coarse TWO-wall law alone does NOT suffice. At fixed finite cutoff choosing l as true marginal is always defined but its practical construction/estimation requires actual marginal information. A proposed different extension is valid with its own Hellinger price; extra conditional marginal KL errors appear if using it in the log chain rule. No actual uniform estimates of these errors established.

## COL-56 — Attack the required wall mismatch with the true action, not global unnormalized errors

### Marginal score thermodynamic length

Represent the fine and lifted reference two-wall laws on a common fine path space with both walls W=(X,Y) as a fixed measurable coordinate. One explicit choice at fixed cutoff: choose actual fine half path density k_1(W,z)>0 on a Haar interior reference, whose integral is the true half-kernel. Choose k_0(W,z)>0 on the SAME half path space, whose integral is proportional to Psi_c^up(W); e.g. choose a normalized fine interior conditional reference at each W and multiply by that kernel. The arbitrary interior reference must be recorded. At fixed cutoff a simple choice exists, not a cheap local RG construction. Use normalized two-half product of k_t(W,z_-) k_t(W,z_+) with the second half reversed, where log k_t=(1-t)log k_0+t log k_1 or another differentiable interpolating path. Endpoints give exactly p_c^up and p_f. In between the half kernel is positive as a function, but need NOT be a positive transfer operator; no spectrum or reflection positivity used at intermediate t. Require common supports, differentiability and integrable scores for the length identity; smooth bounded positive finite-volume Wilson actions satisfy these conditions for local coupling interpolations. For nonlocal or singular reference lifts these are additional conditions, not assumed automatically. Temporal reflection symmetry must be retained for the two-arm identities below.

Let mu_t be the normalized full two-half path measure. If R_t is the derivative of its unnormalized log weight (sum of both halves), then differentiating the marginal gives
    d/dt log p_t(W)=E_t[R_t|W]-E_t R_t,
    ||d/dt sqrt(p_t)||²=(1/4) Var_t(E_t[R_t|W]).
Consequently
    e_k <= (1/2) int_0^1 sqrt(Var_t(E_t[R_t|W])) dt.   (56.1)
This is a Fisher-Rao square-root length bound with explicit normalization. Any scalar extracted from the full action cancels exactly, as do any bulk residual terms with zero conditional mean at the walls. One only needs the projected fluctuation of the true residual, not its full absolute size or an unnormalized partition density comparison. Combined with (55.1), sufficient total defect-amplitude increment is sum of these integrals (without extra factors). Unlike the old signed RMC-01 error this may be a stronger, different hypothesis; no implication in either direction is asserted without a valid comparison.

### Actual original half-action score and finite thermal readout

At each t with symmetric split write R_t=r_t(W,Z_-)+r_t(W,Z_+). Given both walls, Z_-,Z_+ are iid under this construction. This includes the genuine ordinary Wilson circle for symmetric changes of plaquette couplings; split wall plaquettes half to each side. Let U_± be the two real half scores. Then
    Var(E[R_t|W])
      = 4 Cov(U_-,U_+)
      = Var(U_-+U_+) - E[(U_--U_+)²].
Derive by conditional independence and equality of conditional means. This is not the erroneous one-wall iid assertion on a periodic circle. The population covariance is nonnegative; signed sample cross cost must not be clipped. It supplies a concrete measure of wall sensitivity to a residual from the SAME original or legitimate interpolating path. Covariance of the two halves can be very small and noisy. No uniform error guarantee.

### Interior complete-score controls and legal exact local payments

For any actual conditional divergence of an interior tangent field V that fixes both raw walls and hence W, write S_V=-div_(mu_t) V (normalized density relative to product Haar). Conditional integration by parts gives E_t[S_V|W]=0. Therefore
    Var(E_t[R_t|W]) <= E_t|R_t-E_t R_t-S_V|².
Use arbitrary frozen finite linear combinations of valid interior fields; optimize the signed residual quadratic Gram with training/validation separation. At fixed cutoff with strictly positive smooth conditional density on compact product of interior group factors, their conditional mean-zero L² space is the closure of such divergences: orthogonality to every interior derivative means a function is constant on the connected interior product for a.e. fixed wall, by testing against wall-localized coefficients and interior smooth fields. Equivalently use conditional elliptic solvability plus density. No uniform elliptic bound follows. Hence if using the full field closure the infimum residual equals the projected variance, not an estimate that deletes its remaining part.

There is a second exact control requiring no derivative of fields. Let Q_j be the true conditional expectation fixing W and all but a selected group of interior variables. P_W Q_j=P_W. Set f0=R_t-E_t R_t, f_j=Q_j f_(j-1). Then
    Var(E_t[R_t|W]) <= ||f_m||²
      =||f0||² - sum_(j=1)^m ||(I-Q_j) f_(j-1)||².
This telescopes exactly for noncommuting projections. Do not apply all colour variance subtractions to the same f0 and assume they are orthogonal. The identity is a rigorous finite upper without knowing the mixing rate; an efficient evaluation of iterated conditional means remains necessary. A stationary pinned kernel polynomial as in PINNED-KRYLOV gives an alternative upper, not free convergence.

For a genuine Wilson interpolation at the same lattice geometry with time-reflected plaquette couplings, R_t=sum_p dot(beta_p) ReTr(U_p)/2. For one independent interior conflict colour, fix every other original variable. No plaquette touches two selected links, and hence the conditional measure is product of tilted Haar SU(2) single links exp(h_e·U_e), with the actual staples h_e. The residual R_t, restricted to those variables, is a constant plus sum_e eta_e·U_e (quaternion conjugation is real linear). Consequently
    ||(I-Q_color) f0||²
        = E_t sum_e eta_e^T Cov_(h_e)(U_e) eta_e.
This is an exact original-action local payment in the projected Fisher budget, for arbitrary actual exterior and couplings. Covariance of the tilted quaternion follows by differentiating its single-link partition function. It is positive, calculable via earlier exact single-link moment tools, and can be subtracted only once (or use sequential projections). In the actual symmetric Wilson circle the same controls can be applied separately within each half to the half scores, preserving the true cross covariance after conditioning on both walls. For a lifted fine/coarse interpolation with nonlocal effective factors, this simple linear conditional formula does NOT necessarily hold; use the actual conditional law or establish a legal auxiliary representation first.

This is the proposed concentrated analytical attack: construct a reference half-path interpolation at true matched scale, use actual interior controls to eliminate residual bulk fluctuations, and bound the remaining integrated wall Fisher length summably. A uniform bound on local defect occupancy or a total unprojected variance times volume does not suffice. No such summable residual is proved here.

## Countercontrols and concrete archive arithmetic

- Exact positive binary kernels, coarse factor tensor an omitted hidden factor: choose hidden singular values a=(1-t²)/(1+t²), b=2t/(1+t²) with t<sqrt(2)-1. Its 2x2 normalized kernel has entries (a±b)/2, positive and PSD. The coarse two-wall marginal is EXACTLY unchanged when multiplying by this hidden factor. A pure coarse spectrum can conceal hidden ratio b²/a²=0.907029... at t=2/5 and full purity 0.501188... . As t approaches sqrt(2)-1, the hidden excitation ratio tends to 1. This falsifies any inference from coarse normalized laws alone. It is not a Wilson example.
- Independent copies of a fixed massive finite model have purity q_single^n ->0 at fixed b while their largest nonvacuum-to-vacuum eigenvalue ratio stays constant. This rejects uniform high global purity at fixed physical time across expanding physical volume even for systems with a gap. Use fixed matched reference geometry plus independently justified expansion (e.g. CORNER-PURITY), not a false thermodynamic purity requirement.
- From actual archived zero-mode-strip MEASURE.md at 7b6558105da05c056bff754ca4f0b37ba556dd24 (ordinary physical trace), inherited bounds S_n<=r^floor(n/h) z^(n mod h), with (h,r,z)=(8,.420,.898) for 4³ and (6,.256,.797) for 6³ at beta=2.299188. Therefore q_n>=1/(1+S_n)^2. Exact rational arithmetic at n=48 gives 0.9891116679 (4³) and 0.9999631075 (6³); n=24 gives 0.8668027308 and 0.9914650904 respectively. These use the SAME inherited nominal working trace event with its stated whole-chain/equilibrium/thermal assumptions and insufficient round-trip labels, not a new independent measurement. They are long-time fixed-small-spatial-box checks, emphatically NOT the matched staggered-corner seed (N,(2N)^3) required for expansion. Do not infer a physical reference geometry or a new uniform bound.

The actual check.mjs run passed 4881 rational/integer assertions: positive kernels and exact square-root probability, swap purity, conditional row affinity, lift and singular-value/defect perturbation, likelihood factorization (the log chain rule is analytic), exact two-arm and marginal score arithmetic, conditional projection telescopes, inherited fixed-box trace arithmetic and negative controls. No RG comparison actually computed, no new Wilson chain or independent analytic cold review or Lean. Check count is provenance, not a physical progress metric.
