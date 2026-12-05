# COL-57–59 — actual conditional collar localization, compensated interior Fisher cost, and nested thin-path obstruction

Date 2026-12-05 UTC. Parent 21757139cb339be2ef8cfff20323962d7ec2a728. Read back COL-54–56, COL-06, COL-11, COL-18 and RMC-01 at their pinned commits. PR #1 is now at 1657ff6ed7930b481686f04544f68eac311197c8 (04:37 UTC update), not the old 72a2d180 head: its reported strong-coupling tensor control is distinct from the present RG question; weak-coupling physical collective estimates remain open. Read the new PR body and INTEGRATION.md; not a new cold audit of its proof. The present derivation uses ordinary untwisted finite periodic SU(2) Wilson law, actual temporal links and the gauge-projected physical two-wall law of COL-54. No new production, matched reference corner seed, full RG convergence or uniform physical mass gap. No claim of worldwide priority.

## COL-57 — Localize direct endpoint dependence for a whole legal spatial colour

Let time circle have 2ell steps, walls at 0 and ell, with ell>=2. Each lattice extent at least four where necessary to avoid coincident plaquettes. In this section X,Y are complete RAW spatial walls, including their gauge orientations. The raw joint law is the pullback of the physical orbit two-wall law in COL-54: integrate actual temporal links in each half, obtaining a separately gauge-invariant physical kernel, and multiply the two reversed half weights. Thus Hellinger and mutual information of the complete raw joint and product of its marginals agree with the orbit versions, via their pullback densities. When deleting links one uses actual raw coordinate disintegration and, if needed, its induced gauge-orbit map. Do not use an unprojected thermal transfer or falsely independent single-wall arms.

Choose a spatial conflict-independent set I (M active spatial links; no two different links share a spatial plaquette), active at every time. Freeze E, ALL temporal links and all spatial links outside I at every time. The actual conditional law of the selected variables is a product of M cyclic one-dimensional chains. In a given chain q_j in S³ has time-dependent linear spatial field exp(h_j·q_j); temporal bonds are k_j(x,y)=exp(beta_j x·O_j y), with O_j an orthogonal quaternion map induced by the fixed actual temporal links. This statement also holds for nonnegative inhomogeneous Wilson plaquette couplings. Spatial fields may be arbitrary; the bound below uses only 0<=beta_j<=B on time bonds. At B=0 independence is exact. Otherwise set theta=tanh B.

### Relative contraction of positive messages

For p_x(dy) proportional to k_j(x,y) times any common positive base measure, the log likelihood ratio between rows x,x' has oscillation at most 4B. The secant bound for a likelihood with ratio range M0/m0<=exp(4B) gives TV<=tanh B. Interpolate between two positive input messages via f_t=g exp(t log(f/g)). Differentiating the logarithm of the output gives an expectation of log(f/g) in a row tilt, so
    osc log(K_j f/K_j g) <= theta osc log(f/g).
A common multiplication by a spatial field does not change oscillation. On the first strictly positive bond, even input measures supported at different fixed endpoints give log ratio oscillation <=4B: each output ratio over a pair of output arguments is a convex mixture of kernel cross ratios in [exp(-4B),exp(4B)]. The same estimate holds for arbitrary positive input measures after normalization, by bounding every cross ratio. Therefore after R bonds with common fields the log ratio oscillation is <=d_R=4B theta^(R-1). The result applies in either time direction because reversed kernels have the same cross-ratio bound. Dividing the two output densities by their integrals places their pointwise ratio in [exp(-d_R),exp(d_R)]. This rederives COL-06 and does not invoke a four-dimensional mixing assumption.

### Two true half paths with local collar reference

Choose integer R>=2 with 2R<ell. Condition E. For each column and each half of the circle, form its positive kernel K_h(x,y) by integrating only the interior active column variables. Allocate half the endpoint spatial fields to each of the two halves. Reversing one half if needed orders both kernels from X to Y; their exterior fields and time transports may differ, and no equality between their individual kernels is assumed under E. The exact conditional density of (x,y) is proportional to K_+(x,y) K_-(x,y).

In half h define L_h(x) as the free-end marginal at x of the R-bond left collar chain, normalized in x, and R_h(y) analogously at the right collar. Use the actual common factors on the collar, integrate the artificial far endpoint with Haar, with the corresponding onsite field. Any farther endpoint message may be replaced by the free-end choice using the previous R-bond comparison. For the separately normalized half joint P_h=K_h/integral K_h, this gives
    exp(-d_R) <= P_h(x|y)/L_h(x) <= exp(d_R),
    exp(-d_R) <= P_h(y|x)/R_h(y) <= exp(d_R).
Averaging the second comparison over x preserves it for P_h(y). Thus
    exp(-2d_R) <= P_h(x,y)/(L_h(x) R_h(y)) <= exp(2d_R).
Multiply both half comparisons and normalize. The product of L_+ and L_- is individually normalized to k_left(x); similarly k_right(y). The full conditional endpoint pair ratio to k_left k_right is bounded by exp(±8d_R). Multiplying the M independent columns gives
    exp(-eps_R) <= p(X_I,Y_I|E) /
             [k_L(X_I|E_L) k_R(Y_I|E_R)] <= exp(eps_R),
    eps_R=32 B M theta^(R-1).                         (57.1)
E_L,E_R include the relevant fixed time links and exterior spatial links in the two R-step collars, on BOTH sides of each wall. Wall fields are counted once across the halves; the reference uses the same split. The kernels are gauge-equivariant under the original gauge transformations on those retained labels, because all removed integrations and artificial free-end Haar measures are invariant. No fixed identity gauge anchors are needed. E_L and E_R disjoint in time when 2R<ell. The global exterior law is not changed, and no independent-colour theorem is asserted for the effective action after one such integration.

### Hidden information now lives in the exterior collars

Write X=(C,U), Y=(D,V), C,D the actual complementary wall links, U,V the active wall links; let L=(C,E_L), R'=(D,E_R) with each coordinate counted once. They are actual labels in the same original law. Since the reference k_L,k_R depend only on L,R', averaging (57.1) over the missing middle exterior leaves the same ratio bound for the conditional joint law of U,V given L,R'. In this conditional comparison the true p and the product reference are both normalized. If a density ratio lies in [exp(-eps),exp(eps)], convexity of r log r and its secant with E r=1 give
    D_KL(p||q) <= eps tanh(eps/2) <= eps²/2.
All relative entropy identities below are interpreted using nonnegative conditional divergences if needed (the finite positive raw law has finite densities relative to product Haar).

Construct a reference joint law with the actual p(C,D), independent collars drawn from the respective p(L|C), p(R'|D), and then independent U,V from k_L,k_R. Its output marginal at X,Y is the product-fibre lift of the actual p(C,D) using possibly different one-wall conditionals from the true ones. KL of the true enlarged law of L,R',U,V relative to this reference is
    I(L;R')-I(C;D)
      + E D_KL(p(U,V|L,R')||k_L k_R).
Data processing to X,Y bounds the KL of their output laws by this quantity. Among all separate conditional lifts of the same p(C,D), the actual one-wall conditional marginals minimize that KL; the difference from any other lift is the sum of two nonnegative conditional marginal KLs, by the chain rule. The optimum equals I(X;Y)-I(C;D). Hence
    I(X;Y)-I(C;D) <= I(L;R')-I(C;D) + eps_R²/2.       (57.2)
This is a genuine upper of the lost wall information, conditional on the actual exterior law, not just a bound on a conditional correlation given E. It retains mediated collective information explicitly. If C,D are further functions of the complement wall links, include the complete complement in L,R' and the same reference argument applies (output the complement as part of X,Y). The map must not read removed active variables. For a comparison with a true coarse p_c on those labels, use COL-55's actual-marginal lift and chain rule:
    e_k² <= D_KL(bar p_f||p_c) + I(L;R')-I(C;D) + eps_R²/2.    (57.3)
The reference base and lift must be legal for that actual coarse physical Hilbert space. Deleting one colour produces a subgraph, not automatically the prescribed isotropic coarse Wilson lattice. If one retains the original raw walls but compares orbit maps, the full two-wall MI is the same as the orbit MI by the pullback identity, and data processing through invariant coarse labels is still legitimate.

The remaining collar information is not bounded by (57.1): a positive finite latent model with correlated collars L,R' and noisy conditionally independent copies U,V has zero direct conditional error but nonzero I(U;V), even when the retained labels C,D are independent. For fair binary collars of correlation lambda and symmetric flip probability e, U,V have correlation lambda(1-2e)^2 and TV from independence |lambda|(1-2e)^2/2. This is not a Wilson counterexample; it rules out discarding the mediated term or assuming all fine hidden information has been paid.

## COL-58 — Explicit deep residual elimination and its actual cost

### Local reference integral, with true frozen temporal transport

Consider a differentiable Wilson-local plaquette coupling interpolation with log weight sum_p beta_p(t) tau(U_p), tau=ReTr/2. All active temporal couplings are in [0,B]. Let R_t be the derivative of the log unnormalized path weight. Select R_t^{I,bulk}=sum_p dot(beta_p)(t) tau(U_p) over only plaquettes touching I and whose active-variable time support (one time for spatial plaquettes, two adjacent times for temporal plaquettes) lies at least R bonds from both true walls along its half. With E fixed, each such plaquette is a bounded function on one column of the active block of one/two times, all other arguments known. Choose a window with R bonds of padding on each side of that block. Use the actual fields and transports within it; its two artificial far endpoints are integrated freely under the local chain law. Write m_p^free(E) for the resulting conditional mean of tau(U_p).

For any two choices of endpoints at the ends of this window, the marginal distribution of the central one/two-time block has likelihood ratio in [exp(-eta_R),exp(eta_R)], eta_R=8B theta^(R-1). Indeed the left and right messages have log ratio oscillations <=d_R each; their product with the common central factors gives osc<=2d_R, and normalizing gives the stated ratio. The actual full-column conditional block law given the true walls is a mixture over the artificial endpoints, as is the free window law. The uniform ratio comparison therefore holds between these two mixtures. TV<=tanh(eta_R/2) and |tau|<=1 give difference of the means <=2 tanh(eta_R/2)<=eta_R.

Define the actual computable (in ideal real arithmetic) exterior counterterm
    C_t(E)=sum_p dot(beta_p)(t) m_p^free(E),
    A_t=sum_p |dot(beta_p)(t)|.
The sum uses only deep affected plaquettes. Each summand reads the true exterior within the specified time window, not the entire boundary histories. It is gauge-invariant as a function of E under the original gauge transformations because the defining local integrals and plaquette traces are gauge invariant. Uniformly for every E and all active wall values,
    |E[R_t^{I,bulk}|E,X_I,Y_I]-C_t(E)| <= eta_R A_t.    (58.1)
Conditional expectation onto the actual walls W=(X,Y) (or their orbits) preserves this bound. In the original interpolation, write R_t=R_t^{I,bulk}+R_t^rest, and use centered L² and variance<=eta_R² A_t² for a variable in [-eta_R A_t,eta_R A_t]. Then
    sqrt(Var_t(E_t[R_t|W]))
      <= eta_R A_t
       + sqrt(Var_t(E_t[R_t^rest+C_t|W])).               (58.2)
The first term is now explicitly paid, uniformly over frozen fields. The second is the actual induced exterior score plus all unpaid terms (including wall-near terms); it must not be dropped.

### A real compensated deformation, not the actual coarse Wilson endpoint

If only these deep I-touching couplings change, add to the interpolating log action the explicit exterior term -int_0^t C_u(E) du. Although the resulting global action is not Wilson-local in general, its active-colour conditional law is exactly the same Wilson chain law (counterterm is E-measurable). Its total log-weight derivative is R_t^{I,bulk}-C_t. The projected Fisher-Rao length from COL-56 for this compensated path is bounded by
    e_direct <= (1/2) int_0^1 eta_R A_t dt.              (58.3)
A stronger relative marginal statement: with E and active wall variables fixed, differentiate the log of the actual conditional interior partition integral, including the counterterm. Its derivative is the left side before absolute value in (58.1). Integrating gives log unnormalized marginal ratio bounded by +/-int eta_R A_t; normalization doubles that bound. Thus this explicit bulk deformation preserves the original two-wall law up to the stated small distance even after integrating the entire exterior, **provided the exterior counterterm is included**. Intermediate actions need not be positive transfer operators; (58.3) compares their positive probability laws. It may be used in a physical spectral comparison only with appropriately matched endpoint laws. No claim that this compensated action equals the actual prescribed coarse action. Additional changing terms must be charged as R_t^rest in (58.2). If multiple colours are eliminated, the induced effective action may break conditional independence for the next colour; do not reuse the chain estimate without proving its hypotheses.

For example, one may turn off the time bonds of the selected colour at a deep slice using the compensated deformation. The associated active conditional chains are cut; the induced exterior counterterm still carries the collective physics. This is not a global time cut of the Wilson transfer. The old COL-06 positive Taylor/Haar recursion can evaluate the one-dimensional integrals in these actual bounded fields with a prescribed relative error at fixed finite geometry; no new continuous interval implementation has been executed.

### Physical-scale summability for the paid direct part only

Assume a nested geometrically refining matched reference family a_k down to zero with beta(t,a)<=B(a)<=c log(1/a)+O(1) uniformly over the chosen local interpolation, c<1/2; this asymptotic matching is a hypothesis, not inferred from the current fixed-beta data. Choose 2c<gamma<1 and R=ceil(a^-gamma); for fixed positive physical half time ell a, 2R<ell eventually. Since 1-tanh B>=exp(-2B),
    theta^(R-1) <= exp[-(R-1) exp(-2B)]
                <= exp[-c1 a^(-(gamma-2c))]
for a sufficiently small and a positive constant c1. The window has vanishing physical thickness aR. If M and int A_t are at most polynomial in a^-1 (as for a polynomial number of actual plaquettes and bounded total coupling changes), the collar error eps_R, direct information eps_R²/2 and direct Fisher length in (58.3) are smaller than every fixed power of a, hence summable along geometric refinement. The conventional leading SU(2) beta/log(1/a)=11/(3pi²) is below 1/2, but correct matching and the interpolation bound must be independently established. At accessible coarse cutoffs the conservative R may not fit in the half path; no practical-cost guarantee. Neither I(L;R')-I(C;D) nor the remaining score in (58.2) is paid by this asymptotic. This is not a uniform bound on the full COL-56 Fisher integral.

## COL-59 — Actual Wilson obstruction: nested bare straight-path maps cannot give summable two-wall Hellinger transport

This negative result removes one previously proposed RG choice, not the mass-gap claim. It is on the genuine original Wilson probability, not the abstract mediated binary model above. Use an ordinary periodic spatial cubic family with dyadic nested fine spacing a_n=a_0/2^n, spatial length in lattice units L_n=2^n L_0, and temporal period 2ell_n with ell_n=2^n ell_0 (all sufficiently large, L_0>=4). Physical geometry fixed; beta_n tends to infinity and beta_n=O(log(1/a_n)). Let p_n be its actual physical two-wall orbit law. Adjacent maps C_k replace each coarse link by the product along its two aligned straight fine links and discard other coordinates. They are gauge equivariant and send product link Haar, hence orbit Haar base, to the corresponding coarse base. Their composition C_{K:n} sends every fixed reference coarse edge to a bare straight path of length b=2^(n-K). No smearing or operator renormalization occurs in this definition. The following applies to any proposed fine lifts with pushforward equal to p_k; the separate product-fibre lifts of COL-55 are a special case.

### 59a. Full two-wall pushforward through a long bare path tends to Haar

At any fixed K and n>=K+2 select the b-2 internal fine edges on EACH coarse straight path (remove first and last edges). Distinct paths have no shared selected edge, and the union is conflict-free on a wall: parallel paths on different lines have transverse separation at least b; collinear selected edges do not share a plaquette; perpendicular paths can meet only at coarse vertices and the internal selected edges have no such common endpoints. Choose this same selection on both opposite walls. Because ell_n>=2 the two selections share no temporal plaquette either. Fix ALL other original spacetime links, including every actual temporal link. Selected spatial links are independently tilted Haar on S³ with fields of norm r<=6 beta_n (four spatial and two temporal staples).

We give a conservative independent rederivation of the one-link contraction used in COL-11/18. Rotate any tilted density to f_r(q) proportional to exp(r Re q). By SU(2) characters and the positive modified Bessel integral/recurrence (DLMF 10.29,10.32), its normalized convolution multipliers on representation degree j are I_(j+1)(r)/I_1(r). Each consecutive ratio I_(m+1)/I_m is the expectation of t in density proportional to exp(rt)(1-t²)^(m-1/2) on [-1,1] (differentiate r^(-m) I_m). It is in [0,1] for r>=0. Thus every nontrivial multiplier is bounded by u(r)=I_2(r)/I_1(r)=E_f Re q. The r=0 case is exactly Haar. Integration by parts on the unit S³ gives
    3u = r E(1-(Re q)^2) <= r(1-u²).
For u<=1/2, 1-u²>=3/4; otherwise it is >=3/(2r). Both imply 1-u²>=3/[4(1+r)]. Hence a centered Haar L² convolution cap
    s_beta=sqrt(1-3/[4(1+6 beta)])<1
holds for all such tilted links. Left/right translations or orientation reversal preserve this cap.

The density's L² norm is bounded by C_beta=sqrt(24) exp(1/4)(1+6 beta)^(3/4): the angular cap theta<=1/sqrt(1+r)<=1 has Haar probability >=theta³/24, using density (2/pi)sin² theta and sin theta>=theta/2. On this cap r(1-Re q)<=1/2, so the normalized sup density relative to Haar is <=24 exp(1/2)(1+r)^(3/2). Take its square root. For one path with k=b-2 selected edges, convolve their independent tilted densities interspersed with the fixed intervening link products (Haar isometries). The centered L² density difference from Haar is at most C_beta s_beta^(k-1). Thus TV<=C_beta s_beta^(b-3)/2. All coarse path products on the two walls are conditionally independent given the actual frozen variables; the selected paths have disjoint private reservoirs. There are M_K=3 L_K³ paths per wall. Product TV and integration of the SAME actual exterior distribution give
    TV((C_{K:n} x C_{K:n})_* p_n, m_K tensor m_K)
          <= M_K C_(beta_n) s_(beta_n)^(b-3).            (59.1)
The comparison can first be made on raw link products and pushed to orbit labels by data processing. m_K is the coarse probability orbit-Haar base, NOT the true coarse Wilson marginal. For fixed K, M_K finite and b grows exponentially in n-K while beta_n=O(n); the RHS tends to zero. Use Hellinger root distance <=sqrt(2 TV) to obtain convergence also in the root distance. This is a distribution-level extension of COL-18's reservoir effect to both actual thermal walls at once. It does not require a physical gap, small-field dominance or fine-state uniformity. The Haar approximation is for the composition of thin maps to fixed K, not a claim about one dyadic step b=2.

### 59b. True coarse two-wall law is far from its Haar base at large beta

Use normalized Wilson-defect partition weight exp(-beta Q), Q=sum_p(1-tau(U_p))>=0; multiplying by a constant does not change probabilities. On a periodic four-dimensional lattice with V sites, there are 4V links and 6V plaquettes. For beta>=1, restrict every link to angle <=beta^(-1/2) from identity. Haar mass per link >=beta^(-3/2)/24. The chord triangle inequality for unit quaternion products gives each plaquette defect <=8/beta. Thus
    log Z_def(beta) >= -V(48+4 log 24+6 log beta).
Also log Z_def(beta/2)<=0; convexity and differentiation give
    (beta/2) E_beta Q <= log Z_def(beta/2)-log Z_def(beta).
There are V translation-equivalent plaquettes of each orientation, and all defects nonnegative. Consequently any single specified plaquette obeys
    E_beta(1-tau(U_p)) <= D_beta:=2(48+4 log 24+6 log beta)/beta.
This is a coarse volume-independent original-law estimate, not a physical mass bound. It applies to a spatial plaquette of the actual coarse wall in p_K.

Under product orbit Haar base m_K tensor m_K, a nondegenerate elementary spatial plaquette product has Haar law (independent raw links; the trace is gauge invariant). The Haar probability of 1-tau<=u for 0<u<=1 is at most u^(3/2), by the S³ real-coordinate density (2/pi)sqrt(1-t²). Let A be this near-identity event in the first wall. Under p_K its complement has probability <=D_(beta_K)/u by Markov. Cauchy on A and its complement gives affinity between p_K and m_K tensor m_K at most
    u^(3/4)+sqrt(D_(beta_K)/u).
For D_beta<1 choose u=D_beta^(2/5). Then the affinity is at most 2 D_beta^(3/10). With root distance d(p,q)=||sqrt p-sqrt q||_2,
    d(p_K,m_K tensor m_K) >= sqrt(max(0,2-4 D_(beta_K)^(3/10)))
                                 -> sqrt(2) as K->infinity.      (59.2)
The constant is loose; only the limit is important. A genuine matched corner family has exactly this ordinary raw plaquette concentration regardless of whether its physical purity is high. No assumption about q in COL-54 is used.

### 59c. Contradiction with any summable error tail for these nested maps

Suppose for each adjacent refinement there is a probability lift q_k on the fine two-wall space with (C_k x C_k)_*q_k=p_k, and errors e_k=d(p_(k+1),q_k). In particular use the isometric product-fibre lift of COL-55 if desired, with any choice of conditional marginal factors. Hellinger distance contracts under measurable pushforward by conditional Cauchy--Schwarz on the fibers. Hence
    d((C_k x C_k)_*p_(k+1),p_k)<=e_k.
By triangle inequality and contraction of the previous compositions,
    d((C_{K:n} x C_{K:n})_*p_n,p_K) <= sum_(k=K)^(n-1)e_k.
Take n->infinity with K fixed, using (59.1):
    sum_(k>=K)e_k >= d(p_K,m_K tensor m_K).
By (59.2), the RHS tends to sqrt(2) as K->infinity, while the tails of a convergent nonnegative series must tend to zero. CONTRADICTION.

Therefore for nested bare straight-link maps on this actual ordinary weak-coupling dyadic Wilson family, **no sequence of normalized lifts with those exact coarse marginals has summable two-wall root distances**. In particular the full COL-56 Fisher length cannot be summable for any legitimate interpolations realizing these lifts, since each e_k is at most half its length. This is not a limitation only of a chosen product conditional extension or of an inefficient estimator. It is a structural incompatibility of the raw nested observable map and the full normalized comparison. It is NOT a counterexample to the existence of a Yang-Mills mass gap, to RG with genuinely renormalized/thick variables or different normalizer-only comparisons, or to arbitrary nonnested maps. No claim about individual adjacent errors bounded away from zero; their sum is the obstruction. The exact dyadic geometry and beta hypotheses are explicit. General coarse maps that keep private thin reservoirs over arbitrarily long compositions may have similar obstructions but require their own geometric proof.

This directly redirects the previous plan. A candidate new map must pass at least a **multi-refinement coarse plaquette preservation test**: for fixed reference K, compare the pushforward of the true fine wall distribution through the actual composed maps to p_K on a bounded gauge invariant plaquette event. A summable distance tail would force this event difference small for all later n when K is large. For raw nested straight maps the exact above limit fails dramatically. Testing only adjacent maps, or their Haar base preservation, misses the obstruction. Thick gauge-covariant averages must establish their actual base pushforward (or valid change of base), nontrivial information retention, and cross-wall residual costs. Neither smoothing nor gradient flow is assumed to pay them. The scalar unnormalized RMC-01 route is still available and avoids this particular map requirement.

## Checks and honest scope

Actual check.mjs run: 44,070 exact rational/integer assertions passed. Covers finite inhomogeneous positive binary chains (including sign transports) with relative one-arm/half/circle collar factors, fixed-wall vs free-window block expectations, conditional likelihood chain arithmetic and mediated counterexamples; actual four-dimensional periodic plaquette incidence of both-wall private reservoirs and exact nested straight geometry at b=4,8, coarse L=3,4; finite group product controls, Cauchy pushforward arithmetic and elementary tilt cap. These are finite controls, not verification of the continuous chain contraction, Peter-Weyl identities, weak-coupling matching, or an independent analytic audit. No new Wilson production, no actual RG comparison or new corner seed, no Lean. Positive direct residual comparison (58.1–3) and negative actual-map result (59) are derived separately. Full physical collective response, remaining exterior-mediated score, actual alternative RG rate, continuum construction and phase/coverage remain open. Do not mistake the number of finite checks for a proof of the gap.
