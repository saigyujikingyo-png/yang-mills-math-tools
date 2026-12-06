# ETD-08: ten obstacle-triggered retrieval and reattack cycles; ultraviolet obstruction and an entropy-priced physical bridge gate

2026-12-06. Base 15292b34e8eb039e0c0a5b41ccbfdfa1ac7eefe9. User requested at least ten genuine outer ETD cycles in this active turn. Target P1-PHYSICAL-BRIDGE-RATE: actual SU2 relative odd/even bridge contraction at a fixed positive physical reoriented time, not another improvement of a tiny strong-coupling bare beta. Read live state; no intervening branch update at start. Ten actual source-retrieval/reattack events below, with original mathematical derivations or a specific obstruction. No independent external-model session, private model trace, Lean replay, production Wilson sample, or physical mass gap. Distinguish primary-source statements inspected, methodological inspiration and our own proof. No claim of novelty relative to the full literature.

## Common convention

Direction 2 is reoriented time, 0 and 3 center insertions, static temporal-twist backgrounds k1,k3 kept separately with their actual weights. T=MKM is positive Wilson physical transfer, commute with C0,C3. T_±=T P0+ P3±; T_±^n=T^n P0+ P3±. K_+ and all its powers are positive pointwise; signed kernel absolute value <= its matching even kernel. At fixed geometry the positive ground psi of T lies in the even sectors, lambda_+ actual top. P is full Perron Markov transfer, pi=psi² dU with psi normalized in probability Haar. For an n-step block define Q=P^n P0+ P3+ and S=P^n P0+ P3-. They are self-adjoint, PSD, Q Markov, |S(x,y)|<=Q(x,y). The kernel measures and densities below are with respect to the same pi unless stated. All physical claims require n a -> a fixed positive thickness, with all needed backgrounds paid. One reoriented electric sector is not the full neutral/charged spectrum.

## R1: conditional holonomy mixing replaces microscopic finite-energy alignment

Obstacle: ETD07 GF3 gives an exponentially degenerating good-frame lower bound eta=e^-18 beta Vs delta^(2K). Optimizing constants without analyzing actual Wilson link geometry does not address scaling.

Retrieval and distill: Chatterjee, A probabilistic mechanism for quark confinement, https://arxiv.org/abs/2006.16229v5 (abstract and relevant indexed Lemma 12.3 extract on independent links of a straight side; DOI 10.1007/s00220-021-04086-y); Simon–Yaffe DOI 10.1016/0370-2693(82)90815-2; Hornik–Grun, Amos-type bounds for modified Bessel ratios, https://pmc.ncbi.nlm.nih.gov/articles/PMC4047631/ (ratio comparison); SU2 heatbath https://computoergosum.com/en/principia/yang-mills/5-07-monte-carlo.html (conditional staple distribution). The perimeter estimate does not give confinement or the required transfer gap. Extract the exact link conditioning, then use every representation, rather than only a trace observable.

Reattack THM1. In any actual original finite Wilson path/bridge (also a positive mixture of prescribed twists), fix the labels and condition on all links except the links of one straight periodic winding line of length L>=2 in an internal transverse slice. Each plaquette contains at most one such selected link. Hence the links are conditionally independent tilted Haar SU2, each a translate of f_r(u)=exp(r Re u)/Z4(r), r in [0,6 beta]. For twists their staple signs enter the field, not the bound. No independence of different neighboring lines is assumed.

In d-dimensional irreducible SU2 representation, Fourier coefficient of f_r is k_d(r)I, k_d=I_d(r)/I1(r). Monotonicity in order for positive integer orders follows from the positive integral for I_n(r)/r^n and its derivative: I_(n+1)/I_n equals the tilted mean of t in [-1,1] with weight (1-t²)^(n-1/2) exp(rt), hence in (0,1). The ratio A=I2/I1 satisfies A'=1-A²-3A/r, A~r/4 near zero. At a first equality with r/(1+r) its derivative is strictly below the derivative of that upper comparison function. Thus k_d(r)<=r/(1+r)<=q=6 beta/(1+6 beta) for d>=2 (r=0 by limit). A spherical cap of radius (1+r)^-1/2 has Haar mass >=1/[6pi(1+r)^(3/2)] from sin theta>=theta/2, with exponent >=r-1/2. Consequently ||f_r||_2²<=||f_r||_infty<=6pi e^(1/2)(1+r)^(3/2).

For the product H of the independent translated links, the Peter–Weyl inversion series for its density p has nonconstant part bounded in absolute value by sum_(d>=2) d² prod_i k_d(r_i). Cauchy–Schwarz on two factors (Parseval) and uniform q on remaining factors give the absolutely convergent bound

  ||p-1||_infty <= eps_L := 6pi e^(1/2)(1+6 beta)^(3/2) q^(L-2).

Works with inverse/oriented links and arbitrary staple directions (central factors commute; Fourier norms suffice). All quantities conditional on actual complement, uniformly. For any finite number M of DISJOINT straight lines (even neighboring lines may share a plaquette), the per-line uniform density comparison survives conditioning only on other holonomies and the frozen exterior. Disintegrate successively: joint density relative to product Haar lies in [(1-eps_L)^M,(1+eps_L)^M] when eps_L<1. This does NOT assume simultaneous independent links between distinct lines. Valid also after averaging over allowed twists, and for internal slices of fixed endpoint bridges. For ground stationary paths use finite periodic paths followed by the fixed-geometry large reoriented period limit via the actual unique Perron ground state.

If L asymp a^-1, beta=O(log(1/a)), eps_L decays faster than any power of a. This is a bare-line ultraviolet statement, not an assumed theorem on the actual continuum running trajectory. The estimate is also related to a perimeter suppression in Abelian models; it is not a non-Abelian mass mechanism.

## R2: use actual holonomy distribution to refute typical low microscopic frame cost

Obstacle from R1: Haar-random thin holonomies suggest frozen microscopic SO4 exchanges may be incompatible even under actual Gibbs weights; need prove rather than infer from a few adversarial configurations.

Retrieval: Bandeira–Singer–Spielman, A Cheeger Inequality for the Graph Connection Laplacian, https://arxiv.org/abs/1204.3873 (synchronization/frustration, not an actual Wilson estimate). Reuse SF4 winding trace telescoping and SF2 symmetric Jensen. Distill a lower bound valid even for a convex mixture of orthogonal maps.

Reattack THM2. For two neighboring interior slices A,B, consider actual SF1 edge transports R_e in SO4 and target sign tau_e odd around the direction-3 cycle. For any (even skeleton-dependent) collection Q_x in O4, let U_e=Q_x^T R_e Q_y. Along a simple winding cycle gamma of length L=N3, orthogonal telescoping gives sum_e ||U_e-tau_e R_e||_F >= 2|tr H_R|/sqrt(4), hence sum squared >=(tr H_R)^2/L. For any probability mixture of such Q maps, M_e=E U_e, put O_e=tau_e R_e. The exact identity

  ||M_e-O_e||op >= [4-tr(O_e^T M_e)]/4 = E||U_e-O_e||_F²/8

uses orthogonality before averaging. Thus sum_gamma ||M_e-O_e||op >= (tr H_R)^2/(8L) = 2 (Re H_A)^2 (Re H_B)^2/L, by the SO4 left/right trace identity. This applies to one/two-sided phase maps and symmetric convex mixtures; no assumption of optimal rounding or chosen axis.

There are M=N0 N1 disjoint 3-winding lines on these slices. Haar probability |Re H|>=1/2 is 2/3-sqrt(3)/(2pi)>1/3. For eps_L<=1/4, conditional on all other links outside each line this event has probability >=1/4. Thus conditioned on all other PAIR labels, each pair across the two interior slices has conditional probability >=1/16 that both real parts have absolute value >=1/2 (successive conditioning, no independence). For G the count of such pairs, E[2^-G]<=(1-1/32)^M by removing each factor conditionally. Therefore

  Pr(G<M/32)<= exp[-(1-log 2)M/32].

On the complement event, any such averaged microscopic SF cost satisfies

  C_sym=beta sum_e ||M_e-tau_e R_e||op >= beta M/(256 L).

At fixed positive physical periods, M~a^-2 and L~a^-1, beta~log(1/a), this diverges. This is a rigorous obstruction for the *absolute pointwise frame defect budget* under the ACTUAL even path/bridge law with adjacent internal slices; not a lower bound on F, actual ratio, or true minimal relative entropy of a nonlinear change of variables. It does not refute coarse frames, signed cancellation, or state-weighted costs. This is more than failure to optimize GF3's conservative probability lower bound.

## R3: actual fast odd-observation subspace

Obstacle: frame defect diverges, but thin holonomy mixing might directly give an odd source contraction. Need a source-relative result, not just small bounded correlation.

Retrieval: OpenAI Family 119 Sharp binary-information contraction, https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Sharp-binary-information-contraction-on-the-discrete-cube-September-24-2026 ; public scope https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/119.md ; reopened reserve.tex common-output section (blob 8f226cb3fcfdfbe5dda316d617dbaf192cd43ff5). Method: condition on common data, distinguish actual mean from removed information, use L²-relative comparison. No independent-cube theorem imported.

Reattack THM3. Let Y on a slice contain all raw transverse (0,1) links X and all M direction-3 thin winding holonomies H, based at z=0. C3 leaves X and flips all H. Any physical odd f=f(X,H) has zero product-Haar mean in H at fixed X (choose equivariant representatives a.e.; all densities positive). Condition on X and all links outside those direction-3 lines, including an earlier neighboring slice. By THM1 the joint conditional H density satisfies l=(1-eps)^M<=p<=u=(1+eps)^M. Let D=max(1-l,u-1). Then conditional |E f|<=D (int f² dHaar^M)^(1/2)<=D/l^(1/2) (E_actual f²)^(1/2). Jensen conditioning back to earlier slice and stationarity gives

  ||P f||_(L²(pi)) <= D/sqrt(l) ||f||_(L²(pi)).

Use the actual unprojected stationary Perron path in each static background, not P+ applied to an odd f (which would trivially vanish). Restrict to C0-even if required. If Q_Y denotes conditional expectation to this raw equivariant observable subspace in L²(pi), then on odd sources ||P Q_Y||<=D/sqrt(l). Self-adjointness gives the same for Q_Y P. An odd eigenstate of eigenvalue lambda>0 has ||Q_Y f||<=D/(lambda sqrt(l))||f||. Thus any slow odd state is almost invisible to raw-line observations at fine spacing. This is actual UV subspace screening, not full-sector contraction.

## R4: gauge reconstruction shows why the raw projection cannot cover slow charged sources

Obstacle from R3: need a uniform coverage/approximation bound for the raw Y; otherwise a source may live entirely in its complement.

Retrieval: Balaban, Averaging operations for lattice gauge theories, DOI 10.1007/BF01211042 (abstract: regular analytic averaging on specified field configurations); Dimock, Covariant axial gauge, https://arxiv.org/abs/1410.2798 (abelian version, not a 4D SU2 RG theorem); Luscher–Weisz, https://arxiv.org/abs/1101.0963 (perturbative gradient-flow renormalization, not a nonperturbative bridge estimate). Distill the distinction between raw path products and gauge-transported retained links.

Reattack. On each longitudinal chain, let g_(x,z) be product of U3 from base z=0 to z. Transform by g, so nonwrap direction3 links become I and wrap link H_x. Transverse links become dressed X'_(x,z,i)=g_(x,z) X_(x,z,i) g_(x+i,z)^-1. This exact forest gauge chart (up to residual basepoint gauges) is complete: reconstructed slice has exactly H and X'. Changing variables recursively along each open chain is product Haar preserving with the tree gauge variables separately integrated. THM1 cannot be conditioned on X' as though these were the frozen raw transverse links: they depend on the removed fine path increments.

Concrete counterexample on two parallel length-2 chains, all transverse links I. First configuration all longitudinal links I. Second has U3 on one chain (A,A^-1), A a unit quaternion with Re A=3/5, other chain (I,I). Both have identical H=I and raw X. A detour winding loop goes one step along first chain, transverse to second, wraps along second and returns transversely. Its half-trace is 1 vs 3/5 and flips sign under C3. These are actual gauge-invariant observables; variation persists in neighborhoods of the fibers in product-Haar coordinates (strictly positive actual density), not just an accidental exceptional point. Thus raw Y is not sufficient for the odd physical Hilbert space. No mass-gap inference from THM3. A faithful coarse map requires dressed/smeared data plus a paid spectral omission. This identifies the actual information lost rather than trying to fix an invalid single-line criterion.

## R5: new exact longitudinal-layer factorization of the FULL marked bridge

Obstacle: raw projection not complete; microscopic frame cost fails. Seek an exact transformation of full kernels rather than another sufficient statistic.

Retrieval: de Forcrand–von Smekal twist Fourier and relocation https://arxiv.org/abs/hep-lat/0107018v2 ; Kovacs–Tomboulis vortex free energy https://arxiv.org/abs/hep-lat/0002004 ; reuse CB1/PW common skeleton. Distill moving a cut by a gauge center coboundary, but now at FIXED endpoints, and use conditional layer separation.

Reattack LF1. On n-step reoriented cylinder with fixed endpoint slices A,B, apply a top endpoint center flip independently to ALL direction3 links based at each longitudinal coordinate j=0,...,N3-1, with bits s_j. Any two s of same parity differ by a center gauge transformation at the top slice: choose periodic site signs (-1)^r_j with r_j+r_(j+1)=s_j+s'_j. It fixes top transverse links and transforms the last temporal links, which are integrated with invariant Haar. Magnetic endpoint weights invariant. Therefore the full T^n(A,B^s) depends only on sum s mod2. Include original C0 even average as bit k at top endpoint, compatible because centers commute. Keep each of the four static backgrounds separately.

Freeze all NON-direction3 links of the cylinder (including time links), and k. Every plaquette involving direction3 uses exactly two direction3 links in the SAME longitudinal layer j. No interaction joins private direction3 links of different layers after conditioning. Fixed endpoints in each layer, private interior direction3 links integrated exactly. Boundary spatial terms have two flipped links and thus unchanged; assign them once. Write Z_j(s_j|X,k)>0 for local layer weight. Under the common positive skeleton law proportional to the exterior weight times prod_j (Z_j(0)+Z_j(1)), with original uniform k, define b_j=(Z_j(0)-Z_j(1))/(Z_j(0)+Z_j(1)). Sum all 2^N3 allocations with and without their parity character. By endpoint gauge equivalence and conditional factorization the ratio is EXACTLY

  b_n(A,B)=T_-^n(A,B)/T_+^n(A,B)
          = E_actual_common(X,k|A,B) prod_(j=0)^(N3-1) b_j(X,k).

Works for n>=1, actual Wilson half-magnetic endpoints, any periods>=2. No artificial independent blocks, no factorization of fully annealed probabilities. Ground transform cancels in this ratio. This is a second amplification direction complementary to ETD07 MT1's product over reoriented time steps. A single sign mean may vanish because of gauge, but the whole product is the physical ratio.

## R6: conditional layer-to-layer boundary connectivity, not an old area count

Obstacle from LF1: each layer still a three-dimensional gauged S3 pair system on (0,1,2) with strong boundary fields and arbitrary frozen transports. Need an explicit local conditional suppression target without full frame alignment.

Retrieval: Edwards–Sokal graph representation, contemporary even-subgraph review https://doi.org/10.1007/s00220-025-05297-3 (HTML section 2.1.2); existing CB-Z2 rank comparison and ETD07 cycle deletion. Distill wired boundary signs as two distinguished graph vertices.

Reattack LF2. For fixed X,k, write private layer spins u=(-1)^sigma q, and fixed endpoint spins as lifts with top common sign s. All interactions are pair couplings a_e times binary sign products, a_e=J_e q_x^T R_e q_y, |a_e|<=J_e; endpoint signs on same boundary cancel. Merge bottom boundary sign into vertex l fixed +, top into vertex r with uniform sign s. Drop constant self-loop factors, keep distinct edges. At fixed q, average internal bits and s; active graph mass is the unfrustrated rank law w_p(B)2^-rank incidence_B times the decreasing compatibility event. Removing the fixed bottom column does not change row rank. The target sign is forced iff active graph connects l and r (if disconnected flip top component; if connected relative sign fixed). Its conditional mean is a signed connection probability. FKG comparison on the UNFRUSTRATED rank law gives absolute b_j(q)<=unfrustrated Ising correlation <sigma_l sigma_r> at couplings |a_e|. Fixing bottom+ with top summed is equivalent to zero-field correlation by simultaneous global flip.

In its high-temperature expansion with v_e=tanh |a_e|, numerator is odd at l,r and even elsewhere; each support contains a simple path l→r. Delete that path injectively into the even supports, price prod_path v_e; sum over paths. Thus

  |b_j| <= E_(q|X,k,common) min(1,sum_(gamma:l→r simple) prod_(e in gamma) tanh |a_e|).

Using conditional independence of private layer variables ONLY given X,k, insert this into LF1 as a product of actual conditional factors or a common-law expectation of their product. If all J_e<=J and n time steps, any path length>=n; from bottom at most N0N1 choices of first temporal edge, then at most 5 per interior step, stopping at first top hit. For 5 tanh J<1, uniform path bound N0N1*tanh J*(5 tanh J)^(n-1)/(1-5 tanh J). This illustrates a finite strong-coupling consequence only; not a new certified beta target. At high beta, using J=beta yields no useful bound. Need actual conditioned *amplitude joint moments*, signed cancellation or marked physical block law. No inference from bare-loop randomization to layer disorder sufficient to prove this. This gate has simpler graph boundary paths than original closed surface counting and preserves the full bridge.

## R7: soft killing removes the requirement of good every endpoint

Obstacle: LF2 and coarse good-event estimates may be available only in an actual average, not uniformly over endpoints. An arbitrary slow source could concentrate where conditional b_n is high.

Retrieval: Aldous–Fill, Reversible Markov Chains and Random Walks on Graphs, Sec 3.6.5/Theorem 3.33, https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch3.S6.html (killed chain variational exit bound); reuse GCCR actual-source accounting. Distill a sub-Markov absolute kernel but keep its relative stationary law.

Reattack SK1. With Q,S as common convention, let R have kernel |S|, k(x)=1-R1(x) in [0,1], kappa=int k dpi. For any norm-one odd f, h=|f| is even and gauge-invariant; ||S|| bounded by supremum of <h,Rh>, h>=0. Let d=1-<h,Rh>. R nonnegative symmetric sub-Markov, not necessarily PSD; its Dirichlet decomposition gives d>=int k h², and because h>=0 and R<=Q, d>=<h,(I-Q)h>. Suppose actual even centered gap of Q is >=gamma>0. Then d>=gamma Var(h). With a=int h, a sqrt(kappa)<=||sqrt(k) h||2+||sqrt(k)(h-a)||2<=sqrt d + sqrt(d/gamma). Norm 1=a²+Var h gives

  ||S|| <= 1 - gamma kappa/[kappa+(1+sqrt(gamma))²].

No uniform endpoint good event or independent slow-source assumption. kappa is under the actual stationary even pair law, not an independently sampled finite-box Wilson law. This uses even-gap input still open, so seek a localized alternative.

## R8: rare-source localization by actual local even heat trace

Obstacle: no uniform even gap yet. Mean loss alone is insufficient. Explicit admissible Markov control: pi=(1-eps,eps), Q=(1-eps)I+eps Pi (Pi averaging under pi), S has only S_BB=(1-eps)Q_BB on rare second state. S is reversible PSD, |S|<=Q; full center-equivariant P((i,s),(j,t))=(Q_ij+s t S_ij)/2 is a strictly positive reversible PSD Markov kernel. Then kappa=1-O(eps), ||S||->1. So strong average killing is not enough.

Retrieval: PSD integral-kernel/Mercer and local heat trace, https://academic.oup.com/ptep/article/2024/10/103A01/7778272 (Theorem 1.1 and positive trace context); OpenAI Family 093 subgaussian log-concave LSI scope https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/A-dimension-free-logarithmic-Sobolev-inequality-for-subgaussian-log-concave-measures-September-23-2026 ; its global assumptions are NOT supplied for Wilson. Distill localized smoothing instead of global gap. Reuse AIRY actual thermal normalization.

Reattack SK2. Set G={k>=eta}, B=G^c invariant, 0<eta<=1. Assume for some integer m>=1 actual ||1_B Q^m 1_B||<=1-zeta, 0<zeta<=1. For h as before h_G,h_B, ||h_G||²<=d/eta. Since PSD Q, 0<=I-Q^m<=m(I-Q) and <=I. Thus

 sqrt(zeta)||h_B|| <= ||(I-Q^m)^(1/2)h_B||
 <= sqrt(m d)+||h_G|| <= sqrt(d)(sqrt m+eta^-1/2).

Add both squared norms; conclude

  ||S|| <= 1 - [eta^-1+zeta^-1(sqrt m+eta^-1/2)^2]^-1.

For finite original Wilson kernels Q^m PSD trace class (or choose m sufficiently large; even powers have HS factorization), with continuous positive ground transform, multiplication by 1_B gives positive compression. Hence
 ||1_B Q^m1_B||<=Tr(1_B Q^m1_B)= H_m pi_therm,m(B),
 H_m=Tr Q^m=Tr T_+^(nm)/lambda_+^(nm).
Here pi_therm,m is actual normalized diagonal T_+^(nm)(x,x) dU, not pi. The trace equality for even m follows directly from HS factorization; other m use positive spectral/diagonal trace formula. With u_m=Tr Q^(2m)/(Tr Q^m)^2 we have u_m<=1/H_m, so a certified purity lower bound u0 gives H_m<=1/u0. Alternative if actual ||Q^m||_(2→p)<=C_p, Holder gives compression <=C_p pi(B)^(1/2-1/p), p>2; no such uniform bound assumed. SK2 is a concrete physical-scale odd gate which needs localized even trace and bad mass instead of full neutral gap. The localized heat-trace hypothesis remains unpaid; it cannot be replaced by Haar or an unweighted configuration histogram.

## R9: exchange entropy rather than pointwise frame-action bound

Obstacle: actual marked coarse good-event probability not yet established, and R2 proves the microscopic absolute frame cost diverges. Could a measure transport still have small signed *mean* relative cost, without uniformly small action defects?

Retrieval: Bretagnolle–Huber Hellinger/KL comparison (search result https://centipedia.org/articles/bretagnolle-huber-inequality, elementary proof reproduced below, primary context Canonne's note); prior PW3 rejection identity; OpenAI 119 entropy reserve (source read as above); Anthropic FLT proof dependency and explicit trusted scopes, https://www.anthropic.com/research/formalizing-fermats-last-theorem and pinned README https://github.com/anthropics/fermats-last-theorem/blob/6e837e75355538c7f80bab5b956861e86c4eacc2/README.md (methodology only). Distill cost of likelihood in the actual common law, not worst pointwise difference.

Reattack EE1. At fixed bridge endpoints let mu be actual positive common law with sign s=(-1)^m, E_mu s=b_n. If a measurable bijective exchange J flips s, nu=J_*mu, then |b_n|<=TV(mu,nu) (test by s). Put A=int sqrt(dmu dnu). Cauchy-Schwarz gives TV²<=1-A², Jensen gives A>=exp[-D_KL(mu||nu)/2]. Hence

  |b_n|² <= 1-exp(-D_KL(mu||J_*mu)),
  1-|b_n| >= .5 exp(-D_KL(mu||J_*mu)).

Also binary data processing gives D>=2 b_n artanh b_n. For genuine Haar-preserving involution on common path with weight w, delta=log w(Jx)/w(x). For more general maps include RN/Jacobian explicitly. Let mu_t proportional to mu exp(t delta). Because log E_mu exp(delta)=0,

  D_KL(mu||nu)=-E_mu delta
             = int_0^1 (1-t) Var_(mu_t)(delta) dt.

This follows by Taylor's formula for log moment generating function; finite compact bounded density ratios sufficient, otherwise require integrability. Unlike pointwise absolute defect estimates, this pays a signed relative action or integrated variance under actual tilted common laws, potentially allowing large rare costs and cancellation of common scalar terms. Example of limitation of sup: paired rare mass of order 1/L with log ratio L keeps entropy cost bounded while sup grows. It does not demonstrate such cost is bounded for actual Wilson. The need for a valid non-Abelian path exchange and uniform entropy estimate is still open. A coarse comparison not requiring an explicit fine-space bijection is the next attack.

## R10: balanced marked reference + entropy price + local heat trace

Obstacle from R9: finding a fine path Haar exchange with bounded entropy may be as hard as old frame problem. Need an exact adapter from an actual *coarse* marked reference and a relative RG residual; no independent normalization for signs.

Retrieval: chain rule for KL on common variables (e.g. https://androma.org/theorems/6731, elementary disintegration below); reopened OpenAI Family 215 O4 exact regulator comparison, https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/build/sections/05-rg.tex (blob 819fe3df6b26778646ec7daa3d083e653274b0fa, normalization/winding records; 2D model not direct input); Google Aletheia https://deepmind.google/blog/accelerating-mathematical-and-scientific-discovery-with-gemini-deep-think/ (actual public workflow), and AlphaEvolve verifier https://github.com/google-deepmind/alphaevolve/blob/c42694909d50f92cb01c2d50916f022b1c7e74d1/omega/verification.ipynb (blob 9a92e03e46fab92dbd289c77598cc086990e4784, reopened require_same_marginals code enforcing exact common marginal constraints; not reexecuted matrix-multiplication verification). Distill marked reference matching with correct KL direction, same endpoints/common conditioning and actual residual variance.

Reattack EB1 (reference entropy). For actual common conditional block law nu_xy or its exact pushforward retaining binary sign s, find reference hat nu_xy on SAME variables and endpoints with exactly balanced sign. If D(x,y)=D_KL(hat nu_xy||nu_xy), binary data processing gives

  D(x,y) >= -.5 log(1-b_n(x,y)^2),
  |b_n|² <=1-e^(-2D),   1-|b_n|>=.5 e^(-2D).

For approximate reference sign probabilities both >=p_*>0, applying KL to either sign gives min nu(s) >= exp[-(D+log 2)/p_*]; use exact symmetric bound when available. A reference chosen merely to normalize each sign independently without paying KL is not a certificate. Indeed minimizing KL over all sign-balanced references with actual conditional distributions within signs gives exactly -.5 log(1-b²), so the adapter alone is not a physical estimate.

Concrete LF1 balanced reference construction. In the actual extended allocation path law at endpoints (after top gauge-equivalent allocations, sign = (-1)^sum s_j), condition on genuine exterior X,k; layer signs independent with probabilities (1+b_j)/2. Choose j*(X,k) minimizing log cosh(F_j/2), F_j=log Z_j(0)/Z_j(1). Keep skeleton marginal EXACTLY, replace only that chosen sign by a uniform bit, keep all other signs and each layer interior conditional on its sign exactly as in actual law. Then parity is balanced conditional on skeleton and chain rule gives
  D(hat nu||nu)=E_actual_skeleton min_j log cosh(F_j/2).
This is a bona fide reference (measurable tie rule) with correct common boundary law; can push allocations to canonical parity via endpoint center gauge transformation. It requires only a bounded actual average of the cheapest layer cost, not small cost at all boundaries or all layers. No bound on this average at physical refinement is proved. Pure beta or pointwise microscopic cut cost still not sufficient.

EB2 (multiscale relative ledger). On a shared history of coarse/fine marked variables (same endpoints, labels, support with needed absolute continuity), let actual and reference conditional kernels at level j satisfy actual = reference exp(R_j)/E_reference exp(R_j), with R_j full LOG-DENSITY residual including any label-dependent scalars. By chain rule
  D(hat P||P)=D(hat P_initial||P_initial)+sum_j E_hatP D(hat K_j||K_j).
Each conditional divergence equals log E_hatK exp(R_j)-E_hatK R_j
= int_0^1 (1-t) Var_(hatK_t) R_j dt.
This is exact and removes common constants. Need actual joint lift/history, not summing arbitrary marginal errors at independently normalized scales. Data processing transfers the budget to retained sign/bridge variables. No assumption that RG automatically provides this decomposition or that the residual variances are summable. This is a narrower target for HARMONIC-RG/relative determinant and marked polymer estimates: prove a bounded total *relative entropy*, not tiny absolute error for each full density. One needs an explicitly balanced reference with actual endpoint and phase matching.

EB3 (physical gate combining R8 with R10). For the real Q=P+^n let D_x=int Q(x,dy) D(x,y). From EB1 and Jensen, k(x)=1-int |b_n| Q >= .5 exp(-2 D_x). Suppose at fixed physical n a, for some m independent of refinement we can prove actual
  H_m<=H_*<infty, E_(pi_therm,m) D_x <=K_*<infty.
For any threshold d0>H_* K_* set B={D_x>d0}, eta=.5 e^(-2d0), zeta=1-H_* K_*/d0>0. Thermal Markov inequality and SK2 give the uniform charged-sector norm
  ||P^n P0+P3-|| <= 1 - [eta^-1 + (sqrt m+eta^-1/2)^2/zeta]^-1 <1.
This does not assume the full even gap, only an actual finite excitation trace/thermal bad-region budget. d0=2H_* K_*+1 is one explicit choice. Physical consequence conditional on n a ->tau and these bounds uniformly, E_odd>=-log(q)/tau, in this reoriented charged sector. To return to original neutral twisted purity or full physical mass gap still need required backgrounds/finite-volume trace control, neutral gap, spatial extension, continuum matching. Bound may be conservative but independent of fine lattice dimension IF inputs paid. No actual proof of H_*,K_* for weak SU2 in this round.

Alternative reflected two-block route (when entropy error genuinely small): on actual reflected even pair law omega(dx dy) proportional to [T_+^n(x,y)]² dU², the exact HS ratio is
 ||S||² <= Tr(S²)= H_2 E_omega b_n² <= H_2 (1-exp(-2 E_omega D)).
This uses H_2=Tr Q² and no stationarity substitution; it is compatible with prior sector-weight purity criterion, not claimed independent mass theorem. Useful acceptance if E_omega D < -.5 log(1-1/H_2) for H_2>1. For H_2=1 any finite error works; infinite H_2 not allowed. Source weights must be the reflected even pair law, not ordinary Wilson samples.

## Outcome and hard limits

Ten actual linked retrieval/reattack events recorded. R1–4 remove a false hope: microscopic line randomization is real, but raw frame absolute budgets fail and raw observables omit possible slow odd sources. R5–6 give a different exact positive marked bridge decomposition along longitudinal layers. R7–8 convert actual good-event information into a relative spectral bound and pay rare sources via local even heat trace. R9–10 move the remaining physical question to a sign-balanced reference and a finite common-law entropy ledger, with a concrete conditional layer reference construction. No new strong-coupling certificate pursued. No assertion of independent novelty or that a necessary input has been proved by an equivalent formulation. All new proofs self-derived drafts, pending independent review. Public source sweeps included three labs and primary math; some lab entries are methodological only, not new source theorems. Exact finite controls and floating diagnostics in ETD08-CHECK-RECORD.md; original local script and stdout in downloadable archive. Next gate ETD09/P1-MARKED-ENTROPY-LEDGER: prove finite H_* and actual uniform thermal-weighted marked bridge entropy cost K_* (or alternative LF2 screening) at fixed physical scale. Target sign-dependent residual covariance with relative RG, and cheapest physical longitudinal layer. Do not return to microscopic absolute frame optimization without resolving THM2. Full P1/P2/P3 mass-gap chain remains OPEN.
