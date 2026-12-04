# COL-30–32: Gaussian erasure, deletion curvature and gauge-core information

Date 2026-12-04 UTC. Fixed parent ee18eb92830e295ea9f9a25190a1da08c7e5d9f8, COL-21 Gaussian seam and COL-29 swap reserve. Actual finite ordinary Perron Wilson pair in the gauge-invariant physical subspace. This is a new sufficient route, not a proof of the original COL-23 uniform integral, the true full-horizontal Hessian estimate or the continuum gap. All statements are for finite graphs unless explicitly quantified. Complex sources follow by real and imaginary parts; quadratic forms may be polarized. No global priority claim.

## COL-30. A source-aligned erasure lower form

Let S=X+Y on n links, each S_e in the closed radius-2 ball of R^4, U_t=sqrt(t) S+G. w=w(X), f(S)=E[w|S], ell=E Var(w|S), d=<w,(I-P)w>. COL-21: X,Y are conditionally IID given U_beta and V_w(beta)=d. COL-29: ell>=d/2. The conditional law of U_t given the full source depends only on S. All norms use the original stationary pair, not an arbitrary raw thermal seam.

**Single-channel lemma, including arbitrary conditioning priors.** For any Markov channel K with pairwise total-variation diameter delta, any input law pi, and centered scalar h in L2(pi),
    Var(E[h|output]) <= delta Var(h).
Proof: compose K with the posterior kernel B from output to input. The resulting input Markov operator T is self-adjoint positive, with <h,Th>=||E[h|output]||². TV diameter of T is <=delta. For bounded mean-zero h, osc(T^k h)<=delta^k osc(h), so ||T^k h||_2<=delta^k osc(h). The spectral theorem gives support of its spectral measure in [0,delta] (otherwise a positive mass above delta contradicts the bound as k grows). Density of bounded centered h extends the inequality. If a posterior kernel is specified only almost everywhere, choose any probability-valued extension; for Gaussian channels all input outputs are absolutely continuous with respect to the mixture. This argument also applies to the radial channels below.

For equal-covariance Gaussians of mean difference m, TV=2 Phi(|m|/2)-1, by the hyperplane likelihood test. Hence with diameter 4,
    eps(t)=2 Phi(-2 sqrt(t)),
    E Var(h(S_e)|U_e) >= eps(t) Var(h(S_e)).
More generally if h is a hidden source, condition on S_e first. A Bernoulli oracle revealing S_e with probability 1-eps and otherwise a flag independent of source has precisely the dominating explained variance. Condition on all remaining noisy/oracle observations and replace one coordinate at a time. The single edge noise is conditionally independent of those observations and the source given S_e. This works for arbitrarily correlated S, not just product priors. No independent posterior assumption.

Let A be the revealed set, each edge independently retained with probability 1-eps, Q_A=E[.|S_A], Q_S=E[.|S]. Define
    D_w(eps)=E_A ||f-Q_A f||²
             = E_A(||Q_S w||²-||Q_A w||²).
The projection on S_A is identified with its pullback to S. Then
    V_w(t)>=ell+D_w(eps(t)).
At t=beta the reserve gives 2D_w(eps(beta))<=d. In particular the matrix version is the actual operator comparison
    0 <= 2 Q_S^*(I-E_A Q_A)Q_S <= I-P.
It is stronger than just comparison with I-P². The central marginal, full S conditionals and masks must be those of the true pair.

Mills asymptotic eps(beta)~exp(-2beta)/sqrt(2 pi beta). On the separately matched conventional SU(2) scaling beta/log(1/a)->11/(3 pi²), eps=a^(22/(3 pi²)+o(1)), so the erasure price alone has exponent below 1. This is not a uniform state-relative lower bound. A sufficient target is D_w(eps(beta))>=c a ||w||². For any unit actual state in H<=E the exact upper bound is D_w(eps(beta))<=aE/2. Do not impose a scale-independent susceptibility if it would reject all finite-energy states, including massive ones.

Sharp exponent check in the class of arbitrary bounded signals: equally likely S=±2e1, h=±1. Exact posterior variance is exp(-2t) int phi(u)/cosh(2sqrt(t)u) du. Substitution v=2sqrt(t)u and dominated convergence gives asymptotic pi exp(-2t)/(2sqrt(2 pi t)); hence the exponential rate 2 cannot be improved uniformly in that class. This is not a Wilson counterexample.

## COL-31. Random-deletion curvature and non-redundancy

Write G_A=||Q_A f||², G_E=||f||², with A subset of the n links. D(e)=sum_A (1-e)^|A| e^(n-|A|)(G_E-G_A), a Bernstein polynomial. Nested conditional projections give G_{A+i}-G_A=||Q_{A+i}f-Q_A f||² >=0. Differentiate the independent mask:
    D'(e)=sum_i E_A [G_{A+i}-G_A], A in E minus i with retention q=1-e.
    D''(e)=sum_{i!=j} E_B [G_{B+i}+G_{B+j}-G_B-G_{B+i+j}],
          B in E minus i,j with the same q.
These are exact signed increments. The second is the redundancy curvature, not a positive sum. If D(1)>0, D'(e)>0 on (0,1) by the first formula and at least one nonzero nested increment.

Fix B,i,j. Center conditionally on S_B and restrict to H=range Q_{B+i+j} minus range Q_B. Let u=(Q_{B+i+j}-Q_B)f. Projections p_i,p_j onto the two single-coordinate subspaces in H satisfy ||p_i+p_j||<=1+rho_ij(B), if rho bounds the conditional maximal correlation between S_i and S_j given S_B (essential supremum over the observed values). Proof: the map (x,y)->x+y on the two subspaces has squared norm <=1+rho by |<x,y>|<=rho ||x||||y||; its adjoint product gives p_i+p_j. Consequently signed pair curvature R=||p_i u||²+||p_j u||²-||u||² is <=rho||u||². Let I_i=G_{B+i+j}-G_{B+j}, I_j=G_{B+i+j}-G_{B+i}. I_i+I_j=||u||²-R >=(1-rho)||u||². Thus
    R <= [rho/(1-rho)] (I_i+I_j).
If rho=1 this bound is vacuous. It must be conditional correlation, not unconditioned correlation or covariance of a selected dictionary. A weaker same-source bound on R with the same right hand side is also sufficient.

Assume for all A and i outside A the row budget
    sum_{j in A} rho_ij(A minus j)/(1-rho_ij(A minus j)) <= Lambda.
Summing the signed curvature inequality over ordered pairs, and replacing B by A=B+j, costs exactly 1/q:
    D''(e) <= 2 Lambda/(1-e) D'(e).
For 0<e<=r<1, integrate the logarithmic derivative for u in (0,e), s in (e,r):
    D'(s)<=(1-r)^(-2 Lambda)D'(u).
Integrating u and s gives
    D(e) >= (e/r) (1-r)^(2 Lambda) D(r).
Constant f is trivial. The result applies on the complete mother Gram if the row bound is common, by applying it to each fixed coefficient vector. Do not infer Loewner control from only diagonals.

Source-aligned weaker finite-interval criterion: set B_w(e,r)=int_(e/2)^r max(0,D''/D') du for nonconstant f. Then D'(s)<=exp(B_w)D'(u) for u in [e/2,e], s in [e,r]. Integrate:
    D(r) <= D(e)[1+2(r-e)exp(B_w)/e],
    D(e) >= (e/(2r)) exp(-B_w) D(r).
This avoids imposing a uniform correlation bound down to zero deletion. It is an exact scalar sufficient interface, not a claim that actual Wilson curvature is bounded. All same-source quantifiers, and common bounds over coefficients if using a matrix, must be kept.

**Physical-scale calibration.** For common Lambda and r,
    d >= 2 eps(beta)/r * (1-r)^(2 Lambda) D(r).
It is sufficient that (1-r)^(2 Lambda) D_w(r)/r >= c a/eps(beta) ||w||². If Lambda is bounded and r fixed, the required scale is a^(1-22/(3 pi²)+o(1)). Conversely every genuine finite-energy unit state H<=E obeys D_w(r)<=r aE/[2 eps(beta)(1-r)^(2 Lambda)]. Thus a constant lower D_w(r) under bounded Lambda is generally too strong for a finite-mass continuum; do not use it as an uncalibrated target.

**Complete physical-time certificate.** Let W_N=P^N W (vacuum-orthogonal same mother source), G_N=W_N^*W_N. A uniform D_WN(eps)>=c a G_N yields W_N^* P W_N <= (1-2ca) G_N. For each frozen coefficient, spectral moments m_k=<w,P^k w> are log convex by Cauchy-Schwarz. The ratio m_(2N+1)/m_(2N) bounds all earlier ratios from above; hence m_k<=(1-2ca)^k m_0 for 0<=k<=2N+1. For normalized spectral measures, mu_a([0,E])<=exp[-(2c-E)a(2N+1)] if 2ca<1. Along a matched family with a(2N+1)->infinity this excludes E<2c in the limiting source spectrum; full physical spectrum still requires dense source coverage and matched continuum phase. No assumptions of commutation between deletion operator and P, no extrapolation past the certified horizon.

**Measurement interface.** D_w(e) is not variance of w conditional on a raw individual slice. Draw one mask and S_A from the original pair. Draw S,S' independently from its conditional full-sum law given S_A. Draw two independent conditional replicas of w(X) at S and two at S', with any valid coupling *within* a world and independence *between* worlds given S,S'. Then E[(w(X1)-w(X1'))*(w(X2)-w(X2'))]/2 (conjugate first factor for complex) equals D; symmetrize for a matrix. Same future-arm convention is required for actual P^N W, with independent conditional estimates and all thermal, conditional sampling and relative Gram errors paid. Conditional sums and exact radii are continuous: equality bins or approximate conditionals must have a proven bias budget. No new production sampling in this cycle. Direct D from difference of conditional variances can suffer cancellation, so this nested replica form is a useful independent protocol.

## COL-32. Radial and angular sparse reveal at early time

Let R_e=|S_e|, rho_e=|U_e|, Z4(x)=int_(S³) exp(x theta_1)dtheta with normalized Haar. Relative to a standard Gaussian's radius distribution, the radial density at fixed r is L_r(u)=exp(-tr²/2) Z4(sqrt(t)r|u|). Its exact replica kernel is
    int L_r L_s dgamma=Z4(t r s).
Indeed average independent Haar directions before the Gaussian integral. Z4(x)=sum_(k>=0) x^(2k)/(4^k k!(k+1)!). Thus
    int (L_r-L_s)² dgamma
      =sum_(k>=1) t^(2k)(r^(2k)-s^(2k))²/(4^k k!(k+1)!)
      <= Z4(4t)-1.
Since L_s>=exp(-2t), pairwise chi² <=exp(2t)(Z4(4t)-1). For an arbitrary prior mixture p, convexity of 1/x gives chi²(p_r||p)<=E_s chi²(p_r||p_s). Cauchy-Schwarz for a centered h in the numerator of its posterior then yields explained variance <=sup pairwise chi² times Var(h). Independently TV for radius outputs is <=2Phi(sqrt(t))-1 by data processing from Gaussian means on the same ray of length difference <=2. Combine these bounds and one-coordinate replacement from COL-30:
    q_rad(t)=min{1, 2Phi(sqrt(t))-1, exp(2t)(Z4(4t)-1)}
    q_rad(t)=2t²+O(t³) as t->0.
Full noisy radii are dominated in explained variance by an independent mask revealing exact R_e with probability q_rad. The signal law may be correlated. This controls only the radial output, not all information about a source measurable in R; angular cycles may encode radii too.

**Oracle radii and exact gauge-core pruning.** Condition on *all* R and use the single-edge Gaussian replacement with p(t)=min{2Phi(2sqrt(t))-1, exp(16t)-1,1}; the second term is the pairwise full Gaussian chi² bound. Thus p=O(t) near zero. Conditional on R, the joint (w,S) is gauge-invariant, and an observed leaf edge direction is Haar independent of w and the remaining observed edges conditional on R by the free gauge transformation at its leaf vertex. Repeatedly remove degree-one vertices. With core(A) the graph 2-core (edge set after leaf pruning),
    E[w|R,S_A]=E[w|R,S_core(A)].
Bridges joining two cycles can survive the 2-core and carry non-Abelian relative information; do not equate core with disjoint simple cycles. Zero signal radii cause no difficulty (the zero link is deterministic).
    E Var(w|R,U_t)>= E_A E Var(w|R,S_core(A)).
For E[w|R]=0 the entire explained variance of U_t is at most E_A||E[w|R,S_core(A)]||², with no volume multiplier in the comparison. Fixed plaquette reveal probability p^4=O(t^4), matching the finite angular onset scale of COL-28; total core response for actual correlated sources still needs control.

**No-oracle radii, exact two-stage Blackwell comparison.** To avoid assuming radial orthogonality, first generate actual noisy radii rho conditional on S. Given rho and S, each angular output has normalized density
    l_e(theta)=exp(sqrt(t) rho_e theta dot S_e)/Z4(sqrt(t)rho_e R_e)
relative to Haar on S³. Since R_e<=2, l_e>=exp(-4sqrt(t)rho_e)=1-b_e. Split l_e=(1-b_e)*1+b_e*k_e, where b_e=1-exp(-4sqrt(t)rho_e); k_e normalized, arbitrary at b_e=0. Select conditionally independent flags A_e with probabilities b_e, given rho only. Inactive output directions are uniform; active directions use residual density k_e.

Replace S by an independent simultaneous Haar gauge transform, preserving the original joint law with w and rho. Integrate the vertex gauges. At a degree-one vertex of the active graph, integrating its Haar gauge makes the active edge's residual angular density 1, regardless of its hidden radius; repeat. Conditional on rho,A, the averaged joint angular likelihood then depends only on S_core(A). Hence the real output can be simulated from (rho,A,S_core(A)) for the joint source experiment, and
    V_w(t)>=E Var(w|rho,A,S_core(A)).
Equivalently explained variance <=||E[w|rho]||² + E||E[w|rho,A,S_core(A)]-E[w|rho]||² for a centered source. First term has the radial mask bound above. Second term is an explicit source-aligned closed-core response including any radial information conveyed by angular cycles. Flags depend on rho, not independent unconditional masks. Do not apply the oracle p=O(t) to this no-oracle comparison.

Conditional on the complete hidden S and source, flags are independent after integrating noisy radii; E rho_e<=2+2sqrt(t) by the Gaussian second moment. Thus Pr(e in A|S,w)<=min(1,8sqrt(t)+8t)=b(t). For any specified k-edge support, Pr(all active|S,w)<=b(t)^k. These bounds remain valid under arbitrary normalized source-square tilt. On degree <=6 girth>=4 simple spatial graph, e in core requires a connected four-edge active set containing e. The line graph has degree <=10; selecting the next 3 edges from the growing connected set gives at most 10*20*30=6000 ordered possibilities, so Pr(e in core|S,w)<=min(1,6000 b(t)^4). This is only local occupancy (O(t²) with this coarser no-oracle construction), not a bound on conditional explained variance or a volume-uniform angular window. A tiny observed core can reveal a global redundant source. The sharper oracle comparison gives O(t^4) local occupancy under the same argument. No inference about actual late-state radial orthogonality is made.

## A gauge-invariant exact-seam obstruction

Stronger control than an unconstrained shared binary variable: consider m disjoint 4-cycles with Z2 link signs. Restrict each slice to configurations whose cycle fluxes are all the same H=±1; base weight uniform on this constrained set. The constraint and H are gauge invariant. Adjacent pair has weight exp(beta sum x_e y_e). It has the identical Gaussian seam factorization, positive reversible transfer on the allowed configurations, and uniform marginal by multiplication symmetry. It is *not* the SU(2) Wilson measure, since the shared flux constraint is nonlocal.

D_e=x_e y_e; cycle relative parity is H_X H_Y on every cycle. Write Z_±=sum_(d:prod d=±1) exp(beta sum d), p0=exp(4beta)/Z_+, pPlus=Z_+^m/(Z_+^m+Z_-^m). Then the actual gauge-invariant source w=H_X is normalized and has loss d=2(1-pPlus); Z_-/Z_+<1 for beta>0 so this is exponentially small in m. Given S_A, if any cycle is fully revealed with all four sums nonzero, H_X is known exactly. Otherwise flip both X,Y on one unrevealed or zero-sum edge in every cycle. This preserves all observations and all pair weights but flips H_X and H_Y, so E[H_X|S_A]=0. Therefore the squared conditional mean norm is pPlus[1-(1-p0)^k] where k is the number of fully revealed cycles. Taking masks,
    D(e)=pPlus{[1-p0(1-e)^4]^m-(1-p0)^m}.
For fixed e<1 and beta>0 this tends exponentially to zero despite exact gauge invariance, identical seam and positive transfer. Also (log D')'=(m-1)*4p0(1-e)^3/[1-p0(1-e)^4]-3/(1-e), showing genuine growing positive redundancy curvature at any fixed e in (0,1). This rules out deriving bounded deletion curvature solely from compact link range, exchange, gauge symmetry and Gaussian seam. It does not falsify the desired estimate for actual Wilson states. The full finite controls verify conditional means by enumerating allowed pairs and all masks for m=1,2.

## Remaining genuine Wilson gates

1. Prove same-source deletion curvature or a directly calibrated D(eps(beta)) bound for original Wilson late states, not an arbitrary signal prior. Full conditional sum variables integrate hidden difference fibres; conditioning on S_B does not trivially give spatial Markov locality. Percolation density under source-square tilt does not imply fraction of conditional variance. Derive actual redundancy bounds using the Wilson action/fibre scores or test the exact signed curvature with common complete Gram, same vacuum and time source.
2. Radial-only and no-oracle core response require source-relative estimates. Oracle radial orthogonality is not assumed. No new uniform M_E/M_full estimate or original COL-23 integral bound.
3. Matched a, volume, phase, source spectrum, and full physical coverage remain needed. Fixed-box certificates and scalar curvature controls are not a continuum proof.
4. Finite exact control suite is not an independent proof audit. No Wilson production chain or Lean run. The new proof interface is elementary and supplied above, not inferred from simulations.
