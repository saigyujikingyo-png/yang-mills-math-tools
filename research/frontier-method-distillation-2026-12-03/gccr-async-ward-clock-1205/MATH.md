# COL-87–89 — Fable counter-audit, an exact randomized precision clock with all-chaos local Ward payment, and sharper random anchors

2026-12-05 UTC (research round begun after the 23:36 Fable reply). Fixed parent 8a512931c5d644d083727c4e175f7b2c2f166088; PR #1 head 128b02f6eb548897ac61da12434bedba21ef8d37; Fable independent report 189a7a0fd10281102aae72adf588affe071018b5, https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7447700242. Read its AUDIT-COL63-64.md, especially sections 3, 5.2–5.5 and 7, CODEX-HANDOFF.md, ROUND-REVIEW.md, and the actual previous COL-63–65 and COL-84–86 inputs. This is an additive response. Fable reports 55 independent checks and 19 high-chaos checks, and byte-identical replays of 3034 and 10295 previous checks. Its report does not audit COL-81–86. We independently rederive the key new B/C formulas below, not the whole audit. No Fable invocation or new reply assumed. No original Wilson production, independent continuous proof audit of this packet, Lean, mass-gap claim, or continuum construction.

## 0. Exact physical setting

Use the ordinary SU(2) spatial torus, side lengths >=4, genuine stationary temporal-representative Perron pair X,Y with raw density proportional to phi(X) phi(Y) exp(beta sum_e X_e dot Y_e), phi=M psi positive and gauge invariant. Restrict physical P to centered invariant L²(pi). Let d(w)=<w,(I-P)w>. Set S_e=X_e+Y_e, |S_e|<=2. All auxiliary Gaussian noises are independent of the entire original path. U can be any real L² gauge-invariant variable on that path; complex variables are treated by summing real and imaginary estimates. For normalized centered physical w use W_+=(w(X)+w(Y))/2. The exact prior and terminal observation variance identities from COL-29/63 are
    Var(W_+)=1-d(w)/2,
    V_(W_+)(beta,...,beta)=d(w)/2.
At the terminal precision X,Y are iid given the observation, not given their sum. The earlier true label residual U_E is W_+ minus the gauge average of its original finite-slab label conditional mean, with ||U_E||²<=C_* d(w), C_*=3789/2, under the actual label theorem's hypotheses in PR 53b26a35 and COL-64. Keep U_L=W_+-U_E, and all cross terms. The new method will not replace U_E by an arbitrary free Gaussian polynomial.

## COL-87 — independent checks and a real posterior counterexample

### 87a. Re-derive the important parts of Fable Lemma B

For the three edge-disjoint F381.1 loops at v and any observed quaternion field q, let r_e=|q_e|, H_i their normalized ordered holonomies, g_i=(sum_(e in i) r_e^-2)^-1, w_i=sqrt(g_i) Im H_i, L_v=sum_i g_i(I-Ad H_i)*(I-Ad H_i), lambda_v=lambda_min L_v. The deterministic bound F_q=D_q*D_q >=(1/4) diag_v L_v is the original multiplicity-four loop telescope. It does not require bounded radii.

For W=sum_i w_i w_i^T, eigenvalues omega_1>=omega_2>=omega_3>=0, the exact quaternion identity gives L_v=4[(tr W)I-W], lambda_v=4(omega_2+omega_3). Choose i of maximum |w_i| and n_i=w_i/|w_i| on the nonnull support. Cauchy-Binet gives e_2(W)=sum_(j<k)|w_j cross w_k|² <= (omega_2+omega_3)tr W, tr W<=3|w_i|². Thus
    X_j+X_k <=3 lambda_v, X_j=g_j |(I-Ad H_j)n_i|², {j,k}={1,2,3}\{i}.    (87.1)
In particular the small-frame event is a union of three two-loop events.

For a unit quaternion with tilted Haar density exp(kappa m·q)/Z_4(kappa), the Hopf map q->Ad(q)a for fixed imaginary unit a has circle fibers. Its density relative to normalized S² Haar is I_0(kappa rho)/Z_4(kappa), rho<=1. Hence it is bounded by
    m_2(kappa)=I_0(kappa)/Z_4(kappa)=kappa I_0(kappa)/(2 I_1(kappa))
              =1+(kappa/2) I_2(kappa)/I_1(kappa)<=1+kappa/2.
Use the standard power series/recurrence I_0-I_2=2I_1/kappa and I_2/I_1=mean real coordinate of tilted S³ Haar <=1, with continuity at zero. A cap specified by squared chord distance b has Haar probability min(1,b/4).

For q_e~N(mu_e,I_4) conditional on S, with arbitrary means and independent edges, conditional on its radius r the direction is exactly tilted Haar with kappa=r|mu_e|. Multiplying by the radial Gaussian density gives
    E[m_2(r m) r^-2]
       = (1/2)e^-m²/2 int_0^infty r e^-r²/2 I_0(rm)dr=1/2, m=|mu_e|.
Indeed termwise I_0 series and the elementary Gaussian radial moments give exp(m²/2) for the integral. This is the Rice normalization in Fable's proof, with no large-mean assumption. Fix loop i and all radii, integrate the direction of an edge in j whose m_2(kappa_e) is smallest. The one-loop small event probability is at most
    (x/4) g_j^-1 min_e m_2(kappa_e) <= (x/4) sum_(e in j) m_2(kappa_e)/r_e².
Averaging the four radii gives P(X_j<=x|S,loop i)<=x/2. Given S and loop i, the two other loops remain independent. Their CDF bounds give P(X_j+X_k<=s)<=s²/8 by integrating (s-X_j)_+. Union at s=3u using (87.1) proves Fable B:
    P(lambda_v(q)<=u|S) <= min(1,(27/8)u²).             (87.2)
This independent derivation accepts B for the specified observed normalized field; no claim of new provenance or full independent proof audit. The exponent-two inverse moment threshold is sharp: restrict all finite Gaussian radii to a nonzero compact interval and take the other two loop axes within O(sqrt(u)) of a fixed nonzero first loop axis. Positive continuous densities on compact angular domains give a lower of order u² at fixed means. Thus one cannot use an L² moment of lambda^-1. Fable's simpler low-Hessian chaos price K(K-1)t^-2 N_t is correct by exact Gaussian derivative orthogonality. It is a different split from gradient c_low, and we do not mix the two. Its Proposition D concerns a true beta=0 prior with t>0, outside the physical interval t<=beta; it does not itself refute all-order payments on the physical interval.

### 87b. Reject the pointwise conjecture of Fable section 5.5 as stated

At the actual physical endpoint all precisions beta, observation z=0, the posterior density is proportional to
    phi(X)phi(Y) exp(beta X·Y - beta |X+Y|²/2)
     = const phi(X)phi(Y).
Thus X,Y are independent under normalized phi times product Haar. Phi is gauge invariant; the marginal of any individual oriented link on a nondegenerate torus is Haar, by independent gauge action at its endpoints. In particular, at this posterior,
    E S_e=0, Cov(S_e)=I_4/2.                            (87.3)
The full covariance also has vanishing off-diagonal link blocks on the stated ordinary nondegenerate torus by local center gauge signs (one endpoint distinguishes any two distinct unoriented links). The single block is sufficient. Therefore there cannot be a uniform C in the conjecture Cov(S|z)<=C/t for all z and t<=beta along beta->infinity. This is not a statement about the typical observation distribution.

For Fable's chi_4 choose a symmetric test matrix D equal to I_4/2 on one edge and zero otherwise (HS norm one). At this posterior s_z=0 and S_e=X_e+Y_e with independent Haar. Since E(X_e dot Y_e)=0, Var(X_e dot Y_e)=1/4,
    Var(S^T D S)=Var(|S_e|²/2)=1/4,
    chi_4(z=0,t=beta)>=1/4.                            (87.4)
The gauge-invariant source |S_e|²-2 also realizes a nonvanishing local Hessian ratio (Var=1, T_ee=I_4/4). Both proposed C/t and C/t² bounds with all-z and uniform-beta quantifiers are false. At fixed finite beta and cutoff the posterior moments are continuous in z because S is bounded and the likelihood smooth, and observation density is strictly positive on R^(4N). Thus a violation persists on an open positive-probability neighborhood, not merely a choice of conditional version on a null point. This does not refute a suitably source-weighted/averaged bound and does not refute proved Lemma C. Its time integration by parts is correct if its stated covariance premise holds. It redirects the next attack to actual observation averages rather than worst-z curvature.

## COL-88 — a complete endpoint-preserving random precision clock, local Hardy Ward estimate and all-order label-error price

### 88a. Local Gaussian Hardy, arbitrary variances and arbitrary means

At fixed positive vector tau=(tau_e), Z_e=tau_e S_e+B^e_(tau_e), independent Brownian channels. The full data are (tau,Z) with tau independent of the original path. At fixed tau define h=E[U|Z,tau], c=grad_z h, T=Hess_z h, C=Cov(S|Z,tau), R_l(tau)=E|c_l|², H_le(tau)=E||T_le||_HS². The expectation here is at fixed tau over the true hidden path and noise. Define V_U(tau)=E Var(U|Z,tau). Gauge invariance gives the exact Ward relation T D_z=D_c, since h is invariant and its gradient is equivariant. For positive numbers v_e, fixed at a given tau, put A=diag_e(v_e I_4), z'=A^-1/2 z, c'=A^1/2 c, T'=A^1/2 T A^1/2, C'=A^1/2 C A^1/2. These are the actual gradient/Hessian/covariance in the z' coordinate. In particular T' D_(z')=D_(c'). Conditional on S,tau, z'_e are independent Gaussians with arbitrary means and isotropic per-edge variances t'_e=tau_e/v_e. F_(z') is invertible almost surely at fixed finite volume (continuous positive Gaussian support and generic loop axes; equivalently use (87.1) and the two independent 2-plane constraints). Let Pi_(z')=D_(z')F_(z')^-1 D_(z')* be the true vertical projection in these coordinates. Then
    ||T' Pi_(z')||_HS² = ||D_(c') F_(z')^-1/2||_HS²
       <=12 sum_v lambda_v(z')^-1 sum_(l incident v)|c'_l|².       (88.1)
Here F381.1 inverse order and Tr[(D_b*D_b)_(vv)]=3 sum_(l incident v)|b_l|² give the factor 12.

The improvement over Hölder/chaos is a form bound. At a fixed vertex write the three loops with conductances/radii of z'. Use (87.1); in each of the two other loops choose its smallest radius edge e or f. The conductance satisfies 4g_j/r_e²>=1. When H_j=A_j U_e^+-1 B_j with other directions fixed, the chord square |a'-Ad(U_e^+-1)a|² is exactly 4 times the squared norm of an orthogonal projection of U_e onto a real 2-plane. To see this choose a fixed quaternion Q taking a to a'; for U_e rather than its inverse the expression becomes 4|Im(Q^-1 U_e) cross a|², and inversion is an orthogonal map. Thus
    X_j >= |Pi_E z'_e|², X_k >= |Pi_F z'_f|².
Here E,F are fixed given the other directions and loop i. They do not depend on z'_e,z'_f because the three loops are edge-disjoint. Dropping all selection conditions by summing over i and the 4x4 choices of e,f gives a valid pointwise upper
    lambda_v^-1 <= 3 sum_(48 choices) (|Pi_E z'_e|²+|Pi_F z'_f|²)^-1. (88.2)
The exceptional zero denominators have zero Gaussian probability. The sum is an upper, not disjoint events or a sharp inverse moment.

Conditional on S,tau, all other links and the perpendicular coordinates in the selected two links, the four coordinates x=(Pi_E z'_e,Pi_F z'_f) are independent Gaussian with arbitrary mean and covariance diag(t'_e I_2,t'_f I_2). For smooth compact supported b, the usual four-dimensional Hardy inequality has constant one:
    int |b|²/|x|² dgamma <= int |grad(b sqrt(gamma_density))|² dx
     = int (|grad b|² +(1/t'_e+1/t'_f)|b|²
              - (1/4) |Sigma^-1(x-m)|² |b|²) dgamma
     <= int |grad b|² dgamma +(1/t'_e+1/t'_f) int |b|² dgamma.   (88.3)
The equality is by integration by parts against the exact Gaussian. It holds for arbitrary mean m and extends by cutoff approximation and Fatou to H¹(dgamma), and componentwise to vector b. See classical Hardy inequality, e.g. https://www.ceremade.dauphine.fr/~dolbeaul/Lectures/files/Stgo2002-7.pdf p.2 (public indexed excerpt, not a new theorem from that paper). The shifted/anisotropic version is derived here. No assumption of independence of the source coefficient from the inverse frame.

Apply (88.3) to c'_l in (88.2). Each of twelve loop edges occurs as a chosen edge in eight of the 48 terms. Gradients in the 2-plane are bounded by the full edge gradient, namely T'_(le). Given fixed tau the resulting all-order bound is
    E[lambda_v^-1 |c'_l|²] <=24 sum_(e in three loops v) [
          v_l v_e H_le(tau)+(v_e/tau_e) v_l R_l(tau)].
The actual posterior derivatives exist and are Gaussian H¹ here: bounded local S_e and U L² imply finite E|c_l|² and E||T_le||² at fixed tau, by conditional Cauchy-Schwarz and cumulant formula. Apply conditional density approximation as above. No bound on the global covariance or total Hessian is assumed.

Define the nonnegative geometric matrix M_le=# of base vertices v with l incident v and e in its three loops. Every vertex has six incident links and twelve distinct loop edges; every link is in loops at four bases. Thus row and column sums of M both equal 24. From (88.1),
    W_U(tau,v):=E||T' Pi_(z')||²
       <=288 sum_le M_le [v_l v_e H_le+(v_e/tau_e) v_l R_l].    (88.4)
This is a localized Hardy price involving only nearby Hessian blocks, not the entire ambient Hilbert-Schmidt Hessian. There is still no small coefficient for an unweighted pointwise total Hessian estimate.

### 88b. Exact precision derivatives and a randomized clock with bounded transport flux

For any precision vector, condition on all channels other than e and run its Brownian channel. The sufficient statistic is its endpoint, because the signal is fixed and the Brownian bridge carries no additional information. Innovation identities (as in Fable C) give
    partial_(tau_e) V_U = -R_e,
    partial_(tau_e) R_l = H_le - 2 E[c_l^T C_le c_e].        (88.5)
Indeed dh=c_e·dW_e, dc_l=T_le dW_e-C_le c_e d tau_e. Conditional cumulants give the z-gradient/Hessian; by bounded S_e and L² of U the derivatives can be passed through expectation at fixed cutoff. At each individual block ||C_le||<=4, since |S_e|<=2 and covariance Cauchy-Schwarz. Hence 2|c_l^T C_le c_e|<=4(|c_l|²+|c_e|²). This statement is deliberately local, not a uniform operator bound for C. Classical background for Gaussian posterior derivative identities: Dytso–Poor–Shamai, Conditional Mean Estimation in Gaussian Noise: A Meta Derivative Identity With Applications, DOI 10.1109/TIT.2022.3216012, public abstract. We use the exact conditional Brownian computation rather than import a posterior regularity hypothesis.

Let Y_e iid standard logistic, independent of the entire true hidden path and noises, with density f(y)=sigma(y)(1-sigma(y)), sigma(y)=1/(1+e^-y). Reveal these independent offsets as auxiliary data. At clock coordinate u in R set
    tau_e(u)=beta sigma(u/beta+Y_e),
    v_e=d tau_e/du=(tau_e/beta)(1-tau_e/beta).
The choice of u/beta fixes rate scale, 0<v_e<=1/4. Also v_e/tau_e<=1/beta, |partial_tau v_e|<=1/beta, |dot v_e|<=v_e/beta. Given u, all tau_e independent with density on (0,beta)
    p_u(x)=f(log(x/(beta-x))-u/beta)/(beta v(x)).
Its flux v p_u vanishes at both endpoints. The exact continuity equation partial_u p_u + partial_x(v p_u)=0 follows from the monotone transport; equivalently differentiate this formula. The time score |partial_u log p_u|<=1/beta by |f'/f|<=1. Crucially, unlike uniform averaging of precisions on a moving compact interval, the vanishing flux avoids an uncontrolled face term. The rates are functions of their own precision only, so differentiating a different clock does not differentiate v_l.

Let bar V_U(u)=E_Y V_U(tau(u)), bar R_l(u)=E_Y[v_l R_l(tau(u))], bar R=sum_l bar R_l. Differentiation gives
    bar V_U'=-bar R, 
    bar R'=E_{Y,Z} ||T'||² -2 E_{Y,Z} c'^T C' c' + A_U,
    A_U=E_{Y,Z} sum_l dot v_l |c_l|², |A_U|<=bar R/beta. (88.6)
This is the true rate-weighted Riccati production, including its acceleration term; a reparametrization is not treated as free improvement of the physical clock. All tau_e are in (0,beta). For each fixed Y, tau goes from the zero vector to the beta vector. By bounded moment continuity at finite cutoff, including zero precision, and dominated convergence,
    bar V_U(-infty)=Var U, bar V_U(+infty)=V_U(beta,...,beta).
For normalized w and U=W_+ this is exactly the physical seam. Consequently with J_rand= int_R bar R_(W+)/bar V_(W+) du,
    d(w)=2/(1+exp(J_rand)).                              (88.7)
No missing initial information, no overshoot beyond beta, no assumption of equivalence between intermediate synchronous and random-precision posteriors. A uniform J_rand<=log(1/a)+O(1) would suffice on the matched lattice family just as for the original synchronous clock. It is NOT established below.

### 88c. The new all-order localized Ward payment

At fixed u take (88.5) and average independently over the e-th precision with the product of p_u laws. If l!=e, integration by parts gives
    E_Y[v_l v_e partial_(tau_e) R_l]
      =E_Y[v_l (partial_u log p_u(tau_e)) R_l] <=bar R_l/beta.
If l=e, the extra derivative of v_l contributes -v_l partial_tau v_l times R_l; the resulting upper is <=2bar R_l/beta. Boundary terms vanish by v p_u=0 and R_l bounded at finite cutoff. The local covariance drift bound and v_e<=1/4 give
    E_Y[ v_l v_e H_le] <= (1+2/beta) bar R_l + bar R_e.   (88.8)
All signs checked using H=partial R+2 drift. No worst posterior covariance assumption or global chaos truncation. This works only after averaging in the explicitly specified independent random precisions; it is not a pointwise bound for a synchronous precision.

Apply (88.8) and v_e/tau_e<=1/beta to (88.4) with row/column count 24. The full rate-weighted vertical energy Wbar_U(u)=E_{Y,Z}||T' Pi_(z')||² obeys
    Wbar_U(u) <=6912(2+3/beta) bar R_U(u), 
    int_R Wbar_U du <=6912(2+3/beta)[Var U - V_U(beta,...,beta)]
                   <=34560 Var U for beta>=1.            (88.9)
This pays all chaos orders, all volumes, with a conservative explicit coefficient. It is an averaged inequality for the actual original-law observation, not an assumed smoothness of arbitrary posterior. The bound is on the actual rate-weighted T' that enters (88.6), not just the unweighted T of the old synchronous clock. In particular with the true invariant residual U_E of COL-64,
    int Wbar_(U_E) du <=34560 C_* d(w),
    int Wbar_(U_E)(u)/bar V_(W_+)(u) du <=69120 C_*.        (88.10)
The second uses bar V_(W_+)>=d/2 all along the monotone clock, for nonzero d. At any finite cutoff the centered physical transfer has strict Perron separation so d>0. This is a genuine uniform integrated relative positive forcing bound, not a uniform pointwise forcing bound. Acceleration is explicitly loss-priced at |A_U|<=bar R/beta. The original high-chaos counterexample to N_t payment does not affect (88.9–10), which use the full posterior variance drop rather than N_t alone.

The decomposition T'=T'_L+T'_E is linear in sources. The correct vertical cost is ||(T'_L+T'_E)Pi||²; keep its cross Gram or Young's (1+epsilon) factor. Orthogonality after multiplying by the random frame is not assumed. The horizontal blocks and far collective Hessian are not bounded by (88.8) because summing over all far pairs would cost volume; the local row/column finite incidence is essential. The signed covariance term in (88.6) remains the full actual term. Although (88.10) is an O(1) integral relative to physical variance, it is NOT yet an O(1) additive correction to J_rand: any integration of the signed Riccati equation has to retain its kernel/damping and infinite clock endpoints. The remaining leading log-clock bound may still carry essentially the full nonperturbative difficulty. Do not claim a physical gap, a synchronous-time all-chaos estimate or a proof of Fable's conjecture. This is a different exact clock with the same physical endpoint and a paid vertical label-error term. The geometry uses SU(2) but the observed lift is caused by noise and is not a non-Abelian mass mechanism.

## COL-89 — strengthen hidden random anchors and quantify failure of fixed-center guarded deletion

Re-use the actual random two-loop plane geometry and private link coloring of COL-84 (parent 8a512931c5d644d083727c4e175f7b2c2f166088). This is distinct from the observed Gaussian frame above: here the fields are true individual horizontal Wilson links. Fable section 7 suggests replacing the previous tube constant by a Hopf bound. We rederive it from 87a. For a real two-plane E in R⁴ the event |Pi_E U|<=r0 is a tubular neighborhood of the great circle in E-perp. An orthogonal rotation identifies this circle with a Hopf fiber; the event is the preimage of a normalized area r0² cap, since the Hopf chord distance is twice the norm of the corresponding projected coordinates. Tilted Haar direction therefore satisfies
    P(|Pi_E U|<=r0 | actual exterior) <= m_2(|H|) r0²
                                       <=(1+|H|/2) r0².       (89.1)
No restriction r0<=1/4 necessary; r0<=1. In the actual two-private-link law |H|<=6beta. Use the longer/shorter axis argument of 84a with tube radius sqrt(2) eps/sqrt(beta) and the two branches. At beta>=1:
    P(lambda_min L_v<=4 eps²/beta | both-private exterior) <=16 eps². (89.2)
The equality of scales (observed frame vs hidden plane) is not asserted; L_v here has no observed conductance factors and uses the two original plaquettes of 84a.

Use eps=1/16, so each nonanchor conditional probability <=1/16. Keep q=98 space-time colors, padding empty colors. For one BxB block-time test with n=B² sites, let n_c be the number of sites in color c and X_c the number of nonanchors in that color. Conditional independence within each color and the genuine complement used in COL-84 give
    E[16^(X_c) | F_c] <=(31/16)^(n_c)<=2^(n_c).
If total nonanchors>=n/2, then at least one color satisfies X_c>=n_c/4+n/(4q). (The sum of those thresholds equals n/2.) This is true even with uneven or empty color classes. Markov yields
    P(X_c>=n_c/4+n/(4q)|F_c) <=2^(-n/q).
Union over the actual M_B block-time tests and the source projection argument of COL-84 give
    J*1_(A_bad)J <=196 delta_B I+392(I-P),
    delta_B=min(1,M_B 2^(-B²/98)).                     (89.3)
This replaces the former exponentially tiny eps=e^-196/100 by 1/16 at the cost of a larger B²/log M_B. No unconditional independence across colors. Deterministic covariant Laplacian in (84.4) on good blocks now has the actual anchor lower
    mu=[5B²/4+4096 beta]^-1.                           (89.4)
Thus the chart/Riccati sufficient lag of COL-85 is ceil(4 sqrt(5B²/4+4096 beta)), no exponential-in-color threshold factor. For B² large enough compared to 98 log_2 M_B, delta_B small. This is a much better quantitative true source-weighted random curvature ingredient, still not physical H or four-dimensional discrimination.

### 89b. A quantitative limitation of the particular COL-86 guarded observation

Even this improvement does not make the previous fixed-center guarded observation a useful macroscopic coarse algorithm. In that construction every free vertex of the entire released two-dimensional vertical layer has itself and its four spatial neighbors in the preselected exponential caps, with centers determined by the frozen exterior. The radius used in COL-85 is r=sqrt(mu)/32 <=1/(2048 sqrt(beta)). The actual single-link conditional cap upper of COL-78 (C0<e^6<404) gives a uniform conditional probability at most
    p_cap <=404/(2048³)<1/20,000,000.
This holds for any fixed center, even an exterior-adaptive center determined without reading these active links. The cap event has chord radius <=r. For the five sites in the same spatial plane/time, condition on all other original variables. The probability that all five are in their assigned caps is <=p_cap^5 by repeated full-complement conditioning; no independence of the five adjacent sites needed, because other cap indicators are measurable and each full conditional cap bound is uniform. Their set is distinct on the nondegenerate plane. The free event for a vertex is a subset of that intersection. Thus if f_free is the fraction of active link-time sites deleted by that particular guard,
    E f_free <=p_cap^5 <=3.125e-37.                    (89.5)
Temporal guard conditions only reduce this fraction; not used. The same statement holds with the old smaller eps. This is not a probability estimate for a different adaptive block coordinate chosen from sampled active spins. It does not prove zero free sites on every infinite-scale sequence, or a rank lower; it proves a very small uniform expected deletion density for this sufficient construction.

For the source-square version, use conditional expectation given the complement of the five sites, all at one time. It contains the full source slice or an entire adjacent slice, hence its projection error on Jw has norm²<=2d(w). Apply triangle to the square-root event weight, square, and average over vertices. This gives
    E[|Jw|² f_free] <=2 p_cap^5 ||w||² +4 d(w).       (89.6)
The averaging removes any count of vertices; no volume-dependent sum of source loss. This is an upper, not a lower on useful deletion. It quantifies the earlier warning that valid all-label omission can read practically everything. Demote the specific preselected tiny-cap guard as a coarse algorithm; retain the mathematical energy comparison only. Next genuine coarse candidate must use intrinsic/natural block coordinates or directly attack retained energy. Do not pretend better anchor constants solve relative transport alignment and global collective physics.

## 5. Verification and critical path

Final exact finite checker completed 5163 rational/integer assertions on Haar second/fourth seam moments, longest-axis/Hopf and min-radius algebra, actual three-loop incidence (4³,5³,6³, row and column sums 24), Gaussian density conjugation on polynomials, exact anisotropic Gaussian prior filtering derivatives, logistic continuity flux/rate arithmetic, conditional Chernoff and guard budgets. These are finite and algebraic controls. They do not independently prove the continuous Hardy, stochastic localization, or entire Wilson arguments, and are not new Wilson equilibrium data. No claim of formal verification, external peer review or independent review by Fable of COL-87–89.

Main improvement is the exact randomized precision clock (88.5–10), which pays all vertical chaos of the actual label-error source in a uniformly bounded relative integral, even though Fable's proposed worst-observation covariance/chi_4 bounds fail. Need independent audit, then a genuine horizontal/retained collective bound in the new clock and exact signed propagation from forcing to the critical J_rand. The latter is not paid by the integral alone. Retain actual ground subtraction, all physical gauge-invariant sectors and volume/phase/continuum matching. Fable's negative controls still apply; the observation noise/clock estimates alone do not distinguish SU(2) mass from U(1) or five-dimensional shadow. The hidden adjoint anchors do distinguish the local U(1) lift, not the final mass. Stop optimizing the global all-cap and tiny-guard schemes unless a genuinely smaller observation is proved. No mass gap established.
