# COL-75–77 — Exact thick-ribbon loop expansion, field killing, and uniform adjoint-charged strip spectrum

2026-12-05 UTC. Parent feac18d53c1fb08b84f65491dd708be5683c8f14. Parallel PR #1 remains at 128b02f6eb548897ac61da12434bedba21ef8d37, response comment 7439476693. Read its nonabelian/LATEST.md sections 1–3 again, and the actual COL-72–74 proof/review. This is an additive proof-method transfer inspired by the public paper "Exponential decay of transverse correlations for O(N) spin systems and related models" (PTRF 180, 1099–1133 (2021), https://arxiv.org/abs/2006.06654, https://link.springer.com/article/10.1007/s00440-021-01053-5), especially its colored path, field ghost and exploration methods. We derive the particular **closed winding loop** bound with explicit simultaneous beta/thickness control below; we do not infer such a bound from that paper's stated transverse two-point theorem. No claim of novelty beyond this project or full independent literature audit.

The genuine original-law subsystem is the parallel note's jointly integrated two-color winding ribbon in the raw ordinary temporal representative with all remaining links held at static spatially uniform commuting values. It is NOT the full original vacuum path or the physical finite-temperature gauge-projected trace. All claims about it are conditional action or spatial strip transfer results. No new full original physical gap, uniform retained Schur lower, continuum construction, independent Fable result, or production chain.

## 1. COL-75 — positive partial matching expansion and exact twisted ratio

Let G=(V,E) be the finite rectangular ribbon graph (space circle of length L>=4, time circle T>=4, or time open chain with T>=1). Its maximum degree is four and |E|<=2|V|=2LT. Use real quaternion coordinates q_v in S^3. In the exact periodic two-color marginal at the prescribed frozen background the coupling on every ordinary edge is beta>0; a field h_v=2 beta favors the real coordinate q_v^0. After the partner's change of variables moving the flat spatial transport to a seam the action is
    Z(R)=integral exp(beta sum_(uv in E) q_u . R_uv q_v + sum_v h_v q_v^0) prod_v dq_v.
All Haar probabilities are normalized. Oriented transport is R_vu=R_uv^T, each R=diag(1,O) with O in SO(3), so R fixes e0 and its imaginary restriction is a proper rotation. The seam carries Omega=Ad(U_2^L), others identity. The proof below actually permits nonnegative edge couplings beta_e<=beta and arbitrary h_v>=2beta, provided this same common fixed e0 axis and transport property holds. Degree bound remains four.

Expand each ordinary edge exponential in powers m_e>=0, with factor beta_e^(m_e)/m_e!, treating its copies as ordered labeled strands with two half-edges. At vertex v, d_v=sum_(e incident v) m_e. Expand exp(h_v q_v^0) in powers of the external field and integrate the d_v ordinary coordinate indices. For an even tensor of order 2j on S^3 the integral is the sum over perfect pairings of Kronecker delta tensors divided by
    D_j=4*6*...*(4+2j-2)=2^j (j+1)!, D_0=1.
This follows from the radial decomposition of a standard four-dimensional Gaussian and its Wick moments, or the standard spherical monomial formula; odd tensors vanish. After summing field insertions the local tensor is a sum over all PARTIAL matchings of the d labeled ordinary half-edges. For k ordinary pairs, r=d-2k unmatched ordinary stubs, the coefficient of that matching is
    a_(d,k)(h)=sum_(m>=0) h^(r+2m)/(2^m m! D_(d-k+m)).       (75.1)
Its tensor consists of one delta for each ordinary pair and one e0 index for each unmatched half-edge. Indeed the field Taylor power must be r+2m, choose and biject r of these field stubs to the r unmatched ordinary half-edges, and pair the remaining 2m field stubs. Their combinatorics divided by (r+2m)! gives 1/(2^m m!), and the total number of pairs in the sphere integral is k+r+m=d-k+m. This derives (75.1) for every h>=0; below h>0 ensures positivity of every matching coefficient.

Ordinary strands plus partial matchings at vertices form disjoint paths with two unmatched endpoints, and closed cycles. Every open path has tensor contraction e0^T R_path e0=1. Each cycle c has contraction Tr(R_c), with ordered transport and transposes when traversed against orientation. For any R_c in diag(1,SO(3)), Tr(R_c)=2+2 cos(angle) belongs to [0,4]. Without twist each cycle gives 4. The edge multiplicity factor, vertex coefficients (75.1), and 4^(number of cycles) are all positive. Their normalized sum defines an UNTWiSTED multigraph/matching probability nu. All expansions are absolutely convergent (finite graph and bounded spins; the further finite index expansions per edge power can also be majorized by exponential series with finite constants). Hence
    Z(R)/Z(I)=E_nu prod_(cycles c) [Tr R_c/4].                (75.2)
In the flat spatial seam setup, R_c=Omega^(w_c), where w_c is the signed integer winding number in the spatial circle, even if the cycle self-intersects or visits a vertex repeatedly. All cycles with w_c=0 give 1. Define W={exists cycle with nonzero spatial winding}. Then
    0<=1-Z(Omega)/Z(I)<=nu(W).                               (75.3)
Z(Omega)>0 from the actual spin integral. No replacing normalized twisted weights by the untwisted law except through the exact positive ratio (75.2).

This partially paired expansion uses the same spherical moments and ghost field principles as the above public O(N) paper. Unlike a transverse spin-correlation expansion, no unpaired observable insertions are needed, and we track cycles before normalizing twist.

## 2. COL-76 — local field killing and the simultaneous all-thickness winding bound

### 2a. Exact pair-splitting weight

For k>=1, (75.1) with one pair split has two more unmatched ordinary half-edges. Set u_m=h^(r+2m)/(2^m m! D_(d-k+m)) and normalize these positive coefficients to a law of m. Then
    a_(d,k-1)/a_(d,k) = h^2 E[1/(4+2(d-k+m))].
The series recurrence is
    2m[4+2(d-k+m-1)] u_m=h^2 u_(m-1), m>=1.
Summation and 4+2(d-k+m-1)>=2m give E m^2<=h^2/4 and E m<=h/2. Jensen therefore gives
    a_(d,k-1)/a_(d,k) >= h^2/(4+2d+h).                    (76.1)
These are actual infinite-series identities with convergence ensured by the factorial denominator, not a finite truncation approximation.

Fix all ordinary edge multiplicities. Explore from any labeled half-edge following paired strands, stopping at an unmatched end or on closing the original cycle. At a FIRST visit to a vertex v none of its matchings has been revealed. Conditional on any previously revealed matchings and the exploration history determined by them, compare configurations in which the incoming stub is paired to j with those obtained by splitting this pair into two unmatched ends. This changes nothing at other vertices and preserves all previous revealed data. If the original component was a cycle, exactly one cycle is lost; if it was a path, it splits into two paths. Thus the full UNTWiSTED weight after splitting is at least [a_(d,k-1)/a_(d,k)]/4 times the preimage weight. The factor 4 is the worst lost color trace, never a hidden count of all loops. For each resulting matching the possible preimages are obtained by joining the incoming stub to one of at most d-1 other stubs. Summation yields the actual conditional probability of termination at this first visit at least
    p(h,d)=h^2/[h^2+4(d-1)(4+2d+h)], d>=1.              (76.2)
For d=1 termination is certain. This argument is also valid after fixing all other vertex matchings; it only modifies a not-yet-revealed vertex. The probability used here is conditional on edge multiplicities, not a claimed stochastic dynamics of the physical spin field.

Call a vertex good when d_v<=48 beta. For beta>=1 and h_v>=2beta,
    h_v^2/(4+2d_v+h_v) >= (2/51) beta
since h^2/(4+2d+h) is increasing in h, and 4+98 beta<=102 beta. With d<=48beta, (76.2) is at least 1/4897, use p0=1/5000. Thus the conditional exploration survival probability at each good first arrival is <=1-p0, uniformly in beta, L, T, all edge counts satisfying the degree test and all earlier revelations. No independence of these arrivals assumed. The proof could fail without the common aligned positive field; no such property assumed for the full Wilson retained exterior.

### 2b. High-degree connected sets from the original positive partition

The field coefficients have already been summed in nu; its ordinary multiplicities have positive weights. For F subset E, t>=0, directly from the original positive series
    E_nu exp(t sum_(e in F)m_e) = Z_I(beta_e exp(t) on F)/Z_I(beta_e).
In the original spin integral the extra log weight is <= (exp(t)-1) beta |F|. Thus
    E_nu exp(t sum_(e in F)m_e) <= exp((exp(t)-1) beta |F|). (76.3)
For a set U of vertices all with d_v>48beta, take F all edges touching U. Then |F|<=4|U| and sum_F m_e>= (sum_U d_v)/2 >24 beta |U|. Chernoff with t=1 yields probability <=exp(-17 beta |U|), since exp(1)<11/4. This bound does not follow merely from a small unconditional field probability and does not require parity conditioning or an uncontrolled field moment constant.

A connected set of L distinct vertices has a spanning-tree DFS walk of length 2(L-1) visiting exactly that set. Number of such sets is at most |V| 4^(2(L-1)). If at least half of a set are bad, union over choices of ceil(L/2) bad vertices (at most 2^L) gives
    Pr(any connected L-set at least half bad) <= |V| exp(-5L), beta>=1,
using log 32<3.5. This event is determined entirely by ordinary edge multiplicities.

### 2c. Long-loop bound

On the complement of that event, every connected set of L distinct vertices contains at least floor(L/2) good vertices. A loop winding once or more around the spatial circle visits all spatial residues, hence at least L distinct vertices. The prefix of its exploration that first reaches L distinct vertices is a connected L-set. Rooting at any labeled ordinary half-edge and revealing along the loop, the event of such a closed loop requires survival through at least floor(L/2)-1 good FIRST arrivals (a conservative count). At each such stopping step (76.2) bounds conditional survival regardless of the revealed history. Iterating conditional expectations gives probability <=(1-p0)^(floor(L/2)-1) conditional on the multiplicities for each root, whenever the multiplicities are in the good connected-set event. Early termination or loop closure before those steps cannot realize the event. This is a finite exploration given the multiplicities; revisiting a vertex does not count as another paid first arrival. A union over the 2M possible roots, M=sum_e m_e, therefore gives
    nu(W) <= |V| exp(-5L)+2 E_nu M (1-p0)^(floor(L/2)-1).
By differentiating the positive series with respect to an edge coupling scale, E M = E_spin sum_e beta_e q_u dot q_v <= beta |E|. Consequently for beta>=1, L>=4,
    0<=1-Z(Omega)/Z(I)
     <= epsilon_(beta,L,T)
      :=LT exp(-5L)+4 beta LT (1-1/5000)^(floor(L/2)-1). (76.4)
Cap any probability bound at one. The constants are deliberately conservative. The exponent is uniform in beta and T, rather than the previous row-wide tanh(beta T) comparison. It controls the actual periodic two-color ribbon of the partner, with all couplings between its time rows present. It is not a bound on the general unpinned full 4D Wilson measure.

### 2d. A legitimate open-time original Wilson realization

The same graph estimate also applies to an open slab of T interior time slices with a COMMON original exterior for all retained holonomy values. Use the partner's direction-one active ribbons at even n_3. Fix U_1=I on static retained direction-one links, take U_3=I and let the static retained U_2 vary in a common subgroup. At both actual raw exterior time endpoints set every active direction-one link to +I. On every other spatial link set the first endpoint to +I and the last to -I. These are legal raw boundary configurations (no assumed typicality). The two endpoint electric terms on each static retained link then cancel; the active endpoint terms supply beta q^0 at each adjoining interior time. The two spatial staples not inside a ribbon still give 2 beta q^0 at each site. After the same twist-to-seam change the field is h_t=2 beta+beta(1_{t=1}+1_{t=T}), including T=1. All R fix e0; open temporal bonds have no twist. Thus h_t>=2beta and all hypotheses of (76.4) hold. The original conditional interior normalizer is common when comparing these retained static backgrounds at the SAME exterior. This is an exact pointwise retained density/induced action comparison in a specified genuine DLR law, not a probability estimate for being near those Haar-null backgrounds. It does not establish the property at arbitrary frozen exterior.

## 3. COL-77 — derivative response and charged sector, and the precise implication for GCCR

### 3a. Uniform total angle derivatives

For a one-axis spatial twist Omega(phi), the trace factor of a cycle winding w is r_w(phi)=(1+cos(w phi))/2. This is the characteristic function of an integer taking values 0, w, -w with probabilities 1/2,1/4,1/4. Condition on the multigraph and matching and multiply these factors, then average. For f(phi)=Z(phi)/Z(0), every j>=1 derivative is bounded in absolute value by E[(sum_c |w_c|)^j 1_W]. Each cycle with winding w uses at least L|w| ordinary strands, and the cycles are strand-disjoint, so sum |w|<=M/L. Hence
    sup_phi |f^(j)(phi)| <= L^-j sqrt(E M^(2j)) sqrt(Pr(W)). (77.1)
Exchange of fixed-order derivatives with the sum is justified by finite ordinary multiplicity moments. Indeed the positive series scaled by a common edge factor gives E (M)_r<=mu^r, mu=beta |E|, since its derivatives at scale one are original bounded spin insertions (absolute bound mu^r), and factorial moments are nonnegative. For example E M^2<=mu^2+mu, E M^4<=mu^4+6mu^3+7mu^2+mu. At any fixed order, ordinary moments are finite positive linear combinations of factorial moments. At phi=0, f(0)=1, f'(0)=0, and -f''(0)=(1/2) E sum_c w_c^2.

For the induced action difference U(phi)=-log f(phi), if epsilon in (76.4) is below 1,
    0<=U(phi)<=-log(1-epsilon),
    sup |U'|<= L^-1 sqrt(mu^2+mu) sqrt(epsilon)/(1-epsilon),
    sup |U''|<= L^-2 sqrt(mu^4+6mu^3+7mu^2+mu) sqrt(epsilon)/(1-epsilon)
                 + L^-2 (mu^2+mu) epsilon/(1-epsilon)^2. (77.2)
In particular U''(0)=(1/2) E sum w_c^2. These are derivatives in the **total adjoint holonomy angle**, not independent derivatives with respect to each original retained link. Passing to the spatially constant microscopic angle in U_2 only multiplies by powers of L and the fixed adjoint-angle conversion, for fixed derivative order.

Along a matched family with a L>=ell>0, aT->h>0, beta(a)>=1 eventually and beta(a)=O(log(1/a)), polynomially growing remaining geometry and number of independent ribbons, (76.4) and (77.1–2) imply superpolynomial smallness in a of the total induced twist action and its fixed angle derivatives. Indeed a polynomial prefactor times (1-p0)^(floor(L/2)-1) decays faster than any power. This also holds if beta,T grow polynomially in a^-1 instead of the stated standard matched growth. No exchange of fixed-box beta->infty and L,T->infty limits, and no one-loop determinant approximation. The result sharpens the prior fixed-thickness trace bound and COL-74 one-slice result. The entire genuine two-color thick ribbon with frozen aligned retained background cannot supply a nonvanishing physical-scale toron lifting by this pointwise action difference, even via curvature. It does not rule out kinetic, measure, other-color and coupled fluctuations in the full physical action.

### 3b. Actual uniform adjoint-nontrivial spatial strip spectral ratio

At fixed beta>=1 and T>=4 let A_(beta,T) be the partner's positive compact trace-class spatial row transfer on L²((S³)^T), with true top lambda0. Explicitly A(b,b')=exp(W(b)/2) exp(beta sum_t b_t dot b'_t) exp(W(b')/2), W=beta sum_t b_t dot b_(t+1)+2 beta sum_t b_t^0. It commutes with the simultaneous adjoint rotation U_Omega on all time entries, and its unique positive Perron state is invariant. Define Pi_inv=int_(SO3) U_Omega dOmega, the projection on the joint adjoint-invariant row functions. This is NOT the physical local Gauss projection of the four-dimensional theory, and its complement is NOT the center electric-flux sector of the original transfer.

The exact partner trace identity Z(Omega)=Tr(A^L U_Omega) applies for every even L>=4. Average (76.4) over SO3:
    Tr(A^L (I-Pi_inv))/Tr A^L <= epsilon_(beta,L,T).
If lambda_c=||A(I-Pi_inv)||, positivity and compactness give lambda_c^L<=Tr(A^L(I-Pi_inv)), with zero case immediate. Also Tr A^L<=lambda0^(L-1) Tr A. At fixed beta,T take L-th roots along even L->infty. The prefactor LT and the finite fixed trace normalization disappear, yielding
    ||A_(beta,T)(I-Pi_inv)||/lambda0 <= sqrt(1-1/5000).     (77.3)
This estimate is uniform over all those beta,T because the resulting exponent is independent of them. We used the fixed-row L limit only to infer a spectral comparison for each given row, not to substitute that limit for a simultaneous finite twist estimate. Equation (76.4) independently supplies the latter with polynomial prefactor, avoiding a trace constant exponential in T. The same spectral argument holds for the open-time row with the aligned endpoint unary fields in §2d. This is a real uniform nontrivial-adjoint sector bound for an actual coupled strip, not a bound for all neutral modes of A and not a gap for P=e^-aH_phys. It supplies a rigorous fast-mode diagnostic in this particular auxiliary spatial transfer. No claim of a new all-source original physical omission follows from (77.3) without a paid comparison.

### 3c. Boundary of the mechanism and a new falsifiable target

For general h_v>=h_min>0, the same high-occupancy threshold and union bounds work with p0 replaced by
    p_min = h_min^2/[h_min^2+192 beta (4+96 beta+h_min)].
When h_min>=2beta this is >=1/4897. The estimate on winding is useful if L p_min is much larger than log of the polynomial prefactor (and constants). If fields are much weaker or not aligned with a common transported fixed direction, this argument loses its force; in the latter case the positive path contraction equal to 1 need not hold. Do not infer a distribution of small fields in the full original Wilson theory from this sufficient condition. Releasing more coupled colors can change the interaction graph, the field geometry and the positive expansion. There is no proved uniform h_min for true fluctuating retained links. The full original strong/weak field and center-sector collective dynamics, actual ground subtraction and Schur retained margin still need proof.

The central conclusion for the project is a scoped **positive and negative** pair: strong aligned fields terminate even long charged loops in the actual thick ribbon, while the holonomy action they generate at fixed physical winding length becomes too small to be the proposed mass-generating potential on its own. The interaction across ribbons/remaining directions, weak or frustrated fields, and actual all-source energy must be handled jointly in the original law. Do not spend subsequent cycles proving positivity of the same thin/thick static ribbon twist. The partner's invariant BP, signed clock and true full-spectrum reference routes remain alternatives. No gauge fixing of toron or center-charged modes is authorized.

## 4. Verification scope

Two completed exact finite suites, actually executed in JS:
- check.mjs / CHECKS.json: 5,299 rational/integer controls, including 1,584 sphere-tensor coefficient comparisons, 196 coefficient recurrences, 320 truncated ghost moment bounds, 512 split coefficient checks, direct colored contraction vs partial matchings with the SAME finite field-power cutoff, cycle/path splitting, preimage multiplicities, conditional killing and actual thick ribbon graph incidence.
- check-response.mjs / RESPONSE-CHECKS.json: 274 controls of exact winding Fourier derivative identities, open-boundary unary-field arithmetic and factorial-moment identity.

Total 5,573. The finite ghost coefficient truncations check the relevant recurrence/bound, not the exact numerical infinite series. The field-cutoff direct contractions and ghost-index-cutoff splitting comparisons use their own consistent truncations; they are not conflated. These are arithmetic controls, not a proof of the analytic all-volume estimates, independent cold audit, formalization, or a Wilson equilibrium experiment. No fresh production chain, Lean, Fable invocation, actual full retained collective lower or physical mass-gap result.