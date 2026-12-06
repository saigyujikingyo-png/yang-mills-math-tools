# CB-3A: weighted topological cluster gate for coarse center actions; tubes and covariant seam repair

2026-12-06. Additive research draft on b6d33daa2c06226b2fc0adddb1343af4bbd93a17. Input: user-supplied fourth Neon handoff CB-0–CB-3 and prior PAIRED-WEYL-SEAMS.md, NEON-III-CENTER-BALANCE.md, sector-weight-20261206. This packet proves finite algebra/conditional probability estimates, not that the actual four-dimensional RG reaches their hypotheses. No independent model session, Lean proof, production Wilson simulation or continuum mass-gap claim.

## 1. CB-0, active cohomology and the dense-side dual gate

The earlier active expansion uses q SO(3) lifts, z_p the sign bits of plaquette half-traces, D=(delta_1,t01,t02,t03), t=t23. The common law averages both m values and all three temporal bits. On its support, there exists x,m with z_B=D_B x+m t_B. Detection E_det iff t_B is not in im D_B iff there exists y supported on B with D_B^T y=0, y.t=1. Thus y is a closed binary two-chain annihilating temporal twists. For any such y, y.z=m. All witnesses give the same chi=(-1)^m. Also y=boundary of an elementary cube annihilates D and t: if (delta z)(cube)=1, not all six faces can be active.

This validates Neon's CB-0 algebra. Calling z a global w2 requires a bundle/admissibility and cocycle hypothesis. For arbitrary rough link lifts z need not be a cocycle because of the magnetic monopole defects, though its class restricted to the compatible active subcomplex is well defined (extend B with its edges/vertices and any cubes whose boundaries are in B; z is closed there). Lift changes add a coboundary. If all principal plaquette lifts have sufficiently small angles (e.g. <pi/6 per face), the transported cube Bianchi identity and geodesic triangle inequality exclude product -I and ensure delta z=0; an identification with a smooth bundle's w2 then needs the chosen interpolation/construction. Related standard SO(3)xZ2 constraints: Alexandru/Haymaker, Phys.Rev.D62 074509 (2000), DOI 10.1103/PhysRevD.62.074509. See also homological random-cluster methods, https://doi.org/10.1007/s00220-025-05322-5 (Potts/plaquette random-cluster, not the interacting SU2 law here).

Exact complement characterization:
  E_det^c iff there exists a closed cochain xi=t+delta sigma+sum_i k_i t0i supported on B^c.
Proof: simply extend the solution D_B x=t_B to the full complex and use delta^2=0. Dualizing on the 4-torus, this is a closed inactive dual two-chain with odd 01 homology, allowing the specified other components dual to temporal twists. One connected component must have odd 01 projection and hence at least A*=N0*N1 dual faces. It meets the dual of any fixed fundamental 23 plane (N2*N3 possible roots). If the actual common law provides the joint inactive bound Pr(C subset B^c)<=q^|C| for every finite connected dual face set C, the rooted tree argument in §4 gives
  Pr(E_det^c) <= N2*N3 * v_* (q/z_*)^(N0*N1), q<z_*.
This is a conditional dense-side estimate. Inactive probability conditional on original U,k,m is exp(-2 beta |h_p|) on a matched plaquette and 1 on an unmatched one. Small classical plaquette angles or a marginal inactive density do NOT imply the joint bound along refinement. Earlier fixed-finite-geometry beta->infty detection saturation is proved; Neon's stronger simultaneous a->0 claim is not established by smooth classical estimates. Bare quantum plaquette deficits must not be replaced by O(a^4) smooth-background deficits.

## 2. CB-1 exact tube identity and correlated amplification

Partition the 23 torus into rectangles and extend along 01. Choose an edge skeleton X so all remaining link sets are disjoint, and each actual action term belongs to exactly one tube or the skeleton. Include the temporal k as common frozen variables; boundary-only terms assigned once. Place one 23 twist stack in each tube, disjoint from other tube action terms. On the 23 torus the difference of any two single-face twists is a coboundary along a dual path, independent of 01, so the induced 4D coboundary has no other components. Center edge flips preserve Haar and move all allocations m_j into one twist of parity sum m_j. This holds for full integrated partition functions at fixed k, not for fixed boundary links.

Conditional tube partition functions Z_j(m_j|X,k)>0. Under the positive skeleton law proportional to skeleton weight times prod_j[Z_j(0)+Z_j(1)] and the uniform original k weights, the exact ratio is
  b=E_Q prod_j b_j,
  b_j=[Z_j(0)-Z_j(1)]/[Z_j(0)+Z_j(1)].
Proof: sum all 2^K allocations with and without parity character (-1)^sum m_j. Equal numbers of allocations of each parity give the original partition ratio; conditioned on X,k, the two sums factor. Local positive active expansions integrate only unfrozen link signs and keep boundary offsets. No claim that k1 alone determines every conditional tube if the other temporal twists touch it.

New robust bound: G_r=# {j: |b_j|<=r}, r in [0,1]. For integer s,
  |b| <= E r^G_r <= Pr(G_r<s)+r^s.
With r=.5 and s=16, r^s=1.52587890625e-5, leaving roughly 1.04e-5 exceptional probability in the illustrative b gate. Marginal good-tube probabilities cannot simply be multiplied; a common bad environment can correlate them. For all conditional moments E(|b_j||previous revealed b_i) <=r_j, tower gives |b|<=prod_j r_j. This is sufficient, not proved on actual Wilson skeletons.

One-face tubes with all links frozen: b_j=tanh(beta sum_(p in stack j) h_p), h_p the ORIGINAL 23 half-trace. Therefore |b|<=tanh(beta N0 N1)^(N2 N3) for the ordinary plaquette action. This holds all finite beta but is not a fixed-aspect continuum bound. At fixed finite geometry and beta->infty, in the common allocation ensemble all corrected plaquettes concentrate near I, because every allocation has a zero-action representative (center cochain moves reduce to parity and single twist eaters). Hence |b_j|->1 in probability for each one-face tube. Fine subdivision alone does not yield uniform good-tube suppression. For effective loops crossing multiple tubes or depending on multiple twist allocations the product identity needs an enlarged skeleton or explicit cross-term control.

## 3. CB-2: covariant frame surgery with its necessary sign correction

Extend PW1 by unit imaginary A(x) on seam 2, B(x) on seam 3, pointwise anticommuting on intersections. All axes are measurable functions of the unchanged complement only. Fubini and left Haar translations prove exact preservation of underlying Haar; no differentiable Jacobian needed. The square is the two center-cut flips, so weights invariant under the square. Toggle spatial m23 as in PW1.

Neon's projective transport condition uses signs +/- rather than true oriented-vector transport. On a face crossing only seam i, write p=a b c^-1 d^-1 as usual. If d A(x+j) d^-1=eta_p A(x), the modified plaquette is eta_p A(x) p A(x)^-1. Analogously on a seam-j face if a B(x+i) a^-1=eta_p B(x). At the intersection of seams 2,3, if a B(x+2) a^-1=eta_B B(x), d A(x+3) d^-1=eta_A A(x), then
  p' = -eta_A eta_B (A B) p (A B)^-1.
After toggling m23, the remaining sign is eta_A eta_B, NOT always +1. These identities are exact. Small transport errors are controlled by replacing equalities with chord distances and summing them (PW2). Projective covariant constancy pays absolute trace preservation but does not alone pay the Wilson signs or the prescribed magnetic topology.

Explicit counterexample with even periods: flat untwisted cut holonomies P1=B, P2=P3=I, P0=I, all other links I. Constant orthogonal A,B satisfy projective parallel conditions (tangent B sends A->-A). Surgery gives (P1,P2,P3)=(B,A,B), with nontrivial commutators 12 AND 23. Toggling only m23 leaves an unwanted spatial m12 defect. All plaquette absolute traces remain 1, so this directly refutes CB-2's unconditional zero-corrected-action implication under projective transport. An extra temporal twist may be absorbed by averaging; an extra independent spatial twist may not.

Necessary sign compatibility for exact compensation at all nonzero traces: the residual face sign cochain belongs to im(delta_1,t01,t02,t03). This includes a closure condition and absence of unwanted magnetic cohomology. Pointwise compensation by a solution does not itself prove the resulting configuration-dependent correction is invertible and Haar preserving; the correction must be justified on the actual map. If oriented parallelism gives all + signs and actual axes exist, the zero-cost formula is valid. Holonomy obstructions make their existence nontrivial.

For any legitimate sector-exchange map J (same action normalization, k averaged) with Delta S=S_1(JU,k)-S_0(U,k), Z_n,1/Z_n,0=E_0 exp(-Delta S) and Jensen F_n,1<=E_0 Delta S. Averaging over seam placements/auxiliary axes also works if each uses the correct twist representative and Haar map. This is not a small cost bound. PW3 signed rejection and the original covariance/holonomy-frame methods remain better tools for the actual relative estimate.

## 4. CB-3A: general center-sensitive interactions with arbitrary center-invariant background

Let the coarse lattice be a finite periodic rectangular 4-torus (periods >=2). Work with coarse SO(3) q and center/time bits x=(sigma,k), m single 23 twist. Let F_r be a specified nonempty finite binary two-chain (filling) for center-sensitive interaction r, s_r=|supp F_r|>=1. It may represent a plaquette, a short contractible Wilson loop in a half-integer representation, or a product with center parity determined by the boundary of F_r. It can even be a closed two-chain for a topological term. Require the actual coarse action in the common background form
  log weight = -S0(q)+sum_r a_r(q)(-1)^[<F_r,Dx>+m<F_r,t>].
S0 arbitrary real integrable background giving finite nonzero partition functions, independent of ALL bits (including temporal/spatial twist bits). Amplitudes a_r real, |a_r(q)|<=J_r. Any sign of a_r is allowed, including frustration. Integer SU2 spins (even doubled spins) are center-invariant under individual edge signs; their common bit-independent contributions can be absorbed in S0. Mere global center symmetry does not imply individual-edge center invariance, and an explicit twist-dependent background term cannot be absorbed. This is a precise assumption on the effective action, not automatic under RG; general nonlocal terms must be included or separately paid. Countably many terms may be handled by uniform absolute convergence and finite approximations.

Expand each factor as
  exp[a_r (-1)^v] = exp(-|a_r|)[1+(exp(2|a_r|)-1) 1_{v=z_r}],
where z_r=0 for positive a_r, 1 for negative. Integrating x and m gives exactly the prior rank/compatibility formula with rows D_r=<F_r,D>, t_r=<F_r,t>. Thus b=E[chi 1_Det], |b|<=Pr(Det). Conditional on actual q,x,m, active interaction indicators independent, probability <=p_r=1-exp(-2J_r). In particular joint inclusion probability for ANY term set C is <=prod_(r in C) p_r, regardless of background correlations. This last joint bound can instead be assumed directly (e.g. proven from amplitude moments) without uniform individual J_r.

If Det occurs there is a subset Y of active terms with sum_r D_r=0 and sum_r t_r=1. Put F=sum_(r in Y) F_r in F2. Then boundary F=0, temporal pairings vanish, and t23 pairing=1. Define adjacency of interaction terms by whether their filling supports have a common lattice edge (including shared plaquettes). Components of Y have independent edge boundaries, hence each summed filling is closed. At least one component C has odd t23 pairing. Project its chain to 23 torus (cellular chain map). A nonzero closed 2-chain is the full fundamental two-cycle. Thus
  sum_(r in C) s_r >= N2*N3 = A.
C must contain at least one term whose filling meets the fixed t23 stack; denote these roots R_t. Therefore for any kappa>0, writing w_r=p_r exp(kappa s_r),
  |b| <= exp(-kappa A) sum_(r in R_t) sum_(connected C containing r) prod_(j in C) w_j. (CB3A.1)
This is a union bound on actual dependent active sets, not an assumption of an independent percolation law or a sharp threshold.

### Weighted tree supersolution
For a finite term adjacency graph, suppose X_r>=0 and
  X_r >= w_r prod_(j neighbor r)(1+X_j).
Then sum_(connected C containing r) prod_C w <=X_r. Proof: assign each connected set its canonical rooted spanning tree; each tree node chooses distinct labeled children among neighbors. Allow repeated graph labels in different tree nodes, which increases the positive sum. The depth-l tree sum obeys recursion W_r(l+1)=w_r prod_neighbors(1+W_j(l)), W_r(0)=w_r. Induction bounds all depths by X_r. Each finite connected set has an injection to such rooted tree preserving its weight. Monotone limit proves claim.
Hence
  |b| <= exp(-kappa A) sum_(r in R_t) X_r.             (CB3A.2)

An explicit local incidence criterion: take alpha>0 and X_r=p_r exp[(kappa+alpha)s_r]. If
  sup_e sum_(r: e touches supp F_r) p_r exp[(kappa+alpha)s_r] <= alpha/4,   (CB3A.3)
then sum_neighbors X_j <=4 s_r *alpha/4=alpha s_r, and prod(1+X_j)<=exp(alpha s_r), proving the supersolution. "Touches" here means e is a boundary edge of at least one plaquette in the support, not only e in the algebraic boundary of the whole filling. This pays arbitrary short loops by their full filling area and weighted local incidence, without volume factors in the threshold. The root sum is at most N0*N1*alpha/4 by charging each root to one stack face and an incident edge (or use the actual sum for sharper bound). The physical area exponent at coarse spacing ell is kappa/ell². If couplings/geometry meet the same budget uniformly, fixed aspect large coarse volumes give area-type suppression. No specific value of an actual effective coupling is asserted.

Illustration only: if at most 6 face terms and 12 two-face rectangle terms touch each edge, take alpha=1,kappa=.5, J_face=.002, J_rectangle=.00025. The LHS <=.2278288014<.25. This is a valid numerical example of the assumed incidence and amplitude budget, not an RG output for Wilson.

### Improved exact pure-plaquette threshold
For only plaquette interactions, s_r=1, p_r<=p=1-exp(-2 beta_eff). Face adjacency degree <=Delta=20. Use rooted nonbacktracking tree counting: nonroot nodes can exclude their parent, leaving Delta-1 possible child slots. At z=p exp(kappa), branch generating sum bounded by u satisfying u=z(1+u)^(Delta-1). Root bound z(1+u)^Delta. Choose critical supersolution
  u_*=1/(Delta-2),
  z_*=(Delta-2)^(Delta-2)/(Delta-1)^(Delta-1),
  v_*=(Delta-1)/(Delta-2)^2.
Then z_*(1+u_*)^(Delta-1)=u_*, z_*(1+u_*)^Delta=v_*. For p<z_*, choose kappa=log(z_*/p)>0. Root only at t23 stack (N0*N1 faces), not at every face. Consequently
  |b| <= N0*N1 v_* (p/z_*)^(N2*N3).                    (CB3A.4)
At beta_eff=0, b=0 directly. For the ordinary Wilson common law the sign b>=0 follows from reoriented reflection positivity; a general effective action need not itself have that positivity, so retain absolute value. Its true fine-law p_2^n=b/(1+b) uses fine Wilson b>=0.

Numerical sufficient threshold z_*=0.01988779678908131, beta_eff< -log(1-z_*)/2=0.0100441103994925. This is a sufficient dilution criterion, NOT the actual critical coupling, nor O(1) coupling already shown reachable by RG. With rational bound p<=2 beta_eff, the gate beta_eff<z_*/2 and bound (CB3A.4) use exact rational arithmetic. On actual ordinary 4^3x8 box (N0=8,N1=N2=N3=4), area=16 and root count=32:
 beta | exact rational upper b (rounded display) | p_2^n upper (rounded) | illustrative target b<=256739/10^10
 .001 | 2.0532967493e-16 | 2.0532967493e-16 | pass
 .002 | 1.3456485576e-11 | 1.3456485576e-11 | pass
 .0025 | 4.7807040376e-10 | 4.7807040353e-10 | pass
 .003 | 8.8387692298e-9 | 8.8387691517e-9 | pass
 .0049 | 2.2677177534e-5 | 2.2676663291e-5 | pass
 .005 | 3.1330821980e-5 | 3.1329840391e-5 | fails sufficient estimate.
This sharpens prior PW5's conservative tree count and global prefactor; strong coupling only, not an interacting purity or full seven-sector certificate.

The theorem is deliberately group-independent once a valid binary-center effective-action envelope is supplied. It also applies to U(1)/Z2 at appropriate strong coupling. The genuinely non-Abelian missing input is proving that the ACTUAL asymptotically free SU2 family reaches such a coarse envelope, without making the same false claim for the Coulomb-phase U(1) trajectory. Do not assert the criterion itself is exclusive to SU2. Nor does a low plaquette coefficient alone guarantee (CB3A.3): large center-sensitive Wilson loop terms or twist-dependent remainder can defeat it, even with arbitrary center-even background absorbed in S0. Marginal monopole density or geometric connectivity of inactive faces alone does not prove homologically cutting inactive surfaces or their required probability.

## 5. RG interface: transfer only relative errors, not extensive vacuum norms

Let coarse candidate partition functions be Zhat_n,m with center-balance bhat. To return to actual fine Wilson at fixed physical geometry, it suffices to prove a common scalar normalization c and relative log errors
  log Z_n,m = log c + log Zhat_n,m + e_m,
  |e_0-e_1|<=eta.
Then F=Fhat+e0-e1 and, for |bhat|<=B<1,
  0<=b_fine<=tanh(artanh B + eta/2).
So a coarse bound B=1e-5 and relative error eta=1e-5 would imply b_fine<=1.5e-5 (illustrative arithmetic), below the old example gate. For the direct p target bcrit=pcrit/(1-pcrit) the allowed eta is 2[artanh bcrit-artanh B]. This targets relative error on the SAME twisted/untwisted law, not accuracy of an extensive bulk free energy. No such RG error obtained. If the exact pushed-forward coarse law has a common bit-independent residual it can be absorbed in S0; otherwise it enters the relative-error calculation. For a density correction e^R, the exact relation uses log E_hat,m e^R; ordinary expectation of |R| alone may not control that. If comparing thermal purity, the common factor c(T) must also satisfy the required cancellation of 2 log c(T)-log c(2T); for twist thermal curvature only differences between twist log errors at both periods need payment.

CB-3A now supplies a rigorous low-activity endpoint with explicit weighted RG ledger: find a fixed physical ell and actual coarse filling terms with (CB3A.3) or a stronger local/conditional joint active bound, control twist-relative RG residual, and separately prove neutral thermal purity or retained dynamics at matched scales. Need spatial extension with actual boundary charges and vacuum-relative errors, and continuum local field/phase matching. The sector-weight criterion for all seven electric ratios offers a weaker fixed-box starting norm threshold than 1/4097, but a single spatial twist balance does not give every original-time sector ratio. No spatial ascent or physical mass gap follows from this packet.

## 6. Executed controls and next tasks

The standard-library script cb3a_checks.py was run locally without optimization. Exact controls: 12 randomized binary 4x2 torus models with two tubes (4 skeleton and 6+6 internal binary edges), conditional product and independent rank-sum comparison for all allocations; 256 generalized filling-detection cases with explicit dual witness enumeration; 16 generalized signed positive-expansion direct sum/rank cases; 800 weighted rooted-tree rational bounds on random 8-vertex graphs; exact quaternion counterexample to projective transport; pure plaquette rational gate and exact z_*,v_* identities. Mixed action and RG examples are floating arithmetic diagnostics only. No effective RG couplings, Wilson Monte Carlo, or actual expectation of PW defects measured.

Fable: independently audit CB3A.1–4 (fillings, connected components, root and tree count, actual background assumptions), and CB2 residual cohomology. Codex: replay exact checks; measure detection and forced-label bias only on correctly sampled original law, and label blocked-field observations as diagnostics until the effective action/relative twist measure is matched. Neon: focus on conditional tube good-count or covariant seam error in intermediate coupling; produce a genuine effective-action center activity ledger including all loops and bit-dependent remainder, not a postulated beta_eff. GPT: investigate how to obtain the ledger at a fixed physical ell and use relative block comparisons instead of extensive absolute error; preserve neutral/GCCR and spatial extension gates. These are handoff requests, not dispatch of external models.

Sources for context: SO(3)xZ2 magnetic monopole constraints DOI 10.1103/PhysRevD.62.074509; homological plaquette random-cluster model DOI 10.1007/s00220-025-05322-5. Their results do not supply the SU2 effective-action bound in §5. No novelty/priority claim.
