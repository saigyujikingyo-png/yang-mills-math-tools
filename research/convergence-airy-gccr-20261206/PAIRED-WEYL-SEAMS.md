# P1 paired Weyl seams: an actual measure-preserving twist exchange, dilute-surface bound, and dense-topology gate
2026-12-06. Additive draft based on 13702de32dda444ec875251a50b1ec9ccdd4650a. Inputs: NEON-III-CENTER-BALANCE and sector-weight-20261206/UPSTREAM-NEON3-INTEGRATION.md, SECTOR-TIME-AMPLIFICATION.md. The latter independently reviewed the reduced-model localization and active constraint identities. This packet supplies a concrete exchange on the ORIGINAL joint Wilson law (not a claimed low-cost exchange on the marginal active-set law), its exact rejection identity, a strong-coupling area estimate, and a topological locality obstruction. New results await independent review. No new external model session or Lean proof; no four-dimensional weak-coupling production or continuum gap.

## 0. Same physical target and common normalization
Finite periodic 4D Wilson torus with periods N0,N1,N2,N3>=2, independent positive-direction links. Temporal twists k in F2^3 and one spatial twist m=n23 in F2 are averaged with uniform weights. Choose coclosed stacks t_ij supported on ij faces with x_i=N_i-1, x_j=N_j-1. Corrected plaquette Q_p=(-1)^(k.t0+m t23)_p U_p. Use Boltzmann exp(beta sum_p ReTr Q_p/2). The same action scalar normalization for every background is understood. Let nu be its normalized common probability on (U,k,m), and s=(-1)^m.
  b=E_nu s=(Z_n,0-Z_n,1)/(Z_n,0+Z_n,1)>=0
  p_2^n=b/(1+b).
The sign uses the independently reviewed coordinate-even reorientation comparison. Previous active-set representation gives b=E_ref[chi 1_D], D forced twist-detection event, but high beta at fixed finite geometry forces D with high probability. We therefore need balance, not simply absence of cycles. The newer sector-time amplification result also supplies a less stringent direct target: neutral purity u*>1/2 and all seven charged trace ratios r*<u* yield fixed-time norm <=max(1-u*,r*)/u*. A single spatial twist imbalance alone is not those seven original-time ratios. No volume/refinement input has been obtained from this algebra.

## 1. PW1: construct a genuine non-Abelian label exchange
Let E_2,E_3 be the wrap links in directions 2,3. Their removal leaves a connected graph. Choose a fixed spanning tree avoiding them. Maximal tree gauge fixing by vertex transformations sets its links to I. For gauge-invariant integrals (including every signed Wilson plaquette action), normalized Haar measure reduces to product Haar on non-tree links: solve the gauge matrices recursively along the tree, use left/right Haar invariance on each remaining link, and integrate the gauge matrices out. A residual global conjugation need not be fixed. This is an integral identity, not a globally smooth quotient chart.
In these coordinates choose A,B unit imaginary SU2 quaternions with A B=-B A (A²=B²=-I), e.g. i sigma1,i sigma2. They may also be chosen as a measurable orthogonal pair of axes depending only on the links outside E2 union E3. Conditional on the outside, multiplication preserves product Haar on all cut links. Define J:
  U_e -> A U_e on E2; B U_e on E3; U_e unchanged otherwise;
  k -> k, m -> m+1 mod2.
J preserves the underlying product Haar and uniform bit measure, flips s, and J² is the pair of full center cut flips, with k,m unchanged. J^4=I, and J² leaves every plaquette unchanged. Thus J² preserves the physical common density. This is a measure-preserving involution modulo the two center cut symmetries. It is defined on all fluctuating configurations, not only classical twist eaters. With adaptive axes the unchanged outside variables make the same statements valid. No claim that J preserves nu itself.

### PW2. Exact local cost; paired commutation/anticommutation at the intersection
Use unit quaternion Euclidean chord norm. For a face p=(x,i,j), i<j, write a=U_i(x), b'=U_j(x+i), c=U_i(x+j), d=U_j(x), P=a b' c^-1 d^-1. Let cut status refer to its two parallel edges (both are cut or neither). If no cut, P unchanged. If just direction i is cut by R, P' = R a b' c^-1 R^-1 d^-1; compare to R P R^-1. Error <=||R^-1 d R-d||. If just j is cut by R, P'=a R b' c^-1 d^-1 R^-1; compare to R P R^-1. Error <=||R^-1 a R-a||. The tangent link in each single-cut cost is outside both cut sets (so unchanged by J). A signed temporal twist multiplies both sides by the same center sign, preserving the bound.
If both directions are cut, necessarily i=2,j=3 and p is in the twist stack. Now
  P'=A a B b' c^-1 A^-1 d^-1 B^-1.
Define
  delta_p = min_{epsilon=+/-1} [||B^-1 a B-epsilon a||+||A^-1 d A-epsilon d||].
Move B left across a and A^-1 right across d^-1 using the same sign epsilon; the two epsilons cancel, and A^-1 B^-1=-(AB)^-1. By unitary norm invariance and the triangle inequality,
  ||P' + (AB) P (AB)^-1|| <= delta_p.
The toggle of m cancels this minus sign in the corrected plaquette. Thus for each affected face,
  ||Q_p(Jx)-R_p Q_p(x) R_p^-1|| <= delta_p(x),
with R_p=A,B or AB as above. The two-sign minimum matters: for the exact paired flat configurations all costs vanish, both before and after applying J. Furthermore delta_p(Jx)=delta_p(x): at the intersection replacing a by A a, d by B d interchanges epsilon=+ and -, because A and B anticommute. Outside the intersection tangent variables are unchanged. This symmetry holds with adaptive axes fixed by the unchanged complement.

Let S be affected faces, H(x)=sum_{p in S}||Q_p(x)-I||² and E(x)=sum_{p in S}delta_p(x)². Then
  Delta(x)=log[w(Jx)/w(x)]=-(beta/2)(H(Jx)-H(x)),
  |Delta| <= (beta/2) sqrt(E) (sqrt(H)+sqrt(H o J))
          <= beta [sqrt(E H)+E/2].
Proof: corrected quaternion half-trace=1-||Q-I||²/2. Compare vectors of deficits in the direct sum Euclidean space after conjugations. Reverse triangle inequality gives |sqrt(H')-sqrt(H)|<=sqrt(E), then difference of squares. This is an actual local relative-action bound, not a total volume perturbation. E is a cut misalignment cost with a simultaneous sign choice at the intersection. Both H and E involve all crossing temporal and spatial faces with their actual corrected signs. For a temporal-first spanning tree, non-wrap temporal links can all be set to I before connecting the spatial tree at t=0; single-cut faces with those tangent temporal links then have exactly zero defect. This reduces the set of possible temporal costs without claiming other costs are small. Remaining dependence on tree/gauge choices must be optimized or estimated.
In U(1), these cut multiplications commute; the double-cut commutator minus sign is absent. They leave all plaquette phases unchanged, so do not cancel a spatial twist toggle. This distinguishes the algebraic mechanism, not a proof of confinement.

### PW3. Exact rejection and relative overlap budget
Because w(J²x)=w(x), Delta(Jx)=-Delta(x) and d(J_*nu)/dnu=exp Delta(x). Write alpha(x)=min(1,exp Delta(x)). Change variables by J in the common integral: the accepted measure min(w(x),w(Jx)) is invariant under J and s is odd. Hence
  b=E_nu[s(1-alpha)],
  0<=b<=1-E_nu alpha=TV(nu,J_*nu)
       =E_nu tanh(|Delta|/2).
The final identity uses J symmetry: (1/2) E|1-e^Delta|=(1/2) E[(1+e^Delta)tanh(|Delta|/2)]=E tanh(|Delta|/2).
Combining PW2 and concavity of tanh on nonnegative arguments, when finite,
  b <= tanh[(beta/2)(sqrt(E_nu H * E_nu E)+ (E_nu E)/2)].
One may instead keep the full bounded nonlinear expectation or signed rejection difference, which can be much sharper. The Haar measure is on actual gauge-fixed U,k,m, not on the already marginalized active constraints; b is exactly the same ratio. The map can be lifted by resampling B from its conditional law, but no assertion that it preserves D or swaps every forced marginal label pointwise is needed.
For the illustrative single-twist p target 2.56733358029e-5, sufficient b<=2.56739949399935e-5, or |Delta|<=5.13479898913e-5 a.e. (stronger than necessary). This is an explicit error budget; no weak-coupling expectation bound at fixed physical size is proved. The exact signed rejection is a useful alternative estimator if absolute overlap is too costly.

## 2. PW4: a sharp locality obstruction in the active-set representation
Use D_B, t_B and compatibility as in NEON III. A detecting witness is a binary plaquette 2-cycle y supported in B, annihilating temporal twists, with <y,t>=1. Each such y fixes chi=(-1)^<y,z>. If an exchange changes q or B but leaves every link and every active plaquette of a detecting witness untouched, it cannot change chi (for the same lift convention). More generally, unchanged z on the witness is sufficient.
At full B there are exactly N0*N1 coordinate 23 planes in the standard disjoint family, one at each pair (x0,x1), each a detecting witness. Each direction-2/3 link is in at most one such plane; a direction-0/1 link is in none. Thus a swap from full B to a forced B' of opposite chi must change at least one link or delete at least one face in EACH plane. In particular the number of such modifications is >=N0*N1. For deletion-only to make t_B lie in im D_B, the lower bound is sharp: delete the N0*N1 faces of the t23 stack, so t_B=0. This is a topological support-count obstruction, NOT a lower bound on action or physical tunneling energy. In the physical continuum the raw support count diverges; the error must therefore be relative and collective, not bounded by an unweighted count of modified fine links.

A complementary limitation of PW1: the map leaves all transverse (0 and 1) loops built from their links unchanged. A generic untwisted flat holonomy with noncentral P0 or P1 cannot be mapped by it to a flat single-twist configuration. In a flat single-twist configuration P2,P3 anticommute, so any commuting P0,P1 must be central. Thus the exact zero-cost pair of special flat representatives does not extend to the full periodic classical vacuum manifold. The actual Perron/thermal toron concentration must be controlled; one cannot assert overlap from the flat representatives.
More generally for any J-invariant measurable Y, TV(nu,J_*nu)>= E|E[s|Y]|: test TV by the bounded function s sign(E[s|Y]), which reverses sign under J. This is a necessary cost of fixing transverse data; a map which also moves those variables could be needed. No bound on the conditional imbalance of actual Wilson loops is asserted.

## 3. PW5: rigorous dilute active-surface suppression on the original four-dimensional law
This is a separate actual strong-coupling bound from the positive active expansion, not an extrapolation of the two-square spectrum.
Conditional on actual (U,k,m), active bits are independent; on a matched plaquette the active probability is 1-exp(-2 beta |h_p|), and on an unmatched plaquette it is zero. Hence for any fixed set C of faces,
  Pr(C subset B | U,k,m) <= p_act^|C|, p_act=1-exp(-2 beta).
This domination survives the complete background and SO3 average.
If D occurs, there is a detecting closed mod2 surface y. Decompose its support into components joined by shared edges; each component is closed since an edge cannot belong to different components. At least one component has odd t23 pairing. Project the cellular chain onto the 23 torus (drop degenerate cells); this is a chain map. Its projected 2-cycle has odd coefficient on the cut face, hence is the full fundamental 2-cycle. The component therefore contains at least A=N2*N3 plaquettes. Temporal pairing of the component is not needed for this necessary condition.
The face adjacency graph has maximum degree <=20 (4 edges per face, 5 other faces per edge in d=4). Number of connected s-face sets containing a fixed root is <=(4*20)^(s-1): choose a canonical ordered spanning tree, encode its plane-tree shape (Catalan <=4^(s-1)) and the neighbor index for each oriented tree edge (<=20 choices). This is an upper bound, not an independence claim. Union bound gives, with Np=6 product_i N_i and 80 p_act<1,
  0<=b<=Pr(D)<= Np p_act (80 p_act)^(A-1)/(1-80 p_act).
Use p_act<=2 beta to obtain a fully rational acceptance gate at rational beta with 160 beta<1. In comparable growing lattice lengths this is area-type suppression of the ACTUAL common-law imbalance, with no independent sector normalization or density-of-states estimate. It is an extremely conservative strong-coupling estimate, not the continuum Wilson weak-coupling trajectory. Standard vortex free-energy/strong-coupling confinement are established topics (e.g. https://arxiv.org/abs/hep-lat/0002004 and https://arxiv.org/abs/hep-lat/0409019); no novelty claim.
At actual geometry N0,N1,N2,N3=(8,4,4,4), A=16, Np=3072, exact rational arithmetic gives:
 beta=1/1000: b <= 8.432797290838653e-12, p<=8.43279729076754e-12;
 beta=1/500: b <= 6.826875216647318e-7, p<=6.826870556027977e-7;
 beta=1/400: b <= 2.74877906944e-5, p<=2.748703513653136e-5.
First two pass the illustrative b budget above; third fails this sufficient estimate only. Decimal displays rounded, exact rational comparisons in checker. This certifies a single projected twist ratio at the listed tiny beta, NOT all seven electric sectors, the interacting neutral purity, or a continuum mass gap.

## 4. Concrete next theorem and stop rule
The two proven mechanisms give b<=min{dilute active-surface bound when valid, PW3 exchange overlap cost}. Weak-coupling fixed-physical-scale regime lies outside the simple dilution gate. Need a genuine multiscale non-Abelian relative estimate:
 - optimize covariantly transported A,B fields on the two seams using the real frozen complement and retain full gauge/center consistency;
 - allow transverse holonomy changes where PW4 shows a fixed-complement map has a structural mismatch;
 - use paired thermal time/curvature 2F(T)-F(2T) to avoid paying linear vacuum costs, but do not assert that it follows from small seam action at a fixed cutoff;
 - derive a law-specific coarse distribution with dilute detecting surfaces OR a controlled exchange/rejection estimate for its forced labels, with an explicit partition-ratio error transfer from the original Wilson family.
Neither reducing the bare beta by decree nor replacing the conditional law by independent plaquettes is permitted. Need same k,m backgrounds, complete Hilbert space, neutral field matching and independent spatial extension. Whole trace smallness in arbitrarily large volume is not necessary; use sector-time direct contraction and GCCR where appropriate.

## 5. Actual execution and provenance
Local container script /mnt/data/neon4/paired_seam_check.py was actually run twice, final version including all checks. Three geometries (2,2,2,2), (2,3,4,3), (3,2,3,4), 12 configurations each including both exact flat representatives; total 11520 plaquette tests; maximum per-face excess above analytic defect bound 8.88e-16; defect symmetry error zero; maximum summed energy identity discrepancy 8.35e-14. 4096 exact Fraction orbit/rejection identities passed. Incidence degrees 18,20,20 and deletion distances 4,6,6 verified. Strong-coupling gate tested using exact Fraction; displayed approximations above. Random finite checks are not independent theorem verification or interval proof of interacting expectations. No Monte Carlo estimate of physical nu or optimized seam axes was run.
Pinned external references for context: T.G. Kovacs and E.T. Tomboulis, Phys.Rev.Lett.85.704 (2000), DOI 10.1103/PhysRevLett.85.704; Tomboulis, arXiv:hep-lat/0409019; Kanazawa, DOI 10.1016/j.physletb.2008.11.017. These concern vortex free energy, not a certification of the new PW1-PW5 arguments.
