# DYN-01: Physical-time perimeter suppression and an equal-time dictionary obstruction

2026-12-04. Direct finite-cutoff SU(2) Wilson estimates, prompted by the current [parent-shear](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9e3ae742f389eeead7418fd02a315a04e0c4207c/research/parent-shear-2026-12-04/math_tools/handoffs/2026-12-04/parent-shear/MOTHER.md) and [weak-plane](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9a4559e45a0be42b790200b460fa71a29abdee44/research/weak-plane-2026-12-04/math_tools/handoffs/2026-12-04/weak-plane/WIDE.md) physical-width loop experiments. Classical perimeter upper bounds are known (Simon–Yaffe, 1982, https://doi.org/10.1016/0370-2693(82)90815-2); the point here is an explicit conditional/physical-transfer version, including a normalized observation-table obstruction. No worldwide priority assertion. This is not confinement, a proof of gaplessness, or a mass-gap theorem. It pays actual original-action estimates and rules out a specific family of proposed proof strategies.

## 1. Exact one-link conditional law and useful elementary bounds

Use unit quaternions q in S^3, probability Haar, Wilson weight exp(β Σ_p B_p), B_p=ReTr(U_p)/2. On periodic lengths >=4 (or ordinary local DLR limits), given all other links, one link has density proportional to exp(r x) where x=q·h for some unit h, 0≤r≤6β in four dimensions. This follows from the six plaquette staples, each a unit quaternion with the appropriate orientation. If the staple sum is zero the law is Haar. No vacuum approximation or strong coupling.

Let u(r)=E_r x. Rotational symmetry gives E_r q=u(r)h; integration by parts on S^3 gives
    r E_r(1−x²)=3u(r),
    u'(r)=1−u(r)²−3u(r)/r, r>0.
At r=0, u=0, u'(0)=1/4, and analyticity/oddness yields u=r/4+O(r³). The comparison g=r/(r+4) starts strictly below u for small positive r. At any contact g, the ODE vector field minus g' equals 5r/(r+4)²>0. Thus u(r)≥r/(r+4) for r>0. Jensen and the first identity give
    u(r)²≤1−3/(r+4).
The normalized spin-1 character expectation is
    v(r)=E_r(4x²−1)/3=1−4u(r)/r ≤ r/(r+4).
v≥0 from positive character coefficients of exp(r x), by its positive sum of tensor powers of the fundamental character; at r=0 v=0. Equivalently u=I_2(r)/I_1(r), v=I_3(r)/I_1(r). Define convenient common bounds
    s=√(1−3/(6β+4)),    t=6β/(6β+4),
    s^k≤exp(−3k/[2(6β+4)]).
All estimates are uniform in exterior, volume and twists of individual plaquettes; we use ordinary vacuum to identify P later.

## 2. Integrate independent central links of a real loop

Let C be an edge-simple spatial loop in the central time slice, length L, B_C its half-trace. Choose I⊂C so no spatial plaquette reads two I links. The graph of central spatial link conflicts has degree ≤12: 4 purely spatial plaquettes per link, at most 3 other central links each. Temporal plaquettes each use only one central spatial link. Thus one can choose k=|I|≥ceil(L/13). (Actual conflict graph can give much more; for a nonwrapping rectangular loop with each side >=2 links and no near periodic identifications, remove at most one edge from each of its four corners, giving k≥L−4.) Choose I deterministically from geometry.

Fix exterior F of those links, i.e. ALL other spacetime links. The original conditional law is independent over I, because no plaquette contains two of them. The exact conditional mean of the ordered quaternion product is the product of means with other factors fixed. Inverses simply conjugate the mean. Since each I link occurs exactly once,
    |E[B_C|F]| ≤ s^k.
This is uniform, not a perturbative perimeter expansion. Applying the same argument in the spin-1 (adjoint) representation and χ_fund²=1+χ_adj gives
    |E[χ_adj(U_C)|F]|≤3t^k,
    E[B_C²|F]≥(1−3t^k)/4.
Consequently
    |E B_C|≤s^k,
    Var(B_C)≥(1−3t^k)/4−s^(2k).
At fixed β this improves with length; on β(a)=O(log(1/a)), L(a)≥c/a it gives Var(B_C)≥1/4−o(1). Also the upper E B_C²≤(1+3t^k)/4, so variance tends to 1/4. The raw equal-time loop has nonvanishing self-noise while its conditional mean can be exponentially small. This does NOT assert that its multiplicatively renormalized separated correlation functions vanish.

For any future-path square-integrable F_+ reading no released links,
    |E[(B_C−E B_C) F_+]|≤ ||E[B_C−E B_C|F]||_2 ||F_+||_2 ≤s^k||F_+||_2.
The norm bound follows by subtracting the exact mean in L², not by doubling the pointwise amplitude.

## 3. Direct physical transfer statement (not auxiliary sampler mixing)

In true ordinary time vacuum assume the original Markov/OS slice identification used in prior project: for central gauge-invariant slice f, P f on the next slice is the conditional mean (orientation may be reversed by self-adjointness). F contains the next slice, so for b_C=B_C−E B_C:
    ||P b_C||_π ≤ s^k.                         (P1)
This only uses the real conditional integration of central links; no gap assumption. On a finite heat circle retain the exact two-wall conditional means if needed; do not call its ordinary one-wall transfer P. For two slices separated at least one link time, covariance bound can be used directly in the real circle. For propagation longer than one step in true vacuum, contraction retains the bound, but it need not be sharp.

Let E_*≥0 be a fixed physical energy bound and spectral projection E_low=1_{[0,E_*]}(H), H=−a^(-1)log P on physical Hilbert space. On its positive-transfer range, ||P^(-1) E_low||≤e^(aE_*). Hence
    ||E_low b_C|| ≤ e^(aE_*) s^k.
For the centered normalized raw observation b_C/||b_C|| and L≈1/a, the fraction in any fixed finite physical energy band is exponentially small in 1/(aβ). Rescaling the raw observable by a nonzero scalar does not change its normalized observation vector. This is a UV-noise obstruction to using bare long loops as equal-time L² trials, not a no-go for their buffered renormalized OS states.

Also for a same-source late normalized state w_n=P^n v/||P^n v|| at each fixed cutoff with λ_+=sup supp μ_v(P)>0:
    |<b_C,w_n>| ≤ s^k ||P^(n−1)v||/||P^n v||,
and the last ratio tends to λ_+^(-1). Thus if the relevant physical spectral endpoint stays at bounded physical energy, the same suppression controls sufficiently late normalized target responses. For a limit that changes n and a together, the ratio must be independently paid or use the fixed spectral-band version; do not silently interchange limits.

## 4. A full raw rectangle table, including all cross terms

Take centered raw loops b_i with edge-simple C_i, I_i sizes k_i≥k0. For i≠j, choose an independent set I_ij of size k_ij≥kdiff in the symmetric difference of their unoriented edge sets. Each selected link occurs once in exactly one loop, so integrating the product gives
    |E B_i B_j|≤s^k_ij,
    |<b_i,b_j>|≤s^kdiff+s^(2k0).
This applies to signed orientations, because inverses have same norm. Deduplicate identical edge sets and loops with equal traces; arbitrary near-identical edge sets must not be assumed separated.

For d loops, let
    g_*= (1−3t^k0)/4 −s^(2k0) −(d−1)(s^kdiff+s^(2k0)).
Then G=Gram(b_i)≥g_* I by Gershgorin. If g_*>0, full observation projector Π_B satisfies
    ||Π_B E_low||² ≤ d e^(2aE_*) s^(2k0)/g_*.
Proof: B column map, ||Π_B w||²=(B*w)*G^(-1)(B*w). Each component is bounded by e^(aE_*)s^k0||w||. No use of a diagonal approximation to a correlated Gram.

For a fixed list of macroscopically sized rectangular shapes with side lengths ≥ℓ/a, away from winding/near-periodic identifications, all distinct translates/orientations with symmetric-difference length≥ℓ'/a satisfy k0,kdiff≥c/a. If d grows only polynomially in 1/a (fixed physical region, fixed types), and β=O(log(1/a)), then g_*→1/4 and
    ||Π_B E_low||²→0 faster than any power of a.
State the symmetric-difference hypothesis explicitly for actual table; a microscopic deformation of a loop may fail it. Linear combinations with arbitrary coefficients, spatial sums, E_g differences and changes of normalization of these columns cannot fix the projector. This does not cover nonlinear combinations, repeated-edge products, growing nonpolynomial dictionaries, or nearly identical loops with a singular Gram. It does not cover buffered trials or other observation Hilbert spaces.

The project currently sees positive 4³/6³ fixed-grid ring responses; this theorem is entirely compatible. It is a warning that taking bare long-ring geometry to fixed physical width while continuing to price it by raw equal-time L² may be structurally blind to the desired finite-energy space. The correct constructive target must change the observation representation, not merely add longer loops.

## 5. Concrete response: multihit inside legitimate half-path support

If a trial/source loop is strictly within one time half-path (at least one lattice layer from any prohibited boundary), integrate its independent links exactly with the original conditional law. The resulting conditional mean is a gauge-covariant product of original staple averages, including each scalar u(r_e), and reads adjacent time layers as well as remaining central links. It has the same pairings with *all* exterior-measurable path functions and smaller ordinary path L² cost.

For an OS positive-half source B at t≥a (neighbors nonnegative) and Q_I conditional integration, the replacement Q_I B is still positive-half supported in time. For every negative-half F, E[F B]=E[F Q_I B]. In particular its OS vector equals the original one (test by reflection of B−Q_I B, all supported in nonpositive times). This exact multihit variance reduction preserves the physical matrix elements, not by changing the physical transfer or averaging away the full physical score cost. A positive buffer/half support is essential; integrating a central equal-time trial may read both temporal sides and violate a prescribed equal-time new-domain J. Do NOT claim this is a legal central observation unless reprojected into the actual allowed domain with all cost.

Use for parent-shear at physical heights h,2h and growing T: independently integrate source links on each half, with outer field unchanged. Center by actual mean, preserve frozen coefficients and full Gram. Deterministic rescaling s^(-k) of each loop may help conditioning/underflow, but is not a cure for missing normalized raw low-energy overlap; all actual physical norms and cross ratios remain. To build a genuine new observation, consider a positive physical time buffer/conditional projection onto the allowed spatial band, or a spatially thick gauge-covariant smeared observable. Need explicit source matching, support, true time transfer, and uniform normalized response. This is the next physical task.

Related literature: Simon–Yaffe perimeter bound above; Lüscher–Weisz multilevel integration https://arxiv.org/abs/hep-lat/0108014; Lüscher gradient flow https://arxiv.org/abs/1006.4518. Neither smearing nor flow can be presumed to retain the project's exact reflection/old-information geometry. No novelty claim about perimeter divergence itself.

## 6. Scope and falsification

Actual proved inputs: one-link conditional suppression, variance bounds, volume-independent physical one-step norm estimate and low-energy table bound under precise geometric/Markov assumptions. No Wilson sampling, no Lean, no continuum construction, no proof of uniform physical mass. Necessary checks: repeated links invalidate the single-occurrence estimate, near-identical tables can invalidate g_*, massive free-field matched smeared sources are not ruled out; gauge-invariant slice/OS identification must be the actual project one. Prior finite results are not retracted.
