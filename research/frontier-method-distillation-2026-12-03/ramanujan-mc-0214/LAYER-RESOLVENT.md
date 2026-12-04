# RMC-03 — Source-adaptive resolvent correction instead of the full-layer area cost

2026-12-04, source [weak-plane LAYERS](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9a4559e45a0be42b790200b460fa71a29abdee44/research/weak-plane-2026-12-04/math_tools/handoffs/2026-12-04/weak-plane/LAYERS.md), [translated-predictor AREA](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9adbb734371a7a39d72da8b2c978c047688e73b3/research/translated-predictor-2026-12-04/math_tools/handoffs/2026-12-04/translated-predictor/AREA.md). Also [PINNED-KRYLOV](../ramanujan-bundle-1204/PINNED-KRYLOV.md). Motivation: Laughlin relative errors and the preceding physical bridge resolvent. This is a conditional variational improvement to the finite-volume three-layer correction, not a physical gap.

## 1. Center the old layer and exploit stationarity exactly

Use the same three consecutive spatial layers J (including both time walls if working in the original heat circle). Let A_- and A_0 and A_+ denote their individual old-layer information, U the one-layer unitary translation; A_0 is the middle. Let m be the same centered translation-invariant target (all frozen time combinations). Then ||P_{A_-}m||=||P_{A_0}m||=||P_{A_+}m||, and more generally their full target Gram matrices agree. The total actual increment V=||P_Jm||²−||P_{A_-}m||² is unchanged when the old projection is replaced by the middle A_0. This is ONLY true for the stationary target and the given translated full information, not a local nonzero-momentum wave or an arbitrary old half-space. It permits symmetric correction within the same J.

Write E=P_{A_0}. Define the *lazy* symmetric translation average
    S=(2I+U+U*)/4,  0≤S≤I,
and on the centered invariant-gauge old space
    T=E S E,   R=(I−E) S E.
T is positive self-adjoint contraction, maps old space to itself. S maps any old function into the three-layer information; for every translation-invariant m, <m,(S−I)w>=0. 
    R*R=E S² E−T² ≤T−T².
This is an exact operator inequality, no area comparison needed.

For a legitimate three-layer test word g, q=Eg and any old function w, set
    g_w=g+(S−I)w.
It stays J-measurable, with EXACT original response <m,g_w>=<m,g>. Its old residual and new norm are
    E g_w=q−(I−T)w,
    (I−E)g_w=(I−E)g+Rw.
Therefore
    sqrt(V) ≥ (|<m,g>|−sqrt(D)||q−(I−T)w||)_+ / ||(I−E)g+Rw||,
where D=||m||²; if denominator zero, the positive numerator is impossible. This is simply Cauchy on the same target. For rigorous numerical use C_- and D^+, H_w^+, W_new^+ in the correct directions; not a substitution of one source's denominator. The corresponding matrix bound uses all target directions and Gram cross terms, not separately optimized incompatible coefficients.

## 2. A resolvent that trades correction cost against the slow old-layer spectrum

Let ε∈(0,1] be chosen/frozen. Optimize the upper-bound objective
    J_ε(w)=||q−(I−T)w||²+ε <w,T(I−T)w>.
By spectral calculus, a minimizer is
    w_ε=[I−(1−ε)T]^-1 q.
At t=1 the objective is constant; this bounded choice is still valid. The minimized objective is exactly
    E_ε(q)=<q, ε T [I−(1−ε)T]^-1 q>.
Proof: on each t, complete the square of |1−(1−t)p|²+ε t(1−t)|p|². The optimum p=(1−t+εt)^-1 and value εt/(1−t+εt). Hence
    ||E g_{wε}||² ≤ E_ε(q),
    ε ||R wε||² ≤ E_ε(q),
    ||(I−E)g_{wε}|| ≤ ||(I−E)g||+sqrt(E_ε(q)/ε).
This is a restricted spectral budget on the actual old projection q, not an exponential worst-case bound on all old-layer functions. For a finite trial table replace q by the column map and use the same operator function; the identities hold in Loewner form. Choose ε and candidate on independent training or pay joint selection.

For any 0<δ≤1,
    E_ε(q) ≤ ||1_{T>1−δ} q||²+(ε/δ)||q||².
Thus bad near-one old-layer spectral weight, not the total area, governs the cost. The kernel at t=1 cannot be corrected by translation: E_ε retains its weight. On the orthogonal complement, E_ε tends to zero as ε↓0, but ||R wε|| can diverge. This is a quantitative obstruction, not a proof of uniform response.

## 3. Finite polynomial implementation and certified spectral budget

For 0<ε≤1 the inverse is a norm-convergent Neumann series. Use
    w_{ε,n}=Σ_{k=0}^{n−1}(1−ε)^k T^k q,
with tail norm ≤(1−ε)^n ||q||/ε. The old residual, true correction norm and exact response can be measured by the fixed finite powers, or use R*R≤T(I−T) as a conservative upper budget. Since q=E g, T uses genuine conditional completion of old information followed by the lazy spatial shift; a finite sampler that fixes more than the layer is NOT automatically T. Use original conditional laws or rigorously bound each substitution. No artificial transfer gaps or lost cross terms.

Simpler exact finite certificate: w_n=Σ_{k<n}T^k q, old residual T^n q; ||R w_n||²≤ n ||q||² (because t(1−t^n)^2/(1−t)≤n). This is a polynomial-in-depth cost, even if the global maximal correlation is almost one. Actual H_n=||T^n q||² must be paid from same frozen candidate; no guarantee it falls fast enough.

## 4. An alternative finite-table diagnostic for the real increment

For a source table m, first learn q_m=P_A m. For J projection f=P_Jm, all translated old projections have the same norm, and each lies in J. For any finite set of translated layers inside J, let q_i=U^i q_m, k=number, qsum=Σ q_i. For scalar directions:
    <f,qsum>=k ||q_m||²,
    ||f||²≥k² ||q_m||^4/||qsum||².
Hence V≥||q_m||²(k²||q_m||²/||qsum||²−1). This measures the actual translation-coherence of q_m rather than the worst layer angle. If q_m=0 this diagnostic gives zero but V may equal ||f||²; it is complementary to a lower bound on ||f||² from direct J trial response minus a rigorous upper bound on ||q_m||² (PINNED-KRYLOV). Cannot claim that zero predictor differences imply zero innovation.

## 5. What to run

Latest weak-plane: first direction 3.733%/3.197% working lower, weak direction undecided, area lower e^-cβL². 
- Keep the same static shear source, same 3-layer geometry (relabel old middle, verify exact translation), both target columns and their full Gram.
- Use old-layer conditional completions, symmetric shift S, n-depth or ε resolvent correction on connected long-ring/old-plane trial set. Freeze polynomial coefficients before independent validation. Evaluate original numerator (preserved exactly for actual old functions), residual H and new cost together.
- Compare directly to previous Neumann geometry with old at edge and its area bound. If q's spectral mass near t=1 dominates, report it, change to physical-width regions or other trial words; do not claim the area obstruction solved. A finite positive V not uniform as a→0.
- Combine source-specific old predictor upper with true conditional J response and with physical tube only after legitimate vacuum/OS matching.

M21 capsule: convert geometry to self-adjoint lazy translation by exploiting stationary target and relabeling an equal-norm old projection. Exact response-preserving corrector, R*R≤T(1−T), solve scalar resolvent tradeoff. This pairs the project’s Bridge-Operator rational function with the old-layer information geometry. Math is elementary once represented correctly; no claim of new general resolvent theory. No new Wilson data.
