# RMC-02 — Positive polynomial Wilson regulator and single-network Pfaffian selector

2026-12-04. Motivation: OpenAI Haldane finite exact initialization; OpenAI O(3) integrated comparison; previous bounded-sign trace. External existing methods: [Tensor Renormalization Group Study of the 3D SU(2) and SU(3) Gauge Theories](https://academic.oup.com/ptep/article/2025/3/033B06/8019795) (character expansion and tensor networks). The polynomial cutoff below is an explicit simple finite-dimensional regulator for certification, not a new continuum action or an assertion of an efficient contraction algorithm. It avoids assuming that a generic numerical character truncation preserves pointwise positivity and the relevant relative error.

## 1. Positive finite-rank cutoff with a global relative error

For SU(2) write B(U)=ReTr(U)/2 in [−1,1]. Use the shifted Wilson weight exp(β(1+B)), differing from ordinary by exp(β) per plaquette (same bulk normalization cancels in purity). Let
    W_M(U)=Σ_{k=0}^M [β(1+B(U))]^k/k!.
For any twist sign replace U by z_p U; same bounds apply. W_M≥1, and for β≥0:
    (1−δ_M) exp(β(1+B))≤ W_M≤exp(β(1+B)),
    δ_M≤ exp(2β) 2^(-(M+1)).
Proof: Poisson tail at x=β(1+B)∈[0,2β], use E2^Y=exp(x) and Markov's inequality. A fully rational safe tail is δ_M≤2^(2 ceil(2β)−M−1), using e<3<4. A factorial tail may give sharper M. Choose δ_M<1, and account for #plaquettes P=6 volume:
    (1−δ_M)^P ≤ Z_M(w)/Z(w) ≤1
on the shifted convention, uniformly in w. The ordinary Wilson partition has an extra exp(−βP), which cancels in all equal-volume ratios.

1+B has positive type: sum of trivial and fundamental SU(2) characters with nonnegative coefficients. Products decompose with nonnegative tensor-product multiplicities, so W_M has positive character coefficients and irreps only with highest weight l≤M. The twisted magnetic multiplication weight stays pointwise positive. The usual projected electric convolution remains positive on every axis; the nonzero spectrum of the transfer is finite rank, at most
    [Σ_{l=0}^M(l+1)^2]^(# spatial links)
before gauge projection (multiplication by the positive spatial factor does not increase rank). Thus the same full multi-axis and Pfaffian trace framework is available for the polynomial model. It is not being used as a different physical theory: compare back to the true Wilson partition ratios.

Using the previous bounded sign r≥1/8,
    |Z^-_M/Z^-−1|≤8 [1−(1−δ_M)^P]≤8Pδ_M.
Same-shape comparison, exact scalar normalization. For half cube P_1=P and full cube P_2=2P, if 16Pδ_M<1:
    |log Q^-_M−log Q^-| ≤2[-log(1−8Pδ_M)] +[-log(1−16Pδ_M)].
If 16Pδ_M≤1/2 this is ≤64Pδ_M. For desired log margin ε choose δ_M≤min(1/(32P),ε/(64P)). At fixed physical reference volume P=O(a^-4), β=O(log(1/a)), sufficient M=O(log(1/a)+log(1/ε)). This is a finite representation truncation theorem for the seed, **not** a claim that tensor contraction scales polynomially in 1/a. In high-dimensional weak-coupling network the contraction may still be very expensive.

## 2. Rational monomial tensors and center parity

For rational β,
    W_M(z_p U_p)=Σ_{k=0}^M b_k z_p^k B_p^k,
    b_k=β^k/k! ·Σ_{j=0}^{M−k} β^j/j!.
All b_k≥0 rational. Write each link as a unit quaternion q∈S³. Every B_p is a real polynomial, degree one in each distinct incident link. Each link occurs in at most six plaquettes, hence per-link degree ≤6M. Exact Haar monomial moment:
    ∫ q_0^(2r0)...q_3^(2r3) dHaar = ∏_i (2r_i−1)!! / [2^R (R+1)!],  R=Σ r_i,
and the integral vanishes when any component exponent is odd. This supplies an exact rational integration backend or a quadrature exact on these degrees.

A plaquette exponent assignment k has zero Haar integral unless for every link Σ_incident k_p is even, by changing sign of that link. Thus k mod 2 is a closed mod-2 plaquette 2-chain. Record six bits h_{ij}=Σ_{p in the chosen ij twist stack}k_p mod 2. This is invariant under moving the stack by a coboundary; equivalently the pairing between the cohomology twist and the cycle class. A term contributes its untwisted monomial integral multiplied by (−1)^(w·h). Let A_h be the sum of exact polynomial integrals for all surviving assignments with label h. Do not assume each A_h≥0: non-Abelian group contractions can have signs.

Then
    Z_M(w)=Σ_h (−1)^(w·h) A_h.
The finite Fourier transform of the Pfaffian phase on the six bits is exactly self-reciprocal:
    Σ_w (−1)^(Pf(w)+w·h)=8(−1)^Pf(h).
This follows by factoring into three two-bit sums Σ_{a,b=0,1}(−1)^(ab+au+bv)=2(−1)^(uv).
Therefore
    Z^-_M=Σ_h (−1)^Pf(h) A_h,
    Z^+_M=8 A_0.

This is a **single parity-tracking tensor network** for all twist sums, instead of 64 independent full contractions. Add the six-bit label by XOR at stack plaquettes and combine at the terminal contraction. There is no general positivity of the resulting signed local tensors; preserve cancellations with certified interval / exact arithmetic. The true positive direct-sum Z^- is protected by the global bounded sign and cutoff error above, not by discarding negative terms.

## 3. Practical route
1. Implement coefficient table and Haar monomial moments with exact rationals; verify one-plaquette Haar moments and 2D periodic character sums. Existing translated-predictor area.py uses exact 2D SU(2) coefficients and provides an independent anchor.
2. On the smallest compatible even staggered 4D geometry, compare single parity-register network to direct 64 twists or the 11/20 orbits. Start at β=0 then small β, then target β. Need exact or rigorous interval contraction; approximate tensor RG/HOSVD is not itself a certified Z ratio. Choose M from physical margin, not empirical apparent convergence.
3. If exact tensor contraction cannot scale, use this as a finite reference and error checking tool for positive seam sampling. For actual continuum seed, combine with RMC-01. No result implies the needed refining seed automatically.

M20 capsule: replace an exponential weight by a positive-type finite polynomial; pay tail before global trace, retain representation parity; Fourier-transform discrete theta at the algebraic level; preserve scalar cancellation and error relative to paired trace. This borrows Haldane finite certificate discipline and the project's twist positivity. No claim of first-in-literature character/tensor methods.

No physical 4D contraction, sampling, or Lean verification performed here. See checks for rational coefficient, Fourier and one-plaquette controls.
