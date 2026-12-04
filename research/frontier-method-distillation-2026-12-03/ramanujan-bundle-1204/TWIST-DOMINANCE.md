# Twist dominance, bounded phase and the neutral vacuum — T10

2026-12-04. New deduction from the paired selector in [fusion-0106/FLUX-SELECTOR.md](../fusion-0106/FLUX-SELECTOR.md). This pays the previous *finite-lattice sector membership* checkpoint and bounds the sign problem. It does not pay the physical purity seed or phase/continuum matching. The underlying transfer positivity, twists and Fourier projection are classical; no assertion of priority for the comparisons. Sources: [de Forcrand–von Smekal](https://arxiv.org/abs/hep-lat/0209149), [Direct Monte Carlo Computation of the 't Hooft Partition Function](https://doi.org/10.1093/ptep/ptaf060) (if DOI unavailable, [journal article](https://academic.oup.com/ptep/article/2025/6/063B04/8131510)), [Grover](https://arxiv.org/abs/2611.07400), [Osterwalder–Seiler](https://doi.org/10.1016/0003-4916(78)90039-8).

## 1. Finite Wilson cochain and transfer interface

Fix one rectangular periodic lattice with all lengths >=4, one bare coupling beta>=0, probability Haar links. For SU(2), multiply each plaquette by the center sign of a closed Z2-valued 2-cochain. An explicit representative of w_mu,nu is the stack of (mu,nu) plaquettes with x_mu=n_mu−1 and x_nu=n_nu−1, all transverse coordinates free. Closedness follows because a derivative in the other two directions vanishes. Changing representatives by a coboundary is a center-valued link change of variables preserving Haar. Define Z(w) with the actual unnormalized Wilson weight exp(beta Σ_p ReTr(z_p U_p)/2); all 64 Z(w)>0.

Choose any direction i as time. The spatial twist stacks are independent of time and give a positive spatial half-weight M_m. Temporal twist stacks lie on the closing time seam and can be implemented by a closed spatial center 1-cochain (multiply the spatial j-links crossing x_j=n_j−1 by (-1)^k_j). This leaves all spatial plaquette factors invariant. Its action U_i(k) is unitary, commutes with gauge averaging, spatial M_m and the electric convolution.

The electric convolution on product Haar slices is the product of kernels exp(beta ReTr(U_e V_e^{-1})/2). Its character expansion is positive: expand exp(beta χ_fund/2) into tensor powers with nonnegative irreducible multiplicities. Hence K is a positive compact operator. Gauge-averaging projection Π_g commutes with K and M_m. T_{i,m}=Π_g M_m K M_m Π_g on the physical gauge-invariant slice Hilbert space is positive and Hilbert–Schmidt. A cyclic composition of kernels integrates temporal links through the gauge averaging and combines the two spatial half-weights at each slice; at the closing seam apply U_i(k). With probability Haar there is no gauge-volume factor. Thus, with the same normalization in each axis,

    Z(w)=Tr[U_i(k) T_{i,m}^{n_i}].
    Z_{i;m,q}=Tr[Π_{i,q} T_{i,m}^{n_i}],
    Π_{i,q}= (1/8)Σ_k(-1)^(k·q) U_i(k).

All sector traces are nonnegative. This is the finite-lattice interface; independently check actual project's implementation and orientation convention. No continuum topological equivalence assumed. The kernel after gauge averaging is strictly pointwise positive, so the Perron top eigenfunction in the gauge-invariant sector is unique and strictly positive (also at beta=0, rank one). Any center operation permutes its arguments and preserves positivity; commutation and simplicity force invariance, q=0.

## 2. Untwisting dominance, with no dynamical assumption

For any i, positivity of T and unitarity give |Tr[U_i(k)T^n]| ≤Tr[T^n]. Since all twisted Wilson integrals are positive,
    Z(w)≤Z(w with every bit incident to i set to 0).
Iterating the operation over axes removes all six twist bits, proving Z(w)≤Z(0) at exactly the same rectangular lengths.

For a fixed choice of physical time 0, magnetic m and fixed transverse dimensions, apply this inequality to Z(k=0,m) for all growing even time lengths. Positive compact power sums have nth root tending to the largest eigenvalue. Therefore
    λ_max(T_m) ≤ λ_max(T_0).
Since top eigenvector of T_m is unique and neutral, any nonzero electric sector has strictly smaller top eigenvalue than λ_max(T_m), if that sector has positive spectrum at all.

The Pfaffian selector Z_-=Σ_m Z_{m,q=m} thus has exactly the original untwisted neutral vacuum as its highest eigenvalue and simple top. For m≠0, q=m≠0, its sector lies strictly below the original top. This is a **finite-volume statement for every finite beta**; strict differences need not be uniform, and are NOT themselves a physical mass bound. If the corner-purity theorem gives a uniform gap for this positive direct sum, its restriction gives the same gap in the original untwisted neutral sector with no extra sector-membership checkpoint. The excluded charged m=0 sectors of the ordinary full trace are not controlled by this restriction.

## 3. Neutral dominance by a second axis projection — the stronger result

For time 0 fix spatial magnetic m. Z_{m,0}=(1/8)Σ_{k1,k2,k3} Z(k,m). Fix a spatial j and fix the other k's. Reinterpret direction j as time. Averaging only w_{0j} over its two signs inserts the orthogonal projection onto the j-transfer electric charge component conjugate to that sign being neutral. The remaining temporal twists of the j-transfer are exactly the magnetic bits incident to j; they commute with this projection and T_{j,m'}. Hence trace inequality **inside the projected sector** gives

    (1/2)Σ_{w0j} Z(w)
      ≤ (1/2)Σ_{w0j} Z(w with w_{jl}=0 for spatial l≠j).

All twist bits not incident to j, including other k's, are held fixed. Sum over the other k's, then iterate spatial j. Thus Z_{m,0}≤Z_{0,0}. By Fourier triangle inequality (positive Z(k,m)),
    0≤Z_{m,q}≤Z_{m,0}≤Z_{0,0}.
No comparison of nontrivial operators in different bundles is assumed; it follows from the common Euclidean Z and projected trace inequality.

With Z_+=Σ_m Z_{m,0}, Z_-=Σ_m Z_{m,m}, we obtain
    Z_{0,0}≤Z_-≤Z_+≤8 Z_{0,0},
    1/8 ≤ r:=Z_-/Z_+≤1.
In the positive twist ensemble p(w)=Z(w)/Σ_w Z(w), r=E[(-1)^Pf(w)]. Thus the sign does not become exponentially small with volume or beta. This is an algebraic no-severe-average-sign result; it does not bound autocorrelation, equilibration, twist-tunnelling time or the precision necessary for the seed. Also p(0)≥1/64 by untwisting, and Z_0/8≤Z_{0,0}≤Z_0, from positivity of each twist Fourier sum. Hence Z_-/Z_0=r/[8p(0)]∈[1/8,8].

For the single half-cube doubling in CORNER-PURITY, with prime denoting enlarged shape,
    Q_-=Q_0 · 8 r' p(0)^2 / [r^2 p'(0)].
All factors except the actual physical purity Q_0 have algebraic lower bounds. The formula keeps the Haar normalization factor 8, essential at beta=0. It gives an alternative to directly subtracting two huge signed partition sums. [SEED-MEASUREMENT.md](SEED-MEASUREMENT.md) gives a positive ratio protocol.

## 4. Alternative split seed — confinement input without assuming it

Write ε_m(k)=1−Z(k,m)/Z(0,m)∈[0,1], and e_m=8^(-1)Σ_k ε_m(k)<1. For q≠0,
    Z_{m,q}≤Z(0,m)e_m,  Z_{m,0}=Z(0,m)(1−e_m).
Combined with neutral dominance,
    Z_{m,m}/Z_{0,0}≤ e_m/(1−e_m)   (m≠0).
If B is the original untwisted neutral trace, and e=Σ_{m≠0}e_m/(1−e_m), then for one time doubling
    Q_-≥Q_{00}/(1+e)^2,  Q_{00}=B(2n)/B(n)^2.
The enlarged numerator uses Z_-(2n)≥B(2n). This makes precise how small measured temporal twist deficits would pay the extra magnetic sectors. Small e_m along the refining physical trajectory is an OPEN physical input, not a confinement theorem obtained here. The seed can be measured directly or by this split; do not require both.

## 5. Finite Abelian center extension

Suppose a compact gauge theory has finite Abelian center C of order c, a strictly positive Wilson Boltzmann weight, positive-type electric kernel and the same cochain transfer/Fourier representation for C. A faithful finite-dimensional unitary representation with electric weight exp(beta Re χ_R / dim R) has a nonnegative character expansion by tensoring R and its conjugate. Fix a nondegenerate symmetric bicharacter χ:C×C→U(1) (every finite Abelian C admits one by decomposition into cyclic factors).

On the oriented four-torus use the phase
    Ξ(w)=χ(w01,w23) χ(w02,w13)^(-1) χ(w03,w12).
In oriented time/spatial complementary coordinates this is a character of the temporal twist k, paired with magnetic m (or its inverse according to Fourier convention). Its Fourier projection selects an injective map q=±φ(m) into the dual electric group, and q=0 iff m=0. The sign of the pairing depends on orientation; orientation-preserving signed axis permutations suffice to move any chosen time axis. They preserve Ξ and Z in the isotropic theory. The factor c^(-3), not c^(-6), gives a direct sum of positive trace spectra with integer multiplicity:
    Z_χ=c^(-3)Σ_w Ξ(w) Z(w)=Σ_m Z_{m,±φ(m)}.
Repeating §§2–3 with the normalized character average replacing the Z2 sum gives original-neutral top, Z_{0,0}≤Z_χ≤Z_+≤c³ Z_{0,0}, and real positive E[Ξ]=Z_χ/Z_+≥c^(-3). For c=1 no auxiliary selector is needed. This is conditional on the positive cochain/transfer construction for that gauge group, not a proof of a general continuum Yang–Mills mass gap or a statement of global equivalence of different gauge-group quotients. Additional group-specific proof required beyond SU(2). Standard discrete-theta mathematics supplies the phase; the use in the single-corner bootstrap and sign bound is the proposed tool combination.

## 6. Physical gap and phase boundary

At each cutoff the direct-sum seed certificate, if established, restricts to the original neutral spectrum automatically. Taking a continuum limit still needs the original physical construction, correct vacuum state and local word convergence. Ordinary finite-temperature traces may mix charged sectors excluded by Z_χ. The neutral trace may define a different limit unless matched; local center-neutral operators preserve charge but this alone does not match correlation functions across sectors. Do not erase this input. No physical seed or field matching proved in this note.
