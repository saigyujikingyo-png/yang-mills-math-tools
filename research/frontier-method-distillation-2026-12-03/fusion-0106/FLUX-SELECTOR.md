# Rotation-compatible paired center-flux trace (Pfaffian selector)

Date 2026-12-04. Bold candidate for the seed obstacle, not a theorem of confinement or a claim that SU(2) and SO(3) quantum theories are globally identical. Sources: [de Forcrand–von Smekal, hep-lat/0107018](https://arxiv.org/abs/hep-lat/0107018), [Electric and Magnetic Fluxes, hep-lat/0209149](https://arxiv.org/abs/hep-lat/0209149), [Grover, Sec IV](https://arxiv.org/abs/2611.07400), [generalized symmetries lecture notes, arXiv:2307.07547](https://arxiv.org/abs/2307.07547) (discrete theta background context). The Fourier selector is familiar discrete-theta mathematics; its proposed use is to feed a multiaxis physical-gap certificate without assuming sector gaps.

## 1. Exact finite lattice setup

On a periodic 4D SU(2) Wilson lattice at θ=0, introduce closed Z2 plaquette-sign 2-cochains b. Changing b by a coboundary is a link center-sign substitution preserving product Haar. The twisted Z(b) depends on six bits w_{ij}∈H²(T⁴,Z2), one per coordinate 2-torus (use the stack representatives with fixed coordinates in its plane and all transverse coords). Same ordinary action except these signs, no change in bare β. Coordinate permutation permutes the six bits.

For chosen time axis i, separate the three temporal twists k=(w_{ij})_{j≠i}, and the three purely spatial magnetic twists m_j=w_{lm} where {i,j,l,m} is the full set of axes (mod 2 so no sign issue). Pick spatial twist representatives independent of time. A temporal twist is insertion of a spatial center-symmetry operation U_i(k) at the time seam: flip the corresponding set of slice links by a closed spatial 1-cochain. This operation commutes with the spatial magnetic weight, the electric kernel and gauge averaging. If T_{i,m} is the original positive gauge-projected transfer operator with magnetic twist m, then

    Z(w) = Tr[U_i(k) T_{i,m}^{n_i}]
         = Σ_{q∈Z2³} (-1)^{k·q} Z_{i;m,q},
    Z_{i;m,q}=Tr[Π_q T_{i,m}^{n_i}] ≥0,
    Π_q=(1/8) Σ_k (-1)^{k·q} U_i(k).

The positive transfer follows as for ordinary Wilson: magnetic signs change the positive multiplication factor M_m, not positivity of the electric convolution K; gauge averaging commutes. T_{i,m}=Π_gauge M_m K M_m Π_gauge, compact, powers at even n_i≥4 trace class. The insertion formula needs the exact same twist representatives/normalization in all directions; check it independently against original seam conventions. Positive transfer on each q sector does not imply all q ground energies equal.

## 2. Two isotropic selectors

Define over all 64 twist backgrounds

    Z_+ = (1/8) Σ_w Z(w),
    Z_- = (1/8) Σ_w (-1)^{Pf(w)} Z(w),
    Pf(w)=w01 w23+w02 w13+w03 w12 mod 2.

For EVERY choice of time axis, Pf(w)=k·m. Character orthogonality gives EXACTLY

    Z_+ = Σ_m Z_{i;m,0},
    Z_- = Σ_m Z_{i;m,m}.

These are direct sums of positive trace spectra, with integer multiplicities and the same scalar partition function on all axes. The factor is 1/8, not 1/64. The Pfaffian is invariant under coordinate permutations, so Z_- can use the corner-only seed at isotropic geometry. Both contain the original untwisted neutral spectrum m=q=0.

Z_+ includes neutral magnetic sectors, which may become nearly degenerate. Z_- instead pairs any nontrivial magnetic twist with a nontrivial electric flux. The speculative advantage is that the electric-flux penalty in a confining theory may suppress those seven extra magnetic sectors, so the original neutral vacuum dominates. This is a **hypothesis to test**, not an assumed result. At β=0, all Z(w)=1, Z_+=8 but Z_-=1. Hence plus purity equals 1/8 and fails, while minus purity equals 1 and passes. The extreme strong-coupling example establishes a real algebraic distinction, not behavior at physical refinement.

The minus sign is a known discrete theta/Pontryagin square weight on a spin torus; use only its finite cochain and Fourier identity here, do not use general continuum SO(3) equivalence as a premise. Z_- has a signed sum expression, not a positive sampling measure in that expression. Direct sum positivity is a spectral fact, not permission to drop negative terms or to average over twists before normalizing.

## 3. Why not simply project onto ordinary neutral in every axis?

If coefficients wgt(k,m) independent of geometry are used in a linear combination of twisted Z, eliminating all q≠0 along every time axis forces the temporal Fourier transform to be supported only at q=0, for each m. Inverting the transform forces wgt to be independent of all three temporal bits of that axis. Every bit belongs to some temporal triple, hence wgt is constant across all 64 backgrounds. Therefore all magnetic sectors are included; a single scalar linear neutral selector cannot simultaneously remove every nonzero magnetic sector along every axis.

A sharper classification of deterministic sign selectors:
- Require a sign weight (-1)^{F(w)}, F(0)=0, and for each axis and fixed m require the temporal Fourier transform to select exactly one q (no mixture).
- In algebraic normal form over F2, F is affine in each star of three incident edges of K4; thus no monomial can contain two adjacent edges. Every remaining monomial is a matching of size ≤2.
- Require untwisted magnetic m=0 selects q=0 for every axis. This removes all degree-one terms. Axis permutation invariance makes the coefficients of the three opposite-edge products identical. Only F=0 and F=Pf(w) remain.
Without permutation invariance, the three opposite-pair coefficients may differ; all-axis corner tests then generally require four independent seeds. This is a finite Boolean classification, not a uniqueness theorem for arbitrary nonlinear or geometry-dependent observables.

## 4. What a successful Z_- seed would actually prove

Apply CORNER-PURITY.md to Z_- with its positive direct sum transfer, subject to verification of the seam representation. A uniform ratio at N and 2N, aN→ell, would give a gap above the single dominant state of the DIRECT SUM of q=m sectors. To obtain the original untwisted-neutral mass gap need also identify that dominant state as belonging to m=q=0 for the volumes under consideration. Neither positivity nor axis symmetry alone proves this (permutations preserve an all-ones magnetic label).

An elementary sufficient sector checkpoint: at each tested larger thermal volume write p=Z_{i;0,0}/Z_-; if the total purity ≥1−ε and p>ε, then the unique largest eigenweight lies in m=q=0, since all other weights together ≤ε. For a sequence of volumes it suffices to prove this checkpoint along the physical extraction sequence, or to prove a spectral ordering independently. A stronger but open route is a uniform electric flux penalty in each nonzero magnetic background. Ordinary untwisted positivity gives its top eigenvector is center-invariant; it does not compare across magnetic twists.

Then use the project's original local-word flux restriction and thermal-limit under correct phase/OS matching. The scalar direct-sum gap by itself is not a statement about every SU(2) sector or the original full trace. Even failure of the Z_- seed is not gaplessness.

## 5. Codex tasks
- Verify plaquette stack/cochain transfer identity against original boundary implementation, not just continuum topology.
- At strong coupling and small reference lattice check Z_±, ordinary Z and neutral sector using 64 twist ratios, retain exact signs/normalizations; β=0 gives exact check Z_-=1 and Z_+=8.
- Compare one-corner seed and the neutral dominance checkpoint along actual β(a) trajectory. Seek common baseline, bounds on signed Fourier components, and positive sector-projected trace methods, rather than subtracting two noisy extensive free energies.
- Do not use an assumed mass gap or area law to infer the seed. No real Wilson seed or sector ordering was computed here.

## References / scope
Grover uses a related sum-over-twists construction for finite Abelian symmetries and toric code; his hypotheses do not automatically cover this 4D one-form selector. The pairing is known discrete theta structure; no novelty claim for the phase itself. The combined Q4 use is the research candidate.

## 6. A measurement identity that avoids treating the signed selector as a probability

Use the positive ensemble of all 64 twist backgrounds (sample twist and links with weight Z(w), or integrate relative twist ratios with one common baseline). Write
    r(n)=E_{positive twist ensemble}[(-1)^Pf(w)]=Z_-(n)/Z_+(n)>0
when the original neutral sector is nonempty. Then exactly
    Q_{-,i}(n)=Q_{+,i}(n) r(D_i n)/r(n)^2.
This separates a positive seam-ratio experiment from a bounded sign observable. It does not remove overlap, finite-chain bias, or sign error when r is tiny. At β=0, r=1/8, Q_+=1/8, so Q_-=1 (and the normalized trace's degeneracy has been handled algebraically, not ignored). A useful physical conjecture is that r stays comparable to 1/8 near the large-volume confining regime; the literature's small magnetic twist free energies and electric flux cost motivate it but do not prove it along the required refining trajectory. For a certified seed, use simultaneous intervals on all three factors with a positive lower bound on the relevant r, and retain the independent target sector checkpoint. 
