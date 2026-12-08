# TD3 — actual nested-loop transport cost

Status: **PROVED-DRAFT**. Uses the TD2 original-law/subcoupling contract, now with E_μ δ_p≤ε for all original 23 faces. The result is an actual expected geometric motion bound, not a statement about independent plaquettes, entropy of a move, or physical transfer time.

## 1. Exact rectangles and central signs

At every transverse position y=(x0,x1), view the canonical target face as the unit square with lower coordinate (−1,−1) in the universal covering 23 plane. For r=0,…,R, let D_{y,r} be the square whose vertex coordinates range from −r−1 to r in both directions. It has

    A_r=(2r+1)² faces,  l_r=4(2r+1) boundary edges.

Require 2R+1≤min(N2,N3)−1. Every square embeds as a contractible disk in the torus and contains exactly one face of the canonical target stack. All boundary edge sets C_{y,r}=∂D_{y,r} are mutually disjoint, both between radii and between y. All squares may overlap in their interiors; no interior independence is required.

For each configuration put

    θ_{y,r}(U)=d( η_m(D_{y,r}) Hol_U(C_{y,r}), 1),
    α_p(U)=d(η_{m,k,p} U_p,1),

where d is the principal-angle metric on unit S3 and η_m(D) is the product of the central plaquette signs in D. Because other coordinate cocycles have no 23 component, η_m(D)=(-1)^m. An arbitrary cohomologous representative is not silently substituted: the canonical stack and its common label-independent observation coordinates are part of this theorem.

Ordered lattice path swaps give the exact boundary holonomy as an ordered product of conjugated plaquette holonomies. Central signs commute through this product. Thus, without any commutativity assumption,

    θ_{y,r} ≤ Σ_{p∈D_{y,r}} α_p,
    θ_{y,r}² ≤ A_r Σ_p α_p²
              ≤ (π²/2) A_r Σ_p δ_p.                         (TD3.1)

The last inequality is θ²≤(π²/2)(1−cos θ) for θ∈[0,π]. Therefore E_μ θ_{y,r}²≤(π²/2) A_r² ε.

The discrete Stokes identity is proved by replacing the path 2^L 3^L successively by 3^L 2^L through L² elementary swaps, keeping each conjugating prefix. This is the finite ordered-product mechanism, not an unproved continuum Stokes substitution.

## 2. Accepted coupling theorem

For a target-reversing Γ of mass a as in TD2, the central points assigned to U and V on each rectangle differ by −1. Hence, for any relative site-gauge alignment,

    π ≤ θ_{y,r}(U)+d(Hol_U(C),Hol_V(C))+θ_{y,r}(V).

The triangle inequality in L2(Γ), followed by marginal domination, gives

    [∫d(Hol_U(C),Hol_V(C))²dΓ]^(1/2)
      ≥ π [sqrt(a)−sqrt(2) A_r sqrt(ε)]_+.

Telescoping around C gives d(Hol_U(C),Hol_V(C))≤Σ_{e∈C}d(U_e,V_e). Cauchy–Schwarz and the disjoint boundary edge sets therefore prove

    ∫ C_geo(U,V) dΓ
      ≥ π² M Σ_{r=0}^R [sqrt(a)−sqrt(2) A_r sqrt(ε)]_+²/l_r.    (TD3.2)

This also holds for the infimum of C_geo over arbitrary independent endpoint site gauges. The triangle estimate is uniform in those gauges because the comparison points are central. Formally, for each pair, first use the pointwise bound

    Σ_e d(U_e,V_e)² ≥ Σ_{y,r} (π−θ_U−θ_V)_+²/l_r;

its right side is gauge invariant. Only then take the infimum and integrate, avoiding an illegitimate interchange of infimum and expectation.

If (2R+1)^4 ε≤a/8, every square bracket in (TD3.2) is at least sqrt(a)/2. Consequently

    ∫ C_geo dΓ ≥ (π² M a/16) Σ_{r=0}^R 1/(2r+1)
                ≥ (π² M a/32) log(2R+3).                      (TD3.3)

For chord cost, ||u−v||²≥4d(u,v)²/π², so the analogous bound is

    ∫ C_ch dΓ ≥ (M a/8) log(2R+3).                            (TD3.4)

The logarithmic coefficient is deliberately conservative.

## 3. Actual refinement implication

Suppose a≥a0>0, ε≤C/β, and min(N2,N3)≫β^(1/4). One may choose R comparable to β^(1/4) with a fixed constant small enough for (TD3.3). Then every such accepted subcoupling has

    ∫ C_geo dΓ ≥ c(a0,C) M log β

for sufficiently large β. On fixed physical four-tori with β=O(log(1/a_lattice)), the geometric range a_lattice R tends to zero. This is a short-distance topological motion price, not a finite physical correlation length.

An actual proposal with total accepted motion budget o(M log β) therefore cannot have acceptance bounded below by a fixed a0. Neither a small plaquette mean nor a large cost for one proposed map proves that every collective map has such a budget. In particular this theorem does not turn its motion bound into a KL bound.

## 4. Distillation and limitations

Sandier–Serfaty arXiv:1011.4616v1, §3.3.1 and the circle Cauchy–Schwarz calculation in the proof of Proposition 5.1, supplies the annular winding mechanism. Here there is no Ginzburg–Landau order parameter, vortex minimizer, continuum Γ limit, or imported magnetic-energy inequality. The finite Wilson proof above replaces degree by the central sign around exact ordered rectangles, and replaces a uniform low-field annulus by an L2 bound under two actual dominated marginals.

Unlike the later intrinsic quotient result TD5, the logarithmic enhancement is stated for a fixed canonical background representative and site-gauge alignment only. Changing center lifts independently on every edge changes the central sheet and may change the annular winding data; no representative-independent logarithmic theorem is asserted.
