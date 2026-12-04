# COL-05 — Polynomial one-arm decorrelation for a true two-slice SU(2) color tube

2026-12-04. Stronger short-tube bound using the special O(4) / SU(2) geometry, not just worst-case channel likelihood. Uses classical log-concave weighted Payne–Weinberger inequality [Ferone–Nitsch–Trombetti, 2012](https://doi.org/10.4171/RLM/640), [arXiv:1207.0680](https://arxiv.org/abs/1207.0680), and original [COL-04](COLOR-TUBE.md). No claim of new general Poincare theory or physical mass proof. Derive the missing local piece explicitly.

## 1. Real adjacent-pair conditional distribution

Release one spatial conflict color on exactly t=0,1 and freeze all other path variables F. In the ordinary temporal-gauge Wilson vacuum representative, conditional law is a product across e of
    dμ(x,y) ∝ exp(β x·y + A·x + B·y) dσ(x)dσ(y),
where σ is normalized round S³, ||A||,||B||≤5β (four spatial staples + the fixed outside temporal neighbor). This holds for every frozen exterior. We prove a polynomial lower bound for the variance retained after observing y, uniformly in A,B and independent of number of such pairs. It is NOT claimed for an arbitrary nonlinear future message or an arbitrary old-face constrained fibre.

Integrate x. The exact y marginal is
    ν(dy) ∝ exp(B·y) Z(|A+β y|) dσ(y),
    Z(r)=∫ e^(r q0)dσ(q)=2 I_1(r)/r, Z(0)=1.
Write y projected to the two-dimensional subspace containing A and B, choosing any extension if the span has dimension <2. For z∈unit disk D⊂R², y=(z,sqrt(1−|z|²)(cosθ,sinθ)). Under σ, z is uniform disk and θ uniform circle independent. The tilted log density in z is
    F(z)=B·z+log Z(sqrt(|A|²+β²+2β A·z)).
It is concave on D. To see this, put s=r²/4 and
    Z(r)=Σ_(k≥0) s^k/[k!(k+1)!].
Then
    u(r)/r = (1/2) [Σ s^k/(k!(k+2)!)]/[Σ s^k/(k!(k+1)!)]
           = (1/2) E_s[1/(K+2)],
where K is a nonnegative integer with weights proportional to s^k/[k!(k+1)!]. This is nonincreasing in s (differentiate as negative covariance of K and the decreasing function, or use monotone likelihood ratio). Hence log Z(sqrt t) concave for t≥0, derivative u(r)/(2r)≤1/8, including t=0. It is smooth and the apparent sqrt at zero is harmless. Thus F concave and Euclidean Lipschitz with
    L≤||B||+(β/4)||A||≤5β+5β²/4.
No assumption of aligned fields or perturbative expansion.

## 2. Sphere Poincare from a disk shrink — explicit polynomial constant

General lemma: if F is concave and L-Lipschitz on the unit disk, then the probability measure e^F(z) dσ(y) on S³, with z the first two coordinates, satisfies
    Var_ν f ≤ 72(1+L) ∫ |∇_(S³) f|² dν.
Here round metric is unit S³. Proof for smooth f, extend by closure. Put g(z)=E_θ f(z,θ), μ(dz)∝e^F(z) dz. The metric in disk-circle coordinates has inverse base block I−zz^T and angular entry 1/(1−|z|²). The surface Jacobian is one (base determinant 1/(1−|z|²) times angular metric 1−|z|²). Hence conditional circle Poincare costs at most its angular portion of the sphere energy. Also the base mean g has base energy ≤the full base portion by Jensen. It suffices to prove
    Var_μ g ≤72(1+L) ∫ (1−|z|²)|∇g|² μ(dz). 
This is weaker than using full base matrix and valid even with degeneracy at disk boundary.

Set ε=1/[2(1+L)], r=1−ε≥1/2, D_r=rD. For z in D, g(z)−g(rz)=∫_r^1 z·∇g(tz)dt. Cauchy, t-change of variables u=tz, t^-2≤4 and F(u/t)−F(u)≤L ε≤1 imply
    ∫ |g(z)−g(rz)|² μ(dz)
       ≤4 e ε ∫_D [1−max(r,|u|)] |∇g(u)|² μ(du)
       ≤4 e ε E_w,
where E_w=∫(1−|u|²)|∇g|² μ. The bound avoids the apparent singular 1/(1−|z|²) at the boundary by integrating the radial segment before estimating. For c=mean of g under μ conditioned on D_r, the pushforward under r-scaling has density relative to μ on D_r ≤4e, hence
    ∫ |g(rz)−c|² μ(dz) ≤4e ∫_D_r |g−c|² μ.
On D_r the log-concave weighted Payne–Weinberger inequality gives variance constant diam(D_r)^2/π²≤1, so the last expression ≤4e ε^-1 E_w (since 1−|u|²≥ε on D_r). By |a+b|²≤2(|a|²+|b|²),
    Var_μ g ≤8e(ε+ε^-1) E_w ≤72(1+L) E_w.
Use e<3, ε≤1 and 1+2(1+L)≤3(1+L). Combining angular and base portions proves the sphere lemma with max constant, not an extra dimension factor. This proof applies to complex f by separating real/imag. Boundary coordinates are only used a.e.; the radial inequality can first be applied inside D and extended by energy closure. A uniform Poincare independent of L is NOT claimed.

## 3. Direct polynomial conditional-channel lower

For arbitrary f∈L²(x marginal), let g(y)=E[f(X)|Y=y] in the actual tilted pair. Smoothness follows by positive compact kernel; differentiating conditional integral yields
    ∇_y g = β Cov(f(X), proj_(T_y S³) X | y).
Vector Cauchy gives ||∇_y g||² ≤β² Var(f|Y=y), since ||proj X||≤1. (Complex f: Hermitian variance, apply Cauchy to the vector of real/imag or dual complex directions.) Then
    Var(f)=E Var(f|Y)+Var_ν(g)
           ≤[1+72β²(1+5β+5β²/4)] E Var(f|Y).
Therefore the exact pair maximal correlation squared is ≤1-c_poly(β), where
    c_poly(β)=[1+72β²(1+5β+5β²/4)]^(-1).
We also have the universal c_exp=sech²β from COL-01. Take the larger legitimate c_* =max(c_poly,c_exp). The point is polynomial (O(β^-4)) in the large β regime, not an optimal constant at moderate β. No global Gibbs lower curvature assumption.

Given the exterior of the two-slice whole color, pairs are independent, so tensorization gives for all L² central functions (no degree limitation):
    D2=I−P² ≥ c_* T_I,pair,
    T_I,pair=J*(I−E[.|F])J.
Physical representation and same vacuum as COL-04. Average over any fixed probability weights on colors, T_pair=Σ p_c T_I,pair. Then for every integer b≥2:
    D_b≥ k_(b/2)(c_* T_pair).
In particular low-band H≤E* has
    <w,T_pair w> ≤ [1−exp(−2aE*)]/c_* ||w||².
For β=O(log(1/a)), the factor is O(a β^4), vanishing far faster than the previous a exp(2β) on the logarithmic trajectory. The coefficient k_(b/2)(c_*)→1 for b∼h/a. A restricted common spectral lower T_pair≥γ_a or a fraction of spectral weight at γ_a with b c_* γ_a≳1 suffices for actual physical mass; still need spatial color aggregation on the true late target. This permits a color-refresh contraction test after m=O(b/β^4) in place of O(b e^-2β), if the actual short-tube scan achieves nonvanishing target contraction. No assertion such a scan mixes at that rate.

### Scope
- Two *adjacent* released time slices with all other times fixed. The integrated marginal is exactly two-field form. For a longer temporal tube arbitrary future messages may not be log-concave in the two-coordinate projection; use COL-04's proven exponential-in-β per-step coefficient there. Do not extrapolate c_poly to every time transition of a long chain without new proof.
- Ordinary temporal gauge physical restriction as in COL-01; arbitrary old-face pinning can destroy product/sphere geometry. A finite heat-circle experiment still needs true-vacuum matching.
- No proof of physical collective coercivity, no new interacting Wilson data, no Lean. Weighted Poincare is a classical input; exact local SU(2) projection and its use in true physical color transfer is the proposed combination, not a verified worldwide originality claim.
