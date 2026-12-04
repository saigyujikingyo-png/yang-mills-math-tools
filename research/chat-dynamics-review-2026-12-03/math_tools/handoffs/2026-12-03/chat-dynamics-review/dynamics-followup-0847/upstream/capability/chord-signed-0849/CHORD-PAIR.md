# COL-12: Uniform chord Poincare on a tilted S³, and a sharper Wilson pair price

2026-12-04. Replaces the L-dependent disk-shrink constant in [COL-05](../column-dynamics-1204/PAIR-POLYNOMIAL.md). Actual two-adjacent-slice, conflict-color conditional Wilson pair comparison; no restriction to large external fields. All physical uses require the original finite ordinary vacuum identification and Codex's endpoint-orbit correction when comparing full bridges. This is not a global spatial mixing theorem or mass gap. The proof uses elementary log-concavity, a chord integration identity, and Bessel moments; no worldwide priority claim. Relevant classical background: [Bobkov, 1999](https://www-users.cse.umn.edu/~bobko001/papers/1999_AOP_Isop.pdf), and [vMF first and second moments](https://www.mdpi.com/2075-1680/14/10/743). We give the needed inequalities explicitly rather than assuming a global spherical lower curvature.

## 1. Chord lemma for any log-concave disk density

Let p be a normalized log-concave density on the unit disk D in R² (extended by zero). For independent X,Y~p and 0<t<1, Z_t=(1-t)X+tY has a density p_t. At each point z in the interior of its support, write y=(z-(1-t)x)/t. Log-concavity gives p(x)p(y)≤p(z)p(x)^t p(y)^(1-t). Holder's inequality and the Jacobian in y imply
    p_t(z) ≤ p(z) t^(-2t) (1-t)^(-2(1-t)).
Indeed t^-2 ∫p(x)^t p(y)^(1-t) dx ≤ t^-2 [∫p(x)dx]^t [∫p(y(x))dx]^(1-t).
Put H(t)=−t log t−(1−t)log(1−t). By Jensen for log,
    exp(H(t)) ≤ (sqrt(t)+sqrt(1−t))² =1+2 sqrt(t(1−t)).
Hence p_t/p≤[1+2sqrt(t(1−t))]².

For smooth g on the disk, let w(t)=1/sqrt(t(1−t))+2. The exact geometry is
    1−|Z_t|²=(1−t)(1−|X|²)+t(1−|Y|²)+t(1−t)|X−Y|².
Cauchy along the chord with weight w(t) gives
    |g(X)−g(Y)|²
      ≤ (∫_0^1 w) ∫_0^1 |X−Y|² |∇g(Z_t)|² / w(t) dt.
Taking expectations, use the geometry and p_t/p bound to dominate the integral by
    (∫_0^1 w) ∫_D (1−|z|²)|∇g(z)|² p(z) dz.
Since ∫w=π+2 and Var(g)=E|g(X)−g(Y)|²/2,
    Var_p g ≤ C_D ∫ (1−|z|²)|∇g|² p,
    C_D=(π+2)²/2 <648/49.
No dependence on the log-density Lipschitz constant, which was responsible for the O(β^-4) price in COL-05. The inequality applies to real/complex g. Smooth functions on interior and finite energy suffice by restriction to chords and the integrable bound; in the sphere application the averaged smooth function can also be approximated radially.

## 2. Lift to S³

Write y=(z,sqrt(1−|z|²)(cos θ,sin θ)), z in D. Round probability Haar on S³ has uniform disk z and uniform independent circle θ. The inverse base metric is I−zzᵀ and inverse angular metric is 1/(1−|z|²). For any density exp(F(z)) relative to Haar with F concave on D, average a smooth f over θ to g(z). Conditional circle Poincare with constant 1 bounds angular variance by angular sphere energy. Base variance is bounded by §1, and (1−|z|²)I≤I−zzᵀ; Jensen transfers g's base gradient energy to f's. Law of total variance gives
    Var_ν f ≤ C_D E_ν |∇_S³ f|².
Take the same C_D (≥1), not an added angular constant. This requires log-concavity only of the TWO-dimensional projected density, not pointwise positive Bakry–Emery curvature of the whole sphere.

## 3. Apply to the actual Wilson adjacent pair

The conditional color pair is exactly
    μ(dx,dy)∝exp(β x·y+A·x+B·y) dσ(x)dσ(y).
Integrating x gives y density exp(B·y) Z(|A+βy|) relative to σ. Choose two-dimensional plane containing A,B; extension arbitrary if span<2. The log-density in projected z is concave: for r≥0, Z(r)=Σ_(k≥0)(r²/4)^k/[k!(k+1)!], u=Z'/Z,
    u(r)/r=(1/2) E[1/(K+2)]≤1/4,
and it decreases in r² by monotone likelihood ratio of the nonnegative integer K with these normalized weights. Thus log Z(sqrt t) is concave for t≥0, and |A+βy|² is affine in z. The required exact disk condition is satisfied for arbitrary A,B, not merely the strong subset.

For g(y)=E[f(X)|Y=y], differentiate the actual vMF conditional law:
    ∇g(y)=β Cov(f(X),proj_(T_y S³) X | y).
Its ambient covariance has axial eigenvalue u'(r), tangential u(r)/r; both at most 1/4, including r=0 (u'≤u/r follows from the decreasing ratio). For a real f, directional Cauchy in the unit direction of the covariance vector gives |∇g|²≤(β²/4)Var(f|Y). Complex f follows by splitting real/imag; no dimension factor. Smoothness for arbitrary L² f follows from the compact positive smooth conditional kernel at fixed fields and β. Hence
    Var(f) ≤ [1+(π+2)² β²/8] E Var(f|Y).
The improved universal adjacent-pair lower is
    c_chord(β)=1/[1+(π+2)² β²/8] ≥ c_rat(β)=1/[1+(162/49)β²].
This is O(β^-2), instead of O(β^-4). At β=0 the pair is independent. At β=2.299188, c_chord≈0.0541464, c_rat≈0.0541212, already greater than sech²β≈0.0394738 and old c_poly≈0.000137512. At β=4,8,16 the new coefficients are ~.01856,.004706,.001181. Keep the maximum of independently verified valid bounds, including [COL-09](../strong-field-collective-0423/STRONG-FIELD-PRICE.md)'s 5/9 on strong exterior. Do not assume c_chord is optimal.

## 4. Tensorization and precise new attack target

For an actual two-slice released conflict color, conditioned on the genuine exterior, the pairs are independent. The previous tensorization therefore gives
    D2=I−P² ≥ c_chord T_pair.
Also central-only innovation after fixing the entire neighboring slice and same exterior dominates c_chord T_pair, directly by this conditional variance comparison. This is all L², all columns, no degree or volume factor. Use heterogeneous product prices when fields allow stronger constants. Under actual β=O(log(1/a)), a physical soft state of energy≤E has <w,T_pair w>≤[1−exp(−2aE)]/c_chord=O(a E β²), and the corresponding necessary estimate for old c_poly was O(a E β⁴) asymptotically. A uniform lower of order aβ² on the true low band (or a on strong columns) would pay a positive mass lower; still missing. Direct central-only has price 1 but different innovation.

Do NOT use this two-slice marginal concavity for arbitrary long-column messages: they need not have this two-coordinate log-concave structure. Do NOT use this finite pair as a proof of common spatial coercivity, late-state response, continuum phase matching, or full-spectrum coverage. No new interacting Wilson simulations or Lean replay this round.

