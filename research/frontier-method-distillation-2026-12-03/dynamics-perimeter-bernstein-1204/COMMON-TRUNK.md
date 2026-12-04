# DYN-03: Relative common-trunk exclusion and physical low-band regularity

2026-12-04. Strengthens [DYN-01](PERIMETER-DYNAMICS.md), in particular near-identical loop tables with singular or ill-conditioned raw Gram. The result is an actual original Wilson conditional estimate for a specified observation space, not a proof of mass gap, a claim that physical Wilson sources do not exist, or an assertion of novelty for multihit. All finite-slice transfer statements require the original ordinary-vacuum Markov/OS identification.

## 1. Uniform relative variance of the one-link tilt

As in DYN-01, let x=q·h, u=E_r x, y=1−x. The tilted y density on [0,2] is proportional to e^(−ry)√[y(2−y)], since q lies on S³. Set d=1/(1+r)∈(0,1]. We claim
    Var_r(x)≥2^(-17) d².
For the normalization integral J_r, if r≤1, J_r≤2≤8d^(3/2); if r≥1, J_r≤√2 Γ(3/2) r^(−3/2)≤2√π d^(3/2)<8d^(3/2). On I_1=[d/4,d/2], the square root is≥√d/2, the exponential≥e^(−1/2)>1/2, interval width d/4. Thus μ_r(I_1)≥1/128. On I_2=[d,3d/2], square root≥√d/2, exponential≥e^(−3/2)>1/8, width d/2, so μ_r(I_2)≥1/256. Separation≥d/2. Using two independent draws, Var(y)=E[(y−y')²]/2≥μ(I_1)μ(I_2)(d/2)²≥d²/131072.
Constants are deliberately loose; exact Bessel moment enclosures can improve them. No large-r asymptotic invoked.

For the local fundamental linear space V=span(q_0,...,q_3) in L²(μ_r), constants have squared projection
    α(r)=||Π_V 1||² = u(r)²/E_r x².
Proof: rotate h to first coordinate; the mean vector is (u,0,0,0) and covariance Gram of coordinate functions has zero cross entries between x and the tangent coordinates and positive diagonal. Thus
    α(r)=1−Var_r(x)/E_r x²
         ≤1−2^(-17)/(1+r)².
When r=0, α=0. Set Aβ=1−2^(-17)/(1+6β)².

## 2. Relative estimate on an entire ill-conditioned observation module

Choose a fixed set I of k central spatial links with no shared plaquette, and fix all other spacetime links F. As in DYN-01, conditional law on I is product. Consider ANY central gauge-invariant trial g such that, as a function of I at each fixed exterior, it is homogeneous multilinear of degree exactly one in the real quaternion coordinates of EACH selected link. Its coefficients may depend arbitrarily on the exterior (for central g, only other central variables). Require square integrability. Inverse links count as linear because quaternion conjugation is real linear. The condition is true of every linear combination of edge-simple loops all passing through the same selected I exactly once, including loops that differ elsewhere by microscopic deformations. No bound on number of terms or coefficient conditioning.

For fixed exterior, g lies in tensor product ⊗_(e∈I) V_e. The projection of the constant 1 onto this tensor product has norm²=Π_e α(r_e), by product law and tensor products of orthogonal projections. Thus Cauchy gives
    |E[g|F]|² ≤ Aβ^k E[|g|²|F],
    ||E[g|F]||² ≤ Aβ^k ||g||².
This is a relative estimate valid even if raw Gram nearly singular. If g0=g−Eg, the conditional mean squared after centering is ||Π_F g||²−|Eg|²≤Aβ^k ||g0||², since Aβ≤1. In ordinary vacuum, next slice is included in F, and hence
    ||P g0||²≤Aβ^k ||g0||².
This uses exact conditional integration of the original action; no physical spectral gap assumed.

Let M be the centered closure of such trial functions for the SAME exposed link set I. It follows on all M, by continuity, that
    ||Π_M E_[0,E*](H)||² = ||E_[0,E*](H) Π_M||²
                         ≤ exp(2a E*) Aβ^k.
For fixed physical E*, β(a)=O(log(1/a)), and k≥c/a, this tends to zero superpolynomially. Unlike the pairwise symmetric-difference/Gershgorin route in DYN-01, this bound has no dictionary size or minimum Gram factor. It covers arbitrarily many nearly identical loops sharing a macroscopic single-occurrence trunk, including coefficients chosen adversarially to cancel leading bare noise, as long as the exact multilinearity in the common I is maintained.

It does NOT cover a table mixing different trunks without a common independent subset, products with repeated selected links (two fundamentals can form a trivial representation), nonlinear division/normalization by staple magnitudes, buffered/flowed trials, or a different target Hilbert space. Grouping a dictionary by trunks needs a separate inter-group angle bound. It is consistent with nonzero short-grid responses and with existence of multiplicatively renormalized **separated** correlators. No conclusion of physical gaplessness.

### Practical negative-to-positive research move

A central raw long-ring family has two complementary obstructions:
- DYN-01: macroscopically different edge sets, polynomial-size table, actual Gram lower.
- DYN-03: shared macroscopic trunk, arbitrary ill-conditioned linear module, relative estimate.
Thus a new observation should break the exposed fundamental-link structure, e.g. gauge-covariant spatially thick averages or true temporally buffered OS trial states. A normalized link staple is a nonlinear candidate, NOT an identical Wilson observable; all actual costs, symmetry, and source matches must be remeasured. Repeated-edge products may contain trivial factors and need a separate estimate. Do not assume smearing yields a gap.

## 3. Physical low-band functions are linkwise smooth (no polynomial assumption)

At finite spatial volume, choose the temporal-gauge unaveraged positive transfer on the full spatial link product:
    T=M K M,   K(x,y)=exp(β Σ_e q_e(x)·q_e(y)),
with probability Haar spatial links and half spatial magnetic weight M. It commutes with simultaneous spatial gauge transformations, its strictly positive kernel has a simple positive Perron eigenfunction ψ invariant under gauge. The physical gauge-projected transfer is the restriction to gauge-invariant functions (temporal-link averaging can be inserted there). Ground-state transform gives ordinary stationary probability π=ψ² dx, and the Markov operator on that physical subspace:
    Pf(x)= ∫ K(x,y)M(y)ψ(y) f(y)dy / ∫ K(x,y)M(y)ψ(y)dy.
The factors M(x),ψ(x) cancel by the Perron equation. This unprojected representative must agree with the actual physical slice reconstruction; use only gauge-invariant f in the physical statement.

For one link e, differentiate under the integral (compact slice, positive smooth kernel). With ∇_e the unit-round sphere gradient and p_x the conditional y law,
    ∇_e Pf(x)=β Cov_(p_x)(f(Y), ∇_e[q_e(x)·q_e(Y)]).
The vector electric force has norm≤1 pointwise. Vector Cauchy (also for complex f) gives
    |∇_e Pf(x)|² ≤ β² Var_(p_x)(f).
Integrate with π, stationarity:
    E_π |∇_e Pf|² ≤ β² (||f||²−||Pf||²).               (S)
This holds for arbitrary L² f by conditional differentiation/smoothing at finite volume, not just polynomials. No control of marginal log-density Hessian required.

For any w in actual physical energy band H≤E*, write f=P^(-1)w (bounded on band), and use (S):
    E_π |∇_e w|² ≤ β²(e^(2aE*)−1)||w||²     for EVERY e.
For any finite set B of links, sum ≤|B| times this bound. For β=O(log(1/a)) fixed E*, any |B|=o(1/(aβ²)) has vanishing derivative energy relative to w. Do NOT sum over the entire physical volume for free. Gauge invariance further removes vertical gauge derivative directions but does not bound the remaining collective gradient from below.

This is a direct necessary condition on actual soft states. Together with DYN-02 it identifies the next physical problem: show soft-state collective gradient/coarse-variable response cannot stay too small, or construct a legitimate block variable that detects it uniformly. The inequality itself is compatible with smooth collective massless modes; it does not prove a gap. For a same-source late state use f=P^(n−1)v/||P^nv||, so linkwise gradient upper depends on the exact same-source consecutive norm ratio, rather than arbitrary a priori smoothness. On an actual finite physical band the bound is uniform.

## 4. Acceptance tests

- For the actual parent-shear / weak-plane loop tables at a=h/d, enumerate exposed I and whether DYN-01 or DYN-03 applies before scaling geometry. Retain true OS source matching, not raw normalization alone.
- Use exact conditional multihit with one-sided time support to reduce separated Gram estimator noise. For actual *new* observations compare spatially thick gauge-invariant candidates with buffered trial states. Retain old-plane parity and support; no automatic preservation under time-crossing smoothing.
- For actual fixed-cutoff propagating waves, test the new linkwise derivative necessary condition and coefficient-free complete score bound DYN-02. Seek uniform **collective** response in true physical variables, not auxiliary sampler gap or total unweighted number of links.
- No Wilson chains or Lean executed. Independent mathematical review required. Bounds based on explicit one-link law / transfer structure, not assumptions of global mixing or unknown gap.
