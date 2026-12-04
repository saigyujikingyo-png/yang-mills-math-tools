# COL-02 — Collective Fisher and covariant-divergence coercivity in the original Wilson vacuum

2026-12-04. Continuation of [DYN-02](../dynamics-perimeter-bernstein-1204/WEIGHTED-BERNSTEIN.md), [DYN-03](../dynamics-perimeter-bernstein-1204/COMMON-TRUNK.md) and Codex's [two-frequency score price](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/075bad7ecf1adbb38c9a92b0b8db938b8d0e5406/research/chat-dynamics-review-2026-12-03/math_tools/handoffs/2026-12-03/chat-dynamics-review/creative-0026/README.md). We reuse standard weighted integration by parts / Bochner and exact transfer (COL-01). No polynomial degree restriction, no assumption of global mixing, no claim of new general differential geometry. All bounds use actual finite Wilson ordinary vacuum, with physical gauge restriction and later same-state limit as in COL-01.

## 1. Exact ground-state marginal curvature and conditional Fisher identity

On the central product of round unit S³'s use Levi-Civita connection ∇, metric normalized as quaternion norm, Ric=2I. Let v be a real tangent vector at x, v_e its components. For one-arm transition P_x let
    F_v(x,Y)=βΣ_e v_e·Y_e.
Here v_e is an ambient tangent to x_e (not quaternion coordinates held fixed in differentiation); for vector fields a(x) evaluate at x. Differentiate Z(x) in COL-01 along geodesics:
    Hess log Z(v,v)
      = −β Σ_e |v_e|² E_{P_x}[x_e·Y_e]
        + Var_{P_x}(F_v).
Because φ>0, derivatives may be taken under the integral on the compact finite slice. The true marginal log π=β S_sp+2log Z−2logλ0. A spatial plaquette's geodesic second derivative is bounded in absolute value by (Σ_{e∈p}|v_e|)²; each spatial edge touches four such plaquettes, hence |Hess S_sp(v,v)|≤16||v||². Define
    H_0(x) = −β Hess S_sp(x) + 2β diag_e E_{P_x}[x_e·Y_e] I_e,
    Γ_x(v,v) = Var_{P_x}(F_v).
Then
    Hess V_π = H_0−2Γ_x, V_π=−log π, H_0≤18β I.
In particular Hess V_π≤18β I pointwise. **No lower bound is asserted:** Γ can encode genuine collective infrared correlations. This separation is important; applying Bakry–Émery as if upper curvature were positive lower curvature would be circular/incorrect.

Given the two adjacent time slices Y_-,Y_+, their conditional law given X=x is independently P_x each. Conditional on those two full slices, the central log density is exactly βS_sp(x)+βΣ x_e·(Y_-e+Y_+e) plus a constant (ψ cancels). Its negative Hessian is ≤18β I uniformly in spatial volume and endpoints. This temporal-gauge description is for the actual positive transfer representative; use only gauge-invariant physical states, with true ordinary vacuum. It is not the law of a single slice in an arbitrary phase.

## 2. Complete scores for ANY smooth collective vector field

For smooth real tangent vector field A(x) on the whole finite central slice define
    S_A=−div A−<∇log ρ_cond(X|Y_-,Y_+),A>,
    Y_A=E[S_A|X]=−div_π A,
    C(A)=E|S_A|², G(A)=||Y_A||².
Full conditional score is zero given all other time slices and has support in time t−1,t,t+1. This works for arbitrary dependence on central coordinates, not just polynomials or local fibre fields. Gauge average a vector field if required for a physical scalar response; covariance and ∇ commute with these isometries, cost does not increase. This is a whole central-slice operator, not automatically readable in a prescribed smaller spatial observation band.

By conditional independence of the two temporal arms and the explicit conditional force,
    C(A)−G(A)=2 E_π Γ_X(A,A).
For fixed neighbors, the weighted divergence identity on a compact boundaryless Riemannian manifold is
    ∫|div_μ A|² dμ
       =∫[tr((∇A)²)+Ric(A,A)+Hess V_μ(A,A)]dμ.
Here tr((∇A)²)=Σ_ij (∇_i A^j)(∇_j A^i), NOT necessarily nonnegative; it is ≤||∇A||_HS² by Cauchy. Derive it by integrating −A·∇ div_μ A, commuting ∇_i∇_j A^j, then using weighted integration by parts; the Ricci term has the plus sign as in scalar Bochner. Complex fields use real/imaginary parts and Hermitian polarization. Consequently the exact original conditional law implies
    C(A) ≤ Qβ(A):=E_π[||∇A||_HS²+(18β+2)||A||²].
No support-size factor or polynomial bound. Apply to any linear combination of columns for Loewner order. In particular
    E_π Γ_X(A,A) ≤ (Qβ(A)−||Y_A||²)/2 ≤ Qβ(A)/2.
This is a volume-independent bound for **source-weighted, arbitrary smooth collective fields**, despite absence of a pointwise operator bound on the conditional Fisher matrix.

A stronger constant for a fixed right-invariant field X_v=Σ_e v_e·right_generators: divergence wrt Haar vanishes, flow geodesic per link, E_π X_v² logπ=−E_π(X_v logπ)². Therefore
    E_π Γ_X(X_v,X_v)≤9β||v||².
For real smooth scalar g, multiply by g² and integrate by parts along X_v:
    ∫g² X_v² logπ = −∫(g X_v logπ+X_v g)² +∫(X_v g)².
Thus
    E_π[g² Γ_X(X_v,X_v)]≤9β||v||²||g||²+(1/2)||X_vg||².
For complex g use |g|² and polarization. These refinements require the fixed right-invariant direction, not a field-dependent direction without derivative price.

## 3. Global collective low-energy regularity

For any f∈L²(π), by electric-kernel differentiation
    <A(x),∇Pf(x)> = Cov_{P_x}(f(Y), F_{A(x)}(x,Y)).
For complex variables insert conjugation consistently. Conditional Cauchy, then integrated Cauchy and §2 give
    |<A,∇Pf>_π|² ≤ (||f||²−||Pf||²) · (C(A)−G(A))/2
                  ≤ (||f||²−||Pf||²) Qβ(A)/2.
No factor equal to number of links. For arbitrary physical w in a fixed finite H≤E* band, f=P^(-1)w exists with ||f||²−||w||²≤(exp(2aE*)−1)||w||². Hence
    |<A,∇w>|² ≤ 0.5(exp(2aE*)−1)||w||² Qβ(A).
This is a true collective **negative Sobolev gradient** bound for soft states, not an L² gradient bound for all directions at once. An actual normalized gradient lower needs a valid choice of A with controlled derivative budget; no summation over links or arbitrary field-dependent direction is free.

For fixed invariant v we also obtain the stronger collective L¹ bound
    E_π|X_v Pf| ≤ sqrt(9β (||f||²−||Pf||²)) ||v||,
by integrating the conditional absolute covariance bound before Cauchy. Weighted scalar test g gives
    |<g,X_v Pf>|²≤ (||f||²−||Pf||²)[9β||v||²||g||²+0.5||X_v g||²].
For normalized low-band w, E|X_v w|≤sqrt[9β(exp(2aE*)−1)]||v||, uniformly in volume and for any deterministic collective direction of unit total l2 norm. Compare prior DYN-03 per-link L² bound O(β²a). This result is L¹/dual, not a dimension-free L² norm of full gradient. Normalized low-energy collective modes can satisfy it, e.g. massless Gaussian controls, so it is not a mass theorem by itself.

## 4. A dictionary-free collective elliptic operator to attack

Take the completion Kβ of smooth gauge-equivariant tangent fields under norm Qβ^(1/2); on finite volume Qβ is a positive weighted H¹ norm. Define A_op:Kβ→H_phys by A_op A=Y_A=−div_π A. Jensen and C≤Qβ prove it is a contraction, so it extends. Its range is centered. Set Bβ=A_op A_op*, a bounded positive contraction on H_phys. On smooth w it is the regularized divergence operator with quadratic form
    <w,Bβ w>=sup_A |<∇w,A>|²/Qβ(A),
equivalently ∇*[(18β+2)I+∇_vec*∇_vec]^-1 ∇ with appropriate closed forms and gauge-invariant domain. At a fixed compact finite slice its kernel on physical functions consists of constants (smooth gradient tests, gauge averaging, distributional gradient zero on connected product). This kernel statement does NOT pay a uniform lower spectrum.

Apply the already derived true two-frequency price for any finite set of complete S_A columns:
    ||D_b^(-1/2) A_op A||²
       ≤(1−1/b)||A_op A||²+Qβ(A)/b, b≥2.
It holds on the dense smooth field space; extend the closed inverse quadratic form (kernel orthogonality included). Variational duality gives
    D_b=I−P^b ≥ A_op[(1−1/b)A_op* A_op+I/b]^-1 A_op*
                = b Bβ/(I+(b−1)Bβ).
No commutation with P assumed. This is the actual finite-volume Wilson *Sobolev inf-sup* operator, not a chosen finite observation dictionary. From §3 additionally
    2 P Bβ P ≤ I−P².
For low-band w, <w,Bβ w>≤(exp(2aE*)−1)||w||²/2, an actual necessary spectral constraint. One cannot Jensen-compress the concave bB/(1+(b−1)B) to arbitrary finite target Gram; use the operator itself or relative support / two-moment certificate.

### Strong attack target, in original variables

If on the true nonvacuum physical subspace one proves Bβ≥κ/b I with κ>0 uniform at fixed physical h=ba, then mass ≥−log(1−κ/[1+(1−1/b)κ])/h, with liminf ≥log(1+κ)/h. For a normalized late source, enough that a fixed positive fraction of its Bβ spectral weight lies above τ/b. These are not proved. For a finite selected source w, solve the *actual marginal* vector-field Riesz minimization for response <∇w,A> under Qβ, or test finite vector-field subspaces with full cross-cost. No auxiliary sampling gap substituted for physical.

A related constructive sufficient task: for centered w, find smooth/closed vector field A with −div_π A=w and Qβ(A)≤C b ||w||² uniformly. Such a right inverse implies Bβ≥1/(C b) on the common space. At finite box a weighted Poisson solution exists (A=∇ L_π^-1 w), but its volume/continuum energy estimate is precisely the remaining nonperturbative difficulty. An estimate on marginal Hess Vπ from above alone does not control this. Marginal covariance Γ is the missing lower-curvature/collective cost; good local rank or static variance cannot eliminate it.

## 5. Integration with Codex

- Same a=JV_i cofactor fields already constructed by Sol: Qβ can be computed from local polynomials/derivatives and exact link law; compare with their sharper relative κ-based price and Toeplitz price. Take smallest legitimate full matrix price, not entrywise min or sum. When a is old-label weighted and depends on distant central links, ∇a must include all weight derivatives; original invariant score centering still holds but cost comparison does not magically drop these derivatives.
- For actual low-energy candidate use volume-independent dual tests A with collective support and controlled H¹ norm. This gives a measurable target response even when raw long loops are UV blind.
- A nonzero finite table response or positive finite marginal Bβ does not prove the uniform lower. Phase and full physical spectrum matching remain. No new production chain or Lean.
