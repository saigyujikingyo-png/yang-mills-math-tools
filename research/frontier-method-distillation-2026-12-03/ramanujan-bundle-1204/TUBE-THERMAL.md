# Physical tube bridge and a relative-norm heat-circle transfer — T13

Date 2026-12-04. This strengthens [BRIDGE-OPERATOR.md](../fusion-0106/BRIDGE-OPERATOR.md) and addresses the two-wall thermal-vacuum obstacle of [paired-prefix/THERMAL.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/397d913fa0d49c9376f6b7ad15bddb072e36c2c2/research/paired-prefix-2026-12-04/math_tools/handoffs/2026-12-04/paired-prefix/THERMAL.md). All comparisons below are at a fixed finite spatial cutoff with a legitimate positive Markov transfer. No continuum physical lower bound or uniform late-state estimate is claimed. The new value is an exact relative-norm (not absolute squared-observable) route for nonlinear conditional prediction and an alternative to pricing each dictionary.

## 1. A direct physical tube inequality, without dictionary or inverse price

Let X_t be the true two-sided stationary reversible vacuum slice chain with positive self-adjoint P on its slice Hilbert space. Let J embed f as f(X0). For integer r≥1 choose any information F that includes X_{−r},X_r (possibly extra fixed exterior and interior variables), and define the compressed innovation operator

    T_F = J*(I−Π_F)J,   Π_F=E[.|F].

It is a positive contraction; <f,T_F f>=E Var(f(X0)|F). Its mean squared conditional innovation is no larger than the residual of any F-measurable predictor. Let R=P^r and choose the explicit two-wall linear predictor

    g(X_{−r})+g(X_r),    g=R(I+R²)^(-1)f.

Using stationarity and all central covariance powers of P,
    ||f(X0)−g(X_{−r})−g(X_r)||²
      = ||f||²−4 Re<f,Rg>+2<g,(I+R²)g>
      = <f,(I−P^(2r))(I+P^(2r))^(-1)f>.

Hence the **operator** inequality holds, independently of any score covariance-support assumption:

    T_F ≤ (I−P^(2r))(I+P^(2r))^(-1) = tanh(ra H),     P=e^(−aH).

Monotonicity of the inverse gives
    I−P^(2r) ≥ 2 T_F (I+T_F)^(-1).
For r=1 and any integer b≥2, applying the scalar inequality
    1−x^b ≥ b(1−x²)/[b−(b−2)x²], 0≤x≤1,
and operator monotonicity of t↦bt/[1+(b−1)t] reproduces the previous BRIDGE bound for any genuine conditional projection. It is not necessary to derive two-frequency pricing for this particular full-conditional operator. The two-frequency result is still useful for arbitrary lawful scores and approximate updates.

Generalization: replace r=1 by a physical tube r(a) with a r(a)→h>0. Release any legitimate central region inside the tube, fix all links outside including the two temporal boundary slices. Need a positive mean innovation relative to the SAME target on the correct physical scale. At that fixed h the formula above imposes no separate inverse-cost factor. Large released region and true conditional sampling cost can be considerable; the method does not automatically imply uniform T_F lower bound.

If a reducing physical subspace M has <f,T_F f>≥τ||f||² on its dense domain, 0<τ<1, then compress the preceding upper bound to M, use spectral calculus and density:
    σ(H|M) ⊂ [atanh(τ)/(ra),∞).
No commutation of T_F with P or invariance of T_F on M is required. If one only has the inequality on a fixed finite table, do NOT conclude the full spectrum is covered.

### One-source late-state version

For one nonzero centered source v with λ_+=sup supp μ_v(P)>0, let w_n=P^n v /||P^n v||. Its normalized spectral measure concentrates at λ_+ as n→∞: compare masses below λ_+−ε with a smaller near-top positive mass. Then
    limsup_n <w_n,T_F w_n> ≤ (1−λ_+^(2r))/(1+λ_+^(2r)).
So a lower bound τ on the conditional innovation ratio along any unbounded subsequence proves visible source mass Δ_v≥atanh(τ)/(ra). This is a particularly direct route for the original propagated Ward source, without guessing a new spatial dictionary or controlling its minimum Gram eigenvalue. To get full mass gap, require a uniform bound over a sufficient family of physical sources/cyclic subspaces, and the correct limit order. A fixed finite early table or varying source does not satisfy this criterion. For gapless Gaussian AR with λ→1, the tube residual tends to zero at fixed ra, as it must.

## 2. A norm comparison for finite heat circles using heat traces alone

At fixed spatial volume, assume the strictly positive normalized transfer P has a Markov kernel p_j(x,z) relative to vacuum stationary measure π (Doob transform by the positive Perron eigenfunction). Work with the ordinary unprojected physical trace; signed/sector-selected traces need separate matching. Let
    S_j=Tr' P^j = Σ_nonvac λ^j,
    ∫∫ |p_j(x,z)−1|² π(dx)π(dz)=S_(2j).
This follows from the Hilbert–Schmidt norm of P^j−Π_vac. Finite-volume Wilson positive compact kernels have this representation after the legitimate gauge construction.

Consider a segment of length ℓ inside a thermal circle of circumference N, 1≤ℓ<N. Let ν be the reference law obtained by drawing its two endpoints independently from π and the interior from the true conditional Markov bridge. Write u=p_ℓ(x,z), v=p_(N−ℓ)(z,x), nonnegative. Vacuum segment law = u dν; circle segment law = uv dν/(1+S_N). Exact cyclic transfer gives this formula, with no small-error approximation. Conditional path law given both endpoints is the SAME in both cases. The formula also holds for auxiliary randomness drawn from a common conditional kernel given the segment.

For any possibly nonlinear path functional f with |f|≤B, reverse triangle in L²(ν) gives
    | sqrt(1+S_N)||f||_circle − ||f||_vac |
      ≤ B ||sqrt(uv)−sqrt u||_2
      ≤ B e_(N,ℓ),
    e_(N,ℓ) = 0.5 sqrt(S_(2ℓ)) + 1.5 sqrt(S_(2(N−ℓ))).

Pointwise proof of the last bound: sqrt u |sqrt v−1|≤|sqrt v−1|+|sqrt u−1||sqrt v−1| ≤ |v−1|+(|u−1|+|v−1|)/2. Use |sqrt x−1|≤|x−1| and |sqrt x−1|²≤|x−1|. At exact midpoint ℓ=N/2, reversibility gives u=v, and |u−sqrt u|≤|u−1| improves e to sqrt(S_N).

This is a **root-norm** error, not the coarser bound on the absolute expectation of a squared observable. For small D=||f||², it can be substantially sharper. It covers conditional projection functionals through infimum over bounded predictors: for any common sigma field G measurable within the segment (and common auxiliary variables), conditional variance risk V=inf_g ||f−g||² where predictors are G-measurable and can be clipped to the disk of radius B. Apply the inequality uniformly with residual bound 2B and take infimum:
    |sqrt(1+S_N) sqrt(V_circle(f|G)) − sqrt(V_vac(f|G))|
       ≤ 2B e_(N,ℓ).
No assertion of pointwise comparison of conditional expectations is required. This is not a uniform comparison of arbitrary unbounded operators.

## 3. Removing the remote antipodal wall without losing the near-zero norm

Let bounded F read the early positive arm through time t≤L (e.g. F=M(t+2)−cM(t+1) with actual maximum time 2). Set W(x)=E_vac[F|X0=x], m(x,z)=E_vac[F|X0=x,X_L=z]. The latter is the exact same conditional mean in the ordinary circle when the endpoints are its two selected walls, since the closing density depends only on the endpoints. Assume L>t; |F|≤B, then |m|,|W|≤B. Let s=L−t, u=p_L(x,z). The bridge formula gives
    u(m−W)= E[(F−W)(p_s(X_t,z)−1)|X0=x].
For u≥1/3, conditional Cauchy and Var(F|X0)≤B² imply
    u|m−W|² ≤ 3 B² E[(p_s(X_t,z)−1)²|X0=x].
For u<1/3, |m−W|≤2B and u≤3(u−1)²/4 imply
    u|m−W|² ≤ 3 B²(u−1)².
Integrate over independent π endpoints. Stationarity and the Hilbert–Schmidt identity yield
    ||m(X0,X_L)−W(X0)||_vac² ≤ 3 B² (S_(2s)+S_(2L)) ≤ 6B² S_(2s).
This pays the nonlinear two-wall-to-one-wall difference on the same target; it works for a bounded path F, not only one time slice.

## 4. Combine the three ingredients

For a central tube [−r,r] and far wall X_L outside it (r<L), use a segment [−r,L] of length ℓ=L+r. Pin the boundary slices and any allowed fixed interior data; the true conditional law of the released region depends only on these boundaries and pins. Include X_L in G, so m(X0,X_L) can be used; conditional variance of W given G agrees with the true tube update conditional on exterior, by the original Markov/DLR property. This identification must be verified for actual gauge paths; arbitrary remote conditioning cannot simply be truncated.

If finite-circle measured quantities are D_circ=||m||_circle² and V_circ=E_circle Var(m|G), then with e=e_(N,ℓ) and d=B sqrt[3(S_(2s)+S_(2L))],
    sqrt(V_vac(W|G)) ≥ [sqrt(1+S_N) sqrt(V_circ) − 2B e − d]_+,
    ||W||_vac ≤ sqrt(1+S_N) sqrt(D_circ) + B e + d.
Here [x]_+=max(x,0). Lower-bound the first by dropping its sqrt(1+S_N) factor if only a heat-tail upper is known; upper-bound the second using actual trace upper. Ratio gives a legitimate lower bound on normalized tube innovation for the fixed target. Apply each scalar inequality to a coefficient direction of a matrix table with its own B_c; a uniform relative error requires an actual common bound against the same target Gram. If near-singular Gram makes this impossible, no uniform conclusion follows. The above comparisons can also be used for directly measured norms in any shorter segment, and for the pinned-Krylov upper quantity with common conditional kernels.

### Scale of error on the paired-prefix work event (illustrative, not new certification)

Use its reported short trace budgets S_l≤r0 and hence S_j≤r0^floor(j/l). Take N=288, L=144, max time t=2, tube radius r=4, and the reported bound B=2(1+c)L_space^(3/2). For L_space=4, (l,r0)=(8,.43), c=.053988:
    remote-wall root error d≈1.35e−5; root risk transfer error 2B e≈2.23e−5.
For L_space=6, (l,r0)=(6,.27), c=.047070:
    d≈2.60e−12; 2B e≈8.06e−12.
These use the old trace-tail working events, not independently certified assumptions. The actual D gate square roots are about 4.56e−4 and 3.22e−4. Therefore the upper denominator precision remains the immediate challenge, especially in the 4³ box; do not claim the new thermal errors are automatically negligible in every weak direction. Report all actual risk and conditioning assumptions. No new production samples.

## 5. Acceptance

- First validate legitimate finite Wilson Markov slice / gauge and exact conditioning. Use paired-prefix and PINNED-KRYLOV for the frozen target, not a new source.
- Measure tube innovation with shared exterior and independent completions, then two independent future worlds per completion; see fusion-0106/BRIDGE-OPERATOR. Preserve original two walls and true conditional laws.
- Transfer root-norm budgets above using same-box physical heat traces. Distinguish finite heat-circle result, true finite-space vacuum, and infinite-space/continuum.
- Only then test the unbounded late-state or dense physical-table common bound with physical r(a). A genuine uniform positive result is still missing.

This note combines elementary spectral comparison and Hellinger/root norm bounds in the project's exact physical setting. No Lean replay or physical chain execution; no worldwide novelty claim.
