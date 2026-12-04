# COL-03 — Collective rotations, geometric-mean cancellation and physical variance

2026-12-04. Inspired by Codex rare-seam likelihood binning, prior Ramanujan MC exact main-term cancellation, and COL-01/02. Actual finite-volume original Wilson inequalities, no assumed gap, no uniform continuum coercivity proved. We change the pair geometry from two independent marginal configurations (whose chord l1 distance is often large) to two symmetric collective translations of the SAME middle configuration. This retains the original interaction and pays a quadratic l2 displacement budget in the joint density. The remaining likelihood imbalance and source concentration are explicit.

## 1. An exact finite-rotation comparison for any number of moved links

Use the original two-slice joint density ρ(x,y)=λ0^(-1)φ(x)φ(y)K(x,y) with probability Haar dxdy, as in COL-01. Here φ(x)=M(x)² Z(x)/λ0. The positive kernel implies log Z is convex as a function of ambient link coordinates; on product spheres its Hessian is the covariance minus a term bounded below by −β I, from COL-02. Thus
    Hess_x log ρ(x,y) ≥ −18β I.
Indeed spatial βS_sp contributes ≥−16β I, log Z ≥−β I, electric βΣx_e·y_e ≥−β I. No lower curvature of the negative log density is asserted.

Choose deterministic imaginary quaternions v_e, right translate
    x_±=(x_e exp(±v_e))_e,  V²=Σ_e |v_e|².
Both maps preserve product Haar exactly. The path t↦x exp(tv) is a product geodesic of constant speed V. Write ρ_±=ρ(x_±,y), c=9β V². Integration of the second derivative on [-1,1] gives pointwise
    sqrt(ρ_+ ρ_−) ≥ exp(−c) ρ(x,y).                           (1)
This pays **total squared displacement**, not sum of absolute chord lengths. It is independent of how many links move, including physical-size blocks. It uses the actual Perron equation for φ, not an approximate boundary action.

Let ℓ(x,y)=log(ρ_+/ρ_−). Because each translated density integrates to one, (1) and the arithmetic/geometric mean identity give
    E_ρ cosh(ℓ/2) ≤ exp(c).
Consequently
    Pr_ρ(|ℓ|>L) ≤ [exp(c)−1]/[cosh(L/2)−1],  L>0.            (2)
No Markov-chain mixing or pointwise upper bound on Γ needed. This is a dimension-free exponential imbalance-tail bound for shifts of bounded βV². In particular the two shifted joint laws have Hellinger affinity ≥e^(-c).

## 2. A collective finite-difference form below the REAL physical loss

Let w be any square-integrable central function, u(y)=E[w(X)|Y=y]=Pw(y). Let
    h_v(x,y)=2ρ_+ρ_−/(ρ_++ρ_−)
            =sqrt(ρ_+ρ_−) sech(ℓ/2)
(the harmonic mean of the two densities).
Pointwise weighted completion of the square gives
    (h_v/2)|w(x_+)−w(x_−)|²
      ≤ρ_+|w(x_+)−u(y)|²+ρ_−|w(x_−)−u(y)|².
Integrate; each right term is exactly <w,(I−P²)w> by Haar change of variables. Therefore define
    <w,J_v w>=(1/4)∫ h_v |w(x_+)−w(x_−)|² dxdy.
Then
    0≤J_v≤I−P²≤I,
    <w,(I−P²)w>≥(e^(-c)/4) E_ρ[sech(ℓ/2)|w(x_+)−w(x_−)|²].  (3)
This is valid for all w∈L²(π): the h_v weight ensures integrability by the same square completion with u=0. It extends to finite complex target tables by polarization. The central form J_v can be written using integrated h_v; no actual matrix inverse or hand-chosen loop dictionary. Average J_v over ANY probability law of deterministic rotations independent of the sample; D2≥J_avg. For physical gauge invariance, average directions over gauge conjugations, or compress the form to physical functions. Do not assume field-dependent shifts preserve Haar or the same bound without proving the Jacobian/acceleration budget.

For b≥2, COL-01 rational functional calculus gives the **actual coarse physical inequality**
    I−P^b ≥ k_(b/2)(J_avg).
Thus a uniform common spectral fraction of the actual W in J_avg≥τ/b implies fixed physical loss at least η·(τ/2)/(1+τ/2). For a dense reducing physical subspace with uniform J_avg lower κ/b it gives a mass bound. Noncommuting compression must retain the spectral fraction or a legitimate two-moment/Schur bound; a finite table average is insufficient.

## 3. A direct volume-free necessary condition on physical soft states

There is also an unweighted L¹ collective translation bound. By (1), the triangle inequality with u and weighted Cauchy,
    E_π |w(x_+)−w(x_−)|
      ≤ e^c ∫sqrt(ρ_+ρ_−)(|w(x_+)−u|+|w(x_−)−u|) dxdy
      ≤ 2e^c sqrt(<w,D2 w>).
For general w the left integrability follows from the bound. In particular any normalized H≤E* state satisfies
    E_π |w(x_+)−w(x_−)| ≤2e^(9βV²) sqrt(1−e^(-2aE*)).
When βV²≤C fixed and a→0, the collective oscillation tends to zero, uniformly in volume for every deterministic direction with that total l2 budget. This is stronger than merely testing each edge separately, and compatible with soft collective massless modes.

For bounded w, |w|≤M, one can bound the unweighted squared oscillation. From (3) on the good event |ℓ|≤L, and (2) on its complement:
    E_π |w(x_+)−w(x_−)|²
      ≤4 e^c cosh(L/2)<w,D2w>
         +4M² (e^c−1)/(cosh(L/2)−1).                         (4)
For small δ=<w,D2w>, take cosh(L/2)=1+M/sqrt(δ) (δ>0, M>0). Then RHS≤4e^c δ+4M sqrt(δ)(2e^c−1). At δ=0 pass L→∞, which is consistent with constants. For a normalized bounded family with common M and δ=O(a), the unweighted collective squared oscillation is O(sqrt(a)). For arbitrary complex w, radial clipping to disk of radius M is nonexpansive and the true Markov Dirichlet form D2 decreases under clipping. Thus (4) also applies to the clipped states at the original energy-loss budget, with M fixed. Passing back to the original w requires true uniform integrability under the relevant shifted measures, not merely ||w||₂=1. Rare state concentration is a real missing input. Do not claim full L² collective regularity without it.

## 4. A measurable expression without explicitly computing ψ

On a given middle x and neighbor y, exact cancellation gives
    ℓ = β[S_sp(x_+)−S_sp(x_−)]
        +log[Z(x_+)/Z(x_−)]
        +β Σ_e (x_+e−x_−e)·y_e.
The Z ratio can be expressed in terms of the same one-arm conditional law P_x:
    Z(x_+)/Z(x_−)
      = E_{P_x} exp(βΣ_e(x_+e−x_e)·Y_e) /
        E_{P_x} exp(βΣ_e(x_−e−x_e)·Y_e).
All are positive integrals. They can have severe finite-sample overlap issues; use local positive intermediate bridge steps or a rigorous conditional approximation, retain error in the log ratio. The analytic tail (2) bounds a probability, not a source-weighted variance. Must not insert a fitted approximate ℓ without error in (3). In finite heat circles, the ordinary Perron pair law is not automatically present; use same-target vacuum identification and thermal error. A real gauge-invariant late target W=P^n v is a conditional mean and its squared differences can be read with two independent future worlds per shifted x as before, but correct joint sampling and weighting are essential.

## 5. Concrete aggressive test

- Freeze same source and physical target table, choose random right rotations on a physically sized spatial block, scale total Σ|v|²=κ/β, not individual angle constant. Compare different direction ensembles: independent isotropic tangent signs, smooth collective profiles, gauge-projected/test symmetry directions. At first use deterministic Haar rotations or gauge-averaged distribution; source-dependent maps require a separate proof.
- Read weighted collective difference in (3), full target Gram, likelihood imbalance and target-weighted bad events. Choose a common physical b=h/a and compare target spectral moments of J_avg. Do not call large static collective variation a mass theorem; need the actual lower at least order 1/b plus adequate spectral weight/coverage. If variation vanishes faster, report the obstruction, change collective coordinates and test physical-width alternatives.
- COL-02's variational vector fields can generate candidate smooth collective directions. Preserve the actual price when optimizing; proof of uniform source-dependent coverage is the genuine remaining nonperturbative task.
- Keep massless control: a collective mode spread over M independent coordinates, with coefficients 1/sqrt(M), can have tiny single-link residual and still variance one. If temporal eigenvalue is 1−a², D2≈2a² and physical h/a loss→0. Our inequalities only give upper constraints, all compatible. A fixed small displacement with l2 norm O(β^-1/2) need not expose such a mode. No general lower bound from likelihood concentration alone.

No new Wilson chains, no Lean, no worldwide originality assertion. Proofs use exact original finite-volume transfer/geometry; uniform actual collective response is not obtained.
