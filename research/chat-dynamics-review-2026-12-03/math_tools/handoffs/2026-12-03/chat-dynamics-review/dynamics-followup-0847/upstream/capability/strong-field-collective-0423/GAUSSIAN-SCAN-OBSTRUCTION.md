# COL-08 — A massive Gaussian obstruction to the scan-rate gate

2026-12-04 UTC. Independent negative control for COL-07 and the corrected [Codex endpoint alignment](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/10d605d5d9bd70a4d6f67dc31a239bffa662b19e/research/chat-dynamics-review-2026-12-03/math_tools/handoffs/2026-12-03/chat-dynamics-review/collective-followup-0341/ENDPOINT_ALIGNMENT.md). This is not a Wilson counterexample. It tests a proposed sufficient proof strategy on a model with a known fixed positive physical mass. Critical slowing and multigrid for Gaussian fields are established [Goodman–Sokal 1989](https://doi.org/10.1103/PhysRevD.40.2035); 4D non-Abelian time-slice multigrid kinematical difficulties are documented [Grabenstein–Pinn 1994](https://arxiv.org/abs/hep-lat/9406013). Our calculation is specifically the central-state color-scan physical bridge ratio. No novelty claim for critical slowing itself.

## Exact Gaussian scan

Let d spatial dimensions, even periodic spatial sides, lattice spacing a, fixed physical mass M>0. Scalar Gaussian path action, up to a common positive precision scalar:
    (1/2) Σ_(t,x) [(φ_(t+1,x)−φ_(t,x))² + Σ_i(φ_(t,x+ei)−φ_(t,x))² + μ² φ_(t,x)²],
    μ=2 sinh(aM/2).
The zero spatial momentum mode has stationary time covariance G∞(t)=exp(-aM |t|)/(2 sinh(aM)), exactly. Its physical transfer eigenvalue is exp(-aM), so the true mode is massive at all a. Fix endpoints t=±R with R integer and Ra=h>0. The interior conditional law is Gaussian with Dirichlet time precision A=-Δ_t−Δ_sp+μ², shifted by the endpoint-dependent mean. The shift is fixed by all color updates and independent of the centered fluctuations.

Release all temporal columns of one spatial parity color, condition on other parity and endpoints. The within-column precision is D=-Δ_t+(2d+μ²)I. Let Q_even,Q_odd be true conditional projections, K=(Q_even+Q_odd)/2. On linear functions of the centered fluctuations, K acts via I−(1/2) A D^-1 on coefficient vectors. This follows by subtracting the linear conditional residual D^-1(Aφ)_x for each updated x; the 1/2 arises from random color. A and D commute in this Gaussian model. Spatial Fourier zero mode and sine Dirichlet modes k=1,...,2R−1 diagonalize this action:
    ω_k=4 sin²(π k/(4R)),
    t_k=μ²+ω_k,
    q_k=1−t_k/[2(2d+t_k)].
The central-time sine eigenvector squared is 1/R for odd k and zero for even k. Thus for the normalized central zero-momentum variable, compressed exact scan loss
    T_m=(2 sinh(aM)/R) Σ_(k odd) (1−q_k^m)/t_k.
The exact full bridge variance ratio is
    V_*=lim_(m→∞) T_m = tanh(aMR),
also directly from the two-end conditional variance of the stationary Gaussian AR(1) mode.

Use 1−q^m≤min(1,m(1−q)) and ω_k≥k²/R². Then
    T_m ≤ (2 sinh(aM)/R) Σ_(k≥1) min(R²/k²,m/(4d))
        ≤ (2/√d) sinh(aM) √m.
For the sum use decreasing integrand and integral over [0,∞): ∫min(R²/x²,m/(4d)) dx=R√(m/d). Hence for fixed M,h, if m=o(a^-2), T_m→0 but V_*→tanh(Mh)>0. In particular even a hypothetical constant cβ=1 in the old m≤C b cβ, b~h'/a, cannot make that scan-gate hold for this model. The scan gate is sufficient, not necessary. It may still work for particular Wilson sources, but failure is not evidence of a massless physical sector and need not be a good proof target.

## Why the direct one-step spectral amplification can succeed

The same exact formula gives
    sinh(aM)/(2d+μ²+4) ≤ T_1 ≤ sinh(aM)/(2d+μ²).
Here there are R odd k. The *compressed central operator* T_1 preserves the first Gaussian chaos (conditional means linear), and commutes with spatial translations because average parity scan is translation invariant. The single zero spatial momentum linear function is an eigenvector, eigenvalue T_1~a. Thus the full operator rational amplification k_(b/2)(c T_1), b~h'/a, can yield a common positive loss at a fixed physical time even when all scans of O(b) fail.

In the real conditional Gaussian temporal column (fixed other parity), the posterior variance of X0 given X1 is at least the variance given every other column time, namely 1/(2+2d+μ²). The marginal variance of X0 ≤1/(2d+μ²). Hence the maximal-correlation loss of the Gaussian adjacent pair ≥(2d+μ²)/(2+2d+μ²)≥d/(d+1), uniformly exterior and cutoff. For a bivariate nondegenerate Gaussian the maximal correlation equals the absolute linear correlation; Hermite diagonalization proves this. Independent columns tensorize. Therefore the operator comparison with c=d/(d+1) is legitimate for this model; there is no requirement that the scan reach V_* in O(b) steps. The projected first moment can be used in this example because of the exact eigenvector relation, not arbitrary concave Jensen compression.

## A better target: actual physical low-band contradiction

For the original Wilson model suppose one has proved D2=I−P²≥c T, for a positive bounded central innovation T. For a normalized state in actual physical H≤E0, D2≤(1−exp(-2aE0)) I on this band. In particular
    <w,Tw>≤(1−exp(-2aE0))/c.
If one can show <w,Tw>≥κ a/c for all nonvacuum normalized states in a common low band, then 1−exp(-2aE0)≥κ a and E0≥−log(1−κ a)/(2a). No auxiliary T² control or scan rate is necessary for this contradiction; the price is that the true physical band (or a correctly tilted late-state sequence) must be identified. For a fixed finite source table not assumed physically low-band, one cannot use the same linear amplification; use full spectral functional calculus or a valid two-moment certificate. This is the intended shift of research priority, not an obtained uniform Wilson lower.

For fixed cutoff late w_n=P^n v/||P^n v||, the same-source spectral endpoint λ_+ gives lim <w_n,D2 w_n>=1−λ_+². Thus any lower of limsup <w_n,Tw_n> in the correct scale gives a visible spectral endpoint bound. Limits in a, spatial volume, n and the specified OS phase must still be matched. Do not interchange them using this toy.

## Numerical control

For d=3, M=h=1, R=16,64,256,1024,4096 (a=1/R), the executed sine sum gives respectively T_R=.0746493,.0399637,.0202662,.0101677,.00508818 while V_*=.76159416 for every R. T_(R²)≈.31556,.31682,.31690,.316908,.316908. T_1/a→.129099445. These are floating-point checks of an analytic negative control, not Wilson Monte Carlo. Exact formula and bound above do not depend on the numerical check.
