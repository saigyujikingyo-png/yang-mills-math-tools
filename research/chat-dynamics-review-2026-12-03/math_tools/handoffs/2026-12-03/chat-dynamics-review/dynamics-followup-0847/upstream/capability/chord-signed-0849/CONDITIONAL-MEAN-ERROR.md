# COL-14: Source-relative error budget for signed conditional means

2026-12-04. Extends [COL-06 multiplicative conditional variance](../column-dynamics-1204/COLUMN-INTEGRATION.md) to SIGNED conditional means and the new COL-13 nested conditional cross. Standard Cauchy/chi-square mathematics rederived, no novelty claim. This does not assume approximate conditional laws are stationary or that the original full conditional is a product.

## 1. Relative density controls covariance-weighted error, not tiny signed means themselves

Let exact conditional probability μ and implementable conditional probability ν on the SAME variables obey e^(-ε)≤r=dμ/dν≤e^ε. Since Eν r=1, (r−m)(M−r)≥0 with m=e^-ε,M=e^ε implies
    χ²(μ|ν)=Eν(r−1)²≤(M−1)(1−m)=4 sinh²(ε/2).
For a row of arbitrary L²(ν) observables F, Δ=Eμ F−Eν F,
    Δ*Δ ≤ χ²(μ|ν) Cov_ν(F).
This is matrix Cauchy on (r−1) and each centered coefficient combination. It holds conditionally on frozen exterior and after averaging over the same exterior law. In particular this budgets an approximate signed cancellation by the actual centered variance, not ||F||∞ or the near-zero signed mean. Multiplicative mean accuracy does NOT follow from a multiplicative density ratio; even an exact zero can become nonzero.

If k is the other factor of a cross measurement depending only on frozen exterior, the induced error is at most sqrt(E|k|² E[χ² Var_ν F]), or, more sharply, the direct average of |k| sqrt(χ² Var_ν F). For tables keep covariance matrices and coefficient-wise inequalities. Exact independent future-world generation in COL-13 requires proper conditioning; finite sweeps from the same parent do not pay such a density ratio automatically. Can use a separate L² residual budget for conditional-mean convergence.

## 2. Exploit actual independent columns: quadratic accumulation

If exact conditional law and approximant are products μ=⊗ μ_e,ν=⊗ν_e (genuine conflict-free column release given full exterior), let η_e bound χ²(μ_e|ν_e). Then
    1+χ²(μ|ν)=∏(1+χ²(μ_e|ν_e))≤exp(Σ η_e).
Consequently the signed-mean error for ANY L² F under the product is bounded in square by [exp(Ση_e)−1] Var_ν(F), not by a factor of order (Σ ε_e)². If F is additive over independent columns, F=F_0+Σ F_e, with actual exterior-dependent coefficients, a stronger exact budget is
    Δ*Δ ≤ (Σ η_e) Σ Cov_νe(F_e) = (Ση_e) Cov_ν(F).
Proof: Δ=ΣΔ_e; apply weighted Cauchy for each coefficient direction with |Δ_e c|≤sqrt(η_e Var_νe(F_e c)). This avoids the exponential product bound entirely for additive F. At small ε and M identical bounds the norm price is O(sqrt(M) ε), versus O(M ε) in a worst pointwise density product. For conditional variance/positive expectations retain the earlier multiplicative estimate when appropriate; do not substitute this signed-mean bound for a trajectory likelihood bound.

## 3. Concrete Wilson use: exactly integrate the three-time shear along columns

Given all other original spatial links and genuine temporal endpoints of a color tube, same-color columns are independent 1D quaternion chains (COL-04). A sum of spatial plaquette half-traces is affine in the released links of that color because no plaquette contains two of them. Thus the entire frozen raw F=Σ_{i=1}^3 c_i M(X_i) has the exact additive decomposition
    F=F_0(exterior)+Σ_e Σ_i c_i [L_(e,i)(exterior)·q_(e,i)].
The coefficients are the actual original staple products and source normalization; no frozen arbitrary surrogate. This holds for any finite collection of insertion times inside the tube and the correct source orientation. Transfer of positive Taylor polynomial messages plus exact Haar monomials (COL-06) computes the conditional mean and each column's full time-cross covariance by one/two insertions into the same 1D contraction. All cross-time terms in a column must be kept, since the cancellation f_star uses signed coefficients. For fixed rational fields, polynomial integrals are rational; actual input uncertainty and certified evaluation separately needed.

This provides a deterministic Rao–Blackwell readout of F for a full color release, with explicit variance-aware signed mean error. It preserves the expectation conditional on any wall information included in the exterior. An exact full conditional future given walls alone is NOT obtained by integrating one color: exterior correlations and unresolved other colors remain. For a true wall-pinned projection, successive actual Gibbs colors preserve conditional means and one can use the earlier PINNED-KRYLOV positive norm bounds with exact conditional readouts, but must not claim a known global convergence rate. Use actual conditional world and correct thermal orbit wall data in the COL-13 cross gate. A single-column calculation and its relative density error cannot silently pay the entire four-dimensional source reconditioning.

No new Wilson simulations or conditional sampler built here. The result makes the exact budget for a signed cancellation distinct from the previous positive covariance and full-trajectory budgets.

