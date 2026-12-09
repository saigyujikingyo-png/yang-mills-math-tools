# Cold review of CG1: covariance-uniform Gaussian obstruction

Reviewer: `window_audit`, same model team. Date: 2026-12-09.
Reviewed file: `root/CG1-CORRELATED-GAUSSIAN-OBSTRUCTION.md`, complete text available at review time. Also read `growing_cold_bounds/REPORT.md`, including its exact Haar chart, weighted expansion, radial cumulant and actual cactus scope.

**Verdict: PASS within the declared control-graph and inherited-input scope. No required correction found.** This is same-team mathematical review, not external-model review, formal verification or an additional ETD event. The review does not claim an independent proof of the entire GC-A weighted operator expansion or of the earlier BW4 tree-channel construction.

## 1. Arbitrary-covariance witness

For a real covariance block V, the proposed polynomial is precisely the normal-ordered radial quartic:

\[
 W_V(x)=|x|^4-2\operatorname{tr}V\,|x|^2-4x^TVx
 +(\operatorname{tr}V)^2+2\operatorname{tr}(V^2).
\]

The Gaussian expectation is zero. Under the actual radial cell law with covariance `v I`, expanding `V=vI+H` gives exactly

\[
 E_pW_V=\gamma+(\operatorname{tr}H)^2+2\operatorname{tr}(H^2).
\]

In particular the covariance mismatch contributes a nonnegative term; it cannot cancel the positive actual fourth cumulant. The subsequent `Delta >= c M/beta+2A` is valid for sufficiently large beta with one fixed threshold independent of M and the candidate covariance.

The cross-block Wick contraction is also correct:

\[
 E_q[W_{V_i}(X_i)W_{V_j}(X_j)]
 =8\|C_{ij}\|_F^4+16\operatorname{tr}[(C_{ij}C_{ij}^T)^2].
\]

Only cross-block pairings survive normal ordering. Their index contractions produce the displayed two invariants. As elementary checks, dimension one reduces to `24 c^4`, and `C=v I_d` gives `8d(d+2)v^4`, the known direct radial-Hermite variance. This formula does not require identical or isotropic Gaussian marginal covariances.

## 2. Covariance scale and variance payment

For a positive block covariance, `C_ij=V_i^(1/2) R_ij V_j^(1/2)` with a contraction `R_ij`. Hence

\[
 \|C_{ij}\|_F^2\le\|V_i\|_F\|V_j\|_F.
\]

With `D=diag(||V_i||_F I_3)` this gives

\[
 \sum_{ij}\|C_{ij}\|_F^4
 \le\operatorname{tr}(D\Sigma D\Sigma)
 \le\|\Sigma\|^2\operatorname{tr}(D^2).
\]

The last inequality can be justified by Schatten Holder, or by applying trace eigenvalue monotonicity to `0<=D^(1/2)Sigma D^(1/2)<=K D`. No inverse covariance or condition number occurs. Since `sum ||V_i||_F^2 <= 2A+6 M v^2`, the claimed Gaussian variance bound follows.

Under the actual product vacuum, the constant term of `W_V` does not enter its variance, and its quadratic coefficients have size `O(||V||)`. The uniform eighth moment therefore gives `Var_p W_V<=C(1+||V||_F^2)`. Exact cell independence then yields `Var_p Z<=C(A+M)`. The independence is used only after the original cactus vacuum factorization; it is not asserted for arbitrary interacting Wilson states or physical observables.

## 3. The unbounded-covariance escape is covered

The event splitting inequality for affinity is valid for every event. With the quartic separating event, Chebyshev gives

\[
 F_{\rm cl}\le8(\operatorname{Var}_pZ+\operatorname{Var}_qZ)/\Delta^2.
\]

For `A>=0`, `beta>=1`, the step

\[
 (A+M)/(A+M/\beta)^2\le\beta^2/M
\]

is valid, for instance from `A+M<=beta(A+M/beta)`.

For a unit top covariance eigenvector, the actual scalar variance is exactly v even if the eigenvector spreads across all cells. Its law need not be Gaussian. The actual tail is paid by Chebyshev; the Gaussian comparison small-ball probability is bounded by its maximal density. Choosing `R=v^(1/3) K^(1/6)` yields `F_cl<=C K^(-1/3)` with the stated uniformity.

When `t=beta^2/M<=1`, split at `K=t^(-3/7)`. Below this threshold, `t(1+K^2)<=2t^(1/7)`; above it, `K^(-1/3)<=t^(1/7)`. For `t>1`, the trivial fidelity cap applies. Thus the exponent `1/7`, the supremum over all positive covariance matrices, and the clipping at one are correct. The candidate-dependent witness and event are legitimate: they are constructed separately for each Gaussian, while all constants are independent of that choice.

## 4. Global Haar unitary and cumulant input

The radial map is increasing and onto `[0,infinity)`. Its value and first derivative agree at `theta=pi/2`, with derivative `sqrt(beta)` on both sides. It sends the excluded Haar-null antipode to infinity and commutes with conjugation. The stated Jacobian is correct because Haar is `(1/(2pi^2)) sin^2(theta)dtheta dOmega`, whereas Lebesgue measure is `r^2 dr dOmega`. Multiplication by its square root and pullback is therefore an exact onto L2 unitary. No Gaussian has been silently restricted or conditioned.

The eigenfunction envelope follows from the actual rooted equation, the lower Perron-root bound in deficit normalization, and `||p_beta^{*4}||_2<=||p_beta||_2`. On the outer hemisphere the deficit is at least one, and every fixed logarithmic radial moment is Haar integrable. This proves the exponential outer estimate and makes all fixed moments through eight robust under the global chart completion.

From the growing-cold expansion, the coefficient can also be checked directly: the radial degree-five polynomial is orthogonal to one and to `r^2`, with squared norm 30. Its amplitude coefficient `a5=23sqrt(2)/1536` therefore contributes `2 a5*30=115sqrt(2)/128` to the radial fourth cumulant. The covariance-changing degree-three component cancels. The global chart leaves this coefficient unchanged by the paid tail bound.

The theorem concerns Gaussian amplitudes in this specified Haar-unitary coordinate. It is not a coordinate-free characterization of every possible Gaussianization map. Arbitrary quadratic phases cannot help its overlap, by the triangle inequality. A Gauss projection of a noninvariant Gaussian may be non-Gaussian and is correctly excluded from the stated family.

## 5. Actual connected spectral implication

Given the exact inherited factorization, the bridge/Gauss factor is a positive contraction commuting with the full tensor cell transfer and fixing its class-product Perron vector. The full rooted angular-sector ratio, not just the character-sector ratio, controls the tensor orthogonal complement. Thus one fixed sufficiently large beta threshold works for every M, and the complete physical cactus has the asserted contraction bound. There is no interchange of a growing-graph cold limit here.

For any normalized admitted trial g, positivity gives `T^N>=|Omega><Omega|`, so compression to `g^perp` has norm at least `1-F`. The actual Rayleigh denominator is at most `F+q_*^N(1-F)`. Therefore (5.1) is correct. Fixed N gives the lower limiting obstruction `q_*^(-N)>1`; if N also grows, both terms in the denominator tend to zero, so the bound diverges.

This remains an ansatz failure in a gapped **connected cactus**, with no winding electric sectors. The paper explicitly does not transfer it to a filled three-dimensional box or the four-dimensional continuum. Its positive quartic mechanism also occurs in the compact U(1) control; no non-Abelian mass-generation conclusion is claimed.

## Review limits

The new covariance-uniform, chart-completion and fidelity-to-deflation arguments pass this cold review. Their inherited actual cell asymptotic and full rooted cactus identity remain explicit dependencies. No new program was necessary for the above algebraic review, and no extra check or event count is claimed. This review does not alter the frozen `window_audit/` packet.
