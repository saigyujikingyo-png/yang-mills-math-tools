# FE — finite affine entropy residual certificate

2026-12-06. An independently derived finite-dimensional adapter, motivated by the same-marginal entropy certificate in Google DeepMind's [AlphaEvolve omega verifier](https://github.com/google-deepmind/alphaevolve/blob/c42694909d50f92cb01c2d50916f022b1c7e74d1/omega/verification.ipynb), especially `require_same_marginals`, `compute_max_derivative`, and the `H(y)+2*eps` penalty. The elementary result below is proved here; no novelty claim or theorem about the Wilson measure is made.

## FE1. Exact identity and certified upper bound

Let Ω be a finite, explicitly specified allowed support, and let

\[
\mathcal P_b=\{p\in\mathbb R_+^\Omega:\mathbf1^Tp=1,\ Ap=b\}.
\]

Take an **exactly feasible** candidate q with qᵢ>0 for every i∈Ω. Coordinates forced to be zero by a proved support restriction must be removed before applying the lemma; observed small coordinates cannot simply be discarded. Use natural logarithms, and define

\[
H(p)=-\sum_i p_i\log p_i,\qquad
g_i=\nabla_iH(q)=-1-\log q_i,
\quad r=g-A^T\lambda-c\mathbf1.
\]

Here λ and c are arbitrary; they may come from a floating optimizer but are fixed, checked numbers in the final certificate. Set ρ=maxᵢrᵢ−minᵢrᵢ. For every p∈𝒫_b,

\[
\boxed{H(p)-H(q)=r^T(p-q)-D(p\Vert q).}
\tag{FE1}
\]

Consequently,

\[
\begin{aligned}
H(p)-H(q)
&\le \rho,\\
H(p)-H(q)
&\le \log\!\sum_iq_i e^{r_i}-\sum_iq_i r_i
\le\frac{\rho^2}{8}.
\end{aligned}
\tag{FE2}
\]

If \(\|r\|_\infty\le\varepsilon\), this gives
\(\sup_{p\in\mathcal P_b}H(p)\le H(q)+\min(2\varepsilon,\varepsilon^2/2)\).
The quadratic price is often more useful for a genuinely small residual. Neither bound has a factor |Ω|.

**Proof.** Expand the definition of relative entropy to obtain
\(H(p)-H(q)=g^T(p-q)-D(p\Vert q)\).
Both affine terms disappear because A(p−q)=0 and 1ᵀ(p−q)=0. Since D≥0 and p,q are probability vectors, rᵀ(p−q)≤ρ.

For the sharper estimate, put \(\tilde q_i=q_i e^{r_i}/\sum_jq_j e^{r_j}\). The identity
\(r^Tp-D(p\Vert q)=\log\sum_iq_i e^{r_i}-D(p\Vert\tilde q)\)
gives the middle bound in FE2. To prove the last bound without an external concentration theorem, let
\(\phi(t)=\log\sum_iq_i e^{t(r_i-E_qr)}\).
Then φ(0)=φ′(0)=0, and φ″(t) is the variance of r under the exponentially tilted probability. Every such variance is at most ρ²/4: subtract the midpoint of the interval containing r and use that variance is the minimum centered second moment. Integrating φ″ twice on [0,1] gives φ(1)≤ρ²/8. ∎

The residual only matters modulo the affine row span and constants. This is the exact cancellation to preserve; independent coordinatewise errors before imposing Ap=b can lose it.

## FE2. Turning an optimizer output into a finite certificate

1. Freeze Ω, A, b and the interpretation of each row. Retain the sector, pinned boundary and physical block from which they arise.
2. Rationalize q and **repair feasibility exactly**: q>0, Σq=1, Aq=b. Rounding coordinates independently is insufficient. A rational basis for the affine nullspace can parameterize a valid repair; positivity must be checked afterward.
3. Fix rational λ and c. Enclose each log qᵢ in a proved rational interval [ℓᵢ,uᵢ]. Enclose the residual by
   \([ -1-u_i-(A^T\lambda)_i-c,\ -1-\ell_i-(A^T\lambda)_i-c]\).
4. Let L be the minimum lower endpoint and U the maximum upper endpoint. Then ρ≤U−L and \(H(q)\le-\sum_iq_i\ell_i=:H_+\).
5. Output the completely explicit bound
   \[
   \sup_{p\in\mathcal P_b}H(p)
   \le H_+ +\min\{U-L,(U-L)^2/8\}.
   \tag{FE3}
   \]

The supplied `affine_entropy_certificate.py` implements these steps using `fractions.Fraction`. It obtains logarithm intervals by reducing x to 2ᵏr with 1≤r<2 and using

\[
\log r=2\sum_{j=0}^{n-1}\frac{z^{2j+1}}{2j+1}+R_n,
\quad z=\frac{r-1}{r+1},\quad
0\le R_n\le\frac{2z^{2n+1}}{(2n+1)(1-z^2)}.
\]

The same series bounds log 2. This avoids importing the source notebook's floating logarithm/ULP guard as an unaudited arithmetic guarantee. We read that implementation; we did not replay its full matrix-multiplication certificate or certify its logarithm library contract.

**Imperfect feasibility is a separate price.** If p is feasible but Aq≠b, FE1 gains \(\lambda^T(b-Aq)\). A certificate may explicitly bound that term, but the supplied implementation rejects such q. Calling two arrays “approximately the same marginal” does not authorize its deletion.

## FE3. Weighted joint distributions and the Wilson interface

For any known positive weights wᵢ, define
\(\mathcal F_w(p)=H(p)+\sum_i p_i\log w_i\).
Exactly the same proof works with
\(g_i=\log w_i-\log q_i-1\):

\[
\mathcal F_w(p)-\mathcal F_w(q)
=r^T(p-q)-D(p\Vert q).
\tag{FE4}
\]

Thus a finite block optimizer can search for q and affine multipliers; the certificate pays only the part of the logarithmic joint weight not eliminated by proved affine constraints. Candidate inputs include an exact center-assignment support after strong-pivot elimination and proved common marginal constraints under the same frozen SO(3) boundary. A hard parity constraint belongs in Ω; a claimed expectation identity belongs in A,b and requires its own proof.

To use this on an actual Wilson block one must still supply:

- the exact positive joint weights, or certified logarithm intervals for their Haar integrals;
- proof that the physical distribution belongs to 𝒫_b;
- the same reference normalization and sector accounting across the ratios being compared;
- the required volume/cutoff uniform residual bound or marked connected bound.

The unconstrained Gibbs variational formula equals log Σwᵢ. A constrained supremum equals it only when the actual Gibbs law satisfies the imposed constraints. In particular, imposing convenient marginals can turn an intended **upper** bound on log Z into a bound on a smaller variational problem. This adapter does not justify that step.

## FE4. The correlation countercontrol

On Ω={00,01,10,11}, the uniform law q and
\[
p_+=(1/2,0,0,1/2),\qquad p_-=(0,1/2,1/2,0)
\]
all have uniform one-bit marginals. Yet
\(E_q(-1)^{X+Y}=0\), \(E_{p_+}(-1)^{X+Y}=1\), and \(E_{p_-}(-1)^{X+Y}=-1\).
For uniform q the entropy residual is exactly constant, so FE2 has zero excess, while these correlations still differ maximally. **Same marginals and a maximum-entropy certificate do not imply independence, small center bias, or a small connected winding coefficient.** Additional lower control on the physical entropy/free energy or a separate joint-activity estimate is required.

## Executed replay and scope

Run `python affine_entropy_certificate.py` in this directory. `AFFINE-ENTROPY-CHECKS.json` records exact rational bounds, with decimal displays only for convenience. The replay checks exact uniform marginals; a nonoptimal correlated candidate q=(3/8,1/8,1/8,3/8); rejection of zero support, incorrect normalization and incorrect marginals; and the correlation countercontrol above.

The nonoptimal candidate receives an entropy upper bound 1.4063509452803264, including a quadratic excess price 0.15086862010157276. The exact feasible optimum is log 4≈1.3862943611. This is a finite proof adapter and diagnostic, not a Wilson RG, mass-gap, or new concentration theorem.
