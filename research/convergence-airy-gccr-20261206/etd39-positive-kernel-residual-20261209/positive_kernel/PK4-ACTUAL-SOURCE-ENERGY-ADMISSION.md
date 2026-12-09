# PK4 — native order requires physical source energy, not merely close columns

**PROVED-DRAFT.** This is an actual compact-transfer obstruction and a legal Galerkin repair. It does not claim that an efficient source-energy comparison or interacting integration is known.

## 1. Necessary and sufficient admission

Let L be the injective positive compact original physical transfer power, and let Vhat map a finite coefficient space into the complete physical Hilbert space. For a positive definite coefficient matrix R,

\[
 \widehat V R^{-1}\widehat V^*\preceq L
\]

holds if and only if every column of Vhat lies in Ran L^{1/2} and

\[
 \boxed{\ \widehat V^*L^{-1}\widehat V\preceq R.\ }\tag{PK4.1}
\]

The expression means the quadratic form
(L^{-1/2}Vhat)*(L^{-1/2}Vhat), not a bounded inverse operator on the full physical space. This follows from the Douglas factorization theorem: Vhat R^{-1/2}=L^{1/2}Q for a contraction Q if and only if the displayed order holds. Since L is injective, the factor Q is uniquely L^{-1/2}Vhat R^{-1/2}. The theorem applies to different domain Hilbert spaces, as explicitly noted in Douglas's added-in-proof paragraph.

Equivalently the complete block matrix

\[
 \begin{pmatrix}L&\widehat V\\\widehat V^*&R\end{pmatrix}\succeq0
\]

is the required source-order certificate. A small error in only the lower finite blocks does not establish this full block condition.

## 2. Actual Wilson no-go for an L²-only repair

At a fixed finite lattice the physical neutral Hilbert space is infinite dimensional, while L is compact and injective there. Write an orthonormal neutral eigenbasis with positive eigenvalues lambda_j tending to zero. Choose a subsequence lambda_jk<=2^{-4k}, and a nonzero neutral vector

\[
 z=\varepsilon c\sum_{k\ge1}2^{-k}e_{j_k},\qquad \|z\|=\varepsilon.
\]

Then sum_k |epsilon c 2^{-k}|²/lambda_jk diverges. Thus z is physical and neutral but z is not in Ran L^{1/2}. For any actual neutral native column v in Ran L^{1/2}, v+z is outside that range. Consequently, for every finite positive r,

\[
 |v+z\rangle\langle v+z|/r\not\preceq L,
\]

despite an arbitrarily small L² column error. This proves that there is no general positive-order repair price depending only on that L² error. It uses the actual compact physical transfer, not a rare-field independence surrogate. It does not assert that every particular quadrature algorithm produces such a bad vector; it rules out the proposed error criterion.

An exact two-mode regression control makes the sign visible. For L=diag(1,epsilon^4), v=(1,0)^T, vhat=(1,epsilon)^T and R=1,

\[
 \det(L-\widehat v\widehat v^*)=-\varepsilon^2<0.
\]

The finite matrix is a control illustrating the necessity of the physical energy norm. It is not substituted for the original Wilson proof above.

## 3. Quantitative repair when source energy is actually paid

Suppose the exact native columns V satisfy VR^{-1}V*<=L, and suppose a validated comparison proves

\[
 \|L^{-1/2}(\widehat V-V)R^{-1/2}\|\le\epsilon.
\]

Then

\[
 \widehat F={\widehat V R^{-1}\widehat V^*\over(1+\epsilon)^2}
 \preceq L.\tag{PK4.2}
\]

Proof: both factors are in the required form domain. The exact normalized factor has norm at most one, so the perturbed factor has norm at most 1+epsilon. Apply (PK4.1). This retains operator positivity even if the original coefficient uncertainty was noncommuting.

For a complete residual operator-norm budget, write F=VR^{-1}V*. A direct expansion and the fact that both normalized factor products lie between zero and I give

\[
 \|F-\widehat F\|
 \le \gamma(\epsilon)\|L\|,
 \quad\gamma(\epsilon)=\min\!\left\{1,
 {2\epsilon(2+\epsilon)\over(1+\epsilon)^2}\right\}.\tag{PK4.3}
\]

Indeed if U=L^{-1/2}VR^{-1/2} and Uhat=U+D with ||D||<=epsilon, then ||Uhat Uhat*-UU*||<=2epsilon+epsilon². Divide by (1+epsilon)² and pay the additional scalar shrinkage, which is also (2epsilon+epsilon²)/(1+epsilon)². Therefore an old complete operator-norm bound ||L-F||<=tau becomes ||L-Fhat||<=tau+gamma(epsilon)||L||; a certified upper bound on ||L|| is required if this is used numerically. This is not an automatic trace or Schatten-moment error budget. Those certificates must be recomputed or separately bounded for the repaired actual columns. No hidden Perron oracle is supplied.

## 4. Legal finite-source Galerkin alternative

Choose any finite list of actual physical trial functions s_j in L²(X), and let S be their column map. Project their complete center orbit exactly; retain neutral and charged blocks. Examples include gauge-invariant polynomial spin networks, but the choice does not impose a physical source-degree cutoff. Define

\[
 V=LS,\qquad T=S^*LS,\qquad B=S^*L^2S,\qquad J=S^*L^3S.\tag{PK4.4}
\]

These are true original continuous Haar/Gauss integrals with the full magnetic action. The native factor is now H=L^{1/2}S, so T=H*H and

\[
 F=LS(S^*LS)^\dagger S^*L\preceq L.
\]

This obtains positive order by construction without approximating an exact output column in an insufficient norm. The finite source list can be small; the evolved columns LS generally have infinitely many representation components and are never replaced by a hard output cutoff. PK2's deterministic ridge identity, PK3's unwhitened inertia and the parent's complete residual moments apply with (PK4.4). PK2's probabilistic thermal discovery guarantee does not automatically apply to an arbitrary source list: its actual covariance closeness and sampling law must be established separately.

The price has moved to integrated source moments under the original law. It has not vanished. Choosing a source polynomial from numerical discovery is legal because deterministic acceptance is for every source list; claiming it covers the entire physical low spectrum still requires the complete residual certificate. All time and center scalings remain common.

## Primary proof read

Trigger: 2026-12-09 01:24:28 UTC. Read R.G. Douglas, *On majorization, factorization, and range inclusion of operators on Hilbert space*, Proceedings of the AMS17(1966),413–415, Theorem1 and its complete proof, plus the different-domain extension in the added-in-proof paragraph. Publisher retrieval failed; the exact original three-page article was read from the university-hosted scan: https://home.agh.edu.pl/~rudol/Operat/DouglasFactorizationLemma.pdf . DOI: https://doi.org/10.1090/S0002-9939-1966-0203464-1 . No scan is included in the research packet.

Douglas's theorem is standard. The return is the actual neutral compact-transfer no-go for L²-only column replacement, its correctly normalized quantitative repair, and the actual propagated-source moment route preserving the MR1 full-spectrum hypotheses.
