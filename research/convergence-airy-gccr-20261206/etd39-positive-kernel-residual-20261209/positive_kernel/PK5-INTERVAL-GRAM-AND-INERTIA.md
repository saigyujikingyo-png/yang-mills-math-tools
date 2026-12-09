# PK5 — interval actual moments define a legal positive cut and an upper inertia pencil

**PROVED-DRAFT.** Finite arithmetic certificate contract on exact original physical columns. Validated continuous integration is still required. No approximate output column is silently identified with a true one.

## 1. Define the approximant by a certified upper source Gram

Let H be the actual midpoint/source map from PK1, PK2 or PK4; V=L^{1/2}H, T=H*H. Suppose a Hermitian rational matrix That and a rigorous epsilon_T>=0 satisfy

\[
 \|T-\widehat T\|\le\epsilon_T.
\]

Choose a positive rational delta and define the *exact rational design matrix*

\[
 R=\widehat T+(\delta+\epsilon_T)I.\tag{PK5.1}
\]

Then

\[
 T+\delta I\preceq R\preceq T+(\delta+2\epsilon_T)I,
 \quad R\succeq\delta I,
 \quad F_R=VR^{-1}V^*\preceq L.\tag{PK5.2}
\]

Thus entry uncertainty has changed a finite source design, while the physical transfer and columns remain exact. This avoids the forbidden L²-only replacement in PK4. It works when That itself is indefinite or when R mixes exact redundant and nonredundant directions.

Inverse order gives

\[
 F_{\delta+2\epsilon_T}\preceq F_R\preceq F_\delta,
 \qquad E_\delta\preceq E_R\preceq E_{\delta+2\epsilon_T}.\tag{PK5.3}
\]

In the normalized thermal setting of PK2, on its genuine discovery event and when delta>=eta||C||,

\[
 0\preceq E_R\preceq(\delta+2\epsilon_T)I,\qquad
 \operatorname{cond}_2(R)
 \le1+{\|T\|+2\epsilon_T\over\delta}.\tag{PK5.4}
\]

For delta=eta d_+/(1-eta), d_+>=||T||, the last expression is at most 1/eta+2epsilon_T/delta. For raw L=Z C, multiply the residual price by the same physical trace Z; do not multiply the dimensionless source ridge or its Gram by an unrelated sector scalar. Deterministic moment verification of E_R may replace the probabilistic price entirely.

The source interval must enclose the exact diagonal denominators, center sums and 1/n factors where PK2 normalization is used. TC4's entry-to-norm estimate or a direct row/Frobenius bound can supply epsilon_T, but ignoring uncertain denominators cannot.

## 2. Bound the exact sharp pencil without B whitening

Let B=V*V and J=V*LV, with Hermitian enclosures

\[
 \|B-\widehat B\|\le\epsilon_B,\qquad
 \|J-\widehat J\|\le\epsilon_J.
\]

Use a complete certified tail E_R<=tau I, choose x>tau and c=x-tau. Let r_->0 be a certified lower bound for lambda_min(R). If R^{-1} is evaluated exactly, form

\[
 \widehat{\mathcal K}=\widehat J+c\widehat B
       -\widehat B R^{-1}\widehat B-xcR,\qquad
 \omega=\epsilon_J+c\epsilon_B
       +{2\|\widehat B\|\epsilon_B+\epsilon_B^2\over r_-}.\tag{PK5.5}
\]

Then the exact PK3 pencil obeys

\[
 \mathcal K\preceq\widehat{\mathcal K}+\omega I.\tag{PK5.6}
\]

Proof: expand B=Bhat+Delta. The quadratic error is
Bhat R^{-1}Delta+Delta R^{-1}Bhat+Delta R^{-1}Delta,
whose norm is at most (2||Bhat||epsilon_B+epsilon_B²)/r_-. Add the two linear errors. No commutation is assumed. Thus the positive index of the upper matrix in (PK5.6) bounds the exact positive index. Test zero in every charged sector and at most one in the neutral sector, exactly as PK3.

If a Hermitian Q approximates R^{-1}, certify rho>=||I-RQ||. The identity R^{-1}-Q=R^{-1}(I-RQ) proves

\[
 \|R^{-1}-Q\|\le\rho/r_-.
\]

Use Q in Khat and add ||Bhat||² rho/r_- to omega. A merely small computed residual without validated rounding is not a certificate. Exact rational inversion avoids this extra term; an outward interval inverse is equally legal. A strict positive r_- is supplied by (PK5.2), even when the original T has exact zero eigenvalues.

## 3. Paid neutral Rayleigh bound

For any explicit neutral coefficient vector b, establish

\[
 d_-=b^*\widehat B b-\epsilon_B\|b\|^2>0.
\]

If the numerator below is nonnegative, the actual trial quotient satisfies

\[
 {b^*Jb\over b^*Bb}\ge
 \ell_-:={b^*\widehat Jb-\epsilon_J\|b\|^2
       \over b^*\widehat Bb+\epsilon_B\|b\|^2}.\tag{PK5.7}
\]

Together with ell_->x and the complete upper-pencil inertia test, this proves q_phys<=x/ell_-. All inverse, matrix, scalar, diagonal and integration errors used in these quantities must be outward enclosed. No numerical eigenvalue can be rounded across zero merely to satisfy the count. The exact rational checker in this packet uses signed symmetric elimination with legal 1x1 or 2x2 pivots, which handles an exact zero matrix without pretending it is negative definite.

## 4. What this pays, and what it does not

This completes a deterministic *data interface*: rigorous intervals for the original source Gram, two propagated moment Grams and a complete positive residual moment now feed a full physical inertia certificate. It never divides by B's smallest positive eigenvalue, and it never constructs an indefinite physical remainder from uncertain Gram midpoints. The original continuous integrals, sufficient numerical precision near an inertia boundary, a refinement-uniform actual heat budget, useful source placement and a genuine physical spectral margin remain separate obligations.

## Primary proof read

Trigger: 2026-12-09 01:26:36 UTC. Read Siegfried M. Rump, *Verified bounds for singular values, in particular for the spectral norm of a matrix and its inverse*, BIT51(2011),367–384, author-hosted original manuscript, section2 Lemma2.1 and its complete proof, PDFp.2, together with the preceding Neumann estimate and the following rectangular counterexample. https://www.tuhh.de/ti3/paper/rump/Ru10a.pdf . We use the rigorously bounded residual/inverse mechanism; no unverified floating-point norm is promoted to a bound.

The return is the order-preserving rational upper source Gram, its exact extra ridge price, and the noncommuting upper unwhitened-inertia error ledger for actual Wilson moment data. Generic interval inversion is not claimed as new mathematics.
