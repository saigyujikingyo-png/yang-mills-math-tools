# BA3 — actual crossing plaquettes pay adjacent-charge coherence

**Status:** PROVED-DRAFT. The orbit block theorem and quadratic identities are unconditional original-Haar statements. Their complete physical-window bounds use ETD39-R1 with its inherited draft hypotheses. One genuine obstacle/primary-retrieval/return event; the anti-concentration, entropy, Rayleigh and phase-stability consequences below count zero separately.

## 1. The sharp orbit multiplication block

At one mixed vertex `x`, let `Q_n` be the partial-left gauge isotypic projection with doubled spin `n`. Let `W=half trace(U_p)` be an original crossing plaquette switching sides at `x`. Then on the full original Haar Hilbert space, and hence after restriction to the complete physical Gauss space,

\[
\boxed{Q_m W Q_n=0\quad(m\ne n\pm1),\qquad
\|Q_{n+1}WQ_n\|\le\frac12.}
\tag{BA3.1}
\]

The constant is sharp already on one unconstrained SU(2) orbit. It does not delete any original Wilson interaction or assume anything about a frozen field's probability.

### 1.1 Derivation of the normalized S^3 coefficient

Identify SU(2) with the unit three-sphere. The degree-`n` Peter–Weyl space is its spherical-harmonic eigenspace with eigenvalue `n(n+2)` and dimension `(n+1)^2`. In polar coordinates `g=(cos chi, sin chi omega)`, a complete basis of this eigenspace has the form

\[
Y_{n\ell a}(g)=N_{n\ell}(\sin\chi)^\ell
C_{n-\ell}^{\ell+1}(\cos\chi)Y_{\ell a}(\omega),
\quad0\le\ell\le n,\quad-\ell\le a\le\ell.
\]

Substituting the Gegenbauer differential equation into the separated S^3 Laplacian verifies the eigenvalue. The sum of the S^2 dimensions is `(n+1)^2`, so no angular channels are omitted.

For completeness, the normalization needed here can be derived without borrowing an unnormalized recurrence. Put `k=n-ell`, `lambda=ell+1`, and let `h_k` be the squared Gegenbauer norm in weight `(1-t^2)^(lambda-1/2)`. Differentiating its generating function gives

\[
t C_k^\lambda(t)=
\frac{k+1}{2(k+\lambda)}C_{k+1}^\lambda(t)
+\frac{k+2\lambda-1}{2(k+\lambda)}C_{k-1}^\lambda(t).
\]

The Sturm–Liouville equation gives orthogonality by integration by parts; boundary terms vanish since `lambda>=1`. Selfadjointness of multiplication by `t` in this weight then gives

\[
\frac{h_{k+1}}{h_k}
=\frac{(k+2\lambda)(k+\lambda)}{(k+1)(k+\lambda+1)}.
\]

After normalization, multiplication by `cos chi` connects only `n` and `n+-1`, at fixed `ell,a`, with raising coefficient

\[
\boxed{a_{n\ell}
=\frac12\sqrt{\frac{(n-\ell+1)(n+\ell+2)}{(n+1)(n+2)}}
=\frac12\sqrt{1-\frac{\ell(\ell+1)}{(n+1)(n+2)}}
\le\frac12.}
\tag{BA3.2}
\]

The `ell=0` channel attains equality. This proves the coordinate multiplier block norm on the entire Peter–Weyl space, not just the character subspace.

### 1.2 Transfer through the actual partial gauge orbit

Define the Haar isometry

\[
(\mathcal T f)(U,g)=f(R_{L,x}(g)U),
\quad\mathcal T:L^2(dU)\longrightarrow L^2(dU\,dg).
\]

Haar invariance gives `||Tf||=||f||`, even if the group action has a stabilizer. The exact central-isotypic convolution gives `T Q_n=(I tensor P_n)T`, where `P_n` projects the `g` coordinate onto its full degree-`n` Peter–Weyl space. At a switch,

`W(R_(L,x)(g)U)=Re(g H_U)` or `Re(g^(-1) H_U)`

for a fixed `H_U in SU(2)` at each `U`. Translation/inversion is unitary and preserves these harmonic degrees. Consequently (BA3.2) applies uniformly for every `U`; Fubini and the isometry prove (BA3.1). No outside-dependent group frame is selected as a replacement probability law.

## 2. A positive actual amplitude and alignment decomposition

For any unit physical vector `psi`, put

\[
\psi_n=Q_n\psi,\quad u_n=\|\psi_n\|,\quad
B_n=2Q_{n+1}WQ_n,\quad\|B_n\|\le1.
\]

Let `d(psi)=<psi,(1-W)psi>`. The exact selection rule and the absolutely convergent bound `sum u_n u_(n+1)<=1` give

\[
\boxed{d(\psi)=
\frac12\left[u_0^2+\sum_{n\ge0}(u_{n+1}-u_n)^2\right]
+\sum_{n\ge0}\left[u_nu_{n+1}
-\operatorname{Re}\langle\psi_{n+1},B_n\psi_n\rangle\right].}
\tag{BA3.3}
\]

Every summand in the second term is nonnegative. This pays two different costs in the **actual original plaquette**: variation of the charge-amplitude profile, and failure of neighboring full sector vectors to align under the true magnetic block `B_n`. The latter is never replaced by a scalar identity.

If `hat psi_n=psi_n/u_n` when `u_n>0`, the alignment term equals

\[
\frac12\sum_nu_nu_{n+1}
\left[\|\widehat\psi_{n+1}-B_n\widehat\psi_n\|^2
+1-\|B_n\widehat\psi_n\|^2\right].
\tag{BA3.4}
\]

Terms with zero weight are omitted. Thus all internal multiplicities, complex relative phases and the norm loss of the magnetic block remain explicit.

For every unit `psi in F_theta`, ETD39-R1 now yields actual uniform estimates

\[
u_0^2+\sum_n(u_{n+1}-u_n)^2\le\frac{2C_*}{\theta\beta},
\tag{BA3.5}
\]

\[
\boxed{\sum_n u_nu_{n+1}
\|\widehat\psi_{n+1}-B_n\widehat\psi_n\|^2
\le\frac{2C_*}{\theta\beta}.}
\tag{BA3.6}
\]

This is a concrete local coherence constraint on the actual complete low-energy window, stronger than admission of labels in a thermal range. It is not a gap of the scalar charge chain and is not a global phase-alignment theorem.

## 3. Uniform charge anti-concentration

Extend `u_n` by zero to all negative integers. Since its squared norm is one,

\[
\sum_{n\in\mathbb Z}(u_{n+1}-u_n)^2
=u_0^2+\sum_{n\ge0}(u_{n+1}-u_n)^2\le2d(\psi).
\]

For any integer `j`, telescoping from both ends and Cauchy–Schwarz give

\[
\begin{aligned}
u_j^2
&\le\frac12\sum_{n\in\mathbb Z}
|u_{n+1}-u_n|(u_{n+1}+u_n)\\
&\le\frac12\|\Delta u\|_2\|u(\cdot+1)+u\|_2
\le\|\Delta u\|_2\le\sqrt{2d(\psi)}.
\end{aligned}
\]

Therefore, for every doubled spin `m`, with no restriction on its size,

\[
\boxed{\|Q_mF_\theta\|^2
\le\min\{1,\sqrt{2C_*/(\theta\beta)}\}.}
\tag{BA3.7}
\]

For ANY finite set `S` of `s` labels, including widely separated labels,

\[
\boxed{\|Q_SF_\theta\|^2
\le\min\{1,s\sqrt{2C_*/(\theta\beta)}\}.}
\tag{BA3.8}
\]

Thus retaining a fixed overlap requires a number of distinct charges of order at least `sqrt(beta)` at every switch. A single precisely chosen thermal-scale charge does not suffice. In particular the actual charge distribution has Shannon entropy

\[
H(m_x)\ge\max\left\{0,\frac12\log\frac{\theta\beta}{2C_*}\right\}.
\tag{BA3.9}
\]

No additive lower bound on the JOINT charge Shannon entropy over vertices follows from these marginals; strongly correlated labels remain allowed.

A spectral-window split followed by optimization also yields, uniformly over the location of the `s` selected labels,

\[
\boxed{\frac{\|Q_SGQ_S\|}{\lambda_0(G)}
\le\min\left\{1,3\left(\frac{C_*s^2}{2\beta}\right)^{1/3}\right\}.}
\tag{BA3.10}
\]

This is a new sparse-charge Rayleigh obstruction; the special low-charge bound BA1 can be stronger for sets close to zero. Equation (BA3.10) uses full windows at varying theta, not just the vacuum estimate.

## 4. A phase-gradient stability estimate for constructive/hostile dressings

The exact unnormalized vector factorization behind (BA3.3) is

\[
\begin{aligned}
d(\psi)=\frac12\|\psi_0\|^2
+\frac12\sum_n\bigl[
\|\psi_{n+1}-B_n\psi_n\|^2
+\|(I-B_n^*B_n)^{1/2}\psi_n\|^2\bigr].
\end{aligned}
\tag{BA3.11}
\]

For a charge-diagonal phase `U_phi=sum_n exp(i phi_n)Q_n`, let

\[
\gamma=\sup_n|e^{i\phi_{n+1}}-e^{i\phi_n}|.
\]

The boundary and contraction-loss terms of (BA3.11) are unchanged. Apply the triangle inequality in the direct sum of its quadratic factors to the remaining edge terms, using `sum ||B_n psi_n||^2<=1`. This proves

\[
\boxed{\sqrt{d(U_\phi\psi)}
\le\sqrt{d(\psi)}+\gamma/\sqrt2.}
\tag{BA3.12}
\]

Every crossing face at this same switch has its own actual block `B_n` with the same bound, so the estimate holds for every such face. Faces invariant under the partial gauge group commute with `U_phi` and are unchanged. This estimate is shared with the root's distinct phase-reconstruction attack; its use there is not another event in this folder.

## 5. Primary proof retrieval and limits

The BA3 trigger preceded retrieval. Read Milovanovic–Marinkovic, *Extremal Problems for Coefficients of Algebraic Polynomials*, Facta Univ. Ser. Math. Inform. 5 (1990), 25–36, §2 equation (2.13) and §3's derivation of the normalized Gegenbauer recurrence from its norm, printed pp.30–31:

https://www.gradimirmilovanovic.prof/pdfs/F5-04.pdf

Cross-checked DLMF Tables 18.3.1 and 18.9.1, which are reference formulas rather than an independent proof:

https://dlmf.nist.gov/18.3

https://dlmf.nist.gov/18.9

Read Lindblom–Taylor–Zhang, arXiv:1709.08020v1, §2 equations (1)–(9), for the S^3 separation and normalization convention. That paper explicitly says it does not present proofs of the summarized harmonic identities; it is not recorded as a proof audit. The normalization and block inequality actually needed here are derived in §1 above.

https://arxiv.org/pdf/1709.08020

The attempted original Szego scan was inaccessible through the retriever and is not credited as read. No source theorem about Wilson dynamics is imported.

U(1) Fourier multiplication by cosine also has neighboring-label coefficients 1/2 (on integer labels), so analogous amplitude/phase constraints hold there. The estimate identifies an actual coherence input that a candidate SU(2) gluing must respect, but it alone cannot distinguish a massless Maxwell infrared limit. Root's equal-marginal phase counterexamples and the fixed-physical-time nonvacuum target remain indispensable. The four-dimensional physical mass gap is **OPEN**.

## 6. Late scope/deduplication check

Read the existing `two-plaquette-spectrum-20261206/BASIS-AND-NUMERICS.md` §§2–3 and ETD37-R6 after the first return was written. Their complete radial Gegenbauer basis, finite-graph magnetic integration and fundamental charge selection are inherited and receive no new event credit here. The substantive new claim is the uniform original partial-gauge orbit transfer on an arbitrary interacting spatial lattice, followed by the actual complete-window vector coherence/atom bounds. The original-Wilson small-curvature input is still credited to ETD39, not BA3.
