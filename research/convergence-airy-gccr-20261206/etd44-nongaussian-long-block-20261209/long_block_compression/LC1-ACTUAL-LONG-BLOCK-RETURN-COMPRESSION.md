# ETD43-LC1 — Actual long blocks from a bounded depth of high-charge returns

Date: 2026-12-09. Baseline: `09b434494a4fb1aa8c26fca410f9e54113dd3ead`, repository `saigyujikingyo-png/yang-mills-math-tools`. Status: **PROVED-DRAFT**. The root agent independently checked the moment order, contour constant, and endpoint error; this is same-team review, not an external audit or Lean verification.

## 1. What this changes, and what it still costs

The actual Wilson kinetic tilt already bounds a high-charge compression of the fully interacting transfer operator. A direct cut in every temporal layer needlessly pays an error proportional to the number of layers. A direct cut of the completed long block avoids that loss but leaves the entire long interacting integral to evaluate. The result below supplies a third option: retain a short space of actual excursions into the discarded charge space, then take powers of its positive compression.

At target error fixed in advance, the required excursion depth is logarithmic in the number of propagation steps. The boundary charge cutoff itself need not tighten with that number. The construction retains the actual magnetic multipliers, complex phases, multiplicity spaces, and all original electric sectors. It needs actual short-block matrix elements through a length proportional to that logarithm. Those integrations, their spatial dimension, Gram conditioning, and the accuracy of the original Perron normalization remain real costs.

If the initial projection cuts only boundary charges, the retained bulk space is still infinite-dimensional. This is then a temporal-memory reduction, not a finite-dimensional algorithm. If the projection cuts every spatial link, the construction is finite-dimensional, with a dimension that is still exponential in spatial volume. No refinement-uniform non-vacuum contraction is proved here.

## 2. Original operator and inherited input

On the unpinned original physical Gauss Hilbert space of a finite spatial lattice, keep the complete isotropic Wilson magnetic multiplier and kinetic convolution. Write

\[
 V=K^{1/2}P_GM,\qquad A=V^*V,\qquad G=VV^*,\qquad
 \lambda=\|G\|=\|A\|>0,\qquad T=G/\lambda.
\]

The common per-edge kinetic scalar is normalized exactly as in ETD36. Static allowed magnetic backgrounds, if present, are held fixed; no comparison of separately normalized partition functions is made. The positive spectra of \(A\) and \(G\) agree. Their polar identification preserves the commuting center sectors. We work with \(G\), where the charge projection is an honest orthogonal projection, and retain the entire physical space, rather than a selected vacuum vector.

ETD36-R1/R2 gives, for any selected set of \(b\) original links,

\[
 \Phi_\beta(n)=\frac{n(n+2)}{4\beta+n+2},\qquad
 V^*2^{\sum_e\Phi_\beta(n_e)}V\preceq2^{3b/2}\lambda I.
 \tag{2.1}
\]

Choose \(0<\delta<1\), let

\[
 u=\frac{3b}{2}+\log_2(1/\delta),\qquad
 P=\mathbf1_{\{\sum_e\Phi_\beta(n_e)\le u\}},\qquad Q=I-P.
 \tag{2.2}
\]

Then the inherited actual tail bound implies

\[
 \|QGQ\|=\|V^*QV\|\le\delta\lambda,
 \qquad 0\preceq QTQ\preceq\delta Q.
 \tag{2.3}
\]

The norm equality follows by comparing \((QV)(QV)^*\) with \((QV)^*(QV)\). It is not a pointwise-kernel-to-form-order inference. ETD37's legal joint partial-charge budgets may replace (2.2) whenever their proved tail implies (2.3). No low-curvature or reflection-positivity assertion from ETD38/39 is needed for this return theorem.

The selected projection commutes with the physical center actions. It need not commute with \(T\). Every unselected bulk label and every retained multiplicity is left intact.

## 3. Abstract theorem, applicable to the actual operator

Let \(0\preceq T\preceq I\) be a bounded operator on a Hilbert space. For orthogonal complementary projections \(P,Q\), put

\[
 A_0=PTP,\qquad B=QTP,\qquad D=QTQ,
 \qquad 0\preceq D\preceq\delta Q,\quad 0<\delta<1.
\]

All the following conclusions hold without finite dimension, an assumed spectral gap, a known Perron vector, or an absence-of-breakdown condition.

For an integer \(m\ge1\), define

\[
 \mathcal K_m=\overline{\operatorname{span}}
 \{\operatorname{ran}(D^jB):0\le j<m\},\qquad
 R_m=\operatorname{proj}_{\mathcal K_m},\qquad
 \Pi_m=P+R_m.
\]

Let \(S_m=\Pi_mT\Pi_m\), acting on \(\Pi_m\mathcal H\), and extend it by zero on the orthogonal complement when comparing operators on \(\mathcal H\). Thus \(S_m\) is a positive contraction. Define the actual approximate long block

\[
 L_{N,m}=PS_m^NP,\qquad N\ge1.
\]

**Theorem LC1.** For every \(N\ge1\),

\[
 \boxed{\displaystyle
 \|T^N-L_{N,m}\|\le
 \sqrt\delta+\delta+
 \frac{8N^2\delta^{2m+1}}{1-\delta}.}
 \tag{3.1}
\]

The more precise middle term satisfies

\[
 \boxed{\displaystyle
 \|PT^NP-PS_m^NP\|\le
 \frac{8\|B\|^2N^2\delta^{2m}}{1-\delta}.}
 \tag{3.2}
\]

Moreover,

\[
 PT^kP=PS_m^kP\qquad(0\le k\le2m+1).
 \tag{3.3}
\]

In particular the middle error is exactly zero when \(N\le2m+1\); the right side of (3.2) is only a convenient all-time bound.

### Proof: moment matching with all phases retained

First, \(T^2\preceq T\) implies

\[
 BB^*+D^2=QT^2Q\preceq D,
 \qquad \|B\|^2\le\delta.
 \tag{3.4}
\]

Put \(D_m=R_mDR_m\), acting on \(\mathcal K_m\). Its norm is at most \(\delta\). By the definition of the subspace,

\[
 D_m^jB=D^jB\quad(0\le j\le m-1),\qquad
 D_m^mB=R_mD^mB.
\]

For even exponents through \(2m-2\), split a moment into two equal powers. For odd exponents through \(2m-1\), split it into two equal powers with one middle \(D\). Every outer vector lies in \(\mathcal K_m\), so insertion of \(R_m\) does not change the inner product. Consequently

\[
 B^*D^kB=B^*D_m^kB\quad(0\le k\le2m-1).
 \tag{3.5}
\]

Alternatively, induction gives the exact identity of closed subspaces

\[
 \Pi_m\mathcal H=
 \overline{\operatorname{span}}\{T^jP\mathcal H:0\le j\le m\}.
 \tag{3.6}
\]

Indeed the first application of \(T\) adds \(B\mathcal H\); the next application adds \(DB\mathcal H\), modulo already retained low and high vectors; continuing gives the claim. In particular \(S_m^jP=T^jP\) for \(j\le m\). Splitting an even moment into equal powers and an odd moment into equal powers with one middle \(T\) proves (3.3). This proof includes linearly dependent Krylov blocks and exact breakdown automatically.

### Proof: a complex resolvent estimate and the complete power

For \(|z|=R>1\), the two high-block Schur functions are

\[
 F(z)=A_0+B^*(z-D)^{-1}B,\qquad
 F_m(z)=A_0+B^*(z-D_m)^{-1}B.
\]

The Neumann series are norm-convergent. Using (3.5), their first \(2m\) coefficients agree; every remaining difference has norm at most \(2\|B\|^2\delta^k\). Thus

\[
 \|F(z)-F_m(z)\|\le
 \frac{2\|B\|^2}{R-\delta}
 \left(\frac{\delta}{R}\right)^{2m}.
 \tag{3.7}
\]

The exact Schur formulas give

\[
 P(z-T)^{-1}P=(z-F(z))^{-1},\qquad
 P(z-S_m)^{-1}P=(z-F_m(z))^{-1}.
\]

Both compressed resolvents have norm at most \((R-1)^{-1}\), since they are compressions of resolvents of positive contractions. The resolvent identity therefore gives

\[
 \left\|P(z-T)^{-1}P-P(z-S_m)^{-1}P\right\|
 \le\frac{2\|B\|^2\delta^{2m}}
 {R^{2m}(R-1)^2(R-\delta)}.
 \tag{3.8}
\]

Multiplication by \(z^N\) and integration over the circle extracts the \(N\)-th power. The resulting bound is

\[
 \|PT^NP-PS_m^NP\|
 \le\frac{2\|B\|^2R^{N+1-2m}\delta^{2m}}
 {(R-1)^2(R-\delta)}.
 \tag{3.9}
\]

Choose \(R=1+N^{-1}\). The inequalities \(R^{N+1}\le4\), \(R^{-2m}\le1\), and \(R-\delta\ge1-\delta\) prove (3.2), and (3.4) yields its simplified form in (3.1).

This argument does not extend real positive resolvent order to matrix powers. In general one must not assert the Loewner inequality \(PS_m^NP\preceq PT^NP\) merely because a real Stieltjes resolvent has a Gauss lower bound. Here the error is bounded in operator norm on a complex contour.

### Proof: the endpoint error

The scalar spectral inequality \(0\preceq T^N\preceq T\) gives \(QT^NQ\preceq\delta Q\). Positivity of the block matrix of \(T^N\), with \(\|PT^NP\|\le1\), gives \(\|QT^NP\|\le\sqrt\delta\). Equivalently this follows by a positive-block factorization. The off-diagonal self-adjoint block matrix has norm exactly \(\|QT^NP\|\), not twice that norm. Hence

\[
 \|T^N-PT^NP\|\le\sqrt\delta+\delta.
 \tag{3.10}
\]

Adding (3.2) proves (3.1). No vacuum overlap, fidelity, or sector purity was introduced. ∎

## 4. Explicit budget at fixed physical time

For any \(0<\epsilon<1\), one valid choice is

\[
 \delta=\epsilon^2/16,
\]

\[
 m\ge\max\left\{1,
 \left\lceil
 \frac{2\log N+\log\!\left(16\delta/[\epsilon(1-\delta)]\right)}
 {2\log(1/\delta)}
 \right\rceil\right\}.
 \tag{4.1}
\]

The endpoint error is at most \(5\epsilon/16<\epsilon/2\); the middle error is at most \(\epsilon/2\). Thus (3.1) is at most \(\epsilon\). Fixed \(\epsilon\) requires only \(m=O(\log N)\), while the actual joint charge budget (2.2) has no \(N\)-dependent term. On a stipulated path \(Na\to t>0\), the required moment length is \(O(\log(1/a))\). It is \(O(\beta)\) only when the separately stipulated logarithmic bare-coupling path is used.

This result concerns approximation of the complete normalized physical-time operator. It does not give a strict upper bound below one on its non-vacuum norm. The theorem also applies to gapless controls satisfying its high-block hypothesis; the still-needed non-Abelian dynamical input cannot be inferred from (3.1).

## 5. What exact data determine the compression

The subspace (3.6) and the compressed operator can be reconstructed from short **actual interacting** moments. Suppose first that \(P\) has finite rank, and define

\[
 W=(P,TP,\ldots,T^mP),\qquad
 H=W^*W,\qquad C=W^*TW.
\]

As block matrices over \(P\mathcal H\),

\[
 H_{ij}=PT^{i+j}P,\qquad C_{ij}=PT^{i+j+1}P,
 \qquad 0\le i,j\le m.
 \tag{5.1}
\]

Thus the longest required actual moment is \(PT^{2m+1}P\). Remove exact null directions of \(H\), let \(H^{\dagger1/2}\) be the inverse square root on its support, and set

\[
 U=WH^{\dagger1/2},\qquad
 \widehat S=H^{\dagger1/2}CH^{\dagger1/2}.
\]

Then \(U\) is an isometry from \(\operatorname{supp}H\) onto \(\Pi_m\mathcal H\), and \(\widehat S=U^*TU\). If \(E_0\) embeds the zeroth block, the exact long endpoint block is

\[
 PS_m^NP=E_0^*H^{1/2}\widehat S^NH^{1/2}E_0.
 \tag{5.2}
\]

One may construct the same span using \((P,GP,\ldots,G^mP)\). The resulting generalized Gram pencil uses only \(PG^rP\), \(r\le2m+1\); all scalar powers of \(\lambda\) cancel from the exact change of coordinates. This does not supply the unknown value of \(\lambda\), and numerical certification must still pay its original relative accuracy when reporting \(G^N/\lambda^N\). Normalizing an independently approximated one-step matrix without an error budget is not justified.

For \(d=\operatorname{rank}P<\infty\),

\[
 \dim\Pi_m\mathcal H\le(m+1)d.
\]

The number of blocks has grown logarithmically with time, but \(d\) can be enormous. The moment matrices are neither independent one-link integrals nor products of separate block vacua: each \(PG^rP\) contains all of the original interleaved magnetic multipliers and Gauss structure for \(r\) steps. Any approximate integration must pay its error after Gram conditioning, exact-null-space handling, and long powering. Formula (5.2) is an exact realization, not a numerical stability theorem.

If \(P\) only restricts a spatial boundary, the blocks in (5.1) are still operators on the unrestricted bulk space. The finite-rank bound and the finite-matrix inverse in (5.2) must not be asserted in that case. The closed-span theorem (3.1) remains valid as stated.

### 5.1 An explicit price for approximate moment integration

After removing **known exact** null directions, suppose the true Gram matrix has \(H\succeq\sigma I>0\). Let integrated approximations \(\widehat H,\widehat C\) satisfy a verified positive-pencil condition \(0\preceq\widehat C\preceq\widehat H\), and define

\[
 D_H=H^{-1/2}\widehat H H^{-1/2},\qquad
 \|D_H-I\|\le\kappa<1,\qquad
 \|H^{-1/2}(\widehat C-C)H^{-1/2}\|\le e_C.
\]

In true whitened coordinates the approximate compression is unitarily equivalent to

\[
 \widetilde S=D_H^{-1/2}(\widehat S_{\rm exact}+E_C)D_H^{-1/2},
 \qquad\|E_C\|\le e_C,
\]

where \(\widehat S_{\rm exact}=H^{-1/2}CH^{-1/2}\). Both compressed operators are positive contractions. Functional calculus for the positive matrix \(D_H\), followed by two sandwich differences, gives

\[
 \|\widetilde S-\widehat S_{\rm exact}\|
 \le\frac{\kappa+e_C}{1-\kappa}.
\]

Let \(a_\kappa=1-\sqrt{1-\kappa}\). Since the exact zeroth-block embedding \(g=H^{1/2}E_0\) is an isometry, the corresponding approximate endpoint block, formed by the hatted version of (5.2), differs from the exact block by at most

\[
 \boxed{\displaystyle
 (1+\kappa)N\frac{\kappa+e_C}{1-\kappa}
       +2a_\kappa+a_\kappa^2.}
 \tag{5.3}
\]

Indeed the approximate embedding in the true whitened coordinates is \(D_H^{1/2}g\). Use the contraction telescoping estimate for the \(N\)-th powers, then pay the two embedding differences. Absolute matrix integration errors \(\eta_H,\eta_C\) give \(\kappa\le\eta_H/\sigma\), \(e_C\le\eta_C/\sigma\). Thus, at fixed additional tolerance, a sufficient precision is of order \(\sigma/N\), not a time-independent absolute accuracy.

This elementary stability bound is part of LC1, with no separate event credit. It specifies a remaining cost: the actual continuous magnetic integrals must be certified at the required precision, an adequate lower bound on the retained Gram eigenvalue must be obtained, and every discarded approximate-null direction requires its own justified error. A floating singular-value threshold or a positivity correction is not that certificate. The exact logarithmic moment-length reduction does not bound \(\sigma^{-1}\).

## 6. Normalized spectrum and complete source coverage

On a finite lattice the actual transfer is compact. Write the decreasing eigenvalues of \(T^N\) as \(t_j\), with \(t_0=1\), and of \(L_{N,m}\) as \(\ell_j\), adding zeros when necessary. If the right side of (3.1) is at most \(\epsilon<1\), Weyl/min–max and the two orthogonal compressions imply

\[
 |t_j-\ell_j|\le\epsilon,\qquad
 0\le\ell_j\le t_j,\qquad \ell_0\ge1-\epsilon.
\]

Here \(\ell_j\le t_j\) is an ordered-eigenvalue statement: first compare \(S_m\) with \(T\), take their scalar eigenvalue powers, and then compress \(S_m^N\) to \(P\). It is not an operator-order statement about powers. Consequently

\[
 \left|\frac{\ell_j}{\ell_0}-t_j\right|\le\epsilon.
 \tag{6.1}
\]

For the upper difference use \(\ell_j\le\min(t_j,\ell_0)\); for the lower difference use \(\ell_j/\ell_0\ge\ell_j\ge t_j-\epsilon\). This normalization lemma is inherited from prior positive-compression comparisons and receives no additional event credit.

If \(T\) and \(P\) commute with each original electric center action, so do \(Q,D,\Pi_m,S_m,L_{N,m}\). All sectors remain represented. The operator norm estimate tests every source in the complete physical Hilbert space; it is not a selected-observable statement. To convert (6.1) into the target physical mass estimate, one must still compute or bound the actual second and all requisite sector eigenvalues below a common \(q<1\) at fixed physical time, uniformly in refinement and then in space. That is **OPEN**.

## 7. Sources, difference from prior cards, and event accounting

The inherited ingredients are ETD36-R1/R2/R3 (actual kinetic tail and joint charge budget), ETD37 (full boundary-charge blocks and positive normalized-spectrum comparison), PT4 (actual magnetic Schur operator), and MR1 (a different positive relative Schur majorant). Those cards do not remove the need to retain actual high-charge return memory when powering. Their identities, cutoffs, and normalization lemmas receive zero new credit here.

The source-triggered ingredient is block Krylov moment matching. Golub and Meurant, *Matrices, moments and quadrature* (1994), §§3.3 and 4.3, provide the block construction and its matrix-polynomial proof. Zimmerling, Druskin and Simoncini, arXiv:2407.21505v3, §§2 and 5.1, supply the block-resolvent and continued-fraction viewpoint. Their real-positive Stieltjes ordering is not used as an unproved power inequality. We instead proved (3.5) without an absence-of-breakdown assumption and paid the complete complex-contour error (3.7)–(3.9).

- Original proof: <https://web.stanford.edu/class/cme335/sccm93-07.pdf>
- Original proof: <https://arxiv.org/abs/2407.21505v3>
- ETD36: <https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/09b434494a4fb1aa8c26fca410f9e54113dd3ead/research/convergence-airy-gccr-20261206/ETD36-KINETIC-TILT-SPATIAL-CUT.md>
- The exact inherited PT4/MR1/BW2 filenames and source-reading scope are recorded in `SOURCES.md`.

Proposed conservative count: this linked high-return construction, its moment realization, budget, normalized-eigenvalue consequence, and controls constitute **one** new source-to-return event, subject to root deduplication. The all-time Jackson corollary in `LC0-TIME-UNIFORM-JACKSON.md` counts zero. Checks, same-team review, replay, and this documentation do not add events.
