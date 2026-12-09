# PK1 — actual thermal native sections give a positive complete residual

**PROVED-DRAFT.** Original finite-volume isotropic SU(2) Wilson transfer, full physical Gauss space, true neutral vacuum and all eight electric-center sectors. This is an exact finite-rank reduction, not a bound on four-dimensional dynamics or on the cost of the continuous integrations. Baseline: ETD36-LER TC1–TC4 and MR1; the empirical covariance residual in TC4 is generally indefinite.

## 1. Actual object and a legal continuous feature

Let A be the original positive physical transfer with its common one-link kinetic scalar removed, as in TC1. Fix an even integer N=2m>0 and set L=A^N. One may instead divide L by any single positive common scalar; every conclusion below scales homogeneously. In particular C=L/Tr L is allowed, but a sector-dependent normalization is not. The true physical ratio is lambda_1(L)/lambda_0(L).

Let X be the compact spatial configuration space with probability product Haar measure. The Gauss projector is already included in A(x,y). Define the actual continuous L² section

\[
h_x=A^m(\cdot,x),\qquad v_x=L(\cdot,x)=L^{1/2}h_x.
\]

Then <h_x,h_y>=L(x,y). These equations use genuine continuous sections; no delta function is treated as an L² vector. The physical transfer is injective on its physical space; the raw gauge-variant kernel is not a physical mode.

Choose arbitrary finite complete spatial configurations x_1,...,x_n. No sample-law assumption is made. Let H=[h_xi], V=[v_xi], T=H*H=[L(x_i,x_j)]. If T is singular, use its exact Moore–Penrose inverse. The native approximation is

\[
 F=VT^\dagger V^*=L^{1/2}\Pi_S L^{1/2},\qquad
 S=\operatorname{span}\{h_{x_i}\},\qquad
 E=L-F=L^{1/2}(I-\Pi_S)L^{1/2}\succeq0. \tag{PK1.1}
\]

Proof: H(T^\dagger)H* is the orthogonal projection onto the finite-dimensional range of H, by singular-value decomposition. Congruence by L^{1/2} proves the formula and both 0<=F<=L. Also

\[
 \|E\|=\|(I-\Pi_S)L(I-\Pi_S)\|.\tag{PK1.2}
\]

This follows from equality of the nonzero spectra of B*B and BB*, with B=(I-Pi_S)L^{1/2}. It is the exact bridge to the parent's thermal empirical discovery estimate; that estimate and the higher residual-moment certificate are separate events owned by the parent.

## 2. All original center sectors

Let U_g, g in Z_2^3, be the true electric center actions; Q_chi=8^{-1}sum_g chi(g)U_g. Include the complete center orbit of every node, equivalently work separately with H_chi=[Q_chi h_xi] and V_chi=[Q_chi v_xi]. Define the three actual endpoint matrices

\[
 G_{r,\chi;ij}=\langle Q_\chi A^{m}(\cdot,x_i),
       L^{r-1} Q_\chi A^{m}(\cdot,x_j)\rangle
  ={1\over8}\sum_g\chi(g)A^{rN}(x_i,gx_j),\quad r=1,2,3.\tag{PK1.3}
\]

Every G_r,chi is positive semidefinite although its entries need not be positive. The sum F=sum_chi V_chi G_1,chi^dagger V_chi* obeys (PK1.1) with S equal to the span of all center-transformed midpoint sections. It commutes with every electric-center action. The factor 1/8 is part of Q_chi, not an independently chosen sector probability. There is no division by the thermal mass of a rare electric sector.

All G_r,chi have the same exact nullspace. Indeed for a coefficient c, c*G_r c=||L^{(r-1)/2}H_chi c||²; injectivity of L makes this vanish exactly when H_chi c=0. Gauge-equivalent nodes, orbit stabilizers and repeated nodes may create such nulls. Remove them exactly, or keep a Moore–Penrose formula that respects their common range. Small positive eigenvalues may not be declared zero without a separate error budget.

## 3. Actual low residual for MR1

On each independent coefficient space put T=G_1, B=G_2, J=G_3. Then V*V=B>0 and W=VB^{-1/2} is an isometry onto Ran F. The actual compressions are

\[
 F_0=B^{1/2}T^{-1}B^{1/2},\qquad
 U=W^*EW=B^{-1/2}JB^{-1/2}-F_0\succeq0.\tag{PK1.4}
\]

The powers N,2N,3N arise from a single original continuous Haar/Gauss composition, not from multiplying unrelated conditional averages. In particular the magnetic factors and their recouplings remain inside each power. This supplies the positive low residual missing from the TC4 empirical route.

A simple complete tail bound, useful when adequate, is

\[
 \tau_1=\operatorname{Tr}E
 =\operatorname{Tr}L-\sum_\chi\operatorname{tr}(T_\chi^{-1}B_\chi),
 \qquad 0\preceq E\preceq\tau_1 I.\tag{PK1.5}
\]

The trace is over the complete original physical space; on raw product Haar space the gauge-variant complement contributes only zeros. An upper enclosure of this nonnegative residual trace is legal. A negative alleged upper enclosure must be rejected. The parent's higher positive residual moments can replace tau_1 if this trace price is too large. No claim that tau_1 has favorable refinement scaling is made here.

## 4. Scope guards and exact acceptance

Given a rigorous scalar tau with 0<=E<=tau I, choose x>tau. Apply the already proved MR1 sharp completion to each block:

\[
 \mathcal M_\chi(x)=F_{0,\chi}
      +xU_\chi((x-\tau)I+U_\chi)^{-1}-xI.
\]

If every nonneutral block has positive index zero, the neutral block has positive index at most one, and an actual neutral Rayleigh trial gives ell>x, then

\[
 q_{\rm phys}(Na)\le x/\ell<1.\tag{PK1.6}
\]

The neutral trial may be V_0 c, with exact quotient ell=(c*J_0 c)/(c*B_0 c). The denominator is a known trial norm, not a rare-sector mass. A verified lower enclosure is used in applications. Vacuum exclusion is provided by the count plus the true Rayleigh lower bound; no sampled vector is declared to be the exact vacuum.

The native kernel F(x,y) need not be pointwise positive. Neither is E(x,y) necessarily nonnegative off its diagonal. Operator positivity (PK1.1) suffices, but pointwise positive-kernel estimates from MR1 cannot be applied without their separate hypotheses. Finite rank of this full physical F is genuine global operator rank, unlike a spatial interface cut with uncompressed infinite bulk.

## Primary proof read and novelty boundary

PK1 trigger precedes all relevant lookup; tool clock 2026-12-09 01:18:45 UTC. SciSpace discovery queried the native projection/continuous Nyström obstruction. The original JMLR paper by Gittens–Mahoney, *Revisiting the Nyström Method for Improved Large-scale Machine Learning*,17(117),2016, section4.1 Lemma1, identifies the square-root projection identity but cites its proof. Therefore the original Gittens preprint was read too: *The Spectral Norm Error of the Naïve Nyström Extension*, arXiv:1110.5305v1,24 October2011, complete proof of Theorem1, printed p.6, equations from CW†C*=A^{1/2}P A^{1/2} through the residual norm identity. URLs:

- https://jmlr.org/papers/volume17/gittens16a/gittens16a.pdf
- https://arxiv.org/pdf/1110.5305v1

The generic finite-matrix projection formula is inherited mathematics. The substantive return is the continuous original-Wilson midpoint realization, exact center completion and common-null handling, three actual powers giving the positive residual low block, and full neutral/electric MR1 admission with no unknown Perron scalar. Source concentration or sampling claims from the papers are not imported.
