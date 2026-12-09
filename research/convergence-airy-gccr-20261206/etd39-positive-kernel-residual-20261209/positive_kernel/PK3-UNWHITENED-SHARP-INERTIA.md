# PK3 — sharp complete physical inertia without an inverse range Gram

**PROVED-DRAFT.** This removes a second conditioning obstruction after PK2. It is an exact finite-matrix certificate for the original positive residual; its continuous integrals and the complete residual norm remain inputs.

## 1. Contract

Work in one true center sector. Let L be the original physical positive transfer power, V a finite list of its actual native columns, and T their midpoint/source Gram. Choose any positive definite coefficient matrix R such that

\[
 F=VR^{-1}V^*\preceq L,\qquad E=L-F,\qquad0\preceq E\preceq\tau I.
\]

For example R=T on an independent coefficient range gives PK1, or R=T+delta I gives PK2. A certified upper matrix R>=T is also legal. Define the original moment matrices

\[
 B=V^*V,\qquad J=V^*LV.\tag{PK3.1}
\]

B may be singular, and R need not commute with its nullspace. Define, for x>tau, c=x-tau,

\[
 \boxed{\ \mathcal K(x)=J+cB-BR^{-1}B-xcR.\ }\tag{PK3.2}
\]

This is Hermitian. It uses no B^{-1}, no B^{-1/2}, and no numerical rank threshold for B.

## 2. Exact sharp-majorant inertia identity

Let P project onto Ran V=Ran F. In orthonormal coordinates on this actual range, let F_0=PFP and U=PEP as in MR1. Then

\[
 \boxed{\operatorname{ind}_+\mathcal K(x)
 =\operatorname{ind}_+\left[F_0+xU(cI+U)^{-1}-xI\right].}\tag{PK3.3}
\]

First suppose B>0. With W=VB^{-1/2},

\[
 F_0=B^{1/2}R^{-1}B^{1/2},\quad
 \bar U=J-BR^{-1}B\succeq0,\quad
 U=B^{-1/2}\bar U B^{-1/2}.
\]

Let D=cB+bar U>0. Since xU(cI+U)^{-1}-xI=-xc(cI+U)^{-1}, the sharp majorant minus xI equals

\[
 B^{1/2}(R^{-1}-xcD^{-1})B^{1/2}.
\]

For positive definite R,D and alpha>0, the Hermitian matrices R^{-1}-alpha D^{-1} and D-alpha R have the same inertia. Indeed congruence reduces the first to I-alpha R^{1/2}D^{-1}R^{1/2}; its positive, negative and zero counts equal those of R^{-1/2}DR^{-1/2}-alpha I because the positive eigenvalues are reciprocal. A final congruence gives D-alpha R. Taking alpha=xc yields (PK3.3).

Now allow B to be singular. Let K=Ran B and N=Ker B. Since B=V*V, V vanishes on N; J also vanishes there. Split R into K,N blocks. Its Schur complement

\[
 R_{\rm eff}=R_{KK}-R_{KN}R_{NN}^{-1}R_{NK}>0
\]

satisfies (R^{-1})_KK=R_eff^{-1}. The physical operator F is therefore V_K R_eff^{-1}V_K*. The matrix K(x) has a negative definite N,N block -xc R_NN. Completing its square, or taking that exact Schur complement, leaves

\[
 J_K+cB_K-B_KR_{\rm eff}^{-1}B_K-xcR_{\rm eff}.
\]

The eliminated block contributes no positive eigenvalues. Applying the previous argument on K proves (PK3.3). This explicitly handles gauge/orbit redundant columns and even an upper Gram R whose interval repair mixes null and nonnull coefficient directions. No unproved replacement of a small eigenvalue by an exact null is made.

## 3. Complete physical spectral acceptance

Compute (PK3.2) for all eight electric-center characters with the *same* L, x and tau. If

\[
 \operatorname{ind}_+\mathcal K_0(x)\le1,\qquad
 \operatorname{ind}_+\mathcal K_\chi(x)=0\quad(\chi\ne0),\tag{PK3.4}
\]

and a neutral coefficient vector b satisfies b*B_0b>0 and

\[
 \ell\le{b^*J_0 b\over b^*B_0 b},\qquad \ell>x,\tag{PK3.5}
\]

then the original complete physical ratio is at most x/ell. The actual eigenvalue count follows from MR1's infinite-high-space Schur completion. B and J are respectively the original powers 2N and 3N evaluated at the native nodes, including all magnetic interactions, continuous Gauss integrations, center factors and any common endpoint congruences. No neutral excitation is omitted. The trial quotient is an actual L Rayleigh quotient, not the leading eigenvalue of an auxiliary empirical transfer.

If a sector has no columns at all, its retained matrix is empty; the complete scalar bound E<=tau I still forces its entire spectrum below x. Without that complete bound, an empty empirical block supplies no information about the physical charged sector.

## 4. Numerical interpretation

The spectrum of K(x) is not the physical spectrum and its eigenvalue magnitudes are not physical gaps. Only its inertia is used. The pencil contains cancellation among exact kernel moments, so certified absolute matrix errors must still be paid. Removing B whitening avoids a large *unnecessary* inverse condition number; it does not guarantee that a true inertia boundary is far from zero. PK5 records a rigorous arithmetic contract. Exact zero eigenvalues require a nonstrict positive-index certificate, not floating-point sign guesses.

## Primary proof read and provenance

Trigger: 2026-12-09 01:22:53 UTC. The requested original Haynsworth1968 PDF at the publisher could not be retrieved; it is not counted as read. Read the original research paper G. Berkolaiko, Y. Canzani, G. Cox, J.L. Marzuola, *A local test for global extrema in the dispersion relation of a periodic graph*, arXiv:2004.12931v3,5 January2022, AppendixA TheoremA.1 and its entire proof, with the complete LemmaA.5 spectral-flow proof, printed pp.26–28. https://arxiv.org/pdf/2004.12931v3 . This supplies the singular-block inertia mechanism; the graph theorem is not transplanted.

The actual specialized identity (PK3.3), its arbitrary-R null treatment, the original three-time matrix data and all-sector spectral acceptance are derived above. Generic block inertia and MR1 themselves are inherited; neither is separately recounted.
