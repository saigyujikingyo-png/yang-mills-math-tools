# GS1 — A growing polynomial source locks before its degree reaches beta

Status: **PROVED-DRAFT**. Actual eleven-face continuous Wilson conditional,
not an assertion about its typical exterior probability or physical low energy.
This is distinct from ETD34 JR4's fixed-beta, L-to-infinity diagonal source.

## Statement

Use probability Haar on S3 and the coherent actual conditional

\[
 dp_\beta(u,v)=Z_\beta^{-1}
 e^{\beta[u\cdot v+5u_0+5v_0]}du\,dv.
\]

For integer L>=1 take the bidegree-L polynomial amplitude
\(F_L=(u_1v_1)^L\), and normalize its *actual* squared tilt.
Let \(p^-_{\beta,L}=p_\beta^{F_L}(u_1v_1<0)\).
For every joint limit L->infinity, beta->infinity, L/beta->0,

\[
 \frac1L\log p^-_{\beta,L}\longrightarrow-2\log(7/5),
 \qquad
 q(p_\beta^{F_L})\ge1-2p^-_{\beta,L}\longrightarrow1.       \tag{1}
\]

If additionally L^2/beta->0, the normalized sharper form is

\[
 \frac{p^-_{\beta,L}}{1-p^-_{\beta,L}}
 =(5/7)^{2L+1/2}\bigl[1+O(L^{-1})+O(L^2/\beta)\bigr].     \tag{2}
\]

Thus L of order log beta, or any unbounded slower sequence satisfying
the stated scale condition, already defeats a degree-independent reserve.
No beta-dependent coefficient is needed for this particular construction.

## Complete Haar asymptotics

Set \(u=(\sqrt{1-|x|^2/\beta},x/\sqrt\beta)\) and similarly v
on the two north hemispheres. Their Haar densities are exact constants
times \(\beta^{-3/2}(1-|x|^2/\beta)^{-1/2}\).
At u=v=e0 the action equals11. The exact identity

\[
11-[u\cdot v+5u_0+5v_0]
=3|u-e_0|^2+3|v-e_0|^2-(u-e_0)\cdot(v-e_0)
\ge\tfrac52(|u-e_0|^2+|v-e_0|^2)                         \tag{3}
\]

pays all remote regions, including the omitted hemispheres.
With x=sqrt(L) xi and y=sqrt(L) eta the exponent divided by L,
after removal of the common source constant, converges locally to

\[
 \Phi(\xi,\eta)=2\log|\xi_1\eta_1|
 -3(|\xi|^2+|\eta|^2)+\xi\cdot\eta.                     \tag{4}
\]

The finite-beta action remainder on every bounded xi,eta set is
O(L/beta) in (4). It is O(L^2/beta) in the unscaled exponent.
The Haar amplitude tends to one there. Bound (3) gives an integrable
large-radius exponential envelope after the polynomial powers are
included. Regions near xi1 eta1=0 are negligible by the displayed
logarithms. The south-hemisphere contribution is exponentially small
in beta even after division by the north-saddle normalization:
\(L\log(\beta/L)=o(\beta)\) when L/beta->0.
These observations give the Laplace upper/lower bounds uniformly in
the joint limit; no Gaussian replacement of the finite-beta law is made.

On the positive sign quadrants the two maxima have
\(\xi_1=\eta_1=\pm\sqrt{2/5}\), all other coordinates zero.
Their value is \(2\log(2/5)-2\). On the negative quadrants the
two maxima have \(\xi_1=-\eta_1=\pm\sqrt{2/7}\), with value
\(2\log(2/7)-2\). The maxima are strict and nondegenerate.
Their difference proves the logarithmic statement (1).

For (2), the selected two-coordinate negative Hessian determinants
are120 and168. The other four coordinates have the same determinant
35^2 in both cases. The multiplicities are both two, so the determinant
ratio contributes sqrt(120/168)=sqrt(5/7). Uniform Taylor remainder
and the remote bound (3) give the two errors in (2).
The symmetry (u1,v1)->(-u1,-v1) makes both sign tests mean zero and
variance one. Their correlation is exactly1-2p^-; this is already a
lower bound on maximal correlation, without a claim that signs are
optimal singular vectors.

## Actual source budgets

The same saddle localization, including the integrable inverse-square
insertions for L>=1, yields

\[
 \frac{E_{p_\beta}(|\nabla_u F_L|^2+|\nabla_v F_L|^2)}
 {\beta E_{p_\beta}|F_L|^2}
 =L^2 E_{p_\beta^{F_L}}\left[
 \frac1{\beta u_1^2}+\frac1{\beta v_1^2}-\frac2\beta\right]
 =5L(1+o(1)).                                             \tag{5}
\]

The relative entropy divided by L tends to2. Indeed the source log
normalizer is
\(2L\log(L/\beta)+L[2\log(2/5)-2]+O(\log L)+o(L)\)
after cancellation of the unweighted Gaussian normalization, while
the expected source log numerator is
\(2L\log(L/\beta)+2L\log(2/5)+o(L)\).
This example therefore does not itself refute a fixed entropy or
thermal-gradient budget; a separate polynomial-completion question remains.

## A legal gauge-invariant, center-neutral source realization

Choose two parallel adjacent links in spatial direction0 on the same
initial time slice (time direction2). Freeze the exterior to identity,
except that every wrapping direction0 link equals the same toron
R=(0,1,0,0). All original plaquettes of this frozen configuration
are identity. Put the selected links away from the wrap seam. Their
complete eleven-face conditional is exactly the law above.
The two complete winding loops along direction0 have half traces
\(w_u=\operatorname{Re}(uR)=-u_1\) and \(w_v=-v_1\).
The original source \((w_uw_v)^L\) is gauge invariant, lives entirely
on the initial spatial slice and is neutral under every spatial center
transformation: direction0 changes both signs. Its conditional amplitude
is precisely F_L. This is a legal source/exterior realization, but the
chosen flat exterior is Haar-null. Neither its typicality nor admission
of these source-selected vectors into a bounded physical-energy window
is claimed. The same relative-sign saddle mechanism has an Abelian
rotor analogue and is not a confinement diagnostic.

## Primary proof mechanism inspected

William D. Kirwin, *Higher Asymptotics of Laplace's Approximation*,
arXiv:0810.1700v2, Lemma2.3 and its complete localization/sandwich proof
(printed pp.7–9), plus the nondegenerate Hessian change-of-variables
proof in section3.2 (printed pp.14–15). URL:
https://arxiv.org/pdf/0810.1700 . The two-parameter uniformity, original
Haar geometry, sign saddles, normalization, source cost and toron source
realization above are derived here; they are not imported from that paper.
