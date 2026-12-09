# Boundary coherence contract

Date: 2026-12-09. Base: `e1a424c19cc205fcf4473c560eec08178b52f046`.
Gate: `P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING`.

The original unpinned, untwisted, finite spatial three-torus is the time slice
of the four-dimensional isotropic pure SU(2) Wilson model. All original
magnetic and kinetic factors remain. Haar measure is probability Haar.
Spatial periods are dyadic and at least 8 when invoking the full-window
ETD39 theorem. The geometric statements themselves need only the displayed
even periods and distinct original face edges.

On the complete Gauss physical Hilbert space use

\[
A=MKM,\qquad G=K^{1/2}M^2K^{1/2},\qquad
F_\theta=\mathbf1_{[\theta\lambda_0,\lambda_0]}(G),
\]

where \(\lambda_0=\|G\|=\|A\|\) is the true common Perron eigenvalue.
The highest weight is doubled spin \(m\in\mathbb N_0\), with
\(d_m=m+1\). The normalized kinetic eigenvalue on one link is
\(c_m(\beta)=I_{m+1}(\beta)/I_1(\beta)\).
The kinetic-image vacuum is \(\psi_0=J\Omega\), not the coordinate vacuum
\(\Omega\). No positivity of the kernel of \(K^{1/2}\) is assumed.

Split the ORIGINAL spatial links into \(L\) and \(R\). Before imposing the
shared boundary Gauss constraint, their Haar Hilbert spaces factor as
\(\mathcal H_L\otimes\mathcal H_R\). Interior Gauss invariance can be
imposed separately. At a mixed vertex \(x\), write the original gauge action
as \(R_{L,x}(g)R_{R,x}(g)\). The boundary charges below are the irreducible
labels of this partial gauge action. They are not global electric winding
sectors. All required global electric sectors are retained.

## Inherited actual inputs, explicitly conditional

The analytic applications to the target Wilson law inherit
[ETD39](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8a5d803433479bc1efd0893db475fa0bc1575880/research/convergence-airy-gccr-20261206/ETD39-BOUNDARY-THERMAL-WINDOW-NONNEUTRAL.md)
at proof commit `8a5d803433479bc1efd0893db475fa0bc1575880`:

1. R1 gives a finite absolute \(C_{\rm occ}\), independent of spatial volume,
   such that every original spatial face obeys
   \[
   \|F_\theta(1-W_p)F_\theta\|
       \le C_{\rm occ}/(\theta\beta),\qquad 0<\theta\le1,\quad\beta\ge1.
   \tag{O}
   \]
2. R2 gives an absolute \(C_{\rm PW}\) such that, at any switch vertex,
   for every finite set \(S\) of boundary highest weights,
   \[
   \|Q_{x,S}F_\theta\|^2\le
   \min\{1,C_{\rm PW}\theta^{-1}
                (D_S/\beta^{3/2})^{2/5}\},\quad
   D_S=\sum_{m\in S}(m+1)^2.
   \tag{PW}
   \]
   In particular the probability of \(m_x+1<t\) is bounded by
   \(C_{\rm PW}\theta^{-1}(t/\sqrt\beta)^{6/5}\).

The full-window theorem inherits ETD38-SD5's original untwisted reflection
positivity and free-energy comparison drafts. This packet does not upgrade
their audit status. The vacuum-only variant of (O) can instead use ETD39's
AT2 route without reflection positivity; it suffices for the marginal
phase identity and vacuum overlap, but **not** for the whole Rayleigh,
rank, or pinched-operator norm conclusions.

Every new analytic claim is **PROVED-DRAFT** under the stated finite
mathematical hypotheses; its target-law application is **CONDITIONAL** on
these inherited drafts. Exact finite checks and floating continuous-group
diagnostics have separate labels. No statement here closes the physical
continuum mass gap, pays a growing-time approximation error, or constructs
the unknown physical vacuum.

The parent packet supplies the live incoming-file link; the canonical
ETD39 source is
<https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8a5d803433479bc1efd0893db475fa0bc1575880/research/convergence-airy-gccr-20261206/ETD39-BOUNDARY-THERMAL-WINDOW-NONNEUTRAL.md>.
