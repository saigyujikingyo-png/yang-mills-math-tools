# ETD30B concurrent integration and actual-law adapters

2026-12-08. This file records **zero additional ETD cycles**.
Initial live head: e3581554d0722292821d91de3c0fea03be494dde.
The following incoming commits were fetched and fast-forwarded without
editing their proof files:

| Commit | Result | Intake scope |
|---|---|---|
| 6a3f88d10048c7ea004b506a67a53f89b7df93cb | [ETD29 orbit stability](../etd29-orbit-stability-20261208/README.md) | Root read main and late-integration interfaces; no author checker replay |
| 2585ba1ca1a4ca6edbe2f1004f3b335e1f423bc8 | [ETD30 actual relative reflection / signed mincut](../ETD30-RELATIVE-REFLECTION-SIGNED-MINCUT.md) | Root full manuscript read; separately tasked scoped review in reviews/ETD30-GRAM-INTAKE.md |
| 0329d83a0ebe1fbab7baa1ee147ea8ee28cc2e58 | [ETD31 actual long holonomy / transport](../ETD31-ACTUAL-LONG-HOLONOMY-TRANSPORT.md) | Root full manuscript read; separately tasked scoped review in reviews/ETD31-HOLONOMY-INTAKE.md |

These are separately authored results, not new returns in our twenty-event
ledger. Their conversation-local archives were not recovered or replayed.
The public ETD30B name avoids collision with the incoming ETD30.
The later 907ed433 word-fiber and b8080e9f skeleton commits are preserved
and treated in [LATE-INTAKE.md](LATE-INTAKE.md); the later ASR20 final parent is264a3e45, recorded in that same late-intake file.

## 1. Use the sharp reference error already proved in ETD29

On the unchanged actual even orbit law and under the stated odd-channel
relative comparison, incoming ETD29 gives
\[
 \left|\prod_i\xi_i-\prod_i d_i\right|
 \le\Delta(\eta),\qquad
 \Delta(\eta)=\frac{2\eta}{1+\sqrt{1-\eta^2}},\quad
 \eta=\max_i\eta_i<1.
\]
It also proves the corresponding actual nonstationary odd-path operator
comparison. Thus the old ETD27 sum of errors is a valid historical bound,
but no longer the best reference-error budget. This does not permit changing
the actual even marginal q, the source or the class scalar for free.

## 2. Accuracy-dependent profile with the stronger actual coefficient

Let \(T_i\) be the actual signed contraction, \(Q_i\) its actual even
kernel, \(D_i=Q_i^*Q_i\), and \(B_i=T_i^*T_i\), with both squared kernels
on the same actual input marginal. Set \(m'=\|T_if\|_2^2\) and
\(0\le m=\|f\|_2^2\le1\), \(|f|\le1\). If the actual weak profile
is
\[
 \operatorname{Var}(g)\le s_i(r)\mathcal E_{D_i}(g,g)+r
 \quad(0\le g\le1),
\]
the stronger incoming ETD29 calculation gives
\[
 m'\le
 \left(1-\frac{\delta_i}{s_i(r)(2+\delta_i)}\right)m+
 \frac{r}{s_i(r)}.                                      \tag{CI.1}
\]
Take \(s_i(r)\ge1\) and \(0\le\delta_i\le1\), so the displayed linear
coefficient is nonnegative (enlarging s is harmless). Here delta is the same actual
frustration input used in that theorem, not a separately sampled surrogate.

If incoming ETD30 supplies an actual row-loss lower bound
\(\ell_i(y)\le d_i(y)=1-\int|B_i(y,y')|\,d\pi_i^{\rm in}(y')\),
where \(\pi_i^{\rm in}\) is that same actual input marginal, write
\(\Phi_i(m)=\int_0^m\ell_i^\uparrow(u)\,du\), taking the increasing
quantile with respect to \(\pi_i^{\rm in}\). Its bounded-cap conclusion
is \(m'\le m-\Phi_i(m)\). Both maps are nondecreasing: for the second,
\(0\le\ell_i\le1\). Therefore W1's legitimate inhomogeneous recursion
can use the stronger combined map
\[
 F_i(m)=\min\left\{m,\
  \inf_{r>0}\left[
   \left(1-\frac{\delta_i}{s_i(r)(2+\delta_i)}\right)m+
       \frac{r}{s_i(r)}\right],\
  m-\Phi_i(m)\right\}.                                  \tag{CI.2}
\]
Omit an input when it has not been established. Nondecreasing maps can
be composed in chronological order on the actual successive marginals;
no stationary chain is silently substituted.

For a desired threshold \(0<u<1\) choose
\[
 r_i=\frac{\delta_i u}{2(2+\delta_i)},\qquad
 c_i=\frac{\delta_i}{2s_i(r_i)(2+\delta_i)},\qquad
 A(u)=\sum_i c_i.
\]
If \(\delta_i=0\), take the identity step. For \(m\ge u\), CI.1 is at most
\((1-c_i)m\); once below u, the identity bound prevents an increase.
Hence for a normalized initial bounded cap,
\[
 m_{\rm final}\le\max\{u,e^{-A(u)}\}.                     \tag{CI.3}
\]
If \(A(u)\ge A_*\) outside an actual exterior event of probability epsilon,
the unweighted endpoint bound is at most
\[
 \epsilon+(1-\epsilon)\sqrt{\max\{u,e^{-A_*}\}}+\Delta(\eta).
\]
For a source, replace the exterior event probability and the endpoint
comparison by the actual normalized W2–W5 adapters; epsilon alone is not
a source-uniform budget. The formula does not assert that an actual
useful \(s_i(r)\), row-loss distribution or reserve occupation is known.

This is an algebraic integration of already proved interfaces and W1,
not a twenty-first cycle. W1's own conservative constants remain correct.

## 3. Local Gram control versus collective signed entropy

R1–R2 establish actual local moments under their specified source/prior
conditions. R3 shows why this alone cannot replace a growing normalized
law. G1 similarly demands usable full-bridge influence coefficients.
It cannot be applied directly to a conditioned reflection-amplitude
fiber with fields and pinned signs: that fiber can break the center
symmetry needed in G1. Return to the full even band or prove new hypotheses.

For G5's one-band two-lift law let
\[
 r_\beta=K_-/K_+
 =C_{\Gamma,w}\beta e^{-\beta E_*}(1+O(\beta^{-1})),\qquad
 \xi=(1-r_\beta)/(1+r_\beta).
\]
Then its binary reversal entropy satisfies
\[
 \mathcal K(|\xi|)
 =\beta E_*-\log\beta-\log C_{\Gamma,w}+O(\beta^{-1}).
\]
G6 adds the term
\(-\log[\sinh(c_*s)/(c_*s)]\) uniformly for bounded s.
Thus an accurately paid reference remainder can coexist with very large
actual class reversal entropy. This is a calculation for G5's one-band
xi; it is not an identification with ETD30's doubled-route r(c).

Signed mincut statistics depend on the chosen positive factor
representation, even when the exact sign law does not. Keep that
representation specified in any occupation estimate. Neither graph
connectivity nor the two residual-conjugation integration modes in G4
have been identified with a physical correlation length or massless state.

## 4. Actual long-loop Haarization does not pay the class scalar

Incoming ETD31 selects original links so that every Wilson plaquette
contains at most one. Given the complete complement and the class, these
links really are conditionally independent with their exact six-staple
Haar normalizers. The long-loop conclusion is consequently an actual-law
result for the specified bare loops, not the unpaid independence
assumption of a generic reference-chain embedding.

That result retains all \(Z_m(R)\). If its loop density envelope is
\(\exp(\pm\Lambda)\), the original class posterior can remain arbitrary.
After the prescribed coarsening to \(\mathcal R_0\), write
\[
 b_{\mathcal R_0}=E[s\mid\mathcal R_0],\qquad
 \mathcal K(t)=t\log\frac{1+t}{1-t}.
\]
For the simultaneous class/word reversal, ETD31's optimal relative
entropy retains \(E\mathcal K(|b_{\mathcal R_0}|)\), plus the explicit
word-law comparison. Center flipping a word while leaving m unchanged
does not bound this class term.

H1–H5 remain useful for fixed, potentially non-Haar anchors and arbitrary
common terminal weights. Their conditional theorem and ETD31's different
actual bare-loop theorem do not conflict. Gauge randomization of all
rooted variables still acts trivially on the relevant physical word; it
cannot manufacture either theorem's physical angular noise.

The fine-complement detour decoder in ETD31 is a separate obstacle.
Erasing complete bands changes the retained sigma algebra. Its decoder
cannot be transported to the coarser information without a new argument.
Also, its phrase “all six classes” must be read as **all 64 cohomology
classes specified by six independent flux bits**. Minimizing over only
six classes would not justify the flip-component minimality step.
This scope annotation preserves the incoming manuscript and its history.

## 5. New direct tail input and its deliberately weaker constant

R2.11 gives, on dyadic tori with uniform coordinate-subgroup prior and no
source,
\[
 P(\text{all faces in }F\text{ bad})
 \le p_{\rm new}^{\lceil|F|/K_d\rceil},\quad
 p_{\rm new}=\min(1,M_{\beta,V}e^{-t_d\beta d_*}).
\]
If all the separate ETD31 detour topology and witness-counting premises
hold, use \(p_{\rm eff}=p_{\rm new}^{1/K_d}\) in that argument. Then its
repair input is at most \(\min(1,2p_{\rm new}^{1/(6K_d)})\). The leading
decoder exponent becomes \(t_d d_*/(12K_d)=d_*/589824\) in four dimensions.
It is not the previously stated \(d_*/48\). We have independently rebuilt
this restricted joint-tail input; we have not independently proved all
historical ETD11 statements or all ETD31 repair counting.

## 6. Next quantitative gate

**P1-ACTUAL-COLLECTIVE-QUOTIENT-TRANSPORT** remains OPEN:

- Fix the retained sigma algebra after genuine complete-band integration,
  with all required physical sources measurable or explicitly represented.
- Bound its actual signed class response or class/word transport entropy;
  alternatively prove a useful actual row-loss or weak-profile occupation.
- Pay source likelihood tails, full source Gram interference and the
  refinement-uniform approximation budget.
- Then complete physical-time normalization, spatial extension, the
  required spectral sectors and continuum construction.

Local energy/Gram control, normalized angular mixing, and conditional
reference theorems are inputs to this gate. None is its solution.
