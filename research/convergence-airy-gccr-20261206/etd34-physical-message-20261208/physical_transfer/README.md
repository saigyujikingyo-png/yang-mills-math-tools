# ETD34 — actual physical transfer and finite magnetic residual certificates

Date: 2026-12-08. Baseline: `258468b8b26108fbc62546e775164deda46e52c3`.
Status: **PROVED-DRAFT**, five counted research returns **PT1, PT3, PT4, PT5, PT6**, with their triggers recorded before lookup. **PT2 was found fully inherited and removed from the new-event count** after reading the earlier sector-weight proof; it remains a dependency. PT6 was a new trigger caused by the subsequent incoming pinned-transfer report, not a relabeling of PT2. Same-model cross-agent review is recorded separately; no external independent-model review, Lean validation, full interacting Wilson Gibbs sample or original-lattice interval spectrum has been performed.

## Main result and remaining cost

For the original finite spatial SU(2) lattice, retain every magnetic plaquette, the exact Gauss projection and every global electric sector. After removing an irrelevant kinetic scalar, write

\[
A=\sqrt B\,K\sqrt B\quad\hbox{on }\mathcal H_G,
\qquad H=K^{1/2}BK^{1/2}.
\]

These operators have exactly the same nonzero physical spectrum, including multiplicities and center sectors. The packet gives two actual-law conclusions.

First, positivity yields the explicit all-source bound

\[
\frac{\lambda_1(A)}{\lambda_0(A)}\le\tanh(\beta E)<1.
\]

The magnetic endpoint factors cancel exactly in the projective diameter, including after Gauss averaging. This bound includes neutral excited states and all electric charges. It is finite-volume information: for \(E\asymp a^{-3}\), \(\beta\asymp\log(1/a)\), and \(N\asymp a^{-1}\), the resulting upper bound \(\tanh(\beta E)^N\) tends to one. The inherited ring theorem is not counted again; the new return is the full physical, Gauss-averaged, magnetic-factor adaptation and explicit refinement price.

Second, a finite matrix can certify a stronger bound while paying every omitted representation. Let \(P_J\) keep every edge highest weight \(n_e\le J\), and set \(Q=1-P_J\). The exact kinetic multipliers are

\[
c_n(\beta)=I_{n+1}(\beta)/I_1(\beta).
\]

On a cubic spatial torus with periods at least four, put \(n=J+1=5q+r\), \(0\le r<5\). Gauss admissibility improves the omitted kinetic bound to

\[
t_J=\min\left\{c_1^4,
c_n\big[c_q^{5-r}c_{q+1}^{r}\big]^2\right\}.
\]

The one-link tail responsible for the unprojected bound is forbidden by Gauss invariance. The factor above pays the neighboring representations required at both endpoints. It does not replace SU(2) intertwiners by a scalar conserved flow: an explicit allowed spin network on two loops joined by a bridge disproves that shortcut.

For the original positive Wilson magnetic polynomial approximation \(B_R\), all representations generated from \(P_J\) lie in \(P_{J+4R}\). Thus both

\[
M_R=K_P^{1/2}P_JB_RP_JK_P^{1/2},\qquad
C_R=QK^{1/2}B_RK_P^{1/2}P_J
\]

are exactly finite matrices. The positive Taylor/Poisson envelope, finite magnetic-core/halo mechanism and general fixed-box completeness are inherited; the new return is the full generated off-block residual Gram and its one-sided use in the inertia criterion. Define

\[
B_*=e^{\beta|P_s|},\quad
\epsilon_R=1-[1-\Pr\{\operatorname{Pois}(2\beta)>R\}]^{|P_s|},
\quad \tau=B_*t_J,
\]

and for \(\theta>0\),

\[
\Gamma_R=(1+\theta)C_R^*C_R+
(1+\theta^{-1})t_J\epsilon_R^2B_*^2K_P.
\]

The finite matrix

\[
F_{\rm cert}(x)=M_R+\epsilon_R B_*K_P+
\frac{\Gamma_R}{x-\tau},\qquad x>\tau,
\]

dominates the exact physical Schur complement. If \(F_{\rm cert}(x)-xP_J\) has at most one positive direction across the entire physical space, and a neutral Rayleigh lower bound obeys \(L_R>x\), then

\[
\boxed{\left\|(A/\lambda_0)^N\big|_{\Omega^\perp}\right\|
\le (x/L_R)^N<1.}
\]

All infinite high-spin modes are accounted for by \(\tau\) and the residual allowance. No finite Ritz value is silently treated as the full physical spectrum. At each fixed finite lattice and positive computable coupling supplied with certified enclosures, an exhaustive certificate search eventually succeeds with sufficiently large finite cutoffs and precision. For an arbitrary noncomputable real coupling the assertion is existence of strict finite inequalities. This is a termination theorem for computable input, not a practical complexity bound or a completed calculation for the target four-dimensional lattice. A physical-scale result still requires actual matrices and margins that resolve an order-\(1/N\) relative one-step gap uniformly along refinement.

## New pinned return: pay the evaluation on a Haar-null set

The incoming pinned-transfer report introduced a further obstacle: the physical kinetic operator tail cannot be evaluated on a pin set by pretending that raw L2 restriction is bounded. For a legal set W of m pinned links, PT6 defines

\[
H_\theta=\sum_{n\ge0}(n+1)^2c_n^\theta,\qquad
S_\theta=R_W K^{\theta/2},\qquad 0<\theta\le1.
\]

This smoothed restriction is bounded, with exact unprojected norm \(\|S_\theta\|^2=H_\theta^m\). The original Gauss-admissible tail then survives with the paid actual-law error

\[
\boxed{\|A_{\rm pin}-A_{{\rm pin},J}\|
\le B_{\max,{\rm pin}}\,t_J^{1-\theta}H_\theta^m.}
\]

The price depends on the pinned link count rather than the full unprojected heat trace on every spatial link. With q=c_1 and T=-log(t_J)>3m, choosing theta=3m/T yields the explicit bound

\[
B_{\max,{\rm pin}}\,t_J
\left[\frac{2}{(1-q)^3}\right]^m
\left[\frac{eT}{3m}\right]^{3m}.
\]

At fixed pin geometry this pays only a polynomial in the logarithm of the actual physical kinetic tail. The denominator, pin count and coupling still have to be controlled under refinement. PT6 also proves that if W contains a contractible cycle, its spin-network characters all restrict to constants n+1; consequently the pinned feature Gram couples the vacuum feature to arbitrarily high representations even with polynomial magnetic weight. PT5's unpinned finite band is therefore not copied into the pinned problem.

## Five counted returns and one inherited dependency

| Event | Actual obstacle resolved | Full proof |
|---|---|---|
| PT1 | Endpoint magnetic oscillation obscures the positive full physical transfer estimate | [PT1-MAGNETIC-CANCELLATION.md](PT1-MAGNETIC-CANCELLATION.md) |
| PT2 — inherited, zero count | Ordered sandwich and magnetic Gram already proved in the earlier sector-weight packet | [PT2-ORDERED-MAGNETIC-GRAM.md](PT2-ORDERED-MAGNETIC-GRAM.md) |
| PT3 | The worst raw kinetic tail violates the actual Gauss constraint | [PT3-GAUSS-ADMISSIBLE-TAIL.md](PT3-GAUSS-ADMISSIBLE-TAIL.md) |
| PT4 | Worst magnetic norm overcharges small actual mixing | [PT4-ACTUAL-MAGNETIC-SCHUR.md](PT4-ACTUAL-MAGNETIC-SCHUR.md) |
| PT5 | Approximate magnetic moments can lose positivity or omit generated representations | [PT5-FINITE-POLYNOMIAL-CLOSURE.md](PT5-FINITE-POLYNOMIAL-CLOSURE.md) |
| PT6 | Null-set pin evaluation amplifies modes and destroys unpinned finite-band closure | [PT6-PINNED-FRACTIONAL-FEATURE-TAIL.md](PT6-PINNED-FRACTIONAL-FEATURE-TAIL.md) |

PT1, PT3, PT4, PT5 and PT6 each count once. PT2's initial count was withdrawn after exact baseline deduplication. The secondary Birkhoff notation lookup, inherited Bessel Turan fact, positive polynomial and finite magnetic-core machinery, exact physical-transfer construction, numerical repetitions, reviews and this synthesis receive zero additional event credit. See [TRIGGERS.md](TRIGGERS.md), [EVENTS.json](EVENTS.json), and [SOURCES.md](SOURCES.md).

## Evidence

The replayable [checks.py](checks.py) separates exact rational finite algebra from ordinary floating continuous SU(2) diagnostics. Exact controls include 355 sphere-moment identities, 269 SU(2) vertex-admissibility cases, 256 character inner products, 270 generated-mode closure cases, a compression-order counterexample, and a finite gauge-invariant Z2 matrix with an exact Schur inertia certificate \(q\le1/20\). That Z2 control is not an SU(2) mass-gap result.

Continuous SU(2) controls retain a four-link plaquette loop and its magnetic weight. Six couplings and 36 cutoff pairs test the actual residual bound; 30 have the displayed Schur margin. A further 36 finite-polynomial matrix cases and 1,212 pointwise checks test the paid PT5 allowance. These are not the target growing three-dimensional slice and not interval enclosures. Nonzero Bessel tails are reported with high-precision numerical strings to avoid underflow being mistaken for an exact zero. The formal analytic inequalities, rather than these samples, supply the proofs.

The sibling topology branch's source-compatible stack-orbit estimate can sharpen nontrivial electric-sector bounds. Its result is owned and counted there. The neutral physical excitation and the full refinement-uniform spectral matching remain unpaid here.

PT6 has a separate [pin_checks.py](pin_checks.py): four exact rational physical Z2 positive-kernel restriction controls, 41 exact character-alias values, 12 continuous SU2 pinned-loop tail evaluations, 36 fractional-tail comparisons, nine geometric heat-price checks, 17 optimized-bound algebra checks, and 27 sufficient-bound price evaluations on the original 4^3 geometry. These evaluate costs, not the actual growing-lattice low spectrum. The latter continuous quantities use 70-digit arithmetic without interval enclosures. Root's joint-response script was also independently replayed; its analytic JR1/JR4/JR5 audit and preserved replay output are separate zero-count review evidence.

