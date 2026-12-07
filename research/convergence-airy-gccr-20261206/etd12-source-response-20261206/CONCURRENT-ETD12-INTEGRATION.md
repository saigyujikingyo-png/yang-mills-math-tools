# Concurrent ETD12 integration: finite moments, true sources, positive tails

The other head added [ETD12-CAPABILITY-CHAIN-CALIBRATION](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/dbd5da36e22460f7642a2086407e5a27243346a3/research/convergence-airy-gccr-20261206/ETD12-CAPABILITY-CHAIN-CALIBRATION.md), indexed through `e53a4c76c13b54675fa8ca0050d3f183ee1f750a`, while this packet was preparing publication. Root read the whole document and preserved all three commits by fast-forward. An additional separate agent, `etd12_concurrent_review`, independently checked C7, C8, C9 and their composition with CR3/SW3. This is a scoped same-team analytical review, not an external review, source-paper validation or extra ETD cycle. The other head's chat ZIP was unavailable and was not replayed. C1–C6/C10 are preserved with their original evidence labels, not promoted by this review.

## 1. Shared target and compatible observations

For one probability law mu on the SAME joint variables `(X,s,Y)`, define the subprobability affinity

\[
 A_\mu(Y)=2\int\sqrt{d\mu_+\,d\mu_-}.
\]

The class priors stay inside mu. A positive affinity after separately normalizing the two classes is a different object. The new leading gate `P1-COARSE-FORCED-LABEL-OVERLAP` is compatible with this packet's actual-law comparison. Its detector-collar guard strengthens admissibility: integrating a single non-wrapping block need not erase a recoverable logical collar elsewhere. The original periodic common law, cut-compatible observation and an open bridge's endpoints must not be silently identified.

C4–C6 also require separate treatment of rank-four twist backgrounds when aiming at stringent weighted balance. The flat Gaussian references do not supply that missing interacting prior. None of the following moment comparisons removes a background or changes the observation.

## 2. Reviewed C7 and C8

Let `nu=exp(R) mu/Z`, `Z=E_mu exp(R)`, and `r>0`. Conditional on `(Y,s)`, set `u_s=E exp(-rR)` and `v_s=E exp(R)`. Convexity gives `v_s>=u_s^(-1/r)`. For `dGamma=2 sqrt(dmu_+ dmu_-)` and `q=sqrt(u_+u_-)`, AM–GM gives `int q dGamma<=E_mu exp(-rR)`. Jensen under `Gamma/A_mu` therefore proves

\[
 A_\nu\ge\frac{A_\mu^{1+1/r}}{Z\{E_\mu e^{-rR}\}^{1/r}}.
\]

The zero-affinity case is immediate; positive finite relevant moments are assumed. In particular, for an actual reference `rho=exp(-R) mu/Z_-`, apply the inequality in reverse with r=1 and use `(E exp(R))(E exp(-R))>=1`:

\[
 A_\mu\ge A_\rho^2\frac{Z_-^2}{E_\mu e^{-2R}}
 \ge\frac{A_\rho^2}{(E_\mu e^R)^2 E_\mu e^{-2R}}. \tag{C7}
\]

Thus uniformly finite exponential moments suffice to transfer a positive reserve; vanishing pointwise error is unnecessary. This still requires a reference with a positive reserve and an actual identified residual.

For C8 let `nu_s=w mu`, `E_mu w=1`, `||w||_p<=B`, `q=p/(p-1)`, and `g=nu_s(G)`. If `E_mu exp(u|R|)<=exp(epsilon_u)`, Hölder and conditioning give

\[
 E_{\nu_s|G}e^{u|R|}\le(B/g)e^{\epsilon_{uq}/q}.
\]

C7 consumes two first moments and one second moment; lifting affinity out of G contributes another g. Therefore the source document's constants are correct:

\[
 A_{\nu_s}\ge g^4B^{-3}
 e^{-(2\epsilon_q+\epsilon_{2q})/q} A_{\rho_G}^2.
\]

Bounded KL by itself supplies neither the required Lp norm nor those exponential moments. No new Wilson source-smoothing theorem is proved here.

## 3. Reviewed C9 forced-label reduction

With forced-plus, forced-minus and nondetection subdensities u,v,w under the original affine posterior, write `n=int w` and `A_F=2 int sqrt(uv)`. For a function of `(q,B)` or an additional channel with no extra dependence on s,

\[
 A_Y=2\int\sqrt{(u+w/2)(v+w/2)},
 \qquad n+A_F\le A_Y\le n+A_F+\sqrt{2n(1-n)}.
\]

The lower bound is the pointwise inequality `sqrt((u+c)(v+c))>=sqrt(uv)+c`. For the upper bound use square-root subadditivity and `int sqrt(2w(u+v))<=sqrt(2n(1-n))`. If the q-only decoder has error at most eps_dec, uniform posterior on nondetection makes its conditional error exactly 1/2; hence `n<=2 eps_dec`. This is not an arbitrary-source or center-variable observation statement. A_F uses unnormalized subprobabilities; it does not assume equipartition.

## 4. Joined CR3–C7–SW3 lemma with explicit constants

Let mu be the actual Wilson joint law with a CR3-eligible nonnegative **exterior/endpoint** source, keeping input labels and a block-relative minimum-cardinality repair r. Suppose a genuine matched signed log-density residual R satisfies

\[
 |R|\le t|e\cup r|,\qquad 4t\le\beta.
\]

Let `g=mu(G)>=1-delta_G` and define `rho_G` by normalizing `exp(-R) mu(.|G)` on the same variables. CR3 gives

\[
 E_\mu e^{|R|}\le e^{\kappa_t},\qquad
 E_\mu e^{2|R|}\le e^{\kappa_{2t}},\qquad
 \kappa_u=2u C_\beta/\beta.
\]

Conditioning multiplies each bound by at most 1/g. C7 and `A_mu>=g A_(mu|G)` imply

\[
 A_\mu\ge g^4e^{-2\kappa_t-\kappa_{2t}}A_{\rho_G}^2.
\]

Now apply SW3 to exactly the same fixed positive factor `exp(-R)`, source, G and class indicators. With its product lower-envelope factor kappa_J, `A_(rho_G)>=kappa_J A_(rho_G,J)`. Consequently

\[
 \boxed{A_\mu\ge(1-\delta_G)^4
 e^{-2\kappa_t-\kappa_{2t}}\kappa_J^2 A_{\rho_G,J}^2.} \tag{I3}
\]

Since kappa_(2t)=2 kappa_t, its moment cost is `exp(-8t C_beta/beta)`. No source Lp factor B is needed **within the exterior-source class of CR3**. The useful logarithmic-refinement window `t=O(a^4 beta^k), k<1` persists. The present raw fourth-contact scale `t=O(a^4 beta^4)` remains outside that window, with a displayed bound of order `beta^3 log beta`.

### Type guards

- R must be the true matched log-density residual, with the common scalar retained. A local Taylor coefficient does not establish this representation.
- The repair, R, G and class indicators remain the same functions during polynomial replacement. Recomputing them invokes CR2's moving-filter price.
- SW3 may retain arbitrary positive internal factors; this does not retroactively enlarge CR3's source class. There is no independent-star factorization in (I3).
- Positive `A_(rho_G,J)` is still the missing dynamical input. It must be uniform in the required physical limits and source class.
- When a direct certificate for the actual restricted polynomial law is available, the simpler `A_mu>=g kappa_J A_(mu|G,J)` is preferable; it avoids the square and the moment-transfer price.
- The comparisons have abelian analogues. The non-Abelian input must reside in actual retained overlap or matched response, so these statements do not imply a compact-U(1) Coulomb-phase gap.

## 5. Disposition

**REVIEWED (scoped analytical):** C7, C8, C9 and conditional composition (I3), under the explicit hypotheses above. **OPEN:** actual residual identification, positive physical coarse overlap, rank-four interacting price if required, and independent P2/P3 gates. This final integration contributes zero new ETD cycles and makes no claim to replay the other head's unavailable executable evidence.
