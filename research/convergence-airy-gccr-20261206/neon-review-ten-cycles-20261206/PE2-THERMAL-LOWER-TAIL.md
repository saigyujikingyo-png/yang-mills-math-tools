# PE2 — The lower tail actually needed by collective parity entropy

**Status:** PROVED-DRAFT for the probability adapters and finite Wilson
incidence cap; CONDITIONAL/OPEN for all actual uniform thermal inputs.
Exact finite controls accompany the proofs.

All expectations below are under the genuine thermal-row/endpoints/
actual-LF1-skeleton law, or at fixed endpoints if a stronger conditional
assertion is supplied.

## Exact tail accounting, and a mean-only countercontrol

Put
\[
 A=-\log B_\eta^2=\sum_j[-\log b_j^2],\qquad
 C(A)=-\frac12\log(1-e^{-A}).
\]
Allow \(A=\infty\) when a bias vanishes, with \(C(\infty)=0\); set
\(C(0)=\infty\). Since \(C'(a)=-1/[2(e^a-1)]\), nonnegative Tonelli
integration gives the exact extended identity
\[
 \boxed{\mathbb E C(A)=\frac12\int_0^\infty
                 \frac{\Pr(A\le t)}{e^t-1}\,dt.} \tag{PE2.1}
\]
If the actual lower tail obeys
\(\Pr(A\le t)\le c t^\alpha\) for \(0<t\le t_0\), \(\alpha>0\), then
\(e^t-1\ge t\) gives
\[
 \mathbb E C(A)\le \frac{c t_0^\alpha}{2\alpha}
                 -\frac12\log(1-e^{-t_0}). \tag{PE2.2}
\]

A positive mean of \(A\) does not imply this. On a two-atom skeleton let
\(A=e^{-n^2}\) with probability \(1/n\), and \(A=1\) otherwise.
Then \(\mathbb E A\to1\), but \(1-e^{-x}\le x\) implies
\(\mathbb E C(A)\ge n/2\). Realize this with any finite \(M\) conditional
independent signs by setting \(b_j=e^{-A/(2M)}\). Every finite-\(n\)
probability is strictly positive. This is a conditional-product
countercontrol, not a Wilson realization. Jensen also fails in the
desired upper direction because \(C\) is convex.

The exact verifier uses a rational counterpart: on the rare atom set
\(b=1-2^{-n^2}\). Then
\(1-b^2\le2^{1-n^2}\), so its entropy contribution at probability \(1/n\)
is at least \((n^2-1)\log2/(2n)\), again divergent.

## Adapted good-layer certificate with the bad-event price retained

Let
\[
 Y_j=\mathbf1_{\{|b_j|\le r\}},\quad 0<r<1,\qquad N=\sum_{j=1}^M Y_j.
\]
Suppose there is a filtration under the same actual law, with \(Y_j\)
adapted and
\[
 \Pr(Y_j=1\mid\mathcal F_{j-1})\ge p>0 \quad\text{a.s.} \tag{PE2.3}
\]
This is an explicit unpaid physical hypothesis. Independence of the
skeleton-dependent biases is not assumed. For \(t>0\),
\[
 \mathbb E[e^{-tY_j}\mid\mathcal F_{j-1}]
 \le1-p(1-e^{-t}),
\]
so successive conditioning proves
\[
 \mathbb E e^{-tN}\le[1-p(1-e^{-t})]^M. \tag{PE2.4}
\]
For an integer \(k\ge1\), define
\[
 \delta_k=\min\left\{1,\inf_{t>0}
                 e^{tk}[1-p(1-e^{-t})]^M\right\}.
\]
Then \(\Pr(N<k)\le\delta_k\). On \(N\ge k\), \(B_\eta^2\le r^{2k}\).
If \(C(A)\le B_0\) everywhere, this proves
\[
 \boxed{\mathbb E C(A)
 \le-\frac12\log(1-r^{2k})+B_0\delta_k.} \tag{PE2.5}
\]
A sharper replacement of the last term by
\((B_0+\frac12\log(1-r^{2k}))_+\delta_k\) is available.

At the real threshold \(N<pM/2\), take \(t=\log2\). Using
\(\log(1-p/2)\le-p/2\) and \(\log2<3/4\),
\[
 \Pr(N<pM/2)
 \le e^{-(1-\log2)pM/2}\le e^{-pM/8}.
\]
Therefore a convenient bound is
\[
 \mathbb E C(A)\le-\frac12\log(1-r^{pM})+B_0 e^{-pM/8}. \tag{PE2.6}
\]
No iid replacement was used.

Marginal success alone is insufficient: if every \(Y_j\) is the same
Bernoulli variable of mean \(p\), then \(\Pr(N=0)=1-p\), independent of
\(M\). The conditional independence of the signs given the skeleton in
LF1 imposes no independence on these skeleton-dependent events.

## Original Wilson microscopic cap — useful only on the bad event

Consider the original LF1 \(n\)-step direction-2 cylinder, \(n\ge1\),
with all periods at least two. Flipping all top endpoint direction-3
links in one longitudinal layer \(j\) changes precisely \(N_0N_1\)
temporal \((2,3)\) plaquettes. Top spatial half-magnetic plaquettes have
two flipped links and are unchanged. All other frozen labels and links
are kept the same.

For the original action \(\beta(1-\operatorname{ReTr}U_p/2)\), a changed
plaquette changes the action by at most \(2\beta\), irrespective of
fixed background twist signs. Pointwise ratios and then the same
interior integral prove
\[
 |F_j|\le2\beta N_0N_1,\qquad
 C(A)\le\min_j\log\cosh(F_j/2)\le B_0:=\beta N_0N_1. \tag{PE2.7}
\]
The checker enumerates 60 cylinder/layer geometries and verifies the
affected-face count exactly; the bound on each action change is analytic.

This cap diverges under physical refinement. It is used solely as the
paid multiplier of a genuinely controlled rare-event probability.
If actual \(p>0\) and \(r<1\), independent of refinement, were established
with \(M\asymp a^{-1}\), then the exponential failure factor would dominate
polynomial growth of \(B_0\). No such actual conditional success bound is
established here. For an effective action with further interactions,
(PE2.7) must be replaced by its full same-condition action bound.

## Actual source event and imported scope

The recorded obstacle was the logarithmic singularity on rare
near-deterministic skeletons. Fresh primary retrievals read:

- Shahar Mendelson, *Learning without Concentration* (2014),
  Assumption 2.1 discussion and the proof of Theorem 5.3,
  [PMLR PDF](https://proceedings.mlr.press/v35/mendelson14.pdf).
  The useful method is to count actual small-ball successes, rather than
  infer a lower tail from an average. Its independent empirical-process
  theorem is not imported into the Wilson law.
- Ramon van Handel, *Probability in High Dimension* (2016 notes),
  Chernoff Lemma 3.1 and conditional exponential-moment iteration in the
  proof of Lemma 3.7,
  [author-hosted PDF](https://web.math.princeton.edu/~rvan/APC550.pdf).
  Equation (PE2.4) is proved above by direct conditioning with explicit
  adapted hypotheses.

These are methodological transfers with complete derivations. They do
not provide a non-Abelian Wilson probability estimate, a trace bound,
or a continuous mass-gap theorem.
