# ETD28: which law a conditional replica test must sample

Baseline `09a6e00cb4e0a00bf80f17fb86662e703b468a88`; 2026-12-08.
These are exact probability identities and finite diagnostic contracts, not
a claim to have sampled the interacting Wilson law.

## The original quotient law appears once

Let I be the ETD27 invariant sigma-field after whole-band integration. Write
q for the induced original probability law on I and

\[
F=\mathbb E_\mu[s\mid I]=s\prod_i\xi_i.
\]

This posterior and the equality of the original and even-law I marginals
are inherited from ETD27 R4. Define `Q2=E_q F^2`, `L1=E_q |F|`. Two copies
s1,s2 that are independent CONDITIONAL ON the same I have

\[
\mathbb E[s_1s_2]=Q_2,\quad
\Pr(s_1\ne s_2)=(1-Q_2)/2,
\]
\[
|b|\le L_1\le\sqrt{Q_2},\quad Q_2\le L_1,
\quad
\frac{1-\sqrt{Q_2}}2\le\varepsilon_*\le\frac{1-Q_2}2.
\]

Thus small Q2 would certify a small class bias, and Q2 near one would rule
out a small unsigned product for this observation. Two globally independent
replicas instead give E[s1 s2]=b^2. These are different experiments.

Suppose unnormalized conditional class masses are A_+(z),A_-(z), with common
outer measure nu and `Z(z)=A_+(z)+A_-(z)`. The desired conditional two-copy
law is

\[
d\widetilde\mu(z,s_1,s_2)
=\frac{A_{s_1}(z)A_{s_2}(z)}{Z_{\rm total}Z(z)}\,d\nu(z).
\tag{R1}
\]

Simply multiplying two unnormalized conditional kernels gives an outer
weight proportional to Z(z)^2 instead of Z(z). That construction changes
the observable's probability law. It cannot be justified merely by calling
the replicas independent or by using the same exterior coordinates.

An exact finite failure control has two exterior points with nu masses one,
local totals Z0=1,Z1=9, and posteriors F0=0,F1=4/5. Then

\[
Q_2=\frac{72}{125},\qquad
Q_2^{\rm naive\ sewing}=\frac{648}{1025}.
\]

Both are directly checked with Fraction arithmetic in `checks.py`.

## Loss of information is not itself class balance

For a coarser observation J contained in I,
`F_J=E[F|J]` and

\[
\mathbb E F^2-\mathbb E F_J^2
=\mathbb E(F-F_J)^2\ge0,
\qquad \mathbb E F_J=\mathbb E F=b.
\]

Conditional integration can remove fluctuation around the mean; it does not
change the mean. If the label has probabilities 9/10 and 1/10 and is
independent of all observed data, it carries no mutual information with the
observation, yet b=4/5. Therefore a claim of statistical forgetting must
state whether it establishes small posterior magnitude, or merely small
dependence relative to an already biased prior.

In particular, an invariant geometric detector that succeeds under the
original law needs a measured or proved error rate, not just a flat-field
identity. Conversely, failure of one selected detector gives no upper bound
on the best detector. These two implications must not be reversed.

## Source and implementation scope

The conditional-integration architecture is consistent with Luescher-Weisz,
<https://arxiv.org/pdf/hep-lat/0108014>, section 3. The distinct roles of
independent replica differences and exchange updates are illustrated by
Hasenbusch, <https://arxiv.org/pdf/1512.02491>, section II. The binary
posterior bookkeeping also follows the explicitly scoped OAI-119 method
review in `LITERATURE.md`; no noise-cube contraction theorem is imported.
All formulas here follow directly by conditioning under the displayed law.

A future Wilson experiment must sample the genuine outer q once, obtain
conditional copies with controlled inner sampling error, retain all source
and label factors, and report correlated-chain uncertainty and rare-class
mixing. No such Gibbs experiment was run in this packet.
