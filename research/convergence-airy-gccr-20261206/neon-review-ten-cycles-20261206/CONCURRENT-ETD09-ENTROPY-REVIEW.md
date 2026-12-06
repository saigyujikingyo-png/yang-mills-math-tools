# Concurrent ETD09 entropy review: R1–R3, R8 and R9

Date: 2026-12-06. Reviewed commit:
4284254e276c0136220b2dd3b7e004c4b99aa3d9.
Reviewed mathematical source:
research/convergence-airy-gccr-20261206/ETD09-PARITY-ENTROPY-RESPONSE.md.
Common parent baseline:
c189657eb3f7e2cd2400d4bf42d21093aaf1bb56.

**Decision: PASS within the stated finite/conditional scopes.**
No required algebraic or constant repair was found in R1–R3, R8 or R9.
The uniform actual Wilson inputs remain unproved. This is a targeted
independent review and integration check, not a new ETD cycle.

## Concurrent attribution and scope

ETD09 R1 and this branch's PE1 independently derive the same conditional
collective-parity information projection from the common c189657
baseline. ETD09 R2 and this branch's PE3 independently derive the same
maximum-norm residual transfer, with different proofs: ETD09 composes
the exact binary boxplus operation; PE3 bounds the collective gradient
directly.

Record these as **concurrent independent rediscoveries**, not exclusive
new results of either branch. The generic two-outcome optimal-KL identity
was already in EB1. The work here does not count the concurrent review,
matching, or root's affinity/interval corollary as an additional cycle.

The local PE3 threshold-prefix optimization and sharp interval rectangle
certificate are further explicit operations in that branch. ETD09 R3
provides a negative-moment allowance; local PE2 provides the exact
entropy-tail integral and an adapted actual-law counting certificate.
Their hypotheses differ and must not be silently interchanged.

This review does not audit ETD09 R4–R7 or R10, its historical event count,
or all external source descriptions.

## R1: conditional collective reference — PASS

At fixed actual skeleton, the total parity distribution is
\((1\pm p)/2\), \(p=\prod_jb_j\). Reweighting by \(1/(1+sp)\)
preserves the actual law within each parity and gives both parities
mass one half. The KL chain rule gives its minimum cost
\[
C(p)=-\tfrac12\log(1-p^2)
\]
within the class that fixes the skeleton marginal and requires
conditional parity fairness. Averaging over the actual skeleton gives
exactly the stated cost. The cheapest-layer comparison follows from
\(|p|\le |b_j|\).

The calibration \(F_j=\log N+c\), with N factors, is correct:
\[
\left(\frac{Ne^c-1}{Ne^c+1}\right)^N\longrightarrow e^{-2e^{-c}},
\]
whereas each \(\log\cosh(F_j/2)\) grows logarithmically.
This is not an actual Wilson asymptotic statement.

Both branches correctly restrict optimality. Opposite skeleton biases
\(p=\pm r\) can give globally fair parity at zero global reference cost,
while conditional fairing still costs \(-\tfrac12\log(1-r^2)\).
No conditional optimizer should be called the optimizer among all
globally fair references.

## R2: boxplus and maximum error — PASS

For
\[
B(x,y)=2\operatorname{atanh}\{\tanh(x/2)\tanh(y/2)\},
\]
finite x,y imply smoothness. With \(a=|\tanh(x/2)|\),
\(b=|\tanh(y/2)|\),
\[
|\partial_xB|+|\partial_yB|
=\frac{b(1-a^2)+a(1-b^2)}{1-a^2b^2}
=\frac{a+b}{1+ab}\le1.
\]
This remains valid at a zero input. Segment integration proves
two-input infinity-norm nonexpansiveness. Associativity propagates the
same norm bound through any finite number of factors: a composition
tree takes a maximum of input error bounds, not their sum.

Since \(\log\cosh(u/2)\) is 1/2-Lipschitz,
\[
|C(p)-C(\widehat p)|
\le\tfrac12\max_j|F_j-\widehat F_j|.
\]
This agrees with local PE3. The residual must compare the complete
sign-integrated weights under exactly the same endpoints, skeleton
and labels. It does not compare different skeleton marginals or
unaccounted cross-layer interactions.

Discarding a factor is valid for an upper bound on the absolute product.
A selectable subset must be measurable using the actual skeleton and
its certificate, not a sign-dependent selection after sampling private
marks.

## R3: negative-moment reserve — PASS

For \(u=e^{-|F|}\in(0,1]\),
\[
|\tanh(F/2)|=(1-u)/(1+u),\qquad
\log\frac{1-u}{1+u}\le-2u.
\]
The zero-bias case corresponds to a minus-infinite logarithm and causes
no problem. With \(L=\sum_j e^{-|F_j|}\),
\[
|p|\le e^{-2L},\qquad
C(p)\le-\tfrac12\log(1-e^{-4L})
\le\tfrac12\log(1+(4L)^{-1}).
\]
For \(0<\alpha\le1\), concavity of the power function and Jensen for log
give
\[
\mathbb E C(p)\le
\frac1{2\alpha}\log\left(1+4^{-\alpha}\mathbb E L^{-\alpha}\right).
\]
Finally, convexity of \(z\mapsto z^{-\alpha}\) gives
\[
\mathbb E L^{-\alpha}
\le N^{-\alpha}\frac1N\sum_{j=1}^N
           \mathbb E e^{\alpha|F_j|}.
\]
No independence of the skeleton-dependent F_j is needed. Read the
stated sufficient moment target explicitly as
\[
\frac1N\sum_j\mathbb E e^{\alpha|F_j|}\le M N^\alpha,
\]
which makes the negative moment at most M.

The adverse shared-environment example correctly shows why a lower
bound on the mean reserve does not suffice. The pointwise endpoint
alternative
\[
1-|b_n|\ge p_0(1-e^{-2L_0})
\]
also follows from an actual conditional probability
\(\Pr_\mu(L\ge L_0)\ge p_0\). It still needs a mechanism covering
arbitrary potentially localized sources.

## R8: paid skeleton tilt and affinity — PASS

For a reference skeleton law \(\nu\ll\mu\), keeping conditional parity
fairness and the true within-parity interior law costs
\[
D(\nu\Vert\mu)+\mathbb E_\nu C(p).
\]
Let
\[
A=\mathbb E_\mu e^{-C(p)}
 =\mathbb E_\mu\sqrt{1-p^2}>0,\qquad
\frac{d\nu_*}{d\mu}=\frac{e^{-C(p)}}A.
\]
The exact Gibbs identity is
\[
D(\nu\Vert\mu)+\mathbb E_\nu C
=D(\nu\Vert\nu_*)-\log A.
\]
Thus the minimum is \(-\log A\). The entire change-of-skeleton cost is
included; the post-tilt cost is integrated under the tilted law.

The sign data-processing consequence is correct:
\[
-\tfrac12\log(1-b_n^2)\le-\log A
\quad\Longrightarrow\quad |b_n|\le\sqrt{1-A^2}.
\]
Equivalently, \((b_n,A)\) is the average of unit-circle vectors
\((p,\sqrt{1-p^2})\), hence lies in the unit disk.

This optimizer still requires parity fairing separately on each retained
reference skeleton. It need not exploit opposite-sign cancellation
between skeletons and is not claimed globally optimal without that
constraint. It can nevertheless tolerate rare very expensive fibers
which made the un-tilted average \(\mathbb E C\) divergent.

The root's interval-affinity combination may be integrated as a
corollary: a pointwise true-law upper certificate \(C\le U\) yields
\(A\ge\mathbb E_\mu e^{-U}\). The expectation remains under the actual
skeleton. This does not supply an actual Wilson bound on that expectation
and is not a fresh cycle in this review.

## R9: detailed spectral and entropy constant audit — PASS

### R9.a Actual source energy and smoothing

Let \(\|h\|_{L^2(\pi)}=1\), \(h=|f|\ge0\), and
\(d=1-\langle h,Rh\rangle\). Symmetry and substochasticity of the
nonnegative kernel R give
\[
d=\tfrac12\iint r(x,y)(h(x)-h(y))^2\,d\pi(x)d\pi(y)
  +\int k(x)h(x)^2\,d\pi(x).
\]
Thus \(\int kh^2\le d\). Since \(h\ge0\) and \(r\le q\),
\(\langle h,(I-Q)h\rangle\le d\).

The PSD contraction assumption on Q gives spectrum in [0,1]. For every
such scalar lambda and integer \(m\ge1\),
\[
(1-\lambda^m)^2\le1-\lambda^m\le m(1-\lambda),\qquad
1-\lambda^{2m}\le2m(1-\lambda).
\]
Consequently, for \(g=Q^m h\),
\[
\|g-h\|_2^2\le md,\qquad
Z:=\|g\|_2^2\ge1-2md.
\]
These inequalities justify both smoothing constants in the draft.
For \(d\le1/(4m)\), \(Z\ge1/2\), so the density
\(\rho=g^2/Z\) is well defined.

### R9.b Gibbs and killing

Under the actual assumptions
\[
\operatorname{Ent}_\pi(\rho)\le C_*,
\qquad \mathbb E_\pi e^{tD_x}\le M_*,
\qquad k(x)\ge\tfrac12e^{-2D_x},
\]
the entropy variational inequality gives
\[
\mathbb E_{\rho\pi}D_x\le
K_*:=\frac{C_*+\log M_*}{t}.
\]
Jensen therefore gives
\[
\|\sqrt{k}g\|_2^2
\ge\tfrac12 Z\,
e^{-2\mathbb E_{\rho\pi}D_x}
\ge\tfrac14 e^{-2K_*}.
\]
On the other hand, \(0\le k\le1\) and the triangle inequality give
\[
\|\sqrt{k}g\|_2
\le\|\sqrt{k}h\|_2+\|g-h\|_2
\le(1+\sqrt m)\sqrt d.
\]
Hence
\[
d\ge\frac{e^{-2K_*}}{4(1+\sqrt m)^2}
\]
in the small-d branch. In the other branch \(d>1/(4m)\).
Taking the minimum proves the stated universal lower bound on d.

For each odd source,
\[
|\langle f,Sf\rangle|
\le\langle|f|,R|f|\rangle=1-d.
\]
The self-adjoint operator norm is therefore bounded by the same gap.
The proof does not require R to be PSD; that is needed only for Q's
spectral smoothing. If the hypotheses hold only for \(d\le d_*\),
the additional minimum with \(d_*\) is the correct case split.

### R9.c The L2-to-Lp entropy constant

Let \(p>2\), \(\|Q^m\|_{2\to p}\le B_p\) on the relevant invariant
physical even subspace. Then \(\|g\|_p\le B_p\). Write \(r=p/2>1\).
Jensen against the normalized probability \(\rho\,d\pi\) yields
\[
\begin{aligned}
\operatorname{Ent}_\pi(\rho)
&\le\frac1{r-1}\log\int\rho^r\,d\pi\\
&=\frac p{p-2}\log\frac{\|g\|_p^2}{Z}\\
&\le\frac p{p-2}\log(2B_p^2).
\end{aligned}
\]
The factor \(p/(p-2)\), the square on B_p, and the factor 2 are all
correct. Using an unnormalized g^2 in this step would lose the factor Z;
the draft includes it.

### R9.d Scope of the alternative interface

R9 is a legitimate alternative to EB3's thermal-row/heat-trace route,
not an accidental replacement of its probability law. Its new inputs
are an actual stationary exponential moment of D_x and a uniform
entropy bound for the Q^m-smoothed density of **every relevant near-
surviving physical source**. Typical sources, typical endpoints, a mean
D_x, or an ordinary Wilson histogram do not suffice.

In particular, the local PE1–PE3 thermal-row mean entropy bound cannot
be inserted into R9 as the required stationary exponential moment.
The two routes have different paid source-control hypotheses.
The actual Perron law, Q, row killing and static-background conventions
must be kept matched.

Gauge-orbit averaging is valid under actual gauge invariance:
averaging \(k\ge\tfrac12e^{-2D}\), followed by Jensen, retains the lower
bound with the averaged D. Convexity of \(e^{tD}\) preserves the
exponential-moment upper bound after orbit averaging.

No even spectral gap or uniform heat trace is assumed in this argument.
Neither that fact nor the finite diagnostics establishes the required
uniform smoothing or exponential moment for physical Wilson measures.
The conclusion addresses the specified odd sector, not all centered
physical states.

## Selected executable replay and provenance

The source scalar/etd09_checks.py was read from the reviewed commit.
Its bytes match the claimed SHA-256:
3ed2f90338311720b2f7bf454a826129aca724ab999674c9539cd051bedd21ae.
Its Git blob is:
45c0e6e6ea61e9370dfd409cc2b9f9f307cb6d21.

The unmodified module's functions r123, r8 and r9 were executed:
- R1, R2, R3: 256 controls each;
- R8: 128 normalized-affinity controls, with floating KL diagnostics;
- R9: 64 finite-dimensional floating operator diagnostics.

All passed. Because other functions were not executed, the shared RNG
consumption differs from the original full-script run. This is a
selected independent replay, not a claim of full byte-identical stdout
reproduction. R9's finite examples use uniform finite-state entropy
bounds; they do not test or prove a uniform Wilson smoothing constant.
The analytical proof above is the basis for the general conclusion.

Details are in CONCURRENT-ETD09-ENTROPY-REPLAY.json. No repository files
were edited and no external model session or Lean verification was
invoked by this review.
