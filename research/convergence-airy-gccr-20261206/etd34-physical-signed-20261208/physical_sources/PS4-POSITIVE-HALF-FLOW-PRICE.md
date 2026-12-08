# ETD34-PS4 — Original-Wilson finite-flow locality and the positive-half source price

**Status:** PROVED-DRAFT. This is an actual finite four-dimensional SU(2) Wilson-law source bound. It is uniform in volume, uses no Gibbs sampling or independent-link replacement, and explicitly fails to supply the desired fixed-physical-flow refinement estimate.

**Novelty correction and trigger.** The negative Maxwell reflection test in the companion `PS4-FLOW-REFLECTION-GUARD.md` was already obtained in ETD16 and counts zero. The new obstruction is the unpaid quantitative repair: projecting a temporally flowed source into the original positive-time algebra changes the source and its physical Gram. We recorded that obstruction before retrieving the classical flow locality proof. The result below provides a geometric Poisson-tail price, then exposes the additional physical reflection-Gram denominator rather than replacing it by an ordinary variance.

**Primary mechanism actually read.** H. Raz and R. Sims, *Lieb–Robinson bounds for classical anharmonic lattice systems*, [arXiv:0902.0025v1](https://arxiv.org/pdf/0902.0025v1), §3 equations (3.23)–(3.30) and §5 Lemma 16, equations (5.19)–(5.28): differentiate the flow, dominate the variation by a nonnegative interaction matrix, and iterate to obtain factorially weighted interaction paths. Their system is Hamiltonian oscillator dynamics. We import no theorem for that law; the compact-group gradient-flow estimate and its constants are proved directly below. Lüscher's [arXiv:0907.5491v3](https://arxiv.org/pdf/0907.5491v3), §3, supplies the already verified finite smooth-flow setting.

## 1. Exact law, reflection, and geometry

Let \(\mu\) be the original finite four-dimensional periodic isotropic Wilson measure, coupling \(\beta>0\), probability Haar, with fixed static spatial central twist and untwisted physical time. Choose a usual admissible time reflection \(\theta\) and its original positive-time link algebra \(\mathcal F_+\). The spatial twist is independent of time and reflection invariant. Thus the standard physical Wilson reflection form is positive on \(\mathcal F_+\). Include reflection-plane links according to that standard algebra; define the distance below using exactly the chosen included link set \(E_+\).

All expectations and conditional expectations below use this same \(\mu\), including its partition function, twist, boundary, and exterior weights. No product law appears. The reflection operator \(Jf=f\circ\theta\) is a self-adjoint unitary on \(L^2(\mu)\), and reflection positivity says

\[
\langle f,Jf\rangle_\mu\ge0\qquad(f\in L^2(\mathcal F_+,\mu)).
\tag{PS4R.1}
\]

Use unit-round \(S^3\) metrics on every SU(2) link and the dimensionless gradient flow

\[
\dot U=-\nabla\mathcal E(U),\qquad
\mathcal E(U)=\sum_{p\text{ in 4D}}(1-w_p(U)),\quad
w_p=\eta_p\tfrac12\operatorname{ReTr}U_p.
\tag{PS4R.2}
\]

The convention absorbs any usual overall coupling normalization into flow time \(\tau\). Every link is in six original plaquettes. Two distinct links are adjacent in the interaction graph if they share one original plaquette. Let \(d(e,D)\) be the resulting graph distance to a set of links \(D\), including periodic wraparound. Define the nonnegative symmetric matrix

\[
\mathsf N_{ef}=\#\{p:e,f\in p\}.
\tag{PS4R.3}
\]

In particular \(\mathsf N_{ee}=6\) and \(\sum_f\mathsf N_{ef}=24\). All lattice periods are at least four, so every plaquette has four distinct links. Bounds with \(\le6\) and \(\le24\) also hold for suitable finite free boundaries.

## 2. A deterministic influence bound for the actual continuous SU(2) flow

**Theorem PS4R.1.** Write \(D_f\Phi_\tau(U)_e\) for the differential from the initial tangent at link \(f\) to the evolved tangent at link \(e\). Then, for \(\tau\ge0\),

\[
\boxed{\sup_U\|D_f\Phi_\tau(U)_e\|_{\rm op}
\le(e^{\tau\mathsf N})_{ef}.}
\tag{PS4R.4}
\]

Consequently, if \(d(e,D)\ge d\ge1\),

\[
\sum_{f\in D}\sup_U\|D_f\Phi_\tau(U)_e\|_{\rm op}
\le\mathcal T_d(24\tau),\qquad
\mathcal T_d(x)=\sum_{n=d}^\infty\frac{x^n}{n!}
=e^x\Pr\{\operatorname{Pois}(x)\ge d\}.
\tag{PS4R.5}
\]

**Proof.** For one signed plaquette term, the diagonal Hessian block at a link is multiplication by the signed normalized trace on the tangent space, hence has norm at most one. Every mixed block between two distinct links has norm at most one: evaluate its bilinear form by differentiating the quaternion product once in each link; unit quaternion multiplication and quaternion conjugation preserve norms. A mixed block is zero when the two links do not share that plaquette. Thus

\[
\|\operatorname{Hess}_{ef}\mathcal E(U)\|_{\rm op}
\le\mathsf N_{ef}
\]

uniformly over every original field and central background. Trivialize each evolving link tangent by parallel transport along its own flow trajectory. The block differential \(Y_{ef}(\tau)\) then obeys the integral variation equation with coefficient blocks bounded by \(\mathsf N\) and initial value \(Y_{ef}(0)=\delta_{ef}I\). Iterating this Volterra equation gives terms bounded by
\(\tau^n(\mathsf N^n)_{ef}/n!\). A row-sum Grönwall bound \(e^{24\tau}\) controls the remainder, which tends to zero. This proves (PS4R.4).

Every nonzero term \((\mathsf N^n)_{ef}\) describes a sequence of at most \(n\) interaction-graph steps; the diagonal allows staying put. If \(f\in D\) and \(n<d\), the term vanishes. The full row sum of \(\mathsf N^n\) is \(24^n\), yielding (PS4R.5). No configurations or path weights were sampled. ∎

The order of supremum and sum in (PS4R.5) is justified by the pointwise matrix entry bound in (PS4R.4); it is not an unsupported bound on a typical field.

## 3. An admitted positive-time source with a paid original-law error

Let \(O\) be a differentiable observable depending on links in \(S\subset E_+\), with

\[
L_e=\sup_U\|\nabla_eO(U)\|,\qquad
L_S=\sum_{e\in S}L_e<\infty,\qquad
d(S,E\setminus E_+)\ge d\ge1.
\]

Put \(F=O\circ\Phi_\tau\) and define the **actual** conditional projection

\[
F_+=\mathbb E_\mu[F\mid\mathcal F_+].
\tag{PS4R.6}
\]

This definition does not assert that the conditional integral is computationally easy. It retains every Wilson factor. It avoids breaking gauge invariance by freezing arbitrary exterior links to a coordinate-dependent value.

**Theorem PS4R.2.** With

\[
\boxed{\Delta=\pi L_S\mathcal T_d(24\tau),}
\tag{PS4R.7}
\]

one has

\[
\|F-F_+\|_{L^\infty(\mu)}\le\Delta,
\quad\|F-F_+\|_{L^2(\mu)}\le\Delta,
\quad \mathbb E_\mu F_+=\mathbb E_\mu F.
\tag{PS4R.8}
\]

Local gauge invariance is preserved. Every compatible global electric center character is preserved as well.

**Proof.** Two original configurations agreeing on \(E_+\) can be joined by a product geodesic changing only the exterior links, with each exterior link traversing length at most \(\pi\) on unit \(S^3\). Along that path, the chain rule and (PS4R.4) bound the difference of the flowed observable by

\[
\pi\sum_{e\in S}L_e\sum_{f\notin E_+}(e^{\tau\mathsf N})_{ef}
\le\pi L_S\mathcal T_d(24\tau).
\]

Thus the conditional oscillation of \(F\) at every retained positive-half field is at most \(\Delta\), also for complex observables by the triangle inequality. Averaging over the true conditional law proves (PS4R.8). The gauge group preserves \(\mu\), preserves \(\mathcal F_+\) as a sigma algebra, and commutes with the flow. Its unitary action therefore commutes with the conditional orthogonal projection. The same reasoning holds for a global center symmetry applied on all time slices, which preserves the action and the positive-half link algebra. Hence the projection preserves the original physical character. ∎

## 4. The physical reflection Gram still has to be paid

Let \(f=F-\mathbb E_\mu F\), \(g=F_+-\mathbb E_\mu F\), \(v=\|f\|_2\), and \(\varepsilon=\|f-g\|_2\le\Delta\). Conditional orthogonality gives the exact ordinary variance identity

\[
\|g\|_2^2=v^2-\varepsilon^2.
\tag{PS4R.9}
\]

Reflection positivity supplies \(q_+=\langle g,Jg\rangle\ge0\), and unitarity of \(J\) gives

\[
\boxed{|\langle f,Jf\rangle-q_+|
\le\varepsilon(v+\|g\|_2)\le2\Delta v.}
\tag{PS4R.10}
\]

**Crucial restriction:** \(q_+\), not \(\|g\|_2^2\), is the reconstructed physical state norm. It can vanish even when the ordinary variance is large. Equation (PS4R.9) gives no lower bound on it. If an independently certified \(q_+\ge\gamma v^2>0\) is available, then the relative reflection-form error is at most \(2\Delta/(\gamma v)\). The true source norm has not disappeared.

For a finite synthesis \(\mathscr F:c\mapsto\sum_i c_i f_i\), let

\[
G_0=\mathscr F^*\mathscr F,\quad
\mathscr F_+=\mathbb E[\mathscr F\mid\mathcal F_+],\quad
C_+=\mathscr F_+^*J\mathscr F_+\succeq0,
\quad C=\mathscr F^*J\mathscr F.
\]

If the deterministic bound proves
\((\mathscr F-\mathscr F_+)^*(\mathscr F-\mathscr F_+)\preceq\vartheta^2G_0\), then

\[
\boxed{-2\vartheta G_0\preceq C-C_+\preceq2\vartheta G_0.}
\tag{PS4R.11}
\]

One explicit sufficient source budget is
\(\sum_i|c_i|L_{S,i}\le L\sqrt{c^*G_0c}\) for every coefficient vector and common distance \(d\), in which case \(\vartheta=\pi L\mathcal T_d(24\tau)\). This is a restriction on the actual source family. To obtain a relative physical Gram bound one still needs \(C_+\succeq\gamma G_0\) on its nonnull admitted coefficient space, which converts (PS4R.11) to relative error \(2\vartheta/\gamma\). All finite linear interferences, centering and sector characters remain present.

## 5. Explicit collar scale and its continuum failure

For integer \(d\ge x>0\), the elementary Poisson Chernoff bound gives

\[
\mathcal T_d(x)\le\left(\frac{ex}{d}\right)^d.
\tag{PS4R.12}
\]

In particular a sufficient finite-lattice collar is

\[
d\ge48e\tau,\qquad
d\ge\log_2(\pi L_S/\epsilon)
\quad\Longrightarrow\quad\Delta\le\epsilon,
\tag{PS4R.13}
\]

with the second condition vacuous if its right side is negative. This is a volume-independent, original-action bound. To obtain relative physical accuracy, replace \(\epsilon\) by the requested fraction of the actual physical source norm in §4.

At fixed positive physical flow time \(s\), \(\tau=s/a^2\). At a fixed physical distance \(T\) from the reflection boundary, \(d\) is only of order \(T/a\). Hence \(d/(24\tau)\to0\); the explicit tail \(\mathcal T_d(24\tau)\) grows and cannot make the displayed source error small. The sufficient collar (PS4R.13) instead has physical width of order \(s/a\), which diverges. This is a failure of this worst-case interaction-path certificate, **not** a lower bound on the true localization error or a no-go for four-dimensional flow.

The next missing estimate is consequently sharper than ordinary finite-range locality: a diffusive, actual-law influence bound together with a lower bound for the normalized positive-half physical source Gram. Spatial-only flow in PS5 avoids the temporal-support price altogether, but keeps its own source coverage and approximation costs.

## 6. Event accounting

This is the fifth substantive return in this stream when combined with PS1, PS2, PS3 and PS5: an actual original-law localization/projection theorem with explicit \(24\), \(\pi\), factorial tail, physical-Gram error and refinement failure. The inherited ETD16 reflection counterexample, its companion regression replay, all same-team reviews and all executable tests count zero. No physical mass gap, generic temporal-flow spectral positivity, external model review, Lean run, or interacting Wilson sampling is claimed.
