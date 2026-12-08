# ETD30 A4–A5 — large conjugacy angles and the surviving Gram coupling

Date: 2026-12-08. These are two continuations of the obstacles exposed in
[ANGLE-PAIRING.md](ANGLE-PAIRING.md), not additional counts for its proof
review. Status: **PROVED-DRAFT** for the finite conditional statements;
actual four-dimensional Wilson occupation and orbital-dependence bounds
remain **OPEN**. No interacting Wilson sampler or formal proof is used.

## 1. A4: an angle admission class with exact capacity 1/3

The reflection condition on the input weight in A1 is sufficient, but
the actual Wilson holonomy distribution need not possess that symmetry.
This attack asks whether a whole geometric range of conjugacy classes
can provide a strictly contracting positive component without balancing
the two angles against each other.

Write `Re U = Tr(U)/2`, and use probability Haar measure throughout. Let
\(P\) be uniform on one conjugacy class, let \(Q,R\) be independent Haar
conditional on \(P\), and set
\[
 W=[P,Q][P,R],\qquad x=\operatorname{Re}(P^2),\qquad
 \theta=\arccos x\in[0,\pi].
\]
It suffices that the two conjugacy images in the W3 admission condition
are independent and uniform. Full conditional independence of \(Q,R\)
is stronger than necessary. Uniformity of the axis of \(P\) is needed
here for a statement about all terminal functions, as A3 demonstrates.

For a central output probability measure \(\mu_x\), define its center
capacity as the supremum of
\[
 |b_F|=\left|
 \frac{\int F(U)d\mu_x(U)-\int F(-U)d\mu_x(U)}
      {\int F(U)d\mu_x(U)+\int F(-U)d\mu_x(U)}\right|
 \tag{O1}
\]
over nonnegative measurable \(F\) with finite, positive denominator.
The function \(F\) need not be central.

**Theorem A4.** The exact capacity is
\[
 \boxed{q(x)=
 \begin{cases}
 1,&0<x\le1,\\
 0,&x=0,\\
 1/3,&-1<x<0,\\
 0,&x=-1.
 \end{cases}} \tag{O2}
\]
In particular, every central mixture of input conjugacy classes with
\(x\in[-1,0]\) has output capacity at most \(1/3\). No reflection
symmetry of its mixing weights and no Haar law for \(P\) is required.

### 1.1 Full proof from orbital convolution

Jewett's SU(2) conjugacy convolution [J], §15.4C–E, gives a positive
scalar integral, not just a character expansion. Put
\(V=QP^{-1}Q^{-1}\), \(V'=RP^{-1}R^{-1}\). Then
\[
 W=P^2M,\qquad M=(P^{-1}VP)V'.
\]
Conditional on \(P\), the real part \(z=\operatorname{Re}M\) is uniform
on \([x,1]\), and its conjugacy axis is uniform. Thus with an independent
uniform \(v\in[-1,1]\),
\[
 c=\operatorname{Re}W=xz-\sqrt{1-x^2}\sqrt{1-z^2}\,v. \tag{O3}
\]
Integrating the resulting interval density, or solving the corresponding
spherical triangle inequalities, yields for \(-1<x<1\),
\[
 f_x(c)=\frac{L_\theta(\phi)}{2(1-x)\sqrt{1-x^2}},\quad
 \phi=\arccos c,\quad
 L_\theta(\phi)=
 [\min\{\theta,2\pi-\theta-\phi\}-|\theta-\phi|]_+.
 \tag{O4}
\]
This is a density with respect to \(dc\), not with respect to Haar.
For the ratio at \(U,-U\) the Haar Jacobians are the same, so they cancel.
The centrality of \(\mu_x\) then makes the scalar density comparison a
comparison of the full measures on SU(2).

If \(0<\theta<\pi/2\), the output angle has support
\(0\le\phi\le2\theta<\pi\). A small enough neighborhood of \(I\)
has positive mass while its antipode has zero mass. Its indicator in
(O1) attains one. The endpoint \(x=1\) gives the point mass at \(I\),
again with capacity one.

For \(\pi/2<\theta<\pi\), put \(d=\pi-\theta\in(0,\pi/2)\).
It suffices to consider \(0\le\phi\le\pi/2\). Directly from (O4),
\[
 L_\theta(\phi)=\min\{\phi,2d\},\qquad
 L_\theta(\pi-\phi)=
 \begin{cases}
 \min\{\pi-2d+\phi,2\phi\},&0\le\phi\le d,\\
 \min\{\pi-\phi,2d\},&d\le\phi\le\pi/2.
 \end{cases} \tag{O5}
\]
If \(\phi\le d\), the first quantity is \(\phi\) and the second lies
between \(\phi\) and \(2\phi\). If \(\phi\ge d\), use
\(\pi-\phi\ge\phi\), and, when \(\phi\le2d\), use
\(2d\le2\phi\). This proves in all cases
\[
 L_\theta(\phi)\le L_\theta(\pi-\phi)
                    \le2L_\theta(\phi). \tag{O6}
\]
Consequently the density ratio lies in \([1/2,2]\), and its odd/even
ratio is at most \(1/3\). For
\(0<\phi<\min\{d,\pi-2d\}\), the second length is exactly twice the
first. This interval has positive length. A terminal supported in the
corresponding neighborhood attains \(-1/3\), proving sharpness.

At \(\theta=\pi/2\), (O4) reduces to a multiple of
\(\min\{\phi,\pi-\phi\}\), which is center even. At \(x=-1\),
\(P^2=-I\), and the product of two independent uniform purely imaginary
unit quaternions has real part uniform on \([-1,1]\). The law is central
and center even. This proves both exceptional zero values. Mixtures
preserve the measure inequality \(|\mu-\mu\circ(-1)|\le
(\mu+\mu\circ(-1))/3\). This completes the proof.

The discontinuities in (O2) concern a supremum over *all* terminal
functions, which may concentrate on smaller neighborhoods as \(x\)
approaches an exceptional value. They do not contradict weak continuity
of \(\mu_x\). The finite-source statements in WORD-CONTINUATION.md
retain precisely this distinction.

### 1.2 Actual positive-component interpretation

Suppose an actual two-sector kernel admits a positive subkernel whose
word pushforward has the admission in A4, including its full conditional
axis law and source dependence. Let \(\alpha\) be that component's
fraction of the **actual sum of the two source-weighted sector masses**.
The remainder has capacity at most one, hence
\[
 \boxed{|b|\le1-\frac23\alpha.} \tag{O7}
\]
This follows by splitting the signed numerator and denominator into the
two positive components; it uses no independence of blocks. It does not
replace \(\alpha\) by the probability of \(x<0\) under a reference Haar
law, or even by a one-variable actual marginal if the orbital admission
does not hold. Establishing a positive source-compatible component with
useful actual mass is still a nonperturbative Wilson problem.

For U(1), every commutator is the identity, so the analogous word has
capacity one. The positive statement (O2) uses the two-dimensional
conjugacy orbits of SU(2). This distinguishes this algebraic mechanism
from the raw-gauge-lock phenomenon of ETD27; it does not establish
non-Abelian confinement by itself.

## 2. A5: a gauge-invariant Gram interaction can remove the reserve

The next failed inference is now explicit: having a large conjugacy
angle and uniform one-orbit marginals does **not** supply the joint
orbital admission in A4. The following continuous positive kernel pays
for the surviving dependence with a single physical Gram parameter.

First take a fixed purely imaginary \(P\), so \(P^2=-I\). Define
\[
 V=QP^{-1}Q^{-1},\quad V'=RP^{-1}R^{-1},\quad
 P^{-1}VP=\mathbf n,\quad V'=\mathbf m,
 \qquad \mathbf n,\mathbf m\in S^2\subset\operatorname{Im}\mathbb H.
\]
The transport by \(P^{-1}\) is essential: using the untransported axis
of \(V\) changes the Gram product. Under independent Haar \(Q,R\),
these transported axes are independent uniform points of \(S^2\), and
\[
 W=-\mathbf n\mathbf m,\qquad c=\operatorname{Re}W=\mathbf n\cdot\mathbf m.
 \tag{O8}
\]
Introduce the normalized strictly positive density relative to Haar
\(dQdR\)
\[
 H_\kappa(P,Q,R)=\frac{e^{\kappa\mathbf n\cdot\mathbf m}}
                      {M(\kappa)},\qquad
 M(t)=\frac{\sinh t}{t},\quad M(0)=1. \tag{O9}
\]
The exact sphere integral in Fisher [F], §1.1, gives the denominator.
For each fixed \(Q\), integration over \(R\) yields one, and conversely.
Thus **both full conditional marginals of \(Q,R\) remain Haar**, not
only their axis marginals. The density is unchanged by simultaneous
conjugation and its variable \(\mathbf n\cdot\mathbf m\) is a relative
Gram invariant. There is no comparison of unrelated raw gauge frames.

The output law remains central even for this fixed \(P\): after the
transport the pair of axes has a simultaneously rotation-invariant law,
and \(W=-\mathbf n\mathbf m\). Its scalar density is exactly
\[
 f_\kappa(c)=\frac{e^{\kappa c}}{2M(\kappa)},\quad -1<c<1. \tag{O10}
\]
Therefore
\[
 \boxed{q_\kappa=\tanh|\kappa|,\qquad
 \mathbb E_\kappa c=\coth\kappa-\frac1\kappa,} \tag{O11}
\]
with the expectation zero at \(\kappa=0\). The first identity follows
from \(f_\kappa(c)/f_\kappa(-c)=e^{2\kappa c}\), with terminal
concentration near an endpoint proving sharpness. For the common
terminal \(F_t(U)=e^{t\operatorname{Re}U}\),
\[
 b_t=\frac{M(\kappa+t)-M(\kappa-t)}
           {M(\kappa+t)+M(\kappa-t)}
       \longrightarrow\tanh\kappa\quad(t\to\infty). \tag{O12}
\]
Already the common strictly positive bounded terminal
\(F(U)=1+\lambda\operatorname{Re}U\), \(|\lambda|<1\), gives
\[
 b_F=\lambda(\coth\kappa-1/\kappa). \tag{O13}
\]
For example, at \(\lambda=1/2,\kappa=8\) this fixed-class value is about
\(0.4375001>1/3\), despite the ideal angle and unchanged one-orbit
marginals. The action \(\kappa c\) is equivalently
\(-\kappa(1-\mathbf n\cdot\mathbf m)\) plus a common constant. It is
exactly a relative Gram interaction of the type that remains after
radial factors have been removed.

### 2.1 A smooth strictly positive law on the whole SU(2)^3

The fixed-conjugacy example is a conditional model. It also has a
regularized version with positive smooth density relative to full
Haar measure, so the obstruction does not require a singular measure.
Let \(r=\operatorname{Re}P\), \(s^2=1-r^2\), and
\[
 a_\sigma(P)=\frac{e^{-\sigma r^2}}{\int e^{-\sigma(\operatorname{Re}H)^2}dH},
 \qquad
 \mathcal H_{\sigma,\kappa}(P,Q,R)
 =a_\sigma(P)
   \frac{\exp[\kappa\operatorname{Im}(P^{-1}VP)\cdot
                         \operatorname{Im}V']}{M(\kappa s^2)}.
 \tag{O14}
\]
All quantities in (O14) are smooth, including at \(P=\pm I\), and its
density is strictly positive for every finite \(\sigma,\kappa\).
For each fixed \(P\) the orbital coefficient is \(\kappa s^2\), so
integration of either \(Q\) or \(R\) still gives one. The marginal of
\(P\) is precisely \(a_\sigma\), and the conditional individual laws
of \(Q,R\) are exactly Haar. The entire joint law is invariant under
simultaneous conjugation.

Write \(\mathcal L(t)=\coth t-1/t\), continuously extended at zero.
Isotropy of the coupled axes gives the exact conditional matrix mean
\[
 \mathbb E[W\mid P]
 =\big[r^2-s^2\mathcal L(\kappa s^2)\big]P^2. \tag{O15}
\]
Indeed the mean of the product of the two transported conjugacy images
is the displayed real scalar: the linear vector and cross-product
means vanish. Consequently
\[
 \mathbb E\operatorname{Re}W
 =\mathbb E_{a_\sigma}\!
 \left[(2r^2-1)
       \{r^2-(1-r^2)\mathcal L(\kappa(1-r^2))\}\right]. \tag{O16}
\]
As \(\sigma\to\infty\), the \(P\) law concentrates at \(r=0\).
Thus the probability of \(x=2r^2-1<0\) tends to one, while (O16) tends
to \(\mathcal L(\kappa)\). Dominated convergence applies for every fixed
bounded terminal. Taking finite \(\sigma\) sufficiently large already
violates the claimed angle-only \(1/3\) bound with the bounded source
in (O13). By then choosing \(\kappa\) large and \(\lambda<1\) close to
one, the bias can be made arbitrarily close to one with all parameters
finite and the law smooth and positive.

This is a counterexample to a proposed inference about conditional
orbital marginals and angle occupancy. It is not identified with the
effective four-dimensional Wilson kernel. Determining the coefficient
and the more general nonfactorizing Gram interactions of that actual
kernel remains the task. The construction shows why those interactions
cannot be deleted after establishing a favorable conjugacy angle.

## 3. Primary-source reading and evidence

- **[J]** R. I. Jewett, *Spaces with an Abstract Convolution of Measures*,
  Advances in Mathematics 18 (1975), 1–101, DOI
  [10.1016/0001-8708(75)90002-X](https://doi.org/10.1016/0001-8708(75)90002-X).
  Reused A1's primary card and re-opened §15.4C–E plus its proof. The
  uniform interval convolution, not a statement about general Wilson
  laws, is the transferred mechanism. The support/ratio classification
  (O2) is proved above.
- **[F]** R. A. Fisher, *Dispersion on a sphere*, Proceedings of the Royal
  Society A 217 (1953), 295–305, DOI
  [10.1098/rspa.1953.0064](https://doi.org/10.1098/rspa.1953.0064).
  Read the original PDF pp. 295–297, §§1.1 and 2.1: exponential sphere
  density, normalization, and the hyperbolic-cotangent moment mechanism.
  [Original-paper scan](https://palaeo.spb.ru/pmlibrary/pmpapers/fisher_1953.pdf).
  The transported quaternion construction and the smooth actual-joint-law
  countermodel are new deductions here, not claims made by that paper.
- M. E. Fisher's 1964 Heisenberg-chain article was located but only its
  abstract was accessible. It is not counted as a proof read. Hare–He's
  orbital-measure paper was inspected for the distinction between group
  conjugacy and symmetric-space double cosets; its general regularity
  theorem is not needed or transplanted to (O2).

`angle_occupation_checks.py` checks rational piecewise lengths, continuous
normalization and terminal integrals, transported quaternion identities,
and the finite-parameter version (O16). It is a diagnostic supplement to
the proofs, not an interval certificate or a Wilson Gibbs simulation.
