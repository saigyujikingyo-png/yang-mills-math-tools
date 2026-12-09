# SO5 — Logarithmically many actual anchors restore all fixed inverse moments

Late concurrent comparison: GI1 controls a one-copy shared-axis frame;
GI3 places a dense set of spatial anchors to bound a classical connection
Laplacian. This card instead bounds a normalized TWO-replica relative
frame uniformly over every chosen relative root alignment, with
`r=O(log beta)` actual conditional-Haar holonomies in a shrinking patch.
The complete-source bridge adapter is reused with zero separate credit.

2026-12-09; **PROVED-DRAFT**. The new object is a relative frame uniform
over every common alignment, with a patch whose physical diameter tends
to zero. This is a geometric/source input; signed contraction remains OPEN.

## 1. Exact geometry and normalized frame

Take r original spatial plaquettes of orientation (2,3), with bases
`(3i,0,0)`, `i=0,...,r-1`, in a slice with first period greater than
`3r+1` and the other periods at least four. Choose each base direction-2
link as private. Root its holonomy using the direction-1 spine from
`(0,0,0)` to `(3i,0,0)`. These stems avoid all private links. No original
spatial plaquette contains two private links. At one fixed interior time,
no temporal plaquette contains two of them either. Every holonomy is a
Haar-preserving bijection in its own private link after the exterior is
frozen. All stem lengths and original interactions are retained.

This explicit corridor has lattice diameter O(r). Let `a_i,b_i` be its
rooted adjoint holonomies in two replicas. Define

\[
 \Gamma_r(A,B)=\frac1r\min_{O\in SO(3),n\in S^2}
   \sum_{i=1}^r|a_i O b_i^{-1}O^T n-n|^2,
 \qquad \mathcal W_r=\Gamma_r^{-1}.
 \tag{SO5.1}
\]

The independent gauge invariance and post-observation alignment
uniformity are exactly as in SO3. The normalization by r is essential.

## 2. Tensorized lower tail with its factorial retained

Assume beta>=1. Conditional on the actual exterior/latent variables and
the entire second replica, the first-replica private holonomies are
independent vMF variables with field norm <=6 beta. At a FIXED `(O,n)`,
write `X_i=|a_i O b_i^-1 O^T n-n|^2`. SO3's Hopf pushforward bound
shows more than a tail estimate: each X_i has density on [0,4] at most
`(1+3 beta)/4 <= beta`. Indeed under uniform S2, squared chordal
distance to n is uniform on [0,4]. Consequently

\[
 \Pr(\sum_iX_i\le u\mid\text{actual exterior})
 \le\beta^r\frac{u^r}{r!},\qquad u\ge0.
 \tag{SO5.2}
\]

The simplex volume `u^r/r!` is retained. Dropping that factorial would
produce a spurious extra power of r in the inverse-frame scale.

For `Gamma_r<=t`, `0<t<=1`, the residual vector has norm at most
`sqrt(rt)` for some alignment. Use the same intrinsic net as SO3 with
`eta=sqrt(t)/4`. Its residual perturbation in R^(3r) is at most
`4sqrt(r)eta=sqrt(rt)`. At the net point the sum is therefore at most
`4rt`. The net has at most `C0 t^-5/2` points, `C0=7,077,888`.
Use `r!>=(r/e)^r` in (SO5.2). This gives

\[
 \boxed{\Pr(\Gamma_r\le t\mid\text{actual exterior})
 \le\min\{1,C_0(4e\beta)^r t^{r-5/2}\}.}
 \tag{SO5.3}
\]

All constants are uniform in the second replica, frozen exterior,
endpoint data, and directions of the actual fields. The original
unconditioned configurations are not asserted to be independent.

## 3. Every fixed inverse moment at the linear beta scale

Fix p>0. Choose an integer r satisfying

\[
 r\ge 2p+\frac52,
 \qquad C_0(8e\beta)^{5/2}2^{-r}\le1.
 \tag{SO5.4}
\]

For `T=8e beta`, integrate the tail of `mathcal W_r` below and above T.
Writing `alpha=r-5/2`, the exact bound is

\[
 \begin{aligned}
 \mathbb E\mathcal W_r^p
 &\le T^p+\frac{p C_0(4e\beta)^r}{\alpha-p}T^{p-\alpha}\\
 &=T^p\left[1+\frac p{r-5/2-p}
       C_0(8e\beta)^{5/2}2^{-r}\right]
 \le 2(8e\beta)^p.
 \end{aligned}
\]

Thus

\[
 \boxed{\mathbb E[\mathcal W_r^p\mid\text{actual exterior/latent data}]
          \le2(8e\beta)^p.}
 \tag{SO5.5}
\]

For each fixed p, a sufficient choice is

\[
 r=\left\lceil\max\left\{2p+\frac52,
       \log_2 C_0+\frac52\log_2(8e\beta)\right\}\right\rceil.
 \tag{SO5.6}
\]

It is O(log beta), rather than a positive power of beta. Along
`beta=O(log(1/a))`, the corridor has physical diameter
`O(a log log(1/a)) ->0`. The statement presumes the original lattice
periods fit the displayed corridor; this holds eventually on the fixed
positive physical box. We do not replace it by a point or erase its
longer rooted stems.

The same tail also gives actual high-probability occupation:

\[
 \Pr(\Gamma_r<(8e\beta)^{-1})
 \le C_0(8e\beta)^{5/2}2^{-r}.
 \tag{SO5.7}
\]

An extra `log_2(1/epsilon)` anchors makes the failure <=epsilon. Interior
endpoint-source matrix versions hold pointwise by SO1. Several legal
patches can be combined only with their stated noncofacial/exterior
geometry; no independence across unconditioned bands is used.

## 4. Complete physical two-copy source and derivative forms

Under the ACTUAL vacuum Doob pair `pi⊗pi`, SO3's true-row conditioning
admits the same r private links, with the same field bound. Thus for the
entire physical window `1_[0,E](H⊗I+I⊗H)` and its arbitrary vector f,

\[
 \boxed{\int\mathcal W_r^p |f|^2d\pi^2
   \le 2e^{2aE}(8e\beta)^p\|f\|^2.}
 \tag{SO5.8}
\]

It includes the full antisymmetric window and every R1 difference lift,
not a chosen basis or a fixed exterior source. The one-copy inverse used
to admit the window has norm e^(aE); the total-energy restriction prevents
an extra tensor-factor exponent. Source interference stays in the true
quadratic form. No raw coordinate alignment is used.

Using the inherited conditional derivative/threshold mechanism, for p>1,
`Theta=e^(2aE)`, `delta=Theta-1`, and each original link e in either copy,

\[
 \int\mathcal W_r|\nabla_e f|^2d\pi^2
 \le 8e\,\beta^3 p(p-1)^{1/p-1}(2\Theta)^{1/p}
       \delta^{1-1/p}\|f\|^2.
 \tag{SO5.9}
\]

In particular p=2, with r chosen by (SO5.6), yields

\[
 \boxed{\int\mathcal W_r|\nabla_e f|^2d\pi^2
       \le16\sqrt2 e\,\beta^3\sqrt{\Theta\delta}\,\|f\|^2
       =O(\beta^3\sqrt a)\|f\|^2.}
 \tag{SO5.10}
\]

The mixed estimate respects dependence of the derivative on all private
variables. Summing links costs their number. Choosing p to grow with a
requires rechecking its constants and r; the theorem states each fixed p.
The normalization `Gamma_r=sum/r` means an actual flow using all r links
must pay its own r-dependent velocity/divergence and support costs.

## 5. Limits and source mechanism

This repairs the relative alignment geometry and fixed inverse moments.
It does not bind the signed posterior to Gamma_r, construct a phase flip,
prove physical mixing, or bypass SO2's volume support floor for a whole
configuration swap. For U1 holonomies in a common embedded subgroup,
Gamma_r=0 for every r; the continuous SU2 Hopf anti-concentration is
essential. This establishes non-Abelian content of the local relative
frame, not non-Abelian confinement.

Primary proof read: Rudelson and Vershynin, *Small Ball Probabilities for
Linear Images of High-Dimensional Distributions*, author's March 4 2014
version, Section 6, Lemma 6.1 and complete proof, Corollary 6.3 and proof.
The same complete proofs were subsequently read in the locally cached
arXiv:1402.4492v2, pp.10–12, as a zero-credit reproducibility refresh.
The key mechanism is conditional iterative
small-ball integration retaining dimension-dependent factors. Our exact
Hopf-fiber density allows the explicit simplex factorial (SO5.2), without
importing a random-matrix independence hypothesis into the full Wilson
law. Mendelson's small-ball paper was discovery context only and is not
counted as a proof read.
