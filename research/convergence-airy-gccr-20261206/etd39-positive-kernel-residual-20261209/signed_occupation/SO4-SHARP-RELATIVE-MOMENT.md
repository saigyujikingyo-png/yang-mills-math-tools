# SO4 — The four-anchor relative p=3/2 threshold is real

2026-12-09; **PROVED-DRAFT**. This is a sharpness obstruction for the
SO3 relative optimized frame, not a physical gap obstruction.

Late concurrent comparison: GI1's one-copy four-holonomy divergence starts
at `p=3`. The relative optimized observable here has three additional
alignment parameters and its generic zero set has codimension three.
The two thresholds concern different actual observables. No novelty is
claimed for the inherited positive-density or private-link arguments.

SO3 proves finite inverse moments for p<3/2. A net upper bound alone does
not show that this threshold is necessary. We now construct an explicit
regular degeneracy manifold and pay its actual positive-law neighborhood.

## 1. A nine-dimensional zero family

Work in local SO3 coordinates; SU2 is a local double cover with a smooth
strictly positive Haar Jacobian, so the local dimension/integrability is
unchanged. Fix four `b_i in SO3`. For `n in S2`, `O in SO3` and four
angles `theta_i`, define

\[
 a_i=R_n(\theta_i)O b_iO^T.
 \tag{SO4.1}
\]

Then `a_i O b_i^-1 O^T=R_n(theta_i)` fixes n. Hence Lambda(a,b)=0
on the image of this nine-parameter map. The count 2+3+4=9 is not by
itself enough: it remains to prove the image has rank nine somewhere.

Use the concrete basepoint `n=e3`, `O=I`, all `theta_i=pi`, and

\[
 b_1=I,\quad b_2=\operatorname{diag}(1,-1,-1),\quad
 b_3=\operatorname{diag}(-1,1,-1),\quad
 b_4=\begin{pmatrix}1&0&0\\0&0&-1\\0&1&0\end{pmatrix}.
\]

Put `R=diag(-1,-1,1)`. Parameterize the axis by a conjugating infinitesimal
rotation `v in span(e1,e2)`, and O by `h in R3`. In left-trivialized
tangent coordinates the i-th three-vector is

\[
 (I-R)v+R(I-b_i)h+e_3\,d\theta_i.
 \tag{SO4.2}
\]

The resulting integer 12-by-9 matrix has rank nine. Its rows numbered
`(0,1,2,4,5,6,8,10,11)` give a 9-by-9 minor of determinant **16**.
`check.py` constructs this matrix and verifies the minor with exact
rational elimination. The independent column interpretation is also
transparent: b1 fixes the two axis columns; b2 and b3 detect h2,h1;
b4 supplies h3; the four angle columns have separate third coordinates.

The nonzero minor persists in an open neighborhood of the b tuple.
The inverse function theorem, applied to these nine output coordinates,
makes a sufficiently small portion of the image an embedded
nine-dimensional graph in a twelve-dimensional chart.

## 2. A local tube gives the divergent integral

Choose local coordinates `(s,z) in R9×R3` around a compact small part of
that graph, with the graph given by z=0. The Haar density and chart
Jacobian are bounded above and below by positive constants. For every
point on the graph use its defining `(O(s),n(s))` as a trial alignment at
nearby `(s,z)`. Smoothness of the four residuals and their exact zero on
the graph yield

\[
 \Lambda(s,z)\le C|z|^2.
 \tag{SO4.3}
\]

This upper bound is enough; no unproved transverse Hessian lower bound
is needed. For any measure having a positive continuous density there,

\[
 \int\Lambda^{-p}\,d\mu
 \ge c\int_{|z|<\epsilon}|z|^{-2p}\,dz
 =c'\int_0^\epsilon r^{2-2p}dr
 =\infty\quad\text{when }p\ge3/2.
 \tag{SO4.4}
\]

Equivalently a fixed small tube has probability at least `c t^(3/2)`
inside `{Lambda<=t}`. Combined with SO3 this identifies the local power
and proves that its inverse-moment endpoint is not just a net artifact.

## 3. Actual Wilson admission

At every finite beta and finite original lattice, the full Wilson bridge
density is strictly positive and smooth in each original link. The private
holonomy maps of SO1 are Haar-preserving local bijections. Thus, fixing
the actual exterior and any second-replica b tuple in the open
neighborhood above, the first-replica conditional density is positive on
the constructed tube. Formula (SO4.4) applies to that ACTUAL conditional
law, irrespective of the sizes or directions of its finite vMF fields.

The same legal private coordinates in the second replica show that this
open set of b tuples has positive measure under the full positive law.
Tonelli therefore proves divergence of the unweighted actual two-replica
relative moment for p>=3/2. A constant endpoint source retains that
divergence. No positive lower bound uniform in beta is needed to prove
divergence at each beta.

A special physical source could vanish on this degeneracy set. We do NOT
infer divergence for every antisymmetric source or every fixed low-energy
window; establishing such vanishing/interference is a separate problem.
What fails is a source-independent relative p>=3/2 estimate based only
on positivity and four private anchors. The remedy must add redundancy
or use genuine signed/source cancellation. SO5 follows the former route.

## Primary proof read and adaptation

Hermann Weyl, *On the Volume of Tubes*, American Journal of Mathematics
61 (1939), 461–472. Read Section 2, pp.462–464, equations (3)–(8) and
the full derivation of the local normal-coordinate Jacobian. The useful
mechanism is that a regular codimension-c chart has a nonzero volume
Jacobian in c transverse coordinates. We use only this local fact; no
global tube formula or curvature coefficient is asserted for the gauge
quotient. The explicit rank-nine relative-holonomy family and its actual
Wilson positive-density admission are the new return.
