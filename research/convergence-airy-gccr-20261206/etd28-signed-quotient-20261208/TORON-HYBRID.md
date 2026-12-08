# ETD28-H1: a flat-toron obstruction survives tree gauge and exact star integration

2026-12-08. Base `09a6e00cb4e0a00bf80f17fb86662e703b468a88`.
**PROVED-DRAFT**, finite conditional counterexample. Same-model delegated
analysis; no independent external-model review or Gibbs-sampling claim.

## Statement

Small actual staple Gram defects in each replica do not imply small Gram
defects for hybrids formed by permuting their retained constituent links.
This failure persists after a common spanning-tree gauge convention and
after exact Haar integration of all checkerboard private links. It is not
removed by the residual root conjugations.

The counterexample uses two gauge-inequivalent flat torons. It does not show
that such configurations have a nonvanishing probability under any physical
refinement limit, and it does not establish a probability of long-range
connectivity in the integrated exchange graph.

## Actual periodic configurations and legal private geometry

Use an even transverse four-torus with all periods at least four, and put all
twist bits at zero. Take a spanning tree containing only nonwrap edges; such
a tree exists inside the connected open box obtained by cutting the four
coordinate seams.

Replica 1 has every link equal to `I`. Replica 2 has every direction-0 wrap
link at `x0=N0-1` equal to a fixed pure imaginary unit quaternion `P`, and all
other links equal to `I`. Replica 3 is identical to replica 1. Thus all three
configurations obey the same tree gauge: every tree edge is `I`.

Every plaquette in each replica is exactly `I`: a plaquette touching the
direction-0 seam contains two identical wrap links, whose product with the
other identity links cancels. Nevertheless, replicas 1 and 2 have distinct
direction-0 torus holonomies, respectively `I` and `P`. Their fundamental
half-traces are one and zero. No residual root conjugation can transform one
into the other.

Choose an interior checkerboard private direction-2 seam link `e=(x,2)` with
`x0=N0-1`, `x2=N2-1` and `x0+x1+x3` even. Let `f=(x+hat2,0)` be the retained
direction-0 wrap edge across the seam from it. Both `e` and `f` are non-tree
wrap coordinates. They share exactly one `02` plaquette, so exchanging the
retained coordinate `f` changes precisely one of the six staple vectors of
the integrated star centered at `e`. The private `e` has value `I` in both
original replicas.

## Actual and hybrid star vectors

Before the exchange, the six corrected staple vectors are

\[
(v_{1,j})_{j=1}^6=(I,I,I,I,I,I),\qquad
(v_{2,j})_{j=1}^6=(I,I,I,I,I,I).
\]

Thus the actual vectors themselves, not only their Gram matrices, agree in
the two replicas. Their actual Gram defects are both exactly zero. At isotropic
coupling each star has `L=h=6 beta` and normalized star action `psi=0`.

Exchange only the retained link `f` between replicas 1 and 2. All other
retained links remain fixed. The affected oriented face is
`U0(x) U2(x+hat0) U0(x+hat2)^-1 U2(x)^-1`. Probing its dependence on
`u=U2(x)` gives, up to which entry is listed first,

\[
\widetilde v_1=(P^{-1},I,I,I,I,I),\qquad
\widetilde v_2=(P,I,I,I,I,I).
\]

Since `I dot P=0`, each hybrid has

\[
D_{\rm hybrid}=5,\qquad
h_{\rm hybrid}=\beta\sqrt{26},\qquad L=6\beta.
\]

The corresponding exact integrated relative action is

\[
\boxed{\psi_{\rm hybrid}
=\log F_0(6\beta)-\log F_0(\sqrt{26}\,\beta),\quad
F_0(h)=2I_1(h)/h.}
\]

Its large-beta form is

\[
\psi_{\rm hybrid}
=(6-\sqrt{26})\beta
-\frac32\log\frac6{\sqrt{26}}+o(1).
\]

The coefficient `6-sqrt(26)` is positive. Thus a uniform bound on hybrid
oscillation in terms of the actual defects alone is impossible even when
all those actual defects vanish exactly.

## Consequence for the positive three-replica minimum split

For the one integrated-star factor, the original three-replica product is
`F0(6 beta)^3`. The allowed single-coordinate permutation just described has
product `F0(sqrt(26) beta)^2 F0(6 beta)`. The minimum over all permitted local
permutations is no greater than this particular value. Hence the conditional
inactivity of that star factor obeys

\[
P(\text{inactive}\mid\text{these retained replicas})
\leq
\left[\frac{F_0(\sqrt{26}\,\beta)}{F_0(6\beta)}\right]^2
=e^{-2\psi_{\rm hybrid}}\longrightarrow0.
\]

The same conclusion holds if every star factor is normalized by its exact
radial constant `F0(6 beta)`. This is a genuine integrated factor of the
checkerboard reduced law. Other factors and their changes cannot be omitted
from the full joint law; the displayed bound concerns the activation of this
one factor, which is enough to refute the proposed uniform hybrid-smallness
implication.

Independent root conjugations only replace `P` by another pure imaginary
unit quaternion. They leave `I dot P=0`, the two torus-holonomy traces, both
hybrid norms and the bound above unchanged. This distinguishes the example
from a mere mismatch of two removable local gauge frames.

The construction lies in an Abelian subgroup, and its `U(1)` version uses a
nontrivial flat torus phase in the same way. It is therefore a control on
global holonomy information retained by the exchange coordinates, not a
signature of non-Abelian confinement or a physical mass-gap obstruction.

## Required repair to a future switching argument

Tree gauge removes arbitrary local gauge frames but leaves physical torus
holonomies. An exchange proof must either integrate/condition those data in a
way that permits the proposed permutation, or pay the actual factor
oscillation over all hybrids used by the augmentation. Bounds only on each
original replica's `D_e`, even with exact star integration, do not pay that
cost. A simultaneous transport of entire holonomy sectors would require a
new source-compatible map and its true common-law relative weight.

Executable quaternion orientation checks are in `geometry_checks.py`.
They test this finite construction, not its probability under interacting
Wilson sampling. The asymptotic follows from the standard positive-real
modified Bessel asymptotic; it is not an approximation used in the exact
finite formula.
