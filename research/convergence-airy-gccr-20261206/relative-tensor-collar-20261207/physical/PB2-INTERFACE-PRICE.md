# PB2 — narrow transverse rotors do not remove their interface action

2026-12-07. Baseline and probability scope are those of PB1.
Algebra: **PROVED-DRAFT**. Typicality: **CONDITIONAL ON ETD11 R1**, not
an arbitrary fixed-boundary or arbitrary-source assertion.

## Obstacle and source return

PB1 obstructs a full transverse rigid rotor. The natural repair is to split
the transverse `(x0,x1)` torus into narrower patches, one collective rotor
per patch per z. The omitted crosspatch action is then the new obstacle.

Primary re-read: Martin Lüscher, *Computational Strategies in Lattice QCD*,
§3.3.2, equations (3.29)–(3.30), printed pp. 51–53:
<https://luscher.web.cern.ch/lectures/LesHouches09.pdf>.
The derivation integrates interiors conditional on boundary fields and keeps
the product of sublattice partition functions in the outer measure. Its
subsequent empirical area-law discussion is **not** a theorem imported here.
The operation retained is exact boundary-weight accounting, rather than
independence of neighboring normalized sublattice laws.

## 1. Literal interface potential

Partition the transverse periodic grid into equal `h x h` patches, with an
even number of patches in each transverse direction, at least two. Thus the
patch adjacency graph is bipartite. Perform the same exact Haar change as
R6 within every patch, using independent `g_(A,z)` and actual relative shapes.

Let I be all the original transverse Wilson interaction faces joining
distinct patches along `n_layer` layers, and `J=|I|`. They have no independent Haar
law; they are part of the original action. At fixed retained shapes define

\[
F_I(g)=\beta\sum_{p\in I}W_p(g),\qquad
E_I(g)=\sum_{p\in I}(1-W_p(g)).                        \tag{PB2.1}
\]

All W are the actual corrected plaquettes, with their original central marks.
On a whole rotor ring, center-flip every collective rotor in every layer of one patch color. This
changes the sign of each crosspatch interaction once and leaves intrapatch
transverse and intrapatch longitudinal interactions unchanged. Consequently

\[
F_I(Tg)=-F_I(g).                                      \tag{PB2.2}
\]

The source, if any, is not assumed invariant for free. The following statement
concerns the action term that a proposed reference has deleted.

For a block with fixed endpoint rotors, use only the `n_layer` **free interior**
layers in I and flip that patch color only there. Equation (PB2.2) still
holds for this interface potential. Some intrapatch longitudinal terms at
the endpoint collars now change; they cannot be declared invariant or
discarded. This does not affect the lower bound on `osc F_I` below, since
both orientations remain in the same fixed-endpoint integration domain.
Boundary-layer crosspatch terms are constants under that integration and
can be absorbed into the centering constant. No fixed-endpoint change of
variables identity for the full reference partition is claimed.

## 2. Even optimally recentered absolute prices are extensive

For any real function F on a compact configuration domain,
`inf_c ||F-c||_infty = (sup F-inf F)/2`. Applying (PB2.2) at the actual
configuration g gives

\[
\boxed{\quad
C_{I,\mathrm{opt}}:=\inf_{c\in\mathbb R}\|F_I-c\|_\infty
\ge \beta\left|\sum_{p\in I}W_p(g)\right|
=\beta|J-E_I(g)|.
\quad}                                               \tag{PB2.3}
\]

In particular, on `E_I<=J/2`, every sector-independent constant-centered
bounded-perturbation comparison pays at least `beta J/2`. This holds at each
retained shape for which such an original configuration exists. The comparison
cannot avoid the bound by subtracting a common constant or by choosing the
actual rotor orientation as the perturbative center. It can avoid the bound
by keeping the crosspatch potential **inside the reference**, which is the
legitimate next direction.

## 3. This is the typical action price in the inherited actual law

If m of the J interface faces have corrected deficit at least `1/4`, then
`E_I<=J/4+7m/4`. Thus `E_I>J/2` implies `m>J/7`, and hence
`m>=ceil(J/8)`. The same ETD11 joint tail gives

\[
\mu\{E_I>J/2\}\le
\Delta_I:=\min\{1,2^J p_\beta(1/4)^{\lceil J/8\rceil}\}. \tag{PB2.4}
\]

Under the original unconditioned coordinate-H Wilson law, with probability
at least `1-Delta_I`, the omitted-interface price is at least `beta J/2`.
This transports to its actual retained marginal, with all interior masses,
by the same exact disintegration as PB1. An admissible source costs
`Lambda_p Delta_I^(1-1/p)`; arbitrary conditioning is not supplied.

For the rectangular patching above, at each layer there are `w/h` cuts of
each transverse orientation, so

\[
J=2n_{\rm layer}w/h.                                 \tag{PB2.5}
\]

In the smooth, small-local-residual branch, an `h x h` patch satisfies
`S_patch<=3n_bond/(beta h²+3)`. Here `n_bond` counts longitudinal bonds;
on a ring it equals `n_layer`, while a fixed-endpoint interval has
`n_layer=n_bond-1` when only its free layers are used. Thus a target
`S_patch>=s>0` would require `h²<=(3n_bond/s-3)/beta`.
It follows that making the patch rotor softer in this
way forces the lower bound

\[
\frac{\beta J}{2}=\frac{\beta n_{\rm layer}w}{h}
\gtrsim w\frac{n_{\rm layer}}{\sqrt{n_{\rm bond}}}\,\beta^{3/2}.
                                                        \tag{PB2.6}
\]

This holds when such a patch size exists. At physical
`w~a^-2,n_layer~n_bond~a^-1`, this grows like
`a^(-5/2) beta^(3/2)`. No exact coefficient or asymptotic probability is
inferred outside the stated tail geometry.

## 4. Repaired target

This excludes the specific repair “split the rotor, then delete interpatch
terms at a bounded absolute price.” It does **not** exclude multilevel
conditional integration, a tensor-network reference retaining interfaces,
or relative class matching with large common action. The new reference must
carry the closed-loop shape variables and their actual unnormalized masses.
PB3 evaluates the smallest closed two-holonomy example exactly, illustrating
both the gain of genuine shape integration and its remaining scalar cost.

