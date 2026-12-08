# SP5 — gauge-invariant source price depends on chord degrees, not perimeter

Status: **PROVED-DRAFT** for the complete, gauge-invariant original finite
Wilson law. The stronger arbitrary-frozen-exterior scope of SP3 is not
automatically inherited: a fixed noninvariant boundary may obstruct tree
gauge transformations. No source restriction or class-prior change is made.

## Theorem SP5.1

Let mu be the isotropic four-dimensional periodic SU(2) Wilson law, with any
fixed center twist or any prior mixture independent of the link variables.
Periods are at least four. Let E be the complete original-link support graph
of a scalar gauge-invariant source F, identical in every twist class. Suppose
F has quaternion polynomial degree at most L_e in edge e. Choose a spanning
forest T_E of this graph, let C=E\T_E be its chords, and set

\[
q=|C|=|E|-|V_E|+\#\text{components}(E),\quad
a_C=\prod_{e\in C}c_{L_e}(1+6\beta)^{-2L_e},\quad
D_C=\prod_{e\in C}d_{L_e}.
\]

Then, simultaneously for the whole gauge-invariant source span with these
degree and support bounds,

\[
\boxed{E_\mu|F|^2\ge a_C\|F\|_{L^2(\mathrm{Haar}^E)}^2,
\qquad |F|^2/E_\mu|F|^2\le R_C:=D_C/a_C.}\tag{SP5.1}
\]

Only the chord degrees enter this price. A spanning forest maximizing
sum_(e in T_E) log[d_(L_e)(1+6 beta)^(2L_e)/c_(L_e)] minimizes the displayed
bound. This finite deterministic choice is an implementation refinement,
not another ETD event.

## Proof with the complete measure

Extend T_E to a spanning tree T of the full lattice graph. Such an extension
cannot contain another edge of E: its endpoints are already connected in
T_E. Pick a root and fix its gauge transformation to I. Recursively choose
site frames g_x so that W_xy=g_x U_xy g_y^(-1)=I on T.

The change from original tree links to the nonroot site frames is triangular,
and each step is a left/right Haar translation, possibly followed by
inversion. Conditional on these frames, every non-tree U_e is changed to
W_e by a left/right translation. Thus the product probability-Haar measure
is exactly the product of Haar site frames and Haar non-tree W's. This is a
global finite-lattice change of variables with unit Haar Jacobian; it does
not assume a smooth quotient by simultaneous conjugation. Residual root
conjugation is left unquotiented.

Every original plaquette trace, every fixed center sign and the full Wilson
action are gauge invariant. The action in W is therefore the original
plaquette action with W=I on T. Every remaining link still occurs in exactly
its original six faces, at most once per face. Its conditional density under
this gauge-fixed *full* law is consequently still p_H with |H|<=6 beta.
There is no lost plaquette, determinant, cap, twist weight or partition
scalar of this complete unpinned Wilson law. This sentence does not admit a
previously inserted raw-link pin or arbitrary cap: such factors must themselves
be transformed and can invalidate the six-staple conditional. Site frames
integrate to one.

Gauge invariance gives F(U)=F(W), and on the tree slice F reduces to the
polynomial f(W_C) obtained by setting the T_E entries to I. Substitution does
not increase any chord degree. The same triangular argument applied to the
source graph alone proves ||f||_(Haar^C)=||F||_(Haar^E), and their suprema
also agree. Apply SP3 to the chord variables in the full gauge-fixed measure.
This proves both claims for each twist. Since F and its Haar norm are
independent of the twist label, averaging the correctly normalized classes
preserves the conclusion. QED.

## A fixed physical loop no longer pays for every lattice edge

For the span {1, Re U_C} on any simple closed original loop, T_E leaves one
chord of degree one. Therefore

\[
\boxed{\frac{|a+b\operatorname{Re}U_C|^2}
 {E_\mu|a+b\operatorname{Re}U_C|^2}
 \le\frac5{c_1}(1+6\beta)^2.}\tag{SP5.2}
\]

This is uniform in a,b and in the loop perimeter. It is only a source norm
bound; it says nothing about the actual expectation of the loop, an area
law, or a mass gap. A fixed number of independent source cycles of bounded
degree costs only a fixed power of beta. A family whose union has growing
cycle rank or growing representation degree must pay that growth explicitly.
Dense local-vacuum coverage and charged/electric source sectors are not
established by this scalar gauge-invariant theorem.

## Zero-count interface corollaries

Return to the original variables and the original law. The pointwise bound
in SP5.1 is gauge invariant, so for **any** event A,

\[
\frac{E_\mu[|F|^2\mathbf1_A]}{E_\mu|F|^2}
\le\min(1,R_C\mu(A)).\tag{SP5.3}
\]

Equivalently, for an arbitrary finite gauge-invariant span Phi satisfying
these common support/degree conditions, with actual Gram G and event matrix
G_A, one has G_A<=min(1,R_C mu(A)) G. This controls all source interference.
If the source is also a legal exterior source for the original band
construction, its interior conditional kernels remain unchanged. The inherited
ETD30B W4 conditional good-event bound |b_z|<=a outside A then gives

\[
\|G^{-1/2}H_sG^{-1/2}\|
\le a+(1-a)\min(1,R_C\mu(A)).\tag{SP5.4}
\]

Thus an actual event estimate mu(A)<=exp(-J) transfers whenever

\[
J-\sum_{e\in C}\log(d_{L_e}/c_{L_e})
 -2\sum_{e\in C}L_e\log(1+6\beta)\longrightarrow+\infty.
\]

This pays a specific source-admission input. It does not produce the missing
actual phase-occupation event or permit an arbitrary effective endpoint
measure to be treated as a six-staple Wilson marginal. SP5.3--5.4 reuse
existing positive source/matrix adapters and count zero additional cycles.

## Targeted primary source

[S8] D. H. Adams, *Gauge fixing, families index theory, and topological
features of the space of lattice gauge fields*, hep-lat/0203014v2,
https://arxiv.org/pdf/hep-lat/0203014, Section 2, printed pages 7--8 (PDF
indices 6--7), discussion of based maximal-tree gauge, its unique
representative and the 3s+1 residual link variables. Distilled mechanism:
fix a rooted tree while retaining all chord holonomies and residual global
conjugation. The Haar product proof and finite-source price are given here.
The paper's fermionic topology, admissibility restrictions and anomaly
results are not assumed. Incoming ETD30B R1 used tree gauge for partition
bounds; the new result here is the optimized **source-graph** chord price.
