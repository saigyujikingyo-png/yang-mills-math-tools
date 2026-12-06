# Concurrent interface review — two vector sections versus conjugation rigidity

2026-12-06. Reviewed repository head:
`209e2134f441936d9f46885055b46dd7aef90e7d`.

**Scope and verdict.** This is a targeted analytic review of the compatibility
between C5 of `research/convergence-airy-gccr-20261206/ETD06-FIVE-CYCLES.md`
and CR2 of [CONJUGATION-RANK-RIGIDITY.md](CONJUGATION-RANK-RIGIDITY.md).
The interface below is **REVIEWED**. It is not an independent audit of the
rest of ETD06, of its two-section completion construction, or of its numerical
checks. No additional program was run.

## 1. A unit vector section supplies a symmetric-matrix test field

Use the same finite graph, transports `R_e in O(d)`, edge orientations,
positive conductances `w_e`, and counting vertex norm as CR1–CR2. Let
`n=|V|` and `d>=2`. Define the ordinary conjugation Poincare constant by

\[
\gamma_{\rm Sym}
=\inf_{S\notin\mathbb R I}
\frac{\sum_{e=(x,y)}w_e\|S_x-R_eS_yR_e^T\|_F^2}
{\sum_x\|S_x-\bar s I\|_F^2},
\qquad
\bar s=\frac1{dn}\sum_x\operatorname{tr}S_x,
\]

where `S` ranges over symmetric matrix fields and `R I` means the single
global constant scalar field. Thus extra zero modes force
`gamma_Sym=0`; taking the first *positive* eigenvalue after discarding
additional zero modes would not give the CR2 hypothesis.

For any field of unit vectors `a_x`, put

\[
E_{\rm vec}(a)=\sum_{e=(x,y)}w_e\|a_x-R_ea_y\|^2,
\qquad S_x=a_xa_x^T.
\]

Write `t_e=<a_x,R_e a_y>`. Directly, for every edge,

\[
\begin{aligned}
\|S_x-R_eS_yR_e^T\|_F^2
 &=2(1-t_e^2)\\
 &=(1+t_e)\|a_x-R_ea_y\|^2\\
 &\le2\|a_x-R_ea_y\|^2.
\end{aligned}
\]

Each `S_x` has trace one and is a rank-one orthogonal projector. Therefore
`bar s=1/d`, and

\[
\sum_x\|S_x-I/d\|_F^2=n(1-1/d)>0.
\]

Substituting this test field in the Rayleigh infimum proves

\[
\boxed{\gamma_{\rm Sym}
\le\frac{2E_{\rm vec}(a)}{n(1-1/d)}.}
\tag{TS1}
\]

All edge weights and the volume factor are retained. This uses no
probability, independence, or transport-flatness assumption.

## 2. Exact incompatibility, including the twisted section

If a nonzero ordinary parallel vector section exists on the connected
graph, its norm is constant and it can be normalized to a unit section.
Then `E_vec=0`, so `gamma_Sym=0`. Equivalently, `aa^T-I/d` is a nonzero
ordinary parallel traceless symmetric field.

The same conclusion holds for a **twisted** parallel vector section alone.
For any edge signs `eta_e in {+1,-1}`, define

\[
E_{{\rm vec},\eta}(a)
=\sum_e w_e\|a_x-\eta_eR_ea_y\|^2.
\]

The projector is sign-blind, and the edge identity becomes

\[
2(1-t_e^2)
=(1+\eta_et_e)\|a_x-\eta_eR_ea_y\|^2
\le2\|a_x-\eta_eR_ea_y\|^2.
\]

Thus TS1 holds with `E_vec,eta` as well. In particular,
`R_e b_y=tau_e b_x` implies that `b_x b_x^T` is an ordinary parallel
symmetric field. This argument does not require an odd loop.

Consequently, the exact ordinary-plus-twisted vector-section hypotheses
in ETD06 C5 and the strictly positive CR2 conjugation constant **cannot
hold on the same frozen boundary**. They provide alternative sufficient
geometries for an orthogonal sector exchange. A full-rank signed *matrix*
intertwiner under CR2 remains possible: its Gram matrix can be `c I`
without producing a rank-one parallel projector. There is no conflict
with the exact Pauli slab example in the rank-rigidity note.

For approximate sections the mechanisms are not logically disjoint,
but the tradeoff must be paid. In the actual `d=4` slab,

\[
\gamma_{\rm Sym}\le\frac{8E_{{\rm vec},\eta}}{3n},
\qquad
E_{{\rm vec},\eta}\ge\frac{3n}{8}\gamma_{\rm Sym}.
\tag{TS2}
\]

One cannot simultaneously assume a uniformly positive ordinary
conjugation constant and vanishing signed or unsigned vector error per
vertex. These statements require the pointwise unit-vector normalization;
small unnormalized energy alone does not establish them.

## 3. Physical accounting remains open

The review establishes a deterministic compatibility restriction, not
the prevalence of either favorable geometry. Application still needs
joint estimates under the actual retained-boundary common law

\[
\mathbb Q(d\omega,dk)\propto
W_{\rm ext}(\omega,k)
\bigl[Z_0(\omega,k)+Z_1(\omega,k)\bigr]\,d\omega.
\]

For the CR route these estimates must pay `gamma_Sym`, the total signed
matrix energy relative to its size, and any bad-edge budget. For the
two-section route they must pay the section errors, pointwise norm and
orthogonality guards, and the summed exchange cost. Separate favorable
marginals or a frozen exact example do not pay their joint occurrence
under this common law. No physical-scale, refinement, volume, or
Yang–Mills mass-gap conclusion is supplied by TS1–TS2.
