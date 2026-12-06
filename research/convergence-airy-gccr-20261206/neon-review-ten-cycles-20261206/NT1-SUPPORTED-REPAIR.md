# NT1 — Supported repair, its obstruction and its actual class

Date 2026-12-06; parent c189657eb3f7e2cd2400d4bf42d21093aaf1bb56.
Status PROVED-DRAFT. This is a finite cellular statement, not a Wilson
probability statement. Neon N2's numerical results are user-reported and
not reproduced from an original script.

## Trigger and source return

Neon's proposed box excision was first applied as though every supported
closed syndrome had a supported filling and every local filling gave
the same global label. The obstruction is that these are distinct
relative cohomology questions, and the support convention itself must
be a chain map. The recorded trigger precedes the fresh retrieval of
Hatcher, Algebraic Topology, §3.1 pp.199–204 and Theorem 3.43/proof p.254:
https://pi.math.cornell.edu/~hatcher/AT/AT.pdf .

The source operation is to use a relative cochain complex and its two
successive homology groups, rather than infer support properties from
the word "local". The argument below is direct finite linear algebra.

## NT1.1 — Exact supported certificate

All coefficients are F2. Let K be the periodic cubical four-complex,
z in C^2(K), j=delta z. Choose a subcomplex pair (U,B) and a zero-extension
cochain map

  i : C^*(U,B) -> C^*(K).

For a regular union of four-cells, B is its entire cellular boundary;
cochains vanish there. This condition is more precise than merely
saying j is zero outside an informal open box.

Suppose j=i j_U and delta j_U=0. Then a supported repair eta=i eta_U
with delta eta=j exists if and only if [j_U]=0 in H^3(U,B). In particular
H^3(U,B)=0 is a sufficient geometry certificate.

Proof: exactly ker(delta_3)/im(delta_2). For a chosen solution,
ztilde=z+eta is globally closed because delta i=i delta.

If eta_U and eta'_U are two solutions, their difference is a relative
2-cocycle. Hence the possible repaired global classes form the affine set

  [z+eta] + im( H^2(U,B) -> H^2(K) ).

Thus independence from the choice among all supported repairs holds
precisely when this image is zero.
H^2(U,B)=0 is a sufficient certificate. The repair cochain itself is
usually nonunique even in that case: its ambiguity includes delta of
relative 1-cochains.

For disjoint embedded four-balls with a proper boundary/collar convention,
H^2(U,partial U)=H^3(U,partial U)=0. This follows either from a cellular
ball calculation or duality with H_2(U), H_1(U). It is an honest corrected
version of Neon's N2 construction. Overlapping unions must be checked
as a union; individually contractible members do not prove the result.

A solid torus S^1 x D^3 has H^3(U,partial U)=F2, so a relative closed
syndrome may fail to fill. It can still be globally exact after embedding
that torus in a contractible ambient region; the filling then leaves U.
A wrapping T^2 x D^2 inside T^4 has a nonzero relative H^2 whose extension
is a nonzero torus class: the support condition can also fail class
uniqueness. These are separate obstructions.

Different admissible support choices U_1,U_2 do not automatically select
the same repaired class. It suffices to exhibit a common support pair
containing both repairs whose H^2-to-global image vanishes. Freeze a
deterministic support/solver rule before using a random repaired label.

## NT1.2 — Lift-invariant rule and signed partition identity

If U and the solver depend only on the syndrome j (and fixed actual
background conditions), changing SU(2) representatives changes
z -> z+delta a but leaves j and eta unchanged. The class [z+eta] is then
lift invariant. Pointwise trace-zero conventions remain a separate
null-set/representative issue; no continuum bundle interpolation is
inferred from a discrete cocycle alone.

Fix actual q and amplitudes J_p(q)>=0. If

  z+eta=delta sigma_0 + zeta

for the selected cohomology representative zeta, then the finite binary
partition satisfies the exact common-center substitution

  Z_q(tau)
  = sum_sigma exp(sum_p J_p (-1)^(z+delta sigma+tau)_p)
  = Z_J^eta(tau+zeta),

where

  Z_J^eta(kappa)
  = sum_sigma exp(sum_p J_p (-1)^(eta+delta sigma+kappa)_p).

This identity as written sums all sigma in C^1(K), so the change is a
bijection of the allowed center variables. The SAME q, J and untouched
background factors are retained. For fixed endpoints or a restricted
center-variable affine space, one must additionally check that sigma_0
preserves that space; otherwise the identity has shifted boundary data
and is not an identity at the original endpoint pair. The allowed twist
set is not enlarged for free. No ferromagnetic comparison has yet been proved. Even if the
six-twist sum has no explicit zeta offset, eta and J can remain correlated
with zeta in the actual q marginal. Neither a local repair nor successful
decoding gives class equipartition.

## New obstacle / next cycle

The repaired model has antiferromagnetic faces eta. A small fraction of
all four-dimensional faces and small individual defect components do
not control how many defects lie on a homologically nontrivial surface.
NT2 tests the proposed sparse-RPGM input on that exact obstruction,
rather than importing an independent-noise code threshold.
