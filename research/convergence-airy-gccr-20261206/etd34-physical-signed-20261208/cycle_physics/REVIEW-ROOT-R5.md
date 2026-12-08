# Scoped cold review of root R5

Reviewer: sibling agent `cycle_physics`, same model family, 2026-12-08 project date.
This is a **zero-cycle proof review**, not an independent external-model
or Lean validation. The complete `root/R5-PHYSICAL-COMMUTATOR-SIGN.md`
draft was read.

No substantive defect found in the displayed theorem and its stated scope.

1. Quaternion multiplication gives the stated scalar commutator trace.
   Conditional on both scalar parts, the two vector directions are
   independent uniform sphere variables; the factor `1/3` in their squared
   scalar product produces the polynomial
   `1/4 + a/4 + b/4 - ab/12` exactly.
2. The spin-one character moments `E a=0`, `E a^2=1`, `E a^3=1` give the
   three magnetic entries `1/4`, `1/6`, and `-1/12`, and their negative
   triangle product `-1/288`. The three sources are orthonormal,
   gauge invariant and center neutral.
3. Operator multiplication by the full exponential has remainder norm
   at most `exp(gamma)-1-gamma`. The geometric bound and its value at
   `gamma=1/8` give the three stated signs and constants. The complete
   magnetic exponential, not the exponential of the compressed three-by-three
   source matrix, is being used.
4. On the physical space `X=M K^(1/2)` gives `A=X X*` and
   `B_phys=X* X`, so their nonzero spectra agree. The three kinetic
   eigenvalues are `1,r,r^2`; multiplication of the three off-diagonal
   entries changes their triangle product by `r^3>0`.
5. Individual source rephasings preserve the triangle product. General
   unitary source mixing does not. The draft correctly confines the sign
   obstruction to this specified physical character family and does not
   claim a basis-independent sign problem or physical center occupation.
6. The Abelian commutator is exactly the identity, so its multiplier is
   scalar and these off-diagonal entries vanish. This control tests genuine
   holonomy noncommutation rather than gauge-coordinate mismatch.

The reduced two-loop cell is explicitly not substituted for an actual
four-dimensional Wilson marginal, and its small magnetic coupling interval
is not presented as the isotropic weak-coupling continuum regime. Physical
source-complete occupation and a uniform gap remain OPEN.
