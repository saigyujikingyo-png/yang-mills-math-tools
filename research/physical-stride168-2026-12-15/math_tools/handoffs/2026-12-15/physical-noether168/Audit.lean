import Std

/- Exact ordered-ring calculations for the Noether 168 note.
   Finite spectral sums take arbitrary signed coordinates.
   No statement about a continuum gap is assumed or formalized. -/
namespace Noether168
open Std Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast

variable {R : Type} [CommRing R] [LE R] [LT R]
  [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
/-- N3, with both denominators cleared. -/
theorem transposeSOS (x y : R) :
    184 * (x^2+y^2+3*(x-y)^2) - (160*x^2+207*y^2) =
    (24*x-23*y)^2 := by grind

theorem transposeBound (x y : R) :
    160*x^2+207*y^2 ≤ 184 * (x^2+y^2+3*(x-y)^2) := by
  have he := transposeSOS x y
  have h := OrderedRing.sq_nonneg (a := 24*x-23*y)
  grind

/-- N4, axial and transverse scalar costs after extending the ray. -/
theorem rayCoefficients :
    6*(23/20 : Rat) + (1-1/9)^2 + 8*(1/9)^2 < 39/5 ∧
    7+(8/9 : Rat)*(1-1/10)^2 + 8*(1/10)^2 = 39/5 := by decide +kernel

/-- N5. The star bound is 7T ≥ 7m+2J and the remote test is 39F ≥ 5T. -/
theorem enlargedStar (T F m J : R)
    (hs : 7*m+2*J ≤ 7*T) (hr : 5*T ≤ 39*F) :
    308*m+361*J ≤ 273*(F+T+J) := by grind

/-- Each entry (l,x) has spectral value l and a signed coordinate x of T r. -/
def tailR : List (R × R) → R
  | [] => 0
  | p :: xs => p.2 + tailR xs

def tailU : List (R × R) → R
  | [] => 0
  | p :: xs => p.1*p.2 + tailU xs

def mixed (t : R) : List (R × R) → R
  | [] => 0
  | p :: xs => (p.1-t)*tailR (p::xs)*tailU (p::xs) + mixed p.1 xs

def correction (t : R) : List (R × R) → R
  | [] => 0
  | p :: xs => (p.1^2-t^2)*tailR (p::xs)^2 + correction p.1 xs

def increasing (t : R) : List (R × R) → Prop
  | [] => True
  | p :: xs => t^2 ≤ p.1^2 ∧ increasing p.1 xs

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
/-- N9 for one real output coordinate and arbitrary finite signed data.
    The sorted case is the exact integral over all lower cutoffs. -/
theorem upperWindow (xs : List (R × R)) (t : R) :
    2*mixed t xs = (tailU xs - t*tailR xs)^2 + correction t xs := by
  induction xs generalizing t with
  | nil => simp only [mixed, tailU, tailR, correction]; grind
  | cons p xs ih =>
    have h := ih p.1
    simp only [mixed, correction, tailR, tailU]
    grind

theorem correctionNonnegative (xs : List (R × R)) (t : R)
    (ho : increasing t xs) : 0 ≤ correction t xs := by
  induction xs generalizing t with
  | nil => simp only [correction]; grind
  | cons p xs ih =>
    simp only [increasing] at ho
    have h := ih p.1 ho.2
    have hp := OrderedRing.mul_nonneg (show 0 ≤ p.1^2-t^2 by grind)
      (OrderedRing.sq_nonneg (a := tailR (p::xs)))
    rw [correction]
    grind

theorem upperWindowBound (xs : List (R × R)) (ho : increasing 0 xs) :
    (tailU xs)^2 ≤ 2*mixed 0 xs := by
  have he := upperWindow xs 0
  have hc := correctionNonnegative xs 0 ho
  grind

/-- Mixed cutoff: keep the gradient on the spatially varying weight.
    The supplied scalar error is the integrated error after N11. -/
theorem integratedBalance (a b c r j f m e : R)
    (he : a+b+c+r+j=f) (h1 : 39*a+e ≥ 44*m)
    (h2 : c = 2*m) :
    122*m+39*r+39*b ≤ 39*(f-j)+e := by grind

#print axioms transposeBound
#print axioms rayCoefficients
#print axioms enlargedStar
#print axioms upperWindow
#print axioms upperWindowBound
#print axioms integratedBalance
end Noether168

