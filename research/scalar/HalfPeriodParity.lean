import Std.Tactic

namespace HalfPeriodParity

/-- A true bit means odd momentum. -/
def sign (bit : Bool) : Int := if bit then -1 else 1

def oddBody (x y z : Bool) : Bool := (x ^^ y) ^^ z

def oddMajority (x y z : Bool) : Bool := (x && y) || (y && z) || (x && z)

theorem majorityCharacter : ∀ x y z : Bool,
    2 * sign (oddMajority x y z) =
      sign x + sign y + sign z - sign x * sign y * sign z := by
  decide

theorem bodyCharacter : ∀ x y z : Bool,
    sign (oddBody x y z) = sign x * sign y * sign z := by
  decide

structure Label where
  x : Bool
  y : Bool
  z : Bool

def flip (p : Label) : Label := ⟨!p.x, !p.y, !p.z⟩

theorem flipInvolution (p : Label) : flip (flip p) = p := by
  cases p
  simp [flip]

/-- Covers either orientation of each antipodal energy-transfer edge. -/
theorem endpointCover (rare : Label → Bool)
    (choose : ∀ p, rare (flip p) = !(rare p)) (p : Label) :
    (rare p || rare (flip p)) = true := by
  rw [choose]
  cases rare p <;> rfl

open Std Lean.Grind

variable {R : Type} [CommRing R] [LE R] [LT R] [IsLinearOrder R]
  [LawfulOrderLT R] [OrderedRing R]

/-- The weights are per individual label of a given Hamming weight.
    They need no normalization. -/
theorem overlap [Min R] [Max R] [LawfulOrderMin R] [LawfulOrderMax R]
    (w₀ w₁ w₂ w₃ : R) (dominant : w₃ ≤ w₀) :
    2 * (min w₀ w₃ + 3 * min w₁ w₂) =
    (w₀ + 3*w₁ + 3*w₂ + w₃) -
      max (w₀ - 3*w₁ + 3*w₂ - w₃) (w₀ + 3*w₁ - 3*w₂ - w₃) := by
  classical
  simp only [min_eq_if, max_eq_if]
  grind

/-- Sum of pair products times the missing coordinate's available slack. -/
private theorem tripleSlack (a b c u v w : R)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hu : u ≤ 2) (hv : v ≤ 2) (hw : w ≤ 2) :
    0 ≤ a*b*(2-w) + a*c*(2-v) + b*c*(2-u) := by
  have h₁ := OrderedRing.mul_nonneg (OrderedRing.mul_nonneg ha hb) (show 0 ≤ 2-w by grind)
  have h₂ := OrderedRing.mul_nonneg (OrderedRing.mul_nonneg ha hc) (show 0 ≤ 2-v by grind)
  have h₃ := OrderedRing.mul_nonneg (OrderedRing.mul_nonneg hb hc) (show 0 ≤ 2-u by grind)
  grind

/-- Positive polynomial certificate used in the fixed-shift time-spectral bound. -/
theorem threeDifferenceBound (a b c u v w d e f : R)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hw : 0 ≤ w)
    (ha' : a ≤ 2) (hb' : b ≤ 2) (hc' : c ≤ 2)
    (hu' : u ≤ 2) (hv' : v ≤ 2) (hw' : w ≤ 2)
    (hd : 0 ≤ d) (he : 0 ≤ e)
    (hda : d ≤ 2*(a+u)) (heb : e ≤ 2*(b+v)) (hfc : f ≤ 2*(c+w)) :
    3*(d*e*f) ≤ 64*(a*b+a*c+b*c+u*v+u*w+v*w) := by
  have s₁ := tripleSlack a b c a b c ha hb hc ha' hb' hc'
  have s₂ := tripleSlack u v w u v w hu hv hw hu' hv' hw'
  have s₃ := tripleSlack a b c u v w ha hb hc hu' hv' hw'
  have s₄ := tripleSlack u v w a b c hu hv hw ha' hb' hc'
  have hn₁ : 0 ≤ 2*(b+v) := by grind
  have hn₂ : 0 ≤ 2*(c+w) := by grind
  have low := OrderedRing.mul_le_mul_of_nonneg_left hfc (OrderedRing.mul_nonneg hd he)
  have mid := OrderedRing.mul_le_mul_of_nonneg_right
    (OrderedRing.mul_le_mul_of_nonneg_left heb hd) hn₂
  have high := OrderedRing.mul_le_mul_of_nonneg_right
    (OrderedRing.mul_le_mul_of_nonneg_right hda hn₁) hn₂
  grind

end HalfPeriodParity

#print axioms HalfPeriodParity.majorityCharacter
#print axioms HalfPeriodParity.bodyCharacter
#print axioms HalfPeriodParity.flipInvolution
#print axioms HalfPeriodParity.endpointCover
#print axioms HalfPeriodParity.overlap
#print axioms HalfPeriodParity.threeDifferenceBound
