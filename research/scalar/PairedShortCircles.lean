import Std.Tactic

namespace PairedShortCircles
open Std Lean.Grind

variable {R : Type} [CommRing R]
  [LE R] [LT R] [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R]

def total : List R → R
  | [] => 0
  | x :: xs => x + total xs

def squares : List R → R
  | [] => 0
  | x :: xs => x*x + squares xs

/-- Finite spectral sum at times n and 2n with a common upper eigenvalue at time n. -/
theorem doubleCircle (s : List R) (top : R)
    (bounded : ∀ x ∈ s, 0 ≤ x ∧ x ≤ top) :
    squares s ≤ top * total s := by
  induction s with
  | nil => simp [squares, total]; grind
  | cons x xs ih =>
    have hx := bounded x (by simp)
    have hr := ih (fun y hy => bounded y (by simp [hy]))
    have hp := OrderedRing.mul_nonneg hx.1 (show 0 ≤ top - x by grind)
    simp only [squares, total]
    grind

/-- Nonnegative excited-state weights can be combined into one probability atom
when bounding the thermal purity from above. -/
theorem packExcited (s : List R) (positive : ∀ x ∈ s, 0 ≤ x) :
    0 ≤ total s ∧ squares s ≤ total s * total s := by
  induction s with
  | nil => simp [total, squares]; grind
  | cons x xs ih =>
    have hx := positive x (by simp)
    have hr := ih (fun y hy => positive y (by simp [hy]))
    have hc := OrderedRing.mul_nonneg hx hr.1
    simp only [total, squares]
    grind

/-- Polynomial form of the sharp bound on the vacuum mass above half purity. -/
theorem vacuumFromPurity (q : R) (s : List R) (positive : ∀ x ∈ s, 0 ≤ x)
    (normalized : q + total s = 1) :
    2 * (q*q + squares s) - 1 ≤ (2*q-1)*(2*q-1) := by
  have h := (packExcited s positive).2
  have hs : total s = 1-q := by grind
  rw [hs] at h
  grind

/-- Cleared denominators in the observable sector eigenvalue bound. -/
theorem sectorCalibration (e z q d top : R)
    (he : 0 ≤ e) (hq : 0 ≤ q) (ht : 0 ≤ top) (hz : e ≤ z)
    (hd : d ≤ top*q) :
    e*d ≤ top*z*q := by
  have h₁ := OrderedRing.mul_nonneg he (show 0 ≤ top*q-d by grind)
  have h₂ := OrderedRing.mul_nonneg (OrderedRing.mul_nonneg ht hq)
    (show 0 ≤ z-e by grind)
  grind

/-- The two-end retention bound before taking the common endpoint expectation.
The arguments are the squared signed predictions on the two ends. -/
theorem twoEndRetention (x y : R) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hx1 : x ≤ 1) (hy1 : y ≤ 1) :
    2*(1+x)*(1+y) ≤ 2+3*(x+y) := by
  have h₁ := OrderedRing.mul_nonneg hx (show 0 ≤ 1-y by grind)
  have h₂ := OrderedRing.mul_nonneg hy (show 0 ≤ 1-x by grind)
  grind

/-- The vacuum fraction after doubling the circle is increasing on the
two-level extremizer. This form has no division or square roots. -/
theorem packedLongVacuumMonotone (x y : R) (hx : 0 ≤ x) (hxy : x ≤ y)
    (hy : y ≤ 1) :
    x*x*(y*y+(1-y)*(1-y)) ≤ y*y*(x*x+(1-x)*(1-x)) := by
  have h₁ := OrderedRing.mul_nonneg hx (show 0 ≤ 1-y by grind)
  have h₂ := OrderedRing.mul_nonneg (show 0 ≤ y by grind) (show 0 ≤ 1-x by grind)
  have h₃ := OrderedRing.mul_nonneg (show 0 ≤ y-x by grind)
    (show 0 ≤ x*(1-y)+y*(1-x) by grind)
  grind

private theorem squareTotalNonnegative (s : List R) (hn : ∀ v ∈ s, 0 ≤ v) :
    0 ≤ squares s := by
  induction s with
  | nil => simp [squares]
  | cons a as ih =>
    have ha := hn a (by simp)
    have haa := OrderedRing.mul_nonneg ha ha
    have htail := ih (fun v hv => hn v (by simp [hv]))
    simp only [squares]
    grind

/-- Any individual thermal weight is bounded by either the sum of its
sector's weights or the square sum on the doubled circle. -/
theorem memberTwoMoments (x : R) (s : List R) (hm : x ∈ s)
    (hn : ∀ v ∈ s, 0 ≤ v) :
    x ≤ total s ∧ x*x ≤ squares s := by
  induction s with
  | nil => simp at hm
  | cons a as ih =>
    have ha := hn a (by simp)
    have hrest : ∀ v ∈ as, 0 ≤ v := fun v hv => hn v (by simp [hv])
    have ht := (packExcited as hrest).1
    have hsq := squareTotalNonnegative as hrest
    have haa := OrderedRing.mul_nonneg ha ha
    rcases List.mem_cons.mp hm with he | he
    · subst x
      simp only [squares, total]
      grind
    · have hr := ih he hrest
      simp only [squares, total]
      grind

end PairedShortCircles
