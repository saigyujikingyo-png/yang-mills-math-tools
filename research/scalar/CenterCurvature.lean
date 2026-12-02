import Std.Tactic

namespace CenterCurvature
open Std Lean.Grind

variable {R : Type} [CommRing R]

def weighted {α : Type} (w f : α → R) : List α → R
  | [] => 0
  | x :: xs => w x * f x + weighted w f xs

/-- Clearing the pointwise kernel ratio in the second moment of the circle density. -/
theorem densitySecondMoment {α : Type} (xs : List α) (w s z r : α → R)
    (hr : ∀ p ∈ xs, s p * r p = z p) :
    weighted w (fun p => (s p)^2 * (r p)^2) xs = weighted w (fun p => (z p)^2) xs := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    have hx := hr x (by simp)
    have ht := ih (fun p hp => hr p (by simp [hp]))
    simp only [weighted, ht]
    rw [← hx]
    grind

private theorem centeredProduct {α : Type} (xs : List α) (w f g : α → R) :
    weighted w (fun p => (f p - 1) * (g p - 1)) xs =
      weighted w (fun p => f p * g p) xs - weighted w f xs - weighted w g xs +
        weighted w (fun _ => 1) xs := by
  induction xs with
  | nil => simp [weighted]; grind
  | cons x xs ih => simp only [weighted, ih]; grind

section
variable [LE R] [LT R] [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R]

private theorem quadraticNonnegative {α : Type} (xs : List α) (w x y : α → R) (a b : R)
    (hw : ∀ p ∈ xs, 0 ≤ w p) :
    0 ≤ a^2 * weighted w (fun p => y p * y p) xs +
      b^2 * weighted w (fun p => x p * x p) xs -
      2*a*b * weighted w (fun p => x p * y p) xs := by
  induction xs with
  | nil => simp [weighted]; grind
  | cons z zs ih =>
    have ht := ih (fun p hp => hw p (by simp [hp]))
    have hz := OrderedRing.mul_nonneg (hw z (by simp))
      (OrderedRing.sq_nonneg (a := a*y z - b*x z))
    simp only [weighted]
    grind

/-- Finite weighted Cauchy--Schwarz, allowing zero weights and repeated elements. -/
theorem weightedCauchy {α : Type} (xs : List α) (w x y : α → R)
    (hw : ∀ p ∈ xs, 0 ≤ w p) :
    (weighted w (fun p => x p * y p) xs)^2 ≤
      weighted w (fun p => x p * x p) xs * weighted w (fun p => y p * y p) xs := by
  induction xs with
  | nil => simp [weighted]; grind
  | cons z zs ih =>
    have ht := ih (fun p hp => hw p (by simp [hp]))
    have hq := quadraticNonnegative zs w x y (x z) (y z)
      (fun p hp => hw p (by simp [hp]))
    have hz := OrderedRing.mul_nonneg (hw z (by simp)) hq
    simp only [weighted]
    grind

/-- Squared bound on the extra factor in the center-loss recursion.
    The first centered variable is the normalized squared score, the second the density. -/
theorem normalizedAmplification {α : Type} (xs : List α) (w score density : α → R)
    (hw : ∀ p ∈ xs, 0 ≤ w p)
    (h₁ : weighted w (fun _ => 1) xs = 1)
    (hs : weighted w score xs = 1) (hd : weighted w density xs = 1) :
    (weighted w (fun p => score p * density p) xs - 1)^2 ≤
      (weighted w (fun p => score p * score p) xs - 1) *
      (weighted w (fun p => density p * density p) xs - 1) := by
  have h := weightedCauchy xs w (fun p => score p - 1) (fun p => density p - 1) hw
  rw [centeredProduct, centeredProduct, centeredProduct, hs, hd, h₁] at h
  grind

/-- A one-observable projection with negative cross term saves twice its magnitude
    in the Cauchy upper bound. Here the positive term and residual have lengths a*c, b*d. -/
theorem projectedPenalty (a b c d : R) :
    (a*c + b*d)^2 ≤ (a^2 + b^2) * (c^2 + d^2) := by
  have h := OrderedRing.sq_nonneg (a := a*d - b*c)
  grind
end

def totalCurvature (f : Nat → R) : Nat → R
  | 0 => 0
  | j + 1 => totalCurvature f j + f j + f (j+2) - 2*f (j+1)

/-- Sum of log curvatures for any number of circles, expressed at four endpoints. -/
theorem curvatureTelescopes (f : Nat → R) (j : Nat) :
    totalCurvature f j = f 0 - f 1 - f j + f (j+1) := by
  induction j with
  | zero => simp [totalCurvature]; grind
  | succ k ih => simp only [totalCurvature, ih]; grind

end CenterCurvature

namespace CenterCurvature
open Std Lean.Grind
variable {R : Type} [CommRing R]

private theorem oneArmDifference {α : Type} (ys : List α) (w f g : α → R) (p q : R) :
    weighted w (fun j => (p - f j) * (q - g j)) ys =
      p*q * weighted w (fun _ => 1) ys - p * weighted w g ys -
      q * weighted w f ys + weighted w (fun j => f j * g j) ys := by
  induction ys with
  | nil => simp [weighted]; grind
  | cons y ys ih => simp only [weighted, ih]; grind

private theorem twoArmDifferences {α : Type} (xs ys : List α) (w f g : α → R) :
    weighted w (fun i => weighted w (fun j => (f i - f j) * (g i - g j)) ys) xs =
      weighted w (fun i => f i * g i) xs * weighted w (fun _ => 1) ys +
      weighted w (fun _ => 1) xs * weighted w (fun j => f j * g j) ys -
      weighted w f xs * weighted w g ys - weighted w g xs * weighted w f ys := by
  induction xs with
  | nil => simp [weighted]; grind
  | cons x xs ih =>
    simp only [weighted]
    rw [ih, oneArmDifference]
    grind

/-- Two independently drawn positive arms recover the link-force covariance. -/
theorem independentArmCovariance {α : Type} (xs : List α) (w f g : α → R)
    (hw : weighted w (fun _ => 1) xs = 1) :
    weighted w (fun i => weighted w (fun j => (f i - f j) * (g i - g j)) xs) xs =
      2 * (weighted w (fun j => f j * g j) xs - weighted w f xs * weighted w g xs) := by
  rw [twoArmDifferences, hw]
  grind

private theorem weightedAddConstant {α : Type} (xs : List α) (w f : α → R) (c : R) :
    weighted w (fun i => f i + c) xs =
      weighted w f xs + c * weighted w (fun _ => 1) xs := by
  induction xs with
  | nil => simp [weighted]; grind
  | cons x xs ih => simp only [weighted, ih]; grind

/-- With zero-mean conditional endpoint scores, two independent ends add twice the
    single-end Fisher cost to the squared marginal divergence. -/
theorem independentEndpointCost {α : Type} (xs : List α) (w score : α → R) (c : R)
    (hn : weighted w (fun _ => 1) xs = 1) (hs : weighted w score xs = 0) :
    weighted w (fun i => weighted w
      (fun j => (c - score i - score j) * (c - score i - score j)) xs) xs =
      c*c + 2 * weighted w (fun i => score i * score i) xs := by
  have inner (i : α) : weighted w
      (fun j => (c - score i - score j) * (c - score i - score j)) xs =
      (c - score i) * (c - score i) + weighted w (fun j => score j * score j) xs := by
    rw [oneArmDifference, hn, hs]
    grind
  simp only [inner]
  rw [weightedAddConstant, oneArmDifference, hn, hs]
  grind

section
variable [LE R] [LT R] [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R]

/-- Reflection bounds the post-center relative loss by its pre-center counterpart. -/
theorem reflectedRelative (early center late : R) (hc : center^2 ≤ early*late) :
    early*(center-late) ≤ center*(early-center) := by grind

/-- Apply the integration-by-parts lower bound to the scalar-probe residual. -/
theorem residualCurrent (loss probe cost post cross : R)
    (hcost : 0 ≤ cost) (hpost : 0 ≤ loss-probe-post) (hc : cross^2 ≤ cost*post) :
    cross^2 + cost*probe ≤ cost*loss := by
  have hm := OrderedRing.mul_nonneg hcost hpost
  grind
end
end CenterCurvature

#print axioms CenterCurvature.densitySecondMoment
#print axioms CenterCurvature.weightedCauchy
#print axioms CenterCurvature.normalizedAmplification
#print axioms CenterCurvature.projectedPenalty
#print axioms CenterCurvature.curvatureTelescopes
#print axioms CenterCurvature.independentArmCovariance
#print axioms CenterCurvature.reflectedRelative
#print axioms CenterCurvature.residualCurrent
#print axioms CenterCurvature.independentEndpointCost
