import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite sums and scalar inequalities used in NO4–52. -/
noncomputable section
namespace Orbits178
open Finset

-- NO5, on a single row or column.
theorem starCost {ι : Type*} (s : Finset ι) (u x : ι → ℝ)
    (hu : ∑ i ∈ s, u i = 1) :
    1 - ∑ i ∈ s, (u i)^2 ≤
      ∑ i ∈ s, u i * (1 - 2*x i + ∑ j ∈ s, (x j)^2) := by
  have h : 0 ≤ ∑ i ∈ s, ((u i)^2 - 2 * (u i * x i) + (x i)^2) := by
    apply sum_nonneg
    intro i _
    nlinarith [sq_nonneg (u i - x i)]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum] at h
  simp_rw [mul_add, mul_sub, mul_one, mul_left_comm (u _) (2 : ℝ)]
  rw [sum_add_distrib, sum_sub_distrib, ← sum_mul, ← mul_sum, hu]
  linarith

-- NO5, eliminating the second moment.
theorem mismatch (d b t : ℝ) (h : b ≤ d+t) (k : b ≤ 2*d-2*t) :
    b ≤ 4*d/3 := by linarith

theorem scaledCost (p c d : ℝ) (h : p*c ≤ c-(1-d)^2)
    (hc : c ≤ 1-2*d/3) (hp : p ≤ 1) :
    (3-2*d)*p ≤ d*(4-3*d) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hc) (sub_nonneg.mpr hp)]

theorem thresholdThree (s : ℝ) (hs : s^2 = 22) :
    let d := (7-s)/9
    d*(4-3*d) = (3-2*d)/3 := by
  dsimp
  nlinarith

theorem thresholdFour (s : ℝ) (hs : s^2 = 115) :
    let d := (13-s)/18
    d*(4-3*d) = (3-2*d)/6 := by
  dsimp
  nlinarith

theorem pairThresholds (p d u v : ℝ) (ht : 8*p-12*u ≤ 8*d)
    (hq : 4*p-4*v ≤ 8*d) :
    2*(p-d)/3 ≤ u ∧ p-2*d ≤ v := by constructor <;> linarith

-- NO11–13, after deleting the three forbidden types.
theorem ordinaryThree (a b c : ℝ) (ha : 0 ≤ a) (hs : a+b+c ≤ 1) :
    a/2+b+c ≤ 1 := by linarith

theorem ordinaryFour (a b c d e g h : ℝ)
    (h₁ : 2*b+3*d = 3*a/2+c/2)
    (h₂ : g = a/2+2*b/3+5*c/6+d+e)
    (h₃ : h = 3*a/2+b+3*(c+d+e)/2) :
    h = 9*g/4-c/2-3*e/4 ∧ h = 3*g/2+3*a/4+c/4 := by
  constructor <;> linarith

-- NO14c. The two independent samples both have to hit the good set.
theorem goodMass (a h j : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 1)
    (hh : 0 ≤ h) (hj : h ≤ j) :
    (1-a)^2*h ≤ (1-a)*j := by
  have k : (1-a)^2 ≤ 1-a := by nlinarith
  exact (mul_le_mul_of_nonneg_right k hh).trans
    (mul_le_mul_of_nonneg_left hj (by linarith))

theorem doubleLoss {ι : Type*} (s : Finset ι) (w a : ι → ℝ) (b : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hw₁ : ∑ i ∈ s, w i = 1)
    (hb : ∑ i ∈ s, w i * a i = b) :
    ∑ i ∈ s, w i*(2*a i-(a i)^2) ≤ 2*b-b^2 := by
  calc
    _ ≤ ∑ i ∈ s, ((2-2*b)*(w i*a i) + w i*b^2) := by
      apply sum_le_sum
      intro i hi
      nlinarith [mul_nonneg (hw i hi) (sq_nonneg (a i-b))]
    _ = 2*b-b^2 := by
      rw [sum_add_distrib, ← mul_sum, ← sum_mul, hw₁, hb]
      ring

-- NO28, the actual L-fold loss, with no factor L in the right side.
theorem powerGap (a : ℝ) (h : 0 ≤ a) (h' : a ≤ 1) (n : ℕ) :
    1-a^n ≤ n*(1-a) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    have k : a^n ≤ 1 := pow_le_one₀ h h'
    nlinarith [mul_nonneg (sub_nonneg.mpr k) (sub_nonneg.mpr h')]

theorem layerLoss {ι : Type*} (s : Finset ι) (x : ι → ℝ)
    (hs : s.card ≠ 0) (hx : ∀ i ∈ s, 0 ≤ x i) (hu : ∀ i ∈ s, x i ≤ 1) (n : ℕ) :
    1 - (s.card : ℝ)⁻¹ * ∑ i ∈ s, (x i)^(n*s.card)
      ≤ n * (1-∏ i ∈ s, x i) := by
  have hs' : (s.card : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr hs
  have hw : ∑ _i ∈ s, (s.card : ℝ)⁻¹ = 1 := by
    rw [sum_const, nsmul_eq_mul, mul_inv_cancel₀ hs']
  have hp : 0 ≤ ∏ i ∈ s, x i := prod_nonneg hx
  have hq : ∏ i ∈ s, x i ≤ 1 := prod_le_one hx hu
  have am := Real.geom_mean_le_arith_mean_weighted s
    (fun _i => (s.card : ℝ)⁻¹) (fun i => ((x i)^n)^s.card)
    (fun _i _ => by positivity) hw (fun i hi => pow_nonneg (pow_nonneg (hx i hi) n) _)
  have prodEq : (∏ i ∈ s, (((x i)^n)^s.card)^((s.card : ℝ)⁻¹))
      = (∏ i ∈ s, x i)^n := by
    rw [← prod_pow]
    exact prod_congr rfl fun i hi => Real.pow_rpow_inv_natCast (pow_nonneg (hx i hi) n) hs
  rw [prodEq, ← mul_sum] at am
  simp_rw [pow_mul]
  linarith [powerGap _ hp hq n]

-- NO34, the perspective argument at any admissible allocation.
theorem tripleEnvelope (u x y : ℝ) (hu : 0 ≤ u) (hu' : u ≤ 1)
    (hx : 0 ≤ x) (hx' : x ≤ 1) :
    u*(2*x-x^2/2)+(1-u)*(4*y-8*y^2/3) ≤
      6*(u*(x/2)+(1-u)*(2*y/3))*(1-(u*(x/2)+(1-u)*(2*y/3))) := by
  have h₁ := mul_nonneg hu (mul_nonneg hx (sub_nonneg.mpr hx'))
  have h₂ := mul_nonneg (mul_nonneg hu (sub_nonneg.mpr hu')) (sq_nonneg (x/2-2*y/3))
  nlinarith

-- NO36 with s = sqrt 13.
theorem fourEnvelope (x s : ℝ) (hs : 0 ≤ s) (hs' : s^2 = 13) :
    4*(9/4-3*(x-1/2)^2) ≤ (7-s)*(3-x^2) := by
  have h : (7-s)*(3-x^2) - 4*(9/4-3*(x-1/2)^2)
      = (5+s)*(x-(5-s)/2)^2 + (13-s^2)*(x+(s-5)/4) := by ring
  rw [hs'] at h
  linarith [mul_nonneg (show 0 ≤ 5+s by linarith) (sq_nonneg (x-(5-s)/2))]

-- NO49, for two pairs of signs with moments x, y, z.
theorem signMoment (x y z : ℝ)
    (h₁ : |x+y| ≤ 1+z) (h₂ : |x-y| ≤ 1-z) : |x|+|y| ≤ 1+|z| := by
  obtain ⟨h₃,h₄⟩ := abs_le.mp h₁
  obtain ⟨h₅,h₆⟩ := abs_le.mp h₂
  rcases le_total 0 x with hx|hx <;> rcases le_total 0 y with hy|hy <;>
    first | rw [abs_of_nonneg hx, abs_of_nonneg hy]
          | rw [abs_of_nonneg hx, abs_of_nonpos hy]
          | rw [abs_of_nonpos hx, abs_of_nonneg hy]
          | rw [abs_of_nonpos hx, abs_of_nonpos hy]
  all_goals linarith [le_abs_self z, neg_le_abs z]

theorem rootWeights (u v : ℝ) (h : u^2 ≤ v) (hv : v ≤ 1) :
    0 ≤ (1-2*u+v)/8 ∧ 0 ≤ (1-v)/8 := by
  constructor <;> nlinarith [sq_nonneg (1-u)]

theorem mirroredBound (x : ℝ) (hx : 2/3 ≤ x) :
    8*(9-3*x^2*(3*x-2)^2) < 27*(3-x^4) := by
  have h : ∀ y : ℝ, -1 ≤ y → 0 < 63-180*y+1962*y^2+684*y^3+63*y^4 := by
    intro y hy
    nlinarith [sq_nonneg (30*y-3), sq_nonneg y, sq_nonneg (y^2),
      mul_nonneg (sq_nonneg y) (sub_nonneg.mpr hy)]
  nlinarith [h (6*x-5) (by linarith)]

theorem smallP (y : ℝ) (hy : y ≤ 3/4) :
    0 < 43 - 290*y + 13474*y^2 - 2880*y^3 + 120*y^4 := by
  nlinarith [sq_nonneg (100*y-29/20), sq_nonneg y, sq_nonneg (y^2),
    mul_nonneg (sq_nonneg y) (sub_nonneg.mpr hy)]

theorem rationalFourBound (p : ℝ) (hp : p ≤ 1/4) :
    90-30*(1-4*p+2*p^2)^2 < 67*(1+2*p-2*p^2) := by
  nlinarith [smallP (7*p-1) (by linarith)]

end Orbits178
#print axioms Orbits178.starCost
#print axioms Orbits178.mismatch
#print axioms Orbits178.scaledCost
#print axioms Orbits178.thresholdThree
#print axioms Orbits178.thresholdFour
#print axioms Orbits178.pairThresholds
#print axioms Orbits178.ordinaryThree
#print axioms Orbits178.ordinaryFour
#print axioms Orbits178.goodMass
#print axioms Orbits178.doubleLoss
#print axioms Orbits178.powerGap
#print axioms Orbits178.layerLoss
#print axioms Orbits178.tripleEnvelope
#print axioms Orbits178.fourEnvelope
#print axioms Orbits178.signMoment
#print axioms Orbits178.rootWeights
#print axioms Orbits178.mirroredBound
#print axioms Orbits178.smallP
#print axioms Orbits178.rationalFourBound
