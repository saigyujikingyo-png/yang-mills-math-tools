import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite identities only. No claim about conditioning or the Wilson measure. -/
noncomputable section
namespace Filter253

theorem independentReport (n : ℕ) (x y : Fin n → ℝ) (M : ℝ)
    (hx : ∀ i, x i ≤ M) (hy : ∀ i, 0 ≤ y i) (hs : ∑ i, y i = 1) :
    ∑ i, x i * y i ≤ M := by
  calc
    _ ≤ ∑ i, M * y i := Finset.sum_le_sum fun i _ =>
      mul_le_mul_of_nonneg_right (hx i) (hy i)
    _ = M := by rw [← Finset.mul_sum, hs, mul_one]

theorem missedMode (x y : ℝ) (hle : x ≤ y) (h : x+y ≤ 1) :
    1 ≤ 2*(1-x) := by linarith

theorem twoWalls (a b H c : ℝ) (ha : a ≤ c) (hb : b ≤ c) :
    a + H^2*b ≤ (1+H^2)*c := by
  nlinarith [mul_le_mul_of_nonneg_left hb (sq_nonneg H)]

theorem singleWall (b c H : ℝ) (h : 0 ≤ H) (hb : b ≤ 2*c) :
    H*b ≤ 2*H*c := by nlinarith

theorem overlapCount (n : ℕ) :
    2*n ≤ 2 + n*(n-1) := by
  rcases n with _ | n
  · simp
  rcases n with _ | n
  · simp
  rw [Nat.succ_sub_one]
  nlinarith

theorem binsLimit (N A H r p : ℝ) (hN : 0 < N)
    (h : N*p ≤ N+r*(1+N*(N-1)*A*(1+H^2))) :
    p ≤ 1+r*(1/N+(N-1)*A*(1+H^2)) := by
  field_simp
  linarith

theorem weightClass (n : ℕ) (w q : Fin n → ℝ) (M : ℝ)
    (hm : 0 ≤ M) (hw : ∀ i, w i ≤ M) (hq : ∀ i, 0 ≤ q i)
    (hs : ∑ i, q i ≤ 1) : ∑ i, w i*q i ≤ M := by
  calc
    _ ≤ ∑ i, M*q i := Finset.sum_le_sum fun i _ =>
      mul_le_mul_of_nonneg_right (hw i) (hq i)
    _ = M*∑ i, q i := (Finset.mul_sum ..).symm
    _ ≤ M*1 := mul_le_mul_of_nonneg_left hs hm
    _ = M := mul_one _

theorem highProbability (Z r m x y : ℝ) (hz : 0 < Z)
    (hc : x+y=r) (hl : x ≤ m) (q : ℝ) (hq : y ≤ Z*q) :
    (r-m)/Z ≤ q := by
  apply (div_le_iff₀ hz).mpr
  nlinarith

theorem labelUpdate (z t s b : ℝ) (hs : s^2=1) :
    (s*z)*(s*b*t) = b*(z*t) := by
  linear_combination b*z*t*hs

theorem matchingSign (z t d : ℝ) (ht : t^2=1) :
    z=d*t ↔ d=t*z := by
  constructor
  · intro hz
    rw [hz]
    linear_combination -d*ht
  · intro hd
    rw [hd]
    linear_combination -z*ht

theorem reverseLookup (s d b t : ℝ) (hb : b^2=1) :
    (b*d)*(s*b*t) = s*(d*t) := by
  linear_combination d*s*t*hb

theorem shellFrequency (p : ℝ) (hp : 1 < p) :
    p*(p-1)/(p^2-1) = p/(p+1) := by
  have hx : 0 < p^2-1 := by nlinarith
  have hy : 0 < p+1 := by linarith
  field_simp
  ring

theorem upwardRate (p : ℝ) (hp : 1 < p) :
    1-p/(p+1)=1/(p+1) := by
  have hy : 0 < p+1 := by linarith
  field_simp
  ring

theorem shellRatio (p j : ℝ) :
    p^2 * ((p^2-1)*j) = (p^2-1)*(p^2*j) := by ring

theorem offDiagonal (p d : ℝ) (hp : 5 ≤ p) (hd : 0 ≤ d) (he : d^2=p^2-1) :
    8*p ≤ 9*d := by
  nlinarith [sq_nonneg (9*d-8*p)]

theorem rowNorm (p d : ℝ) (hp : 5 ≤ p) (hd : 0 < d) (he : 8*p ≤ 9*d) :
    4/(p+1)+8/d ≤ 13/p := by
  have hp' : 0 < p := by linarith
  have hp'' : 0 < p+1 := by linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left he hp''.le]

theorem softError (u v e : ℝ) (hu : u ≤ 1) (hv : v ≤ 1)
    (he : 0 ≤ e) (hs : e ≤ 1) :
    (u+e)*(v+e)-u*v ≤ 3*e := by
  nlinarith [mul_le_mul_of_nonneg_left hu he, mul_le_mul_of_nonneg_left hv he]

theorem squareCost (u v d : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (h : u-v ≤ d) : u^2-v^2 ≤ d*(u+v) := by
  nlinarith [mul_le_mul_of_nonneg_right h (add_nonneg hu hv)]

theorem plantedError (z a : ℝ) (hz : 1 ≤ z) (ha : z ≤ 1+a) :
    1-1/z ≤ a := by
  have hz' : 0 < z := by linarith
  field_simp
  nlinarith

theorem parityPreserved (n : ℕ) (b t : Fin n → ℝ) (h : ∏ i, b i = 1) :
    (∏ i, b i*t i) = ∏ i, t i := by
  rw [Finset.prod_mul_distrib, h, one_mul]

#print axioms independentReport
#print axioms missedMode
#print axioms twoWalls
#print axioms singleWall
#print axioms overlapCount
#print axioms binsLimit
#print axioms weightClass
#print axioms highProbability
#print axioms labelUpdate
#print axioms matchingSign
#print axioms reverseLookup
#print axioms shellFrequency
#print axioms upwardRate
#print axioms shellRatio
#print axioms offDiagonal
#print axioms rowNorm
#print axioms softError
#print axioms squareCost
#print axioms plantedError
#print axioms parityPreserved

end Filter253
