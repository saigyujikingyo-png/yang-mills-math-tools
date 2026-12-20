import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Window196

/- Wilson recurrence tests. -/




theorem price_transport (J L₁ L₂ L₃ G b c : ℝ)
    (hj : b - 6*c - 2 ≤ J) (h₁ : L₁ ≤ c) (h₂ : L₂ ≤ c)
    (h₃ : L₃ ≤ c) (hg : G ≤ 1) :
    b - 9*c - 3 ≤ J - L₁ - L₂ - L₃ - G := by linarith

theorem high_cost (n d r U s a : ℝ)
    (hn : d*r / 4 ≤ n) (h : 0 ≤ U - s) (hs : s ≤ U/2)
    (hd : 0 ≤ d*r) (ha : a ≤ d*r*U/16) :
    16 * (d*r*U/1024) ≤ n*(U-s) - a := by
  nlinarith [mul_le_mul_of_nonneg_right hn h,
    mul_le_mul_of_nonneg_left hs hd]

theorem balance (d q p v : ℝ) (h₁ : d * q ≤ 2*p + v)
    (h₂ : p ≤ d*q/4 + v) : d*q ≤ 6*v := by linarith

theorem retained (a b u v : ℝ) :
    a*(u-(u+v)/2)-b*(v-(u+v)/2)=(u-v)*(a+b)/2 := by ring

theorem test_shift (x y k t : ℝ) (h : k - y < t/2 + 2)
    (hl : t ≤ k - x) : t/2 - 2 < y - x := by linarith

theorem sum_gain (a b c t : ℝ) (h : t/2 - 2 ≤ a - c) :
    t/4 - 1 ≤ a - b ∨ t/4 - 1 ≤ b - c := by
  by_cases e : t/4 - 1 ≤ a - b
  · exact Or.inl e
  · right; linarith

theorem post_gain (x y z t v : ℝ) (h₁ : t/2 - 2 ≤ y - x)
    (h₂ : y - z ≤ v+3) : t/2 - v - 5 ≤ z - x := by linarith

theorem post_extra (l m r s v t : ℝ) (h : t/2-1 ≤ l)
    (hm : l - v/2 ≤ m) (hr : m - v/2 ≤ r) (hs : r ≤ s) :
    t/2-1-v ≤ s := by linarith

theorem ratio_tail (x y k s : ℝ) (hx : 0 ≤ x) (hy : x ≤ y)
    (hk : 0 ≤ k) (hs : k*y ≤ s) : k * x^2 ≤ x * s := by
  have h : k*x ≤ s := (mul_le_mul_of_nonneg_left hy hk).trans hs
  nlinarith [mul_le_mul_of_nonneg_left h hx]

theorem entropy_order (p q r s : ℝ) :
    (p - q) - (r - q) = p - r ∧
    (p - q) - (p - s) = s - q := by constructor <;> ring

theorem posterior_telescope (l n t U K d : ℝ)
    (h : n * t/2 - U - K ≤ l)
    (hh : l - 2*U ≤ d) (hu : 0 ≤ U) (hk : 0 ≤ K) :
    t/2*n - 4*U - 2*K ≤ d := by linarith

theorem list_price (v z l n t U k : ℝ)
    (h : n * t/2 - U - k ≤ l)
    (hl : l ≤ z) (hz : z ≤ v + U) : n*t/2 ≤ v + 2*U + k := by linarith

theorem law_transfer (a b c d x y z w : ℝ)
    (ha : x-1 ≤ a) (hb : b ≤ y+1)
    (hc : c ≤ z+1) (hd : w-1 ≤ d) :
    (x-y-z+w)-4 ≤ a-b-c+d := by linarith

theorem thinning (a n z t p : ℝ) (ha : 1 ≤ a) (hn : a ≤ n)
    (ht : 0 ≤ t) (hp : p ≤ t/6) (hz : t/2*n-p ≤ z) :
    a*t/3 ≤ z := by
  nlinarith [mul_le_mul_of_nonneg_right ha ht,
    mul_le_mul_of_nonneg_right hn ht]

theorem capped_witness (z t n : ℝ) (hn : n ≥ 1) (ht : 0 ≤ t)
    (hz : n*t/3 ≤ z) : t/3 ≤ z ∧ n*t/6 ≤ z/2 := by
  constructor
  · nlinarith [mul_le_mul_of_nonneg_right hn ht]
  · linarith

theorem density_change (r k x s : ℝ)
    (hk : 0 ≤ k) (h : r * x ≤ s) : k*r*x ≤ k*s := by
  rw [mul_assoc]
  exact mul_le_mul_of_nonneg_left h hk

theorem cost_bound (d m u t e p : ℝ) (h : m - e ≤ d)
    (hm : t*u/6 - p ≤ m) : t*u/6 - p - e ≤ d := by linarith

theorem tail_rank (p q r s u v : ℝ)
    (h : p - q ≤ r) (h' : r ≤ s + u + v) :
    p - q - v ≤ s + u := by linarith

theorem packed_price (x y U t : ℝ) (h : 0 ≤ x)
    (h' : y ≤ U*x) (h'' : U ≤ t) : y ≤ t*x :=
  h'.trans (mul_le_mul_of_nonneg_right h'' h)

#print axioms price_transport
#print axioms high_cost
#print axioms balance
#print axioms retained
#print axioms test_shift
#print axioms sum_gain
#print axioms post_gain
#print axioms post_extra
#print axioms ratio_tail
#print axioms entropy_order
#print axioms posterior_telescope
#print axioms list_price
#print axioms law_transfer
#print axioms thinning
#print axioms capped_witness
#print axioms density_change
#print axioms cost_bound
#print axioms tail_rank
#print axioms packed_price

end Window196
