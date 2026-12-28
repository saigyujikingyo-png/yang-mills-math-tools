import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Shelter246

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}

theorem restore_wall (hw : w = a + c) (hc : -v ≤ c) : a - v ≤ w := by linarith
theorem cap_delete (he : d = p + a) (ha : -v ≤ a) : p ≤ d + v := by linarith
theorem cap_wall (hp : p ≤ d + v) (hw : w ≤ p + j + 6*v) :
    w ≤ d + j + 7*v := by linarith
theorem wall_gate (hw : w ≤ d + j + 7*v) (hd : d ≤ b) (hb : b + j + 7*v < s) :
    w < s := by linarith
theorem inner_gate (hw : w ≤ x + k + 9*v) (hx : x ≤ p + j + 6*v)
    (hp : p ≤ d + v) : w ≤ d + j + k + 16*v := by linarith
theorem inner_reject (hw : w ≤ d + j + k + 16*v) (ht : b+j+k+16*v < w) :
    b < d := by linarith
theorem loss_union (ha : a ≤ 8*v) (hb : b ≤ 4*v) (hc : c ≤ v) :
    a + b + c ≤ 13*v := by linarith

theorem nesting_sub (he : a + d - e ≤ b) : d ≤ b - a + e := by linarith
theorem nesting_menu (he : d ≤ b - a + e) (hf : f ≤ c - b + h) :
    d + f ≤ c - a + e + h := by linarith
theorem nested_limit (he : d ≤ b - a) (ha : x ≤ a) (hb : b ≤ x + e) :
    d ≤ e := by linarith
theorem count_hits (n : ℕ) : (n : ℝ) ≤ 1 + (n:ℝ)*((n:ℝ)-1)/2 := by
  rcases n with _|n
  · norm_num
  rcases n with _|n
  · norm_num
  push_cast
  nlinarith [show 0 ≤ (n:ℝ) by positivity]

theorem pack (s : ℕ → ℝ) (t : ℕ → ℝ) (N : ℕ)
    (hi : ∀ i < N, t i ≤ s i - s (i+1)) :
    ∑ i ∈ Finset.range N, t i ≤ s 0 - s N := by
  induction N with
  | zero => simp
  | succ N ih =>
    have h1 := ih (fun i h => hi i (Nat.lt_succ_of_lt h))
    have h2 := hi N (Nat.lt_succ_self N)
    rw [Finset.sum_range_succ]
    linarith
theorem pack_menu (t : ℕ → ℝ) (N : ℕ) (ht : ∑ i ∈ Finset.range N, t i ≤ p)
    (hN : 0 < (N:ℝ)) : (∑ i ∈ Finset.range N, t i) / N ≤ p / N :=
  div_le_div_of_nonneg_right ht hN.le
theorem pack_sharp (p : ℝ) (N : ℕ) (hN : 0 < (N:ℝ)) :
    (N:ℝ)*(p/N) = p := by field_simp
theorem disjoint_mass (hab : a+b-c ≤ p) (hc : c ≤ e) :
    a + b ≤ p + e := by linarith
theorem mirror_mass (hab : a+b ≤ p+e) (ht : a-b ≤ f) :
    a ≤ p/2 + (e+f)/2 := by linarith
theorem mirror_union (hab : a+b-c ≤ p) (hc : c ≤ e) (hb : a=b) :
    a ≤ (p+e)/2 := by linarith
theorem untagged_gate (ht : 1-p + a ≤ 1-p/2) : a ≤ p/2 := by linarith
theorem remove_untagged (hd : a ≤ 1-p + b) (hb : b ≤ p/2) :
    a ≤ 1-p/2 := by linarith

theorem promote (hs : t=d+i) (hi : i ≤ j+2*v) : t ≤ d+j+2*v := by linarith
theorem data_chain (he : t-u = a+b+c) (ha : -v ≤ a)
    (hb : -v ≤ b) (hc : -v ≤ c) : u ≤ t+3*v := by linarith
theorem data_drop (he : t-u = a+b) (ha : -v ≤ a)
    (hb : -v ≤ b) : u ≤ t+2*v := by linarith
theorem data_total (ht : t ≤ d+j+2*v) (hu : u ≤ t+3*v) :
    u ≤ d+j+5*v := by linarith
theorem two_channel (hl : u ≤ a+j+5*v) (hr : w ≤ b+k+5*v)
    (hs : u + w - t = x + y + z) (hx : -v ≤ x) (hy : -v ≤ y)
    (hz : -v ≤ z) : t ≤ a+b+j+k+13*v := by linarith
theorem two_fail (ht : t ≤ a+b+j+k+13*v) (ha : a ≤ c) (hb : b ≤ d)
    (hs : c+d+j+k+13*v < t) : False := by linarith
theorem rectangle (hu : l < u) (hd : d < t) (hl : 2*l < t) (he : d < 2*u) :
    max d (2*l) < min t (2*u) := by
  rw [max_lt_iff, lt_min_iff, lt_min_iff]
  constructor <;> constructor <;> linarith
theorem common_core (hu : 2*l < d) (hv : d < 2*u) :
    l < d/2 ∧ d/2 < u ∧ d-u < d/2 ∧ d/2 < d-l := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith
theorem split_add (x y a b : ℝ) (hx : 0 < x) (hy : 0 < y)
    (hb : 0 < b) : (a*x/(b*y))*(y/x)=a/b := by field_simp
theorem score_swap (x y a b c d : ℝ) (hx : 0 < x) (hy : 0 < y)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    (x*b/(a*y))*(y*d/(b*c)) = x*d/(a*c) := by field_simp
theorem moving_slots (p : ℝ) (n : ℕ) (hn : 1 < (n:ℝ)) (hp : 0 < p) :
    p < (n:ℝ)*p := by nlinarith

#print axioms restore_wall
#print axioms cap_delete
#print axioms cap_wall
#print axioms wall_gate
#print axioms inner_gate
#print axioms inner_reject
#print axioms loss_union
#print axioms nesting_sub
#print axioms nesting_menu
#print axioms nested_limit
#print axioms count_hits
#print axioms pack
#print axioms pack_menu
#print axioms pack_sharp
#print axioms disjoint_mass
#print axioms mirror_mass
#print axioms mirror_union
#print axioms untagged_gate
#print axioms remove_untagged
#print axioms promote
#print axioms data_chain
#print axioms data_drop
#print axioms data_total
#print axioms two_channel
#print axioms two_fail
#print axioms rectangle
#print axioms common_core
#print axioms split_add
#print axioms score_swap
#print axioms moving_slots

end Shelter246
