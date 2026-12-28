import Mathlib.Analysis.MeanInequalities
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite identities of COC. The operators, conditional laws and limits are in README.md. -/
noncomputable section
namespace Cocycle251
open Finset

variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}

/- Two coupled changes on one diameter are one change on the next. -/
theorem reference_chain (w v u a b c : ℝ)
    (h₁ : a=u-w) (h₂ : b=v-w) (h₃ : c=u-v) :
    a-b=c := by linarith

theorem no_double_change (h : |a-b| ≤ 1) (h' : a-b=x-y)
    (hx : 1 ≤ x) (hy : y ≤ -1) : False := by
  linarith [(abs_le.mp h).2]

theorem two_signs (h : p=r/2) (h' : q=r/2) :
    p*q+q*p=r^2/2 := by rw [h,h']; ring

theorem quarter_loss (h₁ : x^2 ≤ y) (h₂ : y/2 ≤ 4*p) :
    x^2 ≤ 8*p := by linarith

theorem binary_mode (h : 0 ≤ p) (h' : p ≤ 1) :
    min p (1-p) ≤ 2*p*(1-p) := by
  rcases le_total p (1-p) with ha|ha
  · rw [min_eq_left ha]; nlinarith
  · rw [min_eq_right ha]; nlinarith

theorem midpoint_budget (h : r ≤ a) (h' : x ≤ 2*r)
    (hh : y ≤ e + z + 2*x) : y ≤ e + 4*a + z := by linarith

theorem two_reveals (hp : p ≤ 1) (hq : 0 ≤ q) (hp' : 0 ≤ p) (hq' : q ≤ 1) :
    |2*p*(1-p)-2*q*(1-q)| ≤ 2*|p-q| := by
  have h : |1-p-q| ≤ 1 := abs_le.mpr ⟨by linarith,by linarith⟩
  rw [show 2*p*(1-p)-2*q*(1-q)=2*(p-q)*(1-p-q) by ring,abs_mul,abs_mul]
  norm_num
  nlinarith [mul_le_mul_of_nonneg_left h (abs_nonneg (p-q))]

/- A genuine rectangular difference, its orientation average and the obstruction. -/
section Shapes
variable {α : Type*}

def diff (H : α → α → α → ℝ) (a b c d : α) := H a b c - H a d c
def rect (F : α → α → ℝ) (a b c d : α) :=
  F a b - F a d - F c b + F c d
def edge (F : α → α → ℝ) (a b : α) := (F a b - F b a)/2
def loop (G : α → α → ℝ) (a b c d : α) := G a b + G b c + G c d + G d a

theorem anchor (H : α → α → α → ℝ) (a b c d w : α)
    (h₁ : diff H a b c d = diff H b c d a)
    (h₂ : diff H a b w d = diff H b w d a)
    (h₃ : diff H c b w d = diff H b w d c) :
    diff H a b c d = rect (fun x y => H x y w) a b c d := by
  unfold rect
  unfold diff at *
  linarith

theorem rotate (F : α → α → ℝ) (a b c d : α) :
    (rect F a b c d + rect F b c d a)/2 = loop (edge F) a b c d := by
  unfold rect loop edge
  ring

theorem opposite (G : α → α → ℝ) (a b : α) : edge G a b = -edge G b a := by
  unfold edge; ring

theorem alternating_forbidden (F : α → α → ℝ) (a b c d : α)
    (h : |rect F a b c d| ≤ 1)
    (h₁ : F a b = 1) (h₂ : F a d = 0) (h₃ : F c b = 0)
    (h₄ : F c d = 1) : False := by
  unfold rect at h
  rw [h₁,h₂,h₃,h₄] at h
  norm_num at h

theorem torus_zero [Fintype α] (G : α → α → ℝ)
    (hz : ∀ x y, G x y = -G y x) (P Q : Equiv.Perm α)
    (hc : ∀ x, P (Q x) = Q (P x)) :
    ∑ x, loop G x (P x) (P (Q x)) (Q x) = 0 := by
  let b : α → ℝ := fun x => G x (P x)
  let d : α → ℝ := fun x => G x (Q x)
  have hh (x : α) :
      loop G x (P x) (P (Q x)) (Q x) =
      b x + d (P x) - b (Q x) - d x := by
    unfold loop
    rw [hz (P (Q x)) (Q x), hz (Q x) x]
    have hs : G (P x) (P (Q x)) = d (P x) := by
      unfold d; rw [hc x]
    rw [hs]
    unfold b d; ring
  simp_rw [hh]
  rw [sum_sub_distrib, sum_sub_distrib, sum_add_distrib, Equiv.sum_comp P d,
      Equiv.sum_comp Q b]
  ring

end Shapes

theorem row_order (h : a ≤ b) (h' : 0 ≤ a) : a^2 ≤ a*b := by
  nlinarith

theorem order_distance :
    a+b=|a-b|+2*(min a b) := by
  rcases le_total a b with h|h
  · rw [min_eq_left h, abs_of_nonpos (sub_nonpos.mpr h)]; ring
  · rw [min_eq_right h, abs_of_nonneg (sub_nonneg.mpr h)]; ring

theorem rectangle_rate (h : |x-4*y| ≤ d) (h' : y ≤ z/2) :
    (x-d)/2 ≤ z := by linarith [(abs_le.mp h).2]

/- The min estimate and local trace estimates. -/
theorem min_major (ha : 0 ≤ a) (hb : 0 ≤ b) :
    a*b ≤ min a b * (a+b) := by
  rcases le_total a b with h|h
  · rw [min_eq_left h]; nlinarith
  · rw [min_eq_right h]; nlinarith

theorem inner_min {α : Type*} [Fintype α] (F G : α → ℝ)
    (hf : ∀ i, 0 ≤ F i) (hg : ∀ i, 0 ≤ G i)
    (h : ∑ i, (F i + G i)^2 ≤ 4) :
    (∑ i, F i * G i)^2 ≤ 4 * ∑ i, (min (F i) (G i))^2 := by
  have h₀ : 0 ≤ ∑ i, F i * G i :=
    sum_nonneg (fun i _ => mul_nonneg (hf i) (hg i))
  have h₁ := sum_le_sum (s := (univ : Finset α)) (fun i _ => min_major (hf i) (hg i))
  have h₂ := Finset.sum_mul_sq_le_sq_mul_sq univ
    (fun i => min (F i) (G i)) (fun i => F i + G i)
  calc
    _ ≤ _ := (pow_le_pow_left₀ h₀ h₁ 2).trans h₂
    _ ≤ _ := by rw [mul_comm (4:ℝ)]; exact mul_le_mul_of_nonneg_left h (by positivity)

theorem short_time (h : a^2 ≤ 4*b) (h' : b^2 ≤ c) :
    a^4 ≤ 16*c := by
  have hh := pow_le_pow_left₀ (sq_nonneg a) h 2
  nlinarith

theorem active_diameter (h : d ≤ x+(1-q)/2) (h' : (1-p)^2 ≤ q) :
    1 - Real.sqrt (1-2*d+2*x) ≤ p := by
  have hh : (1-p)^2 ≤ 1-2*d+2*x := by linarith
  have h₀ := Real.sqrt_nonneg (1-2*d+2*x)
  have h₁ := Real.sq_sqrt ((sq_nonneg _).trans hh)
  nlinarith

theorem active_equality (h : d ≤ x+(1-q)/2) (h' : (1-p)^2 ≤ q)
    (hd : d = 1/2) (hx : x = 0) : p = 1 := by
  nlinarith [sq_nonneg (1-p)]

theorem rectangular_support (K : α → β → ℝ)
    (h : ∀ i j b c, 0 < K i b → 0 < K j b → 0 < K j c → 0 < K i c)
    (i j : α) (b : β) (hi : 0 < K i b) (hj : 0 < K j b) :
    ∀ c, 0 < K i c ↔ 0 < K j c :=
  fun c => ⟨h j i b c hj hi, h i j b c hi hj⟩

theorem local_gate (h : 0 < d)
    (h1 : x ≤ d*n) (h2 : a*n ≤ y) (ha : 0 ≤ a) :
    a*x ≤ d*y := by
  nlinarith [mul_le_mul_of_nonneg_left h1 ha, mul_le_mul_of_nonneg_left h2 h.le]

theorem anchor_clip (ha : 0 < a) (hb : 0 < b) (hh : b ≤ m) (hi : c ≤ m)
    (hc : 0 ≤ c) (hd : a ≤ d) : b*c/d ≤ m^2/a := by
  rw [div_le_div_iff₀ (ha.trans_le hd) ha]
  have hp := mul_le_mul hh hi hc (hb.le.trans hh)
  nlinarith [mul_le_mul_of_nonneg_right hp ha.le, mul_le_mul_of_nonneg_left hd (sq_nonneg m)]

section Bridges
variable {α : Type*} [Fintype α]

def inserted (L : α → α → ℝ) (F : α → ℝ) (i j : α) :=
  ∑ a, L i a * F a * L j a

theorem overlap (L : α → α → ℝ) (F G : α → ℝ) :
    (∑ i, ∑ j, inserted L F i j * inserted L G i j) =
    ∑ a, ∑ b, F a * G b * (∑ i, L i a * L i b)^2 := by
  let W := fun (i j a b : α) => (L i a * F a * L j a) * (L i b * G b * L j b)
  have h₁ (i j : α) : inserted L F i j * inserted L G i j =
      ∑ a, ∑ b, W i j a b := by
    unfold inserted W
    simp_rw [Finset.sum_mul, Finset.mul_sum]
  have h₂ (a b : α) : F a * G b * (∑ i, L i a * L i b)^2 =
      ∑ i, ∑ j, W i j a b := by
    rw [sq]
    simp_rw [Finset.sum_mul, Finset.mul_sum]
    exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by unfold W; ring
  simp_rw [h₁,h₂]
  have h₃ (i : α) : (∑ j, ∑ a, ∑ b, W i j a b) =
      ∑ a, ∑ b, ∑ j, W i j a b := by
    rw [sum_comm]
    exact sum_congr rfl fun _ _ => sum_comm
  simp_rw [h₃]
  rw [sum_comm]
  exact sum_congr rfl fun _ _ => sum_comm

theorem overlap_price (F G K : α → ℝ) (hf : ∀ i, 0 ≤ F i)
    (hg : ∀ i, 0 ≤ G i) (hk : ∀ i, 0 < K i) :
    (∑ i, F i * G i)^2 ≤ (∑ i, F i*G i/K i * F i) * ∑ i, K i*G i := by
  let A := fun i => Real.sqrt (F i*G i/K i * F i)
  let B := fun i => Real.sqrt (K i*G i)
  have h₁ (i : α) : A i * B i = F i * G i := by
    have hp := hf i
    have hq := hg i
    have ht := hk i
    unfold A B
    rw [← Real.sqrt_mul (by positivity),
      show F i*G i/K i * F i * (K i*G i) = (F i * G i)^2 by field_simp,
      Real.sqrt_sq (by positivity)]
  have h₂ (i : α) : (A i)^2 = F i*G i/K i*F i := by
    have hp := hf i
    have hq := hg i
    have ht := hk i
    exact Real.sq_sqrt (by positivity)
  have h₃ (i : α) : (B i)^2 = K i * G i :=
    Real.sq_sqrt (mul_nonneg (hk i).le (hg i))
  have h := Finset.sum_mul_sq_le_sq_mul_sq univ A B
  simp_rw [h₁,h₂,h₃] at h
  exact h

end Bridges

theorem finite_trace (hc : 0 < c) (h : x^2 ≤ y*c)
    (h' : y ≤ z + e) (h'' : z^2 ≤ m*w) (hr : 0 ≤ x^2/c-e) :
    (x^2/c-e)^2 ≤ m*w := by
  have hu : x^2/c ≤ y := (div_le_iff₀ hc).mpr h
  exact (pow_le_pow_left₀ hr (by linarith : x^2/c-e ≤ z) 2).trans h''

theorem pressure (h : a < b) (h' : b ≤ c)
    (hs : 1 ≤ y-x) (hc : (b-a)*(z-y) ≥ (c-b)*(y-x)) :
    z ≥ y+(c-b)/(b-a) := by
  have hh : 0 < b-a := sub_pos.mpr h
  have hw : (c-b)/(b-a) ≤ z-y := by
    rw [div_le_iff₀ hh]
    nlinarith [mul_le_mul_of_nonneg_left hs (sub_nonneg.mpr h')]
  linarith

theorem swap_ratio (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hr : 0 < r) (hs : 0 < s) :
    ((a*p*b)*(c*q*d))/((a*r*b)*(c*s*d)) = p*q/(r*s) := by field_simp

theorem two_lips (h : x ≤ m) (h' : y ≤ m) (hd : 2*m < x+y) : False := by
  linarith
#print axioms reference_chain
#print axioms no_double_change
#print axioms two_signs
#print axioms quarter_loss
#print axioms binary_mode
#print axioms midpoint_budget
#print axioms two_reveals
#print axioms anchor
#print axioms rotate
#print axioms opposite
#print axioms alternating_forbidden
#print axioms torus_zero
#print axioms row_order
#print axioms order_distance
#print axioms rectangle_rate
#print axioms min_major
#print axioms inner_min
#print axioms short_time
#print axioms active_diameter
#print axioms active_equality
#print axioms rectangular_support
#print axioms local_gate
#print axioms anchor_clip
#print axioms overlap
#print axioms overlap_price
#print axioms finite_trace
#print axioms pressure
#print axioms swap_ratio
#print axioms two_lips
end Cocycle251
