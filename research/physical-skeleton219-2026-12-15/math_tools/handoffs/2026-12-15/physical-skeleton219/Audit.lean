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
namespace Skeleton219

open Finset


def mass {α : Type*} [Fintype α] (μ f : α → ℝ) : ℝ := ∑ x, μ x * f x

theorem mass_mono {α : Type*} [Fintype α] (μ f g : α → ℝ)
    (hp : ∀ x, 0 ≤ μ x) (h : ∀ x, f x ≤ g x) :
    mass μ f ≤ mass μ g := by
  exact Finset.sum_le_sum fun x _ => mul_le_mul_of_nonneg_left (h x) (hp x)

theorem mass_scaled {α : Type*} [Fintype α] (μ f : α → ℝ) (s : ℝ) :
    mass μ (fun x => s * f x) = s * mass μ f := by
  unfold mass
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl fun x _ => by ring

theorem tower_kernel {α β γ : Type*} [Fintype α] [Fintype β] [Fintype γ]
    (p : α → ℝ) (k : α → β → ℝ) (h : β → γ → ℝ) (f : γ → ℝ) :
    mass p (fun x => mass (k x) (fun y => mass (h y) f)) =
      ∑ y, (∑ x, p x * k x y) * mass (h y) f := by
  unfold mass
  simp only [Finset.mul_sum, Finset.sum_mul, mul_assoc]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun y _ => Finset.sum_comm

theorem cross_map {α β : Type*} [Fintype α] [Fintype β]
    (p : α → ℝ) (q : β → ℝ) (h : α → β → ℝ) :
    mass p (fun x => mass q (h x)) =
    mass q (fun y => mass p (fun x => h x y)) := by
  unfold mass
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun y _ =>
    Finset.sum_congr rfl fun x _ => by ring

theorem outside_bridge {α β : Type*} [Fintype α] [Fintype β]
    (p : α → ℝ) (q : β → ℝ) (h : α → β → ℝ) (z : ℝ) :
    mass p (fun x => mass q (h x) * z) =
    mass q (fun y => mass p (fun x => h x y)) * z := by
  rw [← cross_map]
  simp only [mass, Finset.sum_mul, mul_assoc]

theorem first_stop {ι : Type*} [Fintype ι] (μ q : ι → ℝ)
    (hp : ∀ i, 0 ≤ μ i) (hu : ∑ i, μ i ≤ 1)
    {s : ℝ} (hs : 0 ≤ s) (hit : ∀ i, q i ≤ s) : mass μ q ≤ s := by
  calc
    _ ≤ ∑ i, μ i * s := Finset.sum_le_sum fun i _ =>
      mul_le_mul_of_nonneg_left (hit i) (hp i)
    _ = (∑ i, μ i) * s := (Finset.sum_mul _ _ _).symm
    _ ≤ s := mul_le_of_le_one_left hs hu

theorem posterior_lower {α : Type*} [Fintype α]
    (μ q good : α → ℝ) (hp : ∀ i, 0 ≤ μ i) {s : ℝ}
    (hit : ∀ i, s * good i ≤ q i) :
    s * mass μ good ≤ mass μ q := by
  rw [← mass_scaled]
  exact mass_mono _ _ _ hp hit

theorem reverse_hit {a b c s t : ℝ} (hs : 0 < s)
    (h1 : s*b ≤ a) (h2 : a < s*t) (h3 : c ≤ b) :
    c < t := by
  exact lt_of_le_of_lt h3 (lt_of_mul_lt_mul_left (lt_of_le_of_lt h1 h2) hs.le)

theorem true_everywhere {b f g s t : ℝ} (h : b ≤ f+g) (hf : f ≤ s)
    (hg : g ≤ t) : b ≤ s+t := by linarith

theorem mean_same_threshold {t : ℝ} (ht : 0 ≤ t) :
    Real.sqrt t * Real.sqrt t = t := Real.mul_self_sqrt ht

theorem first_high {α : Type*} [Fintype α] (w f : α → ℝ)
    (hw : ∀ i, 0 ≤ w i) {t : ℝ} (ht : ∀ i, t ≤ f i)
    {b : ℝ} (bnd : mass w f ≤ b) : (∑ i, w i) * t ≤ b := by
  rw [Finset.sum_mul]
  exact le_trans (Finset.sum_le_sum fun i _ =>
    mul_le_mul_of_nonneg_left (ht i) (hw i)) bnd

theorem truncated_hit {r u : ℝ} :
    r ≤ u/2 + max (r-u/2) 0 := by linarith [le_max_left (r-u/2) (0:ℝ)]

theorem second_hit {p t b : ℝ} (ht : 0 < t)
    (h : p*(t/2) ≤ b) : p ≤ 2*b/t := by
  rw [le_div_iff₀ ht]; linarith

theorem two_maxima {a b c d : ℝ} (hc : 0 ≤ c)
    (h : b ≤ a*c) (k : a ≤ d*c) : b ≤ d*c^2 := by
  nlinarith [mul_le_mul_of_nonneg_right k hc]

theorem true_and_false {α : Type*} [Fintype α]
    (p : α → ℝ) (e hit : ℝ) (fp : ∀ i, p i ≤ hit)
    {s t : ℝ} (h : e ≤ s + ∑ i, p i) (ht : s ≤ t) :
    e ≤ t + (Fintype.card α : ℝ) * hit := by
  have hh := Finset.sum_le_sum (s := (Finset.univ : Finset α)) (fun i _ => fp i)
  simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul] at hh
  linarith

theorem tv_hit {v u t : ℝ} (ht : t ≤ u) (d : |u-v| ≤ t/2) :
    t/2 ≤ v := by linarith [le_abs_self (u-v)]

theorem bias_split {a b c d e p : ℝ}
    (ha : 0 ≤ a) (h : p ≤ b+c) (hc : c ≤ a*d) (hd : d ≤ e) :
    p ≤ b+a*e := by linarith [mul_le_mul_of_nonneg_left hd ha]

theorem proposal_count {p v a b e : ℝ} (h : p ≤ 1-v+a)
    (q : 1-v-b ≤ p) (g : a ≤ e) (f : b ≤ e) :
    |p-(1-v)| ≤ e := by rw [abs_le]; constructor <;> linarith


theorem crossed_min {a b r : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (ha' : a ≤ r) (hb' : b ≤ r) : a*b ≤ r * min a b := by
  rcases le_total a b with h | h
  · rw [min_eq_left h, mul_comm r]; exact mul_le_mul_of_nonneg_left hb' ha
  · rw [min_eq_right h]; exact mul_le_mul_of_nonneg_right ha' hb

theorem square_gram {ι : Type*} [Fintype ι] (w f : ι → ℝ)
    (hw : ∀ i, 0 ≤ w i) (h : ∑ i, w i = 1) :
    (mass w f)^2 ≤ mass w (fun i => (f i)^2) := by
  let t := mass w f
  have ht : 0 ≤ ∑ i, w i*(f i-t)^2 :=
    Finset.sum_nonneg fun i _ => mul_nonneg (hw i) (sq_nonneg _)
  have hr : (∑ i, w i*(f i-t)^2) =
      mass w (fun i => (f i)^2) - 2*t*mass w f + t^2*(∑ i, w i) := by
    simp only [mass, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro i _
    ring
  rw [hr, h] at ht
  dsimp [t] at ht
  linarith

theorem four_cycle {α β : Type*} [Fintype α] [Fintype β]
    (p : α → ℝ) (q : β → ℝ) (f : α → β → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ j, 0 ≤ q j) (hp1 : ∑ i, p i = 1)
    (hq1 : ∑ j, q j = 1) :
    (mass p (fun i => mass q (f i)))^4 ≤
      mass q (fun j => mass q (fun k =>
        (mass p (fun i => f i j * f i k)) ^ 2)) := by
  let g (j k : β) := mass p (fun i => f i j*f i k)
  let v i := mass q (f i)
  have ha : mass q (fun j => mass q (g j)) = mass p (fun i => (v i)^2) := by
    have priv (j : β) : mass q (g j) = mass p (fun i => f i j * v i) := by
      unfold g
      rw [cross_map q p (fun k i => f i j * f i k)]
      apply Finset.sum_congr rfl
      intro i _
      exact congrArg (fun t => p i * t) (mass_scaled q (f i) (f i j))
    simp only [priv]
    rw [cross_map q p (fun j i => f i j * v i)]
    apply Finset.sum_congr rfl
    intro i _
    dsimp [mass, v]
    rw [sq, Finset.sum_mul]
    congr 1
    apply Finset.sum_congr rfl
    intro j _
    ring
  have hb := square_gram p v hp hp1
  rw [← ha] at hb
  have hc := square_gram q (fun j => mass q (g j)) hq hq1
  have hd := mass_mono q _ _ hq (fun j => square_gram q (g j) hq hq1)
  calc
    _ = ((mass p v)^2)^2 := by dsimp [v]; ring
    _ ≤ (mass q (fun j => mass q (g j)))^2 := by
      exact pow_le_pow_left₀ (sq_nonneg _) hb 2
    _ ≤ _ := hc.trans hd

theorem three_power {a b ε : ℝ} (ha : 0 < a) (hi : a^4 ≤ b^2*(a*ε)) :
    a^3 ≤ b^2*ε := by
  apply le_of_mul_le_mul_left _ ha
  nlinarith

theorem neutral_price {D t y h p z g : ℝ}
    (v : D ≥ y-1-h-2*t-3*p-2*(1+g)-g)
    (a : t ≤ z) (b : p ≤ 1.37+z) (c : g ≤ 0.70) :
    y ≤ D+h+5*z+10 := by linarith

theorem tilted_price {D t y h p z g G : ℝ}
    (v : D ≥ y-1-h-2*t-3*p-2*(1+g+G)-g-2*G)
    (a : t ≤ z) (b : p ≤ 1.37+z) (c : g ≤ 0.70) :
    y ≤ D+h+5*z+10+4*G := by linarith

theorem tilt_back {D x y h z t G : ℝ} (v : y ≤ D+h+5*t+10+4*G)
    (w : x ≤ y+1.4+G) (b : 5*t ≤ 5*z+4.5+3*G) :
    x ≤ D+h+5*z+20+8*G := by linarith

theorem pointwise_cap {d g δ : ℝ} (hd : δ ≤ d) (h : 0 < δ) :
    d*(g/d)^2 ≤ g^2/δ := by
  have hp : 0 < d := lt_of_lt_of_le h hd
  rw [show d*(g/d)^2 = g^2/d by field_simp]
  exact div_le_div_of_nonneg_left (sq_nonneg g) h hd

theorem with_each_denominator {a b d g : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : 0 < d) (u : a ≤ g/d) (v : b ≤ g/d) : d*a*b ≤ g^2/d := by
  rw [mul_assoc]
  have := mul_le_mul u v hb (ha.trans u)
  apply le_trans (mul_le_mul_of_nonneg_left this h.le)
  rw [← pow_two]; field_simp; exact le_rfl

theorem area_debit {u f g z j v b s : ℝ}
    (hu : u ≤ f+g+z+j+9*v) (hf : f ≤ b+s)
    (hg : g ≤ b+s) (hz : z ≤ b+s) :
    u ≤ 3*(b+s)+j+9*v := by linarith

theorem histogram_debit {u f g z j r a b c : ℝ}
    (hu : u ≤ f+g+z+j+9*r) (hf : f ≤ a+2*r)
    (hg : g ≤ b+2*r) (hz : z ≤ c+2*r) :
    u ≤ a+b+c+j+15*r := by linarith


/- SK30–38. Scalar steps of the two arms and the trace integration. -/
theorem arms_join {x y d : ℝ} (hd : 0 ≤ d) (hD : d ≤ 1)
    (hx : |x - 1| ≤ d/8) (hy : |y - 1| ≤ d/8) : |x*y - 1| ≤ d/2 := by
  have h : |(x - 1)*(y - 1)| ≤ (d/8)*(d/8) := by
    rw [abs_mul]
    exact mul_le_mul hx hy (abs_nonneg _) (by positivity)
  rw [abs_le] at h hx hy ⊢
  constructor <;> nlinarith [mul_le_mul_of_nonneg_left hD hd]

theorem rel_mix {a b x y d : ℝ} (ha : |a-x| ≤ d*x) (hb : |b-y| ≤ d*y) :
    |(a+b)-(x+y)| ≤ d*(x+y) := by
  rw [abs_le] at ha hb ⊢
  constructor <;> linarith

theorem trace_tail {q t : ℝ} (hq : 0 < q) (hle : 2*t ≤ q) :
    q/(q-t) ≤ 2 := by
  rw [div_le_iff₀ (show 0 < q-t by linarith)]
  linarith

theorem rank_slope {k h : ℝ} (hk : 2 ≤ k) (hh : 0 < h) :
    2*h/(2*k-2) ≤ 4*h/k := by
  rw [div_le_div_iff₀ (by linarith) (by linarith)]
  nlinarith [mul_le_mul_of_nonneg_left hk hh.le]

theorem weighted_schur {n : ℕ} (p q : Fin n → ℝ) (d : ℝ)
    (ha : ∀ i, |q i| ≤ d*p i) (hp : ∑ i, p i = 1) :
    ∑ i, |q i| ≤ d := by
  calc
    _ ≤ ∑ i, d*p i := Finset.sum_le_sum fun i _ => ha i
    _ = d := by rw [← Finset.mul_sum, hp, mul_one]

#print axioms mass_mono
#print axioms mass_scaled
#print axioms tower_kernel
#print axioms cross_map
#print axioms outside_bridge
#print axioms first_stop
#print axioms posterior_lower
#print axioms reverse_hit
#print axioms true_everywhere
#print axioms mean_same_threshold
#print axioms first_high
#print axioms truncated_hit
#print axioms second_hit
#print axioms two_maxima
#print axioms true_and_false
#print axioms tv_hit
#print axioms bias_split
#print axioms proposal_count
#print axioms crossed_min
#print axioms square_gram
#print axioms four_cycle
#print axioms three_power
#print axioms neutral_price
#print axioms tilted_price
#print axioms tilt_back
#print axioms pointwise_cap
#print axioms with_each_denominator
#print axioms area_debit
#print axioms histogram_debit
#print axioms arms_join
#print axioms rel_mix
#print axioms trace_tail
#print axioms rank_slope
#print axioms weighted_schur

end Skeleton219
