import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite scalar and sum lemmas for CRN. No continuum limits or field measures. -/
noncomputable section
namespace Curtain246

-- Each argument to md is the log of a marginal density at the same sample.
def md (ab a b o : ℝ) : ℝ := ab + o - a - b

theorem read_second (abx ab ax a bx b x o : ℝ) :
    md abx a bx o = md ab a b o + md abx ab bx b ∧
    md abx a bx o = md ax a x o + md abx ax bx x := by
  unfold md
  constructor <;> ring

theorem change_condition (abx ab ax bx a b x o : ℝ) :
    md abx ax bx x - md ab a b o = md abx ax ab a - md bx x b o := by
  unfold md
  ring

theorem one_hole (score after d e lower u v w cost s : ℝ)
    (hu : score - after = lower - u)
    (he : d + e = v + lower + w) (hb : e ≤ cost + 2*s)
    (h₁ : -s ≤ u) (h₂ : -s ≤ v) (h₃ : -s ≤ w) :
    score ≤ after + d + cost + 5*s := by linarith

theorem two_holes (start mid stop d₁ d₂ c₁ c₂ s : ℝ)
    (hl : start ≤ mid + d₁ + c₁ + 5*s) (hr : mid ≤ stop + d₂ + c₂ + 5*s) :
    start ≤ stop + d₁ + d₂ + (c₁ + c₂) + 10*s := by linarith

-- u and v are the two exterior groups. c and e are the holes in the cap.
theorem middle_decomposition (uvce uc ve uv uvc uve u v o : ℝ) :
    md uvce uc ve o =
      md uvce uvc uve uv + md uvc uc v o + md uve u ve o - md uv u v o := by
  unfold md
  ring

theorem five_terms (full ll rr l r lr lry lrx llr lrr lxrr lrxy o : ℝ) :
    md full ll rr o - md lrxy lrx lry lr =
      md lr l r o + md lrr lr rr r + md llr ll lr l +
      md lxrr lrxy lrr lry + md full llr lxrr lrx := by
  unfold md
  ring

theorem cap_cost (t score d a b m n c₁ c₂ s : ℝ)
    (he : t = d + a + b - m) (hl : t - score = n)
    (ha : a ≤ c₁ + 2*s) (hb : b ≤ c₂ + 2*s) (hm : -s ≤ m) (hn : -5*s ≤ n) :
    score ≤ d + (c₁ + c₂) + 10*s := by linarith

theorem add_middle (base after full x y z s : ℝ)
    (hu : base - after = x - y) (hv : full = z + x) (hy : -s ≤ y) (hz : -s ≤ z) :
    base ≤ after + full + 2*s := by linarith

theorem two_separators (full phi psi z a b cost s : ℝ)
    (ha : full + a = phi) (hb : full + b = psi + z)
    (hl : -s ≤ a) (hr : -s ≤ b) (hg : z ≤ cost + 2*s) (hs : 0 ≤ s) :
    full ≤ min psi phi + max 0 cost + 3*s := by
  rcases le_total psi phi with h | h
  · rw [min_eq_left h]
    linarith [le_max_right (0:ℝ) cost]
  · rw [min_eq_right h]
    linarith [le_max_left (0:ℝ) cost]

theorem finite_bound (a a₁ a₂ d e m p h full c₁ c₂ c₃ s : ℝ)
    (ha : a ≤ a₁ + d + e + c₁ + 10*s)
    (hb : a₁ ≤ a₂ + full + 2*s) (hc : a₂ ≤ m + c₂ + 10*s)
    (hd : full ≤ min p h + max 0 c₃ + 3*s) :
    a ≤ d + e + m + min p h + (c₁ + c₂ + max 0 c₃) + 25*s := by linarith

theorem low_middle (a d e m p h k s b w rem : ℝ)
    (hc : a ≤ d + e + m + min p h + k + 25*s)
    (hl : d ≤ b) (hr : e ≤ b) (hd : m + rem ≤ b) (hn : -s ≤ rem)
    (hw : min p h ≤ w) :
    a ≤ 3*b + w + k + 26*s := by linarith

-- First three terms in the binomial distribution with n+2 trials.
def firstThree (n : ℕ) (z : ℝ) : ℝ :=
    (1-z)^(n+2) + (n+2:ℝ)*z*(1-z)^(n+1) +
      (n+2:ℝ)*(n+1:ℝ)/2*z^2*(1-z)^n

theorem binomial_step (n : ℕ) (z : ℝ) :
    firstThree (n+1) z = firstThree n z - (n+2:ℝ)*(n+1:ℝ)/2*z^3*(1-z)^n := by
  unfold firstThree
  simp only [Nat.cast_succ, pow_succ]
  ring

theorem binomial_bound (n : ℕ) (z : ℝ) (hz : 0 ≤ z) (hu : z ≤ 1) :
    firstThree n z ≤ 1 := by
  induction n with
  | zero =>
    unfold firstThree
    simp only [Nat.cast_zero, zero_add, pow_zero]
    exact le_of_eq (by ring)
  | succ n ih =>
    rw [binomial_step]
    have h := sub_nonneg.mpr hu
    exact le_trans (sub_le_self _ (by positivity)) ih

theorem middle_loss (n : ℕ) (z : ℝ) (hz : 0 ≤ z) (hu : z ≤ 1) :
    z^2*(1-z)^n ≤ 4/(n+2:ℝ)^2 := by
  have hb := binomial_bound n z hz hu
  unfold firstThree at hb
  have h := sub_nonneg.mpr hu
  have h₁ : 0 ≤ (1-z)^(n+2) := by positivity
  have h₂ : 0 ≤ (n+2:ℝ)*z*(1-z)^(n+1) := by positivity
  have h₃ : 0 ≤ (n:ℝ)*(n+2:ℝ)*z^2*(1-z)^n := by positivity
  apply (le_div_iff₀ (by positivity : (0:ℝ) < (n+2:ℝ)^2)).mpr
  linarith only [hb, h₁, h₂, h₃]

theorem weighted_square {α : Type*} (u : Finset α) (p x : α → ℝ)
    (hp : ∀ i ∈ u, 0 ≤ p i) (hs : ∑ i ∈ u, p i = 1) :
    (∑ i ∈ u, p i * x i)^2 ≤ ∑ i ∈ u, p i * (x i)^2 := by
  let a := ∑ i ∈ u, p i * x i
  have h : 0 ≤ ∑ i ∈ u, p i * (x i - a)^2 :=
    Finset.sum_nonneg (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
  have eq : ∑ i ∈ u, p i * (x i - a)^2 =
      ∑ i ∈ u, (p i * (x i)^2 - 2*a*(p i*x i) + a^2*p i) := by
    apply Finset.sum_congr rfl
    intro i _
    ring
  rw [eq, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
      ← Finset.mul_sum, hs] at h
  change a^2 ≤ _
  change 0 ≤ _ - 2*a*a + a^2*1 at h
  linarith

theorem occupancy {α : Type*} (u : Finset α) (p z : α → ℝ) (n : ℕ)
    (hp : ∀ i ∈ u, 0 ≤ p i) (hs : ∑ i ∈ u, p i = 1)
    (hz : ∀ i ∈ u, 0 ≤ z i ∧ z i ≤ 1) :
    (∑ i ∈ u, p i * z i)^2 - 4/(n+2:ℝ)^2 ≤
      ∑ i ∈ u, p i * (z i)^2 * (1-(1-z i)^n) := by
  have h := weighted_square u p z hp hs
  calc
    _ ≤ (∑ i ∈ u, p i * (z i)^2) - (∑ i ∈ u, p i) * (4/(n+2:ℝ)^2) := by
      rw [hs, one_mul]
      linarith only [h]
    _ ≤ _ := by
      rw [Finset.sum_mul, ← Finset.sum_sub_distrib]
      apply Finset.sum_le_sum
      intro i hi
      have hm := mul_le_mul_of_nonneg_left
        (middle_loss n (z i) (hz i hi).1 (hz i hi).2) (hp i hi)
      linarith


theorem compare_square (q z err : ℝ) (hq : 0 ≤ q) (hz : 0 ≤ z)
    (uq : q ≤ 1) (uz : z ≤ 1) (hd : q - z ≤ err) (he : 0 ≤ err) :
    q^2 ≤ z^2 + 2*err := by
  nlinarith [mul_le_mul_of_nonneg_right hd (add_nonneg hq hz),
    mul_le_mul_of_nonneg_left (add_le_add uq uz) he]

theorem short_transfer (x η c q e : ℝ) (hc : 0 ≤ c) (h : x ≤ η + c*q) (b : q^2 ≤ e) :
    x ≤ η + c*Real.sqrt e := by
  have he := le_trans (sq_nonneg q) b
  have hq : q ≤ Real.sqrt e := by
    nlinarith [Real.sq_sqrt he, Real.sqrt_nonneg e]
  exact le_trans h (add_le_add le_rfl (mul_le_mul_of_nonneg_left hq hc))

theorem unmatched_neighbours (z z' z'' δ : ℝ)
    (hl : δ < z ∧ z' ≤ δ) (hr : δ < z' ∧ z'' ≤ δ) : False :=
  (not_lt_of_ge hl.2) hr.1

theorem permuted_tail (z z' δ : ℝ) (n : ℕ) (hδ : δ ≤ z') (hu : z' ≤ 1) :
    z^2 * (1-(1-δ)^n) ≤ z^2 * (1-(1-z')^n) := by
  have h := pow_le_pow_left₀ (sub_nonneg.mpr hu)
    (sub_le_sub_left hδ (1:ℝ)) n
  exact mul_le_mul_of_nonneg_left (sub_le_sub_left h 1) (sq_nonneg z)

-- The repeated sample can be integrated out in the upper estimate.
theorem swap_cap (p₁₁ p₁₂ p₂₁ p₂₂ : ℝ) (h₁ : 0 < p₁₁) (h₂ : 0 < p₂₂) :
    p₁₁ * p₂₂ * min 1 (p₁₂*p₂₁/(p₁₁*p₂₂)) = min (p₁₁*p₂₂) (p₁₂*p₂₁) := by
  have h := mul_pos h₁ h₂
  rw [mul_min_of_nonneg _ _ h.le, mul_one, mul_div_cancel₀ _ h.ne']

theorem four_entry (x y u v k : ℝ)
    (hx : 0 ≤ x ∧ x ≤ k) (hy : 0 ≤ y ∧ y ≤ k)
    (hu : 0 ≤ u ∧ u ≤ k) (hv : 0 ≤ v ∧ v ≤ k) :
    x*y*u*v ≤ k^2 * min (x*y) (u*v) := by
  have hxy : x*y ≤ k^2 := by
    rw [sq]
    exact mul_le_mul hx.2 hy.2 hy.1 (le_trans hx.1 hx.2)
  have huv : u*v ≤ k^2 := by
    rw [sq]
    exact mul_le_mul hu.2 hv.2 hv.1 (le_trans hu.1 hu.2)
  rcases le_total (x*y) (u*v) with h | h
  · rw [min_eq_left h]
    linarith only [mul_le_mul_of_nonneg_right huv (mul_nonneg hx.1 hy.1)]
  · rw [min_eq_right h]
    linarith only [mul_le_mul_of_nonneg_right hxy (mul_nonneg hu.1 hv.1)]

def gram {α β : Type*} (u : Finset α) (p : α → ℝ) (w : α → β → ℝ) (j k : β) : ℝ :=
  ∑ i ∈ u, p i * (w i j * w i k)

theorem gram_average {α β : Type*} (u : Finset α) (v : Finset β)
    (p : α → ℝ) (q : β → ℝ) (w : α → β → ℝ) :
    (∑ i ∈ u, p i * (∑ j ∈ v, q j * w i j)^2) =
      ∑ j ∈ v, q j * ∑ k ∈ v, q k * gram u p w j k := by
  unfold gram
  simp only [sq, Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro j _
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro k _
  apply Finset.sum_congr rfl
  intro i _
  ring

theorem four_cycle {α β : Type*} (u : Finset α) (v : Finset β)
    (p : α → ℝ) (q : β → ℝ) (w : α → β → ℝ)
    (hp : ∀ i ∈ u, 0 ≤ p i) (hs : ∑ i ∈ u, p i = 1)
    (hq : ∀ j ∈ v, 0 ≤ q j) (ht : ∑ j ∈ v, q j = 1) :
    (∑ i ∈ u, p i * (∑ j ∈ v, q j * w i j))^4 ≤
      ∑ j ∈ v, q j * ∑ k ∈ v, q k * (gram u p w j k)^2 := by
  have hm := weighted_square u p (fun i => ∑ j ∈ v, q j*w i j) hp hs
  rw [gram_average] at hm
  have hh := pow_le_pow_left₀ (sq_nonneg _) hm 2
  rw [← pow_mul] at hh
  refine le_trans hh ?_
  have hk := weighted_square v q (fun j => ∑ k ∈ v, q k * gram u p w j k) hq ht
  refine le_trans hk (Finset.sum_le_sum ?_)
  intro j hj
  exact mul_le_mul_of_nonneg_left (weighted_square v q (gram u p w j) hq ht) (hq j hj)

theorem rejection_cube (a δ k : ℝ) (ha : 0 ≤ a) (hd : 0 ≤ δ)
    (h : a^4 ≤ k^2*(δ*a)) : a^3 ≤ k^2*δ := by
  rcases eq_or_lt_of_le ha with he | ht
  · rw [← he]
    simp only [zero_pow (by decide : 3 ≠ 0)]
    exact mul_nonneg (sq_nonneg _) hd
  · apply (mul_le_mul_iff_left₀ ht).mp
    linarith only [h]

theorem all_rejected_small (t d : ℝ) (n : ℕ) (ht : t ≤ d) (hd : d ≤ 1) :
    (1-d)^n ≤ (1-t)^n :=
  pow_le_pow_left₀ (sub_nonneg.mpr hd) (sub_le_sub_left ht 1) n

theorem all_rejected_large (t d : ℝ) (n : ℕ) (ht : d ≤ t) (hu : t ≤ 1) :
    (1-t)^n ≤ (1-d)^n :=
  pow_le_pow_left₀ (sub_nonneg.mpr hu) (sub_le_sub_left ht 1) n


-- l, r are the two exterior groups, u, w the new walls, g the interior data.
theorem move_walls_identity (lrug lug rwg ug wg uwg lru lu rw uw g u w o : ℝ)
    (dlr : md lrug uwg lru uw = 0) :
    md lrug lug rwg g - md uwg ug wg g =
      md lru lu rw o - md uw u w o - md lug lu ug u - md rwg rw wg w := by
  unfold md at *
  linarith

theorem move_walls_bound (before enlarged after a b c d x cost s : ℝ)
    (hi : enlarged - after = a - b - c - d) (he : enlarged - before = x)
    (ha : a ≤ cost + 2*s) (hb : -s ≤ b) (hc : -s ≤ c) (hd : -s ≤ d)
    (hx : -5*s ≤ x) :
    before ≤ after + cost + 10*s := by linarith

theorem last_piece (base cap left inc m x y cost s : ℝ)
    (ha : base - cap = left - m) (hb : left = x + inc - y)
    (hc : x ≤ cost + 2*s) (hm : -s ≤ m) (hy : -s ≤ y) (hs : 0 ≤ s) :
    base ≤ cap + min left inc + max 0 cost + 4*s := by
  rcases le_total left inc with h | h
  · rw [min_eq_left h]
    linarith [le_max_left (0:ℝ) cost]
  · rw [min_eq_right h]
    linarith [le_max_right (0:ℝ) cost]

theorem both_ends (a a₁ a₂ cap d₁ d₂ mid x y i j c₁ c₂ c₃ c₄ s : ℝ)
    (h₁ : a ≤ a₁ + d₁ + d₂ + c₁ + 10*s)
    (h₂ : a₁ ≤ a₂ + c₂ + 10*s) (h₃ : cap ≤ mid + c₃ + 10*s)
    (hl : a₂ ≤ cap + min x i + max 0 c₄ + 4*s)
    (hr : a₂ ≤ cap + min y j + max 0 c₄ + 4*s) :
    a ≤ d₁ + d₂ + mid + min (min x i) (min y j) +
      (c₁+c₂+c₃+max 0 c₄) + 34*s := by
  rcases le_total (min x i) (min y j) with h | h
  · rw [min_eq_left h]
    linarith
  · rw [min_eq_right h]
    linarith

theorem single_wall_difference (x p m z g s : ℝ)
    (he : x = p - m + z) (hz : z ≤ g + 2*s) :
    x - g - 2*s ≤ p - m := by linarith

theorem three_gaps (x y z d f : ℝ) (hd : 0 ≤ d) (hf : 0 ≤ f)
    (hx : d ≤ x) (hy : d ≤ y) (hz : d ≤ z) :
    d^3*f ≤ x*y*z*f := by
  have h := mul_le_mul hx hy hd (le_trans hd hx)
  rw [pow_succ, sq]
  exact mul_le_mul_of_nonneg_right
    (mul_le_mul h hz hd (mul_nonneg (le_trans hd hx) (le_trans hd hy))) hf

theorem weighted_cube {α : Type*} (u : Finset α) (p z : α → ℝ)
    (hp : ∀ i ∈ u, 0 ≤ p i) (hs : ∑ i ∈ u, p i = 1)
    (hz : ∀ i ∈ u, 0 ≤ z i) :
    (∑ i ∈ u, p i * z i)^3 ≤ ∑ i ∈ u, p i * (z i)^3 := by
  let a := ∑ i ∈ u, p i * z i
  have ha : 0 ≤ a := Finset.sum_nonneg fun i hi => mul_nonneg (hp i hi) (hz i hi)
  have h : ∑ i ∈ u, (3*a^2*(p i*z i) - 2*a^3*p i) ≤ ∑ i ∈ u, p i*(z i)^3 := by
    apply Finset.sum_le_sum
    intro i hi
    have hm := mul_nonneg (hp i hi) (mul_nonneg (sq_nonneg (z i - a))
      (add_nonneg (hz i hi) (mul_nonneg (by norm_num : (0:ℝ) ≤ 2) ha)))
    linarith only [hm]
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, hs] at h
  change 3*a^2*a - 2*a^3*1 ≤ _ at h
  change a^3 ≤ _
  linarith only [h]

theorem tail_charge (v k t b : ℝ) (hv : 0 ≤ v) (hk : v ≤ k) :
    v*t ≤ b*v + k*max (t-b) 0 := by
  have h₁ := mul_le_mul_of_nonneg_left (le_max_left (t-b) (0:ℝ)) hv
  have h₂ := mul_le_mul_of_nonneg_right hk (le_max_right (t-b) (0:ℝ))
  linarith

theorem three_insertions (z d budget bad : ℝ) (hd : 0 < d)
    (h : d^3*(z^3-bad) ≤ budget) :
    z^3 ≤ bad + budget/d^3 := by
  have hh := (le_div_iff₀ (pow_pos hd 3)).mpr
    (show (z^3-bad)*d^3 ≤ budget from by linarith only [h])
  linarith only [hh]

theorem line_sum {G : Type*} [AddCommGroup G] (w : ℕ) (a b d e : ℕ → G)
    (h : ∀ i < w, b i = a i + d i - d (i+1) + e i) :
    (∑ i ∈ Finset.range w, b i) - d 0 + d w =
      (∑ i ∈ Finset.range w, a i) + (∑ i ∈ Finset.range w, e i) := by
  induction w with
  | zero => simp
  | succ n ih =>
    have h₁ := ih (fun i hi => h i (Nat.lt_succ_of_lt hi))
    simp only [Finset.sum_range_succ]
    rw [h n (Nat.lt_succ_self n)]
    calc
      _ = ((∑ i ∈ Finset.range n, b i) - d 0 + d n) + a n + e n := by abel
      _ = _ := by rw [h₁]; abel

theorem decoder_bound (low hit fail prod cost noise q : ℝ)
    (hl : low ≤ hit + fail) (hf : fail ≤ noise)
    (hi : hit ≤ cost * prod) (hp : prod ≤ 1/q) (hc : 0 ≤ cost) :
    low ≤ noise + cost/q := by
  have h := mul_le_mul_of_nonneg_left hp hc
  rw [← mul_div_assoc, mul_one] at h
  linarith

#print axioms read_second
#print axioms change_condition
#print axioms one_hole
#print axioms two_holes
#print axioms middle_decomposition
#print axioms five_terms
#print axioms cap_cost
#print axioms add_middle
#print axioms two_separators
#print axioms finite_bound
#print axioms low_middle
#print axioms binomial_step
#print axioms binomial_bound
#print axioms middle_loss
#print axioms weighted_square
#print axioms occupancy
#print axioms compare_square
#print axioms short_transfer
#print axioms unmatched_neighbours
#print axioms permuted_tail
#print axioms swap_cap
#print axioms four_entry
#print axioms gram_average
#print axioms four_cycle
#print axioms rejection_cube
#print axioms all_rejected_small
#print axioms all_rejected_large
#print axioms move_walls_identity
#print axioms move_walls_bound
#print axioms last_piece
#print axioms both_ends
#print axioms single_wall_difference
#print axioms three_gaps
#print axioms weighted_cube
#print axioms tail_charge
#print axioms three_insertions
#print axioms line_sum
#print axioms decoder_bound

end Curtain246
