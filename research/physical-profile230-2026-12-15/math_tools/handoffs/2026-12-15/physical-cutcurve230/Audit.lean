import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! 第 230 轮 NCQ。有限正表的收费、区间流、分数接法和换根消项。 -/
noncomputable section
namespace CutCurve230
open Finset
variable {ι κ : Type*}

theorem weighted_log (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x * (Real.log x - Real.log y) ≥ x - y := by
  have h := Real.log_le_sub_one_of_pos (div_pos hy hx)
  rw [Real.log_div hy.ne' hx.ne'] at h
  have k := mul_le_mul_of_nonneg_left h hx.le
  rw [mul_sub, mul_sub, mul_div_cancel₀ _ hx.ne', mul_one] at k
  linarith

theorem log_sum (s : Finset ι) (h f : ι → ℝ) (u : ℝ)
    (hh : ∀ i ∈ s, 0 < h i) (hf : ∀ i ∈ s, 0 < f i)
    (hu : 0 < u) (mass : ∑ i ∈ s, h i = ∑ i ∈ s, f i / u) :
    -(∑ i ∈ s, h i) * Real.log u ≤
        ∑ i ∈ s, h i * (Real.log (h i) - Real.log (f i)) := by
  have p : ∑ i ∈ s, (h i - f i / u) ≤
      ∑ i ∈ s, (h i * (Real.log (h i) - Real.log (f i)) + h i * Real.log u) := by
    apply sum_le_sum
    intro i hi
    have h₁ := weighted_log (h i) (f i / u) (hh i hi) (div_pos (hf i hi) hu)
    rw [Real.log_div (hf i hi).ne' hu.ne'] at h₁
    linarith
  rw [sum_sub_distrib, ← mass, sum_add_distrib, ← sum_mul] at p
  linarith

theorem swap_sum (s : Finset ι) (t : Finset κ) (w : ι → κ → ℝ) (u : κ → ℝ)
    (h : ∀ j ∈ t, ∑ i ∈ s, w i j = 1) :
    ∑ i ∈ s, ∑ j ∈ t, w i j * u j = ∑ j ∈ t, u j := by
  rw [sum_comm]
  apply sum_congr rfl
  intro j hj
  rw [← sum_mul, h j hj, one_mul]

theorem prices_cancel (s : Finset ι) (w logK logB price : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, logB i = logK i - price i)
    (m : ∑ i ∈ s, w i * price i = a) :
    ∑ i ∈ s, w i * logB i = (∑ i ∈ s, w i * logK i) - a := by
  rw [← m, ← sum_sub_distrib]
  apply sum_congr rfl
  intro i hi
  rw [h i hi, mul_sub]

theorem scale_identity (d k l b t f h r : ℝ)
    (cost : b = k - t) (source : k = f + l + d)
    (dual : r = h - b) : t = (d + l) + (f - h) + r := by
  linarith

theorem error_l1 (a b u v w : ℝ)
    (id : a - b = u - v) (pos : u ≤ w) (avg : b - a ≤ w) :
    u + v ≤ 3*w := by linarith

theorem error_split (a b p q u v : ℝ)
    (id : a - b = u - v) (pos : u ≤ p) (avg : b - a ≤ q) :
    u + v ≤ 2*p + q := by linarith

theorem source_term (p f : ℝ) (hp : 0 < p) (hf : 0 < f) :
    p * (Real.log p - Real.log f) + f ≥ p := by
  linarith [weighted_log p f hp hf]

theorem fractional_lower (s : Finset ι) (w a z : ι → ℝ) (k b : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hz : ∀ i ∈ s, a i ≤ z i)
    (h : ∑ i ∈ s, w i * z i ≤ b) :
    k - b ≤ k - ∑ i ∈ s, w i * a i := by
  exact sub_le_sub_left ((sum_le_sum fun i hi =>
    mul_le_mul_of_nonneg_left (hz i hi) (hw i hi)).trans h) _

theorem uncross_bonus (x a b d : ℝ) (ha : 1 ≤ a) (hb : 1 ≤ b)
    (hd : 0 ≤ d) (hx : -d ≤ x) : 0 ≤ x + d*(a*b) := by
  have hab : 1 ≤ a*b := by nlinarith
  nlinarith

theorem uncross_square (u a b : ℝ) :
    (u+a+b)^2 + u^2 - (u+a)^2 - (u+b)^2 = 2*a*b := by ring

theorem uncross_gain (a b c d w : ℝ) (hw : 0 ≤ w) (h : a + b ≤ c + d) :
    0 ≤ w*c + w*d - w*a - w*b := by nlinarith

theorem laminar_price (s : Finset ι) (price : ι → ℝ) (p : ℝ)
    (h : ∀ i ∈ s, price i ≤ p) (hs : s.Nonempty) :
    s.inf' hs price ≤ p := by
  obtain ⟨i, hi⟩ := hs
  exact (inf'_le price hi).trans (h i hi)

theorem path_count (vertices blocks extra joined : ℝ)
    (h : joined = vertices - (blocks + extra)) :
    vertices - blocks = joined + extra := by linarith

theorem flow_identity (s : Finset ι) (t : Finset κ)
    (c y : ι → ℝ) (x : κ → ℝ) (f : ι → κ → ℝ) (L : ℝ) :
    (∑ j ∈ t, L*x j) + (∑ i ∈ s, c i*(1-y i)) - (∑ i ∈ s, ∑ j ∈ t, f i j) =
      (∑ j ∈ t, (L-∑ i ∈ s, f i j)*x j) +
      (∑ i ∈ s, (c i - ∑ j ∈ t, f i j)*(1-y i)) +
      (∑ i ∈ s, ∑ j ∈ t, f i j*(x j-y i)) := by
  have hx : (∑ j ∈ t, (L-∑ i ∈ s, f i j)*x j) =
      (∑ j ∈ t, L*x j) - (∑ i ∈ s, ∑ j ∈ t, f i j*x j) := by
    simp_rw [sub_mul, sum_mul]
    rw [sum_sub_distrib, sum_comm (s := t) (t := s)]
  have hy : (∑ i ∈ s, (c i - ∑ j ∈ t, f i j)*(1-y i)) =
      (∑ i ∈ s, c i*(1-y i)) - (∑ i ∈ s, ∑ j ∈ t, f i j*(1-y i)) := by
    simp_rw [sub_mul, sum_mul, sum_sub_distrib]
  rw [hx, hy]
  simp_rw [mul_sub, mul_one, sum_sub_distrib]
  ring

theorem flow_nonneg (s : Finset ι) (t : Finset κ)
    (c y : ι → ℝ) (x : κ → ℝ) (f : ι → κ → ℝ) (L : ℝ)
    (hc : ∀ i ∈ s, ∑ j ∈ t, f i j ≤ c i)
    (hl : ∀ j ∈ t, ∑ i ∈ s, f i j ≤ L)
    (hx : ∀ j ∈ t, 0 ≤ x j) (hy : ∀ i ∈ s, y i ≤ 1)
    (hf : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ f i j*(x j-y i)) :
    (∑ i ∈ s, ∑ j ∈ t, f i j) ≤ (∑ j ∈ t, L*x j) + (∑ i ∈ s, c i*(1-y i)) := by
  rw [← sub_nonneg, flow_identity]
  exact add_nonneg (add_nonneg
    (sum_nonneg fun j hj => mul_nonneg (sub_nonneg.mpr (hl j hj)) (hx j hj))
    (sum_nonneg fun i hi => mul_nonneg (sub_nonneg.mpr (hc i hi))
      (sub_nonneg.mpr (hy i hi))))
    (sum_nonneg fun i hi => sum_nonneg fun j hj => hf i hi j hj)

theorem segment_defect (a b w : ℝ) (h : b ≤ a) (hw : 0 ≤ w) :
    w*(1-a) ≤ w*(1-b) := mul_le_mul_of_nonneg_left (by linarith) hw

theorem whole_charge (c used cap x v cost : ℝ) (hx : x ≤ 1)
    (hu : used ≤ cap) (hv : v ≤ c)
    (h : (c-used)*(1-x) ≤ cost) : (v-cap)*(1-x) ≤ cost := by
  exact (mul_le_mul_of_nonneg_right (by linarith : v-cap ≤ c-used)
    (sub_nonneg.mpr hx)).trans h

theorem missed (x d v cap cost : ℝ) (hv : cap ≤ v)
    (hx : x ≤ 1-d) (h : (v-cap)*(1-x) ≤ cost) :
    (v-cap)*d ≤ cost :=
  (mul_le_mul_of_nonneg_left (by linarith : d ≤ 1-x) (by linarith : 0 ≤ v-cap)).trans h

theorem maxflow_cut (a b c L : ℝ) :
    min (2*L) (min (L+a) (min (L+b) (a+b-c))) =
    min (min (2*L) (min (L+a) (L+b))) (a+b-c) := by
  simp only [min_assoc]

theorem signed_overlap (a b d r L : ℝ) :
    max 0 (min L a + min L b -
      min (2*L) (min (L+a) (min (L+b) (min (L+a+b-d-r) (a+b-d))))) =
    max 0 (d - max 0 (a-L) - max 0 (b-L) + max 0 (r-L)) := by
  have h₁ : min L a + min L b ≤ 2*L := by
    linarith [min_le_left L a, min_le_left L b]
  have h₂ : min L a + min L b ≤ L+a := by
    linarith [min_le_right L a, min_le_left L b]
  have h₃ : min L a + min L b ≤ L+b := by
    linarith [min_le_left L a, min_le_right L b]
  have rm (x y z : ℝ) (h : x ≤ y) :
      max 0 (x-min y z) = max 0 (x-z) := by
    rcases le_total y z with h' | h'
    · rw [min_eq_left h', max_eq_left (by linarith : x-y ≤ 0),
        max_eq_left (by linarith : x-z ≤ 0)]
    · rw [min_eq_right h']
  rw [rm _ _ _ h₁, rm _ _ _ h₂, rm _ _ _ h₃]
  have h (x : ℝ) : min L x = x-max 0 (x-L) := by
    rcases le_total L x with hx | hx
    · rw [min_eq_left hx, max_eq_right (by linarith : 0 ≤ x-L)]
      ring
    · rw [min_eq_right hx, max_eq_left (by linarith : x-L ≤ 0)]
      ring
  rw [h a, h b]
  congr 1
  rcases le_total L r with hr | hr
  · rw [min_eq_left (by linarith : L+a+b-d-r ≤ a+b-d),
      max_eq_right (by linarith : 0 ≤ r-L)]
    ring
  · rw [min_eq_right (by linarith : a+b-d ≤ L+a+b-d-r),
      max_eq_left (by linarith : r-L ≤ 0)]
    ring

theorem coarser_stop (j c x y t : ℝ) (hx : |x-min j c| ≤ t)
    (hy : |y-c| ≤ t) (gap : x + 2*t < y) : min j c = j := by
  apply min_eq_left
  by_contra! h
  rw [min_eq_right h.le] at hx
  linarith [(abs_le.mp hx).1, (abs_le.mp hy).2]

theorem interval_exact (q a m b o am mb amb : ℝ) :
    (q-o-a-mb)+(q-o-am-b)-(q-o-amb)-(q-o-a-m-b) =
      amb + m - am - mb := by ring

theorem upper_clip (a b c d a' b' c' d' t : ℝ)
    (ha : a ≤ a'+t) (hb : b ≤ b'+t) (hc : c'-t ≤ c) (hd : d'-t ≤ d) :
    a+b-c-d ≤ a'+b'-c'-d'+4*t := by linarith

theorem swap_recovery (a b c d : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d) :
    Real.log (a*b/(c*d)) = Real.log a + Real.log b - Real.log c - Real.log d := by
  rw [Real.log_div (by positivity) (by positivity), Real.log_mul ha.ne' hb.ne',
    Real.log_mul hc.ne' hd.ne']
  ring

theorem two_aux (p a b c : ℝ) (hp : 0 < p) (ha : 0 < a)
    (hb : 0 < b) (hc : 0 < c) :
    (a/p) * (b/p) / (c/p) = a*b/(p*c) := by field_simp

theorem fractional_obstruction (s : Finset ι) (w q : ι → ℝ) (d : ℝ)
    (hw : ∀ i ∈ s, 0 < w i) (hq : ∀ i ∈ s, 0 < q i)
    (hd : 0 < d) (mw : ∑ i ∈ s, w i = 1) (mq : ∑ i ∈ s, q i ≤ d) :
    ∑ i ∈ s, w i * (Real.log (q i) - Real.log (w i)) ≤ Real.log d := by
  have p : ∑ i ∈ s, (w i - q i/d) ≤
      ∑ i ∈ s, (w i * Real.log d - w i * (Real.log (q i) - Real.log (w i))) := by
    apply sum_le_sum
    intro i hi
    have t := weighted_log (w i) (q i/d) (hw i hi) (div_pos (hq i hi) hd)
    rw [Real.log_div (hq i hi).ne' hd.ne'] at t
    linarith
  rw [sum_sub_distrib, sum_sub_distrib, ← sum_mul, mw, one_mul] at p
  have k : (∑ i ∈ s, q i / d) ≤ 1 := by
    simp_rw [div_eq_mul_inv, ← sum_mul, ← div_eq_mul_inv]
    exact (div_le_iff₀ hd).mpr (by simpa)
  linarith

theorem bridge_tilt (p k u v : ℝ) (hp : 0 < p) (hk : 0 < k)
    (hv : 0 < v) : (p/k)*(u/p) = (v/k)*(u/v) := by field_simp

theorem bridge_bound (s : Finset ι) (p t r : ι → ℝ) (c : ℝ)
    (h : ∀ i ∈ s, p i * t i = c * r i)
    (hc : 0 ≤ c) (hR : ∑ i ∈ s, r i ≤ 1) :
    ∑ i ∈ s, p i*t i ≤ c := by
  calc
    _ = ∑ i ∈ s, c*r i := sum_congr rfl h
    _ = c * ∑ i ∈ s, r i := (mul_sum s r c).symm
    _ ≤ c := by simpa using mul_le_mul_of_nonneg_left hR hc

theorem test_union (u v h e : ℝ)
    (hv : v ≤ 1-h) (he : u ≤ e + v) : u + h ≤ 1 + e := by linarith

theorem masked_low (n e : ℝ) (hn : 1 ≤ n) (he : 0 ≤ e) :
    n^2 + (n^4-n^2)*e ≥ n^2 := by
  have h : n^2 ≤ n^4 := by
    have hh : 1 ≤ n^2 := by nlinarith
    nlinarith
  exact le_add_of_nonneg_right (mul_nonneg (sub_nonneg.mpr h) he)

theorem aligned_high (n s e : ℝ) (hn : 1 ≤ n) (he : 0 ≤ e)
    (hs : 0 < s) (hm : 1+(n^2-1)*e ≤ s) :
    n / s^2 ≤ (n+(n^4-n)*e) / (1+(n^2-1)*e)^2 := by
  have ha : 1 ≤ n^2 := by nlinarith
  have hb : n ≤ n^4 := by nlinarith
  have hc : 0 ≤ (n^2-1)*e := mul_nonneg (by linarith) he
  have hu : n ≤ n+(n^4-n)*e := le_add_of_nonneg_right (mul_nonneg (by linarith) he)
  have hr : 0 < 1+(n^2-1)*e := by linarith
  exact div_le_div₀ (by linarith) hu (by positivity) (by nlinarith)


theorem one_high (s : Finset ι) (C D b : ι → ℝ) (v a : ℝ)
    (g : ∀ i ∈ s, D i - b i ≤ C i) (hn : ∀ i ∈ s, 0 ≤ D i)
    (hi : ∃ i ∈ s, v ≤ D i) (hb : ∑ i ∈ s, b i ≤ v/3)
    (ha : a + ∑ i ∈ s, C i ≤ v/3) : a ≤ -v/3 := by
  obtain ⟨i, hi, h⟩ := hi
  have k := h.trans (single_le_sum hn hi)
  have z := sum_le_sum g
  rw [sum_sub_distrib] at z
  linarith

theorem project_clip (s : Finset ι) (p t : ι → ℝ) (d : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (mass : ∑ i ∈ s, p i = 1)
    (h : ∑ i ∈ s, p i * t i ≤ d) :
    ∑ i ∈ s, p i * min 1 (t i) ≤ min 1 d := by
  apply le_min
  · conv_rhs => rw [← mass]
    apply sum_le_sum
    intro i hi
    exact mul_le_of_le_one_right (hp i hi) (min_le_left _ _)
  · exact (sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_left (min_le_right _ _) (hp i hi)).trans h

theorem cauchy_pair (s : Finset ι) (f g : ι → ℝ) :
    (∑ i ∈ s, f i * g i)^2 ≤ (∑ i ∈ s, f i ^ 2)*(∑ i ∈ s, g i ^ 2) :=
  sum_mul_sq_le_sq_mul_sq s f g

theorem six_half (a b c p q r : ℝ) (ha : a^2 ≤ p) (hb : b^2 ≤ q) (hc : c^2 ≤ r) :
    (a*b*c)^2 ≤ p*q*r := by
  have hp := (sq_nonneg a).trans ha
  have hq := (sq_nonneg b).trans hb
  rw [mul_pow, mul_pow]
  exact mul_le_mul (mul_le_mul ha hb (sq_nonneg _) hp) hc (sq_nonneg _) (mul_nonneg hp hq)

theorem partial_pair (a b u v : ℝ) :
    (a^2+b^2)*(u^2+v^2)-(a*u+b*v)^2 = (a*v-b*u)^2 := by ring

theorem tail_step (x y z ρ : ℝ) (hr : ρ < 1)
    (hy : y ≤ x*ρ) (hz : z ≤ y/(1-ρ)) :
    x + z ≤ x/(1-ρ) := by
  have hp : 0 < 1-ρ := by linarith
  rw [le_div_iff₀ hp] at hz ⊢
  linarith

end CutCurve230

#print axioms CutCurve230.weighted_log
#print axioms CutCurve230.log_sum
#print axioms CutCurve230.swap_sum
#print axioms CutCurve230.prices_cancel
#print axioms CutCurve230.scale_identity
#print axioms CutCurve230.error_l1
#print axioms CutCurve230.error_split
#print axioms CutCurve230.source_term
#print axioms CutCurve230.fractional_lower
#print axioms CutCurve230.uncross_bonus
#print axioms CutCurve230.uncross_square
#print axioms CutCurve230.uncross_gain
#print axioms CutCurve230.laminar_price
#print axioms CutCurve230.path_count
#print axioms CutCurve230.flow_identity
#print axioms CutCurve230.flow_nonneg
#print axioms CutCurve230.segment_defect
#print axioms CutCurve230.whole_charge
#print axioms CutCurve230.missed
#print axioms CutCurve230.maxflow_cut
#print axioms CutCurve230.signed_overlap
#print axioms CutCurve230.coarser_stop
#print axioms CutCurve230.interval_exact
#print axioms CutCurve230.upper_clip
#print axioms CutCurve230.swap_recovery
#print axioms CutCurve230.two_aux
#print axioms CutCurve230.fractional_obstruction
#print axioms CutCurve230.bridge_tilt
#print axioms CutCurve230.bridge_bound
#print axioms CutCurve230.test_union
#print axioms CutCurve230.masked_low
#print axioms CutCurve230.aligned_high
#print axioms CutCurve230.one_high
#print axioms CutCurve230.project_clip
#print axioms CutCurve230.cauchy_pair
#print axioms CutCurve230.six_half
#print axioms CutCurve230.partial_pair
#print axioms CutCurve230.tail_step
