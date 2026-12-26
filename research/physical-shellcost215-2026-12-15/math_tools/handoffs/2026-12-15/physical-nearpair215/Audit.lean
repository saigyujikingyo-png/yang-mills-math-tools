import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- NP215. Finite probabilities, pointwise derivatives, and scalar consequences. -/
noncomputable section
namespace NearPair215

open Finset Real

section Clip

def mix (a x : ℝ) : ℝ := 1 + a * (x-1)
def pay (a x : ℝ) : ℝ := x * (log x - log (mix a x)) - (1-a)*(x-1)
def tilt (a r : ℝ) : ℝ := a*r / mix a r
def tri (c p q : ℝ) : ℝ := (p-q)^2 / (p+c*q)

theorem mix_pos (a x : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1) (hx : 0 < x) :
    0 < mix a x := by
  unfold mix
  rcases eq_or_lt_of_le ha with h|h
  · simp [← h]
  · nlinarith

theorem pay_one (a : ℝ) : pay a 1 = 0 := by simp [pay, mix]

theorem pay_nonneg (a x : ℝ) (hx : 0 < x) (hm : 0 < mix a x) : 0 ≤ pay a x := by
  have h := log_le_sub_one_of_pos (div_pos hm hx)
  rw [Real.log_div hm.ne' hx.ne'] at h
  have j := mul_le_mul_of_nonneg_right h hx.le
  rw [sub_mul, sub_mul, div_mul_cancel₀ _ hx.ne'] at j
  unfold pay
  unfold mix at j ⊢
  linarith

theorem pay_parameter (a x : ℝ) (hm : mix a x ≠ 0) :
    HasDerivAt (fun b => pay b x) (-(1-a)*(x-1)^2 / mix a x) a := by
  have m : HasDerivAt (fun b => mix b x) (1*(x-1)) a :=
    ((hasDerivAt_id' a).mul_const (x-1)).const_add 1
  have h := ((m.log hm).const_sub (log x)).const_mul x
  have k := ((hasDerivAt_id' a).const_sub 1).mul_const (x-1)
  convert h.sub k using 1 <;> try rfl
  unfold mix at hm ⊢
  field_simp
  ring

theorem pay_derivative (a x : ℝ) (hx : x ≠ 0) (hm : mix a x ≠ 0) :
    HasDerivAt (pay a) (log x - log (mix a x) + a - x*a/mix a x) x := by
  have m : HasDerivAt (mix a) (a*1) x :=
    (((hasDerivAt_id' x).sub_const 1).const_mul a).const_add 1
  have h := (hasDerivAt_id' x).mul ((Real.hasDerivAt_log hx).sub (m.log hm))
  have k := ((hasDerivAt_id' x).sub_const 1).const_mul (1-a)
  convert h.sub k using 1 <;> try rfl
  simp only [Pi.sub_apply]
  field_simp
  ring

theorem pay_curvature (a x : ℝ) (hx : x ≠ 0) (hm : mix a x ≠ 0) :
    HasDerivAt (fun y => log y - log (mix a y) + a - y*a/mix a y)
      ((1-a)^2 / (x * (mix a x)^2)) x := by
  have m : HasDerivAt (mix a) (a*1) x :=
    (((hasDerivAt_id' x).sub_const 1).const_mul a).const_add 1
  have h := ((Real.hasDerivAt_log hx).sub (m.log hm)).add_const a
  have k := ((hasDerivAt_id' x).mul_const a).div m hm
  convert h.sub k using 1 <;> try rfl
  unfold mix at hm ⊢
  field_simp
  ring

theorem resolvent_change (a x : ℝ) (ha : 0 < a) (hm : 0 < mix a x) :
    (-a)* (-(1-a)*(x-1)^2/mix a x) = (1-a)*tri (1/a-1) x 1 := by
  unfold tri
  rw [show x + (1/a-1)*1 = mix a x/a by unfold mix; field_simp; ring]
  field_simp

theorem tri_mono (c d p q : ℝ) (hc : 0 < c) (h : c ≤ d) (hp : 0 < p) (hq : 0 < q) :
    tri d p q ≤ tri c p q := by
  unfold tri
  exact div_le_div_of_nonneg_left (sq_nonneg _) (by positivity)
    (add_le_add_right (mul_le_mul_of_nonneg_right h hq.le) p)

theorem small_resolvent (x c d : ℝ) (hx : 0 ≤ x) (hd : 0 < d) (h : d ≤ c) :
    d/(1+d)*tri d x 1 ≤ c/(1+d)*tri c x 1 := by
  have hc : 0 < c := lt_of_lt_of_le hd h
  unfold tri
  field_simp
  nlinarith [mul_nonneg (mul_nonneg (sub_nonneg.mpr h) hx) (sq_nonneg (x-1))]

theorem tilt_pos (a r : ℝ) (ha : 0 < a) (hr : 0 < r) (hm : 0 < mix a r) :
    0 < tilt a r := by unfold tilt; positivity

theorem tilt_le (a r : ℝ) (ha : a ≤ 1) (hm : 0 < mix a r) :
    tilt a r ≤ 1 := by
  unfold tilt
  rw [div_le_iff₀ hm]
  unfold mix
  linarith

theorem mixture_update (a r y : ℝ) (hm : mix a r ≠ 0) :
    mix a (r*y) = mix a r * mix (tilt a r) y := by
  unfold tilt mix at *
  field_simp
  ring

theorem tilting_law (a r : ℝ) (ha : 0 < a) (hr : 0 < r) (hm : 0 < mix a r) :
    -log (tilt a r) = -log a - (log r - log (mix a r)) := by
  unfold tilt
  rw [Real.log_div (by positivity) hm.ne', Real.log_mul ha.ne' hr.ne']
  ring

theorem live_prefix (a r h : ℝ) (ha : 0 < a) (h₁ : a ≤ 1) (hh : 0 < h) (hb : h ≤ 1)
    (hr : h ≤ r) (hm : 0 < mix a r) :
    a*h ≤ tilt a r := by
  unfold tilt
  rw [le_div_iff₀ hm]
  have hr' : 0 < r := by linarith
  by_cases u : r ≤ 1
  · have hm' : mix a r ≤ 1 := by unfold mix; nlinarith
    exact (mul_le_of_le_one_right (by positivity) hm').trans
      (mul_le_mul_of_nonneg_left hr ha.le)
  · have hm' : mix a r ≤ r := by unfold mix; nlinarith
    exact (mul_le_mul_of_nonneg_left hm' (by positivity : 0 ≤ a*h)).trans
        (mul_le_mul_of_nonneg_right (mul_le_of_le_one_right ha.le hb) hr'.le)


theorem mixing_chain (a r y : ℝ) (hr : 0 < r) (hy : 0 < y)
    (hm : 0 < mix a r) (hk : 0 < mix (tilt a r) y) :
    pay a (r*y) - pay a r - r*pay (tilt a r) y =
      r*(y-1)*(log r - log (mix a r) + a - tilt a r) := by
  unfold pay
  rw [mixture_update a r y hm.ne', Real.log_mul hr.ne' hy.ne', Real.log_mul hm.ne' hk.ne']
  ring

theorem finite_prefix {ι : Type} (s : Finset ι) (q y : ι → ℝ)
    (a r : ℝ) (hr : 0 < r) (hy : ∀ i ∈ s, 0 < y i)
    (hm : 0 < mix a r) (hk : ∀ i ∈ s, 0 < mix (tilt a r) (y i))
    (h₁ : ∑ i ∈ s, q i = 1) (h₂ : ∑ i ∈ s, q i*y i = 1) :
    ∑ i ∈ s, q i*pay a (r*y i) =
      pay a r + r*∑ i ∈ s, q i*pay (tilt a r) (y i) := by
  let z := log r - log (mix a r) + a - tilt a r
  calc
    _ = ∑ i ∈ s, (q i*pay a r + r*(q i*pay (tilt a r) (y i)) + (q i*y i-q i)*(r*z)) := by
      apply Finset.sum_congr rfl
      intro i hi
      unfold z
      linear_combination q i * mixing_chain a r (y i) hr (hy i hi) hm (hk i hi)
    _ = _ := by
      rw [sum_add_distrib, sum_add_distrib, ← Finset.sum_mul, ← Finset.mul_sum,
          ← Finset.sum_mul, sum_sub_distrib, h₂, h₁]
      ring

theorem finite_kl_cap {ι : Type} (s : Finset ι) (q y : ι → ℝ)
    (a : ℝ) (ha : 0 < a) (hb : a ≤ 1) (hq : ∀ i ∈ s, 0 ≤ q i)
    (hy : ∀ i ∈ s, 0 < y i)
    (h₁ : ∑ i ∈ s, q i = 1) (h₂ : ∑ i ∈ s, q i*y i = 1) :
    ∑ i ∈ s, q i*pay a (y i) ≤ -log a := by
  calc
    _ ≤ ∑ i ∈ s, (q i*y i*(-log a) - (1-a)*(q i*y i-q i)) := by
      apply Finset.sum_le_sum
      intro i hi
      have hi' : 0 < y i := hy i hi
      have h : a*y i ≤ mix a (y i) := by unfold mix; linarith
      have hl := Real.log_le_log (by positivity) h
      rw [Real.log_mul ha.ne' hi'.ne'] at hl
      unfold pay
      linarith [mul_le_mul_of_nonneg_left hl (mul_nonneg (hq i hi) hi'.le)]
    _ = _ := by
      rw [sum_sub_distrib, ← Finset.sum_mul, ← Finset.mul_sum, sum_sub_distrib, h₂, h₁]
      ring

theorem stop_lower (a h : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1) (hh : 0 < h) (hs : h ≤ 1) :
    (1-a)*(1-h)+h*log h ≤ pay a h := by
  have hle : mix a h ≤ 1 := by unfold mix; nlinarith
  have hl := Real.log_nonpos (mix_pos a h ha hb hh).le hle
  unfold pay
  nlinarith

theorem stop_tail_slope (r h w : ℝ) (hr : 0 < r) (hl : r ≤ h) (hw : 0 ≤ w) :
    r * log (1+w/r) ≤ h * log (1+w/h) := by
  have hh : 0 < h := by linarith
  have hp : 0 < 1+w/r := by positivity
  have hq : 0 < 1+w/h := by positivity
  have hr₀ := Real.log_le_sub_one_of_pos (div_pos hp hq)
  have hh₀ := Real.log_le_sub_one_of_pos (inv_pos.mpr hq)
  rw [Real.log_div hp.ne' hq.ne'] at hr₀
  rw [Real.log_inv] at hh₀
  have he : r*((1+w/r)/(1+w/h)-1)+(h-r)*((1+w/h)⁻¹-1)=0 := by
    field_simp
    ring
  nlinarith [mul_le_mul_of_nonneg_left hr₀ hr.le,
    mul_le_mul_of_nonneg_left hh₀ (sub_nonneg.mpr hl)]

theorem stop_tail_cap (r h a : ℝ) (hr : 0 < r) (hl : r ≤ h)
    (ha : 0 < a) (hb : a ≤ 1) (hh : h ≤ 1) :
    r * log (1+(1/a-1)/r) ≤ h * (-log a-log h) := by
  have hh' : 0 < h := by linarith
  have hw : 0 ≤ 1/a-1 := by field_simp; linarith
  refine (stop_tail_slope r h (1/a-1) hr hl hw).trans ?_
  have hle : 1+(1/a-1)/h ≤ 1/(a*h) := by
    field_simp
    nlinarith
  have hp : 0 < 1+(1/a-1)/h := by positivity
  have hlog := Real.log_le_log hp hle
  rw [Real.log_div one_ne_zero (by positivity), Real.log_one, Real.log_mul ha.ne' hh'.ne'] at hlog
  exact mul_le_mul_of_nonneg_left (by linarith) hh'.le

theorem stop_paid (cost initial bad mass H A C S : ℝ)
    (hH : 0 < H) (hA : 0 ≤ A)
    (h₁ : H*mass ≤ initial) (h₂ : bad ≤ A*mass)
    (h₃ : initial ≤ C*S) (h₄ : cost ≤ initial+bad) :
    cost ≤ C*(1+A/H)*S := by
  have hh : cost ≤ (1+A/H)*initial := by
    field_simp
    nlinarith [mul_le_mul_of_nonneg_left h₁ hA, mul_le_mul_of_nonneg_left h₂ hH.le,
      mul_le_mul_of_nonneg_left h₄ hH.le]
  exact hh.trans ((mul_le_mul_of_nonneg_left h₃ (by positivity : 0 ≤ 1+A/H)).trans_eq (by ring))

theorem parameter_loss (a r : ℝ) (ha : 0 < a) (hb : a ≤ 1)
    (hr : 0 < r) (hm : 0 < mix a r) :
    -log a - 1 + log (tilt a r) ≤ pay a r / r := by
  have he := tilting_law a r ha hr hm
  rw [le_div_iff₀ hr]
  unfold pay
  nlinarith [congrArg (fun x : ℝ => x*r) he, mul_nonneg ha.le hr.le]

theorem shift_to_shell (a r t w : ℝ) (ha : 0 < a) (hb : a ≤ 1)
    (hr : 0 < r) (hm : 0 < mix a r)
    (ht : t-w ≤ max 0 (-log a-1+log (tilt a r))) :
    t ≤ w + pay a r/r := by
  have hu := max_le (div_nonneg (pay_nonneg a r hr hm) hr.le)
                     (parameter_loss a r ha hb hr hm)
  linarith

theorem two_chains {ι : Type} (s : Finset ι) (p q : ι → ℝ) (c d : ℝ)
    (hc : 0 ≤ c) (h₁ : d ≤ c * ∑ i ∈ s, p i)
    (h₂ : ∀ i ∈ s, p i ≤ c * q i) :
    d ≤ c^2 * ∑ i ∈ s, q i := by
  have h := mul_le_mul_of_nonneg_left (Finset.sum_le_sum h₂) hc
  rw [← Finset.mul_sum] at h
  exact h₁.trans (h.trans_eq (by ring))

theorem bounded_tri (c p q : ℝ) (hc : 0 < c) (hp : 0 < p) (hq : 0 < q) :
    tri c p q ≤ p + q/c := by
  unfold tri
  rw [div_le_iff₀ (by positivity)]
  field_simp
  nlinarith [mul_nonneg (sq_nonneg (c+1)) (mul_nonneg hp.le hq.le)]

theorem large_ratio (c x t : ℝ) (hc : 0 < c) (ht : 1 < t) (hx : t ≤ x) :
    (1-1/t)^2/(1+c/t) * x ≤ tri c x 1 := by
  have ht' : 0 < t := by linarith
  have hx' : 0 < x := by linarith
  have h : 1/t ≤ 1 := by field_simp; linarith
  have hf : 1/x ≤ 1/t := one_div_le_one_div_of_le ht' hx
  have h₁ : (1-1/t)^2 ≤ (1-1/x)^2 := by nlinarith
  have h₂ : 1+c/x ≤ 1+c/t := by
    rw [div_eq_mul_one_div c x, div_eq_mul_one_div c t]
    gcongr
  have h₃ := div_le_div₀ (sq_nonneg (1-1/x)) h₁ (by positivity : 0 < 1+c/x) h₂
  apply (mul_le_mul_of_nonneg_right h₃ hx'.le).trans_eq
  unfold tri
  field_simp

theorem small_ratio (c x t : ℝ) (hc : 0 < c) (hx : 0 < x) (ht : x ≤ t) :
    tri c x 1 ≤ (t+1)/c * tri 1 x 1 := by
  have hp : 0 < t := by linarith
  unfold tri
  field_simp
  nlinarith [mul_nonneg (sq_nonneg (x-1)) (show 0 ≤ (t+1)*(x+c)-c*(x+1) by nlinarith)]

theorem compare_unit (c x : ℝ) (hc : 1 ≤ c) (hx : 0 < x) :
    tri 1 x 1 ≤ c*tri c x 1 := by
  have hp : 0 < c := by linarith
  unfold tri
  field_simp
  nlinarith [mul_nonneg (sq_nonneg (x-1)) (show 0 ≤ c*(x+1)-(x+c) by nlinarith)]

end Clip


section ParameterOrder

def budget (a : ℝ) : ℝ := -log a-1+a
def vertex (a x : ℝ) : ℝ := a*(x-1)^2 / mix a x

theorem budget_pos (a : ℝ) (ha : 0 < a) (hb : a < 1) : 0 < budget a := by
  unfold budget
  linarith [Real.log_lt_sub_one_of_pos ha hb.ne]

theorem budget_slope (a : ℝ) (ha : a ≠ 0) :
    HasDerivAt budget (-(1-a)/a) a := by
  have h := ((Real.hasDerivAt_log ha).neg.sub_const 1).add (hasDerivAt_id' a)
  convert h using 1 <;> try rfl
  field_simp
  ring

theorem vertex_slope (a x : ℝ) (hm : mix a x ≠ 0) :
    HasDerivAt (fun b => vertex b x) ((x-1)^2 / (mix a x)^2) a := by
  have m : HasDerivAt (fun b => mix b x) (1*(x-1)) a :=
    ((hasDerivAt_id' a).mul_const (x-1)).const_add 1
  have h := ((hasDerivAt_id' a).mul_const ((x-1)^2)).div m hm
  convert h using 1 <;> try rfl
  unfold mix at *
  field_simp
  ring

theorem segment_down (x y : ℝ) (hxy : x ≤ y) (f g : ℝ → ℝ)
    (h : ∀ u ∈ Set.Icc x y, HasDerivAt f (g u) u ∧ g u ≤ 0) : f y ≤ f x := by
  have hd : AntitoneOn f (Set.Icc x y) := by
    apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc x y)
      (f' := g)
    · exact fun u hu => (h u hu).1.continuousAt.continuousWithinAt
    · exact fun u hu => (h u (interior_subset hu)).1.hasDerivWithinAt
    · exact fun u hu => (h u (interior_subset hu)).2
  exact hd ⟨le_rfl, hxy⟩ ⟨hxy, le_rfl⟩ hxy

theorem pay_lower_slope (a x : ℝ) (ha : 0 < a) (hm : mix a x ≠ 0) :
    HasDerivAt (fun b => pay b x-budget b*vertex b x)
      (-(budget a)*((x-1)^2/(mix a x)^2)) a := by
  have h := (pay_parameter a x hm).sub ((budget_slope a ha.ne').mul (vertex_slope a x hm))
  convert h using 1 <;> try rfl
  unfold vertex
  field_simp
  ring

theorem pay_lower (a x : ℝ) (ha : 0 < a) (hb : a ≤ 1) (hx : 0 < x) :
    budget a*vertex a x ≤ pay a x := by
  have h := segment_down a 1 hb (fun b => pay b x-budget b*vertex b x)
    (fun b => -(budget b)*((x-1)^2/(mix b x)^2)) (by
      intro b h
      have hp := lt_of_lt_of_le ha h.1
      have hh : 0 ≤ budget b := by
        unfold budget
        linarith [Real.log_le_sub_one_of_pos hp]
      exact ⟨pay_lower_slope b x hp (mix_pos b x hp.le h.2 hx).ne',
        mul_nonpos_of_nonpos_of_nonneg (by linarith) (by positivity)⟩)
  have h₁ : pay 1 x = 0 := by simp [pay, mix]
  have h₂ : budget 1 = 0 := by simp [budget]
  rw [h₁, h₂] at h
  linarith

theorem ratio_derivative (a x : ℝ) (ha : 0 < a) (hb : a < 1) (hx : 0 < x) :
    HasDerivAt (fun b => -(pay b x/budget b))
      (-((1-a)*(pay a x-budget a*vertex a x)/(a*(budget a)^2))) a := by
  have hm := mix_pos a x ha.le hb.le hx
  have hp := budget_pos a ha hb
  have h := ((pay_parameter a x hm.ne').div (budget_slope a ha.ne') hp.ne').neg
  convert h using 1 <;> try rfl
  unfold vertex
  field_simp
  ring

theorem ratio_order (r a x : ℝ) (hr : 0 < r) (h : r ≤ a) (hb : a < 1) (hx : 0 < x) :
    pay r x/budget r ≤ pay a x/budget a := by
  have hh := segment_down r a h (fun b => -(pay b x/budget b))
    (fun b => -((1-b)*(pay b x-budget b*vertex b x)/(b*(budget b)^2))) (by
      intro b hv
      have hp := lt_of_lt_of_le hr hv.1
      have h₁ := lt_of_le_of_lt hv.2 hb
      have hk := pay_lower b x hp h₁.le hx
      exact ⟨ratio_derivative b x hp h₁ hx, neg_nonpos.mpr
        (div_nonneg (mul_nonneg (by linarith) (by linarith)) (by positivity))⟩)
  linarith

theorem pay_down (r a x : ℝ) (hr : 0 < r) (h : r ≤ a) (hb : a ≤ 1) (hx : 0 < x) :
    pay a x ≤ pay r x := by
  apply segment_down r a h (fun b => pay b x) (fun b => -(1-b)*(x-1)^2/mix b x)
  intro b hv
  have hm := mix_pos b x (le_trans hr.le hv.1) (le_trans hv.2 hb) hx
  exact ⟨pay_parameter b x hm.ne', div_nonpos_of_nonpos_of_nonneg
    (mul_nonpos_of_nonpos_of_nonneg (by linarith [hv.2]) (sq_nonneg _)) hm.le⟩

theorem ratio_payment (a r h x : ℝ) (ha : 0 < a) (hb : a < 1) (hh : 0 < h)
    (hs : h ≤ 1) (hr : h ≤ r) (hx : 0 < x) :
    pay (tilt a r) x ≤ (1-log h/budget a)*pay a x := by
  have hp := lt_of_lt_of_le hh hr
  have hm := mix_pos a r ha.le hb.le hp
  have ht := tilt_le a r hb.le hm
  have hl := live_prefix a r h ha hb.le hh hs hr hm
  have hi : 0 < a*h := by positivity
  have hy : a*h ≤ a := mul_le_of_le_one_right ha.le hs
  have hv := budget_pos (a*h) hi (lt_of_le_of_lt hy hb)
  have hk := budget_pos a ha hb
  have hq := ratio_order (a*h) a x hi hy hb hx
  rw [div_le_div_iff₀ hv hk] at hq
  have hj : budget (a*h) ≤ budget a-log h := by
    unfold budget
    rw [Real.log_mul ha.ne' hh.ne']
    linarith
  have hp' := pay_nonneg a x hx (mix_pos a x ha.le hb.le hx)
  apply (pay_down (a*h) (tilt a r) x hi hl ht hx).trans
  field_simp
  linarith [mul_le_mul_of_nonneg_left hj hp']

end ParameterOrder


section FiniteTree

/-- q gives the reference probabilities of the children. q*y gives the true ones. -/
inductive LawTree where
| leaf
| fork (n : ℕ) (q y : Fin n → ℝ) (hq : ∀ i, 0 < q i) (hy : ∀ i, 0 < y i)
    (sq : ∑ i, q i = 1) (sp : ∑ i, q i*y i = 1) (next : Fin n → LawTree)

def terminal (a : ℝ) : LawTree → ℝ → ℝ
| .leaf, r => pay a r
| .fork _ q y _ _ _ _ next, r => ∑ i, q i*terminal a (next i) (r*y i)

def charges (a : ℝ) : LawTree → ℝ
| .leaf => 0
| .fork _ q y _ _ _ _ next =>
    (∑ i, q i*pay a (y i)) + ∑ i, q i*y i*charges a (next i)

def preCost (a h : ℝ) : ℝ := 1-log h/budget a
def postCost (a h : ℝ) : ℝ := 1+h*(-log a-log h)/pay a h

theorem pay_strict (a h : ℝ) (ha : 0 < a) (hb : a < 1)
    (hh : 0 < h) (hs : h < 1) : 0 < pay a h := by
  have hm := mix_pos a h ha.le hb.le hh
  have hne : mix a h / h ≠ 1 := by
    rw [Ne, div_eq_iff hh.ne']
    unfold mix
    nlinarith
  have u := log_lt_sub_one_of_pos (div_pos hm hh) hne
  rw [Real.log_div hm.ne' hh.ne'] at u
  have v := mul_lt_mul_of_pos_right u hh
  rw [sub_mul, sub_mul, div_mul_cancel₀ _ hh.ne'] at v
  unfold pay
  unfold mix at v ⊢
  linarith

theorem pay_decreases_before_one (a r h : ℝ) (ha : 0 < a) (hb : a < 1)
    (hr : 0 < r) (hl : r ≤ h) (hh : h ≤ 1) : pay a h ≤ pay a r := by
  apply segment_down r h hl (pay a) (fun x => log x-log (mix a x)+a-x*a/mix a x)
  intro x hx
  have hp := lt_of_lt_of_le hr hx.1
  have hq := le_trans hx.2 hh
  have hm := mix_pos a x ha.le hb.le hp
  refine ⟨pay_derivative a x hp.ne' hm.ne', ?_⟩
  have k := log_le_sub_one_of_pos (div_pos hp hm)
  rw [Real.log_div hp.ne' hm.ne'] at k
  have hk : x/mix a x ≤ 1 := by rw [div_le_iff₀ hm]; unfold mix; nlinarith
  rw [mul_div_right_comm]
  nlinarith

theorem costs_at_least_one (a h : ℝ) (ha : 0 < a) (hb : a < 1)
    (hh : 0 < h) (hs : h < 1) : 1 ≤ preCost a h ∧ 1 ≤ postCost a h := by
  have h₁ := Real.log_nonpos ha.le hb.le
  have h₂ := Real.log_nonpos hh.le hs.le
  have h₃ := budget_pos a ha hb
  have h₄ := pay_strict a h ha hb hh hs
  unfold preCost postCost
  constructor
  · linarith [div_nonpos_of_nonpos_of_nonneg h₂ h₃.le]
  · exact le_add_of_nonneg_right (div_nonneg (mul_nonneg hh.le (by linarith)) h₄.le)

theorem charges_nonneg (a : ℝ) (ha : 0 < a) (hb : a < 1) (tree : LawTree) :
    0 ≤ charges a tree := by
  induction tree with
  | leaf => exact le_rfl
  | fork n q y hq hy sq sp next ih =>
    rw [charges]
    exact add_nonneg
      (sum_nonneg fun i _ => mul_nonneg (hq i).le
        (pay_nonneg a _ (hy i) (mix_pos a _ ha.le hb.le (hy i))))
      (sum_nonneg fun i _ => mul_nonneg (mul_nonneg (hq i).le (hy i).le) (ih i))

theorem terminal_cap (a : ℝ) (ha : 0 < a) (hb : a < 1) (tree : LawTree)
    (r : ℝ) (hr : 0 < r) :
    terminal a tree r ≤ (-log a)*r - (1-a)*(r-1) := by
  induction tree generalizing r with
  | leaf =>
    rw [terminal, pay]
    have h := Real.log_le_log (mul_pos ha hr) (show a*r ≤ mix a r by unfold mix; linarith)
    rw [Real.log_mul ha.ne' hr.ne'] at h
    nlinarith
  | fork n q y hq hy sq sp next ih =>
    rw [terminal]
    calc
      _ ≤ ∑ i, ((-log a)*r*(q i*y i)-(1-a)*(r*(q i*y i)-q i)) := by
        apply Finset.sum_le_sum
        intro i _
        exact (mul_le_mul_of_nonneg_left (ih i (r*y i) (mul_pos hr (hy i))) (hq i).le).trans_eq
          (by ring)
      _ = _ := by
        rw [sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, sum_sub_distrib,
            ← Finset.mul_sum, sq, sp]
        ring

theorem endpoint_loss (a r : ℝ) (ha : 0 < a) (hb : a < 1) (hr : 0 < r) :
    (-log a)*r - (1-a)*(r-1) - pay a r = r*log (1+(1/a-1)/r) := by
  have hm := mix_pos a r ha.le hb.le hr
  have h : 1+(1/a-1)/r = mix a r/(a*r) := by unfold mix; field_simp; ring
  unfold pay
  rw [h, Real.log_div hm.ne' (mul_pos ha hr).ne', Real.log_mul ha.ne' hr.ne']
  ring

theorem stopped_tree (a h : ℝ) (ha : 0 < a) (hb : a < 1) (hh : 0 < h)
    (hs : h < 1) (tree : LawTree) (r : ℝ) (hr : 0 < r) (hl : r ≤ h) :
    terminal a tree r ≤ postCost a h * pay a r := by
  have hp := pay_strict a h ha hb hh hs
  have hd := (costs_at_least_one a h ha hb hh hs).2
  have hc := pay_decreases_before_one a r h ha hb hr hl hs.le
  have ht := stop_tail_cap r h a hr hl ha hb.le hs.le
  have hz : (postCost a h-1)*pay a h = h*(-log a-log h) := by
    unfold postCost
    field_simp
    ring
  linarith [terminal_cap a ha hb tree r hr, endpoint_loss a r ha hb hr,
    mul_le_mul_of_nonneg_left hc (sub_nonneg.mpr hd)]

theorem node_payment {n : ℕ} (a r h : ℝ) (ha : 0 < a) (hb : a < 1)
    (hh : 0 < h) (hs : h < 1) (hr : h ≤ r)
    (q y : Fin n → ℝ) (hq : ∀ i, 0 < q i) (hy : ∀ i, 0 < y i)
    (sq : ∑ i, q i = 1) (sp : ∑ i, q i*y i = 1) :
    ∑ i, q i*pay a (r*y i) ≤ pay a r + preCost a h * r * ∑ i, q i*pay a (y i) := by
  have hp := lt_of_lt_of_le hh hr
  have hm := mix_pos a r ha.le hb.le hp
  have ht := tilt_pos a r ha hp hm
  rw [finite_prefix univ q y a r hp (fun i _ => hy i) hm
      (fun i _ => mix_pos _ _ ht.le (tilt_le a r hb.le hm) (hy i)) sq sp]
  have hs' : ∑ i, q i*pay (tilt a r) (y i) ≤ preCost a h * ∑ i, q i*pay a (y i) := by
    rw [Finset.mul_sum]
    apply sum_le_sum
    intro i _
    exact (mul_le_mul_of_nonneg_left (ratio_payment a r h (y i) ha hb hh hs.le hr (hy i))
      (hq i).le).trans_eq (by unfold preCost; ring)
  linarith [mul_le_mul_of_nonneg_left hs' hp.le]

theorem tree_estimate (a h : ℝ) (ha : 0 < a) (hb : a < 1) (hh : 0 < h) (hs : h < 1)
    (tree : LawTree) (r : ℝ) (hr : 0 < r) :
    terminal a tree r ≤ postCost a h * (pay a r + preCost a h*r*charges a tree) := by
  obtain ⟨hc, hd⟩ := costs_at_least_one a h ha hb hh hs
  have hd' : 0 ≤ postCost a h := by linarith
  have hc' : 0 ≤ preCost a h := by linarith
  induction tree generalizing r with
  | leaf =>
    rw [terminal, charges, mul_zero, add_zero]
    exact le_mul_of_one_le_left (pay_nonneg a _ hr (mix_pos a _ ha.le hb.le hr)) hd
  | fork n q y hq hy sq sp next ih =>
    rcases le_total r h with hl|hl
    · exact (stopped_tree a h ha hb hh hs _ r hr hl).trans (mul_le_mul_of_nonneg_left
        (le_add_of_nonneg_right (mul_nonneg (mul_nonneg hc' hr.le)
          (charges_nonneg a ha hb _))) hd')
    rw [terminal, charges]
    calc
      _ ≤ ∑ i, postCost a h * (q i*pay a (r*y i) +
            preCost a h*r*(q i*y i*charges a (next i))) := by
        apply Finset.sum_le_sum
        intro i _
        exact (mul_le_mul_of_nonneg_left (ih i (r*y i) (mul_pos hr (hy i))) (hq i).le).trans_eq
          (by ring)
      _ ≤ _ := by
        rw [← Finset.mul_sum, sum_add_distrib, ← Finset.mul_sum]
        exact mul_le_mul_of_nonneg_left
          (by linarith [node_payment a r h ha hb hh hs hl q y hq hy sq sp]) hd'

/-- NP7 for arbitrary finite positive probability trees, of arbitrary depth and arity. -/
theorem tree_chain (a h : ℝ) (ha : 0 < a) (hb : a < 1) (hh : 0 < h) (hs : h < 1)
    (tree : LawTree) :
    terminal a tree 1 ≤ (1-log h/budget a)*(1+h*(-log a-log h)/pay a h)*charges a tree := by
  have hl := tree_estimate a h ha hb hh hs tree 1 one_pos
  rw [pay_one, zero_add, mul_one] at hl
  unfold preCost postCost at hl
  exact hl.trans_eq (by ring)

end FiniteTree


section FiniteShell

theorem pay_gap (a b x : ℝ) (ha : 0 < a) (hb : a ≤ b) (hc : b ≤ 1)
    (hx : 0 < x) :
    pay a x-pay b x ≤ x*(log b-log a)+(a-b)*(x-1) := by
  have hp := lt_of_lt_of_le ha hb
  have hm := mix_pos a x ha.le (le_trans hb hc) hx
  have hn := mix_pos b x hp.le hc hx
  have hu : a*mix b x ≤ b*mix a x := by unfold mix; linarith
  have h := Real.log_le_log (mul_pos ha hn) hu
  rw [Real.log_mul ha.ne' hn.ne', Real.log_mul hp.ne' hm.ne'] at h
  unfold pay
  linarith [mul_le_mul_of_nonneg_left h hx.le]

theorem parameter_gap {ι : Type} (s : Finset ι) (q y : ι → ℝ)
    (a b : ℝ) (ha : 0 < a) (ha' : a ≤ 1) (hb : 0 < b) (hb' : b ≤ 1)
    (hq : ∀ i ∈ s, 0 ≤ q i) (hy : ∀ i ∈ s, 0 < y i)
    (sq : ∑ i ∈ s, q i = 1) (sp : ∑ i ∈ s, q i*y i = 1) :
    (∑ i ∈ s, q i*pay a (y i))-(∑ i ∈ s, q i*pay b (y i)) ≤ max 0 (log b-log a) := by
  rcases le_total b a with h|h
  · apply le_max_of_le_left
    exact sub_nonpos.mpr (sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_left (pay_down b a (y i) hb h ha' (hy i hi)) (hq i hi))
  apply le_max_of_le_right
  rw [← sum_sub_distrib]
  calc
    _ ≤ ∑ i ∈ s, (q i*y i * (log b-log a) + (a-b)*(q i*y i-q i)) := by
      apply sum_le_sum
      intro i hi
      linarith [mul_le_mul_of_nonneg_left (pay_gap a b (y i) ha h hb' (hy i hi)) (hq i hi)]
    _ = _ := by
      rw [sum_add_distrib, ← Finset.sum_mul, ← Finset.mul_sum, sum_sub_distrib, sp, sq]
      ring

theorem finite_shell {ι : Type} (s : Finset ι) (q y : ι → ℝ)
    (a b r : ℝ) (ha : 0 < a) (ha' : a < 1) (hb : 0 < b) (hb' : b ≤ 1)
    (hg : -log b ≤ -log a-1) (hr : 0 < r)
    (hq : ∀ i ∈ s, 0 ≤ q i) (hy : ∀ i ∈ s, 0 < y i)
    (sq : ∑ i ∈ s, q i = 1) (sp : ∑ i ∈ s, q i*y i = 1) :
    r * (∑ i ∈ s, q i*pay b (y i)) ≤ ∑ i ∈ s, q i*pay a (r*y i) := by
  have hm := mix_pos a r ha.le ha'.le hr
  have hp := tilt_pos a r ha hr hm
  have ht := tilt_le a r ha'.le hm
  rw [finite_prefix s q y a r hr hy hm (fun i hi => mix_pos _ _ hp.le ht (hy i hi)) sq sp]
  have h := parameter_gap s q y b (tilt a r) hb hb' hp ht hq hy sq sp
  have hu := h.trans (max_le_max (le_refl 0)
    (by linarith : log (tilt a r)-log b ≤ -log a-1+log (tilt a r)))
  have hh := mul_le_mul_of_nonneg_left (shift_to_shell a r _ _ ha ha'.le hr hm hu) hr.le
  rw [mul_add, mul_div_cancel₀ _ hr.ne'] at hh
  linarith

end FiniteShell

section Gram

theorem conditional_covariance {ι : Type} (s : Finset ι) (q x y : ι → ℝ)
    (h : ∑ i ∈ s, q i = 1) :
    (∑ i ∈ s, q i*x i*y i)-(∑ i ∈ s, q i*x i)*(∑ i ∈ s, q i*y i) =
      ∑ i ∈ s, q i*(x i-∑ j ∈ s, q j*x j)*(y i-∑ j ∈ s, q j*y j) := by
  let m := ∑ j ∈ s, q j*x j
  let n := ∑ j ∈ s, q j*y j
  have e : (∑ i ∈ s, q i*(x i-m)*(y i-n)) =
      ∑ i ∈ s, (q i*x i*y i-n*(q i*x i)-m*(q i*y i)+m*n*q i) :=
    sum_congr rfl fun _ _ => by ring
  rw [e, sum_add_distrib, sum_sub_distrib, sum_sub_distrib,
    ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum, h]
  unfold m n
  ring

theorem projection_identity {ι : Type} (s : Finset ι) (w y z : ι → ℝ)
    (hn : ∑ i ∈ s, w i*(y i-z i)*z i = 0) :
    (∑ i ∈ s, w i*(y i)^2)-(∑ i ∈ s, w i*(z i)^2) =
      ∑ i ∈ s, w i*(y i-z i)^2 := by
  rw [← sum_sub_distrib]
  calc
    _ = ∑ i ∈ s, (w i*(y i-z i)^2+2*(w i*(y i-z i)*z i)) :=
      sum_congr rfl fun _ _ => by ring
    _ = _ := by rw [sum_add_distrib, ← Finset.mul_sum, hn]; ring

theorem projection_error {ι : Type} (s : Finset ι) (w y z f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hs : ∑ i ∈ s, w i = 1)
    (hn : ∑ i ∈ s, w i*(y i-z i)*z i = 0)
    (hopt : (∑ i ∈ s, w i*(y i-z i)^2) ≤ ∑ i ∈ s, w i*(y i-f i)^2)
    (d : ℝ) (hd : ∀ i ∈ s, |y i-f i| ≤ d) :
    (∑ i ∈ s, w i*(y i)^2)-(∑ i ∈ s, w i*(z i)^2) ∈ Set.Icc (0:ℝ) (d^2) := by
  rw [projection_identity s w y z hn]
  refine ⟨sum_nonneg fun i hi => mul_nonneg (hw i hi) (sq_nonneg _), hopt.trans ?_⟩
  calc
    _ ≤ ∑ i ∈ s, w i*d^2 := by
      apply sum_le_sum
      intro i hi
      exact mul_le_mul_of_nonneg_left (by nlinarith [abs_le.mp (hd i hi)]) (hw i hi)
    _ = _ := by rw [← sum_mul, hs, one_mul]

theorem moment_dimension (m : ℝ) :
    (m+1)*(m+2)*(2*m+3)/6-(m+1)*m*(2*m+1)/6=(m+1)^2 := by ring

theorem fourier_budget (r d b k l : ℝ) (hr : 0 < r)
    (hd : (2/r)*(16*b+6*k+l) ≤ d) :
    16*b+l-r*d/2 ≤ -6*k := by
  rw [div_mul_eq_mul_div, div_le_iff₀ hr] at hd
  linarith

theorem matrix_reparametrize (p q c : ℝ) (hc : 0 < c) :
    1/(1+c)*p+(1-1/(1+c))*q = (p+c*q)/(1+c) := by
  field_simp
  ring

theorem generalized_resolvent (p q c : ℝ) (hc : 0 < c) (hp : 0 < p) (hq : 0 < q) :
    (1/(1+c))*(p-q)^2 / ((1/(1+c))*p+(1-1/(1+c))*q) = tri c p q := by
  rw [matrix_reparametrize p q c hc, tri]
  field_simp

theorem positive_residual (v g z x : ℝ) (hg : 0 < g) :
    g*x^2-2*x*v+z = g*(x-v/g)^2 + (z-v^2/g) := by
  field_simp
  ring

theorem schur_scalar (v g z : ℝ) (hg : 0 < g) :
    (∀ x : ℝ, 0 ≤ g*x^2-2*x*v+z) ↔ v^2/g ≤ z := by
  constructor
  · intro h
    have hh := h (v/g)
    rw [positive_residual v g z _ hg, sub_self] at hh
    linarith
  · intro h x
    rw [positive_residual v g z _ hg]
    exact add_nonneg (mul_nonneg hg.le (sq_nonneg _)) (sub_nonneg.mpr h)

theorem low_input_upper (x y e : ℝ) (he : 0 ≤ e) (hs : e ≤ 1)
    (hx : |x-1| ≤ e) (hy : |y-1| ≤ e) :
    |x*y-1| ≤ 3*e := by
  obtain ⟨xl,xu⟩ := abs_le.mp hx
  obtain ⟨yl,yu⟩ := abs_le.mp hy
  rw [abs_le]
  constructor <;> nlinarith [mul_nonneg (show 0 ≤ x-1+e by linarith)
    (show 0 ≤ y-1+e by linarith)]

theorem matrix_perturbation (e : ℝ) (he : 0 ≤ e) (hs : e ≤ 1/2) :
    2*e+e^2+e*(1+e)^2/(1-e) ≤ 16*e := by
  have hp : 0 < 1-e := by linarith
  field_simp
  nlinarith [mul_nonneg he (show 0 ≤ 13-19*e by linarith)]

theorem auxiliary_density (p q t : ℝ) :
    p+q = 2*(t*p+(1-t)*q)+(1-2*t)*(p-q) := by ring

theorem auxiliary_cost (p q t : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1) :
    (p+q)^2 ≤ 8*(t*p+(1-t)*q)^2+2*(p-q)^2 := by
  have h : (1-2*t)^2 ≤ 1 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right h (sq_nonneg (p-q)),
    sq_nonneg (2*(t*p+(1-t)*q)-(1-2*t)*(p-q))]

theorem projected_table (p q c : ℝ) (hp : 0 < p) (hq : 0 < q) (hc : 1 ≤ c) :
    (p+q)^2/(p+c*q) ≤ p+q := by
  have hh : 0 < c := by linarith
  rw [div_le_iff₀ (by positivity)]
  nlinarith [mul_nonneg (show 0 ≤ c*q-q by nlinarith) (show 0 ≤ p+q by positivity)]

end Gram


section Gaussian

theorem shifted_kernel (h u v z a s t : ℝ) (ha : 0 < a) (hs : s^2=t) :
    h*u-(z-s*((h-v)/a+a*u))^2/2 =
      ((1-t)*h+t*v+a*s*z)*u-(z-s*((h-v)/a))^2/2-t*a^2*u^2/2 := by
  rw [← hs]
  field_simp
  ring

theorem endpoint_cancellation (h v z a : ℝ) :
    (1-(1:ℝ))*h+1*v+a*1*z = v+a*z := by ring

theorem markov_debit (q qe qf qef a b z : ℝ)
    (h₁ : q-qe = a) (h₂ : qf-qef = b) (h₃ : a-b = z) :
    q-qe-qf+qef = z := by linarith

theorem score_difference (p q a b z : ℝ) (hp : 0 < p) (hq : 0 < q) :
    ((a-z)*p*q-p*((b-z)*q))/q^2 = p/q*(a-b) := by
  field_simp
  ring

theorem divergence_derivative (p q x d e g v : ℝ) (h : p=x*q) (hq : q ≠ 0) :
    g*d+(v-x*g)*e = g*(d-p/q*e)+v*e := by
  rw [h, mul_div_cancel_right₀ _ hq]
  ring

theorem drift_minus_diffusion (p q x g a b : ℝ) (h : p=x*q) :
    -(q*g*(x*(a-b))^2)/2+g*(x*(a-b))*(p*a-x*q*b) = p*x*g*(a-b)^2/2 := by
  rw [h]
  ring

theorem tri_slope (c x : ℝ) (h : x+c ≠ 0) :
    HasDerivAt (fun y => (y-1)^2/(y+c)) (1-(1+c)^2/(x+c)^2) x := by
  have h₁ := ((hasDerivAt_id' x).sub_const 1).pow 2
  have h₂ := (hasDerivAt_id' x).add_const c
  convert h₁.div h₂ h using 1 <;> try rfl
  simp only [Pi.pow_apply]
  field_simp
  ring

theorem tri_curvature (c x : ℝ) (h : x+c ≠ 0) :
    HasDerivAt (fun y => 1-(1+c)^2/(y+c)^2) (2*(1+c)^2/(x+c)^3) x := by
  have d := ((hasDerivAt_id' x).add_const c).pow 2
  have u := (hasDerivAt_const x ((1+c)^2)).div d (pow_ne_zero 2 h)
  convert u.const_sub 1 using 1 <;> try rfl
  simp only [Pi.pow_apply]
  field_simp
  ring

theorem clipped_score (a x : ℝ) (hx : x ≠ 0) :
    x*((1-a)^2/(x*(mix a x)^2))/2 = (1-a)^2/(2*(mix a x)^2) := by
  rw [← mul_div_assoc, mul_div_mul_left _ _ hx]
  ring

theorem tri_peak (c x : ℝ) (hc : 1 ≤ c) (hx : 0 ≤ x) :
    (1+c)^2*x/(x+c)^3 ≤ 16/27 := by
  have hp : 0 < c := by linarith
  have h₁ : (1+c)^2 ≤ 4*c^2 := by nlinarith
  rw [div_le_iff₀ (by positivity)]
  nlinarith [mul_nonneg (sq_nonneg (2*x-c)) (show 0 ≤ x+4*c by linarith),
    mul_le_mul_of_nonneg_right h₁ hx]

theorem posterior_projection (a b : ℝ) :
    a^2-b^2-(a-b)^2 = 2*(a-b)*b := by ring

theorem second_score (p g c a m : ℝ) :
    -2*p*g^2/2+2*p*g*(c+a*m)-2*p*g*a*m = p*(c^2-(g-c)^2) := by ring

theorem bessel_flux (r z z₁ z₂ k k₁ k₂ : ℝ) (hr : 0 < r)
    (hz : z₂+3/r*z₁=z) :
    3*r^2*(z*k₁-z₁*k)+r^3*(z*k₂-z₂*k) = r^3*z*(k₂+3/r*k₁-k) := by
  have h : z₂=z-3/r*z₁ := by linarith
  rw [h]
  field_simp
  ring

theorem integrated_flux (r z a p q : ℝ) (hr : 0 < r) (hz : 0 < z) :
    3*r^2*z*p+r^3*(a*p+z*q) - (3/r+2*a/z)*(r^3*z*p)
       = r^3*(z*q-a*p) := by
  field_simp
  ring

theorem radial_ode (r z a b : ℝ) (hr : 0 < r) (hz : b+3/r*a=z) :
    3/4*z+3*r*a+r^2*b=(r^2+3/4)*z := by
  have h : b=z-3/r*a := by linarith
  rw [h]
  field_simp
  ring

theorem radial_change (b s : ℝ) (hb : 0 < b) (hs : s < 1) :
    (b+b*s/(1-s))^2/b=b/(1-s)^2 := by
  have h : 0 < 1-s := by linarith
  field_simp
  ring

theorem two_radii (x a b c d : ℝ) :
    (a^2*b^2)*(c^2*d^2)*x^2=(a*b*c*d*x)^2 := by ring

theorem integrated_side (a j c v : ℝ) (ha : 0 < a) (hj : 0 < j) (hc : 0 < c) :
    a*j*((1+c)^2*j/(j+c)^3)*(v/(a*j))^2 =
      (1+c)^2*v^2/(a*(j+c)^3) := by
  field_simp

theorem triangular_leak (h c : ℝ) (hh : 0 ≤ h) (hc : 1 ≤ c) :
    (1+c)^2/(h+c)^3 ≤ 4/c := by
  have hp : 0 < c := by linarith
  have hs : (1+c)^2 ≤ 4*c^2 := by nlinarith
  have hk : c^3 ≤ (h+c)^3 := by gcongr; linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right hs hp.le]

end Gaussian

section Guides

theorem radial_moment (u v : ℝ) (h : 0 ≤ v) (hu : u=3/2-v/2) : u ≤ 3/2 := by
  linarith

theorem three_components (d x b h m a p : ℝ)
    (h₁ : d = (b+x)*h) (h₂ : a = (b+x)*m) :
    d-a*p=(b+x)*(h-m*p) := by rw [h₁,h₂]; ring

theorem shifted_scale (b r : ℝ) (hb : 0 ≤ b) (hr : 0 ≤ r) :
    1/6 ≤ (1+b+r)/(1+6*b+r) ∧ (1+b+r)/(1+6*b+r) ≤ 1 := by
  constructor
  · rw [le_div_iff₀ (by positivity)]; linarith
  · rw [div_le_iff₀ (by positivity)]; linarith

theorem rare_tilt (t d k y : ℝ) (ht : 0 < t) (hd : t/2 < d)
    (hk : 0 ≤ k) (hy : k*d ≤ t*y) : k ≤ 2*y := by
  apply le_of_mul_le_mul_left _ ht
  nlinarith

theorem late_block (a m g : ℝ) :
    2*a*(m-g)+2*a*(g-1)+(a-1)+g+(m-1)*(a-1)+(m-g) =
      2*a*(m-1)+a*m := by ring

theorem seed_exponent (c g : ℝ) (hc : 0 < c) (hg : 1/c ≤ g) :
    1 ≤ g*c := by rwa [div_le_iff₀ hc] at hg

theorem compact_charge (b r : ℝ) (hb : 1 ≤ b) (hr : 0 ≤ r) :
    1/((1+r)*(1+r/b))=b/((1+r)*(b+r)) := by
  have hp : 0 < b := by linarith
  field_simp

theorem partial_fractions (b r : ℝ) (hb : 1 < b) (hr : 0 ≤ r) :
    b/((1+r)*(b+r))=b/(b-1)*(1/(1+r)-1/(b+r)) := by
  have hp : 0 < b-1 := by linarith
  have hu : 0 < b := by linarith
  field_simp
  ring

theorem uniform_scale (r b : ℝ) (hb : 1 ≤ b) (hr : 0 ≤ r)
    (hi : 2*(b-1) ≤ r) :
    (1+r/b)/(1+r) ≤ 2/b := by
  have hp : 0 < b := by linarith
  field_simp
  linarith

theorem projected_force (r x : ℝ) : r^2-x^2 ≤ 2*r*(r-x) := by
  nlinarith [sq_nonneg (r-x)]

theorem hidden_means (a b p q : ℝ) :
    (a*p+b*q)/2-(a+b)/2*((p+q)/2)=(a-b)*(p-q)/4 := by ring

theorem conditional_cancellation (a b x : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (a/b)*(x/a) = x/b := by field_simp

theorem alternating_debit (a d b : ℝ) :
    (a^2/(4*b))^2*d^4-2*(a^2/(4*b))^2*d^2+(a^2/(4*b))^2 =
      a^4/(16*b^2)*(1-d^2)^2 := by ring

theorem false_positive (a d b : ℝ) (ha : 0 < a) (hd : 0 ≤ d) (hu : d < 1) (hb : 0 < b) :
    0 < a^4/(16*b^2)*(1-d^2)^2 := by
  have h : 0 < 1-d^2 := by nlinarith
  positivity

theorem five_staples (z : ℝ) (hl : 3 ≤ z) (hu : z ≤ 5) :
    (z-1)/4 ∈ Set.Icc (1/2:ℝ) 1 ∧ 1+4*((z-1)/4)=z := by
  exact ⟨⟨by linarith, by linarith⟩, by ring⟩

theorem hidden_gamma (b : ℝ) (hb : 1 ≤ b) :
    6*(1+b)/(4*(6*b-1)) ≤ 3/5 := by
  rw [div_le_iff₀ (by linarith)]
  linarith

theorem second_harmonic (b : ℝ) (hb : 1 ≤ b) :
    (3*b)^2 ≤ (5*b-1)^2+b ∧ (5*b-1)^2+b ≤ (5*b)^2 := by
  constructor <;> nlinarith

end Guides


section Rows

def slopeCost (x : ℝ) : ℝ := -log x - 1 + x
def capPhi (h x : ℝ) : ℝ := if x ≤ h then x*log (x/h)-x+h else 0
def capSlope (h x : ℝ) : ℝ := if x ≤ h then log (x/h) else 0
def jump (M a d : ℝ) : ℝ := if M*d ≤ a then a else 0

theorem log_two_gap : 0 < log 2-1/2 := by
  have h := Real.log_lt_sub_one_of_pos (by norm_num : (0:ℝ) < 2⁻¹)
    (by norm_num : (2:ℝ)⁻¹ ≠ 1)
  rw [Real.log_inv] at h
  linarith

theorem slopeCost_pos (x : ℝ) (hx : 0 < x) : 0 ≤ slopeCost x := by
  unfold slopeCost
  linarith [Real.log_le_sub_one_of_pos hx]

theorem slopeCost_lower (x : ℝ) (hx : 0 < x) (hu : x ≤ 1/2) :
    log 2-1/2 ≤ slopeCost x := by
  have h := Real.log_le_sub_one_of_pos (show 0 < 2*x by positivity)
  rw [Real.log_mul (by norm_num) hx.ne'] at h
  unfold slopeCost
  linarith

theorem capPhi_positive (h a : ℝ) (hh : 0 < h) (ha : 0 < a) : 0 ≤ capPhi h a := by
  unfold capPhi
  split
  · have h₁ := Real.log_le_sub_one_of_pos (div_pos hh ha)
    rw [Real.log_div hh.ne' ha.ne'] at h₁
    have h₂ := mul_le_mul_of_nonneg_left h₁ ha.le
    rw [mul_sub, mul_sub, mul_div_cancel₀ _ ha.ne'] at h₂
    rw [Real.log_div ha.ne' hh.ne']
    linarith
  · exact le_rfl

theorem capPhi_upper (h a : ℝ) (hh : 0 < h) (ha : 0 < a) : capPhi h a ≤ h := by
  unfold capPhi
  split
  next hx =>
    have h₀ := Real.log_nonpos (div_pos ha hh).le ((div_le_iff₀ hh).mpr (by linarith))
    nlinarith
  · exact hh.le

theorem capPhi_linear (h a : ℝ) (hh : 0 < h) (ha : 0 < a) (hx : a ≤ h) :
    capPhi h a ≤ h-a := by
  rw [capPhi, if_pos hx]
  have h₀ := Real.log_nonpos (div_pos ha hh).le ((div_le_iff₀ hh).mpr (by linarith))
  nlinarith

theorem cap_gap_inside (h a d : ℝ) (hh : 0 < h) (ha : 0 < a) (hd : 0 < d)
    (hu : a ≤ h) (hv : d ≤ h) :
    capPhi h a-capPhi h d-capSlope h d*(a-d)=a*slopeCost (d/a) := by
  rw [capPhi, capPhi, capSlope, if_pos hu, if_pos hv, if_pos hv, slopeCost,
    Real.log_div ha.ne' hh.ne', Real.log_div hd.ne' hh.ne', Real.log_div hd.ne' ha.ne']
  field_simp
  ring

theorem cap_gap_outside (h a d : ℝ) (hh : 0 < h) (hu : h < a) (hv : d ≤ h) :
    a*slopeCost (d/h) ≤ capPhi h a-capPhi h d-capSlope h d*(a-d) := by
  rw [capPhi, capPhi, capSlope, if_neg hu.not_ge, if_pos hv, if_pos hv, slopeCost]
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr hu.le) (sub_nonneg.mpr hv)]

theorem cap_gap (M h a d : ℝ) (hM : 2 ≤ M) (hh : 0 < h) (ha : 0 < a)
    (hd : 0 < d) (hc : 2*a ≤ M*h) :
    (log 2-1/2)*jump M a d ≤ capPhi h a-capPhi h d-capSlope h d*(a-d) := by
  have hm : 0 < M := by linarith
  by_cases hj : M*d ≤ a
  · rw [jump, if_pos hj]
    have h₁ : 2*d ≤ a := by nlinarith
    have h₂ : 2*d ≤ h := by
      apply le_of_mul_le_mul_left _ hm
      nlinarith
    have hv : d ≤ h := by linarith
    rcases le_or_gt a h with hu|hu
    · rw [cap_gap_inside h a d hh ha hd hu hv, mul_comm]
      apply mul_le_mul_of_nonneg_left _ ha.le
      exact slopeCost_lower _ (div_pos hd ha) ((div_le_iff₀ ha).mpr (by linarith))
    · apply le_trans _ (cap_gap_outside h a d hh hu hv)
      rw [mul_comm]
      apply mul_le_mul_of_nonneg_left _ ha.le
      exact slopeCost_lower _ (div_pos hd hh) ((div_le_iff₀ hh).mpr (by linarith))
  rw [jump, if_neg hj, mul_zero]
  by_cases hv : d ≤ h
  · rcases le_or_gt a h with hu|hu
    · rw [cap_gap_inside h a d hh ha hd hu hv]
      exact mul_nonneg ha.le (slopeCost_pos _ (div_pos hd ha))
    · exact le_trans (mul_nonneg ha.le (slopeCost_pos _ (div_pos hd hh)))
        (cap_gap_outside h a d hh hu hv)
  · rw [show capPhi h d = 0 by simp [capPhi, hv],
        show capSlope h d = 0 by simp [capSlope, hv], zero_mul, sub_zero, sub_zero]
    exact capPhi_positive h a hh ha

/-- A bound for every prediction density in the tree. -/
def capTree (H : ℝ) : LawTree → ℝ → Prop
| .leaf, r => r ≤ H
| .fork _ _ y _ _ _ _ next, r =>
    r ≤ H ∧ ∀ i, capTree H (next i) (r*y i)

def rowHits (M : ℝ) : LawTree → ℝ → ℝ
| .leaf, _ => 0
| .fork _ q y _ _ _ _ next, r =>
    ∑ i, q i*(jump M (r*y i) r+rowHits M (next i) (r*y i))

theorem capTree_value (H r : ℝ) (tree : LawTree) (h : capTree H tree r) : r ≤ H := by
  cases tree with
  | leaf => exact h
  | fork => exact h.1

theorem charge_tree (M H h t : ℝ) (hM : 2 ≤ M) (hh : 0 < h)
    (hc : 2*H ≤ M*h) (hbound : ∀ u, 0 < u → u ≤ H → capPhi h u ≤ h-t*u)
    (tree : LawTree) (r : ℝ) (hr : 0 < r) (hb : capTree H tree r) :
    (log 2-1/2)*rowHits M tree r + capPhi h r ≤ h-t*r := by
  induction tree generalizing r with
  | leaf =>
    rw [rowHits, mul_zero, zero_add]
    exact hbound _ hr hb
  | fork n q y hq hy sq sp next ih =>
    have hp : ∀ i, 0 < r*y i := fun i => mul_pos hr (hy i)
    have hq' : ∀ i, r*y i ≤ H := fun i => capTree_value _ _ (next i) (hb.2 i)
    have h₁ : ∀ i, (log 2-1/2)*(jump M (r*y i) r+rowHits M (next i) (r*y i)) ≤
        (h-capPhi h r+capSlope h r*r) - (t+capSlope h r)*r*y i := by
      intro i
      have h₂ := cap_gap M h (r*y i) r hM hh (hp i) hr (by linarith [hq' i])
      have h₃ := ih i (r*y i) (hp i) (hb.2 i)
      linarith
    have step : (log 2-1/2)*rowHits M (.fork n q y hq hy sq sp next) r ≤
        ∑ i, ((h-capPhi h r+capSlope h r*r)*q i - (t+capSlope h r)*r*(q i*y i)) := by
      rw [rowHits, Finset.mul_sum]
      apply Finset.sum_le_sum
      intro i _
      linarith [mul_le_mul_of_nonneg_left (h₁ i) (hq i).le]
    rw [sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, sq, sp] at step
    linarith

/-- NP45 before integrating over the test point. -/
theorem row_bound (M H : ℝ) (hM : 2 ≤ M) (hH : 0 < H)
    (tree : LawTree) (r : ℝ) (hr : 0 < r) (hb : capTree H tree r) :
    (log 2-1/2)*rowHits M tree r ≤ min (2*H/M) (r*log (H/r)) := by
  have hm : 0 < M := by linarith
  have hh : 0 < 2*H/M := by positivity
  refine le_min ?_ ?_
  · have h := charge_tree M H (2*H/M) 0 hM hh (by field_simp; exact le_rfl)
      (fun u hu _ => by simpa using capPhi_upper _ u hh hu) tree r hr hb
    linarith [capPhi_positive _ r hh hr]
  · have h := charge_tree M H H 1 hM hH (by nlinarith)
      (fun u hu ht => by simpa using capPhi_linear _ u hH hu ht) tree r hr hb
    rw [capPhi, if_pos (capTree_value H r tree hb), Real.log_div hr.ne' hH.ne'] at h
    rw [Real.log_div hH.ne' hr.ne']
    linarith

theorem entropy_reference (p H v : ℝ) (hp : 0 < p) (hH : 0 < H) :
    p*log (H/p) ≤ v*p+H*Real.exp (-v)/Real.exp 1 := by
  have h := Real.log_le_sub_one_of_pos (show 0 < (H*Real.exp (-v)/Real.exp 1)/p by positivity)
  rw [Real.log_div (by positivity) hp.ne', Real.log_div (by positivity) (by positivity),
    Real.log_mul hH.ne' (by positivity), Real.log_exp, Real.log_exp] at h
  have h' := mul_le_mul_of_nonneg_right h hp.le
  rw [sub_mul, sub_mul, sub_mul, div_mul_cancel₀ _ hp.ne'] at h'
  rw [Real.log_div hH.ne' hp.ne']
  linarith

theorem threshold_kernel (r c : ℝ) (hr : 1 ≤ r) (hc : 0 < c) :
    (1-1/r)^2 / (1+c/r) ≤ min 1 (r/c) := by
  have hp : 0 < r := by linarith
  have hh : 1/r ≤ 1 := by field_simp; linarith
  have hi : (1-1/r)^2 ≤ 1 := by nlinarith [one_div_pos.mpr hp]
  rw [le_min_iff]
  constructor
  · rw [div_le_iff₀ (by positivity)]
    linarith [div_pos hc hp]
  · apply le_trans (div_le_div_of_nonneg_right hi (by positivity))
    field_simp
    linarith

theorem delayed_count (a m g : ℝ) :
    (2*a*(m-1)-4*(g-1))+4*(g-1)+(a-1)+g+(m-1)*(a-1)+(m-g) =
      2*a*(m-1)+a*m := by ring

end Rows

section Damped

theorem kernel_first (t z : ℝ) (h : 1+t*z ≠ 0) :
    HasDerivAt (fun x => 1/(1+t*x)) (-t/(1+t*z)^2) z := by
  have d := (hasDerivAt_const z (1 : ℝ)).div (((hasDerivAt_id' z).const_mul t).const_add 1) h
  convert d using 1 <;> try rfl
  ring

theorem kernel_second (t z : ℝ) (h : 1+t*z ≠ 0) :
    HasDerivAt (fun x => -t/(1+t*x)^2) (2*t^2/(1+t*z)^3) z := by
  have e : HasDerivAt (fun x => (1+t*x)^2) (↑(2:ℕ)*(1+t*z)^(2-1:ℕ)*(t*1)) z :=
    ((((hasDerivAt_id' z).const_mul t).const_add 1).pow 2)
  have d := (hasDerivAt_const z (-t)).div e (pow_ne_zero 2 h)
  convert d using 1 <;> try rfl
  field_simp
  ring

theorem kernel_damping (t z : ℝ) :
    -(2*z*(-t/(1+t*z)^2)+z^2*(2*t^2/(1+t*z)^3))/2 = t*z/(1+t*z)^3 := by
  field_simp
  ring

theorem kernel_mass (t z : ℝ) (h : 1+t*z ≠ 0) :
    1-1/(1+t*z) = t*z/(1+t*z)^3*(1+t*z)^2 ∧
    t*z/(1+t*z)^2 = t*z/(1+t*z)^3*(1+t*z) := by
  constructor <;> field_simp
  ring

theorem variance_cost {ι : Type} (s : Finset ι) (w g : ι → ℝ)
    (l d h y : ℝ) (hl : 0 < l)
    (h0 : ∑ i ∈ s, w i = l) (h1 : ∑ i ∈ s, w i*g i = -d)
    (h2 : ∑ i ∈ s, w i*(g i)^2 = 1-h) :
    ∑ i ∈ s, w i*(g i-y)^2 = 1-(h+d^2/l)+l*(y+d/l)^2 := by
  calc
    _ = ∑ i ∈ s, (w i*(g i)^2-(2*y)*(w i*g i)+y^2*w i) :=
      sum_congr rfl fun _ _ => by ring
    _ = _ := by
      rw [sum_add_distrib, sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum, h0, h1, h2]
      field_simp
      ring

theorem variance_minimum {ι : Type} (s : Finset ι) (w g : ι → ℝ)
    (l d h : ℝ) (hl : 0 < l) (hw : ∀ i ∈ s, 0 ≤ w i)
    (h0 : ∑ i ∈ s, w i = l) (h1 : ∑ i ∈ s, w i*g i = -d)
    (h2 : ∑ i ∈ s, w i*(g i)^2 = 1-h) :
    h+d^2/l ≤ 1 ∧ IsLeast (Set.range (fun y => ∑ i ∈ s, w i*(g i-y)^2)) (1-(h+d^2/l)) := by
  have e : ∑ i ∈ s, w i*(g i-(-d/l))^2 = 1-(h+d^2/l) := by
    rw [variance_cost s w g l d h _ hl h0 h1 h2]
    ring
  refine ⟨sub_nonneg.mp (e ▸ sum_nonneg (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))),
    ⟨-d/l, e⟩, ?_⟩
  rintro _ ⟨y, rfl⟩
  dsimp only
  rw [variance_cost s w g l d h _ hl h0 h1 h2]
  exact le_add_of_nonneg_right (by positivity)

theorem variance_weight_increasing (t z v : ℝ) (ht : 0 ≤ t) (hz : 0 ≤ z) (hv : z ≤ v) :
    t*z^3/(1+t*z)^3 ≤ t*v^3/(1+t*v)^3 := by
  have hp : 0 ≤ v := hz.trans hv
  have hc : z/(1+t*z) ≤ v/(1+t*v) := by
    field_simp
    linarith
  rw [mul_div_assoc, mul_div_assoc, ← div_pow, ← div_pow]
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity) hc 3) ht

theorem radial_flux (g : ℝ → ℝ) (z g' l : ℝ) (d : HasDerivAt g g' z)
    (hl : l = -(2*z*g z+z^2*g')/2) :
    HasDerivAt (fun x => -(x^2)*g x) (2*l) z := by
  have e : HasDerivAt (fun x => -(x^2)) (-(↑(2:ℕ)*z^(2-1:ℕ)*1)) z :=
    ((hasDerivAt_id' z).pow 2).neg
  have nd := e.mul d
  convert nd using 1 <;> try rfl
  rw [hl]
  ring

theorem reciprocal_flux (u : ℝ → ℝ) (z l : ℝ) (hu : u z ≠ 0)
    (d : HasDerivAt u (2*l) z) :
    HasDerivAt (fun x => -(1/2)/u x) (l/(u z)^2) z := by
  convert (hasDerivAt_const z (-(1/2):ℝ)).div d hu using 1 <;> try rfl
  ring

theorem reciprocal_rate (z u l omega h : ℝ) (hz : 0 < z) (hu : 0 < u) (hl : 0 < l)
    (hw : omega=h+(u/z)^2/l) :
    1/(z^2*(omega-h))=l/u^2 := by
  rw [hw, add_sub_cancel_left]
  field_simp

theorem damped_square (h d l c v : ℝ) (hl : 0 < l) :
    (h*c^2+2*d*c*v-l*v^2)+l*(v-d/l*c)^2=(h+d^2/l)*c^2 := by
  field_simp
  ring

theorem damped_matrix {ι : Type} (s : Finset ι) (h d l : ℝ) (c v : ι → ℝ)
    (hl : 0 < l) :
    (∑ i ∈ s, (h*(c i)^2+2*d*c i*v i-l*(v i)^2))+l*(∑ i ∈ s, (v i-d/l*c i)^2) =
      (h+d^2/l)*(∑ i ∈ s, (c i)^2) := by
  rw [Finset.mul_sum, Finset.mul_sum, ← sum_add_distrib]
  exact sum_congr rfl fun i _ => damped_square h d l _ _ hl

end Damped

section Layers

theorem layer_partition (a n : ℝ) :
    (2*a*(n-1)+a)+a*(n-1)=3*a*n-2*a := by ring

theorem reciprocal_average (r a v : ℝ) (hr : 1 ≤ r) (ha : 0 ≤ a)
    (hv : a^2 ≤ v) (hm : r^2*v = 1+4*a) : a ≤ 5/r := by
  have hp : 0 < r := by linarith
  rw [le_div_iff₀ hp]
  have hh := mul_le_mul_of_nonneg_left hv (sq_nonneg r)
  have h1 : (a*r)^2 ≤ 1+4*(a*r) := by
    nlinarith [mul_le_mul_of_nonneg_left hr ha]
  nlinarith [sq_nonneg (a*r-5)]

theorem seam_normalization (d x r b a : ℝ)
    (hx : 0 < x) (hr : 0 < r) (h : b=r*x^3)
    (hl : x ≤ d) (hu : d ≤ 2*x) (ha : a ≤ 5/r) :
    d^2/b + a/d ≤ 9/(x*r) := by
  have hd : 0 < d := hx.trans_le hl
  subst b
  have h1 : d^2/(r*x^3) ≤ 4/(x*r) := by field_simp; nlinarith
  have h2 : a/d ≤ 5/(x*r) := by
    rw [le_div_iff₀ hr] at ha
    field_simp
    nlinarith [mul_le_mul_of_nonneg_right ha hx.le]
  exact (add_le_add h1 h2).trans_eq (by ring)

theorem seam_variance (s d b u : ℝ)
    (hd : 0 < d) (hb : 0 < b) (hu : 0 < u)
    (hs : s^2*(d^2/b+1/(u*d))=1) :
    (s*d)^2 ≤ b ∧ s^2/(u*d) ≤ 1 := by
  rw [mul_add, ← mul_div_assoc, ← mul_div_assoc, mul_one] at hs
  have h1 : s^2*d^2/b ≤ 1 := by
    linarith [show 0 ≤ s^2/(u*d) by positivity]
  rw [div_le_iff₀ hb, one_mul, ← mul_pow] at h1
  exact ⟨h1, by linarith [show 0 ≤ s^2*d^2/b by positivity]⟩

theorem known_drift (a b c : ℝ) : (a-c)-(b-c)=a-b := by ring

theorem radial_tail (b r : ℝ) (hb : 0 < b) (hr : 0 < r) :
    1/((1+r)*(1+r/b)) ≤ b/r^2 := by
  field_simp
  nlinarith

end Layers

-- Audit every theorem.
#print axioms mix_pos
#print axioms pay_one
#print axioms pay_nonneg
#print axioms pay_parameter
#print axioms pay_derivative
#print axioms pay_curvature
#print axioms resolvent_change
#print axioms tri_mono
#print axioms small_resolvent
#print axioms tilt_pos
#print axioms tilt_le
#print axioms mixture_update
#print axioms tilting_law
#print axioms live_prefix
#print axioms mixing_chain
#print axioms finite_prefix
#print axioms finite_kl_cap
#print axioms stop_lower
#print axioms stop_tail_slope
#print axioms stop_tail_cap
#print axioms stop_paid
#print axioms parameter_loss
#print axioms shift_to_shell
#print axioms two_chains
#print axioms bounded_tri
#print axioms large_ratio
#print axioms small_ratio
#print axioms compare_unit
#print axioms budget_pos
#print axioms budget_slope
#print axioms vertex_slope
#print axioms segment_down
#print axioms pay_lower_slope
#print axioms pay_lower
#print axioms ratio_derivative
#print axioms ratio_order
#print axioms pay_down
#print axioms ratio_payment
#print axioms pay_strict
#print axioms pay_decreases_before_one
#print axioms costs_at_least_one
#print axioms charges_nonneg
#print axioms terminal_cap
#print axioms endpoint_loss
#print axioms stopped_tree
#print axioms node_payment
#print axioms tree_estimate
#print axioms tree_chain
#print axioms pay_gap
#print axioms parameter_gap
#print axioms finite_shell
#print axioms conditional_covariance
#print axioms projection_identity
#print axioms projection_error
#print axioms moment_dimension
#print axioms fourier_budget
#print axioms matrix_reparametrize
#print axioms generalized_resolvent
#print axioms positive_residual
#print axioms schur_scalar
#print axioms low_input_upper
#print axioms matrix_perturbation
#print axioms auxiliary_density
#print axioms auxiliary_cost
#print axioms projected_table
#print axioms shifted_kernel
#print axioms endpoint_cancellation
#print axioms markov_debit
#print axioms score_difference
#print axioms divergence_derivative
#print axioms drift_minus_diffusion
#print axioms tri_slope
#print axioms tri_curvature
#print axioms clipped_score
#print axioms tri_peak
#print axioms posterior_projection
#print axioms second_score
#print axioms bessel_flux
#print axioms integrated_flux
#print axioms radial_ode
#print axioms radial_change
#print axioms two_radii
#print axioms integrated_side
#print axioms triangular_leak
#print axioms radial_moment
#print axioms three_components
#print axioms shifted_scale
#print axioms rare_tilt
#print axioms late_block
#print axioms seed_exponent
#print axioms compact_charge
#print axioms partial_fractions
#print axioms uniform_scale
#print axioms projected_force
#print axioms hidden_means
#print axioms conditional_cancellation
#print axioms alternating_debit
#print axioms false_positive
#print axioms five_staples
#print axioms hidden_gamma
#print axioms second_harmonic
#print axioms log_two_gap
#print axioms slopeCost_pos
#print axioms slopeCost_lower
#print axioms capPhi_positive
#print axioms capPhi_upper
#print axioms capPhi_linear
#print axioms cap_gap_inside
#print axioms cap_gap_outside
#print axioms cap_gap
#print axioms capTree_value
#print axioms charge_tree
#print axioms row_bound
#print axioms entropy_reference
#print axioms threshold_kernel
#print axioms delayed_count
#print axioms kernel_first
#print axioms kernel_second
#print axioms kernel_damping
#print axioms kernel_mass
#print axioms variance_cost
#print axioms variance_minimum
#print axioms variance_weight_increasing
#print axioms radial_flux
#print axioms reciprocal_flux
#print axioms reciprocal_rate
#print axioms damped_square
#print axioms damped_matrix
#print axioms layer_partition
#print axioms reciprocal_average
#print axioms seam_normalization
#print axioms seam_variance
#print axioms known_drift
#print axioms radial_tail

end NearPair215
