import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite sums and scalar parts of RECT. No continuum measures or Wilson action. -/
noncomputable section
namespace Rectangle240

open Finset
variable {ι : Type*}

theorem bridge_sum (s : Finset ι) (a b : ι → ℝ) (k : ℝ)
    (hk : ∑ i ∈ s, a i * b i = k) (hp : 0 < k) :
    ∑ i ∈ s, a i * b i / k = 1 := by
  simp only [div_eq_mul_inv, ← Finset.sum_mul, hk, mul_inv_cancel₀ hp.ne']

theorem bridge_refactor (a b k f : ℝ) (h : 0 < k) :
    f * k * (a*b/k) = f * a * b := by field_simp

theorem conditional_product (a b s t : ℝ) (hs : 0 < s) (ht : 0 < t) :
    (a*b)/(s*t) = (a/s)*(b/t) := by field_simp

theorem posterior_id (full bottom left n : ℝ) :
    (full-bottom)-(n*full-left) = left-bottom-(n-1)*full := by ring

theorem log_compare (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x - y ≤ x * Real.log (x/y) := by
  have h := Real.log_le_sub_one_of_pos (show 0 < y/x by positivity)
  rw [Real.log_div hy.ne' hx.ne'] at h
  have h' := mul_le_mul_of_nonneg_left h hx.le
  rw [mul_sub, mul_sub, mul_div_cancel₀ _ hx.ne', mul_one] at h'
  rw [Real.log_div hx.ne' hy.ne']
  linarith

theorem kl_nonnegative (s : Finset ι) (p r : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hr : ∀ i ∈ s, 0 < r i)
    (ht : ∑ i ∈ s, p i = ∑ i ∈ s, r i) :
    0 ≤ ∑ i ∈ s, p i * Real.log (p i / r i) := by
  have h := Finset.sum_le_sum
    (fun i hi => log_compare (p i) (r i) (hp i hi) (hr i hi))
  rw [Finset.sum_sub_distrib, ht, sub_self] at h
  exact h

theorem kl_product_gap (joint given predicted marginal : ℝ) :
    joint - predicted =
    (joint - given) + (given - marginal) + (marginal - predicted) := by ring

theorem tilt_identity (iq js q post full left base : ℝ)
    (h : post = iq-js) :
    post + (full-base) - (q*full-left) =
    iq-js + left-base-(q-1)*full := by rw [h]; ring

theorem tilted_cost (q price d0 ds df i j a b : ℝ)
    (hq : 2 ≤ q) (hi : i ≤ price) (hj : 0 ≤ j)
    (hd : d0-ds ≤ a) (hf : df ≤ b) :
    i-j+d0-ds+(q-1)*df ≤ price+a+(q-1)*b := by
  have h := mul_le_mul_of_nonneg_left hf (show 0 ≤ q-1 by linarith)
  linarith

theorem nested_gap (total subset withM origin : ℝ)
    (h : origin ≤ withM) (g : subset ≤ total) :
    origin - (withM - subset) ≤ total := by linarith

theorem joint_penalty (q a b : ℝ) (hq : 2 ≤ q) (ha : 0 ≤ a) :
    a+(q-1)*b ≤ (q-1)*(a+b) := by nlinarith

theorem tilt_normalized (s : Finset ι) (p x : ι → ℝ) (k : ℝ)
    (hk : ∑ i ∈ s, p i * Real.exp (x i) = k) (h : 0 < k) :
    ∑ i ∈ s, p i * (Real.exp (x i)/k) = 1 := by
  simp only [div_eq_mul_inv, ← mul_assoc, ← Finset.sum_mul, hk, mul_inv_cancel₀ h.ne']

theorem inner_balance (x d a b z : ℝ) (hb : 0 < b) (hz : 0 < z)
    (ha : 0 < a) :
    d-x - Real.log (Real.exp d * Real.exp (a*Real.log b) / z)
      - a * Real.log (Real.exp (-x/a) / b) = Real.log z := by
  rw [Real.log_div (by positivity) hz.ne', Real.log_mul (by positivity) (by positivity),
      Real.log_div (by positivity) hb.ne', Real.log_exp, Real.log_exp, Real.log_exp]
  field_simp
  ring

theorem exp_from_tilts (s : Finset ι) (p x : ι → ℝ)
    (hs : s.Nonempty) (hp : ∀ i ∈ s, 0 < p i)
    (h : ∀ u : ι → ℝ, (∀ i ∈ s, 0 < u i) → (∑ i ∈ s, p i * u i = 1) →
      ∑ i ∈ s, p i * u i * (x i - Real.log (u i)) ≤ 0) :
    ∑ i ∈ s, p i * Real.exp (x i) ≤ 1 := by
  let z := ∑ i ∈ s, p i * Real.exp (x i)
  have hz : 0 < z := Finset.sum_pos
    (fun i hi => mul_pos (hp i hi) (Real.exp_pos _)) hs
  have hn := tilt_normalized s p x z rfl hz
  have hh := h (fun i => Real.exp (x i) / z) (fun i _ => by positivity) hn
  simp only [Real.log_div (Real.exp_pos _).ne' hz.ne', Real.log_exp, sub_sub_cancel] at hh
  rw [← Finset.sum_mul, hn, one_mul] at hh
  exact (Real.log_le_iff_le_exp hz).mp hh |>.trans_eq Real.exp_zero

theorem event_cost (s b r : ℝ) (hs : 0 < s)
    (h : b ≤ r + Real.log (1/s)) : b + Real.log s ≤ r := by
  rw [Real.log_div one_ne_zero hs.ne', Real.log_one] at h
  linarith

theorem col_refine (q full c h leaveA leaveC : ℝ) (hf : full = c+h) :
    ((q-1)*full-leaveA)-((q-1)*c-leaveC) =
      (q-1)*h-(leaveA-leaveC) := by rw [hf]; ring

theorem pr_cancel (p a b c d : ℝ) (ha : 0 < a) (hb : 0 < b) :
    p*a*b*(c*d/(a*b)) = p*c*d := by field_simp

theorem gram_bound (v s : ℝ) (h : v^2 ≤ s) (g : s ≤ v) :
    v ≤ 1 := by nlinarith

theorem pr_tally (q : ℕ) (hq : 2 ≤ q) :
    q-1 + q + (q-1) = 3*q-2 := by omega

theorem complement_coefficient (q k t r : ℝ) (hk : 0 < k) :
    ((q-k)/k)*t - (q*t-r)/k = r/k-t := by field_simp; ring

theorem cycle_cancel (q k gamma full block part ones : ℝ)
    (hk : 0 < k) (hg : gamma = (q-k)/k)
    (h : part = block-(q-k)*ones) :
    gamma*(full-ones)-part/k = gamma*full-block/k := by
  rw [hg, h]
  field_simp
  ring

theorem even_cycle (k : ℝ) (hk : 0 < k) :
    (2*k-k)/k = 1 := by field_simp; ring

theorem odd_cycle (k : ℝ) (hk : 1 ≤ k) :
    (2*k+1-k)/k = 1+1/k ∧ (2*k+1-k)/k ≤ 2 := by
  have hp : 0 < k := by linarith
  constructor
  · field_simp; ring
  · rw [div_le_iff₀ hp]
    linarith

theorem boundary_ratio (c d a b : ℝ) (hc : 0 < c) (hd : 0 < d)
    (ha : 0 < a) (hb : 0 < b) :
    Real.log ((c/a)/(d/b)) = Real.log (c/d)-Real.log (a/b) := by
  rw [Real.log_div (by positivity) (by positivity), Real.log_div hc.ne' ha.ne',
    Real.log_div hd.ne' hb.ne', Real.log_div hc.ne' hd.ne', Real.log_div ha.ne' hb.ne']
  ring

theorem approximate_mean (delta gamma cost dt loss : ℝ) (hg : 0 ≤ gamma)
    (h : dt ≤ cost+gamma*loss) (hl : loss ≤ delta) :
    dt ≤ cost + gamma*delta := by
  linarith [mul_le_mul_of_nonneg_left hl hg]

theorem approximate_tally (q gamma : ℝ) :
    (2*q-1)+q+1+(1+gamma)+gamma = 3*q+1+2*gamma := by ring

theorem binary_mask :
    (3*3*1+1*3*3+1*1*1+3*1*3 : ℝ) = 28 ∧
    (3*3*3+1*3*1+1*1*3+3*1*1 : ℝ) = 36 ∧
    (28:ℝ)*(9/7) = 36 := by norm_num

theorem binary_odds (a b c d : ℝ) :
    (a*c*(9/7))*(b*d*(9/7)) - (a*d)*(b*c) =
    (32/49)*a*b*c*d := by ring

theorem noisy_determinant (a b c d t : ℝ) :
    (((1-t)*a+t*c)*(1-t)+((1-t)*b+t*d)*t) *
      ((t*a+(1-t)*c)*t+(t*b+(1-t)*d)*(1-t)) -
    (((1-t)*a+t*c)*t+((1-t)*b+t*d)*(1-t)) *
      ((t*a+(1-t)*c)*(1-t)+(t*b+(1-t)*d)*t) =
    (1-2*t)^2*(a*d-b*c) := by ring

theorem triangle_odd : (7:ℕ)^28 > 3^27 * 5^15 := by norm_num

theorem factor_invariance (p a b k t : ℝ) (hk : 0 < k) (ht : 0 < t) :
    p * (t*a*b)/(t*k) = p * (a*b/k) := by field_simp

theorem one_sided_log (a b : ℝ) (ha : 0 < a) (hb : a ≤ 1) :
    Real.log a - b ≤ -b := by
  have h := Real.log_le_sub_one_of_pos ha
  linarith

theorem coupling_pair (p v x y d h j k : ℝ) :
    (x*d + (p-x)*h + (v-x)*j + (1-p-v+x)*k) -
    (y*d + (p-y)*h + (v-y)*j + (1-p-v+y)*k) = (x-y)*(d+k-h-j) := by ring

-- Tilting after the auxiliary factorization. All logarithms in the next two
-- lemmas denote expectations, including the projected likelihood ratios.
theorem projection_shift (w t offsetW offsetT : ℝ) :
    (w-offsetW) - (t-offsetT) = w-t-offsetW+offsetT := by ring

theorem three_changes (x y z r u b g d a h t t0 tB w0 wB : ℝ)
    (h1 : x-y ≤ u*b-h+a) (h2 : y-r ≤ z+t0-t+h)
    (h3 : z-g*d = tB-wB-t0+w0) :
    x-r-g*d ≤ u*b+a-t+tB-wB+w0 := by linarith

theorem independent_set_avg (s : Finset ι) (v : ι → ℝ) (b : ℝ)
    (h : ∀ j ∈ s, b ≤ v j) : (s.card : ℝ)*b ≤ ∑ j ∈ s, v j := by
  simpa only [Finset.sum_const, nsmul_eq_mul] using Finset.sum_le_sum h

theorem compensated (x ub asum tsum tB w0 wB g invk : ℝ)
    (h : x ≤ ub+asum-tsum+tB-wB+w0)
    (ht : tB ≤ invk*tsum) (hw : (1+g)*w0 ≤ wB) :
    x ≤ ub+asum-(1-invk)*tsum-g*w0 := by linarith

theorem reduced_tilt (x a ub asum tsum loss q invk : ℝ)
    (h : x ≤ ub+asum-(1-invk)*tsum-loss)
    (hl : 0 ≤ loss) (ht : asum ≤ tsum) (ha : asum ≤ q*a)
    (hi : 0 ≤ invk) (hi' : invk ≤ 1) :
    x ≤ ub+q*invk*a := by
  linarith [mul_le_mul_of_nonneg_left ht (sub_nonneg.mpr hi'),
    mul_le_mul_of_nonneg_left ha hi]

theorem mixed_balance (d v u a h z : ℝ) (hu : 0 < u) (ha : 0 < a)
    (hh : 0 < h) (hz : 0 < z) :
    d-v-a*Real.log (Real.exp (d/a+(u/a)*Real.log h)/z)
      -u*Real.log (Real.exp (-v/u)/h) = a*Real.log z := by
  rw [Real.log_div (by positivity) hz.ne', Real.log_div (by positivity) hh.ne',
      Real.log_exp, Real.log_exp]
  field_simp
  ring

theorem joint_max (u a x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    a*x + u*y ≤ max u a * (x+y) := by
  rw [mul_add]
  exact add_le_add (mul_le_mul_of_nonneg_right (le_max_right u a) hx)
    (mul_le_mul_of_nonneg_right (le_max_left u a) hy)

theorem denominator_large (q k : ℝ) (hk : 2 ≤ k) (hq : 4 ≤ q) :
    q/k ≤ q-1 := by
  rw [div_le_iff₀ (show 0 < k by linarith)]
  nlinarith

theorem rare_lower (u v s x p : ℝ) (h : u*s-x ≤ v*p)
    (ht : p ≤ s+x) (hv : 0 ≤ v) : (u-v)*s ≤ (1+v)*x := by nlinarith

theorem zero_sum_normalizer (m r : ℝ) (hm : 0 < m) (hr : 0 < r) :
    (1+m*r)/(m*(1+r)) + (m-1)/(m*(1+r)) = 1 := by
  field_simp
  ring

theorem zero_sum_projection (s r : ℝ) (hs : 0 < s) :
    (1+r*s)/s + (s-1)/s = 1+r := by field_simp; ring

theorem endpoint_bernoulli (m g p : ℝ) (hm : 0 < m) :
    ((1-g)/m)/((1-p)/m) = (1-g)/(1-p) := by
  rw [div_div_div_cancel_right₀ hm.ne']

theorem arc_concave (q f1 f3 hN c h : ℝ)
    (hq : 4 ≤ q) (h3 : f3 ≤ 2*f1+hN)
    (hp : h ≤ f3+(q-4)*(f3-f1)/2+c) :
    2*h ≤ q*f1+(q-2)*hN+2*c := by
  have H := mul_le_mul_of_nonneg_left h3 (show 0 ≤ q-2 by linarith)
  linarith

theorem arc_conditional (q f1 hN c h : ℝ)
    (hq : 4 ≤ q) (h1 : f1 ≤ 0) (hh : 2*h ≤ q*f1+(q-2)*hN+2*c) :
    h-q*c ≤ -h+(q-2)*(hN-c) := by
  linarith [mul_nonpos_of_nonneg_of_nonpos (by linarith : 0 ≤ q) h1]

theorem arc_tilt (q a b h s t w d x : ℝ) (hq : 4 ≤ q)
    (hx : x ≤ h-(q-1)*a+s) (hh : h ≤ a+b+d-w+(q-2)*(a+b-t/q)) :
    x-d ≤ (q-1)*b+s-(1-2/q)*t-w := by
  have hp : 0 < q := by linarith
  have h0 : (1-2/q)*t=(q-2)*(t/q) := by field_simp
  rw [h0]
  linarith

theorem sphere_midpoint (x y z : ℝ) (h : x+y = 2*z) :
    (x-y)^2 = 2*x^2+2*y^2-4*z^2 := by
  nlinarith [congrArg (fun t : ℝ => t^2) h]

theorem cross_root (a w : ℝ) (ha : 0 ≤ a) (h1 : a ≤ 1) (hw : a ≤ w) :
    a^2 ≤ w := by nlinarith

theorem two_projections (x y cost a b u : ℝ)
    (hx : x ≤ y+u-(a+b)) (hy : y ≤ cost+a+b) :
    x-cost ≤ u := by linarith

theorem odd_cut_charge (x y z c d s b a h g u : ℝ)
    (hx : x ≤ y+z+u-a-h) (hy : y ≤ c+s+b) (hz : z ≤ d+g-s)
    (hb : b ≤ a) (hg : g ≤ h) : x-(c+d) ≤ u := by linarith

#print axioms bridge_sum
#print axioms bridge_refactor
#print axioms conditional_product
#print axioms posterior_id
#print axioms log_compare
#print axioms kl_nonnegative
#print axioms kl_product_gap
#print axioms tilt_identity
#print axioms tilted_cost
#print axioms nested_gap
#print axioms joint_penalty
#print axioms tilt_normalized
#print axioms inner_balance
#print axioms exp_from_tilts
#print axioms event_cost
#print axioms col_refine
#print axioms pr_cancel
#print axioms gram_bound
#print axioms pr_tally
#print axioms complement_coefficient
#print axioms cycle_cancel
#print axioms even_cycle
#print axioms odd_cycle
#print axioms boundary_ratio
#print axioms approximate_mean
#print axioms approximate_tally
#print axioms binary_mask
#print axioms binary_odds
#print axioms noisy_determinant
#print axioms triangle_odd
#print axioms factor_invariance
#print axioms one_sided_log
#print axioms coupling_pair
#print axioms projection_shift
#print axioms three_changes
#print axioms independent_set_avg
#print axioms compensated
#print axioms reduced_tilt
#print axioms mixed_balance
#print axioms joint_max
#print axioms denominator_large
#print axioms rare_lower
#print axioms zero_sum_normalizer
#print axioms zero_sum_projection
#print axioms endpoint_bernoulli
#print axioms arc_concave
#print axioms arc_conditional
#print axioms arc_tilt
#print axioms sphere_midpoint
#print axioms cross_root
#print axioms two_projections
#print axioms odd_cut_charge

end Rectangle240
