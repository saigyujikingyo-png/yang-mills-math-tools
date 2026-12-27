import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! 同片双栏的有限计算。无限格投影、条件测度换元及指数估计见正文。 -/
noncomputable section
namespace DLGAP236

open Finset
variable {ι κ : Type*}

theorem support_gap (w r x y : ℝ) (hw : 0 < w) (hr : r ≤ w)
    (hx : x ≤ w) (hy : 5*w ≤ y) : 2*r < y-x := by
  linarith

theorem green_equation (s d : ℝ) (h : d^2 = s*(s+4)) :
    ((2+s-d)/2)^2 - (2+s)*((2+s-d)/2) + 1 = 0 := by
  nlinarith

theorem green_jump (s d : ℝ) : (2+s) - 2*((2+s-d)/2) = d := by
  ring

theorem green_weight (s a : ℝ) (hs : 0 < s) (ha : 0 ≤ a) (hl : a ≤ s) :
    (a / Real.sqrt (s*(s+4)))^2 ≤ s/4 := by
  have hp : 0 < s*(s+4) := by positivity
  rw [div_pow, Real.sq_sqrt hp.le, div_le_iff₀ hp]
  nlinarith [mul_le_mul_of_nonneg_left hl ha, mul_le_mul_of_nonneg_right hl hs.le,
    show 0 ≤ s*s*s by positivity]

theorem difference_cut (a b u v : ℝ) :
    (a*u-b*v)^2 = (u-v)*(a^2*u-b^2*v)+u*v*(a-b)^2 := by
  ring

theorem relative_projection (s : Finset ι) (g v : ι → ℝ)
    (h : ∑ i ∈ s, g i * v i = 0) :
    (∑ i ∈ s, (g i)^2) ≤ ∑ i ∈ s, (g i + v i)^2 := by
  have he : ∀ i, (g i+v i)^2 = (g i)^2 + 2*(g i*v i) + (v i)^2 := fun _ => by ring
  simp_rw [he]
  rw [sum_add_distrib, sum_add_distrib, ← mul_sum, h, mul_zero, add_zero]
  exact le_add_of_nonneg_right (sum_nonneg fun i _ => sq_nonneg _)

theorem energy_error (y z e : ℝ) :
    ((y+z+e)^2-y^2)/2 - (y*z+z^2/2) = (y+z)*e + e^2/2 := by
  ring

theorem shift_density (u z : ℝ) :
    -(u+z)^2/2 + (u*z+z^2/2) = -u^2/2 := by
  ring

theorem frame_recompute (up u z e : ℝ) (h : up = u+z+e) :
    ((up-z)^2-u^2)/2 = u*e+e^2/2 := by
  rw [h]
  ring

theorem rotate (a b u v : ℝ) (h : a^2+b^2 = 1) :
    (a*u+b*v)^2 + (b*u-a*v)^2 = u^2+v^2 := by
  calc
    _ = (a^2+b^2)*(u^2+v^2) := by ring
    _ = _ := by rw [h, one_mul]

theorem radius_center (r u : ℝ) : r*u+3*(1-r)-3 = r*(u-3) := by
  ring

theorem common_variance (s : Finset ι) (w g : ι → ℝ) (p : ℝ)
    (hw : ∑ i ∈ s, w i = 1) (hg : ∑ i ∈ s, w i*g i = p) :
    (∑ i ∈ s, w i*(g i-p)^2) = (∑ i ∈ s, w i*(g i)^2)-p^2 := by
  have he : ∀ i, w i*(g i-p)^2 = w i*(g i)^2 - (w i*g i)*(2*p) + w i*p^2 :=
    fun _ => by ring
  simp_rw [he]
  rw [sum_add_distrib, sum_sub_distrib, ← sum_mul, ← sum_mul, hw, hg]
  ring

theorem radial_lower (s : Finset ι) (a b : ι → ℝ) (p r : ℝ)
    (hp : 0 ≤ p) (hr : 0 ≤ r) (ha : ∑ i ∈ s, (a i)^2 = 6)
    (h : (∑ i ∈ s, a i*b i) ≤ -2*r*p) :
    (2/3)*(r*p)^2 ≤ ∑ i ∈ s, (b i)^2 := by
  have hcs := sum_mul_sq_le_sq_mul_sq s a b
  rw [ha] at hcs
  have h1 : 0 ≤ 2*r*p := by positivity
  have h2 : 2*r*p ≤ -(∑ i ∈ s, a i*b i) := by linarith
  have h3 := pow_le_pow_left₀ h1 h2 2
  nlinarith

theorem exchange_sign (x y u v : ℝ) : (x-u)*(v-y) = -((x-u)*(y-v)) := by
  ring

theorem exchange_mean (joint px py : ℝ) :
    joint - px*py - px*py + joint = 2*(joint-px*py) := by
  ring

theorem smooth_product (x y u v : ℝ) (hx : |x| ≤ 1) (hv : |v| ≤ 1) :
    |x*y-u*v| ≤ |x-u|+|y-v| := by
  rw [show x*y-u*v = (x-u)*v + x*(y-v) by ring]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_mul]
  exact add_le_add (mul_le_of_le_one_right (abs_nonneg _) hv)
    (mul_le_of_le_one_left (abs_nonneg _) hx)

theorem positive_boxes (a b d : ℝ) (hd : 0 < d) (hd' : d ≤ 1)
    (hb : b ≤ d/8) (h : (1-b)*d/2-b ≤ a) : 0 < a := by
  nlinarith [mul_le_mul_of_nonneg_right hb hd.le, mul_le_mul_of_nonneg_left hd' hd.le]

theorem double_cauchy (s : Finset ι) (t : Finset κ) (a b : ι → κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, a i j*b i j)^2 ≤
    (∑ i ∈ s, ∑ j ∈ t, (a i j)^2)*(∑ i ∈ s, ∑ j ∈ t, (b i j)^2) := by
  simpa only [sum_product] using sum_mul_sq_le_sq_mul_sq (s ×ˢ t)
    (fun p => a p.1 p.2) (fun p => b p.1 p.2)

theorem tensor_unit (s : Finset ι) (v : ι → ℝ) (h : ∑ i ∈ s, (v i)^2 = 1) :
    (∑ i ∈ s, ∑ j ∈ s, (v i*v j)^2) = 1 := by
  simp_rw [mul_pow, ← mul_sum, h, mul_one]
  exact h

theorem row_expansion (s : Finset ι) (t : Finset κ) (f : ι → κ → ℝ) (v : κ → ℝ) :
    (∑ i ∈ s, (∑ j ∈ t, f i j*v j)^2) =
      ∑ j ∈ t, ∑ l ∈ t, (∑ i ∈ s, f i j*f i l)*(v j*v l) := by
  have he : ∀ i, (∑ j ∈ t, f i j*v j)^2 =
      ∑ j ∈ t, ∑ l ∈ t, (f i j*f i l)*(v j*v l) := by
    intro i
    rw [sq, sum_mul]
    refine sum_congr rfl fun j _ => ?_
    rw [mul_sum]
    exact sum_congr rfl fun l _ => by ring
  simp_rw [he]
  rw [sum_comm]
  refine sum_congr rfl fun j _ => ?_
  rw [sum_comm]
  simp_rw [sum_mul]

theorem fourth_bound (s : Finset ι) (t : Finset κ) (f : ι → κ → ℝ)
    (u : ι → ℝ) (v : κ → ℝ) (hu : ∑ i ∈ s, (u i)^2 = 1) (hv : ∑ j ∈ t, (v j)^2 = 1) :
    (∑ i ∈ s, u i*(∑ j ∈ t, f i j*v j))^4 ≤
      ∑ j ∈ t, ∑ l ∈ t, (∑ i ∈ s, f i j*f i l)^2 := by
  have h := sum_mul_sq_le_sq_mul_sq s u (fun i => ∑ j ∈ t, f i j*v j)
  rw [hu, one_mul] at h
  have h2 := pow_le_pow_left₀ (sq_nonneg _) h 2
  rw [← pow_mul, row_expansion] at h2
  have h3 := double_cauchy t t (fun j l => ∑ i ∈ s, f i j*f i l) (fun j l => v j*v l)
  rw [tensor_unit t v hv, mul_one] at h3
  exact h2.trans h3

theorem swap_trace (s : Finset ι) (t : Finset κ) (f : ι → κ → ℝ) :
    (∑ j ∈ t, ∑ l ∈ t, (∑ i ∈ s, f i j*f i l)^2) =
      ∑ j ∈ t, ∑ l ∈ t, ∑ i ∈ s, ∑ k ∈ s, (f i j*f k l)*(f i l*f k j) := by
  refine sum_congr rfl fun j _ => sum_congr rfl fun l _ => ?_
  rw [sq, sum_mul]
  refine sum_congr rfl fun i _ => ?_
  rw [mul_sum]
  exact sum_congr rfl fun k _ => by ring

theorem split_loss (a b d : ℝ) (ha : a^2 ≤ d) (hb : b^2 ≤ d) :
    (a+b)^2 ≤ 4*d := by
  nlinarith [sq_nonneg (a-b)]

theorem product_root (p q : ℝ) (hp : 0 ≤ p) :
    Real.sqrt (p*q) = Real.sqrt p*Real.sqrt q :=
  Real.sqrt_mul hp _

theorem mixture_root (s : Finset ι) (a : ι → ℝ) (ha : ∀ i ∈ s, 0 ≤ a i) :
    Real.sqrt (∑ i ∈ s, (a i)^2) ≤ ∑ i ∈ s, a i := by
  apply (Real.sqrt_le_iff).mpr
  refine ⟨sum_nonneg ha, ?_⟩
  rw [sq, sum_mul]
  refine sum_le_sum fun i hi => ?_
  rw [sq]
  exact mul_le_mul_of_nonneg_left (single_le_sum ha hi) (ha i hi)

theorem public_cost (s : Finset ι) (a : ι → ℝ) (h : ∑ i ∈ s, (a i)^2 = 1) :
    (∑ i ∈ s, a i)^2 ≤ (s.card : ℝ) := by
  simpa only [one_mul, one_pow, sum_const, nsmul_eq_mul, mul_one, h] using
    sum_mul_sq_le_sq_mul_sq s (fun _ => (1 : ℝ)) a

theorem second_average (s : Finset ι) (w x : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i*x i)^2 ≤ ∑ i ∈ s, w i*(x i)^2 := by
  have ha := sum_sq_le_sum_mul_sum_of_sq_le_mul s hw
    (fun i hi => mul_nonneg (hw i hi) (sq_nonneg (x i)))
    (fun i _ => (show (w i*x i)^2 ≤ w i*(w i*(x i)^2) by apply le_of_eq; ring))
  rwa [h, one_mul] at ha

theorem fourth_average (s : Finset ι) (w x : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i*x i)^4 ≤ ∑ i ∈ s, w i*(x i)^4 := by
  have ha := pow_le_pow_left₀ (sq_nonneg _) (second_average s w x hw h) 2
  have hb := second_average s w (fun i => (x i)^2) hw h
  simp_rw [← pow_mul] at ha hb
  exact ha.trans hb

theorem affine_projection (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 ≤ q i) :
    (∑ i ∈ s, Real.sqrt (p i*q i)) ≤
      Real.sqrt ((∑ i ∈ s, p i)*(∑ i ∈ s, q i)) := by
  apply Real.le_sqrt_of_sq_le
  exact sum_sq_le_sum_mul_sum_of_sq_le_mul s hp hq
    fun i hi => (Real.sq_sqrt (mul_nonneg (hp i hi) (hq i hi))).le

theorem likelihood_cell (p q b : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hb : 0 ≤ b) (h : p ≤ b^2*q) : p ≤ b*Real.sqrt (p*q) := by
  have h1 := mul_le_mul_of_nonneg_left h hp
  have h2 : p^2 ≤ (b*Real.sqrt (p*q))^2 := by
    rw [mul_pow, Real.sq_sqrt (mul_nonneg hp hq)]
    nlinarith
  exact le_of_sq_le_sq h2 (by positivity)

theorem mixture_affinity (s : Finset ι) (t : Finset κ) (f : ι → ℝ)
    (a : κ → ℝ) (b : κ → ι → ℝ) (d : ℝ) (hd : 0 ≤ d)
    (hf : ∀ i ∈ s, 0 ≤ f i) (ha : ∀ j ∈ t, 0 ≤ a j)
    (hb : ∀ j ∈ t, ∀ i ∈ s, 0 ≤ b j i)
    (hw : ∑ j ∈ t, (a j)^2 = 1) (h : ∀ j ∈ t, (∑ i ∈ s, f i*b j i) ≤ d) :
    (∑ i ∈ s, f i * Real.sqrt (∑ j ∈ t, (a j*b j i)^2)) ≤ Real.sqrt (t.card : ℝ)*d := by
  calc
    _ ≤ ∑ i ∈ s, ∑ j ∈ t, a j*(f i*b j i) := by
      refine sum_le_sum fun i hi => ?_
      have h1 := mixture_root t (fun j => a j*b j i)
        (fun j hj => mul_nonneg (ha j hj) (hb j hj i hi))
      refine (mul_le_mul_of_nonneg_left h1 (hf i hi)).trans ?_
      rw [mul_sum]
      exact sum_le_sum fun j _ => by apply le_of_eq; ring
    _ = ∑ j ∈ t, a j*(∑ i ∈ s, f i*b j i) := by
      rw [sum_comm]
      simp_rw [mul_sum]
    _ ≤ ∑ j ∈ t, a j*d := sum_le_sum fun j hj => mul_le_mul_of_nonneg_left (h j hj) (ha j hj)
    _ ≤ _ := by
      rw [← sum_mul]
      exact mul_le_mul_of_nonneg_right (Real.le_sqrt_of_sq_le (public_cost t a hw)) hd

theorem averaged_swap_bound (s : Finset ι) (w e x : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∑ i ∈ s, w i = 1)
    (ht : ∀ i ∈ s, (x i)^2 ≤ 4*e i) :
    (∑ i ∈ s, w i*x i)^2 ≤ 4*(∑ i ∈ s, w i*e i) := by
  refine (second_average s w x hw h).trans ?_
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    have ha := mul_le_mul_of_nonneg_left (ht i hi) (hw i hi)
    linarith

theorem frequency_dominance (s : Finset ι) (w v a b : ι → ℝ)
    (h : ∀ i ∈ s, w i ≤ 4*v i) :
    (∑ i ∈ s, w i*((a i)^2+(b i)^2)) ≤ 4*∑ i ∈ s, v i*((a i)^2+(b i)^2) := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right (h i hi) (by positivity)

theorem rare_public (p q r : ℝ) (hp : 0 ≤ p) (hq : r^2*p ≤ q) :
    r*p ≤ Real.sqrt (p*q) := by
  apply Real.le_sqrt_of_sq_le
  nlinarith [mul_le_mul_of_nonneg_left hq hp]

theorem entropy_tail (s : Finset ι) (w x : ι → ℝ) (t : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∀ i ∈ s, t ≤ x i) :
    t * (∑ i ∈ s, w i) ≤ ∑ i ∈ s, w i*x i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    rw [mul_comm]
    exact mul_le_mul_of_nonneg_left (h i hi) (hw i hi)

end DLGAP236

#print axioms DLGAP236.support_gap
#print axioms DLGAP236.green_equation
#print axioms DLGAP236.green_jump
#print axioms DLGAP236.green_weight
#print axioms DLGAP236.difference_cut
#print axioms DLGAP236.relative_projection
#print axioms DLGAP236.energy_error
#print axioms DLGAP236.shift_density
#print axioms DLGAP236.frame_recompute
#print axioms DLGAP236.rotate
#print axioms DLGAP236.radius_center
#print axioms DLGAP236.common_variance
#print axioms DLGAP236.radial_lower
#print axioms DLGAP236.exchange_sign
#print axioms DLGAP236.exchange_mean
#print axioms DLGAP236.smooth_product
#print axioms DLGAP236.positive_boxes
#print axioms DLGAP236.double_cauchy
#print axioms DLGAP236.tensor_unit
#print axioms DLGAP236.row_expansion
#print axioms DLGAP236.fourth_bound
#print axioms DLGAP236.swap_trace
#print axioms DLGAP236.split_loss
#print axioms DLGAP236.product_root
#print axioms DLGAP236.mixture_root
#print axioms DLGAP236.public_cost
#print axioms DLGAP236.second_average
#print axioms DLGAP236.fourth_average
#print axioms DLGAP236.affine_projection
#print axioms DLGAP236.likelihood_cell
#print axioms DLGAP236.mixture_affinity
#print axioms DLGAP236.averaged_swap_bound
#print axioms DLGAP236.frequency_dominance
#print axioms DLGAP236.rare_public
#print axioms DLGAP236.entropy_tail
