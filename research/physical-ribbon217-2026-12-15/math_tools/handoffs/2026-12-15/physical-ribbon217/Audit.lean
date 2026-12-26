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
namespace Ribbon217

open Finset


/- RB2. The fifteen numbers stand for log marginal densities.
   The empty projection need not be normalized. -/
def info (all z left right : ℝ) := all + z - left - right

theorem four_body
    (w x y f g xy xf xg yf yg fg xyf xyg xfg yfg xyfg : ℝ) :
    info xyfg fg xfg yfg =
      info xyf f xf yf + info xyg g xg yg + info xyfg xy xyf xyg +
      info fg w f g - info xy w x y - info xfg x xf xg - info yfg y yf yg := by
  unfold info
  ring

theorem restore_left (a b c d e f : ℝ) :
    info a b c d = info e b f d + info a f c e := by unfold info; ring

theorem restore_right (a b c d e f : ℝ) :
    info a b c d = info e b c f + info a f e d := by unfold info; ring

theorem four_corners (a b c d u u0 v : ℝ)
    (e : u = u0+a+b+c+d) (ha : -v ≤ a) (hb : -v ≤ b) (hc : -v ≤ c)
    (hd : -v ≤ d) : u0 ≤ u+4*v := by linarith

theorem rb3 {u0 u f g d j l x y z v : ℝ}
    (h : u0 ≤ u+4*v) (e : u=f+g+d+j-x-y-z)
    (hj : j ≤ l+2*v) (a : -v ≤ x) (b : -v ≤ y) (c : -v ≤ z) :
    u0 ≤ f+g+d+l+9*v := by linarith

theorem rb18 {u0 u1 f g a b j l x y z v : ℝ}
    (h : u1-u0=f+g+j-x-y-z) (hf : f ≤ a+4*v) (hg : g ≤ b+4*v)
    (hj : j ≤ l+2*v) (i : -v ≤ x) (k : -v ≤ y) (m : -v ≤ z) :
    u1 ≤ u0+a+b+l+13*v := by linarith

theorem rb9 {u d f g b s l v : ℝ}
    (a : u ≤ f+g+d+l+9*v) (hf : f ≤ b) (hg : g ≤ b)
    (e : 2*b+s+l+9*v < u) : s < d := by linarith

theorem rb19 {u0 u1 d f g a c b s l v : ℝ}
    (a1 : u0 ≤ f+g+d+l+9*v) (a2 : u1 ≤ u0+a+c+l+13*v)
    (hf : f ≤ b) (hg : g ≤ b) (ha : a ≤ b) (hc : c ≤ b)
    (e : 4*b+s+2*l+22*v < u1) : s < d := by linarith

/- Two different time arcs with a common pinned pair. -/
def cross (a b c d : ℝ) := b*c/(a*d)

theorem cross_product {a b c d e f g h z : ℝ}
    (ha : 0 < a) (hd : 0 < d) (he : 0 < e) (hh : 0 < h) (hz : 0 < z) :
    cross (a*e/z) (b*f/z) (c*g/z) (d*h/z) =
    cross a b c d * cross e f g h := by
  unfold cross
  field_simp

theorem tilt_cancel {a b c d x y : ℝ} (ha : 0 < a) (hd : 0 < d) :
    a*d * cross a b c d * (a/(x*y)) = b*c * (a/(x*y)) := by
  unfold cross
  rw [mul_div_cancel₀ _ (ne_of_gt (mul_pos ha hd))]

theorem sum_cross {ι κ : Type*} (A : Finset ι) (B : Finset κ)
    (f : ι → κ → ℝ) (w : ι → κ → ℝ) :
    (∑ i ∈ A, ∑ j ∈ B, ∑ k ∈ A, ∑ l ∈ B,
      f i l * f k j * w i j) =
    ∑ i ∈ A, ∑ j ∈ B, (∑ l ∈ B, f i l) * (∑ k ∈ A, f k j) * w i j := by
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  rw [Finset.mul_sum, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro k _
  rw [Finset.sum_mul, Finset.sum_mul]

theorem rb5_finite {ι κ : Type*} (A : Finset ι) (B : Finset κ)
    (f : ι → κ → ℝ) (hx : ∀ i ∈ A, 0 < ∑ j ∈ B, f i j)
    (hy : ∀ j ∈ B, 0 < ∑ i ∈ A, f i j) (hz : (∑ i ∈ A, ∑ j ∈ B, f i j) = 1) :
    (∑ i ∈ A, ∑ j ∈ B, ∑ k ∈ A, ∑ l ∈ B, f i l * f k j *
      (f i j / ((∑ v ∈ B, f i v) * (∑ u ∈ A, f u j)))) = 1 := by
  rw [sum_cross A B f (fun i j => f i j / ((∑ v ∈ B, f i v) * (∑ u ∈ A, f u j)))]
  refine Eq.trans ?_ hz
  apply Finset.sum_congr rfl
  intro i hi
  apply Finset.sum_congr rfl
  intro j hj
  rw [mul_div_cancel₀ _ (ne_of_gt (mul_pos (hx i hi) (hy j hj)))]

theorem one_shift {ι : Type*} (A : Finset ι) (a b : ι → ℝ) :
    (∑ i ∈ A, ∑ j ∈ A, a i * b j) = (∑ i ∈ A, a i) * (∑ j ∈ A, b j) := by
  rw [Finset.sum_mul]
  simp only [Finset.mul_sum]

theorem event_product {a b f g r s : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hf : 0 ≤ f) (hg : 0 ≤ g) (hu : a*f ≤ r) (hv : b*g ≤ s) :
    f*g ≤ r*s/(a*b) := by
  rw [le_div_iff₀ (mul_pos ha hb)]
  calc
    f*g*(a*b) = a*f*(b*g) := by ring
    _ ≤ r*s := mul_le_mul hu hv (mul_nonneg hb.le hg) ((mul_nonneg ha.le hf).trans hu)

theorem paired_pay {e f a b d : ℝ}
    (h : e ≤ a) (i : f ≤ b) (j : 0 ≤ e) (k : 0 ≤ f) (l : 0 ≤ d) :
    d*(e*f) ≤ d*(a*b) :=
  mul_le_mul_of_nonneg_left (mul_le_mul h i k (j.trans h)) l

theorem one_minus_clip {x : ℝ} :
    1 - max (1-x) 0 = min 1 x := by
  rcases le_total x 1 with h1 | h1
  · rw [max_eq_left (by linarith), min_eq_right h1]
    ring
  · rw [max_eq_right (by linarith), min_eq_left h1]
    ring

theorem partition_join (a b : ℝ) :
    1-(1-a)*(1-b) = a+b-a*b := by ring

theorem score_left {a b : ℝ} (ha : a ≤ 1) (hb : 0 ≤ b) :
    a ≤ 1-(1-a)*(1-b) := by nlinarith [mul_nonneg (sub_nonneg.mpr ha) hb]

theorem score_right {a b : ℝ} (ha : 0 ≤ a) (hb : b ≤ 1) :
    b ≤ 1-(1-a)*(1-b) := by nlinarith [mul_nonneg ha (sub_nonneg.mpr hb)]

theorem clip_prod {a b c d : ℝ}
    :
    max (a-b) 0 * max (c-d) 0 ≥ max (a*c+b*d-a*d-b*c) 0 -
                                      max (b-a) 0 * max (d-c) 0 := by
  apply sub_le_iff_le_add.mpr
  apply max_le
  · have h : a*c+b*d-a*d-b*c=(a-b)*(c-d) := by ring
    rw [h]
    rcases le_total a b with x | x <;> rcases le_total c d with y | y <;>
      simp only [max_eq_left (sub_nonneg.mpr x), max_eq_right (sub_nonpos.mpr x), max_eq_left (sub_nonneg.mpr y), max_eq_right (sub_nonpos.mpr y)] <;>
      nlinarith
  · exact add_nonneg (mul_nonneg (le_max_right _ _) (le_max_right _ _))
      (mul_nonneg (le_max_right _ _) (le_max_right _ _))


/- Add sums before taking limits, including the discarded mass. -/
theorem signed_sum {ι : Type*} (A : Finset ι) (w y : ι → ℝ)
    (hp : ∀ i ∈ A, 0 ≤ w i) (m : ℝ) :
    2*m*(∑ i ∈ A, w i * y i) ≤
    (∑ i ∈ A, w i * y i ^ 2)+m^2*(∑ i ∈ A, w i) := by
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro i hi
  nlinarith [mul_nonneg (hp i hi) (sq_nonneg (y i - m))]

theorem weighted_cs {ι : Type*} (A : Finset ι) (w y : ι → ℝ)
    (hp : ∀ i ∈ A, 0 ≤ w i) (q : 0 < ∑ i ∈ A, w i) :
    (∑ i ∈ A, w i*y i)^2 ≤ (∑ i ∈ A, w i)*(∑ i ∈ A, w i*y i^2) := by
  have H := signed_sum A w y hp ((∑ i ∈ A, w i*y i)/(∑ i ∈ A, w i))
  field_simp at H
  linarith

theorem rb7_count {ι : Type*} (A : Finset ι)
    (f : ι → ℝ) (a : ℝ) (e : (∑ i ∈ A, f i)=a) :
    (∑ i ∈ A, ∑ j ∈ A, f i*f j) = a^2 := by
  rw [one_shift, e, sq]

theorem second_or_one (n : ℕ) (a : ℝ)
    (h : (2 ≤ n → (n:ℝ) ≤ a)) (ha : 0 ≤ a) : (n:ℝ) ≤ 1+a := by
  by_cases h' : 2 ≤ n
  · linarith [h h']
  have hh : n ≤ 1 := by omega
  exact_mod_cast le_trans (show (n:ℝ) ≤ 1 by exact_mod_cast hh) (by linarith : (1:ℝ) ≤ 1+a)

theorem incident_two {ι : Type*} (A : Finset ι) (x y : ι → ℝ)
    (h : ∑ i ∈ A, x i = ∑ i ∈ A, y i) :
    (∑ i ∈ A, (x i + y i)) = 2*∑ i ∈ A, x i := by
  rw [Finset.sum_add_distrib, h, two_mul]

theorem marked_density {ι : Type*} (A : Finset ι) (f g : ι → ℝ)
    (hf : ∀ i ∈ A, 0 ≤ f i) (hg : ∀ i ∈ A, g i ≤ 1) :
    (∑ i ∈ A, f i*g i) ≤ ∑ i ∈ A, f i := by
  apply Finset.sum_le_sum
  intro i hi
  exact mul_le_of_le_one_right (hf i hi) (hg i hi)

theorem marked_two {q n p w a : ℝ}
    (h : 2*n ≤ 2*q*w+a) (g : 0 ≤ p) :
    n ≤ q*w+a/2+p := by linarith

theorem rb16 {q n p w a : ℝ} (k : 0 < q)
    (h : n ≤ p+q*(1-p)+2*q*w+a) :
    n/q ≤ 1-p+p/q+2*w+a/q := by
  rw [div_le_iff₀ k]
  field_simp
  linarith

theorem rb10 {p w a b : ℝ}
    (t : a^2 ≤ b) (s : b-2*w ≤ 1-p) : a^2 ≤ 1-p+2*w := by linarith

theorem rb11 {p w a : ℝ}
    (g : 0 ≤ w) (h : a ≤ 1-p+2*w) : max (a-1+p) 0 / 2 ≤ w := by
  rw [div_le_iff₀ (by norm_num : (0:ℝ) < 2)]
  exact max_le (by linarith) (by linarith)

theorem rb20_marked {p w b a : ℝ} (hp : 0 ≤ p)
    (he : (max (a-1+p) 0)^2 ≤ p*b) (hw : b ≤ 4*w) :
    (max (a-1+p) 0)^2 ≤ 4*p*w := by
  linarith [mul_le_mul_of_nonneg_left hw hp]

theorem rb20_unmark {p w a : ℝ}
    (h : (max (a-1+p) 0)^2 ≤ 4*p*w) : a ≤ 1-p+2*Real.sqrt (p*w) := by
  have hh : 0 ≤ p*w := by nlinarith [sq_nonneg (max (a-1+p) 0)]
  have hh' := Real.sq_sqrt hh
  have r : (max (a-1+p) 0)^2 ≤ (2*Real.sqrt (p*w))^2 := by nlinarith
  have q := le_of_sq_le_sq r (show 0 ≤ 2*Real.sqrt (p*w) by positivity)
  linarith [le_max_left (a-1+p) 0]

theorem rb21_sum {x y d : ℝ} (h : d ≤ x+y) :
    d/2 ≤ x ∨ d/2 ≤ y := by by_contra! hx; linarith

theorem half_cost {p w a : ℝ} (hp : 0 < p)
    (h : (max (a-1+p) 0)^2 ≤ 4*p*w) : (max (a-1+p) 0)^2/(4*p) ≤ w := by
  rw [div_le_iff₀ (by positivity)]
  linarith

#print axioms four_body
#print axioms restore_left
#print axioms restore_right
#print axioms four_corners
#print axioms rb3
#print axioms rb18
#print axioms rb9
#print axioms rb19
#print axioms cross_product
#print axioms tilt_cancel
#print axioms sum_cross
#print axioms rb5_finite
#print axioms one_shift
#print axioms event_product
#print axioms paired_pay
#print axioms one_minus_clip
#print axioms partition_join
#print axioms score_left
#print axioms score_right
#print axioms clip_prod
#print axioms signed_sum
#print axioms weighted_cs
#print axioms rb7_count
#print axioms second_or_one
#print axioms incident_two
#print axioms marked_density
#print axioms marked_two
#print axioms rb16
#print axioms rb10
#print axioms rb11
#print axioms rb20_marked
#print axioms rb20_unmark
#print axioms rb21_sum
#print axioms half_cost

end Ribbon217
