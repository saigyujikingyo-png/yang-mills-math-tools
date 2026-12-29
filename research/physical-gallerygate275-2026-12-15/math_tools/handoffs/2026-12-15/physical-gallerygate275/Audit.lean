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

/- Finite kernel estimates, including the optimal two-event operator bound. -/
noncomputable section
namespace Gallerygate275

/- No model of the Wilson integrals in this file. -/


variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}



def radius (x y : ℝ) := Real.sqrt (x^2+y^2)

theorem rad_nonneg (x y : ℝ) : 0 ≤ radius x y := Real.sqrt_nonneg _

theorem rad_square (x y : ℝ) : radius x y ^ 2 = x^2+y^2 :=
  Real.sq_sqrt (by positivity)

theorem cauchy_pair :
    a*c+b*d ≤ radius a b * radius c d := by
  have hh : 0 ≤ radius a b * radius c d :=
    mul_nonneg (rad_nonneg _ _) (rad_nonneg _ _)
  have hs : (a*c+b*d)^2 ≤ (radius a b * radius c d)^2 := by
    rw [mul_pow, rad_square, rad_square]
    nlinarith [sq_nonneg (a*d-b*c)]
  nlinarith

theorem dot_price (hx : x^2+y^2 ≤ a^2+b^2) :
    x*c+y*d ≤ radius a b * radius c d := by
  have hr : radius x y ≤ radius a b := Real.sqrt_le_sqrt hx
  exact le_trans cauchy_pair (mul_le_mul_of_nonneg_right hr (rad_nonneg _ _))

theorem half_bound (ht : t^2 = 2) : t ≤ 2 := by nlinarith

theorem both_price (ht : t^2 = 2) (hp : 0 ≤ t) :
    a*d+b*c+t/2*(a-b)*(c-d) ≤ radius a b * radius c d := by
  let x := b+t/2*(a-b)
  let y := a-t/2*(a-b)
  have hxy : x^2+y^2 ≤ a^2+b^2 := by
    have aux : 0 ≤ t*(2-t)*(a-b)^2 :=
      mul_nonneg (mul_nonneg hp (by linarith [half_bound ht])) (sq_nonneg _)
    dsimp [x,y]
    nlinarith
  calc
    _ = x*c+y*d := by dsimp [x,y]; ring
    _ ≤ _ := dot_price hxy

theorem first_only (ht : t^2 = 2) :
    t*(a*d)+t/2*(a-b)*(c-d) ≤ radius a b * radius c d := by
  let x := t/2*(a-b)
  let y := t/2*(a+b)
  have hxy : x^2+y^2 ≤ a^2+b^2 := by
    dsimp [x,y]
    rw [mul_pow, mul_pow, div_pow, ht]
    exact le_of_eq (by ring)
  calc
    _ = x*c+y*d := by dsimp [x,y]; ring
    _ ≤ _ := dot_price hxy

theorem second_only (ht : t^2 = 2) :
    t*(b*c)+t/2*(a-b)*(c-d) ≤ radius a b * radius c d := by
  calc
    _ = t*(b*c)+t/2*(b-a)*(d-c) := by ring
    _ ≤ radius b a * radius d c := first_only ht
    _ = _ := by unfold radius; rw [add_comm (b^2), add_comm (d^2)]

theorem neither (ht : t^2 = 2) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    t/2*(a-b)*(c-d) ≤ radius a b * radius c d := by
  let x := t/2*(a-b)
  have hxy : x^2+(-x)^2 ≤ a^2+b^2 := by
    dsimp [x]
    rw [neg_sq, mul_pow, div_pow, ht]
    nlinarith [mul_nonneg ha hb]
  calc
    _ = x*c+(-x)*d := by dsimp [x]; ring
    _ ≤ _ := dot_price hxy

theorem price_cell (ht : t^2 = 2) (hp : 0 ≤ t)
    (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : 0 ≤ i) (hd : 0 ≤ j) (hk : 0 ≤ k) (hl : 0 ≤ l) :
    a*(i+t*j)*d+c*(i+t*k)*b + t/2*((a-b)*(i+j+k+l)*(c-d))
      ≤ radius a b * (i+j+k+l) * radius c d := by
  have h1 := mul_le_mul_of_nonneg_left
    (both_price (a := a) (b := b) (c := c) (d := d) ht hp) hc
  have h2 := mul_le_mul_of_nonneg_left
    (first_only (a := a) (b := b) (c := c) (d := d) ht) hd
  have h3 := mul_le_mul_of_nonneg_left
    (second_only (a := a) (b := b) (c := c) (d := d) ht) hk
  have h4 := mul_le_mul_of_nonneg_left
    (neither (c := c) (d := d) ht ha hb) hl
  linarith only [h1,h2,h3,h4]

variable {ι : Type*} (s₀ : Finset ι)

def bil (A : ι → ι → ℝ) (u v : ι → ℝ) :=
    ∑ i ∈ s₀, ∑ j ∈ s₀, u i*A i j*v j

def sq (u : ι → ℝ) := ∑ i ∈ s₀, (u i)^2

def act (A : ι → ι → ℝ) (f : ι → ℝ) (i : ι) :=
  ∑ j ∈ s₀, A i j*f j

theorem price_sum {t : ℝ} (ht : t^2 = 2) (hp : 0 ≤ t)
    (C D F P T : ι → ι → ℝ)
    (hc : ∀ i j, 0 ≤ C i j) (hd : ∀ i j, 0 ≤ D i j)
    (he : ∀ i j, 0 ≤ F i j) (hs : ∀ i j, C i j = C j i)
    (hu : ∀ i j, P i j = C i j + D i j + D j i + F i j)
    (hv : ∀ i j, T i j = C i j + t * D i j)
    (f g : ι → ℝ) (hf : ∀ i, 0 ≤ f i) (hg : ∀ i, 0 ≤ g i) :
    2 * bil s₀ T f g + t/2 * bil s₀ P (fun i => f i - g i) (fun i => f i - g i)
      ≤ bil s₀ P (fun i => radius (f i) (g i)) (fun i => radius (f i) (g i)) := by
  have hrev : bil s₀ T f g =
      ∑ i ∈ s₀, ∑ j ∈ s₀, f j * T j i * g i := by
    unfold bil
    rw [Finset.sum_comm]
  rw [two_mul, hrev]
  conv_lhs =>
    arg 1
    arg 1
    rw [← hrev]
  unfold bil
  simp only [Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j _ => ?_
  rw [hv, hv, hu, hs j i]
  exact price_cell ht hp (hf i) (hg i) (hc i j) (hd i j) (hd j i) (he i j)

theorem price_young {t : ℝ} (ht : t^2 = 2) (hp : 0 ≤ t)
    (C D F P T : ι → ι → ℝ)
    (hc : ∀ i j, 0 ≤ C i j) (hd : ∀ i j, 0 ≤ D i j)
    (he : ∀ i j, 0 ≤ F i j) (hs : ∀ i j, C i j = C j i)
    (hu : ∀ i j, P i j = C i j + D i j + D j i + F i j)
    (hv : ∀ i j, T i j = C i j + t * D i j)
    (pos : ∀ v, 0 ≤ bil s₀ P v v) (con : ∀ v, bil s₀ P v v ≤ sq s₀ v)
    (f g : ι → ℝ) (hf : ∀ i, 0 ≤ f i) (hg : ∀ i, 0 ≤ g i) :
    2 * bil s₀ T f g ≤ sq s₀ f + sq s₀ g := by
  have h := price_sum s₀ ht hp C D F P T hc hd he hs hu hv f g hf hg
  have h1 := con (fun i => radius (f i) (g i))
  have h2 : sq s₀ (fun i => radius (f i) (g i)) = sq s₀ f + sq s₀ g := by
    simp only [sq, rad_square, Finset.sum_add_distrib]
  rw [h2] at h1
  exact le_trans (le_add_of_nonneg_right
    (mul_nonneg (show 0 ≤ t/2 by linarith) (pos _))) (le_trans h h1)


theorem self_output (T : ι → ι → ℝ) (g : ι → ℝ) :
    bil s₀ T (act s₀ T g) g = sq s₀ (act s₀ T g) := by
  unfold bil sq
  refine Finset.sum_congr rfl fun i _ => ?_
  simp only [mul_assoc, ← Finset.mul_sum]
  rw [pow_two]
  rfl

theorem nonneg_act {T : ι → ι → ℝ} (ht : ∀ i j, 0 ≤ T i j)
    {g : ι → ℝ} (hg : ∀ i, 0 ≤ g i) (i : ι) :
    0 ≤ act s₀ T g i :=
  Finset.sum_nonneg (fun j _ => mul_nonneg (ht i j) (hg j))

theorem abs_act_sq {T : ι → ι → ℝ} (ht : ∀ i j, 0 ≤ T i j)
    (g : ι → ℝ) : sq s₀ (act s₀ T g) ≤ sq s₀ (act s₀ T (fun i => |g i|)) := by
  refine Finset.sum_le_sum fun i _ => ?_
  have h : |act s₀ T g i| ≤ act s₀ T (fun i => |g i|) i := by
    unfold act
    apply le_trans (Finset.abs_sum_le_sum_abs _ _)
    exact le_of_eq (Finset.sum_congr rfl fun j _ =>
      by rw [abs_mul, abs_of_nonneg (ht i j)])
  rw [← sq_abs]
  exact pow_le_pow_left₀ (abs_nonneg _) h 2

theorem norm_from_young {T : ι → ι → ℝ} (ht : ∀ i j, 0 ≤ T i j)
    (hy : ∀ f g, (∀ i, 0 ≤ f i) → (∀ i, 0 ≤ g i) →
       2 * bil s₀ T f g ≤ sq s₀ f + sq s₀ g)
    (v : ι → ℝ) : sq s₀ (act s₀ T v) ≤ sq s₀ v := by
  refine le_trans (abs_act_sq s₀ ht v) ?_
  have h := hy (act s₀ T (fun i => |v i|)) (fun i => |v i|) (nonneg_act s₀ ht fun i => abs_nonneg (v i))
    (fun _ => abs_nonneg _)
  rw [self_output] at h
  have heq : sq s₀ (fun i => |v i|) = sq s₀ v := by simp only [sq, sq_abs]
  rw [heq] at h
  linarith

theorem sharp_slab (C D F P : ι → ι → ℝ)
    (hc : ∀ i j, 0 ≤ C i j) (hd : ∀ i j, 0 ≤ D i j)
    (he : ∀ i j, 0 ≤ F i j) (hs : ∀ i j, C i j = C j i)
    (hu : ∀ i j, P i j = C i j + D i j + D j i + F i j)
    (pos : ∀ v, 0 ≤ bil s₀ P v v) (con : ∀ v, bil s₀ P v v ≤ sq s₀ v)
    (v : ι → ℝ) :
    sq s₀ (act s₀ (fun i j => C i j + Real.sqrt 2 * D i j) v)
       ≤ sq s₀ v := by
  apply norm_from_young
  · exact fun i j => add_nonneg (hc i j) (mul_nonneg (Real.sqrt_nonneg _) (hd i j))
  exact price_young s₀ (Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2))
    (Real.sqrt_nonneg _) C D F P _ hc hd he hs hu (fun _ _ => rfl) pos con

def chain (L : List (ι → ι → ℝ)) (v : ι → ℝ) : ι → ℝ :=
    L.foldr (fun T x => act s₀ T x) v

theorem chain_bound (L : List (ι → ι → ℝ))
    (h : ∀ T ∈ L, ∀ v, sq s₀ (act s₀ T v) ≤ sq s₀ v) (v : ι → ℝ) :
    sq s₀ (chain s₀ L v) ≤ sq s₀ v := by
  induction L with
  | nil => exact le_rfl
  | cons T L ih =>
    exact le_trans (h T (by simp) (chain s₀ L v))
      (ih fun B hb => h B (List.mem_cons_of_mem _ hb))

theorem det_sharp_test (ha : a^2=p) (hb : b^2=1-p) :
    (1-p^2)*(1-((1-p)^2+z^2*p*(1-p))) - (p*z*a*b)^2 =
      p*(1-p)*((1+p)*(2-p)-z^2) := by
  simp only [mul_pow, ha, hb]
  ring

theorem beyond (hp : 0 < p) (hq : p < 1) (hz : 2+p ≤ z^2) :
    p*(1-p)*((1+p)*(2-p)-z^2) < 0 := by
  apply mul_neg_of_pos_of_neg (by nlinarith : 0 < p*(1-p))
  nlinarith

theorem band_reflect_x : (t+c)-(x-c) = 2*c-(x-t) := by ring

theorem band_reflect_v : (t+c)+(x-c) = x+t := by ring

theorem reflect_site : (c+y)-c=y := by ring

theorem paired_projection {x' : ℝ}
    (h : x-t=x'-s) (k : x+t=x'+s) : t=s ∧ x=x' := by
  constructor <;> linarith

theorem choose_time (h : u=x-y) (k : v=x+y) : y=(v-u)/2 := by linarith

theorem two_grids (hd : 0 < d) :
    x < 3*d/8 ∨ d/2-x < 3*d/8 := by
  rcases le_total x (d/4) with h|h
  · left; linarith
  · right; linarith

theorem arc_fit (hx : -b/4 < y) (hy : y < b/4)
    (hd : 0 < d) (hh : d < b/4) : -b/2 < y-7*d/16 ∧ y+7*d/16 < b/2 := by
  constructor <;> linarith

theorem reserve_width (hd : 0 < d) :
    3*d/4 < 7*d/8 ∧ 7*d/8 < d := by constructor <;> linarith

theorem split_count (hm : m ≤ a+b) :
    m/2 ≤ a ∨ m/2 ≤ b := by
  rcases le_total a b with h|h
  · right; linarith
  · left; linarith

theorem markov_cost (hk : k > 0) (hm : k*p ≤ m) : p ≤ m/k := by
  rw [le_div_iff₀ hk]; linarith

theorem cap_transition (ha : 0 ≤ a) (hab : a ≤ b) :
    a*c ≤ m*a*d + b*max (c-m*d) 0 := by
  have hh := mul_le_mul_of_nonneg_left (le_max_left (c-m*d) 0) ha
  have hi := mul_le_mul_of_nonneg_right hab (le_max_right (c-m*d) 0)
  nlinarith

theorem row_limit (h : 0 ≤ p) (h' : ∀ ε : ℝ, 0 < ε → p ≤ ε) : p=0 := by
  by_contra hh
  have hp := lt_of_le_of_ne h (Ne.symm hh)
  have hi := h' (p/2) (by linarith)
  linarith

#print axioms rad_nonneg
#print axioms rad_square
#print axioms cauchy_pair
#print axioms dot_price
#print axioms half_bound
#print axioms both_price
#print axioms first_only
#print axioms second_only
#print axioms neither
#print axioms price_cell
#print axioms price_sum
#print axioms price_young
#print axioms self_output
#print axioms nonneg_act
#print axioms abs_act_sq
#print axioms norm_from_young
#print axioms sharp_slab
#print axioms chain_bound
#print axioms det_sharp_test
#print axioms beyond
#print axioms band_reflect_x
#print axioms band_reflect_v
#print axioms reflect_site
#print axioms paired_projection
#print axioms choose_time
#print axioms two_grids
#print axioms arc_fit
#print axioms reserve_width
#print axioms split_count
#print axioms markov_cost
#print axioms cap_transition
#print axioms row_limit

end Gallerygate275
