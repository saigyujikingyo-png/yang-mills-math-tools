import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

noncomputable section
namespace Transit222
open Finset
variable {I J D : Type*} [Fintype I] [Fintype J] [Fintype D]

def mean (p f : I → ℝ) : ℝ := ∑ i, p i * f i

theorem mean_mono (p : I → ℝ) (hp : ∀ i, 0 ≤ p i)
    {f g : I → ℝ} (hf : ∀ i, f i ≤ g i) : mean p f ≤ mean p g :=
  sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hf i) (hp i)

theorem mean_const (p : I → ℝ) (s : ℝ) :
    mean p (fun _ => s) = (∑ i, p i) * s := by
  unfold mean
  rw [sum_mul]

theorem mean_sq (p f : I → ℝ) (hp : ∀ i, 0 ≤ p i) :
    (mean p f)^2 ≤ (∑ i, p i) * mean p (fun i => f i ^ 2) := by
  have h := sum_mul_sq_le_sq_mul_sq (univ : Finset I)
    (fun i => Real.sqrt (p i)) (fun i => Real.sqrt (p i) * f i)
  simpa only [mean, ← mul_assoc, ← sq, Real.sq_sqrt (hp _), mul_pow] using h

theorem leaf (p f g : I → ℝ) (h : ∀ i, g i = 1) :
    mean p (fun i => f i * g i) = mean p f := by
  simp only [mean, h, mul_one]

def tail (p : I → ℝ) (K : I → I → ℝ) : ℕ → I → ℝ
  | 0, _ => 1
  | n + 1, i => mean p (fun j => K i j * tail p K n j)

theorem open_chain (p : I → ℝ) (K : I → I → ℝ) (h : ∀ i, mean p (K i) = 1)
    (n : ℕ) : ∀ i, tail p K n i = 1 := by
  induction n with
  | zero => exact fun _ => rfl
  | succ n ih =>
    intro i
    rw [tail, leaf p (K i) (tail p K n) ih, h i]

theorem path_budget (p : I → ℝ) (K : I → I → ℝ) (h : ∀ i, mean p (K i) = 1)
    (hp : ∑ i, p i = 1) (n : ℕ) : mean p (tail p K n) = 1 := by
  simp only [mean, open_chain p K h n, mul_one, hp]

def mix (w : D → ℝ) (p : D → I → ℝ) (i : I) : ℝ :=
  mean w (fun d => p d i)

def pair (w : D → ℝ) (p : D → I → ℝ) (ij : I × I) : ℝ :=
  mean w (fun d => p d ij.1 * p d ij.2)

theorem mix_mean (w : D → ℝ) (p : D → I → ℝ) (g : I → ℝ) :
    mean (mix w p) g = mean w (fun d => mean (p d) g) := by
  simp only [mean, mix, sum_mul, mul_sum, mul_assoc]
  rw [sum_comm]

theorem pair_mean (w : D → ℝ) (p : D → I → ℝ) (g f : I → ℝ) :
    mean (pair w p) (fun ij => g ij.1 * f ij.2) =
      mean w (fun d => mean (p d) g * mean (p d) f) := by
  unfold mean pair mean
  rw [Fintype.sum_prod_type]
  simp only [sum_mul, mul_sum]
  conv_lhs =>
    enter [2, i]
    rw [sum_comm]
  rw [sum_comm]
  apply sum_congr rfl
  intro d _
  rw [sum_comm]
  apply sum_congr rfl
  intro i _
  apply sum_congr rfl
  intro j _
  ring

theorem reflected (w : D → ℝ) (p : D → I → ℝ)
    (hw : ∀ d, 0 ≤ w d) (nw : ∑ d, w d = 1)
    (hp : ∀ d i, 0 ≤ p d i) (r z : I → ℝ) (hr : ∀ i, 0 ≤ r i) :
    (mean (mix w p) (fun i => r i * z i))^2 ≤
      mean (pair w p) (fun ij => r ij.1 * (r ij.2 * z ij.2 ^ 2)) := by
  rw [mix_mean, pair_mean w p r (fun i => r i * z i ^ 2)]
  refine le_trans (mean_sq w _ hw) ?_
  rw [nw, one_mul]
  apply mean_mono w hw
  intro d
  simpa only [mean, mul_assoc] using
    mean_sq (fun i => p d i * r i) z (fun i => mul_nonneg (hp d i) (hr i))

theorem permute_budget (σ : Equiv.Perm I) (P Q R L : I → ℝ) (b : ℝ)
    (bound : ∀ i, P i * R i ≤ b * Q (σ i)) (hL : ∀ i, 0 ≤ L i)
    (h : mean Q (fun j => L (σ.symm j)) = 1) :
    mean P (fun i => R i * L i) ≤ b := by
  calc
    _ ≤ ∑ i, b * Q (σ i) * L i := by
      apply sum_le_sum
      intro i _
      rw [← mul_assoc]
      exact mul_le_mul_of_nonneg_right (bound i) (hL i)
    _ = ∑ j, b * Q j * L (σ.symm j) := by
      simpa only [Equiv.symm_apply_apply] using
        Equiv.sum_comp σ (fun j => b * Q j * L (σ.symm j))
    _ = b := by
      unfold mean at h
      simp only [mul_assoc, ← mul_sum, h, mul_one]

theorem direct_cycle (w : D → ℝ) (p : D → I → ℝ)
    (hw : ∀ d, 0 ≤ w d) (nw : ∑ d, w d = 1)
    (hp : ∀ d i, 0 ≤ p d i) (r z : I → ℝ) (hr : ∀ i, 0 ≤ r i)
    (σ : Equiv.Perm (I × I)) (q : I × I → ℝ) (b : ℝ)
    (bound : ∀ ij, pair w p ij * (r ij.1 * r ij.2) ≤ b * q (σ ij))
    (cross : mean q (fun ij => z (σ.symm ij).2 ^ 2) = 1) :
    (mean (mix w p) (fun i => r i * z i))^2 ≤ b := by
  refine le_trans (reflected w p hw nw hp r z hr) ?_
  simpa only [mul_assoc] using permute_budget σ (pair w p) q
    (fun ij => r ij.1 * r ij.2) (fun ij => z ij.2 ^ 2) b bound
    (fun ij => sq_nonneg (z ij.2)) cross

theorem glue (k k' a d z : ℝ) (hk : 0 < k) (h' : 0 ≤ k')
    (_ha : 0 ≤ a) (hz : 0 < z) (hb : a ≤ d) :
    (k * a / z) * (k' / k) ≤ k' * d / z := by
  calc
    _ = k' * a / z := by field_simp
    _ ≤ _ := div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hb h') hz.le

theorem ordinary_cap (x y s : ℝ) (h : s ^ 2 ≤ x ^ 2 * y ^ 2)
    (hx : 0 ≤ x) (hy : 0 ≤ y) : s ≤ x * y := by
  rw [← mul_pow] at h
  exact le_of_sq_le_sq h (mul_nonneg hx hy)

theorem good_quotient (M M' l l' K K' e : ℝ)
    (hm : 0 < M) (hm' : 0 ≤ M') (hl : 0 < l) (hk : 0 < K)
    (he : 0 < e) (h1 : M ≤ e * l * K) (h2 : l' * K' ≤ e * M')
    (hl' : l = l') : K' / K ≤ e ^ 2 * (M' / M) := by
  subst l'
  rw [div_le_iff₀ hk]
  apply le_of_mul_le_mul_left _ (mul_pos hl hm)
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right h1 hm', mul_le_mul_of_nonneg_right h2 hm.le]

theorem feedback (r r' s s' v v' : ℝ) (hr : 0 < r) (hv : 0 < v)
    (h : s = r * v) (h' : s' = r' * v') :
    s' / s = r' / r * (v' / v) := by
  rw [h, h']
  field_simp

omit [Fintype I] in
theorem col_normalize (k : I → J → ℝ) (p v : J → ℝ) (h : I → ℝ)
    (hk : ∀ i, mean p (fun j => k i j * v j) = h i)
    (hh : ∀ i, h i ≠ 0) (i : I) :
    mean p (fun j => k i j * v j / h i) = 1 := by
  have m : mean p (fun j => k i j * v j) / h i = 1 := (div_eq_one_iff_eq (hh i)).mpr (hk i)
  simpa only [mean, div_eq_mul_inv, sum_mul, mul_assoc] using m

omit [Fintype J] in
theorem col_identity (p w : I → ℝ) (k : I → J → ℝ) (h : I → ℝ)
    (v : J → ℝ) (j : J) (hv : 0 < v j) (hk : ∀ i, 0 < k i j)
    (hh : ∀ i, 0 < h i) :
    mean p (fun i => w i / (k i j * v j / h i)) =
      mean p (fun i => w i * h i / k i j) / v j := by
  rw [div_eq_mul_inv]
  simp only [mean, sum_mul]
  refine sum_congr rfl fun i _ => ?_
  field_simp [hv.ne', (hk i).ne', (hh i).ne']

theorem spectral_bound (a b c : ℝ) (_ha : 0 ≤ a) (hb : 0 < b)
    (hc : 0 < c) (h : ∀ n : ℕ, c * a ^ n ≤ b ^ n) : a ≤ b := by
  by_contra! hab
  have hr : 1 < a / b := (one_lt_div hb).mpr hab
  obtain ⟨n, hn⟩ := pow_unbounded_of_one_lt (1 / c) hr
  rw [div_pow, div_lt_div_iff₀ hc (pow_pos hb n), one_mul] at hn
  nlinarith [h n]

theorem score_half (p a b : I → ℝ) (hp : ∀ i, 0 ≤ p i)
    (h : mean p (fun i => a i ^ 2) ≤ 1) (k : mean p (fun i => b i ^ 2) ≤ 1) :
    mean p (fun i => a i * b i) ≤ 1 := by
  have m := mean_mono p hp (f := fun i => 2 * (a i * b i))
    (g := fun i => (a i)^2 + (b i)^2) (fun i => by nlinarith [sq_nonneg (a i - b i)])
  simp only [mean, mul_add, sum_add_distrib] at h k m ⊢
  simp_rw [show ∀ i, p i * (2 * (a i * b i)) = 2 * (p i * (a i * b i)) from
    fun i => by ring] at m
  rw [← mul_sum] at m
  linarith

theorem score_thirds (p a b : I → ℝ) (hp : ∀ i, 0 ≤ p i)
    (ha : ∀ i, 0 ≤ a i) (hb : ∀ i, 0 ≤ b i)
    (h : mean p (fun i => a i ^ 3) ≤ 1) (k : mean p (fun i => b i ^ 3) ≤ 1) :
    mean p (fun i => a i * b i ^ 2) ≤ 1 := by
  have m := mean_mono p hp (f := fun i => 3 * (a i * b i ^ 2))
    (g := fun i => (a i)^3 + 2 * (b i)^3) (fun i => by
      nlinarith [mul_nonneg (sq_nonneg (a i - b i))
        (show 0 ≤ a i + 2 * b i by linarith [ha i, hb i])])
  have h1 : mean p (fun i => 3 * (a i * b i ^ 2)) =
      3 * mean p (fun i => a i * b i ^ 2) := by
    simp only [mean, mul_sum]
    exact sum_congr rfl fun i _ => by ring
  have h2 : mean p (fun i => a i ^ 3 + 2 * b i ^ 3) =
      mean p (fun i => a i ^ 3) + 2 * mean p (fun i => b i ^ 3) := by
    simp only [mean, mul_add, sum_add_distrib, mul_sum]
    congr 1
    exact sum_congr rfl fun i _ => by ring
  rw [h1, h2] at m
  linarith

theorem mask_cost (p q a b : ℝ) (hp : 0 < p) (hq : 0 < q)
    (ha : 0 < a) (hb : 0 < b) :
    p * q ≤ (p * a + q * b) * (p / a + q / b) := by
  field_simp
  nlinarith [mul_nonneg (show 0 ≤ p * q by positivity) (sq_nonneg (a - b)),
             mul_nonneg (sq_nonneg (p - q)) (show 0 ≤ a * b by positivity),
             show 0 ≤ p*q*a*b by positivity]

theorem flip_weight (a b c d : ℝ) (ha : a ≠ 0) (hd : d ≠ 0)
    (hb : b ≠ 0) (hc : c ≠ 0) :
    (b*c/(a*d)) * (a*d/(b*c)) = 1 := by field_simp

theorem clipped (r : ℝ) (hr : 0 < r) :
    1 / min 1 r ≤ 1 + 1 / r := by
  rcases le_total 1 r with h | h
  · rw [min_eq_left h, div_one]
    linarith [show 0 < 1 / r by positivity]
  · rw [min_eq_right h]
    linarith

theorem rectangle_weight (x y r : ℝ) (hr : 0 < r) :
    (x * y)^2 ≤ (x^2 * min 1 r) * (y^2 * (1 + 1 / r)) := by
  have h := (div_le_iff₀ (lt_min (by norm_num : (0:ℝ) < 1) hr)).mp (clipped r hr)
  nlinarith [mul_le_mul_of_nonneg_left h (show 0 ≤ x^2 * y^2 by positivity)]

theorem four_corner (p : I → ℝ) (q : J → ℝ) (f : I → J → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hq : ∀ j, 0 ≤ q j)
    (ph : ∑ i, p i = 1) (qh : ∑ j, q j = 1) :
    (mean p (fun i => mean q (f i))) ^ 4 ≤
      mean q (fun j => mean q (fun l =>
        (mean p (fun i => f i j * f i l)) ^ 2)) := by
  have h := mean_sq p (fun i => mean q (f i)) hp
  rw [ph, one_mul] at h
  have ht : mean p (fun i => mean q (f i) ^ 2) =
      mean q (fun j => mean q (fun l => mean p (fun i => f i j * f i l))) := by
    unfold mean
    simp only [sq, sum_mul, mul_sum]
    rw [sum_comm]
    refine sum_congr rfl fun j _ => ?_
    rw [sum_comm]
    refine sum_congr rfl fun l _ => ?_
    refine sum_congr rfl fun i _ => ?_
    ring
  rw [ht] at h
  refine le_trans (show (mean p (fun i => mean q (f i))) ^ 4 ≤
      (mean q (fun j => mean q (fun l => mean p (fun i => f i j * f i l)))) ^ 2 from
      by rw [show (4:ℕ) = 2 * 2 by decide, pow_mul]
         exact pow_le_pow_left₀ (sq_nonneg _) h 2) ?_
  have h1 := mean_sq q (fun j => mean q (fun l => mean p (fun i => f i j * f i l))) hq
  rw [qh, one_mul] at h1
  refine le_trans h1 (mean_mono q hq ?_)
  intro j
  have h2 := mean_sq q (fun l => mean p (fun i => f i j * f i l)) hq
  rwa [qh, one_mul] at h2

theorem seventh (h u a b : ℝ) (hh : 0 < h) (hu : 0 < u)
    (s : (h^4/u^2)^2 ≤ h * a * b) : h^7 ≤ u^4 * a * b := by
  field_simp at s
  exact s

theorem odd_bias (p z : ℝ) (h : 2 * p - 1 ≤ z) :
    1 - z ^ 2 ≤ 4 * (1 - p) := by
  nlinarith [sq_nonneg (1 - z)]

theorem two_bias (x y : ℝ) (hx : x^2 ≤ 1) (hy : y^2 ≤ 1) :
    1 - (x * y)^2 ≤ (1 - x^2) + (1 - y^2) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy)]

theorem competition (a b : ℝ) (ha : 0 < a) (hb : 0 ≤ b) :
    1 - a/(a+b) ≤ b / a := by
  have haz : 0 < a + b := by positivity
  field_simp
  nlinarith [sq_nonneg b]

theorem collision_lower (q x s : ℝ) (hx : 0 ≤ x)
    (hs : 0 ≤ s) (h : q^2 ≤ s*(q+x)) : q - x ≤ s := by
  by_contra! hh
  nlinarith [mul_lt_mul_of_pos_right hh (show 0 < q+x by linarith)]

theorem square_norm (a b f : ℝ) (h : 0 < a) (g : f = b/a) :
    a^2 * f^2 = b^2 := by
  rw [g]
  field_simp


def centerSum (W : ℕ → Bool → ℝ) : ℕ → Bool → ℝ
  | 0, _ => 1
  | n+1, s => (W n s * centerSum W n false +
             W n (!s) * centerSum W n true) / 2

def edgeProduct (W : ℕ → Bool → ℝ) : ℕ → ℝ
  | 0 => 1
  | n+1 => (W n false + W n true) / 2 * edgeProduct W n

theorem edge_factors (W : ℕ → Bool → ℝ) (n : ℕ) (s : Bool) :
    centerSum W n s = edgeProduct W n := by
  induction n generalizing s with
  | zero => rfl
  | succ n ih =>
    cases s <;> simp only [centerSum, edgeProduct, ih, Bool.not_false, Bool.not_true] <;> ring

theorem center_average (W : ℕ → Bool → ℝ) (n : ℕ) :
    (centerSum W n true + centerSum W n false) / 2 = edgeProduct W n := by
  rw [edge_factors, edge_factors]
  ring

theorem sign_bound (a b : ℝ) (ha : 0 < a) (hb : 0 ≤ b) :
    4 * (a / (a+a+b+b)) ≤ 2 := by
  have h : 0 < a+a+b+b := by positivity
  field_simp
  linarith

theorem split_average (p d : I → ℝ) (h : ∀ i, p i ≠ 0)
    (z : ℝ) (hz : z ≠ 0) :
    z * (∑ i, (p i / z) * (d i / p i)) = ∑ i, d i := by
  rw [mul_sum]
  refine sum_congr rfl fun i _ => ?_
  field_simp [h i]

theorem split_sum (p d : I → J → ℝ) (h : ∀ i j, p i j ≠ 0)
    (z : ℝ) (hz : z ≠ 0) (w : I → ℝ) :
    z * (∑ i, w i * ∑ j, (p i j / z) * (d i j / p i j)) =
      ∑ i, w i * ∑ j, d i j := by
  rw [mul_sum]
  refine sum_congr rfl fun i _ => ?_
  rw [mul_left_comm, split_average (p i) (d i) (h i) z hz]

end Transit222

#print axioms Transit222.mean
#print axioms Transit222.mean_mono
#print axioms Transit222.mean_const
#print axioms Transit222.mean_sq
#print axioms Transit222.leaf
#print axioms Transit222.tail
#print axioms Transit222.open_chain
#print axioms Transit222.path_budget
#print axioms Transit222.mix
#print axioms Transit222.pair
#print axioms Transit222.mix_mean
#print axioms Transit222.pair_mean
#print axioms Transit222.reflected
#print axioms Transit222.permute_budget
#print axioms Transit222.direct_cycle
#print axioms Transit222.glue
#print axioms Transit222.ordinary_cap
#print axioms Transit222.good_quotient
#print axioms Transit222.feedback
#print axioms Transit222.col_normalize
#print axioms Transit222.col_identity
#print axioms Transit222.spectral_bound
#print axioms Transit222.score_half
#print axioms Transit222.score_thirds
#print axioms Transit222.mask_cost
#print axioms Transit222.flip_weight
#print axioms Transit222.clipped
#print axioms Transit222.rectangle_weight
#print axioms Transit222.four_corner
#print axioms Transit222.seventh
#print axioms Transit222.odd_bias
#print axioms Transit222.two_bias
#print axioms Transit222.competition
#print axioms Transit222.collision_lower
#print axioms Transit222.square_norm
#print axioms Transit222.centerSum
#print axioms Transit222.edgeProduct
#print axioms Transit222.edge_factors
#print axioms Transit222.center_average
#print axioms Transit222.sign_bound
#print axioms Transit222.split_average
#print axioms Transit222.split_sum
