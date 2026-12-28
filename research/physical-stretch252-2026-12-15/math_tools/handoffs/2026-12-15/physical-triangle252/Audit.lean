import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

set_option warningAsError true

namespace TGL

open Finset

section Replicas

theorem center_four (s t u v m : ℝ) :
    s - t - u + v = (s-m) - (t-m) - (u-m) + (v-m) := by ring

theorem signed_four (s t u v m d : ℝ)
    (a : (s-m)^2 ≤ d^2) (b : (t-m)^2 ≤ d^2)
    (c : (u-m)^2 ≤ d^2) (e : (v-m)^2 ≤ d^2) :
    (s-t-u+v)^2 ≤ 16*d^2 := by
  nlinarith [sq_nonneg (s+t-2*m), sq_nonneg (u+v-2*m),
    sq_nonneg ((s-t)+(u-v))]

theorem many_vectors (M η a q : ℝ) (hM : 0 < M)
    (ha : 4+M*η < M*a^2)
    (lo : (M*a)^2 ≤ q) (hi : q ≤ 4*M+M^2*η) : False := by
  nlinarith [mul_lt_mul_of_pos_left ha hM]

theorem squared_error (x y : ℝ) : (x+y)^2 ≤ 2*x^2+2*y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem four_variances (a b c d : ℝ) :
    (a-b-c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  nlinarith [sq_nonneg (a+b), sq_nonneg (c+d), sq_nonneg (a-b+c-d)]

theorem independent_cost (h f g c : ℝ) :
    (h-f)^2 + (h-g)^2 - (h-c)^2 =
      (h-f-g+c)^2 - 2*(f-c)*(g-c) := by ring

theorem majority_bound (p : ℝ) (hp : 0 ≤ p) (hq : p ≤ 1) :
    min p (1-p) ≤ 2*p*(1-p) := by
  rcases le_total p (1-p) with h|h
  · rw [min_eq_left h]
    nlinarith
  · rw [min_eq_right h]
    nlinarith

theorem same_base_opposition (p q : ℝ) :
    p*(1-q)+(1-p)*q = p*(1-p)+q*(1-q)+(p-q)^2 := by ring

theorem centered_gram (s h r c v : ℝ) :
    (s-h)^2 - (s-r-c+v)^2 =
    2*(s-r-c+v)*(r+c-v-h)+(r+c-v-h)^2 := by ring

theorem hilbert_product (a b c d : ℝ) :
    (a*c+b*d)^2 + (a*d-b*c)^2 = (a^2+b^2)*(c^2+d^2) := by ring

theorem conditional_cancel {ι : Type} [Fintype ι]
    (p : ι → ℝ) (s : ι → ι → ℝ) (hs : ∀ i j, s j i = -s i j) :
    (∑ i, ∑ j, p i * p j * s i j) = 0 := by
  have h : (∑ i, ∑ j, p i * p j * s i j) = -(∑ i, ∑ j, p i * p j * s i j) := by
    conv => lhs; rw [Finset.sum_comm]
    simp only [← Finset.sum_neg_distrib]
    apply sum_congr rfl
    intro i _
    apply sum_congr rfl
    intro j _
    rw [hs i j]
    ring
  linarith

theorem product_replica {ι : Type} [Fintype ι] (f g : ι → ℝ) :
    (∑ i, f i)*(∑ j, g j) = ∑ i, ∑ j, f i*g j := by
  rw [sum_mul]
  simp only [mul_sum]

theorem four_replicas {ι : Type} [Fintype ι] (q f : ι → ℝ) (m : ℝ)
    (hq : (∑ i, q i) = 0) :
    (∑ i, q i*f i)^2 = ∑ i, ∑ k, q i*q k*(f i*f k-m) := by
  have cancel : (∑ i, ∑ k, q i*q k*m) = 0 := by
    simp only [← sum_mul, ← mul_sum]
    rw [hq]
    ring
  calc
    (∑ i, q i*f i)^2 = (∑ i, ∑ k, (q i*f i)*(q k*f k)) - ∑ i, ∑ k, q i*q k*m := by
      rw [cancel, sub_zero, sq, ← product_replica (fun i => q i*f i) (fun i => q i*f i)]
    _ = _ := by
      rw [← sum_sub_distrib]
      apply sum_congr rfl
      intro i _
      rw [← sum_sub_distrib]
      apply sum_congr rfl
      intro k _
      ring

theorem two_cut_average {ι : Type} [Fintype ι] (a b : ι → ℝ)
    (p : ι → ℝ) (m : ℝ) (hp : ∀ i, 0 ≤ p i) :
    ∑ i, p i*(a i - b i)^2 ≤
        2*(∑ i, p i*(a i - m)^2)+2*(∑ i, p i*(b i - m)^2) := by
  simp only [mul_sum, ← sum_add_distrib]
  refine sum_le_sum ?_
  intro i _
  have he := mul_nonneg (hp i) (sq_nonneg (a i+b i-2*m))
  nlinarith

theorem binary_center (h p : ℝ) (hh : h=0 ∨ h=1) :
    h*(h-p)=h*(1-p) := by
  rcases hh with rfl|rfl <;> ring

theorem fourth_price (a M d T b : ℝ) (ha : 0 ≤ a) (hT : 0 ≤ T)
    (hx : a ≤ M*b) (hy : b^4*T ≤ d) :
    a^4*T ≤ M^4*d := by
  calc
    a^4*T ≤ (M*b)^4*T := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ ha hx 4) hT
    _ = M^4*(b^4*T) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left hy (by positivity)

end Replicas

section Bridge

theorem bridge_square (p v z x y u : ℝ)
    (hp : p ≠ 0) (hv : v ≠ 0) (hz : z ≠ 0) (hx : x ≠ 0) :
    p^2 / z * (u*v/x) * (y*x/(p*v))^2 = u*y^2*x/(v*z) := by
  field_simp

theorem perron_sum {ι : Type} [Fintype ι] (K : ι → ι → ℝ) (v d : ι → ℝ)
    (pos : ∀ i, v i ≠ 0) (eig : ∀ j, (∑ i, K i j * v i) = v j) :
    (∑ i, ∑ j, K i j * v i * (d j / v j)) = ∑ j, d j := by
  rw [sum_comm]
  apply sum_congr rfl
  intro j _
  rw [← sum_mul, eig]
  field_simp [pos j]

theorem heat_diagonal {ι : Type} [Fintype ι] (K : ι → ι → ℝ)
    (hs : ∀ i j, K j i = K i j) :
    (∑ i, ∑ j, K i j ^ 2) = ∑ i, ∑ j, K i j * K j i := by
  apply sum_congr rfl
  intro i _
  apply sum_congr rfl
  intro j _
  rw [hs i j, sq]

theorem bridge_fibre {ι : Type} [Fintype ι] (K H : ι → ι → ℝ) (v : ι → ℝ)
    (pos : ∀ i, v i ≠ 0) (eig : ∀ j, (∑ i, K i j * v i) = v j) :
    (∑ i, ∑ j, ∑ k, K i j * v i * (H j k ^ 2 / v j)) =
       ∑ j, ∑ k, H j k ^ 2 := by
  have h := perron_sum K v (fun j => ∑ k, H j k ^ 2) pos eig
  simp only [div_eq_mul_inv, sum_mul, mul_sum] at h ⊢
  exact h

theorem truncate_square (r L : ℝ) (hr : 0 ≤ r) (h : r ≤ L) :
    r^2 ≤ L*r := by nlinarith

theorem weighted_square (r s a b : ℝ) :
    (r*a+s*b)^2 ≤ (r^2+s^2)*(a^2+b^2) := by
  nlinarith [sq_nonneg (r*b-s*a)]

theorem pressure_lift (b e M p a : ℝ) (h : (b-e-p)^2 ≤ M*a)
    (lo : 2*e+2*p ≤ b) (pos : 0 ≤ b) : b^2 ≤ 4*M*a := by
  nlinarith [mul_nonneg (sub_nonneg.mpr lo) (show 0 ≤ 3*b-2*e-2*p by linarith)]

theorem pressure_product (p e a r b : ℝ) (h : (b-e)^2 ≤ r*a)
    (lo : 2*e ≤ b) (pos : 0 ≤ b) (hp : 0 ≤ p) :
    b^2*p ≤ 4*r*a*p := by
  apply mul_le_mul_of_nonneg_right _ hp
  nlinarith [mul_nonneg (sub_nonneg.mpr lo) (show 0 ≤ 3*b-2*e by linarith)]

theorem weighted_step (r a : ℝ) (n : ℕ) :
    (r*a)^(2^n) = r^(2^n)*a^(2^n) := by rw [mul_pow]

theorem lift_error (e b a : ℝ) (he : 0 ≤ e) (hb : 0 ≤ b)
    (ha : 0 ≤ a) (h : b ≤ e+a) : b^2 ≤ 2*e^2+2*a^2 := by
  nlinarith [sq_nonneg (e-a)]

theorem dyadic_step (s : ℝ) :
    (s+(2-s)/2)+(2-s)/2 = 2 := by ring

theorem width_budget (w u : ℝ) (hu : 2*u+w ≤ 2) : w+u+u ≤ 2 := by linarith

theorem tail_penalty (p c d e : ℝ)
    (h : p*c ≤ d+e) : d ≥ p*c-e := by
  linarith

end Bridge

section Information

theorem chain_cell (x y z w : ℝ) (h : x-y = z-w) (hw : 0 ≤ w) :
    x ≤ y+z := by linarith

theorem chain_sum {ι : Type} [Fintype ι] (a b c : ι → ℝ)
    (h : ∀ i, a i ≤ b i + c i) :
    (∑ i, a i) ≤ (∑ i, b i) + (∑ i, c i) := by
  rw [← sum_add_distrib]
  exact sum_le_sum (fun i _ => h i)

theorem remote_cost (n t a A K : ℝ) (ht : 0 ≤ t) (hn : 0 < n)
    (hs : 2*A ≤ n*a) (h : n*a*t ≤ A*t+n*K) : a*t/2 ≤ K := by
  apply le_of_mul_le_mul_left _ hn
  nlinarith [mul_le_mul_of_nonneg_right hs ht]

theorem packing_price (n t a B C : ℝ) (hB : 0 ≤ B)
    (ht : t ≤ n*B) (h : n*a ≤ t*B+n*C) (hn : 0 < n) :
    a ≤ B^2+C := by
  apply le_of_mul_le_mul_left _ hn
  nlinarith [mul_le_mul_of_nonneg_right ht hB]

theorem cut_charge (p q r : ℕ) (h : p = 2*(q+1)) :
    (r+1)^(p/2) = (r+1)^q*(r+1) := by
  rw [h, Nat.mul_div_cancel_left _ (by decide : 0 < 2), pow_succ]

theorem return_arc {ι : Type} [Fintype ι] (a b : ι → ι → ℝ)
    (unitary : ∀ i, (∑ j, (a i j ^ 2+b i j ^ 2)) = 1) :
    (∑ i, ∑ j, (a i j ^ 2+b i j ^ 2)) = (Fintype.card ι : ℝ) := by
  simp [unitary]

theorem tensor_cost (a b : ℝ) (m n : ℕ) :
    (a^m*b^n)^2 = (a^2)^m*(b^2)^n := by
  rw [mul_pow, ← pow_mul, ← pow_mul, ← pow_mul, ← pow_mul, Nat.mul_comm m,
    Nat.mul_comm n]

theorem three_roots (x y z : ℝ) (r : 2*x-y-z=0) (i : y-z=0) :
    x=y ∧ y=z := by constructor <;> linarith

theorem lifted_norm (a b c : ℝ) (h : a+2*b+c = 0) (eq : a=c) :
    b = -a := by linarith

end Information

end TGL

#print axioms TGL.center_four
#print axioms TGL.signed_four
#print axioms TGL.many_vectors
#print axioms TGL.squared_error
#print axioms TGL.four_variances
#print axioms TGL.independent_cost
#print axioms TGL.majority_bound
#print axioms TGL.same_base_opposition
#print axioms TGL.centered_gram
#print axioms TGL.hilbert_product
#print axioms TGL.conditional_cancel
#print axioms TGL.product_replica
#print axioms TGL.four_replicas
#print axioms TGL.two_cut_average
#print axioms TGL.binary_center
#print axioms TGL.fourth_price
#print axioms TGL.bridge_square
#print axioms TGL.perron_sum
#print axioms TGL.heat_diagonal
#print axioms TGL.bridge_fibre
#print axioms TGL.truncate_square
#print axioms TGL.weighted_square
#print axioms TGL.pressure_lift
#print axioms TGL.pressure_product
#print axioms TGL.weighted_step
#print axioms TGL.lift_error
#print axioms TGL.dyadic_step
#print axioms TGL.width_budget
#print axioms TGL.tail_penalty
#print axioms TGL.chain_cell
#print axioms TGL.chain_sum
#print axioms TGL.remote_cost
#print axioms TGL.packing_price
#print axioms TGL.cut_charge
#print axioms TGL.return_arc
#print axioms TGL.tensor_cost
#print axioms TGL.three_roots
#print axioms TGL.lifted_norm
