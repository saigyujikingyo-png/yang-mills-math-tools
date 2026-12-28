import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.Archimedean.Real.Basic
import Mathlib.Tactic.Abel
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite proofs for TRI. No Wilson or infinite-volume assumptions are axiomatized. -/
noncomputable section
namespace Triads251

variable {a b c d e f g h j k l m n p q r s t u v w x y z : ℝ}

/- TRI1–6. Gram obstruction, common reference and two cuts. -/

theorem transitive_obstruction (h : 1 < (3-2*x)*(x^2+y^2)) :
    1-3*(x^2+y^2)+2*(x^2+y^2)*x < 0 := by linarith

theorem cycle_not_obstructed :
    let x : ℝ := -1/2
    let yy : ℝ := 3/4
    1 < (3-2*x)*(x^2+yy) ∧ 1-3*(x^2+yy)+2*(x^3-3*x*yy)=0 := by
  norm_num

theorem clone_three (p : ℝ) (N : ℕ) :
    ((p^N)^N)^N=p^(N^3) := by
  rw [← pow_mul, ← pow_mul]
  congr 1
  ring

theorem reference {A : Type*} [AddCommGroup A] {uv vw wu uw : A}
    (h : uv+vw+wu=0) (he : wu= -uw) : uv=uw-vw := by
  rw [he, ← sub_eq_add_neg, sub_eq_zero] at h
  rw [← h]
  abel

theorem phase_variance (habc : a+b+c=1) :
    (a-1/3)^2+(b-1/3)^2+(c-1/3)^2 =
        2/3*((a-(b+c)/2)^2+3/4*(b-c)^2) := by
  linear_combination (a+b+c-1)/3 * habc

theorem uniform_thirds (hs : a+b+c=1) (hr : 2*a=b+c) (hi : b=c) :
    a=1/3 ∧ b=1/3 ∧ c=1/3 := by
  refine ⟨?_, ?_, ?_⟩ <;> linarith

theorem two_anchors {A : Type*} [AddCommGroup A] {ab cd ab' cd' bc' da' b'c d'a : A}
    (h : ab+cd'=bc'+da') (j : ab'+cd=b'c+d'a) :
    ab+cd=(da'-cd')+bc'+(b'c-ab')+d'a := by
  have he : ab=bc'+da'-cd' := eq_sub_of_add_eq h
  have hf : cd=b'c+d'a-ab' := eq_sub_of_add_eq (by rw [add_comm cd ab', j])
  rw [he, hf]
  abel

theorem conditional_error {ι : Type*} (S : Finset ι) (p e : ι → ℝ)
    (hp : ∀ i ∈ S, 0 ≤ p i) :
    |∑ i ∈ S, p i * e i| ≤ ∑ i ∈ S, p i * |e i| := by
  refine (Finset.abs_sum_le_sum_abs _ _).trans_eq (Finset.sum_congr rfl ?_)
  intro i hi
  rw [abs_mul, abs_of_nonneg (hp i hi)]

/- TRI7–12. Polynomial insertions and equal subspace dimensions. -/

theorem geometric_projection (x : ℝ) (N : ℕ) :
    1-x*(∑ j ∈ Finset.range N, (1-x)^j)=(1-x)^N := by
  induction N with
  | zero => simp
  | succ N ih =>
    rw [Finset.sum_range_succ, pow_succ]
    linear_combination ih

theorem geometric_inverse (x : ℝ) (N : ℕ) :
    1-x^2*(∑ j ∈ Finset.range N, ((j:ℝ)+1)*(1-x)^j) =
      (1-x)^N*(1+(N:ℝ)*x) := by
  induction N with
  | zero => simp
  | succ N ih =>
    rw [Finset.sum_range_succ, pow_succ (1-x) N, Nat.cast_succ]
    linear_combination ih

theorem split_root :
    1+4*v^2-4*v=4*(v-1/2)^2 := by ring

theorem trace_twins {R : Type*} [CommRing R] [IsDomain R] {a b c ω : R}
    (hw : ω ≠ ω^2) (hu : 1+ω+ω^2=0)
    (h : a+ω*b+ω^2*c=0) (h' : a+ω^2*b+ω*c=0) : a=b ∧ b=c := by
  have he : (ω-ω^2)*(b-c)=0 := by linear_combination h-h'
  have hbc := (mul_eq_zero.mp he).resolve_left (sub_ne_zero.mpr hw)
  have hb : b=c := sub_eq_zero.mp hbc
  rw [← hb] at h
  refine ⟨?_, hb⟩
  linear_combination h-b*hu

theorem rank_triples {a b c m : ℕ} (he : a=b) (hc : b=c)
    (hm : m=a+b+c) (hn : 0 < m) : m=3*a ∧ 1 ≤ a := by omega

theorem clock_on_cyclic_basis {R : Type*} [CommRing R] {ω : R}
    (h : ω^3=1) (x y z : R) :
    (z, ω*x, ω^2*y)=(ω*(ω^2*z), ω*x, ω*(ω*y)) := by
  have hw : ω*(ω^2*z)=z := by
    calc
      _ = ω^3*z := by ring
      _ = z := by rw [h, one_mul]
  rw [hw, sq, mul_assoc]

/- TRI13–22. Exponential budgets and relative compression. -/

theorem half_kernel {ι : Type*} (S : Finset ι) (D K U : ι → ℝ)
    (hd : ∀ i ∈ S, 0 ≤ D i) (hk : ∀ i ∈ S, D i ≤ K i) :
    (∑ i ∈ S, D i*U i)^2 ≤ (∑ i ∈ S, D i*K i)*(∑ i ∈ S, (U i)^2) := by
  refine (Finset.sum_mul_sq_le_sq_mul_sq S D U).trans ?_
  apply mul_le_mul_of_nonneg_right _ (Finset.sum_nonneg fun _ _ => sq_nonneg _)
  refine Finset.sum_le_sum fun i hi => ?_
  rw [sq]
  exact mul_le_mul_of_nonneg_left (hk i hi) (hd i hi)

theorem half_step (h : s < t) (he : t-s < 2-2*b) :
    t+b-(s-b) < 2 ∧ s-b < t+(1-b) := by
  constructor <;> linarith

theorem inverse_interfaces {R : Type*} [Ring R] (A B U V : R) (h : U*U=V) :
    (U*A*U)*(U*B*U)=U*(A*V*B)*U := by
  rw [← h]
  simp only [mul_assoc]

theorem mixed_defect {R : Type*} [Ring R] (A B : R) (h : A+B=1) :
    A*A-A= -(A*B) := by
  calc
    _ = A*A-A*(A+B) := by rw [h, mul_one]
    _ = _ := by noncomm_ring

theorem filter_rates (hb : 0 < b) (hc : 200*b < c) (hk : 200*b < k) :
    40*b < c/2-12*b ∧ 40*b < k-10*b ∧ 20*b < c/2-6*b := by
  refine ⟨?_, ?_, ?_⟩ <;> linarith

theorem near_endpoints :
    min |x| |1-x| ≤ 2*|x^2-x| := by
  have ha := abs_nonneg x
  have hb := abs_nonneg (1-x)
  have hc := abs_add_le x (1-x)
  rw [add_sub_cancel, abs_one] at hc
  have he : |x^2-x|=|x| * |1-x| := by
    rw [← abs_mul, show x*(1-x)= -(x^2-x) by ring, abs_neg]
  rw [he]
  rcases le_total |x| |1-x| with h | h
  · rw [min_eq_left h]
    nlinarith [mul_le_mul_of_nonneg_left (show 1 ≤ 2*|1-x| by linarith) ha]
  · rw [min_eq_right h]
    nlinarith [mul_le_mul_of_nonneg_right (show 1 ≤ 2*|x| by linarith) hb]

theorem reflection_average (hp : 0 < n) (h : 0 ≤ a/n-(n-1)/n*b) :
    (n-1)*b ≤ a := by
  have ht := mul_le_mul_of_nonneg_right (sub_nonneg.mp h) hp.le
  field_simp at ht
  exact ht

theorem zero_rp_cost (hb : 0 ≤ b) (h : ∀ n : ℕ, ((n:ℝ)-1)*b ≤ a) :
    b=0 := by
  by_contra hn
  have hp : 0 < b := lt_of_le_of_ne hb (Ne.symm hn)
  obtain ⟨N, hN⟩ := exists_nat_gt (a/b+1)
  have hf : a < ((N:ℝ)-1)*b := (div_lt_iff₀ hp).mp (by linarith)
  exact (h N).not_gt hf

theorem room (hd : 0 < d) (he : d < e/3) (hs : 4+2*d < s) :
    4+2*d < 4+e ∧ 2+d < s/2 := by
  constructor <;> linarith

theorem each_colour_loses_one {m r n : ℕ} (hr : 0 < r) (ht : n+r ≤ m) :
    n ≤ m-r ∧ n < m := by omega

/- TRI23–26. Arbitrary finite character sums, including collisions. -/

theorem character_recurrence {R ι : Type*} [CommRing R] (J : Finset ℕ)
    (S : Finset ι) (c u w : ι → R) (p : ℕ → R)
    (hr : ∀ i ∈ S, (∑ j ∈ J, p j * w i ^ j) = 0) :
    (∑ j ∈ J, p j * (∑ i ∈ S, c i * u i * w i ^ j)) = 0 := by
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_eq_zero
  intro i hi
  calc
    _ = c i * u i * (∑ j ∈ J, p j * w i ^ j) := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      ring
    _ = 0 := by rw [hr i hi, mul_zero]

theorem jump_budget {N : ℕ} (p F : ℕ → ℝ)
    (hm : p N = 1) (he : 0 ≤ e)
    (hp : (∑ j ∈ Finset.range N, |p j|) ≤ r)
    (hf : ∀ j ∈ Finset.range N, |F j| ≤ e)
    (hz : (∑ j ∈ Finset.range (N+1), p j * F j)=0) :
    |F N| ≤ r*e := by
  rw [Finset.sum_range_succ, hm, one_mul] at hz
  have heq : F N= -(∑ j ∈ Finset.range N, p j * F j) := by linarith
  rw [heq, abs_neg]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  refine le_trans ?_ (mul_le_mul_of_nonneg_right hp he)
  rw [Finset.sum_mul]
  refine Finset.sum_le_sum fun i hi => ?_
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (hf i hi) (abs_nonneg _)

theorem hs_tail {ι : Type*} (S : Finset ι) (f : ι → ℝ)
    (hp : ∀ i ∈ S, 0 ≤ f i) (hu : ∀ i ∈ S, f i ≤ a)
    (ha : 0 ≤ a) (hs : (∑ i ∈ S, f i) ≤ b) :
    (∑ i ∈ S, (f i)^2) ≤ a*b := by
  refine le_trans ?_ (mul_le_mul_of_nonneg_left hs ha)
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun i hi => ?_
  rw [sq]
  exact mul_le_mul_of_nonneg_right (hu i hi) (hp i hi)

/- TRI27–33. Spectral tails, binomial propagation and endpoint count. -/

theorem nonzero_mean {ι : Type*} (S : Finset ι) (F : ι → ℝ) (i : ι)
    (hi : i ∈ S) (hf : F i ≠ 0) :
    0 < ∑ j ∈ S, F j^2 := by
  exact lt_of_lt_of_le (sq_pos_of_ne_zero hf) (Finset.single_le_sum (f := fun j => F j^2)
    (fun j _ => sq_nonneg _) hi)

theorem fourier_pair :
    2*|x*y| ≤ x^2+y^2 := by
  rw [abs_mul]
  nlinarith [sq_nonneg (|x|-|y|), sq_abs x, sq_abs y]

theorem strict_margin (ha : 0 < h) (hl : 2*(a+1)/h < l) :
    a-h*l/2 < -1 := by
  linarith [(div_lt_iff₀ ha).mp hl]

theorem folded_endpoint (h : |z| ≤ |x| + |y|) (hp : m < |z|) :
    m/2 < |x| ∨ m/2 < |y| := by
  by_contra! hn
  linarith [hn.1, hn.2]

theorem split_pairs {ι : Type*} (S : Finset ι) (A : ι → ι → ℝ)
    (R : ι → ℝ) (hn : ∀ i ∈ S, ∀ j ∈ S, 0 ≤ A i j)
    (hr : ∀ i ∈ S, (∑ j ∈ S, A i j) ≤ R i)
    (hc : ∀ i ∈ S, (∑ j ∈ S, A j i) ≤ R i)
    (P : ι → Prop) [DecidablePred P]
    (hf : ∀ i ∈ S, ∀ j ∈ S, A i j ≠ 0 → P i ∨ P j) :
    (∑ i ∈ S, ∑ j ∈ S, A i j) ≤ 2 * (∑ i ∈ S, if P i then R i else 0) := by
  have ht : ∀ i ∈ S, ∀ j ∈ S, A i j ≤
      (if P i then A i j else 0) + (if P j then A i j else 0) := by
    intro i hi j hj
    by_cases ha : A i j=0
    · simp [ha]
    rcases hf i hi j hj ha with h | h
    · rw [if_pos h]
      exact le_add_of_nonneg_right (by split <;> first | exact hn i hi j hj | exact le_rfl)
    · rw [if_pos h]
      exact le_add_of_nonneg_left (by split <;> first | exact hn i hi j hj | exact le_rfl)
  refine le_trans (Finset.sum_le_sum fun i hi => Finset.sum_le_sum (ht i hi)) ?_
  simp only [Finset.sum_add_distrib]
  rw [two_mul, Finset.sum_comm (f := fun i j => if P j then A i j else 0)]
  apply add_le_add
  · apply Finset.sum_le_sum
    intro i hi
    by_cases h : P i
    · simpa [h] using hr i hi
    · simp [h]
  · apply Finset.sum_le_sum
    intro i hi
    by_cases h : P i
    · simpa [h] using hc i hi
    · simp [h]

theorem eight_rows {ι : Type*} (S : Finset ι) (F : ι → ℝ) (hS : S.card=8)
    (hc : ∀ i ∈ S, F i ≤ 2*n) :
    (∑ i ∈ S, F i) ≤ 16*n := by
  calc
    _ ≤ ∑ _i ∈ S, 2*n := Finset.sum_le_sum hc
    _ = _ := by rw [Finset.sum_const, hS, nsmul_eq_mul]; norm_num; ring

theorem low_binomial (N : ℕ) :
    (4:ℝ)^N*(1/8:ℝ)^N=(1/2:ℝ)^N := by
  rw [← mul_pow]
  norm_num

theorem shift_right (ha : 0 < a) (hw : b-a < w) (hn : 0 < n)
    (hj : n ≤ j) : b < w+j*a/n := by
  have he : a ≤ j*a/n := (le_div_iff₀ hn).mpr (by
    linarith [mul_le_mul_of_nonneg_right hj ha.le])
  linarith

theorem shift_step (hm : 0 ≤ m) (ha : 0 < a) (ht : 0 < t)
    (hb : a < s/(8*(m+1))) (hn : s*t ≤ n) :
    8*(m*t*a) < n := by
  have hs := (lt_div_iff₀ (show 0 < 8*(m+1) by positivity)).mp hb
  nlinarith [mul_lt_mul_of_pos_right hs ht, mul_pos ha ht]

theorem coefficient_amplification {ι : Type*} (S : Finset ι) (p F : ι → ℝ)
    (hp : (∑ i ∈ S, |p i|) ≤ a) (he : 0 ≤ e)
    (hf : ∀ i ∈ S, |F i| ≤ e)
    (hw : |w-∑ i ∈ S, p i*F i| ≤ b) :
    |w| ≤ b + a*e := by
  have hg : |∑ i ∈ S, p i*F i| ≤ a*e := by
    refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
    refine le_trans ?_ (mul_le_mul_of_nonneg_right hp he)
    rw [Finset.sum_mul]
    apply Finset.sum_le_sum
    intro i hi
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_left (hf i hi) (abs_nonneg _)
  have h := abs_add_le (w-∑ i ∈ S, p i*F i) (∑ i ∈ S, p i*F i)
  rw [sub_add_cancel] at h
  exact h.trans (add_le_add hw hg)

theorem finite_cone (hv : 0 ≤ v) (ht : 0 < t) (he : e ≤ l*t)
    (hp : |p| ≤ v*(e+t)) (hm : 2*v*(l+1) ≤ m) : |p| ≤ m*t/2 := by
  linarith [mul_le_mul_of_nonneg_left he hv, mul_le_mul_of_nonneg_right hm ht.le]

/- TRI34–37. Cutoff before dyadic summation. -/

theorem shifted_window (hf : |f| ≤ r) (hx : r+2*t ≤ |x|) :
    2*t ≤ |x+f| := by
  have h := abs_add_le (x+f) (-f)
  rw [add_neg_cancel_right, abs_neg] at h
  linarith

theorem repeated_decay (hp : |p| ≤ (1:ℝ)/2) (N : ℕ) :
    |p^N| ≤ ((1:ℝ)/2)^N := by
  rw [abs_pow]
  exact pow_le_pow_left₀ (abs_nonneg _) hp N

theorem dyadic_sum (N : ℕ) :
    (∑ i ∈ Finset.range N, (2:ℝ)^i)=(2:ℝ)^N-1 := by
  induction N with
  | zero => simp
  | succ N ih =>
    rw [Finset.sum_range_succ, ih, pow_succ]
    ring

theorem dyadic_subset (S : Finset ℕ) (N : ℕ) (hs : S ⊆ Finset.range (N+1))
    (h : (2:ℝ)^N ≤ x) : (∑ i ∈ S, (2:ℝ)^i) ≤ 2*x := by
  have hf : (∑ i ∈ S, (2:ℝ)^i) ≤ ∑ i ∈ Finset.range (N+1), (2:ℝ)^i :=
    Finset.sum_le_sum_of_subset_of_nonneg hs (fun _ _ _ => by positivity)
  rw [dyadic_sum, pow_succ] at hf
  linarith

theorem layer_budget (hq : 1 ≤ q) (hl : q ≤ x) (hh : x ≤ 2*q) :
    1/(5*q) ≤ q/(1+x^2) := by
  have hp : 0 < q := by linarith
  apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
  nlinarith [mul_nonneg (show 0 ≤ 2*q-x by linarith) (show 0 ≤ 2*q+x by linarith)]

theorem remove_length (ht : 0 < t) (hr : 0 ≤ r) (hs : t/(1+r+2*t) ≤ 1/4) :
    t/(1+r) ≤ 2*(t/(1+r+2*t)) := by
  have h : t ≤ (1/4)*(1+r+2*t) := (div_le_iff₀ (by positivity)).mp hs
  rw [← mul_div_assoc]
  apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
  nlinarith [mul_le_mul_of_nonneg_left h ht.le]

/- TRI38–43. Propagating a constraint through an operator corner. -/

theorem corner_block {R : Type*} [Ring R] (P Q W : R)
    (h : (Q-P)*W*P=0) : Q*W*P=P*W*P := by
  rw [sub_mul, sub_mul] at h
  exact sub_eq_zero.mp h

theorem corner_orthogonal {R : Type*} [Ring R] (P Q D W : R)
    (h : (Q-P)*W*P=0) (he : D*Q=D) (hp : D*P=0) : D*W*P=0 := by
  have hh := congrArg (fun A => D*A) (corner_block P Q W h)
  simp only [← mul_assoc, he, hp, zero_mul] at hh
  exact hh

theorem gram_extension {ι κ τ : Type} (S : Finset ι) (X : Finset κ) (Y : Finset τ)
    (u : ι → κ → ℝ) (v : ι → τ → ℝ) (z : ι → ℝ)
    (h : ∀ i ∈ S, ∀ j ∈ S, (∑ k ∈ X, u i k * u j k) =
      ∑ k ∈ Y, v i k * v j k) :
    (∑ k ∈ X, (∑ i ∈ S, z i*u i k)^2) =
      ∑ k ∈ Y, (∑ i ∈ S, z i*v i k)^2 := by
  have expand {α : Type} (A : Finset α) (w : ι → α → ℝ) :
      (∑ k ∈ A, (∑ i ∈ S, z i*w i k)^2) =
         ∑ i ∈ S, ∑ j ∈ S, z i*z j*(∑ k ∈ A, w i k*w j k) := by
    simp only [sq, Finset.sum_mul, Finset.mul_sum]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
  rw [expand X u, expand Y v]
  refine Finset.sum_congr rfl fun i hi => Finset.sum_congr rfl fun j hj => ?_
  rw [h i hi j hj]

theorem triples_or_zero {n r : ℕ} (hd : 3*r ≤ n) (hs : n < 3) : r=0 := by omega

theorem heat_bill {ι : Type*} (S : Finset ι) (x w d : ι → ℝ) (hb : 0 ≤ b)
    (hx : ∀ i ∈ S, 0 ≤ x i) (hw : ∀ i ∈ S, w i ≤ 1)
    (hd : ∀ i ∈ S, 0 ≤ d i) (hn : ∀ i ∈ S, w i ≠ 0 → b ≤ d i) :
    b * (∑ i ∈ S, x i * w i) ≤ ∑ i ∈ S, x i * d i := by
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun i hi => ?_
  rw [mul_left_comm]
  refine mul_le_mul_of_nonneg_left ?_ (hx i hi)
  by_cases h : w i=0
  · rw [h, mul_zero]
    exact hd i hi
  exact le_trans (mul_le_of_le_one_right hb (hw i hi)) (hn i hi h)

/- TRI44–48. One reference, independent arms and peeling a strip. -/

theorem weighted_pair {ι : Type*} (S : Finset ι) (x y : ι → ℝ) :
    (∑ i ∈ S, ∑ j ∈ S, (x i*x j + y i*y j)) =
        (∑ i ∈ S, x i)^2 + (∑ i ∈ S, y i)^2 := by
  simp only [sq, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.sum_mul]

theorem weighted_imaginary {ι : Type*} (S : Finset ι) (x y : ι → ℝ) :
    (∑ i ∈ S, ∑ j ∈ S, (x i*y j - y i*x j)) = 0 := by
  simp only [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.sum_mul]
  ring

theorem null_pair (h : x^2 + y^2 ≤ (0:ℝ) * b) : x=0 ∧ y=0 := by
  constructor <;> nlinarith [sq_nonneg x, sq_nonneg y]

theorem strip_cut (h : u+v<2) (ht : u<t) :
    ∃ r : ℝ, u<r ∧ r<t ∧ r-2< -v := by
  let a := min t (2-v)
  have ha : u<a := lt_min ht (by linarith)
  have hb : a ≤ t := min_le_left _ _
  have hc : a ≤ 2-v := min_le_right _ _
  exact ⟨(u+a)/2, by linarith, by linarith, by linarith⟩

theorem multiplicities (h0 : a+b+c=x+y+z) (h1 : b+2*c=y+2*z)
    (h2 : b+4*c=y+4*z) : a=x ∧ b=y ∧ c=z := by
  refine ⟨?_, ?_, ?_⟩ <;> linarith

/- TRI49–53. Closed-arm recursion and product decompositions. -/

theorem contact_step (ht : 0 ≤ t) (hu : t ≤ 1) (he : e ≤ t^2)
    (hb : b ≤ 3*t^2) (hc : (x-e)^2 ≤ b+e) :
    x ≤ 3*t := by
  have hh : e ≤ t := by nlinarith
  nlinarith [sq_nonneg (x-e-2*t)]

theorem contact_final (ht : 0 ≤ t) (hu : t ≤ 1) (he : e ≤ t^2)
    (hb : b ≤ 3*t^2) (hc : (x-e)^2 ≤ b+2*e) :
    x ≤ 4*t := by
  have hh : e ≤ t := by nlinarith
  nlinarith [sq_nonneg (x-e-3*t)]

theorem midpoint (hs : 0 ≤ s) (he : 2*u+s ≤ 2) :
    2*u ≤ 2-s ∧ u ≤ 1 := by
  constructor <;> linarith

theorem contact_cuts (hd : 1 < d) (hs : s < 2-2/d) :
    d*s/(d-1)<2 := by
  apply (div_lt_iff₀ (by linarith : 0 < d-1)).mpr
  have h : 2/d<2-s := by linarith
  linarith [(div_lt_iff₀ (show 0 < d by linarith)).mp h]

theorem coefficient_bill {ι : Type*} (S : Finset ι) (z f : ι → ℝ)
    (h : ∀ i ∈ S, |f i| ≤ e) (hr : r ≤ |∑ i ∈ S, z i*f i|) :
    r ≤ (∑ i ∈ S, |z i|)*e := by
  refine hr.trans ((Finset.abs_sum_le_sum_abs _ _).trans ?_)
  rw [Finset.sum_mul]
  refine Finset.sum_le_sum fun i hi => ?_
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (h i hi) (abs_nonneg _)

theorem determinant_coeff (h : 0 < |d|) (hb : |a| ≤ 2*|d|) :
    |a/d| ≤ 2 := by
  rw [abs_div]
  exact (div_le_iff₀ h).mpr hb

/- TRI54–56. Contraction count and Bernstein approximation. -/

theorem crossing_count (d : ℕ) (hd : 0 < d) (n : ℕ) :
    (d:ℝ)^(n+1)*(1/(d:ℝ))=(d:ℝ)^n := by
  have h : (d:ℝ) ≠ 0 := by positivity
  rw [pow_succ, mul_assoc, mul_one_div_cancel h, mul_one]

theorem binomial_variance :
    4*x*(1-x) ≤ 1 := by nlinarith [sq_nonneg (2*x-1)]

theorem coefficient_cube (p N : ℕ) :
    ((∑ j ∈ Finset.range (N+1), (Nat.choose N j:ℝ))^p)=2^(N*p) := by
  have h := add_pow (1:ℝ) 1 N
  simp only [one_pow, one_mul, show (1:ℝ)+1=2 by norm_num] at h
  rw [← h, pow_mul]

theorem weighted_deviation {ι : Type*} (S : Finset ι) (P D : ι → ℝ)
    (hp : ∀ i ∈ S, 0 ≤ P i) (hs : ∑ i ∈ S, P i=1) :
    (∑ i ∈ S, P i * |D i|)^2 ≤ ∑ i ∈ S, P i * (D i)^2 := by
  let m := ∑ i ∈ S, P i * |D i|
  have he : ∀ i ∈ S, 2*m*(P i * |D i|) ≤ P i * (D i)^2 + m^2 * P i := by
    intro i hi
    have ht := mul_nonneg (hp i hi) (sq_nonneg (|D i|-m))
    rw [sub_sq, sq_abs] at ht
    linarith
  have ht := Finset.sum_le_sum he
  rw [← Finset.mul_sum, Finset.sum_add_distrib, ← Finset.mul_sum, hs] at ht
  change m^2 ≤ _
  change 2*m*m ≤ _ at ht
  linarith

end Triads251

#print axioms Triads251.transitive_obstruction
#print axioms Triads251.cycle_not_obstructed
#print axioms Triads251.clone_three
#print axioms Triads251.reference
#print axioms Triads251.phase_variance
#print axioms Triads251.uniform_thirds
#print axioms Triads251.two_anchors
#print axioms Triads251.conditional_error
#print axioms Triads251.geometric_projection
#print axioms Triads251.geometric_inverse
#print axioms Triads251.split_root
#print axioms Triads251.trace_twins
#print axioms Triads251.rank_triples
#print axioms Triads251.clock_on_cyclic_basis
#print axioms Triads251.half_kernel
#print axioms Triads251.half_step
#print axioms Triads251.inverse_interfaces
#print axioms Triads251.mixed_defect
#print axioms Triads251.filter_rates
#print axioms Triads251.near_endpoints
#print axioms Triads251.reflection_average
#print axioms Triads251.zero_rp_cost
#print axioms Triads251.room
#print axioms Triads251.each_colour_loses_one
#print axioms Triads251.character_recurrence
#print axioms Triads251.jump_budget
#print axioms Triads251.hs_tail
#print axioms Triads251.nonzero_mean
#print axioms Triads251.fourier_pair
#print axioms Triads251.strict_margin
#print axioms Triads251.folded_endpoint
#print axioms Triads251.split_pairs
#print axioms Triads251.eight_rows
#print axioms Triads251.low_binomial
#print axioms Triads251.shift_right
#print axioms Triads251.shift_step
#print axioms Triads251.coefficient_amplification
#print axioms Triads251.finite_cone
#print axioms Triads251.shifted_window
#print axioms Triads251.repeated_decay
#print axioms Triads251.dyadic_sum
#print axioms Triads251.dyadic_subset
#print axioms Triads251.layer_budget
#print axioms Triads251.remove_length
#print axioms Triads251.corner_block
#print axioms Triads251.corner_orthogonal
#print axioms Triads251.gram_extension
#print axioms Triads251.triples_or_zero
#print axioms Triads251.heat_bill
#print axioms Triads251.weighted_pair
#print axioms Triads251.weighted_imaginary
#print axioms Triads251.null_pair
#print axioms Triads251.strip_cut
#print axioms Triads251.multiplicities
#print axioms Triads251.contact_step
#print axioms Triads251.contact_final
#print axioms Triads251.midpoint
#print axioms Triads251.contact_cuts
#print axioms Triads251.coefficient_bill
#print axioms Triads251.determinant_coeff
#print axioms Triads251.crossing_count
#print axioms Triads251.binomial_variance
#print axioms Triads251.coefficient_cube
#print axioms Triads251.weighted_deviation
