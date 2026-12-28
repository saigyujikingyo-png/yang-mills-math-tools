import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Data.Fintype.Pigeonhole
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.Archimedean.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite calculations for SHR. All spectral and limiting arguments are in README.md. -/
noncomputable section
namespace Shear252

variable {a b c d g h j k l m n p q r s t u v w x y z : ℝ}

/- SHR3–8. Widths, Cauchy bounds and diagonal seams. -/

theorem time_gap (hs : 4 ≤ s) (hb : b < 1) : 0 < s/2-2*b := by linarith

theorem space_gap (hs : 4 ≤ s) (hq : d < 2*q) (hd : 0 ≤ d) :
    2*q < q*s-d := by
  nlinarith [mul_nonneg (show 0 ≤ q by linarith) (sub_nonneg.mpr hs)]

theorem cheb_joint {i j : ℕ} (hi : a ≤ b / 2^i) (hj : a ≤ b / 2^j) :
    a ≤ b / 2^max i j := by
  rcases le_total i j with h | h
  · rwa [max_eq_right h]
  · rwa [max_eq_left h]

theorem shell_size (i : ℕ) : (i+1)^2 = i^2+(2*i+1) := by ring

theorem shell_bound (i j : ℕ) (hs : 1 ≤ s) :
    s^i*s^j/2^(max i j) ≤ (s^2/2)^(max i j) := by
  rw [div_pow, ← pow_mul, ← pow_add]
  apply div_le_div_of_nonneg_right _ (by positivity)
  apply pow_le_pow_right₀ hs
  omega

theorem coordinate_inverse (t x : ℝ) :
    ((t+x)-(x-t))/2=t ∧ ((t+x)+(x-t))/2=x := by
  constructor <;> ring

theorem orientation (s q : ℝ) :
    s*(q*s)-(-s)*(q*s)=2*s*(q*s) := by ring

theorem period_basis (s q : ℝ) :
    q*s-q*s=0 ∧ q*s-q*(-s)=2*(q*s) := by
  constructor <;> ring

theorem copy_alignment (t x q s : ℝ) :
    t+(x+q*s)-q*s=t+x ∧ (x+q*s)-t-q*(-s)=x-t+2*q*s := by
  constructor <;> ring

theorem shift_pair (y z : ℝ) : (y+z)+z=y+2*z ∧ z-(y+z) = -y := by
  constructor <;> ring

theorem pure_horizontal (w : ℝ) : -w+w=0 ∧ -w+2*w=w := by
  constructor <;> ring

theorem shift_margin (hs : 64*(1+b+d)<s) (hb : 0≤b) (hd : 0≤d)
    (hy : |y| ≤ 1) (hz : |z| ≤ 1) : s/8<s/2-2*(b+d)-|y+2*z| := by
  have h : |y+2*z| ≤ 3 := by
    rw [abs_le]
    obtain ⟨hy₁,hy₂⟩ := abs_le.mp hy
    obtain ⟨hz₁,hz₂⟩ := abs_le.mp hz
    constructor <;> linarith
  linarith

theorem diagonal_plain (s q : ℝ) :
    -(q*s)+(16*q)*(s/8/2)=0 ∧ q*s+(16*q)*(s/8/2)=2*(q*s) := by
  constructor <;> ring

theorem gaussian_split (a b : ℝ) (ha : a=1) (hd : d=1) :
    b/2*(a+d+2*c)-2*b= -b*(1-c) := by rw [ha, hd]; ring

/- SHR9. A finite algebraic form of polynomial annihilation. -/

theorem annihilation {ι : Type*} (I : Finset ι) (w c : ι → ℝ) (A : ℕ → ℝ)
    (n : ℕ) (h : ∀ l ∈ Finset.range n, ∑ i ∈ I, c i*(w i)^l = 0) :
    ∑ i ∈ I, c i * (∑ l ∈ Finset.range n, A l * (w i)^l) = 0 := by
  simp_rw [Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_eq_zero
  intro l hl
  simp_rw [mul_left_comm (c _) (A l)]
  rw [← Finset.mul_sum, h l hl, mul_zero]

theorem error_budget {ι : Type*} (I : Finset ι) (c e : ι → ℝ)
    (h : ∀ i ∈ I, |e i| ≤ a) :
    |∑ i ∈ I, c i*e i| ≤ (∑ i ∈ I, |c i|)*a := by
  rw [Finset.sum_mul]
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum ?_)
  intro i hi
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (h i hi) (abs_nonneg _)

theorem disk_angle (h : x^2+y^2 ≤ 1/16) :
    |2*y| ≤ 1-x^2-y^2 := by
  have hy : y^2 ≤ 1/16 := by nlinarith [sq_nonneg x]
  rw [abs_le]
  constructor <;> nlinarith [sq_nonneg (y-1/4), sq_nonneg (y+1/4)]

theorem exponent_step (n : ℕ) : a/2^n/2 = a/2^(n+1) := by
  rw [pow_succ, div_div]


/- SHR10–13. The full binomial filter is a probability, with a linear minorant. -/

def mass (n : ℕ) (v : ℝ) (m : ℕ) : ℝ :=
  v^m*(1-v)^(n-m)*(n.choose m : ℝ)

def filterP (N : ℕ) (v : ℝ) : ℝ :=
  ∑ m ∈ Finset.range (16*N+1), if N ≤ m then mass (16*N) v m else 0

theorem sum_mass (n : ℕ) (v : ℝ) :
    ∑ m ∈ Finset.range (n+1), mass n v m = 1 := by
  unfold mass
  rw [← add_pow, show v+(1-v)=1 by ring, one_pow]

theorem mass_nonnegative (n m : ℕ) (hv : 0 ≤ v) (hv₁ : v ≤ 1) :
    0 ≤ mass n v m := by
  have h : 0 ≤ 1-v := sub_nonneg.mpr hv₁
  unfold mass
  positivity

theorem mass_recurrence (n m : ℕ) (v : ℝ) :
    (↑(m+1 : ℕ) : ℝ)*mass (n+1) v (m+1) = ↑(n+1 : ℕ)*v*mass n v m := by
  have h : ((n:ℝ)+1)*(n.choose m:ℝ)=((n+1).choose (m+1):ℝ)*((m:ℝ)+1) := by
    exact_mod_cast Nat.add_one_mul_choose_eq n m
  simp only [mass, Nat.succ_sub_succ, Nat.cast_add, Nat.cast_one, pow_succ]
  linear_combination -v^m*v*(1-v)^(n-m) * h

theorem first_moment (n : ℕ) (v : ℝ) :
    ∑ m ∈ Finset.range (n+1), (m:ℝ)*mass n v m = (n:ℝ)*v := by
  cases n with
  | zero => simp
  | succ n =>
    rw [Finset.sum_range_succ']
    simp only [Nat.cast_zero, zero_mul, add_zero, mass_recurrence]
    rw [← Finset.mul_sum, sum_mass, mul_one]

theorem filter_nonnegative (N : ℕ) (hv : 0 ≤ v) (hv₁ : v ≤ 1) : 0 ≤ filterP N v := by
  apply Finset.sum_nonneg
  intro m _
  split
  · exact mass_nonnegative _ _ hv hv₁
  · exact le_rfl

theorem filter_bounded (N : ℕ) (hv : 0 ≤ v) (hv₁ : v ≤ 1) : filterP N v ≤ 1 := by
  refine le_trans ?_ (sum_mass (16*N) v).le
  apply Finset.sum_le_sum
  intro m _
  split
  · exact le_rfl
  · exact mass_nonnegative _ _ hv hv₁

theorem filter_pointwise (N m : ℕ) (hm : m ≤ 16*N) (hw : 0 ≤ w) :
    (m : ℝ)*w ≤ (N : ℝ)*w+(↑(16*N : ℕ) : ℝ)*(if N ≤ m then w else 0) := by
  split
  · have h : (m:ℝ) ≤ (↑(16*N : ℕ) : ℝ) := by exact_mod_cast hm
    exact (mul_le_mul_of_nonneg_right h hw).trans (le_add_of_nonneg_left (by positivity))
  · rename_i h
    have hl : (m:ℝ) ≤ N := by exact_mod_cast le_of_not_ge h
    rw [mul_zero, add_zero]
    exact mul_le_mul_of_nonneg_right hl hw

theorem filter_minorant (N : ℕ) (hN : 0 < N) (hv : 0 ≤ v) (hv₁ : v ≤ 1) :
    v-1/16 ≤ filterP N v := by
  have h : (↑(16*N : ℕ) : ℝ)*v ≤ (N : ℝ)*1+↑(16*N : ℕ)*filterP N v := by
    rw [← first_moment, ← sum_mass (16*N) v]
    unfold filterP
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_le_sum
    intro m hm
    exact filter_pointwise N m (Nat.le_of_lt_succ (Finset.mem_range.mp hm))
      (mass_nonnegative _ _ hv hv₁)
  push_cast at h
  apply le_of_mul_le_mul_left _ (show 0 < (N:ℝ) by positivity)
  linarith

theorem laurent_v {R : Type*} [CommRing R] (z : R) :
    2*z-z^2-1= -(z-1)^2 ∧ 2*z+z^2+1=(z+1)^2 := by
  constructor <;> ring

theorem geometric_telescope {R : Type*} [CommRing R] (z : R) (n : ℕ) :
    (∑ l ∈ Finset.range n, z^(l+1))*(1-z)=z-z^(n+1) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, add_mul, ih, pow_succ _ (n+1)]
    ring


theorem geometric_budget (hJ : 0 < j) (hP : 0 < p) (hN : 0 < n)
    (hK : 0 < k)
    (hj : k*d ≤ 32*n*j) (hp : 64*c*n ≤ d*p) :
    c*k/(j*p) ≤ 1/2 := by
  rw [div_le_iff₀ (by positivity)]
  have hh := mul_le_mul_of_nonneg_right hj hP.le
  have hl := mul_le_mul_of_nonneg_left hp hK.le
  apply le_of_mul_le_mul_left _ hN
  linarith

theorem filter_average (N J : ℕ) (hN : 0 < N) (x : ℕ → ℝ)
    (hx : ∀ i ∈ Finset.range J, 0 ≤ x i ∧ x i ≤ 1)
    (hcos : ∑ i ∈ Finset.range J, (1-2*x i) ≤ (J:ℝ)/2) :
    3/16*(J:ℝ) ≤ ∑ i ∈ Finset.range J, filterP N (x i) := by
  have h := Finset.sum_le_sum (s := Finset.range J)
    (fun i hi => filter_minorant N hN (hx i hi).1 (hx i hi).2)
  simp only [Finset.sum_sub_distrib, ← Finset.mul_sum, Finset.sum_const, Finset.card_range,
    nsmul_eq_mul, mul_one] at hcos h
  linarith

theorem positive_tail {ι : Type*} (I : Finset ι) (w b : ι → ℝ) (P : ι → Prop)
    [DecidablePred P] (hw : ∀ i ∈ I, 0 ≤ w i) (hb : ∀ i ∈ I, 0 ≤ b i)
    (hP : ∀ i ∈ I, P i → 3/16 ≤ b i) :
    (∑ i ∈ I, if P i then w i else 0) ≤ 16/3 * (∑ i ∈ I, w i*b i) := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  split
  · rename_i hp
    linarith [mul_le_mul_of_nonneg_left (hP i hi hp) (hw i hi)]
  · exact mul_nonneg (by norm_num) (mul_nonneg (hw i hi) (hb i hi))

/- SHR14–17. Interpolation of horizontal gaps by positive spectral powers. -/

theorem gap_residue (j l : ℕ) (hl : j < l) (hv : 0 ≤ v) (hv₁ : v ≤ 1) :
    (1-v)^l ≤ (1-v)^(j+1) := by
  exact pow_le_pow_of_le_one (sub_nonneg.mpr hv₁) (by linarith) hl

theorem residual_mass {ι : Type*} (I : Finset ι) (d p : ι → ℝ)
    (hd : ∀ i ∈ I, 0 ≤ d i) (hs : ∑ i ∈ I, d i ≤ 1) (ha : 0 ≤ a)
    (hp : ∀ i ∈ I, p i ≤ a) :
    ∑ i ∈ I, d i*p i ≤ a := by
  calc
    _ ≤ ∑ i ∈ I, d i*a := Finset.sum_le_sum fun i hi =>
        mul_le_mul_of_nonneg_left (hp i hi) (hd i hi)
    _ ≤ a := by rw [← Finset.sum_mul]; exact mul_le_of_le_one_left ha hs

theorem truncation_sandwich (h : 0 ≤ x) (hp : x ≤ y) (hb : y ≤ 1) (ht : y-x ≤ a)
    (hv : 0 ≤ v) (hv₁ : v ≤ 1) (m : ℕ) :
    0 ≤ v^m*x ∧ v^m*y ≤ 1 ∧ 0 ≤ v^m*y-v^m*x ∧ v^m*y-v^m*x ≤ v^m*a := by
  refine ⟨by positivity, mul_le_one₀ (pow_le_one₀ hv hv₁) (h.trans hp) hb, ?_, ?_⟩
  · exact sub_nonneg.mpr (mul_le_mul_of_nonneg_left hp (by positivity))
  · rw [← mul_sub]
    exact mul_le_mul_of_nonneg_left ht (by positivity)

theorem squared_l1 (hx : 0 ≤ x) (hy : 0 ≤ y) (hx₁ : x ≤ 1+a) (hy₁ : y ≤ 1+a) :
    x*y ≤ (1+a)^2 := by
  rw [sq]
  exact mul_le_mul hx₁ hy₁ hy (hx.trans hx₁)

theorem two_replacements {R : Type*} [Ring R] (u a b a' b' v : R) :
    u*a*v*b-u*a'*v*b'=u*(a-a')*v*b+u*a'*v*(b-b') := by
  noncomm_ring

theorem max_ratio (hm : 1 ≤ m) (hT : m-1 ≤ t) (ht : 0 < t)
    (hx : 0 < x) (hj : x*t ≤ j) : (m-1)/(m+j) ≤ 1/x := by
  have h : 0 < j := lt_of_lt_of_le (by positivity) hj
  rw [div_le_div_iff₀ (by linarith : 0 < m+j) hx]
  nlinarith [mul_le_mul_of_nonneg_left hT hx.le]

theorem aligned_cost (h₁ : 0 ≤ a) (h₂ : 0 ≤ b)
    (h₃ : c ≤ j) (h₄ : d ≤ j) (hm : t=2*l+4*(m+a)+4*(n+b)) :
    l/4+m+c+(l/4+n+d) ≤ t/4+2*j := by linarith

theorem threshold_roundup (ht : 1 ≤ t) (ha : 0 ≤ a) (hn : n ≤ c*t+1) :
    a*n ≤ (a*(1+c))*t := by
  nlinarith [mul_le_mul_of_nonneg_left hn ha, mul_le_mul_of_nonneg_left ht ha]

/- SHR18–19. Polarization and the variance within one group. -/

theorem cross_tail (a b : ℝ) : 2*|a*b| ≤ a^2+b^2 := by
  rw [abs_mul]
  nlinarith [sq_nonneg (|a|-|b|), sq_abs a, sq_abs b]

theorem group_variance {ι : Type*} (I : Finset ι) (v : ι → ℝ)
    (h : ∑ i ∈ I, v i = I.card*a) :
    ∑ i ∈ I, (v i-a)^2 = (∑ i ∈ I, (v i)^2)-I.card*a^2 := by
  have h' : ∀ i, (v i-a)^2=(v i)^2-2*a*v i+a^2 := by intro i; ring
  simp_rw [h']
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, h,
    Finset.sum_const, nsmul_eq_mul]
  ring


/- SHR20–27. A second Gram matrix, the fixed-sum expansion, and aliasing. -/

theorem reciprocal_pair (t : ℝ) {d e : ℝ} (hd : d ≠ 0) (he : e ≠ 0) :
    let a := t/(2*d)
    let b := t/(2*e)
    (a+b)+(a-b)=t/d ∧ (a-b)-(a+b)= -t/e ∧ t-d*(-t/e)=(d+e)*t/e := by
  dsimp
  refine ⟨?_, ?_, ?_⟩ <;> field_simp <;> ring

theorem slant_swap (v : ℝ) (hu : u ≠ 0) (hs : s ≠ 0) :
    s*(-v/s)+v=0 ∧ -u/(s*u) = -1/s := by
  constructor <;> field_simp
  ring

theorem fixed_sum (q i j : ℝ) :
    (2*q+i+j)+(i-j)=2*(q+i) ∧ (2*q+i+j)-(i-j)=2*(q+j) := by
  constructor <;> ring

theorem reciprocal_generating {R : Type*} [CommRing R] {z x y : R} (h : x*y=1)
    (n : ℕ) : (1+z*x)^n*(1+z*y)^n=(1+z*(x+y)+z^2)^n := by
  rw [← mul_pow]
  congr 1
  linear_combination z^2 * h

theorem angular_margin (h : |x| ≤ 1-2*a) (hy : |y| ≤ 1) :
    |(x+y)/2| ≤ 1-a := by
  rw [abs_le] at *
  constructor <;> linarith

theorem order_cut (n : ℕ) : n.factorial ≤ n^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Nat.factorial_succ, pow_succ']
    exact Nat.mul_le_mul_left _ (ih.trans (Nat.pow_le_pow_left (Nat.le_succ n) _))

theorem phase_gap (d : ℝ) (hd : 0 < d) :
    m/(2*d)-m/(2*(d+2)) = m/(d*(d+2)) := by
  have h : 0 < d+2 := by linarith
  field_simp
  ring

theorem parseval_lower (ha : 0 ≤ 1-a) (h : b ≤ (1-a)*x) (hx : x ≤ y) :
    a/2*y ≤ 1/2*y-1/2*b := by
  linarith [mul_le_mul_of_nonneg_left hx ha]

theorem good_band (hm : a/2*m ≤ b+c) (hc : c ≤ 4*(a/16)*m) :
    a/4*m ≤ b := by linarith

theorem simultaneous_alias (h : |x-y| ≤ a) (k : |u-v| ≤ a) :
    |(x-u)-(y-v)| ≤ 2*a := by
  rw [abs_le] at *
  constructor <;> linarith

theorem alias_boxes (P H : ℕ) (box : Fin (P^H+1) → Fin H → Fin P) :
    ∃ i j : Fin (P^H+1), i < j ∧ ∀ d, box i d = box j d := by
  have h : Fintype.card (Fin H → Fin P) < Fintype.card (Fin (P^H+1)) := by
    simp
  obtain ⟨i,j,hne,heq⟩ := Fintype.exists_ne_map_eq_of_card_lt box h
  rcases lt_or_gt_of_ne hne with hlt | hgt
  · exact ⟨i,j,hlt,congrFun heq⟩
  · exact ⟨j,i,hgt,congrFun heq.symm⟩

theorem alias_difference (ha : a ≤ x) (hb : x < a+b) (hc : a ≤ y) (hd : y < a+b)
    (hx : u = x+k) (hy : v = y+l) : |(u-v)-(k-l)| < b := by
  rw [abs_lt]
  constructor <;> linarith


end Shear252

#print axioms Shear252.time_gap
#print axioms Shear252.space_gap
#print axioms Shear252.cheb_joint
#print axioms Shear252.shell_size
#print axioms Shear252.shell_bound
#print axioms Shear252.coordinate_inverse
#print axioms Shear252.orientation
#print axioms Shear252.period_basis
#print axioms Shear252.copy_alignment
#print axioms Shear252.shift_pair
#print axioms Shear252.pure_horizontal
#print axioms Shear252.shift_margin
#print axioms Shear252.diagonal_plain
#print axioms Shear252.gaussian_split
#print axioms Shear252.annihilation
#print axioms Shear252.error_budget
#print axioms Shear252.disk_angle
#print axioms Shear252.exponent_step
#print axioms Shear252.sum_mass
#print axioms Shear252.mass_nonnegative
#print axioms Shear252.mass_recurrence
#print axioms Shear252.first_moment
#print axioms Shear252.filter_nonnegative
#print axioms Shear252.filter_bounded
#print axioms Shear252.filter_pointwise
#print axioms Shear252.filter_minorant
#print axioms Shear252.laurent_v
#print axioms Shear252.geometric_telescope
#print axioms Shear252.geometric_budget
#print axioms Shear252.filter_average
#print axioms Shear252.positive_tail
#print axioms Shear252.gap_residue
#print axioms Shear252.residual_mass
#print axioms Shear252.truncation_sandwich
#print axioms Shear252.squared_l1
#print axioms Shear252.two_replacements
#print axioms Shear252.max_ratio
#print axioms Shear252.aligned_cost
#print axioms Shear252.threshold_roundup
#print axioms Shear252.cross_tail
#print axioms Shear252.group_variance
#print axioms Shear252.reciprocal_pair
#print axioms Shear252.slant_swap
#print axioms Shear252.fixed_sum
#print axioms Shear252.reciprocal_generating
#print axioms Shear252.angular_margin
#print axioms Shear252.order_cut
#print axioms Shear252.phase_gap
#print axioms Shear252.parseval_lower
#print axioms Shear252.good_band
#print axioms Shear252.simultaneous_alias
#print axioms Shear252.alias_boxes
#print axioms Shear252.alias_difference
