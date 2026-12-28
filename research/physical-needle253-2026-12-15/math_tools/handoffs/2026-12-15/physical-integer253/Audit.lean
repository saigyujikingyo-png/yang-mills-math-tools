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

/- Finite estimates for INT. No limit or Wilson hypothesis is axiomatized here. -/
noncomputable section
namespace Integer253

variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}

/- INT3–8. Changing the circle with all windows present. -/

theorem shorter_circle (hh : 0 < h) (hq : 0 < q) (ht : 0 < t)
    (h₁ : t ≤ 2*h*q) (h₂ : 2*h*q < t+2*h) :
    0 ≤ 2*h-t/q ∧ 2*h-t/q < 4*h^2/t := by
  constructor
  · exact sub_nonneg.mpr ((div_le_iff₀ hq).mpr h₁)
  · have h₃ : 2*h-t/q < 2*h/q := by
      rw [sub_lt_iff_lt_add, ← add_div, lt_div_iff₀ hq]
      linarith
    refine lt_of_lt_of_le h₃ ?_
    rw [div_le_div_iff₀ hq ht]
    nlinarith [mul_le_mul_of_nonneg_left h₁ hh.le]

theorem keep_margin (h : 2*a-b < 2*e) : e/2 < e-(2*a-b)/4 := by linarith

theorem remainder_bounds (hs : 0 < s) (hl : n ≤ x/s) (hu : x/s < n+1) :
    0 ≤ x-n*s ∧ x-n*s < s := by
  rw [le_div_iff₀ hs] at hl
  rw [div_lt_iff₀ hs] at hu
  constructor <;> linarith

theorem moving_centres (x y i j r s : ℝ) :
    j*r+(y-j*s)-(i*r+(x-i*s)) = y-x+(j-i)*(r-s) := by ring

theorem monotone_centres {j i : ℤ} (hs : 0 < s) (hd : 0 ≤ d) (he : e < s)
    (h : (i:ℝ)*s+d ≤ (j:ℝ)*s+e) : i ≤ j := by
  by_contra! hneg
  have hi : (j:ℝ)+1 ≤ i := by exact_mod_cast hneg
  nlinarith [mul_le_mul_of_nonneg_right hi hs.le]

theorem gap_slope (hs : 0 < s) (hd : 0 ≤ d) (he : e < s)
    (h : b*s+d-e ≤ a+w) : b < 1+(a+w)/s := by
  rw [← sub_lt_iff_lt_add', lt_div_iff₀ hs]
  linarith

theorem gap_domain (hc : 0 < c) (hb : 0 ≤ b) (hs : b ≤ c*a)
    (hr : -(1/(2*c)) ≤ r-s) : a/2 ≤ a+b*(r-s) := by
  have ht := mul_le_mul_of_nonneg_left hr hb
  have hu : b*(1/(2*c)) ≤ a/2 := by
    field_simp
    linarith
  linarith

theorem sum_slopes (f : ℕ → ℝ) (N : ℕ) :
    ∑ i ∈ Finset.range N, (f (i+1)-f i) = f N-f 0 := by
  induction N with
  | zero => simp
  | succ N ih =>
    rw [Finset.sum_range_succ, ih]
    ring

theorem slant_centres (t n s d : ℝ) :
    t+(n*s+d)-n*s=t+d ∧ n*s+d-t-n*(-s)=2*n*s+d-t := by
  constructor <;> ring

theorem short_trace (q s : ℝ) :
    -(q*s)+(16*q)*(s/16)=0 ∧ q*s+16*q*(s/16)=2*q*s := by
  constructor <;> ring

/- INT10–12. A discrete lower bound and heat padding. -/

theorem filter_sum {ι : Type*} (I : Finset ι) (v P : ι → ℝ)
    (h : ∀ i ∈ I, v i-1/16 ≤ P i)
    (hm : (I.card:ℝ)/4 ≤ ∑ i ∈ I, v i) :
    3/16*(I.card:ℝ) ≤ ∑ i ∈ I, P i := by
  have hb := Finset.sum_le_sum h
  rw [Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul] at hb
  linarith

theorem padding_width (h s : ℝ) : (2*h-s)/4+s/2+(2*h-s)/4 = h := by ring

theorem padding_nonnegative (hh : s ≤ 2*h) : 0 ≤ (2*h-s)/4 := by linarith

theorem padding_factor (a b x : ℝ) :
    (a*x*b)^2=(a*b)^2*x^2 := by ring

theorem padding_contract (ha : 0 ≤ a) (hb : 0 ≤ b) (ha₁ : a ≤ 1) (hb₁ : b ≤ 1) :
    (a*x*b)^2 ≤ x^2 := by
  rw [padding_factor]
  exact mul_le_of_le_one_left (sq_nonneg x)
    (pow_le_one₀ (mul_nonneg ha hb) (mul_le_one₀ ha₁ hb hb₁))


/- INT13–18. Frequency union, heat payment, and finite Hilbert–Schmidt estimates. -/

theorem union_cut {ι : Type*} (I : Finset ι) (x : ι → ℝ) (hi : I.Nonempty)
    (h : I.card*r ≤ ∑ i ∈ I, x i) : ∃ i ∈ I, r ≤ x i := by
  by_contra! hc
  have ht := Finset.sum_lt_sum_of_nonempty hi hc
  rw [Finset.sum_const, nsmul_eq_mul] at ht
  linarith

theorem energy_cut {ι : Type*} (I : Finset ι) (E a : ι → ℝ)
    (hE : ∀ i ∈ I, 0 ≤ E i) (ha : ∀ i ∈ I, g/2 ≤ a i)
    (hg : 0 ≤ g) (h : l ≤ ∑ i ∈ I, E i) :
    g*l/2 ≤ ∑ i ∈ I, a i*E i := by
  calc
    _ = g/2*l := by ring
    _ ≤ g/2*(∑ i ∈ I, E i) := mul_le_mul_of_nonneg_left h (by positivity)
    _ ≤ _ := by
      rw [Finset.mul_sum]
      exact Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (ha i hi) (hE i hi)

theorem complex_gap (ha : g/2 ≤ a) (hb : -g/4 < b) : g/4 < a+b := by linarith

theorem hs_cs {ι : Type*} (I : Finset ι) (x y : ι → ℝ) :
    (∑ i ∈ I, x i*y i)^2 ≤ (∑ i ∈ I, (x i)^2)*(∑ i ∈ I, (y i)^2) := by
  have hh : 0 ≤ ∑ i ∈ I, ∑ j ∈ I,
      ((x i)^2*(y j)^2+(x j)^2*(y i)^2-2*(x i*y i)*(x j*y j)) := by
    apply Finset.sum_nonneg
    intro i _
    apply Finset.sum_nonneg
    intro j _
    nlinarith [sq_nonneg (x i*y j-x j*y i)]
  simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum,
    ← Finset.sum_mul] at hh
  linarith

theorem hs_multiply {ι κ μ : Type*} (I : Finset ι) (K : Finset κ) (M : Finset μ)
    (a : ι → κ → ℝ) (b : κ → μ → ℝ) :
    (∑ i ∈ I, ∑ j ∈ M, (∑ k ∈ K, a i k*b k j)^2)
        ≤ (∑ i ∈ I, ∑ k ∈ K, (a i k)^2)*(∑ j ∈ M, ∑ k ∈ K, (b k j)^2) := by
  rw [Finset.sum_mul]
  apply Finset.sum_le_sum
  intro i _
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro j _
  exact hs_cs K (a i) (fun k => b k j)

theorem fold_cycle (p : ℕ → ℝ) (n : ℕ) (h : p n = p 0) :
    ∑ i ∈ Finset.range n, (p i-p (i+1)) = 0 := by
  have he := sum_slopes p n
  rw [Finset.sum_sub_distrib, h, sub_self] at he
  rw [Finset.sum_sub_distrib]
  linarith

theorem unalias (n q : ℤ) (hq : 0 < q) (hd : q ∣ n) (hl : -q < n) (hu : n < q) :
    n = 0 := by
  obtain ⟨k, rfl⟩ := hd
  rcases lt_trichotomy k 0 with h | h | h
  · have hk : k ≤ -1 := by omega
    nlinarith [mul_le_mul_of_nonneg_left hk hq.le]
  · rw [h, mul_zero]
  · exact False.elim (hu.not_ge (le_mul_of_one_le_right hq.le h))

theorem strip_budget (hx : |x| ≤ c/2) :
    |x*y| ≤ c/2*|y| := by
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_right hx (abs_nonneg _)

theorem shell_slack (hu : u ≤ v+1) (hc : 0 ≤ c) :
    -c*v+c/2*(u+1) ≤ -c/2*u+3*c/2 := by
  nlinarith [mul_le_mul_of_nonneg_left hu hc]

theorem halfsquare_real (x : ℝ) : 0 ≤ x^2 := sq_nonneg x

theorem halfsquare_arc (hy : |y| ≤ 1) : 1 ≤ 1-y^2+2*|y| := by
  nlinarith [sq_abs y, abs_nonneg y]

/- INT19–23. A Gram basis and two separate slant directions. -/

theorem gram_null {ι : Type*} (I : Finset ι) (v : ι → ℝ)
    (h : ∑ i ∈ I, (v i)^2 = 0) (i : ι) (hi : i ∈ I) : v i = 0 := by
  have hs := Finset.single_le_sum (f := fun j => (v j)^2)
    (fun j _ => sq_nonneg (v j)) hi
  nlinarith [sq_nonneg (v i)]

theorem long_spacing (q s x : ℝ) : q*s+x+(q*s-x)=2*q*s := by ring

theorem split_centres (hm : 0 < m) (hh : 8 ≤ s) :
    s/(8*m) ≤ (s-4)/(4*m) ∧ (s-4)/(4*m) ≤ s/(4*m) := by
  constructor <;> field_simp <;> linarith

theorem slant_plus (q s t d : ℝ) : t+(q*s+d)-q*s=t+d := by ring

theorem slant_minus (q s t d : ℝ) : t-(q*s+d)+q*s=t-d := by ring

theorem independent_shifts (a b : ℝ) :
    (a+b)+(a-b)=2*a ∧ (a+b)-(a-b)=2*b := by
  constructor <;> ring

theorem even_shift (a : ℤ) : a+(-a)=0 ∧ a-(-a)=2*a := by
  constructor <;> ring

theorem parity_cases (a : ℤ) : ∃ b : ℤ, a = 2*b ∨ a = 2*b+1 := by
  exact ⟨a/2, by omega⟩


/- INT24–27. The fixed-length alternative. -/

theorem original_gap : (2:ℝ)+(4-4)/16=2 := by norm_num

theorem both_gaps (hs : 4 ≤ s) :
    2 ≤ 2+(s-4)/16 ∧ 2 ≤ s-(2+(s-4)/16) := by
  constructor <;> linarith

theorem bezout_basis (A B h n : ℤ) (h₁ : A*h+B*n=1) :
    A*h-B*(-n)=1 ∧ A*(-h)+B*n = -A*h+B*n ∧
    (-n)*h+h*n=0 ∧ (-n)*(-h)+h*n=2*h*n := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · linarith
  all_goals ring

theorem bezout_inverse (A B h n : ℤ) (h₁ : A*h+B*n=1) :
    h*A+(-B)*(-n)=1 ∧ h*B+(-B)*h=0 ∧
    n*A+A*(-n)=0 ∧ n*B+A*h=1 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

theorem preserved_area (h n u : ℝ) :
    u*(2*h*n*u)/2=(h*u)*(n*u) := by ring

theorem projection_residue (x m a s h : ℝ) :
    m*s/h+(x-m*a)-m*(s/h)=x-m*a := by ring

theorem positive_slant_gap (hh : 1 ≤ h) (hf : h ≤ 4) (hs : 64 ≤ s) :
    s/h/16 ≤ s/16 ∧ s/16 ≤ 2+(s-4)/16 ∧ 2+(s-4)/16 ≤ s/h/2 := by
  have hp : 0 < h := by linarith
  refine ⟨?_, ?_, ?_⟩
  · field_simp
    nlinarith
  · linarith
  · field_simp
    nlinarith [mul_le_mul_of_nonneg_right hf (show 0 ≤ s by linarith)]

theorem bad_midpoint {l : ℤ} (h : l = 2 ∨ l = 4) :
    ∃ r : ℤ, l = 2*r := by
  rcases h with h | h
  · exact ⟨1,h⟩
  · exact ⟨2,h⟩

theorem slant_short (h n u : ℝ) :
    (256*h*n)*(u/128)=2*h*n*u ∧ -(h*n*u)+(256*h*n)*(u/256)=0 := by
  constructor <;> ring


/- INT28. Keep one factor and partition the heat budget. -/

theorem reserve_one {ι : Type*} [DecidableEq ι] (I : Finset ι) (w : ι → ℝ)
    (i : ι) (hi : i ∈ I) (h : ∀ j ∈ I, 0 ≤ w j ∧ w j ≤ 1) :
    ∏ j ∈ I, w j ≤ w i := by
  rw [← Finset.mul_prod_erase I w hi]
  apply mul_le_of_le_one_right (h i hi).1
  refine Finset.prod_le_one ?_ ?_
  · intro j hj
    exact (h j (Finset.mem_of_mem_erase hj)).1
  · intro j hj
    exact (h j (Finset.mem_of_mem_erase hj)).2

theorem variation_budget (ha : g/2 ≤ a) (hb : -g/8 < b) (he : 0 ≤ e) :
    (g/8)*e+(g/4)*e ≤ (a+b)*e := by
  rw [← add_mul]
  exact mul_le_mul_of_nonneg_right (by linarith) he

end Integer253

#print axioms Integer253.shorter_circle
#print axioms Integer253.keep_margin
#print axioms Integer253.remainder_bounds
#print axioms Integer253.moving_centres
#print axioms Integer253.monotone_centres
#print axioms Integer253.gap_slope
#print axioms Integer253.gap_domain
#print axioms Integer253.sum_slopes
#print axioms Integer253.slant_centres
#print axioms Integer253.short_trace
#print axioms Integer253.filter_sum
#print axioms Integer253.padding_width
#print axioms Integer253.padding_nonnegative
#print axioms Integer253.padding_factor
#print axioms Integer253.padding_contract
#print axioms Integer253.union_cut
#print axioms Integer253.energy_cut
#print axioms Integer253.complex_gap
#print axioms Integer253.hs_cs
#print axioms Integer253.hs_multiply
#print axioms Integer253.fold_cycle
#print axioms Integer253.unalias
#print axioms Integer253.strip_budget
#print axioms Integer253.shell_slack
#print axioms Integer253.halfsquare_real
#print axioms Integer253.halfsquare_arc
#print axioms Integer253.gram_null
#print axioms Integer253.long_spacing
#print axioms Integer253.split_centres
#print axioms Integer253.slant_plus
#print axioms Integer253.slant_minus
#print axioms Integer253.independent_shifts
#print axioms Integer253.even_shift
#print axioms Integer253.parity_cases
#print axioms Integer253.original_gap
#print axioms Integer253.both_gaps
#print axioms Integer253.bezout_basis
#print axioms Integer253.bezout_inverse
#print axioms Integer253.preserved_area
#print axioms Integer253.projection_residue
#print axioms Integer253.positive_slant_gap
#print axioms Integer253.bad_midpoint
#print axioms Integer253.slant_short
#print axioms Integer253.reserve_one
#print axioms Integer253.variation_budget
