import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.Archimedean.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite parts of STN. No continuum or transfer-matrix assertions are postulated. -/
noncomputable section
namespace Stencil253

variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}

/- STN1–4. Group means, two independent lengths, and double expansion. -/

theorem centered_sum {ι : Type*} (S : Finset ι) (F : ι → ℝ)
    (h : ∑ i ∈ S, F i = (S.card:ℝ)*m) :
    ∑ i ∈ S, (F i - m)^2 = ∑ i ∈ S, (F i)^2 - (S.card:ℝ)*m^2 := by
  simp_rw [sub_sq]
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.sum_mul,
    ← Finset.mul_sum, h, Finset.sum_const, nsmul_eq_mul]
  ring

theorem pair_variance (x y m : ℝ) : (x-y)^2 ≤ 2*((x-m)^2+(y-m)^2) := by
  nlinarith [sq_nonneg (x+y-2*m)]

theorem group_agreement (h : (x-m)^2+(y-m)^2 ≤ 0) : x = y := by
  nlinarith [pair_variance x y m, sq_nonneg (x-y)]

theorem two_reports (ha : a*d-b*c ≠ 0)
    (he : e=a*x+b*y) (hf : f=c*x+d*y) :
    (d*e-b*f)/(a*d-b*c)=x ∧ (a*f-c*e)/(a*d-b*c)=y := by
  rw [he, hf]
  constructor <;> rw [div_eq_iff ha] <;> ring

theorem three_classes (x y z : ℝ) :
    x^2*(z-y)-y^2*(z-x)+z^2*(y-x)=(y-x)*(z-x)*(z-y) := by ring

theorem strict_dominance (h : 0 ≤ d) (hb : d ≤ c*d) (hc : c < 1) :
    d=0 := by nlinarith

theorem two_returns (hs : e = a*b-c*d) :
    e=(a-c)*b+c*(b-d) := by rw [hs]; ring

theorem double_decay (hx : 0 ≤ x) (ha : x ≤ a) (hb : x ≤ b) :
    x^2 ≤ a*b := by
  rw [sq]
  exact mul_le_mul ha hb hx (hx.trans ha)

theorem double_ratio (x : ℝ) (m n : ℕ) :
    (x^m)^2*(x^n)^2=(x^(m+n))^2 := by rw [pow_add, mul_pow]

theorem two_quadrants (ha : (0:ℝ) ≤ a) (hb : a ≤ b)
    (hc : 0 ≤ c) (hd : c ≤ d) : a*c ≤ b*d :=
  mul_le_mul hb hd hc (ha.trans hb)

/- STN5–8. Even lattice, diagonal seam and projected clearances. -/

theorem seam_forward (s T q : ℤ) (h : T=2*q*s) :
    T-2*q*s=0 ∧ T+2*q*s=2*T := by
  rw [h]
  constructor <;> ring

theorem seam_inverse (s T q : ℤ) (h : T=2*q*s) :
    2*q*s=T ∧ -2*q*s+2*T=T := by
  rw [h]
  constructor <;> ring

theorem lattice_index (s T : ℤ) :
    s*T-(-s)*T=s*(2*T) := by ring

theorem doubled_shift (t x a b : ℤ) :
    (t+a+b)+(x+b)=t+x+a+2*b ∧ (x+b)-(t+a+b)=x-t-a := by
  constructor <;> ring

theorem physical_move (t x b : ℤ) :
    (t-b+b,x+b)=(t,x+b) := by simp

theorem rectangular_cut (q s : ℝ) :
    (32*q)*(s/8)=2*(2*q*s) := by ring

theorem volume_match (u v : ℝ) : (u/2)*v=u*v/2 := by ring

theorem two_clearances (hd : 1 ≤ d) (hs : 200*(d+1) ≤ s)
    (ha : |a| ≤ 5*d) (hb : |b| ≤ 5*d) (hc : |c| ≤ 4) :
    s/8+2*(d+2) < s/2+c+a+2*b ∧
      s/2+c+a+2*b < s-s/8-2*(d+2) := by
  have ha' := abs_le.mp ha
  have hb' := abs_le.mp hb
  have hc' := abs_le.mp hc
  constructor <;> linarith

theorem independent_lengths (q s r d : ℝ) :
    2*(q*r-d)+2*d=2*q*r ∧ 2*(s/2-d)+2*d=s := by
  constructor <;> ring

/- STN9–13. Exact finite interpolation error and propagation constants. -/

theorem weight_sum {ι : Type*} (S : Finset ι) (L : ι → ℝ)
    (h : ∀ i ∈ S, |L i| ≤ 2) :
    ∑ i ∈ S, |L i| ≤ 2*(S.card:ℝ) := by
  have hb := Finset.sum_le_sum h
  simpa only [Finset.sum_const, nsmul_eq_mul, mul_comm] using hb

theorem weighted_error {ι : Type*} (S : Finset ι) (L E : ι → ℝ)
    (h : ∀ i ∈ S, |E i| ≤ e) :
    |∑ i ∈ S, L i * E i| ≤ (∑ i ∈ S, |L i|)*e := by
  rw [Finset.sum_mul]
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum ?_)
  intro i hi
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (h i hi) (abs_nonneg _)

theorem interpolation_budget (ha : |a| ≤ e) (hb : |b| ≤ n*e) :
    |a-b| ≤ (1+n)*e := by
  refine (abs_sub _ _).trans ?_
  linarith

theorem harmonic_side (hy : 0 ≤ y) (hb : y ≤ 1) :
    1 ≤ 1^2-y^2+2*y := by nlinarith

theorem harmonic_top (x : ℝ) : 1 ≤ x^2-1^2+2*1 := by nlinarith [sq_nonneg x]

theorem harmonic_center (hx : x^2 ≤ 1/25) (hy : y ≤ 1/5) :
    x^2-y^2+2*y < 1/2 := by nlinarith [sq_nonneg y]

theorem chain_halves (x : ℝ) (n : ℕ) :
    (x/2^n)/2=x/2^(n+1) := by rw [pow_succ, div_div]

theorem halve_rate (h : b ≤ a/2) :
    b-a ≤ -(a/2) := by linarith

theorem radius_step (hx : |x-y| ≤ b) (hz : |z-y| ≤ b) :
    |x-z| ≤ 2*b := by
  have h := abs_le.mp hx
  have k := abs_le.mp hz
  apply abs_le.mpr
  constructor <;> linarith

theorem compare_limits (ha : |x-y| ≤ e) (hb : |y-z| ≤ f) :
    |x-z| ≤ e+f := by
  have h := abs_le.mp ha
  have k := abs_le.mp hb
  apply abs_le.mpr
  constructor <;> linarith

theorem nested_cost (N e d : ℝ) :
    e + (1+2*N)*d + 2*N*e = (1+2*N)*(e+d) := by ring

/- STN14–16. Covariance, selection, and choice of the anchor band. -/

theorem mixture_two (a b c d p : ℝ) :
    p*a*c+(1-p)*b*d-(p*a+(1-p)*b)*(p*c+(1-p)*d)
        = p*(1-p)*(a-b)*(c-d) := by ring

theorem square_probe (x y m : ℝ) :
    (x-m)^2+(y-m)^2 = (x-y)^2/2+2*((x+y)/2-m)^2 := by ring

theorem width_anchor (ha : a < l) (hb : a+b < 4) :
    ∃ v : ℝ, a < v ∧ v < l ∧ v+b < 4 := by
  rcases le_total l (4-b) with h|h
  · exact ⟨(a+l)/2, by linarith, by linarith, by linarith⟩
  · exact ⟨(a+4-b)/2, by linarith, by linarith, by linarith⟩

theorem three_band_example :
    let a : ℝ := 5/4
    3*a+3*(1/12)=4 ∧ a<2 ∧ 2<2*a := by norm_num

/- STN17–23. One isolated copy, per-mode signs and exponential moments. -/

theorem difference_stencil (x : ℝ) : (x-0-0+x)/4=x/2 := by ring

theorem stagger (ht : 120 ≤ t) (hs : t/3-1 ≤ s) (hs' : s ≤ t/3)
    (hw : |w-s| ≤ t/40) :
    t/40 < w ∧ w+s < t-t/40 ∧ t/40 < s := by
  have hh := abs_le.mp hw
  constructor
  · linarith
  constructor <;> linarith

theorem satellite_failure (t : ℝ) : t/2 + t/2 = t := by ring

theorem fourier_cross (x y a b : ℝ) :
    (x*a+y*b)^2+(x*b-y*a)^2=(x^2+y^2)*(a^2+b^2) := by ring

theorem signed_dominance (x y : ℝ) : 2*|x*y| ≤ x^2+y^2 := by
  rw [abs_mul]
  have h := sq_nonneg (|x|-|y|)
  rw [sub_sq, sq_abs, sq_abs] at h
  linarith

theorem energy_endpoints (h e a b : ℝ) :
    -2*((e-h/2)*a+(e+h/2)*b) = -2*e*(a+b)+h*(a-b) := by ring

theorem mode_cost (h : w ≤ 4*t*n) (ht : 0 < t) : w/(4*t) ≤ n := by
  rw [div_le_iff₀ (by positivity : (0:ℝ) < 4*t)]
  linarith

/- STN24–28. Fees for a lattice sample and dyadic bands. -/

theorem three_fifths (hd : 0 < d) (hr : r ≤ d/2) (hr' : 0 ≤ r) :
    3/5 ≤ (2*d-r)/(2*d+r) := by
  rw [le_div_iff₀ (by positivity : 0 < 2*d+r)]
  linarith

theorem sample_log (h : 3/5*(d+x) ≤ d+y) (hd : 4*d ≤ x) :
    x/2 ≤ y := by linarith

theorem five_samples (h : 0 < d) (hx : |x-z| ≤ 2*d) (hy : |y-z| ≤ 2*d) :
    x-y < 5*d := by
  have h₁ := abs_le.mp hx
  have h₂ := abs_le.mp hy
  linarith

theorem one_cell (ht : 0 < t) (hc : 0 < c) (hd : 0 < d)
    (ha : c ≤ t*h) (hb : d*t ≤ z) (hp : 0 < w) (hw : w ≤ a*t^2) :
    c*d/(a*t^2) ≤ h*z/w := by
  have h₀ : c*d ≤ h*z := by
    have hh : 0 < h := pos_of_mul_pos_right (lt_of_lt_of_le hc ha) ht.le
    calc
      c*d ≤ (t*h)*d := mul_le_mul_of_nonneg_right ha hd.le
      _ = h*(d*t) := by ring
      _ ≤ h*z := mul_le_mul_of_nonneg_left hb hh.le
  exact div_le_div₀ ((mul_pos hc hd).le.trans h₀) h₀ hp hw

/- STN29–37. Dispersion, spectral multiplicities and exact centering. -/

theorem paired_speeds (p j : ℝ) :
    j^2+(p/j)^2 = j^2+((2*p)/(2*j))^2 := by
  rw [mul_div_mul_left _ _ (by norm_num : (2:ℝ) ≠ 0)]

theorem slow_energy (h : j^2 ≤ 4*(1+p)) (k : (p/j)^2 ≤ 1+p) :
    j^2+(p/j)^2 ≤ 5*(1+p) := by linarith

theorem occupation_map (a b : ℤ) :
    |a-b|+2*min a b=a+b := by
  rcases le_total a b with h | h
  · rw [abs_of_nonpos (sub_nonpos.mpr h), min_eq_left h]; ring
  · rw [abs_of_nonneg (sub_nonneg.mpr h), min_eq_right h]; ring

theorem inverse_occupation (k : ℤ) (m : ℕ) :
    (max k 0 + m) - (max (-k) 0 + m)=k ∧
      min (max k 0 + m) (max (-k) 0 + m)=m := by
  rcases le_total k 0 with h | h
  · rw [max_eq_right h, max_eq_left (neg_nonneg.mpr h), zero_add, min_eq_left (by linarith)]
    constructor <;> ring
  · rw [max_eq_left h, max_eq_right (neg_nonpos.mpr h), zero_add, min_eq_right (by linarith)]
    constructor <;> ring

theorem positive_poisson (hq : 0 ≤ q) (hq' : q < 1) (hx : x ≤ 1) :
    0 < 1-q^2 ∧ 0 < 1-2*q*x+q^2 := by
  constructor <;> nlinarith [sq_pos_of_ne_zero (show 1-q ≠ 0 by linarith)]

theorem poisson_minor (hq : 0 ≤ q) (hq' : q < 1) (hx : -1 ≤ x) :
    (1-q)*(1-2*q*x+q^2) ≤ (1+q)*(1-q^2) := by
  have h := mul_nonneg (mul_nonneg hq (by linarith : 0 ≤ 1-q)) (by linarith : 0 ≤ 1+x)
  linarith

theorem mode_difference (p n e : ℝ) :
    n*p-n*(2*p) = -n*p ∧ n*e-n*e=0 := by constructor <;> ring

theorem kernel_cancel (q z : ℝ) (hq : q ≠ 0) :
    q*(z/q^2)*q=z := by field_simp

theorem scalar_covariance (u v x y : ℝ) :
    (u^2+v^2)*(x^2+y^2)=(u*x-v*y)^2+(u*y+v*x)^2 := by ring

theorem fixed_centering (b c : ℝ) :
    b-c^2+(c^2-1)=b-1 := by ring

theorem norm_cap (h : a^2+b^2 ≤ 1+c) (hc : 0 ≤ c) :
    a^2+b^2 ≤ (1+c)^2 := by nlinarith

/- STN38–45. Two batches of tensors, contacts and factorization cost. -/

theorem reversal_blocks (v w : ℝ) :
    2*v*w - v^2 - w^2 = -(v-w)^2 := by ring

theorem two_batches (n c b v w : ℝ) :
    2*(n*c*b+n*(n-1)*v*w)-n^2*(v^2+w^2)
      = n*(2*(c*b-v*w)-n*(v-w)^2) := by ring

theorem anchor_zero (h : 0 ≤ -(v-w)^2+2*(0*b-v*w)) :
    v=0 ∧ w=0 := by
  constructor <;> nlinarith [sq_nonneg v, sq_nonneg w]

theorem tensor_limit (h : ∀ n : ℕ, (n:ℝ)*(v-w)^2 ≤ c) : v=w := by
  by_contra hne
  have hp := sq_pos_of_ne_zero (sub_ne_zero.mpr hne)
  obtain ⟨n, hn⟩ := exists_nat_gt (c/(v-w)^2)
  have hk := (div_lt_iff₀ hp).mp hn
  exact (not_lt_of_ge (h n)) hk

theorem ends_fit (h : 2 < l) (hl : l < 4) :
    0 < (l-2)/2 ∧ (l-2)/2 < 1 ∧ 2-2*((l-2)/2)>0 := by
  constructor
  · linarith
  constructor <;> linarith

theorem two_sided_cost (ha : e ≤ a) (hb : a ≤ d*h+u) (hu : u ≤ e/2) :
    e/2 ≤ d*h := by linarith

theorem rank_bill (hi : e/2 ≤ d*h) (he : 0 ≤ e) (hr : h^2 ≤ r) :
    e^2 ≤ 4*d^2*r := by
  have hx : 0 ≤ d*h := by linarith
  have hy := mul_self_le_mul_self (by linarith : 0 ≤ e/2) hi
  have hz := mul_le_mul_of_nonneg_left hr (sq_nonneg d)
  nlinarith

theorem determinant_direction (a b c x y t : ℝ) :
    ((1-t)*a+t*x*x)*((1-t)*c+t*y*y)-((1-t)*b+t*x*y)^2 =
      (1-t)^2*(a*c-b^2)+t*(1-t)*(a*y^2+c*x^2-2*b*x*y) := by ring

theorem trace_normalization (hd : 0 < d) (m : ℕ) (x : ℝ) :
    x/d=d^m*(x/d^(m+1)) := by
  rw [pow_succ]
  field_simp

theorem circle_fee (m : ℕ) (d : ℝ) :
    d^(2*(m+1)-1)=d^m*(d^m*d) := by
  rw [show 2*(m+1)-1=m+(m+1) by omega, pow_add, pow_succ]

/- STN46–52. Skew sign tables and translated edge variables. -/

theorem doubled_hadamard (x y : ℝ) :
    (x+y)^2 + (x-y)^2 = 2*(x^2+y^2) := by ring

theorem orbit_antisymmetric (x : ℝ) :
    (1+x)-(1-x)=2*x := by ring

theorem charge_slots (a : ℝ) (ha : 0 ≤ a) (n : ℕ) :
    2*a^(n+1) ≤ (2*a)^(n+1) := by
  rw [mul_pow]
  exact mul_le_mul_of_nonneg_right (by
    rw [pow_succ]
    have hh : (1:ℝ) ≤ 2^n := one_le_pow₀ (by norm_num)
    linarith) (pow_nonneg ha _)

theorem balanced_density (x : ℝ) :
    ((1+x)+(1-x))/2=1 ∧ (1+x)*(1-x)=1-x^2 := by
  constructor <;> ring

theorem two_halves (hd : 2*k < d) (h : a+b=d) (ha : a ≤ 2*k)
    (hb : b ≤ 2*k) : 0<a ∧ 0<b := by
  constructor <;> linarith

theorem top_column (x y z : ℝ) :
    (x+y*z)+(x*z+y)=(1+z)*(x+y) ∧
    (x+y*z)-(x*z+y)=(1-z)*(x-y) := by
  constructor <;> ring

theorem second_root (hz : 0 ≤ z) (hz' : z ≤ 1) :
    0 ≤ (1-z)/(1+z) ∧ (1-z)/(1+z) ≤ 1 := by
  have hp : 0 < 1+z := by linarith
  constructor
  · exact div_nonneg (by linarith) hp.le
  · rw [div_le_iff₀ hp]; linarith

theorem joint_not_product (a : ℝ) (ha : 0 < a) :
    ((a*a)+((-a)*(-a)))/2 > ((a+(-a))/2)^2 := by nlinarith

/- STN53–60. Joint cuts, conditional sampling, fixed-T information costs. -/

theorem one_cut_width (hl : 2 < l) (hu : l < 3) :
    0 < (l-1)/2 ∧ (l-1)/2 < 1 ∧ (l+1)/2 < 2 ∧
    (l-1)/2+(l+1)/2=l := by
  refine ⟨?_,?_,?_,?_⟩ <;> linarith

theorem shared_rank (r n : ℕ) :
    2*((r+1)*n+(r+1)*n)=4*(r+1)*n := by ring

theorem rank_budget (n r : ℕ) :
    (2*(9:ℝ)^((r+1)*n+(r+1)*n))^2=4*9^(4*(r+1)*n) := by
  rw [mul_pow, ← pow_mul, Nat.mul_comm ((r+1)*n+(r+1)*n), shared_rank]
  norm_num

theorem truncated_second (hx : 0 ≤ x) (hm : x ≤ m) :
    x*x ≤ m*x := mul_le_mul_of_nonneg_right hm hx

theorem sample_deviation (u v p q : ℝ) :
    ((u+p)-(v+q))^2 = (u-v)^2 + (p-q)^2 + 2*(u-v)*(p-q) := by ring

theorem average_two (x y : ℝ) :
    ((x+y)/2)^2+((x-y)/2)^2=(x^2+y^2)/2 := by ring

theorem rate_allocation (x t : ℝ) (hn : 16*t ≤ x) :
    4*t-x ≤ -3*x/4 := by linarith

theorem tail_mass (h : d^2 ≤ 1024*r*(e+2*m))
    (hs : 4096*r*e ≤ d^2) :
    d^2 ≤ 4096*r*m := by nlinarith [sq_nonneg d]

theorem one_cut_cost (h : t = x+y) (hy : y ≤ c) :
    t-c ≤ x := by linarith

theorem half_information (h : t ≤ x+y) (hx : x ≤ y) :
    t/2 ≤ y := by linarith

/- STN61–64. Reversible local observations and reset costs. -/

theorem area_swap (a b c d : ℤ) : a*d-b*c= -(c*b-d*a) := by ring

theorem area_character (a b c d e f : ℤ) :
    (a*d-b*c)+(c*f-d*e)=(a-e)*d-(b-f)*c := by ring

theorem signed_blocks (p : ℝ) :
    (p^2+p)/2+(p^2-p)/2=p^2 ∧ (p^2+p)/2-(p^2-p)/2=p := by
  constructor <;> ring

theorem lazy_shift (x : ℝ) (hx : -1/2 ≤ x) (hu : x ≤ 1/2) :
    1/4 ≤ (1+x)/2 ∧ (1+x)/2 ≤ 3/4 := by
  constructor <;> linarith

theorem reset_accounting (t a : ℝ) (ha : 0 ≤ a) (ht : 1 ≤ t) :
    1 ≤ a*t+(1-a) := by nlinarith

theorem outside_reveal (a b : ℝ) (ha : 0 < a) (hb : b < 1) :
    0 < a-a*b ∧ a-a*b=a*(1-b) := by
  constructor
  · nlinarith
  · ring


/- One-sided likelihood ratios, STN60. -/
theorem split_ratio (x y z p q : ℝ) (hp : 0 < p) (hq : 0 < q) (hz : 0 < z) :
    x*y/z = (x/p)*(y/q)*(p*q/z) := by field_simp

theorem six_power (x y z t : ℝ) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (h : t^6 < x*y*z) : t^2 < x ∨ t^2 < y ∨ t^2 < z := by
  by_contra! h0
  apply (not_le_of_gt h)
  calc
    _ ≤ (t^2*t^2)*t^2 := mul_le_mul
      (mul_le_mul h0.1 h0.2.1 hy (sq_nonneg _)) h0.2.2 hz (by positivity)
    _ = _ := by ring

theorem transfer_rare (t p q r : ℝ) (ht : 0 < t)
    (hp : p ≤ 1/(t^2)) (hq : q ≤ r+t*p) : q ≤ r+1/t := by
  have h := mul_le_mul_of_nonneg_left hp ht.le
  have h' : t*(1/t^2)=1/t := by field_simp
  linarith

theorem project_two (x y z s u v : ℝ) (h : x ≤ y+z+v) (h₁ : y ≤ s+u)
    (h₂ : z ≤ s+u) : (x-v)/2-u ≤ s := by linarith

end Stencil253

#print axioms Stencil253.split_ratio
#print axioms Stencil253.six_power
#print axioms Stencil253.transfer_rare
#print axioms Stencil253.project_two

#print axioms Stencil253.centered_sum
#print axioms Stencil253.pair_variance
#print axioms Stencil253.group_agreement
#print axioms Stencil253.two_reports
#print axioms Stencil253.three_classes
#print axioms Stencil253.strict_dominance
#print axioms Stencil253.two_returns
#print axioms Stencil253.double_decay
#print axioms Stencil253.double_ratio
#print axioms Stencil253.two_quadrants
#print axioms Stencil253.seam_forward
#print axioms Stencil253.seam_inverse
#print axioms Stencil253.lattice_index
#print axioms Stencil253.doubled_shift
#print axioms Stencil253.physical_move
#print axioms Stencil253.rectangular_cut
#print axioms Stencil253.volume_match
#print axioms Stencil253.two_clearances
#print axioms Stencil253.independent_lengths
#print axioms Stencil253.weight_sum
#print axioms Stencil253.weighted_error
#print axioms Stencil253.interpolation_budget
#print axioms Stencil253.harmonic_side
#print axioms Stencil253.harmonic_top
#print axioms Stencil253.harmonic_center
#print axioms Stencil253.chain_halves
#print axioms Stencil253.halve_rate
#print axioms Stencil253.radius_step
#print axioms Stencil253.compare_limits
#print axioms Stencil253.nested_cost
#print axioms Stencil253.mixture_two
#print axioms Stencil253.square_probe
#print axioms Stencil253.width_anchor
#print axioms Stencil253.three_band_example
#print axioms Stencil253.difference_stencil
#print axioms Stencil253.stagger
#print axioms Stencil253.satellite_failure
#print axioms Stencil253.fourier_cross
#print axioms Stencil253.signed_dominance
#print axioms Stencil253.energy_endpoints
#print axioms Stencil253.mode_cost
#print axioms Stencil253.three_fifths
#print axioms Stencil253.sample_log
#print axioms Stencil253.five_samples
#print axioms Stencil253.one_cell
#print axioms Stencil253.paired_speeds
#print axioms Stencil253.slow_energy
#print axioms Stencil253.occupation_map
#print axioms Stencil253.inverse_occupation
#print axioms Stencil253.positive_poisson
#print axioms Stencil253.poisson_minor
#print axioms Stencil253.mode_difference
#print axioms Stencil253.kernel_cancel
#print axioms Stencil253.scalar_covariance
#print axioms Stencil253.fixed_centering
#print axioms Stencil253.norm_cap
#print axioms Stencil253.reversal_blocks
#print axioms Stencil253.two_batches
#print axioms Stencil253.anchor_zero
#print axioms Stencil253.tensor_limit
#print axioms Stencil253.ends_fit
#print axioms Stencil253.two_sided_cost
#print axioms Stencil253.rank_bill
#print axioms Stencil253.determinant_direction
#print axioms Stencil253.trace_normalization
#print axioms Stencil253.circle_fee
#print axioms Stencil253.doubled_hadamard
#print axioms Stencil253.orbit_antisymmetric
#print axioms Stencil253.charge_slots
#print axioms Stencil253.balanced_density
#print axioms Stencil253.two_halves
#print axioms Stencil253.top_column
#print axioms Stencil253.second_root
#print axioms Stencil253.joint_not_product
#print axioms Stencil253.one_cut_width
#print axioms Stencil253.shared_rank
#print axioms Stencil253.rank_budget
#print axioms Stencil253.truncated_second
#print axioms Stencil253.sample_deviation
#print axioms Stencil253.average_two
#print axioms Stencil253.rate_allocation
#print axioms Stencil253.tail_mass
#print axioms Stencil253.one_cut_cost
#print axioms Stencil253.half_information
#print axioms Stencil253.area_swap
#print axioms Stencil253.area_character
#print axioms Stencil253.signed_blocks
#print axioms Stencil253.lazy_shift
#print axioms Stencil253.reset_accounting
#print axioms Stencil253.outside_reveal
