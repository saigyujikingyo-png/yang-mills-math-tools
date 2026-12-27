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
namespace Annuli226

open Finset


theorem stopped_identity (A L P N : ℝ) (h : L=P-N) (s : L ≤ A) (v : N ≤ 1/Real.exp 1) :
    P ≤ A+1/Real.exp 1 := by linarith

theorem lift_tail (X Y Z W ℓ v s : ℝ)
    (id : ℓ-X=Y+Z-W) (h : v+3*s<X) (p : -s≤Y) (q : -s≤Z) (r : W≤s) :
    v<ℓ := by linarith

theorem two_laws (I q r b : ℝ) (h : I=q-r) : (q-b)-I=r-b := by linarith

theorem average_stopped (B C D t : ℝ) (h : 0<t) (e : B*t≤C) (f : C≤D) :
    B ≤ D/t := by rw [le_div_iff₀ h]; linarith

theorem binary_mass (p : ℝ) : (1+p)/2+(1-p)/2=1 := by ring

theorem safe_interval (p : ℝ) (s : -(3:ℝ)/4≤p) (t : p≤3/4) :
    7/16≤1-p^2 := by nlinarith [mul_nonneg (sub_nonneg.mpr s) (sub_nonneg.mpr t)]

theorem tilt_identity (q p : ℝ) (s : -(1:ℝ)<p) (t : p<1) :
    (1+q)^2/(2*(1+p))+(1-q)^2/(2*(1-p))=1+(q-p)^2/(1-p^2) := by
  have h1 : 0<1+p := by linarith
  have h2 : 0<1-p := by linarith
  rw [show 1-p^2=(1+p)*(1-p) by ring]
  field_simp
  ring

theorem tilt_price (q p : ℝ) (s : -(3:ℝ)/4≤p) (t : p≤3/4) :
    (q-p)^2/(1-p^2) ≤ 16*(q-p)^2/7 := by
  have h := safe_interval p s t
  rw [div_le_iff₀ (by linarith : 0<1-p^2)]
  nlinarith only [mul_le_mul_of_nonneg_left h (sq_nonneg (q-p))]

theorem binary_budget (u L I D t s : ℝ) (e : I - L ≤ 3*s)
    (c : L ≤ u+16*D/7) (p : D ≤ t) (h : 16*t/7+4*s<I) : s<u := by linarith

theorem double_bound (x y ε : ℝ) (h : |x|≤ε) (k : |y|≤ε) :
    |x-y|≤2*ε := by
  obtain ⟨_,_⟩ := abs_le.mp h
  obtain ⟨_,_⟩ := abs_le.mp k
  rw [abs_le]
  constructor <;> linarith

theorem elementary_tail (x v : ℝ) (h : |x|≤4*v) :
    x^2≤16*v^2 := by
  obtain ⟨h₁,h₂⟩ := abs_le.mp h
  nlinarith [mul_nonneg (sub_nonneg.mpr h₁) (sub_nonneg.mpr h₂)]

theorem power_cut (e k B : ℝ) (h : k^3*e^2 ≤ 1) (s : 0≤B) :
    (4*e)^2*(B*k^3) ≤ 16*B := by nlinarith only [mul_le_mul_of_nonneg_left h s]

theorem square_lift (x y a b : ℝ) (e : x≤y+a) (f : y≤b) (g : 0≤x) :
    x^2≤(a+b)^2 := by
  have h : x≤a+b := by linarith
  exact pow_le_pow_left₀ g h 2

theorem bit_aff (a b u : ℝ) (h : ((a-b)/2)^2≤2*(1-u)) :
    (a-b)^2/8 ≤ 1-u := by linarith

theorem tail_reversal (L I Y v s t T : ℝ) (e : I-L=Y) (f : -s≤Y)
    (g : I≤v) (h : t<T) : -(v+s)/2+t/8 < -L/2+T/8 := by linarith

theorem row_cost (x b q t : ℝ) (e : b≤q+t) (g : b≥x) :
    x-q≤t := by linarith

theorem square_hinge (r a : ℝ) (h : r≥a) (g : 2*a≥r) :
    a^2/2≥r^2/8 := by nlinarith [mul_nonneg (show 0≤2*a-r by linarith)
                                                    (show 0≤2*a+r by linarith)]

theorem weak_hit (x a u : ℝ) (e : x < a/4) (h : a/2≤x+u) : a/4<u := by linarith

theorem strong_miss (x a u : ℝ) (e : x ≥ a) (h : x<a/2+u) : a/2<u := by linarith

theorem early_radius (x a : ℝ) (e : a/4≤x) : 0≤x-a/4 := by linarith

theorem geo_cap (x a : ℝ) (g : 0≤a) (h : a≤4*x) :
    4*a^2/3≤64*x^2/3 := by nlinarith [mul_nonneg (sub_nonneg.mpr h)
                                                   (show 0≤4*x+a by linarith)]

theorem two_levels (a : ℝ) : a^2=16*(a/4)^2 := by ring

theorem weak_exponent (n a : ℝ) (t : 128≤n*a^2) :
    4≤n*(a/4)^2/2 := by linarith

theorem strong_exponent (n a : ℝ) (t : 128≤n*a^2) :
    16≤n*(a/2)^2/2 := by linarith

theorem weak_count (a R m : ℝ) (t : m*a^2≤R) :
    m*(a^2+(2*a)^2)≤5*R := by linarith


theorem reached (p t u : ℝ) (h : t≤u) (s : 0≤p) : 16*p*t≤16*(p*u) := by
  nlinarith [mul_le_mul_of_nonneg_left h s]

theorem budget_entry (s t u : ℝ) (a : s≤2) (b : t≤16*s) (c : u≤5) :
    s+t+u≤39 := by linarith

theorem trial_count (J H C : ℝ) :
    2*(J+1)*(129*C)+39*(516*H*C)=(258*(J+1)+20124*H)*C := by ring

theorem aux_time (m A : ℝ) (p : A≤m) (q : 0<A) : 1≤m/A :=
  (one_le_div q).mpr p

theorem weight_shift (h w z : ℝ) (t : h ≤ w+z) :
    h^2≤(w+z)^2 ∨ h≤0 := by
  by_cases p : h≤0
  · exact Or.inr p
  · exact Or.inl (pow_le_pow_left₀ (le_of_not_ge p) t 2)

theorem root_one (t : ℝ) (z : 0≤t) :
    (8*t)*((1+2*t)/2)*(3/(4*(1+2*t)))=3*t := by
  have : 0<1+2*t := by linarith
  field_simp
  ring

theorem root_two (t : ℝ) (z : 2*t<1) :
    (8*t)*((1-2*t)/2)*(1/(4*(1-2*t)))=t := by
  have : 0<1-t*2 := by linarith
  field_simp
  ring

theorem root_closed (t : ℝ) : (1+2*t)/2-3*t=(1-2*t)/2-t := by ring

theorem root_open (t : ℝ) (z : 0<t) :
    (3*t-t)/2/(3*t+t)=1/4 := by field_simp; ring

theorem root_mean (t : ℝ) :
    4*t*((1-t)/4+t^2)+(1-4*t)*t^2=t := by ring

theorem root_risk (t : ℝ) :
    4*t*((1-t)/4+t^2)^2+(1-4*t)*t^4-t^2=
      4*t*(1-4*t)*((1-t)/4)^2 := by ring

theorem rare_close (t : ℝ) (h : 0≤t) (k : 8*t≤1) :
    t^2≤4*t*((1-t)/4+t^2)^2+(1-4*t)*t^4 := by
  have e := root_risk t
  have f : 0≤4*t*(1-4*t)*((1-t)/4)^2 :=
    mul_nonneg (mul_nonneg (by linarith) (by linarith)) (sq_nonneg _)
  linarith

theorem static_var (m t : ℝ) (a : m*t^3=1) : m*t^4=t := by
  linear_combination t*a

theorem far_union (x p s q : ℝ) (a : x≤p+s) (b : p≤q) : x≤q+s := by linarith

/- Product likelihood and reverse replay in finite arrays. -/
theorem posterior_telescope {ι : Type*} (s : Finset ι) (a b c : ι → ℝ) :
    (∑ i ∈ s, (a i-c i)) =
    (∑ i ∈ s, (a i-b i)) + (∑ i ∈ s, (b i-c i)) := by
  rw [← sum_add_distrib]
  apply sum_congr rfl
  intro i _
  ring

theorem replay_column {ι : Type*} (s : Finset ι) (p k : ι → ℝ) (u : ℝ) (h : 0<u)
    (e : ∑ i ∈ s, p i*k i=u) : (∑ i ∈ s, p i*k i/u)=1 := by
  rw [← sum_div, e, div_self (ne_of_gt h)]

theorem multiplier_inverse {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (e : ∑ i ∈ s, p i=1) (h : ∀ i ∈ s, 0<q i) :
    (∑ i ∈ s, q i*(p i/q i))=1 := by
  refine Eq.trans ?_ e
  apply sum_congr rfl
  intro i hi
  rw [mul_div_cancel₀ _ (ne_of_gt (h i hi))]

theorem under_control {ι : Type*} (s : Finset ι) (w c p : ι → ℝ)
    (a : ∀ i ∈ s, 0≤p i) (b : ∀ i ∈ s, w i≤c i) :
    (∑ i ∈ s, p i*w i) ≤ (∑ i ∈ s, p i*c i) :=
  sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (b i hi) (a i hi))

theorem support_cut {ι : Type*} (s : Finset ι) (a : ι → ℝ) (p : ℝ)
    (h : ∀ i ∈ s, a i ^ 2 ≤ p) :
    ∑ i ∈ s, a i ^2 ≤ s.card*p := by
  have e := sum_le_sum h
  simpa using e


theorem shifted_cost (v t s : ℝ) :
    (-(v+s)/2+t/8)*(2/3)+(v+s)*(1/3)=t/12 := by ring

theorem null_erase (i j p r t : ℝ) (a : i-j=p+r+t) (s : ℝ)
    (b : j+2*s < i) : s< (p+r+t)/2 := by linarith

theorem double_idle (x y : ℝ) : (x+y)/2-x/2=y/2 := by ring

theorem anchor_triple (x y z g h : ℝ) (a : x=y+z+g-h)
    (u : ℝ) (k : -u≤h) : x≤y+z+g+u := by linarith

theorem variance_gap (t x : ℝ) (a : 0≤t) (b : t≤1/2)
    (s : x≤1/(2*(1-t^2))) : x ≤ 2/3 := by
  have h : 1-t^2 ≥ 3/4 := by nlinarith
  apply le_trans s
  rw [div_le_iff₀ (by linarith : 0<2*(1-t^2))]
  linarith

theorem streamed_threshold (x a N : ℝ) (h : 0<N) (w : x<a/4) (z : 0≤a) :
    (x-a/2)*N<1 := by
  nlinarith [mul_nonpos_of_nonpos_of_nonneg (show x-a/2≤0 by linarith) (le_of_lt h)]

theorem stream_budget (w h p : ℝ) :
    128*(34+8*h*p)*w=4352*w+1024*h*p*w := by ring

theorem stream_cost (m H w j p : ℝ) (hj : 0≤H) (hw : w≤4*m)
    (hp : p≤1) (z : 0≤w) :
    4352*j*m+1024*H*p*w ≤ (4352*j+4096*H)*m := by
  have h : p*w≤4*m := by nlinarith
  nlinarith only [mul_le_mul_of_nonneg_left h hj]

theorem stream_center (x : ℝ) (a : 1 < x) : 25 < x^2*2^5 := by nlinarith

theorem stream_geo : (1:ℝ)+2+2^2+2^3+2^4=31 := by norm_num

theorem sharp_binom (n : ℝ) (h : 0≤n) :
    (2*n+1)^2*(n+2)≤(2*n+2)^2*(n+1) := by nlinarith

theorem binom_ratio (n r : ℝ) (h : 0≤r) (k : r≤n) :
    1-(n-r)/(n+r+1)=(2*r+1)/(n+r+1) := by
  have : 0<n+r+1 := by linarith
  field_simp
  ring

theorem binom_power (n r : ℝ) (a : 0<n) (b : 0≤r) (e : r≤n) :
    r^2/n - 2*r^2/(2*n+1)≤1/2 := by
  have : 0<2*n+1 := by linarith
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr e) (add_nonneg b (le_of_lt a))]

theorem power_margin : 11+2*(5478:ℝ)/1000+1/100<22 := by norm_num

theorem root_margin : (30:ℝ)<(5478/1000:ℝ)^2 := by norm_num

theorem chord_average (r : ℝ) : (36-r^2)/2≤6*(6-r) := by nlinarith [sq_nonneg (6-r)]

theorem pair_chord (r : ℝ) : 6*(6-r)-(6-r)=5*(6-r) := by ring

theorem gram_sum (a b : ℝ) : (a+b)^2≤2*(a^2+b^2) := by nlinarith [sq_nonneg (a-b)]

#print axioms stopped_identity
#print axioms lift_tail
#print axioms two_laws
#print axioms average_stopped
#print axioms binary_mass
#print axioms safe_interval
#print axioms tilt_identity
#print axioms tilt_price
#print axioms binary_budget
#print axioms double_bound
#print axioms elementary_tail
#print axioms power_cut
#print axioms square_lift
#print axioms bit_aff
#print axioms tail_reversal
#print axioms row_cost
#print axioms square_hinge
#print axioms weak_hit
#print axioms strong_miss
#print axioms early_radius
#print axioms geo_cap
#print axioms two_levels
#print axioms weak_exponent
#print axioms strong_exponent
#print axioms weak_count
#print axioms reached
#print axioms budget_entry
#print axioms trial_count
#print axioms aux_time
#print axioms weight_shift
#print axioms root_one
#print axioms root_two
#print axioms root_closed
#print axioms root_open
#print axioms root_mean
#print axioms root_risk
#print axioms rare_close
#print axioms static_var
#print axioms far_union
#print axioms posterior_telescope
#print axioms replay_column
#print axioms multiplier_inverse
#print axioms under_control
#print axioms support_cut
#print axioms shifted_cost
#print axioms null_erase
#print axioms double_idle
#print axioms anchor_triple
#print axioms variance_gap
#print axioms streamed_threshold
#print axioms stream_budget
#print axioms stream_cost
#print axioms stream_center
#print axioms stream_geo
#print axioms sharp_binom
#print axioms binom_ratio
#print axioms binom_power
#print axioms power_margin
#print axioms root_margin
#print axioms chord_average
#print axioms pair_chord
#print axioms gram_sum

end Annuli226
