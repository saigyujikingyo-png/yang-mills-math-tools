import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.BigOperators.GroupWithZero.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.SpecialFunctions.Log.Basic

/- Scalar parts of HLW. No Wilson measure or limiting argument is formalized. -/
namespace HolWind245
noncomputable section
open Finset
variable {ι : Type*}

theorem character_step {d b k r : ℝ} (hd : 1 ≤ d) (hb : 0 ≤ b)
    (ku : k ≤ 6*b) (hr : r ≤ 1)
    (h : (2*d+1)*r ≤ 2*k*(1-r)) (hp : 0 ≤ r) :
    r ≤ 4*b/(1+4*b) := by
  apply (le_div_iff₀ (by positivity : 0 < 1+4*b)).mpr
  nlinarith [mul_nonneg (sub_nonneg.mpr hd) hp,
    mul_nonneg (sub_nonneg.mpr ku) (sub_nonneg.mpr hr)]

theorem four_marginals {a b c d e : ℝ}
    (ha : |a| ≤ e) (hb : |b| ≤ e) (hc : |c| ≤ e) (hd : |d| ≤ e) :
    |a+b-c-d| ≤ 4*e := by
  rw [abs_le] at *
  constructor <;> linarith

theorem center_sign {a b c d : ℝ} (ha : a*a = 1) (hb : b*b = 1)
    (hc : c*c = 1) (h : a*b*c*d = 1) : d = a*b*c := by
  calc
    d = a*b*c*(a*b*c*d) := by
      calc
        d = (a*a)*(b*b)*(c*c)*d := by rw [ha, hb, hc]; ring
        _ = _ := by ring
    _ = a*b*c := by rw [h, mul_one]

theorem cross_entropy (m r a b : ℝ) :
    2*(m+r) = (m+a-b)+(m+b-a)+(r-a+b)+(r+a-b) := by ring

theorem exchange_fee {x y H : ℝ} (h : x ≤ (1+x)*y)
    (hy : 0 ≤ y) (hx : x ≤ H) : x ≤ (1+H)*y :=
  h.trans (mul_le_mul_of_nonneg_right (by linarith) hy)

theorem marked_average {p u v a : ℝ}
    (hp : 0 < p) (ha : 0 ≤ a) (h : p*u + a ≤ v) : u ≤ v/p := by
  apply (le_div_iff₀ hp).mpr
  nlinarith

theorem score_chain {a b d i j v r t l m n w : ℝ}
    (h : v = a+r-l) (k : v = b+t-m)
    (hd : i = d+n) (hc : a+b = d+j-w) :
    j = 2*v-i-r-t+l+m+n+w := by linarith

theorem erase_bits {j j' a b u R : ℝ} (h : j = j'+a+b)
    (ha : a ≤ u+R) (hb : b ≤ u+R) : j-2*u-2*R ≤ j' := by linarith

theorem escape_on_band {j j' v s r t l m n w u R δ b : ℝ}
    (h : j = 2*v-s-r-t+l+m+n+w) (k : j-2*u-2*R ≤ j')
    (hr : r ≤ u) (ht : t ≤ u) (hl : -u ≤ l) (hm : -u ≤ m)
    (hn : -u ≤ n) (hw : -u ≤ w)
    (hs : s-v < (1-δ)*v) (hb : b+8*u+2*R ≤ δ*v) : b < j' := by
  nlinarith

theorem log_potential_step {v w H G h : ℝ} (hv : 0 < v) :
    (v*H-w*G-(G+h)*(v-w))/v = H-G-h*(1-w/v) := by
  field_simp
  ring

theorem large_drop_ratio {s t δ L : ℝ} (hL : 0 < L) (hδ : δ ≤ 1)
    (ht : L ≤ t) (hs : (1-δ)*t ≤ s-t) :
    (1+(2-δ)*L)/(1+L) ≤ (1+s)/(1+t) := by
  apply (div_le_div_iff₀ (by linarith : 0 < 1+L) (by linarith : 0 < 1+t)).mpr
  nlinarith [mul_nonneg (sub_nonneg.mpr hδ) (sub_nonneg.mpr ht),
    mul_le_mul_of_nonneg_left hs hL.le]

theorem large_drop_log {s t δ L x : ℝ} (hL : 0 < L) (hδ : δ ≤ 1)
    (ht : L ≤ t) (hs : (1-δ)*t ≤ s-t) (hx : 0 ≤ x) :
    Real.log ((1+(2-δ)*L)/(1+L)) - 1/(1+L) ≤
      Real.log ((1+s)/(1+t)) - (1-x)/(1+t) := by
  apply sub_le_sub
  · apply Real.log_le_log _ (large_drop_ratio hL hδ ht hs)
    have : 0 < 2-δ := by linarith
    positivity
  · apply (div_le_div_iff₀ (by linarith : 0 < 1+t) (by linarith : 0 < 1+L)).mpr
    nlinarith [mul_nonneg hx hL.le]

theorem potential_sum (u p : ℕ → ℝ) (c : ℝ)
    (h : ∀ i, c*p i ≤ u i-u (i+1)) (n : ℕ) :
    c*(∑ i ∈ range n, p i) ≤ u 0-u n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, mul_add]
    linarith [h n]

theorem bad_count (s : Finset ι) (p : ι → ℝ) {η r : ℝ}
    (h : ∀ i ∈ s, η ≤ p i+r) :
    (s.card : ℝ)*(η-r) ≤ ∑ i ∈ s, p i := by
  calc
    _ = ∑ _i ∈ s, (η-r) := by rw [sum_const, nsmul_eq_mul]
    _ ≤ _ := sum_le_sum fun i hi => by linarith [h i hi]

theorem restricted_loss {d e g u v r a : ℝ} (h : g ≤ d)
    (he : e ≤ u+r) (hf : e ≤ v+r)
    (hl : a*g ≤ max (g-u) (g-v)) (ha : a ≤ 1) :
    e ≤ (1-a)*d+r := by
  rcases le_max_iff.mp hl with q | q <;>
    nlinarith [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr h)]

theorem two_projection_loss {g u v : ℝ} :
    ((g-u)+(g-v))/2 = g-(u+v)/2 := by ring

theorem posterior_step {d e u v r a K L : ℝ}
    (h : u+v ≤ 2*(1-a)*(d+L)) (he : e ≤ u+r) (hf : e ≤ v+r)
    (hl : (1-a)*L ≤ a*K) : e-K ≤ (1-a)*(d-K)+r := by
  nlinarith

theorem noisy_product (d a r : ℕ → ℝ)
    (ha : ∀ i, 0 ≤ a i) (ht : ∀ i, a i ≤ 1) (hr : ∀ i, 0 ≤ r i)
    (h : ∀ i, d (i+1) ≤ (1-a i)*d i+r i) (n : ℕ) :
    d n ≤ (∏ i ∈ range n, (1-a i))*d 0 + ∑ i ∈ range n, r i := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [prod_range_succ, sum_range_succ]
    have hx := mul_le_mul_of_nonneg_left ih (sub_nonneg.mpr (ht n))
    have hz := mul_nonneg (ha n) (sum_nonneg (s := range n) (fun i _ => hr i))
    linarith [h n]

theorem half_mass (s : Finset ι) (p r : ι → ℝ) (b : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hr : ∀ i ∈ s, b ≤ r i) :
    (∑ i ∈ s, p i)*b ≤ ∑ i ∈ s, p i*r i := by
  rw [sum_mul]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hr i hi) (hp i hi)

theorem ratio_to_defect {a b d e x : ℝ} (hb : 0 < b)
    (h : d ≤ e-a*b) (k : e-d ≤ x*b) : a ≤ x := by
  by_contra! h'
  nlinarith [mul_pos (sub_pos.mpr h') hb]

theorem many_score {n t s x j r e w l : ℝ}
    (h : x = n*t-r+l) (k : x = s-e+j-w) :
    j = n*t-s-r+l+e+w := by linarith

theorem many_escape {n t s x j b δ : ℝ}
    (h : j = n*t-s-x) (hs : s < (1-δ)*n*t)
    (hb : (n-1)*b+x ≤ δ*n*t) : (n-1)*b < j := by nlinarith

theorem many_projection {n s t a j r u v K : ℝ} (hn : 0 < n)
    (ht : n*(t-r) ≤ j) (hj : j ≤ n*(1-a)*(s+u))
    (hu : (1-a)*u ≤ a*K) (hv : v = t-K) :
    v ≤ (1-a)*(s-K)+r := by
  have h1 : t-r ≤ (1-a)*(s+u) :=
    (mul_le_mul_iff_right₀ hn).mp (by linarith)
  nlinarith

theorem many_drop {n t δ L : ℝ} (hL : 0 < L) (ht : L ≤ t)
    (hn : 0 < n) (hd : δ < 1) :
    n*(1-δ)*L/(1+L) ≤ (1+n*(1-δ)*t)/(1+t) := by
  apply (div_le_div_iff₀ (by linarith : 0 < 1+L) (by linarith : 0 < 1+t)).mpr
  have hx := mul_nonneg (mul_nonneg hn.le (sub_nonneg.mpr hd.le))
                          (sub_nonneg.mpr ht)
  linarith

theorem short_report_budget (d a r : ℕ → ℝ) {W ρ : ℝ}
    (hW : 0 ≤ W) (hp : 0 < ρ)
    (ha : ∀ i, ρ ≤ a i) (ht : ∀ i, a i ≤ 1) (hr : ∀ i, 0 ≤ r i)
    (h : ∀ i, d (i+1) ≤ (1-a i)*d i+W+r i) (n : ℕ) :
    d n ≤ (∏ i ∈ range n, (1-a i))*d 0 + W/ρ + ∑ i ∈ range n, r i := by
  induction n with
  | zero => simp [div_nonneg hW hp.le]
  | succ n ih =>
    rw [prod_range_succ, sum_range_succ]
    have hx := mul_le_mul_of_nonneg_left ih (sub_nonneg.mpr (ht n))
    have hz := mul_nonneg (hp.le.trans (ha n))
      (sum_nonneg (s := range n) (fun i _ => hr i))
    have hw := mul_le_mul_of_nonneg_right (ha n) (div_nonneg hW hp.le)
    rw [mul_div_cancel₀ _ hp.ne'] at hw
    linarith [h n]

theorem periodic_slope {s r K : ℝ} (hr : 0 < r)
    (hp : s*r-K*r^2/2 ≤ 0) (hm : -s*r-K*r^2/2 ≤ 0) :
    |s| ≤ K*r/2 := by
  rw [abs_le]
  constructor <;> apply (mul_le_mul_iff_left₀ hr).mp <;> nlinarith

theorem finite_discrimination {s t d a r : ℝ}
    (hd : d ≤ s) (ha : a ≤ d) (ht : t ≤ a+r/2) :
    0 ≤ d-a ∧ d-a ≤ s-t+r/2 := by
  constructor <;> linarith

#print axioms finite_discrimination
#print axioms periodic_slope
#print axioms short_report_budget
#print axioms many_score
#print axioms many_escape
#print axioms many_projection
#print axioms many_drop
#print axioms character_step
#print axioms four_marginals
#print axioms center_sign
#print axioms cross_entropy
#print axioms exchange_fee
#print axioms marked_average
#print axioms score_chain
#print axioms erase_bits
#print axioms escape_on_band
#print axioms log_potential_step
#print axioms large_drop_ratio
#print axioms large_drop_log
#print axioms potential_sum
#print axioms bad_count
#print axioms restricted_loss
#print axioms two_projection_loss
#print axioms posterior_step
#print axioms noisy_product
#print axioms half_mass
#print axioms ratio_to_defect
end
end HolWind245
