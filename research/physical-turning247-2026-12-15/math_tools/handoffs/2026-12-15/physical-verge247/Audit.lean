import Mathlib.Tactic.Abel
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite scalar and summation identities used in VRG.
   No assertions on the existence of the field, entropy input, or limits. -/
noncomputable section
namespace Verge247

-- A, B, C and D denote nested lists of marginal logarithms.
def md (ab a b o : ℝ) : ℝ := ab + o - a - b

theorem chain (abc ab ac a bc b c o : ℝ) :
    md abc a bc o = md ab a b o + md abc ab bc b ∧
    md abc a bc o = md ac a c o + md abc ac bc c := by
  unfold md
  constructor <;> ring

theorem add_pins (full wyf wf yf f xyf : ℝ) :
    md full wf xyf f = md wyf wf yf f + md full wyf xyf yf := by
  unfold md
  ring

theorem theta_balance (s q p : ℝ) (hs : 0 < s) (hq : 0 < q)
    (hp : s < p) (hsp : 0 < p) :
    (1/s - 1/q)/(1/s - 1/p) = p*(q-s)/(q*(p-s)) := by
  have hn : 0 < p-s := by linarith
  have hd : 0 < 1/s - 1/p := sub_pos.mpr (one_div_lt_one_div_of_lt hs hp)
  field_simp

theorem theta_bounds (s q p : ℝ) (hs : 0 < s) (hsq : 2*s ≤ q)
    (hqp : q ≤ p) :
    1/2 ≤ p*(q-s)/(q*(p-s)) ∧ p*(q-s)/(q*(p-s)) ≤ 1 := by
  have hq : 0 < q := by linarith
  have hp : 0 < p := by linarith
  have hd : 0 < q*(p-s) := mul_pos hq (by linarith)
  constructor
  · apply (le_div_iff₀ hd).mpr
    linarith only [mul_le_mul_of_nonneg_left hsq hp.le, mul_pos hq hs]
  · apply (div_le_iff₀ hd).mpr
    linarith only [mul_le_mul_of_nonneg_right hqp hs.le]

theorem replica_volume (d₀ d₁ s R t v c : ℝ)
    (ht : 0 < t) (hR : 0 < R) (hv : 0 < v)
    (h : d₁ ≤ c*(R/t)*(d₀+s)) :
    d₁/(R*v) ≤ c*(d₀/(t*v)+s/(t*v)) := by
  apply (div_le_iff₀ (mul_pos hR hv)).mpr
  refine h.trans_eq ?_
  field_simp

theorem replica_cost (p t cost d v b : ℝ)
    (hp : 0 < p) (h : p*t ≤ cost*(d+v))
    (hd : d+v ≤ p*b) (hc : 0 ≤ cost) : t ≤ cost*b := by
  apply le_of_mul_le_mul_left _ hp
  linarith only [h, mul_le_mul_of_nonneg_left hd hc]

theorem shell_absorb (e f h d c : ℝ)
    (hc : 0 ≤ c) (he : e ≤ f+c*h)
    (hh : h ≤ 2*d) (hd : c*d ≤ f/2) : e ≤ 2*f := by
  linarith only [he, hd, mul_le_mul_of_nonneg_left hh hc]

theorem mixed_collar (d d' r x y : ℝ)
    (hx : d ≤ x) (hy : y < d') (hg : d'+8*r ≤ d) : 8*r < x-y := by
  linarith

theorem throat (r h t : ℝ) (hr : 0 < r) (hh : h ≤ r/100)
    (ht : t ≤ h) : t + 2*r < 3*r := by linarith

theorem tube_charge (r a c : ℝ) (hr : 0 < r) :
    (c/r^3)*(a*r^4) = c*a*r := by field_simp

theorem project_center (before full rest charge err : ℝ)
    (h₁ : before ≤ full) (h₂ : full = rest + charge)
    (h₃ : charge ≤ err) : before ≤ rest + err := by linarith

theorem fresh_seeds (iy iyn inc n other : ℝ)
    (h₁ : iyn = iy + inc) (h₂ : iyn = n + other)
    (hi : 0 ≤ inc) (hn : n = 0) : iy ≤ other := by linarith

theorem conditional_symbol (start e full rest q code noise cap : ℝ)
    (h₁ : start ≤ full + e) (h₂ : full ≤ rest + q)
    (h₃ : q ≤ code + noise) (h₄ : code ≤ cap) :
    start ≤ rest + cap + (e + noise) := by linarith

theorem color_guard (a d x y : ℝ) (ha : 0 < a) (hd : d < a/8)
    (hx : x ≤ a/4) (hy : y ≤ x+d) : y < a := by linarith

theorem local_cover (A C : ℕ → ℝ) (n : ℕ) (e : ℝ)
    (h : ∀ i < n, A i ≤ A (i+1)+e+C i) :
    A 0 ≤ A n + n*e + ∑ i ∈ Finset.range n, C i := by
  induction n with
  | zero => simp
  | succ n ih =>
    have h₁ := ih (fun i hi => h i (Nat.lt_succ_of_lt hi))
    rw [Finset.sum_range_succ, Nat.cast_succ]
    linarith only [h₁, h n (Nat.lt_succ_self n)]

theorem gap_entry (d mw xm xw total extra : ℝ)
    (h₁ : d = mw + xm) (h₂ : total = xw + xm)
    (hx : 0 ≤ xw) (hm : total ≤ extra) :
    d ≤ mw + extra := by linarith

-- The arguments are sums of individual entropies and joint entropies.
theorem total_correlation (s sx j jx : ℝ) :
    s - sx = (j - jx) + (s - j) - (sx - jx) := by ring

theorem conditional_difference (q a b x y t t' v v' : ℝ)
    (ha : q*a = x + t - v) (hb : q*b = y + t' - v')
    (hv : v' ≤ v) (hy : 0 ≤ y) :
    q*(a-b) ≤ x+t-t' := by linarith

theorem end_loss (n d : ℕ) (f : ℕ → ℝ) :
    ∑ i ∈ Finset.range n, (f (d+i) - f i) =
    ∑ i ∈ Finset.range d, (f (n+i) - f i) := by
  have h₁ := Finset.sum_range_add f d n
  have h₂ := Finset.sum_range_add f n d
  rw [Nat.add_comm d n] at h₁
  rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib]
  linarith

theorem mean_increment (n d : ℕ) (q H K : ℝ) (f a : ℕ → ℝ)
    (hf : ∀ i, 0 ≤ f i) (hu : ∀ i, f i ≤ K)
    (ha : ∀ i < n, q*a i ≤ H + (f (d+i) - f i)) :
    q * (∑ i ∈ Finset.range n, a i) ≤ n*H + d*K := by
  have h₁ := Finset.sum_le_sum (s := Finset.range n)
    (fun i hi => ha i (Finset.mem_range.mp hi))
  have h₂ : ∑ i ∈ Finset.range d, (f (n+i) - f i) ≤
             ∑ _i ∈ Finset.range d, K := by
    exact Finset.sum_le_sum (fun i _ => sub_le_self _ (hf i) |>.trans (hu (n+i)))
  rw [← Finset.mul_sum, Finset.sum_add_distrib, end_loss] at h₁
  simp only [Finset.sum_const, Finset.card_range, nsmul_eq_mul] at h₁ h₂
  exact h₁.trans (add_le_add_right h₂ _)

theorem area_gain (a q s h c : ℝ) (hs : 0 < s)
    (ha : a ≤ (1/q+h)*s^3)
    (hr : 1/q+h ≤ c/s) : a ≤ c*s^2 := by
  refine ha.trans ((mul_le_mul_of_nonneg_right hr (by positivity)).trans_eq ?_)
  field_simp

theorem geometric_steps (f : ℕ → ℝ) (n : ℕ) (C : ℝ)
    (h : ∀ i < n, f i - f (i+1) ≤ C*(1/4:ℝ)^i) :
    f 0 - f n ≤ 4/3*C*(1-(1/4:ℝ)^n) := by
  induction n with
  | zero => simp
  | succ n ih =>
    have h₁ := ih (fun i hi => h i (Nat.lt_succ_of_lt hi))
    rw [pow_succ]
    linarith only [h₁, h n (Nat.lt_succ_self n)]

theorem two_covers (a e : ℝ) (n m : ℕ) (f : ℕ → ℝ) (g : ℕ → ℕ → ℝ)
    (ha : a ≤ n*e + ∑ i ∈ Finset.range n, f i)
    (hf : ∀ i < n, f i ≤ m*e + ∑ l ∈ Finset.range m, g i l) :
    a ≤ n*(1+(m:ℝ))*e + ∑ i ∈ Finset.range n, ∑ l ∈ Finset.range m, g i l := by
  have h := Finset.sum_le_sum (s := Finset.range n)
    (fun i hi => hf i (Finset.mem_range.mp hi))
  rw [Finset.sum_add_distrib] at h
  simp only [Finset.sum_const, Finset.card_range, nsmul_eq_mul] at h
  linarith only [ha, h]

theorem bit_pairs (k : ℕ) (f : ℕ → ℕ → ℝ) (b : ℝ)
    (h : ∀ i < k, ∀ j < k, f i j ≤ b) :
    ∑ i ∈ Finset.range k, ∑ j ∈ Finset.range k, f i j ≤ k^2*b := by
  have ht : (∑ i ∈ Finset.range k, ∑ j ∈ Finset.range k, f i j) ≤
      ∑ _i ∈ Finset.range k, ∑ _j ∈ Finset.range k, b :=
    Finset.sum_le_sum (fun i hi => Finset.sum_le_sum
      (fun j hj => h i (Finset.mem_range.mp hi) j (Finset.mem_range.mp hj)))
  simp only [Finset.sum_const, Finset.card_range, nsmul_eq_mul] at ht
  linarith only [ht]

theorem cost_powers (u : ℝ) : u^6*(u^18)^2 = u^42 := by ring

theorem cap_bounds (v f g : ℝ) (h₁ : -v ≤ f) (h₂ : f ≤ v)
    (h₃ : -v ≤ g) (h₄ : g ≤ v) :
    -(2*v) ≤ f-g ∧ f-g ≤ 2*v := by constructor <;> linarith

theorem cap_chain (f g a b : ℝ) (ha : g ≤ a) (hb : f-g ≤ b) :
    f ≤ a+b := by linarith

theorem normalize_slice (z w : ℝ) (hw : w ≠ 0) :
    w*(z/w) = z := by field_simp

theorem cap_iterate (v : ℝ) :
    2*(2*(2*(2*v))) = 16*v ∧ 2*(2*(16*v)) = 64*v := by
  constructor <;> ring

theorem cap_penalty (f c g : ℝ) (h : f-c ≤ g) (hc : c ≤ 0) :
    f ≤ g := by linarith

theorem cap_event (v p loss j n e s : ℝ) (hv : 0 < v)
    (hj : v*p - loss ≤ j) (hs : j ≤ n*e+s) :
    p ≤ (n*e+s+loss)/v := by
  apply (le_div_iff₀ hv).mpr
  linarith

theorem posterior_variance (z q : ℝ) (hq : 0 < q) (hu : q < 1) :
    z*(z/q-1) + (1-z)*((1-z)/(1-q)-1) =
    (z-q)^2/(q*(1-q)) := by
  have h : 0 < 1-q := by linarith
  field_simp
  ring

theorem pressure_charge (a b v t : ℝ) (hb : 0 ≤ b)
    (hv : 0 ≤ v) (ht : 0 ≤ t) : t*v*(a-b) ≤ t*v*a :=
  mul_le_mul_of_nonneg_left (sub_le_self _ hb) (mul_nonneg ht hv)

theorem unequal_covers (n m e f : ℝ) :
    n*e + n*(m*f) = n*e + n*m*f := by ring

theorem cubical_cost (u a : ℝ) (ha : 0 < a) :
    (u/a)^3 * a^3 = u^3 := by field_simp

theorem mixed_cost (u r : ℝ) (hu : 0 < u) :
    u*(u^2*r/u^4) + u*u^3*(r/u^4) = (1/u + 1)*r := by
  field_simp

theorem mixed_bits (u : ℝ) : u*u^3*u^2 = u^6 := by ring

theorem one_line {G : Type*} [AddCommGroup G] (w : ℕ) (a b d e : ℕ → G)
    (h : ∀ i < w, b i = a i + d i - d (i+1) + e i) :
    ∑ i ∈ Finset.range w, b i = (∑ i ∈ Finset.range w, a i) +
      d 0 - d w + ∑ i ∈ Finset.range w, e i := by
  induction w with
  | zero => simp
  | succ n ih =>
    have h₁ := ih (fun i hi => h i (Nat.lt_succ_of_lt hi))
    simp only [Finset.sum_range_succ]
    rw [h₁, h n (Nat.lt_succ_self n)]
    abel

theorem box_decode {G : Type*} [AddCommGroup G] (w s : ℕ)
    (b d e : ℕ → ℕ → G)
    (h : ∀ t < s, ∀ i < w, b (t+1) i = b t i + d t i - d t (i+1) + e t i) :
    (∑ i ∈ Finset.range w, b s i) -
      (∑ t ∈ Finset.range s, (d t 0 - d t w)) =
    (∑ i ∈ Finset.range w, b 0 i) +
      ∑ t ∈ Finset.range s, ∑ i ∈ Finset.range w, e t i := by
  induction s with
  | zero => simp
  | succ n ih =>
    have h₁ := ih (fun t ht => h t (Nat.lt_succ_of_lt ht))
    have h₂ := one_line w (b n) (b (n+1)) (d n) (e n) (h n (Nat.lt_succ_self n))
    rw [h₂, Finset.sum_range_succ, Finset.sum_range_succ]
    rw [← add_assoc (∑ i ∈ Finset.range w, b 0 i), ← h₁]
    abel

theorem decoder_tail (p x miss noise prod c r : ℝ) (hp : p ≤ x+miss)
    (hm : miss ≤ noise) (hx : x ≤ c*prod) (hprod : prod ≤ r) (hc : 0 ≤ c) :
    p ≤ noise+c*r := by linarith only [hp, hm, hx, mul_le_mul_of_nonneg_left hprod hc]

theorem positive_tail (mean loss bound neg v p : ℝ) (hm : mean ≤ bound)
    (hl : loss ≤ neg) (hv : 0 < v) (hp : v*p ≤ mean+loss) :
    p ≤ (bound+neg)/v := by
  apply (le_div_iff₀ hv).mpr
  linarith

#print axioms chain
#print axioms add_pins
#print axioms theta_balance
#print axioms theta_bounds
#print axioms replica_volume
#print axioms replica_cost
#print axioms shell_absorb
#print axioms mixed_collar
#print axioms throat
#print axioms tube_charge
#print axioms project_center
#print axioms fresh_seeds
#print axioms conditional_symbol
#print axioms color_guard
#print axioms local_cover
#print axioms gap_entry
#print axioms total_correlation
#print axioms conditional_difference
#print axioms end_loss
#print axioms mean_increment
#print axioms area_gain
#print axioms geometric_steps
#print axioms two_covers
#print axioms bit_pairs
#print axioms cost_powers
#print axioms cap_bounds
#print axioms cap_chain
#print axioms normalize_slice
#print axioms cap_iterate
#print axioms cap_penalty
#print axioms cap_event
#print axioms posterior_variance
#print axioms pressure_charge
#print axioms unequal_covers
#print axioms cubical_cost
#print axioms mixed_cost
#print axioms mixed_bits
#print axioms one_line
#print axioms box_decode
#print axioms decoder_tail
#print axioms positive_tail

end Verge247
