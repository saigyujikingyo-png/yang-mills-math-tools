import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite algebra in LFD. No claim about infinite-dimensional limits in this file. -/
noncomputable section
namespace LatticeFold257

open Finset
variable {ι : Type*} {a b c d e h k m n p q r t u v w x y z : ℝ}

/- LFD3, LFD4. -/
theorem along_edge {K : Type*} [Field K] (r s u : K)
    (hu : u ≠ 0) (hm : r*u = u*s) : r = s :=
  mul_right_cancel₀ hu (hm.trans (mul_comm u s))

theorem missed_mass : a - x + y = ((a+b) - ((x-y) - ((a-x)-(b-y))))/2 := by
  ring

theorem tests_two_sides {R : Type*} [Ring R] (E A : R) :
    E*A*E-A = (E*A-A)*E + (A*E-A) := by noncomm_ring

theorem complementary_fold {R : Type*} [Ring R] (E A : R) :
    (1-E)*A*(1-E) = A-E*A-A*E+E*A*E := by noncomm_ring

/- LFD6, LFD7 and the two trace substitutions. -/
theorem reflected_modulus (a b : ℝ) :
    a*a-b*(-b) = a^2+b^2 ∧ a*(-b)+b*a=0 := by
  constructor <;> ring

theorem cs_cost (s : Finset ι) (f g : ι → ℝ)
    (hf : ∑ i ∈ s, f i ^ 2 ≤ a) (hg : ∑ i ∈ s, g i ^ 2 ≤ b) :
    (∑ i ∈ s, f i*g i)^2 ≤ a*b := by
  have h₁ : 0 ≤ ∑ i ∈ s, f i ^ 2 := sum_nonneg fun _ _ => sq_nonneg _
  have h₂ : 0 ≤ ∑ i ∈ s, g i ^ 2 := sum_nonneg fun _ _ => sq_nonneg _
  exact (sum_mul_sq_le_sq_mul_sq s f g).trans (mul_le_mul hf hg h₂ (h₁.trans hf))

theorem trace_change {R : Type*} [Ring R] (E F X Y Q : R) :
    E*X*F*Y-E*Q*F*Q = E*(X-Q)*F*Y + E*Q*F*(Y-Q) := by noncomm_ring

theorem pair_exponent (ht : t ≤ 2*n+2*r) (he : 0 ≤ e) :
    -k*n+e*t/2+2*e*n ≤ -(k-3*e)*n+e*r := by
  nlinarith [mul_le_mul_of_nonneg_left ht he]

theorem fourth_exponent (ht : t ≤ 4*n+4*r+2*d) (he : 0 ≤ e) :
    -2*k*n+e*t/2+4*e*n ≤ -(2*k-6*e)*n+e*(2*r+d) := by
  nlinarith [mul_le_mul_of_nonneg_left ht he]

theorem exponent_margin (hk : 0 < k) (he : e < k/100) :
    0 < k-e ∧ 0 < k-3*e ∧ 0 < 2*k-6*e := by
  constructor
  · linarith
  constructor <;> linarith

/- LFD11-13, leakage is exactly the idempotence defect. -/
theorem zero_each (s : Finset ι) (f : ι → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (hz : ∑ i ∈ s, f i = 0) :
    ∀ i ∈ s, f i = 0 :=
  (sum_eq_zero_iff_of_nonneg hf).mp hz

theorem scalar_projection (hx : x*(1-x)=0) : x=0 ∨ x=1 := by
  rcases mul_eq_zero.mp hx with h|h
  · exact Or.inl h
  exact Or.inr (by linarith)

theorem trace_one (s : Finset ι) (f : ι → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (hb : ∀ i ∈ s, f i ≤ 1)
    (hd : ∑ i ∈ s, f i*(1-f i) = 0) :
    ∀ i ∈ s, f i = 0 ∨ f i = 1 := by
  have hp : ∀ i ∈ s, 0 ≤ f i*(1-f i) :=
    fun i hi => mul_nonneg (hf i hi) (sub_nonneg.mpr (hb i hi))
  intro i hi
  exact scalar_projection (zero_each s _ hp hd i hi)

theorem leakage {R : Type*} [Ring R] (E Q : R) (hE : E*E=E) (hQ : Q*Q=Q) :
    Q*E*(1-Q)*E*Q = Q*E*Q - (Q*E*Q)*(Q*E*Q) := by
  calc
    _ = Q*(E*E)*Q - Q*E*Q*E*Q := by noncomm_ring
    _ = Q*E*Q - Q*E*(Q*Q)*E*Q := by rw [hE, hQ]
    _ = _ := by noncomm_ring

theorem centrality {R : Type*} [Ring R] (A X : R)
    (hl : (1-A)*X*A=0) (hr : A*X*(1-A)=0) : A*X=X*A := by
  have h : A*X-X*A = A*X*(1-A)-(1-A)*X*A := by noncomm_ring
  exact sub_eq_zero.mp (by rw [h, hl, hr, sub_self])

theorem compressed_action {R : Type*} [Ring R] (Q E : R)
    (hl : (1-Q)*E*Q = 0) : E*Q=Q*E*Q := by
  exact sub_eq_zero.mp (show E*Q-Q*E*Q=0 from
    calc
      _ = (1-Q)*E*Q := by noncomm_ring
      _ = 0 := hl)

theorem interpolation_bound (hε : 0 ≤ e) (hr : r ≤ 1)
    (hc : -c + (d+c)*r ≤ -c/2) :
    (1-r)*(-c-e)+r*d ≤ -c/2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hr) hε]

/- LFD15a-g. The originally embedded private operator and the outside action commute.
   Both leakage terms must be removed before compressing. -/
theorem outside_commutation {R : Type*} [Ring R] (Q E C : R)
    (hQ : Q*Q=Q) (hE : E*Q=Q*E) (hC : E*C=C*E) :
    (Q*E*Q)*(Q*C*Q)=(Q*C*Q)*(Q*E*Q) := by
  calc
    _ = Q*E*(Q*Q)*C*Q := by noncomm_ring
    _ = Q*(E*Q)*C*Q := by rw [hQ]; noncomm_ring
    _ = (Q*Q)*(E*C)*Q := by rw [hE]; noncomm_ring
    _ = Q*C*E*(Q*Q) := by rw [hQ, hC]; noncomm_ring
    _ = Q*C*(E*Q)*Q := by noncomm_ring
    _ = Q*C*(Q*E)*Q := by rw [hE]
    _ = Q*C*(Q*Q)*E*Q := by rw [hQ]; noncomm_ring
    _ = _ := by noncomm_ring

theorem compressed_commutator {R : Type*} [Ring R] (Q E C : R)
    (hQ : Q*Q=Q) (hC : E*C=C*E) :
    (Q*E*Q)*(Q*C*Q)-(Q*C*Q)*(Q*E*Q) =
      Q*C*(1-Q)*E*Q-Q*E*(1-Q)*C*Q := by
  calc
    _ = Q*E*(Q*Q)*C*Q-Q*C*(Q*Q)*E*Q := by noncomm_ring
    _ = Q*C*(1-Q)*E*Q-Q*E*(1-Q)*C*Q+Q*(E*C-C*E)*Q := by
      rw [hQ]
      noncomm_ring
    _ = _ := by rw [hC, sub_self, mul_zero, zero_mul, add_zero]

theorem shrink_room (hb : b-d < a) (hs : 4+d < x) :
    b+(4-a)<x := by linarith

theorem finite_shrink (hn : 0<n) (he : e<2) (h : 2-e<n*d) :
    0<(2-e)/n ∧ (2-e)/n<d ∧ 2-n*((2-e)/n)=e := by
  refine ⟨div_pos (sub_pos.mpr he) hn, (div_lt_iff₀ hn).mpr ?_, ?_⟩
  · rwa [mul_comm d]
  · rw [mul_div_cancel₀ _ hn.ne']
    ring

theorem complement_norm {R : Type*} [Ring R] (E P Y W : R)
    (h : Y*W=P*P) : (E*Y)*(W*E) = (E*P)*(P*E) := by
  calc
    _ = E*(Y*W)*E := by noncomm_ring
    _ = _ := by rw [h]; noncomm_ring

/- LFD15h-i. A selected direction may lie below the top eigenvalue. -/
theorem selected_rayleigh (hgap : c ≤ a)
    (hr : r ≤ a*p+c*(1-p)) (hm : p ≤ 1) :
    r ≤ a := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hgap) (sub_nonneg.mpr hm)]

theorem selected_midpoint (hx : 0 ≤ x) (hy : 0 ≤ y)
    (ha : x ≤ a) (hb : y ≤ b) (hc : u^2 ≤ x*y) :
    u^2 ≤ a*b := hc.trans (mul_le_mul ha hb hy (hx.trans ha))

theorem equality_cost (hd : 0 < d) (hb : 0 < b) (hw : 0 ≤ w)
    (hr : a*b ≤ (a-d*w)*b) : w=0 := by
  have h : a ≤ a-d*w := le_of_mul_le_mul_right hr hb
  exact le_antisymm (le_of_mul_le_mul_left (show d*w ≤ d*0 by linarith) hd) hw

theorem mirrored_intersection {R : Type*} [Ring R] (A B : R)
    (ha : A*A=A) (hb : B*B=B) (hc : B*A=A*B) :
    (A*B)*(A*B) = A*B := by
  calc
    _ = A*(B*A)*B := by noncomm_ring
    _ = (A*A)*(B*B) := by rw [hc]; noncomm_ring
    _ = _ := by rw [ha, hb]

/- LFD15j-k. -/
theorem even_difference :
    ((a+b*(2*d)+c*(2*d)^2+e*(2*d)^3) +
      (a+b*(-2*d)+c*(-2*d)^2+e*(-2*d)^3))/2 - a = 4*c*d^2 := by
  ring

theorem selected_loss (hx : 0 ≤ x) (hy : 0 ≤ y)
    (ha : x ≤ 1) (hb : y ≤ 1) (h : w ≤ x*y)
    (hp : x ≤ 1-k*p) (hq : y ≤ 1-k*q) : k*(p+q) ≤ 2*(1-w) := by
  have hw₁ := h.trans (mul_le_of_le_one_right hx hb)
  have hw₂ := h.trans (mul_le_of_le_one_left hy ha)
  nlinarith

/- LFD16, the eigen-branch Lagrange factor. -/
theorem second_branch {K : Type*} [Field K] (x y : K) (h : x ≠ y) :
    (x-y)/(x-y) = 1 ∧ (y-y)/(x-y) = 0 := by
  exact ⟨div_self (sub_ne_zero.mpr h), by simp⟩

theorem removable_factor {K : Type*} [Field K] (x y u : K) (h : x ≠ y) :
    ((x-y)*u)/(x-y)=u := by
  rw [mul_div_cancel_left₀ _ (sub_ne_zero.mpr h)]

/- LFD18-23. -/
theorem two_windows (hd : 1 ≤ d) (hl : -d-2 < z) (hr : z < 2) :
    1 < (2*d+6)+z ∧ (2*d+6)+z+d < 4*d+12 := by
  constructor <;> linarith

theorem left_of_wall (hz : z < -d) :
    b+z+d < b ∧ 0 < -z-d := by constructor <;> linarith

theorem right_of_wall (hz : 0 < z) :
    b < b+z := by linarith

theorem root_cost (hu : 0 ≤ u)
    (h : x^2 ≤ u*v) : |x| ≤ Real.sqrt u*Real.sqrt v := by
  rw [← Real.sqrt_mul hu, ← Real.sqrt_sq_eq_abs]
  exact Real.sqrt_le_sqrt h

theorem strip_margin (hr : 0 ≤ r) (hz : |z| ≤ c/4) :
    -c*r/2+|z| * (r+1) ≤ -c*r/4+c/4 := by
  nlinarith [mul_le_mul_of_nonneg_right hz (show 0 ≤ r+1 by linarith)]

theorem real_approximation {R : Type*} [Ring R] (K L P Q : R) :
    K*P*L*P - K*Q*L*Q = K*(P-Q)*L*P + K*Q*L*(P-Q) := by noncomm_ring

/- LFD24. The two cyclic orders need separate identities. -/
theorem neighbouring_zero {R : Type*} [Ring R] (F A X B G : R)
    (hc : A*X=X*A) (ho : A*B=0) : F*A*X*B*G=0 := by
  calc
    _ = F*(A*X)*B*G := by noncomm_ring
    _ = F*(X*A)*B*G := by rw [hc]
    _ = F*X*(A*B)*G := by noncomm_ring
    _ = 0 := by rw [ho, mul_zero, zero_mul]

theorem first_length : (x-b-z-d)+(b+z) = x-d := by ring
theorem second_length : (x-b-z-d)+(1+(b+z-1)) = x-d := by ring

theorem equal_factors (a b : ℝ) (m : ℕ) : a^m*b^m=(a*b)^m := (mul_pow a b m).symm

theorem forced_offdiagonal (ha : 0 < a) (hb : 0 < b) (m : ℕ)
    (h : (a*b)^m*(x^2+y^2)=0) : x=0 ∧ y=0 := by
  have h₁ := (mul_eq_zero.mp h).resolve_left (pow_pos (mul_pos ha hb) _).ne'
  constructor <;> nlinarith [sq_nonneg x, sq_nonneg y]

/- LFD26, mirror averaging. -/
theorem mirror_average (hh : a=b) :
    a*(2*x-1) + b*(2*y-1) = (a+b)*(x+y-1) := by rw [hh]; ring

theorem reward (hx : 0 ≤ x) (hb : x ≤ 1) (hc : y ≤ 1)
    (ha : 0 ≤ a) (hd : a ≤ 1) : a*(x+y-1) ≤ Real.sqrt (x*y) := by
  rcases le_total (x+y-1) 0 with h|h
  · exact (mul_nonpos_of_nonneg_of_nonpos ha h).trans (Real.sqrt_nonneg _)
  have hx' : x+y-1 ≤ x := by linarith
  have hy' : x+y-1 ≤ y := by linarith
  have hp : (x+y-1)^2 ≤ x*y := by
    rw [pow_two]
    exact mul_le_mul hx' hy' h hx
  exact (mul_le_of_le_one_left h hd).trans
    (by simpa [Real.sqrt_sq h] using Real.sqrt_le_sqrt hp)

theorem square_counterexample : (1:ℝ)/2 - ((1:ℝ)/2)^2 = 1/4 := by norm_num

#print axioms along_edge
#print axioms missed_mass
#print axioms tests_two_sides
#print axioms complementary_fold
#print axioms reflected_modulus
#print axioms cs_cost
#print axioms trace_change
#print axioms pair_exponent
#print axioms fourth_exponent
#print axioms exponent_margin
#print axioms zero_each
#print axioms scalar_projection
#print axioms trace_one
#print axioms leakage
#print axioms centrality
#print axioms compressed_action
#print axioms interpolation_bound
#print axioms outside_commutation
#print axioms compressed_commutator
#print axioms shrink_room
#print axioms finite_shrink
#print axioms complement_norm
#print axioms selected_rayleigh
#print axioms selected_midpoint
#print axioms equality_cost
#print axioms mirrored_intersection
#print axioms even_difference
#print axioms selected_loss
#print axioms second_branch
#print axioms removable_factor
#print axioms two_windows
#print axioms left_of_wall
#print axioms right_of_wall
#print axioms root_cost
#print axioms strip_margin
#print axioms real_approximation
#print axioms neighbouring_zero
#print axioms first_length
#print axioms second_length
#print axioms equal_factors
#print axioms forced_offdiagonal
#print axioms mirror_average
#print axioms reward
#print axioms square_counterexample

end LatticeFold257
