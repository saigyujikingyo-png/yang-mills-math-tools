import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.Ring.Pow
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! DXT、DCP 第 233 轮的有限恒等、不等式与回放递推。
    连续换元、热浴传播、谱演算、成本极限与物理输入在正文证明。 -/
noncomputable section
namespace Fibres233
open Finset
variable {ι κ : Type*}

/- DXT4–6. Pointwise bounds sum against the true law. -/
theorem hingeUpper (x y : ℝ) (hy : 0 ≤ y) (hu : y ≤ 1) :
    x*y ≤ max x 0 := by
  rcases le_total x 0 with h|h
  · exact (mul_nonpos_of_nonpos_of_nonneg h hy).trans (le_max_right _ _)
  · exact (mul_le_of_le_one_right h hu).trans (le_max_left _ _)

theorem hingeWitness (x : ℝ) :
    x * (if 0 < x then (1:ℝ) else 0) = max x 0 := by
  split
  · next h => rw [max_eq_left h.le, mul_one]
  · next h => rw [max_eq_right (not_lt.mp h), mul_zero]

theorem rightTail (p r c : ℝ) :
    max (p-c*r) 0 + c*(if c*r < p then r else 0) =
    if c*r < p then p else 0 := by
  by_cases h : c*r < p
  · rw [if_pos h, if_pos h, max_eq_left (by linarith)]
    ring
  · rw [if_neg h, if_neg h, max_eq_right (by linarith)]
    ring

theorem transportJensen (s : Finset ι) (p r : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    max ((∑ i ∈ s, p i) - c*(∑ i ∈ s, p i*r i)) 0 ≤
      ∑ i ∈ s, p i * max (1-c*r i) 0 := by
  apply max_le
  · rw [mul_sum, ← sum_sub_distrib]
    refine sum_le_sum fun i hi => ?_
    calc
      _ = p i * (1 - c*r i) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left (le_max_left _ _) (hp i hi)
  · exact sum_nonneg fun i hi => mul_nonneg (hp i hi) (le_max_right _ _)

theorem fibreJacobian (w v p r : ℝ) (hw : 0 < w) (hv : 0 < v)
    (hp : 0 < p) (hr : 0 < r) :
    v*((w/p)/(v/r))/w = r/p := by field_simp

theorem highMass (p r a : ℝ) (ha : 0 < a) (h : a*r ≤ p) : r ≤ p/a := by
  rwa [le_div_iff₀ ha, mul_comm]

/- DXT8–15. Weighted graph compression and the released-kernel identities. -/
theorem graphProjection (p r c x y : ℝ) (hp : 0 < p) (hr : 0 < r) (hc : 0 < c) :
    p*(x-(p*x+c*r*y)/(p+c*r)) + c*r*(y-(p*x+c*r*y)/(p+c*r)) = 0 := by
  have h : 0 < p+c*r := by positivity
  field_simp
  ring

theorem graphLeastSquares (p r c x y z h : ℝ)
    (he : p*x+c*r*y=(p+c*r)*h) :
    p*(x-z)^2+c*r*(y-z)^2 =
    p*(x-h)^2+c*r*(y-h)^2+(p+c*r)*(h-z)^2 := by
  linear_combination 2*(h-z)*he

theorem compressionTail (p r a : ℝ) (hp : 0 < p) (hr : 0 < r) (ha : 0 < a) :
    a/(a+1) < p/(p+r) ↔ a*r < p := by
  rw [div_lt_div_iff₀ (by positivity) (by positivity)]
  constructor <;> intro h <;> nlinarith

theorem resolvent (p r c : ℝ) (hp : 0 < p) (hr : 0 < r) (hc : 0 < c) :
    (p/(p+r))/(c+(1-c)*(p/(p+r))) = p/(p+c*r) := by
  rw [show c+(1-c)*(p/(p+r)) = (p+c*r)/(p+r) by field_simp; ring]
  field_simp

theorem weightedSwap (r c x y : ℝ) (hr : 0 < r) (hc : 0 < c) :
    (x+c*r*y)/(1+c*r) = (y+(1/c)*(1/r)*x)/(1+(1/c)*(1/r)) := by
  field_simp
  ring

theorem oddSwap (r x y : ℝ) (hr : 0 < r) :
    (x-r*y)/(1+r) = -((y-(1/r)*x)/(1+1/r)) := by
  field_simp
  ring

theorem antiFixed (r x : ℝ) (hr : 0 < r) : (x-r*(-x))/(1+r) = x := by
  field_simp
  ring

theorem antiConstant (r : ℝ) (hr : 0 < r) :
    (1-r)/(1+r) = 1-2*r/(1+r) := by
  field_simp
  ring

theorem nullPair (r h : ℝ) (hr : 0 < r) :
    (r/(1+r))*h = r*((1/r)/(1+1/r))*h := by
  field_simp
  ring

theorem quadraticCertificate (p r c x y : ℝ) (hp : 0 < p) (hr : 0 < r)
    (hc : 0 < c) (h : p*x+r*y=0) :
    p^2/(p+c*r) ≤ p*(1-x)^2+r*y^2/c := by
  have hx : y = -(p*x)/r := by rw [eq_div_iff hr.ne']; nlinarith
  rw [hx]
  field_simp
  nlinarith [mul_nonneg hp.le (sq_nonneg ((p+c*r)*x-c*r))]

theorem compressedGram (b s u : ℝ) (h : 0 < s) :
    1-b^2/s ≤ 1-2*b*u+s*u^2 := by
  rw [sub_le_comm, le_div_iff₀ h]
  nlinarith [sq_nonneg (b-s*u)]

theorem dualFilter (s : Finset ι) (b x : ι → ℝ)
    (h : ∑ i ∈ s, b i = 1) (u : ℝ) (hx : ∀ i ∈ s, x i = u) :
    ∑ i ∈ s, b i*x i = u := by
  calc
    _ = ∑ i ∈ s, b i*u := sum_congr rfl fun i hi => by rw [hx i hi]
    _ = _ := by rw [← sum_mul, h, one_mul]

theorem propagation {α : Type*} (f g : α → α) (a : α) (n : ℕ)
    (locality : ∀ j < n, f (g^[j] a) = g (g^[j] a)) :
    f^[n] a = g^[n] a := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', Function.iterate_succ_apply',
        ih (fun j hj => locality j (Nat.lt_succ_of_lt hj))]
    exact locality n (Nat.lt_succ_self n)

/- DXT16–19. The signal lower bound is scalar and uses the true endpoint event. -/
theorem outerFactors (a b x y : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (b*a*y)/(a*b*x) = y/x := by rw [mul_comm b a, mul_div_mul_left _ _ (by positivity)]

theorem oddSignal (t r a d w : ℝ) (ht : 0 ≤ t)
    (hda : 0 ≤ a) (ha : a ≤ 1) (hd : 0 ≤ d) (h : r ≤ a*t) (hw : w ≤ t+r)
    (hcs : (t-r)^2 ≤ d*w) :
    (1-a)^2*t ≤ (1+a)*d := by
  rcases ht.eq_or_lt with h0|h0
  · subst t
    rw [mul_zero]
    positivity
  have h1 : (1-a)*t ≤ t-r := by nlinarith
  have h2 : 0 ≤ (1-a)*t := mul_nonneg (by linarith) ht
  have h3 := mul_self_le_mul_self h2 h1
  have hw' : w ≤ (1+a)*t := by nlinarith
  apply le_of_mul_le_mul_right _ h0
  nlinarith [mul_le_mul_of_nonneg_left hw' hd]

theorem windowMass (base slow outside value err : ℝ)
    (h : value ≤ base+slow+outside) (hf : outside ≤ err) :
    value-base-err ≤ slow := by linarith

theorem tableSecondMoment (f t b d e : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1)
    (h₁ : t-f ≤ d) (hd : 0 ≤ d) (h₂ : b-t^2 ≤ e) :
    b-2*t*f+t^2 ≤ e+2*d := by
  nlinarith [mul_le_mul_of_nonneg_left h₁ ht, mul_le_mul_of_nonneg_right hu hd]

/- DCP1–7. Charges for collisions and the true-report average of a reciprocal. -/
theorem reportNormalize (s : Finset ι) (ρ η : ι → ℝ) (μ : ℝ)
    (hμ : 0 < μ) (h : ∑ i ∈ s, ρ i*η i = μ) :
    ∑ i ∈ s, ρ i*η i/μ = 1 := by
  simp_rw [div_eq_mul_inv, ← sum_mul, h, mul_inv_cancel₀ hμ.ne']

theorem reportCancel (s : Finset ι) (ρ η f : ι → ℝ) (μ : ℝ)
    (hη : ∀ i ∈ s, 0 < η i) :
    (∑ i ∈ s, (ρ i*η i/μ)*(f i/η i)) = (∑ i ∈ s, ρ i*f i)/μ := by
  conv_rhs => rw [div_eq_mul_inv, sum_mul]
  refine sum_congr rfl fun i hi => ?_
  have h := hη i hi
  rw [← div_eq_mul_inv]
  ring_nf
  field_simp

theorem reciprocalCauchy (s : Finset ι) (p f u : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hf : ∀ i ∈ s, 0 < f i)
    (hu : ∀ i ∈ s, 0 ≤ u i) :
    (∑ i ∈ s, p i*f i)^2 ≤
      (∑ i ∈ s, p i*(f i/(f i+u i))) *
       ∑ i ∈ s, p i*(f i*(f i+u i)) := by
  refine sum_sq_le_sum_mul_sum_of_sq_le_mul s ?_ ?_ ?_
  · intro i hi
    exact mul_nonneg (hp i hi) (div_nonneg (hf i hi).le (add_nonneg (hf i hi).le (hu i hi)))
  · intro i hi
    exact mul_nonneg (hp i hi) (mul_nonneg (hf i hi).le (add_nonneg (hf i hi).le (hu i hi)))
  · intro i hi
    have h : 0 < f i + u i := add_pos_of_pos_of_nonneg (hf i hi) (hu i hi)
    apply le_of_eq
    field_simp

theorem waitingTime (f v p : ℝ) (hf : 0 < f) (hp : 0 < p)
    (h : f^2 ≤ p*v) : 1/p ≤ v/f^2 := by
  rw [div_le_div_iff₀ hp (by positivity)]
  nlinarith

theorem averageCut (s : Finset ι) (ρ η f : ι → ℝ) (μ z : ℝ) (a : ℕ)
    (hμ : 0 < μ) (hη : ∀ i ∈ s, 0 < η i)
    (h : ∑ i ∈ s, ρ i*f i ≤ μ*z^(2*a)) :
    (∑ i ∈ s, (ρ i*η i/μ)*(f i/η i)) ≤ z^(2*a) := by
  rw [reportCancel s ρ η f μ hη, div_le_iff₀ hμ, mul_comm]
  exact h

theorem collisionPrice (z H : ℝ) (s : ℕ) :
    (2:ℝ)^s*(16*z^2*H^2)^s*z^(2*s) = (32*z^4*H^2)^s := by
  rw [pow_mul, ← mul_pow, ← mul_pow]
  congr 1
  ring

theorem sumAllCollisions (N z H : ℝ) (m : ℕ) :
    (∑ s ∈ range (m+1), (32*z^4*H^2)^s*(N-1)^(m-s)*(m.choose s : ℝ))
      = (32*z^4*H^2+(N-1))^m := by rw [← add_pow]

theorem actualPoolSize (n z : ℝ) (m : ℕ) (hn : 1 ≤ n) (hz : 0 ≤ z) :
    (z+(n-1))^m/n^m ≤ (1+z/n)^m := by
  have hp : 0 < n := by linarith
  rw [← div_pow]
  apply pow_le_pow_left₀ (div_nonneg (by linarith) hp.le)
  rw [div_le_iff₀ hp, add_mul, div_mul_cancel₀ _ hp.ne']
  linarith

theorem shortCircleRatio (z w : ℝ) (hw : 1 ≤ w) (h : w ≤ z) :
    z ≤ z^2/w ∧ z^2/w ≤ z^2 := by
  have hp : 0 < w := by linarith
  rw [le_div_iff₀ hp, div_le_iff₀ hp]
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left h (by linarith : 0 ≤ z)]
  · exact le_mul_of_one_le_right (sq_nonneg _) hw

theorem oneDyadicTerm (p q a : ℝ) (hp : 0 < p) (hq : 0 < q)
    (h : p ≤ a*q) : 1/q ≤ a/p := by
  rw [div_le_div_iff₀ hq hp]
  linarith

theorem finiteWait (p : ℝ) (n : ℕ) :
    p * (∑ i ∈ range n, (1-p)^i) = 1-(1-p)^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, mul_add, ih, pow_succ]
    ring

theorem posteriorInvariant (s : Finset ι) (w f : ι → ℝ) (h : 0 < ∑ i ∈ s, w i) :
    (∑ i ∈ s, w i*((∑ j ∈ s, w j*f j)/(∑ j ∈ s, w j))) = ∑ j ∈ s, w j*f j := by
  rw [← sum_mul]
  exact mul_div_cancel₀ _ h.ne'

theorem commonAndRemainder (F R U x y : ℝ)
    (hF : 0 < F) (hR : 0 < R) (hU : 0 < U) :
    F/(F+U)*(x/F) + (1-F/(F+U))*
      ((F*(U-R)/(U*(F+R)))*(x/F)+(R*(F+U)/(U*(F+R)))*(y/R)) = (x+y)/(F+R) := by
  field_simp
  ring

def replay (s : Finset ι) (hit : ι → ℝ) (rest : ι → ι → ℝ) : ℕ → ι → ℝ
  | 0, _ => 0
  | n+1, y => hit y + ∑ i ∈ s, replay s hit rest n i * rest i y

theorem replayResidual (s : Finset ι) (π hit : ι → ℝ) (rest : ι → ι → ℝ)
    (h : ∀ y, π y = hit y + ∑ i ∈ s, π i * rest i y) (n : ℕ) (y : ι) :
    π y - replay s hit rest (n+1) y = ∑ i ∈ s, (π i - replay s hit rest n i)*rest i y := by
  simp_rw [sub_mul, sum_sub_distrib]
  rw [replay]
  linarith [h y]

theorem replayBound (s : Finset ι) (π hit : ι → ℝ) (rest : ι → ι → ℝ)
    (p : ℝ) (hπ : ∀ i ∈ s, 0 ≤ π i) (hn : ∑ i ∈ s, π i = 1)
    (hr : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ rest i j)
    (mass : ∀ i ∈ s, ∑ j ∈ s, rest i j = 1-p)
    (h : ∀ y, π y = hit y + ∑ i ∈ s, π i * rest i y) (n : ℕ) :
    (∀ i ∈ s, 0 ≤ π i - replay s hit rest n i) ∧
    (∑ i ∈ s, (π i - replay s hit rest n i)) = (1-p)^n := by
  induction n with
  | zero => simpa [replay, hn] using hπ
  | succ n ih =>
    simp_rw [replayResidual s π hit rest h n]
    constructor
    · intro y hy
      exact sum_nonneg fun i hi => mul_nonneg (ih.1 i hi) (hr i hi y hy)
    · rw [sum_comm, pow_succ, ← ih.2, sum_mul]
      exact sum_congr rfl fun i hi => by rw [← mul_sum, mass i hi]


/- DCP8–12. Size-bias the entire chosen path, including its hidden field. -/
theorem correctionOnPath (F w l S : ℝ) (h : 0 < F) :
    (w/F)*(F*S*l) = w*l*S := by
  field_simp

theorem tiltedPool (w F a b : ℝ) (h : 0 < F) :
    (w/F)*(F*a/b) = w*a/b := by field_simp

theorem inverseMean (s : Finset ι) (p w : ι → ℝ) (z : ℝ)
    (h : ∑ i ∈ s, p i = 1) (hw : ∀ i ∈ s, 0 < w i) :
    ∑ i ∈ s, (p i*w i/z)*(1/w i) = 1/z := by
  calc
    _ = ∑ i ∈ s, p i*z⁻¹ := by
      refine sum_congr rfl fun i hi => ?_
      have h₁ := hw i hi
      rw [div_eq_mul_inv, one_div]
      calc
        _ = p i*z⁻¹*(w i*(w i)⁻¹) := by ring
        _ = _ := by rw [mul_inv_cancel₀ h₁.ne', mul_one]
    _ = _ := by rw [← sum_mul, h, one_mul, one_div]

theorem productOfMeans (s : Finset ι) (t : Finset κ) (f : ι → ℝ) (g : κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, f i*g j) = (∑ i ∈ s, f i)*(∑ j ∈ t, g j) := by
  simp_rw [← mul_sum, ← sum_mul]

theorem conditionalPositive (a b c d : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) :
    (a*b/(c*d))*((1/a)*(1/b)*c*d) = 1 := by field_simp

theorem conditionalNegative (a b c d : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) :
    (a*b*(1/c)*(1/d))/(a*b/(c*d)) = 1 := by field_simp

theorem markovRatio (s : Finset ι) (p w : ι → ℝ) (c : ℝ) (hc : 0 < c)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hw : ∀ i ∈ s, 0 ≤ w i)
    (h : ∑ i ∈ s, p i*w i = 1) :
    (∑ i ∈ s, if c ≤ w i then p i else 0) ≤ 1/c := by
  rw [le_div_iff₀ hc, sum_mul, ← h]
  refine sum_le_sum fun i hi => ?_
  split
  · next hh => exact mul_le_mul_of_nonneg_left hh (hp i hi)
  · rw [zero_mul]
    exact mul_nonneg (hp i hi) (hw i hi)


/- DCP12a. The tangent errors are explicit nonnegative squares. -/
theorem upperTangent (x y c : ℝ) (hx : 0 < x) (hy : 0 < y) (hc : 0 < c) :
    1/(1+c*x) - (1/(1+c*y) - c*(x-y)/(1+c*y)^2)
      = c^2*(x-y)^2/((1+c*x)*(1+c*y)^2) := by
  field_simp
  ring

theorem lowerTangent (x y c : ℝ) (hx : 0 < x) (hy : 0 < y) (hc : 0 < c) :
    y/(y+c) + c*(x-y)/(y+c)^2 - x/(x+c)
      = c*(x-y)^2/((x+c)*(y+c)^2) := by
  field_simp
  ring

theorem averageTangent (s : Finset ι) (p x : ι → ℝ) (m a b : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hm : ∑ i ∈ s, p i*x i = m) :
    ∑ i ∈ s, p i * (a + b*(x i-m)) = a := by
  calc
    _ = ∑ i ∈ s, (p i*(a-b*m)+p i*x i*b) := by
      refine sum_congr rfl fun i _ => ?_
      ring
    _ = _ := by
      rw [sum_add_distrib, ← sum_mul, ← sum_mul, hp, hm]
      ring

/- DCP13–14. Two outputs and the bound for their average trial count. -/
theorem positiveBranch (p a b v : ℝ) :
    (p*b/v)*(a/(a+b)) = p*(a*b/(a+b))/v := by ring

theorem negativeBranch (p a b u : ℝ) :
    (p*a/u)*(b/(a+b)) = p*(a*b/(a+b))/u := by ring

theorem acceptedOdds (m u v : ℝ) (hm : 0 < m) (hu : 0 < u) (hv : 0 < v) :
    (m/v)/(m/v + m/u) = u/(u+v) := by
  field_simp

theorem finiteCoin (m u v : ℝ) (hu : 0 < u) (hv : 0 < v) (n : ℕ) :
    (m/v/2)*(∑ i ∈ range n, (1-(m/v+m/u)/2)^i) =
      (u/(u+v))*(1-(1-(m/v+m/u)/2)^n) := by
  rw [← finiteWait, ← mul_assoc]
  congr 1
  field_simp

theorem coinCauchy (s : Finset ι) (p a b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, 0 < a i) (hb : ∀ i ∈ s, 0 < b i) :
    (∑ i ∈ s, p i*(a i*b i))^2 ≤
      (∑ i ∈ s, p i*(a i*b i/(a i+b i))) *
       ∑ i ∈ s, p i*(a i*b i*(a i+b i)) := by
  refine sum_sq_le_sum_mul_sum_of_sq_le_mul s ?_ ?_ ?_
  · intro i hi
    have h₁ := hp i hi
    have h₂ := ha i hi
    have h₃ := hb i hi
    positivity
  · intro i hi
    have h₁ := hp i hi
    have h₂ := ha i hi
    have h₃ := hb i hi
    positivity
  · intro i hi
    have h₂ := ha i hi
    have h₃ := hb i hi
    apply le_of_eq
    field_simp

theorem costFromCauchy (m u v a b : ℝ) (hu : 0 < u) (hv : 0 < v)
    (h : (u*v)^2 ≤ m*(u^2*a*v+u*v^2*b)) :
    u*v ≤ m*(u*a+v*b) := by
  apply le_of_mul_le_mul_left _ (by positivity : 0 < u*v)
  nlinarith

theorem coinWait (m u v a b k : ℝ) (hm : 0 < m) (hu : 0 < u) (hv : 0 < v)
    (ha : a ≤ k^2) (hb : b ≤ k^2)
    (h : u*v ≤ m*(u*a+v*b)) : 1/((m/v+m/u)/2) ≤ 2*k^2 := by
  have h₁ := add_le_add (mul_le_mul_of_nonneg_left ha hu.le) (mul_le_mul_of_nonneg_left hb hv.le)
  have h₂ := h.trans (mul_le_mul_of_nonneg_left h₁ hm.le)
  field_simp
  nlinarith


/- DCP15. Planting one uniformly chosen factor tilts the arithmetic mean.
   The normalized second moment only uses the pairwise moments. -/
theorem meanTilt (s : Finset ι) (w : ι → ℝ) (p F n : ℝ) :
    (∑ i ∈ s, p*w i/F)/n = p*((∑ i ∈ s, w i)/n)/F := by
  simp_rw [div_eq_mul_inv, ← sum_mul, ← mul_sum]
  ring

theorem meanSecond (s : Finset ι) (p : ι → ℝ) (w : ι → ℕ → ℝ)
    (n : ℕ) (hn : 0 < (n : ℝ)) (m : ℝ)
    (hm : ∀ i ∈ range n, ∀ j ∈ range n,
      ∑ a ∈ s, p a*w a i*w a j = if i=j then m else 1) :
    ∑ a ∈ s, p a*((∑ i ∈ range n, w a i)/(n:ℝ))^2 = 1+(m-1)/n := by
  have row (i : ℕ) (hi : i ∈ range n) :
      ∑ j ∈ range n, (∑ a ∈ s, p a*w a i*w a j) = (n:ℝ) + (m-1) := by
    calc
      _ = ∑ j ∈ range n, ((1:ℝ) + if i=j then m-1 else 0) := by
        refine sum_congr rfl fun j hj => ?_
        rw [hm i hi j hj]
        split <;> ring
      _ = _ := by simp [sum_add_distrib, hi]
  calc
    _ = (∑ a ∈ s, ∑ i ∈ range n, ∑ j ∈ range n, p a*w a i*w a j) / (n:ℝ)^2 := by
      rw [div_eq_mul_inv _ ((n:ℝ)^2), sum_mul]
      refine sum_congr rfl fun a _ => ?_
      simp_rw [← mul_sum, ← sum_mul, ← mul_sum, div_pow]
      ring
    _ = (∑ i ∈ range n, ((n:ℝ) + (m-1))) / (n:ℝ)^2 := by
      rw [sum_comm]
      congr 1
      refine sum_congr rfl fun i hi => ?_
      rw [sum_comm, row i hi]
    _ = _ := by
      rw [sum_const, card_range, nsmul_eq_mul]
      field_simp

/- DCP16–17. A nonstationary race and the cost of the doubling schedule. -/
theorem scheduledCoin (p : ℕ → ℝ) (θ : ℝ) (r : ℕ) :
    ∑ i ∈ range r, θ*p i*(∏ j ∈ range i, (1-p j)) =
      θ*(1-∏ j ∈ range r, (1-p j)) := by
  induction r with
  | zero => simp
  | succ r ih =>
    rw [sum_range_succ, prod_range_succ, ih]
    ring

theorem batchSecondLe (m n : ℝ) (hn : 0 < n) (h : m ≤ n) :
    1+(m-1)/n ≤ 2 := by
  have : (m-1)/n ≤ 1 := by rw [div_le_iff₀ hn]; linarith
  linarith

theorem stageRate (m u v a b : ℝ) (hm : 0 < m) (hu : 0 < u) (hv : 0 < v)
    (ha : a ≤ 4) (hb : b ≤ 4) (h : u*v ≤ m*(u*a+v*b)) :
    (1:ℝ)/8 ≤ (m/v+m/u)/2 := by
  have h₁ := coinWait m u v a b 2 hm hu hv (by linarith) (by linarith) h
  rw [div_le_iff₀ (by positivity : 0 < (m/v+m/u)/2)] at h₁
  linarith

theorem stageDecay : 2*((7:ℝ)/8)^8 < 1 := by norm_num

theorem stageReach (q : ℕ → ℝ) (ρ : ℝ) (hρ : 0 ≤ ρ)
    (h₀ : q 0 ≤ 1) (h : ∀ r, q (r+1) ≤ ρ*q r) (a : ℕ) :
    q a ≤ ρ^a := by
  induction a with
  | zero => simpa using h₀
  | succ a ih =>
    rw [pow_succ']
    exact (h a).trans (mul_le_mul_of_nonneg_left ih hρ)

theorem weightedStageTail (q : ℕ → ℝ) (b ρ : ℝ) (hb : 0 ≤ b) (hρ : 0 ≤ ρ)
    (h : b*ρ < 1) (H : ∀ i, q i ≤ ρ^i) (r : ℕ) :
    ∑ i ∈ range r, b^i*q i ≤ 1/(1-b*ρ) := by
  calc
    _ ≤ ∑ i ∈ range r, (b*ρ)^i := by
      refine sum_le_sum fun i _ => ?_
      rw [mul_pow]
      exact mul_le_mul_of_nonneg_left (H i) (pow_nonneg hb i)
    _ ≤ _ := by
      have he := finiteWait (1-b*ρ) r
      rw [sub_sub_cancel] at he
      rw [le_div_iff₀ (sub_pos.mpr h), mul_comm, he]
      exact sub_le_self _ (pow_nonneg (mul_nonneg hb hρ) _)

/- DCP18–19. Pointwise cap, positive interval arithmetic and report costs. -/
theorem cappedSecond (s : Finset ι) (p w : ι → ℝ) (B : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hc : ∀ i ∈ s, w i ≤ B) (hm : ∑ i ∈ s, p i*w i = 1) :
    ∑ i ∈ s, p i*(w i)^2 ≤ B := by
  calc
    _ ≤ ∑ i ∈ s, p i*w i*B := by
      refine sum_le_sum fun i hi => ?_
      rw [sq, ← mul_assoc]
      exact mul_le_mul_of_nonneg_left (hc i hi) (mul_nonneg (hp i hi) (hw i hi))
    _ = B := by rw [← sum_mul, hm, one_mul]

theorem intervalWidth (s S t T : ℝ) (hs : 0 < s) (ht : 0 < t)
    (hS : 0 < S) (hT : 0 < T) :
    S/(S+t)-s/(s+T) = (S*T-s*t)/((S+t)*(s+T)) := by
  field_simp
  ring

theorem fourthOrderBound (e : ℝ) (he : 0 ≤ e) (hu : e ≤ 1) :
    (1+e)^4-1 ≤ 15*e := by
  have h₂ := mul_le_mul_of_nonneg_left hu he
  have h₃ := mul_le_mul_of_nonneg_left hu (sq_nonneg e)
  have h₄ := mul_le_mul_of_nonneg_left hu (pow_nonneg he 3)
  linarith

theorem reportCost (s : Finset ι) (p cost k t l : ι → ℝ) (d B : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∀ i ∈ s, 0 ≤ t i)
    (hl : ∀ i ∈ s, l i ≤ B) (hc : ∀ i ∈ s, cost i ≤ d*k i + l i*t i) :
    ∑ i ∈ s, p i*cost i ≤
      d*(∑ i ∈ s, p i*k i) + B*(∑ i ∈ s, p i*t i) := by
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  refine sum_le_sum fun i hi => ?_
  have h := (hc i hi).trans (add_le_add le_rfl (mul_le_mul_of_nonneg_right (hl i hi) (ht i hi)))
  calc
    _ ≤ p i*(d*k i+B*t i) := mul_le_mul_of_nonneg_left h (hp i hi)
    _ = _ := by ring


#print axioms hingeUpper
#print axioms hingeWitness
#print axioms rightTail
#print axioms transportJensen
#print axioms fibreJacobian
#print axioms highMass
#print axioms graphProjection
#print axioms graphLeastSquares
#print axioms compressionTail
#print axioms resolvent
#print axioms weightedSwap
#print axioms oddSwap
#print axioms antiFixed
#print axioms antiConstant
#print axioms nullPair
#print axioms quadraticCertificate
#print axioms compressedGram
#print axioms dualFilter
#print axioms propagation
#print axioms outerFactors
#print axioms oddSignal
#print axioms windowMass
#print axioms tableSecondMoment
#print axioms reportNormalize
#print axioms reportCancel
#print axioms reciprocalCauchy
#print axioms waitingTime
#print axioms averageCut
#print axioms collisionPrice
#print axioms sumAllCollisions
#print axioms actualPoolSize
#print axioms shortCircleRatio
#print axioms oneDyadicTerm
#print axioms finiteWait
#print axioms posteriorInvariant
#print axioms commonAndRemainder
#print axioms replayResidual
#print axioms replayBound
#print axioms correctionOnPath
#print axioms tiltedPool
#print axioms inverseMean
#print axioms productOfMeans
#print axioms conditionalPositive
#print axioms conditionalNegative
#print axioms markovRatio
#print axioms upperTangent
#print axioms lowerTangent
#print axioms averageTangent
#print axioms positiveBranch
#print axioms negativeBranch
#print axioms acceptedOdds
#print axioms finiteCoin
#print axioms coinCauchy
#print axioms costFromCauchy
#print axioms coinWait
#print axioms meanTilt
#print axioms meanSecond
#print axioms scheduledCoin
#print axioms batchSecondLe
#print axioms stageRate
#print axioms stageDecay
#print axioms stageReach
#print axioms weightedStageTail
#print axioms cappedSecond
#print axioms intervalWidth
#print axioms fourthOrderBound
#print axioms reportCost

end Fibres233
