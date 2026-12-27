import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.Ring.Pow
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! RTR233 checks finite algebra only. The continuum and RG inputs are in README.md. -/
noncomputable section
namespace Return233
open Finset
variable {ι : Type*}

/- RTR3–10. -/
theorem interpolation (p q : ℝ) (hq : 0 < q) (hp : q ≤ p) :
    let θ := p/(2*p-q)
    (1-θ)/(q/2) + θ/p = 1/q ∧ 1/2 ≤ θ ∧ θ ≤ 1 := by
  have hp' : 0 < p := hq.trans_le hp
  have hd : 0 < 2*p-q := by linarith
  dsimp
  refine ⟨?_, ?_, ?_⟩
  · generalize heq : (2*p-q) = d
    have hdp : 0 < d := heq ▸ hd
    field_simp
    rw [← heq]
    ring
  · rw [le_div_iff₀ hd]
    linarith
  · rw [div_le_iff₀ hd]
    linarith

theorem replicaEntropy (p θ f D x z c : ℝ) (hp : 0 < p) (ht : 0 < θ)
    (h : θ*f ≤ D+(1-θ)*x+θ/p*z) :
    (p*f-(z-c))/p ≤ D/θ+(1-θ)*x/θ+c/p := by
  field_simp at h ⊢
  linarith

theorem coarsePrice (D x y θ : ℝ) (hd : 0 ≤ D) (hx : 0 ≤ x)
    (hy : y ≤ x) (ht : 1/2 ≤ θ) :
    D/θ+(1-θ)*x/θ+y ≤ 2*D+2*x := by
  have hp : 0 < θ := by linarith
  have h1 : D/θ ≤ 2*D := by
    rw [div_le_iff₀ hp]
    nlinarith
  have h2 : (1-θ)*x/θ ≤ x := by
    rw [div_le_iff₀ hp]
    nlinarith
  linarith

theorem fourSteps (p q r s D a b c d : ℝ)
    (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) (hs : 0 < s) :
    s*(2*(r*(2*(q*(2*(p*(2*D+a))+b))+c))+d)/(p*q*r*s)
      = 16*D+8*a+4*b/p+2*c/(p*q)+d/(p*q*r) := by
  field_simp
  ring

theorem volume (r x y z d : ℝ) (hr : 0 < r) (hd : 0 < d) :
    r*x*y*z/d^4 = (r/d)^4 * (x*y*z/r^3) := by field_simp

theorem secondAxis (K r x y z : ℝ) (hk : 0 < K) (hx : 0 < x) :
    r/K * (K*z+K*y*z/x^3) = r*z+r*y*z/x^3 := by field_simp

theorem thirdAxis (K r x y z : ℝ) (hk : 0 < K) (hy : 0 < y) :
    r*x/K^2 * (K^2+K^2*z/y^3) = r*x+r*x*z/y^3 := by field_simp

theorem fourthAxis (K r x y z : ℝ) (hk : 0 < K) (hz : 0 < z) :
    r*x*y/K^3 * (K^2+K^3/z^3) = r*x*y/K+r*x*y/z^3 := by field_simp

theorem smallerVolume (r x a : ℝ) (hr : 0 < r) (h : r ≤ x) (ha : 0 ≤ a) :
    r*a/x^3 ≤ x*a/r^3 := by
  have hx := hr.trans_le h
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hr.le h 4) ha]

theorem shorterPeriod (r t a b : ℝ) (ht : 0 < t) (hr : r ≤ 8*t)
    (hp : 0 < r) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    a + b/t^3 ≤ 512 * (a + b/r^3) := by
  have h : b/t^3 ≤ 512*(b/r^3) := by
    rw [← mul_div_assoc, div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith [mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hp.le hr 3) hb]
  linarith

theorem absorb (s t a b : ℝ) (ha : 0 ≤ a)
    (hs : s ≤ a+t/2048) (ht : t ≤ 2*b) (hb : b ≤ 512*a) : s ≤ 2*a := by linarith

/- RTR13–16. -/
theorem arcCauchy (s : Finset ι) (a b : ι → ℝ) (z t : ℝ)
    (hz : 0 < z) (ha : ∑ i ∈ s, (a i)^2 ≤ t) (hb : ∑ i ∈ s, (b i)^2 ≤ z^2) :
    ((∑ i ∈ s, a i*b i)/z)^2 ≤ t := by
  rw [div_pow, div_le_iff₀ (by positivity)]
  have hp : 0 ≤ ∑ i ∈ s, (b i)^2 := sum_nonneg fun _ _ => sq_nonneg _
  have ht : 0 ≤ t := (sum_nonneg fun _ _ => sq_nonneg _).trans ha
  exact (sum_mul_sq_le_sq_mul_sq s a b).trans (mul_le_mul ha hb hp ht)

theorem densityEvent (s : Finset ι) (p q : ι → ℝ) (u : ℝ) (hu : 0 < u)
    (h : ∀ i ∈ s, u*q i ≤ p i) (hp : ∑ i ∈ s, p i ≤ 1) :
    ∑ i ∈ s, q i ≤ 1/u := by
  rw [le_div_iff₀ hu, mul_comm, mul_sum]
  exact (sum_le_sum h).trans hp

theorem twoAxes (x y z G : ℝ)
    (hx : x^2 ≤ G*y) (h : y^2 ≤ G*z) : x^4 ≤ G^3*z := by
  calc
    _ = (x^2)^2 := by ring
    _ ≤ (G*y)^2 := pow_le_pow_left₀ (sq_nonneg _) hx _
    _ = G^2*y^2 := mul_pow _ _ _
    _ ≤ G^2*(G*z) := mul_le_mul_of_nonneg_left h (sq_nonneg G)
    _ = _ := by ring

theorem redrawTerm (w g total n : ℝ) (ht : 0 < total) :
    w/total * (total/n*g) = w*g/n := by field_simp

theorem redrawIntegral (s : Finset ι) (w g : ι → ℝ) (n : ℝ)
    (ht : 0 < ∑ j ∈ s, w j) :
    ∑ i ∈ s, w i/(∑ j ∈ s, w j) * ((∑ j ∈ s, w j)/n*g i)
       = (∑ i ∈ s, w i*g i)/n := by
  simp_rw [redrawTerm _ _ _ _ ht, div_eq_mul_inv, ← sum_mul]

theorem redrawStar (w total n z : ℝ) (ht : 0 < total) :
    w/total * (total/n/z) = w/(n*z) := by field_simp

theorem truncatedSecond (s : Finset ι) (p y : ι → ℝ) (A : ℝ) (hA : 0 ≤ A)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hy : ∀ i ∈ s, 0 ≤ y i ∧ y i ≤ A)
    (ht : ∑ i ∈ s, p i*y i ≤ 1) : ∑ i ∈ s, p i*(y i)^2 ≤ A := by
  calc
    _ ≤ ∑ i ∈ s, p i*y i*A := by
      refine sum_le_sum fun i hi => ?_
      rw [mul_assoc, sq]
      exact mul_le_mul_of_nonneg_left
        (mul_le_mul_of_nonneg_left (hy i hi).2 (hy i hi).1) (hp i hi)
    _ ≤ A := by rw [← sum_mul]; simpa using mul_le_mul_of_nonneg_right ht hA

theorem meanDeviation (s : Finset ι) (p y : ι → ℝ) (m e : ℝ) (he : 0 ≤ e)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∑ i ∈ s, p i = 1)
    (hv : ∑ i ∈ s, p i*(y i-m)^2 ≤ e^2) :
    ∑ i ∈ s, p i*|y i-m| ≤ e := by
  have h : (∑ i ∈ s, p i*|y i-m|)^2 ≤
      (∑ i ∈ s, p i) * ∑ i ∈ s, p i*(y i-m)^2 := by
    refine sum_sq_le_sum_mul_sum_of_sq_le_mul s hp ?_ ?_
    · exact fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
    · intro i _
      rw [mul_pow, sq_abs]
      exact le_of_eq (by ring)
  rw [ht, one_mul] at h
  nlinarith

theorem deficit (s : Finset ι) (p x y : ι → ℝ) (m e : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∑ i ∈ s, p i = 1)
    (hy : ∀ i ∈ s, y i ≤ x i) (hm : m ≤ 1)
    (h : ∑ i ∈ s, p i*|y i-m| ≤ e) :
    ∑ i ∈ s, p i*max (1-x i) 0 ≤ 1-m+e := by
  calc
    _ ≤ ∑ i ∈ s, p i*((1-m)+|y i-m|) := by
      refine sum_le_sum fun i hi => mul_le_mul_of_nonneg_left ?_ (hp i hi)
      exact max_le (by linarith [hy i hi, neg_le_abs (y i-m)])
        (by linarith [abs_nonneg (y i-m)])
    _ ≤ _ := by simp_rw [mul_add]; rw [sum_add_distrib, ← sum_mul, ht, one_mul]; linarith

theorem lowTail (x : ℝ) (h : x < 1/2) : 1 ≤ 2*max (1-x) 0 := by
  linarith [le_max_left (1-x) 0]

theorem highTail (x y n u : ℝ) (hn : 0 < n) (hx : x ≤ n*u) (hy : y/n ≤ u) :
    (x+y)/n ≤ 2*u := by
  rw [add_div]
  rw [mul_comm] at hx
  linarith [(div_le_iff₀ hn).mpr hx]

theorem tvDeficit (s : Finset ι) (p w : ι → ℝ)
    (ht : ∑ i ∈ s, p i*w i = ∑ i ∈ s, p i) :
    ∑ i ∈ s, p i*|1-w i| = 2 * ∑ i ∈ s, p i*max (1-w i) 0 := by
  have eq : ∀ i, p i*|1-w i| = 2*(p i*max (1-w i) 0) + p i*w i - p i := by
    intro i
    rcases le_total 0 (1-w i) with h|h
    · rw [abs_of_nonneg h, max_eq_left h]; ring
    · rw [abs_of_nonpos h, max_eq_right h]; ring
  simp_rw [eq]
  rw [sum_sub_distrib, sum_add_distrib, ← mul_sum, ht, add_sub_cancel_right]

/- RTR17–20. -/
theorem selectedInverse (l j s n f : ℝ) (hj : 0 < j) (hs : 0 < s) :
    l*j/s * (s/(n*j)*f) = l*f/n := by field_simp

theorem poolInverse (s : Finset ι) (l j f : ι → ℝ) (total n : ℝ)
    (hj : ∀ i ∈ s, 0 < j i) (hs : 0 < total) :
    (∑ i ∈ s, l i*j i/total*(total/(n*j i)*f i)) = (∑ i ∈ s, l i*f i)/n := by
  calc
    _ = ∑ i ∈ s, l i*f i/n := sum_congr rfl fun i hi =>
      selectedInverse _ _ _ _ _ (hj i hi) hs
    _ = _ := by simp_rw [div_eq_mul_inv, ← sum_mul]

theorem reversedPosterior (p l j s n f : ℝ) (hj : 0 < j) (hs : 0 < s) :
    p * (l*j/s) * (s/(n*j)*f) = p * (l*f/n) := by
  rw [mul_assoc, selectedInverse _ _ _ _ _ hj hs]

theorem splitDistinguished (l j y n f z r : ℝ)
    (hj : 0 < j) (hz : 0 < z) (hr : 0 < r) :
    (l*j+y)/(n*j)*f = f/(r/z)*(y/(n*z))*(r/j)+l*f/n := by
  field_simp
  ring

theorem honestInverseExample :
    (1/2:ℝ) * (1/(1/2)+1/(3/2)) = 4/3 ∧
    (1/2:ℝ) * ((1/2)*(1/(1/2))+(3/2)*(1/(3/2))) = 1 := by norm_num

theorem poolOrdinary (s : Finset ι) (p y : ι → ℝ) (z m : ℝ)
    (hz : 0 < z) (hm : 0 < m) (h : ∑ i ∈ s, p i*y i ≤ m*z) :
    (∑ i ∈ s, p i*(y i/(m*z))) ≤ 1 := by
  simp_rw [div_eq_mul_inv, ← mul_assoc, ← sum_mul]
  rw [← div_eq_mul_inv, div_le_iff₀ (by positivity), one_mul]
  exact h

theorem goodInverse (x y z w U : ℝ)
    (hU : 2 ≤ U) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (h1 : x ≤ U) (h2 : y ≤ U) (h3 : z ≤ 2) (h4 : w ≤ 1) :
    x*y*z+w ≤ U^4 := by
  have hu : 0 ≤ U := by linarith
  have h : x*y*z ≤ U*U*2 :=
    mul_le_mul (mul_le_mul h1 h2 hy hu) h3 hz (by positivity)
  have h2u : 4 ≤ U^2 := by nlinarith
  nlinarith [mul_nonneg (sub_nonneg.mpr h2u) (sq_nonneg U)]

/- RTR21–30. -/
theorem geometricUnbias (j : ℕ) (a : ℝ) :
    (1/(2:ℝ)^(j+1))*(2^(j+1)*a) = a := by field_simp

theorem geometricEnvelope (j : ℕ) (x b : ℝ) (hb : 0 ≤ b)
    (hx : x ≤ b*(1/6)^j) : 2^(j+1)*x ≤ 2*b := by
  have h : (2:ℝ)^j*(1/6)^j ≤ 1 := by
    rw [← mul_pow]
    exact pow_le_one₀ (by norm_num) (by norm_num)
  calc
    _ ≤ 2^(j+1)*(b*(1/6)^j) := mul_le_mul_of_nonneg_left hx (by positivity)
    _ = 2*b*(2^j*(1/6)^j) := by rw [pow_succ]; ring
    _ ≤ 2*b := by simpa using mul_le_mul_of_nonneg_left h (show 0 ≤ 2*b by positivity)

theorem directedTail (a b c : ℝ) (ha : 1 ≤ a) (hb : 0 ≤ b) (hc : c ≤ b) :
    (a+c)/a ≤ 1+b := by
  rw [div_le_iff₀ (by linarith : 0 < a)]
  nlinarith

theorem signedCorrection (head tail : ℝ) (hh : 1/3 ≤ head) (ht : -1/10 ≤ tail) :
    0 < head+tail := by linarith

theorem rawWeight (y Y p l a q w : ℝ)
    (hY : 0 < Y) (ha : 0 < a) (hq : 0 < q) :
    y*l*w/p = y/Y * ((Y*a/p)/q) * (l*q) * (w/a) := by field_simp

theorem starNode (c y l f w z : ℝ) (hf : 0 < f) (hz : 0 < z) :
    c*y*l*w/z = c*(y/f)*(l*f)*(w/z) := by field_simp

theorem subsegment (r a b x y : ℝ) (ha : 0 < a) (hb : 0 < b) :
    x*y*r = (r/(a*b))*(x*a)*(y*b) := by field_simp

theorem goodSlotExponent (b : ℝ) (hb : 64 ≤ b) :
    1+4*b ≤ 2*b^2 ∧ 2+16*b+8 ≤ b^2 := by constructor <;> nlinarith

theorem batchTailCost (a : ℝ) (ha : 1 ≤ a) : a/(a^2) = 1/a := by
  have hp : 0 < a := by linarith
  field_simp

theorem shrink (s b m : ℝ) (hb : 0 < b) (hs : b ≤ s) (h : m ≤ s/b+1) :
    4*m ≤ 8*s/b := by
  have h1 : 1 ≤ s/b := (le_div_iff₀ hb).mpr (by simpa)
  rw [mul_div_assoc]
  linarith

theorem cascadePrice (h g x b a : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 1)
    (hb : 0 ≤ b) (h1 : x ≤ b-h) :
    g+a*x ≤ g+b-a*h := by nlinarith

theorem pathExponent (d n : ℕ) (a : ℝ) :
    ((a:ℝ)^d)^n = a^(d*n) := by rw [pow_mul]

theorem finalTV (x y t : ℝ) (hx : x ≤ t/2) (hy : y ≤ t/2) :
    x+y ≤ t := by linarith

#print axioms interpolation
#print axioms replicaEntropy
#print axioms coarsePrice
#print axioms fourSteps
#print axioms volume
#print axioms secondAxis
#print axioms thirdAxis
#print axioms fourthAxis
#print axioms smallerVolume
#print axioms shorterPeriod
#print axioms absorb
#print axioms arcCauchy
#print axioms densityEvent
#print axioms twoAxes
#print axioms redrawTerm
#print axioms redrawIntegral
#print axioms redrawStar
#print axioms truncatedSecond
#print axioms meanDeviation
#print axioms deficit
#print axioms lowTail
#print axioms highTail
#print axioms tvDeficit
#print axioms selectedInverse
#print axioms poolInverse
#print axioms reversedPosterior
#print axioms splitDistinguished
#print axioms honestInverseExample
#print axioms poolOrdinary
#print axioms goodInverse
#print axioms geometricUnbias
#print axioms geometricEnvelope
#print axioms directedTail
#print axioms signedCorrection
#print axioms rawWeight
#print axioms starNode
#print axioms subsegment
#print axioms goodSlotExponent
#print axioms batchTailCost
#print axioms shrink
#print axioms cascadePrice
#print axioms pathExponent
#print axioms finalTV

end Return233
