import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- DPE. Finite positive arrays, elementary derivatives, scalar estimates.
   The Wilson kernels, differential operators and limits are in README.md. -/

noncomputable section
namespace Persistence200
open Finset
variable {ι κ : Type*}

section Averages

theorem expTangent (x y : ℝ) :
    Real.exp y + Real.exp y * (x-y) ≤ Real.exp x := by
  have h := mul_le_mul_of_nonneg_left (Real.add_one_le_exp (x-y))
    (Real.exp_pos y).le
  rw [← Real.exp_add, show y+(x-y) = x by ring] at h
  linarith

theorem finiteExp (s : Finset ι) (p x : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1) :
    Real.exp (∑ i ∈ s, p i*x i) ≤ ∑ i ∈ s, p i*Real.exp (x i) := by
  let m := ∑ i ∈ s, p i*x i
  have h : ∑ i ∈ s, (p i*Real.exp m+(p i*x i)*Real.exp m-p i*(m*Real.exp m))
      ≤ ∑ i ∈ s, p i*Real.exp (x i) := by
    apply sum_le_sum
    intro i hi
    nlinarith only [mul_le_mul_of_nonneg_left (expTangent (x i) m) (hp i hi)]
  rw [sum_sub_distrib, sum_add_distrib, ← sum_mul, ← sum_mul, ← sum_mul, hn] at h
  change 1*Real.exp m+m*Real.exp m-1*(m*Real.exp m) ≤ _ at h
  change Real.exp m ≤ _
  linarith

theorem logTangent (x a : ℝ) (hx : 0 < x) (ha : 0 < a) :
    Real.log x ≤ Real.log a + (x/a-1) := by
  have h := Real.log_le_sub_one_of_pos (div_pos hx ha)
  rw [Real.log_div hx.ne' ha.ne'] at h
  linarith

theorem finiteLog (s : Finset ι) (p x : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hx : ∀ i ∈ s, 0 < x i)
    (hn : ∑ i ∈ s, p i = 1) (a : ℝ) (ha : 0 < a)
    (he : ∑ i ∈ s, p i*x i = a) :
    ∑ i ∈ s, p i*Real.log (x i) ≤ Real.log a := by
  have h : ∑ i ∈ s, p i*Real.log (x i)
      ≤ ∑ i ∈ s, (p i*Real.log a+(p i*x i)/a-p i) := by
    apply sum_le_sum
    intro i hi
    have hh := mul_le_mul_of_nonneg_left (logTangent _ _ (hx i hi) ha) (hp i hi)
    rw [mul_add, mul_sub, ← mul_div_assoc, mul_one] at hh
    linarith
  simp only [div_eq_mul_inv] at h
  rw [sum_sub_distrib, sum_add_distrib, ← sum_mul, ← sum_mul, hn, he,
    mul_inv_cancel₀ ha.ne'] at h
  linarith

theorem negativeMoment (s : Finset ι) (p x : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hx : ∀ i ∈ s, 0 < x i)
    (hn : ∑ i ∈ s, p i = 1) (a c : ℝ) (ha : 0 < a) (hc : 0 ≤ c)
    (he : ∑ i ∈ s, p i*x i = a) :
    Real.exp (-c*Real.log a) ≤ ∑ i ∈ s, p i*Real.exp (-c*Real.log (x i)) := by
  refine le_trans ?_ (finiteExp s p (fun i => -c*Real.log (x i)) hp hn)
  apply Real.exp_le_exp.mpr
  calc
    _ ≤ -c*(∑ i ∈ s, p i*Real.log (x i)) :=
      mul_le_mul_of_nonpos_left (finiteLog s p x hp hx hn a ha he) (by linarith)
    _ = _ := by rw [mul_sum]; apply sum_congr rfl; intros; ring

theorem eraseExtraSlice (s : Finset ι) (p h v : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hh : ∀ i ∈ s, 0 < h i) (hv : ∀ i ∈ s, 0 < v i)
    (hn : ∑ i ∈ s, p i*h i = 1) (a c : ℝ) (ha : 0 < a) (hc : 0 ≤ c)
    (he : ∑ i ∈ s, p i*v i = a) :
    Real.exp (-c*Real.log a) ≤
      ∑ i ∈ s, p i*h i*Real.exp (c*(Real.log (h i)-Real.log (v i))) := by
  have hsum : ∑ i ∈ s, p i*h i*(v i/h i) = a := by
    rw [← he]
    apply sum_congr rfl
    intro i hi
    have := hh i hi
    field_simp
  refine le_trans (negativeMoment s (fun i => p i*h i) (fun i => v i/h i)
    (fun i hi => mul_nonneg (hp i hi) (hh i hi).le)
    (fun i hi => div_pos (hv i hi) (hh i hi)) hn a c ha hc hsum) ?_
  apply le_of_eq
  apply sum_congr rfl
  intro i hi
  rw [Real.log_div (hv i hi).ne' (hh i hi).ne']
  congr 2
  ring

theorem weightedExp (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (a : κ → ℝ) (x : ι → κ → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ j ∈ t, 0 ≤ a j) (hn : ∑ j ∈ t, a j = 1)
    (h : ∀ j ∈ t, ∑ i ∈ s, p i*Real.exp (x i j) ≤ 1) :
    ∑ i ∈ s, p i*Real.exp (∑ j ∈ t, a j*x i j) ≤ 1 := by
  calc
    _ ≤ ∑ i ∈ s, p i*(∑ j ∈ t, a j*Real.exp (x i j)) := by
      exact sum_le_sum fun i _hi => mul_le_mul_of_nonneg_left
        (finiteExp t a (x i) ha hn) (hp i _hi)
    _ = ∑ j ∈ t, a j*(∑ i ∈ s, p i*Real.exp (x i j)) := by
      simp only [mul_sum]
      rw [sum_comm]
      apply sum_congr rfl
      intro j _
      apply sum_congr rfl
      intros
      ring
    _ ≤ ∑ j ∈ t, a j := by
      exact sum_le_sum fun j hj => mul_le_of_le_one_right (ha j hj) (h j hj)
    _ = _ := hn

theorem finiteEntropy (s : Finset ι) (p x : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1)
    (h : ∑ i ∈ s, p i*Real.exp (x i) ≤ 1) :
    ∑ i ∈ s, p i*x i ≤ 0 := by
  exact Real.exp_le_one_iff.mp ((finiteExp s p x hp hn).trans h)

theorem averageDiv (s : Finset ι) (f : ι → ℝ) (m : ℝ) :
    (∑ i ∈ s, f i)/m = ∑ i ∈ s, f i/m := by
  simp only [div_eq_mul_inv, sum_mul]

theorem entropyForm (s : Finset ι) (w z v : ι → ℝ) (k p m : ℝ)
    (hm : 0 < m) (hw : ∀ i ∈ s, 0 ≤ w i) (hn : ∑ i ∈ s, w i = m)
    (h : ∑ i ∈ s, w i/m*Real.exp (k*v i+Real.log m-p*z i) ≤ 1) :
    k*(∑ i ∈ s, w i*v i) ≤ p*(∑ i ∈ s, w i*z i)-m*Real.log m := by
  have hn' : ∑ i ∈ s, w i/m = 1 := by
    rw [← averageDiv, hn, div_self hm.ne']
  have ht := finiteEntropy s (fun i => w i/m)
    (fun i => k*v i+Real.log m-p*z i)
    (fun i hi => div_nonneg (hw i hi) hm.le) hn' h
  have he : ∑ i ∈ s, (w i/m)*(k*v i+Real.log m-p*z i) =
      (k*(∑ i ∈ s, w i*v i)+m*Real.log m-p*(∑ i ∈ s, w i*z i))/m := by
    conv_rhs => lhs; lhs; rhs; lhs; rw [← hn]
    rw [mul_sum, mul_sum, sum_mul, ← sum_add_distrib, ← sum_sub_distrib, averageDiv]
    apply sum_congr rfl
    intros
    ring
  rw [he, div_nonpos_iff] at ht
  rcases ht with ht | ht
  · linarith [ht.1]
  · linarith [ht.2]

end Averages

section Static

theorem sliceDensity (k a b c d : ℝ) (hk : 0 < k) (hc : 0 < c) (hd : 0 < d) :
    (a*b/k)/(c^2/k*(d^2/k)) = k*a*b/(c^2*d^2) := by field_simp

theorem stripDensity (k a b c d e f : ℝ) (hk : 0 < k) (hc : 0 < c)
    (hd : 0 < d) (he : 0 < e) (hf : 0 < f) :
    (c*d/e)*(k*a/(c*f))*(k*b/(d*f))/k = k*a*b/(e*f^2) := by field_simp

theorem auxiliaryNormal (s : Finset ι) (a b d : ι → ℝ) (z k : ℝ)
    (hz : 0 < z) (hk : 0 < k) (hd : ∀ i ∈ s, 0 < d i)
    (he : ∑ i ∈ s, a i*b i = z) :
    ∑ i ∈ s, (d i^2/k)*(k*a i*b i/(z*d i^2)) = 1 := by
  calc
    _ = ∑ i ∈ s, (a i*b i)/z := by
      apply sum_congr rfl
      intro i hi
      have := hd i hi
      field_simp
    _ = _ := by rw [← averageDiv, he, div_self hz.ne']

theorem directionalSquare (s : Finset ι) (d f : ι → ℝ) (a k : ℝ)
    (hk : 0 < k) (ha : 0 < a) (hd : ∀ i ∈ s, 0 < d i)
    (hn : ∑ i ∈ s, f i^2 = a^2) :
    ∑ i ∈ s, (d i^2/k)*(k*f i/(a*d i))^2 = k := by
  calc
    _ = ∑ i ∈ s, (k/a^2)*f i^2 := by
      apply sum_congr rfl
      intro i hi
      have := hd i hi
      field_simp
    _ = _ := by rw [← mul_sum, hn]; field_simp

theorem twoConditionals (s : Finset ι) (t : Finset κ) (p u : ι → ℝ) (q v : κ → ℝ) :
    ∑ i ∈ s, ∑ j ∈ t, (p i*q j)*(u i*v j) =
      (∑ i ∈ s, p i*u i)*(∑ j ∈ t, q j*v j) := by
  rw [sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  apply sum_congr rfl
  intros
  ring

theorem centredRatio (s : Finset ι) (t : Finset κ) (p u : ι → ℝ) (q v : κ → ℝ)
    (m : ℝ) (hm : 0 < m) (he : ∑ j ∈ t, q j*v j = m) :
    ∑ i ∈ s, ∑ j ∈ t, (p i*q j)*(u i*v j)*(u i/m) =
      ∑ i ∈ s, p i*(u i)^2 := by
  apply sum_congr rfl
  intro i _
  calc
    _ = ∑ j ∈ t, (p i*u i^2/m)*(q j*v j) := by
      apply sum_congr rfl
      intros
      ring
    _ = _ := by rw [← mul_sum, he, div_mul_cancel₀ _ hm.ne']

theorem unequalRatio (x y z : ℝ) (hy : 0 < y)
    (hz : 0 ≤ z) (he : x^2 ≤ y*z^2) : x / Real.sqrt y ≤ z := by
  rw [div_le_iff₀ (Real.sqrt_pos.mpr hy)]
  apply le_of_sq_le_sq _ (by positivity)
  rw [mul_pow, Real.sq_sqrt hy.le]
  nlinarith

theorem terminalProduct (x y a b m n : ℝ)
    (hx : x^2 ≤ m*a) (hy : y^2 ≤ n*b)
    (hm : 0 < m) (hn : 0 < n) (ha : 0 ≤ a) :
    (x*y)^2/(m*n) ≤ a*b := by
  rw [div_le_iff₀ (by positivity : 0 < m*n), mul_pow]
  exact (mul_le_mul hx hy (sq_nonneg _) (by positivity)).trans_eq (by ring)

theorem inverseAtBridge (s : Finset ι) (p u : ι → ℝ) (m z : ℝ)
    (hz : 0 < z) (he : ∑ i ∈ s, p i*u i = z) :
    ∑ i ∈ s, (p i*u i)*(m/z) = m := by
  rw [← sum_mul, he]
  field_simp

theorem dominateArm (h k r x y m n : ℝ)
    (hk : 0 < k) (hr : 0 < r) (hm : 0 < m) (hn : 0 < n)
    (hh : 0 ≤ h) (hx : 0 ≤ x) (hy : 0 ≤ y) (hb : m*n ≤ k*r) :
    (h*x*y/k)/r ≤ h*(x/m)*(y/n) := by
  field_simp
  nlinarith only [mul_le_mul_of_nonneg_left hb (by positivity : 0 ≤ h*x*y)]

end Static

section WeightedEnergy

theorem scheduleEnds :
    (1-3*(0:ℝ)^2+2*0^3 = 1) ∧ (1-3*(1:ℝ)^2+2*1^3 = 0) := by norm_num

theorem scheduleDerivative (v : ℝ) :
    HasDerivAt (fun x : ℝ => 1-3*x^2+2*x^3) (-(6*v*(1-v))) v := by
  have h := ((hasDerivAt_const v (1:ℝ)).sub
    (((hasDerivAt_id' v).pow 2).const_mul 3)).add (((hasDerivAt_id' v).pow 3).const_mul 2)
  convert h using 1 <;> try rfl
  norm_num
  ring

theorem scheduleFactors (v : ℝ) :
    (1-3*v^2+2*v^3 = (1-v)^2*(1+2*v)) ∧
    (1-(1-3*v^2+2*v^3) = v^2*(3-2*v)) := by
  constructor <;> ring

theorem scheduleBudget (v : ℝ) (h : 0 ≤ v) (ht : v ≤ 1) :
    (6*v*(1-v))^2 ≤ 12*(1-3*v^2+2*v^3)*(1-(1-3*v^2+2*v^3)) := by
  nlinarith only [show 0 ≤ 48*(v*(1-v))^3 by
    have : 0 ≤ 1-v := by linarith
    positivity]

theorem heatDefect (p a b u f g β : ℝ) (hβ : 0 < β) :
    (1-p)*(-a^2/(2*β))+p*(-b^2/(2*β))+u*(g-f)+((1-p)*a+p*b)^2/(2*β) =
    u*(g-f)-p*(1-p)*(b-a)^2/(2*β) := by field_simp; ring

theorem parabolicLift (p a b : ℝ) :
    (1-p)*a^2+p*b^2-((1-p)*a+p*b)^2 = p*(1-p)*(b-a)^2 := by ring

theorem gaugeTransfer (u a b : ℝ) (h : (1-u)*a+u*b = 0) :
    (u*b)^2 = ((1-u)*a)^2 := by
  rw [show u*b = -((1-u)*a) by linarith, neg_sq]

theorem shareTwice (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith only [sq_nonneg (x-y)]

theorem endpointConstant (u : ℝ) (hl : 0 ≤ u) (hr : u ≤ 1) :
    2*((1-u)^2+u^2)+12*(min u (1-u))^2 ≤ 4 := by
  rcases le_total u (1-u) with h | h
  · rw [min_eq_left h]
    nlinarith only [mul_nonneg (show 0 ≤ 1-2*u by linarith) (show 0 ≤ 8*u+2 by linarith)]
  · rw [min_eq_right h]
    nlinarith only [mul_nonneg (show 0 ≤ 2*u-1 by linarith) (show 0 ≤ 10-8*u by linarith)]

theorem bridgeBudget (b β A t : ℝ) (hb : 0 < b) (hβ : 0 < β)
    (ht : 0 ≤ t) (h : A ≤ 12*t) :
    (b^2/128)*(4/(b^2*(7/8)*β))*A ≤ t/(2*β) := by
  field_simp
  linarith

theorem costCombine (s : Finset ι) (p g z : ι → ℝ) (k a : ℝ)
    (hk : 0 < k) (h : ∑ i ∈ s, p i*g i*Real.exp (z i) ≤ k*a) :
    ∑ i ∈ s, p i*(g i/k)*Real.exp (z i) ≤ a := by
  rw [← mul_le_mul_iff_right₀ hk, mul_sum]
  refine le_trans ?_ h
  apply sum_le_sum
  intro i hi
  exact le_of_eq (by field_simp)

theorem generatorFactors (p a x y : ℝ) :
    ((p-1)*x+(1+a)*y)*(x-a*y) =
      (p-1)*x^2+(1+2*a-p*a)*x*y-a*(1+a)*y^2 := by ring

theorem squareIdentity (p a : ℝ) :
    (1+2*a-p*a)^2+4*(p-1)*a*(1+a) = (1+p*a)^2 := by ring

theorem generatorUpper (p a x y : ℝ) (hp : 1 < p) :
    -p*((p-1)*x^2+(1+2*a-p*a)*x*y-a*(1+a)*y^2) ≤
      (p*(1+p*a)^2)/(4*(p-1))*y^2 := by
  have h1 : 0 < p-1 := by linarith
  have h2 : 0 < p := by linarith
  rw [div_mul_eq_mul_div, le_div_iff₀ (by positivity : 0 < 4*(p-1))]
  nlinarith only [mul_nonneg h2.le (sq_nonneg (2*(p-1)*x+(1+2*a-p*a)*y))]

theorem generatorSum (s : Finset ι) (w x y : ι → ℝ) (p a : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hp : 1 < p) :
    ∑ i ∈ s, w i*(-p*(((p-1)*x i+(1+a)*y i)*(x i-a*y i))) ≤
      p*(1+p*a)^2/(4*(p-1))*(∑ i ∈ s, w i*(y i)^2) := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [generatorFactors]
  nlinarith only [mul_le_mul_of_nonneg_left (generatorUpper p a (x i) (y i) hp) (hw i hi)]

theorem densityEntropy (g u v k p m : ℝ) (hm : 0 < m) :
    g*Real.exp (p*u)/m * Real.exp (k*v+Real.log m-p*u)
      = g*Real.exp (k*v) := by
  rw [div_mul_eq_mul_div, mul_assoc, ← Real.exp_add,
      show p*u+(k*v+Real.log m-p*u) = k*v+Real.log m by ring,
      Real.exp_add, Real.exp_log hm]
  field_simp

theorem exponentDrift (p m k j a x y : ℝ) (hp : 1 < p) (hm : 0 < m) (hk : 0 < k)
    (h1 : x ≤ (p*(1+p*a)^2)/(4*(p-1))*j)
    (h2 : k*j ≤ p*y-m*Real.log m) :
    x/(p*m) ≤ p^2*(1+p*a)^2/(4*k*(p-1)) *
      ((p*y-m*Real.log m)/(p^2*m)) := by
  have hp' : 0 < p := by linarith
  have ht : 0 < p-1 := by linarith
  have hs := mul_le_mul_of_nonneg_left h2
    (show 0 ≤ p*(1+p*a)^2 by positivity)
  rw [div_mul_eq_mul_div, le_div_iff₀ (by positivity : 0 < 4*(p-1))] at h1
  field_simp
  nlinarith only [hs, mul_le_mul_of_nonneg_left h1 hk.le]

theorem characteristic (u v r : ℝ) (h : u ≤ r*v) : u+(-r)*v ≤ 0 := by linarith

theorem partialFractions (p d : ℝ) (hp : 0 < p) (hd : 0 < d) :
    (p-1)/(p^2*(1+p/d)^2) =
      -(d+1)/(d+p)^2-1/p^2+(1+2/d)*(1/p-1/(d+p)) := by
  field_simp
  ring

theorem clockDerivative (p d : ℝ) (hp : 0 < p) (hd : 0 < d) :
    HasDerivAt (fun t : ℝ =>
      1/t+(d+1)/(d+t)+(1+2/d)*Real.log (t/(d+t)))
      ((p-1)/(p^2*(1+p/d)^2)) p := by
  have hu := (hasDerivAt_const p d).add (hasDerivAt_id' p)
  have hx := (hasDerivAt_id' p).div hu (by change d+p ≠ 0; positivity)
  have hy := (hasDerivAt_const p (1:ℝ)).div (hasDerivAt_id' p) hp.ne'
  have hz := (hasDerivAt_const p (d+1)).div hu (by change d+p ≠ 0; positivity)
  have hw := (hx.log (by change p/(d+p) ≠ 0; positivity)).const_mul (1+2/d)
  convert (hy.add hz).add hw using 1 <;> try rfl
  simp only [Pi.add_apply, Pi.div_apply]
  field_simp
  ring

theorem initialClock (d : ℝ) (hd : 0 < d) :
    -(1/1+(d+1)/(d+1)+(1+2/d)*Real.log (1/(d+1))) =
      (1+2/d)*Real.log (1+d)-2 := by
  have hs : d+1 ≠ 0 := by positivity
  rw [div_self hs, Real.log_div one_ne_zero hs, Real.log_one, add_comm d]
  ring

theorem firstInterval (b l : ℝ) (hl : 56/81 ≤ l) :
    b^2/512 ≤ b^2/32*((1+2/1)*l-2) := by
  nlinarith only [sq_nonneg b, mul_le_mul_of_nonneg_right hl (sq_nonneg b)]

theorem lowerLog (x : ℝ) (hx : 0 ≤ x) (hy : x ≤ 1/3) :
    0 ≤ 2/(1-x^2)-2*(1+x^2) := by
  have h : 0 < 1-x^2 := by nlinarith
  rw [sub_nonneg, le_div_iff₀ h]
  nlinarith only [show 0 ≤ x^4 by positivity]

end WeightedEnergy

section Fusion

theorem startThree (u v a b g : ℝ) :
    u+v+(a-u)+(b-v)+g = g+a+b := by ring

theorem endTwo (z x y a b : ℝ) :
    3/2*(x+y-z)-1/2*(a+b-z) = (3*x-a)/2+(3*y-b)/2-z := by ring

theorem centreCoefficients (d : ℝ) :
    5+15*(d+1)+3*d+2 = 2*(9*d+11) ∧
    5+15*(d+1)*(3/5)+2 = 9*d+16 := by constructor <;> ring

theorem shiftedCoefficients (d : ℝ) :
    5+21*(d+1)+3*d+2 = 2*(12*d+14) ∧
    5+21*(d+1)*(5/7)+2 = 15*d+22 := by constructor <;> ring

theorem centreFusion (h w v a b l d : ℝ) (hd : 0 < d) :
    5*((6*h-w)/5-l)+15*(d+1)*((6*h-a)/5-3*l/5)+
        3*d*((1+1/d)*a-b/d)+2*((3*b-v)/2-l) =
      2*(9*d+11)*(h+(h-(w+v)/2)/(9*d+11)-(9*d+16)*l/(2*(9*d+11))) := by
  field_simp
  ring

theorem shiftedFusion (h w v a b l d : ℝ) (hd : 0 < d) :
    5*((6*h-w)/5-l)+21*(d+1)*((8*h-a)/7-5*l/7)+
        3*d*((1+1/d)*a-b/d)+2*((3*b-v)/2-l) =
      2*(12*d+14)*(h+(h-(w+v)/2)/(12*d+14)-(15*d+22)*l/(2*(12*d+14))) := by
  field_simp
  ring

theorem fourExponentials (u v w x y a b c d n : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (hz : a+b+c+d = n) (he : a*u+b*v+c*w+d*x = n*y) :
    n*Real.exp y ≤ a*Real.exp u+b*Real.exp v+c*Real.exp w+d*Real.exp x := by
  have h := mul_le_mul_of_nonneg_left (expTangent u y) ha
  have i := mul_le_mul_of_nonneg_left (expTangent v y) hb
  have j := mul_le_mul_of_nonneg_left (expTangent w y) hc
  have k := mul_le_mul_of_nonneg_left (expTangent x y) hd
  nlinarith only [h,i,j,k,congrArg (fun t => t*Real.exp y) he,
    congrArg (fun t => t*Real.exp y) hz,congrArg (fun t => t*y*Real.exp y) hz]

theorem finiteFusion (s : Finset ι) (p u v w x y : ι → ℝ) (a b c d n : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hd : 0 ≤ d) (hn : 0 < n) (hz : a+b+c+d = n)
    (hf : ∀ i ∈ s, a*u i+b*v i+c*w i+d*x i = n*y i)
    (hu : ∑ i ∈ s, p i*Real.exp (u i) ≤ 1)
    (hv : ∑ i ∈ s, p i*Real.exp (v i) ≤ 1)
    (hw : ∑ i ∈ s, p i*Real.exp (w i) ≤ 1)
    (hx : ∑ i ∈ s, p i*Real.exp (x i) ≤ 1) :
    ∑ i ∈ s, p i*Real.exp (y i) ≤ 1 := by
  have h : ∑ i ∈ s, n*(p i*Real.exp (y i)) ≤
      ∑ i ∈ s, (a*(p i*Real.exp (u i))+b*(p i*Real.exp (v i))+
        c*(p i*Real.exp (w i))+d*(p i*Real.exp (x i))) := by
    apply sum_le_sum
    intro i hi
    nlinarith only [mul_le_mul_of_nonneg_left
      (fourExponentials (u i) (v i) (w i) (x i) (y i) a b c d n
        ha hb hc hd hz (hf i hi)) (hp i hi)]
  simp only [sum_add_distrib, ← mul_sum] at h
  apply le_of_mul_le_mul_left _ hn
  nlinarith only [h, hz, mul_le_mul_of_nonneg_left hu ha, mul_le_mul_of_nonneg_left hv hb,
    mul_le_mul_of_nonneg_left hw hc, mul_le_mul_of_nonneg_left hx hd]

theorem finiteCentralMoment (s : Finset ι) (p h w v a b : ι → ℝ) (l d : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hd : 0 < d)
    (h1 : ∑ i ∈ s, p i*Real.exp ((6*h i-w i)/5-l) ≤ 1)
    (h2 : ∑ i ∈ s, p i*Real.exp ((6*h i-a i)/5-3*l/5) ≤ 1)
    (h3 : ∑ i ∈ s, p i*Real.exp ((1+1/d)*a i-b i/d) ≤ 1)
    (h4 : ∑ i ∈ s, p i*Real.exp ((3*b i-v i)/2-l) ≤ 1) :
    ∑ i ∈ s, p i*Real.exp (h i+(h i-(w i+v i)/2)/(9*d+11)
      -(9*d+16)*l/(2*(9*d+11))) ≤ 1 :=
  finiteFusion s p _ _ _ _ _ 5 (15*(d+1)) (3*d) 2 (2*(9*d+11)) hp
    (by norm_num) (by positivity) (by positivity) (by norm_num) (by positivity)
    (centreCoefficients d).1
    (fun i _ => centreFusion (h i) (w i) (v i) (a i) (b i) l d hd)
    h1 h2 h3 h4

theorem finiteShiftedMoment (s : Finset ι) (p h w v a b : ι → ℝ) (l d : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hd : 0 < d)
    (h1 : ∑ i ∈ s, p i*Real.exp ((6*h i-w i)/5-l) ≤ 1)
    (h2 : ∑ i ∈ s, p i*Real.exp ((8*h i-a i)/7-5*l/7) ≤ 1)
    (h3 : ∑ i ∈ s, p i*Real.exp ((1+1/d)*a i-b i/d) ≤ 1)
    (h4 : ∑ i ∈ s, p i*Real.exp ((3*b i-v i)/2-l) ≤ 1) :
    ∑ i ∈ s, p i*Real.exp (h i+(h i-(w i+v i)/2)/(12*d+14)
      -(15*d+22)*l/(2*(12*d+14))) ≤ 1 :=
  finiteFusion s p _ _ _ _ _ 5 (21*(d+1)) (3*d) 2 (2*(12*d+14)) hp
    (by norm_num) (by positivity) (by positivity) (by norm_num) (by positivity)
    (shiftedCoefficients d).1
    (fun i _ => shiftedFusion (h i) (w i) (v i) (a i) (b i) l d hd)
    h1 h2 h3 h4

theorem posteriorTail (s : Finset ι) (p x : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (m z n : ℝ) (hn : 0 < n)
    (he : ∑ i ∈ s, p i*Real.exp (x i/n) ≤ Real.exp (m/n))
    (hbad : ∀ i ∈ s, m+z ≤ x i) :
    ∑ i ∈ s, p i ≤ Real.exp (-z/n) := by
  apply le_of_mul_le_mul_right _ (Real.exp_pos ((m+z)/n))
  rw [sum_mul, ← Real.exp_add, show -z/n+(m+z)/n = m/n by ring]
  refine le_trans ?_ he
  apply sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_left
    (Real.exp_le_exp.mpr (div_le_div_of_nonneg_right (hbad i hi) hn.le)) (hp i hi)

theorem rescaleTest (s : Finset ι) (p d x : ι → ℝ) (b t q : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hb : 0 ≤ b) (ht : 0 < t)
    (hd : ∀ i ∈ s, d i ≤ b) (hx : ∀ i ∈ s, t ≤ x i)
    (he : ∑ i ∈ s, p i*x i ≤ q) :
    (∑ i ∈ s, p i*d i)*t ≤ b*q := by
  rw [sum_mul]
  refine le_trans ?_ (mul_le_mul_of_nonneg_left he hb)
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  nlinarith only [mul_le_mul_of_nonneg_left
    (mul_le_mul (hd i hi) (hx i hi) ht.le hb) (hp i hi)]

theorem informationViaOverlap (s : Finset ι) (p a l : ι → ℝ) (b : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1)
    (h : ∑ i ∈ s, p i*Real.exp (a i-l i+b) ≤ 1) :
    b+(∑ i ∈ s, p i*a i) ≤ ∑ i ∈ s, p i*l i := by
  have hh := finiteEntropy s p (fun i => a i-l i+b) hp hn h
  simp only [mul_add, mul_sub, sum_add_distrib, sum_sub_distrib, ← sum_mul, hn] at hh
  linarith

theorem conditionalMass (n r z b : ℝ) (hn : 0 < n)
    (h : b+(b-z)/n ≤ r/n) : (n+1)*b-r ≤ z := by
  field_simp at h
  linarith

end Fusion

section Thresholds

theorem logInterpolation (x y z : ℝ) (h : 3*x ≤ 2*y+z) :
    -x-2*(y-x) ≤ z-2*x := by linarith

theorem strideTime (n b : ℝ) (hn : 0 < n) (hb : 3*n/4096 ≤ b) :
    n^2/2^30 ≤ b^2/512 := by
  nlinarith only [sq_nonneg n, mul_nonneg (sub_nonneg.mpr hb)
    (show 0 ≤ b+3*n/4096 by linarith)]

theorem shortThermal (n b : ℝ) (hn : 0 < n) (hb : b ≤ n/1024) :
    4*b/n ≤ 1/256 := by rw [div_le_iff₀ hn]; linarith

theorem centralCost (l r : ℝ) (hr : r ≤ (10*l)/256) :
    25/2*r ≤ (125/256)*l := by linarith

theorem centralRate (l r : ℝ) (hr : r ≤ (10*l)/256) :
    ((25/2)*r-5*l/8)/20 ≤ -(7/1024)*l ∧ l-25/2*r ≥ (131/256)*l := by
  constructor <;> linarith

theorem controlRate (l r : ℝ) (hr : r ≤ (18*l)/256) :
    ((25/2)*r-15*l/16)/20 ≤ -(3/1024)*l := by linarith

theorem densityRate (l : ℝ) :
    l/4+5*l/8-l = -l/8 ∧ l/32+15*l/16-l = -l/32 := by
  constructor <;> ring

theorem independentPairs (a b c d l : ℝ)
    (ha : -5*l/8 ≤ a) (hb : -5*l/8 ≤ b)
    (hc : c ≤ -3*l/4) (hd : d ≤ -3*l/4) :
    l/4 ≤ a+b-c-d := by linarith

theorem crossCancel (a b c d u v x y : ℝ) (hu : 0 < u) (hv : 0 < v)
    (hx : 0 < x) (hy : 0 < y) :
    ((a/(u*x))*(b/(v*y)) ≤ 2*(c/(u*y))*(d/(v*x))) ↔ a*b ≤ 2*c*d := by
  field_simp

theorem crossTie (a b c d : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : 13*a/16 ≤ c) (hd : 13*b/16 ≤ d) :
    a*b ≤ 2*c*d := by
  nlinarith only [mul_nonneg ha hb, mul_le_mul hc hd (by positivity)
    (show 0 ≤ c by linarith)]

theorem oneCell (a e d : ℝ) (he : e ≤ a) (hd : a-d ≤ 3*e/16) :
    13*a/16 ≤ d := by linarith

theorem twoTails (u v w e : ℝ)
    (hu : u ≤ e/32) (hv : v ≤ e/32) (hw : w ≤ e/8) :
    u+w+v ≤ 3*e/16 := by linarith

theorem matchingCells (s : Finset ι) (p : ι → ℝ) (m : ℝ)
    (hm : m = ∑ i ∈ s, p i) :
    m^2 ≤ (s.card : ℝ)*(∑ i ∈ s, p i^2) := by
  have h : ∑ i ∈ s, ∑ j ∈ s, 2*p i*p j ≤ ∑ i ∈ s, ∑ j ∈ s,
      ((p i)^2+(p j)^2) := by
    apply sum_le_sum
    intro i _
    apply sum_le_sum
    intro j _
    nlinarith only [sq_nonneg (p i-p j)]
  simp only [← mul_sum, ← sum_mul, sum_add_distrib, sum_const, nsmul_eq_mul, ← hm] at h
  nlinarith

theorem noPeakBinary (s : Finset ι) (p x : ι → ℝ) (a b : ℝ)
    (ha : ∑ i ∈ s, p i*x i ≤ a) (hb : b ≤ ∑ i ∈ s, p i*(x i)^2) :
    ∑ i ∈ s, p i*(x i*(1-x i)) ≤ a-b := by
  simp only [mul_sub, mul_one, ← sq, sum_sub_distrib]
  linarith

theorem heatCount (t u : ℝ) (hu : 1 ≤ t*u) (hh : t ≤ 1) :
    1 ≤ t^2+(1+u)*(t-t^2) := by
  nlinarith only [mul_nonneg (sub_nonneg.mpr hh) (sub_nonneg.mpr hu)]

theorem heatCountSum (s : Finset ι) (t : ι → ℝ) (u : ℝ)
    (hu : ∀ i ∈ s, 1 ≤ t i*u)
    (hh : ∀ i ∈ s, t i ≤ 1) :
    (s.card : ℝ) ≤ (∑ i ∈ s, t i^2)+(1+u)*(∑ i ∈ s, (t i-t i^2)) := by
  calc
    _ = ∑ _i ∈ s, (1:ℝ) := by simp
    _ ≤ _ := by
      rw [mul_sum, ← sum_add_distrib]
      exact sum_le_sum fun i hi => heatCount _ _ (hu i hi) (hh i hi)

theorem heatTail (s : Finset ι) (t : ι → ℝ) (u : ℝ)
    (ht : ∀ i ∈ s, 0 ≤ t i) (hu : ∀ i ∈ s, t i ≤ u) :
    ∑ i ∈ s, t i^2 ≤ u*(∑ i ∈ s, t i) := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [sq]
  exact mul_le_mul_of_nonneg_right (hu i hi) (ht i hi)

theorem spectralRemainder (a b c d u v : ℝ)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hn : 0 ≤ b)
    (ha : a ≤ u) (hb : b ≤ v) (hc : 0 ≤ c) (hd : c ≤ d) :
    a*b*c ≤ u*v*d := by
  exact mul_le_mul (mul_le_mul ha hb hn hu) hd hc (mul_nonneg hu hv)

theorem truncatedMass (m u h a b c k : ℝ) (hk : 0 < k)
    (h1 : u ≤ m) (h2 : m ≤ h/k+a+b) (h3 : h ≤ c) :
    u-a-b ≤ c/k := by
  linarith [div_le_div_of_nonneg_right h3 hk.le]

theorem singularLower (x h q u v w k r : ℝ)
    (hk : 0 < k) (he : x-u-v ≤ h/k) (ha : h ≤ q+w*k*r) :
    x-u-v-w*r ≤ q/k := by
  rw [le_div_iff₀ hk] at he ⊢
  nlinarith

theorem removeSmallTail (m p e : ℝ) (h : 2*e ≤ p) (hm : p-e ≤ m) :
    p/2 ≤ m := by linarith

theorem rootContribution (t r l : ℝ) (ht : t ≤ l) (hr : r ≤ 125*l/256) :
    r+t/8 ≤ 157*l/256 := by linarith

theorem innerTail (s : Finset ι) (x y : ι → ℝ) :
    2*|∑ i ∈ s, x i*y i| ≤ (∑ i ∈ s, x i^2)+(∑ i ∈ s, y i^2) := by
  rw [← sum_add_distrib]
  rcases le_total 0 (∑ i ∈ s, x i*y i) with h | h
  · rw [abs_of_nonneg h, mul_sum]
    exact sum_le_sum fun i _ => by nlinarith only [sq_nonneg (x i-y i)]
  · rw [abs_of_nonpos h, mul_neg, ← neg_mul, mul_sum]
    exact sum_le_sum fun i _ => by nlinarith only [sq_nonneg (x i+y i)]

theorem truncationSafe (x y t : ℝ) (hx : t ≤ x) (hy : |x-y| ≤ t/2) :
    t/2 ≤ y := by linarith [(abs_le.mp hy).2]

theorem falseTruncation (x y t : ℝ) (hx : x < t/4) (hy : |x-y| ≤ t/4) :
    y < t/2 := by linarith [(abs_le.mp hy).1]

theorem crossedArc (s : Finset ι) (p q w : ι → ℝ)
    (h : ∀ i ∈ s, 2*w i ≤ p i+q i)
    (u : ℝ) (hp : ∑ i ∈ s, p i = u) (hq : ∑ i ∈ s, q i = u) :
    ∑ i ∈ s, w i ≤ u := by
  have ht : 2*(∑ i ∈ s, w i) ≤ (∑ i ∈ s, p i)+(∑ i ∈ s, q i) := by
    rw [mul_sum, ← sum_add_distrib]
    exact sum_le_sum h
  linarith

theorem crossGeometric (p q w : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hw : w^2 = p*q) : 2*w ≤ p+q := by
  apply le_of_sq_le_sq _ (by positivity)
  nlinarith only [hw, sq_nonneg (p-q)]

theorem nearPlateau (m x : ℝ) (hm : 1 < m) (hx : 0 < x) (hu : x < 1) :
    0 < (1-x)/(1+(m-1)*x) ∧ (1-x)/(1+(m-1)*x) < 1 := by
  have hp : 0 < m-1 := by linarith
  have hd : 0 < 1+(m-1)*x := by positivity
  constructor
  · exact div_pos (by linarith) hd
  · rw [div_lt_iff₀ hd]
    nlinarith only [mul_pos (by linarith : 0 < m) hx]

theorem twoRootContrast (a b u v : ℝ) :
    (a*u+b*v)*(a*u^3+b*v^3)-(a*u^2+b*v^2)^2 = a*b*u*v*(u-v)^2 := by ring

theorem strictRatio (x y : ℝ) (h : x ≠ y) :
    4*x*y < (x+y)^2 := by nlinarith only [sq_pos_of_ne_zero (sub_ne_zero.mpr h)]

theorem fluxRate : ((1/3:ℝ)^3)/((1/2:ℝ)^6) = 64/27 := by norm_num

theorem gaussianLag (r ρ c n : ℝ) (hc : 0 < c) (hn : 0 < n) (h : ρ^2 < 1) :
    2*(2*c*(1-r))*ρ^2/(8*c*(1-ρ^2)*n) =
      ρ^2*(1-r)/(2*n*(1-ρ^2)) := by
  have : 0 < 1-ρ^2 := by linarith
  field_simp
  ring

end Thresholds

section ThermalColumns

theorem sqrtTV (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (Real.sqrt x - Real.sqrt y)^2 ≤ |x-y| := by
  have a := Real.sq_sqrt hx
  have b := Real.sq_sqrt hy
  rcases le_total x y with h|h
  · rw [abs_of_nonpos (by linarith : x-y ≤ 0)]
    nlinarith only [a, b, mul_le_mul_of_nonneg_left
      (Real.sqrt_le_sqrt h) (Real.sqrt_nonneg x)]
  · rw [abs_of_nonneg (by linarith : 0 ≤ x-y)]
    nlinarith only [a, b, mul_le_mul_of_nonneg_left
      (Real.sqrt_le_sqrt h) (Real.sqrt_nonneg y)]

theorem transferEntry (x y w b : ℝ) (hw : 0 ≤ w) (hb : w ≤ b) :
    w*x^2 ≤ 2*w*y^2 + 2*b*(x-y)^2 := by
  nlinarith only [mul_nonneg hw (sq_nonneg (x-2*y)),
                 mul_nonneg (sub_nonneg.mpr hb) (sq_nonneg (x-y))]

theorem thermalCutTransfer (s : Finset ι) (x y w : ι → ℝ) (b : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hb : ∀ i ∈ s, w i ≤ b) :
    ∑ i ∈ s, w i*(x i)^2 ≤
    2*(∑ i ∈ s, w i*(y i)^2) + 2*b*∑ i ∈ s, (x i-y i)^2 := by
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i hi
  nlinarith only [transferEntry (x i) (y i) (w i) b (hw i hi) (hb i hi)]

theorem shellCount (s : Finset ι) (w : ι → ℝ) (d : ℝ)
    (h : ∀ i ∈ s, d^2 ≤ w i^2) :
    (s.card : ℝ)*d^2 ≤ ∑ i ∈ s, w i^2 := by
  simpa using (sum_le_sum h : (∑ _i ∈ s, d^2) ≤ ∑ i ∈ s, w i^2)

theorem projectLoss (s : Finset ι) (p x e : ι → ℝ) (m d : ℝ)
    (hd : 0 ≤ d) (hp : ∀ i ∈ s, m ≤ p i)
    (hx : ∀ i ∈ s, 0 ≤ x i) (he : ∀ i ∈ s, p i*d*x i ≤ e i) :
    m*d*(∑ i ∈ s, x i) ≤ ∑ i ∈ s, e i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  exact le_trans (mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_right (hp i hi) hd) (hx i hi)) (he i hi)

theorem singularDeficit (s : Finset ι) (x : ι → ℝ) (η : ℝ)
    (h : ∀ i ∈ s, x i ≤ 1-η) :
    (s.card : ℝ)*η ≤ ∑ i ∈ s, (1-x i) := by
  have hh : (∑ _i ∈ s, η) ≤ ∑ i ∈ s, (1-x i) := by
    apply sum_le_sum
    exact fun i hi => by linarith [h i hi]
  simpa using hh

theorem lagQuadratic (s : Finset ι) (u x y : ι → ℝ)
    (h : ∑ i ∈ s, u i*(x i)^2 = ∑ i ∈ s, u i*(y i)^2) :
    (∑ i ∈ s, u i*(x i)^2) - (∑ i ∈ s, u i*x i*y i) =
      (∑ i ∈ s, u i*(x i-y i)^2)/2 := by
  have e : (∑ i ∈ s, u i*(x i-y i)^2) =
      ∑ i ∈ s, (u i*(x i)^2 + u i*(y i)^2 - 2*(u i*x i*y i)) := by
    apply sum_congr rfl
    intro i _
    ring
  rw [e, sum_sub_distrib, sum_add_distrib, ← mul_sum, ← h]
  ring

theorem clippedTangent (x b c v : ℝ) (hx : 0 ≤ x) (hb : 0 < b)
    (hc : 0 ≤ c) (hv : 0 ≤ v) :
    Real.exp (-(2*c*v)) * ((1+2*c*v) - (v+(1+2*c*v)/b)*min x b)
      ≤ Real.exp (-(x*v)) := by
  rcases le_total x b with h|h
  · rw [min_eq_left h]
    refine le_trans ?_ (expTangent (-(x*v)) (-(2*c*v)))
    have nn : 0 ≤ Real.exp (-(2*c*v)) * ((1+2*c*v)/b) * x := by positivity
    linarith
  · rw [min_eq_right h]
    have e : (1+2*c*v) - (v+(1+2*c*v)/b)*b = -(v*b) := by
      field_simp
      ring
    rw [e]
    exact le_trans (mul_nonpos_of_nonneg_of_nonpos (Real.exp_pos _).le
      (neg_nonpos.mpr (mul_nonneg hv hb.le))) (Real.exp_pos _).le

theorem clippedMean (s : Finset ι) (p x : ι → ℝ) (b c v : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hb : 0 < b) (hc : 0 ≤ c)
    (hv : 0 ≤ v) (hs : 2*c ≤ b) (he : ∑ i ∈ s, p i * min (x i) b ≤ c) :
    Real.exp (-(2*c*v)) * (1-c/b) ≤ ∑ i ∈ s, p i*Real.exp (-(x i*v)) := by
  let q := v+(1+2*c*v)/b
  have hq : 0 ≤ q := by dsimp [q]; positivity
  have hr : 1-c/b ≤ 1+2*c*v-q*c := by
    dsimp [q]
    field_simp
    nlinarith only [mul_nonneg (mul_nonneg hc hv) (sub_nonneg.mpr hs)]
  refine le_trans (mul_le_mul_of_nonneg_left
    (le_trans hr (sub_le_sub_left (mul_le_mul_of_nonneg_left he hq) _))
    (Real.exp_pos _).le) ?_
  have h1 : (1+2*c*v) = ∑ i ∈ s, p i*(1+2*c*v) := by
    rw [← sum_mul, hn, one_mul]
  rw [h1, mul_sum, ← sum_sub_distrib, mul_sum]
  apply sum_le_sum
  intro i hi
  have he' := mul_le_mul_of_nonneg_left
    (clippedTangent (x i) b c v (hx i hi) hb hc hv) (hp i hi)
  dsimp [q]
  linarith

theorem expSecant (x u : ℝ) (hx : 0 ≤ x) (h1 : x ≤ 1) :
    Real.exp (u*x) ≤ 1+(Real.exp u-1)*x := by
  have h0 := mul_le_mul_of_nonneg_left (expTangent 0 (u*x)) (sub_nonneg.mpr h1)
  have hu := mul_le_mul_of_nonneg_left (expTangent u (u*x)) hx
  rw [Real.exp_zero] at h0
  linarith

theorem overlapTail (a b p z : ℝ) (hl : a ≤ b+p) (hb : b ≤ z) :
    a-z ≤ p := by linarith

theorem batchFloor (x z y : ℝ) (hy : y ≤ z) :
    x-2*z ≤ max (x-2*y) 0 := le_trans (by linarith : x-2*z ≤ x-2*y) (le_max_left _ _)

theorem batchCeiling (x z y η t : ℝ) (hz : 0 ≤ z) (hy : z ≤ y)
    (h : x-z ≤ η+2*t) (he : 0 ≤ η) (ht : 0 ≤ t) :
    max (x-2*y) 0 ≤ η+2*t := max_le (by linarith) (by linarith)

theorem batchPacking (s : Finset ι) (x y h : ι → ℝ) (η n : ℝ)
    (hh : ∑ i ∈ s, h i ≤ n) (hx : ∀ i ∈ s, x i ≤ η+2*y i+h i) :
    ∑ i ∈ s, x i ≤ (s.card : ℝ)*η + 2*(∑ i ∈ s, y i) + n := by
  have h1 : ∑ i ∈ s, x i ≤ ∑ i ∈ s, (η+2*y i+h i) := sum_le_sum hx
  rw [sum_add_distrib, sum_add_distrib, ← mul_sum] at h1
  simpa using (le_trans h1 (add_le_add_right hh _))

end ThermalColumns

section BinaryReports

theorem filledOverlap (a b u v f : ℝ) (h : a = f+b)
    (hu : b ≤ u*v) (hl : -(u*v) ≤ b) :
    a ≤ f+u*v ∧ f+u*v-a ≤ 2*u*v := by
  constructor <;> linarith

theorem overlapShape (x y m : ℝ) (hm : x ≤ m)
    (hn : m/2 ≤ y) : x/2 ≤ y ∧ x ≤ 2*y := by
  constructor <;> linarith

theorem bitScoreLower (x y a b h : ℝ) (hx : a/2-h ≤ x)
    (hy : y ≤ b+h) : a/2-2*b-3*h ≤ max (x-2*y) 0 :=
  le_trans (by linarith : a/2-2*b-3*h ≤ x-2*y) (le_max_left _ _)

theorem bitScoreUpper (x y z a b h l r : ℝ)
    (hx : x ≤ a+r+h) (hy : b/2-l ≤ z)
    (hz : z ≤ y) (hn : 0 ≤ r) (hh : 0 ≤ h) (hl : 0 ≤ l) :
    max (x-2*y) 0 ≤ max (a-b) 0 + r+h+2*l := by
  apply max_le
  · linarith [le_max_left (a-b) (0:ℝ)]
  · linarith [le_max_right (a-b) (0:ℝ)]

theorem collisionZero (x m : ℝ) (hm : 0 ≤ m) (hx : x ≤ m) :
    max (x-2*m) 0 = 0 := max_eq_right (by linarith)

theorem packetCount (s : Finset ι) (x : ι → ℝ) (d : ℕ)
    (hs : s.card ≤ 2^d) (hx : ∀ i ∈ s, x i ≤ 1) :
    ∑ i ∈ s, x i ≤ (2:ℝ)^d := by
  have hc : (s.card : ℝ) ≤ (2:ℝ)^d := by exact_mod_cast hs
  have h : ∑ i ∈ s, x i ≤ ∑ _i ∈ s, (1:ℝ) := sum_le_sum hx
  simpa using h.trans (by simpa using hc : (∑ _i ∈ s, (1:ℝ)) ≤ (2:ℝ)^d)

theorem tinyClock (n b u : ℝ) (h : u*n/2 ≤ b) (hn : 0 ≤ n) (hu : 0 ≤ u) :
    u^2*n^2/2048 ≤ b^2/512 := by
  nlinarith only [sq_le_sq' (by linarith [mul_nonneg hu hn] : -b ≤ u*n/2) h]

theorem thermalPrice (r u a : ℝ) (hr : r ≤ 4*u) (hu : 50*u < a/2) :
    (25/2)*r < a/2 := by linarith

theorem bitTail (r a : ℝ) (hr : (25/2)*r ≤ a/2) :
    ((25/2)*r-a)/20 ≤ -a/40 := by linarith

theorem passBinary (a b x u : ℝ) (hu : 0 < u)
    (ha : 4*u ≤ a) (hb : a/2 ≤ b) (hx : |x-b| ≤ u/2) :
    u ≤ x := by linarith [(abs_le.mp hx).1]

theorem falseBinary (a b x u : ℝ) (ha : a < u/2)
    (hb : b ≤ a) (hx : |x-b| ≤ u/2) : x < u := by
  linarith [(abs_le.mp hx).2]

end BinaryReports

section HarmonicClock

theorem angleBudget (s c p : ℝ) (h : s^2+c^2 = 1) :
    (p*s*c)^2 = p^2*c^2*(1-c^2) := by
  rw [show 1-c^2 = s^2 by linarith]
  ring

theorem reciprocalWeight (x m : ℝ) (hx : 0 < x) (hm : 0 < m) :
    2/m - x/m^2 ≤ 1/x := by
  field_simp
  nlinarith only [sq_nonneg (x-m)]

theorem harmonicCS (s : Finset ι) (p a x : ι → ℝ) (h : ℝ)
    (hpos : 0 < h) (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, 0 < a i)
    (hz : ∑ i ∈ s, p i / a i = h) :
    (∑ i ∈ s, p i*x i)^2 ≤ h*∑ i ∈ s, p i*a i*x i^2 := by
  let u := ∑ i ∈ s, p i*x i
  have t : ∑ i ∈ s, (2*h*u*(p i*x i) - u^2*(p i/a i)) ≤
      ∑ i ∈ s, h^2*(p i*a i*x i^2) := by
    apply sum_le_sum
    intro i hi
    have h1 := mul_nonneg (hp i hi) (sq_nonneg (h*a i*x i-u))
    have h2 := ha i hi
    field_simp
    nlinarith only [h1]
  rw [sum_sub_distrib, ← mul_sum, ← mul_sum, ← mul_sum, hz] at t
  change 2*h*u*u-u^2*h ≤ _ at t
  change u^2 ≤ _
  apply le_of_mul_le_mul_left _ hpos
  nlinarith only [t]

theorem harmonicConstant (h p : ℝ) (hh : 3/11+3/17-1/256 ≤ h)
    (h0 : 0 ≤ p) (hp : p ≤ 22/7) : 2*p^2/45 ≤ h := by
  nlinarith only [hh, sq_le_sq' (by linarith : -(22/7) ≤ p) hp]

theorem wideFloor (n b : ℝ) (hn : 57000 ≤ n) (hb : n/750-1 ≤ b) :
    n/760 ≤ b := by linarith

theorem wideClock (b L : ℝ) (hl : 1+1/12+1/80+1/448 ≤ L) :
    b^2/58 ≤ (4*b^2/45)*(2*L-2) := by
  nlinarith only [mul_le_mul_of_nonneg_left hl (sq_nonneg b), sq_nonneg b]

theorem wideStep (n b : ℝ) (hn : 0 ≤ n) (hb : n/760 ≤ b) :
    n^2/2^25 ≤ b^2/58 := by
  nlinarith only [sq_nonneg n, sq_le_sq' (by linarith : -b ≤ n/760) hb]

theorem widePrice (r l : ℝ) (hr : r ≤ 4*10*l/750) :
    17*r ≤ 68*l/75 := by linarith

theorem wideTail (r l : ℝ) (hr : 17*r ≤ 68*l/75) :
    (17*r-143*l/150)/29 ≤ -(7*l/4350) ∧ l-17*r ≥ 7*l/75 := by
  constructor <;> linarith

theorem wideFilter (r l t : ℝ) (hr : 17*r ≤ 68*l/75) (ht : t ≤ l) :
    17*r+t/30 ≤ 47*l/50 := by linarith

end HarmonicClock

#print axioms expTangent
#print axioms finiteExp
#print axioms logTangent
#print axioms finiteLog
#print axioms negativeMoment
#print axioms eraseExtraSlice
#print axioms weightedExp
#print axioms finiteEntropy
#print axioms averageDiv
#print axioms entropyForm
#print axioms sliceDensity
#print axioms stripDensity
#print axioms auxiliaryNormal
#print axioms directionalSquare
#print axioms twoConditionals
#print axioms centredRatio
#print axioms unequalRatio
#print axioms terminalProduct
#print axioms inverseAtBridge
#print axioms dominateArm
#print axioms scheduleEnds
#print axioms scheduleDerivative
#print axioms scheduleFactors
#print axioms scheduleBudget
#print axioms heatDefect
#print axioms parabolicLift
#print axioms gaugeTransfer
#print axioms shareTwice
#print axioms endpointConstant
#print axioms bridgeBudget
#print axioms costCombine
#print axioms generatorFactors
#print axioms squareIdentity
#print axioms generatorUpper
#print axioms generatorSum
#print axioms densityEntropy
#print axioms exponentDrift
#print axioms characteristic
#print axioms partialFractions
#print axioms clockDerivative
#print axioms initialClock
#print axioms firstInterval
#print axioms lowerLog
#print axioms startThree
#print axioms endTwo
#print axioms centreCoefficients
#print axioms shiftedCoefficients
#print axioms centreFusion
#print axioms shiftedFusion
#print axioms fourExponentials
#print axioms finiteFusion
#print axioms finiteCentralMoment
#print axioms finiteShiftedMoment
#print axioms posteriorTail
#print axioms rescaleTest
#print axioms informationViaOverlap
#print axioms conditionalMass
#print axioms logInterpolation
#print axioms strideTime
#print axioms shortThermal
#print axioms centralCost
#print axioms centralRate
#print axioms controlRate
#print axioms densityRate
#print axioms independentPairs
#print axioms crossCancel
#print axioms crossTie
#print axioms oneCell
#print axioms twoTails
#print axioms matchingCells
#print axioms noPeakBinary
#print axioms heatCount
#print axioms heatCountSum
#print axioms heatTail
#print axioms spectralRemainder
#print axioms truncatedMass
#print axioms singularLower
#print axioms removeSmallTail
#print axioms rootContribution
#print axioms innerTail
#print axioms truncationSafe
#print axioms falseTruncation
#print axioms crossedArc
#print axioms crossGeometric
#print axioms nearPlateau
#print axioms twoRootContrast
#print axioms strictRatio
#print axioms fluxRate
#print axioms gaussianLag
#print axioms sqrtTV
#print axioms transferEntry
#print axioms thermalCutTransfer
#print axioms shellCount
#print axioms projectLoss
#print axioms singularDeficit
#print axioms lagQuadratic
#print axioms clippedTangent
#print axioms clippedMean
#print axioms expSecant
#print axioms overlapTail
#print axioms batchFloor
#print axioms batchCeiling
#print axioms batchPacking
#print axioms filledOverlap
#print axioms overlapShape
#print axioms bitScoreLower
#print axioms bitScoreUpper
#print axioms collisionZero
#print axioms packetCount
#print axioms tinyClock
#print axioms thermalPrice
#print axioms bitTail
#print axioms passBinary
#print axioms falseBinary
#print axioms angleBudget
#print axioms reciprocalWeight
#print axioms harmonicCS
#print axioms harmonicConstant
#print axioms wideFloor
#print axioms wideClock
#print axioms wideStep
#print axioms widePrice
#print axioms wideTail
#print axioms wideFilter

end Persistence200
