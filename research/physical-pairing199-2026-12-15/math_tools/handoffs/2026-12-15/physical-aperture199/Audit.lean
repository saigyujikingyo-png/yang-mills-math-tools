import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- DAP. Theorems about finite sums, scalar inequalities and constants.
   Operator, limiting and physical assertions are handled in README.md. -/

noncomputable section
namespace Aperture199
open Finset
variable {ι : Type*}

section Strips

theorem twoStrips (a b c d s t k : ℝ)
    (ha : 0 < a) (hc : 0 < c) (hs : 0 < s) (ht : 0 < t) (hk : 0 < k) :
    (a*b*c*d/k)/((a*s/k)*(c*t/k)) = k*b*d/(s*t) := by field_simp

theorem cancelDiagonals (a b c d p q r s : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hq : 0 < q) (hs : 0 < s) :
    p/(a*b)*(b*c/q)*(r/(c*d))*(d*a/s) = (p*r)/(q*s) := by
  field_simp

theorem shortArm (u v x y : ℝ) (hx : 0 < x) (hy : 0 < y)
    (hv : v ≤ x*y) :
    u*v*(u/(x*y)) ≤ u^2 := by
  rw [← mul_div_assoc, div_le_iff₀ (by positivity : 0 < x*y)]
  nlinarith only [mul_le_mul_of_nonneg_left hv (sq_nonneg u)]

theorem longArm (u v x y : ℝ) (hv : 0 < v) :
    u*v*(x*y/v) = u*x*y := by field_simp

theorem amgmFour (a b c d : ℝ) :
    4*a*b*c*d ≤ a^4+b^4+c^4+d^4 := by
  nlinarith only [sq_nonneg (a^2-b^2), sq_nonneg (c^2-d^2),
    sq_nonneg (a*b-c*d)]

theorem holderFour (s : Finset ι) (p a b c d : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (R : ℝ)
    (ha : ∑ i ∈ s, p i*(a i)^4 ≤ R)
    (hb : ∑ i ∈ s, p i*(b i)^4 ≤ R)
    (hc : ∑ i ∈ s, p i*(c i)^4 ≤ R)
    (hd : ∑ i ∈ s, p i*(d i)^4 ≤ R) :
    ∑ i ∈ s, p i*(a i*b i*c i*d i) ≤ R := by
  have h : ∑ i ∈ s, 4*(p i*(a i*b i*c i*d i)) ≤
        ∑ i ∈ s, (p i*(a i)^4+p i*(b i)^4+p i*(c i)^4+p i*(d i)^4) := by
    apply sum_le_sum
    intro i hi
    nlinarith only [mul_le_mul_of_nonneg_left
      (amgmFour (a i) (b i) (c i) (d i)) (hp i hi)]
  rw [← mul_sum, sum_add_distrib, sum_add_distrib, sum_add_distrib] at h
  linarith

theorem fifthYoung (a : ℝ) (ha : 0 ≤ a) : 5*a ≤ a^5+4 := by
  have h : 0 ≤ (a-1)^2*(a^3+2*a^2+3*a+4) := by positivity
  nlinarith only [h]

theorem fourthYoung (a : ℝ) (ha : 0 ≤ a) (b : ℝ) (hb : 0 ≤ b) :
    5*a^4*b ≤ 4*a^5+b^5 := by
  have h : 0 ≤ (a-b)^2*(4*a^3+3*a^2*b+2*a*b^2+b^3) := by positivity
  nlinarith only [h]

theorem holderEvent (s : Finset ι) (p a : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, 0 ≤ a i)
    (X Y : ℝ) (hX : ∑ i ∈ s, p i*(a i)^4 = X)
    (hY : ∑ i ∈ s, p i = Y) (hYpos : 0 < Y) :
    X^5 ≤ (∑ i ∈ s, p i*(a i)^5)^4*Y := by
  let m := (∑ i ∈ s, p i*(a i)^5)
  have hn : 0 ≤ m := by
    apply sum_nonneg
    intro i hi
    exact mul_nonneg (hp i hi) (pow_nonneg (ha i hi) _)
  have hXn : 0 ≤ X := by
    rw [← hX]
    exact sum_nonneg (fun i hi => mul_nonneg (hp i hi) (pow_nonneg (ha i hi) _))
  have H : ∑ i ∈ s, 5*X^4*(p i*(a i)^4)*m ≤
           ∑ i ∈ s, (4*X^5*(p i*(a i)^5)+p i*m^5) := by
    apply sum_le_sum
    intro i hi
    nlinarith only [mul_le_mul_of_nonneg_left
      (fourthYoung (X*a i) (mul_nonneg hXn (ha i hi)) m hn) (hp i hi)]
  rw [← sum_mul, ← mul_sum, hX, sum_add_distrib, ← mul_sum, ← sum_mul, hY] at H
  change 5*X^4*X*m ≤ 4*X^5*m+Y*m^5 at H
  change X^5 ≤ m^4*Y
  rcases hn.eq_or_lt with hz | hpos
  · have hzero : X = 0 := by
      rw [← hX]
      apply sum_eq_zero
      intro i hi
      have hh : p i*(a i)^5 ≤ m := by
        exact single_le_sum (f := fun j => p j*(a j)^5)
          (fun j hj => mul_nonneg (hp j hj) (pow_nonneg (ha j hj) _)) hi
      have he : p i*(a i)^5 = 0 := le_antisymm (hh.trans hz.ge)
        (mul_nonneg (hp i hi) (pow_nonneg (ha i hi) _))
      rcases mul_eq_zero.mp he with l | l
      · rw [l, zero_mul]
      · have az : a i = 0 := by
          by_contra hne
          exact pow_ne_zero 5 hne l
        rw [az, zero_pow (by decide : 4 ≠ 0), mul_zero]
    rw [hzero, zero_pow (by decide : 5 ≠ 0)]
    positivity
  · apply le_of_mul_le_mul_right _ hpos
    nlinarith only [H]

theorem transferCost (K R p q m : ℝ) (hq : 0 ≤ q)
    (h : p^5 ≤ m^4*q) (ht : m^4 ≤ K*R^4) :
    p^5 ≤ K*R^4*q := h.trans (mul_le_mul_of_nonneg_right ht hq)

theorem logTangent (x m : ℝ) (hx : 0 < x) (hm : 0 < m) :
    Real.log x ≤ Real.log m + (x/m-1) := by
  have h := Real.log_le_sub_one_of_pos (div_pos hx hm)
  rw [Real.log_div hx.ne' hm.ne'] at h
  linarith

theorem logAverage (s : Finset ι) (p x : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hx : ∀ i ∈ s, 0 < x i)
    (hn : ∑ i ∈ s, p i = 1) (m : ℝ) (hm : 0 < m)
    (he : ∑ i ∈ s, p i*x i = m) :
    ∑ i ∈ s, p i*Real.log (x i) ≤ Real.log m := by
  have h : ∑ i ∈ s, p i*Real.log (x i) ≤
      ∑ i ∈ s, (p i*Real.log m+(p i*x i)/m-p i) := by
    apply sum_le_sum
    intro i hi
    have z := mul_le_mul_of_nonneg_left (logTangent _ _ (hx i hi) hm) (hp i hi)
    rw [mul_add, mul_sub, ← mul_div_assoc, mul_one] at z
    linarith
  simp only [div_eq_mul_inv] at h
  rw [sum_sub_distrib, sum_add_distrib, ← sum_mul, ← sum_mul, hn, he,
    mul_inv_cancel₀ hm.ne'] at h
  linarith

theorem logInformation (l x m : ℝ) (h : x ≤ m) :
    l+2*x ≤ l+2*m := by linarith

theorem affinityLoss (e a : ℝ) (he : 0 ≤ e) (ha : a^2 ≤ e*(2-e)) :
    a^2/2 ≤ e := by nlinarith

theorem sectionTransfer (h x y : ℝ) (hy : 0 ≤ y) (hh : h ≤ x) :
    h*y ≤ x*y := mul_le_mul_of_nonneg_right hh hy

theorem postError (e q b p : ℝ) (h : p ≤ e+b*q) (t : ℝ) (hb : 0 ≤ b)
    (hq : q ≤ t) : p ≤ e+b*t := h.trans (by gcongr)

theorem diameterCancel (k a b s : ℝ) (ha : 0 < a) (hb : 0 < b) (hk : 0 < k) :
    (a^2/k)*(b^2/k)*(k*s^2/(a^2*b^2)) = s^2/k := by field_simp

theorem tailAmplitude (p x t : ℝ) (hp : 0 ≤ p) (hx : 0 ≤ x) (h : x ≤ t) :
    p*x^2 ≤ t*(p*x) := by
  nlinarith only [mul_nonneg (mul_nonneg hp hx) (sub_nonneg.mpr h)]

end Strips

section Shape

theorem pressureBound (t q a b l : ℝ) (ht : 0 ≤ t)
    (h : 4*q ≤ 17*a/64) (hl : t*a-4*(q*t+b) ≤ l) :
    47/64*t*a-4*b ≤ l := by
  nlinarith only [mul_le_mul_of_nonneg_left h ht, hl]

theorem shapeShift (u p q : ℝ) (h : p ≤ q) :
    256*2*u^4*p ≤ 8*(256*4*(u/2)^4*q) := by
  nlinarith only [mul_le_mul_of_nonneg_left h (show (0:ℝ) ≤ u^4 by positivity)]

theorem commonPlateau (x y h a b : ℝ) (hy : 0 < y)
    (hl : h-b ≤ y) (hu : x ≤ h+a) :
    x/y ≤ 1+(a+b)/y := by
  rw [div_le_iff₀ hy, add_mul, div_mul_cancel₀ _ hy.ne']
  linarith

theorem shapeRatio (q a A : ℝ) (hq : 4*q ≤ 17*A/64) (ha : a ≤ 8*A) :
    2*q + (a-A) ≤ (913/128)*A := by linarith

theorem scaleConstant : (7+17/128:ℝ)/(47/64) = 913/94 := by norm_num

theorem ratioSlack (A : ℝ) (h : 0 < A) :
    (913/128)*A < 10*((47/64)*A) := by linarith

theorem pressureSlack (A e : ℝ) (hA : 0 < A) (he : e ≤ A/100) :
    (913/128)*A+e < 10*((47/64)*A-e) := by linarith

end Shape

section Diffusion

theorem expConjugate (df f du : ℝ) :
    (df+du*f)*(df-du*f)+du^2*f^2 = df^2 := by ring

theorem conjugateSum (s : Finset ι) (w df du : ι → ℝ) (f : ℝ) :
    (∑ i ∈ s, w i*((df i+du i*f)*(df i-du i*f))) +
      (∑ i ∈ s, w i*(du i)^2)*f^2 = ∑ i ∈ s, w i*(df i)^2 := by
  rw [sum_mul, ← sum_add_distrib]
  apply sum_congr rfl
  intro i _
  ring

theorem positiveDefect (f g c u : ℝ) (hc : 0 ≤ c) (hu : 1 ≤ u) :
    0 ≤ c*(u-1)*(f-g)^2 :=
  mul_nonneg (mul_nonneg hc (sub_nonneg.mpr hu)) (sq_nonneg _)

theorem measureCauchy (s : Finset ι) (p a b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∑ i ∈ s, p i*(a i)^2 ≤ 1) :
    (∑ i ∈ s, p i*(a i*b i))^2 ≤ ∑ i ∈ s, p i*(b i)^2 := by
  let m := ∑ i ∈ s, p i*(a i*b i)
  have h : ∑ i ∈ s, 2*m*(p i*(a i*b i)) ≤
    ∑ i ∈ s, (m^2*(p i*(a i)^2)+p i*(b i)^2) := by
    apply sum_le_sum
    intro i hi
    nlinarith only [mul_nonneg (hp i hi) (sq_nonneg (m*a i-b i))]
  rw [← mul_sum, sum_add_distrib, ← mul_sum] at h
  have hb := mul_le_mul_of_nonneg_left ha (sq_nonneg m)
  change 2*m*m ≤ m^2*(∑ i ∈ s, p i*(a i)^2) + ∑ i ∈ s, p i*(b i)^2 at h
  change m^2 ≤ _
  nlinarith only [h, hb]

theorem scalarSplit (u v s : ℝ) :
    Real.exp ((u-v)/2) =
      Real.exp ((u-v-s)/2)*Real.exp (s/2) := by
  rw [← Real.exp_add]
  congr 1
  ring

theorem twoSides (n q a b : ℝ) (hn : 0 < n) (hq : 0 < q) :
    n*q/2*((a+b)/(n^2*q)) = (a+b)/(2*n) := by field_simp

theorem choiceOfTime (N : ℝ) :
    4*1024^2*(N^2/2^59) = 1/2^34*(N/4)*N/2 := by ring

theorem lowNumerator (K L d : ℝ) (h : d=7*L/8) :
    K - 1024*d/8 = K-112*L := by linarith

theorem tailBudget (L r m : ℝ) (hr : r ≤ 10*L) (hm : m ≤ 128*L) :
    (m/2 - 111*L + 4*r)/5 ≤ -7*L/5 := by linarith

theorem freeBudget (L r : ℝ) (hr : r ≤ 18*L) :
    (-111*L+4*r)/5 ≤ -39*L/5 := by linarith

theorem clippedStart (D q a : ℝ) (hd : 0 < D) (ha : (1-q)*D ≤ a)
    (h : a < 7*D/8) : 1/8 < q := by
  apply lt_of_mul_lt_mul_right _ hd.le
  nlinarith

theorem clippedMean (D q a : ℝ) (hd : 0 < D)
    (ha : a ≤ (1-q)*D+q*(D/2)) (h : 3*D/4 ≤ a) : q ≤ 1/2 := by
  apply le_of_mul_le_mul_right _ hd
  nlinarith

theorem moveMargin (D a b : ℝ) (ha : 7*D/8 ≤ a)
    (hd : a-b ≤ D/8) : 3*D/4 ≤ b := by linarith

theorem initialExponent (L : ℝ) :
    (7*L/8-L)/2 = -L/16 := by ring

theorem finalExponent (L : ℝ) :
    L/3-(7*L/8)/2 = -5*L/48 := by ring

theorem removeOne (a : ℝ) (ha : 2 ≤ a) :
    1/(a-1) ≤ 2/a := by
  have h : 0 < a-1 := by linarith
  rw [div_le_div_iff₀ h (by linarith : 0 < a)]
  linarith

theorem noReplacement (m n j : ℝ) (hm : 2*m ≤ n) (hj : 0 ≤ j)
    (hd : j < n) : (m-j)/(n-j) ≤ 1/2 := by
  rw [div_le_iff₀ (sub_pos.mpr hd)]
  linarith

theorem oneTicket (u e p : ℝ) (he : 1-e ≤ u) (h : u ≤ 2*p) :
    (1-e)/2 ≤ p := by linarith

theorem velocityLog (w a : ℝ) (hw : 0 < w) :
    a/(1+w) = w/(1+w)*(a/w) := by field_simp

theorem magneticCancel (b x y a c : ℝ) :
    (b+2*x-a)-(b+2*y-c) = 2*(x-y)+(c-a) := by ring

theorem classicalTail (f p d : ℝ) (hf : 0 ≤ f) (hp : 0 ≤ p)
    (hd : 0 ≤ d) (he : f ≤ p+d) :
    f^2 ≤ 2*(p^2+d^2) := by nlinarith [sq_nonneg (p-d)]

theorem bracketTime (p s g n : ℝ) (hp : 1 ≤ p) (hs : 0 ≤ s)
    :
    2*(p-1)*s*(8*g^2/n^2) = (4*Real.sqrt ((p-1)*s)*g/n)^2 := by
  have h : 0 ≤ (p-1)*s := mul_nonneg (sub_nonneg.mpr hp) hs
  rw [div_pow, mul_pow, mul_pow, Real.sq_sqrt h]
  ring

theorem reverseMartingale (a b i : ℝ) :
    (b-a+i)-(a-b+i) = 2*(b-a) := by ring

theorem powerEstimate (t p b : ℝ) (ht : 0 < p) :
    (2/p)*(p*(p-1)*t*b) = 2*(p-1)*t*b := by field_simp

end Diffusion

section Spectrum

theorem thermalProbability (s : Finset ι) (z : ι → ℝ) (N : ℕ)
    (K : ℝ) (hK : 0 < K) (hz : ∑ i ∈ s, (z i)^N = K) :
    ∑ i ∈ s, (z i)^N/K = 1 := by
  simp only [div_eq_mul_inv]
  rw [← sum_mul, hz, mul_inv_cancel₀ hK.ne']

theorem thermalTail (s : Finset ι) (p a : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (m : ℝ)
    (ha : ∀ i ∈ s, m ≤ a i) :
    m*∑ i ∈ s, p i ≤ ∑ i ∈ s, p i*a i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [mul_comm]
  exact mul_le_mul_of_nonneg_left (ha i hi) (hp i hi)

theorem thermalCount (s : Finset ι) (p : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, b ≤ p i) :
    (s.card : ℝ)*b ≤ ∑ i ∈ s, p i := by
  have h' := sum_le_sum h
  simpa only [sum_const, nsmul_eq_mul] using h'

theorem projectionBudget (L R : ℝ) :
    (L+2*R+L/4)/2 = 5*L/8+R := by ring

theorem plateauRank (L R : ℝ) :
    (2*R+L/4)/2+(R+L) = 9*L/8+2*R := by ring

theorem cutoffMass (L R : ℝ) :
    R-(2*R+L/4)/2 = -L/8 := by ring

theorem lowApproximation (x y k : ℝ) (hx : 2*k ≤ x) (hy : y < k)
    (hk : 0 ≤ k) : x^2 ≤ 4*(x-y)^2 := by
  have h : 0 ≤ x := by linarith
  have h' : x ≤ 2*(x-y) := by linarith
  nlinarith only [mul_self_le_mul_self h h']

theorem squaredRemainder (s : Finset ι) (p x y : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (k : ℝ) (hk : 0 ≤ k)
    (hx : ∀ i ∈ s, 2*k ≤ x i) (hy : ∀ i ∈ s, y i < k) :
    ∑ i ∈ s, p i*(x i)^2 ≤ 4*∑ i ∈ s, p i*(x i-y i)^2 := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  nlinarith only [mul_le_mul_of_nonneg_left
    (lowApproximation _ _ k (hx i hi) (hy i hi) hk) (hp i hi)]

theorem mixtureCost (u v k : ℝ) (hp : u ≤ 2*k) (hq : v ≤ k) :
    u+4*v ≤ 6*k := by linarith

theorem referencePair (u a b c K : ℝ)
    (ha : 0 < a) (hb : 0 < b) :
    (a*u*b/K)*(c/(a*b)) = u*c/K := by
  rw [div_eq_mul_inv, div_eq_mul_inv, div_eq_mul_inv]
  field_simp

theorem rootComparison (x : ℝ) (hx : 1 ≤ x) :
    2*(1-1/x) ≤ x^2-1 := by
  have h : 0 < x := by linarith
  have z : 0 ≤ (x-1)^2*(x+2) := by positivity
  field_simp
  nlinarith only [z]

theorem unitDifference (x y a b : ℝ) :
    (x-y)^2+(a-b)^2 =
      (x*x+a*a)+(y*y+b*b)-2*(x*y+a*b) := by ring

theorem compareTotal (m k : ℝ) (hm : m ≤ 1+k) :
    2*m-2 ≤ 2*k := by linarith

theorem threeTermSquare (x y z : ℝ) :
    (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith only [sq_nonneg (x-y),sq_nonneg (y-z),sq_nonneg (z-x)]

theorem endpointError (z a b c d : ℝ)
    (hz : z ≤ 3*(a+b+c)) (ha : a ≤ d) (hb : b ≤ 2*d)
    (hc : c ≤ d) : z ≤ 12*d := by linarith

theorem predictorError (x y z : ℝ) :
    (x-z)^2 ≤ 2*(x-y)^2+2*(y-z)^2 := by
  nlinarith only [sq_nonneg (x-2*y+z)]

theorem projectionSplit (x y z : ℝ) :
    (x-z)^2 = (x-y)^2+(y-z)^2+2*(x-y)*(y-z) := by ring

theorem bridgeGaussian (a b u z : ℝ) (hu : 0 < u) (hv : u < 1) :
    (z-a)^2/u+(z-b)^2/(1-u) =
      (a-b)^2+(z-((1-u)*a+u*b))^2/(u*(1-u)) := by
  have h : 0 < 1-u := sub_pos.mpr hv
  field_simp
  ring

theorem quotientDissipation (a b da db : ℝ) (hb : 0 < b) :
    2*da^2/b-4*a*da*db/b^2+2*a^2*db^2/b^3 =
      2*b*((da*b-a*db)/b^2)^2 := by field_simp; ring

theorem singleStepError (a b c d : ℝ) (h : a ≤ 2*(b+c))
    (hb : b ≤ 2*d) (hc : c ≤ d) : a ≤ 6*d := by linarith

theorem averageStep (a b c d r : ℝ) (h : a ≤ 2*(b+c))
    (hb : b ≤ 6*d) (hc : c ≤ 12*r) (hd : d ≤ r) :
    a ≤ 36*r := by linarith

theorem derivativeOverlap (a b : ℝ) :
    (a+b)^2 ≤ 2*(a^2+b^2) := by nlinarith only [sq_nonneg (a-b)]

theorem stepEnergy (e f d : ℝ) (he : e ≤ 24*2*f) (hf : f ≤ 2*d) :
    e ≤ 96*d := by linarith

theorem stripEnergy (e d n : ℝ) (hn : 0 < n)
    (h : n^2*e ≤ 2*n*(96*d)) : e ≤ 192*d/n := by
  rw [le_div_iff₀ hn]
  apply le_of_mul_le_mul_left _ hn
  nlinarith only [h]

theorem widthSelection (r x a : ℝ) (hr : 0 ≤ r) (hx : 0 < x)
    (h : a ≤ 1/(16*x*(1+r))) : 2*a*r ≤ 1/(8*x) := by
  have h' := mul_le_mul_of_nonneg_right h (show 0 ≤ 2*r by positivity)
  have g : 1/(16*x*(1+r))*(2*r) ≤ 1/(8*x) := by
    field_simp
    linarith
  nlinarith only [h',g]

theorem widthError (x d : ℝ) (h : d ≤ 2*(1/(8*x))) :
    36*d ≤ 9/x := by
  simp only [div_eq_mul_inv, mul_inv_rev] at *
  norm_num at *
  linarith

theorem inverseScalar (a q : ℝ) (ha : 0 < a) (hq : 0 ≤ q) :
    q/(1+a*q) ≤ 1/a := by
  have hd : 0 < 1+a*q := by positivity
  rw [div_le_div_iff₀ hd ha]
  nlinarith

theorem rankOneUpdate (a u v z : ℝ) (ha : 0 < a) :
    let x := z-a*u*v/(1+a*u^2)
    x+a*u*(v/(1+a*u^2)) = z := by
  dsimp
  field_simp
  ring

theorem traceCost (x n k a b : ℝ) (hn : 0 < n) (hx : 0 ≤ x)
    (hk : 0 ≤ k) (ha : n*a ≤ 4*k) (hb : n ≤ 32*b) :
    x*n^2*a ≤ 128*x*b*k := by
  have h1 := mul_le_mul_of_nonneg_left ha (mul_nonneg hx hn.le)
  have h2 := mul_le_mul_of_nonneg_right hb (mul_nonneg hx hk)
  nlinarith only [h1,h2]

theorem logTraceCost (L r : ℝ) :
    3*L/4+2*r+L+2*r = 7*L/4+4*r := by ring

theorem twoColumnError (x y u v : ℝ) :
    (x*y-u*v)^2 ≤ 2*(x-u)^2*y^2+2*u^2*(y-v)^2 := by
  nlinarith only [sq_nonneg ((x-u)*y-u*(y-v))]

theorem likelihoodError (K R : ℝ) (hk : 0 < K) (hr : 0 < R) :
    4*(K*R^2)*(9/(K*R^2)) = 36 := by field_simp; norm_num

theorem logMetric (L r : ℝ) :
    2*(5*L/8+r)-L/2 = 3*L/4+2*r := by ring

theorem rankMovement (L : ℝ) :
    4*(L/128)^2-(L/128)*L/16 = -L^2/4096 := by ring

theorem movementMargin (x y L : ℝ) (hx : L/3 ≤ x)
    (hd : x-y ≤ L/16) : L/4+L/48 ≤ y := by linarith

theorem projectionThreshold (x y a : ℝ) (hx : 2*a ≤ x)
    (hd : x-y ≤ a) : a ≤ y := by linarith

theorem projectionPosteriorExponent (L : ℝ) :
    L/3-L/2 = -L/6 := by ring

theorem quantization (a b d : ℝ) (ha : d ≤ a/8)
    (hb : a ≤ b+d) : 7*a/8 ≤ b := by linarith

theorem quantizedCost (a : ℝ) (ha : 0 < a) :
    1/(3*a/4)^2 = 16/9*(1/a^2) := by field_simp; ring

end Spectrum

section Maxwell

theorem conditionalScore (c r x y : ℝ) (hc : 0 < c) (hr : r^2 < 1) :
    ((r*(y-r*x)/(c*(1-r^2)))^2)*(c*(1-r^2)) =
      r^2*(y-r*x)^2/(c*(1-r^2)) := by
  have h : 0 < 1-r^2 := by linarith
  field_simp

theorem calibratedVariance (N beta s a b : ℝ)
    (hb : 0 < beta) (hs : 0 < s) (ha : 0 < a) (hc : 0 < b)
    (hid : a^2-b^2 = 1) :
    (N/beta)*(1/a^2)/((a/b/(2*beta*s))*(1-1/a^2)) =
      4*N*s/(2*b*a) := by
  have hd : a^2-1 = b^2 := by linarith
  have hpos : 0 < a^2-1 := by rw [hd]; positivity
  field_simp
  rw [hd]
  ring

theorem gaussianRatio (u : ℝ) (hu : 0 ≤ u) (hv : u < 1) :
    (1-u)/(1-u/2)^2 ≤ 1-u^2/4 := by
  have hpos : 0 < 1-u/2 := by linarith
  rw [div_le_iff₀ (pow_pos hpos 2)]
  have h : 0 ≤ u^3*(4-u) := by
    have : 0 < 4-u := by linarith
    positivity
  nlinarith only [h]

theorem affinityGaussian (u a : ℝ) (ha : 0 < a) (hu : 0 ≤ u)
    (hv : u < 1) (he : a^4 = (1-u)/(1-u/2)^2) :
    Real.log a ≤ -u^2/16 := by
  have hh := Real.log_le_sub_one_of_pos (pow_pos ha 4)
  rw [Real.log_pow] at hh
  norm_num at hh
  linarith [gaussianRatio u hu hv]

theorem halfFrequency (x y z : ℝ) :
    (x+y+z)^2 ≤ 4*(x^2+y^2+z^2) := by
  nlinarith [threeTermSquare x y z]

theorem modeCells (t : ℝ) (ht : 1 ≤ t) :
    112*(1+t)*(1+8)*(1+32) ≤ 66528*t := by linarith

theorem retainedModes (m t : ℝ) (h : t/32 ≤ m) :
    t/512 ≤ m*(1/2)^4 := by linarith

theorem oscillatorMGF (u : ℝ) (hu : 0 ≤ u) (hv : u ≤ 1/2) :
    -Real.log (1-u) ≤ 2*u := by
  have h : 0 < 1-u := by linarith
  have hh := Real.log_le_sub_one_of_pos (one_div_pos.mpr h)
  rw [Real.log_div one_ne_zero h.ne', Real.log_one] at hh
  have hd : 1/(1-u) ≤ 2*u+1 := by
    rw [div_le_iff₀ h]
    nlinarith only [mul_nonneg hu (sub_nonneg.mpr hv)]
  linarith

theorem toronVariance (N beta : ℝ) (hn : 0 < N) (hb : 0 < beta) :
    let v := N/(2*beta)
    N/beta*(2/v)^2*(v/2) = 4 := by
  dsimp
  field_simp
  ring

theorem midPoint (a b : ℝ) :
    a^2+b^2 = 2*((a+b)/2)^2+(a-b)^2/2 := by ring

theorem thermalSlack (t : ℝ) (ht : 1 ≤ t) :
    4*(2/2^34)*(6*66528*t+36) < 6*t/8192 := by linarith

theorem fractionExponent (x : ℝ) (hx : 0 ≤ x) :
    (x^4/(1+x^4))^2 ≤ x^3 := by
  have h : x^5 ≤ (1+x^4)^2 := by
    rcases le_total x 1 with h | h
    · have hh := pow_le_one₀ hx h (n := 5)
      nlinarith only [hh, show 0 ≤ x^4 by positivity, show 0 ≤ x^8 by positivity]
    · have hh : x^5 ≤ x^8 := pow_le_pow_right₀ h (by decide : 5 ≤ 8)
      nlinarith only [hh, show 0 ≤ x^4 by positivity]
  rw [div_pow, div_le_iff₀ (by positivity : 0 < (1+x^4)^2)]
  nlinarith only [mul_le_mul_of_nonneg_left h (pow_nonneg hx 3)]

theorem exponentialDefect (w f a b : ℝ)
    (hw : 0 ≤ w) (ha : a ≤ w*f) (hb : f ≤ b) :
    a ≤ w*b := ha.trans (mul_le_mul_of_nonneg_left hb hw)

theorem weightedSplit (x y : ℝ) :
    x^3*(y-1) = x*(x^2*(y-1)) := by ring

theorem exponentialSquare (y : ℝ) (hy : 1 ≤ y) :
    (y-1)^2 ≤ y^2 := by nlinarith

theorem mgfProduct (x y : ℝ) (hx : 0 < x) (hy : 0 < y)
    (h : Real.log x+Real.log y ≤ 0) : x*y ≤ 1 := by
  rw [← Real.log_mul hx.ne' hy.ne'] at h
  exact (Real.log_nonpos_iff (mul_pos hx hy).le).mp h

theorem scalarCalibration (m a b : ℝ) (hh : (m-1)^2 ≤ a*b)
    (hp : a*b ≤ 1) : m ≤ 2 := by nlinarith

theorem foldedOrigin : (3:ℕ)^3-1 = 26 := by decide

theorem foldedTrace (K R d : ℝ) (h : R+K ≤ 18*K+d) :
    R ≤ 17*K+d := by linarith

theorem profileRatio (k r : ℝ) :
    k+2*r=2*(k+r)-k := by ring

theorem covarianceWeight (s b t : ℝ) (hs : 0 < s) (hb : 0 < b)
    (ht : 0 < t) : 1/(b*(1/(2*b*s*t))) = 2*s*t := by field_simp

theorem selfAverage (x y z w : ℝ) :
    (x-y)^2 ≤ 3*((x-z)^2+(z-w)^2+(w-y)^2) := by
  simpa only [show x-z+(z-w)+(w-y)=x-y by ring] using
    threeTermSquare (x-z) (z-w) (w-y)

theorem sameColourRatio (x y : ℝ) (hx : 0 < x) (hy : 0 < y) (hne : x ≠ y) :
    4*x*y/(x+y)^2 < 1 := by
  rw [div_lt_iff₀ (by positivity : 0 < (x+y)^2)]
  nlinarith only [sq_pos_of_ne_zero (sub_ne_zero.mpr hne)]

theorem fluxRatio : ((1:ℝ)/3)^3 / ((1:ℝ)/2)^6 = 64/27 := by norm_num

theorem twoRoots (a b u v : ℝ) :
    (a*u+b*v)*(a*u^3+b*v^3)-(a*u^2+b*v^2)^2 = a*b*u*v*(u-v)^2 := by
  ring

end Maxwell

section Pairing

theorem meanRow (s : Finset ι) (p a : ι → ℝ) (m : ℝ)
    (h : ∑ i ∈ s, p i*a i = m) (hm : 0 < m) :
    ∑ i ∈ s, p i*(a i/m) = 1 := by
  simp only [div_eq_mul_inv, ← mul_assoc]
  rw [← sum_mul, h, mul_inv_cancel₀ hm.ne']

theorem gramMean (s : Finset ι) (p : ι → ℝ) (g : ι → ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1)
    (h : ∀ i ∈ s, ∀ j ∈ s, g i j ≤ 1) :
    ∑ i ∈ s, p i*(∑ j ∈ s, p j*g i j) ≤ 1 := by
  calc
    _ ≤ ∑ i ∈ s, p i*1 := by
      apply sum_le_sum
      intro i hi
      apply mul_le_mul_of_nonneg_left _ (hp i hi)
      calc
        _ ≤ ∑ j ∈ s, p j*1 := by
          apply sum_le_sum
          intro j hj
          exact mul_le_mul_of_nonneg_left (h i hi j hj) (hp j hj)
        _ = 1 := by simpa using hn
    _ = 1 := by simpa using hn

theorem commonGram (s : Finset ι) (x y : ι → ℝ)
    (hy : ∑ i ∈ s, (y i)^2 = 1) :
    (∑ i ∈ s, x i*y i)^2 ≤ ∑ i ∈ s, (x i)^2 := by
  have h := measureCauchy s (fun _ => 1) y x (fun _ _ => le_rfl.trans zero_le_one)
    (by simpa using hy.le)
  simpa only [one_mul, mul_one, mul_comm] using h

theorem lawChange (d t e : ℝ) (hd : d ≤ e) (ht : t ≤ 2*e) :
    d+2*t ≤ 5*e := by linarith

theorem armEvent (a b d u : ℝ) (ha : a < d/2-3*u)
    (hb : b < d/2-3*u) (hu : 0 < u) :
    a+b < d-5*u := by linarith

theorem pairLog (K v11 v12 v21 v22 b1 b2 n1 n2 : ℝ)
    (h : K = v11+v22-v12-v21) :
    K = (v11-n1-b1)+(v22-n2-b2)-(v12-n1-b2)-(v21-n2-b1) := by
  rw [h]
  ring

theorem pairThreshold (a b c d x u : ℝ) (ha : x/2-3*u ≤ a)
    (hb : x/2-3*u ≤ b) (hc : c ≤ u) (hd : d ≤ u) :
    x-8*u ≤ a+b-c-d := by linarith

theorem rowColumnCancel (a b c d n m u v : ℝ)
    (hn : 0 < n) (hm : 0 < m) (hu : 0 < u) (hv : 0 < v)
    (hc : 0 < c) (hd : 0 < d) :
    ((a/(n*u))*(b/(m*v)))/((c/(n*v))*(d/(m*u))) = (a*b)/(c*d) := by
  field_simp

theorem rowBudget (m n d u : ℝ) (hm : m ≤ n) (hn : n ≤ d-2*u) :
    m+u-d ≤ -u := by linarith

theorem sharedType (a : ℝ) (ha : 0 < a) : (a*a)/(a*a) = 1 := by
  exact div_self (by positivity)

end Pairing

section Approach

theorem narrowArm (n b : ℝ) (hn : 0 < n) (hb : b ≤ n/512) :
    18*(2*b/n) ≤ 1/8 := by
  rw [← mul_div_assoc, div_le_iff₀ hn]
  linarith

theorem openDensity (a b c d x y p q k : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) (hk : 0 < k) :
    a*b*c*d*x*y/k^2*(p/(a*c))*(k*q/(b*d)) = p*x*q*y/k := by
  field_simp

theorem pairedPosterior (s : Finset ι) (t h v : ι → ℝ) (a b : ℝ)
    (hh : ∀ i ∈ s, 0 < h i)
    (hc : ∑ i ∈ s, t i*v i = b) :
    ∑ i ∈ s, (t i*h i/a)*(v i/h i) = b/a := by
  rw [← hc, div_eq_mul_inv, sum_mul]
  apply sum_congr rfl
  intro i hi
  have h0 := hh i hi
  simp only [div_eq_mul_inv]
  field_simp

theorem pairedInverse (s : Finset ι) (w z : ι → ℝ)
    (hz : ∀ i ∈ s, 0 < z i) :
    ∑ i ∈ s, (w i*z i)*(z i)⁻¹ = ∑ i ∈ s, w i := by
  apply sum_congr rfl
  intro i hi
  rw [mul_assoc, mul_inv_cancel₀ (hz i hi).ne', mul_one]

theorem logHeatDefect (a b beta : ℝ) :
    -(a^2+b^2)/(4*beta)+((a+b)/2)^2/(2*beta) =
         -(b-a)^2/(8*beta) := by
  simp only [div_eq_mul_inv, mul_inv_rev]
  ring

theorem heatProductDefect (a b g h beta : ℝ) (hβ : 0 < beta)
    (hg : g = -a^2/(2*beta)) (hh : h = -b^2/(2*beta)) :
    (g+h)/2+((a+b)/2)^2/(2*beta) + (b-a)^2/(8*beta) = 0 := by
  rw [hg, hh]
  field_simp
  ring

theorem tiltBack (a b q r : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (a/b)*(q/a)*(b/r) = q/r := by
  rw [div_mul_eq_mul_div, div_mul_eq_mul_div]
  field_simp

theorem capSuper (s : Finset ι) (p z : ι → ℝ) (a d : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1)
    (hm : ∑ i ∈ s, p i*z i = a) :
    ∑ i ∈ s, p i*min d (1+z i) ≤ min d (1+a) := by
  apply le_min
  · calc
      _ ≤ ∑ i ∈ s, p i*d := by
        apply sum_le_sum
        intro i hi
        exact mul_le_mul_of_nonneg_left (min_le_left _ _) (hp i hi)
      _ = d := by rw [← sum_mul, hn, one_mul]
  · calc
      _ ≤ ∑ i ∈ s, p i*(1+z i) := by
        apply sum_le_sum
        intro i hi
        exact mul_le_mul_of_nonneg_left (min_le_right _ _) (hp i hi)
      _ = 1+a := by simp only [mul_add, mul_one, sum_add_distrib, hn, hm]

theorem capRatio (s : Finset ι) (p z : ι → ℝ) (a d : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1)
    (hm : ∑ i ∈ s, p i*z i = a) (hd : 0 < d) (ha : 0 ≤ a) :
    ∑ i ∈ s, p i*(min d (1+z i)/min d (1+a)) ≤ 1 := by
  simp only [div_eq_mul_inv, ← mul_assoc, ← sum_mul]
  rw [← div_eq_mul_inv, div_le_iff₀ (lt_min hd (show 0 < 1+a by linarith)), one_mul]
  exact capSuper s p z a d hp hn hm

theorem capTower (s : Finset ι) (p a b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, 0 ≤ a i)
    (hb : ∀ i ∈ s, b i ≤ 1) (h : ∑ i ∈ s, p i*a i ≤ 1) :
    ∑ i ∈ s, p i*a i*b i ≤ 1 := by
  refine le_trans ?_ h
  apply sum_le_sum
  intro i hi
  exact mul_le_of_le_one_right (mul_nonneg (hp i hi) (ha i hi)) (hb i hi)

theorem unitGradient (x b beta : ℝ) :
    (b^2/768)*(96/(b^2*beta)*x) = x/(8*beta) ∨ b = 0 := by
  by_cases hb : b = 0
  · exact Or.inr hb
  left
  simp only [div_eq_mul_inv, mul_inv_rev]
  field_simp
  ring

theorem fixedTime (n b : ℝ) (hn : 0 < n) (hb : n/1024 ≤ b) :
    4*1024^2*(n^2/2^52) < b^2/768 := by
  have h : 0 < b+n/1024 := by linarith
  nlinarith only [sq_pos_of_pos hn, mul_nonneg (sub_nonneg.mpr hb) h.le]

theorem startLog (L a : ℝ) (ha : a ≤ L/8) :
    a-L/4 ≤ -L/8 := by linarith

theorem rootDeviation (L a b : ℝ) (ha : a ≤ 18*L) (hb : b ≤ L/8) :
    (L+4*a+b-1024*(3*L/4)/8)/5 ≤ -(183/40)*L := by linarith

theorem gridRatio (b m : ℝ) (hm : 0 < m) (hb : 4*1024 ≤ b)
    (h : m ≤ b/1024+1) : 4*1024/5 ≤ b/m := by
  rw [le_div_iff₀ hm]
  linarith

theorem gridScale (m b x y : ℝ) (hb : 0 < b) :
    b/m*(x/b-y/b) = (x-y)/m := by
  rw [← sub_div]
  simp only [div_eq_mul_inv]
  field_simp

theorem gridExponent (t a c L : ℝ) (ha : a ≤ 18*L) (hc : c ≤ L/8)
    (hL : 0 ≤ L) (ht : 4*1024/5 ≤ t) :
    (L+4*a+2*c-3*t*L/32)/5 ≤ -(71/100)*L := by
  nlinarith only [ha, hc, mul_le_mul_of_nonneg_right ht hL]

theorem gridSuccess (D a b c d : ℝ)
    (h : 7*D/8 ≤ a) (hx : a-b ≤ D/8) (hy : b-c ≤ D/8)
    (hz : c ≤ d*D+(1-d)*D/2) (hd : 0 < D) :
    1/4 ≤ d := by
  apply le_of_mul_le_mul_right _ hd
  linarith

theorem gridTest (L r : ℝ) (hr : r ≤ L/8) :
    r-3*L/8+L/8 ≤ -L/8 := by linarith

theorem oneReportedPair (a b c d e : ℝ) (h : (1-e)/4 ≤ a)
    (h1 : 0 ≤ b-c) (h2 : a*(b-c)-d ≤ 0) :
    (1-e)/4*(b-c) ≤ d := by
  exact le_trans (mul_le_mul_of_nonneg_right h h1) (sub_nonpos.mp h2)

theorem densitySupport (p q r : ℝ) (hr : 0 < r) (h : p^2 ≤ q*r) :
    (p/r)^2 ≤ q/r := by
  rw [div_pow, div_le_div_iff₀ (by positivity) hr]
  nlinarith only [mul_le_mul_of_nonneg_right h hr.le]

theorem derivativeReserve (n b : ℝ) (hn : 0 ≤ n) (hb : b ≤ n/512) :
    n-n/64 ≤ n-4*b-n/256 := by linarith

theorem spectralEnvelope (L a : ℝ) (ha : a ≤ 18*L) :
    L/2+a/64 ≤ (25/32)*L := by linarith

theorem gridInterpolation (L a : ℝ) (hL : 0 ≤ L) (ha : a ≤ L/8) :
    a+25*L/32-6*(L/8) ≤ L/4 ∧ a+L/8 ≤ L/4 := by
  constructor <;> linarith

theorem envelopeThreshold (L : ℝ) : L/4 - 3*L/8 = -L/8 := by ring

end Approach

section Midpoint

theorem midpointWidth (n b : ℝ) (hn : 0 < n) (hb : b ≤ n/8192) :
    18*(8*b/n) ≤ 1/32 := by
  rw [← mul_div_assoc, div_le_iff₀ hn]
  linarith

theorem midpointDensity (r a b k m n : ℝ) (hr : 0 < r) (hm : 0 < m)
    (hn : 0 < n) :
    (r*(a*b/k))/(r/(m*n)) = a*b*m*n/k := by
  simp only [div_eq_mul_inv, mul_inv_rev, inv_inv]
  field_simp

theorem armsIndependent (s : Finset ι) (p a b : ι → ℝ) (x y : ℝ)
    (ha : ∑ i ∈ s, p i*a i = x) (hb : ∑ i ∈ s, p i*b i = y) :
    ∑ i ∈ s, ∑ j ∈ s, (p i*p j)*(a i*b j) = x*y := by
  rw [← ha, ← hb, sum_mul]
  apply sum_congr rfl
  intro i _
  rw [mul_sum]
  apply sum_congr rfl
  intro j _
  ring

theorem armMoment (s : Finset ι) (p a : ι → ℝ) (z : ℝ)
    (hz : 0 < z) (ha : ∑ i ∈ s, p i*a i = z) :
    ∑ i ∈ s, ∑ j ∈ s, (p i*p j)*(a i*a j)*(a i/z) =
    ∑ i ∈ s, p i*(a i)^2 := by
  apply sum_congr rfl
  intro i _
  calc
    _ = ∑ j ∈ s, (p i*(a i)^2/z)*(p j*a j) := by
      apply sum_congr rfl
      intro j _
      ring
    _ = _ := by rw [← mul_sum, ha, div_mul_cancel₀ _ hz.ne']

theorem armSquaredCost (s : Finset ι) (w : ι → ι → ℝ) (a : ι → ℝ)
    (hw : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ w i j)
    (hs : ∀ i ∈ s, ∀ j ∈ s, w i j = w j i) :
    ∑ i ∈ s, ∑ j ∈ s, w i j*a i*a j ≤
      ∑ i ∈ s, (∑ j ∈ s, w i j)*(a i)^2 := by
  have h : 2*(∑ i ∈ s, ∑ j ∈ s, w i j*a i*a j) ≤
      (∑ i ∈ s, (∑ j ∈ s, w i j)*(a i)^2) +
      (∑ j ∈ s, (∑ i ∈ s, w j i)*(a j)^2) := by
    simp only [sum_mul]
    conv_rhs => rhs; rw [sum_comm]
    rw [← sum_add_distrib, mul_sum]
    apply sum_le_sum
    intro i hi
    rw [← sum_add_distrib, mul_sum]
    apply sum_le_sum
    intro j hj
    rw [← hs i hi j hj]
    nlinarith only [mul_nonneg (hw i hi j hj) (sq_nonneg (a i-a j))]
  linarith

theorem clippedReciprocal (x z : ℝ) (hz : 0 ≤ z) :
    x^2*z/(1+z) ≤ x^2 := by
  rw [div_le_iff₀ (show 0 < 1+z by linarith)]
  nlinarith only [sq_nonneg x]

theorem initialFourRatios (a b c d h z L : ℝ)
    (he : h = a+b+c+d-L) (ha : a-z ≤ L/16) (hb : b-z ≤ L/16)
    (hc : c ≤ L/16) (hd : d ≤ L/16) : h ≤ 2*z-3*L/4 := by linarith

theorem midpointTime (n b : ℝ) (hn : 0 < n) (hb : n/16384 ≤ b) :
    4*2048^2*(n^2/2^64) < b^2/768 := by
  have h : 0 < b+n/16384 := by linarith
  nlinarith only [sq_pos_of_pos hn, mul_nonneg (sub_nonneg.mpr hb) h.le]

theorem midpointMove (L a b : ℝ) (hL : 0 ≤ L) (ha : a ≤ 18*L) (hb : b ≤ L/32) :
    (L+4*a+b-2048*(L/16))/5 ≤ -10*L := by linarith

theorem midpointEndpoint (h z a b c d L : ℝ) (hh : h ≤ 2*z-3*L/4)
    (ha : z-a ≤ L/16) (hb : z-b ≤ L/16)
    (hc : a-c ≤ L/16) (hd : b-d ≤ L/16) : h ≤ c+d-L/2 := by linarith

theorem conditionalArms (s : Finset ι) (p a b : ι → ℝ) (z : ℝ)
    (ha : ∑ i ∈ s, p i*a i ≤ 1+z) (hb : ∑ i ∈ s, p i*b i ≤ 1+z)
    (hna : 0 ≤ ∑ i ∈ s, p i*a i) (hz : 0 ≤ z) :
    ∑ i ∈ s, ∑ j ∈ s, (p i*p j)*(a i*b j) ≤ (1+z)^2 := by
  rw [armsIndependent s p a b _ _ rfl rfl, pow_two]
  exact (mul_le_mul_of_nonneg_left hb hna).trans (mul_le_mul_of_nonneg_right ha (by linarith))

theorem twoArmLoss (L c : ℝ) (hc : c ≤ L/32) :
    -L/2+2*(L/8)+2*c ≤ -(3/16)*L := by linarith

theorem diameterScore (a k x y u v : ℝ) (ha : 0 ≤ a) (hk : 0 ≤ k)
    (hx : 0 < x) (hy : 0 < y) (hu : x ≤ u) (hv : y ≤ v) :
    k*a/(u*v) ≤ k*a/(x*y) := by
  exact div_le_div_of_nonneg_left (mul_nonneg hk ha) (mul_pos hx hy)
    (mul_le_mul hu hv hy.le (hx.le.trans hu))

theorem finalProbe (L : ℝ) : L/16 - L/8 = -L/16 := by ring

end Midpoint

section Completion

theorem frozenGradient (a b : ℝ) : a^2 ≤ a^2+b^2 := by
  exact le_add_of_nonneg_right (sq_nonneg b)

theorem privateDensity (p q a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (p*a*b)/(q*a*b) = p/q := by
  simp only [div_eq_mul_inv, mul_inv_rev]
  field_simp

theorem privateDisintegration (s : Finset ι) (a b : ι → ℝ) (p : ℝ)
    (ha : ∑ i ∈ s, a i = 1) (hb : ∑ i ∈ s, b i = 1) :
    ∑ i ∈ s, ∑ j ∈ s, p*a i*b j = p := by
  simp only [← mul_sum, hb, mul_one, ha]

theorem fullGradient (x y : ℝ) : (x-y)^2 + (x-x)^2 = (x-y)^2 := by ring

theorem frozenFibreMean (s : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i*f i)^2 ≤ ∑ i ∈ s, w i*(f i)^2 := by
  have hc := measureCauchy s w (fun _ => 1) f hw (by simpa using h.le)
  simpa only [one_mul] using hc

end Completion

theorem ordinaryPairing (a b c d L : ℝ) (ha : L/8 ≤ a) (hb : L/8 ≤ b)
    (hc : c ≤ L/16) (hd : d ≤ L/16) : L/8 ≤ a+b-c-d := by linarith

theorem pairedTie (a t e : ℝ) (ha : a ≤ 2*e-t) (ht : 0 ≤ t) : a/2 ≤ e := by
  linarith

theorem pairedFloor (a e r : ℝ) (hr : r/2 ≤ a) (he : a ≤ 2*e) : r/4 ≤ e := by
  linarith

#print axioms twoStrips
#print axioms cancelDiagonals
#print axioms shortArm
#print axioms longArm
#print axioms amgmFour
#print axioms holderFour
#print axioms fifthYoung
#print axioms fourthYoung
#print axioms holderEvent
#print axioms transferCost
#print axioms logTangent
#print axioms logAverage
#print axioms logInformation
#print axioms affinityLoss
#print axioms sectionTransfer
#print axioms postError
#print axioms diameterCancel
#print axioms tailAmplitude
#print axioms pressureBound
#print axioms shapeShift
#print axioms commonPlateau
#print axioms shapeRatio
#print axioms scaleConstant
#print axioms ratioSlack
#print axioms pressureSlack
#print axioms expConjugate
#print axioms conjugateSum
#print axioms positiveDefect
#print axioms measureCauchy
#print axioms scalarSplit
#print axioms twoSides
#print axioms choiceOfTime
#print axioms lowNumerator
#print axioms tailBudget
#print axioms freeBudget
#print axioms clippedStart
#print axioms clippedMean
#print axioms moveMargin
#print axioms initialExponent
#print axioms finalExponent
#print axioms removeOne
#print axioms noReplacement
#print axioms oneTicket
#print axioms velocityLog
#print axioms magneticCancel
#print axioms classicalTail
#print axioms bracketTime
#print axioms reverseMartingale
#print axioms powerEstimate
#print axioms thermalProbability
#print axioms thermalTail
#print axioms thermalCount
#print axioms projectionBudget
#print axioms plateauRank
#print axioms cutoffMass
#print axioms lowApproximation
#print axioms squaredRemainder
#print axioms mixtureCost
#print axioms referencePair
#print axioms rootComparison
#print axioms unitDifference
#print axioms compareTotal
#print axioms threeTermSquare
#print axioms endpointError
#print axioms predictorError
#print axioms projectionSplit
#print axioms bridgeGaussian
#print axioms quotientDissipation
#print axioms singleStepError
#print axioms averageStep
#print axioms derivativeOverlap
#print axioms stepEnergy
#print axioms stripEnergy
#print axioms widthSelection
#print axioms widthError
#print axioms inverseScalar
#print axioms rankOneUpdate
#print axioms traceCost
#print axioms logTraceCost
#print axioms twoColumnError
#print axioms likelihoodError
#print axioms logMetric
#print axioms rankMovement
#print axioms movementMargin
#print axioms projectionThreshold
#print axioms projectionPosteriorExponent
#print axioms quantization
#print axioms quantizedCost
#print axioms conditionalScore
#print axioms calibratedVariance
#print axioms gaussianRatio
#print axioms affinityGaussian
#print axioms halfFrequency
#print axioms modeCells
#print axioms retainedModes
#print axioms oscillatorMGF
#print axioms toronVariance
#print axioms midPoint
#print axioms thermalSlack
#print axioms fractionExponent
#print axioms exponentialDefect
#print axioms weightedSplit
#print axioms exponentialSquare
#print axioms mgfProduct
#print axioms scalarCalibration
#print axioms foldedOrigin
#print axioms foldedTrace
#print axioms profileRatio
#print axioms covarianceWeight
#print axioms selfAverage
#print axioms sameColourRatio
#print axioms fluxRatio
#print axioms twoRoots
#print axioms meanRow
#print axioms gramMean
#print axioms commonGram
#print axioms lawChange
#print axioms armEvent
#print axioms pairLog
#print axioms pairThreshold
#print axioms rowColumnCancel
#print axioms rowBudget
#print axioms sharedType
#print axioms narrowArm
#print axioms openDensity
#print axioms pairedPosterior
#print axioms pairedInverse
#print axioms logHeatDefect
#print axioms heatProductDefect
#print axioms tiltBack
#print axioms capSuper
#print axioms capRatio
#print axioms capTower
#print axioms unitGradient
#print axioms fixedTime
#print axioms startLog
#print axioms rootDeviation
#print axioms gridRatio
#print axioms gridScale
#print axioms gridExponent
#print axioms gridSuccess
#print axioms gridTest
#print axioms oneReportedPair
#print axioms densitySupport
#print axioms derivativeReserve
#print axioms spectralEnvelope
#print axioms gridInterpolation
#print axioms envelopeThreshold
#print axioms midpointWidth
#print axioms midpointDensity
#print axioms armsIndependent
#print axioms armMoment
#print axioms armSquaredCost
#print axioms clippedReciprocal
#print axioms initialFourRatios
#print axioms midpointTime
#print axioms midpointMove
#print axioms midpointEndpoint
#print axioms conditionalArms
#print axioms twoArmLoss
#print axioms diameterScore
#print axioms finalProbe
#print axioms frozenGradient
#print axioms privateDensity
#print axioms privateDisintegration
#print axioms fullGradient
#print axioms frozenFibreMean
#print axioms ordinaryPairing
#print axioms pairedTie
#print axioms pairedFloor

end Aperture199
