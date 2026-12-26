import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite probability algebra for EV. No spectral-limit or Haar axioms. -/
noncomputable section
namespace Reflect209
open Finset
variable {ι κ : Type*}

/- An information density is a linear form in log marginals. -/
def mi (ab a b e : ℝ) : ℝ := ab+e-a-b

theorem split (abc ab a bc b e : ℝ) :
    mi abc a bc e = mi ab a b e + mi abc ab bc b := by
  unfold mi
  ring

theorem crossChange (abc ac ab a bc b c e : ℝ) :
    mi abc ac bc c - mi ab a b e = mi abc ab bc b - mi ac a c e := by
  unfold mi
  ring

theorem twoCuts (abc ab ac a bc b c e : ℝ) :
    mi abc ac bc c + mi abc ab bc b =
      mi abc a bc e + mi abc ab ac a - mi bc b c e := by
  unfold mi
  ring

theorem fourCorners (o a c x y ac ax ay cx cy xy acx acy axy cxy acxy : ℝ) :
    mi acxy acy cxy cy + mi acxy acx cxy cx +
      mi acxy acy axy ay + mi acxy acx axy ax =
    2 * (mi acxy axy cxy xy - mi ac a c o - mi xy x y o + mi acxy acx acy ac) +
      mi ax a x o + mi ay a y o + mi cx c x o + mi cy c y o := by
  unfold mi
  ring

theorem tailChange (p q r s u v w t : ℝ) :
    mi p q r s = mi u v w t + mi p u r w - mi q v s t := by
  unfold mi
  ring

theorem tailSum (p q r s u v w t : ℝ) :
    mi p q r s + mi u v r s = mi w t r s + mi t q v s - mi w p u r := by
  unfold mi
  ring

theorem budgetSplit (all a c b e ae bc k t : ℝ) :
    mi all a c t =
      mi k b e t + mi bc k c e + mi ae a k b + mi all ae bc k := by
  unfold mi
  ring

theorem untrimmed (l u v w j a b c d g h t : ℝ)
    (hl : l = 2*(u-v-w+j)+a+b+c+d)
    (hv : v ≤ g+2*t) (hw : w ≤ h+2*t) (hj : -t ≤ j)
    (ha : -t ≤ a) (hb : -t ≤ b) (hc : -t ≤ c) (hd : -t ≤ d) :
    2*u - 2*g - 2*h -14*t ≤ l := by linarith

theorem oneTail (a i j k h t : ℝ)
    (ha : a = i+j-k) (hi : i ≤ h+2*t) (hk : -t ≤ k) :
    a ≤ j+h+3*t := by linarith

theorem pairTails (a b i j s u v h t : ℝ)
    (ha : a ≤ i+h+3*t) (hb : b ≤ j+h+3*t)
    (hs : i+j = s+u-v) (hu : u ≤ h+2*t) (hv : -t ≤ v) :
    a+b ≤ s+3*h+9*t := by linarith

theorem chargeOnce (a b c d l r u v w h t : ℝ)
    (h₁ : a+b ≤ l+3*h+9*t) (h₂ : c+d ≤ r+3*h+9*t)
    (hs : u = l+r+v+w) (hv : -t ≤ v) (hw : -t ≤ w) :
    a+b+c+d ≤ u+6*h+20*t := by linarith

theorem trimmed (q l u r g h t : ℝ)
    (hl : 2*u-2*g-2*h-14*t ≤ l) (hr : r ≤ u+6*h+20*t)
    (he : q = l-r) :
    u - 2*g - 8*h -34*t ≤ q := by linarith

theorem extract (a b c d m : ℝ) (h : 4*m < a+b+c+d) :
    m < a ∨ m < b ∨ m < c ∨ m < d := by
  by_contra! hh
  linarith

theorem sameDenominator (p q u v a b c d : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) (hd : 0 < d)
    (hu : 0 < u) (hv : 0 < v) :
    ((p/(a*b))*(q/(c*d)))/((u/(a*d))*(v/(c*b))) = (p*q)/(u*v) := by
  field_simp

theorem scaleCancel (p q u v a b : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hu : 0 < u) (hv : 0 < v) :
    ((a*p)*(b*q))/((a*u)*(b*v)) = (p*q)/(u*v) := by
  field_simp

theorem swapRN (p q u v : ℝ) (hu : 0 < u) (hv : 0 < v) :
    (u*v)*((p*q)/(u*v)) = p*q := by field_simp

theorem swapScore (p q u v d t : ℝ)
    (hp : d+3*t < p) (hq : -t ≤ q) (hu : u ≤ t) (hv : v ≤ t) :
    d < p+q-u-v := by linarith

theorem normalized (s : Finset ι) (p : ι → ℝ) (h : 0 < ∑ i ∈ s, p i) :
    ∑ i ∈ s, p i/(∑ j ∈ s, p j) = 1 := by
  simp_rw [div_eq_mul_inv, ← sum_mul]
  exact mul_inv_cancel₀ h.ne'

theorem trueNeg (s : Finset ι) (p q : ι → ℝ) (hp : ∀ i ∈ s, 0 < p i)
    (hq : ∑ i ∈ s, q i = 1) :
    ∑ i ∈ s, p i*(q i/p i) = 1 := by
  refine Eq.trans (sum_congr rfl ?_) hq
  intro i hi
  have h := hp i hi
  field_simp

theorem crossLaw (s : Finset ι) (t : Finset κ) (p : ι → κ → ℝ)
    (a : ι) (b : κ) :
    ∑ i ∈ s, ∑ j ∈ t, p a j * p i b =
      (∑ j ∈ t, p a j) * (∑ i ∈ s, p i b) := by
  simp_rw [← sum_mul, ← mul_sum]

theorem crossMean (s : Finset ι) (t : Finset κ) (p : ι → κ → ℝ)
    (r : ι → ℝ) (c : κ → ℝ) (hr : ∀ i ∈ s, 0 < r i)
    (hc : ∀ j ∈ t, 0 < c j) (hn : ∑ i ∈ s, ∑ j ∈ t, p i j = 1) :
    ∑ i ∈ s, ∑ j ∈ t, (r i*c j)*(p i j/(r i*c j)) = 1 := by
  refine Eq.trans (sum_congr rfl ?_) hn
  intro i hi
  apply sum_congr rfl
  intro j hj
  have h := hr i hi
  have g := hc j hj
  field_simp

theorem nullBound (s : Finset ι) (p q : ι → ℝ) (k : ℝ) (hk : 0 < k)
    (h : ∀ i ∈ s, k*q i ≤ p i) (hn : ∑ i ∈ s, p i ≤ 1) :
    ∑ i ∈ s, q i ≤ 1/k := by
  rw [le_div_iff₀ hk, mul_comm, mul_sum]
  exact (sum_le_sum h).trans hn

theorem conditionalRate (s : Finset ι) (p r : ι → ℝ) (m : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hr : ∀ i ∈ s, r i ≤ m) :
    ∑ i ∈ s, p i*r i ≤ m*∑ i ∈ s, p i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [mul_comm]
  exact mul_le_mul_of_nonneg_right (hr i hi) (hp i hi)

theorem twoArmVariance (s : Finset ι) (p f : ι → ℝ)
    (hn : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, p i*(f i - ∑ j ∈ s, p j*f j)^2 =
    (∑ i ∈ s, p i*(f i)^2) - (∑ i ∈ s, p i*f i)^2 := by
  let a := ∑ i ∈ s, p i*f i
  have h (i : ι) : p i*(f i - a)^2 = p i*(f i)^2 - (p i*f i)*(2*a) + p i*a^2 := by ring
  change ∑ i ∈ s, p i*(f i-a)^2 = _-a^2
  simp_rw [h, sum_add_distrib, sum_sub_distrib, ← sum_mul, hn]
  change _ - a*(2*a)+1*a^2 = _-a^2
  ring

theorem mirrorLower (s : Finset ι) (p f : ι → ℝ)
    (hn : ∑ i ∈ s, p i = 1) (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*f i)^2 ≤ ∑ i ∈ s, p i*(f i)^2 := by
  have h := sum_nonneg (s:=s) fun i hi => mul_nonneg (hp i hi)
    (sq_nonneg (f i - ∑ j ∈ s, p j*f j))
  rw [twoArmVariance s p f hn] at h
  exact sub_nonneg.mp h

theorem fourMirrors (p q r : ℝ) (hp : p^2 ≤ q) (hq : q^2 ≤ r) :
    p^4 ≤ r := by
  have h := mul_self_le_mul_self (sq_nonneg p) hp
  nlinarith

theorem smallFiber (p e r : ℝ) (hp : 0 ≤ p)
    (h : p^4 ≤ 4*e*p+r) : p^3 ≤ 8*e ∨ p^4 ≤ 2*r := by
  by_cases h₁ : p^3 ≤ 8*e
  · exact Or.inl h₁
  · right
    nlinarith [mul_le_mul_of_nonneg_right (le_of_not_ge h₁) hp]

theorem smallEdge (p e r : ℝ) (hp : 0 ≤ p) (h : p^2 ≤ 4*e*p+r) :
    p ≤ 8*e ∨ p^2 ≤ 2*r := by
  by_cases h₁ : p ≤ 8*e
  · exact Or.inl h₁
  · right
    nlinarith [mul_le_mul_of_nonneg_right (le_of_not_ge h₁) hp]

theorem jeffreysRow (t : Finset ι) (p q u : ι → ℝ)
    (hp : ∑ i ∈ t, p i = 1) (hq : ∑ i ∈ t, q i = 1) :
    ∑ i ∈ t, ∑ j ∈ t, p i*q j*(u i-u j) =
      ∑ i ∈ t, (p i-q i)*u i := by
  have h (i j : ι) : p i*q j*(u i-u j) = p i*u i*q j - p i*(q j*u j) := by ring
  simp_rw [h, sum_sub_distrib, ← mul_sum, hq, mul_one, ← sum_mul, hp, one_mul, sub_mul, sum_sub_distrib]

theorem jensenTerm (d k p b : ℝ) (h : b ≤ d) (hk : 0 ≤ k) (hp : 0 ≤ p) :
    b*k*p ≤ d*k*p := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right h hk) hp

theorem negativeBudget (j u v b : ℝ) (h : u-v ≤ j) (hv : v ≤ 1) (hs : j ≤ b) :
    u ≤ b+1 := by linarith

theorem changeLaw (p q c a : ℝ) (h : p ≤ c*q+a) (hc : 0 < c) :
    (p-a)/c ≤ q := by
  rw [div_le_iff₀ hc]
  linarith

theorem productTest (s : Finset ι) (p : ι → ℝ) (b : ℝ)
    (hp : ∀ i ∈ s, b ≤ p i) (hn : ∀ i ∈ s, p i ≤ 1) :
    ∏ i ∈ s, (1-p i) ≤ (1-b)^s.card := by
  have ha : ∀ i ∈ s, 1-p i ≤ 1-b := fun i hi => sub_le_sub_left (hp i hi) 1
  simpa using prod_le_prod (fun i hi => sub_nonneg.mpr (hn i hi)) ha

theorem ratioOfFour (d u v w : ℝ) :
    (d/u)/(v/w) = (d*w)/(u*v) := by simp [div_eq_mul_inv, mul_assoc, mul_comm, mul_left_comm]

theorem endpointDensity (p q m : ℝ) (hp : 0 < p) :
    (m/p)*(p/q) = m/q := by field_simp

theorem heatSquare (s : Finset ι) (p q : ι → ℝ) :
    (∑ i ∈ s, p i*q i)^2 ≤ (∑ i ∈ s, p i^2)*(∑ i ∈ s, q i^2) :=
  sum_mul_sq_le_sq_mul_sq s p q

theorem thermalJoin (x y z : ℝ) (hz : 0 < z) :
    (x/z)*(z/y) = x/y := by
  field_simp

theorem forceBudget (s : Finset ι) (k : ι → ℝ) (h : ∀ i ∈ s, k i ≤ 1)
    (m : ℝ) (hn : (s.card : ℝ) ≤ m) :
    ∑ i ∈ s, k i ≤ m := by
  simpa using (sum_le_sum h).trans (show ∑ _i ∈ s, (1:ℝ) ≤ m by simpa using hn)

theorem varianceBudget (s : Finset ι) (p f : ι → ℝ) (m : ℝ)
    (hn : ∑ i ∈ s, p i = 1) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hf : ∀ i ∈ s, (f i)^2 ≤ m) :
    ∑ i ∈ s, p i*(f i-∑ j ∈ s, p j*f j)^2 ≤ m := by
  rw [twoArmVariance s p f hn]
  have h := conditionalRate s p (fun i => (f i)^2) m hp hf
  rw [hn, mul_one] at h
  exact (sub_le_self _ (sq_nonneg _)).trans h

theorem mixtureKernel (p a : ℝ) (hp : 3/4 ≤ p) (ha : a = 4*p-3) :
    0 ≤ a ∧ p = 3/4 + a/4 := by
  constructor <;> linarith

theorem kernelBudget (g r : ℝ) (hg : 0 ≤ g) (hr : r ≤ (1:ℝ)/20)
    (hl : g*(1-r)^3 ≤ 1+r) : g-1 < 1/4 := by
  have h : (19:ℝ)/20 ≤ 1-r := by linarith
  have h' := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 19/20) h 3
  linarith [mul_le_mul_of_nonneg_left h' hg]

theorem entropyGradient (q p v w : ℝ) (hp : 0 < p) (hq : 0 < q) :
    v*(v/q - w/p) - w*(v*p-q*w)/p^2 = q*(v/q-w/p)^2 := by
  field_simp

theorem timeOne (d k f : ℝ) (h : d-k=f) (hk : 0 ≤ k) (hs : k ≤ d/4) :
    3*d/4 ≤ f ∧ f ≤ d := by
  constructor <;> linarith

theorem prefixBudget (s : Finset ι) (d f : ι → ℝ)
    (h : ∀ i ∈ s, 3*d i/4 ≤ f i ∧ f i ≤ d i) :
    3*(∑ i ∈ s, d i)/4 ≤ ∑ i ∈ s, f i ∧ ∑ i ∈ s, f i ≤ ∑ i ∈ s, d i := by
  constructor
  · simp_rw [mul_sum, div_eq_mul_inv, sum_mul]
    simp_rw [← div_eq_mul_inv]
    exact sum_le_sum fun i hi => (h i hi).1
  · exact sum_le_sum fun i hi => (h i hi).2

theorem erasedEdge (h t p q : ℝ) :
    (1-h)*(p-q) + h*(t-q) = ((1-h)*p+h*t)-q := by ring

theorem posteriorForce (s : Finset ι) (p v : ι → ℝ) (a b : ℝ)
    (hp : ∑ i ∈ s, p i = a) (hb : ∑ i ∈ s, p i*v i = b) (ha : 0 < a) :
    ∑ i ∈ s, (p i/a)*(v i-b/a) = 0 := by
  have h (i : ι) : (p i/a)*(v i-b/a) = p i*v i/a-p i*(b/a^2) := by
    field_simp
  simp_rw [h, sum_sub_distrib, div_eq_mul_inv, ← sum_mul, hp, hb]
  field_simp
  ring


theorem covariancePairs (s : Finset ι) (p u v : ι → ℝ)
    (hp : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, ∑ j ∈ s, p i*p j*(u i-u j)*(v i-v j) =
    2*((∑ i ∈ s, p i*(u i*v i))-(∑ i ∈ s, p i*u i)*(∑ i ∈ s, p i*v i)) := by
  have h (i j : ι) : p i*p j*(u i-u j)*(v i-v j) =
    p i*(u i*v i)*p j - p i*u i*(p j*v j) - p i*v i*(p j*u j) + p i*(p j*(u j*v j)) := by ring
  simp_rw [h, sum_add_distrib, sum_sub_distrib, ← mul_sum, hp, mul_one, ← sum_mul, hp]
  ring

theorem mixedLog (q u v w : ℝ) (hq : 0 < q) :
    (w*q-u*v)/q^2 = w/q - (u/q)*(v/q) := by
  field_simp

theorem mixedGradient (q u v w : ℝ) (hq : 0 < q) :
    2*w*((w*q-u*v)/q^2) - 2*v*(u/q)*((w*q-u*v)/q^2) =
    2*q*((w*q-u*v)/q^2)^2 := by
  field_simp

theorem resetPair (x y : ℝ) (hx : 9/10 ≤ x) (hy : 9/10 ≤ y) :
    3/4 ≤ x*y := by
  nlinarith [mul_le_mul hx hy (by norm_num : (0:ℝ) ≤ 9/10) (by linarith : 0 ≤ x)]

theorem heatRectangle (a b c d : ℝ) (hb : 0 ≤ b) (hb' : b ≤ a/4)
    (hc : 0 ≤ c-d) (hc' : c-d ≤ (a-b)/4) :
    9*a/16 ≤ a-b-c+d ∧ a-b-c+d ≤ a := by
  constructor <;> linarith

theorem blurLoss (q : ℝ) (hq : 0 ≤ q) : q * (1 / (1+q)) < 1 := by
  rw [← mul_div_assoc, mul_one, div_lt_iff₀ (by linarith : 0 < 1+q)]
  linarith

theorem onePair (a b h h' w : ℝ) (hle : h-3 ≤ h') (hge : h' ≤ h+1)
    (hcost : 9*h'/16 ≤ 4*(a+b)) (hcap : 4*(a+b) ≤ h')
    (hsym : a = b) (hw : w = 8*a) :
    9*(h-3)/16 ≤ w ∧ w ≤ h+1 := by
  constructor <;> linarith


theorem noisyCost (d f a b c r : ℝ)
    (h : d-f = a+b+c-r)
    (ha : 0 ≤ a ∧ a ≤ 1) (hb : 0 ≤ b ∧ b ≤ 1)
    (hc : 0 ≤ c ∧ c ≤ 1) (hr : 0 ≤ r ∧ r ≤ 1) :
    d-3 ≤ f ∧ f ≤ d+1 := by
  constructor <;> linarith

theorem noisyEvent (d f a b c r v : ℝ)
    (h : d-f = a+b+c-r) (ha : a ≤ v) (hb : b ≤ v)
    (hc : c ≤ v) (hr : -v ≤ r) :
    d ≤ f+4*v := by linarith

#print axioms split
#print axioms crossChange
#print axioms twoCuts
#print axioms fourCorners
#print axioms tailChange
#print axioms tailSum
#print axioms budgetSplit
#print axioms untrimmed
#print axioms oneTail
#print axioms pairTails
#print axioms chargeOnce
#print axioms trimmed
#print axioms extract
#print axioms sameDenominator
#print axioms scaleCancel
#print axioms swapRN
#print axioms swapScore
#print axioms normalized
#print axioms trueNeg
#print axioms crossLaw
#print axioms crossMean
#print axioms nullBound
#print axioms conditionalRate
#print axioms twoArmVariance
#print axioms mirrorLower
#print axioms fourMirrors
#print axioms smallFiber
#print axioms smallEdge
#print axioms jeffreysRow
#print axioms jensenTerm
#print axioms negativeBudget
#print axioms changeLaw
#print axioms productTest
#print axioms ratioOfFour
#print axioms endpointDensity
#print axioms heatSquare
#print axioms thermalJoin
#print axioms forceBudget
#print axioms varianceBudget
#print axioms mixtureKernel
#print axioms kernelBudget
#print axioms entropyGradient
#print axioms timeOne
#print axioms prefixBudget
#print axioms erasedEdge
#print axioms posteriorForce
#print axioms covariancePairs
#print axioms mixedLog
#print axioms mixedGradient
#print axioms resetPair
#print axioms heatRectangle
#print axioms blurLoss
#print axioms onePair
#print axioms noisyCost
#print axioms noisyEvent

end Reflect209
