import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite scalar and sum identities for EP. The stochastic constructions and
   asymptotic analysis are proved in the accompanying text. -/
noncomputable section
namespace ShadowRow217
open Finset
variable {ι κ : Type*}

-- One observed bit. The off-diagonal spatial kernel uses e = 0.
def bitK (h e p i : ℝ) := h*p + e*(i-p)

theorem bitRow (h e p i : ℝ) :
    bitK h e p i + bitK h e (1-p) (1-i) = h := by
  unfold bitK
  ring

theorem bitMin (h e p i : ℝ) (hh : 0 ≤ h) (he : 0 ≤ e)
    (he' : e ≤ 3*h/8) (hp : 1/4 ≤ p) (hi : 0 ≤ i) :
    5*h/32 ≤ bitK h e p i := by
  unfold bitK
  nlinarith [mul_nonneg he hi, mul_nonneg (show 0 ≤ h-e by linarith) (sub_nonneg.mpr hp)]

theorem bitMax (h e p i : ℝ) (he : 0 ≤ e)
    (he' : e ≤ h) (hp : p ≤ 1) (hi : i ≤ 1) : bitK h e p i ≤ h := by
  unfold bitK
  nlinarith [mul_le_mul_of_nonneg_left hp (sub_nonneg.mpr he'),
    mul_le_mul_of_nonneg_left hi he]

theorem bitConditional (x y x' y' a b c : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hx : c*a ≤ x) (hy : c*b ≤ y)
    (hu : x*y+x'*y' ≤ 2*a*b) (hd : 0 < x*y+x'*y') :
    c^2/2 ≤ x*y/(x*y+x'*y') := by
  apply (le_div_iff₀ hd).mpr
  have w := mul_le_mul hx hy (by positivity) ((show 0 ≤ c*a by positivity).trans hx)
  nlinarith [mul_le_mul_of_nonneg_left hu (sq_nonneg c)]

theorem reversibility (h e p q i : ℝ) (hi : i*p=i*q) :
    p * bitK h e q i = q * bitK h e p i := by
  unfold bitK
  linear_combination e * hi

theorem binaryComposition (h h' e e' p i j : ℝ) :
    bitK h e p i * bitK h' e' j 1 +
    bitK h e (1-p) (1-i) * bitK h' e' j 0 =
    h*h'*j + e'*h*(p-j) + e*e'*(i-p) := by
  unfold bitK
  ring

theorem binaryCompositionSameSite (h h' e e' p i : ℝ) :
    bitK h e p i * bitK h' e' p 1 +
    bitK h e (1-p) (1-i) * bitK h' e' p 0 =
    bitK (h*h') (e*e') p i := by
  unfold bitK
  ring

theorem kernelProduct (s : Finset ι) (a b : ι → ℝ) (p i e : ℝ) :
    (∑ j ∈ s, a j*b j*p) + e*(i-p) = bitK (∑ j ∈ s, a j*b j) e p i := by
  unfold bitK
  rw [sum_mul]

theorem refreshStationary (p r : ℝ) :
    p*bitK 1 r p 1 + (1-p)*bitK 1 r p 0 = p := by
  unfold bitK
  ring

theorem verticalEigen (p r : ℝ) :
    bitK 1 r p 1 - bitK 1 r p 0 = r := by unfold bitK; ring

theorem meanZeroMode (p r a b : ℝ) (ha : p*a+(1-p)*b=0) :
    bitK 1 r p 1 * a + bitK 1 r (1-p) 0 * b = r*a := by
  unfold bitK
  linear_combination (1-r)*ha

theorem productTrace (s : Finset ι) (t : Finset κ) (a : ι → ℝ) (b : κ → ℝ) :
    (∑ i ∈ s, a i)*(∑ j ∈ t, b j) = ∑ i ∈ s, ∑ j ∈ t, a i*b j := by
  rw [sum_mul]
  exact sum_congr rfl fun _ _ => mul_sum _ _ _

theorem productSpectrum (a b : ℝ) (ha : Real.exp (-2) ≤ a) (hb : Real.exp (-2) ≤ b) :
    Real.exp (-4) ≤ a*b := by
  have e : Real.exp (-4) = Real.exp (-2) * Real.exp (-2) := by
    rw [← Real.exp_add]
    norm_num
  rw [e]
  exact mul_le_mul ha hb (Real.exp_pos _).le ((Real.exp_pos _).le.trans ha)

theorem cycleGap (n j x : ℝ) (hn : 0 < n) (hj : 0 ≤ j)
    (hx : 2*j/(3*n) ≤ x) :
    8*n*j^2/9 ≤ 2*n^3*x^2 := by
  have h : 0 ≤ 2*j/(3*n) := by positivity
  have h' := mul_self_le_mul_self h hx
  calc
    _ = 2*n^3*(2*j/(3*n))^2 := by field_simp; ring
    _ ≤ _ := by rw [sq, sq]; exact mul_le_mul_of_nonneg_left h' (by positivity)

theorem traceFlat (a b : ℝ) (ha : 1 ≤ a) (hb : 1 ≤ b) :
    a*b-1 = (a-1)+(b-1)+(a-1)*(b-1) ∧ 1 ≤ a*b := by
  constructor
  · ring
  · nlinarith

theorem minAtom (n p q : ℝ) (hn : 0 < n) (hp : 1/4 ≤ p) (hq : 1/4 ≤ q) :
    1/(144*n) ≤ p/(3*n)*(q/3) := by
  have h : 1/4* (1/4:ℝ) ≤ p*q :=
    mul_le_mul hp hq (by norm_num) (by linarith)
  field_simp
  nlinarith

-- Circular densities and the loss of a positive part of the observed arc.
theorem loopDensity (w p a z : ℝ) (hp : p ≠ 0) (hz : z ≠ 0) :
    (p*w)*(a/p/z) = w*a/z := by field_simp

theorem loopLower (a z d : ℝ) (hz : 0 < z) (hz' : z ≤ 1+d)
    (ha : 1-d ≤ a) (hd : 0 ≤ d) (hd' : d ≤ 1/2) :
    1-2*d ≤ a/z := by
  apply (le_div_iff₀ hz).mpr
  nlinarith [mul_le_mul_of_nonneg_left hz' (show 0 ≤ 1-2*d by linarith)]

theorem loopUpper (a z d : ℝ) (hz : 1 ≤ z) (ha : a ≤ 1+d) (hd : 0 ≤ d) :
    a/z ≤ 1+d := by
  apply (div_le_iff₀ (by linarith)).mpr
  nlinarith

theorem twoGaps (a b d e : ℝ) (ha : |a-1| ≤ d) (hb : |b-1| ≤ e) :
    |a*b-1| ≤ d+e+d*e := by
  have hd := (abs_nonneg _).trans ha
  have w := mul_le_mul ha hb (abs_nonneg _) hd
  rw [← abs_mul] at w
  have k : a*b-1 = ((a-1)+(b-1))+(a-1)*(b-1) := by ring
  rw [k]
  exact (abs_add_le _ _).trans (add_le_add ((abs_add_le _ _).trans (add_le_add ha hb)) w)

theorem densityPushforward (s : Finset ι) (p a : ι → ℝ) (d : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, |a i-1| ≤ d) :
    |(∑ i ∈ s, p i*a i) - ∑ i ∈ s, p i| ≤ d*(∑ i ∈ s, p i) := by
  rw [← sum_sub_distrib, mul_sum]
  apply (abs_sum_le_sum_abs _ _).trans
  apply sum_le_sum
  intro i hi
  rw [show p i*a i-p i=(a i-1)*p i by ring, abs_mul, abs_of_nonneg (hp i hi)]
  exact mul_le_mul_of_nonneg_right (ha i hi) (hp i hi)

theorem trueRatio (a b c d r : ℝ) (hr : 0 < r)
    (ha : a ≤ r) (hb : b ≤ r) (hc : 1/r ≤ c) (hd : 1/r ≤ d)
    (hb' : 0 ≤ b) : a*b/(c*d) ≤ r^4 := by
  have o : 0 < 1/r := by positivity
  have u := mul_le_mul ha hb hb' hr.le
  have v := mul_le_mul hc hd o.le (o.le.trans hc)
  apply (div_le_iff₀ (mul_pos (o.trans_le hc) (o.trans_le hd))).mpr
  exact u.trans (calc
    _ = r^4*(1/r*(1/r)) := by field_simp
    _ ≤ _ := mul_le_mul_of_nonneg_left v (by positivity))

-- Reading enough bits to find the sheet change.
theorem bernoulliVariance (p : ℝ) : p*(1-p) ≤ 1/4 := by nlinarith [sq_nonneg (p-1/2)]

theorem decoderThreshold (l r : ℝ) (hl : 32 ≤ l) (hr : r ≤ 3/8) :
    l/16 ≤ (1-r)*(l/8)-r := by nlinarith

theorem scoreSum (s : Finset ι) (v u : ι → ℝ) (r x y : ℝ)
    (h : ∑ i ∈ s, (v i-u i) = y-x) :
    (∑ i ∈ s, (v i-r*u i)) = (1-r)*(∑ i ∈ s, v i) + r*(y-x) := by
  rw [sum_sub_distrib, ← mul_sum]
  rw [sum_sub_distrib] at h
  linear_combination r*h

theorem detectorMargin (v a p : ℝ) (ha : 1/4 ≤ |a-p|)
    (hv : |v-p| < 1/8) : |v-p| < |v-a| := by
  have h := abs_sub_le a v p
  rw [abs_sub_comm a v] at h
  linarith

theorem exponentialTest (l : ℝ) : -(1/4)*(l/16)+l*(1/4)^2/8 = -l/128 := by ring

theorem logPacket (n : ℝ) (hn : 0 < n) :
    Real.exp (-(2048*Real.log n)/128) = 1/n^16 := by
  rw [show -(2048*Real.log n)/128= -((16:ℕ)*Real.log n) by norm_num; ring,
      Real.exp_neg, Real.exp_nat_mul, Real.exp_log hn, one_div]

theorem packetUnion (n s : ℝ) (hn : 0 < n) :
    2*s*n^12*(1/n^16)=2*s/n^4 := by field_simp

theorem spacingError (s l n : ℝ) (hn : 0 < n) :
    (10*n^3 + 5*s*(n^3)^2)*(l/n^12) = 10*l/n^9+5*s*l/n^6 := by
  field_simp

theorem carryStep (a b r q w u t c : ℤ) (h : 3*b+q=3*a+r+w)
    (hw : w=u+3*t) (hc : r+u=q+3*c) : b-a=c+t := by
  omega

theorem carrySum (s : Finset ι) (a b c t : ι → ℤ)
    (h : ∀ i ∈ s, b i-a i=c i+t i) :
    (∑ i ∈ s, b i)-(∑ i ∈ s, a i) = (∑ i ∈ s, c i)+(∑ i ∈ s, t i) := by
  rw [← sum_sub_distrib, ← sum_add_distrib]
  exact sum_congr rfl h

-- Change of law, including marginals. Never replace the true denominator.
def score (p f x y : ℝ) := Real.log p + Real.log f - Real.log x - Real.log y

theorem scoreRatio (p f x y : ℝ) (hp : 0 < p) (hf : 0 < f)
    (hx : 0 < x) (hy : 0 < y) :
    score p f x y = Real.log (p*f/(x*y)) := by
  unfold score
  rw [Real.log_div (by positivity) (by positivity), Real.log_mul hp.ne' hf.ne',
     Real.log_mul hx.ne' hy.ne']
  ring

theorem scoreBounds (p f x y p' f' x' y' v : ℝ)
    (hp : |Real.log p - Real.log p'| ≤ v)
    (hf : |Real.log f - Real.log f'| ≤ v)
    (hx : |Real.log x - Real.log x'| ≤ v)
    (hy : |Real.log y - Real.log y'| ≤ v) :
    |score p f x y - score p' f' x' y'| ≤ 4*v := by
  unfold score
  rw [abs_le] at *
  constructor <;> linarith

theorem outsideLogBand (p q v : ℝ) (hp : 0 < p) (hq : 0 < q)
    (h : v ≤ |Real.log p - Real.log q|) :
    (1-Real.exp (-v))*p ≤ |p-q| := by
  rcases le_abs.mp h with h' | h'
  · have u : Real.exp (Real.log q - Real.log p) ≤ Real.exp (-v) :=
      Real.exp_le_exp.mpr (by linarith)
    rw [Real.exp_sub, Real.exp_log hp, Real.exp_log hq] at u
    apply le_trans _ (le_abs_self (p-q))
    linarith [(div_le_iff₀ hp).mp u]
  · have u : Real.exp v ≤ Real.exp (Real.log q - Real.log p) :=
      Real.exp_le_exp.mpr (by linarith)
    rw [Real.exp_sub, Real.exp_log hp, Real.exp_log hq] at u
    have w : 2 ≤ Real.exp v + Real.exp (-v) :=
      by linarith [Real.add_one_le_exp v, Real.add_one_le_exp (-v)]
    apply le_trans _ (neg_le_abs (p-q))
    linarith [(le_div_iff₀ hp).mp u, mul_le_mul_of_nonneg_right w hp.le]

theorem zeroReference (p v : ℝ) (hp : 0 ≤ p) :
    (1-Real.exp (-v))*p ≤ |p-0| := by
  rw [sub_zero, abs_of_nonneg hp]
  nlinarith [mul_nonneg (Real.exp_pos (-v)).le hp]

theorem badBandTotal (s : Finset ι) (p q : ι → ℝ) (v : ℝ)
    (h : ∀ i ∈ s, (1-Real.exp (-v))*p i ≤ |p i-q i|) :
    (1-Real.exp (-v))*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, |p i-q i| := by
  rw [mul_sum]
  exact sum_le_sum h

theorem marginalTV (s : Finset ι) (t : Finset κ) (p q : ι → κ → ℝ) :
    (∑ i ∈ s, |(∑ j ∈ t, p i j)-(∑ j ∈ t, q i j)|) ≤
      ∑ i ∈ s, ∑ j ∈ t, |p i j-q i j| := by
  apply sum_le_sum
  intro i _
  rw [← sum_sub_distrib]
  exact abs_sum_le_sum_abs _ _

theorem removeBad (p a b : ℝ) 
    (hb : 0 ≤ b) (h : p=a+b) : |p-a|=b := by
  rw [h, add_sub_cancel_left, abs_of_nonneg hb]

theorem listTail (s : Finset ι) (p : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, p i ≤ b) :
    ∑ i ∈ s, p i ≤ s.card*b := by
  exact (sum_le_sum h).trans_eq (by rw [sum_const, nsmul_eq_mul])

theorem finiteWallTail (s : Finset ι) (p : ι → ℝ) (r b : ℝ)
    (hr : 0 < r) (h : ∀ i ∈ s, r*p i ≤ 1)
    (hn : s.card ≤ r*b) : (∑ i ∈ s, p i) ≤ b := by
  have u : r*(∑ i ∈ s, p i) ≤ (s.card:ℝ) := by
    rw [mul_sum]
    exact (sum_le_sum h).trans_eq (by simp)
  exact le_of_mul_le_mul_left (u.trans hn) hr

theorem densityMass (p a b : ℝ) (hp : p ≠ 0) :
    p*(a*b/p) = a*b := by field_simp

theorem matchedScore (p f a b n : ℝ) (hf : 0 < f) (ha : 0 < a)
    (hb : 0 < b) (hn : 0 < n) (hp : p=f*a*b/n) :
    score p f (f*a/n) (f*b/n) = Real.log n := by
  rw [hp, scoreRatio _ _ _ _ (by positivity) hf (by positivity) (by positivity)]
  congr 1
  field_simp

theorem independentScore (f a b : ℝ) (hf : 0 < f) (ha : 0 < a) (hb : 0 < b) :
    score (f*a*b) f (f*a) (f*b) = 0 := by
  rw [scoreRatio _ _ _ _ (by positivity) hf (by positivity) (by positivity),
      show f*a*b*f/(f*a*(f*b))=1 by field_simp, Real.log_one]

theorem offsetScore (p f a b n q : ℝ) (hp : 0 < p)
    (ha : 0 < a) (hb : 0 < b) (hn : 0 < n) (hq : 0 < q) :
    score (p*q/n) f (a/n) (b/n) =
      score p f a b + Real.log (n*q) := by
  unfold score
  rw [Real.log_div (by positivity) hn.ne', Real.log_mul hp.ne' hq.ne',
      Real.log_div ha.ne' hn.ne', Real.log_div hb.ne' hn.ne',
      Real.log_mul hn.ne' hq.ne']
  ring

-- Translation symmetry of the hidden label, all finite additive groups.
section
variable {G : Type*} [AddCommGroup G] [Fintype G]

theorem translatedRow (p : G → ℝ) (a : G) :
    ∑ b : G, p (b-a) = ∑ d : G, p d :=
  Fintype.sum_equiv (Equiv.subRight a) _ _ fun _ => rfl

theorem translatedColumn (p : G → ℝ) (b : G) :
    ∑ a : G, p (b-a) = ∑ d : G, p d :=
  Fintype.sum_equiv (Equiv.subLeft b) _ _ fun _ => rfl

omit [Fintype G] in
theorem deckDiagonal (p : G → G → ℝ)
    (h : ∀ a b c, p (a+c) (b+c)=p a b) (a b : G) :
    p a b = p 0 (b-a) := by simpa [sub_eq_add_neg] using (h a b (-a)).symm

theorem deckMarginal (p : G → ℝ) (a : G) (n : ℝ)
    (h : ∑ d : G, p d=1) :
    ∑ b : G, p (b-a)/n = 1/n := by simp_rw [div_eq_mul_inv]; rw [← sum_mul, translatedRow, h]

theorem deckCollision (p : G → ℝ) (n : ℝ) (hn : n ≠ 0)
    (h : (Fintype.card G : ℝ)=n) :
    (∑ a : G, ∑ b : G, p (b-a)/n * (n*p (b-a))) = n*∑ d : G, (p d)^2 := by
  have k (a : G) : (∑ b : G, p (b-a)/n * (n*p (b-a))) = ∑ d : G, (p d)^2 := by
    rw [← translatedRow (fun d => (p d)^2) a]
    exact sum_congr rfl fun _ _ => by field_simp
  simp_rw [k]
  rw [sum_const, nsmul_eq_mul, card_univ, h]

omit [AddCommGroup G] in
theorem uniformMatch (n : ℝ) (hn : n ≠ 0)
    (h : (Fintype.card G : ℝ)=n) :
    ∑ _a : G, (1/n)*(1/n) = 1/n := by
  rw [sum_const, nsmul_eq_mul, card_univ, h]
  field_simp
end

theorem nearlyCertain (a : ℝ) : 1-a^2 ≤ 2*(1-a) := by nlinarith [sq_nonneg (1-a)]

theorem conditionalCollision (s : Finset ι) (p : ι → ℝ) (a : ι) (ha : a ∈ s) :
    1-(∑ i ∈ s, (p i)^2) ≤ 2*(1-p a) := by
  have h : (p a)^2 ≤ ∑ i ∈ s, (p i)^2 :=
    single_le_sum (fun _ _ => sq_nonneg _) ha
  linarith [nearlyCertain (p a)]

theorem concentrationMarkov (s : Finset ι) (p r : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hr : ∀ i ∈ s, r i ≤ a) :
    (1-a)*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, p i*(1-r i) := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    rw [mul_comm (1-a)]
    exact mul_le_mul_of_nonneg_left (sub_le_sub_left (hr i hi) _) (hp i hi)

-- Conditional Fourier coefficients, their losses and finite Parseval.
def normSq (x y : ℝ) := x^2+y^2

theorem complexProduct (x y u v : ℝ) :
    normSq (x*u-y*v) (x*v+y*u) = normSq x y * normSq u v := by unfold normSq; ring

theorem rotateMode (x y u v : ℝ) (h : normSq u v=1) :
    normSq (x*u-y*v) (x*v+y*u) = normSq x y := by
  rw [complexProduct, h, mul_one]

theorem finiteVariance (s : Finset ι) (p x : ι → ℝ) (hn : ∑ i ∈ s, p i=1) :
    (∑ i ∈ s, p i*(x i)^2) - (∑ i ∈ s, p i*x i)^2 =
      ∑ i ∈ s, p i*(x i-∑ j ∈ s, p j*x j)^2 := by
  let u := ∑ j ∈ s, p j*x j
  have t (i : ι) : p i*(x i-u)^2 = p i*(x i)^2-2*u*(p i*x i)+u^2*p i := by ring
  change _ = ∑ i ∈ s, p i*(x i-u)^2
  simp_rw [t]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hn]
  unfold u
  ring

theorem finiteJensen (s : Finset ι) (p x : ι → ℝ)
    (hn : ∑ i ∈ s, p i=1) (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*x i)^2 ≤ ∑ i ∈ s, p i*(x i)^2 := by
  apply sub_nonneg.mp
  rw [finiteVariance s p x hn]
  exact sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)

theorem coefficientJensen (s : Finset ι) (p x y : ι → ℝ)
    (hn : ∑ i ∈ s, p i=1) (hp : ∀ i ∈ s, 0 ≤ p i) :
    normSq (∑ i ∈ s, p i*x i) (∑ i ∈ s, p i*y i) ≤
      ∑ i ∈ s, p i*normSq (x i) (y i) := by
  unfold normSq
  simp_rw [mul_add, sum_add_distrib]
  exact add_le_add (finiteJensen s p x hn hp) (finiteJensen s p y hn hp)

theorem squaredCoefficient (s : Finset ι) (p x y : ι → ℝ) :
    normSq (∑ i ∈ s, p i*x i) (∑ i ∈ s, p i*y i) =
    ∑ i ∈ s, ∑ j ∈ s, p i*p j*(x i*x j+y i*y j) := by
  unfold normSq
  rw [sq, sq, sum_mul, sum_mul, ← sum_add_distrib]
  apply sum_congr rfl
  intro i _
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  exact sum_congr rfl fun _ _ => by ring

theorem finiteParseval [DecidableEq ι] (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (x y : κ → ι → ℝ) (n : ℝ)
    (h : ∀ i ∈ s, ∀ j ∈ s, (∑ l ∈ t, (x l i*x l j+y l i*y l j)) =
      if i=j then n else 0) :
    (∑ l ∈ t, normSq (∑ i ∈ s, p i*x l i) (∑ i ∈ s, p i*y l i)) =
      n*∑ i ∈ s, (p i)^2 := by
  simp_rw [squaredCoefficient]
  rw [sum_comm, mul_sum]
  apply sum_congr rfl
  intro i hi
  rw [sum_comm]
  have u (j : ι) (hj : j ∈ s) :
      (∑ l ∈ t, p i*p j*(x l i*x l j+y l i*y l j)) =
        if i=j then n*(p i)^2 else 0 := by
    rw [← mul_sum, h i hi j hj]
    split <;> first | subst j; ring | ring
  rw [sum_congr rfl u]
  simp [hi]

theorem unitCircleLoss (s : Finset ι) (p x y : ι → ℝ)
    (hn : ∑ i ∈ s, p i=1) (h : ∀ i ∈ s, normSq (x i) (y i)=1) :
    1 - normSq (∑ i ∈ s, p i*x i) (∑ i ∈ s, p i*y i) =
    ∑ i ∈ s, ∑ j ∈ s, p i*p j*normSq (x i-x j) (y i-y j)/2 := by
  rw [squaredCoefficient, show (1 : ℝ) = ∑ i ∈ s, ∑ j ∈ s, p i*p j by
    simp_rw [← mul_sum, hn, mul_one, hn]]
  rw [← sum_sub_distrib]
  apply sum_congr rfl
  intro i hi
  rw [← sum_sub_distrib]
  apply sum_congr rfl
  intro j hj
  have u := h i hi
  have v := h j hj
  unfold normSq at *
  linear_combination -(p i*p j/2)*u - (p i*p j/2)*v

theorem twoAtomLoss (p q w : ℝ) :
    p*q*(4*w)/2 + q*p*(4*w)/2 = 4*p*q*w := by ring

theorem stepLoss (a b q t e : ℝ) (ht : 0 < t) (he : 0 < e)
    (hq : 0 < q) (hu : q ≤ t) (ha : e*t/2 ≤ a) (hb : e*t^2/8 ≤ b) :
    e^2*t^2/4 ≤ 4*a*b/q := by
  have h := mul_le_mul ha hb (by positivity) ((show 0 ≤ e*t/2 by positivity).trans ha)
  apply (le_div_iff₀ hq).mpr
  nlinarith [mul_le_mul_of_nonneg_left hu (show 0 ≤ e^2*t^2/4 by positivity)]

theorem averagedStep (a b q v : ℝ) (hq : q ≠ 0) :
    (1-q)+q*(1-4*(a/q)*(b/q)*v) = 1-(4*a*b/q)*v := by
  field_simp
  ring

theorem gapRefinement (t m : ℝ) (ht : 0 < t) (hm : 0 < m) (hu : m ≤ 2*t) :
    t/2 ≤ m*(t/m)^2 := by
  field_simp
  nlinarith

theorem productBound (s : Finset ι) (a b : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, a i ≤ 1-b i) :
    (∏ i ∈ s, a i) ≤ Real.exp (-(∑ i ∈ s, b i)) := by
  rw [← sum_neg_distrib, Real.exp_sum]
  apply prod_le_prod ha
  intro i hi
  linarith [Real.add_one_le_exp (-b i), hb i hi]

theorem spectralProduct (s : Finset ι) (a b : ι → ℝ) (c : ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, a i ≤ 1-c*b i) :
    (∏ i ∈ s, a i) ≤ Real.exp (-c*(∑ i ∈ s, b i)) := by
  rw [neg_mul, mul_sum]
  exact productBound s a (fun i => c*b i) ha hb

theorem frequencyTail (n j v c x : ℝ) (hc : 0 ≤ c) (hv : 0 ≤ v)
    (hj : 0 ≤ j) (hn : 0 < n) (hx : 2*j/n ≤ x) :
    Real.exp (-c*v*x^2) ≤ Real.exp (-4*c*v*j^2/n^2) := by
  rw [Real.exp_le_exp, show -4*c*v*j^2/n^2 = -(c*v)*(2*j/n)^2 by ring]
  have h := mul_self_le_mul_self (show 0 ≤ 2*j/n by positivity) hx
  nlinarith [mul_le_mul_of_nonneg_left h (mul_nonneg hc hv)]

theorem integratedSpectralTail (s : Finset ι) (p x : ι → ℝ)
    (b c : ℝ) (hp : ∀ i ∈ s, 0 ≤ p i) (hc : 0 < c)
    (hx : ∀ i ∈ s, c ≤ x i) (h : ∑ i ∈ s, p i*x i ≤ b) :
    ∑ i ∈ s, p i ≤ b/c := by
  apply (le_div_iff₀ hc).mpr
  rw [sum_mul]
  exact (sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hx i hi) (hp i hi)).trans h

theorem scaledTime (n s h : ℝ) (hn : n ≠ 0) (hh : h ≠ 0) :
    (s/h)*(n^3*h)^2/n^2=s*n^4*h := by field_simp

theorem largeTime (n s h : ℝ) (hn : n ≠ 0) (hh : h ≠ 0) :
    (s/h)*(n^3*h)/n^2=s*n := by field_simp

theorem unwrappedSquare (w r : ℝ) (h : |r| ≤ 1) :
    ((w-r)/3)^2 ≤ 2*(w^2+1)/9 := by
  nlinarith [sq_nonneg (w+r), (abs_le.mp h).1, (abs_le.mp h).2]

theorem multipleJump (j w r : ℝ) (hj : 2 ≤ j) (hw : |w| ≤ j) (hr : |r| ≤ 1) :
    ((w-r)/3)^2 ≤ j*(j-1) := by
  have h : |w-r| ≤ j+1 := (abs_sub w r).trans (add_le_add hw hr)
  nlinarith [sq_abs (w-r), abs_nonneg (w-r)]

theorem squaredErrorTail (s : Finset ι) (p d : ι → ℝ) (r : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hd : ∀ i ∈ s, r ≤ |d i|) (hr : 0 ≤ r) :
    r^2*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, p i*(d i)^2 := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [mul_comm]
  apply mul_le_mul_of_nonneg_left _ (hp i hi)
  nlinarith [sq_abs (d i), hd i hi]

theorem referenceProb (a p q b : ℝ) (ha : 0 ≤ a) (hp : 0 < p)
    (hb : q ≤ b) :
    a*q/p ≤ a*b/p := div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hb ha) hp.le

theorem phaseVariance (s : Finset ι) (p x : ι → ℝ)
    (hn : ∑ i ∈ s, p i=1) (c : ℝ) :
    (∑ i ∈ s, p i*(x i)^2) - (∑ i ∈ s, p i*x i)^2 ≤ ∑ i ∈ s, p i*(x i-c)^2 := by
  have h (i : ι) : p i*(x i-c)^2 = p i*(x i)^2-2*c*(p i*x i)+c^2*p i := by ring
  simp_rw [h]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hn]
  nlinarith [sq_nonneg ((∑ i ∈ s, p i*x i)-c)]

theorem telescopingPair (a b c d : ℝ) :
    a*c-b*d=(a-b)*c+b*(c-d) := by ring

theorem telescopingUpper (a b c d : ℝ) (hb : b ≤ 1) (hc : c ≤ 1)
    (h : b ≤ a) (g : d ≤ c) :
    a*c-b*d ≤ (a-b)+(c-d) := by
  nlinarith [mul_le_mul_of_nonneg_left hc (sub_nonneg.mpr h),
    mul_le_mul_of_nonneg_right hb (sub_nonneg.mpr g)]

theorem leadingError (theta : ℝ) :
    (theta^2/2)*(1/2) = theta^2/4 := by ring

theorem limitingExponent (v j n pi : ℝ) (hn : n ≠ 0) :
    (v/4)*(2*pi*j/n)^2/2 = pi^2*j^2*(v/n^2)/2 := by field_simp; ring

-- Dimensions, couplings and lattice controls.
theorem windingWeight (n h b : ℝ) (hn : n ≠ 0) :
    b*(h*n^3)/((n*n)^2)=b*h/n := by field_simp

theorem electricWeight (n h b : ℝ) (hn : n ≠ 0) (hb : b ≠ 0) :
    h*n^2/(2*b*n^3)=h/(2*b*n) := by field_simp

theorem threeColors (x : ℝ) : (x^2)^3=x^6 := by ring

theorem conformalDifference (x : ℝ) :
    (1+3*x)-2*(1+3*x^2)+(1+3*x^3)=3*x*(1-x)^2 := by ring

theorem criticalRatio (z u : ℝ) (hu : 0 < u) :
    z/(2*u)=z/u/2 := by field_simp

theorem twoModeSlope (p q l m : ℝ) :
    (p+q)*(p*l^2+q*m^2)-(p*l+q*m)^2 = p*q*(l-m)^2 := by ring

theorem physicalScale (n y b : ℝ) (hn : n ≠ 0) (hy : y ≠ 0) (hb : b ≠ 0) :
    1/((y/n)^2*b)=n^2/(y^2*b) := by field_simp

-- The second model has two independent copies given an edge label.
theorem pairedRow (s : Finset ι) (a b : ι → ℝ)
    (ha : ∑ i ∈ s, a i = 1) (hb : ∑ i ∈ s, b i = 1) :
    (∑ i ∈ s, ∑ j ∈ s, a i*b j)=1 := by rw [← productTrace, ha, hb, one_mul]

theorem markedTranspose (s : Finset ι) (p a b c d : ι → ℝ)
    (e : ι ≃ ι) (hs : ∀ i, i ∈ s ↔ e i ∈ s)
    (hp : ∀ i, p i=p (e i)) (ha : ∀ i, a i=c (e i)) (hb : ∀ i, b i=d (e i)) :
    (∑ i ∈ s, p i*a i*b i) = ∑ i ∈ s, p i*c i*d i := by
  apply sum_equiv e hs
  intro i _
  rw [hp i, ha i, hb i]

theorem reflectionGram (s : Finset ι) (p a : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) : 0 ≤ ∑ i ∈ s, p i*(a i)^2 :=
  sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)

theorem sameNoiseGap (x y : ℝ) : (x+y)^2 ≥ x^2/2-y^2 := by
  nlinarith [sq_nonneg (x+2*y)]

theorem copyVariance (n : ℝ) :
    2*(1/n-(1/n)^2) ≤ 2/n := by
  nlinarith [show 2/n = 2*(1/n) by ring, sq_nonneg (1/n)]

theorem comparisonWord (s : Finset ι) (z : ι → ℝ) (d a : ℝ)
    (hd : (s.card : ℝ) ≤ d) (ha : 0 ≤ a)
    (h : ∀ i ∈ s, (z i)^2 ≤ a) : (∑ i ∈ s, z i)^2 ≤ d^2*a := by
  have u := sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) z
  simp only [one_mul, one_pow, sum_const, nsmul_eq_mul, mul_one] at u
  have hu : 0 ≤ (s.card:ℝ) := by positivity
  have k := mul_le_mul_of_nonneg_left (listTail s (fun i => (z i)^2) a h) hu
  have b := mul_le_mul_of_nonneg_right (mul_self_le_mul_self hu hd) ha
  nlinarith

theorem commonEnergy (e d a l q : ℝ) (hd : 0 < d) (ha : 0 < a)
    (hl : 0 ≤ l) (h : 2*q ≤ d^2*(2*a*e)) : l/(a*d^2)*q ≤ l*e := by
  rw [div_mul_eq_mul_div]
  apply (div_le_iff₀ (by positivity)).mpr
  nlinarith [mul_le_mul_of_nonneg_left h hl]

theorem splitEnergy (x y a b : ℝ) (hy : 0 ≤ y)
    (hab : 5*b/2 ≤ a) :
    b/2*(x+y) ≤ a*y+b/2*(x-4*y) := by
  nlinarith [mul_le_mul_of_nonneg_right hab hy]

theorem twoEnergies (e p q w r a b : ℝ)
    (hp : 2*p ≤ w) (hq : 0 ≤ q) (hb : 0 ≤ b) (h : 5*b/2 ≤ a)
    (hr : w/2-4*q ≤ r) (he : a*q+b/2*r ≤ e) :
    b/2*(p+q) ≤ e := by
  have hw : p-4*q ≤ r := by linarith
  exact (splitEnergy p q a b hq h).trans
    ((add_le_add le_rfl (mul_le_mul_of_nonneg_left hw (by positivity))).trans he)

theorem wordScale (r : ℝ) (hr : 0 < r) :
    r^10/(5*(20*r^3)^2)=r^4/2000 := by field_simp; ring

theorem excitedTrace (s : Finset ι) (e : ι → ℝ) (a t : ℝ)
    (ht : 0 ≤ t) (h : ∀ i ∈ s, a ≤ e i) :
    (∑ i ∈ s, Real.exp (-t*e i)) ≤ s.card * Real.exp (-t*a) := by
  apply listTail
  intro i hi
  rw [Real.exp_le_exp]
  nlinarith [mul_le_mul_of_nonneg_left (h i hi) ht]

theorem manyLines (z : ℝ) (n : ℕ) (hz : 0 < z) :
    z^n ≤ Real.exp ((n:ℝ)*(z-1)) := by
  rw [Real.exp_nat_mul]
  exact pow_le_pow_left₀ hz.le (by linarith [Real.add_one_le_exp (z-1)]) n

theorem closedVariation (s : Finset ι) (x y : ι → ℝ) :
    (∑ i ∈ s, |x i*y i|)^2 ≤
    (∑ i ∈ s, (x i)^2) * (∑ i ∈ s, (y i)^2) := by
  have e := sum_mul_sq_le_sq_mul_sq s (fun i => |x i|) (fun i => |y i|)
  simp only [sq_abs] at e
  simp_rw [abs_mul]
  exact e

theorem traceDefect (s : Finset ι) (p k : ι → ℝ)
    (hp : ∑ i ∈ s, p i=1) (hk : ∑ i ∈ s, p i*k i=1) :
    (∑ i ∈ s, p i*(k i-1)^2)=(∑ i ∈ s, p i*(k i)^2)-1 := by
  have h (i : ι) : p i*(k i-1)^2=p i*(k i)^2-2*(p i*k i)+p i := by ring
  simp_rw [h]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, hp, hk]
  ring

theorem squareLineWeight (s : Finset ι) (p z : ι → ℝ) :
    (∑ i ∈ s, p i*z i*z i)=∑ i ∈ s, p i*(z i)^2 := by
  exact sum_congr rfl fun _ _ => by ring

theorem markedDoubleMass (x a b p : ℝ) (hx : x ≠ 0) :
    p*(x*a)*(x*b)/(x^2)=p*a*b := by field_simp

theorem projectionSplit (a b c d : ℝ) :
    (a*b)*(b*c)*(c*d) = a*d*(b^2*c^2) := by ring

theorem rankOneComposition (s : Finset ι) (a b : ℝ) (z : ι → ℝ)
    (h : ∑ i ∈ s, (z i)^2=1) :
    (∑ i ∈ s, (a*z i)*(z i*b))=a*b := by
  calc
    _ = ∑ i ∈ s, a*b*(z i)^2 := sum_congr rfl fun _ _ => by ring
    _ = _ := by rw [← mul_sum, h, mul_one]

theorem listPosterior (s : Finset ι) (p : ι → ℝ) (n b : ℝ)
    (hn : 0 < n) (hb : 0 ≤ b) (hs : (s.card:ℝ) ≤ n)
    (h : ∀ i ∈ s, p i ≤ b/n) : ∑ i ∈ s, p i ≤ b := by
  apply (listTail s p (b/n) h).trans
  apply (mul_le_mul_of_nonneg_right hs (show 0 ≤ b/n by positivity)).trans_eq
  field_simp

theorem twoCopyScore (n q : ℝ) (hn : 0 < n) (hq : 0 < q) :
    Real.log (q/(1/n^2))=2*Real.log n + Real.log q := by
  rw [Real.log_div hq.ne' (by positivity), Real.log_div one_ne_zero (by positivity),
    Real.log_one, Real.log_pow]
  norm_num
  ring

theorem sparseFailure (k s a b : ℝ) (hk : k ≠ 0) :
    s*k*((a/k)^2/2+(a/k)*(b/k))=s*(a^2/2+a*b)/k := by field_simp


theorem sumExpectedDeficit (s : Finset ι) (d : ι → ℝ) (a b : ℝ)
    (h : ∀ i ∈ s, d i ≤ a+b) :
    ∑ i ∈ s, d i ≤ s.card*a+s.card*b := by
  rw [← mul_add]
  exact listTail s d (a+b) h

theorem trueProductScore (s : Finset ι) (p x y : ι → ℝ)
    (hp : ∀ i ∈ s, p i ≠ 0) (hx : ∀ i ∈ s, x i ≠ 0)
    (hy : ∀ i ∈ s, y i ≠ 0) :
    Real.log (∏ i ∈ s, p i) - Real.log (∏ i ∈ s, x i) - Real.log (∏ i ∈ s, y i) =
    ∑ i ∈ s, (Real.log (p i) - Real.log (x i) - Real.log (y i)) := by
  rw [Real.log_prod hp, Real.log_prod hx, Real.log_prod hy,
    sum_sub_distrib, sum_sub_distrib]

-- Four-dimensional edge realization. The four color differences identify a common mark.
theorem overlapEntry (x e : ℝ) (hx : 0 ≤ x) :
    (Real.sqrt x+e)*(Real.sqrt x+e) = x+2*e*Real.sqrt x+e^2 := by
  nlinarith [Real.mul_self_sqrt hx]

theorem overlapOff (x y e : ℝ) (h : x*y=0) :
    (Real.sqrt x+e)*(Real.sqrt y+e) = e*(Real.sqrt x+Real.sqrt y)+e^2 := by
  rcases mul_eq_zero.mp h with hx | hy
  · rw [hx, Real.sqrt_zero]
    ring
  · rw [hy, Real.sqrt_zero]
    ring

theorem smoothSum (s : Finset ι) (x y : ι → ℝ) (e : ℝ) :
    (∑ i ∈ s, (x i+e)*(y i+e)) =
     (∑ i ∈ s, x i*y i)+e*((∑ i ∈ s, x i)+(∑ i ∈ s, y i))+(s.card:ℝ)*e^2 := by
  have h (i : ι) : (x i+e)*(y i+e)=x i*y i+e*(x i+y i)+e^2 := by ring
  simp_rw [h]
  rw [sum_add_distrib, sum_add_distrib, ← mul_sum, sum_add_distrib, sum_const, nsmul_eq_mul]

theorem sqrtRow (s : Finset ι) (m : ι → ℝ) (hm : ∀ i ∈ s, 0 ≤ m i)
    (hn : ∑ i ∈ s, m i=1) :
    (∑ i ∈ s, Real.sqrt (m i))^2 ≤ (s.card : ℝ) := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) (fun i => Real.sqrt (m i))
  have k : ∑ i ∈ s, (Real.sqrt (m i))^2=1 :=
    (sum_congr rfl fun i hi => Real.sq_sqrt (hm i hi)).trans hn
  rw [k] at h
  simpa using h

theorem smoothRowBound (x e : ℝ) (he : 0 ≤ e) (he' : e ≤ 1) (hx : 0 ≤ x)
    (hu : x ≤ 1) : (x+2*e+e^2)^2 ≤ x^2+15*e := by
  have h : 0 ≤ x+2*e+e^2 := by positivity
  have w : x+2*e+e^2 ≤ x+3*e := by nlinarith
  nlinarith [mul_self_le_mul_self h w, mul_le_mul_of_nonneg_right hu he]

theorem perturbation (a b d : ℝ) (ha : 1 ≤ a) (hb : 0 ≤ b)
    (h : a ≤ 1+d) : b-b/a ≤ b*d := by
  have w : 0 ≤ d := by linarith
  have j : b/a*(a-1) = b-b/a := by field_simp
  rw [← j]
  have ha' : 0 < a := by linarith
  have k : b/a ≤ b := by apply (div_le_iff₀ ha').mpr; nlinarith
  exact mul_le_mul k (by linarith) (by linarith) hb

theorem pairDomination (e c d f p : ℝ)
    (hp : 0 ≤ p) (h : c ≤ 2*d+4*e) (hf : f=e+p*d) :
    p/2*c+(1-2*p)*e ≤ f := by
  nlinarith [mul_le_mul_of_nonneg_left h hp]

theorem flipEigen (q : ℝ) (hq : 0 ≤ q) (hu : q ≤ 1/2) :
    2*q ≤ 1-(1-2*q)^2 := by nlinarith

theorem highColor (rho p a b : ℝ) (hp : 0 ≤ p) (hu : p ≤ 1)
    (ha : |a| ≤ rho) (hb : |b| ≤ 1) :
    |(1-p)*a+p*b| ≤ (1-p)*rho+p := by
  apply (abs_add_le _ _).trans
  rw [abs_mul, abs_mul, abs_of_nonneg (show 0 ≤ 1-p by linarith), abs_of_nonneg hp]
  nlinarith [mul_le_mul_of_nonneg_left ha (show 0 ≤ 1-p by linarith),
    mul_le_mul_of_nonneg_left hb hp]

theorem smallGap (p m n : ℝ) (hp : 0 ≤ p)
    (h : n ≤ m) : m-p*n ≥ (1-p)*m := by
  nlinarith [mul_le_mul_of_nonneg_left h hp]

theorem sheetCount (n : ℝ) : (11*n)^2*11^2 = 11^4*n^2 := by ring

theorem fullSheetLimit (n p : ℝ) (hn : 0 < n) (hp : 0 < p) :
    Real.log ((11^4*n^2)*p) = 4*Real.log 11 + 2*Real.log n + Real.log p := by
  rw [Real.log_mul (by positivity) hp.ne', Real.log_mul (by positivity) (by positivity),
      Real.log_pow, Real.log_pow]
  norm_num

theorem allChannels (k r a : ℝ) :
    (2*((8*k)*(32*k)))*(2*r*a) = 4*((8*k)*(32*k))*r*a := by ring

theorem deficitLine (p q x y : ℝ) (hp : 0 ≤ p)
    (h : y ≤ x) : p*y-q*x ≤ (p-q)*x := by nlinarith

-- Missing intervals, changing the set of public walls, and products.
def four (a b c d : ℝ) : ℝ := a-b-c+d

def dtc (s : Finset ι) (x : ℝ) (y : ι → ℝ) : ℝ :=
  ((s.card:ℝ)-1)*x-∑ i ∈ s, y i

theorem densityDifference (xy x y r xy0 x0 y0 r0 : ℝ) :
    four (xy-xy0) (x-x0) (y-y0) (r-r0) =
    four xy x y r - four xy0 x0 y0 r0 := by unfold four; ring

theorem deficitDefinition (s : Finset ι) (a b : ℝ) (y : ι → ℝ) :
    (∑ i ∈ s, (a-y i))-(a-b)=dtc s a y+b := by
  unfold dtc
  rw [sum_sub_distrib, sum_const, nsmul_eq_mul]
  ring

theorem dtcLinearity (s : Finset ι) (a b c d : ℝ) (x y z t : ι → ℝ) :
    four (dtc s a x) (dtc s b y) (dtc s c z) (dtc s d t) =
    dtc s (four a b c d) (fun i => four (x i) (y i) (z i) (t i)) := by
  unfold four dtc
  rw [sum_add_distrib, sum_sub_distrib, sum_sub_distrib]
  ring

theorem commonSubtraction (s : Finset ι) (w u : ℝ) (v : ι → ℝ) :
    dtc s (w-u) (fun i => v i-u) = dtc s w v + u := by
  unfold dtc
  rw [sum_sub_distrib, sum_const, nsmul_eq_mul]
  ring

theorem fourConditionFormula (s : Finset ι) (a b c d w u : ℝ)
    (x y z t v : ι → ℝ) (h : four a b c d=w-u)
    (g : ∀ i ∈ s, four (x i) (y i) (z i) (t i)=v i-u) :
    four (dtc s a x) (dtc s b y) (dtc s c z) (dtc s d t) =
    ((s.card:ℝ)-1)*w - (∑ i ∈ s, v i) + u := by
  rw [dtcLinearity, h]
  have hs : (∑ i ∈ s, four (x i) (y i) (z i) (t i)) = ∑ i ∈ s, (v i-u) :=
    sum_congr rfl g
  have k := commonSubtraction s w u v
  unfold dtc at *
  rw [hs]
  exact k

theorem fourConditionRemainder (a b c d w m h u : ℝ)
    (e : four a b c d = (m-1)*w-h+u) :
    |a-(m-1)*w| ≤ |b|+|c|+|d|+|h|+|u| := by
  unfold four at e
  rw [show a-(m-1)*w=b+c-d-h+u by linarith]
  have hu := abs_add_le (b+c-d-h) u
  linarith [abs_sub (b+c-d) h, abs_sub (b+c) d, abs_add_le b c]

theorem countCycles (v l d : ℝ) (hv : v ≠ 0) (hl : l ≠ 0) :
    (6*(v/l)*d)/v=6*d/l := by field_simp

theorem tensorHeatRank (a b : ℝ) : 1/(a*b)=(1/a)*(1/b) := by simp [mul_comm]

theorem heatMoment (s : Finset ι) (p : ι → ℝ) (x : ℝ) (hn : ∑ i ∈ s, p i=1)
    (hx : x*(∑ i ∈ s, (p i)^2)=1) :
    x*(∑ i ∈ s, p i*(x*p i-1)^2)=x^3*(∑ i ∈ s, (p i)^3)-x := by
  have u (i : ι) : p i*(x*p i-1)^2=x^2*(p i)^3-2*x*(p i)^2+p i := by ring
  simp_rw [u]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hn]
  linear_combination -2*x*hx

theorem rotorShortStep (k n : ℝ) (hn : 0 < n) (hk : 0 < k) :
    (1/(2*n))^2/(2*(2/k))=k/(16*n^2) := by field_simp; ring

end ShadowRow217

#print axioms ShadowRow217.bitRow
#print axioms ShadowRow217.bitMin
#print axioms ShadowRow217.bitMax
#print axioms ShadowRow217.bitConditional
#print axioms ShadowRow217.reversibility
#print axioms ShadowRow217.binaryComposition
#print axioms ShadowRow217.binaryCompositionSameSite
#print axioms ShadowRow217.kernelProduct
#print axioms ShadowRow217.refreshStationary
#print axioms ShadowRow217.verticalEigen
#print axioms ShadowRow217.meanZeroMode
#print axioms ShadowRow217.productTrace
#print axioms ShadowRow217.productSpectrum
#print axioms ShadowRow217.cycleGap
#print axioms ShadowRow217.traceFlat
#print axioms ShadowRow217.minAtom
#print axioms ShadowRow217.loopDensity
#print axioms ShadowRow217.loopLower
#print axioms ShadowRow217.loopUpper
#print axioms ShadowRow217.twoGaps
#print axioms ShadowRow217.densityPushforward
#print axioms ShadowRow217.trueRatio
#print axioms ShadowRow217.bernoulliVariance
#print axioms ShadowRow217.decoderThreshold
#print axioms ShadowRow217.scoreSum
#print axioms ShadowRow217.detectorMargin
#print axioms ShadowRow217.exponentialTest
#print axioms ShadowRow217.logPacket
#print axioms ShadowRow217.packetUnion
#print axioms ShadowRow217.spacingError
#print axioms ShadowRow217.carryStep
#print axioms ShadowRow217.carrySum
#print axioms ShadowRow217.scoreRatio
#print axioms ShadowRow217.scoreBounds
#print axioms ShadowRow217.outsideLogBand
#print axioms ShadowRow217.zeroReference
#print axioms ShadowRow217.badBandTotal
#print axioms ShadowRow217.marginalTV
#print axioms ShadowRow217.removeBad
#print axioms ShadowRow217.listTail
#print axioms ShadowRow217.finiteWallTail
#print axioms ShadowRow217.densityMass
#print axioms ShadowRow217.matchedScore
#print axioms ShadowRow217.independentScore
#print axioms ShadowRow217.offsetScore
#print axioms ShadowRow217.translatedRow
#print axioms ShadowRow217.translatedColumn
#print axioms ShadowRow217.deckDiagonal
#print axioms ShadowRow217.deckMarginal
#print axioms ShadowRow217.deckCollision
#print axioms ShadowRow217.uniformMatch
#print axioms ShadowRow217.nearlyCertain
#print axioms ShadowRow217.conditionalCollision
#print axioms ShadowRow217.concentrationMarkov
#print axioms ShadowRow217.complexProduct
#print axioms ShadowRow217.rotateMode
#print axioms ShadowRow217.finiteVariance
#print axioms ShadowRow217.finiteJensen
#print axioms ShadowRow217.coefficientJensen
#print axioms ShadowRow217.squaredCoefficient
#print axioms ShadowRow217.finiteParseval
#print axioms ShadowRow217.unitCircleLoss
#print axioms ShadowRow217.twoAtomLoss
#print axioms ShadowRow217.stepLoss
#print axioms ShadowRow217.averagedStep
#print axioms ShadowRow217.gapRefinement
#print axioms ShadowRow217.productBound
#print axioms ShadowRow217.spectralProduct
#print axioms ShadowRow217.frequencyTail
#print axioms ShadowRow217.integratedSpectralTail
#print axioms ShadowRow217.scaledTime
#print axioms ShadowRow217.largeTime
#print axioms ShadowRow217.unwrappedSquare
#print axioms ShadowRow217.multipleJump
#print axioms ShadowRow217.squaredErrorTail
#print axioms ShadowRow217.referenceProb
#print axioms ShadowRow217.phaseVariance
#print axioms ShadowRow217.telescopingPair
#print axioms ShadowRow217.telescopingUpper
#print axioms ShadowRow217.leadingError
#print axioms ShadowRow217.limitingExponent
#print axioms ShadowRow217.windingWeight
#print axioms ShadowRow217.electricWeight
#print axioms ShadowRow217.threeColors
#print axioms ShadowRow217.conformalDifference
#print axioms ShadowRow217.criticalRatio
#print axioms ShadowRow217.twoModeSlope
#print axioms ShadowRow217.physicalScale
#print axioms ShadowRow217.pairedRow
#print axioms ShadowRow217.markedTranspose
#print axioms ShadowRow217.reflectionGram
#print axioms ShadowRow217.sameNoiseGap
#print axioms ShadowRow217.copyVariance
#print axioms ShadowRow217.comparisonWord
#print axioms ShadowRow217.commonEnergy
#print axioms ShadowRow217.splitEnergy
#print axioms ShadowRow217.twoEnergies
#print axioms ShadowRow217.wordScale
#print axioms ShadowRow217.excitedTrace
#print axioms ShadowRow217.manyLines
#print axioms ShadowRow217.closedVariation
#print axioms ShadowRow217.traceDefect
#print axioms ShadowRow217.squareLineWeight
#print axioms ShadowRow217.markedDoubleMass
#print axioms ShadowRow217.projectionSplit
#print axioms ShadowRow217.rankOneComposition
#print axioms ShadowRow217.listPosterior
#print axioms ShadowRow217.twoCopyScore
#print axioms ShadowRow217.sparseFailure
#print axioms ShadowRow217.sumExpectedDeficit
#print axioms ShadowRow217.trueProductScore
#print axioms ShadowRow217.overlapEntry
#print axioms ShadowRow217.overlapOff
#print axioms ShadowRow217.smoothSum
#print axioms ShadowRow217.sqrtRow
#print axioms ShadowRow217.smoothRowBound
#print axioms ShadowRow217.perturbation
#print axioms ShadowRow217.pairDomination
#print axioms ShadowRow217.flipEigen
#print axioms ShadowRow217.highColor
#print axioms ShadowRow217.smallGap
#print axioms ShadowRow217.sheetCount
#print axioms ShadowRow217.fullSheetLimit
#print axioms ShadowRow217.allChannels
#print axioms ShadowRow217.deficitLine
#print axioms ShadowRow217.densityDifference
#print axioms ShadowRow217.deficitDefinition
#print axioms ShadowRow217.dtcLinearity
#print axioms ShadowRow217.commonSubtraction
#print axioms ShadowRow217.fourConditionFormula
#print axioms ShadowRow217.fourConditionRemainder
#print axioms ShadowRow217.countCycles
#print axioms ShadowRow217.tensorHeatRank
#print axioms ShadowRow217.heatMoment
#print axioms ShadowRow217.rotorShortStep
