import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Arithmetic for the real spectral projection, local convolution and seam tests.
   Kernel, Fourier and gauge arguments are in the accompanying text. -/
namespace Filter188
open Finset

theorem collision (p q : ℝ) (h : p^2 ≤ q) (h' : q ≤ p) :
    1-p ≤ 1-q ∧ 1-q ≤ 2*(1-p) := by
  constructor <;> nlinarith [sq_nonneg (1-p)]

theorem missPair (a b x : ℝ) (ha : a ≤ x) (hb : b ≤ x) : a+b ≤ 2*x := by
  linarith

theorem twoSources (q c k b : ℝ) (a : q-c ≤ k) (h : b ≤ q) :
    b ≤ c+k := by linarith

theorem electricVolume (L t b : ℝ) (h : 0 < L) :
    (3*L^3)*(t*b/L^2)^2 = 3*t^2*b^2/L := by
  field_simp

theorem tangentCost (d r e y : ℝ) (hd : 0 ≤ d) (hr : 1 ≤ r)
    (he : r-1 ≤ e) (hy : y ≤ r*(1-d)) : d ≤ 1-y+e := by
  nlinarith [mul_le_mul_of_nonneg_right hr hd]

theorem leftLoss (r : ℝ) : r-r^2 ≤ 1-r := by
  nlinarith [sq_nonneg (1-r)]

theorem stepFee (r d a : ℝ) (ha : 0 ≤ a) (hr : r ≤ 1)
    (h : d ≤ r-r^2+a*r) : d ≤ 1-r+a := by
  nlinarith [leftLoss r, mul_le_mul_of_nonneg_left hr ha]

theorem spectralFee (h d w t : ℝ) (hd : 0 ≤ d)
    (ht : 1/2 ≤ t) (h' : h*w/2 ≤ d) : h*w/4 ≤ t*d := by
  nlinarith [mul_le_mul_of_nonneg_right ht hd]

theorem telescoping {ι : Type} (s : Finset ι) (a b d : ι → ℝ) (r h : ℝ)
    (hh : ∀ i ∈ s, h*d i ≤ a i-b i + r) :
    h*∑ i ∈ s, d i ≤ (∑ i ∈ s, a i)-(∑ i ∈ s, b i)+s.card*r := by
  rw [mul_sum]
  have step := sum_le_sum hh
  simpa only [sum_add_distrib, sum_sub_distrib, sum_const, nsmul_eq_mul] using step

theorem spectralAverage (H L a b w : ℝ) (hH : 0 < H) (hL : 0 < L)
    (h : H*w/(4*L) ≤ a+b) : w ≤ 4*L*(a+b)/H := by
  have ht := (div_le_iff₀ (by positivity : 0 < 4*L)).mp h
  apply (le_div_iff₀ hH).mpr
  nlinarith

theorem oneHalf (L k m : ℝ) (hk : 2*k=L) (hm : 8*m=L) :
    k-m=3*m ∧ k-2*m=2*m := by constructor <;> linarith

theorem slideRight (L j : ℝ) (lo : L/8 ≤ j) (hi : j ≤ L/4) :
    L/8 ≤ L/2-L/8-j ∧ L/2-L/8-j ≤ L/4 := by constructor <;> linarith

theorem slideChange (m j : ℝ) : 3*m-(3*m-j)=j := by ring

theorem sumSlide {ι : Type} (s : Finset ι) (a b : ι → ℝ) (w : ℝ)
    (h : ∀ i ∈ s, w^2 ≤ a i+b i) :
    (s.card:ℝ)*w^2 ≤ (∑ i ∈ s, a i)+(∑ i ∈ s, b i) := by
  have ht := sum_le_sum h
  simpa only [sum_const, nsmul_eq_mul, sum_add_distrib] using ht

theorem squareSlide (a b u : ℝ) (hu : 0 ≤ u) (h : u ≤ a+b) :
    u^2 ≤ 2*a^2+2*b^2 := by
  nlinarith [pow_le_pow_left₀ hu h 2, sq_nonneg (a-b)]

theorem moveSum (M E n T : ℝ) (hn : 0 < n)
    (h : n*M ≤ 2*(E+T)) : M ≤ 2*(E+T)/n :=
  (le_div_iff₀ hn).mpr (by nlinarith)

theorem discardCount (m b e : ℝ) (he : 0 < e) (h : m*e^2 ≤ b) :
    m ≤ b/e^2 := (le_div_iff₀ (by positivity)).mpr h

theorem averageError {ι : Type} (s : Finset ι) (p e : ι → ℝ) (a : ℝ)
    (hb : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, e i ≤ a) :
    ∑ i ∈ s, p i*e i ≤ a * ∑ i ∈ s, p i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by nlinarith [mul_le_mul_of_nonneg_left (h i hi) (hb i hi)]

theorem restrictedKernel (w x : ℝ) (hw : 0 ≤ w) (hx : w ≤ x) : w^2 ≤ w*x := by
  nlinarith [mul_le_mul_of_nonneg_left hx hw]

theorem crossCost (x y : ℝ) : 2*x*y ≤ x^2+y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem shortLow (D H e : ℝ) (hH : 0 < H) (h : D/H ≤ e) : D ≤ e*H :=
  (div_le_iff₀ hH).mp h

theorem slowLoss (h e y : ℝ) (he : 0 ≤ e) (hy : y ≤ h*e)
    (h' : h*e ≤ Real.sqrt e) : y^2 ≤ e ∨ y < 0 := by
  rcases le_or_gt 0 y with a|a
  · left
    have hs := pow_le_pow_left₀ a (le_trans hy h') 2
    rwa [Real.sq_sqrt he] at hs
  · exact Or.inr a

theorem splitSides (a b c : ℝ) (ha : 0 ≤ a) (hb : a ≤ b)
    (hc : b ≤ c) : a^2 ≤ c^2 :=
  pow_le_pow_left₀ ha (le_trans hb hc) 2

theorem bestCoeff (u z w : ℝ) :
    (u-z)^2 + 2*(u-z)*(z-w)+(z-w)^2=(u-w)^2 := by ring

theorem projectSquared {ι : Type} (s : Finset ι) (a b : ι → ℝ) (z w : ℝ)
    (h : ∑ i ∈ s, (a i-z*b i)*b i=0) :
    (∑ i ∈ s, (a i-z*b i)^2) + (z-w)^2*∑ i ∈ s, b i^2 =
          ∑ i ∈ s, (a i-w*b i)^2 := by
  have he : ∀ i ∈ s, (a i-w*b i)^2 =
      (a i-z*b i)^2+(z-w)^2*b i^2+2*(z-w)*((a i-z*b i)*b i) :=
    fun i _ => by ring
  rw [sum_congr rfl he, sum_add_distrib, sum_add_distrib, ← mul_sum,
    ← mul_sum, h, mul_zero, add_zero]

theorem conditionalCenter {ι : Type} (s : Finset ι) (p f : ι → ℝ) (m : ℝ)
    (h : ∑ i ∈ s, p i=1) (hm : ∑ i ∈ s, p i*f i=m) :
    ∑ i ∈ s, p i*(f i-m)=0 := by
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, hm, h, one_mul, sub_self]

theorem covariance {ι : Type} (s : Finset ι) (p f g : ι → ℝ) (a b : ℝ)
    (h : ∑ i ∈ s, p i=1) (hf : ∑ i ∈ s, p i*f i=a)
    (hg : ∑ i ∈ s, p i*g i=b) :
    ∑ i ∈ s, p i*((f i-a)*(g i-b))=
       (∑ i ∈ s, p i*(f i*g i))-a*b := by
  have ht : ∀ i ∈ s, p i*((f i-a)*(g i-b)) =
      p i*(f i*g i)-(p i*f i)*b-(p i*g i)*a+p i*(a*b) :=
    fun i _ => by ring
  rw [sum_congr rfl ht]
  simp only [sum_add_distrib, sum_sub_distrib, ← sum_mul, hf, hg, h]
  ring

theorem covarianceFee {ι : Type} (s : Finset ι) (p f g : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    2 * ∑ i ∈ s, p i*(f i*g i) ≤
        ∑ i ∈ s, p i*(f i^2+g i^2) := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    rw [← mul_assoc, mul_comm 2, mul_assoc]
    exact mul_le_mul_of_nonneg_left (by nlinarith [crossCost (f i) (g i)]) (hp i hi)

theorem starScale (V a b : ℝ) (hv : 0 < V) :
    V*((a-b)/Real.sqrt V)^2 = (a-b)^2 := by
  rw [div_pow, Real.sq_sqrt hv.le]
  field_simp

theorem cutCosts (x y : ℝ) :
    x^2 ≤ 2*x*y+(x-y)^2 := by nlinarith [sq_nonneg y]

theorem powersOfTwo : (1:ℕ)+2+4+8=15 ∧ (2:ℕ)^4=16 := by norm_num

theorem productError (a b c d : ℝ) :
    a*b-c*d=(a-c)*b+c*(b-d) := by ring

theorem dyadicPower (x : ℝ) : (((x^2)^2)^2)^2=x^16 := by ring

theorem dyadicCost (x : ℝ) :
    2*(2*(2*x+x)+x)+x=15*x := by ring

theorem cropCost (x y z e : ℝ) (hx : 0 ≤ x) (hy : y ≤ x+z+e)
    (hz : 0 ≤ z) : max (y-e) 0 ≤ x+z := by
  exact max_le (by linarith) (by linarith)

theorem trimLower (x y a b : ℝ) (h : x ≤ y+a) :
    max (x-a-b) 0 ≤ max (y-b) 0 :=
  max_le_max (by linarith) le_rfl

theorem removedMass (v b : ℝ) : max (v-b) 0+min v b=v := by
  rcases le_total v b with h|h
  · rw [min_eq_left h, max_eq_right (by linarith : v-b ≤ 0)]
    ring
  · rw [min_eq_right h, max_eq_left (by linarith : 0 ≤ v-b)]
    ring

theorem budgetCrop (x l : ℝ) (hl : 0 ≤ l) :
    max (x-l) 0 ≤ max x 0 := max_le_max (by linarith) le_rfl

theorem bayesUpper {ι : Type} (s : Finset ι) (a : ι → ℝ) (m : ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hm : ∀ i ∈ s, a i ≤ m) :
    ∑ i ∈ s, a i^2 ≤ m * ∑ i ∈ s, a i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by nlinarith [ha i hi, hm i hi]

theorem bayesCompare (x m s : ℝ) (hx : 0 < x)
    (hl : m^2 ≤ s) (hu : s ≤ m*x) :
    x-m ≤ x-s/x ∧ x-s/x ≤ 2*(x-m) := by
  have h : s/x ≤ m := (div_le_iff₀ hx).mpr hu
  have h' : 2*m-x ≤ s/x :=
    (le_div_iff₀ hx).mpr (by nlinarith [sq_nonneg (m-x)])
  constructor <;> linarith

theorem positiveTest (q b a u c : ℝ) (hc : 0 < c)
    (h : b ≤ c*q+a) (h' : q ≤ u) :
    (b-a)/c ≤ u :=
  (div_le_iff₀ hc).mpr (by nlinarith [mul_le_mul_of_nonneg_left h' hc.le])

theorem finiteWindow (s d n e : ℝ) (hn : 0 ≤ n) (he : s ≤ d+e) :
    n*s ≤ n*d+n*e := by nlinarith [mul_le_mul_of_nonneg_left he hn]

theorem compactScaling (R G n : ℝ) (hG : 0 < G) (hn : 0 < n) :
    R*n/G=R/(G/n) := by field_simp

theorem halfPeriod (n a : ℝ) (hn : n > 0) (ha : 0 < a) :
    (1/(n*a))^2=1/(n^2*a^2) := by field_simp

theorem rowMass {ι : Type} (s : Finset ι) (p e : ι → ℝ) (X : ℝ)
    (h : ∀ i ∈ s, 1 ≤ X*p i) (he : ∀ i ∈ s, 0 ≤ e i) :
    ∑ i ∈ s, e i ≤ X*∑ i ∈ s, p i*e i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    nlinarith [mul_le_mul_of_nonneg_right (h i hi) (he i hi)]

theorem rowSquares {ι : Type} (s : Finset ι) (e : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ e i) (he : ∀ i ∈ s, e i ≤ 1) :
    ∑ i ∈ s, e i^2 ≤ ∑ i ∈ s, e i :=
  sum_le_sum fun i hi => by nlinarith [h i hi, he i hi]

theorem signedCost {ι : Type} (s : Finset ι) (a b : ι → ℝ) (K : ℝ)
    (h : ∑ i ∈ s, a i^2 ≤ K) :
    (∑ i ∈ s, a i*b i)^2 ≤ K*∑ i ∈ s, b i^2 := by
  refine le_trans (sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (f := fun i => a i^2) (g := fun i => b i^2)
    (fun _ _ => sq_nonneg _) (fun _ _ => sq_nonneg _) ?_) ?_
  · exact fun i _ => by rw [mul_pow]
  · exact mul_le_mul_of_nonneg_right h (sum_nonneg fun i _ => sq_nonneg _)

theorem signMiss (a e r : ℝ) (ha : 0 ≤ a) (he : 1-2*e ≤ r) :
    a ≤ a*r+2*a*e := by
  nlinarith [mul_le_mul_of_nonneg_left he ha]

theorem pressureMagnitude (x y b : ℝ) (h : x-y ≤ b) (hy : 0 ≤ y) :
    x ≤ b+y+y := by linarith

theorem oneStepOdd (u v e f a h : ℝ)
    (loss : v ≤ (1+a)*u-h*f/4) (low : u-f ≤ e) (hh : 0 ≤ h) :
    v ≤ (1+a-h/4)*u+h*e/4 := by
  nlinarith [mul_le_mul_of_nonneg_left low hh]

theorem absorbCost (a h x y e : ℝ) (ha : 8*a ≤ h) (hx : 0 ≤ x)
    (hstep : y ≤ (1+a-h/4)*x+h*e) :
    y ≤ (1-h/8)*x+h*e := by
  nlinarith [mul_le_mul_of_nonneg_right ha hx]

theorem inhomogeneous (a x y e : ℝ) (h : y ≤ (1-a)*x+8*a*e) :
    y-8*e ≤ (1-a)*(x-8*e) := by nlinarith

theorem iterateOdd (x : ℕ → ℝ) (a e : ℝ) (ha : a ≤ 1)
    (h : ∀ k, x (k+1) ≤ (1-a)*x k+8*a*e) (n : ℕ) :
    x n-8*e ≤ (1-a)^n*(x 0-8*e) := by
  induction n with
  | zero => simp
  | succ k ih =>
    refine le_trans (inhomogeneous a _ _ e (h k)) ?_
    rw [pow_succ, mul_comm ((1-a)^k), mul_assoc]
    exact mul_le_mul_of_nonneg_left ih (sub_nonneg.mpr ha)

theorem iterateBound (x : ℕ → ℝ) (a e : ℝ) (ha : a ≤ 1)
    (he : 0 ≤ e) (h : ∀ k, x (k+1) ≤ (1-a)*x k+8*a*e) (n : ℕ) :
    x n ≤ (1-a)^n*x 0+8*e := by
  nlinarith [iterateOdd x a e ha h n, mul_nonneg (pow_nonneg (sub_nonneg.mpr ha) n) he]

theorem sixFactors (u v k : ℝ) (hu : 0 ≤ u) (h : u^2 ≤ v) (hk : u ≤ k) :
    u^7 ≤ k*v^3 := by
  calc
    u^7 = u*(u^2)^3 := by ring
    _ ≤ k*v^3 := mul_le_mul hk (pow_le_pow_left₀ (sq_nonneg _) h 3)
      (by positivity) (le_trans hu hk)

theorem exponentLedger : (3:ℚ)*(3/4)=9/4 ∧ (2:ℚ) < 9/4 := by norm_num

theorem higherMoment {ι : Type} (s : Finset ι) (a b : ι → ℝ) (C : ℝ)
    (h : ∀ i ∈ s, b i ≤ C) :
    ∑ i ∈ s, a i^2*b i ≤ C*∑ i ∈ s, a i^2 := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    nlinarith [mul_le_mul_of_nonneg_right (h i hi) (sq_nonneg (a i))]

theorem seamProduct (a b : ℝ) : (a-b)*a^7=a^8-b*a^7 := by ring

theorem projectedSeam (c u g : ℝ) (h : 2*u=1-g) :
    g*c-c= -2*u*c := by nlinarith [congrArg (fun x : ℝ => x*c) h]

theorem summedSeam (d r q s : ℝ) (a : d-r ≤ q) (b : r ≤ s) :
    d ≤ q+s := by linarith

theorem seamWindow (b x R d : ℝ) (hr : 0 ≤ R)
    (ha : x ≤ R*b) (hb : b ≤ d) : x ≤ R*d :=
  le_trans ha (mul_le_mul_of_nonneg_left hb hr)

theorem geometricCost (r z w L : ℝ) (h : 0 < L)
    (a : w ≤ r*z/L) : w*L ≤ r*z := (le_div_iff₀ h).mp a

theorem missingRecords (p q a b h r x : ℝ)
    (hp : p ≤ a+h+r) (hq : b ≤ q) (hb : a-b ≤ x) :
    p-q ≤ h+r+x := by linarith

theorem positivePart (u v t a : ℝ)
    (hmass : u-v=1-t) (ht : t ≤ 1) (ha : u ≤ a) :
    u+v ≤ 2*a := by linarith

theorem listLength (a b : ℝ) (ha : 0 < a) (hb : a*b ≤ 1) :
    b ≤ 1/a := (le_div_iff₀ ha).mpr (by nlinarith)

theorem returnedList (d p e : ℝ) (h : 1-d ≤ p+e) :
    1-p ≤ d+e := by linarith

theorem bitAdvantage (x y t u v : ℝ)
    (h : (1-x)-(t-y) ≤ u) (he : v ≥ x+t-y) :
    1-u ≤ v := by linarith

theorem tubePenalty (c u e a b : ℝ)
    (h : 1-u ≤ a+b) (h' : a+b ≤ c+2*e) :
    1-u-2*e ≤ c := by linarith

theorem normalizeMixture (r t e : ℝ) (hr : 0 ≤ r)
    (ht : 0 ≤ t) (h : t ≤ 1) (a : 1-e ≤ r) :
    (1-e)/2 ≤ r/(1+t) := by
  have hu : r/2 ≤ r/(1+t) := by
    apply (le_div_iff₀ (by positivity : 0 < 1+t)).mpr
    nlinarith [mul_le_mul_of_nonneg_left h hr]
  linarith

theorem varianceTail (h : ℝ) : (h/2)^2/(2*16)=h^2/128 := by ring

theorem residuePair (p u v w : ℤ) :
    u+p*v+p^2*w=u+p*(v+p*w) := by ring

theorem noiseLoss (q e : ℝ) (h : q ≤ 2*e) (h' : e ≤ 1/12) : q ≤ 1/6 := by linarith

theorem falseDomination (r a t : ℝ) (h : a < t*r) : ¬t*r ≤ 1-1+a := by linarith

theorem auxiliaryHigh (x : ℝ) (h : x^2=1/2) : 8*x^2=4 := by linarith

theorem colorRatio : (2:ℚ)^6/3^3=64/27 := by norm_num

theorem conformal (z : ℝ) : (1+3*z)*(1+3*z^3)-(1+3*z^2)^2=3*z*(1-z)^2 := by ring

end Filter188

#print axioms Filter188.collision
#print axioms Filter188.missPair
#print axioms Filter188.twoSources
#print axioms Filter188.electricVolume
#print axioms Filter188.tangentCost
#print axioms Filter188.leftLoss
#print axioms Filter188.stepFee
#print axioms Filter188.spectralFee
#print axioms Filter188.telescoping
#print axioms Filter188.spectralAverage
#print axioms Filter188.oneHalf
#print axioms Filter188.slideRight
#print axioms Filter188.slideChange
#print axioms Filter188.sumSlide
#print axioms Filter188.squareSlide
#print axioms Filter188.moveSum
#print axioms Filter188.discardCount
#print axioms Filter188.averageError
#print axioms Filter188.restrictedKernel
#print axioms Filter188.crossCost
#print axioms Filter188.shortLow
#print axioms Filter188.slowLoss
#print axioms Filter188.splitSides
#print axioms Filter188.bestCoeff
#print axioms Filter188.projectSquared
#print axioms Filter188.conditionalCenter
#print axioms Filter188.covariance
#print axioms Filter188.covarianceFee
#print axioms Filter188.starScale
#print axioms Filter188.cutCosts
#print axioms Filter188.powersOfTwo
#print axioms Filter188.productError
#print axioms Filter188.dyadicPower
#print axioms Filter188.dyadicCost
#print axioms Filter188.cropCost
#print axioms Filter188.trimLower
#print axioms Filter188.removedMass
#print axioms Filter188.budgetCrop
#print axioms Filter188.bayesUpper
#print axioms Filter188.bayesCompare
#print axioms Filter188.positiveTest
#print axioms Filter188.finiteWindow
#print axioms Filter188.compactScaling
#print axioms Filter188.halfPeriod
#print axioms Filter188.rowMass
#print axioms Filter188.rowSquares
#print axioms Filter188.signedCost
#print axioms Filter188.signMiss
#print axioms Filter188.pressureMagnitude
#print axioms Filter188.oneStepOdd
#print axioms Filter188.absorbCost
#print axioms Filter188.inhomogeneous
#print axioms Filter188.iterateOdd
#print axioms Filter188.iterateBound
#print axioms Filter188.sixFactors
#print axioms Filter188.exponentLedger
#print axioms Filter188.higherMoment
#print axioms Filter188.seamProduct
#print axioms Filter188.projectedSeam
#print axioms Filter188.summedSeam
#print axioms Filter188.seamWindow
#print axioms Filter188.geometricCost
#print axioms Filter188.missingRecords
#print axioms Filter188.positivePart
#print axioms Filter188.listLength
#print axioms Filter188.returnedList
#print axioms Filter188.bitAdvantage
#print axioms Filter188.tubePenalty
#print axioms Filter188.normalizeMixture
#print axioms Filter188.varianceTail
#print axioms Filter188.residuePair
#print axioms Filter188.noiseLoss
#print axioms Filter188.falseDomination
#print axioms Filter188.auxiliaryHigh
#print axioms Filter188.colorRatio
#print axioms Filter188.conformal
