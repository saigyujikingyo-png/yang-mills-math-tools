import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset

/- Scalar and finite sum checks for AX. No limits or lattice kernels are axioms. -/
noncomputable section
namespace Axes202
open Finset
variable {ι : Type*}

theorem tiltArc (a b c d : ℝ) :
    (2*a-c)+(2*b-d) = 2*(a+b)-(c+d) := by ring

theorem thermalSquare (s : Finset ι) (x y f : ι → ℝ) :
    (∑ i ∈ s, x i * y i * f i ^ 2)^2 ≤
      (∑ i ∈ s, x i ^ 2 * f i ^ 2) * (∑ i ∈ s, y i ^ 2 * f i ^ 2) := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun i => x i * f i) (fun i => y i * f i)
  simp only [mul_pow] at h
  have hi : ∀ i, x i * f i * (y i * f i) = x i * y i * f i ^ 2 := by
    intro i
    ring
  simp only [hi] at h
  exact h

theorem nonnegativeWeights (s : Finset ι) (w m : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ w i) : 0 ≤ ∑ i ∈ s, w i * m i ^ 2 :=
  sum_nonneg fun i hi => mul_nonneg (h i hi) (sq_nonneg _)

theorem movedPressure (s v p q w θ : ℝ) (h : s = θ*4+(1-θ)*v) :
    (θ*p+(1-θ)*q-w)*(v-s) =
      θ*((p-w)*(v-s)+(s-4)*(q-w)) := by
  rw [h]
  ring

theorem rateAfterTilt (d Δ r : ℝ) (h : Δ < d/(8*r)) (hr : 0 < r) :
    Δ - (d/(2*r))/2 < -(d/(8*r)) := by
  have e : (d/(2*r))/2 = 2*(d/(8*r)) := by field_simp; ring
  linarith

theorem repeatedMean (s : Finset ι) (u : ι → ℝ) :
    (∑ i ∈ s, u i)^2 ≤ s.card * ∑ i ∈ s, (u i)^2 := by
  simpa using sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) u

theorem averagedPair (n a b : ℝ) (hn : 1 ≤ n) (hb : 0 ≤ b) :
    (n*a+n*(n-1)*b)/n^2 ≤ a/n+b := by
  have hp : 0 < n := by linarith
  field_simp
  nlinarith [mul_nonneg hp.le hb]

theorem detectComponent (s : Finset ι) (u : ι → ℝ) (j : ι) (hj : j ∈ s) :
    u j ^ 2 ≤ ∑ i ∈ s, u i ^ 2 :=
  single_le_sum (f := fun i => u i ^ 2) (fun _ _ => sq_nonneg _) hj

theorem projectedDifference (a b c e : ℝ)
    (ha : |a-b| ≤ e) (hb : |b-c| ≤ e) : |a-c| ≤ 2*e := by
  rw [show a-c = a-b+(b-c) by ring]
  exact (abs_add_le _ _).trans (by linarith)

theorem farTail (s : Finset ι) (u xi : ι → ℝ) (M : ℝ)
    (h : ∀ i ∈ s, M*xi i ≤ |u i|) (hn : ∑ i ∈ s, u i ^ 2 ≤ 1) :
    M * (∑ i ∈ s, |u i| * xi i) ≤ 1 := by
  rw [mul_sum]
  refine le_trans (sum_le_sum ?_) hn
  intro i hi
  have he := mul_le_mul_of_nonneg_left (h i hi) (abs_nonneg (u i))
  rw [← sq, sq_abs] at he
  linarith

theorem truncateSquare (a b e : ℝ)
    (ha : |a| ≤ 1) (hb : |b| ≤ 1) (h : |a-b| ≤ e) :
    |a^2-b^2| ≤ 2*e := by
  rw [sq_sub_sq, abs_mul, mul_comm]
  have h' : |a+b| ≤ 2 := (abs_add_le _ _).trans (by linarith)
  nlinarith [mul_le_mul_of_nonneg_right h' (abs_nonneg (a-b)),
             mul_le_mul_of_nonneg_left h' (abs_nonneg (a-b))]

theorem weightedClose (s : Finset ι) (u r : ι → ℝ) (e : ℝ)
    (hu : ∀ i ∈ s, 0 ≤ u i) (hr : ∀ i ∈ s, |r i| ≤ e) :
    |∑ i ∈ s, u i * r i| ≤ (∑ i ∈ s, u i)*e := by
  apply (abs_sum_le_sum_abs _ _).trans
  rw [sum_mul]
  apply sum_le_sum
  intro i hi
  rw [abs_mul, abs_of_nonneg (hu i hi)]
  exact mul_le_mul_of_nonneg_left (hr i hi) (hu i hi)

theorem closureTrace (s : Finset ι) (u v : ι → ℝ) (a : ℝ) :
    (∑ i ∈ s, u i * (a * (v i)^2)) =
       a*(∑ i ∈ s, u i * (v i)^2) := by
  rw [mul_sum]
  apply sum_congr rfl
  intro i _
  ring

theorem slitCost (T g d c : ℝ)
    (h : g ≤ T) (hd : 0 ≤ d) (hc : c ≤ d*T/4) :
    c-d*(T-g/2) ≤ -d*T/4 := by nlinarith

theorem densityEvent (p r a e : ℝ) (ha : r < a) (hp : 0 < a)
    (h : p ≤ r*(p/a) + (1+2*r)*e) :
    p ≤ (1+2*r)*e/(1-r/a) := by
  have hu : 0 < 1-r/a := sub_pos.mpr ((div_lt_one hp).mpr ha)
  apply (le_div_iff₀ hu).mpr
  rw [mul_sub, mul_one, show p*(r/a)=r*(p/a) by ring]
  linarith

theorem matchNumbers (x y a e : ℝ) (h : |x-y| ≤ e)
    (hx : |x| ≤ e) (hy : |y-a| ≤ e) : |a| ≤ 3*e := by
  rw [abs_le] at h hx hy ⊢
  constructor <;> linarith

theorem crossScale (s v : ℝ) :
    (s/2+v/2)=(s+v)/2 := by ring

theorem normalizedRatio (a b : ℝ) (ha : a ≠ 0) :
    (b/a)*a^2=a*b ∧ (b/a)^2*a^2=b^2 := by
  constructor <;> field_simp

theorem conditionalCauchy (s : Finset ι) (x y : ι → ℝ) :
    (∑ i ∈ s, x i * y i)^2 ≤ (∑ i ∈ s, x i ^ 2) * ∑ i ∈ s, y i ^ 2 :=
  sum_mul_sq_le_sq_mul_sq s x y

theorem posteriorSmall (h r : ℝ) (hp : 0 ≤ h) (hn : h ≤ 2)
    (hr : 0 ≤ r) (hr' : r ≤ 1) : (h-r)^2 ≤ 2*|h-r| := by
  have h' : |h-r| ≤ 2 := by rw [abs_le]; constructor <;> linarith
  nlinarith [sq_abs (h-r), abs_nonneg (h-r)]

theorem posteriorLarge (h k r : ℝ) (hp : 2 < h)
    (hc : h^2 ≤ k) (hr : 0 ≤ r) (hr' : r ≤ 1) :
    (h-r)^2 ≤ 4/3*(k-1) := by nlinarith

theorem conditionalError (h k r : ℝ) (hp : 0 ≤ h) (hc : h^2 ≤ k)
    (hr : 0 ≤ r) (hr' : r ≤ 1) :
    (h-r)^2 ≤ 2*|h-r|+(4/3)*|k-1| := by
  rcases le_or_gt h 2 with h₂ | h₂
  · linarith [posteriorSmall h r hp h₂ hr hr', abs_nonneg (k-1)]
  · linarith [posteriorLarge h k r h₂ hc hr hr', le_abs_self (k-1), abs_nonneg (h-r)]

theorem errorBudget (p q e : ℝ) (he : 0 ≤ e) (hp : p ≤ 4*e) (hq : q ≤ 4*e) :
    2*p+4/3*q ≤ 14*e ∧ 14*e+2*p+q ≤ 26*e := by constructor <;> linarith

theorem conditionalVariance (h k r : ℝ) :
    k-h^2-(1-r^2)=(k-1)-(h-r)^2-2*r*(h-r) := by ring

theorem midpointCost (s t b : ℝ) :
    ((b*s^2/2+b*t^2/2)/2 - b*((s+t)/2)^2/2) = b*(s-t)^2/8 := by ring

theorem menuError (s : Finset ι) (p q : ι → ℝ) (e : ℝ)
    (h : ∀ i ∈ s, p i ≤ q i + e) (h' : ∑ i ∈ s, q i = 1) :
    ∑ i ∈ s, p i ≤ 1+s.card*e := by
  calc
    _ ≤ ∑ i ∈ s, (q i+e) := sum_le_sum h
    _ = _ := by rw [sum_add_distrib, h', sum_const, nsmul_eq_mul]

theorem scoreZero (s : Finset ι) (p a : ι → ℝ) (m : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hm : ∑ i ∈ s, p i*a i=m) :
    ∑ i ∈ s, p i*(a i-m)=0 := by
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, hp, hm, one_mul, sub_self]

theorem fisher (s : Finset ι) (x y : ι → ℝ) (hn : ∀ i ∈ s, x i ≠ 0) :
    (∑ i ∈ s, x i ^ 2 * (2*y i/x i)^2) = 4*(∑ i ∈ s, y i ^ 2) := by
  rw [mul_sum]
  apply sum_congr rfl
  intro i hi
  have hx := hn i hi
  field_simp
  ring

theorem scoreProjection (d p q : ℝ) :
    (2*(p-1)/d-2*(q-1)/d) = 2*(p-q)/d := by ring

theorem slitGapTime (s v : ℝ) :
    (s/2 + v/2)/2 = (s+v)/4 := by ring

theorem complexCross (a b c d : ℝ) :
    (a-b)^2/8+((d-c)/2)^2/2=((a-b)^2+(c-d)^2)/8 := by ring

theorem gramPair (a b : ℝ) : 2*|a*b| ≤ a^2+b^2 := by
  rw [abs_mul]
  nlinarith [sq_nonneg (|a|-|b|), sq_abs a, sq_abs b]

theorem gramLower (s : Finset ι) (u : ι → ℝ) (x : ℝ)
    (h : |x| ≤ (∑ i ∈ s, u i ^ 2)/2) :
    (∑ i ∈ s, u i ^ 2)/2 ≤ (∑ i ∈ s, u i ^ 2)+x ∧
    (∑ i ∈ s, u i ^ 2)+x ≤ 3*(∑ i ∈ s, u i ^ 2)/2 := by
  rw [abs_le] at h
  constructor <;> linarith

theorem gramError (s : Finset ι) (u v : ι → ℝ) (e : ℝ)
    (h : ∀ i ∈ s, |u i| ≤ e) :
    |∑ i ∈ s, u i*v i| ≤ e*∑ i ∈ s, |v i| := by
  apply (abs_sum_le_sum_abs _ _).trans
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_right (h i hi) (abs_nonneg _)

theorem conditionalGram (x y z : ℝ) (hx : x ≠ 0) :
    x^2*(y/x)*(z/x)=y*z := by field_simp

theorem residualRank (N n e z : ℝ) (he : 0 ≤ e) (hn : n ≤ N)
    (h : z ≤ n*(1+e)) : N-z ≥ N-n-N*e := by nlinarith

theorem classReflection (s : Finset ι) (b u f : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, 0 ≤ b i)
    (hg : ∀ i ∈ s, b i ≤ a) :
    ∑ i ∈ s, b i * (u i*f i)^2 ≤ a * ∑ i ∈ s, (u i*f i)^2 ∧
    0 ≤ ∑ i ∈ s, b i*(u i*f i)^2 := by
  constructor
  · rw [mul_sum]
    exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_right (hg i hi) (sq_nonneg _))
  · exact sum_nonneg (fun i hi => mul_nonneg (h i hi) (sq_nonneg _))

theorem sectorGap (x y d : ℝ) (hd : 0 < d) (hy : y < d/32) :
    y-x-(d-x) < -d/2 := by linarith

theorem productDiagonal [DecidableEq ι] (s : Finset ι) (f g d : ι → ℝ)
    (hp : ∀ i ∈ s, ∀ j ∈ s, d i * d j = if i = j then d i else 0) :
    (∑ i ∈ s, f i*d i) * (∑ j ∈ s, g j*d j) = ∑ i ∈ s, f i*g i*d i := by
  rw [sum_mul]
  refine sum_congr rfl (fun i hi => ?_)
  rw [mul_sum, sum_eq_single_of_mem i hi]
  · have hd := hp i hi i hi
    simp only [if_true] at hd
    rw [show f i*d i*(g i*d i) = f i*g i*(d i*d i) by ring, hd]
  · intro j hj hne
    have hd := hp i hi j hj
    rw [if_neg (Ne.symm hne)] at hd
    rw [show f i*d i*(g j*d j)=f i*g j*(d i*d j) by ring, hd, mul_zero]

theorem crossingFirst (s : Finset ι) (w a : ι → ℝ) (t : ℝ) :
    ∑ i ∈ s, w i*(t*a i) = t * ∑ i ∈ s, w i*a i := by
  rw [mul_sum]; apply sum_congr rfl; intro i _; ring

theorem crossingSecond (s : Finset ι) (w a b : ι → ℝ) (t : ℝ) :
    ∑ i ∈ s, w i*(t*b i+t^2*a i^2) =
      t*(∑ i ∈ s, w i*b i) + t^2*(∑ i ∈ s, w i*a i^2) := by
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  apply sum_congr rfl; intro i _; ring

theorem classVariance (s : Finset ι) (w a : ι → ℝ) (m q : ℝ)
    (h : ∑ i ∈ s, w i*(a i-m)=0) :
    (∑ i ∈ s, w i*(a i-q)^2) =
      (∑ i ∈ s, w i*(a i-m)^2) + (∑ i ∈ s, w i)*(m-q)^2 := by
  have t : (∑ i ∈ s, w i*(a i-q)^2) =
      (∑ i ∈ s, w i*(a i-m)^2) + (∑ i ∈ s, w i)*(m-q)^2
      + (∑ i ∈ s, w i*(a i-m))*(2*(m-q)) := by
    rw [sum_mul, sum_mul, ← sum_add_distrib, ← sum_add_distrib]
    apply sum_congr rfl; intro i _; ring
  rw [t, h, zero_mul, add_zero]

theorem slitResidual (x a b v e : ℝ)
    (h : x = a + b) (hr : |v-a| ≤ e) : |x-v-b| ≤ e := by
  rw [h, show a+b-v-b = -(v-a) by ring, abs_neg]
  exact hr

theorem positiveProjection (x y : ℝ) (hx : 0 ≤ x) (hy : x ≤ y) :
    (y-x)^2 ≤ y^2-x^2 := by nlinarith

theorem traceReplace (a b x y : ℝ) :
    a*b-x*y=(a-x)*b+x*(b-y) := by ring

theorem correctedProduct (s : Finset ι) (w f : ι → ℝ) (a b : ℝ) :
    a*b-(∑ i ∈ s, w i*(f i*b)) = (a-∑ i ∈ s, w i*f i)*b := by
  rw [sub_mul, sum_mul]; simp only [mul_assoc]

theorem signedSquare (s : Finset ι) (v : ι → ℝ) (i : ι) (hi : i ∈ s)
    (h : ∑ j ∈ s, v j * v j = 0) : v i = 0 := by
  have hn := single_le_sum (s := s) (f := fun j => v j*v j)
    (fun j _ => mul_self_nonneg (v j)) hi
  rw [h] at hn
  nlinarith

theorem collapsedWeight (a b c : ℝ) :
    (a+2*b+c)-2*(b+c)+c=a := by ring

theorem largePosterior (k h m H : ℝ)
    (hh : H ≤ h) (hm : 0 ≤ m) (ha : m ≤ H)
    (hb : h^2 ≤ k) :
    (h-m)^2 ≤ 2*(k-m^2) := by nlinarith

#print axioms tiltArc
#print axioms thermalSquare
#print axioms nonnegativeWeights
#print axioms movedPressure
#print axioms rateAfterTilt
#print axioms repeatedMean
#print axioms averagedPair
#print axioms detectComponent
#print axioms projectedDifference
#print axioms farTail
#print axioms truncateSquare
#print axioms weightedClose
#print axioms closureTrace
#print axioms slitCost
#print axioms densityEvent
#print axioms matchNumbers
#print axioms crossScale
#print axioms normalizedRatio
#print axioms conditionalCauchy
#print axioms posteriorSmall
#print axioms posteriorLarge
#print axioms conditionalError
#print axioms errorBudget
#print axioms conditionalVariance
#print axioms midpointCost
#print axioms menuError
#print axioms scoreZero
#print axioms fisher
#print axioms scoreProjection
#print axioms slitGapTime
#print axioms complexCross
#print axioms gramPair
#print axioms gramLower
#print axioms gramError
#print axioms conditionalGram
#print axioms residualRank
#print axioms classReflection
#print axioms sectorGap
#print axioms productDiagonal
#print axioms crossingFirst
#print axioms crossingSecond
#print axioms classVariance
#print axioms slitResidual
#print axioms positiveProjection
#print axioms traceReplace
#print axioms correctedProduct
#print axioms signedSquare
#print axioms collapsedWeight
#print axioms largePosterior

end Axes202
