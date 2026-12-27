import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! BPT 的有限标量核验。群积分、条件分布、投影和谱极限见正文。 -/
noncomputable section
namespace Bandpath237

open Finset
variable {ι : Type*}

theorem oddExpectation (q : ℝ) : (1-q)*1+q*(-1) = 1-2*q := by ring

theorem signedProjection (x y r : ℝ) (h : 0 < r) :
    (1-r/(1+r))*x-r/(1+r)*y = (x-r*y)/(1+r) := by
  have : 0 < 1+r := by positivity
  field_simp
  ring

theorem powerToWindow (c b v : ℝ) (hb : b ≤ 1) (hv : v ≤ 1)
    (h : b*v ≤ c) : 1-c ≤ (1-v)+(1-b) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hb) (sub_nonneg.mpr hv)]

theorem windowToPower (c b v : ℝ) (hb : 0 ≤ b) (hv : 0 ≤ v)
    (h : c ≤ v+b*(1-v)) : 1-v ≤ (1-c)+b := by
  nlinarith [mul_nonneg hb hv]

theorem rootTransfer (x y d : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hd : 0 ≤ d) (h : x ≤ y+d) : Real.sqrt x ≤ Real.sqrt y + Real.sqrt d := by
  have k : (Real.sqrt x)^2 ≤ (Real.sqrt y + Real.sqrt d)^2 := by
    rw [Real.sq_sqrt hx]
    nlinarith [Real.sq_sqrt hy, Real.sq_sqrt hd,
      mul_nonneg (Real.sqrt_nonneg y) (Real.sqrt_nonneg d)]
  nlinarith [Real.sqrt_nonneg x, Real.sqrt_nonneg y, Real.sqrt_nonneg d]

theorem squaredMean (s : Finset ι) (w x : ι → ℝ) (u : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∑ i ∈ s, w i = 1)
    (g : ∑ i ∈ s, w i*x i = u) : u^2 ≤ ∑ i ∈ s, w i*(x i)^2 := by
  have p : 0 ≤ ∑ i ∈ s, w i*(x i-u)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)
  have e : ∀ i, w i*(x i-u)^2 = w i*(x i)^2-(w i*x i)*(2*u)+w i*u^2 := by
    intro i
    ring
  simp_rw [e] at p
  rw [sum_add_distrib, sum_sub_distrib, ← sum_mul, ← sum_mul, h, g] at p
  linarith

theorem conditionalRoot (s : Finset ι) (w x : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hx : ∀ i ∈ s, 0 ≤ x i)
    (h : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i*Real.sqrt (x i))^2 ≤ ∑ i ∈ s, w i*x i := by
  refine (squaredMean s w (fun i => Real.sqrt (x i)) _ hw h rfl).trans_eq ?_
  exact sum_congr rfl fun i hi => by rw [Real.sq_sqrt (hx i hi)]

theorem clippedRoot (s : Finset ι) (w x : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hx : ∀ i ∈ s, 0 ≤ x i)
    (h : ∑ i ∈ s, w i = 1) :
    ∑ i ∈ s, w i*min 1 (Real.sqrt (x i)) ≤ Real.sqrt (∑ i ∈ s, w i*x i) := by
  have step := Real.sqrt_le_sqrt (conditionalRoot s w x hw hx h)
  rw [Real.sqrt_sq_eq_abs] at step
  refine le_trans ?_ ((le_abs_self _).trans step)
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (min_le_right _ _) (hw i hi)

theorem biasPointwise (p x : ℝ) (hp : 0 ≤ p) (hx : 0 ≤ x) :
    p*(Real.sqrt (2*x)-Real.sqrt (2*p))^2 ≤ 2*(x-p)^2 := by
  let a := Real.sqrt (2*x)
  let b := Real.sqrt (2*p)
  have ha : a^2 = 2*x := Real.sq_sqrt (by positivity)
  have hb : b^2 = 2*p := Real.sq_sqrt (by positivity)
  have hu : 0 ≤ a*b := mul_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
  have hh : p ≤ (a+b)^2/2 := by nlinarith
  calc
    _ ≤ (a+b)^2/2*(a-b)^2 := mul_le_mul_of_nonneg_right hh (sq_nonneg _)
    _ = (a^2-b^2)^2/2 := by ring
    _ = _ := by rw [ha, hb]; ring

theorem pairTelescope (x y u v : ℝ) (hx : |x| ≤ 1) (hv : |v| ≤ 1) :
    |x*y-u*v| ≤ |x-u|+|y-v| := by
  rw [show x*y-u*v = (x-u)*v+x*(y-v) by ring]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_mul]
  exact add_le_add (mul_le_of_le_one_right (abs_nonneg _) hv)
    (mul_le_of_le_one_left (abs_nonneg _) hx)

theorem productTelescope (s : Finset ι) (x y : ι → ℝ)
    (hx : ∀ i, |x i| ≤ 1) (hy : ∀ i, |y i| ≤ 1) :
    |(∏ i ∈ s, x i)-(∏ i ∈ s, y i)| ≤ ∑ i ∈ s, |x i-y i| := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert a t ha ih =>
    rw [prod_insert ha, prod_insert ha, sum_insert ha]
    have v : |∏ i ∈ t, y i| ≤ 1 := by
      rw [abs_prod]
      exact prod_le_one (fun i _ => abs_nonneg _) (fun i _ => hy i)
    exact (pairTelescope _ _ _ _ (hx a) v).trans (add_le_add le_rfl ih)

theorem clippedGap (a z z' : ℝ) (h : z ≤ z') :
    max (a-z') 0 ≤ max (a-z) 0 := max_le_max (by linarith) le_rfl

theorem splitMark (a z : ℝ) : a = min a z + max (a-z) 0 := by
  rcases le_total a z with h|h
  · rw [min_eq_left h, max_eq_right (sub_nonpos.mpr h), add_zero]
  · rw [min_eq_right h, max_eq_left (sub_nonneg.mpr h)]
    ring

theorem sumPower (y : ℝ) (n : ℕ) :
    (1-y)*(∑ i ∈ range n, y^i) = 1-y^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, mul_add, ih, pow_succ]
    ring

theorem markLog (z h u : ℝ) (hp : 0 < h) (hh : h ≤ z)
    (hu : u ≤ Real.log (1/z)) : h*u ≤ h*Real.log (1/h) := by
  have hz := hp.trans_le hh
  exact mul_le_mul_of_nonneg_left (hu.trans
    (Real.log_le_log (by positivity) (one_div_le_one_div_of_le hp hh))) hp.le

theorem markExponent (a z u M : ℝ) (hu : 0 ≤ u) (h : z*u ≤ 1)
    (hm : u ≤ M) : a*u ≤ 1+M*max (a-z) 0 := by
  calc
    _ = min a z*u+u*max (a-z) 0 := by
      linear_combination u * splitMark a z
    _ ≤ _ := add_le_add
      ((mul_le_mul_of_nonneg_right (min_le_right a z) hu).trans h)
      (mul_le_mul_of_nonneg_right hm (le_max_right _ _))

theorem markTail (a z q : ℝ) (h : z ≤ q) : a ≤ q+max (a-z) 0 := by
  linarith [le_max_left (a-z) 0]

theorem repeatedPowerBias :
    (1/8:ℝ) > (1/2)^4 ∧ (1/2:ℝ)^2 = 2*(1/8) := by norm_num

theorem leakage (x y d : ℝ) (h : |x-y| ≤ d) :
    x ≤ y+d ∧ y ≤ x+d := by
  obtain ⟨a, b⟩ := abs_le.mp h
  constructor <;> linarith

theorem endpointClip (x y : ℝ) (hy : 0 ≤ y) (hy' : y ≤ 1) :
    |min 1 (max 0 x)-y| ≤ |x-y| := by
  rcases le_total x 0 with a|a
  · rw [max_eq_left a, min_eq_right (by norm_num : (0:ℝ) ≤ 1),
      abs_of_nonpos (by linarith : 0-y ≤ 0), abs_of_nonpos (by linarith : x-y ≤ 0)]
    linarith
  rw [max_eq_right a]
  rcases le_total x 1 with b|b
  · rw [min_eq_right b]
  · rw [min_eq_left b, abs_of_nonneg (by linarith : 0 ≤ 1-y),
      abs_of_nonneg (by linarith : 0 ≤ x-y)]
    linarith

theorem layoutCancellation (A B C D s t u v : ℝ)
    (hs : 0 < s) (ht : 0 < t) (hu : 0 < u) (hv : 0 < v)
    (h : 0 < A*B+C*D) :
    ((s*u*A)*(t*v*B))/((s*u*A)*(t*v*B)+(s*v*C)*(t*u*D)) =
    (A*B)/(A*B+C*D) := by
  rw [show s*u*A*(t*v*B)+s*v*C*(t*u*D) = s*t*u*v*(A*B+C*D) by ring]
  field_simp

theorem pathWeight (f g u v a b V : ℝ) :
    f*g/V*(a/u)*(b/v)=(f*(a/u))*(g*(b/v))/V := by ring

theorem slotProducts (p q u v : ℝ) :
    (p+u)*(q+v) = p*q+(u*q+p*v+u*v) := by ring

theorem envelopeBound (p q u v U V : ℝ)
    (hp : 0 ≤ p) (hq : 0 ≤ q) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (h : u ≤ U) (g : v ≤ V) :
    (p+u)*(q+v)-p*q ≤ U*q+p*V+U*V := by
  rw [slotProducts]
  linarith [mul_le_mul_of_nonneg_right h hq, mul_le_mul_of_nonneg_left g hp,
    mul_le_mul h g hv (hu.trans h)]

theorem residualSplit (F R U : ℝ) (hf : 0 < F) (hr : 0 < R) (hu : 0 < U) :
    F*(U-R)/(U*(F+R)) + R*(F+U)/(U*(F+R)) = 1 := by
  field_simp
  ring

theorem residualRecover (F R U : ℝ) (hf : 0 < F) (hr : 0 < R) (hu : 0 < U) :
    F/(F+U)+(1-F/(F+U))*(F*(U-R)/(U*(F+R))) = F/(F+R) := by
  field_simp
  ring

theorem varianceProduct (n x y : ℝ) :
    (1+(x-1)/n)*(1+(y-1)/n)-1 =
      (x+y-2)/n+(x-1)*(y-1)/n^2 := by
  simp only [div_eq_mul_inv]
  ring

theorem varianceMixture (t x y : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1) :
    (t*x+(1-t)*y)^2 ≤ t*x^2+(1-t)*y^2 := by
  nlinarith [mul_nonneg (mul_nonneg ht (sub_nonneg.mpr hu)) (sq_nonneg (x-y))]

theorem quarterCost (F r : ℝ) (hr : 0 < r) (h : F ≤ r/2) :
    1 ≤ 4*(F-r)^2/r^2 := by
  rw [le_div_iff₀ (by positivity : 0 < r^2)]
  nlinarith

theorem goodDenominator (F r U : ℝ) (hr : 0 < r) (h : r/2 ≤ F) (hu : 0 ≤ U) :
    1-F/(F+U) ≤ 2*U/r := by
  have hf : 0 < F+U := by linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right h hu]

theorem failureAverage (v u q : ℝ) (a : v ≤ q) (b : u ≤ q) :
    4*v+2*u ≤ 6*q := by linarith

theorem nearDoubling (K Q T n : ℝ) (hn : 0 < n)
    (hk : 0 ≤ K) (a : Q ≤ K) (b : T ≤ K^2) (h : K ≤ n) :
    6*(Q/n+T/n^2) ≤ 12*K/n := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right a hn.le, mul_le_mul_of_nonneg_left h hk]

theorem prefactor (a b u v : ℝ) (ha : 0 < a) (hb : 0 < b)
    (h : a ≤ u) (g : b ≤ v) (k : u+v ≤ 16/9*(a+b)) :
    a/(a+b) ≤ 16/9*(u/(u+v)) := by
  have hu : 0 < u+v := by linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left k ha.le,
    mul_le_mul_of_nonneg_right h (show 0 ≤ a+b by positivity)]

theorem rootBudget (s : Finset ι) (w T : ι → ℝ) (b : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (ht : ∀ i ∈ s, 0 ≤ T i)
    (h : ∑ i ∈ s, w i = 1) (hb : 0 ≤ b)
    (g : ∑ i ∈ s, w i*T i ≤ 16/9*b^2) :
    ∑ i ∈ s, w i*Real.sqrt (T i) ≤ 4/3*b := by
  have k := (conditionalRoot s w T hw ht h).trans g
  nlinarith

theorem independentSquare (s : Finset ι) (w q : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, (w i*w j)*(q i*q j)) = (∑ i ∈ s, w i*q i)^2 := by
  rw [sq, sum_mul]
  refine sum_congr rfl fun i _ => ?_
  rw [mul_sum]
  exact sum_congr rfl fun j _ => by ring

theorem exactCorrection (f g l m : ℝ) :
    (f*g)*(l*m/2) = (f*l)*(g*m)/2 := by ring

theorem acceptanceBounds (l m : ℝ)
    (hl : 1 ≤ l) (hm : 1 ≤ m) (hu : l ≤ 4/3) (hv : m ≤ 4/3) :
    1/2 ≤ l*m/2 ∧ l*m/2 ≤ 8/9 := by
  have a : 0 ≤ m := by linarith
  constructor
  · nlinarith [mul_le_mul_of_nonneg_right hl a]
  · nlinarith [mul_le_mul_of_nonneg_right hu a]

theorem replayStep (x r p u v : ℝ) (h : p = r+p*u) :
    x+p*v = (x+r*v)+p*(u*v) := by
  linear_combination v*h

theorem varianceBias (y m v : ℝ) (h : v ≤ y^2) :
    v-2*y*m+y^2 ≤ -2*y*(m-y) := by linarith

theorem reciprocalTaylor (x y C : ℝ) (hx : x < 1) (hy : y < 1)
    (h : 1/(1-x) ≤ C) :
    1/(1-x)-1/(1-y) ≤ (x-y+C*(x-y)^2)/(1-y)^2 := by
  have hx' : 0 < 1-x := by linarith
  have hy' : 0 < 1-y := by linarith
  calc
    _ = (x-y+(1/(1-x))*(x-y)^2)/(1-y)^2 := by field_simp; ring
    _ ≤ _ := div_le_div_of_nonneg_right
      (add_le_add le_rfl (mul_le_mul_of_nonneg_right h (sq_nonneg _))) (sq_nonneg _)

theorem capIncreasing (x y C : ℝ) (hx : 0 ≤ x) (h : x ≤ y) (hc : 0 ≤ C) :
    x+C*x^2 ≤ y+C*y^2 := by
  exact add_le_add h (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hx h 2) hc)

theorem smallCurvature (C y : ℝ) (hy : 0 < y) (h : y ≤ 1/2) :
    C-1/(2*y) ≤ 2*C^2*y*(1-y) := by
  have p : C-1/(2*y) ≤ C^2*y/2 := by
    field_simp
    nlinarith [sq_nonneg (C*y-1)]
  nlinarith [mul_le_mul_of_nonneg_left h (show 0 ≤ C^2*y by positivity),
    show 0 ≤ C^2*y by positivity]

theorem largeCurvature (C y : ℝ) (hc : 0 < C) (hy : 1/2 ≤ y) (h : 1/C ≤ 1-y) :
    C-1/(2*y) ≤ 2*C^2*y*(1-y) := by
  have a : 0 < y := by linarith
  have b := (div_le_iff₀ hc).mp h
  have p := mul_le_mul_of_nonneg_left b (show 0 ≤ 2*C*y by positivity)
  nlinarith [mul_le_mul_of_nonneg_left hy hc.le, show 0 ≤ 1/(2*y) by positivity]

theorem shrinkBound (C y d v t : ℝ) (hy : 0 < y) (hy' : y < 1)
    (hv : 0 ≤ v) (h : v ≤ 2*t) (g : v ≤ -2*y*d)
    (k : C-1/(2*y) ≤ 2*C^2*y*(1-y)) :
    (d+C*v)/(1-y)^2 ≤ (4*C^2*t)*(y/(1-y)) := by
  have hp : 0 < 1-y := by linarith
  have hd : d ≤ -(1/(2*y))*v := by
    field_simp
    linarith
  have h1 : d+C*v ≤ 2*C^2*y*(1-y)*v := by
    linarith [mul_le_mul_of_nonneg_right k hv]
  have h2 := mul_le_mul_of_nonneg_left h
    (show 0 ≤ 2*C^2*y*(1-y) by positivity)
  field_simp
  linarith

theorem shrinkOne (x v a : ℝ) (ha : 0 ≤ a)
    (h : x-v ≤ a*(v-1)) : 1+(1/(1+a))*(x-1) ≤ v := by
  have hp : 0 < 1+a := by positivity
  field_simp
  linarith

theorem pilotUpper (a z v C : ℝ) (hv : 0 ≤ v)
    (h : z*v ≤ 1) (hm : v ≤ C) :
    max (a*v-1) 0 ≤ C*max (a-z) 0 := by
  exact max_le (by linarith [markExponent a z v C hv h hm])
    (mul_nonneg (hv.trans hm) (le_max_right _ _))

theorem pilotLower (a z v d : ℝ) (hd : 0 ≤ d) (hv : 1 ≤ v)
    (h : 1/v ≤ z+d) :
    max (a-z) 0 ≤ d+max (a*v-1) 0 := by
  have hp : 0 < v := by linarith
  have h1 : a-1/v ≤ max (a*v-1) 0 := by
    by_cases he : a*v ≤ 1
    · have hr := (le_div_iff₀ hp).mpr he
      linarith [le_max_right (a*v-1) 0]
    · have hr := (div_le_iff₀ hp).mpr (le_of_not_ge he)
      have h2 := mul_le_mul_of_nonneg_left hv (sub_nonneg.mpr hr)
      have eq : (a-1/v)*v = a*v-1 := by field_simp
      linarith [le_max_left (a*v-1) 0]
  exact max_le (by linarith) (add_nonneg hd (le_max_right _ _))

theorem pilotPenalty (a b : ℝ) :
    max (a-1) 0 ≤ (if 1 < b then a-1 else 0)+|b-a| := by
  split
  · apply max_le
    · linarith [abs_nonneg (b-a)]
    · linarith [le_abs_self (b-a)]
  · apply max_le
    · linarith [neg_le_abs (b-a)]
    · linarith [abs_nonneg (b-a)]

#print axioms oddExpectation
#print axioms signedProjection
#print axioms powerToWindow
#print axioms windowToPower
#print axioms rootTransfer
#print axioms squaredMean
#print axioms conditionalRoot
#print axioms clippedRoot
#print axioms biasPointwise
#print axioms pairTelescope
#print axioms productTelescope
#print axioms clippedGap
#print axioms splitMark
#print axioms sumPower
#print axioms markLog
#print axioms markExponent
#print axioms markTail
#print axioms repeatedPowerBias
#print axioms leakage
#print axioms endpointClip
#print axioms layoutCancellation
#print axioms pathWeight
#print axioms slotProducts
#print axioms envelopeBound
#print axioms residualSplit
#print axioms residualRecover
#print axioms varianceProduct
#print axioms varianceMixture
#print axioms quarterCost
#print axioms goodDenominator
#print axioms failureAverage
#print axioms nearDoubling
#print axioms prefactor
#print axioms rootBudget
#print axioms independentSquare
#print axioms exactCorrection
#print axioms acceptanceBounds
#print axioms replayStep
#print axioms varianceBias
#print axioms reciprocalTaylor
#print axioms capIncreasing
#print axioms smallCurvature
#print axioms largeCurvature
#print axioms shrinkBound
#print axioms shrinkOne
#print axioms pilotUpper
#print axioms pilotLower
#print axioms pilotPenalty

end Bandpath237
