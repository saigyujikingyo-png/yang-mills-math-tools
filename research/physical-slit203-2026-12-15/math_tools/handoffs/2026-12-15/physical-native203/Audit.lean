import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset

/- NG203. Finite sums, scalar implications, and the quartic saddle bound. -/
noncomputable section
namespace Native203
open Finset
variable {ι : Type*}

-- NG1–5. The conditional law has two arms.
theorem columns (s : Finset ι) (z : ι → ℝ) (n : ℕ) :
    ∑ i ∈ s, (z i ^ n)^2 = ∑ i ∈ s, z i ^ (n*2) := by
  simp_rw [pow_mul]

theorem quotientDerivative (d p q r : ℝ) (hp : 0 < p) :
    (r*p-q*d)/p^2 = (r - q/p*d)/p := by
  field_simp

theorem armCenter (b c d e m n : ℝ) :
    (b+c+m)-(d+e+m) = (b-d)+(c-e) ∧
    n*((b+c+m)-(d+e+m)) = n*(b-d)+n*(c-e) := by
  constructor <;> ring

theorem lossDecomposition (s : Finset ι) (p x : ι → ℝ) (m y : ℝ)
    (h : ∑ i ∈ s, p i*x i = m) (hp : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, p i*(x i-y)^2 = (m-y)^2+∑ i ∈ s, p i*(x i-m)^2 := by
  have id : ∀ i, p i*(x i-y)^2 =
      p i*(x i-m)^2+p i*x i*(2*(m-y))+p i*(y^2-m^2) := by
    intro i
    ring
  simp_rw [id]
  rw [sum_add_distrib, sum_add_distrib, ← sum_mul, ← sum_mul, h, hp]
  ring

theorem covarianceBound (s : Finset ι) (p f g : ι → ℝ) (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*f i*g i)^2 ≤
      (∑ i ∈ s, p i*(f i)^2)*(∑ i ∈ s, p i*(g i)^2) := by
  apply sum_sq_le_sum_mul_sum_of_sq_le_mul s
  · exact fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  · exact fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  · intro i _
    exact le_of_eq (by ring)

theorem columnCharge (s : Finset ι) (d v : ι → ℝ) (b c : ℝ)
    (h : ∀ i ∈ s, (d i)^2 ≤ b*v i*c) :
    ∑ i ∈ s, (d i)^2 ≤ b*(∑ i ∈ s, v i)*c := by
  rw [mul_sum, sum_mul]
  exact sum_le_sum h

theorem conditionalCurvature (b x y z : ℝ) (hb : 0 < b) :
    (b*x+b^2*(y-z^2))/b-x = b*(y-z^2) := by
  field_simp
  ring

-- NG7–14. Transfer of a projected trial.
theorem displacement (d a b t e : ℝ)
    (hd : d ≤ 2*(a+b)^2) (ha : a^2 ≤ e) (hb : b^2 ≤ t) :
    d ≤ 4*e+4*t := by nlinarith [sq_nonneg (a-b)]

theorem lowWindow (p m h r e t : ℝ) (ht : 0 < t)
    (h1 : p ≤ m+h) (h2 : t*m ≤ t*r+e) :
    p ≤ r+e/t+h := by
  have : m-r ≤ e/t := (le_div_iff₀ ht).mpr (by linarith)
  linarith

theorem rankedMass (s : Finset ι) (v : ι → ℝ) :
    (∑ i ∈ s, v i)^2 ≤ s.card*(∑ i ∈ s, (v i)^2) := by
  simpa using sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) v

theorem traceOnWindow (s : Finset ι) (p : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, a ≤ p i) :
    s.card*a ≤ ∑ i ∈ s, p i := by
  simpa using (sum_le_sum hp : ∑ _i ∈ s, a ≤ ∑ i ∈ s, p i)

theorem amplitudeClip (x y c : ℝ) (h : c ≤ x) (h' : x ≤ y) (hc : 0 ≤ c) :
    (y-c)^2-(x-c)^2 ≤ y^2-x^2 ∧ (x-c)^2 ≤ (y-c)^2 := by
  constructor
  · nlinarith [mul_nonneg hc (sub_nonneg.mpr h')]
  · exact pow_le_pow_left₀ (sub_nonneg.mpr h) (sub_le_sub_right h' c) 2

theorem halfRemoved (x d : ℝ) (h : 2*d ≤ x) : x ≤ 2*(x-d) := by linarith

theorem retainedSquare (p e : ℝ) (h : e ≤ 1)
    (hp : 1-e ≤ p) : 1-2*e ≤ p^2 := by
  nlinarith [sq_nonneg e, pow_le_pow_left₀ (show 0 ≤ 1-e by linarith) hp 2]

theorem entropyThreshold (a e b m : ℝ) (ha : 0 ≤ a) (hm : 0 < m)
    (hb : 0 < b) (h : b*m ≤ e) (h' : a*e ≤ m) : a ≤ 1/b := by
  apply (le_div_iff₀ hb).mpr
  apply (mul_le_mul_iff_left₀ hm).mp
  nlinarith [mul_le_mul_of_nonneg_left h ha]

-- NG15–28. Weak lift and signed off-diagonal contribution.
theorem resolventIdentity (x : ℝ) (hx : 0 ≤ x) :
    (1-1/(1+x))^2+x*(1/(1+x))^2 = x/(1+x) := by
  have h : 0 < 1+x := by linarith
  field_simp
  ring

theorem heatVsResolvent (x y : ℝ) (hx : 0 ≤ x)
    (h1 : y ≤ 1) (h2 : y ≤ x) : y ≤ 2*x/(1+x) := by
  apply (le_div_iff₀ (by linarith : 0 < 1+x)).mpr
  nlinarith [mul_le_mul_of_nonneg_left h1 hx]

theorem normLift (r a b : ℝ) : (a-r*b)^2 = a^2+r^2*b^2-2*r*a*b := by ring

theorem centeredLift (s : Finset ι) (p b : ι → ℝ) (r a : ℝ)
    (h : ∑ i ∈ s, p i*b i = 0) (hp : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*(a-r*b i)^2) = a^2+r^2*∑ i ∈ s, p i*(b i)^2 := by
  have id : ∀ i, p i*(a-r*b i)^2 =
      p i*a^2+r^2*(p i*(b i)^2)-2*r*a*(p i*b i) := by
    intro i
    ring
  simp_rw [id]
  rw [sum_sub_distrib, sum_add_distrib, ← sum_mul, ← mul_sum, ← mul_sum, h, hp]
  ring

theorem oneSharedStep (s : Finset ι) (f : ι → ℝ) (A : ι → ι → ℝ) :
    (∑ j ∈ s, (∑ i ∈ s, A i j)*f j)^2 ≤
      (∑ j ∈ s, (∑ i ∈ s, A i j)^2)*(∑ j ∈ s, f j^2) :=
  sum_mul_sq_le_sq_mul_sq s (fun j => ∑ i ∈ s, A i j) f

theorem signedSquare (s : Finset ι) (x : ι → ℝ) :
    (∑ i ∈ s, x i)^2 = ∑ i ∈ s, ∑ j ∈ s, x i*x j := by
  rw [sq, sum_mul]
  simp_rw [mul_sum]

theorem liftLower (a d e n m : ℝ)
    (h : a^2 ≤ d*(a+n*m)) (hd : d*a ≤ e) : a^2-e ≤ d*n*m := by
  linarith

theorem offDiagonal (x y z : ℝ) (h : z^2 ≤ x*y)
    (hx : 0 ≤ x) (hy : 0 ≤ y) : 2*z ≤ x+y := by
  nlinarith [sq_nonneg (x-y)]

theorem farContribution (total near far a b : ℝ)
    (h : total = near+far) (h1 : a ≤ total) (h2 : near ≤ b) :
    a-b ≤ far := by linarith

theorem recoverByPower (e d s n : ℝ) (he : 0 ≤ e)
    (h : e*n ≤ d*s) (hn : 0 < n) : e ≤ d*s/n ∧ 0 ≤ d*s := by
  exact ⟨(le_div_iff₀ hn).mpr h, (mul_nonneg he hn.le).trans h⟩

theorem tiltBound (x a t : ℝ) (ha : 0 < a) :
    t*x-a*t^2 ≤ x^2/(4*a) := by
  apply (le_div_iff₀ (by positivity : 0 < 4*a)).mpr
  nlinarith [sq_nonneg (x-2*a*t)]

theorem directionCharge (s : Finset ι) (w d e : ι → ℝ)
    (h : ∀ i ∈ s, w i ≤ 192*(d i+e i)) :
    ∑ i ∈ s, w i ≤ 192*((∑ i ∈ s, d i)+(∑ i ∈ s, e i)) := by
  rw [← sum_add_distrib, mul_sum]
  exact sum_le_sum h

theorem mixedDifference (x y d t b : ℝ) (h : x = d+b*t) (h' : x = y) :
    b*t = y-d := by linarith

theorem mixedSquares (s : Finset ι) (x : ι → ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, x i j*x j i) ≤ ∑ i ∈ s, ∑ j ∈ s, (x i j)^2 := by
  have h : (∑ i ∈ s, ∑ j ∈ s, x i j*x j i)
      ≤ ∑ i ∈ s, ∑ j ∈ s, ((x i j)^2+(x j i)^2)/2 := by
    refine sum_le_sum ?_
    intro i _
    refine sum_le_sum ?_
    intro j _
    nlinarith [sq_nonneg (x i j-x j i)]
  simp_rw [← sum_div, sum_add_distrib] at h
  have eq : (∑ i ∈ s, ∑ j ∈ s, (x j i)^2) =
      ∑ i ∈ s, ∑ j ∈ s, (x i j)^2 := sum_comm
  rw [eq] at h
  linarith

theorem hessianCost (l r z c q : ℝ) (h : l ≤ r) (hr : r ≤ z+c*q)
    (hc : 2*c*q ≤ l) : l/2 ≤ z := by linarith

theorem divergenceRatio (d e n t : ℝ) (he : 0 < e) (hn : 0 < n)
    (h : d*n ≤ t*e) : d/e ≤ t/n := by
  exact (div_le_div_iff₀ he hn).mpr h

-- NG30–36. Algebraic verification of the saddle estimate for f₀.
def fzero (r t : ℝ) : ℝ :=
  t/10+(r-1+1/2000)*t^2/2-t^4/80

theorem rangeR (r : ℝ) (hr : 0 ≤ r) (h : r^2*(99/100)=1) :
    1 ≤ r ∧ r ≤ 503/500 := by
  constructor <;> nlinarith

theorem radicalIdentity (r u v d : ℝ) (hr : r^2*(99/100)=1)
    (hd : d^2=(1-u^2)*(1-v^2)) :
    (r*(1+u*v-(u+v)/10))^2-d^2 = r^2*(u+v-1/10-u*v/10)^2 := by
  linear_combination ((1-u^2)*(1-v^2))*hr - hd

theorem tangentSubtract (r a d k : ℝ) (hr : 1 ≤ r) (ha : 0 ≤ a)
    (h : a ≤ 2*r) (he : a^2-d^2=r^2*k^2) :
    d ≤ a-k^2/4 := by
  have had : d ≤ a := by nlinarith [sq_nonneg (r*k)]
  have hs := mul_le_mul_of_nonneg_right
    (show a+d ≤ 4*r by linarith) (sub_nonneg.mpr had)
  have hh := mul_nonneg (show 0 ≤ r^2-r by nlinarith) (sq_nonneg k)
  apply (mul_le_mul_iff_left₀ (show 0 < 4*r by linarith)).mp
  linarith

theorem tangentRebuild (r u v : ℝ) :
    fzero r u+fzero r v-u*v+r*(1+u*v-(u+v)/10)
      -fzero r (1/10)-99*r/100 =
      (r-1)/2*(u+v-1/10)^2-((u+v)^2-1/100)^2/80
       +((u+v)^2-1/100)*(u*v)/20-(u*v)^2/40 := by
  unfold fzero
  ring

theorem quadraticGap (r h p w : ℝ) (hr : r ≤ 503/500)
    (hp : 0 ≤ p) (hp' : p ≤ 2) (hw : 0 ≤ w) :
    -(h-w/10)^2/4+(r-1)/2*h^2-(h*(p+1/10))^2/80
       +(h*(p+1/10))*w/20-w^2/40 ≤ -(h^2+w^2)/500 := by
  have ha := mul_le_mul_of_nonneg_right hr (sq_nonneg h)
  by_cases hh : 0 ≤ h
  · have hb := mul_le_mul_of_nonneg_right hp' (mul_nonneg hh hw)
    linarith only [ha, hb, sq_nonneg (96*h-31*w), sq_nonneg h, sq_nonneg w,
      sq_nonneg (h*(p+1/10))]
  · have hb := mul_nonpos_of_nonpos_of_nonneg (le_of_not_ge hh) hw
    have hc := mul_nonpos_of_nonneg_of_nonpos hp hb
    linarith only [ha, hb, hc, sq_nonneg h, sq_nonneg w,
      sq_nonneg (h*(p+1/10))]

theorem fullSaddle (r u v d : ℝ) (hr : r^2*(99/100)=1) (hr0 : 0 ≤ r)
    (hu : 0 ≤ u) (hu' : u ≤ 1) (hv : 0 ≤ v) (hv' : v ≤ 1)
    (hd : d^2=(1-u^2)*(1-v^2)) :
    fzero r u+fzero r v-u*v+d ≤
      fzero r (1/10)+99*r/100-((u+v-1/10)^2+(u*v)^2)/500 := by
  obtain ⟨hr1,hr2⟩ := rangeR r hr0 hr
  have hm : u*v ≤ 1 := by nlinarith [mul_nonneg (sub_nonneg.mpr hu') hv]
  have h0 := mul_nonneg hu hv
  have ha : 0 ≤ r*(1+u*v-(u+v)/10) :=
    mul_nonneg hr0 (by linarith)
  have hb : r*(1+u*v-(u+v)/10) ≤ 2*r := by
    rw [mul_comm 2]
    exact mul_le_mul_of_nonneg_left (by linarith) hr0
  have h1 := tangentSubtract _ _ _ _ hr1 ha hb (radicalIdentity _ _ _ _ hr hd)
  have h2 := quadraticGap r (u+v-1/10) (u+v) (u*v)
    hr2 (add_nonneg hu hv) (by linarith) h0
  linarith only [tangentRebuild r u v,h1,h2]

-- NG38–52. Comparison of a positive eigenfunction, cap mass, and the true ring.
theorem upperEigen (a m t r : ℝ) (hm : 0 < m) (ht : 0 ≤ t)
    (hr : r ≤ m) (h : a*m=t*r) : a ≤ t := by
  apply (mul_le_mul_iff_left₀ hm).mp
  nlinarith [mul_le_mul_of_nonneg_left hr ht]

theorem lowerEigen (a m t r : ℝ) (hm : 0 < m) (ht : 0 ≤ t)
    (hr : m ≤ r) (h : a*m=t*r) : t ≤ a := by
  apply (mul_le_mul_iff_left₀ hm).mp
  nlinarith [mul_le_mul_of_nonneg_left hr ht]

theorem capFromMean (h a d e : ℝ) (hl : 1-e ≤ h) (hu : h ≤ d+a) :
    1-e-d ≤ a := by linarith

theorem signedJump (p : ℝ) : (1-(-1:ℝ))^2*p/2 = 2*p := by ring

theorem capGap (c l a b x y : ℝ)
    (hc : 0 ≤ c) (ha : l ≤ a) (hb : l ≤ b) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    c*l*(x+y) ≤ c*(a*x+b*y) := by
  rw [mul_assoc]
  refine mul_le_mul_of_nonneg_left ?_ hc
  nlinarith [mul_le_mul_of_nonneg_right ha hx, mul_le_mul_of_nonneg_right hb hy]

theorem reflectedRoot (l h e : ℝ) (hl : 0 < l)
    (hp : 0 ≤ 1-l*h^2+e) : h^2 ≤ (1+e)/l := by
  apply (le_div_iff₀ hl).mpr
  linarith

theorem keptCrossing (q d a b : ℝ) (hq : 0 ≤ q) (hd : d ≤ 1)
    (ha : 1-d ≤ a) (hb : b ≤ -1+d) :
    2*q*(1-d)^2 ≤ q*(a-b)^2/2 := by
  have h := pow_le_pow_left₀ (show 0 ≤ 2*(1-d) by linarith)
       (show 2*(1-d) ≤ a-b by linarith) 2
  nlinarith [mul_le_mul_of_nonneg_left h hq]

theorem trueDensity (a r l e k : ℝ) (hk : 0 < k)
    (hr : 0 ≤ r) (hl : 0 ≤ l) (ha : -e ≤ a) :
    (1-e)/k ≤ (1+l*r+a)/k := by
  apply div_le_div_of_nonneg_right _ hk.le
  linarith [mul_nonneg hl hr]

theorem thermalDifference (l w : ℝ) (h : 0 < 1+l*w) :
    (1+w)/(1+l*w)-1 = (1-l)*w/(1+l*w) := by
  rw [div_sub_one h.ne']
  ring

theorem nativeGap (n c a p e : ℝ) (hn : 0 ≤ n) (hc : 0 ≤ c)
    (h : p-e ≤ a) : n*c*(p-e) ≤ n*c*a :=
  mul_le_mul_of_nonneg_left h (mul_nonneg hn hc)

theorem nativeObstruction (d x c h : ℝ) (hl : c ≤ d) (hu : d ≤ 4*x+4*h) :
    c/4-x ≤ h := by linarith

-- NG53–57. The true periodic density changes the resistance at zero.
theorem slopeBound (r z : ℝ) (hr : 1 ≤ r) (hr' : r ≤ 503/500)
    (hz : -1 ≤ z) (hz' : z ≤ 1) :
    1/25 ≤ 1/10+(r-1+1/2000)*z-z^3/20 := by
  have h1 := mul_nonneg (show 0 ≤ r-1+1/2000 by linarith)
    (show 0 ≤ z+1 by linarith)
  have h2 := mul_nonneg (sub_nonneg.mpr hz')
    (show 0 ≤ z^2+z+1 by nlinarith [sq_nonneg (z+1/2)])
  linarith

theorem saddleDet (r : ℝ) (hr : r^2*(99/100) = 1) (hr0 : 0 ≤ r) :
    1/2500 ≤ (99*r/100 - (r-1+1/2000)) *
      (r^3 - (r-1+1/2000) + 3/2000) - 1 := by
  obtain ⟨h1,h2⟩ := rangeR r hr0 hr
  have h3 : r^3-r = r/99 := by linear_combination (100*r/99)*hr
  have ha : 98944/100000 ≤ 99*r/100 - (r-1+1/2000) := by linarith
  have hb : 10111/10000 ≤ r^3 - (r-1+1/2000) + 3/2000 := by linarith
  have hp := mul_le_mul ha hb (by norm_num : (0 : ℝ) ≤ 10111/10000)
    (show 0 ≤ 99*r/100 - (r-1+1/2000) by linarith)
  linarith

theorem branchRatio (x y r : ℝ) (h : x+y ≠ 0) :
    (x+y)^2*(1+r*((x-y)/(x+y))^2) = (x+y)^2+r*(x-y)^2 := by
  field_simp

theorem hyperbolicProfile (x y r : ℝ) (h : x ≠ 0) :
    x^2*(1+r*(y/x)^2) = x^2+r*y^2 := by
  field_simp

theorem changeResistance (x y r : ℝ) (h : x^2-y^2 = 1)
    (hx : 0 < x) (hr : 0 ≤ r) :
    (1-(y/x)^2)/(1+r*(y/x)^2) = 1/(x^2+r*y^2) := by
  have hp : 0 < x^2+r*y^2 := by positivity
  have hq : 0 < 1+r*(y/x)^2 := by positivity
  apply (div_eq_div_iff hq.ne' hp.ne').mpr
  rw [show 1-(y/x)^2 = 1/x^2 by field_simp; linarith]
  field_simp

theorem equalCapacity (b p i : ℝ) (hb : 0 < b) (hp : 0 < p) (hi : 0 < i) :
    2/(b*(i/(b*p))) = 1/(b*(i/(2*b*p))) ∧
    2/(b*(i/(b*p))) = 2*p/i := by
  constructor <;> field_simp

theorem resistanceMinimum (s : Finset ι) (v drop cost : ι → ℝ)
    (hv : ∀ i ∈ s, 0 ≤ v i) (hc : ∀ i ∈ s, 0 ≤ cost i)
    (h : ∀ i ∈ s, (drop i)^2 = v i*cost i) (hd : ∑ i ∈ s, drop i = 1) :
    1 ≤ (∑ i ∈ s, v i)*(∑ i ∈ s, cost i) := by
  have hs := sum_sq_le_sum_mul_sum_of_sq_le_mul s (r := drop) hv hc
    (fun i hi => (h i hi).le)
  rw [hd] at hs
  simpa using hs

theorem normalizedSurplus (s : Finset ι) (p x : ι → ℝ) (e : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (h : ∑ i ∈ s, p i*x i ≤ 1+e) :
    ∑ i ∈ s, p i*(x i-1) ≤ e := by
  simp_rw [mul_sub, mul_one, sum_sub_distrib, hp]
  linarith

theorem excessTail (s : Finset ι) (p x cut : ι → ℝ) (b : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hc : ∀ i ∈ s, b*cut i ≤ x i-1) :
    b*(∑ i ∈ s, p i*cut i) ≤ ∑ i ∈ s, p i*(x i-1) := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [mul_left_comm]
  exact mul_le_mul_of_nonneg_left (hc i hi) (hp i hi)

theorem criticalLoss (a e : ℝ) (h : 0 < 1+a) :
    2*(a/(1+a)-a*e/(1+a)) = 2*(a/(1+a))*(1-e) := by
  field_simp

theorem forceSchur (a b n : ℝ) (hb : 0 < b) :
    (a-2/b)+n/b = a+(n-2)/b := by
  field_simp
  ring

-- NG59–71. Clipping is only used to bound overlaps.
theorem vacuumCancel (a b t w : ℝ) :
    (1+t)*(a-4*w) - (b-(4+4*t)*w) = (1+t)*a-b := by ring

theorem renyiComparison (a b c : ℝ) (h : 2*b < a+c) :
    2*a-c < 3*a-2*b := by linarith

theorem clippedMarkov (p h e : ℝ) (he : 0 < e)
    (h1 : p*e ≤ h) (h2 : h ≤ e^2) : p ≤ e := by
  apply (mul_le_mul_iff_left₀ he).mp
  nlinarith

theorem poweredOverlap (a b x d : ℝ) (n : ℕ) (hn : 2 ≤ n)
    (ha : 0 ≤ a) (ha' : a ≤ 1) (hb : 0 ≤ b) (hb' : b ≤ d)
    (hx : 0 ≤ x) (hle : x ≤ a+b) :
    x^n ≤ 2^(n-1)*(a^2+d^n) := by
  refine (pow_le_pow_left₀ hx hle n).trans ?_
  refine (add_pow_le ha hb n).trans ?_
  apply mul_le_mul_of_nonneg_left _ (by positivity)
  exact add_le_add (pow_le_pow_of_le_one ha ha' hn) (pow_le_pow_left₀ hb hb' n)

theorem cappedPurity (s : Finset ι) (p : ι → ℝ) (cap : ℝ)
    (hc : 0 ≤ cap) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hu : ∀ i ∈ s, p i ≤ cap) (hm : ∑ i ∈ s, p i ≤ 1) :
    ∑ i ∈ s, (p i)^2 ≤ cap := by
  calc
    _ ≤ ∑ i ∈ s, cap*p i := by
      exact sum_le_sum fun i hi => by
        rw [sq]
        exact mul_le_mul_of_nonneg_right (hu i hi) (hp i hi)
    _ ≤ cap := by
      rw [← mul_sum]
      nlinarith

theorem clockMoment (s : Finset ι) (p t r : ι → ℝ) (a : ℝ) (n : ℕ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∀ i ∈ s, 0 ≤ t i)
    (h : ∀ i ∈ s, t i ≤ a*r i) :
    (∑ i ∈ s, p i*(t i)^n) ≤ a^n*∑ i ∈ s, p i*(r i)^n := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [mul_left_comm, ← mul_pow]
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (ht i hi) (h i hi) n) (hp i hi)

theorem budgetCancellation (k b m d t : ℝ) :
    (k-4*b-m*(d+t)) + m*d + m*t + b-k = -3*b := by ring

theorem lightList (q e m : ℝ) (hm : 0 < m) :
    q*(q*e/m) = q^2*e/m := by
  field_simp


#print axioms columns
#print axioms quotientDerivative
#print axioms armCenter
#print axioms lossDecomposition
#print axioms covarianceBound
#print axioms columnCharge
#print axioms conditionalCurvature
#print axioms displacement
#print axioms lowWindow
#print axioms rankedMass
#print axioms traceOnWindow
#print axioms amplitudeClip
#print axioms halfRemoved
#print axioms retainedSquare
#print axioms entropyThreshold
#print axioms resolventIdentity
#print axioms heatVsResolvent
#print axioms normLift
#print axioms centeredLift
#print axioms oneSharedStep
#print axioms signedSquare
#print axioms liftLower
#print axioms offDiagonal
#print axioms farContribution
#print axioms recoverByPower
#print axioms tiltBound
#print axioms directionCharge
#print axioms mixedDifference
#print axioms mixedSquares
#print axioms hessianCost
#print axioms divergenceRatio
#print axioms rangeR
#print axioms radicalIdentity
#print axioms tangentSubtract
#print axioms tangentRebuild
#print axioms quadraticGap
#print axioms fullSaddle
#print axioms upperEigen
#print axioms lowerEigen
#print axioms capFromMean
#print axioms signedJump
#print axioms capGap
#print axioms reflectedRoot
#print axioms keptCrossing
#print axioms trueDensity
#print axioms thermalDifference
#print axioms nativeGap
#print axioms nativeObstruction
#print axioms slopeBound
#print axioms saddleDet
#print axioms branchRatio
#print axioms hyperbolicProfile
#print axioms changeResistance
#print axioms equalCapacity
#print axioms resistanceMinimum
#print axioms normalizedSurplus
#print axioms excessTail
#print axioms criticalLoss
#print axioms forceSchur
#print axioms vacuumCancel
#print axioms renyiComparison
#print axioms clippedMarkov
#print axioms poweredOverlap
#print axioms cappedPurity
#print axioms clockMoment
#print axioms budgetCancellation
#print axioms lightList

end Native203
