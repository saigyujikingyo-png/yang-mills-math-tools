import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- NRX. Finite algebra, scalar and finite-sum parts of the arguments only. -/
noncomputable section
namespace Response199
open Finset
variable {ι κ : Type*}

-- NRX2–8
theorem twoFailures (a b c d t : ℝ) (h : a-c < t) (f : b-d < t) :
    a-d < t ∨ b-c < t := by
  by_cases hy : a-d < t
  · exact Or.inl hy
  · exact Or.inr (by linarith)

theorem fourCuts (a b c d t u : ℝ) (hu : 10*u ≤ t)
    (ha : a < t/5) (hb : b < t/5) (hc : c < t/5) (hd : d < t/5) :
    a+b+c+d < t-2*u := by linarith

theorem weightedCS (S : Finset ι) (p f : ι → ℝ) (hp : ∀ i, 0 ≤ p i)
    (hs : ∑ i ∈ S, p i = 1) :
    (∑ i ∈ S, p i*f i)^2 ≤ ∑ i ∈ S, p i*(f i)^2 := by
  have t := sum_mul_sq_le_sq_mul_sq S (fun i => Real.sqrt (p i))
    (fun i => Real.sqrt (p i)*f i)
  simpa only [← mul_assoc, ← sq, mul_pow, Real.sq_sqrt (hp _), hs, one_mul] using t

theorem weightedFourth (S : Finset ι) (p f : ι → ℝ) (hp : ∀ i, 0 ≤ p i)
    (hs : ∑ i ∈ S, p i = 1) :
    (∑ i ∈ S, p i*f i)^4 ≤ ∑ i ∈ S, p i*(f i)^4 := by
  have h := weightedCS S p f hp hs
  have k := weightedCS S p (fun i => (f i)^2) hp hs
  have sq4 (x : ℝ) : x^4 = (x^2)^2 := by ring
  simpa only [sq4] using (pow_le_pow_left₀ (sq_nonneg _) h 2).trans k

theorem positiveJoint (m j : ℝ) (h : ∀ x : ℝ, 0 ≤ j-2*x*m+x^2) : m^2 ≤ j := by
  nlinarith only [h m]

theorem markovEnergy (S : Finset ι) (l c : ι → ℝ) (hp : ∀ i, 0 ≤ l i)
    (hu : ∀ i, l i ≤ 1) :
    ∑ i ∈ S, (l i*c i)^2 ≤ ∑ i ∈ S, l i*(c i)^2 := by
  apply sum_le_sum
  intro i _
  nlinarith only [mul_nonneg (mul_nonneg (hp i) (sub_nonneg.mpr (hu i))) (sq_nonneg (c i))]

theorem momentSwap (m t r : ℝ) (ht : 0 < t) (h : m = t*r) :
    m*(m/t^2) = r^2 := by
  subst m
  field_simp

theorem twoLow (x y d u : ℝ) (hu : 0 ≤ u) (hx : x < d/2-u)
    (hy : y < d/2-u) : x+y < d-u := by linarith

theorem crossProduct (a b c d r s t u : ℝ) (hb : 0 < b) (hc : 0 < c)
    (hr : 0 < r) (hs : 0 < s) (ht : 0 < t) (hu : 0 < u) :
    ((a*r*t)*(d*s*u))/((b*r*u)*(c*s*t)) = a*d/(b*c) := by field_simp

theorem crossLower (a b c d D U : ℝ) (ha : D/2-U ≤ a) (hb : D/2-U ≤ b)
    (hc : c ≤ U) (hd : d ≤ U) : D-4*U ≤ a+b-c-d := by linarith

theorem disintegrationTV (a b e : ℝ) (h : a ≤ e) (hb : b ≤ 2*e) :
    a+2*b ≤ 5*e := by linarith

-- NRX9–18
theorem productAnchor (k l a b z u : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hz : 0 < z) (hu : 0 < u) :
    (k*l/z)/u^2 = (k/(u*a))*(l/(u*b))*(a*b/z) := by field_simp

theorem gramProjection (S : Finset ι) (T : Finset κ) (u : ι → ℝ) (v : κ → ι → ℝ)
    (h : ∑ i ∈ S, (u i)^2 = 1) :
    (∑ j ∈ T, (∑ i ∈ S, u i*v j i)^2) ≤ ∑ j ∈ T, ∑ i ∈ S, (v j i)^2 := by
  apply sum_le_sum
  intro j _
  simpa only [h, one_mul] using sum_mul_sq_le_sq_mul_sq S u (v j)

theorem anchorLoss (d u x y z : ℝ) (h : d ≤ x+y+z) (k : z ≤ u)
    (hu : 0 ≤ u) : d/2-u ≤ x ∨ d/2-u ≤ y := by
  by_cases hh : d/2-u ≤ x
  · exact Or.inl hh
  · exact Or.inr (by linarith)

theorem manyAnchors (x y a b n : ℝ) (h : x ≤ n*y) (k : a ≤ n*b)
    (hx : 0 ≤ x) (ha : 0 ≤ a) : x*a ≤ n^2*(y*b) := by
  have r := mul_le_mul h k ha (hx.trans h)
  nlinarith only [r]

theorem singleFree (l v w t z : ℝ) (hl : 0 < l) (hw : 0 < w)
    (ht : 0 < t) (hz : 0 < z) :
    (l*v*w/t)/(l*w^2/z) = v*z/(w*t) := by field_simp

theorem pressureDifference (a b c d : ℝ) : (a-b)-(c-d)=a-b-c+d := by ring

theorem pressureCenter (a b c d : ℝ) :
    (a-b)-(c-d) = (a-c)-(b-d) := by ring

theorem crossedAnchor (x y d u : ℝ) (h : d/2-u ≤ x) (k : y ≤ u) :
    d/2-2*u ≤ x-y := by linarith

-- NRX19–24
theorem edgeCov (a b c : ℝ) (ha : 0 < a) (hb : 0 < b) :
    1+(c-a*b)/(a*b) = c/(a*b) := by field_simp; ring

theorem edgeIncrement (a b c : ℝ) (hb : 0 < b) :
    (c-a*b)/b = c/b-a := by field_simp

theorem logIncrement (r : ℝ) (h : 0 < 1+r) : Real.log (1+r) ≤ r := by
  linarith [Real.log_le_sub_one_of_pos h]

theorem chiTerm (x y : ℝ) (hy : 0 < y) :
    (x-y)^2/y = x^2/y-2*x+y := by field_simp; ring

theorem chiSum (S : Finset ι) (p q : ι → ℝ) (hq : ∀ i, 0 < q i)
    (hp : ∑ i ∈ S, p i = 1) (hh : ∑ i ∈ S, q i = 1) :
    (1 + ∑ i ∈ S, (p i-q i)^2/q i) = ∑ i ∈ S, (p i)^2/q i := by
  simp_rw [chiTerm _ _ (hq _)]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, hp, hh]
  ring

theorem predictableTilt (S : Finset ι) (p q : ι → ℝ) (c : ℝ) (hc : 0 < c)
    (h : ∑ i ∈ S, (p i)^2/q i = c) :
    (∑ i ∈ S, p i*(p i/q i/c)) = 1 := by
  have t (i : ι) : p i*(p i/q i/c) = ((p i)^2/q i)/c := by ring
  simp_rw [t]
  rw [← sum_div, h, div_self hc.ne']

theorem maskedInfo (w a b t : ℝ) (ha : 0 < a) (hb : 0 < b)
    (ht : 0 < t) : (w*a*b/t)/((a/t)*(b/t)) = w*t := by field_simp

theorem maskLower (w t x y : ℝ) (hx : 0 < x) (hy : 0 < y)
    (ha : x ≤ 1) (hb : y ≤ 1) (hw : 0 ≤ w) (ht : 0 ≤ t) :
    w*t ≤ w*t/(x*y) := by
  apply (le_div_iff₀ (by positivity : 0 < x*y)).mpr
  exact mul_le_of_le_one_right (by positivity) (by nlinarith)

-- NRX25–39
theorem splitDirections (a b : ℝ) : ((a+b)/2)^2 ≤ (a^2+b^2)/2 := by
  nlinarith [sq_nonneg (a-b)]

theorem gaussianCancellation (x u v s c : ℝ) :
    x*u*v-(c-s*(u+v))^2/2 =
    (x-s^2)*u*v-c^2/2+c*s*u+c*s*v-s^2*(u^2+v^2)/2 := by ring

theorem entropyInput (v w y : ℝ) (hy : 0 ≤ y) (h : v ≤ 4)
    (hw : w = 1+4*y) : (1+y*v)/w ≤ 1 := by
  subst w
  rw [div_le_iff₀ (by positivity)]
  nlinarith

theorem KLterm (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x-y ≤ x*(Real.log x-Real.log y) := by
  have h := Real.log_le_sub_one_of_pos (div_pos hy hx)
  rw [Real.log_div hy.ne' hx.ne'] at h
  have k := mul_le_mul_of_nonneg_left h hx.le
  rw [mul_sub, mul_sub, mul_div_cancel₀ _ hx.ne', mul_one] at k
  linarith

theorem KLnonneg (S : Finset ι) (p q : ι → ℝ) (hp : ∀ i, 0 < p i)
    (hq : ∀ i, 0 < q i) (h : ∑ i ∈ S, p i = ∑ i ∈ S, q i) :
    0 ≤ ∑ i ∈ S, p i*(Real.log (p i)-Real.log (q i)) := by
  have k := sum_le_sum (s:=S) (fun i _ => KLterm (p i) (q i) (hp i) (hq i))
  rw [sum_sub_distrib, h, sub_self] at k
  exact k

theorem entropyResidual (S : Finset ι) (p q r l : ι → ℝ)
    (hp : ∀ i, 0 < p i) (hq : ∀ i, 0 < q i)
    (h : ∑ i ∈ S, p i = ∑ i ∈ S, q i)
    (equalMarg : ∑ i ∈ S, (p i-q i)*l i = 0)
    (ratio : ∀ i, Real.log (p i)-Real.log (q i) = r i+l i) :
    (∑ i ∈ S, p i*(Real.log (p i)-Real.log (q i))) ≤
      ∑ i ∈ S, (p i-q i)*r i := by
  have k := KLnonneg S q p hq hp h.symm
  have t (i : ι) : p i*(Real.log (p i)-Real.log (q i)) +
      q i*(Real.log (q i)-Real.log (p i)) =
      (p i-q i)*r i+(p i-q i)*l i := by
    linear_combination (p i-q i)*(ratio i)
  have a := sum_congr (s₁:=S) rfl (fun i _ => t i)
  rw [sum_add_distrib, sum_add_distrib, equalMarg] at a
  linarith

theorem condCovBound (u v : ℝ) : u*v ≤ (u+v)^2/4 := by
  nlinarith only [sq_nonneg (u-v)]

theorem predictLinear (s a n : ℝ) :
    a-4*s*(s*a+n)/(1+4*s^2) = (a-4*s*n)/(1+4*s^2) := by
  field_simp
  ring

theorem meanSquare (y t : ℝ) (hy : 0 ≤ y) (ht : t ≤ 4) :
    (t+16*y)/(1+4*y)^2 ≤ 4/(1+4*y) := by
  field_simp
  linarith

theorem oneResidual (x y h k : ℝ) (hh : h ≤ 1/(1+4*y))
    (hy : y ≤ x) (hk : k ≤ (x-y)*h) : k ≤ (x-y)/(1+4*y) := by
  have a := mul_le_mul_of_nonneg_left hh (sub_nonneg.mpr hy)
  rw [mul_one_div] at a
  exact hk.trans a

theorem logSlope (s t : ℝ) (hs : 0 < s) (ht : 0 < t) :
    1-t/s ≤ Real.log s-Real.log t := by
  have h := Real.log_le_sub_one_of_pos (div_pos ht hs)
  rw [Real.log_div ht.ne' hs.ne'] at h
  linarith

theorem smallMinimum (x y : ℝ) (hx : x ≤ 1/4) (hy : 0 ≤ y) :
    x ≤ Real.log (1+4*y)/2+(x-y)/(1+4*y) := by
  have a := logSlope (1+4*y) 1 (by positivity) one_pos
  rw [Real.log_one] at a
  have b : 0 ≤ y*(1-4*x)/(1+4*y) := by
    exact div_nonneg (mul_nonneg hy (by linarith)) (by positivity)
  have t : x=(1-1/(1+4*y))/2 + (x-y)/(1+4*y)-y*(1-4*x)/(1+4*y) := by
    field_simp
    ring
  linarith

theorem largeMinimum (x y : ℝ) (hx : 1/4 ≤ x) (hy : 0 ≤ y) :
    Real.log ((1+4*x)/2)/2+1/4 ≤
    Real.log (1+4*y)/2+(x-y)/(1+4*y) := by
  have a := logSlope (1+4*y) ((1+4*x)/2) (by positivity) (by linarith)
  have b : (x-y)/(1+4*y) = ((1+4*x)/2/(1+4*y))/2-1/4 := by
    field_simp
    ring
  linarith

theorem minimizer (x : ℝ) (hx : 1/4 ≤ x) :
    0 ≤ (4*x-1)/8 ∧ (4*x-1)/8 ≤ x ∧
    1+4*((4*x-1)/8)=(1+4*x)/2 ∧ (x-(4*x-1)/8)/(1+4*((4*x-1)/8)) = 1/4 := by
  have a : 0 < 1+4*((4*x-1)/8) := by linarith
  refine ⟨by linarith, by linarith, by ring, ?_⟩
  apply (div_eq_iff a.ne').mpr
  ring

theorem entropySum (S : Finset ι) (I : ℝ) (x y c h : ι → ℝ)
    (a : I ≤ (∑ i ∈ S, c i) + ∑ i ∈ S, (x i-y i)*h i)
    (b : ∀ i, y i ≤ x i) (f : ∀ i, h i ≤ 1/(1+4*y i)) :
    I ≤ ∑ i ∈ S, (c i+(x i-y i)/(1+4*y i)) := by
  rw [sum_add_distrib]
  exact a.trans (add_le_add le_rfl (sum_le_sum (fun i _ =>
    oneResidual (x i) (y i) (h i) _ (f i) (b i) le_rfl)))

theorem centeredRankOne (x y a b k : ℝ) :
    -k*(x-y)^2+k*(x-b)^2+k*(a-y)^2-k*(a-b)^2 =
    2*k*(x-a)*(y-b) := by ring

theorem errorEnvelope (a b c d : ℝ) :
    2*(a*c+b*d)+2*(a*c+b*d)=4*c*a+4*d*b := by ring

-- NRX40–49
theorem mixedDerivative (z x y w : ℝ) (hz : 0 < z) :
    (w*z-x*y)/z^2 = w/z-(x/z)*(y/z) := by field_simp

theorem inverseGradient (x y a b : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (a/x)*(b/y)*(x*y) = a*b := by field_simp

theorem overlapSplit (a b r : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hr : 0 ≤ r)
    (h : a^2 ≤ a*b+r^2) : a ≤ b+r := by
  by_contra! k
  have g := mul_nonneg hb ha
  nlinarith only [h, mul_pos (sub_pos.mpr k) (show 0 < a+r by linarith),
    mul_nonneg hb hr, g]

theorem reflectedCost (x y z : ℝ) :
    -(y-(x+z)/2)=(x-y-y+z)/2 := by ring

-- NRX50–61
theorem capGap (k d u t m : ℝ) (hk : 3 ≤ k) (h : t ≥ d/2-u)
    (hm : m ≤ 2*t+u) :
    k*t-((k-2)*d/2-(k+1)*u) ≥ m+2*u := by
  nlinarith only [hm, mul_le_mul_of_nonneg_left h (show 0 ≤ k-2 by linarith)]

theorem saturatedMass (a b q eps : ℝ) (ha : a ≤ q) (hb : b ≤ q)
    (h : 1-eps ≤ a+b) : (1-eps)/2 ≤ q := by linarith

theorem capSignal (k x t d u : ℝ) (hk : 1 < k) (ht : t ≤ x+u)
    (h : x ≤ -d+k*t) : (d-k*u)/(k-1) ≤ x := by
  apply (div_le_iff₀ (by linarith : 0 < k-1)).mpr
  nlinarith only [h, mul_le_mul_of_nonneg_left ht (show 0 ≤ k by linarith)]

theorem capCoefficient (d u : ℝ) :
    (((3:ℝ)-2)*d/2-(3+1)*u-3*u)/(3-1) = d/4-7*u/2 := by ring

theorem keptMass (m a b e : ℝ) (hm : (1-e)/2 ≤ m)
    (ha : a ≤ e) (hb : b ≤ e) : (1-5*e)/2 ≤ m-a-b := by linarith

theorem cappedDensity (q m a b : ℝ) (hm : 0 < m) (ha : 0 < a) (hb : 0 < b) :
    (q/m)/((a/m)*(b/m)) = q*m/(a*b) := by field_simp

theorem incidenceMean (q b e : ℝ) (hq : 0 < q) (h : b = q*e) :
    b/q+e=2*e := by subst b; field_simp; ring

theorem incidenceMass (n t d : ℝ) (hn : 0 < n) (ht : t^2=n) :
    ((t+d)^2+(n-1)*d^2)/n=1+2*t*d/n+d^2 := by
  field_simp
  nlinarith

theorem incidenceGap (e q : ℝ) (he : 0 ≤ e) (hq : 0 < q)
    (h : 2/q ≤ e) : e^2/2 ≤ e^2-e/q := by
  have a := mul_le_mul_of_nonneg_left h he
  field_simp at a ⊢
  nlinarith

theorem incidenceSharp (k d v u : ℝ) (hk : 2 ≤ k)
    (hv : (k-1)*(v-8*u) = (k/2-1)*d) (hu : 0 ≤ u) :
    (k/2-1)*d-(k-1)*v+(k+2)*u ≤ -u := by
  nlinarith only [hv, mul_le_mul_of_nonneg_right hk hu, hu]

-- NRX62–77
theorem tvSquare (a b : ℝ) :
    (b-a)^2-(1-a^2)*(b^2-1)=(1-a*b)^2 := by ring

theorem tvBound (a b : ℝ) (ha : 0 < a) (h : a < b) :
    (1-a^2)*(b^2-1)/(b^2-a^2) ≤ (b-a)/(b+a) := by
  have hd : 0 < b^2-a^2 := by nlinarith
  have ht : 0 < b+a := by linarith
  apply (div_le_div_iff₀ hd ht).mpr
  nlinarith only [mul_nonneg (sq_nonneg (1-a*b)) ht.le]

theorem faceCount (b d : ℝ) : 2*b*(6*(3*d))=36*b*d := by ring

theorem greenRecurrence (a b c t : ℝ) (h : a+c=(2+t)*b) :
    (2+t)*b-a-c=0 := by linarith

theorem gaussianElimination (x g z a b t : ℝ) (ht : 0 < t) :
    t*x^2+2*x*(a*g+b*z) =
    t*(x+(a*g+b*z)/t)^2-(a*g+b*z)^2/t := by field_simp; ring

theorem normalGradient (l h x : ℝ) (hl : 0 < l) :
    l^2*(x/l)*h=l*x*h := by field_simp

theorem traceScale (L H : ℝ) (h : 0 < H) :
    L*(1/H)*(L/H)^2 = (L/H)^3 := by field_simp

theorem transverseBound (a h u : ℝ) (ha : 0 < a)
    (hk : h^3*u ≤ a^3) : (h/a)^3*u ≤ 1 := by
  field_simp
  nlinarith

theorem perLine (x y : ℝ) : x^2 ≤ 2*y^2 + 2*(x-y)^2 := by
  nlinarith only [sq_nonneg (x-2*y)]

theorem harmonicDifference (a b p q : ℝ) :
    (p*a+q*b)*(p*a^3+q*b^3)-(p*a^2+q*b^2)^2=p*q*a*b*(a-b)^2 := by ring



-- NRX78–107
theorem scoreDrop (t p h a l : ℝ) (hp : t ≤ p) (hh : p ≤ h+a+l) :
    t-l ≤ h+a := by linarith

theorem scoreSmall (x y : ℝ) (hx : x ≤ 1/2) (hy : 0 ≤ y) :
    x ≤ Real.log (1+4*y)/2+x/(1+4*y) := by
  have a := logSlope (1+4*y) 1 (by positivity) one_pos
  rw [Real.log_one] at a
  have b : 0 ≤ 2*y*(1-2*x)/(1+4*y) :=
    div_nonneg (mul_nonneg (by positivity) (by linarith)) (by positivity)
  have t : x=(1-1/(1+4*y))/2 + x/(1+4*y)-2*y*(1-2*x)/(1+4*y) := by
    field_simp
    ring
  linarith

theorem scoreLarge (x y : ℝ) (hx : 1/2 ≤ x) (hy : 0 ≤ y) :
    (1+Real.log (2*x))/2 ≤ Real.log (1+4*y)/2+x/(1+4*y) := by
  have a := logSlope (1+4*y) (2*x) (by positivity) (by linarith)
  have b : 2*x/(1+4*y) = 2*(x/(1+4*y)) := by ring
  linarith

theorem scoreMinimizer (x : ℝ) (hx : 1/2 ≤ x) :
    0 ≤ (2*x-1)/4 ∧ 1+4*((2*x-1)/4)=2*x ∧ x/(1+4*((2*x-1)/4)) = 1/2 := by
  have h : 0 < 1+4*((2*x-1)/4) := by linarith
  refine ⟨by linarith, by ring, ?_⟩
  apply (div_eq_iff h.ne').mpr
  ring

theorem scoreTail (d s a b : ℝ) (hs : 0 ≤ s) (h : d ≤ a) (k : s*a ≤ b) :
    s*d ≤ b := (mul_le_mul_of_nonneg_left h hs).trans k

theorem deficit (d a b : ℝ) (hb : 0 ≤ b) (h : d-b ≤ a) :
    max (d-a) 0 ≤ b := max_le (by linarith) hb

theorem cumulative (S : Finset ι) (f g : ι → ℝ) (d e : ℝ)
    (hf : ∀ i ∈ S, d-g i ≤ f i) (hg : ∀ i ∈ S, 0 ≤ g i)
    (he : ∑ i ∈ S, g i ≤ e) :
    (∑ i ∈ S, max (d-f i) 0) ≤ e := by
  exact (sum_le_sum (fun i hi => deficit d (f i) (g i) (hg i hi) (hf i hi))).trans he

theorem oneExtraRow (S : Finset ι) (a b p : ι → ℝ) (m x y : ℝ)
    (hm : 0 < m) (ha : ∑ i ∈ S, p i*a i = 1-y)
    (hb : ∑ i ∈ S, p i*b i = m) (hxy : x=y) :
    ∑ i ∈ S, p i*(a i+x*b i/m) = 1 := by
  have h (i : ι) : p i*(a i+x*b i/m) = p i*a i+x/m*(p i*b i) := by ring
  simp_rw [h]
  rw [sum_add_distrib, ← mul_sum, ha, hb, div_mul_cancel₀ x hm.ne', hxy]
  ring

theorem capRow (x : ℝ) : x / max 1 x ≤ 1 := by
  have t : 0 < max 1 x := lt_of_lt_of_le one_pos (le_max_left 1 x)
  exact (div_le_one t).mpr (le_max_right 1 x)

theorem cycleLength (m n : ℝ) :
    6*m*n+(m-2)*n=(7*(m-1)+5)*n := by ring

theorem cycleLoss (m d u x y : ℝ) (hm : m ≤ 2*u) (hy : y ≤ u)
    (hx : x ≤ y/2-7*d/2) (hd : 5*u ≤ d) : m+d+x ≤ -2*d := by linarith

theorem markovSplit (a b c d : ℝ) :
    (a-b)+(b-c)+(c-d)=a-d := by ring

theorem dropEnds (x y z a b c d e D U : ℝ)
    (hx : D ≤ x) (h : y-x=a+b) (g : z-y=c+d+e)
    (ha : -U ≤ a) (hb : -U ≤ b) (hc : -U ≤ c) (hd : -U ≤ d) (he : -U ≤ e) :
    D-5*U ≤ z := by linarith

theorem twoGrams (S : Finset ι) (T : Finset κ) (u : ι → ℝ) (v : ι → κ → ℝ)
    (h : ∑ i ∈ S, (u i)^2 = 1) (l : ∑ j ∈ T, ∑ i ∈ S, (v i j)^2 = 1) :
    (∑ j ∈ T, (∑ i ∈ S, u i*v i j)^2) ≤ 1 := by
  exact (gramProjection S T u (fun j i => v i j) h).trans l.le

theorem internalRow (S : Finset ι) (b d m : ι → ℝ) (c : ℝ)
    (hb : ∀ i, 0 < b i) (hc : 0 < c)
    (h : ∑ i ∈ S, m i*d i = c) :
    (∑ i ∈ S, (b i*d i)*(m i/(b i*c))) = 1 := by
  have eq (i : ι) : (b i*d i)*(m i/(b i*c)) = (m i*d i)/c := by
    have hbi := hb i
    field_simp
  simp_rw [eq]
  rw [← sum_div, h, div_self hc.ne']

theorem pairRatio (a j x y b c d e : ℝ)
    (ha : 0 < a) (hj : 0 < j) (hb : 0 < b) (hc : 0 < c)
    (hd : 0 < d) (he : 0 < e) :
    a*j*x*y/((b*a*c)*(d*j*e)) = x/(b*d)*(y/(c*e)) := by field_simp

theorem eightLoss (a b c d D U : ℝ) (ha : D-5*U ≤ a)
    (hb : -U ≤ b) (hc : -U ≤ c) (hd : -U ≤ d) :
    D-8*U ≤ a+b+c+d := by linarith

theorem middleBad (a b D U : ℝ) (ha : a < D/2-4*U) (hb : b < D/2-4*U) :
    a+b < D-8*U := by linarith

theorem middleCross (a b c d D U : ℝ)
    (ha : D/2-4*U ≤ a) (hb : D/2-4*U ≤ b) (hc : c ≤ U) (hd : d ≤ U) :
    D-10*U ≤ a+b-c-d := by linarith

theorem twoSpectra (a b c d : ℝ) :
    a*b+c*d = ((a+c)*(b+d)+(a-c)*(b-d))/2 := by ring

theorem twoSquares (a c : ℝ) :
    ((a+c)^2+(a-c)^2)/2=a^2+c^2 := by ring

theorem middleCapGap (k d u t m : ℝ) (hk : 3 ≤ k) (h : t ≥ d/2-4*u)
    (hm : m ≤ 2*t+u) :
    k*t-((k-2)*d/2-(k+1)*u-3*(k-2)*u) ≥ m+2*u := by
  nlinarith only [hm, mul_le_mul_of_nonneg_left h (show 0 ≤ k-2 by linarith)]

theorem jointCorrection (i k kx a b : ℝ)
    (hi : i = k-kx+a-b) (hx : 0 ≤ kx) : i ≤ k+a-b := by linarith

theorem jointMMSE (w n q t : ℝ) (hq : q=1+4*t^2) (hpos : 0 < q) :
    w - 4*t*(t*w+n)/q = (w-4*t*n)/q := by
  field_simp
  rw [hq]
  ring

theorem jointAB (l q y s w : ℝ) (hq : 0 < q) :
    (l+1/q-1)/2 + y*w/(2*q) + (s-y)*(w/4+4*y)/q^2 =
    (l+1/q-1)/2 + 4*y*(s-y)/q^2 + (y/q+(s-y)/(2*q^2))*w/2 := by
  field_simp
  ring

theorem jointSaving (u v b : ℝ) :
    b*(u^2+v^2)-b*(u+v)^2/2=b*(u-v)^2/2 := by ring

theorem jointEntropy (i k a b c : ℝ) (hi : i ≤ c+k) (ha : a ≤ k) (hb : b ≤ k) :
    i-k+a+b ≤ c+2*k := by linarith

theorem jointTilt (i c k l : ℝ) (h : i ≤ c+2*k) (ht : k=(i-c)/2-l) :
    l ≤ 0 := by linarith

theorem jointFour (a b c d t u : ℝ)
    (ha : a < t/4-2*u) (hb : b < t/4-2*u)
    (hc : c < t/4-2*u) (hd : d < t/4-2*u) :
    a+b+c+d < t-8*u := by linarith

theorem jointBasis (s a b : ℝ) (hs : 0 < s) :
    s*(a/Real.sqrt s)*(b/Real.sqrt s) = a*b := by
  have hp := Real.sqrt_pos.mpr hs
  field_simp
  rw [Real.sq_sqrt hs.le]
  ring

theorem jointOrder (u v : ℝ) :
    (u+v)^2/4 ≤ (u^2+v^2)/2 := by nlinarith [sq_nonneg (u-v)]

theorem swapDom (x y k : ℝ) (hk : 0 ≤ k) :
    2*x*y*k ≤ (x^2+y^2)*k := by
  exact mul_le_mul_of_nonneg_right (by nlinarith [sq_nonneg (x-y)]) hk

theorem swapProj (x : ℝ) (h : x^2 ≤ x) : x ≤ 1 := by
  by_contra! hx
  nlinarith

theorem swapGaussian (x y t b : ℝ) (hb : 0 < b) :
    (t-x)^2+b*(t-y)^2 =
      (1+b)*(t-(x+b*y)/(1+b))^2 + b*(x-y)^2/(1+b) := by
  have hp : 0 < 1+b := by linarith
  field_simp
  ring

theorem swapOuter (x y x' y' : ℝ) :
    (x-x')*(y-y') ≤ ((x+y)-(x'+y'))^2/4 := by
  nlinarith [sq_nonneg ((x-x')-(y-y'))]

theorem swapTail (x y d u : ℝ) (hx : x < d/2-3*u) (hy : y < d/2-3*u) :
    x+y < d-6*u := by linarith

#print axioms twoFailures
#print axioms fourCuts
#print axioms weightedCS
#print axioms weightedFourth
#print axioms positiveJoint
#print axioms markovEnergy
#print axioms momentSwap
#print axioms twoLow
#print axioms crossProduct
#print axioms crossLower
#print axioms disintegrationTV
#print axioms productAnchor
#print axioms gramProjection
#print axioms anchorLoss
#print axioms manyAnchors
#print axioms singleFree
#print axioms pressureDifference
#print axioms pressureCenter
#print axioms crossedAnchor
#print axioms edgeCov
#print axioms edgeIncrement
#print axioms logIncrement
#print axioms chiTerm
#print axioms chiSum
#print axioms predictableTilt
#print axioms maskedInfo
#print axioms maskLower
#print axioms splitDirections
#print axioms gaussianCancellation
#print axioms entropyInput
#print axioms KLterm
#print axioms KLnonneg
#print axioms entropyResidual
#print axioms condCovBound
#print axioms predictLinear
#print axioms meanSquare
#print axioms oneResidual
#print axioms logSlope
#print axioms smallMinimum
#print axioms largeMinimum
#print axioms minimizer
#print axioms entropySum
#print axioms centeredRankOne
#print axioms errorEnvelope
#print axioms mixedDerivative
#print axioms inverseGradient
#print axioms overlapSplit
#print axioms reflectedCost
#print axioms capGap
#print axioms saturatedMass
#print axioms capSignal
#print axioms capCoefficient
#print axioms keptMass
#print axioms cappedDensity
#print axioms incidenceMean
#print axioms incidenceMass
#print axioms incidenceGap
#print axioms incidenceSharp
#print axioms tvSquare
#print axioms tvBound
#print axioms faceCount
#print axioms greenRecurrence
#print axioms gaussianElimination
#print axioms normalGradient
#print axioms traceScale
#print axioms transverseBound
#print axioms perLine
#print axioms harmonicDifference
#print axioms scoreDrop
#print axioms scoreSmall
#print axioms scoreLarge
#print axioms scoreMinimizer
#print axioms scoreTail
#print axioms deficit
#print axioms cumulative
#print axioms oneExtraRow
#print axioms capRow
#print axioms cycleLength
#print axioms cycleLoss
#print axioms markovSplit
#print axioms dropEnds
#print axioms twoGrams
#print axioms internalRow
#print axioms pairRatio
#print axioms eightLoss
#print axioms middleBad
#print axioms middleCross
#print axioms twoSpectra
#print axioms twoSquares
#print axioms middleCapGap

#print axioms jointCorrection
#print axioms jointMMSE
#print axioms jointAB
#print axioms jointSaving
#print axioms jointEntropy
#print axioms jointTilt
#print axioms jointFour
#print axioms jointBasis
#print axioms jointOrder

#print axioms swapDom
#print axioms swapProj
#print axioms swapGaussian
#print axioms swapOuter
#print axioms swapTail

end Response199
