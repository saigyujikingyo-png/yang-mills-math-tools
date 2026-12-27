import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite algebra behind NCB1–34. The continuous integral and the
   identification of the Wilson conditional laws are proved in the note. -/
noncomputable section
namespace Cells221
open Finset Real

section Source
variable {ι : Type*}

theorem probabilityStep (p q r s : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hr : 0 < r) (hs : 0 < s) :
    log (p * r / (q * s)) = log (p / q) + log (r / s) := by
  rw [Real.log_div (by positivity) (by positivity), Real.log_mul hp.ne' hr.ne',
      Real.log_mul hq.ne' hs.ne', Real.log_div hp.ne' hq.ne', Real.log_div hr.ne' hs.ne']
  ring

theorem dividedBounds {x y d : ℝ} (hx : 0 < x) (hy : 0 < y)
    (hd : d < 1) (hlo : 1 - d ≤ y) (hhi : x ≤ 1 + d) :
    x / y ≤ (1+d) / (1-d) := by
  have ha : x*(1-d) ≤ x*y := mul_le_mul_of_nonneg_left hlo hx.le
  have hb : x*y ≤ (1+d)*y := mul_le_mul_of_nonneg_right hhi hy.le
  apply (div_le_div_iff₀ hy (by linarith : 0 < 1-d)).mpr
  exact ha.trans hb

theorem heatDrift (p q c : ℝ) :
    ((- (1+c) * p^2 + c * q^2) + ((1+c)*p-c*q)^2)/2 =
    c*(1+c) * ((p-q)^2/2) := by ring

theorem heatSum (S : Finset ι) (p q : ι → ℝ) (c : ℝ) :
    (∑ i ∈ S, ((- (1+c) * (p i)^2 + c * (q i)^2) +
               ((1+c)*p i-c*q i)^2)/2) =
     c*(1+c)*(∑ i ∈ S, (p i-q i)^2/2) := by
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl (fun i _ => heatDrift (p i) (q i) c)

theorem gaussianShift (y u t : ℝ) :
    -(y-t*u)^2/2 + y^2/2 = t*y*u - t^2*u^2/2 := by ring

theorem positiveDrift (S : Finset ι) (p q : ι → ℝ) :
    0 ≤ ∑ i ∈ S, (p i-q i)^2/2 :=
  Finset.sum_nonneg (fun i _ => by positivity)

theorem productIncrement (a b c l m : ℝ) :
    c*l-c*(1+c)*a + (c*m-c*(1+c)*b) =
      c*(l+m)-c*(1+c)*(a+b) := by ring

theorem upperTail {i l r a e v u : ℝ} (h : i = l+r) (hr : r ≤ u)
    (he : 0 < e) (hi : i-a > e*a+v+u) :
    e*v < e*l-e*(1+e)*a := by
  have hs : v < l - (1+e)*a := by linarith
  nlinarith [mul_lt_mul_of_pos_left hs he]

theorem lowerTail {i l r a e v u : ℝ} (h : i = l+r) (hr : -u ≤ r)
    (he : 0 < e) (hi : a-i > e*a+v+u) :
    e*v < (-e)*l-(-e)*(1-e)*a := by
  have hs : v < (1-e)*a - l := by linarith
  nlinarith [mul_lt_mul_of_pos_left hs he]

theorem sampleComparison (i a u v e r : ℝ)
    (h1 : |i-a| ≤ e*a+v+r) (h2 : |u-i| ≤ v) :
    |u-a| ≤ e*a+2*v+r := by
  have h3 : |u-a| ≤ |u-i|+|i-a| := abs_sub_le _ _ _
  linarith

theorem subsetPrice (i a : ℝ) :
    ((-(1/3:ℝ))*i-(-(1/3:ℝ))*(1-(1/3:ℝ))*a + i/3)/2 = a/9 := by
  ring

theorem singleTilt (S : Finset ι) (p q r : ι → ℝ)
    (hq : ∀ i ∈ S, 0 < q i) (hp : ∀ i ∈ S, p i = q i)
    (hr : ∑ i ∈ S, r i = 1) : ∑ i ∈ S, p i * (r i/q i) = 1 := by
  calc
    _ = ∑ i ∈ S, r i := by
      apply Finset.sum_congr rfl
      intro i hi
      rw [hp i hi]
      have hd := hq i hi
      field_simp
    _ = 1 := hr

theorem varianceBound {s d w : ℝ} (hs : 0 < s)
    (hd : 0 ≤ d) (hw : s*w+d = 1) : w ≤ 1/s := by
  apply (le_div_iff₀ hs).mpr
  linarith

theorem traceLipschitz {x y t B : ℝ} (ht : 0 < t)
    (hu : t*x ≤ y+B) (hl : y-B ≤ t*x) :
    |x-y/t| ≤ B/t := by
  rw [abs_le]
  constructor <;> field_simp <;> linarith

theorem radialCovariance (m : ℝ) : 1-m^2 ≤ 2*(1-m) := by
  nlinarith [sq_nonneg (1-m)]

theorem axisRadius {s b : ℝ} (hb : 24*b ≤ s) :
    s/4 ≤ s/2-6*b := by linarith

theorem areaTail (s b : ℝ) (hs : 0 < s) :
    (12*b*(3/(s/4)))^2 = (144*b)^2/s^2 := by
  field_simp
  ring

theorem maxwellArea (a b y t w : ℝ) (ht : 0 ≤ t) (hw : 0 < w) :
    ((a+w*y)/(1+t*w) - (b+w*y)/(1+t*w))^2 = (a-b)^2/(1+t*w)^2 := by
  have hp : 0 < 1+t*w := by positivity
  field_simp
  ring
end Source

section Chain
variable {ι : Type*}

theorem pairExpansion (r d s e : ℝ) :
    ((r+d)*(s+e)+(r-d)*(s-e))/2 = r*s+d*e := by ring

theorem splitNorm (r d : ℝ) :
    ((r+d)^2+(r-d)^2)/2 = r^2+d^2 := by ring

theorem projectDirection (a b : ℝ) (h : b^2 ≤ 1-a^2) :
    a^2 ≤ 1-b^2 := by linarith

theorem jointTurn {x y : ℝ} (h : x ≤ y) :
    x/2 ≤ -x/4 + 3*y/4 := by linarith

theorem shortWindow {x y z b : ℝ} (hb : 0 ≤ b) (h : x+y+z ≤ 13/5) :
    b*x/2+b*y/2+b*z/2 ≤ 13*b/10 := by
  nlinarith [mul_le_mul_of_nonneg_left h hb]

theorem ampleDifference {x y z d : ℝ} (hx : x ≤ d) (hy : y ≤ d)
    (hz : z ≤ 1) (h : 13/5 < x+y+z) : 4/5 < d := by linarith

theorem averageDeficit {x y r s : ℝ} (ha : x^2+r^2 = 1) (hb : y^2+s^2 = 1) :
    (r^2+s^2)/2 ≤ 1-x*y := by
  nlinarith [sq_nonneg (x-y)]

theorem manyBlocks {S : Finset ι} (w : ι → ℝ)
    (hc : S.card = 32) (h : ∀ j ∈ S, w j ≤ 3-13/5) :
    (∑ j ∈ S, w j) ≤ 64/5 := by
  calc
    _ ≤ ∑ _j ∈ S, ((3:ℝ)-13/5) := Finset.sum_le_sum h
    _ = 64/5 := by rw [Finset.sum_const, hc]; norm_num

theorem localField {x d b : ℝ} (hd : 4/5 < d) (hb : 0 ≤ b)
    (hx : x*d ≤ 2*b) : x ≤ 5*b/2 := by
  by_contra! h
  nlinarith [mul_lt_mul_of_pos_right h (show 0 < d by linarith)]

theorem twoVariations (x y : ℝ) : -(x*y) ≤ (x^2+y^2)/2 := by
  nlinarith [sq_nonneg (x+y)]

theorem projectionLoss {b w q : ℝ} (hw : 0 ≤ w) (hq : q ≤ 5*b/2) :
    (q+b)*w/3 ≤ 7*b*w/6 := by
  nlinarith [mul_le_mul_of_nonneg_right hq hw]

theorem sumOverWindows (S T : Finset ι) (a : ι → ι → ℝ) (w : ι → ℝ)
    (hw : ∀ i ∈ S, 0 ≤ w i) (ha : ∀ i ∈ S, (∑ j ∈ T, a i j) ≤ 4) :
    (∑ j ∈ T, ∑ i ∈ S, a i j * w i) ≤ 4*∑ i ∈ S, w i := by
  rw [Finset.sum_comm, Finset.mul_sum]
  exact Finset.sum_le_sum fun i hi => by
    rw [← Finset.sum_mul]
    exact mul_le_mul_of_nonneg_right (ha i hi) (hw i hi)

theorem cosineBound {x : ℝ} (hx : 0 ≤ x) (h : 4*x^2 = 2+√2) :
    923/1000 < x := by
  have hsq : (√2 : ℝ)^2 = 2 := by
    rw [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]
  have hp : (0:ℝ) ≤ √2 := Real.sqrt_nonneg _
  have ht : (141:ℝ)/100 < √2 := by nlinarith
  by_contra! h'
  nlinarith

theorem eightSteps {x r : ℝ} (hc : 923/1000 < x) (hr : r ≤ 64/5) :
    8*(1-x)+7/6*(4*r/89) < 13/10 := by linarith

theorem largeSite {s b : ℝ} (hs : 8*b ≤ s) : 6*b ≤ s-2*b := by
  linarith

theorem oneLargeTilt (b : ℝ) (hb : 0 < b) :
    (2*b)^2*(3/(6*b)) = 2*b := by field_simp; ring

theorem coupledDiameter {m b e : ℝ} (h : m ≤ 13*b/10) :
    2*m+e ≤ (13/5)*b+e := by linarith

theorem contractionGap (x : ℝ) (hx : 1 ≤ x) :
    (x-1)/(x+1) ≤ 1-1/x := by
  have h0 : 0 < x := by linarith
  field_simp
  linarith

theorem gaussianDecouple (b x : ℝ) :
    -b + b*(1+1+2*x)/2 = b*x := by ring

theorem slopeCheck {p : ℝ} (hp : 314/100 ≤ p) :
    13/10*(11/(3*p^2)) < 49/100 ∧ 13/5*(11/(3*p^2)) < 98/100 := by
  have hp' : 0 < p := by linarith
  constructor <;> field_simp <;> nlinarith

end Chain

section Band

theorem swapReference (p q x y r : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hx : 0 < x) (hy : 0 < y) (hr : 0 < r) :
    log (p/(x*y/r)) - log q = log (p*r/(x*y*q)) := by
  rw [Real.log_div hp.ne' (by positivity),
      Real.log_div (by positivity) hr.ne',
      Real.log_div (by positivity) (by positivity),
      Real.log_mul (by positivity) hq.ne', Real.log_mul hp.ne' hr.ne']
  ring

theorem endpointSplit {w j x y u v t : ℝ}
    (h₁ : t = w+u+v) (h₂ : t = j+x+y) :
    w-j = x+y-u-v := by linarith

theorem forwardBound {w j x y u v l d r : ℝ} (h : w-j = x+y-u-v)
    (hx : x ≤ l+2*d+2*r) (hy : y ≤ l+2*d+2*r)
    (hu : -r ≤ u) (hv : -r ≤ v) :
    w ≤ j+2*l+4*d+6*r := by linarith

theorem reverseAlgebra (a b c d e f g h : ℝ) :
    (a+b-c-d) + (e+h-f-g) - (a+h-c-g) - (e+b-f-d) = 0 := by ring

theorem reverseBound {j w l x a b c d e f g r : ℝ}
    (h : j = x+w-a-b-c-d-e-f-g) (hx : x ≤ l+2*r)
    (ha : -r ≤ a) (hb : -r ≤ b) (hc : -r ≤ c)
    (hd : -r ≤ d) (he : -r ≤ e) (hf : -r ≤ f) (hg : -r ≤ g) :
    j ≤ w+l+9*r := by linarith

theorem bothArcs {w j d x y u v r : ℝ} (h : w-j = x+y-u-v)
    (hx : x ≤ d) (hy : y ≤ d) (hu : -r ≤ u) (hv : -r ≤ v) :
    w ≤ j+2*d+2*r := by linarith

end Band

section Strong
variable {ι : Type*}

theorem strongProjection {b t c d : ℝ} (ht : c ≤ t)
    (hc : 7*b/4 ≤ c) (hd : d ≤ 3*b/16) :
    53*b/16 ≤ t+c-d := by linarith

theorem fourFaces {a b c d w : ℝ} (hw : 0 ≤ w) (ha : 53*w/16 ≤ a)
    (hb : 53*w/16 ≤ b) (hc : 53*w/16 ≤ c) (hd : 53*w/16 ≤ d) :
    12*w ≤ a+b+c+d := by linarith

theorem localResponse {b h : ℝ} (hb : 0 < b) (hh : 12*b ≤ h) :
    b*(3/(h-2*b)) ≤ 3/10 := by
  have hp : 0 < h-2*b := by linarith
  rw [← mul_div_assoc]
  apply (div_le_iff₀ hp).mpr
  linarith

theorem inwardStep {a b c : ℝ} (ha : 0 ≤ a) (hb : b = (3/5)*a)
    (hc : c = (3/5)*b) : (3/10)*(a+c) ≤ b := by linarith

theorem rowMotion {x y z b r : ℝ} (hb : 0 ≤ b)
    (h : y ≤ (1-1/r)*x+(3/10/r)*z) :
    b*y ≤ (1-1/r)*(b*x)+(3/10/r)*(b*z) := by
  have h' := mul_le_mul_of_nonneg_left h hb
  have he : b*((1-1/r)*x+(3/10/r)*z) =
      (1-1/r)*(b*x)+(3/10/r)*(b*z) := by ring
  rw [← he]
  exact h'

theorem weightMotion {x y z w r : ℝ} (hr : 0 < r)
    (hs : y ≤ (1-1/r)*x+(3/10/r)*z) (h : 3/10*(z+2*w) ≤ x) :
    y+(6/10/r)*w ≤ x := by
  calc
    _ ≤ (1-1/r)*x+(3/10/r)*z+(6/10/r)*w := add_le_add_left hs _
    _ ≤ x := by
      field_simp
      linarith

theorem telescopeStrong (S : Finset ι) (p q u v : ι → ℝ)
    (h : ∀ i ∈ S, p i ≤ q i+(u i-v i)) :
    (∑ i ∈ S, p i) ≤ (∑ i ∈ S, q i)+(∑ i ∈ S, u i)-(∑ i ∈ S, v i) := by
  rw [add_sub_assoc, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
  exact Finset.sum_le_sum h

theorem stripZeros (h m r : ℝ) (hm : 0 < m)
    (hh : h-1 ≤ (m-1)+m*r) : (h-m)/m ≤ r := by
  apply (div_le_iff₀ hm).mpr
  linarith

theorem tailSlope (m b a : ℝ) (h : a+6 < m*b/256) :
    3-m*b/256 < -a-3 := by linarith

theorem projectiveRecord (i j a b u v r : ℝ)
    (hi : i = j+a+b) (ha : a ≤ u+r/2) (hb : b ≤ v+r/2) :
    i ≤ j+(u+v)+r := by linarith

theorem projectiveOther (i j a b r : ℝ)
    (hi : i = j+a+b) (ha : -r/2 ≤ a) (hb : -r/2 ≤ b) :
    j ≤ i+r := by linarith

end Strong

section Boundary
variable {ι κ : Type*}

theorem armDecomposition (w t l r p m a b : ℝ)
    (hl : 0 < l) (hr : 0 < r) (hp : 0 < p)
    (hm : 0 < m) (ha : 0 < a) (hb : 0 < b) :
    t*w/(l*r) = (t*p/(a*b))*(m*a/(p*l))*(w*b/(m*r)) := by
  field_simp

theorem fiberNorm (S : Finset ι) (q : ι → ℝ) (w : ℝ)
    (hw : 0 < w) (hs : ∑ i ∈ S, q i = w) :
    ∑ i ∈ S, q i / w = 1 := by rw [← Finset.sum_div, hs, div_self hw.ne']

theorem compressionCell {x y p q r : ℝ} (hx : 0 < x) (hy : 0 < y)
    (hp : 0 < p) (hq : 0 < q) :
    (√(x/p)) * (r/(√x*√y)) * (√(y/q)) = r/(√p*√q) := by
  rw [Real.sqrt_div hx.le, Real.sqrt_div hy.le]
  field_simp

theorem compressionSum (S : Finset ι) (T : Finset κ) (x : ι → ℝ)
    (y : κ → ℝ) (v : ι → κ → ℝ) (p q : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hx : ∀ i ∈ S, 0 < x i) (hy : ∀ j ∈ T, 0 < y j) :
    (∑ i ∈ S, ∑ j ∈ T,
      √(x i/p)*(v i j/(√(x i)*√(y j)))*√(y j/q)) =
      (∑ i ∈ S, ∑ j ∈ T, v i j)/(√p*√q) := by
  rw [Finset.sum_div]
  apply Finset.sum_congr rfl
  intro i hi
  rw [Finset.sum_div]
  exact Finset.sum_congr rfl (fun j hj => compressionCell (hx i hi) (hy j hj) hp hq)

theorem ratioComparison {x y a i j e v : ℝ}
    (hx : |x-i| ≤ v) (hy : |y-j| ≤ v) (ha : |(i-j)-a| ≤ e*a+v) :
    |(x-y)-a| ≤ e*a+3*v := by
  obtain ⟨h1, h2⟩ := abs_le.mp hx
  obtain ⟨h3, h4⟩ := abs_le.mp hy
  obtain ⟨h5, h6⟩ := abs_le.mp ha
  exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem bothEnds (x y : ℝ) : (x/9+y/9)/2 = (x+y)/18 := by ring

end Boundary

end Cells221

#print axioms Cells221.probabilityStep
#print axioms Cells221.dividedBounds
#print axioms Cells221.heatDrift
#print axioms Cells221.heatSum
#print axioms Cells221.gaussianShift
#print axioms Cells221.positiveDrift
#print axioms Cells221.productIncrement
#print axioms Cells221.upperTail
#print axioms Cells221.lowerTail
#print axioms Cells221.sampleComparison
#print axioms Cells221.subsetPrice
#print axioms Cells221.singleTilt
#print axioms Cells221.varianceBound
#print axioms Cells221.traceLipschitz
#print axioms Cells221.radialCovariance
#print axioms Cells221.axisRadius
#print axioms Cells221.areaTail
#print axioms Cells221.maxwellArea
#print axioms Cells221.pairExpansion
#print axioms Cells221.splitNorm
#print axioms Cells221.projectDirection
#print axioms Cells221.jointTurn
#print axioms Cells221.shortWindow
#print axioms Cells221.ampleDifference
#print axioms Cells221.averageDeficit
#print axioms Cells221.manyBlocks
#print axioms Cells221.localField
#print axioms Cells221.twoVariations
#print axioms Cells221.projectionLoss
#print axioms Cells221.sumOverWindows
#print axioms Cells221.cosineBound
#print axioms Cells221.eightSteps
#print axioms Cells221.largeSite
#print axioms Cells221.oneLargeTilt
#print axioms Cells221.coupledDiameter
#print axioms Cells221.contractionGap
#print axioms Cells221.gaussianDecouple
#print axioms Cells221.slopeCheck
#print axioms Cells221.swapReference
#print axioms Cells221.endpointSplit
#print axioms Cells221.forwardBound
#print axioms Cells221.reverseAlgebra
#print axioms Cells221.reverseBound
#print axioms Cells221.bothArcs
#print axioms Cells221.strongProjection
#print axioms Cells221.fourFaces
#print axioms Cells221.localResponse
#print axioms Cells221.inwardStep
#print axioms Cells221.rowMotion
#print axioms Cells221.weightMotion
#print axioms Cells221.telescopeStrong
#print axioms Cells221.stripZeros
#print axioms Cells221.tailSlope
#print axioms Cells221.projectiveRecord
#print axioms Cells221.projectiveOther
#print axioms Cells221.armDecomposition
#print axioms Cells221.fiberNorm
#print axioms Cells221.compressionCell
#print axioms Cells221.compressionSum
#print axioms Cells221.ratioComparison
#print axioms Cells221.bothEnds
