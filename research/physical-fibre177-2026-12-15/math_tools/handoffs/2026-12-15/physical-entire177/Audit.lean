import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/- DE1–79. Finite scalar and finite sum implications only.
   Analytic and physical assumptions are not formalized. -/
namespace Entire177
open Finset

section Retention

theorem resolventSquare (x u a : ℝ) (hx : 0 ≤ x) :
    (a-u)^2+x*u^2 = a^2*x/(1+x)+(1+x)*(u-a/(1+x))^2 := by
  have hp : 0 < 1+x := by linarith
  field_simp
  ring

theorem cutoffCost (t a b : ℝ) (ht : 1 ≤ t) (ha : 0 ≤ a) :
    a+b ≤ t*a+b := by nlinarith

theorem wedgeMass (p s : ℝ) : (p-s)-(s-p) = 2*(p-s) := by ring

theorem mismatchCharged (u v w p : ℝ)
    (h : u+v+w = p) (hw : 0 ≤ w) :
    p-2*(v+w) ≤ u-v := by linarith

theorem orientedSeparation (x a b r : ℝ)
    (sep : 2*r < x) (tri : x ≤ a+b) (ha : a ≤ r) : r < b := by
  linarith

theorem rowCauchy (d b signal loss : ℝ)
    (hd : 0 ≤ d) (hs : signal^2 ≤ (2*d)*loss)
    (hl : loss ≤ 2*b) : signal^2 ≤ 4*d*b := by
  nlinarith [mul_le_mul_of_nonneg_left hl hd]

theorem orientedSquare (q e d b z : ℝ)
    (hl : 2*(q-2*e) ≤ z) (hu : z^2 ≤ 4*d*b)
    (hd : 0 ≤ d) (hb : 0 ≤ b) :
    (max 0 (q-2*e))^2 ≤ d*b := by
  rcases le_total 0 (q-2*e) with h | h
  · rw [max_eq_right h]
    have hh : 0 ≤ 2*(q-2*e) := by linarith
    nlinarith only [mul_self_le_mul_self hh hl, hu]
  · rw [max_eq_left h]
    simpa using mul_nonneg hd hb

theorem orientedLoss (q e d b : ℝ) (hq : 0 ≤ q) (he : 0 ≤ e)
    (hb : q ≤ b) (hp : 0 < b) (hd : 0 ≤ d)
    (h : (max 0 (q-2*e))^2 ≤ d*b) : q^2/b-4*e ≤ d := by
  apply sub_le_iff_le_add.mpr
  apply (div_le_iff₀ hp).mpr
  rcases le_total 0 (q-2*e) with hz | hz
  · rw [max_eq_right hz] at h
    nlinarith only [h, sq_nonneg e, mul_le_mul_of_nonneg_left hb he]
  · have hs := mul_le_mul_of_nonneg_left hz hq
    nlinarith only [hs, mul_le_mul_of_nonneg_left hb he,
                      mul_nonneg hd hp.le, mul_nonneg hq he]

theorem diagonalBound (q v : ℝ) (hq : 0 ≤ q)
    (hv : q ≤ v) (hp : 0 < v) : q^2/v ≤ q := by
  apply (div_le_iff₀ hp).mpr
  nlinarith [mul_le_mul_of_nonneg_left hv hq]

theorem overlapTangent (q b x : ℝ) (hb : 0 < b) :
    2*x*q-x^2*b ≤ q^2/b := by
  apply (le_div_iff₀ hb).mpr
  nlinarith only [sq_nonneg (q-b*x)]

theorem packedLower {ι : Type*} (s : Finset ι) (a b : ι → ℝ)
    (hb : ∀ i ∈ s, 0 < b i) (d : ℝ) (hd : 0 < d)
    (hm : ∑ i ∈ s, b i ≤ d) :
    (∑ i ∈ s, a i)^2/d ≤ ∑ i ∈ s, (a i)^2/(b i) := by
  let x := (∑ i ∈ s, a i)/d
  have bound : (∑ i ∈ s, (2*x*a i-x^2*b i)) ≤ ∑ i ∈ s, (a i)^2/b i := by
    apply Finset.sum_le_sum
    intro i hi
    exact overlapTangent _ _ _ (hb i hi)
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum] at bound
  have upper := mul_le_mul_of_nonneg_left hm (sq_nonneg x)
  have eq : (∑ i ∈ s, a i)^2/d =
      2*x*(∑ i ∈ s, a i)-x^2*d := by
    dsimp [x]
    field_simp
    ring
  rw [eq]
  linarith

theorem chargeRows {ι : Type*} (s : Finset ι) (w d q e : ι → ℝ)
    (c : ℝ) (hw : ∀ i ∈ s, 0 ≤ w i ∧ w i ≤ c)
    (he : ∀ i ∈ s, 0 ≤ e i)
    (hd : ∀ i ∈ s, q i - 4*e i ≤ d i) :
    (∑ i ∈ s, w i*q i) - 4*c*(∑ i ∈ s, e i) ≤ ∑ i ∈ s, w i*d i := by
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
  apply Finset.sum_le_sum
  intro i hi
  nlinarith only [mul_le_mul_of_nonneg_left (hd i hi) (hw i hi).1,
                  mul_le_mul_of_nonneg_right (hw i hi).2 (he i hi)]

end Retention

section Interpolation

theorem positiveAxis (r cosT z : ℝ)
    (hr : 0 ≤ r) (hc : cosT ≤ 1) (h : z = r*cosT)
    (hz : 6/5 ≤ z) : 6/5 ≤ r := by
  nlinarith [mul_le_mul_of_nonneg_left hc hr]

theorem radialCost (b r : ℝ) (hb : 0 ≤ b) (hr : 6/5 ≤ r) :
    b/(1+b*r) ≤ 5/6 := by
  have pos : 0 < 1+b*r := by nlinarith
  apply (div_le_iff₀ pos).mpr
  nlinarith

theorem costOnBadEdge (b r : ℝ) (hb : 1 ≤ b) (hr : r ≤ 6) :
    b*(1+b*r) ≤ 7*b^2 := by
  nlinarith only [hb, mul_le_mul_of_nonneg_left hr (sq_nonneg b), sq_nonneg (b-1)]

theorem radialIntegralScale (a t s : ℝ) (hs : 0 ≤ s)
    (h : 1 ≤ a*t^2) : s ≤ (a*t*s)*t := by
  nlinarith only [mul_le_mul_of_nonneg_right h hs]

theorem twoScales (x y : ℝ) :
    (x+y)^2 ≤ 2*(x^2+y^2) := by nlinarith [sq_nonneg (x-y)]

theorem orthogonalArc (a b c d : ℝ) (h : c^2+d^2=1) :
    (a*c+b*d)^2+(b*c-a*d)^2 = a^2+b^2 := by
  calc
    _ = (a^2+b^2)*(c^2+d^2) := by ring
    _ = _ := by rw [h, mul_one]

theorem reversedTangent (a b c d : ℝ) :
    b*c-a*d = -(a*d-b*c) := by ring

theorem highResolvent (x s t : ℝ) (hx : t ≤ x) (ht : 0 < t)
    (hs : 0 < s) : x/(1+s*x)^2 ≤ 1/(t*s^2) := by
  have px : 0 < x := lt_of_lt_of_le ht hx
  have pd : 0 < 1+s*x := by nlinarith
  apply (div_le_div_iff₀ (sq_pos_of_pos pd) (mul_pos ht (sq_pos_of_pos hs))).mpr
  have h1 := mul_le_mul_of_nonneg_right hx (mul_nonneg px.le (sq_nonneg s))
  nlinarith only [h1, mul_pos hs px]

theorem lowResolvent (x : ℝ) (hx : 0 ≤ x) :
    x/(1+x)^2 ≤ 1/4 := by
  have p : 0 < 1+x := by linarith
  apply (div_le_iff₀ (sq_pos_of_pos p)).mpr
  nlinarith [sq_nonneg (x-1)]

theorem arcExpectedZero (x y : ℝ) (hs : x = y) (hr : x = -y) :
    x=0 := by linarith

theorem forwardBackwardSplit (j a : ℝ) : (j-a)+a = j := by ring

theorem splitVariance (v a : ℝ) :
    (v-2*a*a+a^2)+a^2 = v := by ring

theorem centeredAntiSum {ι : Type*} (s : Finset ι)
    (w : ι → ℝ) (j : ι → ι → ℝ)
    (h : ∀ a ∈ s, ∀ b ∈ s, j a b = -j b a) :
    (∑ a ∈ s, ∑ b ∈ s, w a*w b*j a b) = 0 := by
  have he : (∑ a ∈ s, ∑ b ∈ s, w a*w b*j a b) =
      -(∑ b ∈ s, ∑ a ∈ s, w b*w a*j b a) := by
    conv_lhs => rw [Finset.sum_comm]
    rw [← Finset.sum_neg_distrib]
    apply Finset.sum_congr rfl
    intro b hb
    rw [← Finset.sum_neg_distrib]
    apply Finset.sum_congr rfl
    intro a ha
    rw [h a ha b hb]
    ring
  linarith

theorem maxInterval (x y a b : ℝ) (hx : x^2 ≤ a) (hy : y^2 ≤ b) :
    (x-y)^2 ≤ 2*(a+b) := by nlinarith [sq_nonneg (x+y)]

theorem smallSteps (m b t : ℝ) (hm : 0 < m) (ht : t ≤ b*m) :
    t/m ≤ b := (div_le_iff₀ hm).mpr ht

end Interpolation

section Posterior

theorem commonClock (m v : ℝ) (h : v ≤ 2*m) :
    0 ≤ m-v/2 ∧ v/2+(m-v/2)=m := ⟨by linarith, by ring⟩

theorem twoLeakage (x y a : ℝ) (hx : x ≤ a) (hy : y ≤ a) :
    x+y ≤ 2*a := by linarith

theorem thresholdDropped (x t n : ℝ) (ht : n*x ≤ t)
    (hn : 0 < n) : x ≤ t/n := by
  apply (le_div_iff₀ hn).mpr
  linarith

theorem concaveSwitch (d x y : ℝ) (h : d ≤ 0) :
    d*(x-y)^2 ≤ 0 := mul_nonpos_of_nonpos_of_nonneg h (sq_nonneg _)

theorem minSwitch (x y dx dy : ℝ) :
    (x-y)*dx+(y-x)*dy = (x-y)*(dx-dy) := by ring

theorem superMass (f g m : ℝ) (h : 0 ≤ f-g-m) : g+m ≤ f := by
  linarith

theorem finiteMass {ι : Type*} (s : Finset ι)
    (f g w : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (h : ∀ i ∈ s, 0 ≤ f i - g i) :
    ∑ i ∈ s, w i * g i ≤ ∑ i ∈ s, w i * f i := by
  apply Finset.sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_left (by linarith [h i hi]) (hw i hi)

theorem allSmall {ι : Type*} (s : Finset ι)
    (f : ι → ℝ) (t : ℝ) (hs : ∀ i ∈ s, f i ≤ t)
    (h : ∑ i ∈ s, f i = 1) :
    ∑ i ∈ s, min (f i) t = 1 := by
  rw [← h]
  apply Finset.sum_congr rfl
  intro i hi
  exact min_eq_left (hs i hi)

theorem posteriorTail (u v t : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (ht : 0 < t) : min u v ≤ min u t + (u*v)/t := by
  rcases le_total u t with h | h
  · rw [min_eq_left h]
    exact le_trans (min_le_left _ _)
      (le_add_of_nonneg_right (div_nonneg (mul_nonneg hu hv) ht.le))
  · rw [min_eq_right h]
    have h1 : v ≤ u*v/t := (le_div_iff₀ ht).mpr (by nlinarith)
    exact le_trans (min_le_right _ _) (le_trans h1 (le_add_of_nonneg_left ht.le))

theorem tailSum {ι : Type*} (s : Finset ι)
    (u v : ι → ℝ) (t : ℝ) (ht : 0 < t) (hu : ∀ i ∈ s, 0 ≤ u i)
    (hv : ∀ i ∈ s, 0 ≤ v i) :
    (∑ i ∈ s, min (u i) (v i)) ≤
       (∑ i ∈ s, min (u i) t) + (∑ i ∈ s, u i*v i/t) := by
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro i hi
  exact posteriorTail _ _ _ (hu i hi) (hv i hi) ht

theorem meetBound (t u v : ℝ) (hu : t < u) (hv : t < v) :
    t < min u v := lt_min hu hv

theorem maxCard (k t b : ℝ) (h : k*t^2 ≤ b) (ht : 0 < t) :
    k ≤ b/t^2 := (le_div_iff₀ (sq_pos_of_pos ht)).mpr h

theorem weightOne (t u : ℝ) (ht : 0 < t) (hu : t ≤ u) :
    min 1 (u/t) = 1 := min_eq_left ((le_div_iff₀ ht).mpr (by linarith))

theorem badCost (s t d : ℝ) (ht : t ≤ d^2*s) :
    s+t ≤ (1+d^2)*s := by nlinarith

end Posterior

section Marks

theorem logSource (j g p r v : ℝ) (h : j = v+2*g*p*r-g^2*p^2) :
    j+(g*p)^2/2 ≤ v+2*r^2 := by
  nlinarith only [h, sq_nonneg (g*p-2*r)]

theorem stepWeight (m t x z : ℝ) (ht : t ≤ m) (hx : 0 ≤ x) :
    z+t*x ≤ z+m*x := by nlinarith

theorem clockZeroLimit (s q : ℝ) (hs : 0 < s) (hq : 0 < q) :
    1/(s*(1/(4*q*s))^2) = 16*q^2*s := by
  field_simp
  ring

theorem clockTail (s q : ℝ) (hs : 0 < s) (hq : 0 < q) :
    2*q*(1/(4*q*s))-1/s = -1/(2*s) := by
  field_simp
  ring

theorem fixedFloor (x b r : ℝ) (hx : r ≤ x+b) (hb : b ≤ r/2) :
    r/2 ≤ x := by linarith

theorem logReserve (i r x z : ℝ) (hx : -(2*i-1)*r ≤ x) (hz : x-z ≤ r) :
    -2*i*r ≤ z := by linarith

theorem delayedCost (a t s : ℝ) (ha : 0 ≤ a)
    (hs : 0 ≤ s) (h : a*t ≤ s) : a*(t-s) ≤ s := by nlinarith

theorem overlapProduct (a b : ℝ) : min a b * max a b = a*b := by
  rcases le_total a b with h | h
  · rw [min_eq_left h, max_eq_right h]
  · rw [min_eq_right h, max_eq_left h, mul_comm]

theorem overlapUpper (a b : ℝ) : (max a b)^2 ≤ a^2+b^2 := by
  rcases le_total a b with h | h
  · rw [max_eq_right h]
    nlinarith [sq_nonneg a]
  · rw [max_eq_left h]
    nlinarith [sq_nonneg b]

theorem overlapMass (e w h c : ℝ) (he : 0 ≤ e) (hw : e ≤ w)
    (hc : 0 < c) (hh : w^2 ≤ h*c) : e^2/c ≤ h := by
  apply (div_le_iff₀ hc).mpr
  nlinarith only [mul_self_le_mul_self he hw, hh]

theorem coverCost (q a b : ℝ) (hq : 0 ≤ q) (ha : 0 ≤ a)
    (hb : 0 ≤ b) : q*a*b ≥ 0 := mul_nonneg (mul_nonneg hq ha) hb

theorem routeContradiction (a b d : ℝ) (ha : a ≤ 1)
    (hb : 1 ≤ d*b) (h : d*b < a) : False := by linarith

theorem colorSeparated (x y t a b : ℝ)
    (ha : a ≤ x) (hak : x < a+t) (hbk : y < b+t)
    (h : 4*t < y-x) : a+t < b := by linarith

theorem antiSum (x y p q e : ℝ) (h : x+y = 0)
    (hp : -e/2 ≤ x-p ∧ x-p ≤ e/2) (hq : -e/2 ≤ y-q ∧ y-q ≤ e/2) :
    -e ≤ p+q ∧ p+q ≤ e := by
  constructor <;> linarith [hp.1,hp.2,hq.1,hq.2]

theorem reverseRectangle (x y : ℝ) :
    ((1+x)/2)*((1-y)/2) = (1+x-y-x*y)/4 := by ring

theorem independentRectangle (u p e : ℝ)
    (h : p/4-e ≤ u) (hp : 1/4 ≤ p) : 1/16-e ≤ u := by linarith

theorem fixedPhase (x : ℝ) (h : x^2=1) :
    ((1+x)/2)*((1-x)/2)=0 := by nlinarith

end Marks

section Models

theorem visibleDirection (x y k : ℝ) :
    2*(x+y)-(1+k)*x-(1+k)*y=(1-k)*(x+y) := by ring

theorem hiddenDirection (x y k : ℝ) :
    2*(x-y)-(1-k)*x+(1-k)*y=(1+k)*(x-y) := by ring

theorem spectralWeight (x y k : ℝ) :
    ((x+y)+k*(x-y))/2=(1+k)/2*x+(1-k)/2*y := by ring

theorem twoComponentReturn (m a b : ℝ) :
    1/m+a/2+(1/2-1/m)*b=1+(a-1)/2+(1/2-1/m)*(b-1) := by ring

theorem rareTails (d a b : ℝ) (hd : d ≤ 1/4)
    (ha : a = 1-d+b) (hb : 0 ≤ b) : 3/4 ≤ a := by linarith

theorem alternateMass (q a b : ℝ) (ha : 3/4 ≤ a)
    (hq : q*b ≤ 1/4) (hp : 0 < 2*a*b+q*b^2) :
    b/4 ≤ a*b*((a*b)/(2*a*b+q*b^2)) := by
  rw [← mul_div_assoc]
  apply (le_div_iff₀ hp).mpr
  have base : 2*a+q*b ≤ 4*a^2 := by
    nlinarith only [ha, hq, sq_nonneg (a-3/4)]
  nlinarith only [mul_le_mul_of_nonneg_right base (sq_nonneg b)]

theorem selfMass (a b k : ℝ) (ha : 3/4 ≤ a) (hb : 0 < b)
    (hu : b ≤ 1/4) (hk : k*b ≤ 1/4) (hp : 0 < a^2+k*b^2) :
    b/4 ≤ a^2*(a^2/(a^2+k*b^2)) := by
  rw [← mul_div_assoc]
  apply (le_div_iff₀ hp).mpr
  have low : 9/16 ≤ a^2 := by nlinarith
  have bound : k*b^2 ≤ 1/16 := by
    nlinarith only [mul_le_mul_of_nonneg_right hk hb.le, hu]
  have step : b*(a^2+k*b^2) ≤ (a^2+1/16)/4 := by
    nlinarith only [mul_le_mul_of_nonneg_right hu hp.le, bound]
  nlinarith only [step, low, sq_nonneg (a^2-9/16)]

theorem refreshSplit (c x p : ℝ) :
    p*c + (1-p)*(c*x) = c*(1-(1-p)*(1-x)) := by ring

theorem refreshLoss (r p : ℝ) : 1-(p+(1-p)*r) = (1-p)*(1-r) := by ring

theorem sparseThreshold (g h : ℝ) (hg : 0 < g) (hgh : g < h) :
    0 < g ∧ g < h ∧ h < g+h := ⟨hg, hgh, by linarith⟩

theorem mismatchUnion (m e a : ℝ) :
    2*(3*m+1)*e^2+4*e+a = 6*m*e^2+2*e^2+4*e+a := by ring

theorem betaZero : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem thermalConvexity (x : ℝ) :
    (1+3*x)*(1+3*x^3)-(1+3*x^2)^2=3*x*(1-x)^2 := by ring

theorem centeredModes (x y : ℝ) (h : x^2+y^2=1) :
    x^2-1/2+(y^2-1/2)=0 := by linarith

end Models
end Entire177


namespace Entire177
open Finset
section ConditionalBits

theorem allOneStep (h p r c : ℝ) (hh : 0 ≤ h)
    (hp : p ≤ 2*r+2*h) (hr : r ≤ c) :
    (h+p)/2 ≤ 2*h+c := by linarith

theorem firstBit (u v w : ℝ) :
    (u-v)^2/4 + ((u+v)/2-w)^2 = ((u-w)^2+(v-w)^2)/2 := by ring

theorem jointBit (v z m : ℝ) :
    2*v+(2*z+2*m^2)/8 = 2*v+(z+m^2)/4 := by ring

theorem jointBitBounds (v z m : ℝ) (hv : 0 ≤ v) (hz : m^2 ≤ z) :
    v+z/4 ≤ 2*v+(z+m^2)/4 ∧ 2*v+(z+m^2)/4 ≤ 2*(v+z/4) := by
  constructor <;> nlinarith [sq_nonneg m]

theorem oddBlock (a b d : ℝ) :
    ((1-d)*a+d*b+a)/2 = (1-d/2)*a+(d/2)*b ∧
    ((1-d)*a+d*b+(b-b)/2)/2 = (1-d)/2*a+(d/2)*b := by
  constructor <;> ring

theorem oddCharacteristic (x d : ℝ) :
    (1-d/2-x)*(d/2-x)-d/2*((1-d)/2)=x^2-x+d/4 := by ring

theorem oddRates (u d : ℝ) (hu : u^2=1-d) :
    ((1+u)/2)^2-(1+u)/2+d/4=0 ∧
    ((1-u)/2)^2-(1-u)/2+d/4=0 := by
  constructor <;> nlinarith

theorem oddRationalized (z u d : ℝ) (hz : z^2=(1+u)/2) (hu : u^2=1-d) :
    (1-z)*(1+z)*(1+u)*2 = d := by
  calc
    _ = (1-z^2)*(1+u)*2 := by ring
    _ = _ := by rw [hz]; nlinarith

theorem gateFlow (x y d : ℝ) (hx : d/2 ≤ x) (hy : d/2 ≤ y) (hd : 0 ≤ d) :
    d^2/32 ≤ x*y/8 := by
  have nz : 0 ≤ d/2 := by linarith
  nlinarith only [mul_le_mul hx hy nz (nz.trans hx)]

theorem ladderGap (x v g d : ℝ) (hv : v ≤ 4*x)
    (hg : (d^2/32)*x ≤ g) : d^2/128*v ≤ g := by
  nlinarith only [hg, mul_le_mul_of_nonneg_left hv (sq_nonneg d)]

end ConditionalBits

section Resistance

theorem pairRange (z t a b : ℝ)
    (hz : 0 < z) (ha : z < 2*a) (hu : 0 < t-z) (hb : t-z < 2*b) :
    max 0 (t-2*b) < z ∧ z < min (2*a) t := by
  exact ⟨max_lt hz (by linarith), lt_min ha (by linarith)⟩

theorem weightedMode (t p q e : ℝ) (hp : p ≤ q) (ht : 0 ≤ t) (he : 0 ≤ e) :
    p*(t*e) ≤ t*(q*e) := by
  nlinarith only [mul_le_mul_of_nonneg_right hp (mul_nonneg ht he)]

theorem modalLength (t h q : ℝ) (h1 : h ≤ t)
    (ht : 0 ≤ t) (hq : 0 ≤ q) : h*(t*q) ≤ t^2*q := by
  nlinarith only [mul_le_mul_of_nonneg_right h1 (mul_nonneg ht hq)]

theorem pairCost (x y e : ℝ) (he : 0 ≤ e) :
    (x+y)^2*e ≤ 2*(x^2+y^2)*e :=
  mul_le_mul_of_nonneg_right (twoScales x y) he

theorem summedFactor {ι : Type*} (s : Finset ι) (p z : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, p i * p j * (z i + z j)) =
      2*(∑ i ∈ s, p i)*(∑ j ∈ s, p j*z j) := by
  have split : ∀ i ∈ s, ∑ j ∈ s, p i * p j * (z i + z j) =
      p i*z i*(∑ j ∈ s, p j) + p i*(∑ j ∈ s, p j*z j) := by
    intro i _
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro j _
    ring
  rw [Finset.sum_congr rfl split, Finset.sum_add_distrib,
    ← Finset.sum_mul, ← Finset.sum_mul]
  ring

theorem truncatedInverse (w t : ℝ) (ht : 0 ≤ t) (hu : w*t ≤ 1) :
    w*t^2 ≤ t := by
  nlinarith only [mul_le_mul_of_nonneg_right hu ht]

theorem interpolationCost (w t v : ℝ) (_hv : 0 < v)
    (h : w*t^2 ≤ t) : w*(t/v)^2 ≤ t/v^2 := by
  rw [div_pow, ← mul_div_assoc]
  exact div_le_div_of_nonneg_right h (sq_nonneg v)

theorem inversePacking {ι : Type*} (s : Finset ι) (len inv : ι → ℝ)
    (hi : ∀ i ∈ s, 0 < inv i) (d : ℝ) (hd : 0 < d)
    (h : ∑ i ∈ s, inv i ≤ d) :
    (∑ i ∈ s, len i)^2/d ≤ ∑ i ∈ s, (len i)^2/(inv i) :=
  packedLower s len inv hi d hd h

theorem retainedLength (h d r : ℝ) (hd : 0 < d)
    (hh : d ≤ h) (hr : 16*r ≤ d) : h/2 ≤ h-2*r*(h/d+3) := by
  have hg : 0 ≤ h/d+3 := by
    have : 0 ≤ h/d := div_nonneg (hd.le.trans hh) hd.le
    linarith
  have eq : d*(h/d+3) = h+3*d := by field_simp
  nlinarith only [mul_le_mul_of_nonneg_right hr hg, eq, hh]

theorem reciprocalResistance (h l w r : ℝ)
    (hh : 0 < h) (hr : 0 < r) (hl : h/2 ≤ l) (hc : l^2 ≤ w*r) :
    1/r ≤ 4*w/h^2 := by
  apply (div_le_div_iff₀ hr (sq_pos_of_pos hh)).mpr
  have h0 : 0 ≤ h/2 := by linarith
  nlinarith only [hc, mul_self_le_mul_self h0 hl]

theorem reweightCharges (q d e : ℝ)
    (h : e ≤ q-d) : q-d+e ≤ 2*(q-d) := by linarith

theorem sourceValue (e r n v i : ℝ) (hn : 0 ≤ n) (_hv : 0 ≤ v)
    (h : i ≤ 4*e^2*r) : 4*v+4*n*i ≤ 4*v+16*n*e^2*r := by
  nlinarith only [mul_le_mul_of_nonneg_left h hn]

end Resistance

section Spherical
theorem singleWeight (M D v : ℝ) (hM : 0 < M) (hD : 1 < D)
    (hv : 0 ≤ v) : v/(M*D) ≤ v/(M*(D-1)) := by
  apply div_le_div_of_nonneg_left hv (mul_pos hM (by linarith))
  exact mul_le_mul_of_nonneg_left (by linarith) hM.le

theorem adjacentBridge (x y m : ℝ) :
    (x-y)^2 ≤ 2*((x-m)^2+(y-m)^2) := by
  nlinarith only [sq_nonneg (x+y-2*m)]

theorem blockScale (M D : ℝ) (hm : M ≠ 0) :
    (4/M)*(4*D)*(M*D)=16*D^2 := by field_simp; ring

theorem shiftedBridge (r p x y : ℝ) :
    (r+x)+(p+1+y)=(r+1+x)+(p+y) := by ring

theorem sphericalShift (x a : ℝ) (_hx : 0 ≤ x) (ha : x+1 ≤ a) :
    x*(2*a-x) ≤ (x+1)*(2*a-(x+1)) := by nlinarith

theorem bridgeRatio (x y w c : ℝ) (hw : 0 ≤ w) (hc : x ≤ c*y) :
    x*w ≤ c*(y*w) := by
  nlinarith only [mul_le_mul_of_nonneg_right hc hw]

theorem phaseRestriction (b d : ℝ) (hd : 2 ≤ d) (hb : 0 ≤ b) :
    (b+2)/(d-1) ≤ 2*(b+2)/d := by
  apply (div_le_div_iff₀ (by linarith) (by linarith)).mpr
  nlinarith

theorem bridgeScale (m d j : ℝ) (hm : m ≠ 0) :
    ((j*d)*j/m^2)*(m*d)^2 = j^2*d^3 := by field_simp

theorem clockSeparation (d e : ℝ) (hd : 0 < d) (he : 0 < e) :
    (d^3/e^2)/(d^2/e)=d/e := by field_simp

theorem orthogonalAverage (j : ℝ) (hj : 0 < j) :
    j*(1/j)^2=1/j := by field_simp

end Spherical
end Entire177



namespace Entire177

theorem hypergeometricSymmetry (k i b : ℝ) :
    (k-i)*(b-i)-(i+1)*(k-b+i+1)=(k+1)*(b-2*i-1) := by ring

theorem hypergeometricSpread (n k : ℝ) (hk : 1 ≤ k) :
    n*(2*k-n)/(4*(2*k-1)) ≤ k := by
  apply (div_le_iff₀ (by linarith)).mpr
  nlinarith [sq_nonneg (n-k), sq_nonneg (k-1)]

theorem binomialFlat (k i z : ℝ) (hi : 0 < i+1)
    (h : k-2*i-1 ≤ z*(i+1)) :
    (k-i)/(i+1) ≤ 1+z := by
  apply (div_le_iff₀ hi).mpr
  linarith

theorem envelopeClip (x y g r : ℝ) (hx : x ≤ r*y+g) (hg : 0 ≤ g) :
    x-min x (r*y) ≤ g := by
  rcases le_total x (r*y) with h | h
  · rw [min_eq_left h]
    linarith
  · rw [min_eq_right h]
    linarith

theorem envelopeRatio (x y r : ℝ) (hx : 0 ≤ x) (hr : 1 ≤ r) :
    min x (r*y) ≤ r*min y (r*x) := by
  rcases le_total y (r*x) with h | h
  · rw [min_eq_left h]
    exact min_le_right _ _
  · rw [min_eq_right h]
    have h0 : x ≤ r*x := by nlinarith
    have h1 : r*x ≤ r*(r*x) := by
      nlinarith only [mul_le_mul_of_nonneg_left h0 (show 0 ≤ r by linarith)]
    exact (min_le_left _ _).trans (h0.trans h1)

theorem massRatio (x y u v r : ℝ) (hy : 0 < y) (hv : 0 < v)
    (hx : 0 ≤ x)
    (h : x ≤ r*u) (hg : v ≤ r*y) : x^2/y ≤ r^3*(u^2/v) := by
  rw [← mul_div_assoc]
  apply (div_le_div_iff₀ hy hv).mpr
  have h1 := mul_self_le_mul_self hx h
  have h2 := mul_le_mul h1 hg hv.le (mul_self_nonneg (r*u))
  nlinarith only [h2]

end Entire177

#print axioms Entire177.resolventSquare
#print axioms Entire177.cutoffCost
#print axioms Entire177.wedgeMass
#print axioms Entire177.mismatchCharged
#print axioms Entire177.orientedSeparation
#print axioms Entire177.rowCauchy
#print axioms Entire177.orientedSquare
#print axioms Entire177.orientedLoss
#print axioms Entire177.diagonalBound
#print axioms Entire177.overlapTangent
#print axioms Entire177.packedLower
#print axioms Entire177.chargeRows
#print axioms Entire177.positiveAxis
#print axioms Entire177.radialCost
#print axioms Entire177.costOnBadEdge
#print axioms Entire177.radialIntegralScale
#print axioms Entire177.twoScales
#print axioms Entire177.orthogonalArc
#print axioms Entire177.reversedTangent
#print axioms Entire177.highResolvent
#print axioms Entire177.lowResolvent
#print axioms Entire177.arcExpectedZero
#print axioms Entire177.forwardBackwardSplit
#print axioms Entire177.splitVariance
#print axioms Entire177.centeredAntiSum
#print axioms Entire177.maxInterval
#print axioms Entire177.smallSteps
#print axioms Entire177.commonClock
#print axioms Entire177.twoLeakage
#print axioms Entire177.thresholdDropped
#print axioms Entire177.concaveSwitch
#print axioms Entire177.minSwitch
#print axioms Entire177.superMass
#print axioms Entire177.finiteMass
#print axioms Entire177.allSmall
#print axioms Entire177.posteriorTail
#print axioms Entire177.tailSum
#print axioms Entire177.meetBound
#print axioms Entire177.maxCard
#print axioms Entire177.weightOne
#print axioms Entire177.badCost
#print axioms Entire177.logSource
#print axioms Entire177.stepWeight
#print axioms Entire177.clockZeroLimit
#print axioms Entire177.clockTail
#print axioms Entire177.fixedFloor
#print axioms Entire177.logReserve
#print axioms Entire177.delayedCost
#print axioms Entire177.overlapProduct
#print axioms Entire177.overlapUpper
#print axioms Entire177.overlapMass
#print axioms Entire177.coverCost
#print axioms Entire177.routeContradiction
#print axioms Entire177.colorSeparated
#print axioms Entire177.antiSum
#print axioms Entire177.reverseRectangle
#print axioms Entire177.independentRectangle
#print axioms Entire177.fixedPhase
#print axioms Entire177.visibleDirection
#print axioms Entire177.hiddenDirection
#print axioms Entire177.spectralWeight
#print axioms Entire177.twoComponentReturn
#print axioms Entire177.rareTails
#print axioms Entire177.alternateMass
#print axioms Entire177.selfMass
#print axioms Entire177.refreshSplit
#print axioms Entire177.refreshLoss
#print axioms Entire177.sparseThreshold
#print axioms Entire177.mismatchUnion
#print axioms Entire177.betaZero
#print axioms Entire177.thermalConvexity
#print axioms Entire177.centeredModes
#print axioms Entire177.allOneStep
#print axioms Entire177.firstBit
#print axioms Entire177.jointBit
#print axioms Entire177.jointBitBounds
#print axioms Entire177.oddBlock
#print axioms Entire177.oddCharacteristic
#print axioms Entire177.oddRates
#print axioms Entire177.oddRationalized
#print axioms Entire177.gateFlow
#print axioms Entire177.ladderGap
#print axioms Entire177.pairRange
#print axioms Entire177.weightedMode
#print axioms Entire177.modalLength
#print axioms Entire177.pairCost
#print axioms Entire177.summedFactor
#print axioms Entire177.truncatedInverse
#print axioms Entire177.interpolationCost
#print axioms Entire177.inversePacking
#print axioms Entire177.retainedLength
#print axioms Entire177.reciprocalResistance
#print axioms Entire177.reweightCharges
#print axioms Entire177.sourceValue
#print axioms Entire177.singleWeight
#print axioms Entire177.adjacentBridge
#print axioms Entire177.blockScale
#print axioms Entire177.shiftedBridge
#print axioms Entire177.sphericalShift
#print axioms Entire177.bridgeRatio
#print axioms Entire177.phaseRestriction
#print axioms Entire177.bridgeScale
#print axioms Entire177.clockSeparation
#print axioms Entire177.orthogonalAverage
#print axioms Entire177.hypergeometricSymmetry
#print axioms Entire177.hypergeometricSpread
#print axioms Entire177.binomialFlat
#print axioms Entire177.envelopeClip
#print axioms Entire177.envelopeRatio
#print axioms Entire177.massRatio
