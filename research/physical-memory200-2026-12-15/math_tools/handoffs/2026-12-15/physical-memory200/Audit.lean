import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Window200



open Finset
variable {ι : Type*}

section Averages

theorem variance (s : Finset ι) (p f : ι → ℝ) (m b : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hm : ∑ i ∈ s, p i * f i = m) :
    ∑ i ∈ s, p i * (f i-b)^2 =
    (∑ i ∈ s, p i * (f i-m)^2) + (m-b)^2 := by
  calc
    _ = ∑ i ∈ s, (p i * (f i-m)^2 + (2*(m-b))*(p i * f i) + (b^2-m^2)*p i) :=
      sum_congr rfl fun _ _ => by ring
    _ = _ := by rw [sum_add_distrib, sum_add_distrib, ← mul_sum, ← mul_sum, hm, hp]; ring

theorem centered (s : Finset ι) (p f : ι → ℝ) (m : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hm : ∑ i ∈ s, p i * f i = m) :
    ∑ i ∈ s, p i * (f i-m)^2 = (∑ i ∈ s, p i * f i^2) - m^2 := by
  have h := variance s p f m 0 hp hm
  simp only [sub_zero] at h
  linarith

theorem squareMean (s : Finset ι) (p f : ι → ℝ) (hp : ∑ i ∈ s, p i = 1)
    (h : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i * f i)^2 ≤ ∑ i ∈ s, p i * f i^2 := by
  apply sub_nonneg.mp
  rw [← centered s p f _ hp rfl]
  exact sum_nonneg fun i hi => mul_nonneg (h i hi) (sq_nonneg _)

theorem pairVariance (s : Finset ι) (p f : ι → ℝ) (m : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hm : ∑ i ∈ s, p i * f i = m) :
    ∑ i ∈ s, p i * (∑ j ∈ s, p j*(f j-f i)^2) =
    2 * ∑ i ∈ s, p i * (f i-m)^2 := by
  have eq : ∑ i ∈ s, p i * (∑ j ∈ s, p j*(f j-f i)^2) =
      ∑ i ∈ s, (p i*(∑ j ∈ s, p j*(f j-m)^2) + p i*(m-f i)^2) := by
    apply sum_congr rfl
    intro i _
    rw [variance s p f m (f i) hp hm, mul_add]
  rw [eq, sum_add_distrib]
  rw [← sum_mul, hp]
  have a : ∑ i ∈ s, p i * (m - f i)^2 = ∑ i ∈ s, p i * (f i-m)^2 :=
    sum_congr rfl fun _ _ => by ring
  rw [a]
  ring

theorem fixedCenter (w c a J b k : ℝ) (h : J ≤ w+k) (h' : w = a-b^2) :
    J-k ≤ a - 2*b*c + c^2 := by nlinarith [sq_nonneg (b-c)]

theorem weightedMean (s : Finset ι) (p f : ι → ℝ) (hp : ∑ i ∈ s, p i = 1)
    (h : ∀ i ∈ s, 0 ≤ p i) (k : ℝ) (hk : ∀ i ∈ s, f i ≤ k) :
    ∑ i ∈ s, p i*f i ≤ k := by
  calc
    _ ≤ ∑ i ∈ s, p i*k := sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_left (hk i hi) (h i hi)
    _ = _ := by rw [← sum_mul, hp, one_mul]

theorem avgSieve (s : Finset ι) (p f : ι → ℝ) (k : ℝ)
    (h : ∀ i ∈ s, 0 ≤ p i) (hk : ∀ i ∈ s, k ≤ f i) :
    k*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, p i * f i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by rw [mul_comm]; exact mul_le_mul_of_nonneg_left (hk i hi) (h i hi)
end Averages

section Memory

theorem pricePower (d : ℝ) (hd : 9*d+11 ≠ 0) :
    5/(2*(9*d+11))+15*(d+1)/(2*(9*d+11))+3*d/(2*(9*d+11))+2/(2*(9*d+11))=1 := by
  field_simp
  ring

theorem holderGain (d : ℝ) (hd : 9*d+11 ≠ 0) :
    (5/(2*(9*d+11))+15*(d+1)/(2*(9*d+11)))*(6/5)=1+1/(9*d+11) := by
  field_simp
  ring

theorem holderBudget (d : ℝ) (hd : 9*d+11 ≠ 0) :
    5/(2*(9*d+11))+15*(d+1)/(2*(9*d+11))*(3/5)+2/(2*(9*d+11))=
    ((9*d+16)/2)/(9*d+11) := by
  field_simp
  ring

theorem staticCap (x k : ℝ) (hx : 0 ≤ x) (ht : x ≤ 1) (hk : 0 < k) :
    0 ≤ x/k ∧ x/k ≤ 1/k := ⟨div_nonneg hx hk.le, div_le_div_of_nonneg_right ht hk.le⟩

theorem rankPaid (m r k t : ℝ) (h : m ≤ t + r/k) (hr : r/k ≤ m/2) :
    m/2 ≤ t := by linarith

theorem removeOne (m r k : ℝ) (hk : 0 < k) (h : r ≤ k*m/2) :
    r/k ≤ m/2 := by rw [div_le_iff₀ hk]; nlinarith

theorem strictTail (x c : ℝ) (hc : 0 < c) (h : x*c ≤ 0) : x ≤ 0 :=
  nonpos_of_mul_nonpos_left h hc

theorem traceLoss (k v : ℝ) (hk : k ≠ 0) :
    k*(1/k-v) = 1 - k*v := by field_simp

theorem plateau (x : ℝ) (h : 1 ≤ x) : 1-1/x^2 ≤ 2*(x-1) := by
  have pos : 0 < x := by linarith
  field_simp
  nlinarith [mul_nonneg (sq_nonneg (x-1)) (show 0 ≤ 2*x+1 by linarith)]

theorem plateauLoss (t p k r : ℝ) (h : k/r < 1)
    (ht : (1-k/r)*t ≤ 1-k*p) : t ≤ (1-k*p)/(1-k/r) := by
  rw [le_div_iff₀ (by linarith)]
  linarith

theorem orderedSurvival (i m q k t a : ℝ)
    (hk : k > 0) (hi : i ≤ m-1) (ht : q-t ≤ i/k) (ha : 0 ≤ a) :
    (q-(m-1)/k)*a ≤ t*a := by
  have h := div_le_div_of_nonneg_right hi hk.le
  exact mul_le_mul_of_nonneg_right (by linarith) ha

theorem tailEvent (x p a : ℝ) (h : x ≤ a+p) (hx : 2*a ≤ x) : a ≤ p := by linarith

theorem rankTwoProducts (a b c d : ℝ) :
    (a*c+b*d)^2+(a*d-b*c)^2 = (a^2+b^2)*(c^2+d^2) := by ring

theorem countedRoot (L T err m : ℝ) (h : L ≤ T+err) (ht : T < m/4)
    (hl : m/2 ≤ L) : m/4 < err := by linarith

theorem fourthTail (bad t m : ℝ) (h : bad*(m/4)^2 ≤ t) :
    bad*m^2 ≤ 16*t := by nlinarith

theorem quarterRank (bad n : ℝ) (hn : 0 < n)
    (h : bad ≤ n/4) : n/2-bad ≥ n/4 ∧ n/4 > 0 := by constructor <;> linarith

theorem secondMoment (n k : ℝ) :
    32*(n+3)*n/k=32*((n^2+3*n)/k) := by ring

theorem probToGram (m n V k : ℝ) (h : V ≤ (n^2+3*n)/k)
    (ha : m ≤ 16*V) : m ≤ 16*((n^2+3*n)/k) := by linarith

theorem zeroRows (p s : ℝ) (hp : 0 ≤ p) (hs : 0 ≤ s) :
    p^2 ≤ (p+s)^2 := by nlinarith

theorem sumErrors (a b c x y : ℝ) (ha : a ≤ b+c) (hb : b ≤ x) (hc : c ≤ y) :
    a ≤ x+y := by linarith

theorem openError (x y t : ℝ) (hx : 0 ≤ x) (hy : y ≤ 2) (ht : 0 ≤ t) :
    t*x*(1+y) ≤ 3*t*x := by nlinarith [mul_nonneg (mul_nonneg ht hx) (sub_nonneg.mpr hy)]

theorem margin (x y t : ℝ) (hx : 0 < x) (hy : y ≤ x/4) (h : t ≤ x/4) :
    y+t < x ∧ x < 2*x-y-t := by constructor <;> linarith
end Memory

section Hodge

theorem commuted (p q H : ℝ) :
    H*(p^2+q^2)-2*p*q*H=(p-q)^2*H := by ring

theorem halfStep (a b c N : ℝ) (h : b = a + 2/N) (hc : c = (a+b)/2) :
    (a-b)^2=4/N^2 ∧ (a-c)^2=1/N^2 ∧ (c-b)^2=1/N^2 := by
  subst c b
  constructor
  · ring
  constructor <;> ring

theorem edgeSquare (u v A B : ℝ) :
    (2*u-v-B)^2+(u-2*v-A)^2 =
    u^2+v^2+4*(u-v)^2+A^2+B^2-4*(u*B-v*A)+2*(v*B-u*A) := by ring

theorem layer (S T D M G E x : ℝ)
    (he : E=2*S+8*D+12*T-4*M+2*G) (hx : 2*x=S-D) :
    x+M/4=5*S/8+3*T/4+G/8-E/16 := by linarith

theorem opposite (x y : ℝ) :
    2*x^2+2*y^2-(x-y)^2=(x+y)^2 := by ring

theorem vertex (x y z : ℝ) :
    x*(2*x-y-z) = 3*x^2+(y^2+z^2)/2-((x+y)^2+(x+z)^2)/2 := by ring

theorem wholeLayer (S T G E W a : ℝ)
    (hx : a=5*(2*S)/8+3*T/4+G/8-E/16)
    (hg : G=4*T-W) : 5*(S+T)/4-a=E/16+W/8 := by linarith

theorem wholeCost (S T E W a : ℝ) (he : 0 ≤ E) (hw : 0 ≤ W)
    (h : 5*(S+T)/4-a=E/16+W/8) : 4*a ≤ 5*(S+T) := by linarith

theorem starSum (p q : ℝ) :
    3*((2*1-1)/3*q+(p+q)/6)+3*((2*(-1)-1)/3*q+(p+q)/6)=p-q := by ring

theorem alternating (p x : ℝ) (hx : x^2=1) :
    2*((2*x-1)/3*p)-((2*x-1)/3*(-p)*x)=p*x ∧
    ((2*x-1)/3*p)-2*((2*x-1)/3*(-p)*x)=p := by
  constructor
  · linear_combination (2*p/3)*hx
  · linear_combination (4*p/3)*hx

theorem edgeCost (n : ℝ) :
    n+17/12+1/12+(n-1)*5/3=(16*n-1)/6 := by ring

theorem sharpLimit (n : ℝ) (h : 2 ≤ n) :
    5/4-((10*n-7)/3)/((16*n-1)/6)=51/(4*(16*n-1)) := by
  have h1 : 0 < (16*n-1)/6 := by linarith
  have h2 : 0 < 4*(16*n-1) := by linarith
  have a : ((10*n-7)/3)/((16*n-1)/6) * (4*(16*n-1)) =
      5/4*(4*(16*n-1))-51 := by
    rw [div_mul_eq_mul_div, div_eq_iff h1.ne']
    ring
  rw [eq_div_iff h2.ne', sub_mul, a]
  ring

theorem verticalPair (x y z t q : ℝ) (h : q ≤ x*y+z*t) (hq : 0 ≤ q) :
    q^2 ≤ (x^2+z^2)*(y^2+t^2) := by
  rw [← rankTwoProducts x z y t]
  nlinarith [sq_nonneg (x*t-z*y)]

theorem resolventTangent (s x q : ℝ) (hs : 0 ≤ s) (hx : x ≤ 1) (hq : q ≤ 1) :
    x/(1+5*s*(1-x)) ≥ q/(1+5*s*(1-q)) + (1+5*s)/(1+5*s*(1-q))^2*(x-q) := by
  have a : 0 < 1+5*s*(1-x) := by nlinarith
  have b : 0 < 1+5*s*(1-q) := by nlinarith
  have k : 0 ≤ 5*s*(1+5*s)*(x-q)^2 := by positivity
  field_simp
  linarith

theorem resolventTail (s q : ℝ) (hs : 0 ≤ s) (hq : q ≤ 1) :
    1-q/(1+5*s*(1-q))=(1+5*s)*(1-q)/(1+5*s*(1-q)) := by
  have a : 0 < 1+5*s*(1-q) := by nlinarith
  field_simp
  ring

theorem tailScale (s l x : ℝ) (hs : 0 < s) (hl : 0 < l) (hx : l ≤ x) :
    1 ≤ (1+s*l)/(s*l) * (1-1/(1+s*x)) := by
  have a : 0 < 1+s*x := by nlinarith
  field_simp
  nlinarith

theorem scaleOptimizer (s p : ℝ) (hp : 0 < p) (hs : s*p=1) :
    (1+s*(p^2/5))/(s*(p^2/5))*(1+5*s)=(1+5/p)^2 := by
  have h : s ≠ 0 := by intro he; simp [he] at hs
  field_simp
  linear_combination (5*s*p-5)*hs

theorem heatExponent (t q : ℝ) (ht : 0 ≤ t) (hq : 0 < q) (h : q ≤ 1) :
    2*((q/(1+5*(t/2)*(1-q)))⁻¹-1)=(2+5*t)*(1-q)/q := by
  have a : 0 < 1+5*(t/2)*(1-q) := by nlinarith
  rw [inv_div]
  field_simp
  ring

theorem absorption (d r e : ℝ) (he : e*r < 1) (h : 1-e*r ≤ d) : 0 < d := by linarith
end Hodge

section Calibration

theorem finitePrice (u v r A : ℝ) (hv : 0 ≤ v)
    (hr : v ≤ r) (ha : 0 ≤ A) (h : 0 < u+v) :
    u*(A/(u+v)-A/(u+r)) ≤ (r-v)*(A/(u+r)) := by
  have k : 0 < u+r := by linarith
  field_simp
  nlinarith [mul_nonneg (mul_nonneg hv ha) (sub_nonneg.mpr hr)]

theorem stepIdentity (u v a b : ℝ)
    (h : u*a=u) (h' : v*b=v) :
    (u+v)-(u+v)*b=u*(a-b) := by linarith

theorem columnPayment (s : Finset ι) (v w b : ι → ℝ)
    (hb : ∀ i ∈ s, b i ≤ 1) (hv : ∀ i ∈ s, v i ≤ w i) :
    ∑ i ∈ s, (w i-v i)*b i ≤ ∑ i ∈ s, (w i-v i) := by
  exact sum_le_sum fun i hi => mul_le_of_le_one_right (sub_nonneg.mpr (hv i hi)) (hb i hi)

theorem finiteBudget (c : ℕ → ℝ) (p : ℕ → ℝ) (m : ℝ)
    (h : ∀ i, c i-m ≤ p (i+1)-p i) (h0 : p 0=0) (hp : ∀ n, p n ≤ m) (n : ℕ) :
    ∑ i ∈ range n, (c i-m) ≤ m := by
  calc
    _ ≤ ∑ i ∈ range n, (p (i+1)-p i) := sum_le_sum fun i _ => h i
    _ = p n-p 0 := sum_range_sub p n
    _ ≤ _ := by rw [h0, sub_zero]; exact hp n

theorem priceStop (q m c : ℝ) (hq : 0 < q) (h : q*(c-m) ≤ m) :
    c ≤ (1+1/q)*m := by
  have h' : c-m ≤ m/q := by rw [le_div_iff₀ hq]; linarith
  calc
    c ≤ m + m/q := by linarith
    _ = (1+1/q)*m := by ring

theorem reciprocalConvex (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    1/a ≥ 1/b-(a-b)/b^2 := by
  field_simp
  nlinarith [sq_nonneg (a-b)]

theorem dualSign (a b w : ℝ) (ha : 0 < a) (hb : 0 < b) (hw : 0 < w) :
    (a-b)*(w/a-w/b) = -w*(a-b)^2/(a*b) := by field_simp; ring

theorem dualBound (x y m : ℝ) (h : 0 ≤ y) (h' : x-y=m) : m ≤ x := by linarith

theorem dropChoice (m v w z p : ℝ) (h : p ≤ 1) (h' : p ≤ (m*v+w*z)) :
    p ≤ min 1 (m*v+w*z) := le_min h h'

theorem choiceMean (m n a b t : ℝ) (ha : a=t) (hb : b=t) :
    m*a+n*b=(m+n)*t := by rw [ha,hb]; ring

theorem windowRates : (1:ℝ)-500/4096>0 ∧ (1:ℝ)/2-1500/4096>0 := by norm_num
end Calibration

section Swap

theorem paidKL (a b k h : ℝ)
    (ha : a ≤ h) (hb : b ≤ k) :
    a+b-k ≤ h := by linarith

theorem swapIdentity (HH HX HY A B E f : ℝ) (h : HH-HX-HY=f) :
    f = (HH-E)+(A-HX)+(B-HY)-(A+B-E) := by linarith

theorem priceSwap (i h v m b d a : ℝ) (hi : i ≤ h+d)
    (hh : h ≤ v+a) (hv : v=m-b^2) (k : ℝ) :
    i-d ≤ a + m - 2*b*k + k^2 := by nlinarith [sq_nonneg (b-k)]

theorem fourCharges (c d u : ℝ) (h : c < d/4-3*u/2) (l : ℝ) (hl : d-5*u ≤ l) :
    u < l-4*c := by linarith

theorem gaussPay (x t s : ℝ) (ht : t ≥ 0) (hs : 1+t = 2*s) :
    ((1+t*x^2)/(1+t)-1)/2+s*(x^2+t)/(1+t)^2 = x^2/2 := by
  have a : 0 < 1+t := by linarith
  have hs' : s = (1+t)/2 := by linarith
  rw [hs']
  field_simp
  ring

theorem gaussJoin (s b : ℝ) (hs : s ≤ 1/2) (hb : 1 ≤ b) :
    2*s*(b-1) ≤ b-1 := by nlinarith

theorem gaussEnvelope (b : ℝ) (hb : 0 < b) :
    1 ≤ (1+b)^2/(4*b) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg (b-1)]

theorem chargeCompare (s b : ℝ) (hs : 0 ≤ s) (hb : 0 < b) :
    s/((1+b)^2/(4*b)) ≤ 4*s*b/(1+b) := by
  field_simp
  nlinarith [mul_nonneg hs (sq_nonneg b)]

theorem swapDifference (h h' g g' x x' y y' : ℝ) :
    (h+x+y)+(h'+x'+y')-(g+x+y')-(g'+x'+y)=h+h'-g-g' := by ring

theorem positiveCost (r p : ℝ) (hr : 0 ≤ r) (hp : p < 1) :
    (1-p)*r ≥ 0 := mul_nonneg (by linarith) hr

theorem smallRate (x e u : ℝ)
    (h' : (x+e)*u ≤ e) : x*u ≤ e*(1-u) := by linarith

theorem rareKernel (a : ℝ) (h : 0 < a) (h' : a < 1) :
    a*(1-a)*((1-a)/a + a/(1-a)+2) = 1 := by
  have k : 1-a ≠ 0 := by linarith
  field_simp [k]
  ring

theorem angularBand : (35:ℝ)/128-2*(49/768)=7/48 ∧
    (49:ℝ)/768*(2+8/5*(10/7))=21/64-49/768*(6/7) ∧
    (21:ℝ)/64-49/768*(6/7)=35/128 := by norm_num
end Swap

#print axioms variance
#print axioms centered
#print axioms squareMean
#print axioms pairVariance
#print axioms fixedCenter
#print axioms weightedMean
#print axioms avgSieve
#print axioms pricePower
#print axioms holderGain
#print axioms holderBudget
#print axioms staticCap
#print axioms rankPaid
#print axioms removeOne
#print axioms strictTail
#print axioms traceLoss
#print axioms plateau
#print axioms plateauLoss
#print axioms orderedSurvival
#print axioms tailEvent
#print axioms rankTwoProducts
#print axioms countedRoot
#print axioms fourthTail
#print axioms quarterRank
#print axioms secondMoment
#print axioms probToGram
#print axioms zeroRows
#print axioms sumErrors
#print axioms openError
#print axioms margin
#print axioms commuted
#print axioms halfStep
#print axioms edgeSquare
#print axioms layer
#print axioms opposite
#print axioms vertex
#print axioms wholeLayer
#print axioms wholeCost
#print axioms starSum
#print axioms alternating
#print axioms edgeCost
#print axioms sharpLimit
#print axioms verticalPair
#print axioms resolventTangent
#print axioms resolventTail
#print axioms tailScale
#print axioms scaleOptimizer
#print axioms heatExponent
#print axioms absorption
#print axioms finitePrice
#print axioms stepIdentity
#print axioms columnPayment
#print axioms finiteBudget
#print axioms priceStop
#print axioms reciprocalConvex
#print axioms dualSign
#print axioms dualBound
#print axioms dropChoice
#print axioms choiceMean
#print axioms windowRates
#print axioms paidKL
#print axioms swapIdentity
#print axioms priceSwap
#print axioms fourCharges
#print axioms gaussPay
#print axioms gaussJoin
#print axioms gaussEnvelope
#print axioms chargeCompare
#print axioms swapDifference
#print axioms positiveCost
#print axioms smallRate
#print axioms rareKernel
#print axioms angularBand

end Window200
