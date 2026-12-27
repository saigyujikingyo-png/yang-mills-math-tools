import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! NSH. Algebra of the two conditional fillings, the cut-off and
the polynomial remainder. Analytic arguments are in README.md. -/
noncomputable section
namespace ScaleHeat235
open Finset
variable {ι : Type*}

theorem scoreMix (x y b : ℝ) :
    (x-y)^2 - (x-b)^2 = (b-y)^2 + 2*(x-b)*(b-y) := by ring

theorem centeredLoss (s : Finset ι) (p x : ι → ℝ) (b y : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hc : ∑ i ∈ s, p i * (x i-b) = 0) :
    (∑ i ∈ s, p i * (x i-y)^2) =
      (∑ i ∈ s, p i * (x i-b)^2) + (b-y)^2 := by
  have h (i : ι) : p i * (x i-y)^2 =
      p i * (x i-b)^2 + p i*(b-y)^2 + p i*(x i-b)*(2*(b-y)) := by ring
  simp_rw [h, sum_add_distrib, ← sum_mul, hp, hc]
  ring

theorem klChain (p a b c d : ℝ) :
    p*((a+b)-(c+d)) = p*(a-c)+p*(b-d) := by ring

theorem symmetricCost (i r b : ℝ) (hr : 0 ≤ r) (h : 2*(i+r) ≤ b) :
    i ≤ b/2 := by linarith

theorem profileBound (s : Finset ι) (p z : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hz : ∀ i ∈ s, c ≤ z i) :
    c*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, p i * z i := by
  rw [mul_sum]
  refine sum_le_sum (fun i hi => ?_)
  rw [mul_comm]
  exact mul_le_mul_of_nonneg_left (hz i hi) (hp i hi)

theorem killBadEvent (h d q : ℝ) (hq : q ≤ 1)
    (hc : q ≤ d) (hh : 0 ≤ h) : h*q ≤ h*min 1 d := by
  exact mul_le_mul_of_nonneg_left (le_min hq hc) hh

theorem energySwap (sx sy wx wy hx hy hw hz : ℝ) :
    (wx-sx) + (wy-sy) - (hw+hz-hx-hy) =
      (wx-hw)-(sx-hx) + ((wy-hz)-(sy-hy)) := by ring

theorem entropyLower (j cost gain g : ℝ)
    (hj : j ≤ cost-gain) (hg : g ≤ gain) : j ≤ cost-g := by linarith

theorem jacobiProduct (a f : ℝ) :
    (1-f+f*a)*(f+(1-f)*a)-a = f*(1-f)*(a-1)^2 := by ring

theorem jacobiBound (a f : ℝ) (hf : 0 ≤ f) (hg : f ≤ 1) :
    a ≤ (1-f+f*a)*(f+(1-f)*a) := by
  apply sub_nonneg.mp
  rw [jacobiProduct]
  exact mul_nonneg (mul_nonneg hf (sub_nonneg.mpr hg)) (sq_nonneg _)

theorem angleGain (a f : ℝ) (ha : 0 < a) (hf : 0 ≤ f) (hg : f ≤ 1) :
    1 ≤ (1-f+f*a)*(f+(1-f)*a)/a := by
  rw [le_div_iff₀ ha, one_mul]
  exact jacobiBound _ _ hf hg

theorem binaryNoGain (a : ℝ) : (1-1+1*a)*(1+(1-1)*a) = a := by ring

theorem entropySplit (u v w z t r : ℝ) (h1 : u ≤ w) (h2 : v ≤ z) :
    t+r-w-z ≤ t+r-u-v := by linarith

theorem rectangleSign (a b c d s : ℝ) (h : s = d-b-c+a) :
    b+c-a-d = -s := by linarith

theorem mixSquare (f g w v : ℝ) (hw : w^2 = f*(1-f)) (hv : v^2 = g*(1-g)) :
    f*(1-g) + g*(1-f) = 2*w*v + (f-g)^2+(w-v)^2 := by
  nlinarith

theorem angleIdentity (a b c d : ℝ) (ha : a^2+b^2 = 1) (hc : c^2+d^2 = 1) :
    (a^2-c^2)^2+(a*b-c*d)^2 = (a*d-b*c)^2 := by
  nlinarith only [congrArg (fun x : ℝ => (a^2-c^2)*x) ha,
    congrArg (fun x : ℝ => (a^2-c^2)*x) hc]

theorem weightedPair (f g w v h : ℝ) (hw : w^2 = f*(1-f)) (hv : v^2 = g*(1-g)) :
    f*h*(1-g)+g*h*(1-f) =
       2*w*h*v + h*((f-g)^2+(w-v)^2) := by
  linear_combination h * (mixSquare _ _ _ _ hw hv)

theorem pairBudget (a b c : ℝ) (hc : 0 ≤ c) :
    c*a*b ≤ c*(a^2+b^2)/2 := by
  nlinarith only [mul_nonneg hc (sq_nonneg (a-b))]

theorem sixFaces (a : ℝ) : 6*3*(a/2)=9*a := by ring

theorem signedCost (b h e r n : ℝ) (h1 : b ≤ -h-e+r)
    (h2 : r ≤ n) : b ≤ n+max 0 (-h-e) := by
  linarith [le_max_right (0:ℝ) (-h-e)]

theorem faceDefect (a u x y : ℝ) (hx : -u ≤ x)
    (hy : 0 ≤ y) (ha : 0 ≤ a) :
    -(a*y+x) ≤ u := by
  linarith [mul_nonneg ha hy]

theorem vectorPart (w a b : ℝ) :
    w*(a^2+b^2)+2*w*a*b = w*(a+b)^2 := by ring

theorem commutatorBound (u x y z : ℝ)
    (hx : -u ≤ x) (hy : -u ≤ y) (hz : -u ≤ z) :
    -(x+y+z) ≤ 3*u := by linarith

theorem onceBound (s : Finset ι) (p x : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, x i ≤ a) :
    ∑ i ∈ s, p i * x i ≤ (∑ i ∈ s, p i)*a := by
  rw [sum_mul]
  exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi))

theorem highTemperatureRecursion (b : ℝ) (n : ℕ) :
    18*b*(18*b)^n = (18*b)^(n+1) := by rw [pow_succ, mul_comm]

theorem rowCharge (b q n : ℝ) :
    (2*b*2)*(2*n*q) / 2 = 4*b*n*q := by ring

theorem pressureBound (z l a : ℝ) (h1 : -a ≤ z) (h2 : z ≤ -l) : l ≤ a := by linarith

theorem independentFloor (b n c e : ℝ) (hb : 0 ≤ b) (hn : 0 ≤ n)
    (hc : c ≤ 1/4) (he : e ≤ b*n) :
    2*b*n ≤ 4*b*n*(1-c)-e := by
  nlinarith only [mul_le_mul_of_nonneg_left hc (mul_nonneg hb hn), he]

theorem filterScale (m L k a : ℝ) (hm : 0 < m) (hL : 0 < L) (hk : 0 < k)
    (ha : a ≤ (L/(m^2*k))^2) :
    a/k ≤ L^2/(m^4*k^3) := by
  apply (div_le_div_of_nonneg_right ha hk.le).trans
  exact le_of_eq (by field_simp)

theorem zeroFilter (m : ℝ) (hm : m ≠ 0) : (m^2/m^2)^2 = 1 := by
  field_simp

theorem adjPower (x y : ℝ) (n : ℕ) :
    (x*y)^(n+1) = x^n*y^n*(x*y) := by rw [pow_succ, mul_pow]

theorem spectralRemainder (x r : ℝ) (hx : x ≠ 0) :
    1/x-(1-r)/x = r/x := by field_simp; ring

theorem positiveRemainder (x r : ℝ) (hx : 0 < x) (hr : 0 ≤ r) :
    (1-r)/x ≤ 1/x := by
  exact div_le_div_of_nonneg_right (by linarith) hx.le

theorem compareDiagonal (u v a b x y : ℝ)
    (hu : u = a+x) (hv : v = b+y) (he : a = b) (hy : 0 ≤ y) :
    u-v ≤ x := by linarith

theorem dyadicCount (k r : ℝ) (hr : 0 < r) :
    r^4*(k^2/r^2)*(1/r^4) = k^2/r^2 := by field_simp

theorem harmonicCoupling (a b x y : ℝ) :
    (a+x-b-y)^2 + (a-x-b+y)^2 - 2*(a-b)^2 = 2*(x-y)^2 := by ring

theorem meanDifference (p x y : ℝ) :
    p*(x-y)^2 = p*x^2 + p*y^2 - 2*p*x*y := by ring

theorem traceBudget (c t k : ℝ) (hk : 0 < k) :
    c/k^2*(k^2*t)=c*t := by field_simp

theorem gaussianBlock (x y z : ℝ) :
    ((x-y)*z)^2 = x^2*z^2+y^2*z^2-2*x*y*z^2 := by ring

theorem centeredPair (x y a : ℝ) :
    (x-y)^2 ≤ 2*(x-a)^2+2*(y-a)^2 := by nlinarith [sq_nonneg (x+y-2*a)]

theorem scaleRecurrence (t u l h c b : ℝ) (hu : t ≤ l+h)
    (hh : 8*h ≤ c+b) (hc : c ≤ u) : t ≤ u/8+l+b/8 := by linarith

theorem dyadicStep (t u a b : ℝ) (hu : t ≤ u/8+a) (hv : u ≤ b) :
    t ≤ b/8+a := by linarith

theorem dyadicSquare (n : ℕ) (r : ℝ) (hr : 0 < r) :
    ((r / 2^(n+1))^2 / r^2) / 8^n = 1/(4*32^n) := by
  rw [pow_succ (2:ℝ) n, show (32:ℝ)^n = (2^n)^2 * 8^n by
        rw [show (32:ℝ) = 2^2*8 by norm_num, mul_pow, ← pow_mul, ← pow_mul, Nat.mul_comm 2 n]]
  field_simp
  norm_num

theorem dyadicRank (n : ℕ) : (4:ℝ)^n/8^n = 1/2^n := by
  rw [show (8:ℝ) = 4*2 by norm_num, mul_pow]
  field_simp

theorem dyadicDefect (n : ℕ) : (16:ℝ)^n/32^n = 1/2^n := by
  rw [show (32:ℝ) = 16*2 by norm_num, mul_pow]
  field_simp

theorem midpointSquare (a h c x : ℝ) (hc : 0 < c) :
    h*a*x/2 - c*x^2/8 ≤ h^2*a^2/(2*c) := by
  rw [le_div_iff₀ (by positivity : 0 < 2*c)]
  nlinarith only [sq_nonneg (2*h*a-c*x)]

theorem midpointVariance (p q r t : ℝ) (h : (p+q)/2 ≤ r+t/2) :
    p+q-2*r ≤ t := by linarith

theorem iterateBound (t u b : ℝ) (hu : t ≤ u/8+b) (hb : u ≤ 8*b) :
    t ≤ 2*b := by linarith

end ScaleHeat235
#print axioms ScaleHeat235.scoreMix
#print axioms ScaleHeat235.centeredLoss
#print axioms ScaleHeat235.klChain
#print axioms ScaleHeat235.symmetricCost
#print axioms ScaleHeat235.profileBound
#print axioms ScaleHeat235.killBadEvent
#print axioms ScaleHeat235.energySwap
#print axioms ScaleHeat235.entropyLower
#print axioms ScaleHeat235.jacobiProduct
#print axioms ScaleHeat235.jacobiBound
#print axioms ScaleHeat235.angleGain
#print axioms ScaleHeat235.binaryNoGain
#print axioms ScaleHeat235.entropySplit
#print axioms ScaleHeat235.rectangleSign
#print axioms ScaleHeat235.mixSquare
#print axioms ScaleHeat235.angleIdentity
#print axioms ScaleHeat235.weightedPair
#print axioms ScaleHeat235.pairBudget
#print axioms ScaleHeat235.sixFaces
#print axioms ScaleHeat235.signedCost
#print axioms ScaleHeat235.faceDefect
#print axioms ScaleHeat235.vectorPart
#print axioms ScaleHeat235.commutatorBound
#print axioms ScaleHeat235.onceBound
#print axioms ScaleHeat235.highTemperatureRecursion
#print axioms ScaleHeat235.rowCharge
#print axioms ScaleHeat235.pressureBound
#print axioms ScaleHeat235.independentFloor
#print axioms ScaleHeat235.filterScale
#print axioms ScaleHeat235.zeroFilter
#print axioms ScaleHeat235.adjPower
#print axioms ScaleHeat235.spectralRemainder
#print axioms ScaleHeat235.positiveRemainder
#print axioms ScaleHeat235.compareDiagonal
#print axioms ScaleHeat235.dyadicCount
#print axioms ScaleHeat235.harmonicCoupling
#print axioms ScaleHeat235.meanDifference
#print axioms ScaleHeat235.traceBudget
#print axioms ScaleHeat235.gaussianBlock
#print axioms ScaleHeat235.centeredPair
#print axioms ScaleHeat235.scaleRecurrence
#print axioms ScaleHeat235.dyadicStep
#print axioms ScaleHeat235.dyadicSquare
#print axioms ScaleHeat235.dyadicRank
#print axioms ScaleHeat235.dyadicDefect
#print axioms ScaleHeat235.midpointSquare
#print axioms ScaleHeat235.midpointVariance
#print axioms ScaleHeat235.iterateBound
