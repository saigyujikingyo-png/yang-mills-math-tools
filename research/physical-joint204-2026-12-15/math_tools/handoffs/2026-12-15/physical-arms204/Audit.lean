import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset

/- Scalar and finite sums only. No limiting assertion. -/
noncomputable section
namespace Arms204
open Finset
variable {ι : Type*}

theorem clipLoss (s : Finset ι) (v d : ι → ℝ) (ε : ℝ)
    (h : ∀ i ∈ s, (v i)^2 ≤ ε*d i) :
    (∑ i ∈ s, (v i)^2) ≤ ε*∑ i ∈ s, d i := by
  rw [mul_sum]
  exact sum_le_sum h

theorem rowCap (x r d e : ℝ) (hd : 0 < d) (he : 0 < e)
    (hx : d*x^2 ≤ r) (hr : e*r ≤ 1) : x^2 ≤ 1/(e*d) := by
  apply (le_div_iff₀ (by positivity : 0 < e*d)).mpr
  nlinarith [mul_le_mul_of_nonneg_left hx he.le]

theorem traceCut (s : Finset ι) (a b h : ι → ι → ℝ)
    (ha : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ a i j)
    (hb : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ b i j) :
    0 ≤ ∑ i ∈ s, ∑ j ∈ s, a i j*b i j*(h i j)^2 := by
  apply sum_nonneg
  intro i hi
  apply sum_nonneg
  intro j hj
  exact mul_nonneg (mul_nonneg (ha i hi j hj) (hb i hi j hj)) (sq_nonneg _)

theorem traceWallSplit (x h : ℝ) : x*h + x*(1-h) = x := by ring

theorem twoBands (x y a b c d : ℝ) :
    (x*a+y*b)^2+(x*c+y*d)^2 =
    x^2*(a^2+c^2)+y^2*(b^2+d^2)+2*x*y*(a*b+c*d) := by ring

theorem tailFloor (T z e a : ℝ) (hz : 1 ≤ z) (he : 0 ≤ e)
    (ha : 0 ≤ a) (ht : T ≤ e*a) : T/z ≤ e*a := by
  apply (div_le_iff₀ (by linarith : 0 < z)).mpr
  nlinarith [mul_le_mul_of_nonneg_left hz (mul_nonneg he ha)]

theorem uniformMinor (s : Finset ι) (p w : ι → ℝ) (k : ℝ)
    (h : ∀ i ∈ s, w i ≤ k*p i) :
    (∑ i ∈ s, w i) ≤ k*∑ i ∈ s, p i := by
  rw [mul_sum]
  exact sum_le_sum h

theorem errorOnce (s : Finset ι) (x y r : ι → ℝ) (ε : ℝ)
    (h : ∀ i ∈ s, x i ≤ y i + r i) (hr : ∑ i ∈ s, r i ≤ ε) :
    (∑ i ∈ s, x i) ≤ (∑ i ∈ s, y i)+ε := by
  have he := sum_le_sum h
  rw [sum_add_distrib] at he
  exact he.trans (add_le_add le_rfl hr)

theorem infoCharge (a b c d : ℝ) (h : a+b=c+d) (hb : 0 ≤ b) :
    a ≤ c+d := by linarith

theorem truncateMass (b t : ℝ) (ht : 0 ≤ t) (h : 1 ≤ t*b) :
    0 < b := by
  by_contra! hn
  have := mul_nonpos_of_nonneg_of_nonpos ht hn
  linarith

theorem hsSplit (u v m l : ℝ) (hu : u ≤ m) (hv : v ≤ l) :
    u+v ≤ m+l := add_le_add hu hv

theorem classWeight (x w u : ℝ) (hw : 0 < w) :
    (x/(w*w))*w^2*u=x*u := by field_simp

theorem classRenorm (x w u v : ℝ) (hw : 0 < w) (hv : 0 < v)
    (h : x ≤ 2*u/v) : (w*v)*x ≤ 2*w*u := by
  have t := (le_div_iff₀ hv).mp h
  nlinarith [mul_le_mul_of_nonneg_left t hw.le]

theorem lowTail (s : Finset ι) (a b : ι → ℝ) (M z : ℝ)
    (hm : 0 ≤ M) (h : ∀ i ∈ s, a i ≤ M*b i)
    (hz : ∑ i ∈ s, b i ≤ z) : (∑ i ∈ s, a i) ≤ M*z := by
  exact (uniformMinor s b a M h).trans (mul_le_mul_of_nonneg_left hz hm)

theorem rowChange (x y : ℝ) : (x-y)^2 ≤ 2*x^2+2*y^2 := by
  nlinarith [sq_nonneg (x+y)]

theorem normSquareCost (x y : ℝ) : x^2-y^2=(x-y)*(x+y) := by ring

theorem twoScaleLoss (x y u v : ℝ) :
    ((x-y)+(u-v))^2 ≤ 2*(x-y)^2+2*(u-v)^2 := by
  nlinarith [sq_nonneg (x-y-(u-v))]

theorem conditionalError (x y a b : ℝ) :
    x*(a-b) = (x*a-y*b)-(x-y)*b := by ring

theorem crossedLoss (x y a b u v : ℝ) :
    x*a*u-y*b*v=x*(a-b)*u+x*b*(u-v)+(x-y)*b*v := by ring

theorem crossDensity (f g r u v : ℝ) (hr : 0 < r) (hu : 0 < u) (hv : 0 < v) :
    (f*g/r)/(u*v)=((f/u)*(g/v))/r := by field_simp

theorem crossBound (K t r f g : ℝ) (ht : 0 < t) (hr : t ≤ r)
    (hf : 0 ≤ f) (hg : 0 ≤ g) (h1 : f ≤ K) (h2 : g ≤ K) :
    f*g/r ≤ K^2/t := by
  have hk := hf.trans h1
  apply (div_le_div_iff₀ (lt_of_lt_of_le ht hr) ht).mpr
  calc
    _ ≤ (K*K)*t := mul_le_mul_of_nonneg_right (mul_le_mul h1 h2 hg hk) ht.le
    _ ≤ _ := by simpa only [pow_two] using mul_le_mul_of_nonneg_left hr (mul_nonneg hk hk)

theorem optimizeCross (K b : ℝ) (hK : 0 < K) (hb : 0 < b) :
    K*b+(K^2/(K*b))*b^2=2*K*b := by
  field_simp
  ring

theorem normalizedOdds (x y z w u v a b : ℝ) :
    (x-u-a)+(y-v-b)-(z-u-b)-(w-v-a)=x+y-z-w := by ring

theorem largeOdds (x y z w L b : ℝ) (hx : L-b ≤ x) (hy : L-b ≤ y)
    (hz : z ≤ b) (hw : w ≤ b) : 2*L-4*b ≤ x+y-z-w := by linarith

theorem fourErrors (x y z w L : ℝ)
    (hx : x ≤ L/4) (hy : y ≤ L/4) (hz : -L/4 ≤ z) (hw : -L/4 ≤ w) :
    x+y-z-w ≤ L := by linarith

theorem incompatible (x L : ℝ) (h : 0 < L)
    (hb : 2*L-4*(L/8) ≤ x) (hs : x ≤ L) : False := by linarith

theorem forceProduct (x y z β : ℝ) :
    β*(β*z-y*(β*x))=β^2*(z-x*y) := by ring

theorem orbitPacking (q m x : ℝ) (hq : 0 < q) (h : m ≤ q)
    (hx : 0 ≤ x) (hm : 1 ≤ m*x) : 1/q ≤ x := by
  apply (div_le_iff₀ hq).mpr
  nlinarith [mul_le_mul_of_nonneg_right h hx]

theorem nearestShift (x y q : ℝ) (hq : 0 < q)
    (h : 1/q ≤ x+y) (hx : x ≤ 1/(4*q)) : x < y := by
  have hu : 2*(1/(4*q)) < 1/q := by
    field_simp
    norm_num
  linarith

theorem intervalMiss (a b r s : ℝ) (ha : r < a) (hs : s ≤ r)
    (hb : b ≤ s) : b < a := by linarith

theorem timeTruncation (t : ℝ) (ht : 0 < t) :
    t^2*(1/t^4)=1/t^2 := by field_simp

theorem averageTests (s : Finset ι) (x y : ι → ℝ) (δ : ℝ)
    (h : ∀ i ∈ s, x i ≤ y i + δ) :
    (∑ i ∈ s, x i) ≤ (∑ i ∈ s, y i)+s.card*δ := by
  simpa only [sum_add_distrib, sum_const, nsmul_eq_mul] using sum_le_sum h

theorem posteriorForce (p w x y : ℝ) :
    p*(x-y)^2*w = w*p*(x^2-2*x*y+y^2) := by ring

theorem forceScale (N β x : ℝ) (hb : 0 < β) :
    (N/β)*(β*x/2)^2=N*β*x^2/4 := by
  field_simp
  ring

theorem thermalFloor (x i a b : ℝ) (hx : a*i ≤ x)
    (ha : 0 ≤ a) (hi : b ≤ i) : a*b ≤ x :=
  (mul_le_mul_of_nonneg_left hi ha).trans hx

#print axioms clipLoss
#print axioms rowCap
#print axioms traceCut
#print axioms traceWallSplit
#print axioms twoBands
#print axioms tailFloor
#print axioms uniformMinor
#print axioms errorOnce
#print axioms infoCharge
#print axioms truncateMass
#print axioms hsSplit
#print axioms classWeight
#print axioms classRenorm
#print axioms lowTail
#print axioms rowChange
#print axioms normSquareCost
#print axioms twoScaleLoss
#print axioms conditionalError
#print axioms crossedLoss
#print axioms crossDensity
#print axioms crossBound
#print axioms optimizeCross
#print axioms normalizedOdds
#print axioms largeOdds
#print axioms fourErrors
#print axioms incompatible
#print axioms forceProduct
#print axioms orbitPacking
#print axioms nearestShift
#print axioms intervalMiss
#print axioms timeTruncation
#print axioms averageTests
#print axioms posteriorForce
#print axioms forceScale
#print axioms thermalFloor
end Arms204
