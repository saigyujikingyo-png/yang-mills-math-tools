import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Anchor235

/- No model of the Wilson integrals in this file. -/

open Finset
variable {ι κ : Type*}





/- Single-mode calculations. -/
theorem sideAccounting (e i a b h x y : ℝ)
    (d : e = i+a+2*b) (p : i ≤ h) (q : a ≤ x) (r : b ≤ y) :
    e ≤ h+x+2*y := by linarith

theorem tridiagonalStep (s z w y : ℝ) (p : z+w=(2+s)*y) :
    (z-y)^2+(y-w)^2+2*s*y^2 = z^2+w^2-(2+2*s)*y^2+2*s*y^2 := by
  linear_combination -2*y*p

theorem outwardAtSource (r w : ℝ) (hr : r ≠ 0) (hw : 1-w^2 ≠ 0) :
    r+1/r-2*((r-w^2/r)/(1-w^2)) =
    (1/r-r)*((1+w^2)/(1-w^2)) := by
  field_simp
  ring

theorem orderFirst (s a w : ℝ) (p : w ≤ a) (q : a ≤ s) :
    0 ≤ s-w := by linarith

theorem precisionProduct (s w h z : ℝ) (p : s ≠ 0) (e : z*z=s*(s+4)) :
    (w/s*z*h)*(z*h)=w*(s+4)*h^2 := by
  field_simp
  nlinarith [congrArg (fun x : ℝ => x*(w*h^2)) e]

theorem sechFraction (r : ℝ) : 0 < 1+r*r := by nlinarith [sq_nonneg r]

theorem predictorStationary (r v : ℝ) :
    (1+r*r)*v^2-2*r*v=(1+r*r)*(v-r/(1+r*r))^2-r*r/(1+r*r) := by
  have h := sechFraction r
  field_simp
  ring

theorem twoFaces (r : ℝ) :
    let a := r/(1+r*r)
    1-4*r*a+2*(1+r*r)*a*a = (1-r*r)/(1+r*r) := by
  dsimp only
  have h := sechFraction r
  field_simp
  ring

theorem schurUnit (s u r : ℝ) (hs : 0<s) (hu : 0<u) (h : r^2<1) :
    (u/s*((1+r^2)/(1-r^2)))*(s/u*((1-r^2)/(1+r^2)))=1 := by
  have a : 0 < 1-r^2 := by linarith
  have b : 0 < 1+r^2 := by positivity
  field_simp

theorem gain (r : ℝ) (h : 0 < r) (q : r < 1) :
    1 < (1+r^2)/(1-r^2) := by
  have hr : 0 < 1-r^2 := by nlinarith
  rw [lt_div_iff₀ hr]
  nlinarith

theorem conditioningSharp (r e : ℝ) (h : r^2 < 1) (k : 0 ≤ e) :
    0 < (1-r^2)/(1+r^2)+e := by
  have a : 0 < 1-r^2 := by linarith
  positivity

theorem inverseBound (s a b : ℝ) (hs : 0<s) (ha : 0<a)
    (hc : s*b ≤ a*(s+2)) : b/a ≤ (s+2)/s := by
  rw [div_le_div_iff₀ ha hs]
  nlinarith

theorem covarianceSubstitution (c d x y ex ey : ℝ)
    (h : c ≤ x+ex) (k : d ≤ y+ey) :
    c+d ≤ x+y+ex+ey := by linarith

theorem matrixError (n m e : ℝ) (p : n ≤ m) (q : 0 ≤ e) :
    n*e ≤ m*e := mul_le_mul_of_nonneg_right p q

theorem modeCount (r : ℝ) :
    3*r*((r^2-1)+(r-1)^2)=6*r^2*(r-1) := by ring

theorem aggregate (u d m q : ℝ) (h : u ≤ d+q) (k : d ≤ m) :
    u-m ≤ q := by linarith

theorem remainderOrder (r : ℝ) (h : 1 ≤ r) :
    r^2 ≤ r^3 := by nlinarith [mul_nonneg (sub_nonneg.mpr h) (sq_nonneg r)]

/- Log-density increments and the data of an augmented experiment. -/
theorem KLaug (h q f k : ℝ) :
    h+f-(q-k)=(h-q)+f+k := by ring

theorem eraseFrame (a h q k d : ℝ)
    (p : a=h-q+k+d) (s : -k≤d) (t : d≤0) :
    h-q ≤ a ∧ a ≤ h-q+k := by constructor <;> linarith

theorem positiveAndNegative (l n d : ℝ) (p : l=d+2*n)
    (h : n ≤ 1) : l ≤ d+2 := by linarith

theorem varianceRoute (d h t v delta : ℝ) (ht : 0 < t)
    (q : t*h ≤ d+1+v*t^2) (p : d+1 ≤ delta*t) :
    h ≤ delta+v*t := by
  apply le_of_mul_le_mul_left _ ht
  nlinarith

theorem smallHeat (d t x : ℝ) (h : 0 ≤ d) (p : d ≤ t) :
    x-t ≤ x-d ∧ x-d ≤ x := by constructor <;> linarith

theorem crossLoss (x y b r : ℝ) (h : r=x-y) :
    x-b=r+(y-b) := by linarith

theorem conditionalPair (a i h k : ℝ) (e : a=i+h)
    (p : h ≥ k) (q : h ≥ 0) :
    a ≥ i+max k 0 := by
  rw [e]
  exact add_le_add_right (max_le p q) _

theorem subtractCenter (n c j e x y : ℝ)
    (h : |x-(n+c+j)| ≤ e) (p : |y-(n+c)| ≤ e) :
    |(x-y)-j| ≤ 2*e := by
  rw [abs_le] at *
  constructor <;> linarith

theorem twoBudget (u v t k : ℝ) (h : u ≤ v+t) (p : v ≤ k) :
    u-k ≤ t := by linarith

theorem signedMistake (i s d : ℝ) (h : d=i-s) (p : i<s) :
    d<0 := by linarith


/- Seam count, envelopes and joint tail. -/
theorem slabDeficit (a b c m : ℝ) :
    (2*(a+b)-1)*m-(2*(a-1)*m+2*b*m-(c-1)*(m+1))=
      c*(m-1)+2*c-1 := by ring

theorem seamNoOverlap (c : ℕ) (h : c ≥ 1) : 2*c-1 ≥ 1 := by omega

theorem fitCode (n l r t : ℝ) (hn : 0 ≤ n) (q : n*l ≤ t) (p : 0 ≤ l)
    (b : t < n*l+l) (a : l ≤ r) : 0 ≤ n*l ∧ t-n*l ≤ r ∧ 0 ≤ t := by
  have h := mul_nonneg hn p
  exact ⟨h,by linarith,by linarith⟩

theorem numberOfSeats (s t u v : ℝ) (h : u ≤ s*t) (q : s*t ≤ v) :
    u ≤ v := le_trans h q

theorem paySeam (x y u d h : ℝ) (hx : d ≤ x+h)
    (hy : y ≤ u) : d-u-h ≤ x-y := by linarith

theorem negativeTail (c t v h : ℝ) (h1 : t ≥ -v) (h2 : c ≤ h) :
    t-c ≥ -v-h := by linarith

theorem netDistance (l x : ℝ) : (l+x)^2 ≤ 2*l^2+2*x^2 := by
  nlinarith [sq_nonneg (l-x)]

theorem netOneTerm (a b c e : ℝ)
    (ha : a ≤ e) (hb : b ≤ 2*e+2*c) :
    (a+b)/2 ≤ 3*e/2+c := by linarith

theorem twoShare (x y r : ℝ) (h : 0 ≤ x) (k : 0 ≤ y) (p : x+y ≤ r) :
    4*x*y ≤ r^2 := by nlinarith [sq_nonneg (x-y)]

theorem linearEnvelope (s : Finset ι) (a v : ι → ℝ)
    (h : ∀ i ∈ s, a i ≤ 1) (p : ∀ i ∈ s, 0 ≤ v i) :
    ∑ i ∈ s, (a i*v i) ≤ ∑ i ∈ s, v i := by
  exact sum_le_sum fun i hi => mul_le_of_le_one_left (p i hi) (h i hi)

theorem rankProduct (s : Finset ι) (g : ι → ℝ) (a : ℝ) :
    ∑ j ∈ s, a*g j = a*(∑ j ∈ s, g j) := by rw [Finset.mul_sum]

theorem combinedTail (l k r m v c b : ℝ)
    (h : l ≥ k-c-2*v-v) (q : b ≤ r+2*v) (t : m=l-b) :
    m ≥ k-c-r-5*v := by linarith

theorem tailPositive (x u v : ℝ)
    (p : x ≥ u-5*v) (r : x ≥ -5*v) :
    x ≥ max u 0-5*v := by
  rw [ge_iff_le, sub_le_iff_le_add]
  exact max_le (by linarith) (by linarith)

theorem maxRankLower (x u : ℝ) (p : 0 ≤ x) (q : x ≥ u) :
    max u 0 ≤ x := max_le q p

theorem transferRate (w l b z v t eps : ℝ)
    (ht : 0 < t) (h : t < 1)
    (p : b ≥ z-5*v)
    (q : t*(l+b) ≤ (t/(1-t))*(w+eps)+v) :
    (1-t)*(l+z-(5+1/t)*v)-eps ≤ w := by
  have a : 0 < 1-t := by linarith
  have q' : (t*(l+b)-v)*(1-t) ≤ t*(w+eps) := by
    have e : t*(l+b)-v ≤ t*(w+eps)/(1-t) := by
      rw [← div_mul_eq_mul_div]
      linarith
    exact (le_div_iff₀ a).mp e
  have b' := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left p ht.le) a.le
  apply le_of_mul_le_mul_left _ ht
  field_simp
  nlinarith

theorem calibrationRemainder (d v h t c : ℝ) (a : v ≤ d+c)
    (b : t ≥ h-c) :
    v-t ≤ d-h+2*c := by linarith

#print axioms sideAccounting
#print axioms tridiagonalStep
#print axioms outwardAtSource
#print axioms orderFirst
#print axioms precisionProduct
#print axioms sechFraction
#print axioms predictorStationary
#print axioms twoFaces
#print axioms schurUnit
#print axioms gain
#print axioms conditioningSharp
#print axioms inverseBound
#print axioms covarianceSubstitution
#print axioms matrixError
#print axioms modeCount
#print axioms aggregate
#print axioms remainderOrder
#print axioms KLaug
#print axioms eraseFrame
#print axioms positiveAndNegative
#print axioms varianceRoute
#print axioms smallHeat
#print axioms crossLoss
#print axioms conditionalPair
#print axioms subtractCenter
#print axioms twoBudget
#print axioms signedMistake
#print axioms slabDeficit
#print axioms seamNoOverlap
#print axioms fitCode
#print axioms numberOfSeats
#print axioms paySeam
#print axioms negativeTail
#print axioms netDistance
#print axioms netOneTerm
#print axioms twoShare
#print axioms linearEnvelope
#print axioms rankProduct
#print axioms combinedTail
#print axioms tailPositive
#print axioms maxRankLower
#print axioms transferRate
#print axioms calibrationRemainder

end Anchor235
