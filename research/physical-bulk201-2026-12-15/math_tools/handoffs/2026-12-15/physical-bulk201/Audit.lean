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
namespace Bulk201



open Finset
variable {ι : Type*}


section Locality

theorem scaledEdge (s t p q x y : ℝ) :
    p^2 * t^2 * x*y + q^2*s^2*y*x - 2*(p*s*x)*(q*t*y)
      = (s*q-t*p)^2 * x*y := by ring

theorem ramp (a b x y t : ℝ) :
    (a*(1-(1-t)*x))*(b*y) - (b*(1-(1-t)*y))*(a*x)
      = a*b*(y-x) := by ring

theorem rampEnergy (a x t : ℝ) (ht : 0 ≤ t) (ht' : t ≤ 1) :
    a^2 ≤ 2*((a*(1-(1-t)*x))^2 + (a*x)^2) := by
  have h : (1-t)^2 ≤ 1 := by nlinarith
  have h' := mul_le_mul_of_nonneg_right h (sq_nonneg (a*x))
  nlinarith [sq_nonneg (a*(1-(1-t)*x) - a*(1-t)*x)]

theorem rampPair (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by nlinarith [sq_nonneg (a-b)]

theorem slope (a b s t : ℝ)
    (ha : 0 ≤ a) (ha' : a ≤ 1) (hb : 0 ≤ b) (hb' : b ≤ 1)
    (h : s^2 ≤ t^2) : (a*b*s)^2 ≤ t^2 := by
  rw [mul_pow]
  have h₀ : 0 ≤ a*b := mul_nonneg ha hb
  have h₁ : a*b ≤ 1 := by nlinarith
  exact (mul_le_of_le_one_left (sq_nonneg s) (by nlinarith : (a*b)^2 ≤ 1)).trans h

theorem rampConstant : (18:ℝ)*4*2=144 := by norm_num

theorem stepConstant : (18:ℝ)*4^2=288 := by norm_num

theorem ratio (e : ℝ) (he : e ≤ 3) : 288*e/4096 < 1/4 := by linarith

theorem largeCut (j x : ℝ) (h : x < j+1) (hj : 1 ≤ j) :
    x/2 ≤ j := by linarith

theorem dyad (a : ℝ) (ha : a^2 = 2) (hp : 1 < a) :
    1/(a-1) = a+1 := by
  apply (div_eq_iff (by linarith : a-1 ≠ 0)).2
  nlinarith

theorem derivative (a b t : ℝ) :
    (a+t*b)^2 = a^2 + 2*t*a*b + t^2*b^2 := by ring

theorem witness (x y a : ℝ) (h : a ≤ x) (hy : x-y ≤ a/2) : a/2 ≤ y := by linarith

theorem secondWitness (x y a : ℝ) (ha : 0 ≤ a)
    (h : a/2 ≤ y) (hy : y^2 ≤ x) : a^2/4 ≤ x := by nlinarith

theorem readBit (a b c : ℝ) (h : a = b+c/4) :
    (1+a)/2-(1+b)/2=c/8 := by linarith

theorem pairedSplit (a b u v : ℝ) :
    a*b-u*v = (a-u)*b + u*(b-v) := by ring

theorem leafBounds (a b c : ℝ) (ha : a ≤ c^2/16) (hb : b ≤ c^2/16) :
    c^2/2 + a+b-c^2 ≤ -3*c^2/8 := by linarith

theorem productRead (a b u v e : ℝ)
    (hu : |u| ≤ 1) (hb : |b| ≤ 1)
    (h : |a-u| ≤ e) (h' : |b-v| ≤ e) :
    |a*b-u*v| ≤ 2*e := by
  rw [pairedSplit]
  apply (abs_add_le _ _).trans
  rw [abs_mul, abs_mul]
  have h₁ := mul_le_of_le_one_right (abs_nonneg (a-u)) hb
  have h₂ := mul_le_of_le_one_left (abs_nonneg (b-v)) hu
  linarith

theorem testTrue (p a b e : ℝ)
    (h : p-2*e ≤ a) (h' : b ≤ 2*e) (hs : 12*e < p) (hp : 0 < p) :
    p/2 < a-b := by linarith

theorem testNull (p a b e : ℝ)
    (h : a ≤ 2*e) (h' : -2*e ≤ b) (hs : 12*e < p) (hp : 0 < p) :
    a-b < p/2 := by linarith

theorem cover (s : Finset ι) (b : ι → ℝ) (t : ℝ) (h : ∀ i ∈ s, b i ≤ t) :
    ∑ i ∈ s, b i ≤ s.card * t := by
  calc
    _ ≤ ∑ _i ∈ s, t := sum_le_sum h
    _ = _ := by rw [sum_const, nsmul_eq_mul]

end Locality

section Segments

theorem crossed (a b c d : ℝ) :
    a*b - a*d - c*b + c*d = (a-c)*(b-d) := by ring

theorem mixedTwice (s : Finset ι) (a b : ι → ℝ) :
    (∑ i ∈ s, a i ^ 2) - 2*(∑ i ∈ s, a i * b i) + (∑ i ∈ s, b i ^ 2)
        = ∑ i ∈ s, (a i - b i)^2 := by
  rw [mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
  exact sum_congr rfl fun _ _ => by ring

theorem individual (s : Finset ι) (w : ι → ℝ) (i : ι) (h : i ∈ s) :
    (w i)^2 ≤ ∑ j ∈ s, (w j)^2 :=
  single_le_sum (f := fun j => w j ^ 2) (fun j _ => sq_nonneg (w j)) h

theorem mixDomination (s : Finset ι) (p q : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ p i) (h' : ∀ i ∈ s, 0 ≤ q i) :
    ∑ i ∈ s, p i*q i ≤ (∑ i ∈ s, p i)*(∑ i ∈ s, q i) := by
  rw [sum_mul]
  apply sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_left (single_le_sum h' hi) (h i hi)

theorem mixtureRank (a b c r : ℝ) (h : c ≤ a*b) (hr : 0 < r) :
    c/r ≤ r*(a/r)*(b/r) := by
  have e : r*(a/r)*(b/r)=a*b/r := by field_simp
  rw [e]; exact div_le_div_of_nonneg_right h hr.le

theorem segment (a b p z : ℝ) (h : a^2 ≤ b*p)
    (_hz : 0 < z) : (a/z)^2 ≤ b*p/z^2 := by
  rw [div_pow]
  exact div_le_div_of_nonneg_right h (sq_nonneg _)

theorem segmentLower (a c u t : ℝ) (ha : 0 ≤ a)
    (h : a ≤ c) (hc : c^2 ≤ t * u) (ht : 0 < t) : a^2 / t ≤ u := by
  apply (div_le_iff₀ ht).2
  nlinarith

theorem densityInsert (z w v l c : ℝ)
    (h : l^2 ≤ c*v) (hz : 0 < z) (hw : 0 < w) :
    (l/z)^2 ≤ (c*w/z^2)*(v/w) := by
  have eq : (c*w/z^2)*(v/w) = c*v/z^2 := by field_simp
  rw [eq, div_pow]; exact div_le_div_of_nonneg_right h (sq_nonneg _)

theorem doubleEnd (l x y b : ℝ) (h : 16*b ≤ l) (hx : x ≤ b) (hy : y ≤ b) :
    14*b ≤ l-x-y := by linarith

theorem lowBoth (x y b : ℝ) (h : 14*b ≤ x+y) (hx : x < 7*b) :
    7*b < y := by linarith

theorem wallCut (a b c d v : ℝ) (ha : 7*v ≤ a) (hb : b ≤ 3*v)
    (hc : -v ≤ c) (h : d = a-b+c) : 3*v ≤ d := by linarith

theorem negativeTail (a b v : ℝ) (ha : 3*v ≤ a) (hb : -v ≤ b) :
    2*v ≤ a+b := by linarith

theorem lostBridge (a b c v : ℝ)
    (ha : 3*v ≤ a) (hb : -v/2 ≤ b) (hc : -v/2 ≤ c) : 2*v ≤ a+b+c := by linarith

theorem twoCosts (a b c : ℝ) (ha : 0 ≤ a) (hb : a ≤ b)
    (h : b^2 ≤ c*a) : a=0 ∨ b ≤ c := by
  by_cases hz : a=0
  · exact Or.inl hz
  · right
    by_contra! hf
    nlinarith [mul_lt_mul_of_pos_right hf (lt_of_le_of_ne ha (Ne.symm hz))]

theorem productMean (a b : ℝ) : 4*a*b ≤ (a+b)^2 := by nlinarith [sq_nonneg (a-b)]


theorem averageFalse (a b w : ℝ) (h : a^2 ≤ b*a+w^2)
    (hw : 0 ≤ w) (hb : 0 ≤ b) : a ≤ b+w := by
  by_contra! hf
  nlinarith [mul_pos (by linarith : 0 < a-b-w) (by linarith : 0 < a),
    mul_nonneg hw (by linarith : 0 ≤ a-w)]

end Segments


section Separators

theorem splitInformation (s x y u v a b z : ℝ)
    (h : s = x+y-z) (hu : u = s-a) (hv : v = s-b) :
    s-z = (a+b-x-y)+u+v := by linarith

theorem tiltChain (j sx sy xy a b c : ℝ) (h : j*c = sx*sy)
    (hc : 0 < c) (hsx : 0 < sx) (hsy : 0 < sy)
    (hxy : 0 < xy) (ha : 0 < a) (hb : 0 < b) :
    j/(xy*c) = xy/(a*b)*(j*b/(sy*xy))*(j*a/(sx*xy)) := by
  field_simp
  linear_combination -j*h

theorem chooseOne (u v x y t : ℝ) (h : t ≤ u+v+x+y) :
    t/4 ≤ u ∨ t/4 ≤ v ∨ t/4 ≤ x ∨ t/4 ≤ y := by
  by_contra! h1
  rcases h1 with ⟨h1,h2,h3,h4⟩
  linarith

theorem middleLoss (s x y z t : ℝ)
    (h1 : 2*t ≤ s) (h2 : -t/3 ≤ x) (h3 : -t/3 ≤ y) (h4 : -t/3 ≤ z) :
    t ≤ s+x+y+z := by linarith

theorem linkedSwap (a b c d s t : ℝ) (ha : s+5*t ≤ a)
    (hb : -t ≤ b) (hc : c ≤ t) (hd : d ≤ t) :
    s ≤ (a-t)+(b-t)-c-d := by linarith

theorem fourTails (e : ℝ) : e+e+e+16*e+16*e=35*e := by ring

theorem oneTail (e : ℝ) : e+4*e+4*e+e+e=11*e := by ring

theorem sumError (s t u v w : ℝ) (hs : t+2*w ≤ s) (hu : u ≤ w)
    (hv : -w ≤ v) : t ≤ s-u+v := by linarith

theorem tiltError (u v s t : ℝ) (hu : u ≤ t) (hv : -t ≤ v) (h : 3*t ≤ s) :
    t ≤ s+v-u := by linarith

theorem centerSum (l l' r r' : ℝ) :
    (l+l')*(r+r') = l*r + l*r' + l'*r + l'*r' := by ring

theorem twiceCenter (s : Finset ι) (l l' r r' : ι → ℝ)
    (h : ∑ x ∈ s, l' x*r' x=∑ x ∈ s, l x*r x)
    (k : ∑ x ∈ s, l' x*r x=∑ x ∈ s, l x*r' x) :
    ∑ x ∈ s, (l x + l' x)*(r x+r' x) =
    2*((∑ x ∈ s, l x*r x)+(∑ x ∈ s, l x*r' x)) := by
  simp only [centerSum, sum_add_distrib, h, k]
  ring

theorem actualTilt (l r a b : ℝ)
    (hl : 0 ≤ l) (hr : 0 ≤ r) (ha : l ≤ a) (hb : r ≤ b) :
    l*r ≤ a*b := mul_le_mul ha hb hr (hl.trans ha)

theorem crossedTilt (k a m h : ℝ) (hm : 0 < m) (hh : 0 < h)
    (ha : 0 < a) (hk : k ≤ a) :
    (k/m)/(a/(2*h)) ≤ 2*h/m := by
  field_simp
  nlinarith

theorem neutralCross (a b c d g h u v : ℝ) (hb : 0 < b) (hd : 0 < d)
    (hg : 0 < g) (hh : 0 < h) (hu : 0 < u) (hv : 0 < v) :
    ((a/(g*u))*(c/(h*v)))/((b/(g*v))*(d/(h*u))) = a*c/(b*d) := by
  field_simp

theorem squareTest (p q a : ℝ) (h : a^2 = p*q) (h' : 0 < p+q) :
    ((p+q)/2)*(2*a/(p+q)) = a ∧ 4*a^2 ≤ (p+q)^2 := by
  constructor
  · field_simp
  · nlinarith [sq_nonneg (p-q)]

theorem orientation (r u v : ℝ) (h : 2*r ≤ u+v) :
    r ≤ u ∨ r ≤ v := by
  by_contra! hh; linarith

theorem modeTail (s : Finset ι) (w : ι → ℝ)
    (hn : ∀ i ∈ s, 0 ≤ w i) (u : ℝ)
    (hu : ∀ i ∈ s, w i ≤ u) (h : ∑ i ∈ s, w i = 1) :
    ∑ i ∈ s, (w i)^2 ≤ u := by
  calc
    _ ≤ ∑ i ∈ s, w i*u := sum_le_sum fun i hi => by
      rw [sq]; exact mul_le_mul_of_nonneg_left (hu i hi) (hn i hi)
    _ = _ := by rw [← sum_mul, h, one_mul]


end Separators

#print axioms scaledEdge
#print axioms ramp
#print axioms rampEnergy
#print axioms rampPair
#print axioms slope
#print axioms rampConstant
#print axioms stepConstant
#print axioms ratio
#print axioms largeCut
#print axioms dyad
#print axioms derivative
#print axioms witness
#print axioms secondWitness
#print axioms readBit
#print axioms pairedSplit
#print axioms leafBounds
#print axioms productRead
#print axioms testTrue
#print axioms testNull
#print axioms cover
#print axioms crossed
#print axioms mixedTwice
#print axioms individual
#print axioms mixDomination
#print axioms mixtureRank
#print axioms segment
#print axioms segmentLower
#print axioms densityInsert
#print axioms doubleEnd
#print axioms lowBoth
#print axioms wallCut
#print axioms negativeTail
#print axioms lostBridge
#print axioms twoCosts
#print axioms productMean
#print axioms averageFalse
#print axioms splitInformation
#print axioms tiltChain
#print axioms chooseOne
#print axioms middleLoss
#print axioms linkedSwap
#print axioms fourTails
#print axioms oneTail
#print axioms sumError
#print axioms tiltError
#print axioms centerSum
#print axioms twiceCenter
#print axioms actualTilt
#print axioms crossedTilt
#print axioms neutralCross
#print axioms squareTest
#print axioms orientation
#print axioms modeTail

end Bulk201
