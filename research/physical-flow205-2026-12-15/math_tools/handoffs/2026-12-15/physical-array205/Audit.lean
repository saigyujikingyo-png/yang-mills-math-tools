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

/- Finite product, scalar, and averaging certificates for DA. -/
noncomputable section
namespace Array205
open Finset
variable {ι : Type*}

section FixedCircle

theorem bridgeTime (s d D : ℝ) (hs : 0 ≤ s) (hD : 0 < D) (hd : D/8 ≤ d) :
    3 + 216*s/d^2 ≤ 3 + 13824*s/D^2 := by
  have hp : 0 < d := by linarith
  have ht : D^2 ≤ 64*d^2 := by
    nlinarith [mul_nonneg (show 0 ≤ 8*d-D by linarith)
      (show 0 ≤ 8*d+D by linarith)]
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left ht hs]

theorem transfer (p b d : ℝ) (hb : 0 < b) (hd : d^2 ≤ b*p) :
    d^2/b ≤ p := by rw [div_le_iff₀ hb]; nlinarith

theorem cappedExcess (r R : ℝ) (hr : 0 ≤ r) (hR : 0 < R) :
    r - min r R ≤ r^2/R := by
  rw [le_div_iff₀ hR]
  rcases le_total r R with h|h
  · rw [min_eq_left h]; nlinarith
  · rw [min_eq_right h]; nlinarith [sq_nonneg (r-R)]

theorem cappedMass (a b R z d : ℝ) (hR : 0 < R)
    (he : a*R = 4*b) (hd : a ≤ d) (hz : d-z ≤ b/R) :
    3*a/4 ≤ z := by
  rw [le_div_iff₀ hR] at hz
  apply (mul_le_mul_iff_left₀ hR).mp
  nlinarith [mul_le_mul_of_nonneg_right hd hR.le]

theorem phaseCost (a b x : ℝ) (h : x/3 ≤ a+b) (h' : a+b ≤ x) :
    x/6 ≤ (a+b)/2 ∧ (a+b)/2 ≤ x/2 := by constructor <;> linarith

theorem oneBad (a b c : ℝ) (h : a ≤ b + a/2 + c) (h' : c ≤ a/4) :
    a/4 ≤ b := by linarith

theorem twoBad (a b c d : ℝ) (ha : 0 ≤ a) (h : a ≤ b+a/2+c+d)
    (hc : c ≤ a/8) (hd : d ≤ a/16) : a/4 ≤ b := by linarith

theorem menuCost (h w C v m : ℝ) (hh : 0 < h) (hw : 1/2 ≤ w)
    (hv : 0 ≤ v) (he : w*v/h ≤ m) (hm : m ≤ 4*C) :
    v ≤ 8*C*h := by
  rw [div_le_iff₀ hh] at he
  nlinarith [mul_le_mul_of_nonneg_right hw hv, mul_le_mul_of_nonneg_right hm hh.le]

theorem finiteBand (a low mid hi : ℝ) (h : a/2 ≤ low+mid+hi)
    (hl : low ≤ a/8) (hh : hi ≤ 2*(a/16)) : a/4 ≤ mid := by linarith

theorem payShort (a t v h c : ℝ) (ha : 0 < a) (hh : 0 < h)
    (hc : c * 32*t ≤ a^2) (hp : 0 ≤ c) (hv : a*v ≤ 8*t*h) :
    c*v/h ≤ a/4 := by
  rw [div_le_iff₀ hh]
  apply (mul_le_mul_iff_right₀ ha).mp
  nlinarith [mul_le_mul_of_nonneg_left hv hp, mul_le_mul_of_nonneg_right hc hh.le]

end FixedCircle

section Product

theorem mulRemain (s : Finset ι) (z : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ z i ∧ z i ≤ 1) :
    0 ≤ ∏ i ∈ s, z i ∧ (∏ i ∈ s, z i) ≤ 1 := by
  exact ⟨prod_nonneg (fun i hi => (h i hi).1),
    prod_le_one (fun i hi => (h i hi).1) (fun i hi => (h i hi).2)⟩

theorem prodCost (s : Finset ι) (z : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ z i ∧ z i ≤ 1) :
    1 - (∏ i ∈ s, z i) ≤ ∑ i ∈ s, (1-z i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert a t ha ih =>
    have h' := fun i (hi : i ∈ t) => h i (Finset.mem_insert_of_mem hi)
    have hp := (mulRemain t z h').2
    have hz := (h a (mem_insert_self a t)).2
    rw [prod_insert ha, sum_insert ha]
    nlinarith [ih h', mul_nonneg (sub_nonneg.mpr hz) (sub_nonneg.mpr hp)]

theorem prodSmooth (s : Finset ι) (z : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ z i ∧ z i ≤ 1) :
    (∏ i ∈ s, z i) * (∑ i ∈ s, (1-z i)) ≤ 1-(∏ i ∈ s, z i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert a t ha ih =>
    have h' := fun i (hi : i ∈ t) => h i (Finset.mem_insert_of_mem hi)
    obtain ⟨hx, hy⟩ := h a (mem_insert_self a t)
    obtain ⟨hp, hq⟩ := mulRemain t z h'
    have hz : z a * (∏ i ∈ t, z i) ≤ 1 := by
      nlinarith [mul_le_mul_of_nonneg_left hq hx]
    rw [prod_insert ha, sum_insert ha]
    nlinarith [mul_le_mul_of_nonneg_left (ih h') hx,
      mul_nonneg (sub_nonneg.mpr hz) (sub_nonneg.mpr hy)]

theorem prodSquare (s : Finset ι) (z : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ z i ∧ z i ≤ 1) :
    (∏ i ∈ s, z i)^2 * (∑ i ∈ s, (1-z i)) ≤ 1-(∏ i ∈ s, z i) := by
  obtain ⟨hp, hq⟩ := mulRemain s z h
  nlinarith [mul_le_mul_of_nonneg_left (prodSmooth s z h) hp,
    mul_nonneg (sub_nonneg.mpr hq) (sub_nonneg.mpr hq)]

theorem proxErr (z : ℝ) (hz : 0 ≤ z) (ho : z ≤ 1) :
    (1-z)^2 ≤ 1-z := by nlinarith

theorem pairBound (x y : ℝ) : (x+y)^2 ≤ 2*x^2+2*y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem oneSegment (d e a c r v w : ℝ) (hr : 0 ≤ r)
    (h : d ≤ 2*e+2*a) (h' : a ≤ 3*r*v+6*w) (hv : v ≤ c) :
    d ≤ 2*e + 6*r*c+12*w := by
  nlinarith [mul_le_mul_of_nonneg_left hv hr]

theorem phaseFloor (d a e u z : ℝ) (hd : 24*a ≤ d) (he : e ≤ 6*a)
    (h : d ≤ 2*e+2*u) (h' : u/6 ≤ z) : a ≤ z := by linarith

theorem phaseTiny (a e d r : ℝ) (he : e ≤ a^2/1024) (hd : d ≤ a^2/1024)
    (hr : r ≤ 2*e+2*d) : r ≤ a^2/256 := by linarith

theorem markovShort (a v p : ℝ) (ha : 0 < a) (hv : 0 < v)
    (h : p*(8*v/a) ≤ v) : p ≤ a/8 := by
  rw [← mul_div_assoc, div_le_iff₀ ha] at h
  apply (mul_le_mul_iff_left₀ hv).mp
  nlinarith

theorem markovAuxiliary (a p : ℝ) (ha : 0 < a)
    (h : p*(a/16) ≤ a^2/256) : p ≤ a/16 := by
  apply (mul_le_mul_iff_left₀ ha).mp
  nlinarith

end Product

section Spectrum

theorem generating (s : Finset ι) (x : ι → ℝ) (t : ℝ) :
    (∏ i ∈ s, (1-x i+(1-t)*x i)) = ∏ i ∈ s, (1-t*x i) := by
  apply Finset.prod_congr rfl
  intro i _
  ring

theorem smallCount (s : Finset ι) (x : ι → ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i ∧ x i ≤ 1) :
    (2+(∑ i ∈ s, x i))*(∏ i ∈ s, (1-x i/2)) ≤ 2 := by
  have h := prodSmooth s (fun i => 1-x i/2) (by
    intro i hi
    obtain ⟨h0,h1⟩ := hx i hi
    constructor <;> linarith)
  have he : (∑ i ∈ s, (1-(1-x i/2))) = (∑ i ∈ s, x i)/2 := by
    rw [div_eq_mul_inv, Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro i _
    ring
  rw [he] at h
  linarith

theorem escape (p d s L : ℝ) (h : d ≤ p+s*L) : d-s*L ≤ p := by linarith

theorem fastGate (x y t : ℝ) (hy : 0 ≤ y)
    (h : y ≤ 1-x) (ht : t ≤ 1) : t*y ≤ 1-x := by nlinarith

theorem slowGate (a b x m : ℝ) (hb : b*(2+m) ≤ x)
    (hp : 0 ≤ b) (hm : a ≤ m) : a*b ≤ x := by
  nlinarith [mul_le_mul_of_nonneg_right hm hp]

theorem sparsePower (b x r t m : ℝ) (hb : 0 ≤ b) (hr : 0 ≤ r)
    (he : b*(2+m) ≤ t) (hx : x ≤ r*m) : b*x ≤ t*r := by
  nlinarith [mul_le_mul_of_nonneg_left hx hb, mul_le_mul_of_nonneg_right he hr]

theorem spectrumCover (l b r : ℝ) (h : l = 1-b) : l+b*(1-r)=1-b*r := by
  rw [h]; ring

theorem totalTail (a p d : ℝ) (h : p/2 ≤ d) (h' : d ≤ a/16) :
    p ≤ a/8 := by linarith

theorem many (d m p : ℝ) (h : d ≤ m) (h' : m ≤ d/2+p) :
    d/2 ≤ p := by linarith

theorem window (d q m l r x : ℝ) (hm : d*q/2 ≤ m)
    (hl : l ≤ d*q/8) (hr : r ≤ d*q/8) (h : m ≤ l+r+x) :
    d*q/4 ≤ x := by linarith

theorem survive (d l p : ℝ) (h : d/2 ≤ l) (h' : l ≤ p+d/8) :
    3*d/8 ≤ p := by linarith

theorem realPower (x : ℝ) : 1-(1-x)^2 = 2*x-x^2 := by ring

end Spectrum

section LocalAndJoint

theorem pinLength (n m t : ℝ) (hn : 4*t ≤ n) (hm : 2 ≤ m) (ht : m ≤ t) :
    n-1+(m-1)*(n/(2*t)+1) ≤ 2*n := by
  have hp : 0 < t := by linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right ht (show 0 ≤ n by linarith),
    mul_le_mul_of_nonneg_right ht hp.le, mul_le_mul_of_nonneg_right hn hp.le]

theorem cauchySum (s : Finset ι) (x y : ι → ℝ) :
    (∑ i ∈ s, x i*y i)^2 ≤ (∑ i ∈ s, (x i)^2)*(∑ i ∈ s, (y i)^2) :=
  Finset.sum_mul_sq_le_sq_mul_sq s x y

theorem cauchyPin (s : Finset ι) (x : ι → ℝ) :
    (∑ i ∈ s, x i)^2 ≤ (s.card:ℝ)*(∑ i ∈ s, (x i)^2) := by
  simpa using cauchySum s (fun _ => 1) x

theorem sineVariance (x c : ℝ) (hx : 0 ≤ x) (ho : x ≤ 1) (hc : c^2 ≤ 1) :
    (1-x)^2/2 ≤ (1-x^2)/2-(x-x^2)*c^2 := by
  nlinarith [mul_nonneg (show 0 ≤ x-x^2 by nlinarith) (sub_nonneg.mpr hc)]

theorem smallRate (x a : ℝ) (ha : 0 ≤ a) (h : 0 ≤ x) (h' : x ≤ 1) :
    (1-x)*a ≤ (1-x^2)*a := by
  apply mul_le_mul_of_nonneg_right _ ha
  nlinarith

theorem telescope (a b : ℝ) (ha : 0 ≤ a) (h : a^2 ≤ 2*a*b) :
    a = 0 ∨ a ≤ 2*b := by
  rcases ha.eq_or_lt with e|e
  · exact Or.inl e.symm
  right
  by_contra! h'
  nlinarith

theorem smoothChoice (a T v : ℝ) (hp : 0 < v) (h : a = T*v^2) :
    T*v+a/v=2*T*v := by rw [h]; field_simp; ring

theorem blockPower (h : ℝ) (hh : h ≤ 1) (k : ℕ) :
    (1+(k:ℝ)*h)*(1-h)^k ≤ 1 := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [pow_succ, Nat.cast_succ]
    have hl : (1+((k:ℝ)+1)*h)*(1-h) ≤ 1+(k:ℝ)*h := by
      nlinarith [show 0 ≤ (k:ℝ)*h^2 by positivity]
    have hm := mul_le_mul_of_nonneg_right hl (pow_nonneg (sub_nonneg.mpr hh) k)
    nlinarith

theorem degreeDecay (h : ℝ) (hp : 0 < h) (hh : h ≤ 1) (k : ℕ) :
    (k:ℝ)*((1-h)^k)^2 ≤ 1/(2*h) := by
  have hx := blockPower h hh (k*2)
  rw [pow_mul, Nat.cast_mul, Nat.cast_ofNat] at hx
  rw [le_div_iff₀ (by positivity : (0:ℝ)<2*h)]
  nlinarith [sq_nonneg ((1-h)^k)]

theorem paired (a b c d : ℝ) :
    (a-b)*(c-d)=a*c+b*d-a*d-b*c := by ring

theorem signCheck (eta q r t e : ℝ) (h : |eta-q| ≤ e)
    (h' : |q-r+t| ≤ e) : |eta+t| ≤ 2*e+|r| := by
  rw [abs_le] at h h' ⊢
  constructor <;> linarith [le_abs_self r, neg_le_abs r]

theorem lowPrecision (v q a : ℝ) (hv : 0 < v) (hq : 0 < q) (ha : a ≤ q/4) :
    a/(q^2*v) ≤ 1/(4*q*v) := by
  field_simp
  nlinarith

end LocalAndJoint
#print axioms bridgeTime
#print axioms transfer
#print axioms cappedExcess
#print axioms cappedMass
#print axioms phaseCost
#print axioms oneBad
#print axioms twoBad
#print axioms menuCost
#print axioms finiteBand
#print axioms payShort
#print axioms mulRemain
#print axioms prodCost
#print axioms prodSmooth
#print axioms prodSquare
#print axioms proxErr
#print axioms pairBound
#print axioms oneSegment
#print axioms phaseFloor
#print axioms phaseTiny
#print axioms markovShort
#print axioms markovAuxiliary
#print axioms generating
#print axioms smallCount
#print axioms escape
#print axioms fastGate
#print axioms slowGate
#print axioms sparsePower
#print axioms spectrumCover
#print axioms totalTail
#print axioms many
#print axioms window
#print axioms survive
#print axioms realPower
#print axioms pinLength
#print axioms cauchySum
#print axioms cauchyPin
#print axioms sineVariance
#print axioms smallRate
#print axioms telescope
#print axioms smoothChoice
#print axioms blockPower
#print axioms degreeDecay
#print axioms paired
#print axioms signCheck
#print axioms lowPrecision

end Array205
