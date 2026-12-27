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
namespace Thinning240

/- No model of the Wilson integrals in this file. -/

open Finset
variable {ι κ : Type*}


section Dyadic
theorem smallRadius {a z d R : ℝ} (hd : 0 ≤ d)
    (h : a * R ≤ 16 * z) : a * R * d ≤ 16 * z * d :=
  mul_le_mul_of_nonneg_right h hd

theorem oddElement {α z s t : ℝ} (hz : 0 ≤ z) (ha : 0 < α)
    (h : t ≤ s) (hr : 8 * s * z ≤ α) : t * z < 2 * α := by
  nlinarith [mul_le_mul_of_nonneg_right h hz]

theorem cosetRadius {s z R a : ℝ} (hz : 0 ≤ z)
    (ha : a ≤ 1) (hr : 0 ≤ R) (h : 8 * s * z ≤ a * R) :
    z + 2 * z * (3 * (s-1) + s) ≤ R := by
  nlinarith

theorem dyadicExpand {s z R a A B : ℝ} (ha : 0 ≤ a) (hr : 0 ≤ R) (hA : 0 ≤ A)
    (h : s^2 * A ≤ B) (hx : a * R ≤ 16 * z * s) :
    a^2 * A * R^2 ≤ (16 * z)^2 * B := by
  calc
    _ = (a * R)^2 * A := by ring
    _ ≤ (16 * z * s)^2 * A := by
      apply mul_le_mul_of_nonneg_right _ hA
      exact pow_le_pow_left₀ (by positivity) hx 2
    _ = (16 * z)^2 * (s^2 * A) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left h (by positivity)

theorem defectBranch {a U W : ℝ} (ha : 0 ≤ a) (ha' : a ≤ 1)
    (hU : 0 ≤ U) (h : U ≤ W) : a^2 * U ≤ W := by
  calc
    _ ≤ 1 * U := mul_le_mul_of_nonneg_right (by nlinarith) hU
    _ ≤ W := by linarith

theorem innerTail {a ip e : ℝ} (ha : 0 ≤ a) (h : a - ip ≤ e)
    (he : e ≤ a/2) : a^2 / 4 ≤ ip^2 := by
  nlinarith

theorem ballSecond {a p w : ℝ} (ha : 0 < a) (h : (a^2/4)*p ≤ a*w) :
    p ≤ 4*w/a := by
  apply (le_div_iff₀ ha).2
  apply le_of_mul_le_mul_left _ ha
  nlinarith

theorem entropyTail {x y t c : ℝ} (ht : x ≤ t)
    (h : t ≤ y) (hc : 0 ≤ c) : x ≤ y + c := by linarith

theorem gaussianRate {b L : ℝ} (hL : 0 ≤ L) :
    b^2 + 8*L ≤ 2*(b^2+8*L-4*L) ∧ b^2 ≤ b^2+8*L-4*L := by
  constructor <;> nlinarith

theorem tailTruncate {a x : ℝ} (ha : 0 ≤ a) :
    a * x ≤ 2 * a * Real.exp (x/2) := by
  have h := mul_le_mul_of_nonneg_left (Real.add_one_le_exp (x/2)) ha
  linarith

theorem lowerMean {s t p q : ℝ} (h : s ≤ t)
    (hu : q ≤ p) : q*(t-s) ≤ p*(t-s) :=
  mul_le_mul_of_nonneg_right hu (by linarith)

theorem entropyDebit {H m e L x : ℝ} (h : H - e ≤ m + L*(1-x)) :
    H - e - L*(1-x) ≤ m := by linarith

theorem fillDebit {m e L x y d : ℝ} (h : x*d ≤ m + L*(x-y)+e) :
    x*d-L*(x-y)-e ≤ m := by linarith

theorem tiltExponent {p v e : ℝ} (hp : 0 < p) (h : p*v ≤ e) :
    v ≤ e/p := (le_div_iff₀ hp).mpr (by linarith)
end Dyadic

section Density
theorem dtcIdentity {p q i s u w : ℝ}
    (h : p = q + w * i + s - u) (a b c : ℝ)
    (hq : -a ≤ q) (hs : -b ≤ s) (hu : u ≤ c) :
    w*i - (a+b+c) ≤ p := by linarith

theorem dtcCollect {d n q u v i : ℝ} (h :
    (q-1)*i - (n*(q-1)*u+u+q*((n-1)*v+u)) ≤ d) :
    (q-1)*i - q*(n-1)*v - (n*(q-1)+q+1)*u ≤ d := by
  linarith

theorem treeVariance {b L h E x : ℝ} (hh : x ≤ 4*E*h) (hl : 0 ≤ L) :
    (b^2+8*L)*x ≤ (b^2+8*L)*4*E*h := by
  have a := mul_le_mul_of_nonneg_left hh (show 0 ≤ b^2+8*L by positivity)
  linarith

theorem spacingCost {n T L E : ℝ} (hn : 0 < n) (hT : 0 < T) :
    (n/T + 8*L)*4*E*(4/n) = 16*E/T + 128*L*E/n := by
  field_simp
  ring

theorem removeOnce {a b p x : ℝ} (ha : a ≤ b)
    (h : b - p ≤ x) : a - p ≤ x := by linarith

theorem signedRank {R q A x y : ℝ} (h : y ≤ R+q*x+(q-1)*A) :
    y-q*x ≤ R+(q-1)*A := by linarith

theorem selectedLower {η p r x : ℝ} (h : η ≤ r) (hp : 1-p ≤ η/2)
    (hx : r-(1-p) ≤ x) : η/2 ≤ x := by linarith

theorem rectangularDivide {n q : ℝ} (hn : 0 < n) (hq : 0 < q) :
    ((n-1)*(q-1))/(n*q) = (1-1/n)*(1-1/q) := by
  field_simp
end Density

section Rectangle
theorem transferCondition {x y a b : ℝ} (h : x = y+a-b) (hb : 0 ≤ b) :
    x ≤ y+a := by linarith

theorem dualAfterMiddle {c m j e : ℝ} (h : c-m=j-e) (he : 0 ≤ e) :
    c ≤ j+m := by linarith

theorem lossInternal {p q a b c r d j m u v : ℝ}
    (hp : p ≤ c + a) (hc : c ≤ m + j)
    (hm : m ≤ (q-1)*u) (hj : j ≤ d)
    (hd : d = b + r - v) (hab : a+b ≤ u)
    (hv : 0 ≤ v) : p ≤ r+q*u := by linarith

theorem fixedRows {p q a r d b c : ℝ}
    (hp : p ≤ r-d+(q-1)*b+a) (hd : 0 ≤ d)
    (hb : b = 0) (ha : a ≤ c) : p ≤ r+c := by
  rw [hb] at hp
  linarith

theorem plantedLoss {s g b u e m : ℝ} (hl : s ≤ g + b)
    (hb : b ≤ e) (hg : g ≤ m + u) : s - u - e ≤ m := by linarith
end Rectangle

section Exchange
theorem crossGauge (a b c d l r u v : ℝ) :
    (a+l+u)+(b+r+v)-(c+l+v)-(d+r+u)=a+b-c-d := by ring

theorem crossOpposite (a b c d : ℝ) :
    c+d-a-b = -(a+b-c-d) := by ring

theorem crossProduct (p x y : ℝ) : p*(x+x-y-y)/2=p*x-p*y := by ring

theorem trimPair {r a x y : ℝ} (ha : a ≤ 2*r*x) (hy : 0 ≤ y) :
    a*y ≤ 2*r*(x*y) := by
  linarith [mul_le_mul_of_nonneg_right ha hy]

theorem clipTest {c d a x : ℝ} (h : c ≤ d + a)
    (hd : d ≤ x) : c-a ≤ x := by linarith

theorem returnDebit {l h f r : ℝ} (hh : h ≤ f) (hl : l = h+r) :
    l-r ≤ f := by linarith

theorem oneBand {l h f r b : ℝ} (hh : h ≤ l) (hr : r ≤ f)
    (hl : l = r + b) : h-f ≤ b := by linarith

theorem twoBad {h x y b c : ℝ} (hx : h-b ≤ x) (hy : h-b ≤ y) :
    h-b-c ≤ (x+y-c-c)/2 := by linarith

theorem crossLower {d x y j r u e : ℝ} (h : j ≤ x)
    (g : y ≤ r) (hu : u ≤ e)
    (hd : d/2 = x-y-u) : j-r-e ≤ d/2 := by linarith

theorem positiveDirection {p r f w : ℝ} (h : w ≤ 2*r*p)
    (hl : f ≤ w/2) : f ≤ r*p := by linarith

theorem klOmission {a b c f g p r : ℝ}
    (h : a = b - c + f) (hb : p ≤ b) (hc : c ≤ g) (hf : r ≤ f) :
    p - g + r ≤ a := by linarith

theorem separateBad {p t x : ℝ} (ht : p < 1)
    (hx : x ≤ (1-p)*t) : x/(1-p) ≤ t := by
  exact (div_le_iff₀ (by linarith : 0 < 1-p)).2 (by linarith)
end Exchange


section FiniteKL

theorem logTangentCost {x y s : ℝ} (hx : 0 < x) (hy : 0 < y)
    (hs : 0 < s) :
    Real.log x - Real.log y ≤ Real.log s + (x / y) * (1/s) - 1 := by
  have h := Real.log_le_sub_one_of_pos (by positivity : 0 < (x/y)/s)
  rw [Real.log_div (by positivity) hs.ne', Real.log_div hx.ne' hy.ne'] at h
  rw [← div_eq_mul_one_div]
  linarith

theorem goodReference {b q l s C : ℝ} (hb : 0 ≤ b) (hq : 0 < q)
    (hl : 0 < l) (hs : 0 < s) (h : b ≤ C*q) :
    b*(Real.log l - Real.log q) ≤ b*(Real.log s - 1) + (C/s)*l := by
  have a := mul_le_mul_of_nonneg_left (logTangentCost hl hq hs) hb
  have d := mul_le_mul_of_nonneg_right h (show 0 ≤ (l/q)*(1/s) by positivity)
  have e : C*q*((l/q)*(1/s)) = (C/s)*l := by field_simp
  rw [e] at d
  linarith

theorem rawCost {g p l q v : ℝ} (hp : 0 < p) (hl : 0 < l)
    (hg : 0 ≤ g) (h : g ≤ p) (hv : 0 < v) :
    g*(Real.log p - Real.log q) - g*(Real.log l - Real.log q)
      - ((p-g)*(Real.log v - 1) + (1/v)*l)
      ≤ p*(Real.log p - Real.log l) := by
  have c := goodReference (s := v) (C := 1) (sub_nonneg.mpr h) hp hl hv
    (show p-g ≤ 1*p by linarith)
  linarith

theorem finiteBudget (I : Finset ι) (f h b l : ι → ℝ)
    (C p s : ℝ)
    (hl : ∑ i ∈ I, l i = 1) (hb : ∑ i ∈ I, b i = p)
    (h0 : ∀ i ∈ I, f i ≤ b i*(s-1)+(C)*l i)
    (h1 : ∑ i ∈ I, h i ≤ ∑ i ∈ I, f i) :
    ∑ i ∈ I, h i ≤ p*(s-1)+C := by
  apply h1.trans
  apply (Finset.sum_le_sum h0).trans
  rw [Finset.sum_add_distrib, ← Finset.sum_mul, ← Finset.mul_sum, hl, hb]
  exact le_of_eq (by ring)

theorem finiteOpenFit (I : Finset ι) (P Q L G B : ι → ℝ)
    {p C s v e : ℝ} (hs : 0 < s) (hv : 0 < v)
    (hP : ∀ i ∈ I, 0 < P i) (hQ : ∀ i ∈ I, 0 < Q i)
    (hL : ∀ i ∈ I, 0 < L i)
    (hG : ∀ i ∈ I, 0 ≤ G i ∧ G i ≤ P i)
    (hB : ∀ i ∈ I, 0 ≤ B i ∧ B i ≤ C*Q i)
    (sP : ∑ i ∈ I, P i = 1) (sL : ∑ i ∈ I, L i = 1)
    (sG : ∑ i ∈ I, G i = p) (sB : ∑ i ∈ I, B i = p)
    (matching : ∑ i ∈ I, G i*(Real.log (L i) - Real.log (Q i)) ≤
      ∑ i ∈ I, B i*(Real.log (L i) - Real.log (Q i)) + e) :
    ∑ i ∈ I, G i*(Real.log (P i) - Real.log (Q i))
      - (p*(Real.log s-1)+C/s) - ((1-p)*(Real.log v-1)+1/v) - e ≤
      ∑ i ∈ I, P i*(Real.log (P i) - Real.log (L i)) := by
  have h := Finset.sum_le_sum (s := I) (fun i hi =>
    rawCost (q := Q i) (hP i hi) (hL i hi) (hG i hi).1 (hG i hi).2 hv)
  rw [Finset.sum_sub_distrib, Finset.sum_sub_distrib,
      Finset.sum_add_distrib, ← Finset.sum_mul, Finset.sum_sub_distrib,
      ← Finset.mul_sum, sL, sP, sG] at h
  have g := Finset.sum_le_sum (s := I) (fun i hi =>
    goodReference (hB i hi).1 (hQ i hi) (hL i hi) hs (hB i hi).2)
  rw [Finset.sum_add_distrib, ← Finset.sum_mul, ← Finset.mul_sum, sB, sL] at g
  linarith

theorem optimizeOpenFit {p C : ℝ} (hp : 0 < p) (hc : 0 < C) (h1 : p < 1) :
    p*(Real.log (C/p)-1)+C/(C/p) +
      ((1-p)*(Real.log (1/(1-p))-1)+1/(1/(1-p))) =
    p*Real.log (C/p) - (1-p)*Real.log (1-p) := by
  rw [Real.log_div one_ne_zero (by linarith : 1-p ≠ 0), Real.log_one,
    one_div, one_div, inv_inv]
  have ce : C/(C/p) = p := by field_simp
  rw [ce]
  ring
end FiniteKL

#print axioms smallRadius
#print axioms oddElement
#print axioms cosetRadius
#print axioms dyadicExpand
#print axioms defectBranch
#print axioms innerTail
#print axioms ballSecond
#print axioms entropyTail
#print axioms gaussianRate
#print axioms tailTruncate
#print axioms lowerMean
#print axioms entropyDebit
#print axioms fillDebit
#print axioms tiltExponent
#print axioms dtcIdentity
#print axioms dtcCollect
#print axioms treeVariance
#print axioms spacingCost
#print axioms removeOnce
#print axioms signedRank
#print axioms selectedLower
#print axioms rectangularDivide
#print axioms transferCondition
#print axioms dualAfterMiddle
#print axioms lossInternal
#print axioms fixedRows
#print axioms plantedLoss
#print axioms crossGauge
#print axioms crossOpposite
#print axioms crossProduct
#print axioms trimPair
#print axioms clipTest
#print axioms returnDebit
#print axioms oneBand
#print axioms twoBad
#print axioms crossLower
#print axioms positiveDirection
#print axioms klOmission
#print axioms separateBad
#print axioms logTangentCost
#print axioms goodReference
#print axioms rawCost
#print axioms finiteBudget
#print axioms finiteOpenFit
#print axioms optimizeOpenFit

end Thinning240
