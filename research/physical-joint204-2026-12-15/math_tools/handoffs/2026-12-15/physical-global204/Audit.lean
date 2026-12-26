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

/- Finite sums and scalar certificates. No analytic lemma is postulated. -/
noncomputable section
namespace Global204
open Finset
variable {ι : Type*}

section Cover

theorem completion (f u x : ℝ) (hx : 0 ≤ x) :
    x/(1+x)*f^2 ≤ (f-u)^2+x*u^2 := by
  rw [div_mul_eq_mul_div, div_le_iff₀ (by linarith : 0 < 1+x)]
  nlinarith [sq_nonneg (f-(1+x)*u)]

theorem completionSharp (f x : ℝ) (hx : 0 ≤ x) :
    x/(1+x)*f^2 = (f-f/(1+x))^2+x*(f/(1+x))^2 := by
  have hd : 0 < 1+x := by linarith
  field_simp
  ring

theorem resolventDrop (x e : ℝ) (hx : 0 ≤ x) (he : e*(1+x) ≤ 1) :
    x/(1+x) ≤ 1-e := by
  rw [div_le_iff₀ (by linarith : 0 < 1+x)]
  nlinarith

theorem resolventUpper (x e : ℝ) (hx : 0 ≤ x)
    (he : 0 ≤ e) (hl : 1-x ≤ e) : 1-e ≤ 2*(x/(1+x)) := by
  rw [← mul_div_assoc, le_div_iff₀ (by linarith : 0 < 1+x)]
  nlinarith

theorem jointScale (a b : ℝ) (ha : 0 < a) (hb : 1 ≤ b) :
    a/(1+a) ≤ b*((a/b)/(1+a/b)) := by
  have hb' : 0 < b := by linarith
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left hb (sq_nonneg a)]

theorem pairCancellation (p q r u v m : ℝ)
    (hp : p+u^2=m) (hq : q+v^2=m) :
    2*(r+u*v-m) = -(p+q-2*r)-(u-v)^2 := by linarith

theorem fullCancellation (s : Finset ι) (w p q : ι → ℝ) (u v m : ℝ)
    (hp : (∑ i ∈ s, w i*(p i)^2)+u^2=m)
    (hq : (∑ i ∈ s, w i*(q i)^2)+v^2=m) :
    2*((∑ i ∈ s, w i*p i*q i)+u*v-m) =
      -(∑ i ∈ s, w i*(p i-q i)^2)-(u-v)^2 := by
  have hsum : (∑ i ∈ s, w i*(p i-q i)^2) =
      (∑ i ∈ s, w i*(p i)^2)+(∑ i ∈ s, w i*(q i)^2)-
         2*(∑ i ∈ s, w i*p i*q i) := by
    rw [mul_sum, ← sum_add_distrib, ← sum_sub_distrib]
    apply sum_congr rfl
    intro i _
    ring
  rw [hsum]
  linarith

theorem oneEdge (a b t k : ℝ) (ht : 0 ≤ t) (hk : t ≤ k)
    (ha : 0 ≤ a) (hb : 0 ≤ b) : t*a*b ≤ k*(a^2+b^2)/2 := by
  nlinarith [mul_le_mul_of_nonneg_right hk (mul_nonneg ha hb),
    mul_nonneg (le_trans ht hk) (sq_nonneg (a-b))]

theorem degree18 (k v : ℝ) : 18*(k*v/2)=9*k*v := by ring

theorem reserveRemoval (x r t u k : ℝ) (hr : 0 ≤ r)
    (h : x+r ≤ t+k*u) : x ≤ t+k*u := by linarith

theorem pairCauchy (x y a b : ℝ) :
    (x*a+y*b)^2 ≤ (x^2+y^2)*(a^2+b^2) := by
  nlinarith [sq_nonneg (x*b-y*a)]

theorem pairScaled (x y a b s : ℝ) (hs : 0 < s) :
    (x*a+y*b)^2 ≤ (x^2+s*y^2)*(a^2+b^2/s) := by
  field_simp
  nlinarith [sq_nonneg (x*b-s*y*a)]

theorem combineEnergy (s m k A E : ℝ) (hs : 0 < s) (hm : 0 < m) :
    m*A+9*k*E+m*E/s=m*(A+(1/s+9*k/m)*E) := by
  field_simp
  ring

theorem pairBound (a k m n : ℝ) (ha : 0 ≤ a) (hk : 0 ≤ k)
    (hn : 0 < n) (h : m^2*a^2 ≤ k*n*a) :
    (m^2/n)*a ≤ k := by
  rw [div_mul_eq_mul_div, div_le_iff₀ hn]
  rcases ha.eq_or_lt with h0|h0
  · rw [← h0, mul_zero]
    exact mul_nonneg hk hn.le
  · apply le_of_mul_le_mul_right _ h0
    nlinarith

theorem coverNorm (s : Finset ι) (v : ι → ℝ) (m : ℝ) (p : ι → ℝ)
    (hn : ∑ i ∈ s, p i = 1) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hv : ∑ i ∈ s, p i*v i = m) :
    m^2 ≤ ∑ i ∈ s, p i*(v i)^2 := by
  have h : 0 ≤ ∑ i ∈ s, p i*(v i-m)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  have he : (∑ i ∈ s, p i*(v i-m)^2) =
      (∑ i ∈ s, p i*(v i)^2)-2*m*(∑ i ∈ s, p i*v i)+m^2*(∑ i ∈ s, p i) := by
    rw [mul_sum, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
    apply sum_congr rfl
    intro i _
    ring
  rw [he, hn, hv] at h
  nlinarith

theorem profileMeans (p r : ℝ) :
    p-2*r+2*(r/2)=p-r ∧ p-2*r+2*(r/3)=p-4*r/3 := by
  constructor <;> ring

theorem taperGap (p r : ℝ) (hr : 0 < r) (hp : 2*r < p) :
    p-2*r < (p-r)^2/(p-4*r/3) ∧ (p-r)^2/(p-4*r/3) ≤ p := by
  have h : 0 < p-4*r/3 := by linarith
  rw [lt_div_iff₀ h, div_le_iff₀ h]
  constructor <;> nlinarith

theorem capAngle (m A B C D r : ℝ)
    (ha : A^2+B^2=1) (hc : C^2+D^2=1) :
    m*(A^2+C^2)-2*A*C*r+m*(B-D)^2 =
      A*C*(2*m-2*r)+2*m*(1-(A*C+B*D)) := by
  linear_combination m*ha + m*hc

theorem clipWeight (a b c d : ℝ) (ha' : a ≤ 1)
    (hb : 0 ≤ b) (hc : b ≤ c) (hd : 2*d ≤ c) :
    a*b+2*d ≤ c+c := by nlinarith

theorem tailEstimate (x d : ℝ) (hd : 0 < d) (hx : 2/d ≤ x) :
    1/(1+x) ≤ d/2 := by
  rw [div_le_iff₀ hd] at hx
  have hn : 0 < 1+x := by nlinarith
  rw [div_le_iff₀ hn]
  nlinarith

theorem lowMass (d a b : ℝ) (h : d ≤ a+b) (hb : b ≤ d/2) :
    d/2 ≤ a := by linarith

theorem witness (p a e x : ℝ) (ha : 0 < a) (h : a*x ≤ p-e) :
    1-(p-e)/a ≤ 1-x := by
  have hx : x ≤ (p-e)/a := (le_div_iff₀ ha).mpr (by nlinarith)
  linarith

end Cover

section Tensor

theorem gaussianPhase (u z : ℝ) (hu : 0 ≤ u) (h : u ≤ 2)
    (hz : z*(1+u) ≤ 1) (hl : 1-u ≤ z) :
    u/3 ≤ 1-z ∧ 1-z ≤ u := by
  constructor
  · have ht : (u/3)*(1+u) ≤ u := by nlinarith
    apply le_of_mul_le_mul_right _ (show (0:ℝ)<1+u by linarith)
    nlinarith
  · linarith

theorem phaseToVector (a b v w d L : ℝ) (ha : a/3 ≤ v)
    (hb : w ≤ b) (hl : 0 ≤ L) (h : v-L*w ≤ 2*d) :
    a ≤ 3*L*b+6*d := by nlinarith

theorem productStep (x y a : ℝ) (hx : 0 ≤ x) (hx' : x ≤ 1)
    (hy' : y ≤ 1) (ha : y*a ≤ 1-y) :
    (x*y)*((1-x)+a) ≤ 1-x*y := by
  have hj : x*y*(1-x) ≤ 1-x := by
    have hb : x*y ≤ 1 := by nlinarith
    nlinarith
  nlinarith [mul_le_mul_of_nonneg_left ha hx]

theorem productCertificate (s : Finset ι) (p : ι → ℝ)
    (h : ∀ i, 0 ≤ p i ∧ p i ≤ 1) :
    let z := ∏ i ∈ s, p i
    0 ≤ z ∧ z ≤ 1 ∧ z*(∑ i ∈ s, (1-p i)) ≤ 1-z ∧
        1-z ≤ ∑ i ∈ s, (1-p i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert a s ha ih =>
    dsimp only at ih ⊢
    rw [prod_insert ha, sum_insert ha]
    obtain ⟨hpp,hpo,hj,hl⟩ := ih
    obtain ⟨hp, hp'⟩ := h a
    refine ⟨mul_nonneg hp hpp, ?_, productStep _ _ _ hp hp' hpo hj, ?_⟩
    · nlinarith
    · nlinarith

theorem productLoss (z u : ℝ) (hz : 0 ≤ z) (hz' : z ≤ 1)
    (hh : z*u ≤ 1-z) :
    (1-z)^2 ≤ 1-z ∧ z^2*u ≤ 1-z := by
  constructor
  · nlinarith
  · nlinarith [mul_le_mul_of_nonneg_left hh hz]

theorem tensorBudget (s : Finset ι) (a b c : ι → ℝ) (L e : ℝ)
    (hl : 0 ≤ L) (hi : ∀ i ∈ s, a i ≤ 3*L*b i+6*c i)
    (he : ∑ i ∈ s, b i ≤ e) :
    ∑ i ∈ s, a i ≤ 3*L*e+6*∑ i ∈ s, c i := by
  refine le_trans (sum_le_sum hi) ?_
  rw [sum_add_distrib, ← mul_sum, ← mul_sum]
  exact add_le_add_left (mul_le_mul_of_nonneg_left he (by positivity : 0 ≤ 3*L)) _

theorem tensorLoss (d e a c L : ℝ) (he : 0 ≤ e) (hL : 1 ≤ L)
    (hd : d ≤ 2*e+2*a) (ha : a ≤ 3*L*e+6*c) :
    d ≤ 8*L*e+12*c := by nlinarith

theorem necessaryScale (p a q b z : ℝ) (h : p ≤ 8*a+12*q*b+z) :
    (p-8*a-z)/12 ≤ q*b := by linarith

theorem thresholdEvent (p q b z : ℝ) (hq : 0 < q)
    (hb : b ≤ p/(24*q)+z) (hl : p/12 ≤ q*b) :
    p/24 ≤ q*z := by
  have h : b-z ≤ p/(24*q) := by linarith
  rw [le_div_iff₀ (by positivity : 0 < 24*q)] at h
  nlinarith

theorem shortCircle (p q b z M : ℝ) (hp : 0 ≤ p) (hm : 0 < M)
    (hl : p/12 ≤ q*b) (h : b^2 ≤ M*z) : p^2/(144*M) ≤ q^2*z := by
  rw [div_le_iff₀ (by positivity : 0 < 144*M)]
  nlinarith [mul_le_mul_of_nonneg_left h (sq_nonneg q)]

theorem shortTail (p q b z M : ℝ) (hp : 0 ≤ p) (hm : 0 < M)
    (hl : p/24 ≤ q*b) (h : b^2 ≤ M*z) : p^2/(576*M) ≤ q^2*z := by
  rw [div_le_iff₀ (by positivity : 0 < 576*M)]
  nlinarith [mul_le_mul_of_nonneg_left h (sq_nonneg q)]

theorem narrowLoss (a b d e K C : ℝ) (hk : 0 ≤ K)
    (hd : d ≤ 4*a) (ha : a ≤ K*b) (hb : b ≤ 3*C+6*e) :
    d ≤ 4*K*(3*C+6*e) := by
  nlinarith [mul_le_mul_of_nonneg_left hb hk]

theorem narrowThreshold (a K d z : ℝ) (hd : d ≤ 4*K*(6*a))
    (ha : a ≤ d/(48*K)+z) (hk : 0 < K) :
    d/(48*K) ≤ z := by
  rw [div_le_iff₀ (by positivity : 0 < 48*K)]
  have h : a-z ≤ d/(48*K) := by linarith
  rw [le_div_iff₀ (by positivity : 0 < 48*K)] at h
  nlinarith

end Tensor

section ListAudit

theorem expectedCount (x y z : ℝ) (hy : 0 < y) (hz : 0 < z)
    (h : x ≤ y) : x/(z*y) ≤ 1/z := by
  field_simp
  exact h

theorem orderedCollision (M D r w k u : ℝ) :
    k-4*w-r*(D+M)+r*D+(r-1)*M+(w-k)+u = -3*w-M+u := by ring

theorem tailCost (w k h m d : ℝ) (hw : 0 ≤ w)
    (hk : k ≤ h) (hm : 2*h ≤ m) (hh : 0 ≤ h) :
    k-4*w-d+d-m ≤ -3*w := by linarith

theorem squaredHash (m t x : ℝ) :
    t+(m^2-t)*x-m^2*x=(1-x)*t := by ring

theorem lightMass (x q y M : ℝ) (h : 0 < M) :
    x+q*(q*y/M)=x+q^2*y/M := by field_simp

theorem clocksPower :
    (1:ℝ)/24+5/6-1= -1/8 ∧ (1:ℝ)/24-1/12= -1/24 := by norm_num

theorem listEigen (n k : ℝ) (hn : 1 < n) (hk : 0 < k) :
    1/k-(k-1)/(k*(n-1))=(n-k)/(k*(n-1)) := by
  have h : 0 < n-1 := by linarith
  field_simp
  ring

theorem twoClocks (r x p l : ℝ) :
    (1-r)*p+r*(x+(1-x)*(p+(1-p)*l)) =
      p+(1-p)*r*(x+(1-x)*l) := by ring

theorem reversibleLimit (p x l r : ℝ)
    (hp : 0 ≤ p) (hp' : p ≤ 1) (hx : 0 ≤ x) (hl : 0 ≤ l)
    (hr : r ≤ 1) (hr' : 0 ≤ r) :
    p+(1-p)*r*(x+(1-x)*l) ≤ p+x+l := by
  have h : r*(x+(1-x)*l) ≤ x+l := by
    nlinarith [mul_nonneg hr' (mul_nonneg hx hl), mul_le_mul_of_nonneg_right hr
      (show 0 ≤ x+l by linarith)]
  nlinarith [mul_le_mul_of_nonneg_left h (show 0 ≤ 1-p by linarith)]

end ListAudit
end Global204
#print axioms Global204.completion
#print axioms Global204.completionSharp
#print axioms Global204.resolventDrop
#print axioms Global204.resolventUpper
#print axioms Global204.jointScale
#print axioms Global204.pairCancellation
#print axioms Global204.fullCancellation
#print axioms Global204.oneEdge
#print axioms Global204.degree18
#print axioms Global204.reserveRemoval
#print axioms Global204.pairCauchy
#print axioms Global204.pairScaled
#print axioms Global204.combineEnergy
#print axioms Global204.pairBound
#print axioms Global204.coverNorm
#print axioms Global204.profileMeans
#print axioms Global204.taperGap
#print axioms Global204.capAngle
#print axioms Global204.clipWeight
#print axioms Global204.tailEstimate
#print axioms Global204.lowMass
#print axioms Global204.witness
#print axioms Global204.gaussianPhase
#print axioms Global204.phaseToVector
#print axioms Global204.productStep
#print axioms Global204.productCertificate
#print axioms Global204.productLoss
#print axioms Global204.tensorBudget
#print axioms Global204.tensorLoss
#print axioms Global204.necessaryScale
#print axioms Global204.thresholdEvent
#print axioms Global204.shortCircle
#print axioms Global204.shortTail
#print axioms Global204.narrowLoss
#print axioms Global204.narrowThreshold
#print axioms Global204.expectedCount
#print axioms Global204.orderedCollision
#print axioms Global204.tailCost
#print axioms Global204.squaredHash
#print axioms Global204.lightMass
#print axioms Global204.clocksPower
#print axioms Global204.listEigen
#print axioms Global204.twoClocks
#print axioms Global204.reversibleLimit
