import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Group
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- EW. Algebraic and finite probability statements only. -/
noncomputable section
namespace Sparse210
open Finset
variable {ι κ : Type*}

def mi (bx b x z : ℝ) : ℝ := bx + z - b - x

theorem changeLaw (a b c d A B C D : ℝ) :
    mi A B C D - mi a b c d = (A-a)+(D-d)-(B-b)-(C-c) := by
  unfold mi
  ring

theorem markerCorrection (a b c d A B C D v : ℝ)
    (ha : a-A ≤ v) (hb : B-b ≤ v) (hc : C-c ≤ v) (hd : d-D ≤ v) :
    mi a b c d ≤ mi A B C D + 4*v := by
  unfold mi
  linarith

theorem integratedScore (q g x : ℝ) (h : 0 ≤ q) :
    q*(2*g*x-x^2) ≤ q*g^2 := by
  nlinarith [mul_nonneg h (sq_nonneg (g-x))]

theorem sphereDerivative (r u : ℝ) :
    (1-u^2)*(-2*r^2) - 3*u*(-2*r^2*u-3*r) =
      -2*r^2 + 8*(r*u)^2 + 9*(r*u) := by ring

theorem derivativeBudget (r m m2 : ℝ) (h : m2 ≤ r^2)
    (hm : 3*m ≤ r^2) :
    -2*r^2 + 8*m2 + 9*m ≤ 9*r^2 := by linarith

theorem oneColorBudget (s : Finset ι) (d r t : ι → ℝ) (β : ℝ)
    (h : ∀ i ∈ s, d i ≤ (9/2)*(r i)^2*(t i)^2)
    (hr : ∀ i ∈ s, (r i)^2 ≤ (6*β)^2) :
    ∑ i ∈ s, d i ≤ 162*β^2*∑ i ∈ s, (t i)^2 := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  linarith [h i hi, mul_le_mul_of_nonneg_right (hr i hi) (sq_nonneg (t i))]

theorem squaredPath (a b c d : ℝ) :
    (a+b+c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (a-c), sq_nonneg (a-d),
    sq_nonneg (b-c), sq_nonneg (b-d), sq_nonneg (c-d)]

def squareFace (a b c d : ℝ) : ℝ :=
  (a-c)^2 + (a-d)^2 + (b-c)^2 + (b-d)^2

theorem exteriorEnergy (a b c d e f : ℝ) :
    squareFace a b c d + squareFace a b e f + squareFace c d e f =
    4*(a^2+b^2+c^2+d^2+e^2+f^2-(a+b+c+d+e+f)^2/6) +
      ((a+b-c-d)^2+(a+b-e-f)^2+(c+d-e-f)^2)/3 := by
  unfold squareFace
  ring

theorem octahedronGap (a b c d e f : ℝ) :
    4*(a^2+b^2+c^2+d^2+e^2+f^2-(a+b+c+d+e+f)^2/6) ≤
      squareFace a b c d + squareFace a b e f + squareFace c d e f := by
  rw [exteriorEnergy]
  exact le_add_of_nonneg_right (by positivity)

theorem cubeBudget (y ext diff : ℝ) (hy : 0 ≤ y) (hy' : y ≤ 6)
    (h₁ : 4*(6-y^2/6) ≤ diff) (h₂ : diff ≤ 8*ext) :
    (6-y)/2 ≤ ext := by
  nlinarith [mul_nonneg hy (sub_nonneg.mpr hy')]

theorem localEnergy (r ext i : ℝ) (h : (6-r)/2 ≤ ext) (hi : 6-r ≤ i) :
    5/4*(6-r) ≤ 5/6*(ext+i) := by linarith

theorem doubledTilt (a b : ℝ) :
    2*(a+b)^2+(2*a-b)^2 = 6*a^2+3*b^2 := by ring

theorem triangleRoots (x y : ℝ) :
    (2*x+y)^2 ≤ 3*(2*x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem tiltExponent (x y v h : ℝ)
    (hv : 0 ≤ v) (hv' : v ≤ 4) (hh : h^2 ≤ 4)
    (he : 2*x^2+y^2 = 6*v^2+3*h^2) : x+y-3*v ≤ 6-x := by
  have hs : (2*x+y)^2 ≤ (3*(v+2))^2 := by
    nlinarith [triangleRoots x y, mul_nonneg hv (sub_nonneg.mpr hv')]
  by_contra! hn
  nlinarith [mul_pos (show 0 < 2*x+y-3*(v+2) by linarith)
    (show 0 < 2*x+y+3*(v+2) by linarith)]

theorem tiltCore (x y v h : ℝ)
    (hx : 5 ≤ x) (hh : h ≤ 2) (hu : x ≤ v+h) (hl : 2*v-h ≤ y) :
    3 ≤ v ∧ 4 ≤ y := by constructor <;> linarith

theorem excessBudget (x v t b : ℝ) (hb : 0 ≤ b) (h : x+t-3*v ≤ 6-x)
    (hu : 1 ≤ 6-x) :
    b*(x+t-3*v) + b/4 ≤ (5/4)*b*(6-x) := by
  linarith [mul_le_mul_of_nonneg_left h hb, mul_le_mul_of_nonneg_left hu hb]

theorem secondMoment (z₁ z₂ a b : ℝ)
    (h₁ : 0 < z₁) (h₂ : 0 < z₂) (hp : 0 < a) :
    (b/z₂)^2/(a/z₁) = (b^2/a)*z₁/z₂^2 := by
  field_simp

theorem resetRow (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∑ i ∈ s, q i = 1) :
    ∑ i ∈ s, p i*(q i/p i) = 1 := by
  refine Eq.trans (sum_congr rfl ?_) hq
  intro i hi
  exact mul_div_cancel₀ _ (hp i hi).ne'

theorem isolatedProduct (s : Finset ι) (p r h : ι → ℝ)
    (ho : ∀ i ∈ s, h i = p i*r i) :
    ∏ i ∈ s, h i = (∏ i ∈ s, p i)*(∏ i ∈ s, r i) := by
  rw [← prod_mul_distrib]
  exact prod_congr rfl ho

theorem crossedSets (s : Finset ι) (x y : ι → ℝ) :
    (∑ i ∈ s, x i*y i)^2 ≤ (∑ i ∈ s, (x i)^2)*(∑ i ∈ s, (y i)^2) :=
  sum_mul_sq_le_sq_mul_sq s x y

theorem edgeCharge (s : Finset ι) (w : ι → ι → ℝ) (d : ι → ℝ)
    (hw : ∀ i j, 0 ≤ w i j) (hs : ∀ i j, w i j = w j i) :
    ∑ i ∈ s, ∑ j ∈ s, w i j*d i*d j ≤
      ∑ i ∈ s, (∑ j ∈ s, w i j)*(d i)^2 := by
  have h : ∑ i ∈ s, ∑ j ∈ s, w i j*d i*d j ≤
      ∑ i ∈ s, ∑ j ∈ s, (w i j*(d i)^2/2+w j i*(d j)^2/2) := by
    apply sum_le_sum
    intro i _
    apply sum_le_sum
    intro j _
    rw [hs j i]
    nlinarith [mul_nonneg (hw i j) (sq_nonneg (d i-d j))]
  simp_rw [sum_add_distrib] at h
  rw [sum_comm (f := fun i j => w j i*(d j)^2/2)] at h
  simp_rw [div_eq_mul_inv, ← sum_mul] at h
  linarith

theorem bernoulliPositive (p a b c d u v : ℝ)
    (hp : 0 ≤ p) (hp' : p ≤ 1) (h : b ≤ a) (k : d ≤ c)
    (hu : a*c ≤ u) (hv : b*d ≤ v) :
    ((1-p)*a+p*b)*((1-p)*c+p*d) ≤ (1-p)*u+p*v := by
  have hn := mul_nonneg (mul_nonneg hp (sub_nonneg.mpr hp'))
    (mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr k))
  linarith [mul_le_mul_of_nonneg_left hu (sub_nonneg.mpr hp'),
    mul_le_mul_of_nonneg_left hv hp]

theorem tiltMask (d r : ℝ) (hd : d ≤ 1/2) (hr : 0 ≤ r) (hd' : 0 ≤ d) :
    (1-d+d*r)*(d*r/(1-d+d*r)) = d*r ∧
    (1-d+d*r)*(1-d*r/(1-d+d*r)) = 1-d := by
  have h : 0 < 1-d+d*r := by nlinarith
  constructor <;> field_simp
  ring

theorem skipEdge (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    1/(1-a/(1+a)*(b/(1+b))) ≤ 1+a*b := by
  have h : 0 < 1-a/(1+a)*(b/(1+b)) := by
    field_simp
    linarith
  rw [div_le_iff₀ h]
  field_simp
  nlinarith [mul_nonneg (mul_nonneg ha hb) (add_nonneg ha hb)]

theorem tiltLoss (u : ℝ) (hu : 1/2 ≤ u) :
    -Real.log u ≤ -(u-1)+2*(u-1)^2 := by
  have hp : 0 < u := by linarith
  have h := Real.log_le_sub_one_of_pos (inv_pos.mpr hp)
  rw [Real.log_inv] at h
  refine h.trans ?_
  rw [inv_eq_one_div, sub_le_iff_le_add, div_le_iff₀ hp]
  nlinarith [mul_nonneg (show 0 ≤ 2*u-1 by linarith) (sq_nonneg (u-1))]

theorem maskReverseBudget (d r : ℝ)
    (hd : 0 ≤ d) (hd' : d ≤ 1/2) (hr : 0 ≤ r) :
    -Real.log (1-d+d*r) ≤ -d*(r-1)+2*d^2*(r-1)^2 := by
  have h := tiltLoss (1-d+d*r) (by nlinarith)
  linarith

theorem unionMask (a b c M : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : c ≤ M) :
    a*b*c ≤ M*(a^2+b^2)/2 ∨ M < 0 := by
  by_cases hm : M < 0
  · exact Or.inr hm
  · left
    have h := mul_le_mul_of_nonneg_left hc (mul_nonneg ha hb)
    linarith [mul_nonneg (le_of_not_gt hm) (sq_nonneg (a-b))]

theorem pairedRepair (x y z : ℝ) :
    (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (x-z), sq_nonneg (y-z)]

theorem patchEntropy (q r c : ℝ) (hp : 0 < q)
    (hr : 0 < r) (hc : 0 < c) :
    Real.log (q/(q*r/c)) = -Real.log r + Real.log c := by
  rw [Real.log_div hp.ne' (by positivity), Real.log_div (by positivity) hc.ne',
      Real.log_mul hp.ne' hr.ne']
  ring

theorem independentDecoder (s : Finset ι) (t : Finset κ)
    (p : ι → κ → ℝ) (a f : ι → ℝ) (b g : κ → ℝ)
    (hp : ∀ i ∈ s, ∀ j ∈ t, 0 < p i j)
    (ha : ∀ i ∈ s, 0 < a i) (hb : ∀ j ∈ t, 0 < b j)
    (A B q : ℝ) (hA : (∑ i ∈ s, a i*f i) = A)
    (hB : (∑ j ∈ t, b j*g j) = B) (hA' : 0 < A) (hB' : 0 < B) :
    (∑ i ∈ s, ∑ j ∈ t, p i j*f i*g j*((q/(A*B))/(p i j/(a i*b j)))) = q := by
  have h : (∑ i ∈ s, ∑ j ∈ t, p i j*f i*g j*((q/(A*B))/(p i j/(a i*b j)))) =
      ∑ i ∈ s, ∑ j ∈ t, (a i*f i)*(b j*g j)*(q/(A*B)) := by
    apply sum_congr rfl
    intro i hi
    apply sum_congr rfl
    intro j hj
    have hi' := ha i hi
    have hj' := hb j hj
    have hij := hp i hi j hj
    field_simp
  rw [h]
  simp_rw [← sum_mul, ← mul_sum, hB, ← sum_mul, hA]
  field_simp

theorem successTransfer (p q r d v w : ℝ)
    (ha : p ≤ q+r) (hb : q ≤ d+3*v) (hc : r ≤ v+w) :
    p ≤ d+4*v+w := by linarith

theorem transferCost (p q l d h : ℝ) (hl : 0 < l) (ha : l*q-d ≤ h)
    (hb : h ≤ p) : q ≤ (p+d)/l := by
  rw [le_div_iff₀ hl]
  linarith

theorem binomialWindow (k μ var : ℝ) (hk : 0 < k) (hu : μ = 2*k)
    (hv : var ≤ μ) :
    var/(μ-k)^2 ≤ 2/k := by
  rw [hu] at *
  have h : 0 < (2*k-k)^2 := by
    rw [show 2*k-k = k by ring]
    positivity
  rw [div_le_div_iff₀ h hk]
  nlinarith [mul_le_mul_of_nonneg_right hv hk.le]

theorem rectangularIncrement (u v w q : ℝ) :
    (u-v)-(w-q) = u-v-w+q := by ring

theorem pairedArea (h x y w : ℝ)
    (hc : 9*h/16 ≤ 4*(x+y)) (hu : 4*(x+y) ≤ h)
    (hs : x = y) (hw : w = 8*x) :
    9*h/16 ≤ w ∧ w ≤ h := by constructor <;> linarith

theorem mixedDerivative (q x y z : ℝ) (hq : 0 < q) :
    2*z*((z*q-x*y)/q^2) - 2*x*(y/q)*((z*q-x*y)/q^2) =
    2*q*((z*q-x*y)/q^2)^2 := by
  field_simp

theorem resetCost (a b c d : ℝ)
    (hb : 0 ≤ b) (hb' : b ≤ a/4) (hc : 0 ≤ c-d) (hc' : c-d ≤ (a-b)/4) :
    9*a/16 ≤ a-b-c+d ∧ a-b-c+d ≤ a := by constructor <;> linarith

theorem boundedRepeats (s : Finset ι) (x : ι → ℝ) (d : ℝ)
    (hl : ∀ i ∈ s, d ≤ x i) (hu : ∀ i ∈ s, x i ≤ 1) :
    ∏ i ∈ s, (1-x i) ≤ (1-d)^s.card := by
  have h : ∀ i ∈ s, 1-x i ≤ 1-d := fun i hi => sub_le_sub_left (hl i hi) 1
  simpa using prod_le_prod (fun i hi => sub_nonneg.mpr (hu i hi)) h

theorem scoreDifference (a b t : ℝ) :
    ((1+t)/2)*(a+b)^2 + ((1-t)/2)*(a-b)^2 - (a+t*b)^2 = (1-t^2)*b^2 := by
  ring

theorem channelBudget (f₀ p₀ f p c t B : ℝ)
    (h : c ≤ f₀-p₀) (hp : p ≤ p₀) (hf : f₀-B*t ≤ f) :
    c-B*t ≤ f-p := by linarith

theorem erasureLoss (a b d : ℝ) :
    a-(1-d)*b = d*a+(1-d)*(a-b) := by ring

theorem codeThreshold (N c gap h K J : ℝ)
    (hn : 0 < N) (hh : 5*h ≤ gap*N) (hj : J ≤ h*N)
    (hk : K ≤ N^2*c-3*h*N) :
    K+J ≤ N^2*c-2*h*N ∧ N^2*(c-gap) ≤ N^2*c-5*h*N := by
  constructor
  · linarith
  · linarith [mul_le_mul_of_nonneg_right hh hn.le]

theorem softCover (p b f : ℝ) (hp : 0 ≤ p) (hb : p ≤ b) (hf : 0 ≤ f) :
    f*p^2 ≤ b*(f*p) := by
  nlinarith [mul_le_mul_of_nonneg_left hb (mul_nonneg hf hp)]

theorem finiteVariance (s : Finset ι) (p x : ι → ℝ)
    (hp : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*(x i - ∑ j ∈ s, p j*x j)^2) =
    (∑ i ∈ s, p i*(x i)^2) - (∑ j ∈ s, p j*x j)^2 := by
  have h (i : ι) (m : ℝ) : p i*(x i-m)^2 = p i*(x i)^2 - (p i*x i)*(2*m)+p i*m^2 := by ring
  simp_rw [h, sum_add_distrib, sum_sub_distrib, ← sum_mul, hp]
  ring

theorem informationTest (a b c d : ℝ) (h : a ≤ b+c) (h' : b ≤ d) :
    a ≤ d+c := by linarith

theorem treeGauge {G : Type*} [Group G] (u v : G) :
    Function.Bijective (fun a : G × G => (u*a.1⁻¹, a.1*v*a.2⁻¹)) := by
  let F := fun a : G × G => (u*a.1⁻¹, a.1*v*a.2⁻¹)
  let R := fun b : G × G => (b.1⁻¹*u, b.2⁻¹*b.1⁻¹*u*v)
  have left : Function.LeftInverse R F := by
    intro a
    apply Prod.ext <;> simp only [F, R] <;> group
  have right : Function.RightInverse R F := by
    intro b
    apply Prod.ext <;> simp only [F, R] <;> group
  exact ⟨left.injective, right.surjective⟩

theorem densityCancellation (s : Finset ι) (p q A B : ι → ℝ) (c b : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hq : ∑ i ∈ s, q i = 1)
    (hr : ∀ i ∈ s, Real.log (p i/q i) = b*(A i-B i)+c) :
    ∑ i ∈ s, (p i-q i)*Real.log (p i/q i) =
      b*∑ i ∈ s, (p i-q i)*(A i-B i) := by
  have e : (∑ i ∈ s, (p i-q i)*Real.log (p i/q i)) =
      ∑ i ∈ s, (b*((p i-q i)*(A i-B i)) + (p i-q i)*c) := by
    apply sum_congr rfl
    intro i hi
    rw [hr i hi]
    ring
  rw [e, sum_add_distrib, ← mul_sum, ← sum_mul, sum_sub_distrib, hp, hq]
  ring

theorem repairRow (p q a b : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (p-q)*(a-b) ≤ p*a+q*b := by
  linarith [mul_nonneg hp hb, mul_nonneg hq ha]

theorem heavySet (s : Finset ι) (d : ι → ℝ)
    (hh : ∀ i ∈ s, 1/2 < d i) : (s.card : ℝ) ≤ 4*∑ i ∈ s, (d i)^2 := by
  have h : ∀ i ∈ s, (1:ℝ) ≤ 4*(d i)^2 := by
    intro i hi
    nlinarith [hh i hi]
  simpa [← mul_sum] using sum_le_sum h

theorem localLogChange (x y c s : ℝ) (hx : |x| ≤ s)
    (hy : |y| ≤ 3*s/2) (hc : |c| ≤ 5*s/2) :
    |x-y+c| ≤ 5*s := by
  exact (abs_add_le _ _).trans (by linarith [abs_sub x y])

theorem forestEdge {G : Type*} [Group G] (p q g w : G) :
    p * ((p⁻¹*g*p)*w*(q⁻¹*g*q)⁻¹) * q⁻¹ = g*(p*w*q⁻¹)*g⁻¹ := by
  group

theorem rotationError {A : Type*} [Ring A] (g h : A) :
    g*h-h*g = (g-1)*(h-1) - (h-1)*(g-1) := by
  noncomm_ring

theorem capCount (m : ℝ) (h : 1 ≤ m) :
    1+Real.log (1+m) ≤ 2*m := by
  linarith [Real.log_le_sub_one_of_pos (show 0 < 1+m by linarith)]

theorem arcEstimate (m : ℝ) (h : 1 ≤ m) :
    m^3*((m^10)⁻¹*m^6 + ((m^10)⁻¹)^2*m^12) ≤ 2 := by
  have hp : 0 < m := by linarith
  have he : m^3*((m^10)⁻¹*m^6 + ((m^10)⁻¹)^2*m^12) = m⁻¹+(m^5)⁻¹ := by
    field_simp
  rw [he]
  exact (add_le_add (inv_le_one_of_one_le₀ h)
    (inv_le_one_of_one_le₀ (one_le_pow₀ h))).trans (by norm_num)

theorem shellCount (s : Finset ι) (k m : ι → ℝ) (r total : ℝ)
    (hr : 0 < r) (hk : ∀ i ∈ s, r*(k i-1) ≤ m i)
    (hm : ∑ i ∈ s, m i ≤ total) :
    ∑ i ∈ s, (k i-1) ≤ total/r := by
  rw [le_div_iff₀ hr, mul_comm, mul_sum]
  exact (sum_le_sum hk).trans hm

theorem dyadicPrice (n : ℕ) :
    (∑ i ∈ range n, ((i:ℝ)+1)/(2:ℝ)^i) =
      4 - 2*((n:ℝ)+2)/(2:ℝ)^n := by
  induction n with
  | zero => norm_num
  | succ n ih =>
      rw [sum_range_succ, ih, Nat.cast_succ, pow_succ]
      ring

theorem linkPrice (β r : ℝ) (hb : 0 ≤ β) (hr : 1 ≤ r) :
    (1+β)/(1+β/r^12) ≤ r^12 := by
  have hp : 0 < r := by linarith
  rw [div_le_iff₀ (by positivity : 0 < 1+β/r^12), mul_add,
      mul_div_cancel₀ _ (pow_ne_zero 12 hp.ne')]
  linarith [one_le_pow₀ hr (n := 12)]

theorem forceAverage (s : Finset ι) (e : ι → ℝ) (β : ℝ)
    (h : ∀ i ∈ s, e i ≤ 1) (hs : s.card = 6) (hb : 0 ≤ β) :
    3*β*∑ i ∈ s, e i ≤ 18*β := by
  have hh := sum_le_sum h
  simp [hs] at hh
  linarith [mul_le_mul_of_nonneg_left hh hb]

theorem totalChange (x y z h c : ℝ) (ha : |x-y| ≤ h) (hb : |y-z| ≤ c) :
    |x-z| ≤ h+c := by
  rw [show x-z = (x-y)+(y-z) by ring]
  exact (abs_add_le _ _).trans (add_le_add ha hb)

theorem meanBudget (x y n c : ℝ) (hn : 0 < n) (h : |x-y| ≤ c*n) :
    x/n-c ≤ y/n := by
  rw [sub_le_iff_le_add, div_add' _ _ _ hn.ne', div_le_div_iff_of_pos_right hn]
  linarith [(abs_le.mp h).2]

#print axioms changeLaw
#print axioms markerCorrection
#print axioms integratedScore
#print axioms sphereDerivative
#print axioms derivativeBudget
#print axioms oneColorBudget
#print axioms squaredPath
#print axioms exteriorEnergy
#print axioms octahedronGap
#print axioms cubeBudget
#print axioms localEnergy
#print axioms doubledTilt
#print axioms triangleRoots
#print axioms tiltExponent
#print axioms tiltCore
#print axioms excessBudget
#print axioms secondMoment
#print axioms resetRow
#print axioms isolatedProduct
#print axioms crossedSets
#print axioms edgeCharge
#print axioms bernoulliPositive
#print axioms tiltMask
#print axioms skipEdge
#print axioms tiltLoss
#print axioms maskReverseBudget
#print axioms unionMask
#print axioms pairedRepair
#print axioms patchEntropy
#print axioms independentDecoder
#print axioms successTransfer
#print axioms transferCost
#print axioms binomialWindow
#print axioms rectangularIncrement
#print axioms pairedArea
#print axioms mixedDerivative
#print axioms resetCost
#print axioms boundedRepeats
#print axioms scoreDifference
#print axioms channelBudget
#print axioms erasureLoss
#print axioms codeThreshold
#print axioms softCover
#print axioms finiteVariance
#print axioms informationTest
#print axioms treeGauge
#print axioms densityCancellation
#print axioms repairRow
#print axioms heavySet
#print axioms localLogChange
#print axioms forestEdge
#print axioms rotationError
#print axioms capCount
#print axioms arcEstimate
#print axioms shellCount
#print axioms dyadicPrice
#print axioms linkPrice
#print axioms forceAverage
#print axioms totalChange
#print axioms meanBudget

end Sparse210
