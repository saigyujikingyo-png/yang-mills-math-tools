import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Finite weighted averages and scalar steps for DFK. -/
noncomputable section
namespace Forks224
open Finset
variable {ι κ : Type*}

theorem averageSquare (s : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i*f i)^2 ≤ ∑ i ∈ s, w i*(f i)^2 := by
  let x := ∑ i ∈ s, w i*f i
  have h₁ : 0 ≤ ∑ i ∈ s, w i * (f i - x)^2 :=
    sum_nonneg fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)
  have hx (i : ι) : w i*(f i - x)^2 = w i*(f i)^2 - 2*x*(w i*f i) + x^2*w i := by
    ring
  simp_rw [hx] at h₁
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, h] at h₁
  change 0 ≤ _ - 2*x*x + x^2*1 at h₁
  change x^2 ≤ _
  linarith

theorem slopeTest (a b c : ℝ) (ha : 0 ≤ a)
    (h : ∀ t : ℝ, 2*t*b ≤ t^2*a+c) : b^2 ≤ a*c := by
  rcases ha.eq_or_lt with h0|h0
  · subst a
    by_cases hb : b = 0
    · simp [hb]
    have ht := h ((c+1)/(2*b))
    have he : 2*((c+1)/(2*b))*b = c+1 := by field_simp
    linarith
  · have ht := h (b/a)
    field_simp at ht
    linarith

theorem weightedProduct (s : Finset ι) (w f g : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, w i*(f i*g i))^2 ≤
      (∑ i ∈ s, w i*(f i)^2)*(∑ i ∈ s, w i*(g i)^2) := by
  apply slopeTest
  · exact sum_nonneg fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)
  intro t
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i hi
  linarith [mul_nonneg (hw i hi) (sq_nonneg (t*f i-g i))]

theorem twoSquares (x y z : ℝ)
    (h : x^2 ≤ y) (h' : y^2 ≤ z) : x^4 ≤ z := by
  rw [show x^4 = (x^2)^2 by ring]
  exact (pow_le_pow_left₀ (sq_nonneg x) h 2).trans h'

theorem rectangle (s : Finset ι) (u : Finset κ) (w : ι → ℝ) (v : κ → ℝ)
    (f : ι → κ → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hv : ∀ j ∈ u, 0 ≤ v j)
    (hw' : ∑ i ∈ s, w i = 1) (hv' : ∑ j ∈ u, v j = 1) :
    (∑ j ∈ u, v j*(∑ i ∈ s, w i*f i j))^4 ≤
    ∑ i ∈ s, w i*(∑ k ∈ s, w k*(∑ j ∈ u, v j*(f i j*f k j))^2) := by
  let h (i k : ι) := ∑ j ∈ u, v j*(f i j*f k j)
  have he : (∑ j ∈ u, v j*(∑ i ∈ s, w i*f i j)^2) =
      ∑ i ∈ s, w i*∑ k ∈ s, w k*h i k := by
    simp_rw [h, pow_two, sum_mul, mul_sum]
    rw [sum_comm]
    apply sum_congr rfl
    intro i hi
    rw [sum_comm]
    apply sum_congr rfl
    intro k hk
    apply sum_congr rfl
    intro j hj
    ring
  have h₁ := averageSquare u v (fun j => ∑ i ∈ s, w i*f i j) hv hv'
  rw [he] at h₁
  have h₂ := averageSquare s w (fun i => ∑ k ∈ s, w k*h i k) hw hw'
  apply twoSquares _ _ _ h₁
  exact h₂.trans (sum_le_sum (fun i hi =>
    mul_le_mul_of_nonneg_left (averageSquare s w (h i) hw hw') (hw i hi)))

theorem fourCells (x y u v M : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hu : 0 ≤ u) (h₁ : u ≤ M) (h₂ : v ≤ M) : x*y*(u*v) ≤ x*y*M^2 := by
  rw [pow_two]
  exact mul_le_mul_of_nonneg_left
    ((mul_le_mul_of_nonneg_left h₂ hu).trans
      (mul_le_mul_of_nonneg_right h₁ (hu.trans h₁))) (mul_nonneg hx hy)

theorem lowRow (p q t : ℝ) (hp : 0 < p) (h : p^4 ≤ q*t*p) :
    p^3 ≤ q*t := by
  apply le_of_mul_le_mul_right _ hp
  linarith

theorem logChain (ab ac bc abc a b c : ℝ) :
    abc+c-ac-bc = (ab-a-b)+(abc-c-ab)-(ac-c-a)-(bc-c-b) := by ring

theorem centerComposition (a b c d : ℝ) :
    ((a+b)/2)*((c+d)/2) + ((b+a)/2)*((d+c)/2) =
        ((a*c+b*d)+(a*d+b*c))/2 := by ring

theorem mirror (s : Finset ι) (w r f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hr : ∀ i ∈ s, 0 ≤ r i) :
    (∑ i ∈ s, w i*(r i*f i))^2 ≤
       (∑ i ∈ s, w i*r i)*(∑ i ∈ s, w i*(r i*(f i)^2)) := by
  have h := weightedProduct s (fun i => w i*r i) (fun _ => 1) f
    (fun i hi => mul_nonneg (hw i hi) (hr i hi))
  simpa only [one_mul, one_pow, mul_one, mul_assoc] using h

theorem exchangeCore (a b c d : ℝ) : (a*b)*(c*d)=(c*b)*(a*d) := by ring

theorem shortBound (x y C A : ℝ)
    (h₁ : x^2 ≤ C*y) (h₂ : y^2 ≤ A) : x^4 ≤ C^2*A := by
  rw [show x^4 = (x^2)^2 by ring]
  calc
    _ ≤ (C*y)^2 := pow_le_pow_left₀ (sq_nonneg _) h₁ _
    _ = C^2*y^2 := mul_pow _ _ _
    _ ≤ _ := mul_le_mul_of_nonneg_left h₂ (sq_nonneg _)

theorem seamComparison (x y d e C : ℝ)
    (hd : 0 < d) (he : 0 < e) (hx : 0 ≤ x)
    (h : x ≤ y) (h' : e ≤ C*d) : x/d ≤ C*(y/e) := by
  rw [← mul_div_assoc]
  apply (div_le_div_iff₀ hd he).2
  calc
    x*e ≤ y*e := mul_le_mul_of_nonneg_right h he.le
    _ ≤ y*(C*d) := mul_le_mul_of_nonneg_left h' (hx.trans h)
    _ = _ := by ring

theorem shrunkenEvent (a p q r : ℝ) (h : a ≤ p+q)
    (h' : q ≤ r) : a-r ≤ p := by linarith

theorem suffixBudget (D h t u : ℝ) (ht : 0 ≤ t) (hu : 0 ≤ u)
    (h₀ : h ≤ D) : h*t*u ≤ D*t*u := by gcongr

theorem splitSign (a b c d e : ℝ) :
    (a*b*c)*(c*d*e)=(a*b*d*e)*c^2 := by ring

theorem strictSplit (a b c d e : ℝ) (hc : c ≠ 0)
    (h : a*b*d*e < 0) : a*b*c < 0 ∨ c*d*e < 0 := by
  have h' : (a*b*c)*(c*d*e) < 0 := by
    rw [splitSign]
    exact mul_neg_of_neg_of_pos h (sq_pos_of_ne_zero hc)
  by_cases hl : a*b*c < 0
  · exact Or.inl hl
  · exact Or.inr (lt_of_not_ge fun hr => (not_lt_of_ge (mul_nonneg (le_of_not_gt hl) hr)) h')

theorem ternaryParity (a b c d : ℝ) (h : a*b*c*d < 0) :
    1/2 < (1-a*b*c*d)/2 := by linarith

theorem independentParity (p q : ℝ) :
    1 - 2*(p*(1-q)+(1-p)*q) = (1-2*p)*(1-2*q) := by ring

theorem haarOld (s : Finset ι) (w d u : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (z : ℝ)
    (h : ∑ i ∈ s, w i*(u i)^2=z^2) :
    (∑ i ∈ s, w i*(d i*u i))^2 ≤ z^2*(∑ i ∈ s, w i*(d i)^2) := by
  have hh := weightedProduct s w d u hw
  rw [h, mul_comm] at hh
  exact hh

theorem haarNew (s : Finset ι) (w u : ι → ℝ) (z d : ℝ)
    (hz : z ≠ 0) (h : ∑ i ∈ s, w i*(u i)^2=z^2) :
    (∑ i ∈ s, w i*(u i*(d/z))^2) = d^2 := by
  simp_rw [mul_pow, ← mul_assoc, ← sum_mul]
  rw [h]
  field_simp

theorem cancellation (L z : ℝ) (n : ℕ) :
    L^(4*n)*z^(2*n)*z^(2*n) = (L*z)^(4*n) := by
  rw [mul_pow, mul_assoc, ← pow_add, show 2*n+2*n=4*n by omega]

theorem oldNewLoss (L z B : ℝ) (hl : 0 ≤ L) (hz : 0 ≤ z)
    (h : L*z ≤ B) (n : ℕ) : L^(4*n)*z^(2*n)*z^(2*n) ≤ B^(4*n) := by
  rw [cancellation]
  exact pow_le_pow_left₀ (mul_nonneg hl hz) h _

theorem mirrorTail (x y C t : ℝ) (h : x^4 ≤ C*y)
    (hy : y^2 ≤ t) : x^8 ≤ C^2*t := by
  rw [show x^8 = (x^4)^2 by ring]
  exact (pow_le_pow_left₀ (by positivity) h 2).trans
    (by rw [mul_pow]; exact mul_le_mul_of_nonneg_left hy (sq_nonneg _))

theorem firstCrossing (x y z : ℝ) (hx : x < -2) (hy : 0 < y)
    (hd : y-x ≤ 4*z) : 1/2 < z := by linarith

theorem faceContrast (a b c d : ℝ) (ha : |a| ≤ 1) (hb : |b| ≤ 1)
    (hc : |c| ≤ 1) (hd : |d| ≤ 1) : |(a-b)-(c-d)| ≤ 4 := by
  rw [abs_le] at *
  constructor <;> linarith

theorem linkedDerivative (a b a' b' : ℝ) (ha : a ≠ 0) (hb : b ≠ 0) :
    (a'*b-a*b')/(a*b) = a'/a-b'/b := by field_simp

theorem unitClamp (x y t : ℝ) (hx : 0 ≤ x) (hy : y ≤ 1)
    (h : y-x ≤ t) : y ≤ x + min 1 t := by
  rw [← sub_le_iff_le_add']
  exact le_min (by linarith) h

theorem residualGate (a b c r : ℝ) (h : a ≤ b+c+r) (hr : 0 ≤ r) :
    max 0 (a-b-c) ≤ r := max_le hr (by linarith)

theorem trueFloor (w p x y d : ℝ) (hw : 0 ≤ w) (hp : 0 ≤ p)
    (h : p ≤ x) (ht : w*x^4 ≤ y+d) :
    w*p^4-d ≤ y := by
  have hx := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hp h 4) hw
  linarith

theorem logisticWeight (r : ℝ) (h : 1+r ≠ 0) :
    (r/(1+r))*(1-r/(1+r)) = r/(1+r)^2 := by field_simp; ring

theorem signedCoin (p a b : ℝ) :
    p*(1-p)*(a-b)=p*(1-p)*a-p*(1-p)*b := by ring

end Forks224
#print axioms Forks224.averageSquare
#print axioms Forks224.slopeTest
#print axioms Forks224.weightedProduct
#print axioms Forks224.twoSquares
#print axioms Forks224.rectangle
#print axioms Forks224.fourCells
#print axioms Forks224.lowRow
#print axioms Forks224.logChain
#print axioms Forks224.centerComposition
#print axioms Forks224.mirror
#print axioms Forks224.exchangeCore
#print axioms Forks224.shortBound
#print axioms Forks224.seamComparison
#print axioms Forks224.shrunkenEvent
#print axioms Forks224.suffixBudget
#print axioms Forks224.splitSign
#print axioms Forks224.strictSplit
#print axioms Forks224.ternaryParity
#print axioms Forks224.independentParity
#print axioms Forks224.haarOld
#print axioms Forks224.haarNew
#print axioms Forks224.cancellation
#print axioms Forks224.oldNewLoss
#print axioms Forks224.mirrorTail
#print axioms Forks224.firstCrossing
#print axioms Forks224.faceContrast
#print axioms Forks224.linkedDerivative
#print axioms Forks224.unitClamp
#print axioms Forks224.residualGate
#print axioms Forks224.trueFloor
#print axioms Forks224.logisticWeight
#print axioms Forks224.signedCoin
