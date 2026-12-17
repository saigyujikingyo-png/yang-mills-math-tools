import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Finite algebra in EX1, EX5, EX6, EX15, EX21, EX32, EX40 and EX44.
The Wilson integration by parts and analytic estimates are proved in the notes. -/
namespace Einstein168

open Finset

theorem weightedGram {ι : Type*} [Fintype ι] (h : ι → ℝ) (Q : ι → ι → ℝ)
    (sym : ∀ i j, Q i j = Q j i) :
    (∑ i, ∑ j, h i * h j * Q i j) +
      (1 / 2 : ℝ) * (∑ i, ∑ j, (h i - h j)^2 * Q i j) =
    ∑ i, h i ^ 2 * ∑ j, Q i j := by
  have he : (∑ i, ∑ j, h j ^ 2 * Q i j) =
      ∑ i, h i ^ 2 * ∑ j, Q i j := by
    rw [sum_comm]
    refine sum_congr rfl ?_
    intro i _
    rw [mul_sum]
    refine sum_congr rfl ?_
    intro j _
    rw [sym j i]
  have ha : (∑ i, ∑ j, h i * h j * Q i j) +
      (1 / 2 : ℝ) * (∑ i, ∑ j, (h i - h j)^2 * Q i j) =
      (1 / 2 : ℝ) * (∑ i, h i ^ 2 * ∑ j, Q i j) +
      (1 / 2 : ℝ) * (∑ i, ∑ j, h j ^ 2 * Q i j) := by
    simp only [mul_sum, ← sum_add_distrib]
    refine sum_congr rfl ?_
    intro i _
    refine sum_congr rfl ?_
    intro j _
    ring
  rw [ha, he]
  ring

/-- Six mixed pairs of weight 1/4 and half of the opposite pair of weight ≥ 2/3. -/
theorem star (a b c d e f g : ℝ) :
    (a+b+c+d+e+f+g)^2 ≤
      27 * ((a^2+b^2+c^2+d^2+e^2+f^2)/4 + g^2/3) := by
  let s := (a+b+c+d+e+f+g)/27
  have hs := add_nonneg (add_nonneg (add_nonneg (sq_nonneg (a-4*s))
    (sq_nonneg (b-4*s))) (add_nonneg (sq_nonneg (c-4*s)) (sq_nonneg (d-4*s))))
    (add_nonneg (sq_nonneg (e-4*s)) (sq_nonneg (f-4*s)))
  have ht := sq_nonneg (g-3*s)
  dsimp [s] at hs ht
  linarith only [hs, ht]

theorem visibility {p J m X q D K : ℝ} (hJ : 0 < J)
    (hX : 0 ≤ X) (hq : 0 ≤ q) (hp : p = J * m)
    (hc : p^2 ≤ X*q*D) (hb : D ≤ J*K) :
    J * m^2 ≤ X*q*K := by
  have h := le_trans hc (mul_le_mul_of_nonneg_left hb (mul_nonneg hX hq))
  apply le_of_mul_le_mul_left _ hJ
  rw [hp] at h
  linarith only [h]

theorem flowSquare {I' Q Q' σ σ' κ : ℝ} (hI : I' = -Q) (hQ : Q' ≤ κ*Q)
    (hs : 0 ≤ σ) (hd : σ' + κ*σ = 1) :
    I' + σ'*Q + σ*Q' ≤ 0 := by
  linarith only [hI, mul_le_mul_of_nonneg_left hQ hs,
    congrArg (fun x : ℝ => x*Q) hd]

def barrier (x y : ℝ) := x * (1-x^2+3*y^2-4*y)

theorem arc {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h : x^2+y^2 = 1) : barrier x y ≤ 0 := by
  have hu : y ≤ 1 := by nlinarith [sq_nonneg x]
  unfold barrier
  apply mul_nonpos_of_nonneg_of_nonpos hx
  nlinarith [mul_nonneg hy (sub_nonneg.mpr hu)]

theorem inner {x y : ℝ} (hx : 0 ≤ x)
    (h : x^2+y^2 ≤ 1/100) : x/2 ≤ barrier x y := by
  have hu : y ≤ 1/10 := by nlinarith [sq_nonneg x]
  unfold barrier
  rw [div_eq_mul_one_div]
  apply mul_le_mul_of_nonneg_left _ hx
  linarith [sq_nonneg y]

/-- EX32 after multiplication by 32t. The pair of angular squares is not discarded
    until after the ordered Wilson expansion. -/
theorem faceBudget {t S T R c cost squares : ℝ} (ht : 1 ≤ 16*t)
    (hc : c ≤ 1) (hR : -S ≤ 2*R)
    (hs : squares ≤ 2*S+4*c*R)
    (hy : 64*t*(cost + R) ≤ 64*t^2*T + squares) :
    32*t*cost ≤ 32*t^2*T + (16*t+1-c)*S := by
  have hn : 0 ≤ 16*t-c := sub_nonneg.mpr (le_trans hc ht)
  linarith only [hs, hy, mul_le_mul_of_nonneg_left hR hn]

/-- First branch of EX40. F is specified by the cleared denominator. -/
theorem faceFirst {c F : ℝ} (hl : -1 ≤ c) (hu : c ≤ 1)
    (hF : 2 * (45/19+c) * F = 2 * (45/19+c) * c - 1 - c^2) :
    1-c ≤ 5/6 - 6/7 * F - 1/192 := by
  have hp : 0 < 2 * (45/19 + c) := by linarith only [hl]
  apply le_of_mul_le_mul_left _ hp
  linarith only [hu, hF, sq_nonneg (912*c+137)]

/-- Second branch of EX40, with the same positive denominator. -/
theorem faceSecond {c F : ℝ} (hl : -1 ≤ c) (hu : c ≤ 1)
    (hF : 2 * (45/19+c) * F = 2 * (45/19+c) * c - 1 - c^2) :
    (1+c)/9 ≤ 5/6 - 6/7 * F - 1/192 := by
  have hp : 0 < 2 * (45/19 + c) := by linarith only [hl]
  apply le_of_mul_le_mul_left _ hp
  linarith only [hu, hF, mul_nonneg (sub_nonneg.mpr hu) (show 0 ≤ 1+c by linarith)]

/-- EX44 for 0 ≤ x and any y ≤ min(x,1), with A = A_L/X and B = L²B_L. -/
theorem miss {x y A B : ℝ} (hx : 0 ≤ x) (hy : y ≤ x) (hy' : y ≤ 1)
    (ha : 0 ≤ A) (hb : 0 ≤ B) :
    y * (A*x+B) ≤ x * (A+B) := by
  linarith only [mul_le_mul_of_nonneg_right hy' (mul_nonneg ha hx),
                 mul_le_mul_of_nonneg_right hy hb]

#print axioms weightedGram
#print axioms star
#print axioms visibility
#print axioms flowSquare
#print axioms arc
#print axioms inner
#print axioms faceBudget
#print axioms faceFirst
#print axioms faceSecond
#print axioms miss

end Einstein168
