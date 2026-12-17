import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Finite scalar audits for FP1–18. No physical hypotheses are axioms. -/
noncomputable section
namespace Fibre177

theorem chooseK : (15:ℝ)*4096/4096 = 15 := by norm_num
theorem rate : (1:ℝ)/128 - 17/64^2 = 15/4096 := by norm_num
theorem ceilHeat : (512:ℝ)/4 = 128 := by norm_num

theorem near (d a b : ℝ) (h : d ≤ max a b) (h₁ : b ≤ a) : d ≤ a := by
  rw [max_eq_left h₁] at h
  exact h

theorem distant (d a b : ℝ) (h : max a b < d) : a < d ∧ b < d :=
  ⟨lt_of_le_of_lt (le_max_left _ _) h,lt_of_le_of_lt (le_max_right _ _) h⟩

theorem unionPower (s j : ℝ) (h : 0 ≤ s) :
    3*s/2 - 15*max s j ≤ -13*s := by linarith [le_max_left s j]
theorem unionSmall (s j : ℝ) (h : 0 ≤ j) (_h₁ : s ≤ j) :
    3*s/2 - 15*max s j ≤ -13*j := by linarith [le_max_right s j]
theorem count (s b : ℝ) (h : b ≤ s) : s+b/2 ≤ 3*s/2 := by linarith
theorem deleted (b : ℝ) : b+b/2=3*b/2 := by ring

theorem meet (a b d eps : ℝ) (h : b ≤ a) (ha : a ≤ eps) (hl : d ≤ a ∨ d ≤ b) :
    d ≤ eps := by rcases hl with hl|hl <;> linarith
theorem neighbors (d x y eps : ℝ) (h : d ≤ x+y) (hx : x ≤ 2*eps)
    (hy : y ≤ 2*eps) : d ≤ 4*eps := by linarith
theorem intersect (d x y eps : ℝ) (h : d ≤ x+y) (hx : x ≤ 4*eps)
    (hy : y ≤ 2*eps) : d ≤ 6*eps := by linarith
theorem majority (b : ℕ) (h : 14 ≤ b) : 16 < b+9 := by omega
theorem bias (d x y eps : ℝ) (h : d ≤ x+y+eps) (hx : 2*x ≤ eps)
    (hy : 2*y ≤ eps) : d ≤ 2*eps := by linarith

theorem fourth (x y : ℝ) : (x+y)^4 ≤ 8*(x^4+y^4) := by
  have p : 0 ≤ (x-y)^2 * (5*(x+y)^2+2*(x^2+y^2)) :=
    mul_nonneg (sq_nonneg _) (by nlinarith [sq_nonneg (x+y),sq_nonneg x,sq_nonneg y])
  linarith only [p]
theorem cutSquare (b c : ℝ) (hb : 0 ≤ b) (h : b ≤ c) :
    b^2 ≤ c*b := by nlinarith
theorem cutFourth (b c : ℝ) (hb : 0 ≤ b) (h : b ≤ c) :
    b^4 ≤ c^3*b := by
  have p : 0 ≤ (c-b)*(c^2+c*b+b^2)*b :=
    mul_nonneg (mul_nonneg (by linarith)
      (by nlinarith [sq_nonneg (b+c),sq_nonneg c,sq_nonneg b])) hb
  nlinarith
theorem slope (b f : ℝ) (hb : 0 ≤ b) (h : f^2*b ≤ 1) :
    (f*b)^2 ≤ b := by nlinarith [mul_le_mul_of_nonneg_right h hb]
theorem posterior (a b : ℝ) (h : a+b ≤ 1) (ha : 1/2 < a) : b < 1/2 := by linarith
theorem oneBall (x y : ℝ) (h : x+y ≤ 1024) (hx : 1008 < x) : y < 1008 := by linarith
theorem oneBad (z : ℕ) (h : z ≤ 7) : 1024-1-1008-z ≥ 1 := by omega
theorem halves (bad : ℕ) (h : bad ≤ 3*8-2) : bad < 4*8 := by omega
theorem budget (d s l e t : ℝ) (he : e^2*l = d*s) (ht : 0 ≤ t)
    (ht' : t ≤ 6*e) (hl : 0 ≤ l) :
    t^2*l ≤ 36*(d*s) := by
  have z : t^2 ≤ 36*e^2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right z hl]
theorem errorAdd (x y z : ℝ) : (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y),sq_nonneg (x-z),sq_nonneg (y-z)]
theorem absorb (x a b : ℝ) (h : x^2 ≤ a+x*b) : x^2 ≤ 2*a+b^2 :=
  by nlinarith [sq_nonneg (x-b)]
theorem window : (3:ℝ)/4 < 4/5 ∧ (4:ℝ)/5 < 6/7 := by norm_num
theorem heatScale : (3:ℝ)*(1-3/4) = 3/4 ∧ (1:ℝ)/4 < 1/3 := by norm_num
theorem allowed (a : ℝ) (h : (3:ℝ)/4 ≤ a) : 3*(1-a) ≤ a := by linarith
theorem exponent (a d : ℝ) (_hd : 0 ≤ d) (h : d ≤ a*(1+d)) :
    d*(1-a) ≤ a := by nlinarith
theorem limited (x y : ℝ) (h : 0 ≤ x) (h' : 0 ≤ y) :
    (x-y)^2 ≤ x^2+y^2 := by nlinarith
theorem testFunctional (p q f : ℝ) (h : p-q=(p+q)*f) :
    (p-q)*f = p*f^2+q*f^2 := by nlinarith [congrArg (fun z : ℝ => z*f) h]
theorem tilt (t d m : ℝ) (_ht : 0 ≤ t) (h : m ≤ d) :
    -(t*d/2) + 17*t^2*m ≤ -(t*d/2) + 17*t^2*d :=
  by nlinarith [mul_le_mul_of_nonneg_left h (sq_nonneg t)]
#print axioms chooseK
#print axioms rate
#print axioms ceilHeat
#print axioms near
#print axioms distant
#print axioms unionPower
#print axioms unionSmall
#print axioms count
#print axioms deleted
#print axioms meet
#print axioms neighbors
#print axioms intersect
#print axioms majority
#print axioms bias
#print axioms fourth
#print axioms cutSquare
#print axioms cutFourth
#print axioms slope
#print axioms posterior
#print axioms oneBall
#print axioms oneBad
#print axioms halves
#print axioms budget
#print axioms errorAdd
#print axioms absorb
#print axioms window
#print axioms heatScale
#print axioms allowed
#print axioms exponent
#print axioms limited
#print axioms testFunctional
#print axioms tilt

end Fibre177
