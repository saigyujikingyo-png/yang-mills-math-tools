import Mathlib.Tactic.FieldSimp
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Algebra.Order.Star.Real
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FinCases

/- Finite calculations for the paired linear tests. No continuum assumptions. -/
noncomputable section
namespace Aperture260
open Matrix
open scoped BigOperators

section ColumnBounds
variable {ι : Type*} [Fintype ι] [DecidableEq ι]
variable {A B P : Matrix ι ι ℝ} {a b p r : ℝ} {s : Finset ι}

def Col (M : Matrix ι ι ℝ) (u : ℝ) : Prop := ∀ j, ∑ i, |M i j| ≤ u

def OnCols (M : Matrix ι ι ℝ) (t : Finset ι) : Prop :=
  ∀ j, j ∉ t → ∀ i, M i j = 0

theorem colId : Col (1 : Matrix ι ι ℝ) 1 := by
  intro j
  simp [Matrix.one_apply, apply_ite abs]

omit [DecidableEq ι] in
theorem colMul (ha : 0 ≤ a) (hA : Col A a) (hB : Col B b) :
    Col (A * B) (a*b) := by
  intro j
  calc
    _ ≤ ∑ i, ∑ k, |A i k| * |B k j| := by
      apply Finset.sum_le_sum
      intro i _
      simp only [Matrix.mul_apply, ← abs_mul]
      exact Finset.abs_sum_le_sum_abs _ _
    _ = ∑ k, (∑ i, |A i k|) * |B k j| := by
      rw [Finset.sum_comm]
      simp only [Finset.sum_mul]
    _ ≤ ∑ k, a * |B k j| := Finset.sum_le_sum fun k _ =>
      mul_le_mul_of_nonneg_right (hA k) (abs_nonneg _)
    _ ≤ _ := by rw [← Finset.mul_sum]; exact mul_le_mul_of_nonneg_left (hB j) ha

theorem colPow (hr : 0 ≤ r) (hA : Col A r) (n : ℕ) :
    Col (A^n) (r^n) := by
  induction n with
  | zero => simpa using (colId (ι:=ι))
  | succ n ih =>
    rw [pow_succ, pow_succ]
    exact colMul (pow_nonneg hr _) ih hA

omit [DecidableEq ι] in
theorem supportMul (P : Matrix ι ι ℝ) (hs : OnCols A s) : OnCols (P*A) s := by
  intro j hj i
  simp [Matrix.mul_apply, hs j hj]

omit [DecidableEq ι] in
theorem traceCols (hA : Col A a) (hs : OnCols A s) :
    |A.trace| ≤ s.card * a := by
  have h : A.trace = ∑ j ∈ s, A j j := by
    symm
    exact Finset.sum_subset (Finset.subset_univ s) (fun j _ hj => hs j hj j)
  rw [h]
  calc
    _ ≤ ∑ j ∈ s, |A j j| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ _j ∈ s, a := Finset.sum_le_sum fun j _ =>
      le_trans (Finset.single_le_sum (f := fun i => |A i j|)
        (fun i _ => abs_nonneg _) (Finset.mem_univ j)) (hA j)
    _ = _ := by simp

omit [DecidableEq ι] in
theorem fullTrace (hA : Col A a) : |A.trace| ≤ Fintype.card ι * a := by
  simpa using traceCols (s := Finset.univ) hA (by intro j hj; simp at hj)

theorem telescoping (hr : 0 ≤ r) (hA : Col A r) (hB : Col B r)
    (hd : Col (A-B) r) (hs : OnCols (A-B) s) (n : ℕ)
    (hp : 0 ≤ p) (hP : Col P p) :
    |(P * A^n).trace - (P * B^n).trace| ≤ n * (s.card : ℝ) * p * r^n := by
  induction n generalizing p P with
  | zero => simp
  | succ n ih =>
    rw [pow_succ' A, pow_succ' B, ← Matrix.mul_assoc, ← Matrix.mul_assoc]
    have h₁ := ih (mul_nonneg hp hr) (colMul hp hP hA)
    have h₂ : |(P * A * B^n).trace - (P * B * B^n).trace| ≤
        (s.card : ℝ) * (r^n * p * r) := by
      rw [← Matrix.trace_sub, ← sub_mul, ← mul_sub, Matrix.trace_mul_comm, ← Matrix.mul_assoc]
      exact traceCols (colMul (mul_nonneg (pow_nonneg hr _) hp)
        (colMul (pow_nonneg hr _) (colPow hr hB n) hP) hd) (supportMul _ hs)
    refine le_trans (abs_sub_le _ (P * A * B^n).trace _) ?_
    refine le_trans (add_le_add h₁ h₂) ?_
    rw [Nat.cast_succ, pow_succ]
    exact le_of_eq (by ring)

theorem thermalCut (hr : 0 ≤ r) (hb : 0 ≤ b) (hA : Col A r) (hB : Col B r)
    (hb' : Col B b) (hd : Col (A-B) r) (hs : OnCols (A-B) s) (n : ℕ) :
    |(A^n).trace| ≤ n * (s.card : ℝ) * r^n + Fintype.card ι * b^n := by
  have h := telescoping hr hA hB hd hs n zero_le_one (colId (ι:=ι))
  simp only [one_mul, mul_one] at h
  have ht := fullTrace (colPow hb hb' n)
  simpa only [sub_add_cancel] using
    (abs_add_le ((A^n).trace - (B^n).trace) (B^n).trace).trans (add_le_add h ht)

end ColumnBounds

/- A physical support coordinate is the value per individual nonzero field element.
   In this convention the incoming leg has multiplicity 120. -/
abbrev Bit := Fin 2

def multiplicity (i : Bit) : ℚ := if i = 0 then 1 else 120

def supportWeight (n : ℕ) : ℚ :=
  if n = 0 then 1 else if n = 3 then 1/120^2 else if n = 4 then 118/120^3 else 0

def coord (i x : Bit) : ℚ := if x = 0 then (if i = 0 then 1 else 0) else 1/11

def gate (x y a b : Bit) : ℚ :=
  if a = b then (if x = a ∧ y = a then 1 else 0)
  else if x = y then 11/120 else -1/120

theorem supportCount : 1 + 4 * 120 + 118 * 120 = 121^2 := by norm_num

theorem changeOfBasis (i j a b : Bit) :
    (∑ u : Bit, ∑ v : Bit, multiplicity u * multiplicity v *
      supportWeight (i.val + j.val + u.val + v.val) * coord u a * coord v b) =
    ∑ x : Bit, ∑ y : Bit, coord i x * coord j y * gate x y a b := by
  fin_cases i <;> fin_cases j <;> fin_cases a <;> fin_cases b <;>
    norm_num [Bit, Fin.sum_univ_two, multiplicity, supportWeight, coord, gate]

def dual (x y : Bit) : ℚ := if x = y then 1 else 1/11

theorem mixedMass (a b : Bit) :
    (∑ x : Bit, ∑ y : Bit, |gate x y a b|) = if a = b then 1 else 1/5 := by
  fin_cases a <;> fin_cases b <;> norm_num [Bit, Fin.sum_univ_two, gate]

theorem sameLeg (c a y : Bit) :
    (∑ x : Bit, dual c x * gate x y c a) = (if y = c then dual c a else 0) := by
  fin_cases c <;> fin_cases a <;> fin_cases y <;>
    norm_num [Bit, Fin.sum_univ_two, dual, gate]

theorem crossLeg (a y : Bit) :
    (∑ x : Bit, dual 0 x * gate x y 1 a) = (if y = a then 1/11 else 0) := by
  fin_cases a <;> fin_cases y <;> norm_num [Bit, Fin.sum_univ_two, dual, gate]

theorem onePin : dual 1 0 * dual 0 1 = 1/121 := by norm_num [dual]

theorem pinGap (p : ℝ) : 1 - (1-p + p/11) = 10*p/11 := by ring

theorem doubleSpacingCost (b : ℝ) : (b^2)^5 * (b^4)^2 = b^18 := by ring

theorem closedRank (v l r : ℕ) (hr : r ≤ 2*v) :
    2*v+l-r = l+(2*v-r) := by omega

theorem openRank (f m l r : ℕ) (hr : r ≤ 2*f*m+l) (he : r ≤ (2*f+1)*m) :
    2*f*m+l-r+m = l+((2*f+1)*m-r) := by
  rw [add_mul, one_mul] at he ⊢
  omega

theorem addingPins (u l r r' : ℕ) (h : r ≤ r') (hr : r ≤ u) :
    u+l-r' ≤ u-r+l := by omega

theorem arcBudget {u t a b : ℝ} (h : u = t+4*(a-b)) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    |u-t| ≤ 4*(a+b) := by
  rw [abs_le]
  constructor <;> linarith

theorem seamBudget {i t a b c : ℝ} (h : i = t+a-b-c)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    |i-t| ≤ a+b+c := by
  rw [abs_le]
  constructor <;> linarith

theorem groupedPositive {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι ℝ) (h : A.IsHermitian) (u : IsUnit A) : (A^2).PosDef := by
  have p := Matrix.PosDef.conjTranspose_mul_self A (Matrix.mulVec_injective_of_isUnit u)
  rw [h.eq] at p
  simpa [pow_two] using p

theorem leadingWeight (w c m v t : ℝ) :
    w + c*v*m + v^2*(t-w-c*m) =
    (1-v^2)*w + c*(v-v^2)*m + t*v^2 := by ring

theorem fixedMark (w c m t : ℝ) : w + c*m + (t-w-c*m) = t := by ring

theorem regularGrowth {w c m v t : ℝ} (hw : 0 ≤ w) (h : 0 ≤ t-w-c*m)
    (hv : 0 ≤ v) (hu : v ≤ 1) :
    w + c*v*m + v^2*(t-w-c*m) ≤ w + t*v := by
  have hh := mul_nonneg (mul_nonneg hv (sub_nonneg.mpr hu)) h
  linarith [mul_nonneg hv hw]

theorem finiteRankCost (r r' n d : ℕ) (h : r ≤ r' + 12*d) (hr : r ≤ n) :
    n - r' ≤ (n - r) + 12*d := by omega

theorem ordinaryAllPerm {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) (hle : y ≤ x) :
    (x+y)/(1+y) ≤ 2*x := by
  apply (div_le_iff₀ (by linarith : 0 < 1+y)).mpr
  nlinarith

theorem binaryCancellation {a b c d u : ℝ} (ha : a ≠ 0) (hb : b ≠ 0)
    (hc : c ≠ 0) (hd : d ≠ 0) (hu : u ≠ 0) :
    (a*b*c*d/u) * (a/(2*u)) * (b/(2*u)) * (c/(2*u)) * (d/(2*u)) /
      ((a*b/(2*u)) * (b*c/(2*u)) * (c*d/(2*u)) * (d*a/(2*u))) = 1/u := by
  field_simp

#print axioms groupedPositive
#print axioms leadingWeight
#print axioms fixedMark
#print axioms regularGrowth
#print axioms finiteRankCost
#print axioms ordinaryAllPerm
#print axioms binaryCancellation
#print axioms colId
#print axioms colMul
#print axioms colPow
#print axioms supportMul
#print axioms traceCols
#print axioms fullTrace
#print axioms telescoping
#print axioms thermalCut
#print axioms supportCount
#print axioms changeOfBasis
#print axioms mixedMass
#print axioms sameLeg
#print axioms crossLeg
#print axioms onePin
#print axioms pinGap
#print axioms doubleSpacingCost
#print axioms closedRank
#print axioms openRank
#print axioms addingPins
#print axioms arcBudget
#print axioms seamBudget

end Aperture260
