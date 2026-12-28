import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Analysis.MeanInequalities
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- The conditional laws, finite-field kernel and limiting claims are treated on paper. -/
noncomputable section
namespace Tiling254

variable {a b c d h p q r s t u v w x y z : ℝ}

/- A leaf of a communication protocol is a rectangle. Each coordinate
   can be centered because the term omitting that coordinate vanishes. -/
theorem centerOne (drop : b = 0) (h : c = 2*a - b) : c = 2*a := by linarith

theorem centerAll (f : ℕ → ℝ) (n : ℕ) (step : ∀ i < n, f (i+1) = 2*f i) :
    f n = 2^n * f 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [step n (by omega), ih (fun i hi => step i (by omega)), pow_succ]
    ring

theorem leafCost (n : ℕ) (h : 2^n * (p-2*q) ≤ 1) :
    p ≤ 1/(2:ℝ)^n + 2*q := by
  apply (sub_le_iff_le_add).mp
  apply (le_div_iff₀ (by positivity : (0:ℝ) < 2^n)).mpr
  linarith

theorem listCost (n : ℕ) (f g : Fin n → ℝ) (b : ℝ)
    (hh : ∀ i, f i ≤ b + 2*g i) :
    ∑ i, f i ≤ n*b + 2*∑ i, g i := by
  calc
    _ ≤ ∑ i, (b + 2*g i) := Finset.sum_le_sum fun i _ => hh i
    _ = _ := by
      rw [Finset.sum_add_distrib, Finset.sum_const, ← Finset.mul_sum]
      simp

theorem firstHit (x : ℝ) (b : ℕ) :
    ∑ j ∈ Finset.range b, (x-1)*x^j = x^b-1 := by
  induction b with
  | zero => simp
  | succ b ih =>
    rw [Finset.sum_range_succ, ih, pow_succ]
    ring

theorem branchBound (b : ℕ) (x : ℝ) (f : ℕ → ℝ)
    (hx : 1 ≤ x) (h : x^b ≤ 2) (hf : ∀ i, |f i| ≤ 1) :
    |∑ j ∈ Finset.range b, (x-1)*x^j*f j| ≤ 1 := by
  have h₀ : 0 ≤ x := by linarith
  have h₁ : 0 ≤ x-1 := by linarith
  calc
    _ ≤ ∑ j ∈ Finset.range b, |(x-1)*x^j*f j| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ j ∈ Finset.range b, (x-1)*x^j := by
      apply Finset.sum_le_sum
      intro j _
      have hp : 0 ≤ (x-1)*x^j := mul_nonneg h₁ (pow_nonneg h₀ _)
      rw [abs_mul, abs_of_nonneg hp]
      exact mul_le_of_le_one_right hp (hf j)
    _ ≤ _ := by rw [firstHit]; linarith

theorem firstChoiceWeighted (x y : ℝ) :
    (x-1) + x*(y-1) = x*y-1 := by ring

theorem sumBudgets (n : ℕ) (f g : Fin n → ℝ)
    (hf : ∀ i, a ≤ f i) (hg : ∀ i, f i ≤ g i) (hs : ∑ i, g i ≤ b) :
    n*a ≤ b := by
  calc
    _ = ∑ _i : Fin n, a := by simp
    _ ≤ ∑ i, g i := Finset.sum_le_sum fun i _ => le_trans (hf i) (hg i)
    _ ≤ _ := hs

/- Coupling two open-segment laws on the same public record. -/
theorem countMatches (n : ℕ) : 2*n ≤ 2 + n*(n-1) := by
  rcases n with _ | n
  · simp
  rcases n with _ | n
  · simp
  rw [Nat.succ_sub_one]
  nlinarith

theorem oppositeVotes (h : a = 0 ∨ b = 0) (hu : a ≤ 1) (hv : b ≤ 1) :
    a+b ≤ 1 := by rcases h with ha | hb <;> linarith

theorem overlapBound (ha : 0 ≤ a) (hb : 0 ≤ b) :
    min a b ^ 2 ≤ a*b := by
  rcases le_total a b with le | le
  · rw [min_eq_left le, sq]
    exact mul_le_mul_of_nonneg_left le ha
  · rw [min_eq_right le, sq]
    exact mul_le_mul_of_nonneg_right le hb

theorem finiteCauchy (n : ℕ) (f : Fin n → ℝ) :
    (∑ i, f i)^2 ≤ n * ∑ i, (f i)^2 := by
  simpa using (Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun _ : Fin n => (1:ℝ)) f)

theorem listOverlap (n : ℕ) (f g : Fin n → ℝ) (hf : ∀ i, 0 ≤ f i)
    (hg : ∀ i, 0 ≤ g i) :
    (∑ i, min (f i) (g i))^2 ≤ n * ∑ i, f i * g i := by
  exact le_trans (finiteCauchy n _) (mul_le_mul_of_nonneg_left
    (Finset.sum_le_sum fun i _ => overlapBound (hf i) (hg i)) (by positivity))

theorem aggregateOverlap (hn : 0 < a)
    (hf : d^2 ≤ a*b*c) : (d/a)^2 ≤ b*c/a := by
  field_simp
  linarith

theorem unknownMass (h : 2*a ≤ b+c) (hbc : c ≤ d) :
    2*a-d ≤ b := by linarith

/- A single vector sum shared by every cut. -/
theorem reverseStep (x y z b s u : Bool) (h : x = (y ^^ z ^^ b))
    (hu : u = (b ^^ s)) : y = (x ^^ u ^^ (z ^^ s)) := by
  subst x
  subst u
  cases y <;> cases z <;> cases b <;> cases s <;> decide

theorem maskVotes (x y c k : Bool) :
    ((k ^^ (c && x)) ^^ (k ^^ (c && y))) = (c && (x ^^ y)) := by
  cases x <;> cases y <;> cases c <;> cases k <;> decide

theorem treeStep
    (hu : a+b = 1) (hx : x ≤ c*a) (hy : y ≤ c*b) : x+y ≤ c := by
  have hh : c*a+c*b=c := by rw [← mul_add, hu, mul_one]
  linarith

theorem chargedSteps (n : ℕ) (f : Fin n → ℝ) (d : ℕ) (g : Fin n → ℕ)
    (hf : ∀ i, 0 ≤ f i) (hu : ∀ i, f i ≤ 1) (hg : ∀ i, g i ≤ d) :
    (∏ i, f i)^d ≤ ∏ i, (f i)^(g i) := by
  rw [← Finset.prod_pow]
  exact Finset.prod_le_prod (fun i _ => pow_nonneg (hf i) d) fun i _ =>
    pow_le_pow_of_le_one (hf i) (hu i) (hg i)

theorem chargedList (n : ℕ) (f : Fin n → ℝ) (hf : ∀ i, 0 ≤ f i)
    (hg : ∀ i, f i ≤ a) (hx : x ≤ ∏ i, f i) : x ≤ a^n := by
  calc
    _ ≤ ∏ i, f i := hx
    _ ≤ ∏ _i : Fin n, a := Finset.prod_le_prod (fun i _ => hf i) (fun i _ => hg i)
    _ = _ := by simp

theorem shellCounts (q : ℝ) : (q^2-1) = (q+1)*(q-1) := by ring

theorem noRise (hq : 1 < q) : (q-1)/(q^2-1) = 1/(q+1) := by
  have h : 0 < q^2-1 := by nlinarith
  have hp : 0 < q+1 := by linarith
  field_simp
  ring

theorem rowBound (hq : 2 ≤ q) (hh : 0 < h) (hs : h^2 = q^2-1) (hp : 0 ≤ p) :
    p/(q+1) + 2*p/h ≤ 5*p/q := by
  have hq' : 0 < q := by linarith
  have hq1 : 0 < q+1 := by linarith
  have hq2 : q ≤ 2*h := by nlinarith
  have h₁ : p/(q+1) ≤ p/q := by
    field_simp
    nlinarith
  have h₂ : 2*p/h ≤ 4*p/q := by
    field_simp
    nlinarith [mul_le_mul_of_nonneg_left hq2 hp]
  calc
    _ ≤ p/q + 4*p/q := add_le_add h₁ h₂
    _ = _ := by ring

theorem addMass (ha : 1 ≤ a) (hb : a ≤ 1+b) : 1-1/a ≤ b := by
  have hp : 0 < a := by linarith
  field_simp
  nlinarith

theorem flatSpectrum (n : ℕ) (m : ℝ) (f : Fin n → ℝ)
    (hf : ∀ i, f i = 1/m) : ∑ i, f i = n/m := by
  simp [hf, div_eq_mul_inv]

theorem bestSigned (ha : 0 ≤ a) (hb : a ≤ 1) (hr : 0 ≤ r)
    (hx : x^2 ≤ a^2*(1+2*r)) (h : 1-q = x-r) :
    1-q ≤ a := by
  have hp : a^2 ≤ a := by nlinarith
  have hc : x^2 ≤ (a+r)^2 := by
    nlinarith [mul_le_mul_of_nonneg_right hp hr, sq_nonneg r]
  nlinarith

#print axioms centerOne
#print axioms centerAll
#print axioms leafCost
#print axioms listCost
#print axioms firstHit
#print axioms branchBound
#print axioms firstChoiceWeighted
#print axioms sumBudgets
#print axioms countMatches
#print axioms oppositeVotes
#print axioms overlapBound
#print axioms finiteCauchy
#print axioms listOverlap
#print axioms aggregateOverlap
#print axioms unknownMass
#print axioms reverseStep
#print axioms maskVotes
#print axioms treeStep
#print axioms chargedSteps
#print axioms chargedList
#print axioms shellCounts
#print axioms noRise
#print axioms rowBound
#print axioms addMass
#print axioms flatSpectrum
#print axioms bestSigned

end Tiling254
