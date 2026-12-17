import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Only finite statements. The open-arc comparison, Wilson disintegration,
   folding geometry and the heat limits are proved or sourced in README.md. -/
noncomputable section
namespace Lattice186
open Finset

theorem longWindow : (2:ℝ) / 7 + 1/(7*64) < 3/4 := by norm_num

theorem shortWindow : (1:ℝ) / 7 + 1/(7*64) < 1/4 := by norm_num

theorem twoDistances : (1:ℝ) / 7 + 1/(7*64) < 2/7 ∧
    (2:ℝ) / 7 + 1/(7*64) < 3/7 := by norm_num

theorem bridgeReplacement (a b c : ℝ) :
    (a - c)^2 ≤ 2*(a - b)^2 + 2*(b - c)^2 := by
  nlinarith [sq_nonneg (a - 2*b + c)]

theorem polarization (a b c : ℝ) :
    2 * a * (b - c) = (a - c)^2 - (a - b)^2 + b^2 - c^2 := by ring

theorem binaryEvolution (a b : ℝ) :
    ((1 + a) * (1 + b) + (1 - a) * (1 - b)) / 2 = 1 + a * b ∧
    ((1 + a) * (1 - b) + (1 - a) * (1 + b)) / 2 = 1 - a * b := by
  constructor <;> ring

theorem closureSigns (a b : ℝ) :
    (1 + a) * (1 + b) - (1 - a) * (1 - b) = 2 * (a + b) := by ring

theorem posteriorOdds (a b : ℝ) (hab : 0 < 1 + a*b) :
    (1+a)*(1+b) / ((1+a)*(1+b) + (1-a)*(1-b)) =
    (1+(a+b)/(1+a*b))/2 := by
  have hh : (1+a)*(1+b) + (1-a)*(1-b) ≠ 0 := by nlinarith
  have hh' : 1+a*b ≠ 0 := ne_of_gt hab
  field_simp
  ring

theorem signRisk (p q : ℝ) (h : p + q = 1) :
    min p q = (1 - |p - q|)/2 := by
  rcases le_total p q with k|k
  · rw [min_eq_left k, abs_of_nonpos (by linarith : p-q ≤ 0)]
    linarith
  · rw [min_eq_right k, abs_of_nonneg (by linarith : 0 ≤ p-q)]
    linarith

theorem riskCollision (p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) (h : p + q = 1) :
    min p q ≤ 2*p*q ∧ 2*p*q ≤ 2*min p q := by
  rcases le_total p q with k|k
  · rw [min_eq_left k]
    constructor <;> nlinarith
  · rw [min_eq_right k]
    constructor <;> nlinarith

theorem splitPair (a b c d : ℝ) :
    (a*b)*(c*d) = (a*d)*(c*b) := by ring

theorem oddsMove (a b : ℝ) (ha : 0 ≤ a) (hb : 1 ≤ b) :
    a ≤ a*b := by nlinarith

theorem twoCells (a b c d x y : ℝ)
    (hx : 0 ≤ x) (hy : 0 ≤ y) :
    min (x*a*b) (x*c*d) + min (y*a*d) (y*c*b) =
      x*min (a*b) (c*d) + y*min (a*d) (c*b) := by
  simp only [mul_assoc, mul_min_of_nonneg _ _ hx, mul_min_of_nonneg _ _ hy]

theorem involutionMinorant {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (a b : ℝ) (hp : ∑ i ∈ s, p i = a) (hq : ∑ i ∈ s, q i = b) :
    (∑ i ∈ s, min (p i) (q i)) ≤ min a b := by
  rw [← hp, ← hq]
  exact le_min (sum_le_sum fun i _ => min_le_left _ _)
    (sum_le_sum fun i _ => min_le_right _ _)

theorem parityCrossing {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (h : ι → Prop)
    [DecidablePred h] (a b : ℝ)
    (h₁ : ∑ i ∈ s, (if h i then p i else q i) = a)
    (h₂ : ∑ i ∈ s, (if h i then q i else p i) = b) :
    ∑ i ∈ s, min (p i) (q i) ≤ min a b := by
  have he : (∑ i ∈ s, min (p i) (q i)) =
      ∑ i ∈ s, min (if h i then p i else q i) (if h i then q i else p i) := by
    apply sum_congr rfl
    intro i _
    by_cases hi : h i
    · simp [hi]
    · simp [hi, min_comm]
  rw [he]
  exact involutionMinorant s _ _ a b h₁ h₂

theorem swapBound (p q r s : ℝ)
    (hr : 0 ≤ r) (hs : 0 ≤ s) (h : p*q = r*s) :
    min p q ≤ max r s := by
  by_contra! hc
  have hr' : r < p := lt_of_le_of_lt (le_max_left _ _) (lt_of_lt_of_le hc (min_le_left _ _))
  have hs' : s < q := lt_of_le_of_lt (le_max_right _ _) (lt_of_lt_of_le hc (min_le_right _ _))
  nlinarith [mul_pos (sub_pos.mpr hr') (sub_pos.mpr hs'), mul_nonneg hr (sub_nonneg.mpr hs'.le),
    mul_nonneg hs (sub_nonneg.mpr hr'.le)]

theorem pairTransfer (p q r s : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hr : 0 ≤ r) (hs : 0 ≤ s) (h : p*q = r*s) :
    p*q ≤ min p r * q + p * min q s := by
  rcases le_or_gt p r with l|l
  · rw [min_eq_left l]
    exact le_add_of_nonneg_right (mul_nonneg hp (le_min hq hs))
  rcases le_or_gt q s with k|k
  · rw [min_eq_left k]
    exact le_add_of_nonneg_left (mul_nonneg (le_min hp hr) hq)
  have h₁ : 0 < p := lt_of_le_of_lt hr l
  nlinarith [mul_lt_mul_of_pos_left k h₁,mul_le_mul_of_nonneg_right l.le hs]

theorem cellCost (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    min x y ≤ (x + y) / 2 ∧ 0 ≤ min x y := by
  constructor
  · linarith [min_le_left x y, min_le_right x y]
  · exact le_min hx hy

theorem antiLocations (a b : ℕ) (ha : a ≤ 3) (hb : b ≤ 3)
    (h : 5 ≤ a + b) :
    (a = 2 ∧ b = 3) ∨ (a = 3 ∧ b = 2) ∨ (a = 3 ∧ b = 3) := by omega

theorem antiInactive (a b : ℕ) (ha : a ≤ 3) (hb : b ≤ 3)
    (h : 5 ≤ a + b) : 2 ≤ a ∧ 2 ≤ b := by omega

theorem smallRectangle (a b : ℕ) (h : a + b ≤ 2) :
    a + 1 ≤ 3 ∧ b + 1 ≤ 3 ∧ a + b + 2 < 7 := by omega

theorem goodPath (changed bad : ℕ) (h : changed ≤ 4) (k : bad ≤ 2) :
    changed + bad < 7 := by omega

theorem availableLabels (n m : ℕ) (h : n ≤ m) :
    n + (m - n) = m := by omega

theorem parityTile (i j : ℕ) (hi : i % 2 = 0) (hj : j % 2 = 1) :
    i ≠ j := by omega

theorem stepTwo (n : ℕ) : (n + 2) % 2 = n % 2 := by omega

theorem lengthTwelve : 4+4+2*2 = 12 ∧ 4*2 ≤ 12 := by decide

theorem privateCut (u : ℝ) (h₁ : 1/16 ≤ u) (h₂ : u ≤ 1/8) :
    2 / 64 < 1 / 3 - u ∧ 2 / 64 < 2 / 3 - u ∧ 0 < u := by
  constructor
  · linarith
  · constructor <;> linarith

theorem indexAvoid (k : ℕ) (hk : k = 0 ∨ k = 3) :
    (k+2) % 7 ≠ 0 ∧ (k+2) % 7 ≠ 3 := by omega

theorem besselStep (a b c : ℝ) (hab : a^2 ≤ b*a) (ha : 0 ≤ a)
    (hbc : b ≤ c) : a ≤ c ∨ a = 0 := by
  rcases eq_or_lt_of_le ha with e|e
  · exact Or.inr e.symm
  · exact Or.inl (le_trans (le_of_mul_le_mul_right (by nlinarith : a*a ≤ b*a) e) hbc)

theorem finiteBessel {ι : Type*} (s : Finset ι) (f : ι → ℝ)
    (b : ℝ) (h : (∑ i ∈ s, f i ^ 2)^2 ≤ b * ∑ i ∈ s, f i ^ 2)
    (hb : 0 ≤ b) : (∑ i ∈ s, f i ^ 2) ≤ b := by
  rcases besselStep _ _ _ h (sum_nonneg fun i _ => sq_nonneg _) (le_refl b) with g|g
  · exact g
  · rw [g]
    exact hb

theorem perturbedGram (n e a : ℝ) (hn : 0 < n)
    (ha : a ≤ 1+n*e) : a/n ≤ 1/n + e := by
  rw [div_le_iff₀ hn]
  have h : 1 / n * n = 1 := div_mul_cancel₀ 1 (ne_of_gt hn)
  linarith

theorem commonTV (a b c : ℝ) : |a+b+c| ≤ |a|+|b|+|c| := by
  exact le_trans (abs_add_le _ _) (by linarith [abs_add_le a b])

theorem conditionalError (e t g : ℝ) (he : 0 ≤ e) (hg : 0 < g) (h : e ≤ g*t) :
    0 ≤ e/g ∧ e/g ≤ t := by
  exact ⟨div_nonneg he hg.le, (div_le_iff₀ hg).mpr (by linarith)⟩

theorem opposedGaps (a b : ℕ) (ha : a ≤ 3) (hb : b ≤ 3)
    (h : 5 ≤ a + b) : (a = 3 ∨ b = 3) ∧ a ≤ b + 1 ∧ b ≤ a + 1 := by
  omega

theorem involutionWeight (p q : ℝ) (hp : 0 < p) :
    p * min 1 (q/p) = min p q := by
  rw [mul_min_of_nonneg _ _ hp.le, mul_one, mul_div_cancel₀ _ hp.ne']

theorem residualSwitch (a b c d ε : ℝ)
    (h : |(a+b) - (c+d)| ≤ ε) (k : 0 ≤ c) (l : c ≤ ε) :
    |a-(d-b)| ≤ 2*ε := by
  rw [abs_le] at h ⊢
  constructor <;> linarith

theorem gatedError (e u v δ : ℝ) (h : u ≤ 2*e + δ)
    (k : e ≤ 2*v + δ) : (u-δ)/2 ≤ e ∧ e ≤ 2*v + δ := by
  constructor <;> linarith

theorem centeredStep (p a b r : ℝ) (h : |a-p*b| ≤ r) (k : |p| ≤ 1) :
    |a| ≤ r + |b| := by
  have hk : |p*b| ≤ |b| := by
    rw [abs_mul]
    exact mul_le_of_le_one_left (abs_nonneg _) k
  calc
    |a| = |(a-p*b)+p*b| := by ring_nf
    _ ≤ |a-p*b|+|p*b| := abs_add_le _ _
    _ ≤ r+|b| := add_le_add h hk

theorem submaskBound (a b t : ℝ) (ha : 0 ≤ a) (hb : a ≤ b)
    (ht : 0 ≤ t) : t*a ≤ t*b ∧ 0 ≤ t*a :=
  ⟨mul_le_mul_of_nonneg_left hb ht, mul_nonneg ht ha⟩

theorem swapTwice {α β γ : Type*} (f : α ≃ γ) (g : β ≃ γ)
    (a : α) (b : β) :
    (f.symm (g (g.symm (f a))),g.symm (f (f.symm (g b)))) = (a,b) := by
  simp

theorem pairedCode (s t : ℝ) (hs : 0 ≤ s) (ht : t ≤ 1) (hst : s ≤ t) :
    0 ≤ t-s ∧ t-s ≤ 1 := by
  constructor <;> linarith

theorem jointContacts : 16*15/2 = 114+6 ∧ 16*2*3-92 = 4 := by decide

theorem orthogonalWindings (i j a b : Bool) :
    ((i ^^ a) ^^ (j ^^ b)) = ((i ^^ j) ^^ (a ^^ b)) := by
  cases i <;> cases j <;> cases a <;> cases b <;> decide

theorem unitNormalizer (p q r s : ℝ) (hp : p+q=1) (hr : r+s=1) :
    p*r+p*s+q*r+q*s=1 := by
  nlinarith [congrArg (fun z : ℝ => z*(r+s)) hp]

theorem commonList (p q d e : ℝ) (h : p ≤ d+e) (k : q ≤ p) :
    q-d ≤ e := by linarith

theorem characterTotal (X m : ℤ) :
    (X-7*m) + 15*m = X+8*m := by ring

theorem heatGap (a b u v : ℝ) :
    (a+b)*(a*u^2+b*v^2)-(a*u+b*v)^2 = a*b*(u-v)^2 := by ring

theorem maxwellRatio : (1:ℚ) * (1/3)^3 / ((1/2)^3)^2 = 64/27 := by norm_num

theorem bzZero : 2 - 40*(1/20:ℚ) = 0 := by norm_num

theorem conformalGap (z : ℝ) :
    (1+3*z)*(1+3*z^3)-(1+3*z^2)^2 = 3*z*(1-z)^2 := by ring

theorem fluxAffinity (x y : ℝ) (h : x ≠ y) :
    4*x*y < (x+y)^2 := by nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr h)]

end Lattice186
#print axioms Lattice186.longWindow
#print axioms Lattice186.shortWindow
#print axioms Lattice186.twoDistances
#print axioms Lattice186.bridgeReplacement
#print axioms Lattice186.polarization
#print axioms Lattice186.binaryEvolution
#print axioms Lattice186.closureSigns
#print axioms Lattice186.posteriorOdds
#print axioms Lattice186.signRisk
#print axioms Lattice186.riskCollision
#print axioms Lattice186.splitPair
#print axioms Lattice186.oddsMove
#print axioms Lattice186.twoCells
#print axioms Lattice186.involutionMinorant
#print axioms Lattice186.parityCrossing
#print axioms Lattice186.swapBound
#print axioms Lattice186.pairTransfer
#print axioms Lattice186.cellCost
#print axioms Lattice186.antiLocations
#print axioms Lattice186.antiInactive
#print axioms Lattice186.smallRectangle
#print axioms Lattice186.goodPath
#print axioms Lattice186.availableLabels
#print axioms Lattice186.parityTile
#print axioms Lattice186.stepTwo
#print axioms Lattice186.lengthTwelve
#print axioms Lattice186.privateCut
#print axioms Lattice186.indexAvoid
#print axioms Lattice186.besselStep
#print axioms Lattice186.finiteBessel
#print axioms Lattice186.perturbedGram
#print axioms Lattice186.commonTV
#print axioms Lattice186.conditionalError
#print axioms Lattice186.opposedGaps
#print axioms Lattice186.involutionWeight
#print axioms Lattice186.residualSwitch
#print axioms Lattice186.gatedError
#print axioms Lattice186.centeredStep
#print axioms Lattice186.submaskBound
#print axioms Lattice186.swapTwice
#print axioms Lattice186.pairedCode
#print axioms Lattice186.jointContacts
#print axioms Lattice186.orthogonalWindings
#print axioms Lattice186.unitNormalizer
#print axioms Lattice186.commonList
#print axioms Lattice186.characterTotal
#print axioms Lattice186.heatGap
#print axioms Lattice186.maxwellRatio
#print axioms Lattice186.bzZero
#print axioms Lattice186.conformalGap
#print axioms Lattice186.fluxAffinity
