import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Finset.Lattice.Fold
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- EXB 231. Finite algebra and the positive splitting lemma. -/
noncomputable section
namespace Bars231
open Finset

/- The two independent strict prefixes are row, outer wall, inner wall. -/
theorem corner (a b c d e f g h i : ℝ) :
    ((a+b+c)+(d+e+f)+(g+h+i)) - (d+e+f) - (b+e+h) + e = a+c+g+i := by ring

theorem sectorChain (z p q pq x y xy py xq : ℝ) :
    xy + z - x - y =
    (pq + z - p - q) + (xq + p - x - pq) +
    (py + q - pq - y) + (xy + pq - xq - py) := by ring

theorem seam (x y a b f xa xb xab : ℝ) :
    (xab+x-xa-xb)-(f+y-a-b) = (xab+b-xb-f)-(xa+y-x-a) := by ring

theorem rectSplit (a b c d e f : ℝ) :
    a-b-c+d = (a-b-e+f)+(e-f-c+d) := by ring

theorem mixedSum (n m : ℕ) (f : ℕ → ℕ → ℝ) :
    (∑ i ∈ range n, ∑ j ∈ range m,
      ((f (i+1) (j+1)-f (i+1) j) - (f i (j+1)-f i j))) =
    f n m - f n 0 - (f 0 m-f 0 0) := by
  have inner (i : ℕ) : (∑ j ∈ range m,
      ((f (i+1) (j+1)-f (i+1) j) - (f i (j+1)-f i j))) =
      (f (i+1) m-f (i+1) 0)-(f i m-f i 0) := by
    rw [sum_sub_distrib, sum_range_sub, sum_range_sub]
  simp_rw [inner]
  exact sum_range_sub (fun i => f i m - f i 0) n

theorem mixedTail (a b c d v : ℝ) (ha : -v ≤ a) (hb : -v ≤ b)
    (hc : -v ≤ c) (hd : -v ≤ d) : -(4*v) ≤ a+b+c+d := by linarith

theorem twoErrors (x y a b c d t : ℝ) (h : x-y = (a-b)-(c-d))
    (hab : |a-b| ≤ t) (hcd : |c-d| ≤ t) : |x-y| ≤ 2*t := by
  rw [h]
  exact (abs_sub _ _).trans (by linarith)

theorem restrictLeft (x y u s : ℝ) (h : u ≤ s) :
    max x u ≤ s ∧ s ≤ y ↔ x ≤ s ∧ s ≤ y := by
  simp [h]

theorem restrictRight (x y v t : ℝ) (h : t ≤ v) :
    x ≤ t ∧ t ≤ min y v ↔ x ≤ t ∧ t ≤ y := by
  simp [h]

theorem hull (x y s t u v : ℝ) :
    x ≤ min s u ∧ max t v ≤ y ↔ (x ≤ s ∧ t ≤ y) ∧ (x ≤ u ∧ v ≤ y) := by
  simp only [le_min_iff, max_le_iff]
  exact ⟨fun h => ⟨⟨h.1.1,h.2.1⟩,⟨h.1.2,h.2.2⟩⟩,
         fun h => ⟨⟨h.1.1,h.2.1⟩,⟨h.1.2,h.2.2⟩⟩⟩

theorem nearStrip (x y s t h : ℝ) (hx : x ≤ s+h) (hy : t-h ≤ y)
    (hn : ¬ (x ≤ s ∧ t ≤ y)) :
    (s < x ∧ x ≤ s+h) ∨ (t-h ≤ y ∧ y < t) := by
  by_cases hs : x ≤ s
  · exact Or.inr ⟨hy,not_le.mp (fun hh => hn ⟨hs,hh⟩)⟩
  · exact Or.inl ⟨not_le.mp hs,hx⟩

section Envelope
variable {ι : Type*} [Fintype ι] [Nonempty ι]

def env (p h : ι → ℝ) (i : ι) : ℝ :=
  univ.sup' univ_nonempty (fun j => h j - max (p j-p i) 0)

theorem envMajor (p h : ι → ℝ) (i j : ι) :
    h j - max (p j-p i) 0 ≤ env p h i :=
  le_sup' (fun l => h l - max (p l-p i) 0) (mem_univ j)

theorem envSelf (p h : ι → ℝ) (i : ι) :
    h i ≤ env p h i := by simpa using envMajor p h i i

theorem envUpper (p h : ι → ℝ) (r : ℝ)
    (h₁ : ∀ i j, h j - h i ≤ r + max (p j-p i) 0) (i : ι) :
    env p h i ≤ h i+r := by
  apply sup'_le
  intro j _
  linarith [h₁ i j]

variable [LinearOrder ι]

theorem envMono (p h : ι → ℝ) (hp : Monotone p) : Monotone (env p h) := by
  intro i j hij
  apply sup'_le
  intro l _
  exact (sub_le_sub_left (max_le_max (sub_le_sub_left (hp hij) (p l)) le_rfl)
    (h l)).trans (envMajor p h j l)

theorem maxCost (x y z : ℝ) (h : y ≤ z) :
    max (x-y) 0 ≤ max (x-z) 0 + (z-y) := by
  apply max_le
  · linarith [le_max_left (x-z) (0 : ℝ)]
  · linarith [le_max_right (x-z) (0 : ℝ)]

theorem envRemainder (p h : ι → ℝ) (hp : Monotone p) :
    Monotone (fun i => p i-env p h i) := by
  intro i j hij
  have h₀ : env p h j ≤ env p h i + (p j-p i) := by
    apply sup'_le
    intro l _
    linarith [envMajor p h i l, maxCost (p l) (p i) (p j) (hp hij)]
  dsimp
  linarith

def osc (p f : ι → ℝ) (e : ℝ) : Prop :=
  ∀ i j, (p i-f i)-(p j-f j) ≤ e

def target (p f g : ι → ℝ) (i : ι) : ℝ := (p i+f i-g i)/2

omit [Fintype ι] [Nonempty ι] in
theorem targetCost (p f g : ι → ℝ) (d e : ℝ)
    (hf : ∀ i j, i ≤ j → f i - f j ≤ d)
    (hg : ∀ i j, i ≤ j → g i - g j ≤ d)
    (he : osc p (fun i => f i+g i) e) (i j : ι) :
    target p f g j-target p f g i ≤ d+e/2+max (p j-p i) 0 := by
  unfold target
  rcases le_total i j with hij|hji
  · have hh := he i j
    dsimp at hh
    linarith [hg i j hij, le_max_left (p j-p i) (0 : ℝ)]
  · have hh := he j i
    dsimp at hh
    linarith [hf j i hji, le_max_right (p j-p i) (0 : ℝ)]

omit [Fintype ι] [Nonempty ι] [LinearOrder ι] in
theorem childOsc (p f g q : ι → ℝ) (d e : ℝ)
    (he : osc p (fun i => f i+g i) e)
    (hl : ∀ i, target p f g i ≤ q i)
    (hu : ∀ i, q i ≤ target p f g i + (d+e/2)) :
    osc q f (e+d) ∧ osc (fun i => p i-q i) g (e+d) := by
  unfold target at hl hu
  constructor
  · intro i j
    have hh := he i j
    dsimp at hh
    linarith [hu i,hl j]
  · intro i j
    have hh := he i j
    dsimp at hh ⊢
    linarith [hu j,hl i]

theorem splitNode (p f g : ι → ℝ) (d e : ℝ)
    (hp : Monotone p)
    (hf : ∀ i j, i ≤ j → f i - f j ≤ d)
    (hg : ∀ i j, i ≤ j → g i - g j ≤ d)
    (he : osc p (fun i => f i+g i) e) :
    ∃ l r : ι → ℝ, (∀ i, l i + r i = p i) ∧ Monotone l ∧ Monotone r ∧
      osc l f (e+d) ∧ osc r g (e+d) := by
  let h := target p f g
  exact ⟨env p h, fun i => p i-env p h i,
    fun i => by dsimp; ring, envMono p h hp, envRemainder p h hp,
    childOsc p f g (env p h) d e he (envSelf p h)
      (envUpper p h _ (targetCost p f g d e hf hg he))⟩

end Envelope

theorem initialOsc {ι : Type*} (p f : ι → ℝ) (d : ℝ)
    (hl : ∀ i, f i ≤ p i) (hu : ∀ i, p i ≤ f i+d) :
    ∀ i j, (p i-f i)-(p j-f j) ≤ d := by
  intro i j
  linarith [hl j,hu i]

theorem stepCost (d : ℝ) (n : ℕ) :
    ((n : ℝ)+1)*d+d = ((n+1 : ℕ)+1 : ℝ)*d := by push_cast; ring

theorem rectBudget {ι : Type*} (s : Finset ι) (f : ι → ℝ) (d h : ℝ)
    (hc : (s.card : ℝ) ≤ 2*(h+1)) (hd : 0 ≤ (h+1)*d)
    (hf : ∀ i ∈ s, |f i| ≤ (h+1)*d) :
    |∑ i ∈ s, f i| ≤ 2*(h+1)^2*d := by
  refine (abs_sum_le_sum_abs _ _).trans ((sum_le_sum hf).trans ?_)
  rw [sum_const,nsmul_eq_mul]
  nlinarith only [mul_le_mul_of_nonneg_right hc hd]

theorem finiteCover {ι : Type*} (s : Finset ι) (u : ι → ℝ) (p b : ℝ)
    (hl : ∀ i ∈ s, p ≤ u i) (hb : ∑ i ∈ s, u i ≤ b) :
    (s.card : ℝ)*p ≤ b := by
  have h := (sum_le_sum hl).trans hb
  rwa [sum_const,nsmul_eq_mul] at h

theorem countUnion (a b c : Bool) : (a || b) || c = a || (b || c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem support {ι : Type*} (s : Finset ι) (f : ι → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) :
    0 < ∑ i ∈ s, f i ↔ ∃ i ∈ s, 0 < f i := by
  constructor
  · intro h
    by_contra h₀
    push Not at h₀
    exact (not_le.mpr h) (sum_nonpos h₀)
  · rintro ⟨i,hi,h⟩
    exact h.trans_le (single_le_sum hf hi)

theorem averagedException {ι : Type*} (s : Finset ι) (p w d : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i)
    (hd : ∀ i ∈ s, d i ≤ p i) :
    (∑ i ∈ s, w i*d i) ≤ ∑ i ∈ s, w i*p i :=
  sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (hd i hi) (hw i hi))

theorem nearJump (x y z : ℝ) (h₀ : x ≤ y) (h₁ : y ≤ z) :
    0 ≤ y-x ∧ y-x ≤ z-x := by constructor <;> linarith

theorem cosetCount (q r : ℝ) (hq : q ≠ 0) :
    (r+(1-r)/q)*q = 1-r+q*r := by
  rw [add_mul,div_mul_cancel₀ _ hq]
  ring

end Bars231

#print axioms Bars231.corner
#print axioms Bars231.sectorChain
#print axioms Bars231.seam
#print axioms Bars231.rectSplit
#print axioms Bars231.mixedSum
#print axioms Bars231.mixedTail
#print axioms Bars231.twoErrors
#print axioms Bars231.restrictLeft
#print axioms Bars231.restrictRight
#print axioms Bars231.hull
#print axioms Bars231.nearStrip
#print axioms Bars231.envMajor
#print axioms Bars231.envSelf
#print axioms Bars231.envUpper
#print axioms Bars231.envMono
#print axioms Bars231.maxCost
#print axioms Bars231.envRemainder
#print axioms Bars231.targetCost
#print axioms Bars231.childOsc
#print axioms Bars231.splitNode
#print axioms Bars231.initialOsc
#print axioms Bars231.stepCost
#print axioms Bars231.rectBudget
#print axioms Bars231.finiteCover
#print axioms Bars231.countUnion
#print axioms Bars231.support
#print axioms Bars231.averagedException
#print axioms Bars231.nearJump
#print axioms Bars231.cosetCount
