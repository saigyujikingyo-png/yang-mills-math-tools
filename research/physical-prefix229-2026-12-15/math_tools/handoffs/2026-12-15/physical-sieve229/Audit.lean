import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite ingredients of DS229. Operator, measure and limit arguments are in README. -/
noncomputable section
open Finset
namespace Sieve229

variable {ι κ : Type*}

theorem sourceSecond (x a C : ℝ) (ha : 0 < a) (h : x ≤ C*a) :
    (x-2*a*a+a^2)/a ≤ C-a := by
  apply (div_le_iff₀ ha).2
  nlinarith

theorem finiteLocalMoments (s : Finset ι) (u v : ℕ → ι → ℝ) (w : ι → ℝ)
    (d : ℕ) (h : ∀ n ≤ d, u n = v n)
    (a b : ℕ) (ha : a ≤ d) (hb : b ≤ d) :
    ∑ i ∈ s, w i*u a i*u b i = ∑ i ∈ s, w i*v a i*v b i := by
  rw [h a ha, h b hb]

theorem keepConstant (s : Finset ι) (b : ι → ℝ) (c a : ℝ)
    (h : ∑ i ∈ s, b i = 1) :
    ∑ i ∈ s, b i*(c-a) = c-a := by
  rw [← sum_mul, h, one_mul]

theorem positiveBernsteinBound (s : Finset ι) (w : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ w i) (hs : ∑ i ∈ s, w i = 1) :
    ∑ i ∈ s, (w i)^2 ≤ 1 := by
  refine le_trans (b := ∑ i ∈ s, w i) (sum_le_sum ?_) hs.le
  intro i hi
  have hu := single_le_sum h hi
  rw [hs] at hu
  nlinarith [h i hi]

theorem finiteSpectralBound (s : Finset ι) (t : Finset κ)
    (w : ι → κ → ℝ) (a : κ → ℝ)
    (ha : ∀ j ∈ t, 0 ≤ a j)
    (hw : ∀ j ∈ t, ∀ i ∈ s, 0 ≤ w i j)
    (hs : ∀ j ∈ t, ∑ i ∈ s, w i j = 1) :
    (∑ i ∈ s, ∑ j ∈ t, a j*(w i j)^2) ≤ ∑ j ∈ t, a j := by
  rw [sum_comm]
  refine sum_le_sum ?_
  intro j hj
  rw [← mul_sum]
  exact mul_le_of_le_one_right (ha j hj)
    (positiveBernsteinBound s (fun i => w i j) (hw j hj) (hs j hj))

theorem bernsteinAverage (s : Finset ι) (w q : ι → ℝ) (C : ℝ)
    (h : ∀ i ∈ s, 0 ≤ w i) (hs : ∑ i ∈ s, w i = 1)
    (hq : ∀ i ∈ s, |q i| ≤ C) :
    |∑ i ∈ s, w i*q i| ≤ C := by
  refine le_trans (abs_sum_le_sum_abs _ _) ?_
  have he : (∑ i ∈ s, w i*C) = C := by rw [← sum_mul, hs, one_mul]
  refine le_trans (b := ∑ i ∈ s, w i*C) (sum_le_sum ?_) he.le
  intro i hi
  rw [abs_mul, abs_of_nonneg (h i hi)]
  exact mul_le_mul_of_nonneg_left (hq i hi) (h i hi)

theorem momentExtension (s : Finset ι) (t : Finset ℕ) (b x : ι → ℝ)
    (c : ℕ → ℝ) (y : ℝ)
    (h : ∀ j ∈ t, ∑ i ∈ s, b i*x i^j = y*(0:ℝ)^j) :
    (∑ i ∈ s, b i*(∑ j ∈ t, c j*x i^j)) =
      y*(∑ j ∈ t, c j*(0:ℝ)^j) := by
  simp_rw [mul_sum]
  rw [sum_comm]
  refine sum_congr rfl ?_
  intro j hj
  calc
    _ = c j*(∑ i ∈ s, b i*x i^j) := by
      rw [mul_sum]
      exact sum_congr rfl (by intros; ring)
    _ = _ := by rw [h j hj]; ring

theorem momentDefect (s : Finset ι) (b r e : ι → ℝ) (y M : ℝ)
    (he : ∀ i ∈ s, |r i-y| ≤ e i)
    (hc : ∀ i ∈ s, |b i| ≤ M) :
    |(∑ i ∈ s, b i*r i) - (∑ i ∈ s, b i)*y| ≤ M*(∑ i ∈ s, e i) := by
  rw [sum_mul, ← sum_sub_distrib, mul_sum]
  refine le_trans (abs_sum_le_sum_abs _ _) (sum_le_sum ?_)
  intro i hi
  rw [← mul_sub, abs_mul]
  exact mul_le_mul (hc i hi) (he i hi) (abs_nonneg _) ((abs_nonneg _).trans (hc i hi))

theorem stepNorm (a b k : ℝ) (h : 0 ≤ k) (ha : a ≤ 7*k) (hb : b ≤ k) :
    6*a+b ≤ 7*(7*k) := by linarith

theorem cosineCap (x y p : ℝ) (hx : |x| ≤ 1) (hy : |y| ≤ 1) (hp : 0 ≤ p) :
    |p*(x-y)| ≤ 2*p := by
  rw [abs_mul, abs_of_nonneg hp, mul_comm 2 p]
  exact mul_le_mul_of_nonneg_left
    ((abs_sub x y).trans (by linarith)) hp

theorem tailUniform (s : Finset ι) (b q : ι → ℝ) (M : ℝ)
    (h : ∀ i ∈ s, |q i| ≤ M) :
    |∑ i ∈ s, q i*b i| ≤ M*(∑ i ∈ s, |b i|) := by
  rw [mul_sum]
  refine le_trans (abs_sum_le_sum_abs _ _) (sum_le_sum ?_)
  intro i hi
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_right (h i hi) (abs_nonneg _)

theorem truncatedError (x a b e t : ℝ)
    (h : |x-(a+b)| ≤ e) (ht : |b| ≤ t) : |x-a| ≤ e+t := by
  rw [abs_le] at h ht ⊢
  constructor <;> linarith

theorem clipToRange (a b x y : ℝ) (ha : a ≤ y) (hb : y ≤ b) :
    |min b (max a x)-y| ≤ |x-y| := by
  rcases le_total x a with hx|hx
  · rw [max_eq_left hx, min_eq_right (ha.trans hb),
        abs_of_nonpos (sub_nonpos.mpr ha), abs_of_nonpos (sub_nonpos.mpr (hx.trans ha))]
    linarith
  rw [max_eq_right hx]
  rcases le_total x b with h|h
  · rw [min_eq_right h]
  rw [min_eq_left h, abs_of_nonneg (sub_nonneg.mpr hb),
      abs_of_nonneg (sub_nonneg.mpr (hb.trans h))]
  linarith

theorem logLinear (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x*Real.log (y/x) ≤ y-x := by
  have h := Real.log_le_sub_one_of_pos (div_pos hy hx)
  have h' := mul_le_mul_of_nonneg_left h hx.le
  have ht : x*(y/x-1)=y-x := by field_simp
  rw [ht] at h'
  exact h'

theorem trueSampleLog (x y B : ℝ) (hx : 0 < x) (hy : 0 < y)
    (h : |Real.log (x/y)| ≤ B) :
    x*|Real.log (x/y)| ≤ (1+B)*|x-y| := by
  have hb := (abs_nonneg _).trans h
  have hxy := logLinear x y hx hy
  have hyx := logLinear y x hy hx
  rw [Real.log_div hx.ne' hy.ne'] at h hyx ⊢
  rw [Real.log_div hy.ne' hx.ne'] at hxy
  rcases le_total x y with hle|hle
  · have hm := Real.log_le_log hx hle
    rw [abs_of_nonpos (sub_nonpos.mpr hm), abs_of_nonpos (sub_nonpos.mpr hle)]
    nlinarith [mul_nonneg hb (sub_nonneg.mpr hle)]
  have hm := Real.log_le_log hy hle
  rw [abs_of_nonneg (sub_nonneg.mpr hm), abs_of_nonneg (sub_nonneg.mpr hle)]
  have he := le_trans (le_abs_self _) h
  nlinarith [mul_le_mul_of_nonneg_left he (sub_nonneg.mpr hle)]

theorem totalBudget (s : Finset ι) (w : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, 0 ≤ w i) (hs : ∑ i ∈ s, w i = a)
    (u : ι → ℝ) :
    (∑ i ∈ s, w i*u i)^2 ≤ a*(∑ i ∈ s, w i*(u i)^2) := by
  have h0 : 0 ≤ ∑ i ∈ s, ∑ j ∈ s, w i*w j*(u i-u j)^2 :=
    sum_nonneg fun i hi => sum_nonneg fun j hj =>
      mul_nonneg (mul_nonneg (h i hi) (h j hj)) (sq_nonneg _)
  have he : ∀ i j, w i*w j*(u i-u j)^2 =
      (w i*(u i)^2)*w j + w i*(w j*(u j)^2) -2*((w i*u i)*(w j*u j)) := by
    intros; ring
  simp_rw [he, sum_sub_distrib, sum_add_distrib, ← mul_sum] at h0
  simp_rw [← sum_mul] at h0
  rw [hs] at h0
  nlinarith


/- A finite Gram correction whose columns have small off-diagonal l1 sums. -/
theorem columnLeak (s : Finset ι) (E : ι → ι → ℝ) (a : ι → ℝ)
    (h : ∀ j ∈ s, (∑ i ∈ s, |E i j|) ≤ (1:ℝ)/64) :
    ∑ i ∈ s, |∑ j ∈ s, E i j*a j| ≤ (1:ℝ)/64 * (∑ j ∈ s, |a j|) := by
  have hu : ∑ i ∈ s, |∑ j ∈ s, E i j*a j| ≤
      ∑ i ∈ s, ∑ j ∈ s, |E i j*a j| := sum_le_sum fun _ _ => abs_sum_le_sum_abs _ _
  refine hu.trans ?_
  rw [sum_comm, mul_sum]
  refine sum_le_sum ?_
  intro j hj
  simp_rw [abs_mul, ← sum_mul]
  exact mul_le_mul_of_nonneg_right (h j hj) (abs_nonneg _)

theorem gramCorrection (s : Finset ι) (E : ι → ι → ℝ) (a r : ι → ℝ)
    (h : ∀ j ∈ s, (∑ i ∈ s, |E i j|) ≤ (1:ℝ)/64)
    (hs : (∑ i ∈ s, |r i|) ≤ (1:ℝ)/64)
    (he : ∀ i ∈ s, a i = -(r i+∑ j ∈ s, E i j*a j)) :
    (∑ i ∈ s, |a i|) ≤ (1:ℝ)/63 := by
  have hu : (∑ i ∈ s, |a i|) ≤
      ∑ i ∈ s, (|r i| + |∑ j ∈ s, E i j*a j|) := by
    refine sum_le_sum ?_
    intro i hi
    rw [he i hi, abs_neg]
    exact abs_add_le _ _
  rw [sum_add_distrib] at hu
  linarith [columnLeak s E a h]

theorem positivePadding (s : Finset ι) (a c : ι → ℝ)
    (ha : (∑ i ∈ s, |a i|) ≤ (1:ℝ)/63)
    (hc : ∀ i ∈ s, |c i| ≤ 1) :
    (62:ℝ)/63 ≤ 1+∑ i ∈ s, a i*c i := by
  have h : |∑ i ∈ s, a i*c i| ≤ ∑ i ∈ s, |a i| := by
    refine le_trans (abs_sum_le_sum_abs _ _) (sum_le_sum ?_)
    intro i hi
    rw [abs_mul]
    exact mul_le_of_le_one_right (abs_nonneg _) (hc i hi)
  linarith [neg_le_abs (∑ i ∈ s, a i*c i)]

theorem finiteNode (s : Finset ι) (t : Finset κ)
    (a : ι → ℝ) (b c : κ → ℝ) (g : ι → κ → ℝ)
    (h : (∑ j ∈ t, b j*c j) +
       ∑ i ∈ s, a i*(∑ j ∈ t, b j*c j*g i j) = 0) :
    (∑ j ∈ t, b j*(1+∑ i ∈ s, a i*g i j)*c j) = 0 := by
  have he : ∀ j, b j*(1+∑ i ∈ s, a i*g i j)*c j =
      b j*c j + ∑ i ∈ s, a i*(b j*c j*g i j) := by
    intro j
    rw [mul_add, mul_one, add_mul, mul_sum, sum_mul]
    congr 1
    exact sum_congr rfl (by intros; ring)
  simp_rw [he]
  rw [sum_add_distrib, sum_comm (s := t) (t := s)]
  simp_rw [← mul_sum]
  exact h

theorem nodeSquare (w v r : ℝ) (hw : |w| ≤ 1) (hr : |w| ≤ |v*r|) :
    0 ≤ w^2 ∧ w^2 ≤ min 1 (v^2*r^2) := by
  have ha := pow_le_pow_left₀ (abs_nonneg _) hw 2
  have hb := pow_le_pow_left₀ (abs_nonneg _) hr 2
  rw [sq_abs, one_pow] at ha
  rw [sq_abs, sq_abs, mul_pow] at hb
  exact ⟨sq_nonneg _, le_min ha hb⟩

theorem noPositiveHeatZero (s : Finset ι) (a x : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hx : ∀ i ∈ s, 0 < x i)
    (h : ∃ i ∈ s, 0 < a i) : 0 < ∑ i ∈ s, a i*x i := by
  obtain ⟨i, hi, hu⟩ := h
  exact sum_pos' (fun j hj => mul_nonneg (ha j hj) (hx j hj).le)
    ⟨i, hi, mul_pos hu (hx i hi)⟩

/- Greedily mark the first large item of the required sign, then reverse sign.
   Each item's nonnegative second coordinate is the modulus of its weight. -/
def alternating (s h : ℝ) : List ℝ → Prop
  | [] => True
  | x :: xs => h < s*x ∧ alternating (-s) h xs

def sweep (s h : ℝ) : List (ℝ × ℝ) → List ℝ × ℝ
  | [] => ([], 0)
  | (x,c) :: xs =>
    if h < s*x then (x :: (sweep (-s) h xs).1, (sweep (-s) h xs).2)
    else ((sweep s h xs).1, c*(s*x) + (sweep s h xs).2)

theorem sweepCertified (xs : List (ℝ × ℝ)) (s h B : ℝ)
    (hh : 0 ≤ h) (hB : 0 ≤ B)
    (hc : ∀ p ∈ xs, 0 ≤ p.2 ∧ p.2 ≤ B) :
    List.Sublist (sweep s h xs).1 (xs.map Prod.fst) ∧
    alternating s h (sweep s h xs).1 ∧
    (sweep s h xs).2 ≤ xs.length*B*h := by
  induction xs generalizing s with
  | nil => simp [sweep, alternating]
  | cons p xs ih =>
    obtain ⟨x,c⟩ := p
    have h0 := hc (x,c) (by simp)
    have hr : ∀ p ∈ xs, 0 ≤ p.2 ∧ p.2 ≤ B := by
      intro p hp
      exact hc p (List.mem_cons_of_mem _ hp)
    simp only [sweep, List.map_cons, List.length_cons, Nat.cast_add, Nat.cast_one]
    split
    next he =>
      obtain ⟨a, b, hq⟩ := ih (-s) hr
      refine ⟨List.Sublist.cons_cons x a, ⟨he, b⟩, ?_⟩
      nlinarith [mul_nonneg hB hh]
    next he =>
      obtain ⟨a, b, hq⟩ := ih s hr
      refine ⟨List.Sublist.cons x a, b, ?_⟩
      have ht : c*(s*x) ≤ B*h := by
        exact (mul_le_mul_of_nonneg_left (le_of_not_gt he) h0.1).trans
          (mul_le_mul_of_nonneg_right h0.2 hh)
      linarith

theorem fewRoots (xs : List (ℝ × ℝ)) (s h B : ℝ) (m : ℕ)
    (hh : 0 ≤ h) (hB : 0 ≤ B)
    (hc : ∀ p ∈ xs, 0 ≤ p.2 ∧ p.2 ≤ B)
    (ha : ∀ ys, List.Sublist ys (xs.map Prod.fst) → alternating s h ys → ys.length < m) :
    (sweep s h xs).1.length < m ∧ (sweep s h xs).2 ≤ xs.length*B*h := by
  obtain ⟨hl, hs, hw⟩ := sweepCertified xs s h B hh hB hc
  exact ⟨ha _ hl hs, hw⟩

theorem factorSign (x c : ℝ) (hc : c < 1) :
    0 < (x-c)/(1-c) ↔ c < x := by
  exact (div_pos_iff_of_pos_right (sub_pos.mpr hc)).trans (sub_pos)

theorem compressedRoot (x c b : ℝ) (hx : |x| ≤ 1) (hc : |c| ≤ 1)
    (hb : 0 < b) (h : b ≤ 1-c) :
    |(x-c)/(1-c)| ≤ 2/b := by
  have hp := hb.trans_le h
  rw [abs_div, abs_of_pos hp]
  exact div_le_div₀ (by norm_num) (by linarith [abs_sub x c]) hb h

theorem signedSieve (y s a t e u : ℝ)
    (hs : s*y = |y|) (h0 : |s| = 1)
    (h : |y-(a+t)| ≤ e) (ht : s*t ≤ u) :
    |y| ≤ |a|+u+e := by
  have h1 : s*(y-(a+t)) ≤ e := by
    apply (le_abs_self _).trans
    rw [abs_mul, h0, one_mul]
    exact h
  have h2 : s*a ≤ |a| := by
    apply (le_abs_self _).trans
    rw [abs_mul, h0, one_mul]
  linarith


/- Entropy and the subtracted pair. -/
theorem entropyChi (x a : ℝ) (hx : 0 < x) (ha : 0 < a) :
    x*Real.log (x/a)-x+a ≤ (x-a)^2/a := by
  have h := Real.log_le_sub_one_of_pos (div_pos hx ha)
  have hu := mul_le_mul_of_nonneg_left h hx.le
  have he : x*(x/a-1)-x+a = (x-a)^2/a := by field_simp; ring
  linarith

theorem entropyThree (L K t u v e : ℝ)
    (h : L ≤ 4*K) (hK : K ≤ 3*(t+u+v)) (hv : v ≤ e/2) :
    L ≤ 12*(t+u)+6*e := by linarith

theorem sumError (s : Finset ι) (l u v : ι → ℝ)
    (h : ∀ i ∈ s, l i ≤ 12*u i + 6*v i) :
    (∑ i ∈ s, l i) ≤ 12*(∑ i ∈ s, u i) + 6*(∑ i ∈ s, v i) := by
  rw [mul_sum, mul_sum, ← sum_add_distrib]
  exact sum_le_sum h

theorem projectionTilt (p a r : ℝ) (hp : 0 < p) (ha : 0 < a) (hr : 0 < r) :
    (p+r)*(p/(p+r)-a/(a+r))^2/r = r*(p-a)^2/((p+r)*(a+r)^2) := by
  field_simp
  ring

theorem partialFractions (p a r : ℝ) (hp : 0 < p) (ha : 0 < a) (hr : 0 < r) :
    r*(p-a)^2/((p+r)*(a+r)^2) =
    p*(1/(a+r)-1/(p+r))+(a-p)*a/(a+r)^2 := by
  field_simp
  ring

theorem tiltSamples (s : Finset ι) (q f : ι → ℝ) (a r : ℝ)
    (ha : 0 < a) (hr : 0 < r) (hf : ∀ i ∈ s, 0 < f i)
    (hq : ∑ i ∈ s, q i = 1) (p : ℝ) (hp : ∑ i ∈ s, q i*f i = p)
    (hpos : 0 < p) :
    (∑ i ∈ s, q i*(f i+r)*(f i/(f i+r)-a/(a+r)))/(p+r) =
      p/(p+r)-a/(a+r) := by
  have he : ∀ i ∈ s, q i*(f i+r)*(f i/(f i+r)-a/(a+r)) =
      q i*f i-(q i*f i+q i*r)*(a/(a+r)) := by
    intro i hi
    have hv := hf i hi
    field_simp
  rw [sum_congr rfl he, sum_sub_distrib, ← sum_mul, sum_add_distrib, ← sum_mul, hq, hp]
  field_simp

theorem fixedSign (x y c q : ℝ) (h : x = y+c*q) :
    x-y=q*c := by rw [h]; ring

theorem signedMoment (s : Finset ι) (a b q : ι → ℝ) (y z : ℝ)
    (h : (∑ i ∈ s, a i*q i) = (∑ i ∈ s, b i*q i)+y*z) :
    (∑ i ∈ s, (a i-b i)*q i)=z*y := by
  simp_rw [sub_mul, sum_sub_distrib]
  exact fixedSign _ _ _ _ h

theorem signedTV (s : Finset ι) (a b : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i) :
    (∑ i ∈ s, |a i-b i|) ≤ (∑ i ∈ s, a i)+(∑ i ∈ s, b i) := by
  rw [← sum_add_distrib]
  refine sum_le_sum ?_
  intro i hi
  have ht := abs_sub (a i) (b i)
  rwa [abs_of_nonneg (ha i hi), abs_of_nonneg (hb i hi)] at ht

theorem singleMean (g goal l r cost q err u : ℝ)
    (hgoal : g ≤ goal) (hz : q=l-r+goal)
    (hr : goal ≤ r) (h : |goal-(q+cost)| ≤ err) (hc : cost ≤ u) :
    g ≤ l+u+err := by
  have hh := le_trans (le_abs_self _) h
  linarith

theorem directAtom (x y m q : ℝ) (h : x+m*q=y) :
    x-y = -m*q := by linarith

/- Ranking and endpoint models. -/
theorem signedSplit (s : Finset ι) (a b x : ι → ℝ) (W : ℝ)
    (h : (∑ i ∈ s, a i*x i) - (∑ i ∈ s, b i*x i) = 1) :
    (∑ i ∈ s, a i*x i)/W = (1+∑ i ∈ s, b i*x i)/W := by
  congr 1
  linarith

theorem endpointPositive (x d v : ℝ)
    (h : 0 < x) (he : d*v^2=x) : 0 < d := by
  by_contra! hn
  have hh := mul_nonpos_of_nonpos_of_nonneg hn (sq_nonneg v)
  linarith

theorem pairUpdate (p q x y : ℝ) (hp : 0 < p) (hq : 0 < q)
    (h : p*x=q*y) : (x+y)*q/(p+q)=x := by
  apply (div_eq_iff (by positivity : p+q ≠ 0)).2
  nlinarith

theorem remoteParity (p g : ℝ) :
    p-g/2+g/2 = p ∧ p-g/2-g/2=p-g := by
  constructor <;> ring

theorem updateMass (r g : ℝ) (hr : r ≤ 1/8) (hg : g ≤ r) :
    0 ≤ 1-(2*r+2*r+g) := by linarith

theorem stationaryBalance (i j b : ℝ) (hi : 0 < i) (hj : 0 < j) :
    i^2*(b*j/i)=j^2*(b*i/j) := by
  field_simp

theorem signAtThreshold (x a t : ℝ) (h : |x-a| ≤ t) (hx : t < |x|) :
    (0 < x ∧ 0 < a) ∨ (x < 0 ∧ a < 0) := by
  rw [abs_le] at h
  rcases le_total 0 x with hp|hp
  · rw [abs_of_nonneg hp] at hx
    exact Or.inl ⟨by linarith, by linarith⟩
  rw [abs_of_nonpos hp] at hx
  exact Or.inr ⟨by linarith, by linarith⟩

theorem amplification (s : Finset ι) (c z : ι → ℝ) (r t : ℝ)
    (hz : ∀ i ∈ s, |z i| ≤ t)
    (h : |r - ∑ i ∈ s, c i*z i| ≤ r/2) :
    r/2 ≤ t*(∑ i ∈ s, |c i|) := by
  have hb := tailUniform s c z t hz
  have he : (∑ i ∈ s, z i*c i) = ∑ i ∈ s, c i*z i := by
    exact sum_congr rfl (by intros; ring)
  rw [he] at hb
  linarith [le_trans (le_abs_self _) h,
    le_trans (le_abs_self _) hb]


/- Exact degree preservation in the binomial basis of DS5--6. -/
def entry (n j : ℕ) (x : ℝ) : ℝ :=
  x^j * (1-x)^(n-j) * (n.choose j : ℝ)

theorem entrySum (n : ℕ) (x : ℝ) : ∑ j ∈ range (n+1), entry n j x = 1 := by
  unfold entry
  rw [← add_pow]
  simp

theorem entryNonnegative (n j : ℕ) (x : ℝ) (hx : 0 ≤ x) (hx' : x ≤ 1) :
    0 ≤ entry n j x := by
  unfold entry
  have hy : 0 ≤ 1-x := sub_nonneg.mpr hx'
  positivity

theorem liftChoice (n j r : ℕ) (x : ℝ) :
    entry n (r+j) x * ((r+j).choose r : ℝ) =
    (n.choose r : ℝ)*x^r*entry (n-r) j x := by
  unfold entry
  rw [pow_add, Nat.sub_add_eq, mul_assoc _ (n.choose (r+j) : ℝ) _,
      ← Nat.cast_mul, Nat.choose_mul (Nat.le_add_right r j), Nat.add_sub_cancel_left,
      Nat.cast_mul]
  ring

theorem bernsteinFalling (n r : ℕ) (x : ℝ) (hr : r ≤ n) :
    (∑ j ∈ range (n+1), entry n j x * (j.choose r : ℝ)) =
       (n.choose r : ℝ)*x^r := by
  have hh : n+1 = r + (n-r+1) := by omega
  have h0 : ∑ j ∈ range r, entry n j x * (j.choose r : ℝ) = 0 := by
    refine sum_eq_zero ?_
    intro j hj
    rw [Nat.choose_eq_zero_of_lt (mem_range.mp hj), Nat.cast_zero, mul_zero]
  rw [hh, sum_range_add, h0, zero_add]
  simp_rw [liftChoice, ← mul_sum, entrySum, mul_one]

theorem bernsteinInterpolates (s : Finset ι) (w x : ι → ℝ)
    (n d : ℕ) (hd : d ≤ n) (c : ℕ → ℝ) (y : ℝ)
    (h : ∀ j ≤ d, ∑ i ∈ s, w i*x i^j = y*(0:ℝ)^j) :
    (∑ l ∈ range (n+1), (∑ i ∈ s, w i*entry n l (x i)) *
       (∑ j ∈ range (d+1), c j*(l.choose j : ℝ))) = y*c 0 := by
  simp_rw [mul_sum]
  rw [sum_comm]
  have term : ∀ j ∈ range (d+1),
      (∑ l ∈ range (n+1), (∑ i ∈ s, w i*entry n l (x i)) * (c j*(l.choose j : ℝ))) =
      c j*(n.choose j : ℝ)*(y*(0:ℝ)^j) := by
    intro j hj
    have hj' : j ≤ d := Nat.lt_succ_iff.mp (mem_range.mp hj)
    rw [← h j hj', mul_sum]
    simp_rw [sum_mul]
    rw [sum_comm]
    refine sum_congr rfl ?_
    intro i hi
    have he : ∀ l : ℕ, w i*entry n l (x i)*(c j*(l.choose j : ℝ)) =
        w i*c j*(entry n l (x i)*(l.choose j : ℝ)) := by
      intros; ring
    simp_rw [he, ← mul_sum]
    rw [bernsteinFalling n j (x i) (hj'.trans hd)]
    ring
  rw [sum_congr rfl term, sum_eq_single_of_mem 0 (mem_range.mpr (by omega))]
  · simp; ring
  · intro b hb hb0
    rw [zero_pow hb0]
    ring


theorem trueHeatDifference (n j : ℕ) (x : ℝ) :
    entry n j (1-x) = (n.choose j : ℝ) *
      (∑ i ∈ range (j+1), (-1:ℝ)^i * j.choose i * x^(n-j+i)) := by
  unfold entry
  rw [show (1:ℝ)-(1-x)=x by ring, sub_eq_neg_add 1 x, add_pow, sum_mul, sum_mul, mul_sum]
  refine sum_congr rfl ?_
  intro i hi
  rw [one_pow, pow_add, neg_pow]
  ring

theorem reconstructionAbsolute (p q y E : ℝ) (h : |p-y| ≤ E)
    (hclip : |q-p| ≤ |y-p|) :
    |q-p| ≤ E := by
  rw [abs_sub_comm y p] at hclip
  exact hclip.trans h

theorem endpointLogDifference (p r a : ℝ)
    (hp : 0 < p) (hr : 0 < r) (ha : 0 < a) :
    Real.log (p/a)-Real.log (r/a)=Real.log (p/r) := by
  rw [Real.log_div hp.ne' ha.ne', Real.log_div hr.ne' ha.ne', Real.log_div hp.ne' hr.ne']
  ring

theorem jointLogError (s : Finset ι) (p r a e b : ι → ℝ) (B : ℝ)
    (hB : 0 ≤ B) (hb : ∀ i ∈ s, 0 ≤ b i)
    (hp : ∀ i ∈ s, 0 < p i) (hr : ∀ i ∈ s, 0 < r i)
    (ha : ∀ i ∈ s, 0 < a i)
    (h : ∀ i ∈ s, |Real.log (p i/r i)| ≤ B)
    (he : ∀ i ∈ s, |p i-r i| ≤ e i) :
    ∑ i ∈ s, b i*p i*|Real.log (p i/a i)-Real.log (r i/a i)| ≤
    (1+B)*(∑ i ∈ s, b i*e i) := by
  rw [mul_sum]
  refine sum_le_sum ?_
  intro i hi
  rw [endpointLogDifference _ _ _ (hp i hi) (hr i hi) (ha i hi), mul_assoc,
      mul_left_comm (1+B)]
  refine mul_le_mul_of_nonneg_left ?_ (hb i hi)
  exact (trueSampleLog _ _ _ (hp i hi) (hr i hi) (h i hi)).trans
    (mul_le_mul_of_nonneg_left (he i hi) (by linarith))

end Sieve229


#print axioms Sieve229.sourceSecond
#print axioms Sieve229.finiteLocalMoments
#print axioms Sieve229.keepConstant
#print axioms Sieve229.positiveBernsteinBound
#print axioms Sieve229.finiteSpectralBound
#print axioms Sieve229.bernsteinAverage
#print axioms Sieve229.momentExtension
#print axioms Sieve229.momentDefect
#print axioms Sieve229.stepNorm
#print axioms Sieve229.cosineCap
#print axioms Sieve229.tailUniform
#print axioms Sieve229.truncatedError
#print axioms Sieve229.clipToRange
#print axioms Sieve229.logLinear
#print axioms Sieve229.trueSampleLog
#print axioms Sieve229.totalBudget
#print axioms Sieve229.columnLeak
#print axioms Sieve229.gramCorrection
#print axioms Sieve229.positivePadding
#print axioms Sieve229.finiteNode
#print axioms Sieve229.nodeSquare
#print axioms Sieve229.noPositiveHeatZero
#print axioms Sieve229.sweepCertified
#print axioms Sieve229.fewRoots
#print axioms Sieve229.factorSign
#print axioms Sieve229.compressedRoot
#print axioms Sieve229.signedSieve
#print axioms Sieve229.entropyChi
#print axioms Sieve229.entropyThree
#print axioms Sieve229.sumError
#print axioms Sieve229.projectionTilt
#print axioms Sieve229.partialFractions
#print axioms Sieve229.tiltSamples
#print axioms Sieve229.fixedSign
#print axioms Sieve229.signedMoment
#print axioms Sieve229.signedTV
#print axioms Sieve229.singleMean
#print axioms Sieve229.directAtom
#print axioms Sieve229.signedSplit
#print axioms Sieve229.endpointPositive
#print axioms Sieve229.pairUpdate
#print axioms Sieve229.remoteParity
#print axioms Sieve229.updateMass
#print axioms Sieve229.stationaryBalance
#print axioms Sieve229.signAtThreshold
#print axioms Sieve229.amplification
#print axioms Sieve229.entrySum
#print axioms Sieve229.entryNonnegative
#print axioms Sieve229.liftChoice
#print axioms Sieve229.bernsteinFalling
#print axioms Sieve229.bernsteinInterpolates
#print axioms Sieve229.trueHeatDifference
#print axioms Sieve229.reconstructionAbsolute
#print axioms Sieve229.endpointLogDifference
#print axioms Sieve229.jointLogError
