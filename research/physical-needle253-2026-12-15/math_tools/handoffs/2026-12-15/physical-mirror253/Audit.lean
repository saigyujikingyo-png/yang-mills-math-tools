import Mathlib.Analysis.MeanInequalities
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite identities only. The conditional laws and physical limits are in README.md. -/
noncomputable section
namespace Mirror253
open Finset

theorem twoVotes (n : ℕ) (p q : Fin n → ℝ) (cap : ℝ)
    (hq : ∀ i, 0 ≤ q i) (hs : ∑ i, q i = 1)
    (hc : ∀ i, p i ≤ cap) :
    1 - cap ≤ 1 - ∑ i, p i * q i := by
  have h := Finset.sum_le_sum (s := univ) (fun i _ =>
    mul_le_mul_of_nonneg_right (hc i) (hq i))
  rw [← Finset.mul_sum, hs, mul_one] at h
  linarith

theorem conditionedGram (n : ℕ) (p f : Fin n → ℝ) :
    ∑ i, ∑ j, (p i*f i)*(p j*f j) = (∑ i, p i*f i)^2 := by
  rw [sq, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.mul_sum]

theorem replicateGram (n m : ℕ) (w : Fin n → ℝ) (hw : ∀ i, 0 ≤ w i)
    (p f : Fin n → Fin m → ℝ) :
    0 ≤ ∑ i, w i * (∑ j, ∑ l, (p i j*f i j)*(p i l*f i l)) := by
  apply Finset.sum_nonneg
  intro i _
  rw [conditionedGram]
  exact mul_nonneg (hw i) (sq_nonneg _)

theorem oppositeDisagreement (p : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 1) :
    min p (1-p) ≤ 2*p*(1-p) := by
  rcases le_total p (1-p) with h|h
  · rw [min_eq_left h]
    nlinarith [mul_nonneg hp (sub_nonneg.mpr h)]
  · rw [min_eq_right h]
    nlinarith [mul_nonneg (sub_nonneg.mpr hp') (sub_nonneg.mpr h)]

theorem exchange (u v a b c d : ℝ)
    (hu : 0 < u) (hv : 0 < v) (ha : 0 < a) (hb : 0 < b) :
    (u*v*c*d)/(u*v*a*b) = (c*d)/(a*b) := by
  field_simp

theorem swapFailure (r t p e : ℝ) (hr : 0 ≤ r)
    (h : r*t ≤ e) (hk : p ≤ t) : r*p ≤ e :=
  (mul_le_mul_of_nonneg_left hk hr).trans h

theorem matchCount (n : ℕ) :
    2*(n : ℝ) ≤ 2+(n : ℝ)*((n : ℝ)-1) := by
  by_cases h : n ≤ 1
  · have hx : n = 0 ∨ n = 1 := by omega
    rcases hx with hx|hx <;> norm_num [hx]
  · have h2 : (2 : ℝ) ≤ (n : ℝ) := by exact_mod_cast (show 2 ≤ n by omega)
    nlinarith

theorem truncatedPoint (s t b : ℝ) (hs : 0 ≤ s) (ht : 0 ≤ t) (hb : 0 < b) :
    min s b * min t b / b ≤ min s t := by
  rw [div_le_iff₀ hb]
  rcases le_total s t with h|h
  · rw [min_eq_left h]
    exact mul_le_mul (min_le_left s b) (min_le_right t b)
      (le_min ht hb.le) hs
  · rw [min_eq_right h, mul_comm t b]
    exact mul_le_mul (min_le_right s b) (min_le_left t b)
      (le_min ht hb.le) hb.le

theorem minimumSquare (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    min x y ^ 2 ≤ x*y := by
  rw [sq]
  exact mul_le_mul (min_le_left x y) (min_le_right x y) (le_min hx hy) hx

theorem weightedOverlap (n : ℕ) (m b r s : Fin n → ℝ)
    (hm : ∑ i, (m i)^2 = 1)
    (h : ∀ i, (b i)^2 ≤ r i * s i) :
    (∑ i, m i * b i)^2 ≤ ∑ i, r i * s i := by
  have ht := sum_mul_sq_le_sq_mul_sq univ m b
  rw [hm, one_mul] at ht
  exact ht.trans (Finset.sum_le_sum (fun i _ => h i))

theorem restoredMass (a b c d : ℝ) (hc : c ≤ a) (hd : d ≤ b) :
    min a b ≤ min c d + (a-c) + (b-d) := by
  rcases le_total c d with h|h
  · rw [min_eq_left h]
    linarith [min_le_left a b]
  · rw [min_eq_right h]
    linarith [min_le_right a b]

theorem meanOverlaps (n : ℕ) (x y : Fin n → ℝ) (H : ℝ)
    (h : ∀ i, (x i)^2 ≤ H * y i) :
    (∑ i, x i)^2 ≤ (n : ℝ) * (H * ∑ i, y i) := by
  have ht := sum_mul_sq_le_sq_mul_sq univ (fun _ : Fin n => (1 : ℝ)) x
  simp only [one_mul, one_pow, sum_const, card_univ, Fintype.card_fin,
    nsmul_eq_mul, mul_one] at ht
  refine ht.trans (mul_le_mul_of_nonneg_left ?_ (Nat.cast_nonneg _))
  rw [Finset.mul_sum]
  exact Finset.sum_le_sum (fun i _ => h i)

theorem anchorBudget (n a q : ℝ) (hn : 0 < n)
    (h : a ≤ 1 + n*(n-1)*q) :
    a/n ≤ 1/n+(n-1)*q := by
  rw [div_le_iff₀ hn, add_mul, div_mul_cancel₀ _ hn.ne']
  linarith

theorem collisionTail (t h v : ℝ) (he : 2*t ≤ 2*h + v) :
    t ≤ h+v/2 := by linarith

theorem reverseRelation (a b c d : ℝ) (h : a = b+c+d) :
    b = a-c-d := by linarith

theorem sharedChoice (a b u v : ℝ) (h : a=b+u) (g : a=b+v) :
    u = v := by linarith

theorem badShell (q p : ℝ) (hp : 0 < p) (hq : 0 ≤ q) :
    q - q*p/(p+1) = q/(p+1) ∧ 0 ≤ q/(p+1) := by
  constructor
  · field_simp
    ring
  · positivity

theorem schurSum (q p : ℝ) (hp : 1 ≤ p) (hq : 0 ≤ q) :
    q/(p*p)+2*q/p ≤ 3*q/p := by
  have ht : 0 < p := by linarith
  field_simp
  nlinarith

theorem goodMultiplicity (q n : ℝ) (hq : 0 < q) (hn : 0 < n) :
    (1/q)*(q*(1/n)) = 1/n := by field_simp

theorem plantedVariance (M : ℝ) (hM : 0 < M) :
    (9/M)^2 * (M/9+M*(M-1)/81) - 1 = 8/M := by
  field_simp
  ring

theorem twoTableMask (x y v : ℝ) :
    (y+v)-(x+v)=y-x := by ring

theorem orientation (x y s t : ℝ) :
    (x-y) = -(y-x) ∧ (-x)-(-y)=y-x ∧
    (y+s+t)-(x+s+t)=y-x := by constructor <;> [ring; constructor <;> ring]

theorem delayedPrefix (n m k : ℕ) (hm : m = k*k+2) (hn : n ≤ k*k) :
    n < m := by omega

theorem longShort (k j x y : ℕ) (h : 2*k+1-j ≤ x)
    (g : j ≤ y) : 2*k < x+y := by omega

theorem privateGap (k j x y : ℕ) (h : 2*k+1-j ≤ x)
    (g : x+y ≤ 2*k) : y < j := by omega

theorem findPrefix (k x y : ℕ) (hk : 1 ≤ k) (h : y ≤ x)
    (hy : 1 ≤ y) (hz : 2*k < x+y) :
    1 ≤ min y k ∧ min y k ≤ y ∧ 2*k+1-min y k ≤ x := by omega

theorem ordinaryTail (e b p err : ℝ) (h : b*e ≤ p+err)
    (d r t : ℝ) (hq : p ≤ 2*d+r*t) : b*e-err-r*t ≤ 2*d := by linarith

theorem missingMirror (z a : ℝ) (hz : 0 < z) (ha : a = -z) : a < 0 := by linarith

#print axioms ordinaryTail
#print axioms missingMirror
#print axioms twoVotes
#print axioms conditionedGram
#print axioms replicateGram
#print axioms oppositeDisagreement
#print axioms exchange
#print axioms swapFailure
#print axioms matchCount
#print axioms truncatedPoint
#print axioms minimumSquare
#print axioms weightedOverlap
#print axioms restoredMass
#print axioms meanOverlaps
#print axioms anchorBudget
#print axioms collisionTail
#print axioms reverseRelation
#print axioms sharedChoice
#print axioms badShell
#print axioms schurSum
#print axioms goodMultiplicity
#print axioms plantedVariance
#print axioms twoTableMask
#print axioms orientation
#print axioms delayedPrefix
#print axioms longShort
#print axioms privateGap
#print axioms findPrefix

end Mirror253
