import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Finite calculations for R1–17. This file has no model of the RG history. -/
noncomputable section
namespace RGDraw232
open Finset
variable {ι κ : Type*}

theorem massBound (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x - y ≤ x * (Real.log x - Real.log y) := by
  have g := mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos (div_pos hy hx)) hx.le
  rw [Real.log_div hy.ne' hx.ne', mul_sub, mul_sub, mul_div_cancel₀ _ hx.ne', mul_one] at g
  linarith

theorem klNonneg (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∀ i ∈ s, 0 < q i)
    (hm : ∑ i ∈ s, p i = ∑ i ∈ s, q i) :
    0 ≤ ∑ i ∈ s, p i * (Real.log (p i) - Real.log (q i)) := by
  have g := sum_le_sum (s := s) fun i hi => massBound _ _ (hp i hi) (hq i hi)
  rwa [sum_sub_distrib, hm, sub_self] at g

theorem responseTerm (c p q w z x : ℝ)
    (hw : c * Real.log w = (1+c)*Real.log p - Real.log q - c*Real.log z) :
    x*(Real.log x - Real.log q) - (1+c)*(x*(Real.log x - Real.log p)) =
    x*(c*Real.log z)-c*(x*(Real.log x - Real.log w)) := by
  linear_combination -x * hw

theorem responseGap (s : Finset ι) (c z : ℝ) (p q w v : ι → ℝ)
    (hw : ∀ i ∈ s, c * Real.log (w i) = (1+c)*Real.log (p i) - Real.log (q i)
      - c*Real.log z) (hv : ∑ i ∈ s, v i = 1) :
    (∑ i ∈ s, v i*(Real.log (v i) - Real.log (q i))) -
    (1+c)*(∑ i ∈ s, v i*(Real.log (v i) - Real.log (p i))) =
    c*Real.log z - c*(∑ i ∈ s, v i*(Real.log (v i) - Real.log (w i))) := by
  have g := sum_congr (s₁ := s) (s₂ := s) rfl fun i hi => responseTerm _ _ _ _ _ (v i) (hw i hi)
  rwa [sum_sub_distrib, sum_sub_distrib, ← sum_mul, ← mul_sum, ← mul_sum, hv, one_mul] at g

theorem rowAverage (s : Finset ι) (q : ι → ℝ) (m : ℝ)
    (hq : ∀ i ∈ s, 0 < q i) (hm : 0 < m)
    (he : ∑ i ∈ s, q i = s.card * m) :
    ∑ i ∈ s, Real.log (q i) ≤ s.card * Real.log m := by
  have a := sum_le_sum (s := s) fun i hi => massBound m (q i) hm (hq i hi)
  rw [sum_sub_distrib, ← mul_sum, sum_sub_distrib, sum_const, sum_const, nsmul_eq_mul,
    nsmul_eq_mul, he, sub_self] at a
  exact sub_nonneg.mp (nonneg_of_mul_nonneg_right a hm)

def phi (x : ℝ) : ℝ := x * Real.log x - x

theorem incrementLower (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (y-x)*Real.log x ≤ phi y - phi x := by
  unfold phi
  linarith [massBound y x hy hx]

theorem incrementUpper (x y : ℝ) (hx : 0 < x) (hg : x ≤ y) (hu : y-x ≤ 1) :
    phi y - phi x ≤ (y-x)*Real.log x + (Real.log y - Real.log x) := by
  have h := mul_le_mul_of_nonneg_right hu (sub_nonneg.mpr (Real.log_le_log hx hg))
  unfold phi
  linarith [massBound x y hx (hx.trans_le hg)]

theorem telescope (x : ℕ → ℝ) (n : ℕ) :
    ∑ i ∈ range n, (x (i+1) - x i) = x n - x 0 := by
  induction n with
  | zero => simp
  | succ n ih => rw [sum_range_succ, ih]; ring

theorem countPath (x : ℕ → ℝ) (n : ℕ)
    (hx : ∀ i, 0 < x i) (ha : ∀ i, x i ≤ x (i+1)) (hb : ∀ i, x (i+1) - x i ≤ 1) :
    phi (x n) - phi (x 0) - (Real.log (x n) - Real.log (x 0)) ≤
    ∑ i ∈ range n, (x (i+1) - x i)*Real.log (x i) := by
  have g := sum_le_sum (s := range n) fun i _ =>
    incrementUpper _ _ (hx i) (ha i) (hb i)
  rw [sum_add_distrib, telescope (fun i => phi (x i)), telescope (fun i => Real.log (x i))] at g
  linarith

theorem sumPath (x : ℕ → ℝ) (n : ℕ) (hx : ∀ i, 0 < x i) :
    (∑ i ∈ range n, (x (i+1) - x i)*Real.log (x i)) ≤ phi (x n) - phi (x 0) := by
  have g := sum_le_sum (s := range n) fun i _ => incrementLower _ _ (hx i) (hx (i+1))
  rwa [telescope (fun i => phi (x i))] at g

theorem rowLossStep (s : Finset ι) (c y : ι → ℝ) (mass : ℝ)
    (hc : ∀ j ∈ s, 0 < c j) (hm : 0 < mass) :
    (∑ j ∈ s, -y j * Real.log (c j / mass)) =
      (∑ j ∈ s, y j) * Real.log mass - ∑ j ∈ s, y j * Real.log (c j) := by
  rw [sum_mul, ← sum_sub_distrib]
  apply sum_congr rfl
  intro i hi
  rw [Real.log_div (hc i hi).ne' hm.ne']
  ring

theorem rowHead (s d : ℝ) (hs : 0 ≤ s) (hd : 1 ≤ d) :
    phi (d+s) - phi d - s*Real.log s + s ≤ d*(1+Real.log (d+s)) := by
  have hp : 0 < d := by linarith
  have h := mul_nonneg hp.le (Real.log_nonneg hd)
  unfold phi
  rcases hs.eq_or_lt with e|he
  · rw [← e, add_zero]
    linarith
  · linarith [massBound s (d+s) he (by positivity)]

theorem rowTail (s : ℝ) (hs : 0 ≤ s) :
    s*Real.log s - s ≤ phi (1+s) - phi 1 := by
  unfold phi
  rw [Real.log_one]
  rcases hs.eq_or_lt with e|he
  · rw [← e]
    simp
  · have g := Real.log_le_log he (show s ≤ 1+s by linarith)
    linarith [mul_le_mul_of_nonneg_left g hs, Real.log_nonneg (show 1 ≤ 1+s by linarith)]

theorem gameBound (s : Finset ι) (w f g : ι → ℝ) (actual a d c : ℝ)
    (ht : ∑ i ∈ s, w i = 1)
    (hmax : actual ≤ ∑ i ∈ s, w i*(f i+1))
    (hreg : ∑ i ∈ s, w i*f i ≤ 1 + ∑ i ∈ s, w i*g i)
    (hcomp : ∑ i ∈ s, w i*g i ≤ a*(1+d) - (1+c)*d)
    (hd : 0 ≤ d) (hc : a ≤ c) : actual ≤ a+2 := by
  have hadd : (∑ i ∈ s, w i*(f i+1)) = (∑ i ∈ s, w i*f i)+1 := by
    simp_rw [mul_add, mul_one, sum_add_distrib, ht]
  rw [hadd] at hmax
  nlinarith [mul_le_mul_of_nonneg_right hc hd]

theorem arcRatio (p d : ℝ) (hp : 0 < p) :
    (p*d)/(p/2) = 2*d := by field_simp

theorem oldVolume (r a v t : ℝ) (hr : 0 < r) (ha : 0 < a) (ht : 0 < t) :
    (r*v/t^4) / ((8*r/a)/2) = a*v/(4*t^4) := by field_simp; ring

theorem stepVolume (a v t : ℝ) (ht : 0 < t) (hv : 0 ≤ v) (h : t ≤ a) :
    v/t^3 ≤ a*v/t^4 := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right h hv]

theorem clockCost (b m d x : ℝ) (hb : 0 ≤ b) (hm : 0 < m) (hd : 0 < d)
    (h : x*m ≤ d) : x*(b/d) ≤ b/m := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_left h hb]

theorem heatAbsorb (h a t : ℝ) (hh : 0 ≤ h) (ht : t ≤ 1/4) (h₀ : h ≤ a + t*h) :
    h ≤ 4*a/3 := by nlinarith

theorem endpointCost (s : Finset ι) (x q : ι → ℝ) (z b d : ℝ)
    (h₁ : (∑ i ∈ s, x i)-z ≤ b) (h₂ : z ≤ (∑ i ∈ s, q i)+d) :
    (∑ i ∈ s, (x i-q i)) ≤ b+d := by rw [sum_sub_distrib]; linarith

theorem tailProjection (s : Finset ι) (e h : ι → ℝ) (t : ℝ)
    (a : ∀ i ∈ s, e i ≤ h i) (b : ∑ i ∈ s, h i ≤ t) :
    ∑ i ∈ s, e i ≤ t := (sum_le_sum a).trans b

theorem lifting (a d f e c : ℝ) (hc : 0 ≤ c)
    (hf : a ≤ (1+c)*f+e) (hd : f+d ≤ e) (ht : 0 ≤ d) :
    a+d ≤ (1+c)*e+e := by nlinarith

theorem marginalSplit (s : Finset ι) (p : ι → ℝ) (b q : ℝ) :
    (∑ i ∈ s, p i*q/b) = (∑ i ∈ s, p i)*q/b := by
  simp_rw [div_eq_mul_inv, ← sum_mul]

theorem densityOfGrid (s : Finset ι) (w : ι → ℝ) (d : ℝ)
    (hd : 0 < d) (h : 0 < ∑ i ∈ s, w i) :
    ∑ i ∈ s, (d*w i/(∑ j ∈ s, w j))/d = 1 := by
  simp_rw [div_eq_mul_inv, ← sum_mul, ← mul_sum]
  field_simp

theorem gridVolume (k p q d h : ℝ) (hq : 0 < q) (hd : 0 < d) (hh : 0 < h) :
    (p*(k/h))/(q/(d*h)) = p*d*k/q := by field_simp

theorem conditionWeight (p q qC : ℝ) (hq : 0 < q) (hc : 0 < qC) :
    q/qC * (p*qC/q) = p := by field_simp

theorem conditionMean (s : Finset ι) (p q : ι → ℝ) (qC : ℝ)
    (hq : ∀ i ∈ s, 0 < q i) (hc : 0 < qC) :
    ∑ i ∈ s, q i/qC*(p i*qC/q i) = ∑ i ∈ s, p i :=
  sum_congr rfl fun i hi => conditionWeight _ _ _ (hq i hi) hc

theorem slant (r k : ℝ) :
    8*r*r*k*k = 8*r^2*k^2 := by ring

theorem eventTail (b l m d : ℝ) (hl : 0 < l) (hd : 0 ≤ d)
    (h : m + d ≤ l*(b+d)) : m/l-b ≤ d := by
  rw [sub_le_iff_le_add, div_le_iff₀ hl]
  nlinarith

theorem clipPoint (p q t : ℝ) (hq : 0 < q) (ht : 0 < t) :
    t*(q*min 1 (p/q/t)) = min (t*q) p := by
  rw [← mul_assoc, mul_min_of_nonneg _ _ (mul_pos ht hq).le, mul_one]
  field_simp

theorem capMass (s : Finset ι) (p q : ι → ℝ) (t : ℝ) :
    ∑ i ∈ s, min (t*q i) (p i) ≤ ∑ i ∈ s, p i :=
  sum_le_sum fun _ _ => min_le_right _ _

theorem gate (z a b u : ℝ) (hu : 0 < u) (h : u/4 ≤ b)
    (he : b ≤ (1+z/10)*a + z*u) (hz : z ≤ 1/200) (ha : 0 ≤ a) :
    u/5 ≤ a := by nlinarith

theorem chooseCandidate (k a b e : ℝ)
    (hb : k ≤ b+6*e) (hbest : k ≥ a)
    (hgood : 1-e ≤ a+6*e) : 1-13*e ≤ b := by linarith


theorem pathSumLoss (s : Finset ι) (x : ι → ℕ → ℝ) (r : ℕ → ℝ) (n : ℕ)
    (hx : ∀ j i, 0 < x j i) (ha : ∀ j i, x j i ≤ x j (i+1))
    (hb : ∀ j i, x j (i+1) - x j i ≤ 1) (hr : ∀ i, 0 < r i)
    (he : ∀ i, ∑ j ∈ s, x j i = r i) :
    ∑ i ∈ range n, ∑ j ∈ s, -(x j (i+1) - x j i) * Real.log (x j i / r i)
    ≤ phi (r n) - phi (r 0) -
      ∑ j ∈ s, (phi (x j n) - phi (x j 0) - (Real.log (x j n) - Real.log (x j 0))) := by
  have h : ∀ i, (∑ j ∈ s, -(x j (i+1) - x j i) * Real.log (x j i / r i)) =
      (r (i+1)-r i)*Real.log (r i) - ∑ j ∈ s, (x j (i+1)-x j i)*Real.log (x j i) := by
    intro i
    rw [rowLossStep s (fun j => x j i) (fun j => x j (i+1) - x j i) (r i)
      (fun j _ => hx j i) (hr i), sum_sub_distrib, he, he]
  simp_rw [h]
  rw [sum_sub_distrib]
  apply sub_le_sub (sumPath _ _ hr)
  rw [sum_comm]
  exact sum_le_sum fun j _ => countPath _ _ (hx j) (ha j) (hb j)

theorem rowBound (s : Finset ι) (u : ι → ℝ) (t m d : ℝ)
    (hu : ∀ j ∈ s, 0 ≤ u j) (hU : ∀ j ∈ s, u j ≤ t)
    (hd : d = s.card) (hdp : 1 ≤ d) (hm : ∑ j ∈ s, u j = m) (ht : m ≤ t) :
    phi (d+m) - phi d -
      (∑ j ∈ s, (phi (1+u j) - phi 1 - (Real.log (1+u j) - Real.log 1))) -
      (m*Real.log m - ∑ j ∈ s, u j * Real.log (u j))
      ≤ d*(1+2*Real.log (d+t)) := by
  have hm0 : 0 ≤ m := hm ▸ sum_nonneg hu
  have hhead := rowHead _ _ hm0 hdp
  have hh := Real.log_le_log (show 0 < d+m by linarith) (show d+m ≤ d+t by linarith)
  have htail : ∀ j ∈ s, u j*Real.log (u j) - u j - Real.log (d+t) ≤
      phi (1+u j) - phi 1 - (Real.log (1+u j) - Real.log 1) := by
    intro j hj
    have hp : 0 < 1+u j := by linarith [hu j hj]
    have g := Real.log_le_log hp (show 1+u j ≤ d+t by linarith [hU j hj])
    rw [Real.log_one]
    linarith [rowTail _ (hu j hj)]
  have h := sum_le_sum htail
  rw [sum_sub_distrib, sum_sub_distrib, sum_const, nsmul_eq_mul, ← hd, hm] at h
  nlinarith [mul_le_mul_of_nonneg_left hh (show 0 ≤ d by linarith)]

theorem formProduct (s : Finset ι) (w : ι → ℝ) (a b : ℝ)
    (h : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, a*b*w i) = a*b := by rw [← mul_sum, h, mul_one]

theorem ancestorLaw (s : Finset ι) (joint mass : ι → ℝ) (b : ℝ)
    (hb : 0 < b) (hm : ∀ z ∈ s, 0 < mass z) :
    (∑ z ∈ s, (mass z/b)*(joint z/mass z)) = (∑ z ∈ s, joint z)/b := by
  rw [div_eq_mul_inv (∑ z ∈ s, joint z), sum_mul]
  apply sum_congr rfl
  intro i hi
  have hh := hm i hi
  field_simp

theorem twoFaces (s : Finset ι) (t : Finset κ) (p : ι → ℝ) (q : κ → ℝ) :
    ∑ i ∈ s, ∑ j ∈ t, p i*q j = (∑ i ∈ s, p i)*(∑ j ∈ t, q j) := by
  simp_rw [← mul_sum, ← sum_mul]

theorem fourClockCost (x : ℝ) :
    x^0*x*x^3 = x^4 ∧ x^1*x*x^2 = x^4 ∧ x^2*x*x^1 = x^4 ∧ x^3*x*x^0 = x^4 := by
  repeat' constructor
  all_goals ring

theorem kernelRead (x y g : ℝ)
    (hx : 3*y ≤ x) (hy : 0 ≤ y) (hg : 0 ≤ g) : g*y ≤ g*x-g*x/3 := by
  nlinarith [mul_le_mul_of_nonneg_left hx hg]

theorem shiftedGate (a t b u z : ℝ) (hz' : z ≤ 1/200)
    (ha : 0 ≤ a) (hu : 0 < u) (h : (1-z)*u ≤ 2*a) (he : (1-z/10)*a ≤ t)
    (hb : t-z*u ≤ b) : u/4 ≤ b := by
  nlinarith


end RGDraw232

#print axioms RGDraw232.massBound
#print axioms RGDraw232.klNonneg
#print axioms RGDraw232.responseTerm
#print axioms RGDraw232.responseGap
#print axioms RGDraw232.rowAverage
#print axioms RGDraw232.incrementLower
#print axioms RGDraw232.incrementUpper
#print axioms RGDraw232.telescope
#print axioms RGDraw232.countPath
#print axioms RGDraw232.sumPath
#print axioms RGDraw232.rowLossStep
#print axioms RGDraw232.rowHead
#print axioms RGDraw232.rowTail
#print axioms RGDraw232.gameBound
#print axioms RGDraw232.arcRatio
#print axioms RGDraw232.oldVolume
#print axioms RGDraw232.stepVolume
#print axioms RGDraw232.clockCost
#print axioms RGDraw232.heatAbsorb
#print axioms RGDraw232.endpointCost
#print axioms RGDraw232.tailProjection
#print axioms RGDraw232.lifting
#print axioms RGDraw232.marginalSplit
#print axioms RGDraw232.densityOfGrid
#print axioms RGDraw232.gridVolume
#print axioms RGDraw232.conditionWeight
#print axioms RGDraw232.conditionMean
#print axioms RGDraw232.slant
#print axioms RGDraw232.eventTail
#print axioms RGDraw232.clipPoint
#print axioms RGDraw232.capMass
#print axioms RGDraw232.gate
#print axioms RGDraw232.chooseCandidate
#print axioms RGDraw232.pathSumLoss
#print axioms RGDraw232.rowBound
#print axioms RGDraw232.formProduct
#print axioms RGDraw232.ancestorLaw
#print axioms RGDraw232.twoFaces
#print axioms RGDraw232.fourClockCost
#print axioms RGDraw232.kernelRead
#print axioms RGDraw232.shiftedGate
