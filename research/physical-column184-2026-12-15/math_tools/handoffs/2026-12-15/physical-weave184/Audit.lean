import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite algebra in the conditional likelihood, interaction and rank arguments.
   The Wilson estimates, disintegrations and asymptotics are in README.md. -/
noncomputable section
namespace Weave184
open Finset

theorem clearance (q δ g : ℝ) (hδ : δ ≤ 1/256) (hq : |q| ≤ 1/256)
    (hg : g ≤ 1/256) : 1/256 ≤ 1/64-δ-(|q|+g) := by linarith

theorem trainRoom : (17:ℝ)/32+1/4+1/8 < 1 := by norm_num

theorem slantSpan (e r x : ℝ) (he : e = 17/32) (hr : r = 1/64)
    (hx : x = e-r) : x-r = 1/2 ∧ 1-e+2*(r-1/256) < 1/2 := by
  constructor <;> linarith

theorem liftTV (a b c : ℝ) : (a-c)^2 ≤ 2*(a-b)^2+2*(b-c)^2 := by
  nlinarith [sq_nonneg (a+c-2*b)]

theorem productTV (a b x y : ℝ) : a*x-b*y = a*(x-y)+(a-b)*y := by ring

theorem affinityExchange (a b x y : ℝ) :
    a*x+b*y-a*y-b*x = (a-b)*(x-y) := by ring

theorem ratioCancellation (a b c d : ℝ) (ha : a ≠ 0)
    (hc : c ≠ 0) (hd : d ≠ 0) : (a/b)*(c/a)/(c/d) = d/b := by
  field_simp

theorem posteriorCost (p q t : ℝ) (hp : 0 ≤ p) (hq : 0 < q) (h : t < q/p)
    : p*t ≤ q := by
  by_cases h0 : p = 0
  · simpa [h0] using hq.le
  · exact (mul_comm p t).le.trans ((lt_div_iff₀ (lt_of_le_of_ne hp (Ne.symm h0))).mp h).le

theorem reciprocalMass {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, p i ≠ 0) :
    ∑ i ∈ s, p i * (q i / p i) = ∑ i ∈ s, q i := by
  exact sum_congr rfl fun i hi => mul_div_cancel₀ (q i) (hp i hi)

theorem tailThreshold (a b k D : ℝ) (ha : 0 < a) (hb : 0 < b)
    (h : k*D = a*b) (hc : k ≤ 1) (hk : 0 < k) : a*b ≤ D := by
  have hd : 0 < D := pos_of_mul_pos_right (h.symm ▸ mul_pos ha hb) hk.le
  exact h.ge.trans (mul_le_of_le_one_left hd.le hc)

theorem nestedScore (a b c x y z : ℝ)
    (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (hz : z ≠ 0) :
    (a*x/(b*c))*(y*c/(z*a)) = y*x/(b*z) := by field_simp

theorem conditionalBayes (xy x y p q a b w : ℝ)
    (hx : x ≠ 0) (hy : y ≠ 0) (hp : p ≠ 0)
    (hq : q ≠ 0) (ha : a ≠ 0) (hb : b ≠ 0) (hw : w ≠ 0) :
    (xy*w/(p*q))/((x*a/(p*q))*(y*b/(p*q))) * (a*b/(w*q)) =
        xy*p/(x*y) := by field_simp

theorem telescope (a b c r : ℝ) (hc : c ≠ 0) (hr : r ≠ 0) :
    (a*r/c)*(b*c/r) = a*b := by field_simp

theorem labelWitness (j k y u : ℝ) (hj : j ≠ 0) (hk : k ≠ 0)
    (hy : y ≠ 0) :
    (j/y)*(u/(j*k)) = u/(y*k) := by field_simp

theorem diagonalCost (u y k m c t b : ℝ)
    (hk : 0 ≤ k) (hb : 0 ≤ b) (hm : 0 ≤ m) (hc : 0 ≤ c)
    (ht : 0 ≤ t) (h₁ : u ≤ m*y*k) (h₂ : y ≤ t*c)
    (h₃ : k*b ≤ 1) : u*b ≤ m*t*c := by
  calc
    u*b ≤ m*y*k*b := mul_le_mul_of_nonneg_right h₁ hb
    _ ≤ m*(t*c)*k*b := by gcongr
    _ = (m*t*c)*(k*b) := by ring
    _ ≤ m*t*c := mul_le_of_le_one_right (by positivity) h₃

theorem posterToRank (d m b c u : ℝ) (hd : 0 ≤ d) (hb : 0 ≤ b)
    (hc : 0 < c) (h₁ : c ≤ d*u) (h₂ : u*b ≤ m*c) : b ≤ d*m := by
  apply le_of_mul_le_mul_right _ hc
  calc
    b*c ≤ b*(d*u) := mul_le_mul_of_nonneg_left h₁ hb
    _ = d*(u*b) := by ring
    _ ≤ d*(m*c) := mul_le_mul_of_nonneg_left h₂ hd
    _ = d*m*c := by ring

theorem chainProduct (r r' m n : ℝ) (hr : 0 < r)
    (h : r'*m = r*n) : r'/r = n/m ∨ m = 0 := by
  by_cases hm : m = 0
  · exact Or.inr hm
  · exact Or.inl ((div_eq_div_iff hr.ne' hm).mpr (h.trans (mul_comm _ _)))

theorem punctureLower (m r n u v x : ℝ) (hm : 0 ≤ m)
    (h₁ : x ≤ m*r) (h₂ : r ≤ u*n*v) : x ≤ (m*n)*(u*v) := by
  calc
    x ≤ m*r := h₁
    _ ≤ m*(u*n*v) := mul_le_mul_of_nonneg_left h₂ hm
    _ = (m*n)*(u*v) := by ring

theorem truncation (x y z : ℝ) (hz : 0 ≤ z) (h : z ≤ x+y) :
    z ≤ min z (max 0 x) + min z (max 0 y) := by
  rcases le_total z (max 0 x) with hx|hx
  · rw [min_eq_left hx]
    exact le_add_of_nonneg_right (le_min hz (le_max_left _ _))
  rcases le_total z (max 0 y) with hy|hy
  · rw [min_eq_left hy]
    exact le_add_of_nonneg_left (le_min hz (le_max_left _ _))
  rw [min_eq_right hx, min_eq_right hy]
  exact h.trans (add_le_add (le_max_right _ _) (le_max_right _ _))

theorem finiteList {ι : Type*} (s : Finset ι) (p : ι → ℝ) (t : ℝ)
    (h : ∀ i ∈ s, p i ≤ t) : ∑ i ∈ s, p i ≤ s.card*t := by
  simpa using sum_le_sum (s := s) h

theorem singularBudget (a b c d γ : ℝ) (hg : γ ≤ 1)
    (ha : a^2+c^2 = 1) (hb : b^2+d^2 = 1) :
    a*b+(1-γ)*(c*d) ≤ 1-γ*(1-(a^2+b^2)/2) := by
  nlinarith [sq_nonneg (a-b), mul_nonneg (sub_nonneg.mpr hg) (sq_nonneg (c-d)),
    congrArg (fun x : ℝ => γ*x) ha, congrArg (fun x : ℝ => γ*x) hb]

theorem missedMass (w d γ : ℝ) (hg : 0 < γ)
    (h : 1-d ≤ 1-γ*(1-w)) : 1-w ≤ d/γ := by
  rw [le_div_iff₀ hg]
  linarith

theorem areaLower (a d m : ℝ) (h : 1 ≤ d*a) (h' : a ≤ m)
    (hd : 0 ≤ d) : 1 ≤ d*m := h.trans (mul_le_mul_of_nonneg_left h' hd)

theorem areaProduct (d m v b : ℝ) (hm : 0 ≤ m)
    (hb : 0 ≤ b) (h₁ : b*v ≤ d) (h₂ : b ≤ m*v) :
    b^2 ≤ m*d := by
  calc
    b^2 = b*b := by ring
    _ ≤ b*(m*v) := mul_le_mul_of_nonneg_left h₂ hb
    _ = m*(b*v) := by ring
    _ ≤ m*d := mul_le_mul_of_nonneg_left h₁ hm

theorem maskRow {ι : Type*} (s : Finset ι) (p d z : ι → ℝ) (m : ℝ)
    (hp : ∑ i ∈ s, p i ^ 2 ≤ 1) (hd : ∑ i ∈ s, d i ^ 2 ≤ m)
    (hz : ∀ i ∈ s, z i = p i*d i) : (∑ i ∈ s, z i)^2 ≤ m := by
  rw [sum_congr (s₂ := s) rfl hz]
  refine (sum_mul_sq_le_sq_mul_sq s p d).trans ?_
  have hd' : 0 ≤ ∑ i ∈ s, d i ^ 2 := sum_nonneg fun i _ => sq_nonneg _
  exact (mul_le_of_le_one_left hd' hp).trans hd

theorem energyFloor (r t c s : ℝ)
    (h₁ : 1/2 ≤ t+s) (h₂ : t ≤ 1/4) (h₃ : s^2 ≤ r*c) :
    1/16 ≤ r*c := by nlinarith

theorem rootCount {ι : Type*} (s : Finset ι) (σ : ι → ℝ) (a : ℝ)
    (ha : 0 ≤ a) (hs : ∀ i ∈ s, σ i ≤ 1) :
    ∑ i ∈ s, (max 0 (σ i-a))^2 ≤ (s.card : ℝ) := by
  have h := sum_le_sum (s := s) (g := fun _ => (1:ℝ)) fun i hi => by
    have hh : max 0 (σ i-a) ≤ 1 := max_le (by norm_num) (by linarith [hs i hi])
    exact show (max 0 (σ i-a))^2 ≤ (1:ℝ) from by
      nlinarith [le_max_left (0:ℝ) (σ i-a)]
  simpa using h

theorem hashCollision {G : Type*} [AddCommGroup G] (a b u v : G) :
    a+u = b+v ↔ a-b = v-u := by
  rw [sub_eq_sub_iff_add_eq_add]
  simp [add_comm]

theorem hashVariance (p q r : ℝ) :
    (p+q)^2/r + (1-1/r)*(p^2+q^2) = p^2+q^2+2*p*q/r := by ring

theorem smallAtom (p z : ℝ) (hp : 0 ≤ p) (h : p ≤ z) : p^2 ≤ p*z := by
  rw [sq]
  exact mul_le_mul_of_nonneg_left h hp

theorem jointGuess (p q z t : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hz : 0 ≤ z) (ht : t^2 = z) : 2*min z (p*q) ≤ t*(p+q) ∨ t < 0 := by
  rcases lt_or_ge t 0 with h|h
  · exact Or.inr h
  apply Or.inl
  have hh : (min z (p*q))^2 ≤ z*(p*q) := by
    rw [sq]
    exact mul_le_mul (min_le_left _ _) (min_le_right _ _) (le_min hz (by positivity)) hz
  nlinarith [mul_nonneg (sq_nonneg t) (sq_nonneg (p-q)),
    congrArg (fun w : ℝ => w*(p*q)) ht, mul_nonneg h (add_nonneg hp hq)]


theorem jointGuessSum {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 ≤ q i)
    (hs : ∑ i ∈ s, p i = 1) (hs' : ∑ i ∈ s, q i = 1)
    (z t : ℝ) (hz : 0 ≤ z) (ht : t^2 = z) (h : 0 ≤ t) :
    ∑ i ∈ s, min z (p i * q i) ≤ t := by
  have hh := sum_le_sum (s := s) fun i hi =>
    (jointGuess _ _ _ _ (hp i hi) (hq i hi) hz ht).resolve_right (not_lt.mpr h)
  rw [← mul_sum, ← mul_sum, sum_add_distrib, hs, hs'] at hh
  linarith

theorem hashSmallSum {ι : Type*} (s : Finset ι) (p : ι → ℝ) (z : ℝ)
    (hz : 0 ≤ z) (hp : ∀ i ∈ s, 0 ≤ p i) (hu : ∀ i ∈ s, p i ≤ z)
    (hm : ∑ i ∈ s, p i ≤ 1) : ∑ i ∈ s, (p i)^2 ≤ z := by
  have hh := sum_le_sum (s := s) fun i hi => smallAtom _ _ (hp i hi) (hu i hi)
  rw [← sum_mul] at hh
  exact hh.trans (mul_le_of_le_one_left hz hm)

theorem colorPair {ι : Type*} (s : Finset ι) (p : ι → ℝ) (r : ℝ)
    [DecidableEq ι] :
    (∑ i ∈ s, ∑ j ∈ s, (p i*p j *
       (1/r + if i = j then 1-1/r else 0))) =
    (∑ i ∈ s, p i)^2/r + (∑ i ∈ s, (p i)^2)*(1-1/r) := by
  simp only [mul_add, Finset.sum_add_distrib, mul_ite, mul_zero]
  have h : ∀ i ∈ s, (∑ j ∈ s, if i = j then p i*p j*(1-1/r) else 0) =
      (p i)^2*(1-1/r) := by
    intro i hi
    simp [hi, sq]
  rw [sum_congr (s₁ := s) (s₂ := s) rfl h]
  simp only [← sum_mul, ← mul_sum]
  ring


theorem maxwellRatio (s : ℝ) (h : 0 < s) : 2*s/(3*s) = 2/3 := by field_simp

theorem conformalGap (z : ℝ) :
    (1+3*z)*(1+3*z^3)-(1+3*z^2)^2 = 3*z*(1-z)^2 := by ring

theorem ultravioletDouble (a b x y : ℝ) :
    (a+b)*(a*x^2+b*y^2)-(a*x+b*y)^2 = a*b*(x-y)^2 := by ring


theorem gridIntersections (a b c j : ℝ) :
    (a+(c+b)/2+j/2)-(a+(c-b)/2+j/2) = b ∧
    (a+(c+b)/2+j/2)+(a+(c-b)/2+j/2) = 2*a+c+j := by
  constructor <;> ring

theorem gridMargin (b c : ℝ)
    (hb : |b| ≤ 2/1024) (hc : |c| ≤ 2/1024) :
    |(c-b)/2| ≤ 2/1024 ∧ |(c+b)/2| ≤ 2/1024 := by
  rw [abs_le] at hb hc
  constructor <;> rw [abs_le] <;> constructor <;> linarith

theorem posteriorDiagonal (n u v s : ℝ) (hn : 0 ≤ n) (ht : s ≤ u)
    (hw : u*n ≤ v + (s/2)*n) : s*n/2 ≤ v := by
  nlinarith

theorem highProjection (m v e γ : ℝ) (hm : 0 ≤ m) (he : e+v = m)
    (h : (1-γ)^2*m ≤ v) : e ≤ 2*γ*m := by
  nlinarith [mul_nonneg (sq_nonneg γ) hm]

theorem retainedPair (a b c d : ℝ) (h : a = b ∨ c = d) :
    (a-b)^2 ≤ 2*(a-c)^2 + 2*(b-d)^2 := by
  rcases h with h|h
  · rw [h, sub_self]
    nlinarith [sq_nonneg (b-c), sq_nonneg (b-d)]
  · rw [h]
    nlinarith [sq_nonneg (a+b-2*d)]

theorem retainedEnergy {ι : Type*} (s : Finset ι) (w a b c d : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hk : ∀ i ∈ s, a i = b i ∨ c i = d i)
    (he : ∑ i ∈ s, w i*(a i-c i)^2 = ∑ i ∈ s, w i*(b i-d i)^2) :
    (∑ i ∈ s, w i*(a i-b i)^2)/2 ≤ 2*∑ i ∈ s, w i*(a i-c i)^2 := by
  have hh := sum_le_sum (s := s) fun i hi => mul_le_mul_of_nonneg_left
    (retainedPair (a i) (b i) (c i) (d i) (hk i hi)) (hw i hi)
  have distr (x y z : ℝ) : x*(2*y+2*z) = 2*(x*y)+2*(x*z) := by ring
  simp only [distr, Finset.sum_add_distrib, ← mul_sum] at hh
  linarith

theorem propagateAgreement {G : Type*} (a b c d : G) (h : a = b ∨ c = d)
    (h₀ : a = c) (h₁ : b = d) : a = b := by
  exact h.elim id fun e => h₀.trans (e.trans h₁.symm)

theorem collisionBound {ι : Type*} (s : Finset ι) (b : ι → ℝ)
    (hs : ∑ i ∈ s, b i = 1) (hp : ∀ i ∈ s, 0 ≤ b i) (z : ℝ)
    (hz : 0 ≤ z) (hb : ∀ i ∈ s, b i ≤ z) :
    ∑ i ∈ s, b i ^ 2 ≤ z :=
  hashSmallSum s b z hz hp hb hs.le

end Weave184
#print axioms Weave184.clearance
#print axioms Weave184.trainRoom
#print axioms Weave184.slantSpan
#print axioms Weave184.liftTV
#print axioms Weave184.productTV
#print axioms Weave184.affinityExchange
#print axioms Weave184.ratioCancellation
#print axioms Weave184.posteriorCost
#print axioms Weave184.reciprocalMass
#print axioms Weave184.tailThreshold
#print axioms Weave184.nestedScore
#print axioms Weave184.conditionalBayes
#print axioms Weave184.telescope
#print axioms Weave184.labelWitness
#print axioms Weave184.diagonalCost
#print axioms Weave184.posterToRank
#print axioms Weave184.chainProduct
#print axioms Weave184.punctureLower
#print axioms Weave184.truncation
#print axioms Weave184.finiteList
#print axioms Weave184.singularBudget
#print axioms Weave184.missedMass
#print axioms Weave184.areaLower
#print axioms Weave184.areaProduct
#print axioms Weave184.maskRow
#print axioms Weave184.energyFloor
#print axioms Weave184.rootCount
#print axioms Weave184.hashCollision
#print axioms Weave184.hashVariance
#print axioms Weave184.smallAtom
#print axioms Weave184.jointGuess
#print axioms Weave184.jointGuessSum
#print axioms Weave184.hashSmallSum
#print axioms Weave184.colorPair
#print axioms Weave184.maxwellRatio
#print axioms Weave184.conformalGap
#print axioms Weave184.ultravioletDouble
#print axioms Weave184.gridIntersections
#print axioms Weave184.gridMargin
#print axioms Weave184.posteriorDiagonal
#print axioms Weave184.highProjection
#print axioms Weave184.retainedPair
#print axioms Weave184.retainedEnergy
#print axioms Weave184.propagateAgreement
#print axioms Weave184.collisionBound
