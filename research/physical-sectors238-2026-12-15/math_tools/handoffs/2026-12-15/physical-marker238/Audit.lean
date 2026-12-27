import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite NMR inequalities. Operator limits and the lattice construction are in README.md. -/
noncomputable section
namespace Marker238
open Finset
variable {ι : Type*}

theorem markerMass (p z missed kept ε : ℝ) (hz : 0 < z)
    (h : missed + kept = 1) (h' : missed ≤ ε) (hk : kept ≤ z*p) :
    (1-ε)/z ≤ p := by
  apply (div_le_iff₀ hz).2
  nlinarith

theorem markerCut (p ρ φ z y ε : ℝ)
    (he : 0 < ε) (hz : 0 ≤ z) (hy : 0 < y)
    (h : ε * ρ ≤ φ) (h' : y*p ≤ z*ρ) :
    p ≤ z*φ/(ε*y) := by
  apply (le_div_iff₀ (by positivity : 0 < ε*y)).2
  have h₁ := mul_le_mul_of_nonneg_left h' he.le
  have h₂ := mul_le_mul_of_nonneg_left h hz
  nlinarith

theorem wrongColor (A : Finset ι) (p q : ι → ℝ) (z : ℝ)
    (h : ∀ i ∈ A, p i ≤ z * q i) :
    ∑ i ∈ A, p i ≤ z * ∑ i ∈ A, q i := by
  rw [mul_sum]
  exact sum_le_sum h

theorem twoEvents (x t u v : Prop) (h : u ∨ v) :
    (x ∧ t) → (x ∧ u) ∨ (t ∧ v) := by
  intro a
  rcases h with hu|hv
  · exact Or.inl ⟨a.1, hu⟩
  · exact Or.inr ⟨a.2, hv⟩

theorem emptyCrossing {α : Type*} (c u v : α) (h : u ≠ v)
    (hx ht : Prop) (x : hx → c = u) (t : ht → c = v) : ¬ (hx ∧ ht) := by
  rintro ⟨h₁, h₂⟩
  exact h ((x h₁).symm.trans (t h₂))

theorem negativeCovariance (x t z a b : ℝ) (ha : 0 ≤ a)
    (hx : a ≤ x) (ht : a ≤ t) (hz : z ≤ b) :
    z - x*t ≤ b - a^2 := by
  have := mul_le_mul hx ht ha (by linarith : 0 ≤ x)
  nlinarith

theorem finiteCovariance (p h d : ℝ) (hp : 0 < d) (hl : d ≤ p)
    (hu : h < d^2) : h - p^2 < 0 := by nlinarith

theorem unionMass (p h u : ℝ) (hu : u + h = p+p) : u = 2*p-h := by linarith

theorem conditionalCut (joint p norm ε v : ℝ)
    (h : norm^2*p = joint) (hp : 0 < p) (hn : 0 ≤ norm)
    (hv : v ≤ norm + Real.sqrt ε) :
    v ≤ Real.sqrt (joint/p) + Real.sqrt ε := by
  rw [← h, mul_div_cancel_right₀ _ hp.ne', Real.sqrt_sq hn]
  exact hv

theorem bitKernel (a b e : ℝ) (he : 0 ≤ e) (he' : e ≤ 1) :
    0 ≤ a^2 + b^2 + 2*e*a*b := by
  have h₁ := mul_nonneg (by linarith : 0 ≤ 1-e) (sq_nonneg a)
  have h₂ := mul_nonneg (by linarith : 0 ≤ 1-e) (sq_nonneg b)
  have h₃ := mul_nonneg he (sq_nonneg (a+b))
  nlinarith

theorem diagonalCancel (d u z c : ℝ) (hd : d ≠ 0) (hc : c ≠ 0) :
    (d*u)^2*z/(d^2*c/16) = 16*u^2*z/c := by
  field_simp

theorem smallGap : 1 + (1/2 : ℝ)^4 = 17/16 ∧
    (17/16 : ℝ) + (1+1/2)^4 = 49/8 := by norm_num

theorem transferErrors :
    (2*3*(3/2 : ℝ)^2*(3/2)^4 + 14*(3/2)^4)/16 < 9 ∧
    (3*(3/2 : ℝ)^4 + 14*(3/2)^2) < 47 ∧
    (3/2 : ℝ)^6 < 12 := by norm_num

theorem vectorErrors :
    (2 : ℝ)*(2304/10^10)^2 < ((17/16-2304/10^10-1)*(6/10^6))^2 ∧
    (47/10^10 : ℝ)+12*(6/10^6+2304/10^10) < 1/1000 ∧
    (1/5+1/1000 : ℝ)^2 < 1/17 := by norm_num

theorem goodWall (u z c : ℝ) (hu : 1/5 < u) (hz : 6 < z)
    (hc : 0 < c) (hc' : c < 2) : 1 < 16*u^2*z/c := by
  apply (lt_div_iff₀ hc).2
  have a : (1/25 : ℝ) < u^2 := by nlinarith
  have := mul_lt_mul_of_pos_right hz (sq_pos_of_pos (by linarith : 0 < u))
  nlinarith

theorem badWall (u z c : ℝ) (hu : u^2 < 1/10^6) (hz : z < 7)
    (hc : 1 ≤ c) : 16*u^2*z/c < 1/2 := by
  apply (div_lt_iff₀ (by linarith : 0 < c)).2
  have := mul_le_mul_of_nonneg_left hz.le (sq_nonneg u)
  nlinarith

theorem weightedMinor (d x y z : ℝ) :
    (d-x)*(d-y)*(d-z)-x*y*(d-z)-y*z*(d-x)-z*x*(d-y)-2*x*y*z
      = d^2*(d-x-y-z) := by ring

theorem cofactorSum (d a x y z t : ℝ) :
    d^2*a^2*x + d^2*a^2*y + d^2*a^2*z + d^2*a^2*t
      = d^2*a^2*(x+y+z+t) := by ring

theorem determinantRatio (d a b : ℝ) (hd : d ≠ 0) :
    d^2*a^2*b/d^3 = a^2*b/d := by
  field_simp

theorem fluxConstant (d r h s : ℝ)
    (hd : d ≠ 0) (hr : r ≠ 0) (hh : h ≠ 0) (hs : s ≠ 0) :
    (h*s)/h^4 * (d*h^3/(r^2*s)) = d/r^2 := by
  field_simp

theorem thetaSeries (q : ℝ) (hq : 0 ≤ q) (hq' : q ≤ 1/20) :
    2*q*(1+q)/(1-q)^3 < 1/2 := by
  apply (div_lt_iff₀ (show 0 < (1-q)^3 by
    have : 0 < 1-q := by linarith
    positivity)).2
  have hp : (19/20 : ℝ)^3 ≤ (1-q)^3 := by
    gcongr
    linarith
  nlinarith

theorem thetaVariance (μ v : ℝ) (hμ : 0 < μ) (h : μ < 1/2)
    (hv : μ-μ^2 ≤ v) : μ/2 < v := by nlinarith

theorem thetaConvex (w μ v : ℝ) (hw : 2 < w) (hμ : 0 < μ)
    (h : μ/2 < v) : 0 < w^2*v-w*μ := by
  have h₁ : 0 < w := by linarith
  have h₂ : μ < w*v := by nlinarith
  have h₃ := mul_lt_mul_of_pos_left h₂ h₁
  nlinarith

theorem thetaCompare (a b u v c : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (h : u/a > v/b) : c*v*a-1 < c*u*b-1 := by
  have h₀ := (div_lt_div_iff₀ hb ha).1 h
  have := mul_lt_mul_of_pos_left h₀ hc
  nlinarith

theorem massOrder (v a b : ℝ) (hv : 0 < v) (h : b < a) :
    0 < v*(a-b) := mul_pos hv (sub_pos.mpr h)

theorem matchingMoment (n r : ℝ) (hn : 0 < n) (hr : 0 < r) :
    (n*r)^2 * ((n/r)/(n*n)) = n*r := by
  field_simp

theorem unequalMoment (n r : ℝ) (hn : 1 < n) (hr : 0 < r) :
    (n*r)^2*((n/r)*(n/r-1)/(n*(n-1))^2) = n*(n-r)/(n-1)^2 := by
  have : 0 < n-1 := by linarith
  have : 0 < n := by linarith
  field_simp

theorem inverseDiagonal (n r : ℝ) (hr : 1 ≤ r) (hn : 4*r < n) :
    1/(n*r) + (n-1)/(n*((n-r)/(n-1))) = 1+(r-1)^2/(r*(n-r)) := by
  have : 0 < r := by linarith
  have : 0 < n := by linarith
  have : 0 < n-1 := by linarith
  have : 0 < n-r := by linarith
  field_simp
  ring

theorem inverseLimit (n r : ℝ) (hr : 1 ≤ r) (hn : 4*r < n) :
    1+(r-1)^2/(r*(n-r)) ≤ 1+4*r/n := by
  have a : 0 < n := by linarith
  have b : 0 < r*(n-r) := by
    have : 0 < r := by linarith
    have : 0 < n-r := by linarith
    positivity
  have c := mul_le_mul_of_nonneg_right (show (r-1)^2 ≤ r^2 by nlinarith) a.le
  have d := mul_le_mul_of_nonneg_right (show n ≤ 4*(n-r) by linarith) (sq_nonneg r)
  apply add_le_add (le_refl _)
  apply (div_le_div_iff₀ b a).2
  nlinarith

theorem weightedSquare (x y a b r q : ℝ) :
    (r*x^2+q*y^2)*(a^2*q+b^2*r)-(a*x+b*y)^2*r*q
       = (b*r*x-a*q*y)^2 := by ring

theorem psdDiagonal (x y a b r q s : ℝ) (hr : 0 < r) (hq : 0 < q)
    (h : a^2*q+b^2*r ≤ s*r*q) : (a*x+b*y)^2 ≤ s*(r*x^2+q*y^2) := by
  have t := mul_le_mul_of_nonneg_left h (show 0 ≤ r*x^2+q*y^2 by positivity)
  have h₁ := weightedSquare x y a b r q
  apply le_of_mul_le_mul_right _ (mul_pos hr hq)
  nlinarith only [t, h₁, sq_nonneg (b*r*x-a*q*y)]

theorem softTable (l s m : ℝ) :
    (1-l)^2+2*l*(1-l)+l^2*s*m-1 = l^2*(s*m-1) := by ring

theorem mergeCost (s r n p : ℝ) (hn : n ≠ 0) (hp : p ≠ 0) :
    (s*n*r)/(p*n) = s*r/p := by field_simp

theorem openPath (n r q : ℝ) (hn : 0 < n) (hn' : 1 ≤ n) (hq : q ≤ 1) :
    r/n+(1-1/n)*q-1 ≤ r/n := by
  have a : 0 ≤ 1-1/n := by
    exact sub_nonneg.mpr ((div_le_iff₀ hn).2 (by linarith))
  have b := mul_le_mul_of_nonneg_left hq a
  have c : 0 ≤ 1/n := by positivity
  linarith

theorem periodicHeat (ρ p q t : ℝ) (h : p ≤ ρ*q) (ht : p = t)
    (hq : 0 < q) : t/q ≤ ρ := by
  apply (div_le_iff₀ hq).2
  linarith

theorem traceCut (u v w : ι → ℝ) (a : Finset ι) (ρ : ℝ)
    (h : ∀ i ∈ a, u i = v i*w i) (h₁ : ∀ i ∈ a, 0 ≤ v i)
    (h₂ : ∀ i ∈ a, w i ≤ ρ) : ∑ i ∈ a, u i ≤ (∑ i ∈ a, v i)*ρ := by
  rw [sum_mul]
  exact sum_le_sum fun i hi => by
    rw [h i hi]
    exact mul_le_mul_of_nonneg_left (h₂ i hi) (h₁ i hi)

theorem projectorEstimate (u v q w : ℝ) (h : v ≤ q+2*w) :
    u+v-2*q ≤ u-v+4*w := by linarith

theorem complementLeak (t m e : ℝ) (h : t = m + e) :
    m = t-e := by linarith

theorem sameAxis (loss wrong a b : ℝ) (h : loss ≤ wrong + a)
    (h' : a ≤ b) : loss ≤ wrong+b := by linarith

theorem thermalTail (u m z e r : ℝ) (hr : 0 ≤ r)
    (h : u ≤ r*m) (h' : m ≤ z+2*e) : u ≤ r*(z+2*e) :=
  h.trans (mul_le_mul_of_nonneg_left h' hr)

theorem spectralMass (A : Finset ι) (w l : ι → ℝ) (d : ℝ)
    (hw : ∀ i ∈ A, 0 ≤ w i) (hl : ∀ i ∈ A, d ≤ l i) :
    d * ∑ i ∈ A, w i ≤ ∑ i ∈ A, l i*w i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hl i hi) (hw i hi)

theorem energyWindow (k d l w : ℝ) (hk : 0 ≤ k) (hw : 0 ≤ w)
    (h : l ≤ d) : k*(1-d)*w ≤ k*(1-l)*w :=
  mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_left (by linarith) hk) hw

theorem thermalExponent (r d e : ℝ) :
    r*d-r*e = -r*(e-d) := by ring

theorem sameBit (x y a b c : ℕ) (h : x+a+b+c = 1)
    (h' : y+a+b+c = 1) : x = y := by
  have := h.trans h'.symm
  exact Nat.add_right_cancel (Nat.add_right_cancel (Nat.add_right_cancel this))

theorem twoInactive (g : ℝ) : (1/2 : ℝ)*g + (1/2 : ℝ)*g = g := by ring

theorem colorError (x t hx ht : Prop) (h : ¬ (x ∧ t)) (v : hx ∧ ht) :
    (hx ∧ ¬ x) ∨ (ht ∧ ¬ t) := by
  by_cases a : x
  · exact Or.inr ⟨v.2, fun b => h ⟨a, b⟩⟩
  · exact Or.inl ⟨v.1, a⟩

theorem posteriorMove (a p q r b : ℝ) (hb : b = p*q)
    (h : |a-b| ≤ r) : |a-p*q| ≤ r := by simpa [hb] using h

theorem productError (s : Finset ι) (f : ι → ℝ) (a b : ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (h : ∑ i ∈ s, f i = 1) :
    ∑ i ∈ s, |a*f i-b*f i| = |a-b| := by
  calc
    _ = ∑ i ∈ s, |a-b| * f i := by
      apply sum_congr rfl
      intro i hi
      rw [← sub_mul, abs_mul, abs_of_nonneg (hf i hi)]
    _ = _ := by rw [← mul_sum, h, mul_one]

theorem classification (n100 n110 n111 n001 n011 : ℝ)
    (h₁ : 0 ≤ n001) (h₂ : 0 ≤ n110) :
    (n100+n110) + (n011+n111) - (n110+n111) ≤
      (n100+n110) + (n001+n011) := by linarith

theorem decisionRisk (p u v joint risk ε : ℝ)
    (h : p-u+v-joint ≤ risk) (h' : u-v ≤ ε) :
    p-ε-joint ≤ risk := by linarith

theorem diagonalNegative (u v : ℝ) (hu : u^2 = u) (hv : v^2 = v)
    (h : u*v = 0) : (u-v)*(v-u) = -(u+v) := by nlinarith

end Marker238

#print axioms Marker238.diagonalNegative
#print axioms Marker238.sameBit
#print axioms Marker238.twoInactive
#print axioms Marker238.colorError
#print axioms Marker238.posteriorMove
#print axioms Marker238.productError
#print axioms Marker238.classification
#print axioms Marker238.decisionRisk
#print axioms Marker238.badWall
#print axioms Marker238.bitKernel
#print axioms Marker238.cofactorSum
#print axioms Marker238.complementLeak
#print axioms Marker238.conditionalCut
#print axioms Marker238.determinantRatio
#print axioms Marker238.diagonalCancel
#print axioms Marker238.emptyCrossing
#print axioms Marker238.energyWindow
#print axioms Marker238.finiteCovariance
#print axioms Marker238.fluxConstant
#print axioms Marker238.goodWall
#print axioms Marker238.inverseDiagonal
#print axioms Marker238.inverseLimit
#print axioms Marker238.markerCut
#print axioms Marker238.markerMass
#print axioms Marker238.massOrder
#print axioms Marker238.matchingMoment
#print axioms Marker238.mergeCost
#print axioms Marker238.negativeCovariance
#print axioms Marker238.openPath
#print axioms Marker238.periodicHeat
#print axioms Marker238.projectorEstimate
#print axioms Marker238.psdDiagonal
#print axioms Marker238.sameAxis
#print axioms Marker238.smallGap
#print axioms Marker238.softTable
#print axioms Marker238.spectralMass
#print axioms Marker238.thermalExponent
#print axioms Marker238.thermalTail
#print axioms Marker238.thetaCompare
#print axioms Marker238.thetaConvex
#print axioms Marker238.thetaSeries
#print axioms Marker238.thetaVariance
#print axioms Marker238.traceCut
#print axioms Marker238.transferErrors
#print axioms Marker238.twoEvents
#print axioms Marker238.unequalMoment
#print axioms Marker238.unionMass
#print axioms Marker238.vectorErrors
#print axioms Marker238.weightedMinor
#print axioms Marker238.weightedSquare
#print axioms Marker238.wrongColor
