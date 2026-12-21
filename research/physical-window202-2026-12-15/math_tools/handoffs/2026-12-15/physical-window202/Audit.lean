import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Window202



open Finset
variable {ι : Type*}


section Band

theorem trueCircle (fl fb fn fm c : ℝ)
    (eq : c = fl - fb + fn - fm) (hn : fn ≤ fm) :
    c ≤ fl - fb := by linarith

theorem entPressure (fa fr fn logK info : ℝ)
    (hi : info = fa + fr - 2*fn + logK) (hl : 0 ≤ logK) (hr : fn ≤ fr) :
    fa - fn ≤ info := by linarith

theorem lateDrop (a b l fa fb fl : ℝ)
    (hh : (b-a)*(fl-fb) ≤ l*(fa-fb))
    (h : a ≤ b/2) (h' : fb ≤ fl) :
    b*(fl-fb) ≤ 2*l*(fa-fb) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr h')]

theorem bandCMI (a b l c t fa fb fl fn : ℝ) (hb : 0 < b)
    (hl : 0 ≤ l) (ha : a ≤ b/2) (hf : fn ≤ fb)
    (ht : fa-fn ≤ t) (hc : c ≤ fl-fb) (ht0 : 0 ≤ t)
    (hd : (b-a)*(fl-fb) ≤ l*(fa-fb)) :
    c ≤ (2*l*t)/b := by
  apply (le_div_iff₀ hb).mpr
  by_cases hh : fb ≤ fl
  · nlinarith [lateDrop a b l fa fb fl hd ha hh, mul_nonneg hl
        (show 0 ≤ t-(fa-fb) by linarith)]
  · nlinarith [mul_nonneg hl ht0]

theorem fourWindow (x y z : ℝ) :
    ((z-x*y-x*y+z)/4)^2 = (z-x*y)^2/4 := by ring

theorem averageSquares (q : ι → ℝ) (j : ι) (s : Finset ι) (hj : j ∈ s) :
    (q j)^2 ≤ ∑ i ∈ s, (q i)^2 :=
  single_le_sum (f := fun i => (q i)^2) (fun i _ => sq_nonneg (q i)) hj

theorem twoCovErrors (a b e d : ℝ) (h : a ≤ b+e+d)
    (he : e ≤ a/4) (hd : d ≤ a/4) : a/2 ≤ b := by linarith

theorem positiveTest (p η : ℝ) (hη : η ≤ 1)
    (h : η ≤ p + (1-p)*η/2) : η/(2-η) ≤ p := by
  apply (div_le_iff₀ (show 0 < 2-η by linarith)).mpr
  linarith

theorem expTail (a t : ℝ) (ha : a = 8*t) :
    t^2 - (a/2-a/8)*t ≤ -2*t^2 := by
  rw [ha]
  nlinarith [sq_nonneg t]

theorem infoTest (hit miss p r : ℝ)
    (h : hit ≤ p+r*miss) (h' : r*miss ≤ hit/2) :
    hit/2 ≤ p := by linarith

theorem cutDensity (b z M : ℝ) (hM : 0 < M) :
    b*z ≤ M*z^2+b^2/(4*M) := by
  rw [← sub_le_iff_le_add']
  apply (le_div_iff₀ (by positivity : 0 < 4*M)).mpr
  nlinarith [sq_nonneg (b-2*M*z)]

end Band

section Spectral

theorem twoErr (x y : ℝ) : (x+y)^2 ≤ 2*x^2+2*y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem threeErr (x y z : ℝ) :
    (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (x-z), sq_nonneg (y-z)]

theorem normErr (a b : ℝ) (ha : a ≤ 1) (hb : b ≤ 1)
    (h : b ≤ a) : a^2-b^2 ≤ 2*(a-b) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h)
    (show 0 ≤ 2-a-b by linarith)]

theorem averageEnergy (n l T g d e : ℝ)
    (h : e ≤ 192*d/l) (hl : 0 < l) (hn : 0 ≤ n)
    (hT : 0 < T) (hg : 0 ≤ g) :
    n*l*(g/T*e) ≤ 192*n*d*g/T := by
  calc
    _ ≤ n*l*(g/T*(192*d/l)) := by gcongr
    _ = _ := by field_simp

theorem pooledRank (s : Finset ι) (m p : ι → ℝ)
    (h : ∀ i ∈ s, m i ≤ p i) (w : ℝ)
    (hw : ∑ i ∈ s, p i ≤ w) : ∑ i ∈ s, m i ≤ w :=
  (sum_le_sum h).trans hw

theorem blockTail (m g e t : ℝ) (ht : 0 < t) (h : (m-g)*t ≤ e) :
    m ≤ g+e/t := by
  rw [← sub_le_iff_le_add']
  exact (le_div_iff₀ ht).mpr h

theorem countDeficit (q loss low e t : ℝ) (ht : 0 < t)
    (h : t*(q-loss-low) ≤ e) : q ≤ loss+low+e/t := by
  rw [← sub_le_iff_le_add']
  apply (le_div_iff₀ ht).mpr
  linarith

theorem countBudget (q loss low e t δ : ℝ) (ht : 0 < t)
    (h : t*(q-loss-low) ≤ e) (hl : loss ≤ δ/4)
    (hr : low ≤ δ/4) (he : e ≤ t*δ/2) : q ≤ δ := by
  have hd := (div_le_iff₀ ht).mpr (show e ≤ δ/2*t by linarith)
  linarith [countDeficit q loss low e t ht h]

theorem traceGain (x y t a b : ℝ)
    (h : y+a ≤ x) (g : b*t ≤ a/2) :
    y+a/2 ≤ x-b*t := by linarith

theorem logRankCost (r n X p η : ℝ) (hx : 0 < X)
    (he : 0 ≤ η) (h : p^2 ≤ r*n/X) (hn : r*n ≤ η^2*X/16) :
    p ≤ η/4 := by
  have ha := (le_div_iff₀ hx).mp h
  have hb : p^2*X ≤ (η/4)^2 * X := by linarith
  have hc := le_of_mul_le_mul_right hb hx
  nlinarith

end Spectral

section Density

theorem cutExact (t : ℝ) :
    1-2*t ≤ (1-t)^2 := by nlinarith [sq_nonneg t]

theorem cutShrink (a b c : ℝ) (hc : 0 ≤ c) (hb : a ≤ b) :
    (b-c)^2-(a-c)^2 ≤ b^2-a^2 := by
  nlinarith [mul_nonneg hc (sub_nonneg.mpr hb)]

theorem cutBoundary (a b c : ℝ) (ha : 0 ≤ a) (hb : a ≤ c) (hc : c ≤ b) :
    (b-c)^2 ≤ b^2-a^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hc) (show 0 ≤ c by linarith)]

theorem removedMass (b d : ℝ) (h : 2*d ≤ b) :
    b ≤ 2*(b-d) := by linarith

theorem logThreshold (x y L s : ℝ)
    (hx : L-s ≤ x) (hy : y ≤ s) : L-2*s ≤ x-y := by linarith

theorem truthEnergy (t g C e m : ℝ) (hg : 0 < g) (hC : 0 < C)
    (he : e ≤ C*g) (hm : 1/2 ≤ m) (ht : t*4*C*g ≤ e) :
    t ≤ m/2 := by
  have h' : (4*t)*(C*g) ≤ 1*(C*g) := by linarith
  have hh := le_of_mul_le_mul_right h' (mul_pos hC hg)
  linarith

theorem selectionLoss (a b c d e : ℝ)
    (hab : a ≤ b + c) (hbc : b ≤ d+e) : a ≤ c+d+e := by linarith

theorem entropyBound (α mass k r u : ℝ) (ha : 0 ≤ α)
    (hm : 0 < mass) (hk : 0 < k) (hh : k*mass ≤ r)
    (he : α*r ≤ u*mass) : α ≤ u/k := by
  apply (le_div_iff₀ hk).mpr
  apply le_of_mul_le_mul_right _ hm
  nlinarith [mul_le_mul_of_nonneg_left hh ha]

theorem supportBound (s r a b : ℝ) (hr : 0 < r) (ha : 0 < a)
    (h1 : s*r*a ≤ b) (h2 : b ≤ 2*a) : s ≤ 2/r := by
  apply (le_div_iff₀ hr).mpr
  exact le_of_mul_le_mul_right (h1.trans h2) ha

theorem cutTotals (a b c d : ℝ) (h1 : a ≤ b + 2*c) (h2 : b ≤ c+d) :
    a ≤ 3*c+d := by linarith

end Density

section Clocks

theorem twoWinner (a b z : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (h1 : z ≤ a^2) (h2 : z ≤ b^2) :
    z ≤ a*b := by
  rcases le_total a b with h|h
  · nlinarith
  · nlinarith

theorem hashIdentity (p a : ℝ) :
    a+(1-a)*p-p = a*(1-p) := by ring

theorem collisionSum (v : ι → ℝ) (s : Finset ι) (a : ℝ) :
    (∑ i ∈ s, (v i - a)^2) =
       (∑ i ∈ s, (v i)^2) - 2*a*(∑ i ∈ s,v i) + (s.card:ℝ)*a^2 := by
  simp only [sub_sq, sum_add_distrib, sum_sub_distrib, sum_const,
    nsmul_eq_mul, mul_sum]
  congr 2
  apply sum_congr rfl
  intro i _
  ring

theorem secondTime (s t e : ℝ) (he : 0 ≤ e) (he' : e ≤ 1/2)
    (hs : 0 ≤ s) (ht : t*(1-e)^2 ≤ s) :
    t-s ≤ 6*e*s := by
  have h1 : 0 ≤ (1-2*e)*(4-3*e) :=
    mul_nonneg (by linarith) (by linarith)
  have h2 : 1 ≤ (1+6*e)*(1-e)^2 := by
    nlinarith [mul_nonneg he h1]
  have hc : 0 < (1-e)^2 := by
    exact sq_pos_of_pos (by linarith : 0 < 1-e)
  apply le_of_mul_le_mul_right _ hc
  nlinarith [mul_le_mul_of_nonneg_right h2 hs]

theorem offDiag (s : Finset ι) (p f : ι → ℝ)
    (h : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, ∑ j ∈ s, p i * p j * (f i + f j) =
      2*∑ i ∈ s, p i*f i := by
  simp_rw [show ∀ i j, p i*p j*(f i+f j) =
        (p i*f i)*p j+p i*(p j*f j) from fun i j => by ring,
        sum_add_distrib, ← mul_sum, h, mul_one]
  rw [← sum_mul, h]
  ring

theorem raceDerivative (a e x y : ℝ) (he : 0 < e) :
    (a+(x+y)/e)^2 ≤ 2*a^2+4*(x^2+y^2)/e^2 := by
  have t := twoErr a ((x+y)/e)
  rw [div_pow] at t
  have hu : 2*((x+y)^2/e^2) ≤ 4*(x^2+y^2)/e^2 := by
    field_simp
    nlinarith [twoErr x y]
  linarith

theorem edgeConstant (e : ℝ) (he : 0 < e) :
    (6*e)*4*2/e^2 = 48/e := by field_simp; norm_num

theorem raceTransfer (a b D e : ℝ) (he : 0 < e)
    (h : a ≤ (2+48/e)*D) (h' : b ≤ 6*e) :
    2*a+2*b ≤ 12*e+(4+96/e)*D := by
  calc
    _ ≤ 2*((2+48/e)*D)+2*(6*e) := by linarith
    _ = _ := by field_simp; ring

theorem moved (u c v : ℝ) (h : u ≤ 3*(v+c+v)) :
    u/2 ≤ 3*v+3*c/2 := by linarith

theorem exactRace (p q a G : ℝ) (hp : 0 < p) (hq : 0 < q)
    (h : p*a ≤ q*G) :
    a/q ≤ G/p := by
  apply (div_le_div_iff₀ hq hp).mpr
  linarith

theorem agreement (d : ℝ) (h : 0 ≤ d) :
    1-(1-d)/(1+d) = 2*d/(1+d) := by field_simp; ring

theorem splitChance (p q z : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (h : z ≤ min p q) : z ≤ Real.sqrt p * Real.sqrt q := by
  apply twoWinner _ _ _ (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
  · rw [Real.sq_sqrt hp]; exact h.trans (min_le_left _ _)
  · rw [Real.sq_sqrt hq]; exact h.trans (min_le_right _ _)

theorem lagEnergy (a b c d : ℝ)
    (h : a ≤ 3*(36*b+2*c+36*b)) (h' : c ≤ 192*d) :
    a ≤ 216*b+1152*d := by linarith

end Clocks

section Orders

theorem jointThreshold (q r a b c s : ℝ)
    (h : q ≤ r+s*(a+b)) (ha : a ≤ c) (hs : 0 ≤ s) :
    q ≤ r+s*(c+b) := by nlinarith

theorem adaptiveSum (p t d r e M : ℝ) (hm : 0 < M)
    (h : 1 ≤ t+d+e+2*p) (hr : t ≤ r/M) :
    M*(1-2*p-e-d) ≤ r := by
  have ht := (le_div_iff₀ hm).mp hr
  nlinarith [mul_le_mul_of_nonneg_left h hm.le]

theorem compareRows (t u p w : ι → ℝ) (s : Finset ι)
    (h : ∀ i ∈ s, t i ≤ u i + 2*p i + w i) :
    ∑ i ∈ s, t i ≤ ∑ i ∈ s, u i + 2*(∑ i ∈ s, p i) + ∑ i ∈ s, w i := by
  rw [mul_sum, ← sum_add_distrib, ← sum_add_distrib]
  exact sum_le_sum h

theorem lossId (n m e : ℝ) (h : 0 ≤ n+m-2*e) : n-m ≤ 2*(n-e) := by
  linarith

theorem sweepDrop (e x y : ℝ) (h : e^2 ≤ x*y) (hy : y ≤ 2*e) (hx : 0 ≤ x) :
    e ≤ 2*x := by
  by_contra! hh
  have he : 0 < e := by linarith
  nlinarith [mul_lt_mul_of_pos_left hh he, mul_le_mul_of_nonneg_left hy hx]

theorem sumContractions (s : Finset ι) (a b : ι → ℝ)
    (h : ∀ i ∈ s, a i ≤ 2*b i) :
    ∑ i ∈ s, a i ≤ 2*∑ i ∈ s, b i := by rw [mul_sum]; exact sum_le_sum h

end Orders

#print axioms trueCircle
#print axioms entPressure
#print axioms lateDrop
#print axioms bandCMI
#print axioms fourWindow
#print axioms averageSquares
#print axioms twoCovErrors
#print axioms positiveTest
#print axioms expTail
#print axioms infoTest
#print axioms cutDensity
#print axioms twoErr
#print axioms threeErr
#print axioms normErr
#print axioms averageEnergy
#print axioms pooledRank
#print axioms blockTail
#print axioms countDeficit
#print axioms countBudget
#print axioms traceGain
#print axioms logRankCost
#print axioms cutExact
#print axioms cutShrink
#print axioms cutBoundary
#print axioms removedMass
#print axioms logThreshold
#print axioms truthEnergy
#print axioms selectionLoss
#print axioms entropyBound
#print axioms supportBound
#print axioms cutTotals
#print axioms twoWinner
#print axioms hashIdentity
#print axioms collisionSum
#print axioms secondTime
#print axioms offDiag
#print axioms raceDerivative
#print axioms edgeConstant
#print axioms raceTransfer
#print axioms moved
#print axioms exactRace
#print axioms agreement
#print axioms splitChance
#print axioms lagEnergy
#print axioms jointThreshold
#print axioms adaptiveSum
#print axioms compareRows
#print axioms lossId
#print axioms sweepDrop
#print axioms sumContractions

end Window202
