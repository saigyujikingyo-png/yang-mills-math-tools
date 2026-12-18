import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite arithmetic for the phase comparison and the sign estimates.
   The continuous and operator arguments are in README.md. -/
namespace Current187
open Finset

theorem voteError (p q : ℝ) (h : p^2 ≤ q) (hq : q ≤ p) :
    1-p ≤ 1-q ∧ 1-q ≤ 2*(1-p) := by
  constructor <;> nlinarith [sq_nonneg (1-p)]

theorem orbitLoss (fixed uniform err q : ℝ)
    (a : 1-uniform ≤ q+err) (b : uniform ≤ fixed+err) :
    1-fixed ≤ q+2*err := by linarith

theorem orbitSum {ι : Type} (s : Finset ι) (p : ι → ℝ) (d : ℝ)
    (a : ∀ i ∈ s, 0 ≤ p i) (b : ∀ i ∈ s, p i ≤ d) :
    ∑ i ∈ s, p i^2 ≤ d * ∑ i ∈ s, p i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by nlinarith [a i hi, b i hi]

theorem riccati (x r a : ℝ) :
    x*((1 : ℝ)-r^2)-a*r = (x*(1+r)+a)*(1-r)-a := by ring

theorem rootLower (x r a : ℝ) (hx : 0 < x) (ha : 0 < a)
    (he : 0 ≤ x*(1-r^2)-a*r) :
    r + a/(2*x) ≤ Real.sqrt (1+(a/(2*x))^2) := by
  apply le_of_sq_le_sq _ (by positivity)
  rw [Real.sq_sqrt (by positivity)]
  field_simp
  nlinarith [mul_nonneg hx.le he]

theorem radialBound (b j : ℝ) (hb : 0 < b) (hj : 1 ≤ j) :
    (j+1)/(2*b) ≤ (2*j+1)/(2*b) := by
  gcongr
  linarith

theorem logTail (v : ℝ) (h : v ≤ 1/2) :
    v^2/(1-v) ≤ 2*v^2 := by
  apply (div_le_iff₀ (by linarith : 0 < 1-v)).mpr
  nlinarith [mul_nonneg (sq_nonneg v) (sub_nonneg.mpr h)]

theorem logarithmicPayment (a b t : ℝ) (h : b - a ≤ t * (-a)) :
    b ≤ (1-t)*a := by nlinarith

theorem addPayment {ι : Type} (s : Finset ι) (a b : ι → ℝ) (t : ℝ)
    (h : ∀ i ∈ s, b i ≤ (1-t)*a i) :
    ∑ i ∈ s, b i ≤ (1-t)*∑ i ∈ s, a i := by
  rw [mul_sum]
  exact sum_le_sum h

theorem volumeScale (L t : ℝ) (h : 0 < L) :
    L * (3*L^3) * (2*t/L^2)^2 = 12*t^2 := by
  field_simp
  ring

theorem halfScale (L n : ℝ) (h : 0 < L) (hn : 2*n = L) :
    2*n/L = 1 := (div_eq_iff h.ne').mpr (by linarith)

theorem logMinor (u v a k : ℝ) (ha : 0 ≤ a)
    (h : u ≤ v) : k+a*u ≤ k+a*v := by gcongr

theorem largeDrop (r s D E : ℝ) (hr : 0 < r)
    (hr' : r ≤ 2*s) (hD : 0 ≤ D) (hE : 4*s*D ≤ E) :
    D ≤ E / (2*r) := by
  apply (le_div_iff₀ (by positivity : 0 < 2*r)).mpr
  nlinarith [mul_le_mul_of_nonneg_right hr' hD]

theorem halfRanks (m u : ℝ) (h : m ≤ u) :
    (m+u)/4 ≤ u/2 := by linarith

theorem countTail (m d t B : ℝ) (hd : 0 < d)
    (h : m*d ≤ B*t) : m ≤ B*t/d := (le_div_iff₀ hd).mpr h

theorem heatTailSum (x y z : ℝ) (hx : 0 ≤ x) (h : y ≤ z) :
    x*y ≤ x*z := mul_le_mul_of_nonneg_left h hx

theorem sectorBound (d a b : ℝ) (h : a ≤ 2*d+b) :
    2*a ≤ 4*d+2*b := by linarith

theorem polarized (a b c h k l : ℝ) (hc : 0 < c) :
    (2*h^2*b+4*a*h*k)/c - (4*a*h*b+2*a^2*k)*l/c^2 +
      2*a^2*b*l^2/c^3 =
      (2*b*(h-a*l/c)^2 + 4*a*k*(h-a*l/(2*c)))/c := by
  field_simp
  ring

theorem hessianCost (h k l u : ℝ)
    (hh : 0 ≤ h) (hl : 0 ≤ l) (hu : 0 ≤ u) (hd : u ≤ h+l) :
    2*u^2 + 4*k*u ≤ 8*(h^2+k^2+l^2) := by
  nlinarith [sq_nonneg (k-u), sq_nonneg (h-l), sq_nonneg k,
    mul_nonneg (sub_nonneg.mpr hd) (show 0 ≤ h+l+u by linarith)]

theorem clippedRatio (a b c u v : ℝ) (hb : 0 ≤ b)
    (hu' : u ≤ 1) (h : a*v ≤ c+u*b) :
    a*v ≤ c+b := by nlinarith [mul_le_mul_of_nonneg_right hu' hb]

theorem pairSq (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem cutoffTriplet (x y : ℝ) : (2*x+y)^2 ≤ 5*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-2*y)]

theorem filterDiff (p r d t : ℝ) (hp : 0 ≤ p) (hr : 0 ≤ r)
    (hd : 0 ≤ d) (ht : 0 < t) :
    p*d/(p+d+t)-r*d/(r+d+t) =
      (p-r)*(d/(d+t))*((d+t)/(p+d+t))*((d+t)/(r+d+t)) := by
  field_simp
  ring

theorem filterFactor (a b t : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (ht : 0 < t) :
    (b+t)/(a+b+t) ≤ 1 := by
  apply (div_le_iff₀ (by positivity : 0 < a+b+t)).mpr
  linarith

theorem filterBudget (a t : ℝ) (ha : 0 ≤ a) (ht : 0 < t) :
    (a/(a+t))^2 ≤ a/t := by
  field_simp
  nlinarith [mul_nonneg ha (sq_nonneg a), mul_nonneg ha (sq_nonneg t),
    mul_nonneg ht.le (sq_nonneg a)]

theorem clipLoss (a u : ℝ) (ha : 0 ≤ a) :
    (max u 0-a)^2 ≤ (u-a)^2 := by
  rcases le_total u 0 with h|h
  · rw [max_eq_right h]
    nlinarith [mul_nonpos_of_nonpos_of_nonneg h ha]
  · rw [max_eq_left h]

theorem weightedSquare {ι : Type} (s : Finset ι) (p v : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*v i)^2 ≤ ∑ i ∈ s, p i*v i^2 := by
  have h := sum_sq_le_sum_mul_sum_of_sq_le_mul s (f := p)
    (g := fun i => p i*v i^2) (r := fun i => p i*v i)
    hp (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
    (fun i _ => by ring_nf; exact le_rfl)
  rwa [ht, one_mul] at h

theorem filterStability {ι : Type} (s : Finset ι) (a b : ι → ℝ) (M : ℝ)
    (hw : ∑ i ∈ s, a i^2 ≤ M) :
    (∑ i ∈ s, a i*b i)^2 ≤ M * ∑ i ∈ s, b i^2 := by
  refine le_trans (sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (f := fun i => a i^2) (g := fun i => b i^2)
    (fun i _ => sq_nonneg _) (fun i _ => sq_nonneg _) ?_) ?_
  · exact fun i _ => by rw [mul_pow]
  · exact mul_le_mul_of_nonneg_right hw (sum_nonneg fun i _ => sq_nonneg _)

theorem threshold (i j e b : ℝ) (h : j-i ≤ e) :
    max (j-e-b) 0 ≤ max (i-b) 0 := by
  exact max_le_max (by linarith) le_rfl

theorem seamCauchy (u v w : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (h : w^2 ≤ u*v) : w ≤ Real.sqrt u*Real.sqrt v := by
  apply le_of_sq_le_sq _ (by positivity)
  rw [mul_pow, Real.sq_sqrt hu, Real.sq_sqrt hv]
  exact h

theorem doubledWeight (a b c : ℝ) (h : a+b = 2*c) :
    (a+b)/2 = c := by linarith

theorem componentLoss (P Q k : ℝ) (h : P+Q = 2*k) (hh : Q ≤ P) :
    k ≤ P := by linarith

theorem geometricTail (a : ℝ) (h : a ≤ 1/2) (ha : 0 ≤ a) :
    a/(1-a) ≤ 2*a := by
  apply (div_le_iff₀ (by linarith : 0 < 1-a)).mpr
  nlinarith [mul_le_mul_of_nonneg_right h ha]

theorem tubeRate (w p b : ℝ) (h : 2+p ≤ w^2*b) :
    2-w^2*b ≤ -p := by linarith

theorem seamSeparation (u v p e : ℝ) (h : p-u ≤ e) (h' : v ≤ e) :
    p-2*e ≤ u-v := by linarith

theorem twistSlope : (2 : ℚ) - 9*(11/(3*(22/7)^2)) < -1 := by norm_num

theorem sqrtRankError (a E r : ℝ) (hr : 0 ≤ r) (h : a^2 ≤ r*E)
    (he : 0 ≤ E) : a ≤ Real.sqrt r*Real.sqrt E := by
  apply le_of_sq_le_sq _ (by positivity)
  rw [mul_pow, Real.sq_sqrt hr, Real.sq_sqrt he]
  exact h

theorem sectorInterpolation (p q r : ℝ) (h : 0 ≤ p) (u : p ≤ q+r)
    : p^2 ≤ 2*q^2+2*r^2 := by
  nlinarith [pow_le_pow_left₀ h u 2, sq_nonneg (q-r)]

theorem conjugatePair (a b : ℝ) :
    ((a+b)^2+(a-b)^2)/2 = a^2+b^2 := by ring

theorem phaseTest (q eps c h : ℝ) (hc : 0 < c) (hup : h ≤ c*(q+eps)) :
    h/c-eps ≤ q := by
  rw [sub_le_iff_le_add]
  apply (div_le_iff₀ hc).mpr
  nlinarith

theorem componentSquare {ι : Type} (s : Finset ι) (a : ι → ℝ) :
    (∑ i ∈ s, a i)^2 ≤ s.card * ∑ i ∈ s, (a i)^2 := by
  have h := sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (f := fun _ => (1 : ℝ)) (g := fun i => (a i)^2) (r := a)
    (fun _ _ => by norm_num) (fun _ _ => sq_nonneg _)
    (fun _ _ => by simp)
  simpa using h

theorem mixedTerm (a b t : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (ht : 0 < t) :
    2*a*b+(a+b)*t+t^2 ≤ (a+b+t)^2 := by
  nlinarith [mul_nonneg ha ht.le, mul_nonneg hb ht.le, sq_nonneg a, sq_nonneg b]

theorem tiltedFee (a b t : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (ht : 0 < t) :
    b*(b+t)/(a+b+t)^2 ≤ b/(b+t) := by
  field_simp
  nlinarith [mul_nonneg hb (sq_nonneg a), mul_nonneg ha (sq_nonneg b),
             mul_nonneg (mul_nonneg ha hb) ht.le]

theorem localRate (e : ℝ) (h : 0 < e) :
    1/(1/e)^2+(1/e)*e^3 = 2*e^2 := by
  field_simp
  ring

theorem jointRate (e : ℝ) (h : 0 < e) :
    1/(1/e)^2+(1/e)^2*e^4 = 2*e^2 := by
  field_simp
  ring

theorem conditionalIdentity (a b c d : ℝ) :
    (a-b)*((a+c)-(b+d)) = (a-b)^2+(a-b)*(c-d) := by ring

theorem conditionalCenter {ι : Type} (s : Finset ι) (p z : ι → ℝ)
    (h : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, p i * (z i - ∑ j ∈ s, p j*z j) = 0 := by
  simp only [mul_sub, sum_sub_distrib, ← sum_mul, h, one_mul, sub_self]

end Current187



#print axioms Current187.voteError
#print axioms Current187.orbitLoss
#print axioms Current187.orbitSum
#print axioms Current187.riccati
#print axioms Current187.rootLower
#print axioms Current187.radialBound
#print axioms Current187.logTail
#print axioms Current187.logarithmicPayment
#print axioms Current187.addPayment
#print axioms Current187.volumeScale
#print axioms Current187.halfScale
#print axioms Current187.logMinor
#print axioms Current187.largeDrop
#print axioms Current187.halfRanks
#print axioms Current187.countTail
#print axioms Current187.heatTailSum
#print axioms Current187.sectorBound
#print axioms Current187.polarized
#print axioms Current187.hessianCost
#print axioms Current187.clippedRatio
#print axioms Current187.pairSq
#print axioms Current187.cutoffTriplet
#print axioms Current187.filterDiff
#print axioms Current187.filterFactor
#print axioms Current187.filterBudget
#print axioms Current187.clipLoss
#print axioms Current187.weightedSquare
#print axioms Current187.filterStability
#print axioms Current187.threshold
#print axioms Current187.seamCauchy
#print axioms Current187.doubledWeight
#print axioms Current187.componentLoss
#print axioms Current187.geometricTail
#print axioms Current187.tubeRate
#print axioms Current187.seamSeparation
#print axioms Current187.twistSlope
#print axioms Current187.sqrtRankError
#print axioms Current187.sectorInterpolation
#print axioms Current187.conjugatePair
#print axioms Current187.phaseTest
#print axioms Current187.componentSquare
#print axioms Current187.mixedTerm
#print axioms Current187.tiltedFee
#print axioms Current187.localRate
#print axioms Current187.jointRate
#print axioms Current187.conditionalIdentity
#print axioms Current187.conditionalCenter
