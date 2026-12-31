import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.MeanInequalities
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

noncomputable section
namespace Slice300

open Real



/- Finite scalar implications. Conditional estimates and limits live in the paper. -/
theorem layersCapacity (t C q ρ : ℝ) (hq : (1-ρ)*C ≤ q)
    (hρ : 0 ≤ ρ) (hr : ρ ≤ 1) :
    min C (min t (ρ*t+q)) = min C t := by
  by_cases h : t ≤ C
  · have hv : t ≤ ρ*t+q := by nlinarith [mul_nonneg (sub_nonneg.mpr hr) (sub_nonneg.mpr h)]
    rw [min_eq_left hv]
  · have hv : C ≤ ρ*t+q := by nlinarith
    rw [min_eq_left (le_min (le_of_not_ge h) hv),min_eq_left (le_of_not_ge h)]

theorem layersSplit (t C q ρ : ℝ) (hq : q ≤ (1-ρ)*C)
    (hρ : 0 ≤ ρ) (hr : ρ ≤ 1) :
    min C (min t (ρ*t+q)) = min (C-q) (ρ*t)+min q ((1-ρ)*t) := by
  rcases le_total t C with h|h
  · have h1 : ρ*t ≤ C-q := by nlinarith
    rw [min_eq_right (le_trans (min_le_left _ _) h),min_eq_right h1]
    rcases le_total ((1-ρ)*t) q with k|k
    · rw [min_eq_right k, min_eq_left (show t ≤ ρ*t+q by linarith)]
      ring
    · rw [min_eq_left k,min_eq_right (show ρ*t+q ≤ t by linarith)]
  · have h2 : q ≤ (1-ρ)*t := by nlinarith [mul_nonneg (sub_nonneg.mpr hr) (sub_nonneg.mpr h)]
    rw [min_eq_left h2,min_eq_right (show ρ*t+q ≤ t by linarith)]
    rcases le_total C (ρ*t+q) with k|k
    · rw [min_eq_left k,min_eq_left (show C-q ≤ ρ*t by linarith)]
      ring
    · rw [min_eq_right k,min_eq_right (show ρ*t ≤ C-q by linarith)]

theorem orderedFree (x y s t A : ℝ) (hs : x+y ≤ A+s) (ht : x+y ≤ A+t) :
    x+y ≤ A+s+t-max s t := by
  rcases le_total s t with h|h
  · rw [max_eq_right h]; linarith
  · rw [max_eq_left h]; linarith

theorem groupSaving (s t k : ℝ) (hk : 0<k) (ht : s ≤ k*t) :
    s-t ≤ (1-1/k)*s := by
  field_simp
  linarith

theorem affineStep (g x y h a : ℝ) (hy : y ≤ (1-h)*g+h*x+h*a) :
    h*(g-x-a) ≤ g-y := by linarith

theorem twoNormals (g x y z h k a b : ℝ) (hk : 0 ≤ k)
    (hy : y ≤ (1-h)*g+h*x+h*a) (hz : z ≤ (1-k)*g+k*y+k*b) :
    h*k*(g-x-a)-k*b ≤ g-z := by
  linarith [mul_le_mul_of_nonneg_left hy hk]

theorem threeCoefficients (s t : ℝ) :
    4*((3/4)*(3/4)*s+(3/4)*t)/((3/4)*(3/4)) = 4*s+(16/3)*t := by ring

theorem twoCoefficients (s : ℝ) :
    4*((3/4)*s)/(3/4) = 4*s := by ring

theorem oneGap (g a c N k b ε : ℝ) (hk : 0<k) (hN : 0<N)
    (ha : g-ε ≤ a) (hc : a ≤ (1-k/N)*g+b*c/N) :
    g-b*c/k ≤ N*ε/k := by
  field_simp at hc ⊢
  linarith [mul_le_mul_of_nonneg_left ha hN.le]

theorem simultaneous (x a b y z : ℝ) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (ha : x ≤ a+y) (hb : x ≤ b+z) : x ≤ min a b + (y+z) := by
  rcases le_total a b with h|h
  · rw [min_eq_left h]; linarith
  · rw [min_eq_right h]; linarith

theorem oldWalls (x g t k : ℝ) (hk : 0<k) (h : k*x ≤ g+t) :
    x ≤ (g+t)/k := (le_div_iff₀ hk).mpr (by linarith)

theorem pickOne (x y a : ℝ) (h : x+y ≤ 2*a) : x ≤ a ∨ y ≤ a := by
  by_cases t : x ≤ a
  · exact Or.inl t
  · right; linarith

theorem twoCells (g x y c : ℝ) (ha : g ≤ x+c) (hb : g ≤ y+c)
    (hc : x+y ≤ g) : g ≤ 2*c := by linarith

theorem foldedPair (g x y c d ε : ℝ) (ha : g ≤ x+c+ε)
    (hb : g ≤ y+d+ε) (hc : x+y ≤ g+ε) : g ≤ c+d+3*ε := by linarith

theorem foldedContacts (g x y z c ε : ℝ) (hy : g ≤ y+ε) (hz : g ≤ z+ε)
    (h : y+z ≤ g+x+c+ε) : g ≤ x+c+3*ε := by linarith

theorem phiBudget (x p τ : ℝ) (h : x ≤ τ/2+(1-τ)*p) (ht : τ<1) :
    (4*x-2*τ)/(4*(1-τ)) ≤ p := by
  apply (div_le_iff₀ (by linarith : 0 < 4*(1-τ))).mpr
  linarith

theorem valleyProbability (x p τ : ℝ) (h : x ≤ 4*(τ/2+(1-τ)*p))
    (ht : τ<1) : (x-2*τ)/(4*(1-τ)) ≤ p := by
  apply (div_le_iff₀ (by linarith : 0 < 4*(1-τ))).mpr
  linarith

theorem positiveMass (x τ : ℝ) (h : 2*τ < x) (ht : τ<1) :
    0 < (x-2*τ)/(4*(1-τ)) :=
  div_pos (by linarith) (by linarith)

theorem realSite (q τ M : ℝ) (hm : 0<M) (h : τ < 32*M^2*q) :
    τ/(32*M^2)<q := (div_lt_iff₀ (by positivity : 0 < 32*M^2)).mpr (by linarith)

theorem fixedWindow (q p M : ℝ) (hm : 0<M) (h : p ≤ 32*M^2*q) :
    p/(32*M^2) ≤ q := (div_le_iff₀ (by positivity : 0 < 32*M^2)).mpr (by linarith)


theorem nearSlot (M r g : ℝ) (h : g ≤ M-r) : r+g ≤ M := by linarith

theorem mergeSlots (r x y w : ℝ) (hx : x < r) (hy : y < 2*r)
    (hr : 3*r ≤ w) : x+y < w := by linarith

theorem oddSkip (r a b w : ℝ) (h : 2*r ≤ w) (hh : w < a+b) (ha : a<r) :
    r < b := by linarith

theorem oddCover (n r w : ℝ) (hp : 0 < n)
    (hh : n*w < 3) (hn : 1 < n*r) (hr : 3*r ≤ w) : False := by
  linarith [mul_le_mul_of_nonneg_left hr hp.le]

theorem gapRight (n s r g : ℝ) (hn : 0<n)
    (h : 2-s < n*r) (hs : s ≤ n*g) : 2/n-r < g := by
  have hk : 2/n < g+r := (div_lt_iff₀ hn).mpr (by nlinarith)
  linarith

theorem gapLeft (n s w g : ℝ) (hn : 0<n)
    (h : n*w < 2+s) (hs : s ≤ n*g) : w-2/n < g := by
  have hk : w-g < 2/n := (lt_div_iff₀ hn).mpr (by nlinarith)
  linarith

theorem countWidths (m s t : ℝ) (h : (m-1)*m ≤ 2*s) (ht : m ≤ t) :
    m*(m+1)/2 ≤ s+t := by linarith

theorem foldedMargin (ξ η R p : ℝ) (h : η+2*R < p/2)
    (hy : |ξ| ≤ η/2) : |ξ|+R < p/4 := by linarith

theorem foldedTurn (a x p ξ : ℝ) (h : a < p-ξ/2)
    (hh : |x| ≤ ξ/2) : x+a < p := by linarith [le_abs_self x]

theorem foldedSeparation (a x ξ : ℝ) (h : ξ < a)
    (hh : |x| ≤ ξ/2) : ξ/2 < x+a := by linarith [neg_le_abs x]

theorem foldedCount (M : ℕ) : (4*M)*(4*M)*2=32*M^2 := by ring

theorem foldedExample (d a r : ℝ) (hd : 0<d)
    (ha : 9*d≤a) (hb : a≤11*d) (hr : r≤d) :
    8*d < a ∧ a < 16*d-(8*d)/2 ∧ 4*d+2*r < (16*d)/2 := by
  constructor
  · linarith
  constructor <;> linarith

theorem thirdSlot (z y a s : ℝ) (h : y ≤ a*s) (hz : z ≤ (1-a)*s/2) :
    z+z+y ≤ s := by linarith

theorem threeRatio (M : ℝ) (hp : 0<M) :
    (1/M)*(3/4/M)*(3/4/M)=9/(16*M^3) := by field_simp; ring

theorem bothNegative (m d g D : ℝ) (h : d+m ≥ -1) (hh : D ≥ d)
    (hg : 0 ≤ g) : 0 ≤ 1+D+m+g := by linarith

theorem stoppedPass (h T D m : ℝ) (hD : D ≤ m+T) (ht : T≤h) :
    D+1 ≤ 1+m+h := by linarith

theorem stoppedFinal (v p M h : ℝ) (hv : 0<v) (hM : M=0)
    (h0 : v*p ≤ 1+M+h) : p ≤ (1+h)/v :=
  (le_div_iff₀ hv).mpr (by linarith)

theorem reciprocalTail (v h t : ℝ) (ht : 0<t) (hv : 0<v) (hh : h=v/t-1) :
    (1+h)/v = 1/t := by rw [hh]; field_simp;ring

theorem tailPositive (v h t : ℝ) (ht : 0<t) (hh : 0≤h) (hy : t ≤ v/(1+h)) :
    h ≤ v/t-1 := by
  have hy' := (le_div_iff₀ (by linarith : 0<1+h)).mp hy
  have hz : 1+h ≤ v/t := (le_div_iff₀ ht).mpr (by nlinarith)
  linarith

theorem averagedTail (p y w : ℝ) (hp : 0<p) (h : p*y ≤ w) :
    y ≤ w/p := (le_div_iff₀ hp).mpr (by linarith)

theorem tailSplit (a t : ℝ) (ha : a < 1) :
    t+a*t/(1-a) = t/(1-a) := by
  have h : 0<1-a := by linarith
  field_simp;ring

theorem harmonicCorrect (p y : ℝ) (hp : 0<p) (hy : 0<y)
    (h : 1/sqrt y ≤ 4/sqrt p) : p/16 ≤ y := by
  have h' := (div_le_div_iff₀ (by positivity : 0 < sqrt y) (by positivity : 0 < sqrt p)).mp h
  nlinarith [sq_sqrt hp.le,sq_sqrt hy.le,sqrt_nonneg p,sqrt_nonneg y]


theorem momentMin (a b c v : ℝ) (ha : 0<a) :
    c-b^2/a ≤ a*v^2+2*b*v+c := by
  have h : 0 ≤ (a*v+b)^2 := sq_nonneg _
  field_simp
  nlinarith

theorem momentQuotient (h f t : ℝ) (ht : 0<t) (h0 : 1 ≤ h*t)
    (hf : h≤f) : 1/t ≤ f := (div_le_iff₀ ht).mpr (by nlinarith)

theorem kernelZero (v h : ℝ) (hv : v≠0) (h0 : h*v=0) : h=0 :=
  (mul_eq_zero.mp h0).resolve_right hv

theorem rawWindow (a y : ℝ) (ha : a<1)
    (hy : 0≤y) (hk : y≤1-a) : -1 ≤ 2*y/(1-a)-1 ∧ 2*y/(1-a)-1 ≤ 1 := by
  have h1 : 0<1-a := by linarith
  have h2 : 2*y/(1-a)≤2 := (div_le_iff₀ h1).mpr (by linarith)
  have h3 : 0≤2*y/(1-a) := by positivity
  constructor <;> linarith

theorem outsideWindow (a y : ℝ) (ha : a<1)
    (hy : 1-a ≤ y) (hk : y≤1) :
    1 ≤ 2*y/(1-a)-1 ∧ 2*y/(1-a)-1 ≤ (1+a)/(1-a) := by
  have h1 : 0 < 1-a := by linarith
  have h2 : 2 ≤ 2*y/(1-a) := (le_div_iff₀ h1).mpr (by linarith)
  refine ⟨by linarith, ?_⟩
  field_simp; linarith

theorem tailSquare (q x : ℝ) (h : |q| ≤ 2*Real.exp (-2*x)) :
    q^2 ≤ 4*Real.exp (-4*x) := by
  rw [show -4*x = (-2*x)+(-2*x) by ring,Real.exp_add]
  nlinarith [sq_abs q,abs_nonneg q,Real.exp_pos (-2*x)]

theorem joinWindow (x y u v h : ℝ) (hs : 0≤h) (hu : 0≤u)
    (hx : x≤u) (hy : y≤v*h) : x+y≤u+(u+v)*h := by nlinarith

theorem logBudget (s h : ℝ) (hs : 0≤s) (hh : 0≤h) :
    Real.log (1+s+h) ≤ Real.log (1+s)+h := by
  have hp : 0<1+s := by linarith
  have hl : 1+s+h ≤ (1+s)*Real.exp h := by
    linarith [mul_le_mul_of_nonneg_left (Real.add_one_le_exp h) hp.le,mul_nonneg hs hh]
  have hj := Real.log_le_log (by linarith : 0<1+s+h) hl
  rwa [Real.log_mul hp.ne' (Real.exp_pos h).ne',Real.log_exp] at hj

theorem narrowResidual (n k d : ℝ) (hn : 0<n) (hk : 0<k) (hd : 0<d) :
    n*k*(4*Real.exp (-Real.log (4*n*k*d))) = 1/d := by
  rw [Real.exp_neg,Real.exp_log (by positivity : 0<4*n*k*d)]
  field_simp

theorem tailMarkov (x p w : ℝ) (hp : 0 < p)
    (h : x ≤ w*p/2) : x/p ≤ w/2 := (div_le_iff₀ hp).mpr (by linarith)

#print axioms layersCapacity
#print axioms layersSplit
#print axioms orderedFree
#print axioms groupSaving
#print axioms affineStep
#print axioms twoNormals
#print axioms threeCoefficients
#print axioms twoCoefficients
#print axioms oneGap
#print axioms simultaneous
#print axioms oldWalls
#print axioms pickOne
#print axioms twoCells
#print axioms foldedPair
#print axioms foldedContacts
#print axioms phiBudget
#print axioms valleyProbability
#print axioms positiveMass
#print axioms realSite
#print axioms fixedWindow
#print axioms nearSlot
#print axioms mergeSlots
#print axioms oddSkip
#print axioms oddCover
#print axioms gapRight
#print axioms gapLeft
#print axioms countWidths
#print axioms foldedMargin
#print axioms foldedTurn
#print axioms foldedSeparation
#print axioms foldedCount
#print axioms foldedExample
#print axioms thirdSlot
#print axioms threeRatio
#print axioms bothNegative
#print axioms stoppedPass
#print axioms stoppedFinal
#print axioms reciprocalTail
#print axioms tailPositive
#print axioms averagedTail
#print axioms tailSplit
#print axioms harmonicCorrect
#print axioms momentMin
#print axioms momentQuotient
#print axioms kernelZero
#print axioms rawWindow
#print axioms outsideWindow
#print axioms tailSquare
#print axioms joinWindow
#print axioms logBudget
#print axioms narrowResidual
#print axioms tailMarkov

end Slice300
