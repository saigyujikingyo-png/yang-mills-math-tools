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

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Strain242

/- No model of the Wilson integrals in this file. -/

open Finset
variable {ι κ : Type*}



section Regroup

theorem switchBound (full base side gap : ℝ) (h : full = base + side - gap)
    (hg : 0 ≤ gap) : full ≤ base + side := by linarith

theorem oneColumn (hc he b : ℝ) (h : he ≤ hc + b) : he - b ≤ hc := by linarith

theorem liftToJoint (q whole w one b : ℝ)
    (e : whole = w + one - b) : whole - (one - q*b) = w + (q-1)*b := by
  rw [e]
  ring

theorem pairedRatio (j k x y l r : ℝ)
    (h : j = x + y + l + r) (h' : k = l + r) : j - k = x + y := by linarith

theorem changeBase (allD f fl fr a : ℝ) (h : allD ≤ a) (h1 : f ≤ fl) (h2 : 0 ≤ fr) :
    allD + f - fl - fr ≤ a := by linarith

theorem strain (q a j d dc du dw m i : ℝ)
    (h1 : d ≤ dc + a) (h2 : dc ≤ du) (h3 : du ≤ dw + (q-1)*a)
    (h4 : dw ≤ m + (q-1)*(a+j)) (h5 : m ≤ i + q*a) :
    d ≤ i + (3*q-1)*a + (q-1)*j := by linarith

theorem charge (q a j d dc du dw m i b : ℝ)
    (h1 : d ≤ dc + a) (h2 : dc ≤ du) (h3 : du ≤ dw + (q-1)*b)
    (h4 : dw ≤ m + (q-1)*(a-b+j)) (h5 : m ≤ i + q*(a-b))
    (hq : 0 ≤ q) (hb : 0 ≤ b) : d ≤ i + 2*q*a + (q-1)*j := by nlinarith

theorem reflectCost (q n h j s : ℝ) (hq : 0 < q) (hn : 1 < n)
    (e : (q-1)*(n-1)*h ≤ q*s+(q-1)*j) :
    (1-1/q)*h - (q-1)*j/(q*(n-1)) ≤ s/(n-1) := by
  have hn' : 0 < n-1 := by linarith
  field_simp
  linarith

theorem retain (a x d b : ℝ) (e : a ≤ x) (h : b ≤ d) :
    a - d ≤ x - b := by linarith

theorem doubleLow (p loss ζ : ℝ) (hp : ζ * 2 ≤ p^2)
    (h : loss ≤ ζ) : ζ ≤ p^2 - loss := by linarith

end Regroup

section Selected

theorem bridgeSign (p b a d : ℝ) (hp : 1 ≤ p) (hb : 0 ≤ b)
    (h : d ≤ p*(a-b)) : b + d ≤ p*a := by nlinarith

theorem halfNode (x y a : ℝ) :
    x - (1-a)*(x-y) = a*x+(1-a)*y := by ring

theorem isolated (x y : ℝ) : x - (1-0:ℝ)*(x-y) = y := by ring

theorem ends (x y : ℝ) : x - (1-1/2:ℝ)*(x-y) = (x+y)/2 := by ring

theorem replace (i j d r t s y z b : ℝ) (h : i = j + r - d)
    (hd : d = y - z + b) (hj : j = t + s) :
    i = t + s + r - y + z - b := by linarith

theorem net (m u c e ce b d t g a r : ℝ)
    (h : m = t + u - c + r - (a - g + t - ce))
    (ha : u - a = e - b - d) :
    m = e-b-d-c+r+g+ce := by linarith

theorem pathLedger (p i t j k a w m b d : ℝ)
    (h1 : t-j-k-b-d ≤ m)
    (h2 : m ≤ i+3*a+w) (h3 : b+d ≤ p*a) :
    t-j-k-(p+3)*a-w ≤ i := by linarith

theorem tiltPrice (t j k j' k' p a w i : ℝ)
    (e : t-j-k-(p+3)*a-w ≤ i)
    (e1 : j ≤ j'+a) (e2 : k ≤ k'+a) :
    t-j'-k'-i-w ≤ (p+5)*a := by linarith

theorem entropySwitch (d i h f x y : ℝ) (e : i = h + d + f - x - y) :
    i - d = h + f - x - y := by linarith

theorem absorbCost (a d i h f x y : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 1)
    (hf : 0 ≤ f) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (e : i = h + d + f - x - y) :
    a*h-x-y ≤ a*(i-d) := by
  rw [e]
  nlinarith [mul_nonneg ha hf, mul_nonneg (sub_nonneg.mpr ha') (add_nonneg hx hy)]

theorem overlapCost (i w b j k t a : ℝ) (h : t-b-j-k ≤ i+3*a+w)
    (hb : b ≤ a) (hj : j ≤ a) (hk : k ≤ a) :
    t-i-w ≤ 6*a := by linarith

theorem twoPowers (v t a h k : ℝ)
    (he : t - k - (v-1)*h ≤ a) (h1 : 0 ≤ h) : t ≤ a + k + v*h := by
  linarith

end Selected

section Angle
theorem shorter (a b c d s : ℝ) (ha : -s ≤ a) (hb : -s ≤ b)
    (hc : c ≤ s) (hd : d ≤ s) : -4*s ≤ a+b-c-d := by linarith

theorem compareRates (a b c : ℝ) (h1 : c ≤ b) (h2 : b-a ≤ c/2) :
    c/2 ≤ a := by linarith

theorem fixedTransfer (a b c s : ℝ)
    (h1 : b-4*s ≤ a) : b-4*s ≤ max a c := by
  exact le_trans h1 (le_max_left _ _)

theorem tailLoss (c t b a : ℝ) (h : b ≤ a+2*(1+c)*t) (h2 : c*t ≤ t) :
    b ≤ a+4*t := by linarith

theorem slope (x n L e C α : ℝ) (h : C*α ≤ e/4)
    (hl : L = α*n) (hp : 0 ≤ n*L)
    (hx : e*n*L-C*L^2 ≤ x) : 3*e*n*L/4 ≤ x := by
  have h1 := mul_le_mul_of_nonneg_right h hp
  have h2 : C*L^2 = C*α*(n*L) := by rw [hl]; ring
  linarith

theorem edgeLower (p c : ℝ) (h : c = 0 ∨ c = 1 ∧ 2 ≤ p) (hp : p ≥ 1) :
    1 ≤ p-c := by
  rcases h with hz | ⟨ho,hh⟩ <;> linarith

theorem refineMoment (e δ n : ℝ) (h : 2*δ*n ≤ e) :
    δ*n ≤ e - δ*n := by linarith

theorem hit (x y t : ℝ) (h : t ≤ x + y) :
    t ≤ 2*max x y := by linarith [le_max_left x y, le_max_right x y]

theorem intersection (s n δ p : ℝ) (h : 2*δ*n ≤ s)
    (h' : s ≤ δ*n+n*p) : δ*n ≤ n*p := by linarith

theorem masks (n : ℕ) : 4^n * (4^n : ℕ) = 16^n := by
  rw [← mul_pow]; norm_num

theorem reflectedRate (i j δ e n L : ℝ) (h : δ*e*n*L/2 ≤ i+j)
    (hi : i ≤ δ*e*n*L/5) (hj : j ≤ δ*e*n*L/5) : δ*e*n*L ≤ 0 := by
  linarith

theorem jointPrice (a b c u v d t : ℝ)
    (e : a = b+c-d+u-v) (h : a ≤ t) :
    b+c+u ≤ t+d+v := by linarith

theorem cutEntropy (x y z u j : ℝ) (he : x-y = z-u) (h : y ≤ j) :
    x-j ≤ z-u := by linarith

theorem flagCost (n d N : ℝ) (hn : 0 < n) (h : n*d ≤ N) :
    d ≤ N/n := by rw [le_div_iff₀ hn]; linarith

end Angle

section Fixed
theorem returnIdentity (S Q x y K : ℝ) (hs : 0 < S) (hx : 0 < x) (hy : 0 < y)
    (hk : 0 < K) : S*Q/K * (K/(S/(x*y))) = x*Q*y := by field_simp

theorem exactTrace [Fintype ι] (S R : ι → ι → ℝ) (u : ι → ℝ) (K : ℝ)
    (hu : ∀ i, 0 < u i) (hs : ∀ i j, 0 < S i j) (hk : 0 < K)
    (h : ∑ i, ∑ j, u i * R i j * u j ≤ 1) :
    ∑ i, ∑ j, S i j * R i j / K * (K / (S i j / (u i * u j))) ≤ 1 := by
  calc
    _ = ∑ i, ∑ j, u i * R i j * u j := by
      apply Finset.sum_congr rfl
      intro i _
      apply Finset.sum_congr rfl
      intro j _
      exact returnIdentity _ _ _ _ _ (hs i j) (hu i) (hu j) hk
    _ ≤ 1 := h

theorem oneStripCost (s h t j b c i u f : ℝ)
    (e : s-i-u-4*t-j ≤ b+c)
    (hl : h-t ≤ s) (hb : i ≤ t+f) (hu : u ≤ t+f) :
    h-7*t-j-2*f ≤ b+c := by linarith

theorem cycleCost (p k s c t i : ℝ)
    (h : p*(k-s)-p*s-c*k-t ≤ i) : (p-c)*k-2*p*s-t ≤ i := by linarith

theorem rates (v a b : ℝ) (h : a ≤ 2*v*b) : a+b ≤ (2*v+1)*b := by linarith

theorem jointCut (z a b c d : ℝ) (h : a-b=c-d) (hb : b ≤ z) (hd : -z ≤ d) :
    a-2*z ≤ c := by linarith

theorem candidate (x y b r : ℝ) (h : x ≤ y + Real.sqrt r)
    (hb : y+b ≤ x) (hr : 0 ≤ r) (hp : 0 ≤ b) : b^2 ≤ r := by
  nlinarith [Real.sq_sqrt hr]

end Fixed

#print axioms switchBound
#print axioms oneColumn
#print axioms liftToJoint
#print axioms pairedRatio
#print axioms changeBase
#print axioms strain
#print axioms charge
#print axioms reflectCost
#print axioms retain
#print axioms doubleLow
#print axioms bridgeSign
#print axioms halfNode
#print axioms isolated
#print axioms ends
#print axioms replace
#print axioms net
#print axioms pathLedger
#print axioms tiltPrice
#print axioms entropySwitch
#print axioms absorbCost
#print axioms overlapCost
#print axioms twoPowers
#print axioms shorter
#print axioms compareRates
#print axioms fixedTransfer
#print axioms tailLoss
#print axioms slope
#print axioms edgeLower
#print axioms refineMoment
#print axioms hit
#print axioms intersection
#print axioms masks
#print axioms reflectedRate
#print axioms jointPrice
#print axioms cutEntropy
#print axioms flagCost
#print axioms returnIdentity
#print axioms exactTrace
#print axioms oneStripCost
#print axioms cycleCost
#print axioms rates
#print axioms jointCut
#print axioms candidate

end Strain242
