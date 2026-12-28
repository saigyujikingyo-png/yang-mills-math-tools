import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Group
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic

/- PRN finite identities and bounds. The field integrals, transfer spectra,
   forest disintegration, and asymptotic statements are proved in the text. -/
noncomputable section
namespace Prune244
open Finset
variable {ι G : Type*} [Group G]

theorem growEdge (p u v : G) : p*u*(v⁻¹*p*u)⁻¹ = v := by group

theorem gaugePath (p q r a b : G) :
    (p*a*q⁻¹)*(q*b*r⁻¹) = p*(a*b)*r⁻¹ := by group

theorem joinCaps (top middle bottom : G) :
    (bottom*middle⁻¹)*(middle*top⁻¹) = bottom*top⁻¹ := by group

theorem trail (d e p q u v : G) :
    (d*p*u*q⁻¹*e⁻¹)*(e*q*v) = d*p*(u*v) := by group

theorem forestInfo {z xz yz xyz : ℝ}
    (h : xyz = 0) (hx : xz = 0) (hy : yz = 0) (hz : z = 0) :
    xyz + z - xz - yz = 0 := by linarith

theorem lossAtTest (s : Finset ι) (p q : ι → ℝ) (c : ℝ)
    (h : ∀ i ∈ s, p i ≤ c * q i) :
    ∑ i ∈ s, p i ≤ c * ∑ i ∈ s, q i := by
  rw [mul_sum]
  exact sum_le_sum h

theorem detector {l a b d e c : ℝ}
    (h : l ≤ a+b) (ha : a ≤ d) (hb : b ≤ c*e) :
    l ≤ d + c*e := by linarith

theorem noHitSecond (n p r : ℝ) :
    n*p + n*(n-1)*p^2*r - (n*p)^2 =
      n*p + (n*p)^2*(r-1) - n*p^2*r := by ring

theorem noHitUpper (n p r : ℝ) (hn : 0 ≤ n) (hr : 0 ≤ r) :
    n*p + n*(n-1)*p^2*r - (n*p)^2 ≤ n*p + (n*p)^2*(r-1) := by
  rw [noHitSecond]
  exact sub_le_self _ (by positivity)

theorem halfTail (m x : ℝ) (hm : 0 ≤ m) (hx : x ≤ m/2) :
    m^2 ≤ 4*(x-m)^2 := by
  nlinarith [mul_nonneg (show 0 ≤ m-2*x by linarith)
    (show 0 ≤ 3*m-2*x by linarith)]

theorem fixedPointMean (s : Finset ι) (p f : ι → ℝ) (m : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hf : ∀ i ∈ s, m/2 ≤ f i)
    (h : ∑ i ∈ s, p i * f i ≤ 1) :
    m * ∑ i ∈ s, p i ≤ 2 := by
  have h' : ∑ i ∈ s, p i * (m/2) ≤ ∑ i ∈ s, p i * f i :=
    sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hf i hi) (hp i hi)
  rw [← sum_mul] at h'
  linarith

theorem capCharge {d f a v : ℝ} (h : d = f+a) (ha : -v ≤ a) :
    f ≤ d+v := by linarith

theorem returnBound {d z s b : ℝ} (hz : 1 ≤ z)
    (h : d*z ≤ s+b) (hd : 0 ≤ d) :
    d ≤ s+b := by nlinarith

theorem tvLow {x y t : ℝ} (h : x ≤ t*y) :
    (1-t)*y ≤ y-x := by linarith

theorem marginLog {a b c d v : ℝ} (ha : -v ≤ a) (hb : -v ≤ b)
    (hc : c ≤ v) (hd : d ≤ v) : -4*v ≤ a+b-c-d := by linarith

theorem shiftHigh {p q k b v : ℝ} (hq : q ≤ b)
    (h : -4*v ≤ k) (hp : q = p+k) : p ≤ b+4*v := by linarith

theorem pathRatio {x y z t v : ℝ} (hu : x-z ≤ v) (hl : -v ≤ y-t) :
    x+t-y-z ≤ 2*v := by linarith

theorem prepay {full keep x y e : ℝ} (h : full = x+y+keep)
    (hx : x ≤ 2*e) (hy : y ≤ 2*e) : full ≤ keep+4*e := by linarith

theorem holeSum {l z a b c d v : ℝ} (h : l-z = a+b-c-d)
    (ha : a ≤ v) (hb : b ≤ v) (hc : -v ≤ c) (hd : -v ≤ d) :
    l ≤ z+4*v := by linarith

theorem upperMoment {r β j : ℝ} (hβ : 0 < β) (hj : 1 ≤ j)
    (hr : 0 ≤ r) (h : (2*j+1)*r ≤ 2*β*(1-r)) :
    r ≤ 2*β/(2*β+3) := by
  rw [le_div_iff₀ (by positivity : 0 < 2*β+3)]
  nlinarith

theorem firstMode {r β e : ℝ} (h : 3*r = β*(2*(1-r)-e)) :
    (2*β+3)*(1-r) = 3+β*e := by linarith

theorem layerWeight {z c μ : ℝ} (hz : 0 < z) (h : c ≤ z*μ) :
    c/z ≤ μ := by rw [div_le_iff₀ hz]; linarith

theorem rateWindow {s α : ℝ} (hα : 0 < α) (hs : s < 2*α/3) :
    0 < 2-3*s/α := by
  rw [sub_pos, div_lt_iff₀ hα]
  linarith

theorem traceWindow {α : ℝ} (ha : 0 < α) (hb : α < 3) :
    2 < 6/α := by rw [lt_div_iff₀ ha]; linarith

theorem rankCost (s : Finset ι) (w : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hu : ∀ i ∈ s, w i ≤ 1) :
    ∑ i ∈ s, w i ^ 2 ≤ ∑ i ∈ s, w i := by
  apply sum_le_sum
  intro i hi
  nlinarith [hw i hi, hu i hi]

#print axioms growEdge
#print axioms gaugePath
#print axioms joinCaps
#print axioms trail
#print axioms forestInfo
#print axioms lossAtTest
#print axioms detector
#print axioms noHitSecond
#print axioms noHitUpper
#print axioms halfTail
#print axioms fixedPointMean
#print axioms capCharge
#print axioms returnBound
#print axioms tvLow
#print axioms marginLog
#print axioms shiftHigh
#print axioms pathRatio
#print axioms prepay
#print axioms holeSum
#print axioms upperMoment
#print axioms firstMode
#print axioms layerWeight
#print axioms rateWindow
#print axioms traceWindow
#print axioms rankCost
end Prune244
