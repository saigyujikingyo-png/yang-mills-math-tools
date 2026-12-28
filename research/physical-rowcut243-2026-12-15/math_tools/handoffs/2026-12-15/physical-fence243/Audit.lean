import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset

/- Algebra for FEN. The heat kernel, geometric disintegration and limits
   are in README.md. The variables in the first three lemmas are log densities. -/
noncomputable section
namespace Fence243
open Finset

theorem crossed (w e x y xy xa xb ya yb xab yab xya xyb : ℝ) :
    w+e-xab-yab =
      (w+xy-xya-xyb)+(xya+e-xa-ya)+(xyb+e-xb-yb)
      -(xy+e-x-y)-(xab+x-xa-xb)-(yab+y-ya-yb) := by ring

theorem expose (w e xab yab ab la lay xb : ℝ) :
    (w+e-xab-yab)-(w+ab-xb-lay) =
      (lay+e-la-yab)+(xb+la-xab-ab) := by ring

theorem timeCap (xy f x y xym fm xm ym : ℝ) :
    (xy+f-x-y)-(xym+fm-xm-ym) =
    (xm+f-x-fm)-(xym+y-xy-ym) := by ring

theorem chamber (h s δ r : ℝ) (hd : 0 < δ)
    (ha : h/2 + 2*δ < s) (hb : s < 2-h/2-2*δ) (hr : r ≤ h/2 + δ) :
    r < s ∧ s < 2-r := by constructor <;> linarith

theorem cutExistence (h : ℝ) (ha : h < 2) : h/2 < 2 - h/2 := by linarith

theorem crossEstimate (t d u v w l r i e f : ℝ)
    (he : t = d+u+v-w-l-r) (hf : t-i=e+f)
    (hw : 0 ≤ w) (hl : 0 ≤ l) (hr : 0 ≤ r)
    (he' : 0 ≤ e) (hf' : 0 ≤ f) : i ≤ d+u+v := by linarith

theorem paidTime (i j t q r s : ℝ) (he : i-j=t-q-r-s)
    (hq : 0 ≤ q) (hr : 0 ≤ r) (hs : 0 ≤ s) : i ≤ j+t := by linarith

theorem tiltCorrection (x y z f a : ℝ) (h : x ≤ z) (hy : y ≤ a)
    (hf : 0 ≤ f) : x+y-z-f ≤ a := by linarith

theorem projectDensity (m joint fine coarse fineSum coarseSum : ℝ)
    (hc : joint = fine-coarse) :
    ((m-1)*fine-fineSum)-((m-1)*coarse-coarseSum) =
      (m-1)*joint-(fineSum-coarseSum) := by rw [hc]; ring

theorem omittedCancel (n k z a b c d : ℝ) (hn : 1 ≤ n)
    (hk : k ≤ a) (hz : z ≤ a) (hb : b ≤ c) (hd : k ≤ d) :
    n*k+z+b-(c+d) ≤ n*a := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hn) (sub_nonneg.mpr hk)]

theorem fullCost (n a r t k l : ℝ) (hn : 0 ≤ n) (hr : r ≤ a)
    (ht : t ≤ a) (hk : k ≤ a) (hl : l ≤ n*a) :
    n*(r+t+k)+l ≤ 4*n*a := by
  nlinarith [mul_le_mul_of_nonneg_left hr hn, mul_le_mul_of_nonneg_left hk hn,
    mul_le_mul_of_nonneg_left ht hn]

theorem frameCost (n a r k l : ℝ) (hn : 0 ≤ n) (hr : r ≤ a)
    (hk : k ≤ a) (hl : l ≤ n*a) :
    n*(r+k)+l ≤ 3*n*a := by
  nlinarith [mul_le_mul_of_nonneg_left hr hn, mul_le_mul_of_nonneg_left hk hn]

theorem takeThreshold (m a b w c : ℝ) (hm : 1 < m) (ha : a ≤ b)
    (hw : b+w < (m-1)*c) : w < (m-1)*c-a ∧ 0 < 4*m-4 := by
  constructor <;> linarith

theorem eachColumn {ι : Type*} (S : Finset ι) (u v : ι → ℝ)
    (h : ∀ i ∈ S, u i ≤ v i) : ∑ i ∈ S, u i ≤ ∑ i ∈ S, v i := by
  exact Finset.sum_le_sum h

theorem pivotSum {ι : Type*} (S : Finset ι) (g k b : ι → ℝ)
    (c p : ℝ) (h : ∀ i ∈ S, c ≤ g i+k i+b i+p) :
    (S.card:ℝ)*c ≤ ∑ i ∈ S, g i + ∑ i ∈ S, k i + ∑ i ∈ S, b i + (S.card:ℝ)*p := by
  have a := Finset.sum_le_sum h
  simpa [Finset.sum_add_distrib, nsmul_eq_mul] using a

#print axioms crossed
#print axioms expose
#print axioms timeCap
#print axioms chamber
#print axioms cutExistence
#print axioms crossEstimate
#print axioms paidTime
#print axioms tiltCorrection
#print axioms projectDensity
#print axioms omittedCancel
#print axioms fullCost
#print axioms frameCost
#print axioms takeThreshold
#print axioms eachColumn
#print axioms pivotSum
end Fence243
