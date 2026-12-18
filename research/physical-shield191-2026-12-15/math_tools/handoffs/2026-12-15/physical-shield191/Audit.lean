import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Window191

theorem subset_count (m p : ℝ) :
    1 + (p-1)+(m-1)+(m-1)*(p-1) = m*p := by ring

theorem relative_pair (a b c z : ℝ)
    (hx : a ≤ b+c) (hy : c ≤ z) : a ≤ b+z := by linarith

theorem cross_sum (m p u a b c d e : ℝ)
    (ha : a ≤ b + (p-1)*c)
    (hb : b ≤ u+(m-1)*d)
    (hc : c ≤ e)
    (hp : 1 ≤ p) :
    a ≤ u+(m-1)*d+(p-1)*e := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hp)
    (sub_nonneg.mpr hc)]

theorem cross_charge (m p x t h : ℝ) :
   (x+t) + (p-1)*(h+t) + (m-1)*(h+t) + (m-1)*(p-1)*t =
   x + m*p*t + (m+p-2)*h := by ring

theorem event_bound (a j s t n c : ℝ)
    (hn : 0 < n) (hs : s ≤ t) (ha : a ≤ j+n*s+c) :
    ¬ j < a-n*t-c := by
  nlinarith [mul_nonneg hn.le (sub_nonneg.mpr hs)]

theorem trim (p q : ℝ) (h : 2*q ≤ p) :
    p ≤ 2*(p-q) := by linarith

theorem lower_density (j v z x y l : ℝ) (hx : x ≤ l) (hy : y ≤ l)
    (hj : j=v+z+x+y) : j-2*l-z ≤ v := by linarith

theorem likelihood (r q v l : ℝ) 
    (h : v ≤ q) (hg : r ≤ v + l) : r ≤ q + l := by linarith

theorem row_budget (n u s l t x : ℝ)
    (h : t ≥ n*(u-2*s-l)-x) :
    t-n*s-2*l ≥ n*(u-3*s-l)-x-2*l := by linarith

theorem anchor (j v y q c s l : ℝ)
    (hj : j ≥ v-y-2*l) (hy : y ≤ q+s)
    (hq : q ≤ c+l) : j ≥ v-c-3*l-s := by linarith

theorem one_anchor (n m p u s l : ℝ) :
    (n-1)*(u-2*s-l) - (n+2)*s - (m+p+1)*l =
    (n-1)*u -3*n*s - (n+m+p)*l := by ring

theorem row_combine (x y l a b : ℝ)
    (hx : x ≥ a-y-l) (hy : y ≤ b) : x ≥ a-b-l := by linarith

theorem nearly_full (q e : ℝ) (he : q^2=e) :
    (1-q)^2-e=1-2*q := by nlinarith

theorem positive_cut (u r l c : ℝ)
    (hr : r ≥ u) (hc : c ≥ r-l) : c+l ≥ u := by linarith

theorem signed_error (x y e d m : ℝ) (h : x-d*m ≤ y+e)
    (hz : y=0) : x ≤ e+d*m := by linarith

theorem signed_ratio (m c a t : ℝ)
    (h : 0 ≤ m) (hc : c ≤ t)
    (he : a ≤ c*m) : a ≤ t*m := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hc) h]

theorem signed_rank (p e r z c : ℝ) (h : p ≤ c+e) (hu : c ≤ r*z) :
    p ≤ e+r*z := by linarith

theorem local_project (x y e : ℝ) (h : x ≤ y+e) (hw : 0 ≤ e)
    (hy : 0 ≤ y) (hx : 0 ≤ x) : x^2 ≤ (y+e)^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h)
    (show 0 ≤ y+e+x by linarith)]

theorem event_square (x y d z : ℝ)
    (hy : 0 ≤ y) (h : y^2 ≤ d^2) (hd : 0 ≤ d) (hx : x ≤ z+y) :
    x ≤ z+d := by nlinarith

theorem choose_earliest (p b k u : ℝ) (hp : b ≤ p) (hu : 0 ≤ u) :
    (k-b)*u ≥ (k-p)*u := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hp) hu]

theorem cover_unselected (a b k u t l : ℝ)
    (hx : a ≥ (k-b)*u-t)
    (hy : l ≥ b*u) : a+l ≥ k*u-t := by linarith

theorem group_anchor (d b m u s a z : ℝ)
    (h : a ≥ (d-b)*u - z) (hs : z ≤ d*s)
    (hu : 0 ≤ u) (hb : b ≤ m) :
    a ≥ (d-m)*u-d*s := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hb) hu]

theorem product_grid (n m p u : ℝ) :
    (m*p-p)*(n^2*u) = (m-1)*p*n^2*u := by ring

theorem no_low_rank (x l d u t : ℝ)
    (hl : l ≤ (1-t)*d*u) (hx : x+l ≥ d*u - t*d*u/2) :
    x ≥ t*d*u/2 := by linarith

theorem same_row (m p q : ℝ) :
    m*(p*q)+(m*p-1)*q=(2*m*p-1)*q := by ring

theorem many_y (m p q : ℝ) :
    m*p*q - m*(p*q)=0 := by ring

#print axioms subset_count
#print axioms relative_pair
#print axioms cross_sum
#print axioms cross_charge
#print axioms event_bound
#print axioms trim
#print axioms lower_density
#print axioms likelihood
#print axioms row_budget
#print axioms anchor
#print axioms one_anchor
#print axioms row_combine
#print axioms nearly_full
#print axioms positive_cut
#print axioms signed_error
#print axioms signed_ratio
#print axioms signed_rank
#print axioms local_project
#print axioms event_square
#print axioms choose_earliest
#print axioms cover_unselected
#print axioms group_anchor
#print axioms product_grid
#print axioms no_low_rank
#print axioms same_row
#print axioms many_y

end Window191
