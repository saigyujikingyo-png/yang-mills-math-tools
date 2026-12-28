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
namespace Canopy245

/- No model of the Wilson integrals in this file. -/


theorem split_law (α β u v : ℝ) (hu : 0 < u) (hv : 0 < v) :
    (α*u)*(v*β)/(u*v) = α*β := by field_simp

theorem stop_mass {ι : Type} (s : Finset ι) (p w : ι → ℝ) (t : ℝ)
    (bad : ∀ i ∈ s, t * p i ≤ w i)
    (b : ∑ i ∈ s, w i ≤ 1) :
    t * ∑ i ∈ s, p i ≤ 1 := by
  rw [Finset.mul_sum]
  exact le_trans (Finset.sum_le_sum bad) b

theorem average_ratio {ι : Type} (s : Finset ι) (p q : ι → ℝ)
    (pos : ∀ i ∈ s, 0 < p i) :
    ∑ i ∈ s, p i * (q i / p i) = ∑ i ∈ s, q i := by
  apply Finset.sum_congr rfl
  intro i hi
  have h := pos i hi
  field_simp

theorem path_pair (a b c d : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) :
    (a*b)/(c*d) / (a*b) = 1/(c*d) := by field_simp

theorem endpoints (u v p q : ℝ) (hu : 0 < u) (hv : 0 < v) (hq : 0 < q) :
    u*p*v / (u*q*v) = p/q := by field_simp

theorem tilted (x y z t j v : ℝ) (a : x ≤ j) (b : y ≤ j)
    (c : -v ≤ z) (d : -v ≤ t) : x+y-z-t ≤ 2*j+2*v := by linarith

theorem inward (x y z t j v : ℝ) (a : -v ≤ x) (b : -v ≤ y)
    (c : z ≤ j) (d : t ≤ j) : -(x+y-z-t) ≤ 2*j+2*v := by linarith

theorem transfer (p q m n j v : ℝ) (h : p ≤ q+2*j+2*v)
    (r : n ≤ m+2*j+2*v) (s : q ≤ n+v) :
    p ≤ m+4*j+5*v := by linarith

theorem open_leg (x y z j v : ℝ) (h : x ≤ y+v)
    (h' : y ≤ z+2*j+2*v) : x ≤ z+2*j+3*v := by linarith

theorem aperture (d u l v : ℝ) (h : d = u+l) (h' : -v ≤ l) :
    u ≤ d+v := by linarith

theorem chain_cost (l f r g t v : ℝ) (e : f+l+r = g+t)
    (a : -v ≤ f) (b : -v ≤ r) :
    l ≤ g+t+2*v := by linarith

theorem remote_cost (u t p z j v : ℝ)
    (e : u = t-p-z) (hu : t ≤ j+2*v) (hp : -v ≤ p) (hz : -v ≤ z) :
    u ≤ j+4*v := by linarith

theorem horizontal (l g t m j b v : ℝ) (a : l ≤ g+t+2*v)
    (a' : t ≤ b+4*v) (h : g ≤ m+4*j+5*v) :
    l ≤ m+b+4*j+11*v := by linarith

theorem extension (f g x y v : ℝ) (a : f = g+x+y)
    (hx : -v ≤ x) (hy : -v ≤ y) : g-2*v ≤ f := by linarith

theorem strip_cost (l g x y z v : ℝ) (a : g = x+y+z+l)
    (hx : -v ≤ x) (hy : -v ≤ y) (hz : -v ≤ z) :
    l-3*v ≤ g := by linarith

theorem total_arms (i l x y a b j v : ℝ) (h : l-5*v ≤ i)
    (eq : i ≤ x+y+2*j+2*v)
    (hp : x ≤ a+2*j+3*v) (hm : y ≤ b+2*j+3*v) :
    l ≤ a+b+6*j+13*v := by linarith

theorem both_low (l x y b j v : ℝ) (h : l ≤ x+y+6*j+13*v)
    (hx : x ≤ b) (hy : y ≤ b) : l ≤ 2*b+6*j+13*v := by linarith

theorem charge (x y a e : ℝ) (h : max a x + y ≤ 2-e)
    (he : 0 < e) :
    max a x + e/3 + (y+e/3) < 2 := by linarith

theorem initial_score (r s a b j v : ℝ)
    (h : a+b-r-s ≤ 2*j+2*v) : a+b ≤ r+s+2*j+2*v := by linarith

theorem affinity_control (x y h e : ℝ)
    (a : h ≤ y+e) (pos : 0 ≤ h) (he : 0 ≤ e) (b : y ≤ 1) (hy : 0 ≤ y)
    (ch : y^2 ≤ 1-x) (hh : h ≤ 1) : x ≤ 1-h^2+2*e := by
  have hv : h^2 - y^2 ≤ e*(h+y) := by
    nlinarith [mul_le_mul_of_nonneg_right (sub_le_iff_le_add'.mpr a) (add_nonneg pos hy)]
  nlinarith [mul_nonneg he (show 0 ≤ 2-h-y by linarith)]

theorem kernel_bound (m z c x y : ℝ)
    (h : m ≤ z)
    (hs : z ≤ c*x*y) : m ≤ c*x*y := le_trans h hs

theorem earliness (n j : ℝ) (h : j ≤ (n+1)/2) (n0 : 1 < n) :
    2*(n-1)/(n-j+1) ≤ 4 := by
  apply (div_le_iff₀ (show 0 < n-j+1 by linarith)).mpr
  linarith

theorem exact_site (n j : ℝ) (hj : j ≤ n) :
    (1/(n-j+1))/(1/(2*(n-1))) = 2*(n-1)/(n-j+1) := by
  have h := show 0 < n-j+1 by linarith
  field_simp

theorem error_mass (n j : ℝ) (h1 : j ≤ n) :
    2*(n-1)/(n-j+1) ≤ 4 ↔ 2*j ≤ n+3 := by
  rw [div_le_iff₀ (show 0 < n-j+1 by linarith)]
  constructor <;> intro h2 <;> linarith

theorem late_ratio (n : ℝ) :
    (1:ℝ) / (1 / (n-1)) = n-1 := by
  field_simp

theorem smaller_release (t : ℚ) :
    2*t+2*t+t = 5*t ∧ 5*t+2*t+2*(t+2*t) = 13*t := by
  constructor <;> ring

#print axioms split_law
#print axioms stop_mass
#print axioms average_ratio
#print axioms path_pair
#print axioms endpoints
#print axioms tilted
#print axioms inward
#print axioms transfer
#print axioms open_leg
#print axioms aperture
#print axioms chain_cost
#print axioms remote_cost
#print axioms horizontal
#print axioms extension
#print axioms strip_cost
#print axioms total_arms
#print axioms both_low
#print axioms charge
#print axioms initial_score
#print axioms affinity_control
#print axioms kernel_bound
#print axioms earliness
#print axioms exact_site
#print axioms error_mass
#print axioms late_ratio
#print axioms smaller_release

end Canopy245
