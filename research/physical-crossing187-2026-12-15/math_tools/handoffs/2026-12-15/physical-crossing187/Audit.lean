import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Crossing187





theorem slope (A B C D : ℝ) (h : A + (1/2:ℝ)*B = C + (1/2:ℝ)*D)
    (k : A + (1/4:ℝ)*B = C + (1/4:ℝ)*D) : B = D := by linarith

theorem expansion (a b c d : ℝ) :
    (a + b)*(c + d) - a*c = (a+b)*d + b*c := by ring

theorem inv_step (x y e z : ℝ) (hz : 0 < z) (h : y = z*x+e) :
    x = y/z - e/z := by field_simp; linarith

theorem telescope (a b c d : ℝ) :
    a*b*c*d - 1 = (a-1)*b*c*d+(b-1)*c*d+(c-1)*d+(d-1) := by ring

theorem rank_loss (a b c : ℝ) :
    2*a^2 + 2*b^2 - (a+b)^2 + c^2 = (a-b)^2+c^2 := by ring

theorem replace_both (a b c d : ℝ) :
    a*b - c*d = a*(b-d)+(a-c)*d := by ring

theorem mul_error (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by nlinarith [sq_nonneg (a-b)]

theorem marginal_error (x y z : ℝ) (e : ℝ)
    (h : x - y ≤ e) (k : y-z ≤ e) : x-z ≤ 2*e := by linarith

theorem heat_intercept (p x w : ℝ) :
    x*p + (w-1)*(x*p-1)=1+w*(x*p-1) := by ring

theorem shell_split (x y z : ℝ) :
    x*y-z = (x-1)*y+(y-z) := by ring

theorem fixed_drop (a b c : ℝ) (hc : 0 ≤ c) (h : a+c-b ≤ 1) :
    a-b ≤ 1 := by linarith

theorem bayes (a b t : ℝ) (ht : 0 ≤ t) (ht' : t ≤ 1) :
    min a b ≤ a*(1-t)+b*t := by
  rcases le_total a b with h|h
  · rw [min_eq_left h]; nlinarith
  · rw [min_eq_right h]; nlinarith

theorem optimal (a b : ℝ) :
    a*(1-(if a ≤ b then (0:ℝ) else 1))+b*(if a ≤ b then 0 else 1) = min a b := by
  by_cases h : a ≤ b
  · simp [h]
  · simp [h,min_eq_right (le_of_not_ge h)]

theorem positive_gap (a b : ℝ) :
    a - min a b = max (a-b) 0 := by
  rcases le_total a b with h|h
  · rw [min_eq_left h,max_eq_right (by linarith : a-b ≤ 0)]; ring
  · rw [min_eq_right h,max_eq_left (by linarith : 0 ≤ a-b)]

theorem couple (p q r s : ℝ) (hp : 0 < p) (hq : 0 < q) :
    min p q * (r/p)*(s/q)*p*q = min p q*r*s := by field_simp

theorem cap (a b c t : ℝ) (ha : 0 ≤ a) (hb : 0 < b) (hc : c ≤ b)
    (ht : 0 ≤ t) : c*(a/b)*t ≤ a*t := by
  have hh : c*(a/b) ≤ a := by
    rw [← mul_div_assoc, div_le_iff₀ hb]
    nlinarith
  exact mul_le_mul_of_nonneg_right hh ht

theorem split_bound (d r n b e : ℝ) (hb : 0 ≤ b) (h : r+b-n ≤ e)
    (hd : d = r+n) : d ≤ 2*n+e := by linarith

theorem entropy_square (p : ℝ) (hp : 0 ≤ p) (hk : p ≤ 1) :
    p^2 ≤ p := by nlinarith

theorem prior_count (p : ℝ) (h : p ≤ 1/2) :
    (p-1)^2 ≥ 1/4 := by nlinarith [sq_nonneg (p-1/2)]

theorem prior_weight (p e : ℝ) (h : 1/2 ≤ p) (h0 : 0 ≤ e) (h1 : e ≤ 1) :
    e^2 ≤ 2*p*e := by nlinarith

theorem collision_lo (p : ℝ) (hp : 0 ≤ p) (hk : p ≤ 1) :
    min p (1-p) ≤ 2*p*(1-p) := by
  rcases le_total p (1-p) with h|h
  · rw [min_eq_left h]; nlinarith
  · rw [min_eq_right h]; nlinarith [mul_nonneg (sub_nonneg.mpr (show 1 ≤ 2*p by linarith)) (sub_nonneg.mpr hk)]

theorem collision_hi (p : ℝ) (hp : 0 ≤ p) :
    2*p*(1-p) ≤ 2*min p (1-p) := by
  rcases le_total p (1-p) with h|h
  · rw [min_eq_left h]; nlinarith
  · rw [min_eq_right h]; nlinarith [sq_nonneg (1-p)]

theorem two_branches (p q : ℝ) :
    2*p*(1-p)-2*q*(1-q)=2*(p-q)*(1-2*p)+2*(p-q)^2 := by ring

theorem majority (p : ℝ) (h : 0 ≤ p) :
    p^3+3*p^2*(1-p) ≤ 3*p^2 := by nlinarith [pow_nonneg h 3]

theorem lost_subset (a b d u v : ℝ) (h : d ≤ a+b) (h1 : a ≤ u)
    (h2 : b ≤ v) : d ≤ u+v := by linarith

theorem exponent (x t z : ℝ) (h : t ≤ x/8) (hz : z ≤ 1)
    (ht : 0 < t) : 2*t-x ≤ -(t*z/2) := by nlinarith

theorem tilt (t z k : ℝ) (h0 : 0 < t) (h : t ≤ z/16)
    (hk : k ≤ t*z/16) : 2*t^2+2*k ≤ t*z/4 := by nlinarith

theorem halfPower (e t : ℝ) (h : t < 2*e) : t/2 < e := by linarith

theorem cube (n q : ℝ) :
    (n+q)^3-n^3=3*n^2*q+3*n*q^2+q^3 := by ring

theorem corner (x y : ℝ) : 4*((1/2-x)-(1/4-x))*y = y := by ring

theorem signed_slope (a b c d e f u v w z M : ℝ)
    (p : a-b = u/4+e) (q : c-d = v/4+f)
    (r : a-c ≤ M) (s : d-b ≤ M) (y : -e ≤ w) (x : f ≤ z) :
    u-v ≤ 4*(2*M+w+z) := by linarith

theorem two_openings (a b c d e : ℝ) (h1 : a-b ≤ e) (h2 : b-c ≤ e)
    (h3 : c-d ≤ e) : a-d ≤ 3*e := by linarith

theorem cancellation (a b c d : ℝ) : (a+b)-(a+c)-d=b-c-d := by ring

theorem characters (a b c d e f g h : ℝ) :
    ((a-b)+(c-d)+(e-f)+(g-h))/8 - (a-b)/8 =
       ((c-d)+(e-f)+(g-h))/8 := by ring

theorem unsigned_count (u v h k : ℝ) (z : u+h = v+k) : u-v=k-h := by linarith

#print axioms slope
#print axioms expansion
#print axioms inv_step
#print axioms telescope
#print axioms rank_loss
#print axioms replace_both
#print axioms mul_error
#print axioms marginal_error
#print axioms heat_intercept
#print axioms shell_split
#print axioms fixed_drop
#print axioms bayes
#print axioms optimal
#print axioms positive_gap
#print axioms couple
#print axioms cap
#print axioms split_bound
#print axioms entropy_square
#print axioms prior_count
#print axioms prior_weight
#print axioms collision_lo
#print axioms collision_hi
#print axioms two_branches
#print axioms majority
#print axioms lost_subset
#print axioms exponent
#print axioms tilt
#print axioms halfPower
#print axioms cube
#print axioms corner
#print axioms signed_slope
#print axioms two_openings
#print axioms cancellation
#print axioms characters
#print axioms unsigned_count

end Crossing187
