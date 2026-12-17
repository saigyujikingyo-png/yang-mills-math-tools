import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Sheet186




theorem antipodes (a b : ℝ) :
    (a^2+b^2)/2 - ((a+b)/2)^2 = (a-b)^2/4 := by ring

theorem support (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    a^2+b^2 ≤ (a+b)^2 := by nlinarith [mul_nonneg ha hb]

theorem group_cost (n m h : ℝ) (hh : 0 < h) :
    (n+(h-1)*(n-8*m))/h=n-(8-8/h)*m := by field_simp; ring

theorem group_floor (n m h : ℝ) (hh : 1 ≤ h) (hn : 8*m ≤ n) :
    n/h ≤ n-(8-8/h)*m := by
  have h0 : 0 < h := by linarith
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr hh) (sub_nonneg.mpr hn)]

theorem two_lifts (a b : ℝ) : (a+b)^2 ≤ 2*a^2+2*b^2 := by nlinarith [sq_nonneg (a-b)]

theorem segment_norm (a s L : ℝ) (h : a^2 ≤ s+a*L) :
    a^2 ≤ 2*s+L^2 := by nlinarith [sq_nonneg (a-L)]

theorem polar (z : ℝ) : 1-2*((1-z)/2)=z := by ring

theorem missing (p d q e e' : ℝ) (h : d*q ≤ p+e) (k : p ≤ e') :
    d*q ≤ e+e' := by linarith

theorem fibre_count (m n k : ℝ) : m-(n-k)=m-n+k := by ring

theorem trace_scale (h n w : ℝ) :
    n+h*w-(n+(h-1)*w)=w := by ring

theorem two_reports (v t a b : ℝ) :
    a*t*b-a*v*b=a*(t-v)*b := by ring

theorem split_two (a b c d : ℝ) :
    a*b-c*d=a*(b-d)+(a-c)*d := by ring

theorem equal_spacing (v r : ℝ) : 1-r-v-(1-2*r-v)=r := by ring

theorem location_difference (z r : ℝ) :
    (1-r)*z-(1-2*r)*z=r*z := by ring

theorem passage (p t T C E : ℝ) (h : p=t+E) (he : E ≤ C) (ht : t ≤ T) :
    p ≤ T+C := by linarith

theorem moved_mass (p t a d : ℝ) (h : t=p+a) (k : d=t-p) :
    d=a := by linarith

theorem orbit_prior (s a r h p : ℝ) (hs : s*r=h) (hh : 0 < h) (hp : 0 < s) :
    r*(s*p+a)/h=p+a/s := by
  field_simp
  rw [←hs]
  ring

theorem tick (a b c d : ℝ) :
    (1+a)*(b+c)-(1+d)*b=c+a*c+(a-d)*b := by ring

theorem gram_diff (r t p M N : ℝ) :
    (r-2*t+M)-(r-2*p+N) = -2*(t-p)+M-N := by ring

theorem linear_tail (a v z r : ℝ) (h : a=1+v*z+r) :
    a-1-v*z=r := by linarith

theorem diagonal (b x z d e : ℝ) (a : x=1+4*b+d) (h : x=1+2*b+z/2+e) :
    x-1-z=2*e-d := by linarith

theorem joint_sign (p q : ℝ) : (p+q)-(p-q)=2*q := by ring

theorem excess_bound (w c t : ℝ) (hw : c ≤ w) (h : w ≤ c*t) (ht : 1 ≤ t) :
    w-c ≤ w*(t-1) := by nlinarith [mul_nonneg (sub_nonneg.mpr hw) (sub_nonneg.mpr ht)]

theorem force_t (w c t : ℝ) (hc : 0 ≤ c) (hw : c < w) (h : w ≤ c*t) :
    1 < t := by
  by_contra! h'
  nlinarith

theorem cs_pair (u v : ℝ) : u*v ≤ (u^2+v^2)/2 := by nlinarith [sq_nonneg (u-v)]

theorem chi_rows (x y z e : ℝ) (h : x+y=z+e) :
    x-z= -y+e := by linarith

theorem chi_not_seen (zero present hidden signedMoment : ℝ)
    (h : zero=present+hidden) :
    present-signedMoment= -hidden+(zero-signedMoment) := by ring_nf at *; linarith

theorem compare_ranks (x y : ℝ) : x^2-y^2=(x-y)*(x+y) := by ring

theorem same_prior (N M n m : ℝ) :
    (N-n)-(M-m)=N-M-(n-m) := by ring

theorem coefficient (w z s r : ℝ) (h : r*s=8) : r*s*(z-w)=8*z-8*w := by
  rw [h]
  ring

theorem weighted_cap (r y h : ℝ) :
    r*(y-h)=(r-1)*y+y-r*h := by ring

theorem rank_shift (s r z : ℝ) (hs : 0 < s) :
    (r/s-1)*z=r*z/s-z := by field_simp

theorem stationary (N s r t : ℝ) (h : N*s=r) (hs : s ≠ 0) :
    (r/s^2-2*N/s+t)*s=t*s-N := by
  field_simp
  nlinarith

theorem range_l2 (x y s : ℝ) :
    (x-s)^2+(y-s)^2=(x-y)^2/2+2*(s-(x+y)/2)^2 := by ring

theorem dual_tv (a b d e : ℝ) (h : a ≤ b+e) (k : b=d) :
    a-d ≤ e := by linarith

theorem two_sources (w t a e : ℝ) (h : w=t+a+e) : w-t=a+e := by linarith

theorem orbit_full (n x y : ℝ) :
    n*x+n*(7+y)=7*n+n*(x+y) := by ring

theorem orbit_twist (n x y : ℝ) : n*x+n*(y-1)=n*(x+y)-n := by ring

theorem charge (n x : ℝ) : n*(-8*x)+n*(8*x)=0 := by ring

theorem free_char (x : ℝ) : (x+7*x)+(x-x)*7=8*x := by ring

theorem diagonal_pair (n x : ℝ) : n*(1-8*x)+8*n*(1+x)=9*n := by ring

theorem example_drift (n x : ℝ) : 8*n*(1+x)-8*n=8*n*x := by ring

theorem example_square (n x : ℝ) : n*(-8*x)^2+8*n*x^2=72*n*x^2 := by ring

theorem example_rows (n x : ℝ) :
    8*n*(8*x-x)=7*(8*n*x) := by ring

theorem two_set (p h j s : ℝ) (t : p=h+j) (k : h=s) : p-s=j := by linarith

#print axioms antipodes
#print axioms support
#print axioms group_cost
#print axioms group_floor
#print axioms two_lifts
#print axioms segment_norm
#print axioms polar
#print axioms missing
#print axioms fibre_count
#print axioms trace_scale
#print axioms two_reports
#print axioms split_two
#print axioms equal_spacing
#print axioms location_difference
#print axioms passage
#print axioms moved_mass
#print axioms orbit_prior
#print axioms tick
#print axioms gram_diff
#print axioms linear_tail
#print axioms diagonal
#print axioms joint_sign
#print axioms excess_bound
#print axioms force_t
#print axioms cs_pair
#print axioms chi_rows
#print axioms chi_not_seen
#print axioms compare_ranks
#print axioms same_prior
#print axioms coefficient
#print axioms weighted_cap
#print axioms rank_shift
#print axioms stationary
#print axioms range_l2
#print axioms dual_tv
#print axioms two_sources
#print axioms orbit_full
#print axioms orbit_twist
#print axioms charge
#print axioms free_char
#print axioms diagonal_pair
#print axioms example_drift
#print axioms example_square
#print axioms example_rows
#print axioms two_set

end Sheet186
