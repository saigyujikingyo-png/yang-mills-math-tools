import Std

/- Checks of the real polynomial identities after clearing denominators.
   The order arguments, Haar integrations and limit theorems are in the notes. -/
namespace BridgeSpectrum
set_option maxHeartbeats 800000

-- B1, after multiplication by 2(z+a)^2 and writing 2x=z-y.
theorem barrier_clear (z y a : Rat) :
    (3-2*y)*(z+a)^2 - (3*(z-y)-2*y*z)*(z+a) - 2*y*z =
     3*a*(z+a) + y*((1-2*a)*(z+a)+2*a) := by grind

theorem box_count (n : Nat) :
    2*(24*n*n*n) + 8*(6*n*n*n) ≤ 120*n^3 := by grind

theorem hot_box : (28:Rat)*(4/5)-6-9/2*(341/100)>1 := by decide +kernel

-- D1. The disk is equivalent to the squared almost-contraction inequality.
theorem disk (x y e : Rat) :
    ((1+e)*x-1)^2 + ((1+e)*y)^2-e^2 =
    (1+e)*((1-x)^2 + y^2 - e*(1-x^2-y^2)) := by grind

theorem telescoping (x y p : Rat) :
    (1-p)*x^2 + p*(x-y)^2 - (x-p*y)^2 = p*(1-p)*y^2 := by grind

-- Denominator and label identities for the two windows.
theorem swap_residual (w u a b : Rat) :
    (w-a)*(w-b)+(u-a)*(u-b) - ((w-a)*(u-b)+(u-a)*(w-b)) = (w-u)^2 := by grind

theorem variance_remainder (w u a : Rat) :
    4*(w-a)*(u-a) = (w+u-2*a)^2-(w-u)^2 := by grind

-- A3. Boundedness follows from nonnegative summands for p,r>=0.
theorem bounded_observable (p r l : Rat) :
    (p+r)*(r+l^2*p) - 4*l*p*r = (l*p-r)^2 + p*r*(l-1)^2 := by grind

theorem harmonic_minorant (v : Rat) :
    v*(1+v^2)-2*v^2 = v*(1-v)^2 := by grind

theorem log_derivative (v : Rat) :
    (1+v^2)^2-4*v^2 = (1-v^2)^2 := by grind

-- Perspective concavity gap for 2ab/(a+b) at a convex combination.
theorem joint_perspective (a b c d t : Rat) :
    (t*a+(1-t)*c)*(t*b+(1-t)*d)*(a+b)*(c+d) -
    (t*a*b*(c+d)+(1-t)*c*d*(a+b))*(t*(a+b)+(1-t)*(c+d)) =
    t*(1-t)*(a*d-c*b)^2 := by grind

theorem square_gate (s v c : Rat) (hs : 0 ≤ s) (hv : 0 ≤ v)
    (h : c ≤ s-v) (hc : 0 ≤ c) : c*c ≤ s*s := by
  have cs : c ≤ s := by grind
  exact Rat.le_trans (Rat.mul_le_mul_of_nonneg_right cs hc) (Rat.mul_le_mul_of_nonneg_left cs hs)

-- A core finite-table step of T3.
theorem logconvex_step (x y z q : Rat) (hx : 0 < x) (hy : 0 ≤ y)
    (hb : q*x ≤ y) (hg : y*y ≤ x*z) : q*y ≤ z := by
  have t := Rat.mul_le_mul_of_nonneg_right hb hy
  have u : q*y*x ≤ z*x := by grind
  exact Rat.le_of_mul_le_mul_right u hx

-- Arbitrary length. The moment hypotheses exclude identically zero traces.
theorem propagated_ratios (a : Nat → Rat) (q : Rat) (N : Nat)
    (pos : ∀ i, i ≤ N → 0 < a i)
    (conv : ∀ i, i+2 ≤ N → a (i+1)*a (i+1) ≤ a i*a (i+2))
    (first : q*a 0 ≤ a 1) :
    ∀ i, i+1 ≤ N → q*a i ≤ a (i+1) := by
  intro i
  induction i with
  | zero => intro _; exact first
  | succ i ih =>
    intro hi
    have h := pos (i+1) (by omega)
    exact logconvex_step (a i) (a (i+1)) (a (i+2)) q
      (pos i (by omega)) (by grind) (ih (by omega)) (conv i (by omega))

theorem repeated_cut (a : Nat → Rat) (q : Rat) (N : Nat)
    (pos : ∀ i, i ≤ N → 0 < a i)
    (conv : ∀ i, i+2 ≤ N → a (i+1)*a (i+1) ≤ a i*a (i+2))
    (good : 0 ≤ q) (first : q*a 0 ≤ a 1) :
    ∀ i, i ≤ N → a 0*q^i ≤ a i := by
  intro i
  induction i with
  | zero => intro _; grind
  | succ i ih =>
    intro hi
    have h := Rat.mul_le_mul_of_nonneg_left (ih (by omega)) good
    have cut := propagated_ratios a q N pos conv first i hi
    rw [Rat.pow_succ]
    grind

-- ODD and MATCHING.
theorem powers (a b : Rat) :
    2*(a^2+b^2)-(a+b)^2 = (a-b)^2 := by grind

theorem split_pair (a b x y : Rat) :
    (a*b-x*y)^2-(a^2-x^2)*(b^2-y^2)=(a*y-b*x)^2 := by grind

theorem pair_price : (369:Rat)/2500 * (369/2500)=136161/6250000 := by decide +kernel

theorem missing_pairs : (3456:Nat)*(3456-107)=11574144 := by decide +kernel

theorem sharp_angular : (1477651714:Rat)/10000000000 > 369/2500 := by decide +kernel

theorem fixed_multiplicity : (22:Int)^3+13^3+8^3 = 21^3+16^3 := by decide +kernel

theorem two_roots_three (x y : Rat) :
    4*(x^3+y^3) = (x+y)^3 + 3*(x+y)*(2*(x^2+y^2)-(x+y)^2) := by grind

theorem two_time_gate : (6277998042:Rat)/10000000000>5/9 := by decide +kernel

theorem rough_gate : (5097427605:Rat)/10000000000<5/9 := by decide +kernel

-- The additional rational identities for the one-number envelope.
theorem score_ceiling (m p r : Rat) :
    (m*p+r)*(p+m*r)-(m+1)^2*p*r = m*(p-r)^2 := by grind

theorem tangent_log_branch (k x : Rat) :
    k*(1+x^2)^2-(k+1)^2*x^2 = (x^2-k)*(k*x^2-1) := by grind

theorem tangent_min_derivative (k : Rat) :
    4*k-(k+1)-k*(k+1) = -(k-1)^2 := by grind

theorem tangent_moment (x k : Rat) :
    k^2*(1+x^2) - (x^2-k)^2 = (k+1)^2*x^2 - x^2*(1+x^2) := by grind

theorem tangent_small (x k : Rat) :
    2*k^2*x^2-((k+1)^2*x^2-x^2*(1+x^2)) =
    x^2*(k*(k-2)+x^2) := by grind

theorem tangent_stationary (k : Rat) :
    (k+1)^2-(k^2-1) = 2*(k+1) := by grind

end BridgeSpectrum

#print axioms BridgeSpectrum.repeated_cut
#print axioms BridgeSpectrum.joint_perspective
#print axioms BridgeSpectrum.barrier_clear
#print axioms BridgeSpectrum.disk
