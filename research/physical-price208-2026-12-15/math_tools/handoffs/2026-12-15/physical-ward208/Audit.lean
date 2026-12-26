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

/- Real inequalities and finite sums for NH208. This file makes no
   assertion about continuum operators or infinite-volume limits. -/
noncomputable section
namespace Ward208
open Finset


theorem commutatorIBP (ab ba bracket : ℝ) (h : bracket = ab-ba) :
    ab-ba-bracket = 0 := by linarith

theorem orthogonalSpin (x y z a b c : ℝ) :
    x*(y*c-z*b)+y*(z*a-x*c)+z*(x*b-y*a) = 0 := by ring

theorem spinEnergy (x y z a b c q : ℝ) :
    (q*x+(y*c-z*b)/2)^2+(q*y+(z*a-x*c)/2)^2+(q*z+(x*b-y*a)/2)^2 =
      q^2*(x^2+y^2+z^2)+((x^2+y^2+z^2)*(a^2+b^2+c^2)-(x*a+y*b+z*c)^2)/4 := by ring

theorem velocityPythagoras (s : Finset ℕ) (x : ℕ → ℝ) (v m : ℝ)
    (h : (∑ i ∈ s, x i) = v) (hc : (s.card:ℝ) = m) (hm : 0 < m) :
    (∑ i ∈ s, x i ^ 2) = v^2/m + ∑ i ∈ s, (x i - v/m)^2 := by
  simp_rw [sub_sq, sum_add_distrib, sum_sub_distrib, ← sum_mul, ← mul_sum, h,
      sum_const, nsmul_eq_mul, hc]
  field_simp
  ring

theorem meanError (s : Finset ℕ) (x y : ℕ → ℝ) (m : ℝ)
    (h : (∑ i ∈ s, x i) = 0) :
    (∑ i ∈ s, x i * (y i-m)) = ∑ i ∈ s, x i * y i := by
  simp_rw [mul_sub, sum_sub_distrib, ← sum_mul, h, zero_mul, sub_zero]

theorem squareSum (s : Finset ℕ) (x : ℕ → ℝ) :
    (∑ i ∈ s, x i)^2 ≤ (s.card:ℝ) * ∑ i ∈ s, (x i)^2 := by
  have hu : 0 ≤ ∑ i ∈ s, ∑ j ∈ s, (x i - x j)^2 :=
    sum_nonneg fun _ _ => sum_nonneg fun _ _ => sq_nonneg _
  simp_rw [sub_sq, sum_add_distrib, sum_sub_distrib, ← mul_sum,
    sum_const, nsmul_eq_mul, ← sum_mul] at hu
  simp_rw [← mul_sum] at hu
  linarith

theorem layerHessian (a b : ℝ) : (a+b)^2 ≤ 2*(a^2+b^2) := by
  nlinarith [sq_nonneg (a-b)]

theorem singleSite (x y b : ℝ) (hx : x ≤ 6*b) (hy : y ≤ 6*b) :
    (x+y)/4 ≤ 3*b := by linarith

theorem shellSize (m : ℕ) :
    (∑ i ∈ range m, (2*(i:ℝ)+1)) = (m:ℝ)^2 := by
  induction m with
  | zero => simp
  | succ m ih => rw [sum_range_succ, ih]; push_cast; ring

theorem shellSquares (m : ℕ) :
    (∑ i ∈ range m, (2*(i:ℝ)+1)^2) = (m:ℝ)*(4*(m:ℝ)^2-1)/3 := by
  induction m with
  | zero => simp
  | succ m ih => rw [sum_range_succ, ih]; push_cast; ring

theorem shellNormalized (m k : ℝ) (hm : 0 < m) (hk : 0 < k) :
    k*(1/(m*k)) = 1/m ∧ k*(1/(m*k))^2 = (1/k)/m^2 := by
  constructor <;> field_simp

theorem reserveSplit (m r b a : ℝ) (hr : 0 < r) :
    m*b^2 + (r^2*b^2+a)/r = (m+r)*b^2+a/r := by field_simp; ring

theorem nextRate (m r b v z : ℝ) (hr : 0 < r) (h : z ≤ m*b*v) :
    (r^2*v+z)/r^2 ≤ (1+b*m/r^2)*v := by
  field_simp
  linarith

theorem oneBill (m r b v x z : ℝ) (hr : 0 < r) (hm : m ≤ r)
    (hb : 0 ≤ b*v) (hx : x ≤ b*v) (hz : z ≤ m*b*v) :
    m*v+x+(r^2*v+z)/r ≤ (m+r)*v+2*b*v := by
  field_simp
  linarith [mul_le_mul_of_nonneg_right hm hb, mul_le_mul_of_nonneg_right hx hr.le]

theorem telescoping (x d e : ℕ → ℝ)
    (h : ∀ i, d i + x (i+1) ≤ x i + e i) (m : ℕ) :
    (∑ i ∈ range m, d i) + x m ≤ x 0 + ∑ i ∈ range m, e i := by
  induction m with
  | zero => simp
  | succ m ih => rw [sum_range_succ, sum_range_succ]; linarith [h m]

theorem tinyBatch (b q : ℝ) (hb : 0 ≤ b) (h : 12*(1+b) ≤ q) :
    3*b/q ≤ 1/4 ∧ (4*q^2-1)/(3*q^3) + 3*b/q^2 ≤ 2/q := by
  have hq : 0 < q := by linarith
  constructor
  · field_simp
    linarith
  · field_simp
    nlinarith [mul_le_mul_of_nonneg_right h hq.le]

theorem contract (a : ℕ → ℝ) (h : ∀ i, a (i+1) ≤ a i/4) (m : ℕ) :
    a m ≤ (1/4:ℝ)^m * a 0 := by
  induction m with
  | zero => simp
  | succ m ih => rw [pow_succ]; linarith [h m]

theorem costRemainder (a : ℕ → ℝ) (h : ∀ i, a (i+1) ≤ a i/4) (m : ℕ) :
    (∑ i ∈ range m, a i) ≤ 4/3*(a 0-a m) := by
  induction m with
  | zero => simp
  | succ m ih => rw [sum_range_succ]; linarith [h m]

theorem intervalMean (a z : ℝ) (ha : 0 ≤ a) (hl : -1 ≤ z) (hu : z ≤ 1) :
    (1-a)^2 ≤ 1+a^2-2*a*z ∧ 1+a^2-2*a*z ≤ (1+a)^2 := by
  constructor <;> nlinarith

theorem filterEnergy (f x b : ℝ) (hf : 0 ≤ f) (h : (1+x)*f ≤ b) :
    (1+x)*f^2 ≤ b*f := by nlinarith [mul_le_mul_of_nonneg_right h hf]

theorem filterTrial (a b c d cost : ℝ) (hb : 0 < b) (hc : a ≤ c)
    (h : 2*c/b-(b*c+d)/b^2 ≤ cost) : a ≤ b*cost+d/b := by
  field_simp at h ⊢
  linarith [mul_le_mul_of_nonneg_left hc hb.le]

theorem waveLeak (s a x : ℝ) (hs : 0 ≤ s) (h : s ≤ 9*a^2*x) :
    s^2 ≤ 81*a^4*x^2 := by nlinarith [sq_le_sq₀ hs (hs.trans h) |>.mpr h]

theorem addKinetic (r z t w d : ℝ) (hd : 0 ≤ d) (hw : t ≤ r*w)
    (hz : z ≤ d*t) : w+z ≤ (1+d*r)*w := by
  linarith [mul_le_mul_of_nonneg_left hw hd]

theorem correction (c b v k x y e n : ℝ)
    (hc : c = x+n*y) (hb : b ≤ x+(1+v)*n*y+k*y)
    (hv : 0 ≤ v) (he : k = n*e) (he' : 0 ≤ e) (hx : 0 ≤ x) :
    b ≤ (1+v+e)*c := by
  rw [hc]
  rw [he] at hb
  linarith [mul_nonneg (add_nonneg hv he') hx]

theorem lift (w g b a : ℝ) (h : a = w-g*b) : a+g*b = w := by linarith

theorem minSquare (x y z : ℝ) (hz : 0 < z) :
    (x-y)^2 + z*y^2 = z*x^2/(1+z)+(1+z)*(y-x/(1+z))^2 := by
  field_simp
  ring

theorem inverseMetric (g a : ℝ) (ha : 0 < a) :
    1-g^2/(a+g^2) = 1/(1+g^2/a) := by field_simp; ring

theorem bridgeSplit (a b c : ℝ) (h : a = b+c) :
    a^2 = b^2 + 2*b*c+c^2 := by rw [h]; ring

theorem densityRatio (x u M : ℝ) (hm : 0 ≤ M) (hu : 1 ≤ u)
    (hl : 1/u ≤ x) (hh : x ≤ u) :
    M*|x-1| ≤ M*(u-1) := by
  apply mul_le_mul_of_nonneg_left _ hm
  apply abs_le.mpr
  constructor
  · have hp : 0 < u := by linarith
    have hv : 2-u ≤ 1/u := by rw [le_div_iff₀ hp]; nlinarith [sq_nonneg (u-1)]
    linarith
  · linarith

theorem gridError (x y w v L k : ℝ) (hx : x ≤ L*w) (hy : y ≤ k*v) :
    x+y ≤ L*w+k*v := by linarith

theorem sinStep (k n a b : ℝ) (ha : 0 < a) (hb : 0 < b)
    (h : k ≤ 1) (hl : -1 ≤ k) (hn : n = k/(a*b)) :
    16*a^2*n^2 ≤ 16/b^2 := by
  rw [hn]
  field_simp
  nlinarith

theorem localized (x b w m l : ℝ) (hb : 0 ≤ b) (hx : x ≤ b*w)
    (hw : w ≤ l*m) : m+x ≤ (1+b*l)*m := by
  linarith [mul_le_mul_of_nonneg_left hw hb]

theorem absorb (e c d : ℝ) (h : e ≤ c+e/2+2*d) :
    e ≤ 2*c+4*d := by linarith

theorem gain (d L e : ℝ) (hd : 0 ≤ d) (h : 4*L ≤ e*d^2) (he : 0 ≤ e) :
    16*L/(2*d+1)^2 ≤ e := by
  rw [div_le_iff₀ (by positivity)]
  linarith [mul_nonneg hd he]

theorem orthogonalError (r t u v : ℝ) (h : r = t+u) (hv : u ≤ v) :
    r ≤ t+v := by linarith

theorem circle (x y z b D : ℝ) (hx : 1 ≤ x^2*b) (hy : x^2 ≤ y*D*z)
    (hb : 0 ≤ b) : 1 ≤ b*y*D*z := by
  linarith [mul_le_mul_of_nonneg_left hy hb]

theorem maxwell (x l n : ℝ) (hl : 0 < l) (hn : 0 ≤ n)
    (h : x^2 ≤ l) : x^2/(l*(1+n*l)) ≤ 1/(1+n*l) := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  linarith [mul_le_mul_of_nonneg_right h (show 0 ≤ 1+n*l by positivity)]

theorem ngMass (v l : ℝ) :
    (1+v+l)*(v*(1+l)+l)-(1+l)*(v+l) = v*(v+2*l+v*l+l^2) := by ring

theorem ngPair (a b : ℝ) (ha : a ≤ 1/12) (hb : b ≤ 6) :
    1/12 ≤ 1/3-a-b/36 := by linarith


theorem lastMoment (t r d b z : ℝ) (hd : 0 < d) (hr : 0 < r)
    (h : z/r^2 ≤ b*t/d^2) : z ≤ b*r^2*(t/d^2) := by
  field_simp at h ⊢
  linarith

theorem halfLoss (r m a : ℝ) (hm : 0 < m) (hr : m ≤ r) (ha : 0 ≤ a) :
    a*m/r^2 ≤ a/r := by
  have hp : 0 < r := by linarith
  field_simp
  exact mul_le_mul_of_nonneg_left hr ha

theorem angleBound (z e t d : ℝ) (hd : 0 < d)
    (h : t/d+z ≤ (1+e)*t/d) : z ≤ e*t/d := by
  field_simp at h ⊢
  linarith

theorem intervalEnergy (s : Finset ℕ) (x : ℕ → ℝ) (m : ℝ)
    (hm : (∑ i ∈ s, x i) = s.card * m) :
    (∑ i ∈ s, ∑ j ∈ s, (x i-x j)^2) =
     2*(s.card:ℝ)*(∑ i ∈ s, (x i-m)^2) := by
  simp_rw [sub_sq, sum_add_distrib, sum_sub_distrib, ← mul_sum,
    sum_const, nsmul_eq_mul, ← sum_mul, hm]
  simp_rw [← mul_sum, hm]
  ring

theorem flowBalance (D t u v : ℝ) (hD : 0 < D) (hv : v = -t) :
    -t/D + (D*u-v)/D = u := by rw [hv]; field_simp; ring

theorem bochner (a c q v n : ℝ)
    (h : a ≤ c+18*q) (hc : c ≤ n+13*v) (hq : q ≤ n) :
    a ≤ 19*n+13*v := by linarith

theorem probe (x f b : ℝ) (hb : 0 < b) :
    2*x*f-b*f^2 = x^2/b-b*(f-x/b)^2 ∧
      2*x*f-b*f^2 ≤ x^2/b := by
  have h : 2*x*f-b*f^2 = x^2/b-b*(f-x/b)^2 := by field_simp; ring
  exact ⟨h, by linarith [mul_nonneg hb.le (sq_nonneg (f-x/b))]⟩

theorem matchBlock (D r q t u k : ℝ) (hd : 0 < D) (hr : 0 < r)
    (hut : u*D^2 ≤ k*t) (ht : t ≤ D*q) (hk : 0 ≤ k) :
    r*u ≤ k*r*q/D := by
  field_simp
  have hz : u*D ≤ k*q := by
    apply le_of_mul_le_mul_right _ hd
    linarith [mul_le_mul_of_nonneg_left ht hk]
  linarith [mul_le_mul_of_nonneg_left hz hr.le]

theorem countSets (e : ℝ) (he : 0 ≤ e) (he' : e ≤ 3) :
    e*(8*e)^3/2^20 ≤ 1/20 := by
  have h : e^4 ≤ 3^4 := pow_le_pow_left₀ he he' 4
  linarith

theorem medianGap (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : (3*a)^2 ≤ b*(96*a)) :
    3/32*a ≤ b := by
  rcases ha.eq_or_lt with hz|hp
  · rw [← hz]; linarith
  · apply le_of_mul_le_mul_right _ hp
    linarith

theorem graphUpper (x y m : ℝ) :
    (x-y)^2 ≤ 2*(x-m)^2+2*(y-m)^2 := by
  nlinarith [sq_nonneg (x+y-2*m)]

theorem profiles (s : Finset ℕ) (x : ℕ → ℝ) (hs : s.card ≤ 9) :
    (∑ i ∈ s, x i)^2 ≤ 9 * ∑ i ∈ s, (x i)^2 := by
  refine (squareSum s x).trans ?_
  apply mul_le_mul_of_nonneg_right _ (sum_nonneg fun i _ => sq_nonneg (x i))
  exact_mod_cast hs

theorem geometricSum (d : ℝ) (m : ℕ) :
    (1-d)*(∑ j ∈ range m, d^j) = 1-d^m := by
  induction m with
  | zero => simp
  | succ m ih => rw [sum_range_succ, mul_add, ih, pow_succ]; ring

theorem scaledMass (t x : ℝ) (ht : 0 ≤ t) (hx : x ≤ 1) :
    (1-t/(1+t))/(1-t/(1+t)*x) = 1/(1+t*(1-x)) := by
  have h : 0 < 1+t-t*x := by nlinarith
  have hp : 0 < 1+t := by positivity
  have hq : 0 < 1-t/(1+t)*x := by
    rw [sub_pos, div_mul_eq_mul_div, div_lt_iff₀ hp]
    linarith
  have he : 0 < 1+t*(1-x) := by linarith
  rw [div_eq_div_iff hq.ne' he.ne']
  field_simp
  ring

theorem reflectionDenominator (a x : ℝ) :
    (1-a)^2+4*a*(1-x) = 1+a^2-2*a*(2*x-1) := by ring


#print axioms commutatorIBP
#print axioms orthogonalSpin
#print axioms spinEnergy
#print axioms velocityPythagoras
#print axioms meanError
#print axioms squareSum
#print axioms layerHessian
#print axioms singleSite
#print axioms shellSize
#print axioms shellSquares
#print axioms shellNormalized
#print axioms reserveSplit
#print axioms nextRate
#print axioms oneBill
#print axioms telescoping
#print axioms tinyBatch
#print axioms contract
#print axioms costRemainder
#print axioms intervalMean
#print axioms filterEnergy
#print axioms filterTrial
#print axioms waveLeak
#print axioms addKinetic
#print axioms correction
#print axioms lift
#print axioms minSquare
#print axioms inverseMetric
#print axioms bridgeSplit
#print axioms densityRatio
#print axioms gridError
#print axioms sinStep
#print axioms localized
#print axioms absorb
#print axioms gain
#print axioms orthogonalError
#print axioms circle
#print axioms maxwell
#print axioms ngMass
#print axioms ngPair
#print axioms lastMoment
#print axioms halfLoss
#print axioms angleBound
#print axioms intervalEnergy
#print axioms flowBalance
#print axioms bochner
#print axioms probe
#print axioms matchBlock
#print axioms countSets
#print axioms medianGap
#print axioms graphUpper
#print axioms profiles
#print axioms geometricSum
#print axioms scaledMass
#print axioms reflectionDenominator

end Ward208
