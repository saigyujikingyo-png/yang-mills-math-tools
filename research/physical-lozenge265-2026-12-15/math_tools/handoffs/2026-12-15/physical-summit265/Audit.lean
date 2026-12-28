import Mathlib.Algebra.Ring.Parity
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Finite algebra used in SMM. The Wilson integrals and spectral limits are not formalized. -/
namespace Summit265
noncomputable section

section RingIdentities
variable {R : Type*} [Ring R] (P E F X Y : R)

theorem complement (hp : P * P = P) : (1-P)*(1-P) = 1-P := by
  rw [sub_mul,one_mul,mul_sub,mul_one,hp,sub_self,sub_zero]

theorem repeated_marker (hp : P * P = P) (hx : X*P=P*X) :
    P*X*(P*Y)=P*(X*Y) := by
  calc
    _ = P*(X*P)*Y := by noncomm_ring
    _ = (P*P)*(X*Y) := by rw [hx]; noncomm_ring
    _ = _ := by rw [hp]

theorem mirror_complement :
    (1-P)*X*(1-P) = X - P*X - X*P + P*X*P := by noncomm_ring

theorem opposite_corners (hp : P*P=P) :
    P*((1-P)*X*(1-P))*P = 0 := by
  have h : P*(1-P)=0 := by rw [mul_sub,mul_one,hp,sub_self]
  calc
    _ = (P*(1-P))*X*(1-P)*P := by noncomm_ring
    _ = 0 := by rw [h,zero_mul,zero_mul,zero_mul]

theorem products_difference :
    E*X*F*Y-E*P*F*P=E*(X-P)*F*Y+E*P*F*(Y-P) := by noncomm_ring

theorem compression_leak (hp : P*P=P) (he : E*E=E) :
    P*E*(1-P)*E*P=P*E*P-(P*E*P)*(P*E*P) := by
  calc
    _ = P*(E*E)*P-P*E*P*E*P := by noncomm_ring
    _ = P*E*P-P*E*(P*P)*E*P := by rw [he,hp]
    _ = _ := by noncomm_ring

theorem off_diagonal_zero (h : (1-E)*X*E=0) (g : E*X*(1-E)=0) :
    X*E=E*X := by
  have eq : (1-E)*X*E-E*X*(1-E)=X*E-E*X := by noncomm_ring
  rw [h,g,sub_self] at eq
  exact sub_eq_zero.mp eq.symm

theorem one_preserves (hp : P*P=P) (he : P*E=E*P) (hf : E*F=F*E) :
    (P*E*P)*(P*F*P)=(P*F*P)*(P*E*P) := by
  have red : E*P=P*E*P := by rw [he,mul_assoc,hp]
  calc
    _ = P*E*(P*P)*F*P := by noncomm_ring
    _ = P*(E*P)*F*P := by rw [hp]; noncomm_ring
    _ = (P*P)*(E*F)*P := by rw [← he]; noncomm_ring
    _ = P*F*(E*P) := by rw [hp,hf]; noncomm_ring
    _ = P*F*(P*P)*E*P := by rw [red,hp]; noncomm_ring
    _ = _ := by noncomm_ring

theorem test_unit (h : ∀ A : R, E*(F*A)=F*(E*A)) : E*F=F*E := by
  simpa only [mul_one] using h 1

theorem commutator_square :
    (Y*X-X*Y)*(X*Y-Y*X) =
      Y*(X*X)*Y + X*(Y*Y)*X - Y*X*Y*X - X*Y*X*Y := by noncomm_ring

theorem trace_difference (τ : R →+ ℝ) (cyc : ∀ A B, τ (A*B)=τ (B*A)) :
    τ ((Y*X-X*Y)*(X*Y-Y*X))=2*τ ((X*X)*(Y*Y))-2*τ (X*Y*X*Y) := by
  have t₁ : τ (Y*(X*X)*Y) = τ ((X*X)*(Y*Y)) := by
    rw [mul_assoc,cyc Y, mul_assoc]
  have t₂ : τ (X*(Y*Y)*X) = τ ((X*X)*(Y*Y)) := by
    rw [cyc _ X,← mul_assoc]
  have t₃ : τ (Y*X*Y*X)=τ (X*Y*X*Y) := by
    rw [cyc _ X, ← mul_assoc, ← mul_assoc]
  rw [commutator_square,map_sub,map_sub,map_add,t₁,t₂,t₃]
  ring

end RingIdentities

variable {a b c d e h k l m n p q r s u v w x y z : ℝ}

theorem positive_parts (h : x^2+y^2 ≤ 0) : x=0 ∧ y=0 := by
  constructor <;> nlinarith [sq_nonneg x,sq_nonneg y]

theorem same_sign (h : 0 < x*y) (hx : 0 < x) : 0 < y :=
  pos_of_mul_pos_right h hx.le

theorem weighted_isometry (h : x*y=1) : (x*a*y)*(x*b*y)=a*b := by
  calc
    _ = (x*y)^2*(a*b) := by ring
    _ = _ := by rw [h,one_pow,one_mul]

theorem helstrom (h : a+b=c) : (a+b-c)/2=0 := by linarith

theorem column_test (h : x^2 ≤ y*z) (h0 : y=0) : x=0 := by
  rw [h0,zero_mul] at h
  nlinarith [sq_nonneg x]

theorem square_width (h : l=2*w) : 2*(x-w)=2*x-l := by linarith

theorem midpoints (hu : 0<u) (hv : 0<v) :
    0<u/2 ∧ u/2<u ∧ u<u+v/2 ∧ u+v/2<u+v := by
  refine ⟨?_,?_,?_,?_⟩ <;> linarith

theorem two_bounds (h : x^2 ≤ a*b) (ha : a≤c) (hb : b≤d)
    (h1 : 0≤b) (h2 : 0≤c) : x^2 ≤ c*d :=
  h.trans (mul_le_mul ha hb h1 h2)

theorem exponent_pair (hu : n ≤ u) (hv : n ≤ v) (hk : 0 ≤ k)
    (hc : u+v ≤ 2*(n+r)) (he : 0 ≤ e) :
    -k*min u v + e*(u+v)/2 + 2*e*n ≤ -(k-3*e)*n + e*r := by
  have h₁ := mul_le_mul_of_nonneg_left (le_min hu hv) hk
  have h₂ := mul_le_mul_of_nonneg_left hc he
  linarith

theorem decay_margin (he : 0<e) (hm : e<k/10) :
    0<k-3*e ∧ 0<2*k-e := by constructor <;> linarith

theorem evaluation (ha : 0<a) (hn : a*b=c) : a*(c/a)=c := by
  rw [← hn, mul_div_cancel_left₀ _ ha.ne']

theorem projection_scalar (h : x-x*x=0) : x=0 ∨ x=1 := by
  have eq : x*(x-1)=0 := by linarith
  exact (mul_eq_zero.mp eq).imp id sub_eq_zero.mp

theorem square_nonneg (hx : 0≤x) (hu : x≤1) : 0 ≤ x-x*x := by nlinarith

theorem leakage_zero (h : x^2=a-b) (he : a=b) : x=0 := by
  rw [he,sub_self] at h
  nlinarith [sq_nonneg x]

theorem separated (hh : 2*w<l) : w<l/2 ∧ l/2<l-w := by constructor <;> linarith

theorem common_band (hw : 0<w) (hz : -w/4<z ∧ z<w/4) :
    -w/4<z ∧ z+w<5*w/4 ∧ 5*w/4-(-w/4)<2*w := by
  exact ⟨hz.1,by linarith [hz.2],by linarith⟩

theorem initial_commutation (h : x^2=2*a-2*b) (hab : a=b) : x=0 := by
  rw [hab,sub_self] at h
  nlinarith [sq_nonneg x]

theorem rank_two_obstruction : (1:ℝ)*(1/2) - (1/2)*0 ≠ 0 := by norm_num

theorem positive_phase (h : x^2=1) (hp : 0≤x) : x=1 := by nlinarith

theorem even_momentum (i : ℤ) (h : (-1:ℝ)^i=1) : Even i := by
  rw [neg_one_zpow_eq_ite] at h
  by_contra hne
  rw [if_neg hne] at h
  norm_num at h

theorem half_turn (i : ℤ) (h : Even i) : (-1:ℝ)^i=1 := h.neg_one_zpow

theorem conjugate_zero (i : ℤ) (h : i = -i) : i=0 := by linarith

theorem odd_difference : (a+b)-(a-b)=2*b := by ring

theorem half_ratio (hs : 0 < a+b) :
    1 - (a-b)/(a+b) = 2*b/(a+b) := by
  rw [← div_self hs.ne', ← sub_div, odd_difference]

theorem odd_weight (s : Finset ℕ) (f : ℕ → ℝ) (h : ∀ i ∈ s, f i ≤ a)
    (hf : ∀ i ∈ s, 0≤f i) (N : ℕ) :
    ∑ i ∈ s, (f i)^(N+1) ≤ a^N * ∑ i ∈ s, f i := by
  rw [Finset.mul_sum]
  refine Finset.sum_le_sum fun i hi => ?_
  rw [pow_succ]
  exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (hf i hi) (h i hi) N) (hf i hi)

theorem shorten_arm (h : b-d<c) (hd : l+d<x) : b+(l-c)<x := by linarith

theorem real_skew (h₁ : 0 ≤ a) (h₂ : a≤1) (h₃ : 0 ≤ b) (h₄ : b≤1) :
    -1 ≤ a-b ∧ a-b≤1 := by constructor <;> linarith

theorem skew_detect (ha : a=1) (hb : b=0) : a-b=1 ∧ b-a= -1 := by
  constructor <;> linarith

theorem same_tangent (hx : x=l-m*n) :
    l-x=m*n ∧ -l-x-m*n= -2*l := by constructor <;> linarith

theorem diagonal_width (hl : l=m*(q*d)+d) :
    l=((m*q+1)/2)*(2*d) := by linarith

theorem odd_moment (u : ℝ) (j : ℕ) :
    u^(2*j+1)=u*(u^2)^j := by rw [pow_succ,pow_mul,mul_comm]

theorem center_idempotent (h : x^2=1) (hc : c^2=1) :
    ((1+c*x)/2)^2=(1+c*x)/2 := by
  have h' : (c*x)^2=1 := by rw [mul_pow,h,hc,one_mul]
  nlinarith

theorem center_pair (h : x^2=1) :
    ((1+x)/2)*((1-x)/2)=0 ∧ (1+x)/2+(1-x)/2=1 := by
  constructor <;> nlinarith

#print axioms complement
#print axioms repeated_marker
#print axioms mirror_complement
#print axioms opposite_corners
#print axioms products_difference
#print axioms compression_leak
#print axioms off_diagonal_zero
#print axioms one_preserves
#print axioms test_unit
#print axioms commutator_square
#print axioms trace_difference
#print axioms positive_parts
#print axioms same_sign
#print axioms weighted_isometry
#print axioms helstrom
#print axioms column_test
#print axioms square_width
#print axioms midpoints
#print axioms two_bounds
#print axioms exponent_pair
#print axioms decay_margin
#print axioms evaluation
#print axioms projection_scalar
#print axioms square_nonneg
#print axioms leakage_zero
#print axioms separated
#print axioms common_band
#print axioms initial_commutation
#print axioms rank_two_obstruction
#print axioms positive_phase
#print axioms even_momentum
#print axioms half_turn
#print axioms conjugate_zero
#print axioms odd_difference
#print axioms half_ratio
#print axioms odd_weight
#print axioms shorten_arm
#print axioms real_skew
#print axioms skew_detect
#print axioms same_tangent
#print axioms diagonal_width
#print axioms odd_moment
#print axioms center_idempotent
#print axioms center_pair

end
end Summit265

