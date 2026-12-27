import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! DOB finite identities. The lattice estimates, compact group integrals
and operator statements are proved in README.md. -/
noncomputable section
namespace Observable235
open Finset
variable {ι κ : Type*}

theorem gradFace (a b c d : ℝ) :
    (b-a)+(c-b)-(c-d)-(d-a)=0 := by ring

theorem gaugeFace (a b c d x y z w : ℝ) :
    (x-(b-a))+(y-(c-b))-(z-(c-d))-(w-(d-a))=x+y-z-w := by ring

theorem forestMove (x y p q : ℝ) (h : y-x=p) :
    p-(y-x)=0 ∧ q-(x-x)=q := by rw [h]; constructor <;> ring

theorem pairing (s : Finset ι) (t : Finset κ) (d : ι → κ → ℝ)
    (b : κ → ℝ) (c : ι → ℝ) :
    (∑ i ∈ s, c i * ∑ j ∈ t, d i j * b j) =
    ∑ j ∈ t, (∑ i ∈ s, c i*d i j)*b j := by
  simp_rw [mul_sum, sum_mul, mul_assoc]
  rw [sum_comm]

theorem unitSource (j e z : ℝ) (hj : 0 < j) (he : e=1) (hz : z*e=j/j) :
    z=1 := by simpa [he, div_self hj.ne'] using hz

theorem dualNorm (s : Finset ι) (g : ι → ℝ) (j : ℝ) (hj : 0 < j)
    (he : ∑ i ∈ s, (g i)^2 = j) :
    ∑ i ∈ s, (g i/j)^2 = 1/j := by
  simp_rw [div_pow, div_eq_mul_inv, ← sum_mul, he]
  field_simp

theorem squareStationary (a b : ℝ)
    (h : ∀ z : ℝ, 0 ≤ 2*z*a+z^2*b) (hb : 0 < b) : a=0 := by
  have q := h (-a/b)
  have he : 2*(-a/b)*a+(-a/b)^2*b = -a^2/b := by field_simp; ring
  rw [he, le_div_iff₀ hb, zero_mul] at q
  nlinarith [sq_nonneg a]

theorem orthogonalCost (s : Finset ι) (f g : ι → ℝ)
    (h : ∑ i ∈ s, f i*g i=0) :
    ∑ i ∈ s, (f i)^2 ≤ ∑ i ∈ s, (f i+g i)^2 := by
  have e (i : ι) : (f i+g i)^2=(f i)^2+2*(f i*g i)+(g i)^2 := by ring
  simp_rw [e, sum_add_distrib, ← mul_sum, h]
  have w : 0 ≤ ∑ i ∈ s, (g i)^2 := sum_nonneg fun _ _ => sq_nonneg _
  linarith

theorem closureResidual (x u v : ℝ) :
    (x+u)-(u-v)=x+v := by ring

theorem squareSum (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem pathSquare (a b c d : ℝ) :
    (a+b-c-d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  nlinarith [squareSum a b, squareSum c d, squareSum (a+b) (-(c+d))]

theorem chartCircle (x y z a b c : ℝ) :
    (x-y-a)+(y-z-b)+(z-x-c)=-(a+b+c) := by ring

theorem chartBlend (x y u v w : ℝ) :
    (v*y+(1-v)*u)-(w*x+(1-w)*u) =
     v*(y-x)+(v-w)*(x-u) := by ring

theorem cutFace (x y z w a b c d : ℝ) :
    a*x+b*y-c*z-d*w =
      a*(x+y-z-w)+(b-a)*y-(c-a)*z-(d-a)*w := by ring

theorem sparseBudget (s r w : ℝ) (h : s^3 ≤ r) (hr : 0 ≤ r) (hw : 0 ≤ w) :
    s*(s^2*r*w) ≤ r^2*w := by
  nlinarith only [mul_le_mul_of_nonneg_right h (mul_nonneg hr hw)]

theorem shell (j d x y z w c : ℝ) (hc : 0 ≤ c)
    (h1 : j ≤ d) (h2 : d ≤ j-y+c*w) (h3 : w ≤ x-z) (h4 : z ≤ y) :
    z ≤ c/(1+c)*x := by
  have ht : 0 < 1+c := by linarith
  rw [div_mul_eq_mul_div, le_div_iff₀ ht]
  nlinarith only [h1,h2,h4,mul_le_mul_of_nonneg_left h3 hc]

theorem shellRatio (c : ℝ) (hc : 0 < c) :
    0 < c/(1+c) ∧ c/(1+c) < 1 := by
  have h : 0 < 1+c := by linarith
  constructor
  · positivity
  · rw [div_lt_iff₀ h]
    linarith

theorem iterateShell (E : ℕ → ℝ) (q : ℝ) (hq : 0 ≤ q)
    (h : ∀ n, E (n+1) ≤ q*E n) (n : ℕ) : E n ≤ q^n*E 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    calc
      E (n+1) ≤ q*E n := h n
      _ ≤ q*(q^n*E 0) := mul_le_mul_of_nonneg_left ih hq
      _ = _ := by rw [pow_succ]; ring

theorem relativeGap (j d e c h : ℝ) (hj : 0 < j) (hc : 0 ≤ c)
    (hd : d ≤ j+c*e) (he : e ≤ h*j) : d/j-1 ≤ c*h := by
  rw [sub_le_iff_le_add, div_le_iff₀ hj]
  nlinarith only [hd,mul_le_mul_of_nonneg_left he hc]

theorem scoreSquare (x v j : ℝ) (hj : 0 < j) :
    (v+j*x)^2/j = v^2/j+2*x*v+j*x^2 := by field_simp; ring

theorem entropyCancel (j d e f r s : ℝ) (hj : 0 < j)
    (he : e ≤ 3/j+r) (hf : f ≤ 3*d+s) :
    (j*e-3+f/j-3)/2 ≤ 3/2*(d/j-1)+(j*r+s/j)/2 := by
  have a := mul_le_mul_of_nonneg_left he hj.le
  have b := div_le_div_of_nonneg_right hf hj.le
  have c : j*(3/j+r)=3+j*r := by field_simp
  rw [c] at a
  rw [add_div,mul_div_assoc] at b
  linarith

theorem scoreProduct (x y h : ℝ) :
    ((x+h)^2-x^2)-((y+h)^2-y^2) = 2*h*(x-y) := by ring

theorem oddPair (p q x : ℝ) (h : 0 < p+q) :
    p*(x*(p-q)/(p+q))^2 + q*(x*(q-p)/(p+q))^2 =
     x^2*(p-q)^2/(p+q) := by field_simp; ring

theorem triangularVariation (p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) (h : 0 < p+q) :
    (p-q)^2/(p+q) ≤ |p-q| := by
  rw [div_le_iff₀ h]
  rcases le_total p q with h'|h'
  · rw [abs_of_nonpos (sub_nonpos.mpr h')]
    nlinarith [mul_nonneg hp (sub_nonneg.mpr h')]
  · rw [abs_of_nonneg (sub_nonneg.mpr h')]
    nlinarith [mul_nonneg hq (sub_nonneg.mpr h')]

theorem spectralClock (x : ℝ) (hx : 0 ≤ x) (n : ℕ) :
    ((n:ℝ)+1)*x^n*(1-x) ≤ 1-x^(n+1) := by
  induction n with
  | zero => simp
  | succ n ih =>
    push_cast
    have q : 0 ≤ ((n:ℝ)+1)*x^n*(1-x)^2 := by positivity
    rw [pow_succ x (n+1),pow_succ x n]
    rw [pow_succ x n] at ih
    nlinarith only [q,ih]

theorem markDistance (n v p b : ℝ) (h : p ≤ n) (hv : v ≤ b) :
    p-b ≤ n-v := sub_le_sub h hv

theorem truncatedClock (n t a : ℝ) (ht : 0 < t)
    (h : n*t ≤ a) : n ≤ a/t := (le_div_iff₀ ht).mpr h

theorem terminalLoss (d o m : ℝ) (h : 2-d=m) :
    (2-o)-m=d-o := by linarith

theorem markedLoss (h d o : ℝ) :
    h*(d-o) = 2*h-h*(2-d)-h*o := by ring

theorem threshold (p q t : ℝ) (hq : q ≤ t*p) :
    (1-t)*p ≤ p-q := by linarith

theorem smallError (e p q : ℝ) (h : e ≤ 2*(p+q)) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (he : 0 ≤ e) : e^2 ≤ 8*(p^2+q^2) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ 2*(p+q)+e by linarith),
             sq_nonneg (p-q)]

theorem oddWitness (a b : ℝ) : (a-b)-(b-a)=2*(a-b) := by ring
#print axioms gradFace
#print axioms gaugeFace
#print axioms forestMove
#print axioms pairing
#print axioms unitSource
#print axioms dualNorm
#print axioms squareStationary
#print axioms orthogonalCost
#print axioms closureResidual
#print axioms squareSum
#print axioms pathSquare
#print axioms chartCircle
#print axioms chartBlend
#print axioms cutFace
#print axioms sparseBudget
#print axioms shell
#print axioms shellRatio
#print axioms iterateShell
#print axioms relativeGap
#print axioms scoreSquare
#print axioms entropyCancel
#print axioms scoreProduct
#print axioms oddPair
#print axioms triangularVariation
#print axioms spectralClock
#print axioms markDistance
#print axioms truncatedClock
#print axioms terminalLoss
#print axioms markedLoss
#print axioms threshold
#print axioms smallError
#print axioms oddWitness
end Observable235
