import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! The finite algebra of EX47, EX50, EX56, EX64, EX67, EX76, EX80, EX82 and EX96--108.
    No Wilson or continuum estimate is stated as an axiom. -/
namespace Press169

open Finset

theorem insert {a b : ℝ} (hab : a + b = 1) (x y z : ℝ) :
    b * (z-x)^2 + a * (z-y)^2 =
      (z-(b*x+a*y))^2 + a*b*(x-y)^2 := by
  have he : b = 1-a := by linarith
  rw [he]
  ring

/-- The heat derivative equals a total derivative minus the convex Hessian cost. -/
theorem convexFlux (u v ux vx uxx vxx px pxx h hp hpp : ℝ) :
    (uxx*v-u*vxx)*h + u*v*hp*pxx + 2*ux*v*hp*px =
      (uxx*v-u*vxx)*h + (ux*v-u*vx)*hp*px +
      (ux*v+u*vx)*hp*px + u*v*(hpp*px^2+hp*pxx) - u*v*hpp*px^2 := by
  ring

theorem conditionalSplit (x y z : ℝ) :
    (x-z)^2 ≤ 2*(x-y)^2 + 2*(y-z)^2 := by
  linarith only [sq_nonneg (x-2*y+z)]

theorem projectionReserve {a b excess volume cost flux d C : ℝ}
    (hd : 0 ≤ d) (eq : a = b + excess)
    (proj : 2*d*flux - d^2*cost ≤ b)
    (pair : volume - C ≤ flux)
    (bound : d*cost ≤ volume) :
    d*volume + excess ≤ a + 2*d*C := by
  linarith only [eq, proj, mul_le_mul_of_nonneg_left pair hd,
                     mul_le_mul_of_nonneg_left bound hd]

theorem jointPressure {q m g t x w d k r J err : ℝ}
    (hq : 0 ≤ q) (hw : w ≤ g) (hc : k+r ≤ 2*w+err)
    (hp : J ≤ q*(5*m/4-5*t/4-g/4-x+d)) :
    J ≤ q*(5*m/4-5*t/4-x-(k+r)/8+d+err/8) := by
  apply le_trans hp
  apply mul_le_mul_of_nonneg_left _ hq
  linarith only [hw, hc]

theorem mixedSquare (w v x y : ℝ) :
    (w*x+v*y)^2 ≤ (w^2+v^2/2)*(x^2+2*y^2) := by
  linarith only [sq_nonneg (2*w*y-v*x)]

theorem radialWeights {ι : Type*} [Fintype ι]
    (mass weight : ι → ℝ) (h : ∀ i, mass i * weight i = 1) :
    ∑ i, mass i * (weight i)^2 = ∑ i, weight i := by
  refine sum_congr rfl ?_
  intro i _
  calc
    _ = (mass i * weight i) * weight i := by ring
    _ = weight i := by rw [h i, one_mul]

theorem radialBound {s p k : ℝ} (hs : 0 < s)
    (h : p^2*s^2 ≤ 2*k*(9*s)) :
    p^2*s ≤ 18*k := by
  apply le_of_mul_le_mul_right _ hs
  linarith only [h]

theorem hardOuter (p t : ℝ) :
    1-t-max (p-t) 0 = min (1-p) (1-t) := by
  rcases le_total t p with hp | hp
  · rw [max_eq_left (by linarith : (0 : ℝ) ≤ p-t),
      min_eq_left (by linarith : 1-p ≤ 1-t)]
    ring
  · rw [max_eq_right (by linarith : p-t ≤ 0),
      min_eq_right (by linarith : 1-t ≤ 1-p)]
    ring

theorem tiltedHinge {p t : ℝ} (hp : 0 ≤ p) (hp1 : p ≤ 1)
    (ht : 0 ≤ t) (ht1 : t ≤ 1) :
    max (p-t) 0 ≤ (1-t)*p := by
  apply max_le
  · linarith only [mul_nonneg ht (sub_nonneg.mpr hp1)]
  · exact mul_nonneg (sub_nonneg.mpr ht1) hp

theorem threeGate {a b c : ℝ} (ha : 0 ≤ a)
    (ha1 : a ≤ 1) (hb1 : b ≤ 1) (hc1 : c ≤ 1) :
    1-a*b*c ≤ (1-a)+(1-b)+(1-c) := by
  have hab : a*b ≤ 1 := by
    exact le_trans (mul_le_of_le_one_right ha hb1) ha1
  have h := mul_nonneg (sub_nonneg.mpr hab) (sub_nonneg.mpr hc1)
  have h' := mul_nonneg (sub_nonneg.mpr ha1) (sub_nonneg.mpr hb1)
  linarith only [h, h']

theorem rarePosterior {p ε : ℝ} (hp : 0 ≤ p) (h : ε ≤ 1-p) :
    ε*p ≤ p*(1-p) := by
  rw [mul_comm ε]
  exact mul_le_mul_of_nonneg_left h hp

theorem hilbertCost {u v x : ℝ}
    (hx : 0 ≤ x) (h1 : x ≤ 1) :
    (u*x)^2 ≤ 2*u*v*x+(u-v)^2*x := by
  have h := mul_nonneg (sq_nonneg u) (mul_nonneg hx (sub_nonneg.mpr h1))
  have h' := mul_nonneg (sq_nonneg v) hx
  linarith only [h, h']

theorem threeNorms {a b c bound : ℝ}
    (hc : 0 ≤ c) (ht : c ≤ bound) :
    2*a*b*c ≤ bound*(a^2+b^2) := by
  have hl := mul_nonneg hc (sq_nonneg (a-b))
  have hr := mul_nonneg (sub_nonneg.mpr ht) (add_nonneg (sq_nonneg a) (sq_nonneg b))
  linarith only [hl, hr]

theorem pairOfWeights (x y u v : ℝ) (h : x^2+y^2 = 1) (k : u^2+v^2 = 1) :
    1-(x*u+y*v) = ((x-u)^2+(y-v)^2)/2 := by
  linarith only [h, k]

theorem collectTerms {s a b c d : ℝ}
    (h : s^2 ≤ a+s*(b+c+d)) :
    s^2 ≤ 2*a+3*(b^2+c^2+d^2) := by
  linarith only [h, sq_nonneg (s-(b+c+d)), sq_nonneg (b-c),
                   sq_nonneg (c-d), sq_nonneg (d-b)]

theorem clippedHeat {x y t A : ℝ}
    (ha : 1 ≤ t*A) (hy : y ≤ 1) (hy' : y ≤ t*x) :
    y ≤ t*min x A := by
  rcases le_total x A with h | h
  · rw [min_eq_left h]
    exact hy'
  · rw [min_eq_right h]
    exact le_trans hy ha

#print axioms insert
#print axioms convexFlux
#print axioms conditionalSplit
#print axioms projectionReserve
#print axioms jointPressure
#print axioms mixedSquare
#print axioms radialWeights
#print axioms radialBound
#print axioms hardOuter
#print axioms tiltedHinge
#print axioms threeGate
#print axioms rarePosterior
#print axioms hilbertCost
#print axioms threeNorms
#print axioms pairOfWeights
#print axioms collectTerms
#print axioms clippedHeat

end Press169
