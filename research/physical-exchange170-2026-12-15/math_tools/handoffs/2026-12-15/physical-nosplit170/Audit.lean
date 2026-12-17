import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Finite scalar checks only. No axiom about a Wilson law or a limit. -/
namespace Nosplit170

open Finset

theorem flux (u v ux uxx vxx px pxx h hp hpp : ℝ) :
    (uxx*v-u*vxx)*h + (2*ux*px + u*pxx)*v*hp =
    v*(uxx*h + 2*ux*hp*px + u*(hpp*px^2 + hp*pxx)) -
      u*h*vxx - u*v*hpp*px^2 := by ring

theorem hingeLe {x t : ℝ} (a : 0 ≤ x) (b : x ≤ 1) (c : 0 ≤ t) (d : t ≤ 1) :
    max (x-t) 0 ≤ (1-t)*x := by
  apply max_le
  · linarith only [mul_nonneg c (sub_nonneg.mpr b)]
  · exact mul_nonneg (sub_nonneg.mpr d) a

theorem hingeComplement {x t : ℝ} :
    max (x - t) 0 - max (t - x) 0 = x-t := by
  rcases le_total x t with h | h
  · rw [max_eq_right (by linarith : x-t ≤ 0), max_eq_left (by linarith : 0 ≤ t-x)]
    ring
  · rw [max_eq_left (by linarith : 0 ≤ x-t), max_eq_right (by linarith : t-x ≤ 0)]
    ring

theorem squareCharge {w v b : ℝ} (h : 0 ≤ b) (q : b ≤ 1) :
    (w*b)^2 ≤ 2*w*v*b + (w-v)^2*b := by
  linarith only [mul_nonneg (sq_nonneg w) (mul_nonneg h (sub_nonneg.mpr q)),
                 mul_nonneg (sq_nonneg v) h]

theorem maxCharge {ι : Type*} [Fintype ι]
    (a : ι → ℝ) (k : ι) :
    (a k)^2 ≤ ∑ j, (a j)^2 := by
  exact single_le_sum (f := fun i ↦ (a i)^2) (fun i _ ↦ sq_nonneg (a i)) (mem_univ k)

theorem harmonicOptimal {w x y a : ℝ}
    (hw : 0 ≤ w) (h : w*y = a) :
    2*a*x - a*y ≤ w*x^2 := by
  rw [← h]
  linarith only [mul_nonneg hw (sq_nonneg (x-y))]

theorem repeatedError {p e : ℝ} (h : 0 ≤ p) (q : e ≤ 1-p) :
    e*p ≤ p*(1-p) := by
  rw [mul_comm e]
  exact mul_le_mul_of_nonneg_left q h

theorem robustExternal {x a b : ℝ} (h : x ≤ a+b) (l : -(a+b) ≤ x) :
    x^2 ≤ 2*a^2+2*b^2 := by
  linarith only [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr l), sq_nonneg (a-b)]

theorem affineStep (y z a b : ℝ) :
    ((1-y)*a+y*b)-((1-z)*a+z*b) = (y-z)*(b-a) := by ring

theorem weightedTail {x p D : ℝ} (h : 0 ≤ x) (d : D ≤ p) :
    D*x ≤ p*x := mul_le_mul_of_nonneg_right d h

theorem traceGap (n b : ℝ) :
    (n+b)*(n+b^3) - (n+b^2)^2 = n*b*(b-1)^2 := by ring

theorem hingeGap (u v : ℝ) :
    u - max (u-v) 0 = min u v := by
  rcases le_total u v with h | h
  · rw [min_eq_left h, max_eq_right (by linarith : u-v ≤ 0)]
    ring
  · rw [min_eq_right h, max_eq_left (by linarith : 0 ≤ u-v)]
    ring

theorem posteriorMargin {p t e : ℝ} (a : 1-p ≤ e/2) (b : t ≤ 1-e) :
    (1-t)/2 ≤ p-t := by linarith

theorem twoTermCurrent (a b x y : ℝ) :
    (a*x+b*y)^2 ≤ (a^2+b^2)*(x^2+y^2) := by
  linarith only [sq_nonneg (a*y-b*x)]

theorem uplift {ι : Type*} [Fintype ι] (a b g : ι → ℝ) (r : ℝ)
    (hb : ∀ i, a i ≤ b i) (hg : ∀ i, (g i)^2 ≤ r) :
    ∑ i, b i * (g i)^2 ≤ ∑ i, a i * (g i)^2 + (∑ i, (b i - a i))*r := by
  rw [sum_mul, ← sum_add_distrib]
  exact sum_le_sum fun i _ ↦ by
    linarith only [mul_nonneg (sub_nonneg.mpr (hb i)) (sub_nonneg.mpr (hg i))]

theorem upliftAttained {ι : Type*} [Fintype ι] (a b g : ι → ℝ) (r : ℝ)
    (h : ∀ i, b i = a i ∨ (g i)^2 = r) :
    ∑ i, b i * (g i)^2 = ∑ i, a i * (g i)^2 + (∑ i, (b i - a i))*r := by
  rw [sum_mul, ← sum_add_distrib]
  refine sum_congr rfl ?_
  intro i _
  rcases h i with he|he <;> rw [he] <;> ring

theorem thresholdLoss (x y s : ℝ) :
    max (x-(1-s)) 0 - max (y-(1-s)) 0 =
    min (1-y) s - min (1-x) s := by
  have aux : ∀ z : ℝ, max (z-(1-s)) 0 = s-min (1-z) s := by
    intro z
    rcases le_total (1-z) s with h|h
    · rw [min_eq_left h, max_eq_left (by linarith : 0 ≤ z-(1-s))]
      ring
    · rw [min_eq_right h, max_eq_right (by linarith : z-(1-s) ≤ 0)]
      ring
  rw [aux x, aux y]
  ring

theorem eventCost {e b total yes : ℝ}
    (h : e ≤ b*total+yes) (g : 2*(b*total) ≤ e) :
    e ≤ 2*yes := by linarith

theorem clippedRatio {x y a b t : ℝ}
    (x0 : a ≤ x) (y0 : y ≤ b)
    (hy : t ≤ y-x) : t ≤ y-a ∧ t ≤ b-x := by
  constructor <;> linarith only [x0, y0, hy]


theorem uniqueVotes {x y : ℝ}
    (p : 11*(43/44 : ℝ) ≤ x) (q : 11*(43/44 : ℝ) ≤ y)
    (r : x+y ≤ 21*(1+2*(1/(8*21) : ℝ))) : False := by linarith

theorem conditionalGap {a b v : ℝ} (ha : a ≤ 1) (h : a ≤ b)
    (q : v-2*a*b+a^2 ≤ 6*(b-a)) : v-a^2 ≤ 8*(b-a) := by
  linarith only [q, mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr h)]

theorem lossBound {D u : ℝ} (hd : D ≤ 1) (g : 0 ≤ D)
    (p : u^2 ≤ 2*D) : (D+u)^2 ≤ 6*D := by
  linarith only [p, sq_nonneg (D-u), mul_nonneg g (sub_nonneg.mpr hd)]

#print axioms flux
#print axioms hingeLe
#print axioms hingeComplement
#print axioms squareCharge
#print axioms maxCharge
#print axioms harmonicOptimal
#print axioms repeatedError
#print axioms robustExternal
#print axioms affineStep
#print axioms weightedTail
#print axioms traceGap
#print axioms hingeGap
#print axioms posteriorMargin
#print axioms twoTermCurrent

#print axioms uplift
#print axioms upliftAttained
#print axioms thresholdLoss
#print axioms eventCost
#print axioms clippedRatio

#print axioms uniqueVotes
#print axioms conditionalGap
#print axioms lossBound

end Nosplit170
