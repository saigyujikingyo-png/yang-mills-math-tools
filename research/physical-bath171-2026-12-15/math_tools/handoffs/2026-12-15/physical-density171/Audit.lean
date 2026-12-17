import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/- Finite algebra for ND1–59. Conditional laws, Gaussian interpolation,
   derivatives on SU(2), spectral calculus and scaling limits are on paper. -/
namespace Density171

open Finset

theorem steinDifference (a b d c z s : ℝ) :
    (b-d-s)*z+(a-(b-d))*c = (a-s)*c+(b-d-s)*(z-c) := by ring

theorem derivativeTail (x d y : ℝ) (h : 0 ≤ d) :
    2*x*y*d ≤ (x^2+y^2)*d := by
  nlinarith only [mul_nonneg (sq_nonneg (x-y)) h]

theorem spectralDefect {l t u v e : ℝ}
    (he : 0 ≤ e) (ht : t ≤ u) (hl : e*(1-v-t) ≤ l) :
    e*(1-v-u) ≤ l := by
  exact le_trans (mul_le_mul_of_nonneg_left (by linarith) he) hl

theorem lowRank {m w t l z : ℝ}
    (hm : m = t+l) (hu : z ≤ w) (hd : w ≤ l+z) :
    0 ≤ m-w-(t-z) ∧ m-w-(t-z) ≤ l := by
  constructor <;> linarith

theorem minProduct {u v a b t : ℝ}
    (hu : 0 ≤ u) (hv : 0 ≤ v)
    (ha : u ≤ t*a) (hb : v ≤ t*b) :
    u*v ≤ t*min a b*(u+v) := by
  rcases le_total a b with h | h
  · rw [min_eq_left h]
    have hta : 0 ≤ t*a := le_trans hu ha
    exact le_trans (mul_le_mul_of_nonneg_right ha hv)
      (mul_le_mul_of_nonneg_left (by linarith) hta)
  · rw [min_eq_right h, mul_comm u v]
    have htb : 0 ≤ t*b := le_trans hv hb
    exact le_trans (mul_le_mul_of_nonneg_right hb hu)
      (mul_le_mul_of_nonneg_left (by linarith) htb)

theorem oneConvolution {ι : Type*} (S : Finset ι) (u v a b : ι → ℝ)
    (c t : ℝ) (ht : 0 ≤ t)
    (hu : ∀ i ∈ S, 0 ≤ u i) (hv : ∀ i ∈ S, 0 ≤ v i)
    (ha : ∀ i ∈ S, u i ≤ t*a i) (hb : ∀ i ∈ S, v i ≤ t*b i)
    (hc : ∀ i ∈ S, min (a i) (b i) ≤ c) :
    (∑ i ∈ S, u i*v i) ≤ t*c*((∑ i ∈ S, u i) + ∑ i ∈ S, v i) := by
  rw [← sum_add_distrib, mul_sum]
  refine sum_le_sum ?_
  intro i hi
  exact le_trans (minProduct (hu i hi) (hv i hi) (ha i hi) (hb i hi))
    (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (hc i hi) ht)
      (add_nonneg (hu i hi) (hv i hi)))

theorem gaussianTranslation (x t : ℝ) :
    -(x+t)^2+x^2/2 = -(x+2*t)^2/2+t^2 := by ring

theorem twoBins (s t : ℝ) (hs : 0 ≤ s) (ht : 0 ≤ t)
    (h : s < 1) (j : t < 1) : 0 ≤ s+t ∧ s+t < 2 := by
  constructor <;> linarith

theorem tentCell (a b c : ℝ) :
    ((a+b)/2+b)/4 + (b+(b+c)/2)/4 = b+(a-2*b+c)/8 := by ring

theorem separateDifferences (a b c d : ℝ) :
    (a-b)*(c-d)=a*c-b*c-a*d+b*d := by ring

theorem equalHalves {ι : Type*} (S : Finset ι) (p q : ι → ℝ)
    (h : ∑ i ∈ S, (q i)^2 = ∑ i ∈ S, (p i)^2) :
    (∑ i ∈ S, p i*q i) ≤ ∑ i ∈ S, (p i)^2 := by
  have hu : ∑ i ∈ S, 2*(p i*q i) ≤ ∑ i ∈ S, ((p i)^2+(q i)^2) := by
    refine sum_le_sum ?_
    intro i _
    nlinarith only [sq_nonneg (p i-q i)]
  rw [← mul_sum, sum_add_distrib, h] at hu
  linarith

theorem twoConditionalCopies (u v : ℝ) :
    (u+v)^2-(u-v)^2=4*u*v := by ring

theorem oneStep (x y u v z w : ℝ) :
    (x-y-u+v)+(z-w-v+u)=x-y+z-w := by ring

theorem summedResidual (s t u v w : ℝ) :
    s-(u-v)+(t-(v-w)) = s+t-(u-w) := by ring

theorem missingPositive {a b : ℝ} (ha : 1 ≤ a) (hb : b ≤ 1/2) :
    1/4 ≤ (a-b)^2 := by
  nlinarith only [sq_nonneg (a-b-1/2), ha, hb]

theorem extraZero {b : ℝ} (hb : 1/2 ≤ b) :
    1/4 ≤ (0-b)^2 := by
  nlinarith only [sq_nonneg (b-1/2), hb]

theorem errorBudget :
    (1:ℝ)/4096 + 2/1024 + 1/256 < 1/128 := by
  linarith

theorem sidon {j k l r : ℝ}
    (h : j+k = l+r) (g : j^2+k^2 = l^2+r^2) :
    (j-l)*(j-r)=0 := by
  nlinarith only [g, congrArg (fun x : ℝ => x^2) h,
    congrArg (fun x : ℝ => j*x) h]

end Density171
