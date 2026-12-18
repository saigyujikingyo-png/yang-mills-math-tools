import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Discrete inequalities used in DPL. All sums have arbitrary finite index sets.
   Disintegration, Wilson estimates, Fourier inversion and limiting statements
   are separate arguments in README.md. -/
namespace Pulse186
open Finset

section FiniteInequalities
variable {ι : Type}

theorem posteriorDefect (p q : ℝ) (h : p^2 ≤ q) (hq : q ≤ p) :
    1-p ≤ 1-q ∧ 1-q ≤ 2*(1-p) := by
  constructor <;> nlinarith [sq_nonneg (1-p)]

theorem trueVote (d z x : ℝ) (hx : x ≤ 2*d) (hz : z ≤ x+d) : z ≤ 3*d := by
  linarith

theorem resetPrior (ε e e' : ℝ) (h : e ≤ ε) (h' : e' ≤ e+ε) :
    e' ≤ 2*ε := by linarith

theorem listMass (s : Finset ι) (p r : ι → ℝ) (a b : ℝ)
    (ha : 0 < a) (hb : 0 ≤ b) (hp : ∀ i ∈ s, p i ≤ b)
    (hr : ∀ i ∈ s, a ≤ r i) :
    ∑ i ∈ s, p i ≤ b*(∑ i ∈ s, r i)/a := by
  apply (le_div_iff₀ ha).mpr
  rw [sum_mul, mul_sum]
  exact sum_le_sum (fun i hi => (mul_le_mul_of_nonneg_right (hp i hi) ha.le).trans
    (mul_le_mul_of_nonneg_left (hr i hi) hb))

theorem commonProjection (s : Finset ι) (p q : ι → ℝ) :
    ∑ i ∈ s, min (p i) (q i) ≤ min (∑ i ∈ s, p i) (∑ i ∈ s, q i) := by
  exact le_min (sum_le_sum (fun _ _ => min_le_left _ _))
    (sum_le_sum (fun _ _ => min_le_right _ _))

theorem commonScale (a b k : ℝ) (ha : 0 ≤ a) (hk : 1 ≤ k) :
    min a (k*b) ≤ k*min a b := by
  rw [mul_min_of_nonneg _ _ (show 0 ≤ k by linarith)]
  exact le_min ((min_le_left _ _).trans (by nlinarith)) (min_le_right _ _)

theorem squareMean (s : Finset ι) (p v : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*v i)^2 ≤ ∑ i ∈ s, p i*v i^2 := by
  have h := sum_sq_le_sum_mul_sum_of_sq_le_mul s (f := p)
    (g := fun i => p i*v i^2) (r := fun i => p i*v i)
    hp (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
    (fun _ _ => by ring_nf; exact le_rfl)
  rwa [ht, one_mul] at h

theorem rootPair (r f g : ℝ) (hf : 0 ≤ f) (hg : 0 ≤ g)
    (h : r^4 ≤ f*g) : r^2 ≤ Real.sqrt f*Real.sqrt g := by
  have h1 : (r^2)^2 ≤ (Real.sqrt f*Real.sqrt g)^2 := by
    rw [mul_pow, Real.sq_sqrt hf, Real.sq_sqrt hg]
    linarith
  exact le_of_sq_le_sq h1 (by positivity)

theorem squareRootSum (s : Finset ι) (f g : ι → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (hg : ∀ i ∈ s, 0 ≤ g i) :
    (∑ i ∈ s, Real.sqrt (f i*g i))^2 ≤ (∑ i ∈ s, f i)*(∑ i ∈ s, g i) := by
  exact sum_sq_le_sum_mul_sum_of_sq_le_mul s hf hg
    (fun i hi => (Real.sq_sqrt (mul_nonneg (hf i hi) (hg i hi))).le)

theorem fourthBound (x a b A B : ℝ) (hx : x^2 ≤ a*b)
    (ha : a^2 ≤ A) (hb : b^2 ≤ B) :
    x^4 ≤ A*B := by
  calc
    _ = (x^2)^2 := by ring
    _ ≤ (a*b)^2 := pow_le_pow_left₀ (sq_nonneg _) hx _
    _ = a^2*b^2 := mul_pow _ _ _
    _ ≤ _ := mul_le_mul ha hb (sq_nonneg _) ((sq_nonneg _).trans ha)

theorem holderFour (s : Finset ι) (v a b c d : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (hc : ∀ i ∈ s, 0 ≤ c i) (hd : ∀ i ∈ s, 0 ≤ d i)
    (hv : ∀ i ∈ s, v i^4 ≤ (a i*b i)*(c i*d i)) :
    (∑ i ∈ s, v i)^4 ≤
      ((∑ i ∈ s, a i)*(∑ i ∈ s, b i))*((∑ i ∈ s, c i)*(∑ i ∈ s, d i)) := by
  have h := sum_sq_le_sum_mul_sum_of_sq_le_mul s (r := v)
    (f := fun i => Real.sqrt (a i*b i)) (g := fun i => Real.sqrt (c i*d i))
    (fun _ _ => Real.sqrt_nonneg _) (fun _ _ => Real.sqrt_nonneg _)
    (fun i hi => rootPair _ _ _ (mul_nonneg (ha i hi) (hb i hi))
      (mul_nonneg (hc i hi) (hd i hi)) (hv i hi))
  exact fourthBound _ _ _ _ _ h (squareRootSum _ _ _ ha hb) (squareRootSum _ _ _ hc hd)

theorem holderThree (s : Finset ι) (v a b c : ι → ℝ)
    (hv : ∀ i ∈ s, 0 ≤ v i) (ha : ∀ i ∈ s, 0 ≤ a i)
    (hb : ∀ i ∈ s, 0 ≤ b i) (hc : ∀ i ∈ s, 0 ≤ c i)
    (h : ∀ i ∈ s, v i^3 ≤ a i*(b i*c i)) :
    (∑ i ∈ s, v i)^3 ≤ (∑ i ∈ s, a i)*((∑ i ∈ s, b i)*(∑ i ∈ s, c i)) := by
  have hp := sum_nonneg hv
  rcases hp.eq_or_lt with hl | hl
  · rw [← hl, zero_pow (by decide : (3:ℕ) ≠ 0)]
    exact mul_nonneg (sum_nonneg ha) (mul_nonneg (sum_nonneg hb) (sum_nonneg hc))
  have h4 := holderFour s v v a b c hv ha hb hc (fun i hi => by
    linarith [mul_le_mul_of_nonneg_left (h i hi) (hv i hi)])
  apply le_of_mul_le_mul_left _ hl
  linarith

theorem amplitudeSquare (α t h : ℝ) (ht : t^2 = α) :
    (h/t)^2 = h^2/α := by rw [div_pow, ht]

theorem errorOverMass (e a : ℝ) (he : 0 ≤ e) (h : e ≤ a^2) :
    (e/a)^2 ≤ e := by
  by_cases ha : a = 0
  · simpa [ha] using he
  rw [div_pow]
  exact (div_le_iff₀ (sq_pos_of_ne_zero ha)).mpr
    (by nlinarith [mul_le_mul_of_nonneg_left h he])

theorem pairLoss (s : Finset ι) (p e a : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∑ i ∈ s, p i = 1)
    (he : ∀ i ∈ s, 0 ≤ e i) (ha : ∀ i ∈ s, e i ≤ a i^2) :
    (∑ i ∈ s, p i*(e i/a i))^2 ≤ ∑ i ∈ s, p i*e i := by
  apply (squareMean s p (fun i => e i/a i) hp ht).trans
  exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left
    (errorOverMass _ _ (he i hi) (ha i hi)) (hp i hi))

end FiniteInequalities

section Density
variable {ι κ : Type}

theorem diagonalMix (s : Finset ι) (p m u v : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hu : ∀ i ∈ s, 0 ≤ u i)
    (hv : ∀ i ∈ s, 0 ≤ v i) (h : ∀ i ∈ s, (c*m i)^2 ≤ u i*v i) :
    (c*∑ i ∈ s, p i*m i)^2 ≤ (∑ i ∈ s, p i*u i)*(∑ i ∈ s, p i*v i) := by
  rw [mul_sum]
  apply sum_sq_le_sum_mul_sum_of_sq_le_mul
  · exact fun i hi => mul_nonneg (hp i hi) (hu i hi)
  · exact fun i hi => mul_nonneg (hp i hi) (hv i hi)
  · intro i hi
    linarith [mul_le_mul_of_nonneg_left (h i hi) (sq_nonneg (p i))]

theorem rightCap (s : Finset ι) (p a : ι → ℝ) (k q : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, a i ≤ k*q) :
    ∑ i ∈ s, p i*a i ≤ k*(∑ i ∈ s, p i)*q := by
  rw [mul_comm k, mul_assoc, sum_mul]
  exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi))

theorem armSquare (s : Finset ι) (a m t : ι → ℝ) (z : ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hs : ∑ i ∈ s, a i ≤ z) :
    (∑ i ∈ s, a i*m i/t i)^2 ≤ z*(∑ i ∈ s, a i*m i^2/t i^2) := by
  have hg : ∀ i ∈ s, 0 ≤ a i*m i^2/t i^2 :=
    fun i hi => div_nonneg (mul_nonneg (ha i hi) (sq_nonneg _)) (sq_nonneg _)
  have h := sum_sq_le_sum_mul_sum_of_sq_le_mul s (r := fun i => a i*m i/t i)
    ha hg (fun _ _ => by rw [div_pow, mul_pow]; ring_nf; exact le_rfl)
  exact h.trans (mul_le_mul_of_nonneg_right hs (sum_nonneg hg))

theorem armCancellation (v : Finset κ) (m : κ → ℝ) (t x : ℝ)
    (h : ∑ i ∈ v, m i = t^2) (ht : t ≠ 0) :
    ∑ i ∈ v, m i*x/t^2 = x := by
  simp only [div_eq_mul_inv, ← sum_mul, h]
  field_simp

theorem armIntegral (s : Finset ι) (v : Finset κ) (p t x : ι → ℝ) (m : ι → κ → ℝ)
    (h : ∀ i ∈ s, ∑ j ∈ v, m i j = (t i)^2) (ht : ∀ i ∈ s, t i ≠ 0) :
    (∑ j ∈ v, ∑ i ∈ s, m i j*(p i*x i^2)/t i^2) = ∑ i ∈ s, p i*x i^2 := by
  rw [sum_comm]
  exact sum_congr rfl (fun i hi => armCancellation _ _ _ _ (h i hi) (ht i hi))

theorem selectOne (s : Finset ι) (v : ι → ℝ) (j : ι) (hj : j ∈ s) :
    v j^2 ≤ ∑ i ∈ s, v i^2 :=
  single_le_sum (fun _ _ => sq_nonneg _) hj

theorem collapseRow (s : Finset ι) (q k b : ι → ℝ) (A : ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (ht : ∑ i ∈ s, q i = 1)
    (hb : ∀ i ∈ s, 0 ≤ b i) (hA : 0 ≤ A)
    (h : ∀ i ∈ s, k i^2 ≤ A*q i*b i) :
    (∑ i ∈ s, k i)^2 ≤ A*(∑ i ∈ s, b i) := by
  have hh := sum_sq_le_sum_mul_sum_of_sq_le_mul s (r := k)
    hq (g := fun i => A*b i) (fun i hi => mul_nonneg hA (hb i hi))
    (fun i hi => by linarith [h i hi])
  rwa [ht, one_mul, ← mul_sum] at hh

theorem massInterpolation (s : Finset ι) (v t : ι → ℝ)
    (hv : ∀ i ∈ s, 0 ≤ v i) (ht : ∀ i ∈ s, 0 < t i) :
    (∑ i ∈ s, v i)^3 ≤
      (∑ i ∈ s, v i/(t i)^2)*(∑ i ∈ s, v i*t i)^2 := by
  rw [sq]
  apply holderThree
  · exact hv
  · exact fun i hi => div_nonneg (hv i hi) (sq_nonneg _)
  · exact fun i hi => mul_nonneg (hv i hi) (ht i hi).le
  · exact fun i hi => mul_nonneg (hv i hi) (ht i hi).le
  · intro i hi
    have hh := ht i hi
    apply le_of_eq
    field_simp

theorem marginalPower (s : Finset ι) (r d c : ι → ℝ)
    (hc : ∀ i ∈ s, 0 ≤ c i) (ht : ∑ i ∈ s, c i ≤ 1)
    (h : ∀ i ∈ s, r i^3 ≤ c i*d i^2) :
    (∑ i ∈ s, Real.sqrt (r i^3))^2 ≤ ∑ i ∈ s, d i^2 := by
  have hs : ∀ i ∈ s, Real.sqrt (r i^3)^2 ≤ c i*d i^2 := by
    intro i hi
    rcases le_total 0 (r i^3) with hr|hr
    · rw [Real.sq_sqrt hr]
      exact h i hi
    · rw [Real.sqrt_eq_zero_of_nonpos hr, zero_pow (by decide : (2:ℕ) ≠ 0)]
      exact mul_nonneg (hc i hi) (sq_nonneg _)
  have hh := sum_sq_le_sum_mul_sum_of_sq_le_mul s hc
    (g := fun i => d i^2) (fun _ _ => sq_nonneg _) hs
  exact hh.trans (by simpa only [one_mul] using
    mul_le_mul_of_nonneg_right ht (sum_nonneg (s := s) (f := fun i => d i^2)
      (fun _ _ => sq_nonneg _)))

theorem weightedFourth (s : Finset ι) (p w : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*w i)^4 ≤ (∑ i ∈ s, p i)^3*(∑ i ∈ s, p i*w i^4) := by
  have h := holderFour s (fun i => p i*w i) p p p (fun i => p i*w i^4)
    hp hp hp (fun i hi => mul_nonneg (hp i hi) (by positivity))
    (fun _ _ => by ring_nf; exact le_rfl)
  linarith

theorem columnPrediction (s : Finset ι) (p r w : ι → ℝ) (q : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hr : ∀ i ∈ s, 0 ≤ r i)
    (hu : ∀ i ∈ s, r i ≤ q) :
    (∑ i ∈ s, p i*r i*w i)^4 ≤
    (∑ i ∈ s, p i*r i)^3*(q*(∑ i ∈ s, p i*w i^4)) := by
  have h := weightedFourth s (fun i => p i*r i) w
    (fun i hi => mul_nonneg (hp i hi) (hr i hi))
  apply h.trans
  apply mul_le_mul_of_nonneg_left _ (pow_nonneg
    (sum_nonneg (fun i hi => mul_nonneg (hp i hi) (hr i hi))) _)
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  have hq := mul_le_mul_of_nonneg_left (hu i hi) (hp i hi)
  linarith [mul_le_mul_of_nonneg_right hq (show 0 ≤ w i^4 by positivity)]

theorem conditionalPrediction (s : Finset ι) (r q b h : ι → ℝ)
    (hr : ∀ i ∈ s, 0 ≤ r i) (hq : ∀ i ∈ s, 0 ≤ q i)
    (hb : ∀ i ∈ s, 0 ≤ b i)
    (hh : ∀ i ∈ s, h i^4 ≤ r i^3*(q i*b i)) :
    (∑ i ∈ s, h i)^4 ≤ (∑ i ∈ s, Real.sqrt (r i^3))^2*
      ((∑ i ∈ s, q i)*(∑ i ∈ s, b i)) := by
  rw [sq]
  apply holderFour s h _ _ q b (fun _ _ => Real.sqrt_nonneg _)
    (fun _ _ => Real.sqrt_nonneg _) hq hb
  intro i hi
  rw [← sq, Real.sq_sqrt (pow_nonneg (hr i hi) _)]
  exact hh i hi

theorem marginalPrediction (s : Finset ι) (r v : ι → ℝ)
    (hr : ∀ i ∈ s, 0 ≤ r i) (hv : ∀ i ∈ s, 0 ≤ v i) :
    (∑ i ∈ s, r i*v i)^3 ≤ (∑ i ∈ s, v i^3)*(∑ i ∈ s, Real.sqrt (r i^3))^2 := by
  rw [sq]
  apply holderThree
  · exact fun i hi => mul_nonneg (hr i hi) (hv i hi)
  · exact fun i hi => pow_nonneg (hv i hi) _
  · exact fun _ _ => Real.sqrt_nonneg _
  · exact fun _ _ => Real.sqrt_nonneg _
  · intro i hi
    rw [← sq, Real.sq_sqrt (pow_nonneg (hr i hi) _), mul_pow, mul_comm]
end Density

section Length
variable {ι : Type}

theorem kernelToPrediction (s : Finset ι) (r c d q w h : ι → ℝ) (k r0 δ : ℝ)
    (hr : ∀ i ∈ s, 0 ≤ r i) (hc : ∀ i ∈ s, 0 ≤ c i)
    (hq : ∀ i ∈ s, 0 ≤ q i) (hw : ∀ i ∈ s, 0 ≤ w i)
    (ht : ∑ i ∈ s, c i ≤ 1)
    (hi : ∀ i ∈ s, r i^3 ≤ c i*d i^2)
    (hd : ∑ i ∈ s, d i^2 ≤ k*r0*δ) (hk : ∑ i ∈ s, q i = k)
    (hh : ∀ i ∈ s, h i^4 ≤ r i^3*(q i*w i)) :
    (∑ i ∈ s, h i)^4 ≤ k^2*r0*δ*(∑ i ∈ s, w i) := by
  have h1 := conditionalPrediction s r q w h hr hq hw hh
  have h2 := (marginalPower s r d c hc ht hi).trans hd
  have h3 := mul_le_mul_of_nonneg_right h2 (mul_nonneg (sum_nonneg hq) (sum_nonneg hw))
  rw [hk] at h1 h3
  linarith

theorem combineFourth (x y : ℝ) : (x+y)^4 ≤ 8*(x^4+y^4) := by
  have h : (x+y)^2 ≤ 2*(x^2+y^2) := by nlinarith [sq_nonneg (x-y)]
  have h' := pow_le_pow_left₀ (sq_nonneg _) h 2
  nlinarith [sq_nonneg (x^2-y^2)]

theorem combineThird (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (x+y)^3 ≤ 4*(x^3+y^3) := by
  linarith [mul_nonneg (add_nonneg hx hy) (sq_nonneg (x-y))]

theorem fourthLoss (h e a t b : ℝ) (he : h ≤ e+a+t) (ha : 0 ≤ a)
    (ht : 0 ≤ t) (hb : t^4 ≤ b) :
    max (h-e) 0 ^ 4 ≤ 8*(a^4+b) := by
  have hm : max (h-e) 0 ≤ a+t := max_le (by linarith) (by linarith)
  have hp := pow_le_pow_left₀ (le_max_right _ _) hm 4
  linarith [combineFourth a t]

theorem thirdLoss (h e a t b : ℝ) (he : h ≤ e+a+t) (ha : 0 ≤ a)
    (ht : 0 ≤ t) (hb : t^3 ≤ b) :
    max (h-e) 0 ^ 3 ≤ 4*(a^3+b) := by
  have hm : max (h-e) 0 ≤ a+t := max_le (by linarith) (by linarith)
  have hp := pow_le_pow_left₀ (le_max_right _ _) hm 3
  linarith [combineThird a t ha ht]

theorem boundedWeight (x : ℝ) (hx : 0 ≤ x) : min 1 x ^ 4 ≤ x := by
  have hl := le_min (show (0:ℝ) ≤ 1 by norm_num) hx
  have ht : min 1 x ^ 2 ≤ min 1 x := by
    nlinarith [mul_le_mul_of_nonneg_left (min_le_left (1:ℝ) x) hl]
  have h2 := pow_le_pow_left₀ (sq_nonneg _) ht 2
  linarith [min_le_right (1:ℝ) x]

theorem chooseOneThreshold (h R s a e : ℝ) (hh : 0 < h) (hs : 0 < s)
    (ht : 2*s*R = h) (hu : h ≤ e+s*R) (ha : s*e^4 ≤ a) :
    h^5 ≤ 32*a*R := by
  have h1 : h ≤ 2*e := by linarith
  have h2 := pow_le_pow_left₀ hh.le h1 4
  apply le_of_mul_le_mul_left _ hs
  have h3 := mul_le_mul_of_nonneg_left h2 (mul_pos hs hh).le
  have h4 : 0 ≤ R := nonneg_of_mul_nonneg_right (by linarith : 0 ≤ 2*s*R)
    (by positivity : 0 < 2*s)
  linarith [mul_le_mul_of_nonneg_right ha (mul_nonneg hs.le h4),
    congrArg (fun x : ℝ => x*(s*e^4)) ht]

theorem chooseTwoThreshold (h R s a e : ℝ) (hh : 0 < h) (hs : 0 < s)
    (ht : 2*s^2*R = h) (hu : h ≤ e+s^2*R) (ha : s*e^4 ≤ a) :
    h^9 ≤ 512*a^2*R := by
  have h1 : h ≤ 2*e := by linarith
  have h2 := pow_le_pow_left₀ hh.le h1 8
  have h3 : 0 ≤ R := nonneg_of_mul_nonneg_right (by linarith : 0 ≤ 2*s^2*R)
    (by positivity : 0 < 2*s^2)
  have h4 := pow_le_pow_left₀ (show 0 ≤ s*e^4 by positivity) ha 2
  have h5 := mul_le_mul_of_nonneg_right h4 h3
  linarith [mul_le_mul_of_nonneg_right h2 hh.le,
    congrArg (fun x : ℝ => x*e^8) ht]

theorem segmentReconnection (s : Finset ι) (u v : ι → ℝ) (y z : ℝ)
    (hy : y = 2*∑ i ∈ s, u i) (hz : z = 2*∑ i ∈ s, v i) :
    y = z+2*∑ i ∈ s, (u i-v i) := by
  rw [sum_sub_distrib]
  linarith

theorem coveringLength (n h c : ℝ) : 2*(2*n*h)*c = 4*n*h*c := by ring

theorem halfScale (u v x : ℝ) (hx : x = (u+v)/2) :
    u-x = (u-v)/2 ∧ v-x = (v-u)/2 := by constructor <;> linarith

theorem dyadicCap (v a : ℝ) (h : |v| ≤ a) : min 1 (v^2) ≤ a^2 := by
  have h1 := pow_le_pow_left₀ (abs_nonneg _) h 2
  rw [sq_abs] at h1
  exact (min_le_right _ _).trans h1

theorem tailQuantile (b c a p : ℝ) (hb : c ≤ b) (ha : a^2 ≤ c/2)
    (hu : b ≤ a^2+p) : c/2 ≤ p := by linarith

theorem bandWidth (m q M L : ℝ) :
    m^2/((M/q)^2*L^2) = m^2*q^2/(M^2*L^2) := by
  simp only [div_eq_mul_inv, mul_inv, inv_inv, mul_pow, inv_pow]
  ring

theorem roundedPair (a b u v h : ℝ)
    (ha : |a-u| ≤ h/2) (hb : |b-v| ≤ h/2) :
    |(a+b)/2-(u+v)/2| ≤ h/2 := by
  rw [abs_le] at ha hb ⊢
  constructor <;> linarith

theorem binLoss (h x : ℝ) (hx : h ≤ x) :
    (4:ℝ)*h ≤ 4*x := by linarith

theorem tiltedRatio (p q r s : ℝ) (hq : q ≠ 0) (hs : s ≠ 0) :
    (p*s)*(r/s)/q^2 = p*r/q^2 := by field_simp

theorem moderateShift (h R v : ℝ) (hh : 0 ≤ h) (hr : 0 ≤ R) (hv : |v| ≤ 2*h) :
    |v| * (R+|v|) ≤ 4*h*(R+h) := by
  have h1 := mul_le_mul hv (add_le_add_right hv R) (by positivity) (by positivity)
  nlinarith [mul_nonneg hh hr]

theorem shiftedExponent (T a b : ℝ) (ht : 0 ≤ T)
    (hb : a ≤ b/2) :
    a*T-b*T ≤ -b*T/2 := by nlinarith

theorem tripleError (d b m : ℝ) (h : m ≤ 7*d+b) (k : ℝ) (hk : 1 ≤ k) :
    2*(1+k)*m ≤ 2*(1+k)*(7*d+b) :=
  mul_le_mul_of_nonneg_left h (by linarith)

end Length

section Compact
variable {ι κ : Type}

noncomputable def signal (f d m : ℝ) := f*d/(f+d+m)

theorem signalBounds (f d m : ℝ) (hf : 0 ≤ f) (hd : 0 ≤ d) (hm : 0 < m) :
    0 ≤ signal f d m ∧ 4*signal f d m ≤ f+d := by
  unfold signal
  constructor
  · positivity
  · rw [← mul_div_assoc]
    apply (div_le_iff₀ (by positivity : 0 < f+d+m)).mpr
    nlinarith [sq_nonneg (f-d)]

theorem signalWeight (f d m : ℝ) :
    signal f d m = min f d*(max f d/(f+d+m)) := by
  unfold signal
  rcases le_total f d with h|h
  · rw [min_eq_left h, max_eq_right h, ← mul_div_assoc]
  · rw [min_eq_right h, max_eq_left h, ← mul_div_assoc, mul_comm d f]

theorem weightBounds (f d m : ℝ) (hf : 0 ≤ f) (hd : 0 ≤ d) (hm : 0 < m) :
    max f d/(f+d+m) ≤ 1 ∧ max f d/(f+d+m) ≤ (f+d)/m := by
  have h : max f d ≤ f+d := max_le (by linarith) (by linarith)
  constructor
  · exact (div_le_iff₀ (by positivity : 0 < f+d+m)).mpr (by linarith)
  · apply div_le_div₀ (by positivity) h hm
    linarith

theorem harmonicCauchy (a f d k m : ℝ)
    (ha : 0 ≤ a) (hf : a ≤ f) (hd : a ≤ k*d)
    (hd0 : 0 ≤ d) (hm : 0 < m) :
    a^2 ≤ signal f d m*(k*a+a+k*m) := by
  have hf0 := ha.trans hf
  unfold signal
  rw [div_mul_eq_mul_div]
  apply (le_div_iff₀ (by positivity : 0 < f+d+m)).mpr
  have h1 := mul_le_mul_of_nonneg_right hd (mul_nonneg ha hf0)
  have h2 := mul_le_mul_of_nonneg_right hf (mul_nonneg ha hd0)
  have h3 := mul_le_mul_of_nonneg_right (mul_le_mul hf hd ha hf0) hm.le
  linarith

theorem harmonicThird (a f d q m : ℝ) (ha : 0 ≤ a)
    (hf : a ≤ f) (hq : a ≤ q) (hd : 0 < d) (hm : 0 < m) :
    a^3 ≤ signal f d m*((a*q/d)*(a+d+m)) := by
  have hf0 := ha.trans hf
  unfold signal
  have h1 := mul_le_mul_of_nonneg_right hq (mul_nonneg ha hf0)
  have h3 := mul_le_mul_of_nonneg_right (mul_le_mul hf hq ha hf0) hm.le
  have aux : a^2*(f+d+m) ≤ f*q*(a+d+m) := by
    nlinarith [mul_le_mul_of_nonneg_left (mul_le_mul hf hq ha hf0) hd.le]
  have h4 := mul_le_mul_of_nonneg_left aux ha
  field_simp
  linarith

theorem weightedHarmonic (a f d q m w : ℝ) (ha : 0 ≤ a) (hf : a ≤ f)
    (hq : a ≤ q) (hd : 0 < d) (hm : 0 < m) (hw : 0 ≤ w) (hu : w ≤ 1) :
    (w*a)^3 ≤ signal f d m*((w*a*q/d)*(w*a+d+w*m)) := by
  have hf0 := ha.trans hf
  have h := mul_le_mul_of_nonneg_left (harmonicThird a f d q m ha hf hq hd hm)
    (show 0 ≤ w^3 by positivity)
  calc
    _ ≤ signal f d m*((w*a*q/d)*(w^2*(a+d+m))) := by
      simp only [div_eq_mul_inv] at h ⊢
      linarith
    _ ≤ _ := by
      have h1 : w^2 ≤ w := by nlinarith
      have h2 : w^2*(a+d+m) ≤ w*a+d+w*m := by
        nlinarith [mul_le_mul_of_nonneg_right h1 (show 0 ≤ a+d+m by positivity)]
      have q0 := ha.trans hq
      exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h2 (by positivity))
        (signalBounds f d m hf0 hd.le hm).1

theorem finiteHarmonic (s : Finset ι) (v j u w : ι → ℝ) (k R H : ℝ)
    (hv : ∀ i ∈ s, 0 ≤ v i) (hj : ∀ i ∈ s, 0 ≤ j i)
    (hu : ∀ i ∈ s, 0 ≤ u i) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hp : ∀ i ∈ s, v i^3 ≤ j i*(u i*w i))
    (h1 : ∑ i ∈ s, u i ≤ k) (h2 : ∑ i ∈ s, w i ≤ H+1+R)
    (h3 : ∑ i ∈ s, v i = H) :
    H^3 ≤ k*(1+H+R)*(∑ i ∈ s, j i) := by
  have h := holderThree s v j u w hv hj hu hw hp
  rw [h3] at h
  have hm := mul_le_mul h1 h2 (sum_nonneg hw) ((sum_nonneg hu).trans h1)
  linarith [mul_le_mul_of_nonneg_left hm (sum_nonneg hj)]

theorem rectangularMean (s : Finset ι) (t : Finset κ) (p : ι → ℝ)
    (q : κ → ℝ) (b : ι → κ → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∑ i ∈ s, p i = 1)
    (hq : ∀ j ∈ t, 0 ≤ q j) (hu : ∑ j ∈ t, q j = 1) :
    (∑ j ∈ t, q j*(∑ i ∈ s, p i*b i j))^4 ≤
      ∑ i ∈ s, p i*(∑ l ∈ s, p l*(∑ j ∈ t, q j*(b i j*b l j))^2) := by
  let r (i l : ι) := ∑ j ∈ t, q j*(b i j*b l j)
  have h := squareMean t q (fun j => ∑ i ∈ s, p i*b i j) hq hu
  have he : (∑ j ∈ t, q j*(∑ i ∈ s, p i*b i j)^2) =
      ∑ i ∈ s, p i*(∑ l ∈ s, p l*r i l) := by
    simp only [r, sq, mul_sum, sum_mul]
    rw [sum_comm]
    apply sum_congr rfl
    intro i _
    rw [sum_comm]
    apply sum_congr rfl
    intro l _
    apply sum_congr rfl
    intro j _
    ring
  rw [he] at h
  have h1 := pow_le_pow_left₀ (sq_nonneg _) h 2
  have h2 := squareMean s p (fun i => ∑ l ∈ s, p l*r i l) hp ht
  have h3 := sum_le_sum (s := s) (fun i hi =>
    mul_le_mul_of_nonneg_left (squareMean s p (r i) hp ht) (hp i hi))
  rw [← pow_mul] at h1
  exact h1.trans (h2.trans h3)

theorem gateMass (s : Finset ι) (p b : ι → ℝ) (u : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∑ i ∈ s, p i = 1)
    (gu : 0 ≤ u) (h : ∑ i ∈ s, p i*b i = 2*u) :
    u ≤ ∑ i ∈ s, p i*(if b i ≥ u then b i else 0) := by
  have aux : (∑ i ∈ s, p i*b i) ≤
      ∑ i ∈ s, (p i*(if b i ≥ u then b i else 0)+p i*u) := by
    apply sum_le_sum
    intro i hi
    by_cases hb : b i ≥ u
    · rw [if_pos hb]
      linarith [mul_nonneg (hp i hi) gu]
    · rw [if_neg hb, mul_zero, zero_add]
      exact mul_le_mul_of_nonneg_left (le_of_not_ge hb) (hp i hi)
  rw [sum_add_distrib, ← sum_mul, ht, h] at aux
  linarith

end Compact

section JointWindow
variable {ι : Type}

theorem compactFraction (x a b c : ℝ) (ha : 0 < a) :
    a*signal (x/a) b c = x*a*b/(x+a*(b+c)) := by
  unfold signal
  have he : x/a+b+c = (x+a*(b+c))/a := by field_simp; ring
  rw [he, div_div_eq_mul_div, ← mul_div_assoc]
  congr 1
  field_simp

theorem harmonicMonotone (x y d m : ℝ) (hx : 0 ≤ x) (hy : x ≤ y)
    (hd : 0 ≤ d) (hm : 0 < m) :
    0 ≤ signal y d m-signal x d m ∧ signal y d m-signal x d m ≤ y-x := by
  have hy0 := hx.trans hy
  have hD : 0 < (x+d+m)*(y+d+m) := by positivity
  have he : signal y d m-signal x d m =
      (y-x)*(d*(d+m))/((x+d+m)*(y+d+m)) := by
    unfold signal
    field_simp
    ring
  rw [he]
  have h1 : d*(d+m) ≤ (x+d+m)*(y+d+m) := by nlinarith
  exact ⟨div_nonneg (mul_nonneg (sub_nonneg.mpr hy) (by positivity)) hD.le,
    (div_le_iff₀ hD).mpr (mul_le_mul_of_nonneg_left h1 (sub_nonneg.mpr hy))⟩

theorem harmonicSymmetry (x d m : ℝ) : signal x d m = signal d x m := by
  unfold signal
  rw [add_comm x d, mul_comm x d]

theorem harmonicSlope (x y d m : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hd : 0 ≤ d) (hm : 0 < m) :
    |signal y d m-signal x d m| ≤ |y-x| := by
  rcases le_total x y with h|h
  · obtain ⟨h1, h2⟩ := harmonicMonotone x y d m hx h hd hm
    rwa [abs_of_nonneg h1, abs_of_nonneg (sub_nonneg.mpr h)]
  · obtain ⟨h1, h2⟩ := harmonicMonotone y x d m hy h hd hm
    rwa [abs_sub_comm, abs_sub_comm y x, abs_of_nonneg h1, abs_of_nonneg (sub_nonneg.mpr h)]

theorem harmonicRow (x a b d m : ℝ) (hx : 0 ≤ x) (ha : 0 < a)
    (hb : a ≤ b) (hd : 0 ≤ d) (hm : 0 < m) :
    x*b*d/(x+b*(d+m))-x*a*d/(x+a*(d+m)) ≤ d*(b-a) := by
  have hb0 := ha.trans_le hb
  have h1 : x^2 ≤ (x+a*(d+m))*(x+b*(d+m)) := by
    rw [sq]
    apply mul_le_mul (by nlinarith) (by nlinarith) hx (by positivity)
  have h2 := mul_le_mul_of_nonneg_left h1 (mul_nonneg hd (sub_nonneg.mpr hb))
  field_simp
  linarith

theorem jointBudget (x y z r : ℝ) (hx : x ≤ r) (hy : y ≤ r) (hz : z ≤ r) :
    x+y+z ≤ 3*r := by linarith

theorem visibleGate (f d m t : ℝ) (hf : 0 ≤ f) (hd : 0 ≤ d) (hm : 0 < m)
    (ht : 0 ≤ t) (hb : t ≤ f/(f+d+m)) :
    t*m ≤ f := by
  have hh := (le_div_iff₀ (by positivity : 0 < f+d+m)).mp hb
  nlinarith

theorem crossGate (f d m : ℝ) (hf : 0 ≤ f) (hd : 0 < d) (hm : 0 < m) :
    f/(f+d+m) ≤ 1 ∧ f/(f+d+m) ≤ f/d := by
  constructor
  · exact (div_le_iff₀ (by positivity : 0 < f+d+m)).mpr (by linarith)
  · exact div_le_div₀ hf le_rfl hd (by linarith)

theorem rectangleDensity (a b c d A B C D : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (h1 : a ≤ 1) (h2 : b ≤ 1) (h3 : c ≤ 1) (h4 : d ≤ 1)
    (hA : a ≤ A) (hB : b ≤ B) (hC : c ≤ C) (hD : d ≤ D) :
    (a*d)*(b*c) ≤ min (A*D) (B*C) := by
  have hAD := mul_le_mul hA hD hd (ha.trans hA)
  have hBC := mul_le_mul hB hC hc (hb.trans hB)
  have hu : a*d ≤ 1 := by simpa using mul_le_mul h1 h4 hd zero_le_one
  have hv : b*c ≤ 1 := by simpa using mul_le_mul h2 h3 hc zero_le_one
  apply le_min
  · exact (mul_le_of_le_one_right (mul_nonneg ha hd) hv).trans hAD
  · exact (mul_le_of_le_one_left (mul_nonneg hb hc) hu).trans hBC

theorem rowOccupancy (s : Finset ι) (w q : ι → ℝ) (k a : ℝ)
    (hq : ∀ i ∈ s, 0 ≤ q i) (ht : ∑ i ∈ s, q i = 1)
    (hk : 0 < k) (hw : ∀ i ∈ s, w i ≤ a/(2*k)) :
    ∑ i ∈ s, k*q i*w i ≤ a/2 := by
  calc
    _ ≤ ∑ i ∈ s, q i*(a/2) := by
      apply sum_le_sum
      intro i hi
      have h := (le_div_iff₀ (by positivity : 0 < 2*k)).mp (hw i hi)
      linarith [mul_le_mul_of_nonneg_left h (hq i hi)]
    _ = _ := by rw [← sum_mul, ht, one_mul]

theorem fragmentBound (s : Finset ι) (height length : ι → ℝ) (η B : ℝ)
    (hh : ∀ i ∈ s, 0 ≤ height i) (hl : ∀ i ∈ s, length i ≤ η)
    (ht : ∑ i ∈ s, height i ≤ B) (he : 0 ≤ η) :
    (∑ i ∈ s, height i*length i) ≤ B*η := by
  calc
    _ ≤ ∑ i ∈ s, height i*η :=
      sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (hl i hi) (hh i hi))
    _ ≤ _ := by rw [← sum_mul]; exact mul_le_mul_of_nonneg_right ht he

theorem bridgeDenominator (a b d : ℝ) (hd : d ≠ 0) :
    d^2*((a/d)^2*(b/d)) = a^2*b/d := by field_simp

theorem mixedTilt (s t b c : ℝ) :
    s*((2*b+2*c)/2)+t*(2*b) = (s+2*t)*b+s*c := by ring

theorem blurMean (v w r : ℝ) (hv : |v| ≤ r) (hw : |w| ≤ r) :
    |(v+w)/2| ≤ r := by
  rw [abs_le] at hv hw ⊢
  constructor <;> linarith

theorem averagingSubdensity (s : Finset ι) (p u v : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ht : ∑ i ∈ s, p i = 1)
    (hc : 0 ≤ c) (h : ∀ i ∈ s, c*u i^2 ≤ v i) :
    c*(∑ i ∈ s, p i*u i)^2 ≤ ∑ i ∈ s, p i*v i := by
  apply (mul_le_mul_of_nonneg_left (squareMean s p u hp ht) hc).trans
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  linarith [mul_le_mul_of_nonneg_left (h i hi) (hp i hi)]

theorem overlapCut (x p e y : ℝ) (hp : p ≤ x/2)
    (h : (x-p)^4 ≤ e+y) (hx : 0 ≤ x) : x^4 ≤ 16*(e+y) := by
  have h1 := pow_le_pow_left₀ (show 0 ≤ x/2 by positivity) (by linarith : x/2 ≤ x-p) 4
  linarith

theorem reciprocalTail (x a : ℝ) (hx : 0 ≤ x) (ha : 0 < a)
    (h : a ≤ 1/(1+x)^3) : a*x^3 ≤ 1 := by
  have h1 := (le_div_iff₀ (by positivity : 0 < (1+x)^3)).mp h
  have h2 := pow_le_pow_left₀ hx (show x ≤ 1+x by linarith) 3
  exact (mul_le_mul_of_nonneg_left h2 ha.le).trans h1

end JointWindow

section Rank
variable {ι : Type}

theorem truncatedMass (s : Finset ι) (v b : ι → ℝ)
    (h : ∀ i ∈ s, v i^2 ≤ b i) : ∑ i ∈ s, v i^2 ≤ ∑ i ∈ s, b i := sum_le_sum h

theorem singularTail (j D : ℝ) (n : ℕ) (hj : 0 < j)
    (v : ℝ) (h : v^2 ≤ (D/j)^n) : v^2*j^n ≤ D^n := by
  rw [div_pow] at h
  exact (le_div_iff₀ (pow_pos hj n)).mp h

theorem rankRatio (D r M n : ℝ) (hr : r ≠ 0) (hM : M ≠ 0) :
    D^2/(r*M)*n = n*(D/M)^2*(M/r) := by field_simp

theorem rankPower (D r M : ℝ) (n : ℕ) (hr : r ≠ 0) (hM : M ≠ 0) :
    D^(n+1)/(r^n*M) = (D/M)^(n+1)*(M/r)^n := by
  rw [div_pow, div_pow, pow_succ M]
  field_simp

theorem pointDenominator (a b e : ℝ)
    (h : |a-b| ≤ e) : max a b ≤ a+e := by
  rw [abs_le] at h
  exact max_le (by linarith) (by linarith)

theorem numeratorExpansion (a b c d : ℝ) :
    a^2*b-c^2*d = (a-c)*a*b+c*(a-c)*b+c^2*(b-d) := by ring

theorem smallDenominator (a b e : ℝ) (ha : 0 < a) (hb : 0 < b)
    (h : b ≤ a) (he : a-b ≤ e) : b^3*(1/b-1/a) ≤ a*e := by
  have h1 : b^2 ≤ a^2 := pow_le_pow_left₀ hb.le h 2
  have h2 := mul_le_mul h1 he (sub_nonneg.mpr h) (sq_nonneg _)
  field_simp
  linarith

theorem numeratorDebit (a e u : ℝ) (ha : 0 < a) (h : u ≤ 3*a^2*e) :
    u/a ≤ 3*a*e := by apply (div_le_iff₀ ha).mpr; linarith

theorem sumDebits (a e x y : ℝ) (hx : x ≤ 3*a*e) (hy : y ≤ a*e) :
    x+y ≤ 4*a*e := by linarith

theorem normStability (s : Finset ι) (v e : ι → ℝ) (E : ℝ)
    (hv : ∑ i ∈ s, v i^2 = 1) (he : ∑ i ∈ s, e i^2 ≤ E^2) (hp : 0 ≤ E) :
    (∑ i ∈ s, 4*((v i+e i)*e i)) ≤ 4*((1+E)*E) := by
  have h := sum_mul_sq_le_sq_mul_sq s v e
  rw [hv, one_mul] at h
  have h1 := le_of_sq_le_sq (h.trans he) hp
  simp only [← mul_sum, add_mul, sum_add_distrib, ← sq]
  linarith

theorem reconstructionBudget (L A : ℝ) (hl : 0 < L) :
    (A*L^2)^2*L⁻¹^6 = A^2/L^2 := by field_simp

end Rank

section FourAxes

theorem heatFactor (p r : ℝ) :
    1-(1-p)^2 = p*(2-p) ∧ r*(1-(1-p)^2) = r*p*(2-p) := by
  constructor <;> ring

theorem closedLine (r p c : ℝ) (hr : 0 ≤ r) (hs : 1-p ≤ c)
    (hc : 0 ≤ 1-p) :
    r*(1-c^2) ≤ 2*r*p := by
  have h := pow_le_pow_left₀ hc hs 2
  linarith [mul_le_mul_of_nonneg_left h hr, mul_nonneg hr (sq_nonneg p)]

theorem closureCost (M L : ℝ) (h : 0 < L) :
    16*L^4*(M/L)*(M/L^3) = 16*M^2 := by field_simp

theorem boundaryCost (M L : ℝ) (h : 0 < L) :
    L^3*(M/L)*(M/L^3) = M^2/L := by field_simp

theorem cubicInverse (a b c d e : ℤ) :
    (a-b-c-d-e)+b+c+d+e = a := by ring

theorem preservedComplement (x a b c : ℤ) (h : b=x-a) (h' : c=a) :
    x-c=b := by linarith

theorem evenFill (b shift R : ℤ) :
    b + 2*(R-shift) = (b-2*shift)+2*R := by ring

theorem fillExpense (M d : ℝ) (h : 0 < M) :
    d*M^4/M^8 = d/M^4 := by field_simp

theorem digitBound (M : ℝ) (h : 2 ≤ M) :
    2*M^12+3*M^4 < M^16 := by
  have h1 := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 2) h 4
  have h2 := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 2) h 8
  have h3 := mul_le_mul_of_nonneg_left h1 (show 0 < M^12 by positivity).le
  have h4 := mul_le_mul_of_nonneg_left h2 (show 0 < M^4 by positivity).le
  linarith [show 0 < M^4 by positivity]

theorem commonSquare (p : ℝ) (h : 0 < p) : 0 < p^2 := by positivity

theorem singlePositionMass : (((2:ℝ)/3)^2/3)^2 = 16/729 := by norm_num

theorem cubicMaximum (v : ℝ) (hv : 0 ≤ v) : v^2*(1-v) ≤ 4/27 := by
  linarith [mul_nonneg (sq_nonneg (v-2/3)) (show 0 ≤ v+1/3 by linarith)]

theorem nontrivialPrior (M : ℝ) (h : 2 ≤ M) : 1/2 ≤ 1-1/M := by
  have hp : 0 < M := by linarith
  rw [le_sub_comm]
  apply (div_le_iff₀ hp).mpr
  linarith

theorem threeFlux : ((2:ℝ)^6/3^3) = 64/27 := by norm_num

theorem conformalDeterminant (a : ℝ) :
    (1+3*a)*(1+3*a^3)-(1+3*a^2)^2 = 3*a*(1-a)^2 := by ring

theorem betaFormal : (2:ℝ)-40*(1/20) = 0 := by norm_num

theorem equalNormModes (a b V : ℝ) (h : a^2+b^2 = 1) :
    2*a^2/V+2*b^2/V = 2/V := by rw [← add_div, ← mul_add, h, mul_one]

theorem maxwellScaling (x y E : ℝ) (h : x ≠ 0) : y*E = (y/x)*(x*E) := by field_simp

end FourAxes
end Pulse186

#print axioms Pulse186.posteriorDefect
#print axioms Pulse186.trueVote
#print axioms Pulse186.resetPrior
#print axioms Pulse186.listMass
#print axioms Pulse186.commonProjection
#print axioms Pulse186.commonScale
#print axioms Pulse186.squareMean
#print axioms Pulse186.rootPair
#print axioms Pulse186.squareRootSum
#print axioms Pulse186.fourthBound
#print axioms Pulse186.holderFour
#print axioms Pulse186.holderThree
#print axioms Pulse186.amplitudeSquare
#print axioms Pulse186.errorOverMass
#print axioms Pulse186.pairLoss
#print axioms Pulse186.diagonalMix
#print axioms Pulse186.rightCap
#print axioms Pulse186.armSquare
#print axioms Pulse186.armCancellation
#print axioms Pulse186.armIntegral
#print axioms Pulse186.selectOne
#print axioms Pulse186.collapseRow
#print axioms Pulse186.massInterpolation
#print axioms Pulse186.marginalPower
#print axioms Pulse186.weightedFourth
#print axioms Pulse186.columnPrediction
#print axioms Pulse186.conditionalPrediction
#print axioms Pulse186.marginalPrediction
#print axioms Pulse186.kernelToPrediction
#print axioms Pulse186.combineFourth
#print axioms Pulse186.combineThird
#print axioms Pulse186.fourthLoss
#print axioms Pulse186.thirdLoss
#print axioms Pulse186.boundedWeight
#print axioms Pulse186.chooseOneThreshold
#print axioms Pulse186.chooseTwoThreshold
#print axioms Pulse186.segmentReconnection
#print axioms Pulse186.coveringLength
#print axioms Pulse186.halfScale
#print axioms Pulse186.dyadicCap
#print axioms Pulse186.tailQuantile
#print axioms Pulse186.bandWidth
#print axioms Pulse186.roundedPair
#print axioms Pulse186.binLoss
#print axioms Pulse186.tiltedRatio
#print axioms Pulse186.moderateShift
#print axioms Pulse186.shiftedExponent
#print axioms Pulse186.tripleError
#print axioms Pulse186.signalBounds
#print axioms Pulse186.signalWeight
#print axioms Pulse186.weightBounds
#print axioms Pulse186.harmonicCauchy
#print axioms Pulse186.harmonicThird
#print axioms Pulse186.weightedHarmonic
#print axioms Pulse186.finiteHarmonic
#print axioms Pulse186.rectangularMean
#print axioms Pulse186.gateMass
#print axioms Pulse186.compactFraction
#print axioms Pulse186.harmonicMonotone
#print axioms Pulse186.harmonicSymmetry
#print axioms Pulse186.harmonicSlope
#print axioms Pulse186.harmonicRow
#print axioms Pulse186.jointBudget
#print axioms Pulse186.visibleGate
#print axioms Pulse186.crossGate
#print axioms Pulse186.rectangleDensity
#print axioms Pulse186.rowOccupancy
#print axioms Pulse186.fragmentBound
#print axioms Pulse186.bridgeDenominator
#print axioms Pulse186.mixedTilt
#print axioms Pulse186.blurMean
#print axioms Pulse186.averagingSubdensity
#print axioms Pulse186.overlapCut
#print axioms Pulse186.reciprocalTail
#print axioms Pulse186.truncatedMass
#print axioms Pulse186.singularTail
#print axioms Pulse186.rankRatio
#print axioms Pulse186.rankPower
#print axioms Pulse186.pointDenominator
#print axioms Pulse186.numeratorExpansion
#print axioms Pulse186.smallDenominator
#print axioms Pulse186.numeratorDebit
#print axioms Pulse186.sumDebits
#print axioms Pulse186.normStability
#print axioms Pulse186.reconstructionBudget
#print axioms Pulse186.heatFactor
#print axioms Pulse186.closedLine
#print axioms Pulse186.closureCost
#print axioms Pulse186.boundaryCost
#print axioms Pulse186.cubicInverse
#print axioms Pulse186.preservedComplement
#print axioms Pulse186.evenFill
#print axioms Pulse186.fillExpense
#print axioms Pulse186.digitBound
#print axioms Pulse186.commonSquare
#print axioms Pulse186.singlePositionMass
#print axioms Pulse186.cubicMaximum
#print axioms Pulse186.nontrivialPrior
#print axioms Pulse186.threeFlux
#print axioms Pulse186.conformalDeterminant
#print axioms Pulse186.betaFormal
#print axioms Pulse186.equalNormModes
#print axioms Pulse186.maxwellScaling
