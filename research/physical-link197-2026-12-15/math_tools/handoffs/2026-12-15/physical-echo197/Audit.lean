import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- DEC 有限求和与标量核查，解析及测度步骤见正文。 -/
noncomputable section
namespace Echo197
open Finset
variable {ι κ : Type*}

section Earlier

theorem cpCoefficients : 1+15+2*25+6*10+24 = (150 : ℕ) := by norm_num

theorem edgeDefect (x y q w : ℝ) (hq : 0 ≤ q) (hw : 0 ≤ w) :
    2*q*w*x*y ≤ q*w*x^2+q*w*y^2 := by
  nlinarith [mul_nonneg (mul_nonneg hq hw) (sq_nonneg (x-y))]

theorem positiveVariance (s : Finset ι) (p f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*f i)^2 ≤ ∑ i ∈ s, p i*f i^2 := by
  let a := ∑ i ∈ s, p i*f i
  have h : 0 ≤ ∑ i ∈ s, (p i*f i^2 + a^2*p i - 2*a*(p i*f i)) := by
    refine sum_nonneg fun i hi => ?_
    nlinarith [mul_nonneg (hp i hi) (sq_nonneg (f i-a))]
  rw [sum_sub_distrib, sum_add_distrib, ← mul_sum, ← mul_sum, hn] at h
  change 0 ≤ (∑ i ∈ s, p i*f i^2)+a^2*1-2*a*a at h
  change a^2 ≤ _
  nlinarith

theorem perStepCharge (v A a b : ℝ)
    (ha : a ≤ v/8) (hb : b ≤ 12*v/96) (hv : v ≤ A) :
    a+b ≤ A/4 := by linarith

theorem endpointKept (L I f a m e : ℝ)
    (h : I ≤ L+f+(I-a)/4+e) (hi : m ≤ I)
    (ha : m ≤ a) : m-e-f ≤ L := by linarith

theorem relativeLoss (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (a-b)/a ≤ Real.log (a/b) := by
  have h := Real.log_le_sub_one_of_pos (div_pos hb ha)
  rw [Real.log_div hb.ne' ha.ne'] at h
  rw [Real.log_div ha.ne' hb.ne', sub_div, div_self ha.ne']
  linarith

theorem count39 (α : ℝ) : 3*(α+12*α)=39*α := by ring

theorem chainCost (n t U k l d : ℝ)
    (h : n*t/2-U-k ≤ l) (h' : l ≤ d+U) : n*t/2 ≤ d+2*U+k := by linarith

theorem trueLogTransfer (x y z w a b c d : ℝ)
    (h : x-1 ≤ a) (h' : b ≤ y+1) (h'' : c ≤ z+1) (h''' : w-1 ≤ d) :
    x-y-z+w-4 ≤ a-b-c+d := by linarith

theorem thresholdLoss (a t loss : ℝ)
    (ha : 1 ≤ a) (ht : 0 ≤ t) (h : loss ≤ t/6) :
    a*t/3 ≤ a*t/2-loss := by nlinarith [mul_le_mul_of_nonneg_right ha ht]

theorem bayesDelivery (p q a b : ℝ) (hp : 0 < p) (hq : 0 < q)
    (hb : 0 < b) (h : p*a=q*b) :
    Real.log (a/b) = Real.log q-Real.log p := by
  have h' : a/b=q/p := (div_eq_div_iff hb.ne' hp.ne').2 (by linarith)
  rw [h', Real.log_div hq.ne' hp.ne']

theorem signedRow (p b m : ℝ) (hb : 0 ≤ b) (hb' : b ≤ 1) :
    p-b ≤ |p-m*b| + |1-p-m*(1-b)| := by
  let x := p-m*b
  let y := 1-p-m*(1-b)
  have hx : (1-b)*x ≤ |x| :=
    (mul_le_mul_of_nonneg_left (le_abs_self x) (by linarith : 0 ≤ 1-b)).trans
      (by nlinarith [mul_nonneg hb (abs_nonneg x)])
  have hy : b*(-y) ≤ |y| :=
    (mul_le_mul_of_nonneg_left (neg_le_abs y) hb).trans
      (by nlinarith [mul_nonneg (sub_nonneg.mpr hb') (abs_nonneg y)])
  change p-b ≤ |x|+|y|
  calc
    _ = (1-b)*x+b*(-y) := by dsimp [x,y]; ring
    _ ≤ _ := add_le_add hx hy

end Earlier

section Spectral

theorem clippedMass (p u d : ℝ) (h : u-p ≤ d) (hd : 0 ≤ d) :
    max 0 (u-p) ≤ d := max_le hd h

theorem sqrtError (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (x-y)^2 ≤ |x^2-y^2| := by
  rcases le_total x y with h|h
  · nlinarith [neg_le_abs (x^2-y^2), mul_le_mul_of_nonneg_left h hx]
  · nlinarith [le_abs_self (x^2-y^2), mul_le_mul_of_nonneg_left h hy]

theorem massRepair (s : Finset ι) (m p : ι → ℝ) :
    (∑ i ∈ s, max 0 (m i-p i)) ≤ ∑ i ∈ s, |m i-p i| := by
  exact sum_le_sum fun i _ => max_le (abs_nonneg _) (le_abs_self _)

theorem schurSquare (x y a b : ℝ) :
    2*x*y*a*b ≤ x^2*b^2+y^2*a^2 := by nlinarith [sq_nonneg (x*b-y*a)]

theorem highPrior (s : Finset ι) (p r : ι → ℝ) (z : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hr : ∀ i ∈ s, z ≤ r i)
    (hn : (∑ i ∈ s, p i*r i) ≤ 1) : z*(∑ i ∈ s, p i) ≤ 1 := by
  rw [mul_sum]
  refine le_trans (sum_le_sum fun i hi => ?_) hn
  rw [mul_comm]
  exact mul_le_mul_of_nonneg_left (hr i hi) (hp i hi)

theorem smallProjection (r f g : ℝ)
    (hr : 0 ≤ r) (hg : g ≤ r/2) :
    r^2 ≤ 8*(r-f)^2+8*(f-g)^2 := by
  have h : r^2 ≤ 4*(r-g)^2 := by
    nlinarith [mul_nonneg (show 0 ≤ r-2*g by linarith)
      (show 0 ≤ 3*r-2*g by linarith)]
  nlinarith [sq_nonneg (r-2*f+g)]

theorem goodProjection (r f e : ℝ)
    (hr : 0 ≤ r) (he : e ≤ r^2) (hf : r/2 ≤ |f|) : e ≤ 4*f^2 := by
  nlinarith [sq_abs f, mul_le_mul_of_nonneg_right hf hr,
    mul_le_mul_of_nonneg_left hf (abs_nonneg f)]

theorem bandExponent (z U : ℝ) : U+z+z-4*z=U-2*z := by ring

theorem returnPrice (v miss prob e T b : ℝ)
    (hv : v-e ≤ prob+miss) (hm : miss ≤ T+8*b) :
    v-e-T-8*b ≤ prob := by linarith

theorem dyadicSum (n : ℕ) (z : ℝ) :
    (∑ j ∈ range n, z*(2:ℝ)^j) = z*(2^n-1) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih, pow_succ]
    ring

theorem dyadicCut (n : ℕ) (z R : ℝ)
    (hz : 0 ≤ z) (hR : z*2^n ≤ R) :
    (∑ j ∈ range (n+1), z*(2:ℝ)^j) ≤ 2*R := by
  rw [dyadicSum, pow_succ]
  linarith

theorem dyadicTail (s : Finset ι) (J : Finset κ) (m v : ι → ℝ)
    (q : κ → ι → ℝ) (hm : ∀ i ∈ s, 0 ≤ m i)
    (hq : ∀ i ∈ s, ∑ j ∈ J, q j i ≤ 2*v i) :
    (∑ j ∈ J, ∑ i ∈ s, m i*q j i) ≤ 2*∑ i ∈ s, m i*v i := by
  rw [sum_comm, mul_sum]
  refine sum_le_sum fun i hi => ?_
  rw [← mul_sum]
  nlinarith [mul_le_mul_of_nonneg_left (hq i hi) (hm i hi)]

theorem meanNoLog (cost price err mass B : ℝ)
    (hp : price/16-err-8*mass ≤ 4*cost)
    (hm : mass ≤ 2*B) (he : 0 ≤ err) (hb : 0 ≤ B) :
    price/64-err-8*B ≤ cost := by linarith

theorem signedInverse (tail test e b : ℝ)
    (h : tail-e-8*b ≤ test) : tail ≤ test+e+8*b := by linarith

end Spectral

section Slice

theorem excessExpansion (p q r : ℝ) : p*q-p*r=p*(q-r) := by ring

theorem exponentialGap (x : ℝ) : 1-Real.exp (-x) ≤ x := by
  linarith [Real.add_one_le_exp (-x)]

theorem tempered (x : ℝ) : x*Real.exp (-x) ≤ 1 := by
  rw [Real.exp_neg, ← div_eq_mul_inv, div_le_iff₀ (Real.exp_pos x)]
  linarith [Real.add_one_le_exp x]

theorem comparePost (m g v a θ : ℝ) (ha : 0 ≤ a) (hv : v=g*a) :
    |m*a-m*θ| ≤ |m-g| *a+|v-m*θ| := by
  calc
    _ = |(m-g)*a + (v-m*θ)| := by rw [hv]; congr 1; ring
    _ ≤ |(m-g)*a|+|v-m*θ| := abs_add_le _ _
    _ = _ := by rw [abs_mul, abs_of_nonneg ha]

theorem covarianceBound (b x σ v : ℝ)
    (hb : 0 ≤ b) (h : 2*x-σ ≤ v) (hx : x=σ+b) :
    x ≤ v := by linarith

theorem finiteCovariance (s : Finset ι) (p u d : ι → ℝ) (b : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hb : 0 ≤ b)
    (h : ∑ i ∈ s, p i*(u i*d i) = (∑ i ∈ s, p i*d i^2)+b) :
    (∑ i ∈ s, p i*(u i*d i)) ≤ ∑ i ∈ s, p i*u i^2 := by
  have h' : 0 ≤ ∑ i ∈ s, (p i*u i^2-2*(p i*(u i*d i))+p i*d i^2) := by
    refine sum_nonneg fun i hi => ?_
    nlinarith [mul_nonneg (hp i hi) (sq_nonneg (u i-d i))]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum] at h'
  exact covarianceBound b _ _ _ hb (by linarith) h

theorem harmonicCap (m g : ℝ) (hm : 0 < m) (hg : 0 < g) :
    m*(g/(g+m)) ≤ g := by
  rw [← mul_div_assoc, div_le_iff₀ (by positivity : 0 < g+m)]
  nlinarith [sq_nonneg g]

theorem normalizedDefect (q g : ℝ) (hg : 0 < g) :
    g^2*(1-q^2/g^2) = g^2-q^2 := by field_simp

theorem faceHessian (x y z w : ℝ) :
    (x+y+z+w)^2 ≤ 4*(x^2+y^2+z^2+w^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (x-z), sq_nonneg (x-w),
    sq_nonneg (y-z), sq_nonneg (y-w), sq_nonneg (z-w)]

theorem exceptionalDensity (m g : ℝ) (h : 2*g ≤ m) :
    m ≤ 2*|m-g| := by linarith [le_abs_self (m-g)]

theorem traceGood (m g c : ℝ) (hm : 0 ≤ m) (hg : 0 < g)
    (hc : 0 ≤ c) (h : m ≤ 2*g) :
    m*((1+m/g)*c) ≤ 6*g*c := by
  have h' : m/g ≤ 2 := (div_le_iff₀ hg).2 h
  have h'' : m*(1+m/g) ≤ 6*g := by
    nlinarith [mul_le_mul_of_nonneg_left h' hm]
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_right h'' hc

theorem unitSurcharge (a M : ℝ) : 1 ≤ M*a+max (1-M*a) 0 := by
  linarith [le_max_left (1-M*a) 0]

end Slice

section Bands

theorem posteriorPrediction (r a : ℝ) :
    (r-a)^2 = r^2-2*r*a+a^2 := by ring

theorem posteriorTerminal (p e y : ℝ) (h₁ : 1-p ≤ 2*e) (h₂ : p ≤ y) :
    1-y ≤ 2*e := by linarith

theorem gaussianCompletion (x y z u : ℝ) :
    (1-u)*(z-x)^2+u*(z-y)^2 =
        (z-((1-u)*x+u*y))^2+u*(1-u)*(x-y)^2 := by ring

theorem sphereFace (x y c : ℝ) (h : x=1) (h' : y=1) :
    1-c=(x+y-2*c)/2 := by linarith

theorem squarePerspective (h f x y : ℝ) (hh : 0 < h) :
    2*y^2/h-4*f*x*y/h^2+2*f^2*x^2/h^3=2*h*((y*h-f*x)/h^2)^2 := by
  field_simp
  ring

theorem gaussianCharge (a b e d : ℝ)
    (h : e ≤ 24*2*d) (h' : d ≤ a-b) : e ≤ 48*(a-b) := by linarith

theorem energyTelescope (a : ℕ → ℝ) (n : ℕ) :
    ∑ j ∈ range n, (a j-a (j+1)) = a 0-a n := by
  induction n with
  | zero => simp
  | succ n ih => rw [sum_range_succ, ih]; ring

theorem chooseInterval (s : Finset ι) (v : ι → ℝ) (m : ℝ)
    (hs : s.Nonempty) (h : (∑ j ∈ s, v j) ≤ ∑ _j ∈ s, m) :
    ∃ j ∈ s, v j ≤ m := by
  by_contra h'
  have h'' : ∀ j ∈ s, m < v j := by
    intro j hj
    exact lt_of_not_ge fun hv => h' ⟨j,hj,hv⟩
  exact (not_lt_of_ge h) (sum_lt_sum_of_nonempty hs h'')

theorem overlapGradient (x y l : ℝ) (hl : 0 < l) :
    ((x+y)/l)^2 ≤ 2*(x^2+y^2)/l^2 := by
  rw [div_pow]
  exact div_le_div_of_nonneg_right (by nlinarith [sq_nonneg (x-y)]) (by positivity)

theorem bandScale (X L W l C : ℝ) (hX : 0 < X) (hL : 0 < L)
    (hW : 0 < W) (hl : 0 < l) :
    X/W*(2/l^2)*(C*l/(L*X))=2*C/(l*L*W) := by field_simp

theorem simplexDistance (u v : ℝ) (hv : v ≤ 1-u^2) :
    1-u^2+v ≤ 4*(1-u) := by nlinarith [sq_nonneg (1-u)]

theorem heatMotion (x : ℝ) : 2*(1-Real.exp (-x)) ≤ 2*x := by
  linarith [exponentialGap x]

theorem decoderStable (a b c : ℝ) (h : 3/4 < a)
    (h' : a-b < 1/4) (hs : b+c ≤ 1) : c < b := by linarith

theorem coolingError (m e q : ℝ) (h : m ≤ 4*e+16*q)
    (h' : q ≤ 2*e) : m ≤ 36*e := by linarith

theorem reciprocalTransport (m n u k : ℝ)
    (hm : 0 < m) (hn : 0 < n) (h : u=m*k/n) : u/m=k/n := by
  rw [h]
  field_simp

theorem trueHeatComposition (s : Finset ι) (K : ι → ι → ℝ)
    (w : ι → ℝ) (x : ι) :
    ∑ y ∈ s, K x y*(∑ z ∈ s, K y z*w z) =
      ∑ z ∈ s, (∑ y ∈ s, K x y*K y z)*w z := by
  simp only [mul_sum, sum_mul, mul_assoc]
  exact sum_comm

theorem returnEndpoints (a t U : ℝ) (h : 36*U ≤ a*t) :
    a*t/4+U ≤ a*t/3-2*U := by linarith

theorem diagonalGap (a t : ℝ) : a*t/4-a*t/5=a*t/20 := by ring

theorem clippedEnergy (x y c : ℝ) :
    |max (x-c) 0 - max (y-c) 0| ≤ |x-y| := by
  rcases le_total (x-c) 0 with hx|hx <;> rcases le_total (y-c) 0 with hy|hy
  · rw [max_eq_right hx, max_eq_right hy, sub_self, abs_zero]
    exact abs_nonneg _
  · rw [max_eq_right hx, max_eq_left hy, zero_sub, abs_neg, abs_of_nonneg hy]
    linarith [neg_le_abs (x-y)]
  · rw [max_eq_left hx, max_eq_right hy, sub_zero, abs_of_nonneg hx]
    linarith [le_abs_self (x-y)]
  · rw [max_eq_left hx, max_eq_left hy, sub_sub_sub_cancel_right]

theorem clippedSupport (x t : ℝ) (ht : 0 ≤ t) (hx : 0 < max (x-t) 0) :
    t^2 ≤ x^2 := by
  have h : t ≤ x := by
    by_contra hn
    rw [max_eq_right (show x-t ≤ 0 by linarith)] at hx
    exact (lt_irrefl _) hx
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (add_nonneg (ht.trans h) ht)]

theorem clippedPosterior (x e : ℝ) (he : 0 ≤ e) (hx : e ≤ x) :
    (1-e)*x ≤ max (x-e^2) 0 := by
  nlinarith [le_max_left (x-e^2) 0, mul_le_mul_of_nonneg_left hx he]

theorem traceSmall (U z N : ℝ) (h : N ≤ Real.exp (2*z)) :
    Real.exp (2*U-4*z)*N ≤ Real.exp (2*U-2*z) := by
  have h' := mul_le_mul_of_nonneg_left h (Real.exp_pos (2*U-4*z)).le
  rw [← Real.exp_add, show 2*U-4*z+2*z=2*U-2*z by ring] at h'
  exact h'

theorem rankTail (F mass cost h tail e : ℝ)
    (h₁ : F-e ≤ mass) (h₂ : mass-cost ≤ h)
    (h₃ : h ≤ tail+e) : F-2*e-cost ≤ tail := by linarith

end Bands

section Controls

theorem twoRoots (a b x y : ℝ) :
    (a*x+b*y)*(a*x^3+b*y^3)-(a*x^2+b*y^2)^2 = a*b*x*y*(x-y)^2 := by ring

theorem maxwellContrast (x y : ℝ) (h : x ≠ y) :
    4*x*y < (x+y)^2 := by nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr h)]

theorem ratio64 : (1:ℝ)/(3^3) / ((1:ℝ)/2^3)^2=64/27 := by norm_num

theorem formalZero : (2:ℝ)-40*(1/20)=0 := by norm_num

end Controls

section Radial

theorem splitGenerator (u v d k t : ℝ)
    (hu : u=d+k) (hv : v=d) : -u*t+v*t = -k*t := by
  rw [hu,hv]
  ring

theorem duhamelCross (s : Finset ι) (p q d : ι → ℝ) (m : ℝ)
    (h : ∀ i ∈ s, p i=q i-d i)
    (hm : ∑ i ∈ s, q i=m) :
    (∑ i ∈ s, p i)-m = -∑ i ∈ s, d i := by
  rw [sum_congr rfl h, sum_sub_distrib, hm]
  ring

theorem bernsteinBound (w a x y C : ℝ)
    (ha : a ≤ 1) (hx : 0 ≤ x) (hx' : x ≤ w)
    (hy : y ≤ 2*C*w) :
    a*x+y-(1+2*C)*w ≤ 0 := by
  nlinarith [mul_le_mul_of_nonneg_right ha hx]

theorem timeDamping (x : ℝ) (hx : 0 ≤ x) :
    x/(1+x) ≤ 1-Real.exp (-x) := by
  have he : 1+x ≤ Real.exp x := by linarith [Real.add_one_le_exp x]
  have hh : 0 < 1+x := by linarith
  have hinv := one_div_le_one_div_of_le hh he
  rw [Real.exp_neg, ← one_div]
  have h : x/(1+x) = 1-1/(1+x) := by field_simp; ring
  rw [h]
  linarith

theorem removeSignCost (s : Finset ι) (d : ι → ℝ) (b : ℝ)
    (h : ∀ σ : ι → ℝ, (∀ i, |σ i| ≤ 1) → ∑ i ∈ s, σ i*d i ≤ b) :
    ∑ i ∈ s, |d i| ≤ b := by
  let u : ι → ℝ := fun i => if 0 ≤ d i then 1 else -1
  have hu : ∀ i, |u i| ≤ 1 := by
    intro i
    dsimp [u]
    split <;> norm_num
  have g : ∑ i ∈ s, |d i| = ∑ i ∈ s, u i*d i := by
    refine sum_congr rfl fun i _ => ?_
    dsimp [u]
    split
    · next hi => rw [abs_of_nonneg hi, one_mul]
    · next hi => rw [abs_of_neg (lt_of_not_ge hi)]; ring
  rw [g]
  exact h u hu

theorem endpointPair (s : Finset ι) (x y : ι → ℝ) (a b : ℝ)
    (h : ∑ i ∈ s, |x i| ≤ a) (hb : 0 ≤ b) (hy : ∀ i ∈ s, |y i| ≤ b) :
    |∑ i ∈ s, x i*y i| ≤ a*b := by
  calc
    _ ≤ ∑ i ∈ s, |x i*y i| := abs_sum_le_sum_abs _ _
    _ ≤ ∑ i ∈ s, |x i| *b := by
      refine sum_le_sum fun i hi => ?_
      rw [abs_mul]
      exact mul_le_mul_of_nonneg_left (hy i hi) (abs_nonneg _)
    _ ≤ _ := by rw [← sum_mul]; exact mul_le_mul_of_nonneg_right h hb

theorem singularWeight (v s h : ℝ) (hs : v ≤ s)
    (hh : h^2=v) (hp : 0 < h) :
    v/h ≤ Real.sqrt s := by
  have he : v/h=h := by rw [div_eq_iff hp.ne']; nlinarith
  rw [he]
  exact Real.le_sqrt_of_sq_le (by linarith)

theorem cancelBeta (b x y : ℝ) (hb : 0 < b) :
    (Real.sqrt b*x)*(Real.sqrt b*y)/b=x*y := by
  have h := Real.sq_sqrt hb.le
  rw [div_eq_iff hb.ne']
  nlinarith [congrArg (fun u : ℝ => u*(x*y)) h]

theorem relativePosterior (A X B t : ℝ)
    (h : 2*t ≤ A) (hx : A-X ≤ t/4) (hb : X-B ≤ t/4) :
    3*t/2 ≤ B := by linarith

theorem oldTestNewLaw (s : Finset ι) (p w r : ι → ℝ) (a b : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hw : ∀ i ∈ s, w i ≤ a) (hr : ∀ i ∈ s, b ≤ r i)
    (ha : 0 ≤ a) (hb : 0 < b) (h : ∑ i ∈ s, p i*r i ≤ 1) :
    ∑ i ∈ s, p i*w i ≤ a/b := by
  have hc := highPrior s p r b hp hr h
  calc
    _ ≤ ∑ i ∈ s, p i*a :=
       sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hw i hi) (hp i hi)
    _ ≤ _ := by
      rw [← sum_mul, le_div_iff₀ hb]
      nlinarith [mul_le_mul_of_nonneg_left hc ha]

theorem threeReadings (x y z t : ℝ) (h : t ≤ x)
    (h₁ : x-y ≤ t/4) (h₂ : y-z ≤ t/4) :
    3*t/4 ≤ y ∧ t/2 ≤ z := by constructor <;> linarith

end Radial

section Weighted

theorem blockCommutator (u v x y a : ℝ) :
    (u^2+v^2)*x*y*a/2-u*v*x*y*a=(u-v)^2*x*y*a/2 := by ring

theorem fixedWeight (u v a : ℝ) (h : u=v) :
    (u-v)^2*a=0 := by rw [h]; ring

theorem relativeWeight (u v : ℝ) (hu : 0 < u) (hv : 0 < v) :
    (u-v)^2/(2*u*v)=(u/v+v/u)/2-1 := by
  field_simp
  ring

theorem mixedPotential (u v a b : ℝ) :
    (u*a-v*b)^2 ≤ 2*a^2*(u-v)^2+2*v^2*(a-b)^2 := by
  nlinarith [sq_nonneg (a*(u-v)-v*(a-b))]

theorem cutoffSwitch (x y : ℝ) : x^2 ≤ 2*y^2+2*(x-y)^2 := by
  nlinarith [sq_nonneg (x-2*y)]

theorem weightedDerivative (a q M r x : ℝ)
    (ha : 0 ≤ a) (h : a-q*M-r ≤ x) :
    -2*x ≤ 2*q*M+2*r := by linarith

theorem weightedDiffusive (d c s : ℝ)
    (hc : 0 < c) (hs : 0 < s) :
    -(d/(2*c*s))*d + c*(d/(2*c*s))^2*s= -(d^2)/(4*c*s) := by
  field_simp
  ring

theorem weightedLinear (d c s : ℝ) (h : 2*c*s ≤ d) :
    -d+c*s ≤ -d/2 := by linarith

theorem initialDecay (x y k d : ℝ) (hx : x ≤ k*y) (hy : y ≤ d)
    (hk : 0 ≤ k) : x ≤ k*d := hx.trans (mul_le_mul_of_nonneg_left hy hk)

theorem timeEnergy (a b c : ℝ)
    (ha : a ≤ 1) (hb : 0 ≤ b) (h : 2*c=a-b) : c ≤ 1/2 := by linarith

theorem pairedParts (x y u v C : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hu : u ≤ C) (hv : v ≤ C) : x*u+y*v ≤ C*(x+y) := by
  nlinarith [mul_le_mul_of_nonneg_left hu hx, mul_le_mul_of_nonneg_left hv hy]

theorem thresholdRecovery (p a s b : ℝ) (h : p ≤ a+s+b) :
    p-a-b ≤ s := by linarith

end Weighted

section Twin

theorem projectionVariance (x y z : ℝ) (h : x ≤ y) :
    z-y ≤ z-x := by linarith

theorem heatSquare (a : ℝ) (ha : 0 ≤ a) : (1-Real.exp (-a))^2 ≤ a := by
  have h₁ := Real.exp_pos (-a)
  have h₂ : Real.exp (-a) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
  nlinarith [exponentialGap a, mul_nonneg h₁.le (sub_nonneg.mpr h₂)]

theorem targetRepair (x f v q : ℝ) :
    (x-f)*q=(x-f)*v+(x-f)*(q-v) := by ring

theorem sourceProjection (a b c : ℝ) (h : b ≤ a) (g : c ≤ b) :
    (a-b)+(b-c)=a-c ∧ 0 ≤ a-c := by constructor <;> linarith

theorem balancedOverlap (s : Finset ι) (p q : ι → ℝ)
    (hp : ∑ i ∈ s, p i^2 ≤ 1) (hq : ∑ i ∈ s, q i^2 ≤ 1) :
    ∑ i ∈ s, p i*q i ≤ 1 := by
  have h : 0 ≤ ∑ i ∈ s, (p i^2 + q i^2 - 2*(p i*q i)) := by
    refine sum_nonneg fun i _ => ?_
    nlinarith [sq_nonneg (p i-q i)]
  rw [sum_sub_distrib, sum_add_distrib, ← mul_sum] at h
  linarith

theorem commonFrame (n j : ℝ) (h : n/2 ≤ j) (hj : j ≤ n) :
    j+2*(5*n/4-j) ≤ 2*n ∧ n/2 ≤ 2*(5*n/4-j) := by
  constructor <;> linarith

theorem measuredPair (x y u v h k : ℝ)
    (hx : |x| ≤ u*h) (hy : |y| ≤ v*h) (hk : 0 ≤ k) :
    k*|x+y| ≤ k*((u+v)*h) := by
  refine mul_le_mul_of_nonneg_left ?_ hk
  rw [add_mul]
  exact (abs_add_le x y).trans (add_le_add hx hy)

theorem factorObstruction (p d e M r : ℝ)
    (h : p ≤ d+e+M*r) (hh : d+e ≤ p/2) :
    p/2 ≤ M*r := by linarith

end Twin

#print axioms cpCoefficients
#print axioms edgeDefect
#print axioms positiveVariance
#print axioms perStepCharge
#print axioms endpointKept
#print axioms relativeLoss
#print axioms count39
#print axioms chainCost
#print axioms trueLogTransfer
#print axioms thresholdLoss
#print axioms bayesDelivery
#print axioms signedRow
#print axioms clippedMass
#print axioms sqrtError
#print axioms massRepair
#print axioms schurSquare
#print axioms highPrior
#print axioms smallProjection
#print axioms goodProjection
#print axioms bandExponent
#print axioms returnPrice
#print axioms dyadicSum
#print axioms dyadicCut
#print axioms dyadicTail
#print axioms meanNoLog
#print axioms signedInverse
#print axioms excessExpansion
#print axioms exponentialGap
#print axioms tempered
#print axioms comparePost
#print axioms covarianceBound
#print axioms finiteCovariance
#print axioms harmonicCap
#print axioms normalizedDefect
#print axioms faceHessian
#print axioms exceptionalDensity
#print axioms traceGood
#print axioms unitSurcharge
#print axioms posteriorPrediction
#print axioms posteriorTerminal
#print axioms gaussianCompletion
#print axioms sphereFace
#print axioms squarePerspective
#print axioms gaussianCharge
#print axioms energyTelescope
#print axioms chooseInterval
#print axioms overlapGradient
#print axioms bandScale
#print axioms simplexDistance
#print axioms heatMotion
#print axioms decoderStable
#print axioms coolingError
#print axioms reciprocalTransport
#print axioms trueHeatComposition
#print axioms returnEndpoints
#print axioms diagonalGap
#print axioms clippedEnergy
#print axioms clippedSupport
#print axioms clippedPosterior
#print axioms traceSmall
#print axioms rankTail
#print axioms twoRoots
#print axioms maxwellContrast
#print axioms ratio64
#print axioms formalZero
#print axioms splitGenerator
#print axioms duhamelCross
#print axioms bernsteinBound
#print axioms timeDamping
#print axioms removeSignCost
#print axioms endpointPair
#print axioms singularWeight
#print axioms cancelBeta
#print axioms relativePosterior
#print axioms oldTestNewLaw
#print axioms threeReadings
#print axioms blockCommutator
#print axioms fixedWeight
#print axioms relativeWeight
#print axioms mixedPotential
#print axioms cutoffSwitch
#print axioms weightedDerivative
#print axioms weightedDiffusive
#print axioms weightedLinear
#print axioms initialDecay
#print axioms timeEnergy
#print axioms pairedParts
#print axioms thresholdRecovery
#print axioms projectionVariance
#print axioms heatSquare
#print axioms targetRepair
#print axioms sourceProjection
#print axioms balancedOverlap
#print axioms commonFrame
#print axioms measuredPair
#print axioms factorObstruction

end Echo197
