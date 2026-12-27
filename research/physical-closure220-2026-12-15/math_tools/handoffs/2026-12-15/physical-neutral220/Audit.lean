import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- NC220. Finite algebra for the two-endpoint test and the local switch.
   All probabilities in a denominator are positive on the branch in use. -/
noncomputable section
namespace Neutral220
open Real Finset

section Information
variable {ι : Type*}

theorem signIncrement {p q r t l : ℝ}
    (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) (ht : 0 < t) (hl : 0 < l) :
    log (l * p * t / (q*r)) - log l =
      log p + log t - log q - log r := by
  rw [Real.log_div (by positivity) (by positivity),
      Real.log_mul (by positivity) ht.ne', Real.log_mul hl.ne' hp.ne',
      Real.log_mul hq.ne' hr.ne']
  ring

theorem feedbackLeft {p q r t a : ℝ}
    (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) (ht : 0 < t) (ha : 0 < a) :
    log p + log t - log q - log r =
      log (p/a) + log (a/q) + log (t/r) := by
  rw [Real.log_div hp.ne' ha.ne', Real.log_div ha.ne' hq.ne',
      Real.log_div ht.ne' hr.ne']
  ring

theorem feedbackRight {p q r t b : ℝ}
    (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) (ht : 0 < t) (hb : 0 < b) :
    log p + log t - log q - log r =
      log (p/b) + log (t/q) + log (b/r) := by
  rw [Real.log_div hp.ne' hb.ne', Real.log_div ht.ne' hq.ne',
      Real.log_div hb.ne' hr.ne']
  ring

theorem predictorStep (s : Finset ι) (p q : ι → ℝ) (m : ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∑ i ∈ s, q i = 1) :
    ∑ i ∈ s, p i * (m * (q i / p i)) = m := by
  calc
    _ = ∑ i ∈ s, m * q i := by
      apply sum_congr rfl
      intro i hi
      have h := hp i hi
      field_simp
    _ = m := by rw [← mul_sum, hq, mul_one]

theorem exposureList (s : Finset ι) (p : ι → ℝ) (v : ℝ) (n : ℕ)
    (hc : s.card ≤ n) (hn : 0 < n)
    (hp : ∀ i ∈ s, p i ≤ exp (-v)/(n : ℝ)) :
    ∑ i ∈ s, p i ≤ exp (-v) := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  have hc' : (s.card : ℝ) ≤ n := by exact_mod_cast hc
  calc
    _ ≤ ∑ _i ∈ s, exp (-v)/(n : ℝ) := sum_le_sum hp
    _ = (s.card : ℝ)*(exp (-v)/(n : ℝ)) := by simp
    _ ≤ (n : ℝ)*(exp (-v)/(n : ℝ)) :=
      mul_le_mul_of_nonneg_right hc' (by positivity)
    _ = exp (-v) := by field_simp

theorem anchoredScore (V W T B A I J K H M c v a : ℝ)
    (h₁ : V = W + T + B) (h₂ : W = A + I - J - K)
    (h₃ : H = A + M) (ht : T ≤ a) (hb : B ≤ 2*v)
    (hi : I ≤ c + v) (hj : -v ≤ J) (hk : -v ≤ K) (hm : -(2*v) ≤ M) :
    V ≤ H + c + 7*v + a := by linarith

theorem threeScores (u w₁ w₂ w₃ j₁ j₂ j₃ c v t b : ℝ)
    (hu : u ≤ w₁ + w₂ + w₃ + b + 9*v)
    (h₁ : w₁ ≤ j₁ + 3*c + 13*v + t)
    (h₂ : w₂ ≤ j₂ + 3*c + 13*v + t)
    (h₃ : w₃ ≤ j₃ + 6*c + 13*v + t) :
    u ≤ j₁ + j₂ + j₃ + b + 12*c + 48*v + 3*t := by linarith

end Information

def trunc (x : ℝ) := (max 0 (1-x))^2

theorem truncAbove (x : ℝ) (h : 1 ≤ x) : trunc x = 0 := by
  simp [trunc, max_eq_left (show 1-x ≤ 0 by linarith)]

theorem truncBelow (x : ℝ) (h : x ≤ 1) : trunc x = (1-x)^2 := by
  simp [trunc, max_eq_right (show 0 ≤ 1-x by linarith)]

theorem truncSquare (x : ℝ) : trunc x ≤ (1-x)^2 := by
  rcases le_total x 1 with h | h
  · rw [truncBelow _ h]
  · rw [truncAbove _ h]
    exact sq_nonneg _

theorem truncMonotone (x y : ℝ) (h : x ≤ y) : trunc y ≤ trunc x := by
  have hm : max 0 (1-y) ≤ max 0 (1-x) :=
    max_le_max le_rfl (by linarith)
  exact pow_le_pow_left₀ (le_max_left _ _) hm 2

theorem updateLow (x r : ℝ) (hu : x ≤ 1) :
    trunc (x*r) ≤ trunc x + (1-r)^2 + (x^2-x)*(r^2-1) := by
  rw [truncBelow x hu]
  apply (truncSquare _).trans
  have h : 0 ≤ (1-x)*(1-r)^2 :=
    mul_nonneg (by linarith) (sq_nonneg _)
  linarith

theorem updateHigh (x r : ℝ) (hx : 1 ≤ x) (hr : 0 ≤ r) :
    trunc (x*r) ≤ trunc x + (1-r)^2 := by
  rw [truncAbove x hx, zero_add]
  exact (truncMonotone r (x*r) (by nlinarith)).trans (truncSquare r)

section Tracking
variable {ι : Type*}

theorem progress (s : Finset ι) (p r : ι → ℝ) (x : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hr : ∀ i ∈ s, 0 ≤ r i)
    (hp₁ : ∑ i ∈ s, p i = 1)
    (hq₁ : ∑ i ∈ s, p i * (r i)^2 = 1) :
    ∑ i ∈ s, p i * trunc (x*r i) ≤
      trunc x + ∑ i ∈ s, p i * (1-r i)^2 := by
  rcases le_total x 1 with hu | hu
  · calc
      _ ≤ ∑ i ∈ s, (p i * trunc x + p i * (1-r i)^2 +
                         (x^2-x)*(p i * (r i)^2-p i)) := by
        apply sum_le_sum
        intro i hi
        have b := mul_le_mul_of_nonneg_left (updateLow x (r i) hu) (hp i hi)
        linarith
      _ = _ := by
        rw [sum_add_distrib, sum_add_distrib, ← sum_mul, hp₁, ← mul_sum,
            sum_sub_distrib, hq₁, hp₁]
        ring
  · calc
      _ ≤ ∑ i ∈ s, (p i*trunc x + p i*(1-r i)^2) := by
        apply sum_le_sum
        intro i hi
        rw [← mul_add]
        exact mul_le_mul_of_nonneg_left (updateHigh x (r i) hu (hr i hi)) (hp i hi)
      _ = _ := by rw [sum_add_distrib, ← sum_mul, hp₁, one_mul]

theorem hellinger (p q : ℝ) (hp : 0 < p) (hq : 0 ≤ q) :
    p * (1-Real.sqrt (q/p))^2 = (Real.sqrt p - Real.sqrt q)^2 := by
  rw [Real.sqrt_div hq]
  have b := Real.sqrt_pos_of_pos hp
  calc
    _ = (Real.sqrt p)^2 * (1-Real.sqrt q / Real.sqrt p)^2 := by rw [Real.sq_sqrt hp.le]
    _ = _ := by field_simp

theorem trackSum (n : ℕ) (b c : ℕ → ℝ) (hb : b 0 = 0)
    (hc : ∀ i < n, b (i+1) ≤ b i + c i) :
    b n ≤ ∑ i ∈ range n, c i := by
  induction n with
  | zero => simp [hb]
  | succ n ih =>
    rw [sum_range_succ]
    exact (hc n (by omega)).trans
      (add_le_add_left (ih (fun i hi => hc i (by omega))) _)

theorem crossing (v x : ℝ) (hv : 0 ≤ v) (hx : x ≤ exp (-v/2)) :
    (1-exp (-v/2))^2 ≤ trunc x := by
  have he : exp (-v/2) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
  rw [← truncBelow _ he]
  exact truncMonotone _ _ hx

theorem stoppedWeight (p c t d : ℝ) (hc : 0 < c)
    (hd : p*c ≤ d) : p+t ≤ t+d/c := by
  rw [add_comm]
  exact add_le_add_right ((le_div_iff₀ hc).mpr hd) _

theorem affinity (a b c d : ℝ) :
    (a-c)^2 + (b-d)^2 = (a^2+b^2)+(c^2+d^2)-2*(a*c+b*d) := by ring

theorem binaryCauchy (a b c d : ℝ) (h : c^2+d^2 = 1) :
    (a*c+b*d)^2 ≤ a^2+b^2 := by
  nlinarith [sq_nonneg (a*d-b*c), congrArg (fun z => (a^2+b^2)*z) h]

theorem optimalPredictor (a b r : ℝ) (hr : 0 < r) (h : a^2+b^2 = r^2) :
    (a/r)^2+(b/r)^2 = 1 ∧ a*(a/r)+b*(b/r) = r := by
  constructor
  · field_simp
    linarith
  · field_simp
    linarith

theorem mixedVariance (s : Finset ι) (p a : ι → ℝ)
    (hp : ∑ i ∈ s, p i = 1) :
    ∑ i ∈ s, ∑ j ∈ s, p i * p j * (a i-a j)^2 =
      2*((∑ i ∈ s, p i * (a i)^2) - (∑ i ∈ s, p i*a i)^2) := by
  calc
    _ = ∑ i ∈ s, ∑ j ∈ s,
        (p i*(a i)^2*p j + p i*(p j*(a j)^2) - 2*(p i*a i)*(p j*a j)) := by
      apply sum_congr rfl
      intro i hi
      apply sum_congr rfl
      intro j hj
      ring
    _ = _ := by
      simp only [sum_sub_distrib, sum_add_distrib, ← mul_sum, ← sum_mul, hp]
      ring

theorem varianceRoot (r : ℝ) (hr : 0 ≤ r) :
    2*(1-r) = 2*(1-r^2)/(1+r) := by
  have h : 0 < 1+r := by linarith
  field_simp
  ring

theorem rareSign (a b : ℝ) (ha : 0 ≤ a)
    (h : a^2+b^2 = 1) : (1-a)^2+b^2 ≤ 2*b^2 := by
  nlinarith [sq_nonneg b]

end Tracking

section Flip
variable {ι : Type*}

theorem faceRatio (a b β : ℝ) :
    exp (β * (b-a))/exp (β * (b+a)) = exp (-(2*β*a)) := by
  rw [← Real.exp_sub]
  ring_nf

theorem scalarInvariant (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    (1 + (a-b)/(a+b))/2 = a/(a+b) ∧
    (1 - (b-a)/(b+a))/2 = a/(a+b) := by
  have hs : 0 < a+b := by positivity
  constructor
  · field_simp
    ring
  · rw [show b+a = a+b by ring]
    field_simp
    ring

theorem weightedBit (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    a * (a/(a+b)) + b * (a/(a+b)) = a := by
  rw [← add_mul]
  field_simp

theorem involutionMean [Fintype ι] (T : Equiv.Perm ι)
    (p u w : ι → ℝ)
    (h : ∀ i, p i*u i + p (T i)*u (T i) = p i*w i + p (T i)*w (T i)) :
    ∑ i, p i*u i = ∑ i, p i*w i := by
  have hu := Equiv.sum_comp T (fun i => p i*u i)
  have hw := Equiv.sum_comp T (fun i => p i*w i)
  have ht := sum_congr (s₁ := univ) rfl (fun i _ => h i)
  rw [sum_add_distrib, sum_add_distrib, hu, hw] at ht
  linarith

theorem complementCost (m d r : ℝ) (h : d+r = 2*m) (hr : r ≤ m) : m ≤ d := by
  linarith

theorem missedStar (d r : ℝ) (h : d+r = 8) (hr : r < 2083/1000) :
    5917/1000 < d := by linarith

theorem missedCycle (m d r : ℝ) (h : d+r = 2*m) (hm : 6 ≤ m) (hr : r < 3) :
    9 < d := by linarith

theorem conjugateDistance (a b c d : ℝ)
    (h : a^2+b^2+c^2+d^2 = 1) :
    (a-1)^2+b^2+c^2+d^2 = 2*(1-a) := by linarith

theorem cauchyWeighted (s : Finset ι) (u w : ι → ℝ)
    (hw : ∀ i ∈ s, 0 < w i) (x y : ℝ)
    (hu : ∑ i ∈ s, u i = x) (hy : ∑ i ∈ s, w i = y) (hp : 0 < y) :
    x^2 ≤ y*(∑ i ∈ s, (u i)^2/(w i)) := by
  have h : 0 ≤ ∑ i ∈ s, ((u i)^2/(w i) * y^2 - u i*(2*x*y) + w i*x^2) := by
    apply sum_nonneg
    intro i hi
    have hwi := hw i hi
    field_simp
    nlinarith [sq_nonneg (u i*y-w i*x)]
  rw [sum_add_distrib, sum_sub_distrib, ← sum_mul, ← sum_mul, ← sum_mul, hu, hy] at h
  apply le_of_mul_le_mul_left _ hp
  linarith

theorem multiplicities :
    ((1 : ℝ) + 1/9 = 10/9) ∧ (1+(1:ℝ)/8 = 9/8) ∧
    (1+(1:ℝ)/6+1/7+1/7 = 61/42) ∧
    ((2:ℝ)/(10/9)+1/(9/8)+1/(61/42) > 10/3) := by norm_num

theorem legendreTangent (θ p x y z w c d e a l fv ft fu : ℝ)
    (hl : 0 ≤ l) (hp : θ-p ≤ x+y+z+w)
    (hx : l*x-fv ≤ c) (hy : l*y-fv ≤ d) (hz : l*z-ft ≤ e) (hw : l*w-fu ≤ a) :
    l*(θ-p) - (2*fv+ft+fu) ≤ c+d+e+a := by
  linarith [mul_le_mul_of_nonneg_left hp hl]

theorem commonAngle (θ p ell a b F G : ℝ)
    (ha : 4*ell*p-F ≤ a)
    (hb : ell*(θ-p)-G ≤ b) :
    4*ell*θ-F-4*G ≤ a+4*b := by linarith

theorem twoSides (d q a b : ℝ) (ha : q ≤ a) (hb : q ≤ b) :
    d+2*q ≤ d+a+b := by linarith

theorem slopeCap (p c x y : ℝ)
    (hp : 157/100 ≤ p) (hc : c ≤ 208/100)
    (hy : 10/3 * y ≤ c-p) (hx : 85/100 ≤ x) :
    0 < x - 4*y := by linarith

theorem derivativeSign (p r : ℝ) (hp : 0 ≤ p) (hr : r ≤ 0) :
    0 ≤ 1 - p*r := by nlinarith

theorem tanAddition (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (h : x*y < 1) :
    x+y ≤ (x+y)/(1-x*y) := by
  apply (le_div_iff₀ (by linarith : 0 < 1-x*y)).mpr
  nlinarith [mul_nonneg (mul_nonneg hx hy) (add_nonneg hx hy)]

end Flip

section Numeric
def lower (a l f g h j : ℝ) := 4*l*a - f - 4*(2*g+h+j)

theorem markCertificate :
    2083/1000 + 2*lower (107099/100000) (140/1000)
      (161349/1000000) (8832/1000000) (8723/1000000) (6753/1000000) >
      2694/1000 := by norm_num [lower]

theorem errorCertificate :
    4 + 2*lower (157079/100000) (196/1000)
      (327211/1000000) (17333/1000000) (17118/1000000) (13246/1000000) >
      5288/1000 := by norm_num [lower]

theorem missedCertificate :
    5917/1000 + 2*lower (207059/100000) (238/1000)
      (505337/1000000) (25589/1000000) (25271/1000000) (19545/1000000) >
      8080/1000 := by norm_num [lower]

theorem sizes (b : ℝ) (h : 3715/10000 ≤ b) :
    3-(2694/1000)*b ≤ 1999179/1000000 ∧
    3-(5288/1000)*b ≤ 1035508/1000000 ∧
    3-(8080/1000)*b ≤ -172/100000 ∧
    3-3*(2694/1000)*b ≤ -2463/1000000 := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem freeRay : (19995 : ℝ)/10000 + 2*(1/5000) < 2 := by norm_num

theorem shellWidths (r : ℕ) (h : 122 ≤ r) : 60 < 61 ∧ 60 < r-61 := by omega

theorem averagedThreshold (b t : ℝ) (h : 3715/10000 ≤ b) (ht : t ≥ 1036/1000) :
    3-(5288/1000)*b - t ≤ -492/1000000 := by linarith

theorem rareScales (b : ℝ) (h : 37152/100000 ≥ b) :
    3 - (5362/1000)*b > (1007 : ℝ)/1000 ∧
    3 - (5681/1000)*b > (889 : ℝ)/1000 := by constructor <;> linarith

end Numeric

section Tilt
variable {ι : Type*}

theorem tangentIdentity (x r u v a : ℝ) :
    (1-u*v+a*(x*r-1)) - (1-u+a*(x-1)) =
      u*(1-v)+a*x*(r-1) := by ring

theorem finiteTilt (s : Finset ι) (p r v h : ι → ℝ) (x u a b : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (h₁ : ∑ i ∈ s, p i = 1) (h₂ : ∑ i ∈ s, p i*r i = 1)
    (hh : ∀ i ∈ s, h i ≤ b + u*(1-v i)+a*x*(r i-1)) :
    ∑ i ∈ s, p i*h i ≤ b+u*(1-∑ i ∈ s, p i*v i) := by
  calc
    _ ≤ ∑ i ∈ s, (p i*b + u*(p i-p i*v i) + a*x*(p i*r i-p i)) := by
      apply sum_le_sum
      intro i hi
      have k := mul_le_mul_of_nonneg_left (hh i hi) (hp i hi)
      linarith
    _ = _ := by
      rw [sum_add_distrib, sum_add_distrib, ← sum_mul, ← mul_sum, ← mul_sum,
        sum_sub_distrib, sum_sub_distrib, h₁, h₂]
      ring

theorem belowOne (b u d : ℝ) (hu : u ≤ 1) (hd : 0 ≤ d) :
    b + u*d ≤ b + d := by nlinarith

theorem halfTilt (x : ℝ) :
    1-x+(1:ℝ)/2*(x^2-1) = (1-x)^2/2 := by ring

theorem conditionalPower (s : Finset ι) (p q w : ι → ℝ)
    (a : ℝ) (h : ∀ i ∈ s, w i ≤ (1-a)*p i+a*q i)
    (hp : ∑ i ∈ s, p i = 1) (hq : ∑ i ∈ s, q i = 1) :
    0 ≤ 1 - ∑ i ∈ s, w i := by
  have hi := sum_le_sum h
  rw [sum_add_distrib, ← mul_sum, ← mul_sum, hp, hq] at hi
  linarith

theorem responseIdentity (q u v : ℝ)
    (hq : 0 < q) (hr : q < 1) :
    (q*(1-q)*(u-v))/q = (1-q)*(u-v) ∧
      (-(q*(1-q)*(u-v)))/(1-q) = -q*(u-v) := by
  have h : 0 < 1-q := by linarith
  constructor <;> field_simp

theorem covariance (q u v : ℝ) :
    q*u - q*(q*u + (1-q)*v) = q*(1-q)*(u-v) := by ring

theorem tiltOpportunity (p q a b t : ℝ)
    (ha : a ≤ (1-t)*q+t*p) (hb : b ≤ (1-t)*(1-q)+t*(1-p)) :
    a*(1-q)^2+b*q^2 ≤ (1-t)*q+t*p-2*t*p*q-(1-2*t)*q^2 := by
  linarith [mul_le_mul_of_nonneg_right ha (sq_nonneg (1-q)),
            mul_le_mul_of_nonneg_right hb (sq_nonneg q)]

theorem opportunityMean (p q t : ℝ) (ht : t ≤ (1:ℝ)/2) (hv : p^2 ≤ q) :
    (1-t)*p+t*p-2*t*p*p-(1-2*t)*q ≤ p*(1-p) := by
  linarith [mul_le_mul_of_nonneg_left hv (show 0 ≤ 1-2*t by linarith)]

theorem heatBudget (d b t : ℝ) (ht : t < 1)
    (hd : 3*d/4 ≤ (1-t)*t*b) :
    d/(1-t) ≤ 4*t*b/3 := by
  apply (div_le_iff₀ (by linarith : 0 < 1-t)).mpr
  linarith

theorem lateBudget (c₀ c₁ cT d : ℝ)
    (h : c₀-c₁ = d) (h₁ : c₁-cT ≤ (c₀-cT)/4) :
    3/4*(c₀-cT) ≤ d := by linarith

theorem tiltedStep (s : Finset ι) (p r v h : ι → ℝ) (x u a b : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hu : u ≤ 1)
    (h₁ : ∑ i ∈ s, p i = 1) (h₂ : ∑ i ∈ s, p i*r i = 1)
    (h₃ : 0 ≤ 1-∑ i ∈ s, p i*v i)
    (hh : ∀ i ∈ s, h i ≤ 1-u*v i+a*(x*r i-1))
    (hb : b = 1-u+a*(x-1)) :
    ∑ i ∈ s, p i*h i ≤ b+(1-∑ i ∈ s, p i*v i) := by
  apply le_trans _ (belowOne b u _ hu h₃)
  apply finiteTilt s p r v h x u a b hp h₁ h₂
  intro i hi
  linarith [hh i hi, tangentIdentity x (r i) u (v i) a]

theorem tiltedHigh (s : Finset ι) (p r v h : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (h₁ : ∑ i ∈ s, p i = 1) (h₂ : ∑ i ∈ s, p i*r i = 1)
    (hh : ∀ i ∈ s, h i ≤ 1-v i+a*(r i-1)) :
    ∑ i ∈ s, p i*h i ≤ 1-∑ i ∈ s, p i*v i := by
  have ht : ∀ i ∈ s, h i ≤ 0+1*(1-v i)+a*1*(r i-1) := by
    intro i hi
    linarith [hh i hi]
  simpa using finiteTilt s p r v h 1 1 a 0 hp h₁ h₂ ht

end Tilt

section Unequal

theorem commonTrial (c h : ℝ) (hc : 46071/100000 < c) (hh : 79631/100000 < h) :
    4*(1-c)+2*(1-h)+(499124/1000000)*(73/100)^2 < 2831/1000 := by linarith

theorem exteriorLow :
    ((499124:ℝ)/1000000)*(118/100)^2*(1-((175/1000)*(118/100))^2/12) >
      6925/10000 := by norm_num

theorem rareTrial (c g q : ℝ) (hc : 46071/100000 < c) (hc' : c < 46072/100000)
    (hg : 23409/100000 < g) (hg' : g < 23410/100000)
    (hq : 6925/10000 < q) (hq' : q ≤ 499124/1000000*(118/100)^2) :
    8067/1000 < 4*(1+c)+2*(1-g)+q ∧
    4*(1+c)+2*(1-g)+q < 8070/1000 ∧
    531/100 < 4*(1-c)+2*(1+g)+q := by
  constructor
  · linarith
  constructor <;> linarith

theorem extraThree (m n : ℕ) (h : m ≤ 3) (h' : 6 ≤ m+n) :
    3 ≤ n := by omega

theorem exceptionalTrial (c g : ℝ) (hc : c < 46072/100000) (hg : g < 23410/100000) :
    962/100 < 4*(1-c)+2*(1-g)+3*(2-((175/1000)*(118/100))^2/2) := by linarith

theorem queryExponents (b : ℝ) (h : 3715/10000 ≤ b) (u : b ≤ 37152/100000) :
    3-(8070/1000)*b > 18/10000 ∧
    (8067/1000-2831/1000)*b > 1945/1000 ∧
    (531/100-2831/1000)*b > 92/100 ∧
    3-4*(1+46071/100000)*b < 83/100 ∧
    3-(536131/100000)*b > 10081/10000 := by
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem unionUntouched {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (b m : ℝ)
    (hb : 0 ≤ b) (hm : ∑ i ∈ s, q i ≤ m)
    (hp : ∀ i ∈ s, p i ≤ b*q i) :
    ∑ i ∈ s, p i ≤ b*m := by
  apply (sum_le_sum hp).trans
  rw [← mul_sum]
  exact mul_le_mul_of_nonneg_left hm hb

theorem complementTest (a b c r s : ℝ) (ha : 1-a-b ≤ r) (hb : s ≤ c) :
    1-a-b-c ≤ r-s := by linarith

end Unequal

section Concealed

theorem hiddenExponents (b : ℝ) (h : 3715/10000 ≤ b) (u : b ≤ 37152/100000) :
    3-(80744/10000)*b > 0 ∧
    (80743/10000-28246/10000)*b > 195/100 ∧
    (53118/10000-28246/10000)*b > 92/100 ∧
    (8071/1000-3282/1000)*b > 1779/1000 ∧
    (8072/1000-4523/1000)*b > 1318/1000 ∧
    3-3099/1000*b < 185/100 := by
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem normalSum (b x z d r s : ℝ)
    (hz : z = (4-b-x)/2) (hd : 8-b ≤ d) (hs : -x ≤ 4-d+r+s) :
    z ≤ (r+s)/2 := by linarith

theorem capPositive (z r s : ℝ) (hz : 1/2 < z) (hr : r ≤ 1) (hs : s ≤ 1)
    (h : z ≤ (r+s)/2) : 0 < r ∧ 0 < s := by constructor <;> linarith

theorem affineCharge (d b x y c : ℝ)
    (hd : b ≤ d) (hx : 0 ≤ x) (hy : b/4 ≤ y)
    (hc : d+8*x*y ≤ c) : b+2*x*b ≤ c := by
  linarith [mul_le_mul_of_nonneg_left hy hx]

def triggerBound (b x w a t f : ℝ) :=
    let z := (4-b-x)/2
    8-b+2*(1-z+4*(w*(a-t)-f))

theorem triggerRows :
    (808/100 : ℝ) < triggerBound (2270/1000) (210/1000) (38/100)
       (201806/100000) (70749/100000) (24609/100000) ∧
    (808/100 : ℝ) < triggerBound (2345/1000) (100/1000) (38/100)
       (199736/100000) (68012/100000) (24609/100000) ∧
    (808/100 : ℝ) < triggerBound (2380/1000) (45/1000) (38/100)
       (198777/100000) (66406/100000) (24609/100000) ∧
    (808/100 : ℝ) < triggerBound (2396/1000) (20/1000) (39/100)
       (198340/100000) (65672/100000) (25934/100000) ∧
    (808/100 : ℝ) < triggerBound (2400/1000) (5/1000) (39/100)
       (198231/100000) (64766/100000) (25934/100000) := by norm_num [triggerBound]

def charged (a t : ℝ) := 2694/1000 + 128/100*(a-2083/1000)+2*t

theorem paidRows :
    (3099/1000 : ℝ) < charged (2083/1000) (210/1000) ∧
    (3099/1000 : ℝ) < charged (2270/1000) (100/1000) ∧
    (3099/1000 : ℝ) < charged (2345/1000) (45/1000) ∧
    (3099/1000 : ℝ) < charged (2380/1000) (20/1000) ∧
    (3099/1000 : ℝ) < charged (2396/1000) (5/1000) ∧
    (3099/1000 : ℝ) < charged (2400/1000) 0 := by norm_num [charged]

theorem triggerProbability (a t : ℝ) (ha : 0 < a) :
    a * min 1 (t/a) = min a t := by
  rcases le_total t a with h | h
  · rw [min_eq_right h, min_eq_right (show t/a ≤ 1 by
       apply (div_le_iff₀ ha).mpr
       simpa)]
    field_simp
  · rw [min_eq_left h, min_eq_left (show 1 ≤ t/a by
       apply (le_div_iff₀ ha).mpr
       simpa)]
    ring

theorem truncationCost (a t : ℝ) : t-min a t = max 0 (t-a) := by
  rcases le_total t a with h | h
  · rw [min_eq_right h, max_eq_left (show t-a ≤ 0 by linarith), sub_self]
  · rw [min_eq_left h, max_eq_right (show 0 ≤ t-a by linarith)]

theorem capError (t p a e : ℝ) (he : 0 ≤ e) (ht : t ≤ p+e)
    (hp : p ≤ a) : max 0 (t-a) ≤ e := max_le he (by linarith)

theorem responseBound (a t : ℝ) (ha : a ≤ t) :
    (1-t)+(t-a) = 1-a ∧ 0 ≤ t-a := by
  constructor
  · ring
  · linarith

end Concealed

section Contacts

theorem commonFibre (a b m : ℝ) (hb : 0 < b) (hm : 0 < m) :
    (a/m)/(b/m) = a/b := by
  field_simp

theorem arrayFeedback (y z t q r l p a b w h g : ℝ)
    (hz : 0 < z) (ht : 0 < t) (hq : 0 < q) (hr : 0 < r)
    (hl : 0 < l) (hp : 0 < p) (ha : 0 < a) (hb : 0 < b)
    (hw : 0 < w) (hh : 0 < h) (hg : 0 < g) :
    y*b/(a*w) = z*t/(q*r) *
      ((p*q/(z*l))*(y*g/(p*w))) * (b*l/(h*a)) * (h*r/(t*g)) := by
  field_simp

theorem anchoredMargin (b : ℝ) (h : 3715/10000 ≤ b) :
    5-3*b < 3886/1000 := by linarith

theorem sparseSum (m n : ℝ) (hm : 0 ≤ m) (hn : n ≤ 1) :
    m*n ≤ m := by nlinarith

theorem anchoredTail (w z i m c a b v d : ℝ)
    (hw : w-z = i+m+a+b) (hi : i ≤ d) (hm : m ≤ c + 3*v)
    (ha : a ≤ v) (hb : b ≤ v) :
    w ≤ z+c+5*v+d := by linarith

theorem pureThreshold (u j k l w x y b c t v : ℝ)
    (hu : u ≤ w+x+y+b+9*v)
    (hw : w ≤ j+5*v+t) (hx : x ≤ k+5*v+t)
    (hy : y ≤ l+4*c+5*v+t) :
    u ≤ j+k+l+b+4*c+24*v+3*t := by linarith

end Contacts
end Neutral220

#print axioms Neutral220.signIncrement
#print axioms Neutral220.feedbackLeft
#print axioms Neutral220.feedbackRight
#print axioms Neutral220.predictorStep
#print axioms Neutral220.exposureList
#print axioms Neutral220.anchoredScore
#print axioms Neutral220.threeScores
#print axioms Neutral220.truncAbove
#print axioms Neutral220.truncBelow
#print axioms Neutral220.truncSquare
#print axioms Neutral220.truncMonotone
#print axioms Neutral220.updateLow
#print axioms Neutral220.updateHigh
#print axioms Neutral220.progress
#print axioms Neutral220.hellinger
#print axioms Neutral220.trackSum
#print axioms Neutral220.crossing
#print axioms Neutral220.stoppedWeight
#print axioms Neutral220.affinity
#print axioms Neutral220.binaryCauchy
#print axioms Neutral220.optimalPredictor
#print axioms Neutral220.mixedVariance
#print axioms Neutral220.varianceRoot
#print axioms Neutral220.rareSign
#print axioms Neutral220.faceRatio
#print axioms Neutral220.scalarInvariant
#print axioms Neutral220.weightedBit
#print axioms Neutral220.involutionMean
#print axioms Neutral220.complementCost
#print axioms Neutral220.missedStar
#print axioms Neutral220.missedCycle
#print axioms Neutral220.conjugateDistance
#print axioms Neutral220.cauchyWeighted
#print axioms Neutral220.multiplicities
#print axioms Neutral220.legendreTangent
#print axioms Neutral220.commonAngle
#print axioms Neutral220.twoSides
#print axioms Neutral220.slopeCap
#print axioms Neutral220.derivativeSign
#print axioms Neutral220.tanAddition
#print axioms Neutral220.markCertificate
#print axioms Neutral220.errorCertificate
#print axioms Neutral220.missedCertificate
#print axioms Neutral220.sizes
#print axioms Neutral220.freeRay
#print axioms Neutral220.shellWidths
#print axioms Neutral220.averagedThreshold
#print axioms Neutral220.rareScales
#print axioms Neutral220.tangentIdentity
#print axioms Neutral220.finiteTilt
#print axioms Neutral220.belowOne
#print axioms Neutral220.halfTilt
#print axioms Neutral220.conditionalPower
#print axioms Neutral220.responseIdentity
#print axioms Neutral220.covariance
#print axioms Neutral220.tiltOpportunity
#print axioms Neutral220.opportunityMean
#print axioms Neutral220.heatBudget
#print axioms Neutral220.lateBudget
#print axioms Neutral220.tiltedStep
#print axioms Neutral220.tiltedHigh
#print axioms Neutral220.commonTrial
#print axioms Neutral220.exteriorLow
#print axioms Neutral220.rareTrial
#print axioms Neutral220.extraThree
#print axioms Neutral220.exceptionalTrial
#print axioms Neutral220.queryExponents
#print axioms Neutral220.unionUntouched
#print axioms Neutral220.complementTest
#print axioms Neutral220.hiddenExponents
#print axioms Neutral220.normalSum
#print axioms Neutral220.capPositive
#print axioms Neutral220.affineCharge
#print axioms Neutral220.triggerRows
#print axioms Neutral220.paidRows
#print axioms Neutral220.triggerProbability
#print axioms Neutral220.truncationCost
#print axioms Neutral220.capError
#print axioms Neutral220.responseBound
#print axioms Neutral220.commonFibre
#print axioms Neutral220.arrayFeedback
#print axioms Neutral220.anchoredMargin
#print axioms Neutral220.sparseSum
#print axioms Neutral220.anchoredTail
#print axioms Neutral220.pureThreshold
