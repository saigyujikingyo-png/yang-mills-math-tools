import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- NB219. Finite disagreement swaps, estimates on a single star,
   information identities and counting bounds. -/
noncomputable section
namespace Braces219
open Real Finset

section Kernel
variable {ι : Type*}

theorem twoSlabs (m a b : ℕ) (hm : 4 ≤ m) (ha : 1 ≤ a) (hb : 1 ≤ b) :
    6 ≤ m+a+b := by omega

theorem exposedCap (m a b : ℕ) (hm : 4 ≤ m) (ha : 1 ≤ a) (hb : 1 ≤ b)
    (hc : 4 ≤ a ∨ 4 ≤ b) : 9 ≤ m+a+b := by omega

theorem oneSlab (m a : ℕ) (hm : 4 ≤ m) (ha : 1 ≤ a)
    (hl : m+a < 6) : m = 4 ∧ a = 1 := by omega

theorem deficit (s : Finset ι) (b : ι → ℝ) :
    ∑ i ∈ s, (1-b i) = (s.card : ℝ)-∑ i ∈ s, b i := by
  rw [sum_sub_distrib]
  simp

theorem oppositeDeficit (s : Finset ι) (b : ι → ℝ) :
    ∑ i ∈ s, (1-b i) + ∑ i ∈ s, (1-(-b i)) = 2*(s.card : ℝ) := by
  rw [deficit, deficit s (fun i => -b i), sum_neg_distrib]
  ring

theorem maximizerCost (s : Finset ι) (b : ι → ℝ)
    (h : ∑ i ∈ s, b i ≤ 0) : (s.card : ℝ) ≤ ∑ i ∈ s, (1-b i) := by
  rw [deficit]
  linarith

theorem exchangeEnergy (β y z x : ℝ) :
    exp (β*(y+x))*exp (β*(z-x)) = exp (β*(y-x))*exp (β*(z+x)) := by
  rw [← Real.exp_add, ← Real.exp_add]
  ring_nf

theorem deletion (β x y : ℝ) :
    exp (β*(y-x)) = exp (-2*β*x)*exp (β*(y+x)) := by
  rw [← Real.exp_add]
  ring_nf

theorem deletedMass [DecidableEq ι] (s t : Finset ι) (p : ι → ℝ) (f : ι → ι) (w : ℝ)
    (hp : ∀ i ∈ t, 0 ≤ p i) (hw : 0 ≤ w)
    (hf : Set.InjOn f s) (ht : s.image f ⊆ t)
    (hr : ∀ i ∈ s, p i = w * p (f i)) :
    ∑ i ∈ s, p i ≤ w * ∑ i ∈ t, p i := by
  calc
    _ = ∑ i ∈ s, w * p (f i) := sum_congr rfl hr
    _ = w * ∑ i ∈ s.image f, p i := by rw [← mul_sum, sum_image hf]
    _ ≤ _ := mul_le_mul_of_nonneg_left
      (sum_le_sum_of_subset_of_nonneg ht (fun i hi _ => hp i hi)) hw

theorem posteriorClamp (β x : ℝ) (hb : 1 ≤ β) :
    min 1 (exp (-2*β*x)) ≤ exp (-(β-1)*x) := by
  rcases le_total x 0 with hx | hx
  · apply (min_le_left _ _).trans
    exact Real.one_le_exp_iff.mpr (by nlinarith)
  · apply (min_le_right _ _).trans
    rw [Real.exp_le_exp]
    nlinarith

theorem momentSeparation (β n d : ℝ) :
    exp (-(β-1)*(n-d)) = exp (-(β-1)*n)*exp ((β-1)*d) := by
  rw [← Real.exp_add]
  ring_nf

theorem weightedSwap [Fintype ι] (T : Equiv.Perm ι) (p f g u : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (he : ∀ i, p (T i) = p i)
    (hh : ∀ i, |f (T i)-g i| ≤ u i) :
    |(∑ i, p i*f i) - ∑ i, p i*g i| ≤ ∑ i, p i*u i := by
  have eq : ∑ i, p i*f i = ∑ i, p i*f (T i) := by
    calc
      _ = ∑ i, p (T i)*f (T i) := (Equiv.sum_comp T (fun i => p i*f i)).symm
      _ = _ := sum_congr rfl (fun i _ => by rw [he i])
  rw [eq, ← sum_sub_distrib]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  apply sum_le_sum
  intro i _
  rw [← mul_sub, abs_mul, abs_of_nonneg (hp i)]
  exact mul_le_mul_of_nonneg_left (hh i) (hp i)

theorem sequentialDistance (p q r s : ℝ) (hp : 0 ≤ p) (hs : 0 ≤ s) :
    |p*r-q*s| ≤ p*|r-s| + |p-q| * s := by
  have h := abs_add_le (p*(r-s)) ((p-q)*s)
  rw [abs_mul, abs_of_nonneg hp, abs_mul, abs_of_nonneg hs] at h
  rw [show p*r-q*s = p*(r-s)+(p-q)*s by ring]
  exact h

end Kernel

section Stars

theorem pairSquares (x y : ℝ) : (x+y)^2 ≤ 2*(x^2+y^2) := by
  nlinarith [sq_nonneg (x-y)]

theorem fourSquares (a b c d : ℝ) :
    (a+b+c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  nlinarith [pairSquares (a+b) (c+d), pairSquares a b, pairSquares c d]

theorem quaternionScalar (a b x y z u v w : ℝ)
    (hp : a^2+x^2+y^2+z^2 = 1) (hq : b^2+u^2+v^2+w^2 = 1) :
    (a+b)^2 ≤ 2*(1+(a*b-x*u-y*v-z*w)) := by
  nlinarith [sq_nonneg (x-u), sq_nonneg (y-v), sq_nonneg (z-w)]

theorem chordFour (a b c d r : ℝ) (hr : 0 ≤ r) (hb : r ≤ a+b+c+d) :
    r^2/2 ≤ 4*(a^2/2+b^2/2+c^2/2+d^2/2) := by
  nlinarith [fourSquares a b c d]

theorem fourMean {ι : Type*} (s : Finset ι) (u : ℝ) (v h d : ι → ℝ)
    (hs : s.card = 4) (hv : ∀ i ∈ s, v i ≤ 4*h i)
    (hp : ∀ i ∈ s, (2-u-v i)^2 ≤ 2*(2-d i)) :
    2*(1-√(1-(∑ i ∈ s, d i)/8)) ≤ u+∑ i ∈ s, h i := by
  have e := sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) (fun i => 2-u-v i)
  simp only [one_mul, one_pow, sum_const, nsmul_eq_mul, hs, Nat.cast_ofNat, mul_one] at e
  have hsum := sum_le_sum hp
  rw [← mul_sum, sum_sub_distrib, sum_const, hs, nsmul_eq_mul] at hsum
  have hsq := e.trans (mul_le_mul_of_nonneg_left hsum (by norm_num))
  rw [sum_sub_distrib, sum_const, hs, nsmul_eq_mul] at hsq
  norm_num at hsq
  have vb := sum_le_sum hv
  rw [← mul_sum] at vb
  have ss := sq_nonneg (4*(2-u) - ∑ i ∈ s, v i)
  have hd : 0 ≤ 1-(∑ i ∈ s, d i)/8 := by linarith
  have hx : 4*(2-u) - ∑ i ∈ s, v i ≤ 8*√(1-(∑ i ∈ s, d i)/8) := by
    nlinarith [Real.sq_sqrt hd, Real.sqrt_nonneg (1-(∑ i ∈ s, d i)/8)]
  linarith

theorem armBound (d c h : ℝ) (hd : h ≤ d)
    (he : 2*(1-√(1-d/8)) ≤ c) : 2*(1-√(1-h/8)) ≤ c := by
  have hx := Real.sqrt_le_sqrt (show 1-d/8 ≤ 1-h/8 by linarith)
  linarith

theorem armThreshold (d a r : ℝ) (hr : 0 ≤ r) (hr2 : 1-d/8 ≤ r^2)
    (h : 2*(1-√(1-d/8)) ≤ a) : 2*(1-r) ≤ a := by
  have hx : √(1-d/8) ≤ r := (Real.sqrt_le_iff).mpr ⟨hr,hr2⟩
  linarith

theorem twoArmThreshold (d a b r cost : ℝ) (hr : 0 ≤ r) (hr2 : 1-d/8 ≤ r^2)
    (ha : 2*(1-√(1-d/8)) ≤ a) (hb : 2*(1-√(1-d/8)) ≤ b)
    (hc : cost ≤ d+4*(1-r)) : cost ≤ d+a+b := by
  linarith [armThreshold d a r hr hr2 ha, armThreshold d b r hr hr2 hb]

theorem markedStar (d a b : ℝ) (hd : 19/10 ≤ d)
    (ha : 2*(1-√(1-d/8)) ≤ a) (hb : 2*(1-√(1-d/8)) ≤ b) :
    12/5 ≤ d+a+b := by
  apply twoArmThreshold d a b (7/8) (12/5) (by norm_num) _ ha hb <;> linarith

theorem missedStar (d a b : ℝ) (hd : 61/10 ≤ d)
    (ha : 2*(1-√(1-d/8)) ≤ a) (hb : 2*(1-√(1-d/8)) ≤ b) :
    407/50 ≤ d+a+b := by
  apply twoArmThreshold d a b (49/100) (407/50) (by norm_num) _ ha hb <;> linarith

theorem oneArmError (d a u : ℝ) (hu : u ≤ 2) (he : 5 ≤ d+u)
    (ha : 2*(1-√(1-d/8)) ≤ a) : 27/5 ≤ d+u+a := by
  have h := armThreshold d a (4/5) (by norm_num) (by linarith) ha
  linarith

theorem noArmError (d a b : ℝ) (hd : 4 ≤ d)
    (ha : 2*(1-√(1-d/8)) ≤ a) (hb : 2*(1-√(1-d/8)) ≤ b) :
    517/100 ≤ d+a+b := by
  apply twoArmThreshold d a b (283/400) (517/100) (by norm_num) _ ha hb <;> linarith

theorem longerUnmarked (n d u : ℝ) (hn : 6 ≤ n)
    (he : d+u = 2*n) (hu : u ≤ 3) : 9 ≤ d := by linarith

theorem fourUnmarked (d u : ℝ) (he : d+u = 8) (hu : u ≤ 19/10) :
    61/10 ≤ d := by linarith

theorem clusterExponent (b : ℝ) (hb : 371/1000 < b) :
    3+23*(3/4)-24*(12/5)*b < -1 := by linarith

theorem clusterSize (m n p : ℕ) (h : n ≤ m*p) (hk : m < 24) :
    n ≤ 23*p := h.trans (Nat.mul_le_mul_right p (by omega))

end Stars

section Score
variable {ι : Type*}

def score (a b c d : ℝ) := a+b-c-d

theorem symRatio (p q : ℝ) (hq : 0 ≤ q) :
    p ≤ 2*((p+q)/2) := by linarith

theorem liftCancel (p f l r a b c : ℝ)
    (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0) (hl : l ≠ 0) (hr : r ≠ 0) :
    ((p*a*b*c)*(f*a))/((l*a*b)*(r*a*c)) = p*f/(l*r) := by field_simp

theorem moveCondition (xyz xz yz z xy x y c : ℝ) :
    score xyz z xz yz - score xy c x y =
      score xyz c xy z - score xz c x z - score yz c y z := by
  unfold score
  ring

theorem labelCost (raw projected joint left right v cap : ℝ)
    (e : raw-projected = joint-left-right) (hc : joint ≤ cap+v)
    (hl : -v ≤ left) (hr : -v ≤ right) :
    raw ≤ projected+cap+3*v := by linarith

theorem finiteSurprise (s : Finset ι) (p : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, p i ≤ a) : ∑ i ∈ s, p i ≤ s.card*a := by
  simpa using (sum_le_sum hp : ∑ i ∈ s, p i ≤ ∑ _i ∈ s, a)

theorem privateChannels (p l r a b : ℝ) (ha : a ≠ 0) (hb : b ≠ 0)
    (hl : l ≠ 0) (hr : r ≠ 0) :
    p*a*b/(l*a*(r*b)) = p/(l*r) := by field_simp

theorem chainSplit (ab ac bc c ad bd : ℝ) :
    score ab c ac bc = score ab bd ad bc + score ad c ac bd := by
  unfold score
  ring

theorem projectFour (j t a b c d v : ℝ) (h : j = t+a+b+c+d)
    (ha : -v ≤ a) (hb : -v ≤ b) (hc : -v ≤ c) (hd : -v ≤ d) :
    t ≤ j+4*v := by linarith

theorem likelihoodChange (a b c d v : ℝ) (ha : |a| ≤ v) (hb : |b| ≤ v)
    (hc : |c| ≤ v) (hd : |d| ≤ v) : |score a b c d| ≤ 4*v := by
  rw [abs_le] at *
  unfold score
  constructor <;> linarith

theorem totalScore (raw projected copy j cap v : ℝ)
    (ha : raw ≤ projected+cap+3*v) (hb : |projected-copy| ≤ 4*v)
    (hc : copy ≤ j+4*v) : raw ≤ j+cap+11*v := by
  rw [abs_le] at hb
  linarith

theorem threeScores (u f g z j d v c : ℝ)
    (hu : u ≤ f+g+z+j+9*v) (hf : f ≤ d+c+11*v)
    (hg : g ≤ d+c+11*v) (hz : z ≤ d+c+11*v) :
    u ≤ 3*d+j+3*c+42*v := by linarith

end Score

section Trial
variable {ι κ : Type*}

theorem capIdentity : 201+204+201 = (606:ℕ) := by norm_num

theorem countTemplate :
    84*7^2 + 32*9^2 + 24*22^2 + 20*8^2 + 12*29^2 + 12*21^2 +
    8*13^2 + 8*26^2 + 8*24^2 + 8*14^2 + 8*172^2 + 5*25^2 +
    4*87^2 + 4*175^2 + 4*15^2 + 2*35^2 + 2*135^2 + 2*43^2 + 123^2 =
    (499124 : ℕ) := by norm_num

theorem halfTrial (s h : ℝ)
    (hs : 606/1000-(606/1000)^3/6 ≤ s)
    (he : h ≤ 1-s+499124/2000000) :
    h ≤ 170163209/250000000 := by linarith

theorem trialCost (a b : ℝ) (ha : a ≤ 170163209/250000000)
    (hb : b ≤ 170163209/250000000) :
    4+a+b < 2681/500 ∧ 5+a < 5681/1000 := by constructor <;> linarith

theorem minSlope (b : ℝ) (h : 3715/10000 < b) :
    3-407/50*b < 0 ∧ 2-27/5*b < 0 ∧ 3-6*b < 771/1000 := by
  constructor
  · linarith
  constructor <;> linarith

theorem maxSlope (b : ℝ) (h : b < 37152/100000) :
    2-2681/500*b > 7/1000 ∧ 3-5681/1000*b > 889/1000 := by
  constructor <;> linarith

theorem fairMixture (x y u v a : ℝ) (h : u+v = 1) :
    (x+a*u)+(y+a*v) = x+y+a := by linarith [congrArg (fun t => a*t) h]

theorem oneGuess (x a : ℝ) (h : x ≤ 1-a) :
    x+a/2 ≤ exp (-a/2) := by linarith [Real.add_one_le_exp (-a/2)]

theorem productGuess (s : Finset ι) (p : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hb : ∀ i ∈ s, p i ≤ exp (-a/2)) :
    ∏ i ∈ s, p i ≤ exp (s.card*(-a/2)) := by
  have h := prod_le_prod hp hb
  rw [prod_const] at h
  rwa [Real.exp_nat_mul]

theorem listGuess (s : Finset ι) (l : Finset κ) (p : κ → ι → ℝ) (a : ℝ)
    (hp : ∀ x ∈ l, ∀ i ∈ s, 0 ≤ p x i)
    (hb : ∀ x ∈ l, ∀ i ∈ s, p x i ≤ exp (-a/2)) :
    ∑ x ∈ l, ∏ i ∈ s, p x i ≤ l.card*exp (s.card*(-a/2)) := by
  exact finiteSurprise l _ _ (fun x hx => productGuess s _ _ (hp x hx) (hb x hx))

theorem goodHalf (n g q a : ℝ) (hg : n/2 ≤ g) (ha : 0 ≤ a)
    (hq : q ≤ n*a/8) : exp q * exp (g*(-a/2)) ≤ exp (-(n*a)/8) := by
  rw [← Real.exp_add, Real.exp_le_exp]
  nlinarith

theorem budgetOfList (s : Finset ι) (p : ι → ℝ) (r : ℝ)
    (hp : ∀ i ∈ s, r ≤ p i) (hm : ∑ i ∈ s, p i ≤ 1) :
    s.card*r ≤ 1 := by
  have h : ∑ _i ∈ s, r ≤ ∑ i ∈ s, p i := sum_le_sum hp
  simpa using h.trans hm

theorem upperOfList (s : Finset ι) (p : ι → ℝ) (x y : ℝ)
    (hc : (s.card : ℝ) ≤ exp x) (hp : ∀ i ∈ s, p i ≤ exp (-(x+y))) :
    ∑ i ∈ s, p i ≤ exp (-y) := by
  have h := mul_le_mul_of_nonneg_right hc (Real.exp_pos (-(x+y))).le
  refine (finiteSurprise s p _ hp).trans (h.trans ?_)
  rw [← Real.exp_add, Real.exp_le_exp]
  linarith

theorem conditionalFee (a b lo hi : ℝ) (hl : lo ≤ -a) (hh : -b ≤ hi) :
    lo-hi ≤ b-a := by linarith

theorem separation (s : Finset ι) (p q : ι → ℝ) (x v : ℝ)
    (hm : ∑ i ∈ s, p i ≤ 1) (hh : 1-v ≤ ∑ i ∈ s, p i)
    (ht : ∀ i ∈ s, q i ≤ exp (-x)*p i) :
    1-v-exp (-x) ≤ (∑ i ∈ s, p i)-∑ i ∈ s, q i := by
  have h := sum_le_sum ht
  rw [← mul_sum] at h
  have h2 := mul_le_mul_of_nonneg_left hm (Real.exp_pos (-x)).le
  linarith


theorem oneArmMissed (d h a : ℝ) (hd : 531/100 ≤ d) (he : 731/100 ≤ h)
    (ha : 2*(1-√(1-d/8)) ≤ a) : 407/50 ≤ h+a := by
  have hh := armThreshold d a (58/100) (by norm_num) (by linarith) ha
  linarith

theorem secondArmNeeded (d h a : ℝ) (hd : 69/100 ≤ d) (he : 269/100 ≤ h)
    (ha : 2*(1-√(1-d/8)) ≤ a) : 277/100 ≤ h+a := by
  have hh := armThreshold d a (96/100) (by norm_num) (by linarith) ha
  linarith

theorem lastStepError (m p q : ℝ) (hm : 6 ≤ m) (hp : p ≤ 385/100)
    (he : p+q = 2*m) : 815/100 ≤ q := by linarith

theorem messageExponents (b : ℝ) (hb : 37151/100000 < b) :
    3-277/100*b < 198/100 ∧ 3-385/100*b < 157/100 ∧
      3-517/100*b < 108/100 := by
  constructor
  · linarith
  constructor <;> linarith

theorem smallCos (x : ℝ) (hx : 0 ≤ x) (hl : x ≤ 1) :
    1-x^2/2 ≤ Real.cos x := by
  have h := Real.sin_bound (x := x/2) (by rw [abs_of_nonneg (by linarith)]; linarith)
  rw [abs_of_nonneg (by linarith : 0 ≤ x/2), abs_le] at h
  have hx3 : 0 ≤ x^3 := by positivity
  have hx5 : x^5 ≤ x^3 := by nlinarith [mul_nonneg hx3 (show 0 ≤ 1-x^2 by nlinarith)]
  have hhi : Real.sin (x/2) ≤ x/2 := by linarith
  have hlo : 0 ≤ Real.sin (x/2) :=
    Real.sin_nonneg_of_nonneg_of_le_pi (by linarith) (by linarith [Real.two_le_pi])
  have hsq := pow_le_pow_left₀ hlo hhi 2
  rw [Real.sin_sq_eq_half_sub, show 2*(x/2) = x by ring] at hsq
  linarith

theorem trialSine : (606:ℝ)/1000-(606/1000)^3/6 ≤ Real.sin (606/1000) := by
  have h := Real.sin_bound (x := 303/1000) (by norm_num)
  rw [abs_le, abs_of_nonneg (by norm_num : (0:ℝ) ≤ 303/1000)] at h
  have hcos := smallCos (303/1000) (by norm_num) (by norm_num)
  rw [show (606:ℝ)/1000 = 2*(303/1000) by norm_num, Real.sin_two_mul]
  nlinarith [mul_le_mul
      (show (2983:ℝ)/10000 ≤ Real.sin (303/1000) by linarith)
      hcos (by norm_num) (by linarith)]

theorem halfTrialWilson (s : Finset ι) (v : ι → ℝ)
    (hs : ∑ i ∈ s, (v i)^2 = 499124) (hv : ∀ i ∈ s, 0 ≤ v i ∧ v i ≤ 1000) :
    1-Real.sin (606/1000) + ∑ i ∈ s, (1-Real.cos (v i/1000))
      ≤ 170163209/250000000 := by
  have h : ∑ i ∈ s, (1-Real.cos (v i/1000)) ≤
      ∑ i ∈ s, (v i)^2/2000000 := by
    apply sum_le_sum
    intro i hi
    rcases hv i hi with ⟨h0,h1⟩
    linarith [smallCos (v i/1000) (by linarith) (by linarith)]
  simp_rw [div_eq_mul_inv] at h
  rw [← sum_mul, hs] at h
  apply halfTrial (Real.sin (606/1000)) _ trialSine
  simp_rw [div_eq_mul_inv]
  linarith

theorem overlapList (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 ≤ q i) :
    (∑ i ∈ s, min (p i) (q i))^2 ≤ s.card*∑ i ∈ s, p i*q i := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) (fun i => min (p i) (q i))
  simp only [one_mul, one_pow, sum_const, nsmul_eq_mul, mul_one] at h
  apply h.trans
  apply mul_le_mul_of_nonneg_left _ (by positivity)
  apply sum_le_sum
  intro i hi
  rw [pow_two]
  exact mul_le_mul (min_le_left _ _) (min_le_right _ _)
    (le_min (hp i hi) (hq i hi)) (hp i hi)

end Trial

section Ranking
variable {ι κ : Type*}

theorem strictLeader (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (f : ι → κ → ℝ) (q : ℝ) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hn : ∑ i ∈ s, p i = 1) (hs : ∀ i ∈ s, ∑ j ∈ t, f i j ≤ 1)
    (he : ∀ j ∈ t, ∑ i ∈ s, p i*f i j = q) : t.card*q ≤ 1 := by
  calc
    _ = ∑ _j ∈ t, q := by simp
    _ = ∑ j ∈ t, ∑ i ∈ s, p i*f i j := (sum_congr rfl he).symm
    _ = ∑ i ∈ s, p i*(∑ j ∈ t, f i j) := by
      rw [sum_comm]
      exact sum_congr rfl (fun i _ => (mul_sum _ _ _).symm)
    _ ≤ ∑ i ∈ s, p i*1 := sum_le_sum
      (fun i hi => mul_le_mul_of_nonneg_left (hs i hi) (hp i hi))
    _ = 1 := by simpa using hn

theorem localSeeds (p l r x y : ℝ) (hl : l ≠ 0) (hr : r ≠ 0)
    (hx : x ≠ 0) (hy : y ≠ 0) :
    (p*x*y)/(l*x*(r*y)) = p/(l*r) := by field_simp

theorem chooseSeeds (s : Finset ι) (w : ι → ℝ) (h : s.Nonempty)
    (bound : ℝ) (hs : ∑ i ∈ s, w i ≤ s.card*bound) :
    ∃ i ∈ s, w i ≤ bound := by
  by_contra hbad
  have hn : ∀ i ∈ s, bound < w i :=
    fun i hi => lt_of_not_ge (fun hi' => hbad ⟨i,hi,hi'⟩)
  have ht : ∑ _i ∈ s, bound < ∑ i ∈ s, w i :=
    sum_lt_sum_of_nonempty h hn
  have ht' : s.card*bound < ∑ i ∈ s, w i := by simpa using ht
  exact (not_lt_of_ge hs) ht'

theorem rankCost (r x e : ℝ) (hx : 0 < x) (h1 : x ≤ r)
    (h2 : r ≤ 2*x) (he : e ≤ 1/x^2) (he0 : 0 ≤ e) :
    1/(r+1)+r*(e+2/x^2) ≤ 7/x := by
  have ha : 1/(r+1) ≤ 1/x :=
    one_div_le_one_div_of_le hx (by linarith)
  have hb : r*(e+2/x^2) ≤ 2*x*(1/x^2+2/x^2) :=
    mul_le_mul h2 (by linarith) (by positivity) (by linarith)
  have hc : 2*x*(1/x^2+2/x^2) = 6/x := by field_simp; ring
  rw [hc] at hb
  have hf := add_le_add ha hb
  rw [← add_div, show (1:ℝ)+6 = 7 by norm_num] at hf
  exact hf

theorem compressedComparison (v j a b c d : ℝ)
    (hv : v ≤ a+c+11*d) (ha : a ≤ b) (hb : b ≤ j+2*d) :
    v ≤ j+c+13*d := by linarith

theorem compressedTriple (u f g z j d v c : ℝ)
    (hu : u ≤ f+g+z+j+9*v) (hf : f ≤ d+c+13*v)
    (hg : g ≤ d+c+13*v) (hz : z ≤ d+c+13*v) :
    u ≤ 3*d+j+3*c+48*v := by linarith

end Ranking

end Braces219

#print axioms Braces219.twoSlabs
#print axioms Braces219.exposedCap
#print axioms Braces219.oneSlab
#print axioms Braces219.deficit
#print axioms Braces219.oppositeDeficit
#print axioms Braces219.maximizerCost
#print axioms Braces219.exchangeEnergy
#print axioms Braces219.deletion
#print axioms Braces219.deletedMass
#print axioms Braces219.posteriorClamp
#print axioms Braces219.momentSeparation
#print axioms Braces219.weightedSwap
#print axioms Braces219.sequentialDistance
#print axioms Braces219.pairSquares
#print axioms Braces219.fourSquares
#print axioms Braces219.quaternionScalar
#print axioms Braces219.chordFour
#print axioms Braces219.fourMean
#print axioms Braces219.armBound
#print axioms Braces219.armThreshold
#print axioms Braces219.twoArmThreshold
#print axioms Braces219.markedStar
#print axioms Braces219.missedStar
#print axioms Braces219.oneArmError
#print axioms Braces219.noArmError
#print axioms Braces219.longerUnmarked
#print axioms Braces219.fourUnmarked
#print axioms Braces219.clusterExponent
#print axioms Braces219.clusterSize
#print axioms Braces219.symRatio
#print axioms Braces219.liftCancel
#print axioms Braces219.moveCondition
#print axioms Braces219.labelCost
#print axioms Braces219.finiteSurprise
#print axioms Braces219.privateChannels
#print axioms Braces219.chainSplit
#print axioms Braces219.projectFour
#print axioms Braces219.likelihoodChange
#print axioms Braces219.totalScore
#print axioms Braces219.threeScores
#print axioms Braces219.capIdentity
#print axioms Braces219.countTemplate
#print axioms Braces219.halfTrial
#print axioms Braces219.trialCost
#print axioms Braces219.minSlope
#print axioms Braces219.maxSlope
#print axioms Braces219.fairMixture
#print axioms Braces219.oneGuess
#print axioms Braces219.productGuess
#print axioms Braces219.listGuess
#print axioms Braces219.goodHalf
#print axioms Braces219.budgetOfList
#print axioms Braces219.upperOfList
#print axioms Braces219.conditionalFee
#print axioms Braces219.separation
#print axioms Braces219.oneArmMissed
#print axioms Braces219.secondArmNeeded
#print axioms Braces219.lastStepError
#print axioms Braces219.messageExponents
#print axioms Braces219.smallCos
#print axioms Braces219.trialSine
#print axioms Braces219.halfTrialWilson
#print axioms Braces219.overlapList
#print axioms Braces219.strictLeader
#print axioms Braces219.localSeeds
#print axioms Braces219.chooseSeeds
#print axioms Braces219.rankCost
#print axioms Braces219.compressedComparison
#print axioms Braces219.compressedTriple
