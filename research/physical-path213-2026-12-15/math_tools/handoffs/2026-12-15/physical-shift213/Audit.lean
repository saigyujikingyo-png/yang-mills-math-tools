import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Scalar and finite-sum audit of the open-strip estimates. -/
noncomputable section
namespace Shift213
open Finset

theorem besselStep (r j k b : ℝ) (hr : 0 ≤ r) (hj : 1 ≤ j)
    (hk : k ≤ 6*b) (hb : 0 ≤ b) (hi : r ≤ 1)
    (h : (2*j+1)*r ≤ 2*k*(1-r)) : r ≤ 4*b/(1+4*b) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith

theorem boundedGamma (b : ℝ) (hb : 0 ≤ b) :
    0 ≤ 4*b/(1+4*b) ∧ 4*b/(1+4*b) < 1 := by
  constructor
  · positivity
  · rw [div_lt_iff₀ (by positivity)]
    linarith

theorem scalarProduct {ι : Type} (s : Finset ι) (c : ι → ℝ)
    (g : ℝ) (hc : ∀ i ∈ s, 0 ≤ c i) (hg : ∀ i ∈ s, c i ≤ g) :
    ∏ i ∈ s, c i ≤ g^s.card := by
  have h := prod_le_prod hc hg
  simpa using h

theorem geometricRemainder (x : ℝ) (hx : x ≠ 1) :
    (1+x)/(1-x)^3 - 1 = x*(4-3*x+x^2)/(1-x)^3 := by
  have hn : 1-x ≠ 0 := sub_ne_zero.mpr (Ne.symm hx)
  field_simp
  ring

theorem sumSquareTail (x d : ℝ) (hx : x ≠ 1) :
    d^2 + x*((d+1)^2 + (-2*(d+1)^2+2*(d+1)+1)*x+d^2*x^2)/(1-x)^3 =
    (d^2+(-2*d^2+2*d+1)*x+(d-1)^2*x^2)/(1-x)^3 := by
  have hn : 1-x ≠ 0 := sub_ne_zero.mpr (Ne.symm hx)
  field_simp
  ring

theorem mixingLayer (x : ℝ) (h0 : 0 ≤ x) (h1 : x ≤ 1/2) :
    (1+x)/(1-x)^3 - 1 ≤ 32*x := by
  rw [geometricRemainder _ (by linarith)]
  have h : 1/8 ≤ (1-x)^3 := by
    have e := pow_le_pow_left₀ (show (0:ℝ) ≤ 1/2 by norm_num)
      (show 1/2 ≤ 1-x by linarith) 3
    linarith
  rw [div_le_iff₀ (by linarith)]
  nlinarith [mul_le_mul_of_nonneg_left h h0,
    mul_nonneg (sq_nonneg x) (show 0 ≤ 3-x by linarith)]

theorem heatDiagonal {ι : Type} (s : Finset ι) (a b : ι → ℝ) (c : ℝ)
    (h : ∀ i ∈ s, b i ≤ c*a i) :
    (∑ i ∈ s, b i) - (∑ i ∈ s, a i) ≤ (c-1)*(∑ i ∈ s, a i) := by
  have t := sum_le_sum h
  rw [← mul_sum] at t
  linarith

theorem pairAM (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hxy : x*y=z^2) : 2*z ≤ x+y := by nlinarith [sq_nonneg (x-y)]

theorem swapAverage {ι : Type} [Fintype ι] (flip : Equiv.Perm ι)
    (q l : ι → ℝ) (hq : ∀ i, 0 ≤ q i) (hl : ∀ i, 0 ≤ l i)
    (he : ∀ i, l i*l (flip i)=1) :
    (∑ i, Real.sqrt (q i*q (flip i))) ≤ ∑ i, q i*l i := by
  have e : ∀ i, 2*Real.sqrt (q i*q (flip i)) ≤ q i*l i+q (flip i)*l (flip i) := by
    intro i
    apply pairAM _ _ _ (mul_nonneg (hq i) (hl i)) (mul_nonneg (hq _) (hl _))
    rw [Real.sq_sqrt (mul_nonneg (hq i) (hq _))]
    calc
      _ = q i*q (flip i)*(l i*l (flip i)) := by ring
      _ = _ := by rw [he, mul_one]
  have u := sum_le_sum (s:=univ) (fun i _ => e i)
  have t : (∑ i, q (flip i)*l (flip i)) = ∑ i, q i*l i :=
    Equiv.sum_comp flip (fun i => q i*l i)
  rw [← mul_sum, sum_add_distrib, t] at u
  linarith

theorem exchangeFactor (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (x*y + 1/(x*y) + y/x + x/y)/2 = (x+1/x)*(y+1/y)/2 := by
  field_simp
  ring

theorem acceptFactor (x y : ℝ) (hy : 0 < y) :
    min (x*y) (y/x) + min (1/(x*y)) (x/y) =
      min x (1/x)*(y+1/y) := by
  rw [mul_add, min_mul_of_nonneg _ _ hy.le,
    min_mul_of_nonneg _ _ (by positivity : 0 ≤ 1/y)]
  rw [show 1/x*y=y/x by ring, show 1/x*(1/y)=1/(x*y) by ring,
      show x*(1/y)=x/y by ring, min_comm (x/y)]


theorem centerAtZero {ι : Type} (s : Finset ι) (w b : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hb : ∀ i ∈ s, b i ≤ 1) :
    ∑ i ∈ s, w i*b i ≤ ∑ i ∈ s, w i := by
  apply sum_le_sum
  intro i hi
  simpa using mul_le_mul_of_nonneg_left (hb i hi) (hw i hi)

theorem laplaceGap (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    2-x/y-y/x ≤ 0 := by
  field_simp
  nlinarith [sq_nonneg (x-y)]

theorem window (b m r c u t : ℝ) (hm : 0 ≤ b)
    (h : 2*m-2*t*c ≤ 2*b*r) (hr : r ≤ u) :
    m ≤ b*u+t*c := by nlinarith

theorem logChoice (m c r : ℝ) (hm : 0 < m) (hc : m ≤ c)
    (h : ∀ b : ℝ, 0 < b → m ≤ b*r+Real.exp (-b)*c) :
    m/(2*Real.log (2*c/m)) ≤ r := by
  have ht : 1 < 2*c/m := by
    rw [lt_div_iff₀ hm]
    linarith
  have hu := Real.log_pos ht
  have e := h _ hu
  rw [Real.exp_neg, Real.exp_log (by linarith : 0 < 2*c/m)] at e
  have f : (2*c/m)⁻¹*c=m/2 := by
    have cp : 0 < c := by linarith
    field_simp
  rw [f] at e
  rw [div_le_iff₀ (by positivity)]
  linarith

theorem sharpExample (n d b h k : ℝ) (h1 : 0 < n) (h2 : 0 ≤ d)
    (h3 : 0 ≤ h) (e : b=d+h) (h4 : k ≤ 3/n) :
    d+h*k ≤ d+3*b/n := by
  rw [e]
  have g := mul_le_mul_of_nonneg_left h4 h3
  rw [show h*(3/n)=3*h/n by ring] at g
  linarith [div_nonneg (show 0 ≤ 3*d by positivity) h1.le,
    show 3*(d+h)/n=3*d/n+3*h/n by ring]


theorem csBlock {ι : Type} (s : Finset ι) (a b t : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (h : ∀ i ∈ s, (t i)^2 ≤ a i*b i) :
    (∑ i ∈ s, t i)^2 ≤ (∑ i ∈ s, a i)*(∑ i ∈ s, b i) :=
  sum_sq_le_sum_mul_sum_of_sq_le_mul s ha hb h

theorem mirrorMean {ι : Type} (s : Finset ι) (w a : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (one : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i*a i)^2 ≤ ∑ i ∈ s, w i*(a i)^2 := by
  have h := csBlock s w (fun i => w i*(a i)^2) (fun i => w i*a i)
    hw (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)) (fun _ _ => le_of_eq (by ring))
  simpa only [one, one_mul] using h

theorem twoTrialNorm (a b : ℝ) (ha : a ≤ 1) (hb : b ≤ 1)
    (ha' : 0 ≤ a) (hb' : 0 ≤ b) : a*b ≤ 1 :=
  (mul_le_mul ha hb hb' (le_trans ha' ha)).trans (le_of_eq (one_mul 1))

theorem jointTrialNorm {ι κ : Type} (s : Finset ι) (t : Finset κ)
    (a : ι → ℝ) (b : κ → ℝ)
    (ha : ∑ i ∈ s, (a i)^2 ≤ 1) (hb : ∑ j ∈ t, (b j)^2 ≤ 1) :
    ∑ i ∈ s, ∑ j ∈ t, (a i*b j)^2 ≤ 1 := by
  simp only [mul_pow, ← mul_sum, ← sum_mul]
  exact twoTrialNorm _ _ ha hb (sum_nonneg fun _ _ => sq_nonneg _)
    (sum_nonneg fun _ _ => sq_nonneg _)

theorem trialBound {ι : Type} (s : Finset ι) (a b : ι → ℝ)
    (ha : ∑ i ∈ s, (a i)^2 ≤ 1) (hb : ∑ i ∈ s, (b i)^2 = 1) :
    (∑ i ∈ s, a i*b i)^2 ≤ 1 := by
  have h := sum_mul_sq_le_sq_mul_sq s a b
  rw [hb, mul_one] at h
  exact h.trans ha

theorem supportSum {ι : Type} (s : Finset ι) (b : ι → ℝ) :
    (∑ i ∈ s, (b i)^2)^2 ≤ (s.card:ℝ)*∑ i ∈ s, (b i)^4 := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) (fun i => (b i)^2)
  simpa [← pow_mul] using h

theorem fourPower (a b c d e : ℝ) (ha : 0 ≤ a) (hab : a ≤ b)
    (hbc : b^2 ≤ c*d) (hde : d^2 ≤ e) : a^4 ≤ c^2*e := by
  have h := (pow_le_pow_left₀ ha hab 2).trans hbc
  have t := pow_le_pow_left₀ (sq_nonneg _) h 2
  rw [mul_pow, ← pow_mul] at t
  exact t.trans (mul_le_mul_of_nonneg_left hde (sq_nonneg _))

theorem finiteRankFourth {ι : Type} (s : Finset ι) (a b : ι → ℝ) :
    (∑ i ∈ s, a i*b i)^4 ≤ (∑ i ∈ s, (a i)^2)^2*
                           ((s.card:ℝ)*∑ i ∈ s, (b i)^4) := by
  have h := sum_mul_sq_le_sq_mul_sq s a b
  have t := pow_le_pow_left₀ (sq_nonneg _) h 2
  rw [mul_pow, ← pow_mul] at t
  exact t.trans (mul_le_mul_of_nonneg_left (supportSum s b) (sq_nonneg _))

theorem initialDensity (p q v f a : ℝ)
    (h : p ≤ q) (hv : 0 ≤ v) (hf : 0 ≤ f) (ha : 0 ≤ a) :
    p*v*f*a ≤ q*v*f*a :=
  mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_right h hv) hf) ha

theorem trialEnvelope {ι : Type} (s : Finset ι) (w f c u v : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (one : ∑ i ∈ s, w i = 1)
    (hf : ∀ i ∈ s, 0 ≤ f i) (hc : ∀ i ∈ s, 0 ≤ c i)
    (hu : ∀ i ∈ s, 0 ≤ u i)
    (h1 : ∀ i ∈ s, (v i)^2 ≤ c i*u i)
    (h2 : ∀ i ∈ s, (u i)^2 ≤ w i*f i)
    (h J d B : ℝ) (h3 : h^2 ≤ ∑ i ∈ s, v i)
    (h4 : (∑ i ∈ s, c i) ≤ J*d) (h5 : (∑ i ∈ s, f i) ≤ B) :
    h^8 ≤ (J*d)^2*B := by
  have a := csBlock s c u v hc hu h1
  have b := csBlock s w f u hw hf h2
  rw [one, one_mul] at b
  have t := fourPower _ _ _ _ _ (sq_nonneg h) h3 a (b.trans h5)
  rw [← pow_mul] at t
  exact t.trans (mul_le_mul_of_nonneg_right
    (pow_le_pow_left₀ (sum_nonneg hc) h4 2) (le_trans (sum_nonneg hf) h5))

theorem marginalFourth {ι κ : Type} (xs : Finset ι) (ys : Finset κ)
    (f g : ι → κ → ℝ) (a b : ι → ℝ)
    (ha : ∀ i ∈ xs, 0 ≤ a i) (hb : ∀ i ∈ xs, 0 ≤ b i)
    (hf : ∀ i ∈ xs, ∑ j ∈ ys, (f i j)^2 = (a i)^2)
    (hg : ∀ i ∈ xs, ∑ j ∈ ys, (g i j)^2 = (b i)^2) :
    ∑ i ∈ xs, ∑ j ∈ ys, f i j*g i j ≤ ∑ i ∈ xs, a i*b i := by
  apply sum_le_sum
  intro i hi
  have h := sum_mul_sq_le_sq_mul_sq ys (f i) (g i)
  rw [hf i hi, hg i hi, ← mul_pow] at h
  nlinarith [mul_nonneg (ha i hi) (hb i hi)]

theorem productLower (h J d m B : ℝ) (hJ : 0 < J) (hd : 0 < d)
    (h0 : h^8 ≤ (J*d)^2*B) (h1 : B ≤ m) :
    h^8/(J*d)^2 ≤ m := by
  rw [div_le_iff₀ (by positivity)]
  exact (h0.trans (mul_le_mul_of_nonneg_left h1 (sq_nonneg _))).trans
    (le_of_eq (mul_comm _ _))

theorem rankVisible (h J d m z t : ℝ) (hJ : 0 < J) (hd : 0 < d)
    (h0 : h^8 ≤ (J*d)^2*m) (h1 : m ≤ z+t) :
    h^8/(J*d)^2-t ≤ z := by
  linarith [productLower _ _ _ _ _ hJ hd h0 h1]

theorem longComparison (h a x s : ℝ)
    (hh : h^8 ≤ a^2*x) (hs : x^2 ≤ s) : h^16 ≤ a^4*s := by
  have t := pow_le_pow_left₀ (by positivity) hh 2
  rw [mul_pow, ← pow_mul, ← pow_mul] at t
  change h^16 ≤ a^4*x^2 at t
  exact t.trans (mul_le_mul_of_nonneg_left hs (by positivity))

theorem firstCluster (p c z : ℝ) (hp : 0 < p)
    (h : z^2 ≤ p*c) : (z/p)^2 ≤ c/p := by
  rw [div_pow]
  field_simp
  linarith

theorem markedChance (x y z d : ℝ) (hx : x=y+z)
    (hy : y ≤ d) (hz : z ≤ d) : x ≤ 2*d := by linarith

theorem averageMarker {ι : Type} (s : Finset ι) (p f g : ι → ℝ)
    (b : ℝ) (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, f i ≤ b*g i) :
    ∑ i ∈ s, p i*f i ≤ b*∑ i ∈ s, p i*g i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  linarith [mul_le_mul_of_nonneg_left (h i hi) (hp i hi)]


theorem zEnvelope (cost u v x f : ℝ)
    (h : x^4 ≤ cost^2*f) (hf : f ≤ 2*(u+v)) :
    x^4 ≤ 2*cost^2*(u+v) := by
  nlinarith [mul_le_mul_of_nonneg_left hf (sq_nonneg cost)]

theorem highRestriction (x y z w k d : ℝ)
    (he : x=y-z+w) (hz : z ≤ k) (hw : -d ≤ w) : y-k-d ≤ x := by
  linarith

theorem lowEither (x y z t m n k d : ℝ)
    (he : x=y-z+m) (hf : x=y-t+n)
    (hz : min z t ≤ k) (hm : -d ≤ m) (hn : -d ≤ n) : y-k-d ≤ x := by
  rcases min_le_iff.mp hz with h | h <;> linarith

theorem untouchedChain (x y z u v : ℝ) (he : x=y+z+u)
    (hz : z ≤ v) (hu : u ≤ v) : x ≤ y+2*v := by linarith

theorem markError {ι : Type} (s : Finset ι) (w g h : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hh : ∀ i ∈ s, (h i)^2=h i)
    (hg : ∑ i ∈ s, w i*(g i)^2 ≤ 1) :
    (∑ i ∈ s, w i*h i*g i)^2 ≤ ∑ i ∈ s, w i*h i := by
  have hy : ∀ i ∈ s, 0 ≤ w i*h i := fun i hi =>
    mul_nonneg (hw i hi) (by nlinarith [hh i hi, sq_nonneg (h i)])
  have k := csBlock s (fun i => w i*h i) (fun i => w i*(g i)^2)
    (fun i => w i*h i*g i) hy (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))
    (fun i hi => le_of_eq (by rw [mul_pow, mul_pow, hh i hi]; ring))
  exact k.trans (by simpa using mul_le_mul_of_nonneg_left hg (sum_nonneg hy))

theorem sectorInertia (u v : ℝ) :
    (u+v)*(u-v)=u^2-v^2 := by ring

theorem crossIdentity (a b c d u v : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hu : 0 < u) (hv : 0 < v) :
    c*d/(a*b) * (u*v)/( (u/a)*(v/b)) = c*d := by
  field_simp

theorem clippedBound (x : ℝ) (h : |x| ≤ 1) : x^2 ≤ |x| := by
  rw [← sq_abs]
  nlinarith [abs_nonneg x]

theorem twoPointFace (a b c d t : ℝ) :
    (a+t)^2 + (b-t)^2 + 2*(a+t)*(b-t) + c*(a+t)+d*(b-t) =
     (a+b)^2 + c*a + d*b + (c-d)*t := by ring

theorem traceInertia {ι : Type} (s : Finset ι) (u : ι → ℝ)
    (h : 1 ≤ ∑ i ∈ s, u i) :
    1 ≤ (s.card:ℝ)*∑ i ∈ s, (u i)^2 := by
  have a := sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) u
  simp only [one_mul, one_pow, sum_const, nsmul_eq_mul, mul_one] at a
  nlinarith

theorem clippedSquares {ι : Type} (s : Finset ι) (w : ι → ℝ) (K : ι → ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hk : ∀ i ∈ s, ∀ j ∈ s, |K i j| ≤ 1) :
    ∑ i ∈ s, ∑ j ∈ s, w i*w j*(K i j)^2 ≤
    ∑ i ∈ s, ∑ j ∈ s, w i*w j*min 1 |K i j| := by
  refine sum_le_sum (fun i hi => sum_le_sum (fun j hj => ?_))
  rw [min_eq_right (hk i hi j hj)]
  exact mul_le_mul_of_nonneg_left (clippedBound _ (hk i hi j hj))
    (mul_nonneg (hw i hi) (hw j hj))

theorem supportPositive (d x y : ℝ) (hd : 0 < d)
    (hx : 1 ≤ d*x) (hy : x ≤ y) : 1/d ≤ y := by
  rw [div_le_iff₀ hd]
  nlinarith

theorem empiricalPairs (n x : ℝ) (hn : 0 < n) :
    (n+n*(n-1)*x)/n^2=1/n+(1-1/n)*x := by
  field_simp

theorem clippedSlice (l g k u : ℝ) (hl : 0 ≤ l) (hg : g ≤ k)
    : l*g/u^2 ≤ k/u^2*l := by
  rw [div_mul_eq_mul_div]
  exact div_le_div_of_nonneg_right (by nlinarith) (sq_nonneg _)

theorem exchangeTrial (l g a b u : ℝ)
    (hl : 0 ≤ l) (hg : 0 ≤ g) (hu : 0 < u) (ha : u ≤ a) (hb : u ≤ b) :
    l*g/(a*b) ≤ l*g/u^2 := by
  apply div_le_div_of_nonneg_left (mul_nonneg hl hg) (by positivity)
  nlinarith [mul_le_mul ha hb hu.le (hu.le.trans ha)]

theorem clipTail (x y k : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h : k < x*y) : k < x^2 ∧ (x*y)^2 ≤ x^4 ∨ k < y^2 ∧ (x*y)^2 ≤ y^4 := by
  rcases le_total x y with hxy | hxy
  · right
    have t : x*y ≤ y^2 := by nlinarith
    constructor
    · linarith
    · simpa [← pow_mul] using pow_le_pow_left₀ (mul_nonneg hx hy) t 2
  · left
    have t : x*y ≤ x^2 := by nlinarith
    constructor
    · linarith
    · simpa [← pow_mul] using pow_le_pow_left₀ (mul_nonneg hx hy) t 2

theorem returnPairing {ι : Type} [Fintype ι] (flip : Equiv.Perm ι)
    (f g : ι → ℝ) (K Z : ℝ) (hZ : ∑ i, (g i)^2 = Z)
    (hf : ∑ i, (f i)^2 ≤ Z*K) (hp : 0 < Z) :
    ((∑ i, f i*g (flip i))/Z)^2 ≤ K := by
  have h := sum_mul_sq_le_sq_mul_sq univ f (fun i => g (flip i))
  have hg : (∑ i, (g (flip i))^2) = Z := (Equiv.sum_comp flip (fun i => (g i)^2)).trans hZ
  rw [hg] at h
  rw [div_pow, div_le_iff₀ (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right hf hp.le]

theorem spectrumHead (h k c : ℝ) (h0 : 0 ≤ h) (k0 : 0 ≤ k)
    (he : h*k=c^2) : 2*c ≤ h+k := by nlinarith [sq_nonneg (h-k)]

theorem exchangeSquares (x y : ℝ) :
    x*y ≤ (x^2+y^2)/2 := by nlinarith [sq_nonneg (x-y)]

theorem realTail {ι : Type} (s : Finset ι) (w : ι → ι → ℝ) :
    ∑ i ∈ s, ∑ j ∈ s, w i j*w j i ≤ ∑ i ∈ s, ∑ j ∈ s, (w i j)^2 := by
  have h := sum_le_sum (s:=s) (fun i _ => sum_le_sum (s:=s)
    (fun j _ => exchangeSquares (w i j) (w j i)))
  simp only [← sum_div, sum_add_distrib] at h
  rw [sum_comm (f:=fun i j => (w j i)^2)] at h
  linarith

theorem schurLocal (x y : ℝ) :
    2*x*y ≤ x^2+y^2 := by nlinarith [sq_nonneg (x-y)]

theorem rowContraction {ι : Type} (s : Finset ι) (K : ι → ι → ℝ)
    (w f : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i)
    (hk : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ K i j)
    (symm : ∀ i ∈ s, ∀ j ∈ s, K i j = K j i) :
    ∑ i ∈ s, ∑ j ∈ s, w i*w j*K i j*f i*f j ≤
    ∑ i ∈ s, w i*(f i)^2*(∑ j ∈ s, K i j*w j) := by
  have t : ∀ i ∈ s, ∀ j ∈ s, w i*w j*K i j*f i*f j ≤
      (w i*(f i)^2*(K i j*w j)+w j*(f j)^2*(K j i*w i))/2 := by
    intro i hi j hj
    rw [← symm i hi j hj]
    have hp := mul_nonneg (mul_nonneg (hw i hi) (hw j hj)) (hk i hi j hj)
    linarith [mul_le_mul_of_nonneg_left (schurLocal (f i) (f j)) hp]
  have h := sum_le_sum (s:=s) (fun i hi => sum_le_sum (t i hi))
  simp only [← sum_div, sum_add_distrib] at h
  rw [sum_comm (f:=fun i j => w j*(f j)^2*(K j i*w i))] at h
  simp only [← mul_sum] at h
  linarith


theorem compressedTrace {ι : Type} (s : Finset ι) (r t w : ι → ℝ)
    (d : ℝ)
    (h : ∑ i ∈ s, w i/r i ≤ d+∑ i ∈ s, w i*t i/r i) :
    ∑ i ∈ s, w i*(1-t i)/r i ≤ d := by
  have e : (∑ i ∈ s, w i*(1-t i)/r i) =
      (∑ i ∈ s, w i/r i) - ∑ i ∈ s, w i*t i/r i := by
    rw [← sum_sub_distrib]
    apply sum_congr rfl
    intro i hi
    ring
  rw [e]
  linarith

theorem spectralWitness {ι : Type} (s : Finset ι) (r t w : ι → ℝ)
    (d : ℝ) (hw : ∀ i ∈ s, 0 ≤ w i) (hr : ∀ i ∈ s, 0 < r i)
    (h : ∑ i ∈ s, w i*max (1-t i) 0/r i ≤ d) :
    (∑ i ∈ s, w i*Real.sqrt (max (1-t i) 0))^2 ≤
       d*∑ i ∈ s, w i*r i := by
  have hn : ∀ i ∈ s, 0 ≤ w i*r i := fun i hi => mul_nonneg (hw i hi) (hr i hi).le
  refine (csBlock s (fun i => w i*max (1-t i) 0/r i)
    (fun i => w i*r i) (fun i => w i*Real.sqrt (max (1-t i) 0))
    ?_ hn ?_).trans (mul_le_mul_of_nonneg_right h (sum_nonneg hn))
  · intro i hi
    exact div_nonneg (mul_nonneg (hw i hi) (le_max_right _ _)) (hr _ hi).le
  · intro i hi
    apply le_of_eq
    rw [mul_pow, Real.sq_sqrt (le_max_right _ _)]
    field_simp [(hr i hi).ne']

theorem spectralShift (g m z d : ℝ) (h : g^2 ≤ d*m)
    (h1 : m^2 ≤ z) : g^4 ≤ d^2*z := by
  have t := pow_le_pow_left₀ (sq_nonneg _) h 2
  rw [mul_pow, ← pow_mul] at t
  exact t.trans (mul_le_mul_of_nonneg_left h1 (sq_nonneg _))

theorem thresholdWitness {ι : Type} (s : Finset ι) (w t : ι → ℝ)
    (eta : ℝ) (he : 0 < eta) (hw : ∀ i ∈ s, 0 ≤ w i)
    (one : ∑ i ∈ s, w i=1) (ht : ∀ i ∈ s, t i ≤ 1-eta) :
    eta ≤ (∑ i ∈ s, w i*Real.sqrt (max (1-t i) 0))^2 := by
  have a : Real.sqrt eta ≤ ∑ i ∈ s, w i*Real.sqrt (max (1-t i) 0) := by
    calc
      _ = ∑ i ∈ s, w i*Real.sqrt eta := by rw [← sum_mul, one, one_mul]
      _ ≤ _ := by
        apply sum_le_sum
        intro i hi
        exact mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt
          (le_max_of_le_left (by linarith [ht i hi]))) (hw _ hi)
  have h := pow_le_pow_left₀ (Real.sqrt_nonneg _) a 2
  rwa [Real.sq_sqrt he.le] at h

theorem rectangleRatio (a b c d x y u v : ℝ)
    (hc : c ≠ 0) (hd : d ≠ 0) (hx : x ≠ 0)
    (hy : y ≠ 0) (hu : u ≠ 0) (hv : v ≠ 0) :
    ((x*u*a)*(y*v*b))/((x*v*c)*(y*u*d)) = a*b/(c*d) := by
  field_simp

theorem rankFactor (a b u v x y : ℝ) :
    (a*b)*(u*v)*(x*y) = (a*u*x)*(b*v*y) := by ring

theorem twoGapHeat (c z a h : ℝ) (hc : 0 ≤ c) (hh : h ≤ c*(z*a)) :
    h*c ≤ c^2*z*a := by
  nlinarith [mul_le_mul_of_nonneg_right hh hc]

theorem quaternionDot (p q x y : ℝ) :
    (p*x)*(q*y) + (p*1)*(q*0) + (p*0)*(q*1) = p*q*(x*y) := by ring

theorem leadingMoment : (2:ℝ)*(2/(4*4))=1/4 := by norm_num

theorem arcRatio (t x y : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1) :
    |t*x-t*y| ≤ |x-y| := by
  rw [← mul_sub, abs_mul, abs_of_nonneg ht]
  nlinarith [abs_nonneg (x-y)]

theorem strictArc (t x : ℝ) (ht : t < 1) (hx : 0 < x) : t*x < x := by
  nlinarith

theorem testError (x y a : ℝ) (ha : 0 ≤ a) (hb : a ≤ 1) :
    min x y ≤ (1-a)*x+a*y := by
  rcases le_total x y with h | h
  · rw [min_eq_left h]
    nlinarith
  · rw [min_eq_right h]
    nlinarith

theorem orderLower {ι : Type} [Fintype ι] (flip : Equiv.Perm ι)
    (p a : ι → ℝ) (ha : ∀ i, 0 ≤ a i) (hs : ∀ i, a (flip i)=1-a i) :
    (∑ i, min (p i) (p (flip i))) ≤ 2*∑ i, (1-a i)*p i := by
  have t := sum_le_sum (s:=univ) (fun i _ =>
    testError (p i) (p (flip i)) (a i) (ha i) (by linarith [ha (flip i), hs i]))
  rw [sum_add_distrib] at t
  have e : (∑ i, a i*p (flip i)) = ∑ i, (1-a i)*p i := by
    rw [← Equiv.sum_comp flip (fun i => (1-a i)*p i)]
    simp [hs]
  rw [e] at t
  linarith

theorem fixedHalf {ι : Type} [Fintype ι] (flip : Equiv.Perm ι)
    (f a : ι → ℝ) (he : ∀ i, f (flip i) = f i)
    (hs : ∀ i, a (flip i)=1-a i) :
    2*(∑ i, a i*f i) = ∑ i, f i := by
  have e := Equiv.sum_comp flip (fun i => a i*f i)
  simp only [hs, he, sub_mul, one_mul, sum_sub_distrib] at e
  linarith

theorem swapGap (v u t f e : ℝ) (hk : f^2 ≤ 4*u*(t-u))
    (he : e ≤ v) : e+(t-Real.sqrt (t^2-f^2))/2 ≤ v+u := by
  have g : (t-2*u)^2 ≤ t^2-f^2 := by nlinarith
  have h := Real.sqrt_le_sqrt g
  rw [Real.sqrt_sq_eq_abs] at h
  linarith [le_abs_self (t-2*u)]

theorem swapGuess (a b r m e : ℝ)
    (h : r ≤ a+b) (ha : a ≤ e) (hb : b^2 ≤ m*e) :
    r ≤ e+Real.sqrt (m*e) := by
  have t := Real.sqrt_le_sqrt hb
  rw [Real.sqrt_sq_eq_abs] at t
  linarith [le_abs_self b]

theorem conditionalMeanSq {ι : Type} (s : Finset ι)
    (w r : ι → ℝ) (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, w i*r i)^2/(∑ i ∈ s, w i) ≤
      ∑ i ∈ s, w i*(r i)^2 := by
  have h := csBlock s w (fun i => w i*(r i)^2) (fun i => w i*r i)
    hw (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)) (fun _ _ => le_of_eq (by ring))
  rcases (sum_nonneg hw).eq_or_lt with z | z
  · rw [← z, div_zero]
    exact sum_nonneg fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)
  · rw [div_le_iff₀ z]
    linarith

theorem cubicYoung (x u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (he : x^3 ≤ u*v^2) : 3*x ≤ u+2*v := by
  by_contra! h
  have s : 0 < x := by linarith
  have d : u*v^2 ≤ (3*x-2*v)*v^2 := mul_le_mul_of_nonneg_right
    (show u ≤ 3*x-2*v by linarith) (sq_nonneg v)
  have t : x^3 ≤ (3*x-2*v)*v^2 := he.trans d
  have eq : x = v := by
    by_contra hne
    have g := mul_pos (sq_pos_of_ne_zero (sub_ne_zero.mpr hne))
      (show 0 < x+2*v by linarith)
    nlinarith
  subst v
  nlinarith [mul_pos (show 0 < x-u by linarith) (sq_pos_of_pos s)]

theorem finiteTwoThirds {ι : Type} (s : Finset ι) (x u v : ι → ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hu : ∀ i ∈ s, 0 ≤ u i) (hv : ∀ i ∈ s, 0 ≤ v i)
    (h : ∀ i ∈ s, (x i)^3 ≤ u i*(v i)^2)
    (hs : 0 < ∑ i ∈ s, v i) :
    (∑ i ∈ s, x i)^3 ≤ (∑ i ∈ s, u i)*(∑ i ∈ s, v i)^2 := by
  let X := ∑ i ∈ s, x i
  let V := ∑ i ∈ s, v i
  have hx' : 0 ≤ X := sum_nonneg hx
  have hv' : 0 < V := hs
  have e : ∀ i ∈ s, 3*(x i*X^2) ≤ u i*V^2+2*(v i*(X^3/V)) := by
    intro i hi
    have q := hu i hi
    have r := hv i hi
    apply cubicYoung _ _ _ (by positivity) (by positivity)
    have y := mul_le_mul_of_nonneg_right (h i hi) (show 0 ≤ X^6 by positivity)
    field_simp
    linarith
  have t := sum_le_sum e
  simp only [← mul_sum, sum_add_distrib, ← sum_mul] at t
  change 3*(X*X^2) ≤ (∑ i ∈ s, u i)*V^2 + 2*(V*(X^3/V)) at t
  rw [mul_div_cancel₀ _ hv'.ne'] at t
  change X^3 ≤ (∑ i ∈ s, u i)*V^2
  linarith

theorem scoreMean {ι : Type} (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∑ i ∈ s, q i = 1) :
    ∑ i ∈ s, p i*(q i/p i) = 1 := by
  calc
    _ = ∑ i ∈ s, q i := by
      apply sum_congr rfl
      intro i hi
      field_simp [(hp i hi).ne']
    _ = _ := hq

theorem crossedLow (u v b q : ℝ) (hu : u ≤ b) :
    v ≤ b+q ∨ q < v-u := by rcases le_or_gt v (b+q) with h | h <;> [left; right] <;> linarith

theorem capSplit (joint w a c e₀ e₁ w₀ w₁ a₀ a₁ c₀ c₁ : ℝ) :
    joint+w-a-c = (e₀+w₀-a₀-c₀)+(e₁+w₁-a₁-c₁)+
      (joint-e₀-e₁)+(w-w₀-w₁)-(a-a₀-a₁)-(c-c₀-c₁) := by ring

theorem capTails (x y z e w a c v : ℝ)
    (h : x=y+z+e+w-a-c) (he : e ≤ v) (hw : w ≤ v)
    (ha : -v ≤ a) (hc : -v ≤ c) : x-y-z ≤ 4*v := by linarith

theorem twoPosteriors (k l u v : ℝ) (hk : 0 < k) (hu : 0 < u) (hv : 0 < v) :
    k/u*(l/k) = (v/u)*(l/v) := by field_simp

theorem commonPart (r p q : ℝ) (hr : 0 ≤ r) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    min 1 r * min p q ≤ min p (r*q) := by
  apply le_min
  · simpa using mul_le_mul (min_le_left 1 r) (min_le_left p q) (le_min hp hq) zero_le_one
  · exact mul_le_mul (min_le_right 1 r) (min_le_right p q) (le_min hp hq) hr

theorem commonUpper (x y p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    min (x*p) (y*q) ≤ max x y*min p q := by
  rcases le_total p q with h | h
  · rw [min_eq_left h]
    exact (min_le_left _ _).trans (mul_le_mul_of_nonneg_right (le_max_left _ _) hp)
  · rw [min_eq_right h]
    exact (min_le_right _ _).trans (mul_le_mul_of_nonneg_right (le_max_right _ _) hq)

theorem commonAffinity {ι : Type} (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 ≤ q i) :
    (∑ i ∈ s, Real.sqrt (p i*q i))^2 ≤
      (∑ i ∈ s, min (p i) (q i))*∑ i ∈ s, max (p i) (q i) := by
  apply csBlock
  · exact fun i hi => le_min (hp i hi) (hq i hi)
  · exact fun i hi => le_max_of_le_left (hp i hi)
  · intro i hi
    rw [Real.sq_sqrt (mul_nonneg (hp i hi) (hq i hi))]
    rcases le_total (p i) (q i) with h | h
    · rw [min_eq_left h, max_eq_right h]
    · rw [min_eq_right h, max_eq_left h, mul_comm]

theorem gapQuadratic (r u f : ℝ) (he : r*f^2 ≤ u*(1+r-u)) :
    (1+r-Real.sqrt ((1+r)^2-4*r*f^2))/2 ≤ u := by
  have h : (1+r-2*u)^2 ≤ (1+r)^2-4*r*f^2 := by nlinarith
  have e := Real.sqrt_le_sqrt h
  rw [Real.sqrt_sq_eq_abs] at e
  linarith [le_abs_self (1+r-2*u)]

theorem gapMeanLow (r a b t : ℝ) (ht : 0 < t)
    (hr : r < t) (he : 2*t*a ≤ r) (h : a+b=1) : 1 ≤ 2*b := by
  by_contra! h1
  nlinarith

theorem gapRestriction (r a x t : ℝ)
    (ha : 0 ≤ a) (ht : t ≤ 1) (h : t ≤ r) (he : min 1 r*a ≤ x) :
    t*a ≤ x := (mul_le_mul_of_nonneg_right (le_min ht h) ha).trans he

theorem gapOpenBound {ι : Type} (s : Finset ι) (p q v : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 ≤ q i)
    (hv : ∀ i ∈ s, 0 ≤ v i) (hv' : ∀ i ∈ s, v i ≤ 1) :
    (∑ i ∈ s, v i*Real.sqrt (p i*q i))^2 ≤
       (∑ i ∈ s, v i)*(∑ i ∈ s, p i*q i) := by
  apply csBlock s v (fun i => p i*q i) _ hv (fun i hi => mul_nonneg (hp i hi) (hq i hi))
  intro i hi
  rw [mul_pow, Real.sq_sqrt (mul_nonneg (hp i hi) (hq i hi))]
  exact mul_le_mul_of_nonneg_right (show (v i)^2 ≤ v i by nlinarith [hv i hi, hv' i hi])
    (mul_nonneg (hp i hi) (hq i hi))

theorem gapRatio (p q r s : ℝ) (hp : p ≠ 0) (hr : r ≠ 0) (hs : s ≠ 0) :
    (q/s)/(p/r) = (q/p)/(s/r) := by field_simp

theorem reflectedSmall (p q f k : ℝ)
    (hp : 0 ≤ p) (hq : 0 ≤ q) (hf : 0 ≤ f) (hg : f ≤ 1) (hk : 0 < k) :
    p*f ≤ k*(q*f)+(if q < p/k then p else 0) := by
  split_ifs with h
  · nlinarith [mul_nonneg (mul_nonneg hk.le hq) hf]
  · have a : p ≤ q*k := (div_le_iff₀ hk).mp (le_of_not_gt h)
    nlinarith [mul_le_mul_of_nonneg_right a hf]

theorem centeredPrice (x y r : ℝ)
    (h : min 0 (r-1) ≤ x-y) (k : x-y ≤ max 0 (r-1)) :
    |x-y+(1-r)/2| ≤ |r-1|/2 := by
  rw [abs_le]
  rcases le_total (r-1) 0 with t | t
  · rw [abs_of_nonpos t]
    rw [min_eq_right t] at h
    rw [max_eq_left t] at k
    constructor <;> linarith
  · rw [abs_of_nonneg t]
    rw [min_eq_left t] at h
    rw [max_eq_right t] at k
    constructor <;> linarith

theorem commonPrice (x y r : ℝ) (hy : 0 ≤ y) :
    min 0 ((r-1)*y) ≤ min x (r*y)-min x y ∧
    min x (r*y)-min x y ≤ max 0 ((r-1)*y) := by
  rcases le_total r 1 with h | h
  · have k : r*y ≤ y := by nlinarith
    rw [min_eq_right (show (r-1)*y ≤ 0 by nlinarith),
        max_eq_left (show (r-1)*y ≤ 0 by nlinarith)]
    constructor
    · rcases le_total x (r*y) with t | t
      · rw [min_eq_left t, min_eq_left (t.trans k)]
        nlinarith
      · rw [min_eq_right t]
        nlinarith [min_le_right x y]
    · exact sub_nonpos.mpr (min_le_min le_rfl k)
  · have k : y ≤ r*y := by nlinarith
    rw [min_eq_left (show 0 ≤ (r-1)*y by nlinarith),
        max_eq_right (show 0 ≤ (r-1)*y by nlinarith)]
    constructor
    · exact sub_nonneg.mpr (min_le_min le_rfl k)
    · rcases le_total x y with t | t
      · rw [min_eq_left (t.trans k), min_eq_left t]
        nlinarith
      · rw [min_eq_right t]
        nlinarith [min_le_right x (r*y)]

theorem oddTraceCost (x a b e t : ℝ)
    (h : x ≤ a+e*(1+t)) (k : a^2 ≤ 4*b) :
    x/2 ≤ Real.sqrt b+e*(1+t)/2 := by
  have g := Real.sqrt_le_sqrt (show (a/2)^2 ≤ b by linarith)
  rw [Real.sqrt_sq_eq_abs] at g
  linarith [le_abs_self (a/2)]

theorem balancedTail (x y : ℝ) (hx : x ≤ 1) (hy : y ≤ 1) :
    1-x*y ≤ (1-x)+(1-y) := by nlinarith

theorem balancedSqrt (t x : ℝ) (ht : 0 ≤ t) (hx : 0 ≤ x) (hb : x ≤ 1) :
    x-Real.sqrt (t*x^2) ≤ Real.sqrt (max (1-t) 0) := by
  rw [Real.sqrt_mul ht, Real.sqrt_sq hx]
  rcases le_total t 1 with h | h
  · have aux : 1 ≤ Real.sqrt t + Real.sqrt (1-t) := by
      have h1 := Real.sq_sqrt ht
      have h2 := Real.sq_sqrt (sub_nonneg.mpr h)
      have h3 := mul_nonneg (Real.sqrt_nonneg t) (Real.sqrt_nonneg (1-t))
      nlinarith [Real.sqrt_nonneg t, Real.sqrt_nonneg (1-t)]
    rw [max_eq_left (sub_nonneg.mpr h)]
    nlinarith [mul_le_mul_of_nonneg_right aux hx, Real.sqrt_nonneg (1-t)]
  · have a : 1 ≤ Real.sqrt t := by simpa using Real.sqrt_le_sqrt h
    nlinarith [Real.sqrt_nonneg (max (1-t) 0)]

theorem balancedThreshold (t x eta : ℝ) (he : eta < 1) (h : 1-eta ≤ t) :
    x^2 ≤ t*x^2/(1-eta) := by
  rw [le_div_iff₀ (by linarith)]
  nlinarith [mul_le_mul_of_nonneg_left h (sq_nonneg x)]

theorem balancedAverage (g u y t : ℝ)
    (h : g ≤ u+y) (ht : y^2 ≤ 2*t) :
    g-Real.sqrt (2*t) ≤ u := by
  have k := Real.sqrt_le_sqrt ht
  rw [Real.sqrt_sq_eq_abs] at k
  linarith [le_abs_self y]

theorem discreteAccept (x y b : ℝ) (hb : b ≤ 1) (h : b*y ≤ x) (h0 : 0 ≤ b) :
    b*min 1 y ≤ min 1 x := by
  rw [mul_min_of_nonneg _ _ h0, mul_one]
  exact min_le_min hb h

#print axioms besselStep
#print axioms boundedGamma
#print axioms scalarProduct
#print axioms geometricRemainder
#print axioms sumSquareTail
#print axioms mixingLayer
#print axioms heatDiagonal
#print axioms pairAM
#print axioms swapAverage
#print axioms exchangeFactor
#print axioms acceptFactor
#print axioms centerAtZero
#print axioms laplaceGap
#print axioms window
#print axioms logChoice
#print axioms sharpExample
#print axioms csBlock
#print axioms mirrorMean
#print axioms twoTrialNorm
#print axioms jointTrialNorm
#print axioms trialBound
#print axioms supportSum
#print axioms fourPower
#print axioms finiteRankFourth
#print axioms initialDensity
#print axioms trialEnvelope
#print axioms marginalFourth
#print axioms productLower
#print axioms rankVisible
#print axioms longComparison
#print axioms firstCluster
#print axioms markedChance
#print axioms averageMarker
#print axioms zEnvelope
#print axioms highRestriction
#print axioms lowEither
#print axioms untouchedChain
#print axioms markError
#print axioms sectorInertia
#print axioms crossIdentity
#print axioms clippedBound
#print axioms twoPointFace
#print axioms traceInertia
#print axioms clippedSquares
#print axioms supportPositive
#print axioms empiricalPairs
#print axioms clippedSlice
#print axioms exchangeTrial
#print axioms clipTail
#print axioms returnPairing
#print axioms spectrumHead
#print axioms exchangeSquares
#print axioms realTail
#print axioms schurLocal
#print axioms rowContraction
#print axioms compressedTrace
#print axioms spectralWitness
#print axioms spectralShift
#print axioms thresholdWitness
#print axioms rectangleRatio
#print axioms rankFactor
#print axioms twoGapHeat
#print axioms quaternionDot
#print axioms leadingMoment
#print axioms arcRatio
#print axioms strictArc
#print axioms testError
#print axioms orderLower
#print axioms fixedHalf
#print axioms swapGap
#print axioms swapGuess
#print axioms conditionalMeanSq
#print axioms cubicYoung
#print axioms finiteTwoThirds
#print axioms scoreMean
#print axioms crossedLow
#print axioms capSplit
#print axioms capTails
#print axioms twoPosteriors
#print axioms commonPart
#print axioms commonUpper
#print axioms commonAffinity
#print axioms gapQuadratic
#print axioms gapMeanLow
#print axioms gapRestriction
#print axioms gapOpenBound
#print axioms gapRatio
#print axioms reflectedSmall
#print axioms centeredPrice
#print axioms commonPrice
#print axioms oddTraceCost
#print axioms balancedTail
#print axioms balancedSqrt
#print axioms balancedThreshold
#print axioms balancedAverage
#print axioms discreteAccept

end Shift213
