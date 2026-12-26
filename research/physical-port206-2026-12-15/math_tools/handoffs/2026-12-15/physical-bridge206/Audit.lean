import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite arithmetic for DP. Analytic and probabilistic inputs remain in the text. -/
noncomputable section
namespace Bridge206
open Finset
variable {ι : Type*}

section Smoothing

theorem mixedChoice (x y u v : ℝ) (hx : 0 ≤ x) (hx' : x ≤ 1)
    (hy : 0 ≤ y) (hy' : y ≤ 1) (hu : u ≤ 1) (hv : v ≤ 1) :
    1-x*y ≤ (1-x*u)+(1-v*y) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hx') (sub_nonneg.mpr hy')]

theorem prodRange (s : Finset ι) (x : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ x i ∧ x i ≤ 1) :
    0 ≤ ∏ i ∈ s, x i ∧ (∏ i ∈ s, x i) ≤ 1 :=
  ⟨prod_nonneg (fun i hi => (h i hi).1),
   prod_le_one (fun i hi => (h i hi).1) (fun i hi => (h i hi).2)⟩

theorem prodLoss (s : Finset ι) (x : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ x i ∧ x i ≤ 1) :
    (∏ i ∈ s, x i) * (∑ i ∈ s, (1-x i)) ≤ 1-(∏ i ∈ s, x i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert a t ha ih =>
    have ht := fun i (hi : i ∈ t) => h i (mem_insert_of_mem hi)
    obtain ⟨h0,h1⟩ := h a (mem_insert_self a t)
    obtain ⟨p0,p1⟩ := prodRange t x ht
    have hp : x a * (∏ i ∈ t, x i) ≤ 1 := by
      nlinarith [mul_le_mul_of_nonneg_left p1 h0]
    rw [prod_insert ha, sum_insert ha]
    nlinarith [mul_le_mul_of_nonneg_left (ih ht) h0,
      mul_nonneg (sub_nonneg.mpr hp) (sub_nonneg.mpr h1)]

theorem jointSmooth (s : Finset ι) (x : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ x i ∧ x i ≤ 1) :
    (∏ i ∈ s, x i)^2 * (∑ i ∈ s, (1-x i)) ≤ 1-(∏ i ∈ s, x i) := by
  obtain ⟨h0,h1⟩ := prodRange s x h
  nlinarith [mul_le_mul_of_nonneg_left (prodLoss s x h) h0,
    mul_nonneg (sub_nonneg.mpr h1) (sub_nonneg.mpr h1)]

theorem smoothErr (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1) :
    (1-x)^2 ≤ 1-x ∧ 1-x ≤ 1-x^2 := by constructor <;> nlinarith

theorem squareTriangle (x y : ℝ) : (x+y)^2 ≤ 2*x^2+2*y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem convexRead (v d e s h D : ℝ) (hp : 0 < h) (hd : 0 < D)
    (h₁ : v ≤ 2*d) (h₂ : d*h ≤ D*e) (h₃ : e ≤ s) :
    v ≤ 2*(D/h)*s := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right h₁ hp.le,
    mul_le_mul_of_nonneg_left h₃ hd.le]

end Smoothing

section Doubled

theorem residual (x m : ℝ) : (x-m)^2 + (x+m)^2 = 2*(x^2+m^2) := by ring

theorem bridgeDefect (z : ℝ) : (1-z)-z*(1-z)=(1-z)^2 := by ring

theorem geometric (z : ℝ) (n : ℕ) :
    (1-z)*(∑ i ∈ range n, z^i) = 1-z^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, pow_succ]
    linear_combination ih

theorem geoLower (z : ℝ) (n : ℕ) (hp : 0 ≤ z) (hu : z ≤ 1) :
    (n:ℝ)*z^n ≤ ∑ i ∈ range n, z^i := by
  calc
    _ = ∑ _i ∈ range n, z^n := by simp
    _ ≤ _ := by
      apply sum_le_sum
      intro i hi
      exact pow_le_pow_of_le_one hp hu (Nat.le_of_lt (mem_range.mp hi))

theorem polyFloor (z t : ℝ) (n : ℕ) (hp : 0 ≤ z) (hu : z ≤ 1)
    (ht : 0 ≤ t) (h : 1 ≤ t*n) :
    1 ≤ (1-z+t)*(∑ i ∈ range n, z^i) := by
  nlinarith [geometric z n, mul_le_mul_of_nonneg_left (geoLower z n hp hu) ht,
    mul_le_mul_of_nonneg_right h (pow_nonneg hp n)]

theorem polyCeil (z : ℝ) (n : ℕ) (hp : 0 ≤ z) :
    (1-z)*(∑ i ∈ range n, z^i) ≤ 1 := by
  rw [geometric]
  exact sub_le_self _ (pow_nonneg hp n)

theorem traceCut (x y : ℝ) (k : ℕ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h : x^2*(1+x)^(2*k) ≤ y^2*(1+y)^(2*k)) : x ≤ y := by
  by_contra! h'
  have ht : y^2 < x^2 := by nlinarith
  have he : (1+y)^(2*k) ≤ (1+x)^(2*k) :=
    pow_le_pow_left₀ (by positivity) (by linarith) _
  exact (not_lt_of_ge h) (mul_lt_mul_of_lt_of_le_of_nonneg_of_pos ht he
    (sq_nonneg y) (by positivity))

theorem defectCost (l a b c t m : ℝ) (hc : 0 ≤ c) (ht : 0 ≤ t)
    (hm : m ≤ 1) (hb : b ≤ l) (h : a-b ≤ c*(b+t*m)) :
    l+a ≤ (2+c)*l+c*t := by
  nlinarith [mul_le_mul_of_nonneg_left hb hc,
    mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hm ht) hc]

theorem doubleStep (r g c e f : ℝ) (hr : 0 < r)
    (h : f ≤ (2+c)*e+c*(g*r)) :
    f/(2*r)+g ≤ (1+c/2)*(e/r+g) := by
  field_simp
  linarith

theorem allScales (n : ℕ) (a g : ℕ → ℝ)
    (hg : ∀ i, 0 ≤ g i) (ha : ∀ i, a (i+1) ≤ g i * a i) :
    a n ≤ (∏ i ∈ range n, g i) * a 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [prod_range_succ]
    exact (ha n).trans (by
      rw [mul_comm (∏ i ∈ range n, g i), mul_assoc]
      exact mul_le_mul_of_nonneg_left ih (hg n))

theorem minDirection (a b x y w : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hx : x ≤ w) (hy : y ≤ w) (v : ℝ) (h₁ : v ≤ a*x) (h₂ : v ≤ b*y) :
    (1/min a b)*v ≤ w := by
  rcases le_total a b with h|h
  · rw [min_eq_left h, one_div, inv_mul_le_iff₀ ha]
    exact h₁.trans (mul_le_mul_of_nonneg_left hx ha.le)
  · rw [min_eq_right h, one_div, inv_mul_le_iff₀ hb]
    exact h₂.trans (mul_le_mul_of_nonneg_left hy hb.le)

end Doubled

section Posterior

theorem weightedPair (s : Finset ι) (p z : ι → ℝ) (a b u : ℝ)
    (h : (∑ i ∈ s, p i*z i) = u*(∑ i ∈ s, p i)) :
    (∑ i ∈ s, p i*(z i*((a-b)^2/2))) =
      (∑ i ∈ s, p i)*(u*((a-b)^2/2)) := by
  simp_rw [← mul_assoc]
  rw [← Finset.sum_mul, h]
  ring

theorem splitTail (z w t : ℝ) (ht : 0 < t) (hz : 0 ≤ z)
    (hw : 0 ≤ w) (hW : w ≤ 2) :
    w ≤ z*w/t + (if z ≤ t then 2 else 0) := by
  split
  · linarith [div_nonneg (mul_nonneg hz hw) ht.le]
  · rename_i h
    rw [add_zero, le_div_iff₀ ht]
    nlinarith

theorem pairRate (T g h e C q : ℝ) (ht : 0 < h) (hq : 0 < q)
    (hc : e ≤ 2*C*T*h) (he : T = q*g) :
    2*e/(q*h) ≤ 4*C*g := by
  rw [he] at hc
  rw [div_le_iff₀ (by positivity : 0 < q*h)]
  linarith

theorem tailThreshold (e D r g c a : ℝ) (ha : 0 < a) (hg : 0 < g)
    (h : 8*c*D*r ≤ e*a) :
    2*c*(r*D*g/(a*g)) ≤ e/4 := by
  field_simp
  nlinarith

theorem positiveTail (d e r c B p : ℝ)
    (h : d ≤ e+r+4*c*Real.sqrt (B*p))
    (he : e ≤ d/4) (hr : r ≤ d/4) (hd : 0 ≤ d)
    (hc : 0 < c) (hb : 0 < B) (hp : 0 ≤ p) :
    d^2/(64*B*c^2) ≤ p := by
  have hx : d ≤ 8*c*Real.sqrt (B*p) := by linarith
  have hy : d^2 ≤ (8*c*Real.sqrt (B*p))^2 := by nlinarith
  rw [mul_pow, Real.sq_sqrt (mul_nonneg hb.le hp)] at hy
  rw [div_le_iff₀ (by positivity : 0 < 64*B*c^2)]
  nlinarith

theorem conditionalMarkov (p z t R : ℝ) (hr : 0 < R)
    (hp : p/R ≤ z) (hz : z ≤ t) : p ≤ t*R :=
  (div_le_iff₀ hr).mp (hp.trans hz)

theorem repeatCut (z : ℝ) (n : ℕ) (hp : 0 ≤ z) (hu : z ≤ 1) :
    1 ≤ n*z+(1-z)^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    have hq : (1-z)^n ≤ 1 := pow_le_one₀ (by linarith) (by linarith)
    rw [pow_succ, Nat.cast_succ]
    nlinarith

theorem repeatBound (z w : ℝ) (n : ℕ) (hp : 0 ≤ z) (hu : z ≤ 1)
    (hw : 0 ≤ w) (hW : w ≤ 2) :
    w ≤ n*(z*w)+2*(1-z)^n := by
  nlinarith [mul_le_mul_of_nonneg_right (repeatCut z n hp hu) hw,
    mul_le_mul_of_nonneg_right hW (pow_nonneg (sub_nonneg.mpr hu) n)]

theorem prefixFloor (r g m d v a b : ℝ) (hr : 0 < r)
    (hp : 0 < g) (hm : 0 < m) (hd : 0 < d)
    (h : a*r^2 ≤ d*v) (h' : v/r ≤ b*(m*g)) :
    a*r/(m*d*g) ≤ b := by
  rw [div_le_iff₀ hr] at h'
  rw [div_le_iff₀ (by positivity : 0 < m*d*g)]
  apply (mul_le_mul_iff_left₀ hr).mp
  nlinarith [mul_le_mul_of_nonneg_left h' hd.le]

end Posterior

section Switching

theorem weightedSquare (s : Finset ι) (x y : ι → ℝ) (h : ∑ i ∈ s, x i^2 ≤ 1) :
    (∑ i ∈ s, x i*y i)^2 ≤ ∑ i ∈ s, y i^2 := by
  have h' := mul_le_mul_of_nonneg_right h (sum_nonneg
    (fun i (_ : i ∈ s) => sq_nonneg (y i)))
  exact (Finset.sum_mul_sq_le_sq_mul_sq s x y).trans (by simpa using h')

theorem jointDefect (p q : ℝ) :
    (1-p^2)+p^2*(1-q^2)=1-(p*q)^2 := by ring

theorem markovSquare (w x y : ℝ) :
    x^2+y^2-((1+w)/2*x^2+(1+w)/2*y^2+(1-w)*x*y) = (1-w)/2*(x-y)^2 := by
  ring

theorem gapWeights (x y a b : ℝ) (ha : 1/2 ≤ a) (hb : 0 ≤ b) (hb' : b ≤ 1) :
    x^2+y^2 ≤ 8*(a*x-b*y)^2+9*y^2 := by
  have hx : x^2 ≤ 4*(a*x)^2 := by
    nlinarith [mul_le_mul_of_nonneg_right (show 1 ≤ 4*a^2 by nlinarith) (sq_nonneg x)]
  have hy : (b*y)^2 ≤ y^2 := by
    nlinarith [mul_le_mul_of_nonneg_right (show b^2 ≤ 1 by nlinarith) (sq_nonneg y)]
  nlinarith [sq_nonneg (a*x-2*b*y)]

theorem gapCost (t a b u v : ℝ) (ht : 0 ≤ t)
    (ha : t/2 ≤ a) (hb : t/4 ≤ b)
    (hw : ℝ) (h : hw ≤ 8*u^2+9*v^2) :
    t/36*hw ≤ a*v^2+b*u^2 := by
  nlinarith [mul_le_mul_of_nonneg_left h ht,
    mul_le_mul_of_nonneg_right ha (sq_nonneg v),
    mul_le_mul_of_nonneg_right hb (sq_nonneg u),
    mul_nonneg ht (sq_nonneg v), mul_nonneg ht (sq_nonneg u)]

theorem ringCov (p q : ℝ) (hq : 0 ≤ q)
    (h : p*q < 1) :
    (1+p*q)/(1-p*q)-(p+q)/(1-p*q) ≤ 1-p := by
  rw [← sub_div, div_le_iff₀ (by linarith : 0 < 1-p*q)]
  nlinarith [mul_nonneg (sq_nonneg (1-p)) hq]

theorem conditionalVariance (a b : ℝ) (h : 0 < a+b)
    (hu : a+b ≤ 4) : 1/2 ≤ 2/(a+b) := by
  rw [le_div_iff₀ h]
  linarith

theorem crossSlot (a b : ℝ) : 4*a*b ≤ (a+b)^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem slotBound (t a b c : ℝ) (ht : 0 ≤ t)
    (h : 4*c^2 ≤ (a+b)^2) (hp : 0 ≤ a+b) :
    t*c ≤ t*(a+b)/2 := by
  have h' : 2*c ≤ a+b := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left h' ht]

theorem sumPin (s : Finset ι) (u : ι → ℝ) (g a : ℝ)
    (h : ∀ i ∈ s, g*u i^2 ≤ a) :
    g*(∑ i ∈ s, u i^2) ≤ s.card*a := by
  rw [Finset.mul_sum]
  simpa using (Finset.sum_le_sum h)

theorem gapPin (T d g a b : ℝ) (ht : 0 < T) (hd : 0 < d)
    (hg : 0 < g) (h : a ≤ 6/(T*d*g)*(b/d)) :
    8*T*g/3*a ≤ (4/d)^2*b := by
  field_simp at h ⊢
  linarith

theorem plateauHeat (N d T g : ℝ)
    (ht : 0 < T) (h : N*d=4) :
    N^2*d*g/(1/(T*d))=16*T*g := by
  field_simp
  linear_combination g*(N*d+4)*h

theorem heatFloor (s a t : ℝ) (hs : 0 < s) (ha : 0 < a)
    (ht : a ≤ t) :
    s*a/(1+s*a) ≤ s*t/(1+s*t) := by
  have hp : 0 < t := by linarith
  field_simp
  nlinarith

theorem heatCeil (e a t b v : ℝ) (hb : 0 ≤ b)
    (h : v ≤ 2*e+2*b*a) (ha : a ≤ 16*t) (g : ℝ) (he : e ≤ 2*g) :
    v ≤ 4*g+32*b*t := by
  nlinarith [mul_le_mul_of_nonneg_left ha hb]

theorem leading (f : ℝ) (h : 0 ≤ f) (h' : f ≤ 1) :
    2*(1-f) ≤ 2*(1-f^2) := by nlinarith

theorem bridgeCorr (p q b : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hp' : p ≤ 1) (hq' : q ≤ 1) (hb : b ≤ 1) :
    (1-p)*(1-q) ≤ (1-p*b)*(1-q*b) := by
  have hu : 1-p ≤ 1-p*b := by nlinarith
  have hv : 1-q ≤ 1-q*b := by nlinarith
  exact mul_le_mul hu hv (by linarith) (by linarith)

theorem kernelRepeat (p : ℝ) (h : p < 1) : 1/(1-p)-1 = p/(1-p) := by
  have hn : 0 < 1-p := by linarith
  field_simp
  ring

theorem minorDensity (z a b u d : ℝ) (ha : 0 ≤ a) (hd : 0 < d)
    (h : d*z ≤ b) (h' : b ≤ u) :
    a*z ≤ a*(u/d) :=
  mul_le_mul_of_nonneg_left ((le_div_iff₀ hd).mpr (by nlinarith)) ha

theorem posteriorSmall (p a t C r d : ℝ) (hd : 0 < d)
    (hc : 0 ≤ C) (h : d*a ≤ t) (h' : p ≤ C*a + r) :
    p ≤ C*t/d + r := by
  have hu : C*a ≤ C*t/d := by
    rw [le_div_iff₀ hd]
    nlinarith [mul_le_mul_of_nonneg_left h hc]
  linarith

end Switching

section Observation

theorem binaryNoise (p : ℝ) (hp : p=0 ∨ p=1) :
    let q := 1/4 + p/2
    (1-q)*(-1/2) + q*(3/2) = p ∧
      (1-q)*(-1/2-p)^2 + q*(3/2-p)^2 = 3/4 := by
  rcases hp with h|h <;> rw [h] <;> norm_num

theorem sampleVariance (h m : ℝ) (hm : 0 < m) :
    (2*h/m)^2*m*(3/4) = 3*h^2/m := by
  field_simp
  ring

theorem flicker (h d m t b : ℝ) (hd : 0 < d) (hm : 0 < m) (hb : 0 < b) :
    (2*h/m)*(2*h/d)*(2*t*d/b) = 8*t*h^2/(m*b) := by
  field_simp
  ring

theorem trigger (t a b g h : ℝ) (ht : 0 < t) (hb : b ≤ g*h/t) :
    2*(g*h+t*a) ≤ 4*g*h+2*t*|a-b| := by
  rw [le_div_iff₀ ht] at hb
  nlinarith [mul_le_mul_of_nonneg_left (le_abs_self (a-b)) ht.le]

theorem twoSides (d g e t h p q r : ℝ) (hd : 0 ≤ d) (hh : 0 < h)
    (he : 4*t*e ≤ g*h) (hp : p ≤ 4*g*h+2*t*e)
    (hq : q ≤ 4*g*h+2*t*e) (hr : r ≤ d*((p+q)/h+g)) :
    r ≤ 10*d*g := by
  have hc : (p+q)/h ≤ 9*g := by rw [div_le_iff₀ hh]; linarith
  nlinarith [mul_le_mul_of_nonneg_left hc hd]

theorem lowScore (d e g z p : ℝ) (hd : 0 < d) (he : 0 < e) (hg : 0 < g)
    (hz : z ≤ 10*d*g) (hp : e ≤ z/(20*d*g/e)+2*p) :
    e/4 ≤ p := by
  have hw : z/(20*d*g/e) ≤ e/2 := by
    field_simp
    nlinarith
  linarith

end Observation

section WallExchange

theorem stripRatio (a b u v x y r s : ℝ) :
    (a*u*x)*(b*v*y)*(r*s) = (a*v*r)*(b*u*s)*(x*y) := by
  ring

theorem twoStrips (a b x : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hu : a ≤ x) (hv : b ≤ x) : a*b ≤ x^2 := by
  nlinarith [mul_le_mul hu hv hb (ha.trans hu)]

theorem weightedExchange (x b t a y z R : ℝ) (hr : 0 ≤ R)
    (hx : t*b ≤ x) (hy : y ≤ a*b) (hz : x ≤ R*y+z) :
    (t-a*R)*b ≤ z := by
  nlinarith [mul_le_mul_of_nonneg_left hy hr]

theorem positiveExchange (p q a b z : ℝ) (h : p ≤ q+b)
    (hb : 0 ≤ b) (hz : 0 ≤ z) (ha : a*b ≤ z) :
    max a 0 * max (p-q) 0 ≤ z := by
  rcases le_total a 0 with h₁|h₁
  · rw [max_eq_right h₁, zero_mul]
    exact hz
  rw [max_eq_left h₁]
  have he : max (p-q) 0 ≤ b := max_le (by linarith) hb
  exact (mul_le_mul_of_nonneg_left he h₁).trans ha

theorem eitherStrip (q p t z : ℝ) (ht : 0 ≤ t)
    (h : (t/2)*(p-q) ≤ z) :
    p/2 ≤ q ∨ t*p/4 ≤ z := by
  rcases le_total (p/2) q with e|e
  · exact Or.inl e
  exact Or.inr (by nlinarith [mul_le_mul_of_nonneg_left e ht])

end WallExchange

#print axioms mixedChoice
#print axioms prodRange
#print axioms prodLoss
#print axioms jointSmooth
#print axioms smoothErr
#print axioms squareTriangle
#print axioms convexRead
#print axioms residual
#print axioms bridgeDefect
#print axioms geometric
#print axioms geoLower
#print axioms polyFloor
#print axioms polyCeil
#print axioms traceCut
#print axioms defectCost
#print axioms doubleStep
#print axioms allScales
#print axioms minDirection
#print axioms weightedPair
#print axioms splitTail
#print axioms pairRate
#print axioms tailThreshold
#print axioms positiveTail
#print axioms conditionalMarkov
#print axioms repeatCut
#print axioms repeatBound
#print axioms prefixFloor
#print axioms weightedSquare
#print axioms jointDefect
#print axioms markovSquare
#print axioms gapWeights
#print axioms gapCost
#print axioms ringCov
#print axioms conditionalVariance
#print axioms crossSlot
#print axioms slotBound
#print axioms sumPin
#print axioms gapPin
#print axioms plateauHeat
#print axioms heatFloor
#print axioms heatCeil
#print axioms leading
#print axioms bridgeCorr
#print axioms kernelRepeat
#print axioms minorDensity
#print axioms posteriorSmall
#print axioms binaryNoise
#print axioms sampleVariance
#print axioms flicker
#print axioms trigger
#print axioms twoSides
#print axioms lowScore
#print axioms stripRatio
#print axioms twoStrips
#print axioms weightedExchange
#print axioms positiveExchange
#print axioms eitherStrip

end Bridge206
