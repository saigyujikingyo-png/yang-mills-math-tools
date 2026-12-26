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

/- Finite and scalar parts of NB only. No claims about domains or continuum limits. -/
noncomputable section
namespace Source206

open Finset

theorem wardCenter (x m d : ℝ) (h : m = 0) (hd : d = x) :
    x - m = d := by linarith

theorem rootWindow (s : Finset ℕ) (b l : ℕ → ℝ) (R z : ℝ)
    (hr : 0 ≤ R) (hl : ∀ i ∈ s, 0 < l i)
    (hw : ∀ i ∈ s, l i ≤ R)
    (hc : ∑ i ∈ s, (b i)^2 / l i ≤ z) :
    ∑ i ∈ s, (b i)^2 ≤ R*z := by
  calc
    _ ≤ ∑ i ∈ s, R * ((b i)^2/l i) := by
      refine sum_le_sum fun i hi => ?_
      rw [← mul_div_assoc, le_div_iff₀ (hl i hi)]
      nlinarith [mul_le_mul_of_nonneg_right (hw i hi) (sq_nonneg (b i))]
    _ ≤ R*z := by rw [← mul_sum]; exact mul_le_mul_of_nonneg_left hc hr

theorem spatialWard (x w d y z : ℝ) (h : x = w+d) (e : w = y+z) :
    x = y+d+z := by linarith

theorem resolventSplit (u l t : ℝ) (hl : 0 ≤ l) (ht : 0 < t) :
    u = l * (u/(l+t)) + t * (u/(l+t)) := by
  field_simp

theorem unitBudget (u l t : ℝ) (hl : 0 ≤ l) (ht : 0 < t) :
    u^2/(l+t) = l * (u/(l+t))^2 + (t*(u/(l+t)))^2/t := by
  field_simp

theorem scorePair (q p w r : ℝ) (hq : 0 ≤ q) (hp : 0 ≤ p)
    (hw : 0 ≤ w) (hr : 0 ≤ r)
    (h : q ≤ Real.sqrt (p*w) + Real.sqrt (q*r)) :
    q ≤ p+w+r := by
  have aux (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
      2*Real.sqrt (x*y) ≤ x+y := by
    rw [Real.sqrt_mul hx]
    nlinarith [sq_nonneg (Real.sqrt x - Real.sqrt y),
      Real.sq_sqrt hx, Real.sq_sqrt hy]
  linarith [aux p w hp hw, aux q r hq hr]

theorem prefixBudget (p b r k : ℕ → ℝ) (N : ℝ)
    (law : ∀ i, k i = p (i+1)+b i+N*r i) (h : ℕ) :
    p 0 + (∑ i ∈ range h, (k i-p i)) =
      p h + (∑ i ∈ range h, b i) + N * ∑ i ∈ range h, r i := by
  induction h with
  | zero => simp
  | succ h ih =>
    rw [sum_range_succ, sum_range_succ, sum_range_succ, law h]
    linarith

theorem splitSum (u a r : ℕ → ℝ) (h : ℕ) :
    (∑ i ∈ range h, a (i+1) * (u i-u (i+1)-r i)) +
      (∑ i ∈ range h, ((a i-a (i+1))*u i + a (i+1)*r i)) =
       a 0*u 0 - a h*u h := by
  induction h with
  | zero => simp
  | succ h ih =>
    rw [sum_range_succ, sum_range_succ]
    linarith

theorem weight (i h : ℝ) :
    (1-i/h) - (1-(i+1)/h) = 1/h := by ring

theorem weightCost (a t : ℝ) (ha : 0 ≤ a) (hh : a ≤ 1) (ht : a ≤ t) :
    a^2 ≤ t := by nlinarith

theorem groupedSquare (a x r t : ℝ) (ha : a^2 ≤ t) :
    (x+a*r)^2 ≤ 2*x^2+2*t*r^2 := by
  nlinarith [sq_nonneg (x-a*r), mul_le_mul_of_nonneg_right ha (sq_nonneg r)]

theorem currentSum (p q b r : ℕ → ℝ) (h : ℕ)
    (hs : ∀ i, q i ≤ p i+p (i+1)+b i+r i)
    (hp : 0 ≤ p h) (hb : ∀ i, 0 ≤ b i) :
    (∑ i ∈ range h, q i) ≤ p 0 + 2*(∑ i ∈ range h, (p (i+1)+b i)) +
           ∑ i ∈ range h, r i := by
  have aux := sum_le_sum (s := range h) (fun i _ => hs i)
  simp only [sum_add_distrib] at aux ⊢
  have diff : (∑ i ∈ range h, p (i+1)) - ∑ i ∈ range h, p i = p h -p 0 := by
    rw [← sum_sub_distrib]
    exact sum_range_sub p h
  have hn : 0 ≤ ∑ i ∈ range h, b i := sum_nonneg fun i _ => hb i
  linarith

theorem averagePrefix (g : ℕ → ℝ) (h : ℕ) :
    (∑ i ∈ range h, ∑ j ∈ range (i+1), g j) =
      ∑ j ∈ range h, ((h:ℝ)-j) * g j := by
  induction h with
  | zero => simp
  | succ h ih =>
    rw [sum_range_succ, ih, sum_range_succ, sum_range_succ, Nat.cast_succ]
    have k : (∑ j ∈ range h, ((h:ℝ)+1-j) * g j) =
        (∑ j ∈ range h, ((h:ℝ)-j) * g j) + ∑ j ∈ range h, g j := by
      rw [← sum_add_distrib]
      exact sum_congr rfl (fun i _ => by ring)
    rw [k]
    ring

theorem convertScale (v G N : ℝ) (hn : 0 < N) :
    2*N/(N/2)^2 * (v+(2*(N/2)+(N/2)/N)*G)+2*G =
      8/N*v+(10+4/N)*G := by
  field_simp
  ring

theorem absorb (x y : ℝ) :
    2*x*y ≤ x^2/2+2*y^2 := by nlinarith [sq_nonneg (x-2*y)]

theorem cutoff (a b x y : ℝ) (test : a ≤ b + 2*x*y) (hx : x^2 ≤ a) :
    a ≤ 2*b+4*y^2 := by linarith [absorb x y]

theorem inverseTail (b w l z : ℝ) (hb : b ≤ w) (hz : l ≤ z) :
    z*b ≤ l*b+(z-l)*w := by nlinarith [mul_nonneg (sub_nonneg.mpr hz) (sub_nonneg.mpr hb)]

theorem aggregate (x b w v G N : ℝ) (hn : 0 < N)
    (hr : N*b ≤ 8/N*v+(10+4/N)*G) (hw : w/N ≤ G/2+x) :
    N * (b + w/N^2) ≤ 8/N*v+(21/2+4/N)*G+x := by
  have e : N*(b+w/N^2) = N*b+w/N := by field_simp
  rw [e]
  linarith

theorem tiltSphere (m k t b : ℝ) (hk : 0 ≤ k) (ht : t ≤ b*m) (hb : 0 ≤ b)
    (law : 4*m = 1+k-t) :
    1/(4+b) ≤ m := by
  rw [div_le_iff₀ (by positivity : 0 < 4+b)]
  nlinarith

theorem spectralSign (l t : ℝ) (hl : 0 ≤ l) (ht : 0 < t) :
    1/(l+t)-l/(1+t) = (1-l)*(1+l+t)/((l+t)*(1+t)) := by
  field_simp
  ring

theorem lowWeight (l t : ℝ) (hl : 0 ≤ l) (hu : l ≤ 1) (ht : 0 < t) :
    0 ≤ 1/(l+t)-l/(1+t) := by
  rw [spectralSign l t hl ht]
  exact div_nonneg (mul_nonneg (sub_nonneg.mpr hu) (by positivity)) (by positivity)

theorem spectralBalance (k l h a p t : ℝ) (ht : 0 < t)
    (base : k = (p-a)/(1+t) + l-h) :
    k-p = l-h-(a+t*p)/(1+t) := by
  rw [base]
  field_simp
  ring

theorem transferStep (g k p e : ℝ) (he : 0 ≤ e)
    (hp : p ≤ g) (hk : k ≤ (1+e)*p) :
    g+k-p ≤ (1+e)*g := by nlinarith [mul_le_mul_of_nonneg_left hp he]

theorem graded (g e : ℕ → ℝ) (he : ∀ i, 0 ≤ e i)
    (hs : ∀ i, g (i+1) ≤ (1+e i)*g i) (h : ℕ) :
    g h ≤ (∏ i ∈ range h, (1+e i)) * g 0 := by
  induction h with
  | zero => simp
  | succ h ih =>
    rw [prod_range_succ]
    have r := mul_le_mul_of_nonneg_left ih (show 0 ≤ 1 +e h by linarith [he h])
    exact (hs h).trans (r.trans (by ring_nf; exact le_rfl))

theorem quotientCost (q d p : ℝ) (hd : 0 ≤ d) (hp : 0 ≤ p) :
    8*q+2*d ≤ 8*(p+q+d) := by linarith

theorem quotientSharper (x y : ℝ) :
    (2*x+y)^2 ≤ 5*(x^2+y^2) := by nlinarith [sq_nonneg (x-2*y)]

theorem narrowed (e r c u w : ℝ) (hc : 0 < c)
    (hl : e ≤ r+c*u) (hr : e ≤ r+c*w) :
    (e-r)/c ≤ min u w := by
  apply le_min <;> rw [div_le_iff₀ hc] <;> nlinarith

theorem logConvexStep (a b c : ℝ) (ha : 0 < a) (hb : 0 < b)
    (h : b^2 ≤ a*c) : b/a ≤ c/b := by
  rw [div_le_div_iff₀ ha hb]
  nlinarith

theorem powersBelow (x y : ℝ) (hx : 0 ≤ x) (hxy : x ≤ y) (m : ℕ) :
    x^m ≤ y^m := pow_le_pow_left₀ hx hxy m

theorem negativityGap : 1/2 < 1/Real.sqrt 3 := by
  rw [div_lt_div_iff₀ (by norm_num : (0:ℝ)<2) (by positivity : 0 < Real.sqrt 3)]
  nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 3 by norm_num)]

theorem projectionSquare (r : ℝ) (hr : r^2 = 3) :
    ((1+r/Real.sqrt 3)/2)^2 = (1+r/Real.sqrt 3)/2 := by
  have h : (r/Real.sqrt 3)^2 = 1 := by
    rw [div_pow, Real.sq_sqrt (show (0:ℝ) ≤ 3 by norm_num), hr]
    norm_num
  nlinarith

theorem centerEnergy (n k f : ℝ) (hf : 0 ≤ f) (h : n-f ≤ 4*k) :
    n/2 ≤ 2*(k+f) := by linarith

theorem centerRound (m b : ℝ) (hm : 0 ≤ m) (hb : m ≤ 1) (h : m^2+b = 1) :
    2-2*m ≤ 2*b := by nlinarith

theorem energyGap (d x y c : ℝ) (hx : x ≤ 1/2-3*d/4)
    (hy : y ≥ 1/2-d/4) (hc : c ≤ d/4) :
    y-x-c ≥ d/4 := by linarith

theorem traceRemainder (a b c d : ℝ) (ht : c ≤ a+b) (hs : b ≤ d) :
    c-d ≤ a := by linarith

theorem lowMass (q p b : ℝ) (hb : 0 < b) (hq : b ≤ q)
    (hi : (2/b)*(q-p) ≤ 1) :
    b/2 ≤ p := by
  rw [div_mul_eq_mul_div, div_le_iff₀ hb] at hi
  linarith

theorem resolventLower (q k t : ℝ) (ht : 0 ≤ t) (hq : 0 ≤ q)
    (h : q^2 ≤ k*(1+t*q)) :
    q^2/(1+t*q) ≤ k := by
  exact (div_le_iff₀ (by positivity : 0 < 1+t*q)).mpr h

theorem lowerMonotone (q b t : ℝ) (hb : 0 ≤ b) (hq : b ≤ q) (ht : 0 ≤ t) :
    b^2/(1+t*b) ≤ q^2/(1+t*q) := by
  have hqp := hb.trans hq
  rw [div_le_div_iff₀ (by positivity : 0 < 1+t*b) (by positivity : 0 < 1+t*q)]
  have h : 0 ≤ (q-b)*(q+b+t*q*b) := by
    exact mul_nonneg (sub_nonneg.mpr hq) (by positivity)
  nlinarith

theorem tailSafe (e l b n : ℝ) (hl : 0 < l) (hb : e ≤ b*l^2)
    (hn : b ≤ n) : e/l^2 ≤ n := by
  rw [div_le_iff₀ (by positivity : 0 < l^2)]
  exact hb.trans (mul_le_mul_of_nonneg_right hn (sq_nonneg l))

theorem triangleFields (a b : ℝ) : (a+b)^2 ≤ 2*a^2+2*b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem freeResolvent (a t : ℝ) (ha : 1 ≤ a) (ht : 0 ≤ t) :
    (1/a)/(a+t) ≤ 1/(1+t) := by
  have h : 0 < a := by linarith
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr ha) ht]

theorem eigenpair (a t : ℝ) (ha : 0 < a) (ht : 0 ≤ t) :
    (1/(a+t))^2 + t*((1/a)/(a+t)^2) = (1/a)/(a+t) := by
  field_simp

theorem visibleRankOne (a d : ℝ) (ha : 0 < a) (hd : d < a) :
    1/(a-d) = 1/a + d/(a*(a-d)) := by
  have hp := sub_pos.mpr hd
  field_simp
  ring

theorem compressedRoot (t l d : ℝ) (ht : 0 < t) (hl : 0 ≤ l) (hu : l < 1)
    (hd : d ≤ 1) : t ≤ (1+t)/(1-l)-d := by
  rw [le_sub_iff_add_le, le_div_iff₀ (by linarith : 0 < 1-l)]
  nlinarith [mul_le_mul_of_nonneg_right hd (by linarith : 0 ≤ 1-l),
    mul_nonneg ht.le hl]

theorem inverseOrder (a b t : ℝ) (hb : b ≤ 1)
    (h : a = 1+t-b) (ht : 0 < t) :
    1/a ≤ 1/t := by
  have hp : 0 < a := by linarith
  exact (div_le_div_iff₀ hp ht).mpr (by nlinarith)

theorem variationalUpper (x a b : ℝ) (ha : 0 < a) :
    2*x*b - a*x^2 ≤ b^2/a := by
  rw [le_div_iff₀ ha]
  nlinarith [sq_nonneg (a*x-b)]

theorem weightedHessian (N x y c u : ℝ) (hc : 0 ≤ c)
    (hy : y ≤ N*u) (hx : x ≤ u+c*y) :
    x ≤ (1+c*N)*u := by
  nlinarith [mul_le_mul_of_nonneg_left hy hc]

theorem fourthBound (x a : ℝ) (hx : x ≤ a * Real.sqrt x)
    (hp : 0 ≤ x) : x ≤ a^2 := by
  nlinarith [Real.sq_sqrt hp, sq_nonneg (a - Real.sqrt x)]

theorem conditionalCost (s : Finset ℕ) (w : ℕ → ℝ) :
    (∑ i ∈ s, w i ^ 2)^2 ≤ (s.card:ℝ) * (∑ i ∈ s, w i ^ 4) := by
  have p := Finset.sum_mul_sq_le_sq_mul_sq s (fun _ => (1:ℝ)) (fun i => w i ^ 2)
  simp only [one_mul, one_pow, sum_const, nsmul_eq_mul, mul_one, ← pow_mul] at p
  exact p

theorem exceptionalExponent (j : ℝ) (hj : 1 ≤ j) :
    8 + 13*(j-1)/2 - 10*j ≤ -2*j := by linarith

theorem rareStep (p q r a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hp : p ≤ r) (hq : q ≤ r) :
    (1+a)*p + b*q ≤ (1+a+b)*r := by
  nlinarith [mul_le_mul_of_nonneg_left hp ha, mul_le_mul_of_nonneg_left hq hb]

theorem removeTail (d Q N k : ℝ) (hd : d ≤ k*Q)
    (hQ : Q ≤ 1/N) (hk : 0 ≤ k) :
    d ≤ k/N := by
  nlinarith [mul_le_mul_of_nonneg_left hQ hk, show k*(1/N) = k/N by ring]

theorem localPair (w c f : ℝ) (hw : w = 10) (hc : c ≤ 76)
    (hf : 2*5^2 ≤ f) : 2*w+c-2*f ≤ -4 := by linarith

theorem localTriple (w c f : ℝ) (hw : w = 12)
    (hc : c = 3*28 - 4*4) (hf : 3*4^2 ≤ f) :
    2*w+c-2*f ≤ -4 := by linarith

theorem displacement (u p m t : ℝ) (h : p+m-2*u ≤ -2*t^2) :
    p ≤ u-t^2 ∨ m ≤ u-t^2 := by
  by_cases hp : p ≤ u-t^2
  · exact Or.inl hp
  · exact Or.inr (by linarith)

theorem lowerSpin : (15:ℝ)/26 < 1/Real.sqrt 3 := by
  rw [div_lt_div_iff₀ (by norm_num : (0:ℝ) < 26)
    (by positivity : 0 < Real.sqrt 3)]
  nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 3 by norm_num)]

theorem cubeMargin :
    (64:ℝ)^2 < (3*64*63^2)/2 - (1-15/26)*(3*64^2*63)-12*64^2 := by
  norm_num

theorem localProjection (a b c x : ℝ) (h : a ≤ 2*b+2*c)
    (ha : x ≤ a) (hc : 4*c ≤ x) : x/4 ≤ b := by linarith

theorem backwardDirection (x a b : ℝ) (h : x^2 ≤ a*x)
    (ha : a ≤ b) (hb : 0 ≤ b) : x ≤ b := by
  by_contra! hn
  have hp : 0 < x := lt_of_le_of_lt hb hn
  nlinarith [mul_lt_mul_of_pos_right (lt_of_le_of_lt ha hn) hp]

theorem backwardVariance (b x q m f d r : ℝ) (hb : 0 ≤ b)
    (h : x^2 ≤ b*(f+d)) (hd : d ≤ r) (hvar : q = f+r)
    (hm : m = x^2) : m ≤ b*q := by
  rw [hm, hvar]
  exact h.trans (mul_le_mul_of_nonneg_left (add_le_add_right hd f) hb)

theorem backwardVariation (r s w z b : ℝ) (hb : 0 ≤ b)
    (h : r*s = b*w*z) :
    r^2+b*w^2 ≤ (r-s)^2+b*(w+z)^2 := by
  nlinarith [sq_nonneg s, mul_nonneg hb (sq_nonneg z)]

theorem backwardMonotone (x a b : ℝ) (ha : 0 < a) (hab : a ≤ b) :
    x^2/b ≤ x^2/a :=
  div_le_div_of_nonneg_left (sq_nonneg x) ha hab

theorem backwardSum (r q d : ℕ → ℝ) (h : ℕ)
    (hstep : ∀ i < h, r i ≤ q i+d i+r (i+1)) :
    r 0 ≤ ∑ i ∈ Finset.range h, (q i+d i) + r h := by
  induction h with
  | zero => simp
  | succ h ih =>
      rw [Finset.sum_range_succ]
      have old := ih (fun i hi => hstep i (by omega))
      linarith [hstep h (by omega)]

theorem backwardGaussian (l a v : ℝ) (hl : 0 < l)
    (ha : a ≠ 0) (hv : 0 < v) :
    (a*l)^2/(v+a*l*a) = l^2/(l+(a^2/v)⁻¹) := by
  rw [inv_div]
  have hp : 0 < v+a*l*a := by
    have h : 0 ≤ a*l*a := by nlinarith [mul_nonneg (sq_nonneg a) hl.le]
    linarith
  have ht : 0 < l+v/a^2 := by positivity
  field_simp
  ring

theorem twoSlotVariation (r s t w z v y b c : ℝ) (hb : 0 ≤ b)
    (hc : 0 ≤ c) (h : r*(s+t) = b*w*z+c*v*y) :
    r^2 + b*w^2 + c*v^2 ≤ (r-s-t)^2 + b*(w+z)^2 + c*(v+y)^2 := by
  nlinarith [sq_nonneg (s+t), mul_nonneg hb (sq_nonneg z), mul_nonneg hc (sq_nonneg y)]

theorem posteriorSigns (s sb w wb d c k : ℝ)
    (h : d = wb-w) (hc : c = s-sb+w-wb) :
    s-(k+d) = sb-k+c := by linarith

theorem posteriorCost (a l t : ℝ) (ht : 0 < t) (hl : 0 ≤ l) :
    (a-l*(a/(l+t)))^2 + t*l*(a/(l+t))^2 = t*a^2/(l+t) := by
  have h : 0 < l+t := by positivity
  field_simp
  ring

theorem posteriorUpper (t l : ℝ) (ht : 0 < t) (hl : 0 ≤ l) :
    0 < t/(l+t) ∧ t/(l+t) ≤ 1 :=
  ⟨by positivity, (div_le_one (by positivity : 0 < l+t)).2 (by linarith)⟩

theorem posteriorScale (n r t b : ℝ) (hn : 0 < n) (h : t ≤ r+n⁻¹^2*b) :
    n*t ≤ n*r+b/n := by
  calc
    _ ≤ n*(r+n⁻¹^2*b) := mul_le_mul_of_nonneg_left h hn.le
    _ = _ := by
      field_simp

theorem posteriorSqueeze (x y z l : ℝ) (hl : 0 ≤ l)
    (h : x ≤ y) (h' : y ≤ x+l*z) :
    0 ≤ y-x ∧ y-x ≤ l*z ∧ 0 ≤ z ∨ l = 0 := by
  rcases hl.eq_or_lt with he|hp
  · exact Or.inr he.symm
  · refine Or.inl ⟨by linarith, by linarith, ?_⟩
    by_contra! hn
    linarith [mul_neg_of_pos_of_neg hp hn]

#print axioms wardCenter
#print axioms rootWindow
#print axioms spatialWard
#print axioms resolventSplit
#print axioms unitBudget
#print axioms scorePair
#print axioms prefixBudget
#print axioms splitSum
#print axioms weight
#print axioms weightCost
#print axioms groupedSquare
#print axioms currentSum
#print axioms averagePrefix
#print axioms convertScale
#print axioms absorb
#print axioms cutoff
#print axioms inverseTail
#print axioms aggregate
#print axioms tiltSphere
#print axioms spectralSign
#print axioms lowWeight
#print axioms spectralBalance
#print axioms transferStep
#print axioms graded
#print axioms quotientCost
#print axioms quotientSharper
#print axioms narrowed
#print axioms logConvexStep
#print axioms powersBelow
#print axioms negativityGap
#print axioms projectionSquare
#print axioms centerEnergy
#print axioms centerRound
#print axioms energyGap
#print axioms traceRemainder
#print axioms lowMass
#print axioms resolventLower
#print axioms lowerMonotone
#print axioms tailSafe
#print axioms triangleFields
#print axioms freeResolvent
#print axioms eigenpair

#print axioms visibleRankOne
#print axioms compressedRoot
#print axioms inverseOrder
#print axioms variationalUpper
#print axioms weightedHessian
#print axioms fourthBound
#print axioms conditionalCost
#print axioms exceptionalExponent
#print axioms rareStep
#print axioms removeTail

#print axioms localPair
#print axioms localTriple
#print axioms displacement
#print axioms lowerSpin
#print axioms cubeMargin
#print axioms localProjection

#print axioms backwardDirection
#print axioms backwardVariance
#print axioms backwardVariation
#print axioms backwardMonotone
#print axioms backwardSum
#print axioms backwardGaussian

#print axioms twoSlotVariation
#print axioms posteriorSigns
#print axioms posteriorCost
#print axioms posteriorUpper
#print axioms posteriorScale
#print axioms posteriorSqueeze

end Source206
