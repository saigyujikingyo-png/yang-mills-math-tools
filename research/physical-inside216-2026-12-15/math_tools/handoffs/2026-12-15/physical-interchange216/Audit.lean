import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Group

/- NI216. Local sign algebra, finite exchange, reflection estimates. -/
noncomputable section
namespace Interchange216
open Finset Real

section Flip

def curl (a b c d : Bool) : Bool := a ^^ b ^^ c ^^ d

theorem edgeTwice (a s : Bool) : (a ^^ s ^^ s) = a := by
  cases a <;> cases s <;> rfl

theorem edgePair (a b s : Bool) :
    ((a ^^ s) ^^ (b ^^ s)) = (a ^^ b) := by
  cases a <;> cases b <;> cases s <;> rfl

theorem squareAdd (a b c d u v w x : Bool) :
    curl (a ^^ u) (b ^^ v) (c ^^ w) (d ^^ x) =
      (curl a b c d ^^ curl u v w x) := by
  simp only [curl, Bool.xor_left_comm, Bool.xor_comm]

theorem squareGauge (a b c d : Bool) :
    curl (a ^^ b) (b ^^ c) (c ^^ d) (d ^^ a) = false := by
  cases a <;> cases b <;> cases c <;> cases d <;> rfl

theorem pathGauge (a b c : Bool) :
    ((a ^^ b) ^^ (b ^^ c)) = (a ^^ c) := by
  cases a <;> cases b <;> cases c <;> rfl

theorem verticalStep (u v x y l r : Bool)
    (hc : curl l r x y = (u ^^ v)) :
    curl (x ^^ l) (y ^^ r) u v = false := by
  have h : curl (x ^^ l) (y ^^ r) u v = (curl l r x y ^^ (u ^^ v)) := by
    simp only [curl, Bool.xor_left_comm, Bool.xor_comm]
  rw [h, hc, Bool.xor_self]

theorem reorderOverlap (a b : Bool) :
    ((a ^^ (a ^^ b)) = b) ∧ ((b ^^ (a ^^ b)) = a) := by
  cases a <;> cases b <;> exact ⟨rfl,rfl⟩

theorem unionSupport (a b : Bool) : (a || b) = (a || (a ^^ b)) := by
  cases a <;> cases b <;> rfl

theorem supportSwap (a b : Bool) :
    ((a ^^ (a ^^ b)) || (b ^^ (a ^^ b))) = (a || b) := by
  cases a <;> cases b <;> rfl

def liftBit (path repair : Bool) : Bool := path ^^ repair

theorem bitFlip (x r : Bool) :
    liftBit (!x) r = !(liftBit x r) := by
  cases x <;> cases r <;> rfl

theorem bitMove (x r s : Bool) :
    liftBit (x ^^ (r ^^ s)) s = liftBit x r := by
  cases x <;> cases r <;> cases s <;> rfl

theorem bitMatch (x y r s : Bool) (h : liftBit x r = liftBit y s) :
    (x ^^ y ^^ (r ^^ s)) = false := by
  cases x <;> cases y <;> cases r <;> cases s <;> first | rfl | contradiction

theorem fullSwap (x y m : Bool) :
    (x ^^ (m ^^ (x ^^ y ^^ m))) = y ∧ (y ^^ (m ^^ (x ^^ y ^^ m))) = x := by
  cases x <;> cases y <;> cases m <;> exact ⟨rfl,rfl⟩

theorem orbitBit (a b t : Bool) :
    ((a ^^ t) ^^ (b ^^ t)) = (a ^^ b) ∧ (a ^^ (a ^^ b)) = b := by
  exact ⟨edgePair a b t, (reorderOverlap a b).1⟩

def sign (a : Bool) : ℝ := if a then -1 else 1

theorem centerProduct (a b : Bool) : sign (a ^^ b) = sign a * sign b := by
  cases a <;> cases b <;> norm_num [sign]

theorem plaquetteScore (x : ℝ) (a b s : Bool)
    (h : s = false ∨ s = (a ^^ b)) :
    x * sign (a ^^ s) + x * sign (b ^^ s) = x * sign a + x * sign b := by
  rcases h with rfl|rfl
  · simp
  · rw [(reorderOverlap a b).1, (reorderOverlap a b).2, add_comm]

theorem actionScore {ι : Type*} (s : Finset ι) (x : ι → ℝ) (a b m : ι → Bool)
    (hm : ∀ i ∈ s, m i = false ∨ m i = (a i ^^ b i)) :
    (∑ i ∈ s, x i * sign (a i ^^ m i)) + (∑ i ∈ s, x i * sign (b i ^^ m i)) =
      (∑ i ∈ s, x i * sign (a i)) + (∑ i ∈ s, x i * sign (b i)) := by
  rw [← sum_add_distrib, ← sum_add_distrib]
  exact sum_congr rfl (fun i hi => plaquetteScore _ _ _ _ (hm i hi))

theorem weightPreserved (a b c d : ℝ) (h : a+b=c+d) :
    exp a * exp b = exp c * exp d := by rw [← exp_add, ← exp_add, h]

theorem gaugeJoin {G : Type*} [Group G] (a b c x y : G) :
    (a*x*b⁻¹)*(b*y*c⁻¹) = a*(x*y)*c⁻¹ := by group

end Flip

section Cost

theorem energyRemove (beta a b q : ℝ) (h : b=a-2*q) :
    exp (beta*b) = exp (-(2*beta*q))*exp (beta*a) := by
  rw [← exp_add, h]
  congr 1
  ring

theorem groundCost (a b u : ℝ) (h : b=a+2*u) (hc : b ≤ a) : u ≤ 0 := by
  linarith

theorem peierlsCost (beta n u : ℝ) :
    min 1 (exp (-(2*beta*u))) ≤ exp (-(beta*n)/2)*exp (beta*(n-u)/2) := by
  rw [← exp_add]
  by_cases h : 0 ≤ beta*u
  · apply le_trans (min_le_right _ _)
    exact exp_le_exp.mpr (by linarith)
  · apply le_trans (min_le_left _ _)
    rw [← Real.exp_zero]
    exact exp_le_exp.mpr (by linarith)

theorem groundExponential (beta n u : ℝ) (hb : 0 ≤ beta) (hu : u ≤ 0) :
    1 ≤ exp (-(beta*n)/2)*exp (beta*(n-u)/2) := by
  rw [← exp_add, ← Real.exp_zero]
  exact exp_le_exp.mpr (by linarith [mul_nonpos_of_nonneg_of_nonpos hb hu])

theorem clusterMajority (a b n : ℕ) (h : n ≤ a+b) :
    n ≤ 2*a ∨ n ≤ 2*b := by omega

theorem unionCost (m a q : ℕ) (h : m ≤ 2*a) (w : ℝ) (hw : 0 ≤ w) (hw' : w ≤ 1)
    (h' : q ≤ m) : (w^2)^a ≤ w^q := by
  rw [← pow_mul]
  exact pow_le_pow_of_le_one hw hw' (h'.trans h)

theorem familyExponential {ι : Type*} (s : Finset ι) (f : ι → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) :
    (∏ i ∈ s, (1+f i)) - 1 ≤ exp (∑ i ∈ s, f i) - 1 := by
  rw [Real.exp_sum]
  refine sub_le_sub ?_ le_rfl
  exact prod_le_prod (fun i hi => add_nonneg one_pos.le (hf i hi))
    (fun i _ => by linarith [Real.add_one_le_exp (f i)])

theorem boundTree (q : ℝ) (s n : ℕ) (hq : q ≠ 1) :
    (∑ j ∈ range n, q^(s+j)) = q^s * ((1-q^n)/(1-q)) := by
  simp_rw [pow_add]
  rw [← mul_sum, geom_sum_eq hq]
  congr 1
  rw [← neg_div_neg_eq, neg_sub, neg_sub]

end Cost

section Averaging

theorem involutionSum {ι : Type*} [Fintype ι] (T : ι ≃ ι)
    (w f : ι → ℝ) (hw : ∀ i, w (T i) = w i) :
    ∑ i, w i * f (T i) = ∑ i, w i * f i := by
  calc
    _ = ∑ i, w (T i) * f (T i) := sum_congr rfl fun i _ => by rw [hw]
    _ = _ := T.sum_comp (fun i => w i*f i)

theorem eventTransfer {ι : Type*} [Fintype ι] (T : ι ≃ ι)
    (w f g b : ι → ℝ) (hw : ∀ i, w (T i) = w i)
    (hn : ∀ i, 0 ≤ w i) (h : ∀ i, f (T i) ≤ g i + b i) :
    ∑ i, w i * f i ≤ (∑ i, w i * g i) + (∑ i, w i * b i) := by
  rw [← involutionSum T w f hw, ← sum_add_distrib]
  refine sum_le_sum fun i _ => ?_
  rw [← mul_add]
  exact mul_le_mul_of_nonneg_left (h i) (hn i)

theorem bitAverage (p a b : ℝ) :
    ((p*a+(1-p)*b) + (p*b+(1-p)*a))/2 = (a+b)/2 := by ring

theorem densityRatio (a b : ℝ) (ha : 0 < a) (hb : 0 ≤ b) :
    a / ((a+b)/2) ≤ 2 := by
  rw [div_le_iff₀ (by positivity)]
  linarith

theorem conditionalVariation (p q x y : ℝ)
    (hq : 0 ≤ q) (hx : 0 ≤ x) :
    q * |x-y| ≤ |p*x-q*y| + |p-q| * x := by
  calc
    _ = |q*(x-y)| := by rw [abs_mul, abs_of_nonneg hq]
    _ = |(p*x-q*y) - (p-q)*x| := by congr 1; ring
    _ ≤ |p*x-q*y| + |(p-q)*x| := abs_sub _ _
    _ = _ := by rw [abs_mul, abs_of_nonneg hx]

theorem doubleDraw (d k u a b : ℝ) (hu : u ≤ d) (hk : k ≤ d+u)
    (ha : a ≤ d+k) (hb : b ≤ 2*k) :
    a ≤ 3*d ∧ b ≤ 4*d := by constructor <;> linarith

theorem pathGroup {G : Type*} [Group G] (x y e : G) :
    (e*x*e⁻¹)*(e*y*e⁻¹) = e*(x*y)*e⁻¹ := by group

theorem frameDot (a b c : ℝ) :
    (a*b+c)^2-(a*b-c)^2 = 4*a*b*c := by ring

theorem frameInverse (x a b c : ℝ) (ha : a ≠ 0) (hb : b ≠ 0)
    (hx : x = (a*b+c)^2-(a*b-c)^2) : x/(4*a*b) = c := by
  rw [hx, frameDot]
  field_simp

theorem commonCenter (x a b c d : ℝ)
    (h1 : a=b+x) (h2 : c=d+x) : a-c = b-d := by linarith

end Averaging

section Reflection

theorem rowNorm (x y a b : ℝ) (h : x^2+y^2 = a) (h' : b = ((x+y)/2)^2) :
    2*b + (x-y)^2/2 = a := by rw [h', ← h]; ring

theorem averagedColumn (x y t : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (ht : t=(x+y)/2) : x ≤ 2*t ∧ 0 ≤ t := by constructor <;> linarith

theorem mergedSecond (x y : ℝ)
    (h : x^2 ≤ y) (hy' : y ≤ 1) : x ≤ 1 := by nlinarith

theorem canceledFactor (x r y u : ℝ) (hr : 0 < r)
    (hy : 0 < y) (hu : 0 < u) (hh : x ≤ 2*u) :
    x*r * (y/u) ≤ 2*y*r := by
  field_simp
  linarith

theorem trueSquare (x r y t q u : ℝ) (hu : 0 < u) (ht : 0 < t)
    (hq : 0 < q) (hx : 0 ≤ x) (hr : 0 ≤ r) (hy : 0 < y) (h : x ≤ 2*u) :
    (x*r*sqrt (x*r/q)*(y/u))^2 ≤
       (x*r*(y*t/q)) * (4*y*r^2/t) := by
  rw [mul_pow, mul_pow, sq_sqrt (by positivity)]
  calc
    _ = (x*r*(y*t/q)) * (y*r^2/t) * (x/u)^2 := by field_simp
    _ ≤ (x*r*(y*t/q)) * (y*r^2/t) * 4 := by
      apply mul_le_mul_of_nonneg_left _ (by positivity)
      have h' : x/u ≤ 2 := (div_le_iff₀ hu).mpr h
      nlinarith [div_nonneg hx hu.le]
    _ = _ := by ring

theorem csCell (x y t : ℝ) (ht : 0 < t) :
    (x*y)^2 = (x*t)*(x*y^2/t) := by field_simp

theorem outerJensen {ι : Type*} (s : Finset ι) (b x y : ι → ℝ)
    (hb : ∀ i ∈ s, 0 ≤ b i) (hy : ∀ i ∈ s, 0 < y i)
    (ht : 0 < ∑ i ∈ s, b i*y i) :
    (∑ i ∈ s, b i*x i)^2/(∑ i ∈ s, b i*y i) ≤ ∑ i ∈ s, b i*(x i)^2/y i := by
  rw [div_le_iff₀ ht, mul_comm]
  refine sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (fun i hi => mul_nonneg (hb i hi) (hy i hi).le)
    (fun i hi => div_nonneg (mul_nonneg (hb i hi) (sq_nonneg _)) (hy i hi).le) ?_
  exact fun i hi => le_of_eq (csCell _ _ _ (hy i hi))

theorem reflectedSquare {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (b : ι → κ → ℝ) (x y : κ → ℝ) (u : ι → ℝ)
    (hb : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ b i j) (hy : ∀ j ∈ t, 0 < y j)
    (hu : ∀ i ∈ s, 0 ≤ u i) (ht : ∀ i ∈ s, 0 < ∑ j ∈ t, b i j*y j)
    (hd : ∀ j ∈ t, ∑ i ∈ s, u i*b i j = y j) :
    (∑ i ∈ s, u i * ((∑ j ∈ t, b i j*x j)^2/(∑ j ∈ t, b i j*y j))) ≤
        ∑ j ∈ t, (x j)^2 := by
  calc
    _ ≤ ∑ i ∈ s, u i * ∑ j ∈ t, b i j*(x j)^2/y j :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_left
        (outerJensen t (b i) x y (hb i hi) hy (ht i hi)) (hu i hi)
    _ = ∑ i ∈ s, ∑ j ∈ t, (u i*b i j)*((x j)^2/y j) := by
      refine sum_congr rfl (fun i _ => ?_)
      rw [mul_sum]
      exact sum_congr rfl fun j _ => by ring
    _ = _ := by
      rw [sum_comm]
      refine sum_congr rfl fun j hj => ?_
      rw [← sum_mul, hd j hj]
      have h := hy j hj
      field_simp

theorem trueMarginal {ι : Type*} (s : Finset ι) (p u : ι → ℝ) (q t : ℝ)
    (h : ∑ i ∈ s, p i*u i=q) (hq : 0 < q) :
    (∑ i ∈ s, p i*u i*(t/q)) = t := by
  rw [← sum_mul, h]
  field_simp

theorem weightedCS {ι : Type*} (s : Finset ι) (p x y t : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hy : ∀ i ∈ s, 0 ≤ y i)
    (ht : ∀ i ∈ s, (t i)^2 ≤ x i*y i) :
    (∑ i ∈ s, p i*t i)^2 ≤ (∑ i ∈ s, p i*x i)*(∑ i ∈ s, p i*y i) := by
  refine sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (fun i hi => mul_nonneg (hp i hi) (hx i hi))
    (fun i hi => mul_nonneg (hp i hi) (hy i hi)) ?_
  intro i hi
  rw [mul_pow, mul_mul_mul_comm, ← sq]
  exact mul_le_mul_of_nonneg_left (ht i hi) (sq_nonneg _)

theorem reflectedMoment (a b c d : ℝ) (ha : a ≤ 1)
    (ha' : 0 ≤ a) (hb : b ≤ 4) (hc : c^2 ≤ a*b) (hd : d ≤ 2*c) :
    d ≤ 4 := by
  have h : a*b ≤ 4 := by linarith [mul_le_mul_of_nonneg_left hb ha']
  nlinarith [sq_nonneg (c-2)]

theorem transferTail (j d s v : ℝ) (hj : j > 2*d+2*s) (hv : v ≤ d) :
    s < j/2-v := by linarith

theorem weightedExponent (j d : ℝ) :
    (exp (-(d/2)))^2 = exp (j/2-d)*exp (-(j/2)) := by
  rw [sq, ← exp_add, ← exp_add]
  congr 1
  ring

theorem clippedMass (r : ℝ) (hr : 0 < r) :
    (sqrt r)^2 = min 1 r * max 1 r := by
  rw [sq_sqrt hr.le, min_mul_max, one_mul]

theorem clippedBound (a b h l : ℝ)
    (ha : 0 ≤ a) (hb : b ≤ 2) (hl : h^4 ≤ l) (hl' : l^2 ≤ a*b) :
    h^8 ≤ 2*a := by
  have e : h^8 = (h^4)^2 := by ring
  rw [e]
  exact (pow_le_pow_left₀ (by positivity) hl 2).trans
    (hl'.trans (by linarith [mul_le_mul_of_nonneg_left hb ha]))

theorem liftedBound (a b h : ℝ) (hb : b^2 ≤ 4*h)
    (hh : h^8 ≤ 2*a) : (b/2)^16/2 ≤ a := by
  have h1 : (b/2)^2 ≤ h := by linarith
  have h2 := pow_le_pow_left₀ (by positivity) h1 8
  rw [← pow_mul] at h2
  norm_num at h2
  linarith

theorem positiveTransfer (a b x y e : ℝ) (hb : 0 ≤ b)
    (ht : x ≤ b+e) (hu : (b/2)^16/2 ≤ a) (hv : y ≤ x) :
    (max 0 (y-e)/2)^16/2 ≤ a := by
  have h : max 0 (y-e)/2 ≤ b/2 := by
    rw [div_le_div_iff_of_pos_right (by norm_num : (0:ℝ)<2)]
    exact max_le hb (by linarith)
  exact le_trans (div_le_div_of_nonneg_right
    (pow_le_pow_left₀ (by positivity) h 16) (by norm_num)) hu

end Reflection

section Refinements

theorem scalarPositive (x y : ℝ) (hx : 0 ≤ x)
    (h : y^2 ≤ 4*x) : y ≤ 2*sqrt x := by
  nlinarith [Real.sqrt_nonneg x, Real.sq_sqrt hx, sq_nonneg (2*sqrt x-y)]

theorem reverseCross (a b c d f g r t : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hf : 0 < f) (hg : 0 < g)
    (hc : 0 ≤ c) (hd0 : 0 ≤ d) (hr : c ≤ 2*r) (hd : d ≤ 2*t) :
    c*d/(a*b) ≤ 4*(f/a)*(g/b)*(r*t/(f*g)) := by
  have h : c*d ≤ 2*r*(2*t) :=
    mul_le_mul hr hd hd0 (hc.trans hr)
  field_simp
  linarith

theorem clipScaled (x y w : ℝ) (hw : 1 ≤ w) (h : x ≤ w*y) :
    min 1 x ≤ w * min 1 y := by
  rcases le_total y 1 with t|t
  · rw [min_eq_right t]
    exact le_trans (min_le_right _ _) h
  · rw [min_eq_left t, mul_one]
    exact le_trans (min_le_left _ _) hw

theorem factorLower (a b : ℝ) (ha : 1/2 ≤ a) (hb : 1/2 ≤ b) :
    1 ≤ 2*sqrt (a*b) := by
  have hp : 1/2*(1/2:ℝ) ≤ a*b := mul_le_mul ha hb (by norm_num) (by linarith)
  nlinarith [Real.sqrt_nonneg (a*b), Real.sq_sqrt (show 0 ≤ a*b by linarith)]

theorem orbitPosterior (a b h : ℝ) (hs : a+b ≠ 0) :
    (a*h + b*h) * (a/(a+b)) = a*h := by field_simp

theorem orbitPosteriorSum (a b h x y : ℝ) (hs : a+b ≠ 0) :
    (a*h+b*h)*(a/(a+b)*x+b/(a+b)*y) = a*h*x+b*h*y := by field_simp

theorem signKL (p q r : ℝ) (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) :
    p*log (p/q) = p*log (p/r) + p*log (r/q) := by
  rw [log_div hp.ne' hq.ne', log_div hp.ne' hr.ne', log_div hr.ne' hq.ne']
  ring

theorem logTwo (p q : ℝ) (hp : 0 < p) (hq : 0 ≤ q) :
    log (p/((p+q)/2)) ≤ log 2 :=
  Real.log_le_log (by positivity) (densityRatio _ _ hp hq)

theorem areaEntropy (n m b e : ℝ) :
    24*b*n*e + 24*b*m*e + 24*b*(n+m)*e = 48*b*(n+m)*e := by ring

theorem doubleTranslation (x y d a : ℝ) (hx : |x| ≤ d) (hy : |y| ≤ a) :
    |x-y| ≤ d+a := (abs_sub _ _).trans (add_le_add hx hy)

theorem chartAccumulation (k a b x : ℝ) (ha : a ≤ k*x) (hb : b ≤ k*x) :
    a+x+b ≤ (2*k+1)*x := by linarith

end Refinements

section LocalForces

theorem oddLayer (x y : ℝ) :
    (exp (x+y)+exp (x-y))/2 = exp x*((exp y+exp (-y))/2) := by
  rw [sub_eq_add_neg, exp_add, exp_add]
  ring

theorem averagedForce (x y a b : ℝ) (h : x+y ≠ 0) :
    (x*(a+b)+y*(a-b))/(x+y) = a+(x-y)/(x+y)*b := by field_simp; ring

theorem sameSource (x y a b c : ℝ) (h : x+y ≠ 0) :
    c*(x*(a+b)+y*(a-b))/(x+y) = c*(a+(x-y)/(x+y)*b) := by
  rw [← averagedForce _ _ _ _ h, mul_div_assoc]

theorem varianceBit (p a b x y u v : ℝ) :
    p*u+(1-p)*v-(p*a+(1-p)*b)*(p*x+(1-p)*y) =
    p*(u-a*x)+(1-p)*(v-b*y)+p*(1-p)*(a-b)*(x-y) := by ring

theorem logMixed (z zx zy zxy : ℝ) :
    (zxy*z-zx*zy)/z^2 = zxy/z - (zx/z)*(zy/z) := by
  by_cases h : z = 0
  · simp [h]
  field_simp

theorem signedCovariance {ι : Type*} (s : Finset ι) (w x y a b : ι → ℝ)
    (hx : ∑ i ∈ s, w i * a i * y i = 0)
    (hy : ∑ i ∈ s, w i * x i * b i = 0)
    (hz : ∑ i ∈ s, w i * a i * b i = 0) :
    ∑ i ∈ s, w i*(x i+a i)*(y i+b i) = ∑ i ∈ s, w i*x i*y i := by
  calc
    _ = ∑ i ∈ s, (w i*x i*y i+w i*a i*y i+w i*x i*b i+w i*a i*b i) :=
      sum_congr rfl fun i _ => by ring
    _ = _ := by simp only [sum_add_distrib, hx, hy, hz, add_zero]

theorem leastScore {ι : Type*} (s : Finset ι) (w x a : ι → ℝ)
    (ha : ∑ i ∈ s, w i*x i*a i = 0) :
    ∑ i ∈ s, w i*(x i+a i)^2 =
    (∑ i ∈ s, w i*(x i)^2) + (∑ i ∈ s, w i*(a i)^2) := by
  calc
    _ = ∑ i ∈ s, (w i*(x i)^2+w i*(a i)^2+2*(w i*x i*a i)) :=
      sum_congr rfl fun i _ => by ring
    _ = _ := by rw [sum_add_distrib, sum_add_distrib, ← mul_sum, ha]; ring

theorem curlGauge (a b c d : ℝ) :
    (a-b)+(b-c)+(c-d)+(d-a)=0 := by ring

theorem mixedRectangle (a b c d e f g h : ℝ) :
    ((a+e+g)-(b+e+h))-((c+f+g)-(d+f+h)) = a+d-c-b := by ring

theorem positiveCost (x a : ℝ) (ha : 0 ≤ a) (h : x ≤ a) :
    exp (-(a/2)) ≤ min 1 (exp (-(x/2))) := by
  exact le_min (exp_le_one_iff.mpr (by linarith)) (exp_le_exp.mpr (by linarith))

theorem integralSquare (x y a : ℝ) (ha : a^2 ≤ x*y) :
    |a| ≤ sqrt (x*y) := by
  rw [← Real.sqrt_sq_eq_abs]
  exact Real.sqrt_le_sqrt ha

end LocalForces

section StrongerComparison

theorem positivePair (h a b : ℝ) (hh : 0 ≤ h) :
    2*h*a*b ≤ h*a^2+h*b^2 := by nlinarith [mul_nonneg hh (sq_nonneg (a-b))]

theorem symmetricForm {ι : Type*} (s : Finset ι) (p : ι → ι → ℝ) (b : ι → ℝ)
    (h : ∀ i ∈ s, ∀ j ∈ s, p i j = p j i)
    (hp : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ p i j) :
    (∑ i ∈ s, ∑ j ∈ s, p i j*b i*b j) ≤ ∑ i ∈ s, (b i)^2 * ∑ j ∈ s, p i j := by
  have q : (∑ i ∈ s, ∑ j ∈ s, p i j*(b j)^2) =
      ∑ i ∈ s, ∑ j ∈ s, p i j*(b i)^2 := by
    rw [sum_comm]
    refine sum_congr rfl (fun i hi => sum_congr rfl (fun j hj => ?_))
    rw [h j hj i hi]
  have r : (∑ i ∈ s, ∑ j ∈ s, p i j*(b i)^2) =
      ∑ i ∈ s, (b i)^2 * ∑ j ∈ s, p i j := by
    exact sum_congr rfl (fun i _ => by rw [← sum_mul, mul_comm])
  have z : 2*(∑ i ∈ s, ∑ j ∈ s, p i j*b i*b j) ≤
      (∑ i ∈ s, ∑ j ∈ s, p i j*(b i)^2) + ∑ i ∈ s, ∑ j ∈ s, p i j*(b j)^2 := by
    rw [mul_sum, ← sum_add_distrib]
    refine sum_le_sum (fun i hi => ?_)
    rw [mul_sum, ← sum_add_distrib]
    refine sum_le_sum (fun j hj => ?_)
    linarith [positivePair _ (b i) (b j) (hp i hi j hj)]
  rw [q, r] at z
  linarith

theorem symmetricTest (a b c : ℝ) (hc : 0 < c) :
    (a*b/c)^2*c = (a*b/c)*a*b := by field_simp

theorem scoreContraction (i n z : ℝ) (hs : i^2 ≤ n*z) (hn : 0 ≤ n)
    (hn' : n ≤ i) (hz : z ≤ 1) : i ≤ 1 := by
  nlinarith [mul_le_mul_of_nonneg_left hz hn, sq_nonneg (i-1)]

theorem mixedOrbit (a b c d : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d) :
    (a*c+b*d)/2 ≤ 2*((a+b)/2)*((c+d)/2) := by
  nlinarith [mul_nonneg ha hd, mul_nonneg hb hc]

theorem csOrbit (p q u v : ℝ)
    (hp : 0 < p) (hq : 0 < q) (hu : 0 < u) (hv : 0 < v) :
    (p*sqrt (v/u))^2 = sqrt (p*q)*(p*sqrt p*v/(u*sqrt q)) := by
  rw [mul_pow, Real.sq_sqrt (by positivity), Real.sqrt_mul hp.le]
  have hh := sqrt_pos.mpr hq
  field_simp
  nlinarith [Real.sq_sqrt hp.le]

theorem csResidual (p q u v z : ℝ)
    (hp : 0 < p) (hq : 0 < q) (hu : 0 < u) (hv : 0 < v)
    (h : p ≤ 2*u*z) :
    p*sqrt p*v/(u*sqrt q) ≤ 2*(sqrt p*(v*z/sqrt q)) := by
  have hh := sqrt_pos.mpr hq
  field_simp
  linarith

theorem reflectedSquaredTest (a b c m : ℝ)
    (hc : 0 ≤ c) (ha : a^2 ≤ c*m) (hm : m ≤ 2*b) (hb : b^2 ≤ 1) :
    a^2 ≤ 2*c := by
  have h1 : b ≤ 1 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left (show m ≤ 2 by linarith) hc]

theorem pairedTest (x y h : ℝ) (hx : x^2 ≤ 2*h) (hy : y^2 ≤ 2*h) :
    x*y ≤ 2*h := by nlinarith [sq_nonneg (x-y)]

theorem symmetrizedRoot (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    sqrt ((a+b)/2) ≤ (sqrt a + sqrt b)/sqrt 2 := by
  rw [le_div_iff₀ (by positivity : 0 < sqrt 2)]
  apply le_of_sq_le_sq _ (by positivity)
  rw [mul_pow, sq_sqrt (by positivity), sq_sqrt (by norm_num)]
  nlinarith [sq_sqrt ha, sq_sqrt hb, mul_nonneg (sqrt_nonneg a) (sqrt_nonneg b)]

theorem orbitNorm (a b y : ℝ) (hy : 0 ≤ y) (h : y ≤ (a+b)/sqrt 2) :
    y^2 ≤ a^2+b^2 := by
  apply le_trans (pow_le_pow_left₀ hy h 2)
  rw [div_pow, sq_sqrt (by norm_num)]
  nlinarith [sq_nonneg (a-b)]

theorem projectedMass {ι : Type*} [Fintype ι] (T : ι ≃ ι)
    (x y : ι → ℝ) (hy : ∀ i, 0 ≤ y i)
    (h : ∀ i, y i ≤ (x i+x (T i))/sqrt 2) :
    (∑ i, (y i)^2) ≤ 2 * ∑ i, (x i)^2 := by
  calc
    _ ≤ ∑ i, ((x i)^2+(x (T i))^2) :=
      sum_le_sum (fun i _ => orbitNorm _ _ _ (hy i) (h i))
    _ = _ := by rw [sum_add_distrib, T.sum_comp (fun i => (x i)^2), two_mul]

theorem fourthPower (a b h l d : ℝ)
    (hd : b ≤ 4*h) (hb : 0 ≤ b)
    (hl : h^2 ≤ l) (hu : l^2 ≤ 2*a) (hd' : d ≤ b) :
    (max 0 d/4)^4/2 ≤ a := by
  have h1 : max 0 d/4 ≤ h := by
    rw [div_le_iff₀ (by norm_num : (0:ℝ)<4)]
    exact max_le (by linarith) (by linarith)
  have h2 := pow_le_pow_left₀ (by positivity) h1 4
  have h3 := pow_le_pow_left₀ (sq_nonneg _) hl 2
  linarith [show h^4 ≤ 2*a from le_trans (by convert h3 using 1; ring) hu]

end StrongerComparison

section ProjectedOperator

theorem cauchyTestRow {ι : Type*} (s : Finset ι) (p a b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hs : 0 < ∑ i ∈ s, p i) :
    (∑ i ∈ s, b i*a i)^2/(∑ i ∈ s, p i) ≤
        ∑ i ∈ s, (b i*a i)^2/p i := by
  have u := outerJensen s (fun _ => 1) (fun i => b i*a i) p
    (by intros; exact zero_le_one) hp (by simpa)
  simpa only [one_mul] using u

theorem projectedOperator {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p a : ι → κ → ℝ) (b : ι → ℝ) (r : κ → ℝ)
    (hp : ∀ j ∈ t, ∀ i ∈ s, 0 < p i j)
    (hs : ∀ j ∈ t, 0 < ∑ i ∈ s, p i j)
    (hc : ∀ i ∈ s, (∑ j ∈ t, (r j)^2*(a i j)^2/p i j) ≤ 1) :
    (∑ j ∈ t, (r j)^2*((∑ i ∈ s, b i*a i j)^2/(∑ i ∈ s, p i j))) ≤
        ∑ i ∈ s, (b i)^2 := by
  calc
    _ ≤ ∑ j ∈ t, (r j)^2*(∑ i ∈ s, (b i*a i j)^2/p i j) := by
      exact sum_le_sum (fun j hj => mul_le_mul_of_nonneg_left
        (cauchyTestRow s (fun i => p i j) (fun i => a i j) b (hp j hj) (hs j hj))
        (sq_nonneg _))
    _ = ∑ j ∈ t, ∑ i ∈ s, (b i)^2*((r j)^2*(a i j)^2/p i j) := by
      refine sum_congr rfl (fun j _ => ?_)
      rw [mul_sum]
      exact sum_congr rfl fun i _ => by ring
    _ ≤ _ := by
      rw [sum_comm]
      refine sum_le_sum (fun i hi => ?_)
      rw [← mul_sum]
      exact mul_le_of_le_one_right (sq_nonneg _) (hc i hi)

theorem positiveRowBound (a p r u q t x : ℝ)
    (ha : 0 < a) (hu : 0 < u) (hq : 0 < q)
    (hp : 0 ≤ p) (h : p ≤ 2*u*r) (he : t^2 = a*u^2) :
    a*p*(p/q)*(x/t)^2 ≤ 4*r^2*(x^2/q) := by
  rw [div_pow, he]
  have k : p^2 ≤ (2*u*r)^2 := pow_le_pow_left₀ hp h 2
  field_simp
  linarith [mul_le_mul_of_nonneg_right k (sq_nonneg x)]

theorem tiltDifference (p q r s : ℝ)
    (hp : p ≠ 0) (hq : q ≠ 0) (hr : r ≠ 0) (hs : s ≠ 0) :
    log (p/q)-log (r/s) = log (p/r)-log (q/s) := by
  rw [log_div hp hq, log_div hr hs, log_div hp hr, log_div hq hs]
  ring

theorem projectionCommutes (a b c d : ℝ) (ha : a=d) (hb : b=c) :
    (a+c)/2=(a+b)/2 ∧ (a+c)/2=(b+d)/2 := by constructor <;> linarith

theorem projectionRepeat (x y : ℝ) :
    ((x+y)/2 + (y+x)/2)/2=(x+y)/2 := by ring

theorem projectedHS (a d c e : ℝ) (hc : 0 ≤ c)
    (h1 : a^2 ≤ c*d) (h2 : c ≤ 4) (hd : d ≤ e^2) (he : 0 ≤ e) :
    a ≤ 2*e := by
  have h : c*d ≤ 4*e^2 := (mul_le_mul_of_nonneg_left hd hc).trans
    (mul_le_mul_of_nonneg_right h2 (sq_nonneg _))
  nlinarith

end ProjectedOperator

-- Theorem list
#print axioms edgeTwice
#print axioms edgePair
#print axioms squareAdd
#print axioms squareGauge
#print axioms pathGauge
#print axioms verticalStep
#print axioms reorderOverlap
#print axioms unionSupport
#print axioms supportSwap
#print axioms bitFlip
#print axioms bitMove
#print axioms bitMatch
#print axioms fullSwap
#print axioms orbitBit
#print axioms centerProduct
#print axioms plaquetteScore
#print axioms actionScore
#print axioms weightPreserved
#print axioms gaugeJoin
#print axioms energyRemove
#print axioms groundCost
#print axioms peierlsCost
#print axioms groundExponential
#print axioms clusterMajority
#print axioms unionCost
#print axioms familyExponential
#print axioms boundTree
#print axioms involutionSum
#print axioms eventTransfer
#print axioms bitAverage
#print axioms densityRatio
#print axioms conditionalVariation
#print axioms doubleDraw
#print axioms pathGroup
#print axioms frameDot
#print axioms frameInverse
#print axioms commonCenter
#print axioms rowNorm
#print axioms averagedColumn
#print axioms mergedSecond
#print axioms canceledFactor
#print axioms trueSquare
#print axioms csCell
#print axioms outerJensen
#print axioms reflectedSquare
#print axioms trueMarginal
#print axioms weightedCS
#print axioms reflectedMoment
#print axioms transferTail
#print axioms weightedExponent
#print axioms clippedMass
#print axioms clippedBound
#print axioms liftedBound
#print axioms positiveTransfer
#print axioms scalarPositive
#print axioms reverseCross
#print axioms clipScaled
#print axioms factorLower
#print axioms orbitPosterior
#print axioms orbitPosteriorSum
#print axioms signKL
#print axioms logTwo
#print axioms areaEntropy
#print axioms doubleTranslation
#print axioms chartAccumulation
#print axioms oddLayer
#print axioms averagedForce
#print axioms sameSource
#print axioms varianceBit
#print axioms logMixed
#print axioms signedCovariance
#print axioms leastScore
#print axioms curlGauge
#print axioms mixedRectangle
#print axioms positiveCost
#print axioms integralSquare
#print axioms positivePair
#print axioms symmetricForm
#print axioms symmetricTest
#print axioms scoreContraction
#print axioms mixedOrbit
#print axioms csOrbit
#print axioms csResidual
#print axioms reflectedSquaredTest
#print axioms pairedTest
#print axioms symmetrizedRoot
#print axioms orbitNorm
#print axioms projectedMass
#print axioms fourthPower
#print axioms cauchyTestRow
#print axioms projectedOperator
#print axioms positiveRowBound
#print axioms tiltDifference
#print axioms projectionCommutes
#print axioms projectionRepeat
#print axioms projectedHS

end Interchange216
