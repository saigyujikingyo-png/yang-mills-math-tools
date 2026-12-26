import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- EXF. Finite identities and inequalities. The integral and large-volume
   arguments are in the companion text. -/
noncomputable section
namespace Potential218
open Finset
variable {ι κ : Type*}

section Grounds

variable {G : Type*} [AddCommGroup G]

def rel (b c hp hm rp rm g j : G) : Prop :=
  b = hp ∧ b = hm ∧ c = rp ∧ c = rm ∧ hp + rp = g + j ∧ hm + rm = g + j

theorem relDouble (b c hp hm rp rm g j : G) (h : rel b c hp hm rp rm g j) (e : g = j) :
    b + c = g + g := by
  rw [h.1, h.2.2.1, h.2.2.2.2.1, e]

theorem relSingle (b c hp hm rp rm g j : G) (h : rel b c hp hm rp rm g j) (e : g = rp) :
    g = c ∧ j = b := by
  have l : b + c = g + j := by rw [h.1, h.2.2.1, h.2.2.2.2.1]
  have p : g = c := e.trans h.2.2.1.symm
  refine ⟨p, ?_⟩
  rw [p, add_comm c j] at l
  exact (add_right_cancel l).symm

theorem realizeDouble (g c : G) :
    rel (g+g-c) c (g+g-c) (g+g-c) c c g g := by
  simp [rel]

theorem realizeSingle (b c : G) : rel b c b b c c c b := by simp [rel, add_comm b c]

theorem doubleFiber (g j : G) : g+g = j+j ↔ (g-j)+(g-j) = 0 := by
  rw [sub_add_sub_comm, sub_eq_zero]

theorem translateSheet (g j : G) (hj : j+j = 0) :
    (g+j)+(g+j) = g+g := by rw [add_add_add_comm, hj, add_zero]

theorem translatedRel (b c hp hm rp rm g j z : G)
    (h : rel b c hp hm rp rm g j) (hz : z+z = 0) :
    rel b c hp hm rp rm (g+z) (j+z) := by
  unfold rel
  rw [add_add_add_comm g z j z, hz, add_zero]
  exact h

theorem doubledResidual (b c h r g j : ℝ) :
    b+c-2*g = (b-h)+(c-r)+(h+r-g-j)+(j-g) := by ring

theorem simpleResidual (b c h r g j : ℝ) :
    j-b = (h-b)+(r-c)+(c-g)-(h+r-g-j) := by ring

theorem doubleMove (a b c d : ℝ) :
    (2*a-c)-(2*b-d) = 2*(a-b)-(c-d) := by ring

theorem noSheetCollision (a b x r : ℝ) (h : 2*r < |a-b|)
    (ha : |a-x| ≤ r) (hb : |x-b| ≤ r) : False := by
  have v := abs_add_le (a-x) (x-b)
  rw [sub_add_sub_cancel] at v
  linarith

theorem moveBound (a b x y r t : ℝ) (ha : |a-x| ≤ r)
    (hb : |y-b| ≤ r) (hc : |x-y| ≤ t) : |a-b| ≤ 2*r+t := by
  have v := abs_add_le (a-x) (x-y)
  have w := abs_add_le (a-y) (y-b)
  rw [sub_add_sub_cancel] at v w
  linarith

theorem tensorTrace (s : Finset ι) (t : Finset κ) (a : ι → ℝ) (b : κ → ℝ) :
    (∑ i ∈ s, a i)*(∑ j ∈ t, b j) = ∑ i ∈ s, ∑ j ∈ t, a i*b j := by
  rw [sum_mul]
  exact sum_congr rfl fun _ _ => mul_sum _ _ _

theorem traceRepeat (x : ℝ) (n : ℕ) :
    1 + (1+x)^n*x + ((1+x)^n-1) = (1+x)^(n+1) := by
  rw [pow_succ]
  ring

end Grounds

-- Angular score, concentration, zero mode.
theorem centerCov (s : Finset ι) (p a b : ι → ℝ) (m : ℝ)
    (ha : ∑ i ∈ s, p i*a i = 0) :
    (∑ i ∈ s, p i*a i*(b i-m)) = ∑ i ∈ s, p i*a i*b i := by
  simp_rw [mul_sub]
  rw [sum_sub_distrib, ← sum_mul, ha, zero_mul, sub_zero]

theorem weightedSpread (s : Finset ι) (p a : ι → ℝ) (hp : ∑ i ∈ s, p i = 1)
    (m : ℝ) (hm : ∑ i ∈ s, p i*a i = m) :
    (∑ i ∈ s, p i*(a i-m)^2) = (∑ i ∈ s, p i*(a i)^2) - m^2 := by
  simp_rw [show ∀ x y : ℝ, x*(y-m)^2 = x*y^2-x*y*(2*m)+x*m^2 by intros; ring]
  rw [sum_add_distrib, sum_sub_distrib, ← sum_mul, ← sum_mul, hm, hp]
  ring

theorem scoreGap (a l m : ℝ) (ha : 0 < a)
    (h : l^2*m^2 ≤ a*(1-m^2)) : m^2 ≤ a / (a+l^2) := by
  apply (le_div_iff₀ (by positivity : 0 < a+l^2)).mpr
  nlinarith

theorem scoreGapUnit (a l m : ℝ) (ha : 0 < a) (hl : 1 ≤ l^2)
    (h : l^2*m^2 ≤ a*(1-m^2)) : m^2 ≤ a / (a+1) := by
  apply (le_div_iff₀ (by positivity : 0 < a+1)).mpr
  nlinarith [mul_le_mul_of_nonneg_right hl (sq_nonneg m)]

theorem linearGap (a m : ℝ) (ha : 0 < a) (h : m^2 ≤ a/(a+1)) :
    m ≤ 1 - 1/(2*(a+1)) := by
  have p := (le_div_iff₀ (by positivity : 0 < a+1)).mp h
  rw [le_sub_comm, div_le_iff₀ (by positivity : 0 < 2*(a+1))]
  nlinarith [mul_nonneg (sq_nonneg (m-1)) (show 0 ≤ a+1 by linarith)]

theorem normalizedGap (a b c r : ℝ) (ha : 0 < a) (hc : 0 ≤ c)
    (h : b ≤ a*(1-c)) (hr : 0 ≤ r) :
    b/a*r ≤ (1-c)*r ∧ 1-c ≤ 1 := by
  have v : b/a ≤ 1-c := (div_le_iff₀ ha).mpr (by linarith)
  exact ⟨mul_le_mul_of_nonneg_right v hr, by linarith⟩

theorem eigenEnvelope (a b c d : ℝ) (ha : 0 < a) (hb : a/2 ≤ b)
    (hd : 0 ≤ d) (h : b*d ≤ c) : d ≤ 2*c/a := by
  apply (le_div_iff₀ ha).mpr
  nlinarith

theorem coreMass (a b : ℝ) (h : a+b = 1) (hb : b ≤ 1/8) : 7/8 ≤ a := by linarith

theorem coreMean (m t e : ℝ) (h : m+t = 0) (ht : t^2 ≤ e^2)
    (he : 0 ≤ e) (he' : e ≤ 1/8) : m^2 ≤ (1/8:ℝ)^2 := by
  rw [show m = -t by linarith]
  nlinarith [mul_self_le_mul_self he he']

theorem coreVariance (a b m : ℝ) (ha : 7/8 ≤ a) (hb : 7/8 ≤ b)
    (hm : m^2 ≤ (1/8:ℝ)^2) : 3/4 ≤ a*b-m^2 := by nlinarith

theorem dirichletIdentity (s : Finset ι) (a b : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, (a i*b j-a j*b i)^2) =
      2*((∑ i ∈ s, a i^2)*(∑ i ∈ s, b i^2)-(∑ i ∈ s, a i*b i)^2) := by
  simp_rw [show ∀ x y z w : ℝ, (x*w-z*y)^2 = x^2*w^2+y^2*z^2-x*y*(z*w)*2
    by intros; ring]
  simp_rw [sum_sub_distrib, sum_add_distrib, ← sum_mul, ← mul_sum]
  simp_rw [← sum_mul]
  ring

theorem lostMassGap (d a b m r : ℝ) (hd : 0 ≤ d) (hv : 3/4 ≤ a*b-m^2)
    (h : d*(a*b-m^2) ≤ 1-r) : r ≤ 1-3*d/4 := by nlinarith

theorem tailTrace (s : Finset ι) (p : ι → ℝ) (r : ℝ) (n : ℕ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hr : ∀ i ∈ s, p i ≤ r) :
    (∑ i ∈ s, p i^(n+1)) ≤ (∑ i ∈ s, p i)*r^n := by
  rw [sum_mul]
  apply sum_le_sum
  intro i hi
  rw [pow_succ, mul_comm]
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (hp i hi) (hr i hi) n) (hp i hi)

theorem loopPerron (p q a z : ℝ) (hp : p ≠ 0) (hq : q ≠ 0) :
    (p*a*q)*(z/(q*p)) = a*z := by
  field_simp

theorem independentIncrement (a b c d : ℝ) :
    (a*c-b*d)^2+(a*d+b*c)^2 = (a^2+b^2)*(c^2+d^2) := by ring

theorem splitMoment (p a b x : ℝ) :
    p*Real.exp (-a/2-b)*Real.exp ((a+b)/2+x) = p*Real.exp (x-b/2) := by
  rw [mul_assoc, ← Real.exp_add]
  congr 2
  ring

theorem badCounts (m n e r : ℝ) (hr : 0 < r) (h : m*r^2 ≤ e)
    (he : e ≤ n*r^2/16) : m ≤ n/16 := by
  apply le_of_mul_le_mul_right _ (show 0 < r^2 by positivity)
  nlinarith

theorem goodCuts (n a b : ℝ) (hn : 8 ≤ n) (ha : a ≤ n/16) (hb : b ≤ n/16) :
    n/2 ≤ n-2-2*a-2*b := by linarith

theorem exponentialTrade (r c : ℝ) (h : c ≤ r^2/32-1) :
    Real.exp (c-r^2/32) ≤ Real.exp (-1) := by rw [Real.exp_le_exp]; linarith

theorem residualRadius (d r b : ℝ) (hb : 0 < b) (h : b*d^2 ≤ r^2) :
    d^2 ≤ r^2/b := by rw [le_div_iff₀ hb]; linarith

-- Two paths, relabelling at a cut, product of parity biases.
def paths : List (ℝ × ℝ) → ℝ × ℝ
  | [] => (1, 0)
  | (u, v) :: t =>
    let z := paths t
    (u*z.1+v*z.2, v*z.1+u*z.2)

theorem parityTotal (s : List (ℝ × ℝ)) :
    (paths s).1+(paths s).2 = (s.map fun t => t.1+t.2).prod := by
  induction s with
  | nil => simp [paths]
  | cons x s h =>
    rcases x with ⟨u,v⟩
    simp only [paths, List.map_cons, List.prod_cons]
    rw [← h]
    ring

theorem parityDifference (s : List (ℝ × ℝ)) :
    (paths s).1-(paths s).2 = (s.map fun t => t.1-t.2).prod := by
  induction s with
  | nil => simp [paths]
  | cons x s h =>
    rcases x with ⟨u,v⟩
    simp only [paths, List.map_cons, List.prod_cons]
    rw [← h]
    ring

theorem parityQuotient (s : List (ℝ × ℝ)) :
    ((paths s).1-(paths s).2)/((paths s).1+(paths s).2) =
      (s.map fun t => (t.1-t.2)/(t.1+t.2)).prod := by
  rw [parityTotal, parityDifference]
  induction s with
  | nil => simp
  | cons x s h =>
    simp only [List.map_cons, List.prod_cons]
    rw [← h, div_mul_div_comm]

theorem signTest (a b f g : ℝ) (ha : 0 < a+b) (hf : 0 ≤ f) (hf' : f ≤ 1)
    (hg : 0 ≤ g) (hg' : g ≤ 1) :
    |(a*f+b*g)-(b*f+a*g)|/(a+b) ≤ |a-b|/(a+b) := by
  apply div_le_div_of_nonneg_right _ ha.le
  rw [show a*f+b*g-(b*f+a*g) = (a-b)*(f-g) by ring, abs_mul]
  exact mul_le_of_le_one_right (abs_nonneg _) (abs_le.mpr ⟨by linarith, by linarith⟩)

theorem ratioNonnegative (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    |a-b| ≤ a+b := abs_le.mpr ⟨by linarith, by linarith⟩

theorem cutRatio (a b c : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c)
    (h : c*a ≤ b) (h' : c*b ≤ a) :
    |a-b|/(a+b) ≤ (1-c)/(1+c) := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  rw [← abs_of_pos (show 0 < 1+c by positivity), ← abs_mul, abs_le]
  constructor <;> nlinarith

theorem pairedLower (a b c d l h : ℝ) (hl : 0 < l) (hh : 0 < h)
    (ha : l ≤ a) (hb : l ≤ b) (hc : 0 ≤ c) (hd : d ≤ h) (hc' : c ≤ h) :
    (l/h)^2*(c*d) ≤ a*b := by
  have x : c*d ≤ h*h := (mul_le_mul_of_nonneg_left hd hc).trans
    (mul_le_mul_of_nonneg_right hc' hh.le)
  have y : l*l ≤ a*b := mul_le_mul ha hb hl.le (hl.le.trans ha)
  rw [div_pow, div_mul_eq_mul_div, div_le_iff₀ (by positivity : 0 < h^2)]
  nlinarith [mul_le_mul_of_nonneg_left x (sq_nonneg l),
    mul_le_mul_of_nonneg_right y (sq_nonneg h)]

theorem ratioLimits (c : ℝ) (hc : 0 < c) (h : c ≤ 1) :
    0 ≤ (1-c)/(1+c) ∧ (1-c)/(1+c) < 1 := by
  constructor
  · exact div_nonneg (by linarith) (by linarith)
  · rw [div_lt_iff₀ (by positivity : 0 < 1+c)]
    linarith

theorem goodProduct (s : Finset ι) (x : ι → ℝ) (c : ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hc : ∀ i ∈ s, x i ≤ c) :
    (∏ i ∈ s, x i) ≤ c^s.card := by
  rw [← prod_const]
  exact prod_le_prod hx hc

theorem replicaProduct (s : Finset ι) (w a b : ι → ℝ) :
    (∑ i ∈ s, w i*a i)*(∑ j ∈ s, w j*b j) =
      ∑ i ∈ s, ∑ j ∈ s, w i*w j*(a i*b j) := by
  rw [tensorTrace]
  apply sum_congr rfl
  intro i _
  apply sum_congr rfl
  intro j _
  ring

theorem replicaAgreement (s : Finset ι) (q : ι → ℝ) (h : ∑ i ∈ s, q i = 1)
    (a : ι → ℝ) : ∑ i ∈ s, q i*a i = ∑ i ∈ s, ∑ j ∈ s, q i*q j*a i := by
  simp_rw [← sum_mul, ← mul_sum, h, mul_one]

theorem labelFactor (p a b d : ℝ) (hp : p ≠ 0) (ha : a ≠ 0)
    (hb : b ≠ 0) (hd : d ≠ 0) :
    ((p/d)*a*b)*p / (((p/d)*a)*((p/d)*b)) = d := by field_simp

theorem productLabel (x y p q : ℝ) (hp : p ≠ 0) (hq : q ≠ 0) :
    (x*y)/(p*q) = (x/p)*(y/q) := by field_simp

theorem commonCorrection (p a b x y : ℝ) (ha : a ≠ 0) (hb : b ≠ 0) :
    p*(x/a)*(y/b) = p*x*y/(a*b) := by field_simp

theorem correctionSymmetric (s : Finset ι) (p : ι → ℝ) (a b : ℝ) :
    (∑ i ∈ s, p i*a*b) = (∑ i ∈ s, p i)*a*b := by simp_rw [sum_mul]

theorem densityTV (p q a : ℝ) (hq : 0 ≤ q)
    (ha' : a ≤ 1) (h : q ≤ a*p ∨ p ≤ a*q) :
    (1-a)*p ≤ |p-q| := by
  rcases h with l|l
  · exact le_trans (by nlinarith : (1-a)*p ≤ p-q) (le_abs_self _)
  · have k : p ≤ q := by nlinarith
    exact le_trans (by nlinarith : (1-a)*p ≤ -(p-q)) (neg_le_abs _)

theorem weightBad (p q a : ℝ) (h : q ≤ a*p) : p*(1-a) ≤ p-q := by linarith

theorem densityUpperTransfer (p q a : ℝ) (hp : 0 < p) (hq : 0 < q)
    (h : q ≤ p*Real.exp (-a)) : a ≤ Real.log (p/q) := by
  rw [Real.log_div hp.ne' hq.ne']
  have v := Real.log_le_log hq h
  rw [Real.log_mul hp.ne' (Real.exp_pos _).ne', Real.log_exp] at v
  linarith

theorem scoreProjection (a b c d : ℝ) (v : ℝ)
    (ha : |a| ≤ v) (hb : |b| ≤ v) (hc : |c| ≤ v) (hd : |d| ≤ v) :
    |a+b-c-d| ≤ 4*v := by
  rw [abs_le] at *
  constructor <;> linarith

theorem scoreDensity (p f a b q u c d : ℝ)
    (hp : p ≠ 0) (hf : f ≠ 0) (ha : a ≠ 0) (hb : b ≠ 0)
    (hq : q ≠ 0) (hu : u ≠ 0) (hc : c ≠ 0) (hd : d ≠ 0) :
    Real.log (p*f/(a*b))-Real.log (q*u/(c*d)) =
      Real.log (p/q)+Real.log (f/u)-Real.log (a/c)-Real.log (b/d) := by
  repeat' rw [Real.log_div (by first | assumption | exact mul_ne_zero (by assumption) (by assumption))
    (by first | assumption | exact mul_ne_zero (by assumption) (by assumption))]
  repeat' rw [Real.log_mul (by assumption) (by assumption)]
  ring

theorem tvTensor (a b c d : ℝ) (ha : 0 ≤ a) (hd : 0 ≤ d) :
    |a*b-c*d| ≤ a*|b-d|+|a-c| *d := by
  rw [show a*b-c*d = a*(b-d)+(a-c)*d by ring]
  apply le_trans (abs_add_le _ _)
  rw [abs_mul, abs_mul, abs_of_nonneg ha, abs_of_nonneg hd]

theorem tensorError (p r q n : ℝ) (hr : 0 ≤ r)
    (hq : 0 ≤ q) (hn : 0 ≤ n) (h : p ≤ n*r) : p+q ≤ (n+1)*(r+q) := by nlinarith

-- Matching ordinary walls. The normalization of loop probabilities cancels.
theorem loopTilt (z w x y : ℝ) (hz : 0 < z) (hw : 0 < w) :
    Real.log (Real.exp x / z)-Real.log (Real.exp y / w) =
      x-y-(Real.log z-Real.log w) := by
  rw [Real.log_div (Real.exp_pos _).ne' hz.ne', Real.log_div (Real.exp_pos _).ne' hw.ne',
    Real.log_exp, Real.log_exp]
  ring

theorem loopEntropy (s : Finset ι) (p q v : ι → ℝ) (c : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hq : ∑ i ∈ s, q i = 1) :
    (∑ i ∈ s, (p i-q i)*(v i-c)) = ∑ i ∈ s, (p i-q i)*v i := by
  simp_rw [mul_sub]
  rw [sum_sub_distrib, ← sum_mul, sum_sub_distrib, hp, hq]
  ring

theorem constantCenter (p q v a : ℝ) (h : |v| ≤ a) :
    (p-q)*v ≤ |p-q| *a := by
  refine (le_abs_self _).trans ?_
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left h (abs_nonneg _)

theorem tiltMarginal (s : Finset ι) (t : Finset κ) (p : ι → κ → ℝ)
    (u : κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, p i j*u j) = ∑ j ∈ t, (∑ i ∈ s, p i j)*u j := by
  rw [sum_comm]
  simp_rw [sum_mul]

theorem strictKL (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    0 ≤ (p-q)*(Real.log p-Real.log q) := by
  rcases le_total p q with h|h
  · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr h) (sub_nonpos.mpr (Real.log_le_log hp h))
  · exact mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr (Real.log_le_log hq h))

theorem entropyCost (j d n o v : ℝ) (hj : d ≤ j) (h : j ≤ n*o*v)
    (hn : 0 < n) (ho : 0 < o) : d/(n*o) ≤ v := by
  rw [div_le_iff₀ (by positivity : 0 < n*o)]
  linarith

-- Fixed electric kernel comparison, then the obstruction from adjacent links.
theorem temporalDiff (a b c d : ℝ) (hab : |a-b| ≤ c) (hd : c ≤ d) :
    (a-b)^2 ≤ d^2 := by
  have p := mul_self_le_mul_self (abs_nonneg _) (hab.trans hd)
  rw [← sq, sq_abs, ← sq] at p
  exact p

theorem pointSum (s : Finset ι) (x : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, (x i-x j)^2) =
      2*((s.card:ℝ)*(∑ i ∈ s, x i^2)-(∑ i ∈ s, x i)^2) := by
  have h := dirichletIdentity s x (fun _ => 1)
  simpa [mul_one, one_mul, mul_comm] using h

theorem timeCauchy (s : Finset ι) (x : ι → ℝ) :
    (∑ i ∈ s, x i)^2 ≤ (s.card:ℝ)*(∑ i ∈ s, x i^2) := by
  have h : 0 ≤ ∑ i ∈ s, ∑ j ∈ s, (x i-x j)^2 :=
    sum_nonneg fun i _ => sum_nonneg fun j _ => sq_nonneg _
  rw [pointSum] at h
  linarith

theorem heightBound (d e l m : ℝ) (he : 0 ≤ e) (hm : 2*m ≤ l)
    (h : d^2 ≤ m*(2*e)) : d^2 ≤ l*e := by nlinarith

theorem neighbourRadius (a b c d e r : ℝ)
    (ha : |a-b| ≤ d) (hb : |b-c| ≤ e) (hc : |c-r| ≤ d) :
    |a-r| ≤ 2*d+e := moveBound a r b c d e ha hc hb

theorem kernelDomain (a b c d : ℝ) (ha : 0 < a) (hb : a ≤ b)
    (hc : c ≤ d) : a*Real.exp c ≤ b*Real.exp d := by
  exact mul_le_mul hb (Real.exp_le_exp.mpr hc) (Real.exp_pos _).le (ha.le.trans hb)

theorem lossPerStep (a b : ℝ) (ha : 0 < a) (h : a ≤ b) :
    1 ≤ b/a := by rw [le_div_iff₀ ha]; linarith

theorem momentNorm (z a b : ℝ)
    (n : ℕ) :
    z*b^n/a^n = z*(b/a)^n := by
  rw [div_pow, mul_div_assoc]

theorem kernelEstimate (m s a b : ℝ)
    (h : m*Real.exp a ≤ b) (hs : b ≤ s) : m ≤ s*Real.exp (-a) := by
  rw [Real.exp_neg, ← div_eq_mul_inv]
  exact (le_div_iff₀ (Real.exp_pos _)).mpr (h.trans hs)

theorem mismatchProbability (p b v r : ℝ) (hr : 0 < r) (h : r*p ≤ b+v) :
    p ≤ (b+v)/r := by rw [le_div_iff₀ hr]; linarith

theorem twoReplicaBudget (w e q u : ℝ) (he : w ≤ 2*e+q) (hu : 0 < u) :
    w/u ≤ (2*e+q)/u := by exact div_le_div_of_nonneg_right he hu.le

theorem returnBound (p q a r t : ℝ) (hr : 0 ≤ r) (hp : p ≤ r*q+a)
    (hq : q ≤ t) : p ≤ r*t+a := by nlinarith

theorem orientedFace (x y a b : ℝ) :
    x*y+a*b-x*b-a*y = (x-a)*(y-b) := by ring

theorem crossFactor (x y a b l r m s z : ℝ) :
    (l+m+z*x*y)+(r+s+z*a*b)-(l+s+z*x*b)-(r+m+z*a*y) =
      z*(x-a)*(y-b) := by ring

theorem capCoordinate (t u : ℝ) (ht : |t| ≤ 1) (h : 1-t^2 < u) : 1-|t| < u := by
  have p := mul_le_mul_of_nonneg_left ht (abs_nonneg t)
  rw [← sq, sq_abs] at p
  linarith

theorem capConstants : (24:ℝ)*(7/4)*3/512 = 126/512 ∧ (126:ℝ)/512 < 1/4 := by norm_num

theorem capTail (p q : ℝ) (hq : 0 < q) (h : 512*p ≤ 126*q) :
    p/q < 1/4 := by rw [div_lt_iff₀ hq]; linarith

theorem tangentProjection (p a r : ℝ) (hr : 0 < r) (hp : 0 < p)
    (h : a ≤ p*r/2) : a/(p*r) ≤ 1/2 := by
  rw [div_le_iff₀ (by positivity : 0 < p*r)]
  linarith

theorem singleTrial (p q : ℝ) (hp : 3/4 ≤ p) (hq : 1/2 ≤ q) :
    3/8 ≤ p*q := by nlinarith

theorem twoTrials (p q : ℝ) (hp : 3/8 ≤ p) (hq : 3/8 ≤ q) :
    9/64 ≤ p*q := by nlinarith

theorem boxScale (p q a : ℝ) (ha : 0 < a)
    (hp : 1/(16*a) ≤ p) (hq : p/(16*a) ≤ q) : 1/256 ≤ a^2*q := by
  rw [div_le_iff₀ (by positivity : 0 < 16*a)] at hp hq
  nlinarith [mul_le_mul_of_nonneg_right hq ha.le]

theorem boxUnion (p q : ℝ) (hp : 9/64 ≤ p) (h : p ≤ 4*q) : 9/256 ≤ q := by linarith

theorem oneMinusDamp (x : ℝ) (hx : 0 ≤ x) :
    x/(1+x) ≤ 1-Real.exp (-x) := by
  rw [Real.exp_neg, div_le_iff₀ (by positivity : 0 < 1+x)]
  have k : (1+x)*(Real.exp x)⁻¹ ≤ 1 := by
    rw [← div_eq_mul_inv, div_le_iff₀ (Real.exp_pos _)]
    linarith [Real.add_one_le_exp x]
  linarith

theorem crossTV (v a : ℝ) (ha : 9/256 ≤ a) (hv : a*(1/1025) ≤ 2*v) :
    9/(512*1025) ≤ v := by linarith

theorem productTV (v a b c : ℝ) (h : v ≤ a+b+c) (hb : b ≤ a) (hc : c ≤ a) :
    v/3 ≤ a := by linarith

theorem hellingerFactors (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (Real.sqrt x-Real.sqrt y)*(Real.sqrt x+Real.sqrt y) = x-y := by
  rw [mul_comm, ← sq_sub_sq, Real.sq_sqrt hx, Real.sq_sqrt hy]

theorem affinityDeficit (a r d : ℝ) (hd : d/3 ≤ r) (hd' : 0 ≤ d)
    (h : r^2 ≤ 1-a^2) : a ≤ 1-d^2/18 := by
  nlinarith [sq_nonneg (a-1), mul_self_le_mul_self (show 0 ≤ d/3 by linarith) hd]

theorem finiteDeficit : (16:ℝ)/10^12 < (9/(512*1025))^2/18 := by norm_num

theorem peelPair (s : Finset ι) (p a b : ι → ℝ) (r : ℝ)
    (h : ∀ i ∈ s, p i ≤ r*(a i*b i)) :
    (∑ i ∈ s, p i) ≤ r*(∑ i ∈ s, a i*b i) := by
  rw [mul_sum]
  exact sum_le_sum h

theorem squareSum (s : Finset ι) (a : ι → ℝ) (ha : ∀ i ∈ s, 0 ≤ a i) :
    (∑ i ∈ s, Real.sqrt (a i))^2 ≤ (s.card : ℝ)*(∑ i ∈ s, a i) := by
  have h := timeCauchy s (fun i => Real.sqrt (a i))
  rw [sum_congr rfl (fun i hi => Real.sq_sqrt (ha i hi))] at h
  exact h

theorem rankAffinity (a s r : ℝ) (hs : s^2 ≤ r) :
    (a*s)^2 ≤ a^2*r := by rw [mul_pow]; exact mul_le_mul_of_nonneg_left hs (sq_nonneg a)

theorem affBad (a r t : ℝ) (h : a ≤ r*Real.exp (-t)) :
    a*Real.exp t ≤ r := by
  rw [Real.exp_neg, ← div_eq_mul_inv] at h
  exact (le_div_iff₀ (Real.exp_pos _)).mp h

theorem sphericalCost (k : ℕ) :
    k*(8*k)*(16*k) = 128*k^3 := by ring

theorem flatCost (l y : ℝ) (hl : 0 < l) (hy : y ≤ 1/l^2) :
    8*l*y ≤ 8/l := by
  rw [le_div_iff₀ hl]
  rw [le_div_iff₀ (by positivity : 0 < l^2)] at hy
  nlinarith

theorem reciprocalMomentum (l t b v : ℝ) (hl : l ≠ 0) (ht : t ≠ 0)
    (hb : b ≠ 0) (hv : v ≠ 0) :
    1 / (2*b*v/(t*l^2)) = t*l^2/(2*b*v) := by field_simp

theorem momentumCube (x t : ℝ) (hx : x ≠ 0) : x*(t/x) = t := by field_simp

theorem colorPower (x : ℝ) : (x^2)^3 = x^6 := by ring

theorem conformalDifference (x : ℝ) :
    (1+3*x)-2*(1+3*x^2)+(1+3*x^3) = 3*x*(1-x)^2 := by ring

theorem positiveDifference (x : ℝ) (hx : 0 < x) (hu : x < 1) :
    0 < 3*x*(1-x)^2 := by have h : 0 < 1-x := by linarith
                          positivity

theorem mixedSlope (p q a b : ℝ) :
    (p+q)*(p*a^2+q*b^2)-(p*a+q*b)^2 = p*q*(a-b)^2 := by ring

theorem bareConversion (x a y : ℝ) (hx : x ≠ 0) (ha : a ≠ 0) (hy : y ≠ 0) :
    (1/x)/(a/y)^2 = y^2/(a^2*x) := by field_simp


-- SU(2) transverse seam comparison. Quaternions in real coordinates.
theorem quaternionCommutator (a b c d e f g h : ℝ) :
    ((a*e-b*f-c*g-d*h)-(e*a-f*b-g*c-h*d))^2
    + ((a*f+b*e+c*h-d*g)-(e*b+f*a+g*d-h*c))^2
    + ((a*g+c*e+d*f-b*h)-(e*c+g*a+h*b-f*d))^2
    + ((a*h+d*e+b*g-c*f)-(e*d+h*a+f*c-g*b))^2 =
      4*((c*h-d*g)^2+(d*f-b*h)^2+(b*g-c*f)^2) := by ring

theorem seamContraction (b c d f g h u : ℝ) (hu : u^2 ≤ 1) :
    (u*c*h-u*d*g)^2+(u*d*f-u*b*h)^2+(u*b*g-u*c*f)^2 ≤
    (c*h-d*g)^2+(d*f-b*h)^2+(b*g-c*f)^2 := by
  calc
    _ = u^2*((c*h-d*g)^2+(d*f-b*h)^2+(b*g-c*f)^2) := by ring
    _ ≤ _ := mul_le_of_le_one_left (by positivity) hu

theorem minLayer (p l v w : ℝ) (hl : 0 < l) (hp : 0 ≤ p)
    (hv : v ≤ w/l) : l*(2*p*v)/2 ≤ p*w := by
  rw [le_div_iff₀ hl] at hv
  nlinarith [mul_le_mul_of_nonneg_left hv hp]

theorem seamCost (l p a b v : ℝ) (hl : 0 < l)
    (ha : a^2 ≤ b) (hb : b ≤ 2*p*v/l) : l*a^2/2 ≤ p*v := by
  have h := (le_div_iff₀ hl).mp (ha.trans hb)
  linarith

theorem seamJump (a b c : ℝ) (hc : |c| ≤ |a|+|b|) :
    c^2 ≤ 2*a^2+2*b^2 := by
  have h := mul_self_le_mul_self (abs_nonneg _) hc
  rw [← sq, sq_abs] at h
  nlinarith [sq_nonneg (|a|-|b|), sq_abs a, sq_abs b]

theorem seamJumpSum (l p v a b j : ℝ) (ha : a ≤ 2*l^2*v) (hb : b ≤ 4*p^2*v)
    (hj : j ≤ 2*a+2*b) : j ≤ (4*l^2+8*p^2)*v := by linarith

theorem stepAlongPath (d l n : ℝ) (hn : 0 < n) (hl : l^2 ≤ d) :
    n*(l/n)^2 ≤ d/n := by
  rw [div_pow]
  field_simp
  exact hl

theorem ballInflation (a b r : ℝ) (hb : 0 ≤ b) (h : b ≤ a+4*r) :
    b^2 ≤ 2*a^2+32*r^2 := by
  nlinarith [mul_self_le_mul_self hb h, sq_nonneg (a-4*r)]

theorem powerLoss (t : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1) (n : ℕ) :
    1-t^n ≤ (n:ℝ)*(1-t) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    have h : t^n ≤ 1 := pow_le_one₀ ht hu
    nlinarith [mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hu)]

theorem oneStepGap (t g : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1) (n : ℕ)
    (h : 3*g/4 ≤ 1-t^(n+2)) : 3*g/(4*((n:ℝ)+2)) ≤ 1-t := by
  have k := powerLoss t ht hu (n+2)
  push_cast at k
  rw [div_le_iff₀ (by positivity : 0 < 4*((n:ℝ)+2))]
  nlinarith

theorem balanceExponent (a d b x : ℝ) (hx : x ≠ 0) (h : a = x^2*d*b) :
    a*d/x = x*d^2*b := by rw [h]; field_simp

theorem balanceSquare (a d b x : ℝ) (h : a = x^2*d*b) :
    (x*d^2*b)^2 = a*d^3*b := by rw [h]; ring

theorem powerBudget (d b l m : ℝ)
    (hm : 0 ≤ m) (h : d^3*b ≤ l) : d^3*b+m*d^3*b ≤ l+m*l := by
  nlinarith

theorem reverseSmall (r : ℝ) (hr : 0 ≤ r) (hu : r ≤ 1) :
    (1-r)/(1+r) ≤ 1-r/2 := by
  rw [div_le_iff₀ (by positivity : 0 < 1+r)]
  nlinarith

end Potential218

#print axioms Potential218.rel
#print axioms Potential218.relDouble
#print axioms Potential218.relSingle
#print axioms Potential218.realizeDouble
#print axioms Potential218.realizeSingle
#print axioms Potential218.doubleFiber
#print axioms Potential218.translateSheet
#print axioms Potential218.translatedRel
#print axioms Potential218.doubledResidual
#print axioms Potential218.simpleResidual
#print axioms Potential218.doubleMove
#print axioms Potential218.noSheetCollision
#print axioms Potential218.moveBound
#print axioms Potential218.tensorTrace
#print axioms Potential218.traceRepeat
#print axioms Potential218.centerCov
#print axioms Potential218.weightedSpread
#print axioms Potential218.scoreGap
#print axioms Potential218.scoreGapUnit
#print axioms Potential218.linearGap
#print axioms Potential218.normalizedGap
#print axioms Potential218.eigenEnvelope
#print axioms Potential218.coreMass
#print axioms Potential218.coreMean
#print axioms Potential218.coreVariance
#print axioms Potential218.dirichletIdentity
#print axioms Potential218.lostMassGap
#print axioms Potential218.tailTrace
#print axioms Potential218.loopPerron
#print axioms Potential218.independentIncrement
#print axioms Potential218.splitMoment
#print axioms Potential218.badCounts
#print axioms Potential218.goodCuts
#print axioms Potential218.exponentialTrade
#print axioms Potential218.residualRadius
#print axioms Potential218.paths
#print axioms Potential218.parityTotal
#print axioms Potential218.parityDifference
#print axioms Potential218.parityQuotient
#print axioms Potential218.signTest
#print axioms Potential218.ratioNonnegative
#print axioms Potential218.cutRatio
#print axioms Potential218.pairedLower
#print axioms Potential218.ratioLimits
#print axioms Potential218.goodProduct
#print axioms Potential218.replicaProduct
#print axioms Potential218.replicaAgreement
#print axioms Potential218.labelFactor
#print axioms Potential218.productLabel
#print axioms Potential218.commonCorrection
#print axioms Potential218.correctionSymmetric
#print axioms Potential218.densityTV
#print axioms Potential218.weightBad
#print axioms Potential218.densityUpperTransfer
#print axioms Potential218.scoreProjection
#print axioms Potential218.scoreDensity
#print axioms Potential218.tvTensor
#print axioms Potential218.tensorError
#print axioms Potential218.loopTilt
#print axioms Potential218.loopEntropy
#print axioms Potential218.constantCenter
#print axioms Potential218.tiltMarginal
#print axioms Potential218.strictKL
#print axioms Potential218.entropyCost
#print axioms Potential218.temporalDiff
#print axioms Potential218.pointSum
#print axioms Potential218.timeCauchy
#print axioms Potential218.heightBound
#print axioms Potential218.neighbourRadius
#print axioms Potential218.kernelDomain
#print axioms Potential218.lossPerStep
#print axioms Potential218.momentNorm
#print axioms Potential218.kernelEstimate
#print axioms Potential218.mismatchProbability
#print axioms Potential218.twoReplicaBudget
#print axioms Potential218.returnBound
#print axioms Potential218.orientedFace
#print axioms Potential218.crossFactor
#print axioms Potential218.capCoordinate
#print axioms Potential218.capConstants
#print axioms Potential218.capTail
#print axioms Potential218.tangentProjection
#print axioms Potential218.singleTrial
#print axioms Potential218.twoTrials
#print axioms Potential218.boxScale
#print axioms Potential218.boxUnion
#print axioms Potential218.oneMinusDamp
#print axioms Potential218.crossTV
#print axioms Potential218.productTV
#print axioms Potential218.hellingerFactors
#print axioms Potential218.affinityDeficit
#print axioms Potential218.finiteDeficit
#print axioms Potential218.peelPair
#print axioms Potential218.squareSum
#print axioms Potential218.rankAffinity
#print axioms Potential218.affBad
#print axioms Potential218.sphericalCost
#print axioms Potential218.flatCost
#print axioms Potential218.reciprocalMomentum
#print axioms Potential218.momentumCube
#print axioms Potential218.colorPower
#print axioms Potential218.conformalDifference
#print axioms Potential218.positiveDifference
#print axioms Potential218.mixedSlope
#print axioms Potential218.bareConversion
#print axioms Potential218.quaternionCommutator
#print axioms Potential218.seamContraction
#print axioms Potential218.minLayer
#print axioms Potential218.seamCost
#print axioms Potential218.seamJump
#print axioms Potential218.seamJumpSum
#print axioms Potential218.stepAlongPath
#print axioms Potential218.ballInflation
#print axioms Potential218.powerLoss
#print axioms Potential218.oneStepGap
#print axioms Potential218.balanceExponent
#print axioms Potential218.balanceSquare
#print axioms Potential218.powerBudget
#print axioms Potential218.reverseSmall
