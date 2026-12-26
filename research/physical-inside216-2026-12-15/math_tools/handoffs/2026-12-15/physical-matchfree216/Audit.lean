import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalar and finite-sum portions of EM. Geometry, Gaussian laws and limits are in the text. -/
noncomputable section
namespace MatchFree216
open Finset
variable {ι κ : Type*}

-- Four values of an open log kernel.
def rect (a b c d : ℝ) : ℝ := a+b-c-d

theorem separateTerms (a b c d x y u v : ℝ) :
    rect (a+x+u) (b+y+v) (c+y+u) (d+x+v) = rect a b c d := by
  unfold rect
  ring

theorem rankedRect (x y u v l : ℝ) :
    rect (l*x*u) (l*y*v) (l*y*u) (l*x*v) = l*(x-y)*(u-v) := by
  unfold rect
  ring

theorem finiteMixed (s : Finset ι) (x y u v l : ι → ℝ) :
    rect (∑ i ∈ s, l i*x i*u i) (∑ i ∈ s, l i*y i*v i)
      (∑ i ∈ s, l i*y i*u i) (∑ i ∈ s, l i*x i*v i) =
      ∑ i ∈ s, l i*(x i-y i)*(u i-v i) := by
  unfold rect
  rw [← sum_add_distrib, ← sum_sub_distrib, ← sum_sub_distrib]
  exact sum_congr rfl (fun i _ => rankedRect _ _ _ _ _)

theorem oppositeOrientations (x y u v a : ℝ) :
    rect (-a*(x-u)^2/2) (-a*(y-v)^2/2)
      (-a*(y-u)^2/2) (-a*(x-v)^2/2) = a*(x-y)*(u-v) := by
  unfold rect
  ring

-- True two-arm residuals. The symmetric mode has precision 1/(1+c).
theorem precisionRowSum (c : ℝ) (hc : 0 ≤ c) (h : c < 1) :
    1/(1-c^2)-c/(1-c^2) = 1/(1+c) := by
  have a : 1-c^2 ≠ 0 := by nlinarith
  have b : 1+c ≠ 0 := by linarith
  field_simp
  ring

theorem symmetricCost (x y z c : ℝ) (hc : 0 ≤ c) (h : c < 1) :
    ((x-z)^2+(y-z)^2-2*c*(x-z)*(y-z))/(2*(1-c^2)) =
    (x^2+y^2-2*c*x*y)/(2*(1-c^2))+(z^2-z*(x+y))/(1+c) := by
  have a : 1-c^2 ≠ 0 := by nlinarith
  have b : 1+c ≠ 0 := by linarith
  field_simp
  ring

theorem externalSquare (v w j : ℝ) :
    j*(v+w)^2/2-j*v^2/2-j*w^2/2=j*v*w := by ring

theorem uInterval (c : ℝ) (hc : 0 ≤ c) (h : c ≤ 1) :
    1/2 ≤ 1/(1+c) ∧ 1/(1+c) ≤ 1 := by
  have hd : 0 < 1+c := by linarith
  constructor
  · exact (le_div_iff₀ hd).mpr (by linarith)
  · exact (div_le_iff₀ hd).mpr (by linarith)

theorem normalExponent (u b z s : ℝ) :
    -z^2/2-s*(2*b*u*(b+z)) =
    -(z+2*s*u*b)^2/2 - (4*s*u*(1-s*u))*b^2/2 := by ring

theorem halfTilt (u b : ℝ) (l : 1/2 ≤ u) (h : u ≤ 1) :
    0 ≤ 2*u*b^2 - (4*u^2*b^2)/2 := by
  have t : 0 ≤ u*(1-u) := mul_nonneg (by linarith) (by linarith)
  nlinarith [mul_nonneg t (sq_nonneg b)]

theorem traceScale (u x : ℝ) (l : 1/2 ≤ u) (h : u ≤ 1) :
    x^2 ≤ 2*u*x^2 ∧ 2*u*x^2 ≤ 2*x^2 := by
  constructor
  · nlinarith [mul_le_mul_of_nonneg_right l (sq_nonneg x)]
  · nlinarith [mul_le_mul_of_nonneg_right h (sq_nonneg x)]

theorem varianceDominance (u x : ℝ) (h : 1/2 ≤ u) :
    2*u*x^2 ≤ 4*u^2*x^2 := by
  have t : 2*u ≤ 4*u^2 := by nlinarith
  exact mul_le_mul_of_nonneg_right t (sq_nonneg x)

def tilt (s u : ℝ) := 4*s*u*(1-s*u)

theorem tiltComplement (s u : ℝ) : 1-tilt s u = (1-2*s*u)^2 := by
  unfold tilt
  ring

theorem tiltUpper (s u : ℝ) : tilt s u ≤ 1 := by
  linarith [tiltComplement s u, sq_nonneg (1-2*s*u)]

theorem halfTiltLower (u : ℝ) (l : 1/2 ≤ u) (h : u ≤ 1) :
    3/4 ≤ tilt (1/2) u := by
  unfold tilt
  nlinarith [mul_nonneg (sub_nonneg.mpr l) (sub_nonneg.mpr h)]

theorem fullTiltLower (u : ℝ) (l : 1/2 ≤ u) (h : u ≤ 1) :
    8/9 ≤ tilt (2/3) u := by
  unfold tilt
  nlinarith [mul_nonneg (sub_nonneg.mpr l) (sub_nonneg.mpr h)]

theorem fullTiltOptimal (s : ℝ) :
    min (tilt s (1/2)) (tilt s 1) ≤ 8/9 := by
  unfold tilt
  rcases le_total s (2/3 : ℝ) with a|a
  · exact min_le_of_left_le (by nlinarith)
  · exact min_le_of_right_le (by nlinarith)

theorem finiteTiltLower (s : Finset ι) (u b : ι → ℝ)
    (hu : ∀ i ∈ s, 1/2 ≤ u i ∧ u i ≤ 1) :
    (8/9)*∑ i ∈ s, b i ^ 2 ≤ ∑ i ∈ s, tilt (2/3) (u i)*b i ^ 2 := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  exact mul_le_mul_of_nonneg_right
    (fullTiltLower (u i) (hu i hi).1 (hu i hi).2) (sq_nonneg _)

theorem sharpTwoRows (u : ℝ) :
    (1+2*u)^2/(3*(1+2*u^2))-8/9 = (1-2*u)^2/(9*(1+2*u^2)) * (-1) +
      (8/9)*(u-1/2)/(1+2*u^2) := by
  have h : 0 < 1+2*u^2 := by positivity
  field_simp
  ring

theorem sharpEndpoint :
    (1+2*((1:ℝ)/2))^2/(3*(1+2*(1/2)^2)) = 8/9 := by norm_num

theorem scalarInfo (x : ℝ) (hx : 0 ≤ x) :
    x/(1+x) ≤ Real.log (1+x) ∧ Real.log (1+x) ≤ x := by
  have h : 0 < 1 + x := by linarith
  constructor
  · have a : x/(1+x) = 1-(1+x)⁻¹ := by
      field_simp
      ring
    rw [a]
    exact Real.one_sub_inv_le_log_of_pos h
  · linarith [Real.log_le_sub_one_of_pos h]

theorem traceInfo (s : Finset ι) (x : ι → ℝ) (hx : ∀ i ∈ s, 0 ≤ x i) :
    ∑ i ∈ s, x i/(1+x i) ≤ ∑ i ∈ s, Real.log (1+x i) ∧
      ∑ i ∈ s, Real.log (1+x i) ≤ ∑ i ∈ s, x i := by
  exact ⟨sum_le_sum (fun i hi => (scalarInfo _ (hx i hi)).1),
    sum_le_sum (fun i hi => (scalarInfo _ (hx i hi)).2)⟩

theorem traceProduct (s : Finset ι) (x : ι → ℝ) (hx : ∀ i, 0 ≤ x i) :
    1 + ∑ i ∈ s, x i ≤ ∏ i ∈ s, (1+x i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    rw [sum_insert hi, prod_insert hi]
    have h : 0 ≤ ∑ j ∈ s, x j := sum_nonneg fun j _ => hx j
    have t := mul_le_mul_of_nonneg_left ih (show 0 ≤ 1+x i by linarith [hx i])
    nlinarith [mul_nonneg (hx i) h]

theorem capLarge (l : ℝ) (hl : 1 ≤ l) : min 1 (l^2) = (1:ℝ) := by
  exact min_eq_left (by nlinarith)

theorem capNormal (x : ℝ) (hx : 0 ≤ x) :
    (x+1/(1+x))^2 ≤ x^2+3 := by
  have h : 0 < 1+x := by linarith
  field_simp
  nlinarith [sq_nonneg x]

-- Fourier blocks, local completion and a one-coordinate Schur complement.
theorem modeShift (x a m r e : ℝ) (hr : r ≠ 0) (h : r^2=m^2+e) :
    (x-m*a)^2+e*a^2=(r*a-m*x/r)^2+e*x^2/r^2 := by
  field_simp
  linear_combination -(r^2*a^2-x^2)*h

theorem modeNorm (l m r e : ℝ) (h : r^2=m^2+e) :
    e*l^2+(m*l)^2 = (r*l)^2 := by
  linear_combination -l^2*h

theorem fixedRoad (x a m r t : ℝ) (hr : r ≠ 0) (ht : t ≠ 0) :
    r*a-m*x/r+(m/t)*(t*x/r)=r*a := by field_simp; ring

theorem gradientGauge (a l g m : ℝ) : m*(a+g)-(l+m*g)=m*a-l := by ring

theorem localComplete (x v d m : ℝ) (hm : 0 < m) :
    x^2+(d*x+v)^2/m = v^2/(m+d^2)+(1+d^2/m)*(x+d*v/(m+d^2))^2 := by
  have h : 0 < m+d^2 := by positivity
  field_simp
  ring

theorem dualComplete (v f d m : ℝ) (hm : 0 < m) :
    (f-d*v)^2+m*v^2 = m*f^2/(m+d^2)+(m+d^2)*(v-d*f/(m+d^2))^2 := by
  have h : 0 < m+d^2 := by positivity
  field_simp
  ring

theorem dualTest (v f d m : ℝ) (hm : 0 < m) :
    m*f^2/(m+d^2) ≤ (f-d*v)^2+m*v^2 := by
  rw [dualComplete v f d m hm]
  exact le_add_of_nonneg_right (by positivity)

theorem extraCondition (x c d : ℝ) (hd : 0 < d) : x-c^2/d ≤ x :=
  sub_le_self _ (by positivity)

theorem fluxPenalty (s : Finset ι) (x : ι → ℝ) (h : 0 < (s.card : ℝ)) :
    (∑ i ∈ s, x i)^2/(s.card : ℝ) ≤ ∑ i ∈ s, x i^2 := by
  apply (div_le_iff₀ h).mpr
  rw [mul_comm]
  simpa using sum_mul_sq_le_sq_mul_sq s (fun _ => (1 : ℝ)) x


-- One-dimensional chains in the coordinate z = exp(alpha).
theorem spectralMass (z : ℝ) (hz : 0 < z) :
    z+1/z-2=(z-1)^2/z := by field_simp; ring

theorem chainRecurrence (a b z : ℝ) (hz : z ≠ 0) :
    (2+(z+1/z-2))*(a+b)=(a*z+b/z)+(a/z+b*z) := by
  field_simp
  ring

theorem neumannLast (z : ℝ) (hz : z ≠ 0) : z+1=z/z+z := by
  rw [div_self hz]
  ring

theorem fluxUnit (a b : ℝ) (h : a-b ≠ 0) :
    a/(a-b)-b/(a-b)=1 := by rw [← sub_div, div_self h]

theorem neumannFirst (d w x y : ℝ)
    (h : (2+d)*x=w+y) (hu : w-x=1) : (1+d)*x-y=1 := by linarith

theorem neumannEnd (d x y : ℝ) (h : (2+d)*x=x+y) : (1+d)*x-y=0 := by linarith

theorem intervalAdjoint (a b c d : ℝ) :
    (2*a-b-c)-(2*c-a-d) = 2*(a-c)-(b-a)-(c-d) := by ring

theorem intervalLeft (a b c : ℝ) : (a-b)-(2*b-a-c)=2*(a-b)-(b-c) := by ring

theorem firstOrderInc (x y z : ℝ) (hx : x-y=z) : y=x-z := by linarith

theorem sideCorrection (t u v : ℝ) : t+(u-t)+v=u+v := by ring

theorem matchCornerSum (s : Finset ι) (f g : ι → ℝ) (x : ℝ)
    (h : ∑ i ∈ s, f i=x) :
    x+∑ i ∈ s, (g i-f i)=∑ i ∈ s, g i := by
  rw [sum_sub_distrib, h]
  ring

theorem matchCornerBlocks (s : Finset ι) (t : Finset κ)
    (u v : ι → ℝ) (p q : κ → ℝ)
    (h : ∑ i ∈ s, u i=∑ j ∈ t, p j) :
    (∑ i ∈ s, (v i+u i))+(∑ j ∈ t, (q j-p j)) =
    (∑ i ∈ s, v i)+(∑ j ∈ t, q j) := by
  rw [sum_add_distrib, sum_sub_distrib, h]
  ring

theorem matchConstant (s : Finset ι) (p : ι → ℝ) (b : ℝ) :
    (∑ i ∈ s, p i*b) - (∑ i ∈ s, p i)*b=0 := by rw [sum_mul, sub_self]

-- Piecewise bilinear extension to a rectangle.
def mix (a b t : ℝ) : ℝ := (1-t)*a+t*b

def patch (x y l r b t bl br tl tr : ℝ) : ℝ :=
  mix l r x + mix b t y - mix (mix bl br x) (mix tl tr x) y

theorem patchBottom (x r b t u v w : ℝ) :
    patch x 0 r u b t r u v w=b := by unfold patch mix; ring

theorem patchTop (x l r b t u v : ℝ) :
    patch x 1 l r b t u v l r=t := by unfold patch mix; ring

theorem patchLeft (y l r b t u v : ℝ) :
    patch 0 y l r b t b u t v=l := by unfold patch mix; ring

theorem patchRight (y l r b t u v : ℝ) :
    patch 1 y l r b t u b v t=r := by unfold patch mix; ring

theorem mixtureBound (a b t M : ℝ) (ha : |a| ≤ M) (hb : |b| ≤ M)
    (ht : 0 ≤ t) (hu : t ≤ 1) : |mix a b t| ≤ M := by
  unfold mix
  have h : 0 ≤ 1-t := by linarith
  have x := mul_le_mul_of_nonneg_left ha h
  have y := mul_le_mul_of_nonneg_left hb ht
  apply (abs_add_le _ _).trans
  rw [abs_mul, abs_mul, abs_of_nonneg h, abs_of_nonneg ht]
  linarith

theorem patchBound (x y l r b t bl br tl tr M : ℝ) (hx : 0 ≤ x) (hx' : x ≤ 1)
    (hy : 0 ≤ y) (hy' : y ≤ 1) (hl : |l| ≤ M) (hr : |r| ≤ M)
    (hb : |b| ≤ M) (ht : |t| ≤ M) (hbl : |bl| ≤ M) (hbr : |br| ≤ M)
    (htl : |tl| ≤ M) (htr : |tr| ≤ M) : |patch x y l r b t bl br tl tr| ≤ 3*M := by
  have a := mixtureBound _ _ _ _ hl hr hx hx'
  have u := mixtureBound _ _ _ _ hb ht hy hy'
  have v := mixtureBound _ _ _ _ (mixtureBound _ _ _ _ hbl hbr hx hx')
    (mixtureBound _ _ _ _ htl htr hx hx') hy hy'
  unfold patch
  apply (abs_sub _ _).trans
  linarith [abs_add_le (mix l r x) (mix b t y)]

theorem mixDifference (a b x y : ℝ) :
    mix a b y-mix a b x=(y-x)*(b-a) := by unfold mix; ring

theorem shiftedVariationalEnergy (f v d u m : ℝ) :
    (f-d*(v+u))^2+m*(v+u)^2 = (d*v+(d*u-f))^2+m*(v+u)^2 := by ring

theorem cellGradient (a b c d : ℝ) :
    ((a-b)^2+(b-c)^2)/2+((a-d)^2+(d-c)^2)/2 =
      ((b-a)^2+(c-b)^2+(c-d)^2+(d-a)^2)/2 := by ring

-- From individual rank terms to finite sums.
theorem normalizedTrace (s : Finset ι) (a v : ι → ℝ) (n : ℝ)
    (ha : ∀ i ∈ s, |a i| ≤ 1) (h : (s.card : ℝ) ≤ n) :
    (∑ i ∈ s, a i*v i)^2 ≤ n*(∑ i ∈ s, v i^2) := by
  apply (sum_mul_sq_le_sq_mul_sq s a v).trans
  apply mul_le_mul_of_nonneg_right _ (sum_nonneg fun _ _ => sq_nonneg _)
  apply le_trans _ h
  calc
    _ ≤ ∑ _i ∈ s, (1:ℝ) := sum_le_sum fun i hi => by
      have t := abs_le.mp (ha i hi)
      nlinarith [t.1, t.2]
    _ = _ := by simp

theorem diagonalPenalty (x y : ℝ) : 2*|x*y| ≤ x^2+y^2 := by
  rw [abs_mul]
  nlinarith [sq_nonneg (|x|-|y|), sq_abs x, sq_abs y]

theorem weightedRankSum (s : Finset ι) (a x y : ι → ℝ) :
    |∑ i ∈ s, a i*x i*y i| ≤
       ∑ i ∈ s, |a i| *((x i)^2+(y i)^2)/2 := by
  apply (abs_sum_le_sum_abs _ _).trans
  apply sum_le_sum
  intro i _
  rw [mul_assoc, abs_mul]
  nlinarith [mul_le_mul_of_nonneg_left (diagonalPenalty (x i) (y i)) (abs_nonneg (a i))]

theorem productRankCount (u v w R : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) (hw : 0 ≤ w)
    (h1 : u ≤ 2*R+1) (h2 : v ≤ 2*R+1) (h3 : w ≤ R+1) :
    u*v*w ≤ (2*R+1)^2*(R+1) := by
  have h := hu.trans h1
  rw [sq]
  exact mul_le_mul (mul_le_mul h1 h2 hv h) h3 hw (mul_nonneg h h)

theorem rankOneExpectation (s : Finset ι) (p x y : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hx : ∑ i ∈ s, p i*(x i)^2 ≤ 2) (hy : ∑ i ∈ s, p i*(y i)^2 ≤ 2) :
    ∑ i ∈ s, p i*|x i*y i| ≤ 2 := by
  have h : 2*(∑ i ∈ s, p i*|x i*y i|) ≤
       (∑ i ∈ s, p i*(x i)^2)+(∑ i ∈ s, p i*(y i)^2) := by
    rw [mul_sum, ← sum_add_distrib]
    exact sum_le_sum fun i hi => by
      nlinarith [mul_le_mul_of_nonneg_left (diagonalPenalty (x i) (y i)) (hp i hi)]
  linarith

theorem independentDifference (s : Finset ι) (p x : ι → ℝ)
    (hn : ∑ i ∈ s, p i = 1) (hz : ∑ i ∈ s, p i*x i = 0)
    (hv : ∑ i ∈ s, p i*(x i)^2 = 1) :
    ∑ i ∈ s, ∑ j ∈ s, p i*p j*(x i-x j)^2=2 := by
  have h (i : ι) : ∑ j ∈ s, p i*p j*(x i-x j)^2=p i*(x i)^2+p i := by
    calc
      _ = ∑ j ∈ s, ((p i*(x i)^2)*p j+ p i*(p j*(x j)^2)-
                      (2*p i*x i)*(p j*x j)) := by
            exact sum_congr rfl fun j _ => by ring
      _ = _ := by
        rw [sum_sub_distrib, sum_add_distrib, ← mul_sum, ← mul_sum, ← mul_sum, hn, hv, hz]
        ring
  simp_rw [h]
  rw [sum_add_distrib, hv, hn]
  norm_num

theorem finiteNuclearBound (t : Finset κ) (s : Finset ι) (p : ι → ℝ)
    (a : κ → ℝ) (x y : ι → κ → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hx : ∀ j ∈ t, ∑ i ∈ s, p i*(x i j)^2 ≤ 2)
    (hy : ∀ j ∈ t, ∑ i ∈ s, p i*(y i j)^2 ≤ 2) :
    ∑ i ∈ s, p i*|∑ j ∈ t, a j*x i j*y i j| ≤ 2*∑ j ∈ t, |a j| := by
  calc
    _ ≤ ∑ i ∈ s, ∑ j ∈ t, |a j| *(p i*|x i j*y i j|) := by
      apply sum_le_sum
      intro i hi
      apply (mul_le_mul_of_nonneg_left (abs_sum_le_sum_abs _ _) (hp i hi)).trans
      rw [mul_sum]
      exact sum_le_sum fun j _ => by rw [mul_assoc, abs_mul]; apply le_of_eq; ring
    _ = ∑ j ∈ t, |a j| *(∑ i ∈ s, p i*|x i j*y i j|) := by
      rw [sum_comm]
      exact sum_congr rfl fun _ _ => (mul_sum _ _ _).symm
    _ ≤ _ := by
      rw [mul_sum]
      apply sum_le_sum
      intro j hj
      rw [mul_comm 2]
      exact mul_le_mul_of_nonneg_left
        (rankOneExpectation s p (fun i => x i j) (fun i => y i j) hp (hx j hj) (hy j hj))
        (abs_nonneg (a j))


-- Shared and unshared offsets.
theorem preserveCirculation (a b u : ℝ) : (a+u)-(b+u)=a-b := by ring

theorem arithmeticMode (n x y : ℝ) (hn : 0 ≤ n) :
    (Real.sqrt n*x)*(Real.sqrt n*y)=n*(x*y) := by
  rw [mul_mul_mul_comm, Real.mul_self_sqrt hn]

theorem exactPole (n h u v mu : ℝ) (hm : mu ≠ 0) :
    (mu*u)*(mu*v)/(mu^2*n*h)=u*v/(n*h) := by
  rw [show mu^2*n*h=mu^2*(n*h) by ring,
    show mu*u*(mu*v)=mu^2*(u*v) by ring]
  exact mul_div_mul_left _ _ (pow_ne_zero _ hm)

theorem poleRemoved (a b c p : ℝ) :
    a*(c-p)*b=a*c*b-p*(a*b) := by ring

theorem alignedPole (a a' b b' p : ℝ) (h : a=a') :
    p*(a-a')*(b-b')=0 := by rw [h]; ring

theorem poleFluctuation (x b k s : ℝ) :
    k*(Real.sqrt 2*s*x)*(Real.sqrt 2*s*x+b) =
      2*k*s^2*x^2 + Real.sqrt 2*k*s*x*b := by
  have h : (Real.sqrt 2)^2=2 := Real.sq_sqrt (by norm_num)
  linear_combination k*s^2*x^2*h

theorem poleLower (x b k : ℝ) (h : 0 ≤ k) :
    k*x^2/2-k*b^2/2 ≤ k*x*(x+b) := by nlinarith [mul_nonneg h (sq_nonneg (x+b))]

theorem poleLowerWithResidue (x b k d : ℝ) (h : 0 ≤ k) :
    k*x^2/2-k*b^2/2-|d| ≤ k*x*(x+b)+d := by
  linarith [poleLower x b k h, neg_abs_le d]

theorem normalizedPole (delta k s b d : ℝ) (hk : k ≠ 0) (hs : s ≠ 0) :
    (2*k*s^2*delta+k*s*b+d)/(2*k*s^2)-delta=b/(2*s)+d/(2*k*s^2) := by
  field_simp
  ring

theorem capCompare (s t d : ℝ) (h : t ≤ s) (ht : 0 ≤ t) :
    min 1 (Real.exp (-s*d)) ≤ Real.exp (-t*d) := by
  rcases le_total 0 d with hd|hd
  · apply min_le_of_right_le
    rw [Real.exp_le_exp]
    nlinarith [mul_le_mul_of_nonneg_right h hd]
  · apply min_le_of_left_le
    rw [← Real.exp_zero, Real.exp_le_exp]
    nlinarith [mul_nonpos_of_nonneg_of_nonpos ht hd]

theorem capPointwiseLower (s d : ℝ) (hs : 0 ≤ s) :
    Real.exp (-s*|d|) ≤ min 1 (Real.exp (-s*d)) := by
  apply le_min
  · rw [← Real.exp_zero, Real.exp_le_exp]
    nlinarith [mul_nonneg hs (abs_nonneg d)]
  · rw [Real.exp_le_exp]
    nlinarith [mul_le_mul_of_nonneg_left (le_abs_self d) hs]

theorem smallBallMean (s x : ℝ) (hs : 0 ≤ s) (h : |x| ≤ 1/(1+s)) :
    |s*x| ≤ 1 := by
  rw [abs_mul, abs_of_nonneg hs]
  have u := (le_div_iff₀ (show 0 < 1+s by linarith)).mp h
  nlinarith [abs_nonneg x]

theorem regressionSquare (a b : ℝ) : (a+b)^2 ≤ 2*a^2+2*b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem absorbExponent (a t k s x : ℝ) (ha : 2*a ≤ t*k*s^2) :
    a*x^2-t*k*s^2*x^2 ≤ -t*k*s^2*x^2/2 := by
  nlinarith [mul_le_mul_of_nonneg_right ha (sq_nonneg x)]

theorem smallBallScale (s : ℝ) (hs : 0 ≤ s) :
    1+s^2 ≤ (1+s)^2 ∧ (1+s)^2 ≤ 2*(1+s^2) := by
  constructor <;> nlinarith [sq_nonneg (s-1)]

theorem gridRate (k : ℝ) (h : 0 < k) :
    (k^2/k^16)^3=1/(k^42) := by field_simp

-- Conditioning on the slit and retaining both endpoint values on the fold.
theorem summationByParts (n : ℕ) (u f : ℕ → ℝ) :
    (∑ i ∈ range (n+1), f i*(u (i+1)-u i)) =
      f n*u (n+1)-f 0*u 0+∑ i ∈ range n, (f i-f (i+1))*u (i+1) := by
  induction n with
  | zero => simp; ring
  | succ n ih =>
    rw [sum_range_succ, ih, sum_range_succ]
    ring

theorem weightedEndpoint (a b p q f g s : ℝ) :
    f*b-g*a+s=f*q-g*p+(f*(b-q)-g*(a-p)+s) := by ring

theorem reflectedCornerCancellation (left right l r a b : ℝ) :
    (right*r-left*l+a)+(left*l-right*r+b)=a+b := by ring

theorem harmonicAverage (s : Finset ι) (p u : ι → ℝ) (B : ℝ)
    (hp : ∀ i ∈ s, |p i| ≤ B) :
    |∑ i ∈ s, p i*u i| ≤ B*∑ i ∈ s, |u i| := by
  apply (abs_sum_le_sum_abs _ _).trans
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_right (hp i hi) (abs_nonneg _)

theorem translatedCaps (s : Finset ι) (f a b : ι → ℝ)
    (h : ∀ i ∈ s, 0 ≤ f i) (u : ∑ i ∈ s, f i = 1)
    (c : ℝ) (hg : ∀ i ∈ s, c ≤ a i - b i) :
    c ≤ (∑ i ∈ s, f i*a i)-(∑ i ∈ s, f i*b i) := by
  calc
    c = ∑ i ∈ s, f i*c := by rw [← sum_mul, u, one_mul]
    _ ≤ ∑ i ∈ s, f i*(a i-b i) :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hg i hi) (h i hi)
    _ = _ := by simp_rw [mul_sub, sum_sub_distrib]

theorem capZeroSum (s : Finset ι) (a b : ι → ℝ)
    (ha : ∑ i ∈ s, a i=1) (hb : ∑ i ∈ s, b i=1) :
    ∑ i ∈ s, (a i-b i)=0 := by rw [sum_sub_distrib, ha, hb, sub_self]

theorem gradientLower (v c b E : ℝ) (hc : 0 ≤ c) (he : 0 < E)
    (hb : c ≤ b) (hv : b^2 ≤ v*E) : c^2/E ≤ v := by
  exact (div_le_iff₀ he).mpr (by nlinarith)

theorem endpointVariance (a b p q : ℝ) :
    (a*p-b*q)^2=a^2*p^2+b^2*q^2-2*a*b*p*q := by ring

theorem smallSlopeComplement (x y d : ℝ) (h : d ≤ |x|) (hd : 0 ≤ d) :
    d^2 ≤ x^2+y^2 := by nlinarith [sq_abs x, sq_nonneg y]

theorem signSplit (x y b M : ℝ) (h : b+M < x) (hy : |y| ≤ M) :
    b < x+y := by linarith [(abs_le.mp hy).1]

theorem negativeSignSplit (x y b M : ℝ) (h : x < -b-M) (hy : |y| ≤ M) :
    x+y < -b := by linarith [(abs_le.mp hy).2]

theorem absoluteLoss (x y : ℝ) : |x|-|y| ≤ |x+y| := by
  have h := abs_sub (x+y) y
  rw [add_sub_cancel_right] at h
  linarith

-- Centered finite tables, in units of twice the log of their size.
theorem centeredAction (s : Finset ι) [DecidableEq ι] (i : ι) (h : i ∈ s)
    (f : ι → ℝ) (hz : ∑ j ∈ s, f j=0) (a : ℝ) :
    ∑ j ∈ s, ((if i=j then (1:ℝ) else 0)-a)*f j=f i := by
  simp_rw [sub_mul, sum_sub_distrib, ← mul_sum, hz]
  simp [h]

theorem centeredUniform (s : Finset ι) [DecidableEq ι] (i : ι) (h : i ∈ s)
    (hc : (s.card : ℝ) ≠ 0) :
    ∑ j ∈ s, ((if i=j then (1:ℝ) else 0)-1/(s.card : ℝ))=0 := by
  rw [sum_sub_distrib, sum_const, nsmul_eq_mul]
  simp [h, hc]

theorem matchMass (n : ℝ) (hn : 1 ≤ n) :
    n^2/(n^2+n-1) = 1-(n-1)/(n^2+n-1) := by
  have h : 0 < n^2+n-1 := by nlinarith
  rw [eq_sub_iff_add_eq, ← add_div, ← add_sub_assoc, div_self h.ne']

theorem mismatchMass (n : ℝ) (hn : 1 ≤ n) :
    (n-1)/(n^2+n-1) ≤ 1/n := by
  have h : 0 < n^2+n-1 := by nlinarith
  exact (div_le_div_iff₀ h (show 0 < n by linarith)).mpr (by linarith)

theorem matchContrast (n : ℝ) (hn : 1 ≤ n) :
    4*(n^2/(n^2+n-1)-1/n) ≤ 4*(n-1)/n := by
  rw [matchMass n hn]
  have h : 0 ≤ (n-1)/(n^2+n-1) := div_nonneg (by linarith) (by nlinarith)
  have he : 4*(n-1)/n = 4*(1-1/n) := by
    have ha : 0 < n := by linarith
    field_simp
  linarith

-- One layer: the determinant gap and compressed singular-value count.
theorem determinantGap (x : ℝ) (h : 0 < 1+2*x) :
    (1+x)^2 = (1+2*x)*(1+x^2/(1+2*x)) := by
  rw [mul_add, mul_one, ← mul_div_assoc, mul_comm (1+2*x), mul_div_cancel_right₀ _ h.ne']
  ring

theorem logGap (x : ℝ) (h : 0 < 1+2*x) :
    2*Real.log (1+x)=Real.log (1+2*x)+Real.log (1+x^2/(1+2*x)) := by
  have h' : 0 < 1+x^2/(1+2*x) := by positivity
  have hx := congrArg Real.log (determinantGap x h)
  rw [Real.log_pow, Real.log_mul h.ne' h'.ne'] at hx
  norm_num at hx
  exact hx

theorem logGapSum (s : Finset ι) (x : ι → ℝ) (h : ∀ i ∈ s, 0 < 1+2*x i) :
    (∑ i ∈ s, Real.log (1+x i))/2 = (∑ i ∈ s, Real.log (1+2*x i))/4 +
        (∑ i ∈ s, Real.log (1+(x i)^2/(1+2*x i)))/4 := by
  have e : ∑ i ∈ s, 2*Real.log (1+x i) =
        ∑ i ∈ s, (Real.log (1+2*x i)+Real.log (1+(x i)^2/(1+2*x i))) :=
    sum_congr rfl fun i hi => logGap (x i) (h i hi)
  rw [← mul_sum, sum_add_distrib] at e
  linarith

theorem spectralGapMonotone (x y : ℝ) (hx : 0 ≤ x) (h : x ≤ y) :
    x^2/(1+2*x) ≤ y^2/(1+2*y) := by
  apply (div_le_div_iff₀ (by linarith) (by linarith)).mpr
  have hy : 0 ≤ y := by linarith
  have hm : 0 ≤ x+y+2*x*y := by positivity
  nlinarith [mul_nonneg (sub_nonneg.mpr h) hm]

theorem spectralGapLower (x a : ℝ) (hx : 0 < 1+2*x)
    (ha : 0 ≤ a) (h : a ≤ |x|) :
    a^2/(1+2*a) ≤ x^2/(1+2*x) := by
  apply (spectralGapMonotone _ _ ha h).trans
  rw [sq_abs]
  exact div_le_div_of_nonneg_left (sq_nonneg _) hx (by linarith [le_abs_self x])

theorem logWindow (x a : ℝ) (hx : 0 < 1+2*x)
    (ha : 0 ≤ a) (h : a ≤ |x|) :
    a^2/(1+a)^2 ≤ Real.log (1+x^2/(1+2*x)) := by
  have hd : 0 < 1+2*a := by linarith
  have hq : 0 ≤ a^2/(1+2*a) := by positivity
  have e : a^2/(1+a)^2=(a^2/(1+2*a))/(1+a^2/(1+2*a)) := by
    field_simp
    ring
  rw [e]
  exact (scalarInfo _ hq).1.trans (Real.log_le_log (by positivity)
    (add_le_add_right (spectralGapLower x a hx ha h) _))

theorem windowCount (s : Finset ι) (v : ι → ℝ) (a : ℝ)
    (ha : 0 ≤ a) (hv : ∀ i ∈ s, 0 ≤ v i ∧ v i ≤ 1)
    (hs : s.card*a^2 ≤ ∑ i ∈ s, v i^2) :
    3/4*(s.card : ℝ)*a^2 ≤ ((s.filter (fun i => a/2 ≤ v i)).card : ℝ) := by
  classical
  have h : ∑ i ∈ s, v i^2 ≤ ∑ i ∈ s, (a^2/4 + if a/2 ≤ v i then (1:ℝ) else 0) := by
    apply sum_le_sum
    intro i hi
    obtain ⟨u,w⟩ := hv i hi
    split <;> nlinarith
  rw [sum_add_distrib, sum_const, nsmul_eq_mul, ← sum_filter, sum_const, nsmul_eq_mul] at h
  linarith

theorem crossingBound (A B r x y : ℝ) (ha : 0 ≤ A)
    (hu : A ≤ x^2) (hv : B ≤ y^2) (hh : r^2 ≤ A*B) :
    r^2 ≤ (x*y)^2 := by
  have h := mul_le_mul_of_nonneg_left hv ha
  have h' := mul_le_mul_of_nonneg_right hu (sq_nonneg y)
  nlinarith

theorem windowRatio (w a u : ℝ) (hu : 0 < u)
    (h : u ≤ w*a) : 1 ≤ w*(a/u) := by
  rw [← mul_div_assoc]
  exact (le_div_iff₀ hu).mpr (by nlinarith)

theorem windowProduct (j n k w : ℝ) (hw : 0 < w) (hk : 0 ≤ k)
    (h : k/w ≤ j) (h' : (k/w)^2 ≤ n) : (k/w)^3 ≤ j*n := by
  calc
    _ = k/w*(k/w)^2 := by ring
    _ ≤ _ := mul_le_mul h h' (sq_nonneg _) ((show 0 ≤ k/w by positivity).trans h)

theorem layerWeight (x : ℝ) : 1/(1+Real.exp x) ≤ Real.exp (-x/2) := by
  have h : 0 < 1+Real.exp x := by positivity
  apply (div_le_iff₀ h).mpr
  rw [mul_add, mul_one, ← Real.exp_add]
  have h' : Real.exp (-x/2) * Real.exp (-x/2+x)=1 := by
    rw [← Real.exp_add, show -x/2+(-x/2+x)=0 by ring, Real.exp_zero]
  nlinarith [Real.exp_pos (-x/2), Real.exp_pos (-x/2+x),
    sq_nonneg (Real.exp (-x/2)-Real.exp (-x/2+x))]

theorem layerTail (x r : ℝ) (h : x ≤ r) :
    Real.exp (-r/2) ≤ Real.exp (-x/2) := by
  rw [Real.exp_le_exp]
  linarith

theorem fineExponent (a b t : ℝ) (ha : a ≤ 2*b) (ht : 0 ≤ t) :
    t*a-t*(3*b) ≤ -t*b := by nlinarith [mul_le_mul_of_nonneg_left ha ht]

theorem traceExpUpper (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1/2) :
    -Real.log (1-x) ≤ 2*x := by
  have h : 0 < 1-x := by linarith
  have g := Real.one_sub_inv_le_log_of_pos h
  have e : (1-x)⁻¹ ≤ 1+2*x := by
    rw [← one_div]
    exact (div_le_iff₀ h).mpr (by nlinarith)
  linarith

-- The area term in a strip, including the direct transverse and dual kernels.
theorem parallelDifference (a b c : ℝ) :
    -(b-c-a+b)=a+c-2*b := by ring

theorem dualGreenStep (a b c l r m : ℝ)
    (h : (4+m)*b-l-r-a-c=0) :
    a+c-2*b=(2+m)*b-l-r := by linarith

theorem stripCancellation (b x q : ℝ) (hx : x*q=1) :
    q*(x*b)=b := by rw [← mul_assoc, mul_comm q x, hx, one_mul]

theorem twoPolarizations (g : ℝ) : 2*g+2*g=4*g := by ring

theorem localRegulator (g : ℝ) : 2*g+2*g+2*g=6*g := by ring

theorem cornerFaceCount (l r i : ℝ) :
    (r-l+2*(i+1))*(i+1)-(r-l+2*i)*i=(r-l+4*i)+2 := by ring

theorem centeredTrace (s : Finset ι) (v : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, |v i| ≤ b) :
    ∑ i ∈ s, v i^2 ≤ b*(∑ i ∈ s, |v i|) := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    have a := mul_le_mul_of_nonneg_right (h i hi) (abs_nonneg (v i))
    rw [← sq, sq_abs] at a
    exact a

theorem centeredLog (v : ℝ) (h : v ≤ 1/2) :
    -Real.log (1-v)-v ≤ 2*v^2 := by
  have hp : 0 < 1-v := by linarith
  have b := Real.one_sub_inv_le_log_of_pos hp
  have u : (1-v)⁻¹ ≤ 1+v+2*v^2 := by
    rw [← one_div]
    apply (div_le_iff₀ hp).mpr
    nlinarith [mul_nonneg (sq_nonneg v) (show 0 ≤ 1-2*v by linarith)]
  linarith

-- One real sample and an independently regenerated mirrored bottom.
theorem mirrorPosterior (x y a : ℝ) (ha : a ≠ 0) :
    -a*x^2/2+2*x*y = -a*(x-2*y/a)^2/2+2*y^2/a := by
  field_simp
  ring

theorem scoreShift (x y z t : ℝ) :
    (x-(2*z+t))*(y-z)=(x-2*z)*(y-z)-t*(y-z) := by ring

theorem referenceDirectional (s : Finset ι) (x y z d : ι → ℝ) (b : ℝ)
    (h : ∑ i ∈ s, (y i-z i)*d i=b) :
    (∑ i ∈ s, (x i-2*z i)*d i)=
        2*b+∑ i ∈ s, (x i-2*y i)*d i := by
  rw [← h, mul_sum, ← sum_add_distrib]
  exact sum_congr rfl fun _ _ => by ring

theorem projectionNoise (x y : ℝ) (hx : 0 ≤ x) (h : y ≤ x) :
    (1+2*y)/(1+x) ≤ 2 := by
  exact (div_le_iff₀ (by linarith)).mpr (by linarith)

theorem referenceDisplacement (t r a b : ℝ) (h : |t-2*a| ≤ b)
    (c : ℝ) (u : |a-r| ≤ c) :
    |t-2*r| ≤ b+2*c := by
  obtain ⟨h1,h2⟩ := abs_le.mp h
  obtain ⟨u1,u2⟩ := abs_le.mp u
  exact abs_le.mpr ⟨by linarith, by linarith⟩

theorem givenMeanVariance (x v b k : ℝ)
    (h : x=v+b) (hu : v ≤ k) : x-k ≤ b := by linarith

theorem endpointSubtraction (value f g l r : ℝ) :
    value-(f*l+g*r)=value+(-f)*l+(-g)*r := by ring

theorem fittedMean (x z a b : ℝ) (h : z=a+b) :
    (x-z)^2=(x-a)^2-2*(x-a)*b+b^2 := by rw [h]; ring

theorem weightedSecondMoment (s : Finset ι) (w f : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (h : ∑ i ∈ s, w i=1) :
    (∑ i ∈ s, w i*f i)^2 ≤ ∑ i ∈ s, w i*(f i)^2 := by
  have a : (∑ i ∈ s, w i*f i)^2 ≤
        (∑ i ∈ s, w i)*(∑ i ∈ s, w i*(f i)^2) := by
    apply sum_sq_le_sum_mul_sum_of_sq_le_mul s hw
      (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))
    intro i _
    exact le_of_eq (by ring)
  simpa only [h, one_mul] using a

-- Counting singular values in a dyadic block and keeping the public tail.
theorem dyadicBlock (s : Finset ι) (v : ι → ℝ) (n e : ℝ)
    (hs : (s.card : ℝ) ≤ n) (he : ∑ i ∈ s, v i^2 ≤ e^2) :
    (∑ i ∈ s, v i)^2 ≤ n*e^2 := by
  have h : 0 ≤ n := le_trans (by positivity) hs
  have u := mul_le_mul hs he (sum_nonneg fun _ _ => sq_nonneg _) h
  apply le_trans _ u
  simpa using sum_mul_sq_le_sq_mul_sq s (fun _ => (1 : ℝ)) v

theorem precedingBlock (s : Finset ι) (v : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, a ≤ v i) :
    2*(s.card : ℝ)*a ≤ 2*∑ i ∈ s, v i := by
  have e : ∑ _i ∈ s, a ≤ ∑ i ∈ s, v i := sum_le_sum h
  rw [sum_const, nsmul_eq_mul] at e
  linarith

theorem publicTail (p q t a d : ℝ) (hd : 0 < d) (h : (q-p)*d ≤ 2*a) (hq : t ≤ q) :
    t ≤ p+2*a/d := by
  have g := (le_div_iff₀ hd).mpr h
  linarith

theorem likelihoodNormalization (n m d : ℝ) (hn : n ≠ 0) (hd : d ≠ 0) :
    (m/(n*d))/((1/n)*(1/n))=n*m/d := by
  field_simp

theorem dyadicBudgetConstant (x : ℝ) (hx : 0 < x) (hq : x^2=2) :
    1+2/(1-1/x) < 8 := by
  have h1 : 1/x < 5/7 := (div_lt_iff₀ hx).mpr (by nlinarith)
  have h2 : 0 < 1-1/x := by linarith
  have h3 : 2/(1-1/x) < 7 := (div_lt_iff₀ h2).mpr (by linarith)
  linarith

end MatchFree216

#print axioms MatchFree216.separateTerms
#print axioms MatchFree216.rankedRect
#print axioms MatchFree216.finiteMixed
#print axioms MatchFree216.oppositeOrientations
#print axioms MatchFree216.precisionRowSum
#print axioms MatchFree216.symmetricCost
#print axioms MatchFree216.externalSquare
#print axioms MatchFree216.uInterval
#print axioms MatchFree216.normalExponent
#print axioms MatchFree216.halfTilt
#print axioms MatchFree216.traceScale
#print axioms MatchFree216.varianceDominance
#print axioms MatchFree216.tiltComplement
#print axioms MatchFree216.tiltUpper
#print axioms MatchFree216.halfTiltLower
#print axioms MatchFree216.fullTiltLower
#print axioms MatchFree216.fullTiltOptimal
#print axioms MatchFree216.finiteTiltLower
#print axioms MatchFree216.sharpTwoRows
#print axioms MatchFree216.sharpEndpoint
#print axioms MatchFree216.scalarInfo
#print axioms MatchFree216.traceInfo
#print axioms MatchFree216.traceProduct
#print axioms MatchFree216.capLarge
#print axioms MatchFree216.capNormal
#print axioms MatchFree216.modeShift
#print axioms MatchFree216.modeNorm
#print axioms MatchFree216.fixedRoad
#print axioms MatchFree216.gradientGauge
#print axioms MatchFree216.localComplete
#print axioms MatchFree216.dualComplete
#print axioms MatchFree216.dualTest
#print axioms MatchFree216.extraCondition
#print axioms MatchFree216.fluxPenalty
#print axioms MatchFree216.spectralMass
#print axioms MatchFree216.chainRecurrence
#print axioms MatchFree216.neumannLast
#print axioms MatchFree216.fluxUnit
#print axioms MatchFree216.neumannFirst
#print axioms MatchFree216.neumannEnd
#print axioms MatchFree216.intervalAdjoint
#print axioms MatchFree216.intervalLeft
#print axioms MatchFree216.firstOrderInc
#print axioms MatchFree216.sideCorrection
#print axioms MatchFree216.matchCornerSum
#print axioms MatchFree216.matchCornerBlocks
#print axioms MatchFree216.matchConstant
#print axioms MatchFree216.patchBottom
#print axioms MatchFree216.patchTop
#print axioms MatchFree216.patchLeft
#print axioms MatchFree216.patchRight
#print axioms MatchFree216.mixtureBound
#print axioms MatchFree216.patchBound
#print axioms MatchFree216.mixDifference
#print axioms MatchFree216.shiftedVariationalEnergy
#print axioms MatchFree216.cellGradient
#print axioms MatchFree216.normalizedTrace
#print axioms MatchFree216.diagonalPenalty
#print axioms MatchFree216.weightedRankSum
#print axioms MatchFree216.productRankCount
#print axioms MatchFree216.rankOneExpectation
#print axioms MatchFree216.independentDifference
#print axioms MatchFree216.finiteNuclearBound
#print axioms MatchFree216.preserveCirculation
#print axioms MatchFree216.arithmeticMode
#print axioms MatchFree216.exactPole
#print axioms MatchFree216.poleRemoved
#print axioms MatchFree216.alignedPole
#print axioms MatchFree216.poleFluctuation
#print axioms MatchFree216.poleLower
#print axioms MatchFree216.poleLowerWithResidue
#print axioms MatchFree216.normalizedPole
#print axioms MatchFree216.capCompare
#print axioms MatchFree216.capPointwiseLower
#print axioms MatchFree216.smallBallMean
#print axioms MatchFree216.regressionSquare
#print axioms MatchFree216.absorbExponent
#print axioms MatchFree216.smallBallScale
#print axioms MatchFree216.gridRate
#print axioms MatchFree216.summationByParts
#print axioms MatchFree216.weightedEndpoint
#print axioms MatchFree216.reflectedCornerCancellation
#print axioms MatchFree216.harmonicAverage
#print axioms MatchFree216.translatedCaps
#print axioms MatchFree216.capZeroSum
#print axioms MatchFree216.gradientLower
#print axioms MatchFree216.endpointVariance
#print axioms MatchFree216.smallSlopeComplement
#print axioms MatchFree216.signSplit
#print axioms MatchFree216.negativeSignSplit
#print axioms MatchFree216.absoluteLoss
#print axioms MatchFree216.centeredAction
#print axioms MatchFree216.centeredUniform
#print axioms MatchFree216.matchMass
#print axioms MatchFree216.mismatchMass
#print axioms MatchFree216.matchContrast
#print axioms MatchFree216.determinantGap
#print axioms MatchFree216.logGap
#print axioms MatchFree216.logGapSum
#print axioms MatchFree216.spectralGapMonotone
#print axioms MatchFree216.spectralGapLower
#print axioms MatchFree216.logWindow
#print axioms MatchFree216.windowCount
#print axioms MatchFree216.crossingBound
#print axioms MatchFree216.windowRatio
#print axioms MatchFree216.windowProduct
#print axioms MatchFree216.layerWeight
#print axioms MatchFree216.layerTail
#print axioms MatchFree216.fineExponent
#print axioms MatchFree216.traceExpUpper
#print axioms MatchFree216.parallelDifference
#print axioms MatchFree216.dualGreenStep
#print axioms MatchFree216.stripCancellation
#print axioms MatchFree216.twoPolarizations
#print axioms MatchFree216.localRegulator
#print axioms MatchFree216.cornerFaceCount
#print axioms MatchFree216.centeredTrace
#print axioms MatchFree216.centeredLog
#print axioms MatchFree216.mirrorPosterior
#print axioms MatchFree216.scoreShift
#print axioms MatchFree216.referenceDirectional
#print axioms MatchFree216.projectionNoise
#print axioms MatchFree216.referenceDisplacement
#print axioms MatchFree216.givenMeanVariance
#print axioms MatchFree216.endpointSubtraction
#print axioms MatchFree216.fittedMean
#print axioms MatchFree216.weightedSecondMoment
#print axioms MatchFree216.dyadicBlock
#print axioms MatchFree216.precedingBlock
#print axioms MatchFree216.publicTail
#print axioms MatchFree216.likelihoodNormalization
#print axioms MatchFree216.dyadicBudgetConstant
