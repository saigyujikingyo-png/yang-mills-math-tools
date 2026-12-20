import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite identities and bounds for EPO. All weights are real. -/
noncomputable section
namespace Pole196
open Finset

section Basic
variable {ι : Type*}

theorem sumCauchy (s : Finset ι) (a b : ι → ℝ) (X Y : ℝ)
    (ha : ∑ i ∈ s, (a i)^2 ≤ X) (hb : ∑ i ∈ s, (b i)^2 ≤ Y) :
    (∑ i ∈ s, a i * b i)^2 ≤ X * Y := by
  have h := sum_nonneg (s := s) (f := fun i => (a i)^2) fun _ _ => sq_nonneg _
  have h' := sum_nonneg (s := s) (f := fun i => (b i)^2) fun _ _ => sq_nonneg _
  exact (sum_mul_sq_le_sq_mul_sq s a b).trans (mul_le_mul ha hb h' (h.trans ha))

theorem rootUpper (x y : ℝ) (hy : 0 ≤ y) (h : x^2 ≤ y^2) : x ≤ y := by
  by_contra! hh
  nlinarith [mul_pos (sub_pos.mpr hh) (by linarith : 0 < x+y)]

theorem sumCost (s : Finset ι) (p f : ι → ℝ) (A B : ℝ)
    (ha : 0 ≤ A) (hb : 0 ≤ B) (hp : ∑ i ∈ s, (p i)^2 ≤ A^2)
    (hf : ∑ i ∈ s, (f i)^2 ≤ B^2) :
    (∑ i ∈ s, p i * f i) ≤ A * B := by
  apply rootUpper _ _ (mul_nonneg ha hb)
  rw [mul_pow]
  exact sumCauchy s p f _ _ hp hf

theorem heatDiff (x y : ℝ) : (x-y)^2 = x^2-2*(x*y)+y^2 := by ring

theorem shapeBetween (x y q : ℝ) (hq : 0 < q) (h1 : q ≤ 1) (h : q*y ≤ x) :
    y ≤ x+(1-q)*y ∧ x+(1-q)*y ≤ x/q := by
  constructor
  · linarith
  · apply (le_div_iff₀ hq).mpr
    nlinarith [mul_nonneg (sub_nonneg.mpr h1) (sub_nonneg.mpr h)]

theorem positiveClosure (x y : ℝ) (h : 0 ≤ x) (hy : |y| ≤ 1) : x*y ≤ x := by
  nlinarith [(le_abs_self y).trans hy, mul_le_mul_of_nonneg_left ((le_abs_self y).trans hy) h]

theorem powerMeanEntry (z T : ℝ) (m n : ℕ) (hm : m ≤ n)
    (hz : 0 ≤ z) (ht : z ≤ T) : z^n ≤ z^m*T^(n-m) := by
  calc
    _ = z^m*z^(n-m) := by rw [← pow_add, Nat.add_sub_of_le hm]
    _ ≤ _ := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hz ht _) (by positivity)

theorem powerMeanSum (s : Finset ι) (z : ι → ℝ) (T : ℝ) (m n : ℕ) (hm : m ≤ n)
    (hz : ∀ i ∈ s, 0 ≤ z i) (ht : ∀ i ∈ s, z i ≤ T) :
    ∑ i ∈ s, z i^n ≤ (∑ i ∈ s, z i^m)*T^(n-m) := by
  rw [sum_mul]
  exact sum_le_sum fun i hi => powerMeanEntry _ _ _ _ hm (hz i hi) (ht i hi)

theorem maskedHS (x y : ℝ) (hx : 0 ≤ x) (h : x ≤ y) : x^2 ≤ x*y := by
  nlinarith [mul_le_mul_of_nonneg_left h hx]

theorem undoQuadratic (z t c : ℝ) (h : z^2 ≤ t+c*z) : z^2 ≤ 2*t+c^2 := by
  nlinarith [sq_nonneg (z-c)]

theorem shiftRare (x y z c : ℝ) (h : z^2 ≤ x+c*z) (h' : y ≤ z^2+c*z) :
    2*y ≤ 6*x+4*c^2 := by
  have h1 := undoQuadratic z x c h
  nlinarith [sq_nonneg (z-c)]

theorem varianceExpand (z : ℝ) : (z^2-z)^2 = z^2-2*z^3+z^4 := by ring

theorem varianceRow (x : ℝ) : x^2*(1-x)^2 = (x^2-x)^2 := by ring

theorem varianceComplement (x : ℝ) (h : 0 ≤ x) (h' : x ≤ 1) :
    x^2*(1-x)^2 ≤ 1-x := by
  have ha : x^2 ≤ 1 := by nlinarith
  have hb : (1-x)^2 ≤ 1-x := by nlinarith
  exact (mul_le_of_le_one_left (sq_nonneg _) ha).trans hb

theorem varianceEven (x e : ℝ) (he : e ≤ 1) : e*(x^2-x)^2 ≤ (x^2-x)^2 :=
  mul_le_of_le_one_left (sq_nonneg _) he

theorem magneticCurvature (u v w a b c d : ℝ)
    (h₁ : |u-a| ≤ d) (h₂ : |v-b| ≤ d) (h₃ : |w-c| ≤ d) :
    |(u-2*v+w)-(a-2*b+c)| ≤ 4*d := by
  rw [abs_le] at *
  constructor <;> linarith

theorem oddProjection (x y : ℝ) : x-y = 2 * ((x-y)/2) := by ring

theorem shiftChord (x d s : ℝ) (hs : 0 < s) (hx : 2*s ≤ d)
    (h : d^2 = 2*(1-x)) : d ≤ (1-x)/s := by
  apply (le_div_iff₀ hs).mpr
  nlinarith [mul_nonneg (show 0 ≤ d by linarith) (sub_nonneg.mpr hx)]

end Basic

section Algebra
/- Newton's difference identity, including the whole polynomial remainder.
   The two preceding powers are kept short before summing. -/

theorem stepSlope (z : ℝ) (n : ℕ) :
    z^(n+3)-z^(n+2) = z^n*(z^3-z^2) := by rw [pow_add, pow_add]; ring

theorem stepBend (z : ℝ) (n : ℕ) :
    z^(n+4)-2*z^(n+3)+z^(n+2) = (z^2-z)^2*z^n := by
  rw [pow_add, pow_add, pow_add]
  ring

theorem sumBend (z : ℝ) (n : ℕ) :
    z^(n+3)-z^(n+2) = z^3-z^2 + (z^2-z)^2*(∑ j ∈ range n, z^j) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ]
    change z^(n+4)-z^(n+3) = _
    linarith [stepBend z n]

theorem sumRemainder (z : ℝ) (n : ℕ) :
    z^(n+2) = z^2 + n*(z^3-z^2) +
        (z^2-z)^2*(∑ i ∈ range n, ∑ j ∈ range i, z^j) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, Nat.cast_succ]
    change z^(n+3) = _
    linarith [sumBend z n]

theorem geometricBound (z R : ℝ) (n m : ℕ) (hz : 0 ≤ z)
    (hr : 1 ≤ R) (h : z ≤ R) (hm : m ≤ n) :
    ∑ i ∈ range m, z^i ≤ (m : ℝ)*R^n := by
  calc
    _ ≤ ∑ _i ∈ range m, R^n := by
      apply sum_le_sum
      intro i hi
      exact (pow_le_pow_left₀ hz h i).trans
        (pow_le_pow_right₀ hr ((Nat.le_of_lt (mem_range.mp hi)).trans hm))
    _ = _ := by simp

theorem triangularBound (z R : ℝ) (n : ℕ) (hz : 0 ≤ z) (hr : 1 ≤ R) (h : z ≤ R) :
    (∑ i ∈ range n, ∑ j ∈ range i, z^j) ≤ (n:ℝ)^2*R^n := by
  calc
    _ ≤ ∑ _i ∈ range n, (n:ℝ)*R^n := by
      apply sum_le_sum
      intro i hi
      have hi' := Nat.le_of_lt (mem_range.mp hi)
      exact (geometricBound z R n i hz hr h hi').trans
        (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr hi') (pow_nonneg (by linarith) _))
    _ = _ := by simp; ring

theorem traceRemainder (z R : ℝ) (n : ℕ) (hz : 0 ≤ z) (hr : 1 ≤ R) (h : z ≤ R) :
    |z^(n+2)-z^2-n*(z^3-z^2)| ≤ (z^2-z)^2*((n:ℝ)^2*R^n) := by
  have he := sumRemainder z n
  have he' : z^(n+2)-z^2-n*(z^3-z^2) =
      (z^2-z)^2*(∑ i ∈ range n, ∑ j ∈ range i, z^j) := by linarith
  rw [he', abs_of_nonneg (by positivity)]
  exact mul_le_mul_of_nonneg_left (triangularBound z R n hz hr h) (sq_nonneg _)

theorem matrixSwap {ι : Type*} [Fintype ι] (A B D E : Matrix ι ι ℝ)
    (ha : A.transpose = A) (hb : B.transpose = B)
    (hd : D.transpose = D) (he : E.transpose = E)
    (had : A*D = D*A) (hbe : B*E = E*B) :
    2*(Matrix.trace (A*B*D*E)-Matrix.trace (A*D*B*E)) =
      Matrix.trace ((A*B-B*A)*(D*E-E*D)) := by
  have h₁ : Matrix.trace (A*B*(E*D)) = Matrix.trace (A*D*B*E) := by
    rw [← Matrix.mul_assoc, Matrix.trace_mul_comm, ← Matrix.mul_assoc, ← Matrix.mul_assoc, ← had]
  have h₂ : Matrix.trace (B*A*(D*E)) = Matrix.trace (A*D*B*E) := by
    rw [Matrix.mul_assoc, Matrix.trace_mul_comm, ← Matrix.mul_assoc]
    rw [Matrix.mul_assoc, ← hbe, ← Matrix.mul_assoc]
  have h₃ : Matrix.trace (B*A*(E*D)) = Matrix.trace (A*B*D*E) := by
    rw [← Matrix.trace_transpose, Matrix.transpose_mul, Matrix.transpose_mul,
        Matrix.transpose_mul, ha, hb, hd, he, Matrix.trace_mul_comm]
    simp only [Matrix.mul_assoc]
  simp only [sub_mul, mul_sub, Matrix.trace_sub, h₁,h₂,h₃]
  rw [← Matrix.mul_assoc]
  ring

theorem taggedSwap {ι : Type*} [Fintype ι] (A B D E Z : Matrix ι ι ℝ)
    (ha : A.transpose = A) (hb : B.transpose = B)
    (hd : D.transpose = D) (he : E.transpose = E) (hz : Z.transpose = Z)
    (had : A*D = D*A) (hbe : B*E = E*B)
    (hza : A*Z = Z*A) (hzb : B*Z = Z*B) (hzd : D*Z = Z*D) :
    2*Matrix.trace (Z*(A*B*D*E-A*D*B*E)) =
      Matrix.trace (Z*((A*B-B*A)*(D*E-E*D))) := by
  have h₁ : (Z*A).transpose = Z*A := by rw [Matrix.transpose_mul,ha,hz,hza]
  have h₂ : (Z*A)*D = D*(Z*A) := by
    rw [Matrix.mul_assoc,had,← Matrix.mul_assoc,← hzd,Matrix.mul_assoc]
  have h₃ : B*(Z*A) = Z*(B*A) := by rw [← Matrix.mul_assoc, hzb, Matrix.mul_assoc]
  have h := matrixSwap (Z*A) B D E h₁ hb hd he h₂ hbe
  rw [h₃] at h
  simp only [mul_sub, sub_mul, Matrix.trace_sub, Matrix.mul_assoc] at h ⊢
  exact h

theorem orderedCubic {R : Type*} [Ring R] (B L : R) :
    ((B-L)^3-(B-L)^2)-(B^3-B^2) =
      -(B*B*L) - B*L*B - L*B*B + B*L + L*B +
      B*L*L + L*B*L + L*L*B - L*L - L*L*L := by
  simp only [pow_succ, pow_zero, one_mul, mul_sub, sub_mul, mul_assoc]
  abel

theorem detectTelescope {R : Type*} [Ring R] (A B : R) (n : ℕ) :
    A^(n+1)-B^(n+1) = (A^n-B^n)*B+A^n*(A-B) := by
  rw [pow_succ,pow_succ,sub_mul,mul_sub]
  abel

theorem detectSum {R : Type*} [Ring R] (A B : R) (n : ℕ) :
    A^n-B^n = ∑ j ∈ range n, A^j*(A-B)*B^(n-1-j) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [detectTelescope, ih, sum_mul, sum_range_succ]
    have h : n+1-1-n = 0 := by omega
    rw [h,pow_zero,mul_one]
    congr 1
    refine sum_congr rfl ?_
    intro j hj
    have hj' := mem_range.mp hj
    rw [mul_assoc, ← pow_succ]
    have h' : n-1-j+1=n+1-1-j := by omega
    rw [h']

theorem commPowerStep {R : Type*} [Ring R] (a b : R) (n : ℕ) :
    a^(n+1)*b-b*a^(n+1) = a^n*(a*b-b*a)+(a^n*b-b*a^n)*a := by
  rw [pow_succ, mul_sub, sub_mul]
  simp only [mul_assoc]
  abel

theorem linearMask (b l : ℝ) :
    (b-l)^3-(b-l)^2 - (b^3-b^2) =
      (-3*b^2+2*b)*l+(3*b-1)*l^2-l^3 := by ring

theorem linearAtFlat (l : ℝ) :
    (1-l)^3-(1-l)^2 = -l+2*l^2-l^3 := by ring

theorem centeredGap (z : ℝ) (h : ℕ) :
    z^(h+2)-z^2-h*(z^3-z^2) =
       (z^2-z)^2*(∑ i ∈ range h, ∑ j ∈ range i, z^j) := by
  linarith [sumRemainder z h]

theorem swapWithProjection (x y a b : ℝ) :
    (x*y)*(b-a) - (x*y)*(a-b) = -2*(x*y)*(a-b) := by ring

end Algebra

section Censored
variable {ι : Type*}

theorem binaryCost (j n : ℕ) (s a b : ℝ) (hn : j < n)
    (hs : 0 ≤ s) (hs' : s ≤ 1) (ha : 0 ≤ a) (hb : b ≤ a*s^(n+1)) :
    b ≤ a*s^j*s^2 := by
  rw [mul_assoc, ← pow_add]
  exact hb.trans (mul_le_mul_of_nonneg_left
    (pow_le_pow_of_le_one hs hs' (by omega)) ha)

theorem squareThinning (s : Finset ι) (a b f : ι → ℝ)
    (h : ∀ i ∈ s, b i ≤ a i) :
    (∑ i ∈ s, b i*(f i)^2) ≤ ∑ i ∈ s, a i*(f i)^2 :=
  sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (h i hi) (sq_nonneg _)

theorem weightedSquare (s : Finset ι) (p f : ι → ℝ) (t : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (h : ∑ i ∈ s, p i*(f i)^2 ≤ t) :
    (∑ i ∈ s, p i*f i)^2 ≤ (∑ i ∈ s, p i)*t := by
  let z := ∑ i ∈ s, p i*f i
  let m := ∑ i ∈ s, p i
  have hm : 0 ≤ m := sum_nonneg hp
  by_cases hm0 : m = 0
  · have hp0 : ∀ i ∈ s, p i = 0 := fun i hi =>
      le_antisymm ((single_le_sum hp hi).trans (le_of_eq hm0)) (hp i hi)
    have hz : z = 0 := sum_eq_zero fun i hi => by rw [hp0 i hi, zero_mul]
    change z^2 ≤ m*t
    simp [hz,hm0]
  · have hm' : 0 < m := lt_of_le_of_ne hm (Ne.symm hm0)
    have ha : 0 ≤ ∑ i ∈ s, p i * (m*f i-z)^2 :=
      sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
    have hb : (∑ i ∈ s, p i * (m*f i-z)^2) =
         m^2*(∑ i ∈ s, p i*(f i)^2)-m*z^2 := by
      calc
        _ = ∑ i ∈ s, (m^2*(p i*f i^2)-2*m*z*(p i*f i)+z^2*p i) := by
          apply sum_congr rfl
          intro i _
          ring
        _ = _ := by
          rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, ← mul_sum]
          change m^2*_ - 2*m*z*z + z^2*m = _
          ring
    change z^2 ≤ m*t
    apply le_of_mul_le_mul_left _ hm'
    nlinarith [mul_le_mul_of_nonneg_left h (sq_nonneg m)]

theorem jensenThinning (s : Finset ι) (a b f : ι → ℝ) (u t : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ b i) (h : ∀ i ∈ s, b i ≤ a i)
    (hu : u = ∑ i ∈ s, b i*f i)
    (ht : ∑ i ∈ s, a i*(f i)^2 ≤ t) :
    u^2 ≤ (∑ i ∈ s, b i)*t := by
  rw [hu]
  exact weightedSquare s b f t hp ((squareThinning s a b f h).trans ht)

theorem censoredTensor (x y s p : ℝ) (j : ℕ) :
    (s*p)^j * (s*x-s*y)^2 = s^(j+2)*p^j*(x-y)^2 := by
  rw [mul_pow, pow_add]
  ring

theorem signedTail (x y z : ℝ) :
    ((x*z*(y-x)-y*z*(y-x)) - (x*z*(x-y)-y*z*(x-y)))/2 =
      -z*(x-y)^2 := by ring

theorem entropyFromSteps (s : Finset ι) (a : ι → ℝ) (H d e : ℝ)
    (h : ∑ i ∈ s, a i ≤ H) (hw : ∀ i ∈ s, d-e ≤ a i) :
    s.card * (d-e) ≤ H := by
  have he := (sum_le_sum hw).trans h
  simpa only [sum_const, nsmul_eq_mul] using he

theorem entropyBudget (H d e k : ℝ) (hk : 0 < k) (h : k*(d-e) ≤ H) :
    d ≤ H/k + e := by
  rw [← sub_le_iff_le_add, le_div_iff₀ hk]
  linarith

theorem entropyInvert (m w x : ℝ) (hm : 0 < m) (hw : 0 < w)
    (h : Real.log (1+m) ≤ Real.log (1+Real.sqrt (x/w))) :
    w*m^2 ≤ x := by
  have ha := (Real.log_le_log_iff (by linarith : 0 < 1+m)
    (by positivity : 0 < 1+Real.sqrt (x/w))).mp h
  have hb : m ≤ Real.sqrt (x/w) := by linarith
  have hc : m^2 ≤ x/w := (Real.le_sqrt hm.le
    (by
      by_contra! hy
      rw [Real.sqrt_eq_zero_of_nonpos hy.le] at hb
      linarith)).mp hb
  exact (mul_comm w (m^2)).le.trans ((le_div_iff₀ hw).mp hc)

theorem entropyHalf (H k d e : ℝ) (h : d ≤ H/k+e) (h' : H/k ≤ d/2) :
    d/2 ≤ e := by linarith

theorem survivalLoss (n : ℕ) (s : ℝ) (hs : 0 ≤ s) :
    1-s^n ≤ n*(1-s) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, Nat.cast_succ]
    nlinarith [mul_le_mul_of_nonneg_left ih hs, mul_nonneg (Nat.cast_nonneg (α := ℝ) n)
      (sq_nonneg (1-s))]

theorem variationMixture (x y z s : ℝ) (hz : |z| ≤ 1) (hy : |y| ≤ 1)
    (hs : s ≤ 1) (h : x = s*y + (1-s)*z) : |x-y| ≤ 2*(1-s) := by
  rw [abs_le] at *
  constructor <;> nlinarith [mul_nonneg (sub_nonneg.mpr hs) (show 0 ≤ 2-(z-y) by linarith),
    mul_nonneg (sub_nonneg.mpr hs) (show 0 ≤ 2+(z-y) by linarith)]

theorem variationBelow (d δ s : ℝ) (hd : d < δ/2) (hh : δ ≤ d+2*(1-s)) :
    δ ≤ 4*(1-s) := by linarith

theorem chargeMiss (s δ : ℝ) (hδ : 0 < δ) (h : δ ≤ 4*(1-s)) :
    1 ≤ 4/δ*(1-s) := by field_simp; linarith

theorem recoverActive (n : ℕ) (s δ d : ℝ) (hs : 0 ≤ s) (hu : s ≤ 1)
    (hδ : 0 < δ) (h : δ ≤ d+2*(1-s)) :
    1 ≤ (if δ/2 ≤ d then s^n else 0) + ((n:ℝ)+4/δ)*(1-s) := by
  split
  · have h' := mul_nonneg (show 0 ≤ 4/δ by positivity) (sub_nonneg.mpr hu)
    linarith [survivalLoss n s hs]
  · next hd =>
    have hp := chargeMiss s δ hδ (variationBelow d δ s (lt_of_not_ge hd) h)
    linarith [mul_nonneg (Nat.cast_nonneg (α := ℝ) n) (sub_nonneg.mpr hu)]

theorem recoverWeight (s : Finset ι) (a b p : ι → ℝ) (c : ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (h : ∀ i ∈ s, 1 ≤ b i+c*p i) :
    ∑ i ∈ s, a i ≤ (∑ i ∈ s, a i*b i)+c*(∑ i ∈ s, a i*p i) := by
  rw [mul_sum, ← sum_add_distrib]
  apply sum_le_sum
  intro i hi
  nlinarith [mul_le_mul_of_nonneg_left (h i hi) (ha i hi)]

theorem retainedSubbatch (n : ℕ) (s : Finset ι) (a p : ι → ℝ) (r : ℝ)
    (hr : 0 ≤ r) (ha : ∀ i ∈ s, 0 ≤ a i) (hp : ∀ i ∈ s, r ≤ p i) :
    r^n*(∑ i ∈ s, a i) ≤ ∑ i ∈ s, a i*p i^n := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by
    rw [mul_comm]
    exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hr (hp i hi) n) (ha i hi)

theorem gapDivide (a b c : ℝ) (hc : 0 < c) (h : a+b ≤ 3*c) (hx : 0 ≤ a+b) :
    (a+b)^2/c ≤ 3*(a+b) := by
  rw [div_le_iff₀ hc]
  nlinarith [mul_le_mul_of_nonneg_left h hx]

theorem twoRejected (a b : ℝ) :
    a*b ≤ (a^2+b^2)/2 := by nlinarith [sq_nonneg (a-b)]

end Censored

section Pole
variable {ι : Type*}

theorem hotEntry (x τ : ℝ) (ht : 0 ≤ τ) (h : τ ≤ x) : τ*x ≤ x^2 := by
  nlinarith [mul_le_mul_of_nonneg_right h (ht.trans h)]

theorem poleCount (s : Finset ι) (a : ι → ℝ) (τ B : ℝ)
    (ht : 0 ≤ τ) (h : ∀ i ∈ s, τ ≤ a i) (hb : ∑ i ∈ s, a i^2 ≤ B) :
    s.card*τ^2 ≤ B := by
  have hw : ∀ i ∈ s, τ^2 ≤ a i^2 := fun i hi => pow_le_pow_left₀ ht (h i hi) 2
  simpa only [sum_const, nsmul_eq_mul] using (sum_le_sum hw).trans hb

theorem poleMass (s : Finset ι) (a c : ι → ℝ) (τ B C : ℝ)
    (ht : 0 < τ) (hC : 0 ≤ C) (h : ∀ i ∈ s, τ ≤ a i)
    (hc : ∀ i ∈ s, c i ≤ C*a i) (hb : ∑ i ∈ s, a i^2 ≤ B) :
    ∑ i ∈ s, c i ≤ C*B/τ := by
  rw [le_div_iff₀ ht, sum_mul]
  apply le_trans _ (mul_le_mul_of_nonneg_left hb hC)
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  calc
    _ ≤ C*a i*τ := mul_le_mul_of_nonneg_right (hc i hi) ht.le
    _ = C*(τ*a i) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left (hotEntry _ _ ht.le (h i hi)) hC

theorem spectralExcess (z t x : ℝ) :
    z*x^2 ≤ t*x^2 + max (z-t) 0*x^2 := by
  nlinarith [mul_le_mul_of_nonneg_right (le_max_left (z-t) 0) (sq_nonneg x)]

theorem spectralSum (s : Finset ι) (z x : ι → ℝ) (t : ℝ)
    (hn : ∑ i ∈ s, x i^2 = 1) :
    ∑ i ∈ s, z i*x i^2 ≤ t + ∑ i ∈ s, max (z i-t) 0*x i^2 := by
  have h := sum_le_sum (s := s) fun i _ => spectralExcess (z i) t (x i)
  rwa [sum_add_distrib, ← mul_sum, hn, mul_one] at h

theorem kernelAbs (s : Finset ι) (u v : ι → ℝ) (x y : ℝ)
    (ha : ∑ i ∈ s, u i^2 ≤ x^2) (hb : ∑ i ∈ s, v i^2 ≤ y^2)
    (hx : 0 ≤ x) (hy : 0 ≤ y) :
    |∑ i ∈ s, u i*v i| ≤ x*y := by
  apply rootUpper _ _ (mul_nonneg hx hy)
  rw [sq_abs, mul_pow]
  exact sumCauchy _ _ _ _ _ ha hb

theorem tracePoleBound (s : Finset ι) (cost mass v : ι → ℝ) (root : ℝ)
    (hc : ∀ i ∈ s, 0 ≤ cost i)
    (h : ∀ i ∈ s, root*(v i)^2 ≤ mass i) :
    root*(∑ i ∈ s, cost i*(v i)^2) ≤ ∑ i ∈ s, cost i*mass i := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [mul_left_comm]
  exact mul_le_mul_of_nonneg_left (h i hi) (hc i hi)

theorem positiveCompression (x t z B : ℝ) (hx : 1 ≤ x)
    (hz : 0 ≤ z) (h : x ≤ t+z) (hb : x*z ≤ B) : x ≤ t+B := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hx) hz]

theorem compressedBudget (x t z B : ℝ) (hx : 0 ≤ x)
    (h : x ≤ t+z) (hb : x*z ≤ B) : x*(x-t) ≤ B := by
  nlinarith [mul_le_mul_of_nonneg_left h hx]

theorem signedCancellation (a b c : ℝ) :
    (a+b)^2*c + (a-b)^2*c = 2*c*(a^2+b^2) := by ring

theorem positiveMatrixDiagonal (u v : ℝ) :
    (u*v)^2 = u^2*v^2 := by ring

theorem twoProbes (a b : ℝ) (hb : 0 ≤ b)
    (ha' : a ≤ 1) (hb' : b ≤ 1) :
    1-a*b ≤ (1-a)+(1-b) ∧ 0 ≤ 1-a*b := by
  constructor
  · nlinarith [mul_nonneg (sub_nonneg.mpr ha') (sub_nonneg.mpr hb')]
  · nlinarith [mul_le_mul ha' hb' hb (by norm_num : (0:ℝ) ≤ 1) ]

theorem supportUpper (s : Finset ι) (f a b p : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, f i ≤ a i+b i) :
    ∑ i ∈ s, p i*f i ≤ (∑ i ∈ s, p i*a i)+(∑ i ∈ s, p i*b i) := by
  rw [← sum_add_distrib]
  exact sum_le_sum fun i hi => by
    rw [← mul_add]
    exact mul_le_mul_of_nonneg_left (h i hi) (hp i hi)

theorem thresholdPoint (a b : ℝ) : (if b < a then b else a) = min a b := by
  split
  · next h => exact (min_eq_right h.le).symm
  · next h => exact (min_eq_left (le_of_not_gt h)).symm

theorem thresholdSum (s : Finset ι) (a b : ι → ℝ) :
    (∑ i ∈ s, if b i < a i then b i else a i) = ∑ i ∈ s, min (a i) (b i) :=
  sum_congr rfl fun _ _ => thresholdPoint _ _

theorem thresholdBest (s : Finset ι) (a b : ι → ℝ) (f : ι → Bool) :
    (∑ i ∈ s, min (a i) (b i)) ≤ ∑ i ∈ s, if f i then b i else a i := by
  apply sum_le_sum
  intro i _
  split
  · exact min_le_right _ _
  · exact min_le_left _ _

theorem thresholdLoss (a b : ℝ) :
    (if b < a then 0 else a) + (if b < a then b else 0) = min a b := by
  rw [← thresholdPoint]
  split <;> simp

theorem thresholdCharge (a b L : ℝ) (hL : 0 < L) (ha : 0 ≤ a) :
    (if b/L < a then b else 0) ≤ L*(min a (b/L)) := by
  split
  · next h => rw [min_eq_right h.le, mul_div_cancel₀ _ hL.ne']
  · next h => rw [min_eq_left (le_of_not_gt h)]; exact mul_nonneg hL.le ha

theorem clippingMono (a b c d : ℝ) (ha : a ≤ c) (hb : b ≤ d) :
    min a b ≤ min c d := min_le_min ha hb

theorem clippingUnion (a b c : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    min (a+b) c ≤ min a c + min b c := by
  rcases le_total a c with h | h
  · rw [min_eq_left h]
    rcases le_total b c with h' | h'
    · rw [min_eq_left h']; exact min_le_left _ _
    · rw [min_eq_right h']; exact (min_le_right _ _).trans (by linarith)
  · rw [min_eq_right h]
    exact (min_le_right _ _).trans (le_add_of_nonneg_right (le_min hb hc))

theorem clippedSelection (s : Finset ι) (a : ι → ℝ) (x : ℝ)
    (hn : s.Nonempty) (h : s.card*x < ∑ i ∈ s, a i) :
    ∃ i ∈ s, x < a i := by
  obtain ⟨i, hi, hy⟩ := exists_max_image s a hn
  refine ⟨i, hi, ?_⟩
  by_contra! hx
  have hg := sum_le_sum (s := s) fun j hj => (hy j hj).trans hx
  rw [sum_const, nsmul_eq_mul] at hg
  exact (not_le.mpr h) hg

theorem overlapSplitting (a b z d : ℝ) (ha : 0 ≤ a) (hb : a ≤ b)
    (hd : z ≤ d*b) : z*(a/b) ≤ d*a := by
  by_cases hx : b = 0
  · have : a = 0 := by linarith
    simp [this]
  have hp : 0 < b := lt_of_le_of_ne (ha.trans hb) (Ne.symm hx)
  rw [← mul_div_assoc, div_le_iff₀ hp]
  nlinarith [mul_le_mul_of_nonneg_right hd ha]

theorem removeLabels (s : Finset ι) (p : ι → ℝ) (C L : ℝ)
    (h : ∀ i ∈ s, p i ≤ C/L) :
    ∑ i ∈ s, p i ≤ (s.card:ℝ)*C/L := by
  have hi := sum_le_sum h
  rwa [sum_const, nsmul_eq_mul, ← mul_div_assoc] at hi

theorem overlapParameters (S H x y : ℝ) (hs : 0 < S) (hh : 0 < H) :
    S/H*x*(y*H/S) = x*y := by field_simp

theorem strictGrowth (α c C : ℝ) (hα : α < 1) (h : 2*C*c < (1-α)/2) :
    α+2*C*c < 1 := by linarith

theorem expTailContra (H α c C : ℝ) (hc : c ≤ 1) (ha : 0 ≤ α*H)
    (h : Real.log 2 + (α+2*C*c)*H < H) :
    (1+c*Real.exp (α*H))*Real.exp (2*C*c*H) < Real.exp H := by
  have hp : 1 ≤ Real.exp (α*H) := Real.one_le_exp_iff.mpr ha
  have hb : 1 + c*Real.exp (α*H) ≤ 2*Real.exp (α*H) := by
    nlinarith
  apply lt_of_le_of_lt (mul_le_mul_of_nonneg_right hb (Real.exp_pos _).le)
  rw [mul_assoc, ← Real.exp_add]
  have ht := Real.exp_lt_exp.mpr h
  rw [Real.exp_add, Real.exp_log (by norm_num : (0:ℝ) < 2)] at ht
  rwa [← add_mul]

end Pole


section Fold

theorem foldPeriod (w : ℕ) :
    12 * (4*(w+1)) = 48*(w+1) ∧ 24 * (2*(w+1)) = 48*(w+1) := by
  constructor <;> ring

theorem foldArea (a r : ℝ) : (48*a)*r = (2*a)*(24*r) ∧
    (48*a)*r = (4*a)*(12*r) := by
  constructor <;> ring

theorem fourGaps (w s t : ℝ) (hw : 0 ≤ w)
    (hs : 0 ≤ s) (ht : 0 ≤ t) (ht' : t ≤ 2*(w+1)) :
    let a := w+1
    let x := 12*a+s
    let y := 8*a
    let z := -4*a-t
    let u := -8*a
    w+2 ≤ x-y-w ∧ w+2 ≤ y-z-w ∧ w+2 ≤ z-u-w := by
  dsimp
  constructor
  · linarith
  constructor <;> linarith

theorem mirrorSquare (a b c d x : ℝ) (hx : 0 ≤ x) (hb : |a-b| ≤ x)
    (hc : |a-c| ≤ x) (hd : |d-a| ≤ x) :
    a-b-c+d ≤ 4*x := by
  obtain ⟨_,hb'⟩ := abs_le.mp hb
  obtain ⟨_,hc'⟩ := abs_le.mp hc
  obtain ⟨_,hd'⟩ := abs_le.mp hd
  linarith

theorem mirrorSum {ι : Type*} (s : Finset ι) (f g : ι → ℝ) :
    ∑ i ∈ s, (f i-g i)^2 = (∑ i ∈ s, f i*f i) - (∑ i ∈ s, f i*g i)
            - (∑ i ∈ s, g i*f i) + (∑ i ∈ s, g i*g i) := by
  rw [← sum_sub_distrib, ← sum_sub_distrib, ← sum_add_distrib]
  exact sum_congr rfl fun _ _ => by ring

theorem longTilt (U D κ : ℝ) (hD : 0 < D) :
    min (Real.exp (κ*U)) (κ*U/D)*D ≤ κ*U := by
  apply (le_div_iff₀ hD).mp
  exact min_le_right _ _

theorem longExponent (U D κ R c : ℝ) (hr : R*D ≤ κ*U) (hc : 0 ≤ c) :
    Real.exp (c*(3*R+2)*D) ≤ Real.exp (3*c*κ*U+2*c*D) := by
  apply Real.exp_le_exp.mpr
  linarith [mul_le_mul_of_nonneg_left hr hc]

theorem gramShift (x y t r : ℝ) (h : y ≤ x) (h' : x ≤ y+t*r) :
    0 ≤ x-y ∧ x-y ≤ t*r := by constructor <;> linarith

theorem gramForm (x y m n : ℝ) (hx : x ≠ 0) (hy : y^2=x) (hm : m=x*n) :
    (m/y)^2=x*n^2 := by
  rw [div_pow, hy, hm, mul_pow]
  field_simp

theorem gramClipping (z t : ℝ) (ht : 1 ≤ t) :
    0 ≤ max (z-1) 0 - max (z-t) 0 ∧
    max (z-1) 0 - max (z-t) 0 ≤ t-1 := by
  constructor
  · exact sub_nonneg.mpr (max_le_max (by linarith) le_rfl)
  rcases le_total t z with h | h
  · rw [max_eq_left (by linarith : 0 ≤ z-1), max_eq_left (by linarith : 0 ≤ z-t)]
    linarith
  · rw [max_eq_right (by linarith : z-t ≤ 0), sub_zero]
    exact max_le (by linarith) (by linarith)

end Fold

section Repeated
variable {ι : Type*}

theorem missProduct (s : Finset ι) (a : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, a i ≤ 1) :
    1-(∏ i ∈ s, a i) ≤ ∑ i ∈ s, (1-a i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert i s hi ih =>
    have ha' : ∀ j ∈ s, 0 ≤ a j := fun j hj => ha j (mem_insert_of_mem hj)
    have hb' : ∀ j ∈ s, a j ≤ 1 := fun j hj => hb j (mem_insert_of_mem hj)
    have hp : ∏ j ∈ s, a j ≤ 1 := prod_le_one ha' hb'
    have h := hb i (mem_insert_self _ _)
    rw [prod_insert hi, sum_insert hi]
    nlinarith [ih ha' hb', mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hp)]

theorem inclusionAll (s : Finset ι) (a : ι → ℝ) :
    (∏ i ∈ s, (1-a i)) = ∑ t ∈ s.powerset, ∏ i ∈ t, -a i := by
  classical
  simp_rw [sub_eq_add_neg]
  exact Finset.prod_one_add _

theorem repeatedHS (s : Finset ι) (a : ι → ℝ) (h : ℕ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, a i ≤ 1) (hh : 2 ≤ h) :
    (∑ i ∈ s, (a i)^h) ≤ ∑ i ∈ s, (a i)^2 :=
  sum_le_sum fun i hi => pow_le_pow_of_le_one (ha i hi) (hb i hi) hh

theorem rowPowerUpper (s : Finset ι) (a : ι → ℝ) (r : ℝ) (h : ℕ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, a i ≤ r) :
    (∑ i ∈ s, (a i)^h) ≤ (s.card:ℝ)*r^h := by
  have h' := sum_le_sum (s := s) (g := fun _ => r^h)
    fun i hi => pow_le_pow_left₀ (ha i hi) (hb i hi) h
  rwa [sum_const, nsmul_eq_mul] at h'

theorem rounded (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1) :
    let y : ℝ := if 1/2 ≤ x then 1 else 0
    y ≤ 2*x ∧ 1-y ≤ 2*(1-x) := by
  dsimp
  split <;> constructor <;> linarith

theorem roundedMoment (s : Finset ι) (a b : ι → ℝ) (h : ℕ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, a i ≤ 2*b i) :
    (∑ i ∈ s, (a i)^h) ≤ 2^h*∑ i ∈ s, (b i)^h := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  rw [← mul_pow]
  exact pow_le_pow_left₀ (ha i hi) (hb i hi) _

theorem linearized (s : Finset ι) (p : ι → ℝ) (L c : ℝ) (n : ℕ) :
    c + (∑ i ∈ s, ((n:ℝ)+1)/L*(p i)^n*p i) =
     c + (∑ i ∈ s, (p i)^(n+1))/L + (n:ℝ)/L*(∑ i ∈ s, (p i)^(n+1)) := by
  have h : (∑ i ∈ s, ((n:ℝ)+1)/L*(p i)^n*p i) =
      ((n:ℝ)+1)/L*(∑ i ∈ s, (p i)^(n+1)) := by
    rw [mul_sum]
    exact sum_congr rfl fun _ _ => by rw [pow_succ, mul_assoc]
  rw [h]
  ring

theorem weightCap (L p : ℝ) (n : ℕ)
    (hp : 0 ≤ p) (hp' : p ≤ 1) (hl : 0 < L) :
    ((n:ℝ)+1)/L*p^n ≤ ((n:ℝ)+1)/L := by
  exact mul_le_of_le_one_right (by positivity) (pow_le_one₀ hp hp')

theorem momentMatch (p : ℝ) (n : ℕ) :
    (p^n)^(n+1) = (p^(n+1))^n := by rw [← pow_mul, ← pow_mul, Nat.mul_comm]

theorem squareDual (s : Finset ι) (p : ι → ℝ) (L t : ℝ)
    (hl : 0 < L) (ht : ∑ i ∈ s, (p i)^2 ≤ L*t) :
    (∑ i ∈ s, (2/L*p i)^2) ≤ 4*t/L := by
  simp_rw [mul_pow]
  rw [← mul_sum]
  apply le_trans (mul_le_mul_of_nonneg_left ht (sq_nonneg _))
  apply le_of_eq
  field_simp
  ring

theorem rowMassLower (s : Finset ι) (w p : ι → ℝ) (L Z m : ℝ) (hl : 0 < L)
    (hw : ∑ i ∈ s, (w i)^2 ≤ Z/L)
    (hm : m^2 ≤ (∑ i ∈ s, w i*p i)^2) :
    L*m^2 ≤ Z*∑ i ∈ s, (p i)^2 := by
  have h := sumCauchy s w p _ _ hw le_rfl
  apply (le_div_iff₀' hl).mp
  rw [← div_mul_eq_mul_div]
  exact hm.trans h

end Repeated


section Controls

theorem rankHalf {R : Type*} [Ring R] (e : R) (he : e*e=e) :
    (1+e)*(1+e) = 1+e+e+e := by
  rw [add_mul, mul_add e, mul_one, one_mul, he, add_assoc (1+e)]

theorem rankUpdate (x y : ℝ) :
    x+y+x*y = (1+x)*(1+y)-1 := by ring

theorem retainedRoot (j n a : ℝ) (hn : 0 < n) :
    1+a*(n-j)/n = 1+a*(1-j/n) := by field_simp

theorem changedEnds (n b : ℝ) (hn : 0 < n) :
    n*(n-1)*(b/n)*(b/n) = b^2*(1-1/n) := by field_simp

theorem switchedPair (n : ℝ) (hn : 0 < n) :
    n^2*(2*(1/n)^2)=2 ∧ n^2*(2*(1/n))=2*n := by
  constructor <;> field_simp

theorem heatCurvature (p q u v : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2=p*q*u*v*(u-v)^2 := by ring

theorem heatFlow (p q v w : ℝ) :
    (p+q)*(p*v^2+q*w^2)-(p*v+q*w)^2=p*q*(v-w)^2 := by ring

theorem affinityStrict (p q : ℝ) (h : p ≠ q) :
    4*p*q < (p+q)^2 := by
  nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr h)]

theorem maxwellFlux : ((4 : ℝ)/3)^3 = 64/27 := by norm_num

theorem twoLoop : 2-40*((1 : ℝ)/20) = 0 := by norm_num

end Controls

#print axioms sumCauchy
#print axioms rootUpper
#print axioms sumCost
#print axioms heatDiff
#print axioms shapeBetween
#print axioms positiveClosure
#print axioms powerMeanEntry
#print axioms powerMeanSum
#print axioms maskedHS
#print axioms undoQuadratic
#print axioms shiftRare
#print axioms varianceExpand
#print axioms varianceRow
#print axioms varianceComplement
#print axioms varianceEven
#print axioms magneticCurvature
#print axioms oddProjection
#print axioms shiftChord
#print axioms stepSlope
#print axioms stepBend
#print axioms sumBend
#print axioms sumRemainder
#print axioms geometricBound
#print axioms triangularBound
#print axioms traceRemainder
#print axioms matrixSwap
#print axioms taggedSwap
#print axioms orderedCubic
#print axioms detectTelescope
#print axioms detectSum
#print axioms commPowerStep
#print axioms linearMask
#print axioms linearAtFlat
#print axioms centeredGap
#print axioms swapWithProjection
#print axioms binaryCost
#print axioms squareThinning
#print axioms weightedSquare
#print axioms jensenThinning
#print axioms censoredTensor
#print axioms signedTail
#print axioms entropyFromSteps
#print axioms entropyBudget
#print axioms entropyInvert
#print axioms entropyHalf
#print axioms survivalLoss
#print axioms variationMixture
#print axioms variationBelow
#print axioms chargeMiss
#print axioms recoverActive
#print axioms recoverWeight
#print axioms retainedSubbatch
#print axioms gapDivide
#print axioms twoRejected
#print axioms hotEntry
#print axioms poleCount
#print axioms poleMass
#print axioms spectralExcess
#print axioms spectralSum
#print axioms kernelAbs
#print axioms tracePoleBound
#print axioms positiveCompression
#print axioms compressedBudget
#print axioms signedCancellation
#print axioms positiveMatrixDiagonal
#print axioms twoProbes
#print axioms supportUpper
#print axioms thresholdPoint
#print axioms thresholdSum
#print axioms thresholdBest
#print axioms thresholdLoss
#print axioms thresholdCharge
#print axioms clippingMono
#print axioms clippingUnion
#print axioms clippedSelection
#print axioms overlapSplitting
#print axioms removeLabels
#print axioms overlapParameters
#print axioms strictGrowth
#print axioms expTailContra
#print axioms foldPeriod
#print axioms foldArea
#print axioms fourGaps
#print axioms mirrorSquare
#print axioms mirrorSum
#print axioms longTilt
#print axioms longExponent
#print axioms gramShift
#print axioms gramForm
#print axioms gramClipping
#print axioms missProduct
#print axioms inclusionAll
#print axioms repeatedHS
#print axioms rowPowerUpper
#print axioms rounded
#print axioms roundedMoment
#print axioms linearized
#print axioms weightCap
#print axioms momentMatch
#print axioms squareDual
#print axioms rowMassLower
#print axioms rankHalf
#print axioms rankUpdate
#print axioms retainedRoot
#print axioms changedEnds
#print axioms switchedPair
#print axioms heatCurvature
#print axioms heatFlow
#print axioms affinityStrict
#print axioms maxwellFlux
#print axioms twoLoop

end Pole196
