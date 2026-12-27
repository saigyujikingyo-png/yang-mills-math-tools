import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite parts of the pair updates, conditional truncation, ordered product,
   wall tests and real estimates in the local action calculation. -/
noncomputable section
namespace Doubles221
open Finset
open scoped InnerProductSpace
variable {ι κ : Type*}

section Exchanges

theorem cancelEnds (x y u v a b c d : ℝ)
    (hx : 0 < x) (hy : 0 < y) (hu : 0 < u) (hv : 0 < v)
    (ha : 0 < a) (hd : 0 < d) :
    ((x*b*v)*(u*c*y))/((x*a*y)*(u*d*v)) = b*c/(a*d) := by
  field_simp

theorem metFlow (x y : ℝ) (hx : 0 < x) :
    x * min 1 (y/x) = min x y := by
  rw [mul_min_of_nonneg _ _ hx.le, mul_one, mul_div_cancel₀ _ hx.ne']

theorem detailed (a b c d : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) :
    a*d * min 1 (b*c/(a*d)) = b*c * min 1 (a*d/(b*c)) := by
  rw [metFlow _ _ (mul_pos ha hd), metFlow _ _ (mul_pos hb hc), min_comm]

theorem twoCalls (a b c d : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) :
    b*c * min 1 (a*d/(b*c)) = a * (d * min 1 (b*c/(a*d))) := by
  rw [← mul_assoc, detailed _ _ _ _ ha hb hc hd]

theorem kernelDensity (a b c d : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) :
    d * min 1 (b*c/(a*d)) = b * min (d/b) (c/a) := by
  rw [mul_min_of_nonneg _ _ hd.le, mul_min_of_nonneg _ _ hb.le, mul_one,
      mul_div_cancel₀ _ hb.ne']
  congr 1
  field_simp

theorem ratioFloor (a b c d R : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 ≤ c) (hd : 0 ≤ d) (h1 : a ≤ R) (h2 : b ≤ R)
    (h3 : c ≤ R) (h4 : d ≤ R) :
    c*d/R^2 ≤ min (d/b) (c/a) := by
  have hr := ha.trans_le h1
  apply le_min
  · rw [div_le_div_iff₀ (pow_pos hr 2) hb]
    calc c*d*b = c*b*d := by ring
         _ ≤ R^2*d := by
            rw [sq]
            exact mul_le_mul_of_nonneg_right (mul_le_mul h3 h2 hb.le hr.le) hd
         _ = d*R^2 := by ring
  · rw [div_le_div_iff₀ (pow_pos hr 2) ha]
    rw [mul_assoc, sq]
    exact mul_le_mul_of_nonneg_left (mul_le_mul h4 h1 ha.le hr.le) hc

theorem retainedDefect (a b x y : ℝ)
    (hx : x ≤ a) (hy : y ≤ b) :
    a*b - x*y ≤ (a-x)*b + a*(b-y) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy)]

theorem lowPairCharge (full kept lost q r : ℝ) (h1 : full ≤ kept + lost)
    (h2 : kept ≤ q) (h3 : q ≤ r) : full ≤ r + lost := by linarith

theorem flowCap (s a b : ℝ) (h1 : s ≤ a) (h2 : s ≤ b) :
    s ≤ min a b := le_min h1 h2

theorem acceptedRatio (a b R : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hR : 0 < R) (h1 : a ≤ R) (h2 : b ≤ R) :
    a*b/R ≤ min a b := by
  rw [div_le_iff₀ hR, min_mul_of_nonneg _ _ hR.le]
  exact le_min (mul_le_mul_of_nonneg_left h2 ha.le)
    (by rw [mul_comm a]; exact mul_le_mul_of_nonneg_left h1 hb.le)

theorem capMass (f a l : ℝ) (hf : 0 ≤ f) (ha : 0 ≤ a)
    (hl : 0 < l) :
    0 ≤ f*a/max a l ∧ f*a/max a l ≤ f := by
  have hm : 0 < max a l := hl.trans_le (le_max_right _ _)
  exact ⟨div_nonneg (mul_nonneg hf ha) hm.le,
    (div_le_iff₀ hm).mpr (mul_le_mul_of_nonneg_left (le_max_left _ _) hf)⟩

theorem capExact (f a l : ℝ) (hl : 0 < l) (ha : l ≤ a) :
    f*a/max a l = f := by
  rw [max_eq_left ha, mul_div_cancel_right₀ _ (hl.trans_le ha).ne']

theorem capLipschitz (b c a d l : ℝ) (hl : 0 < l)
    (ha : l ≤ a) (hd : l ≤ d) (hc : |c| ≤ 1) :
    |b/a-c/d| ≤ |b-c|/l + |d-a|/l^2 := by
  have ha' := hl.trans_le ha
  have hd' := hl.trans_le hd
  have h : b/a-c/d = (b-c)/a + c*(d-a)/(a*d) := by field_simp; ring
  rw [h]
  refine (abs_add_le _ _).trans (add_le_add ?_ ?_)
  · rw [abs_div, abs_of_pos ha']
    exact div_le_div_of_nonneg_left (abs_nonneg _) hl ha
  · rw [abs_div, abs_of_pos (mul_pos ha' hd'), abs_mul]
    have h1 : |c| * |d-a| ≤ |d-a| := by
      simpa only [one_mul] using mul_le_mul_of_nonneg_right hc (abs_nonneg (d-a))
    have h2 : l^2 ≤ a*d := by rw [sq]; exact mul_le_mul ha hd hl.le ha'.le
    exact (div_le_div_of_nonneg_right h1 (mul_pos ha' hd').le).trans
      (div_le_div_of_nonneg_left (abs_nonneg _) (pow_pos hl 2) h2)
end Exchanges

section Mixing
variable [Fintype ι] [Fintype κ]

theorem clipBad (x y : ℝ) : |x-y| = x-y + 2*max (y-x) 0 := by
  rcases le_total x y with h | h
  · rw [abs_of_nonpos (sub_nonpos.mpr h), max_eq_left (sub_nonneg.mpr h)]
    ring
  · rw [abs_of_nonneg (sub_nonneg.mpr h), max_eq_right (sub_nonpos.mpr h)]
    ring

omit [Fintype ι] in
theorem rowCost (K π : κ → ℝ) (r : ℝ)
    (hk : ∑ j, K j = 1) (hp : ∑ j, π j = 1) :
    ∑ j, |K j - r*π j| = 1-r + 2*∑ j, max (r*π j - K j) 0 := by
  simp_rw [clipBad]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hk, hp, mul_one]

theorem zeroMove (z : ι → ℝ) (K : ι → κ → ℝ) (π : κ → ℝ) (r : ℝ)
    (hz : ∑ i, z i = 0) :
    ∑ j, |∑ i, z i * K i j| ≤ ∑ i, |z i| * ∑ j, |K i j - r*π j| := by
  simp_rw [mul_sum]
  rw [sum_comm (f := fun i j => |z i| * |K i j - r * π j|)]
  apply sum_le_sum
  intro j _
  have h : ∑ i, z i*K i j = ∑ i, z i*(K i j-r*π j) := by
    simp_rw [mul_sub]
    rw [sum_sub_distrib, ← sum_mul, hz, zero_mul, sub_zero]
  rw [h]
  refine (abs_sum_le_sum_abs _ _).trans ?_
  simp_rw [abs_mul]
  exact le_rfl

omit [Fintype κ] in
theorem stationaryDifference (π k : ι → ℝ) (q : ℝ)
    (hp : ∀ i, 0 ≤ π i) (hk : ∀ i, 0 ≤ k i) (hq : 0 ≤ q)
    (ht : ∑ i, π i = 1) (hs : ∑ i, π i * k i = q) :
    ∑ i, π i * |k i - q| ≤ 2*q := by
  calc
    _ ≤ ∑ i, π i * (k i + q) := by
      apply sum_le_sum
      intro i _
      exact mul_le_mul_of_nonneg_left
        ((abs_sub _ _).trans (by rw [abs_of_nonneg (hk i), abs_of_nonneg hq])) (hp i)
    _ = _ := by
      simp_rw [mul_add]
      rw [sum_add_distrib, ← sum_mul, ht, hs]
      ring

omit [Fintype ι] [Fintype κ] in
theorem stepBound (a b d r : ℝ) (t : ℕ) (hr : r ≤ 1)
    (h : a ≤ (1-r)^t + 2*d) (hb : b ≤ (1-r)*a + 2*r*d) :
    b ≤ (1-r)^(t+1) + 2*d := by
  rw [pow_succ]
  nlinarith [mul_nonneg (sub_nonneg.mpr hr) (sub_nonneg.mpr h)]

omit [Fintype ι] [Fintype κ] in
theorem noVisit (a : ℝ) (ha' : a ≤ 1) (t : ℕ) :
    1-(t:ℝ)*a ≤ (1-a)^t := by
  induction t with
  | zero => simp
  | succ t ih =>
    rw [pow_succ, Nat.cast_succ]
    nlinarith [mul_nonneg (sub_nonneg.mpr ha') (sub_nonneg.mpr ih),
      mul_nonneg (Nat.cast_nonneg (α := ℝ) t) (sq_nonneg a)]

end Mixing

section Ordered
variable [Fintype ι] [Fintype κ]

omit [Fintype κ] in
theorem kernelStep (w x y : ι → ℝ) (e : ℝ)
    (hw : ∀ i, 0 ≤ w i) (hx : ∀ i, |x i-y i| ≤ e) :
    |∑ i, w i * x i - ∑ i, w i * y i| ≤ (∑ i, w i)*e := by
  rw [← sum_sub_distrib, sum_mul]
  refine (abs_sum_le_sum_abs _ _).trans ?_
  apply sum_le_sum
  intro i _
  rw [← mul_sub, abs_mul, abs_of_nonneg (hw i)]
  exact mul_le_mul_of_nonneg_left (hx i) (hw i)

omit [Fintype κ] in
theorem kernelPerturb (w v x : ι → ℝ) (e M : ℝ)
    (hw : ∀ i, |w i-v i| ≤ e) (hx : ∀ i, |x i| ≤ M) :
    |∑ i, w i * x i - ∑ i, v i * x i| ≤ Fintype.card ι * (e*M) := by
  rw [← sum_sub_distrib]
  refine (abs_sum_le_sum_abs _ _).trans ?_
  calc
    _ ≤ ∑ _i : ι, e*M := by
      apply sum_le_sum
      intro i _
      rw [← sub_mul, abs_mul]
      exact mul_le_mul (hw i) (hx i) (abs_nonneg _) ((abs_nonneg _).trans (hw i))
    _ = _ := by simp

omit [Fintype κ] in
theorem increment (w v x y : ι → ℝ) :
    ∑ i, w i * x i - ∑ i, v i * y i =
      ∑ i, (w i-v i)*x i + ∑ i, v i*(x i-y i) := by
  simp_rw [sub_mul, mul_sub, sum_sub_distrib]
  ring

omit [Fintype κ] in
theorem loseMass (u x y w : ι → ℝ)
    (hu : ∀ i, u i ≤ x i) (hw : ∀ i, w i ≤ y i) :
    ∑ i, (x i*y i - u i*w i) ≤
      ∑ i, (x i-u i)*y i + ∑ i, x i*(y i-w i) := by
  rw [← sum_add_distrib]
  exact sum_le_sum (fun i _ => retainedDefect _ _ _ _ (hu i) (hw i))

omit [Fintype ι] [Fintype κ] in
theorem stepApprox (D D' n ε : ℝ) (he : 0 ≤ ε)
    (h : D ≤ 2*n*ε) (h' : D' ≤ (1+ε)*D + ε) (hn' : 2*n*ε ≤ 1) :
    D' ≤ 2*(n+1)*ε := by
  nlinarith [mul_nonneg he (sub_nonneg.mpr hn'), mul_nonneg he (sub_nonneg.mpr h)]

omit [Fintype ι] [Fintype κ] in
theorem divideActual (x y : ℝ) (hx : 0 < x) (hy : y ≤ x) :
    x * |1-y/x| = x-y := by
  rw [show 1-y/x = (x-y)/x by field_simp, abs_div, abs_of_nonneg (sub_nonneg.mpr hy), abs_of_pos hx,
    mul_div_cancel₀ _ hx.ne']

omit [Fintype ι] [Fintype κ] in
theorem invertedInfo (f a : ℝ) (hf : 0 < f) (ha : a ≤ 1/f) :
    f*a ≤ 1 := by
  rw [le_div_iff₀ hf] at ha
  exact (mul_comm _ _).trans_le ha

omit [Fintype ι] [Fintype κ] in
theorem oddsCut (a b r : ℝ)
    (h : b ≤ r*a) : min a b ≤ r*a :=
  (min_le_right _ _).trans h

omit [Fintype ι] [Fintype κ] in
theorem productChange (x y u v e R : ℝ)
    (hx : |x-u| ≤ e) (hy : |y-v| ≤ e) (hu : |u| ≤ R) (hv : |y| ≤ R) :
    |x*y-u*v| ≤ 2*e*R := by
  have q : x*y-u*v = (x-u)*y + (y-v)*u := by ring
  rw [q]
  have he := (abs_nonneg _).trans hx
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_mul]
  have a := mul_le_mul hx hv (abs_nonneg y) he
  have b := mul_le_mul hy hu (abs_nonneg u) he
  linarith

end Ordered

section Geometry
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem adjointRemoval (F A P f : E) :
    ⟪F,f⟫_ℝ - ⟪F,P⟫_ℝ =
      ⟪A,f-P⟫_ℝ + ⟪F-A,f⟫_ℝ - ⟪F-A,P⟫_ℝ := by
  simp only [inner_sub_right, inner_sub_left]
  ring

theorem projectionError (x y z : E) (h : ⟪x-y,y⟫_ℝ = 0)
    (hz : z=x-y) : ‖x‖^2 = ‖z‖^2 + ‖y‖^2 := by
  rw [hz, norm_sub_sq_real]
  rw [inner_sub_left, real_inner_self_eq_norm_sq] at h
  linarith

theorem harmonicEnergy (u v a b : ℝ) :
    (u-v)*(a^2*u-b^2*v) = (a*u-b*v)^2 - (a-b)^2*u*v := by ring

theorem harmonicCost (u v a b : ℝ) :
    (a*u-b*v)^2 ≤ (u-v)*(a^2*u-b^2*v) + (a-b)^2*(u^2+v^2)/2 := by
  rw [harmonicEnergy]
  nlinarith [sq_nonneg ((a-b)*(u-v))]

theorem productDerivative (s t u v : ℝ) :
    s*u-t*v = s*(u-v) + (s-t)*v := by ring

theorem frameAction (u v p q : ℝ) :
    u*p - v*q = (u-v)*p + v*(p-q) := by ring

theorem orthogonalForce (w f : E) : ⟪w,f⟫_ℝ - ⟪f,w⟫_ℝ = 0 := by
  rw [real_inner_comm, sub_self]

theorem exactDifference (a b c d : ℝ) :
    (a-b)*(c-d) = a*c + b*d - (a*d+b*c) := by ring

theorem swappedScore (a b c d : ℝ) :
    (a-b)*(d-c) = -((a-b)*(c-d)) := by ring

theorem scoreBound (a b c d : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 1)
    (hb : 0 ≤ b) (hb' : b ≤ 1) (hc : 0 ≤ c) (hc' : c ≤ 1)
    (hd : 0 ≤ d) (hd' : d ≤ 1) : |(a-b)*(c-d)| ≤ 1 := by
  rw [abs_mul]
  have h1 : |a-b| ≤ 1 := by rw [abs_le]; constructor <;> linarith
  have h2 : |c-d| ≤ 1 := by rw [abs_le]; constructor <;> linarith
  simpa using mul_le_mul h1 h2 (abs_nonneg _) zero_le_one

theorem gaussianBlock (x y c : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hc : c^2 ≤ x*y) :
    1 ≤ (1+2*x)*(1+2*y)-4*c^2 := by nlinarith

theorem strictGain (x y c : ℝ) (hc : c ≠ 0) :
    (1+2*x)*(1+2*y)-4*c^2 < (1+2*x)*(1+2*y) := by
  linarith [sq_pos_of_ne_zero hc]

theorem heatRoot (x : ℝ) (hx : 0 < x) : (x + x⁻¹)*x - x^2 = 1 := by
  rw [add_mul, inv_mul_cancel₀ hx.ne']
  ring

theorem overlapSquare (a b c : ℝ) (ha : 0 ≤ a)
    (h : a ≤ b+c) : a^2 ≤ 2*(b^2+c^2) := by
  nlinarith [sq_nonneg (b-c)]

theorem steinCharge (s m q d r z : ℝ)
    (h : s - m + q - d = 0) (hq : |q| ≤ r) (hd : |d| ≤ z) :
    m-r-z ≤ s := by
  rw [abs_le] at hq hd
  linarith

theorem boxMixture (x a b s t : ℝ) (hx : x ≤ a + b)
    (ha : a ≤ s) (hb : b ≤ t-s) : x ≤ t := by linarith

theorem blockBalance (n m a b g r : ℝ)
    (hn : 0 ≤ n) (ha : 0 ≤ a) (hb : 0 ≤ b) (hm : m ≤ n*r)
    (hr : (a+b)*r ≤ a-g) :
    -a*(n-m)+b*m ≤ -g*n := by
  nlinarith [mul_le_mul_of_nonneg_left hm (add_nonneg ha hb),
    mul_le_mul_of_nonneg_left hr hn]

theorem gaussianRate (s h t : ℝ) (hs : 0 < s)
    (ht : t = h*s) : (t/s)^3 = h^3 := by rw [ht, mul_div_cancel_right₀ _ hs.ne']

theorem collisionLower (q x n : ℝ) (hn : 0 ≤ n)
    (h : q ≤ x) : 1 - n*x ≤ 1 - n*q := by nlinarith

end Geometry

section Tables
variable [Fintype ι] [Fintype κ]

theorem fourCorners (f : ι → κ → ℝ) (w : ι → ℝ) (v : κ → ℝ)
    (hf : ∀ i j, 0 < f i j) (x : ι) (y : κ) :
    (∑ i, ∑ j, w i * v j * (f x j * f i y) *
      min 1 (f x y * f i j / (f x j * f i y))) =
    f x y * ∑ i, ∑ j, w i * v j * f i j *
      min 1 (f x j * f i y / (f x y * f i j)) := by
  simp_rw [mul_sum]
  refine sum_congr rfl (fun i _ => sum_congr rfl (fun j _ => ?_))
  rw [mul_assoc (w i * v j) (f x j * f i y),
    twoCalls _ _ _ _ (hf x y) (hf x j) (hf i y) (hf i j)]
  ring

theorem resampledLaw (f : ι → κ → ℝ) (w : ι → ℝ) (v : κ → ℝ)
    (hf : ∀ i j, 0 < f i j) (x : ι) (y : κ)
    (hw : ∑ i, w i * f i y = 1) (hv : ∑ j, v j * f x j = 1) :
    (∑ i, ∑ j, w i * v j * f i j *
        (f x j * f i y / (f x y*f i j))) = 1/f x y := by
  calc
    _ = (∑ i, w i * f i y) * (∑ j, v j * f x j) * (1/f x y) := by
      rw [sum_mul, sum_mul]
      refine sum_congr rfl (fun i _ => ?_)
      rw [mul_sum, sum_mul]
      refine sum_congr rfl (fun j _ => ?_)
      have h1 := (hf x y).ne'
      have h2 := (hf i j).ne'
      field_simp
    _ = _ := by rw [hw, hv, one_mul, one_mul]

omit [Fintype ι] in
theorem minMass (p q : κ → ℝ) (s : κ → Prop) [DecidablePred s] :
    ∑ j, min (p j) (q j) ≤
      ∑ j, if s j then p j else q j := by
  apply sum_le_sum
  intro j _
  split
  · exact min_le_left _ _
  · exact min_le_right _ _

theorem weightedSymmetric (W : ι → κ → ℝ) (x : ι → ℝ) (y : κ → ℝ) :
    ∑ i, x i * ∑ j, W i j * y j =
      ∑ j, y j * ∑ i, W i j * x i := by
  simp_rw [mul_sum]
  rw [sum_comm]
  exact sum_congr rfl (fun j _ => sum_congr rfl (fun i _ => by ring))

omit [Fintype ι] in
theorem totalChange (w : κ → ℝ) (x y : κ → ℝ)
    (h : ∀ j, y j ≤ x j) :
    ∑ j, w j * |x j-y j| = (∑ j, w j*x j) - ∑ j, w j*y j := by
  rw [← sum_sub_distrib]
  exact sum_congr rfl (fun j _ => by
    rw [abs_of_nonneg (sub_nonneg.mpr (h j)), mul_sub])

omit [Fintype ι] [Fintype κ] in
theorem tailClip (b r a l : ℝ) (hr : 0 ≤ r)
    (hl : 0 < l) (hl' : l ≤ 1)
    (hb : b ≤ min 1 a) (ha : a ≤ r) :
    b ≤ r/l := by
  have h := (min_le_right (1:ℝ) a).trans ha
  exact (hb.trans h).trans ((le_div_iff₀ hl).mpr (by nlinarith))

end Tables

theorem oneArmSwap (r s : ℝ) (hr : 0 ≤ r) (hs : 0 ≤ s) :
    (min 1 (r*s))^2 ≤ min 1 r * max 1 s := by
  have hz : 0 ≤ min 1 (r*s) := le_min zero_le_one (mul_nonneg hr hs)
  have ho : min 1 (r*s) ≤ 1 := min_le_left _ _
  have hsq : (min 1 (r*s))^2 ≤ min 1 (r*s) := by nlinarith
  apply hsq.trans
  rw [min_mul_of_nonneg _ _ (zero_le_one.trans (le_max_left _ _)), one_mul]
  exact le_min (ho.trans (le_max_left _ _))
    ((min_le_right _ _).trans (mul_le_mul_of_nonneg_left (le_max_right _ _) hr))

theorem joinedRatios (a b c d e : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) (he : 0 < e) :
    (a / (b*c))⁻¹ * (c/(d*e))⁻¹ = b*d*e/a := by
  field_simp

theorem mirrorMaximum (f g h : ℝ) (hfg : g ≤ f) (hfh : h ≤ f)
    (hc : 2*f ≤ g+h) : g=f ∧ h=f := by constructor <;> linarith

theorem treeMultiplicity (L : ℝ) (h : 0 < L) :
    L^3*L^4*L^4*(1/L^13) = 1/L^2 := by field_simp

theorem conditionalLower (x y w : ℝ) (hw : 0 ≤ w) (h : x^2 ≤ y*(1+w)) :
    x^2/(1+w) ≤ y := (div_le_iff₀ (by linarith : 0 < 1+w)).mpr h

theorem priceCharged [Fintype ι] [Fintype κ]
    (A : ι → κ → ℝ) (v w r : ι → ℝ) (u : κ → ℝ) (delta : ℝ)
    (hu : ∀ j, 0 ≤ u j)
    (hr : ∀ i, w i = (1-r i)*v i)
    (h : ∀ i, r i*v i ≤ ∑ j, A i j*u j)
    (hA : ∀ j, ∑ i, A i j ≤ delta) :
    ∑ i, v i ≤ ∑ i, w i + delta * ∑ j, u j := by
  calc
    _ = (∑ i, w i) + ∑ i, r i*v i := by
      rw [← sum_add_distrib]
      exact sum_congr rfl (fun i _ => by rw [hr]; ring)
    _ ≤ (∑ i, w i) + (∑ i, ∑ j, A i j*u j) := by
      exact add_le_add le_rfl (sum_le_sum (fun i _ => h i))
    _ ≤ _ := by
      rw [sum_comm (f := fun i j => A i j*u j), mul_sum]
      refine add_le_add le_rfl (sum_le_sum (fun j _ => ?_))
      rw [← sum_mul]
      exact mul_le_mul_of_nonneg_right (hA j) (hu j)

theorem rejectLaw [Fintype ι] (q w : ι → ℝ) (z : ℝ) (hz : 0 < z) :
    ∑ i, q i / z * w i = (∑ i, q i * w i)/z := by
  rw [sum_div]
  exact sum_congr rfl (fun i _ => by field_simp)

#print axioms oneArmSwap
#print axioms joinedRatios
#print axioms mirrorMaximum
#print axioms treeMultiplicity
#print axioms conditionalLower
#print axioms priceCharged
#print axioms rejectLaw
#print axioms cancelEnds
#print axioms metFlow
#print axioms detailed
#print axioms twoCalls
#print axioms kernelDensity
#print axioms ratioFloor
#print axioms retainedDefect
#print axioms lowPairCharge
#print axioms flowCap
#print axioms acceptedRatio
#print axioms capMass
#print axioms capExact
#print axioms capLipschitz
#print axioms clipBad
#print axioms rowCost
#print axioms zeroMove
#print axioms stationaryDifference
#print axioms stepBound
#print axioms noVisit
#print axioms kernelStep
#print axioms kernelPerturb
#print axioms increment
#print axioms loseMass
#print axioms stepApprox
#print axioms divideActual
#print axioms invertedInfo
#print axioms oddsCut
#print axioms productChange
#print axioms adjointRemoval
#print axioms projectionError
#print axioms harmonicEnergy
#print axioms harmonicCost
#print axioms productDerivative
#print axioms frameAction
#print axioms orthogonalForce
#print axioms exactDifference
#print axioms swappedScore
#print axioms scoreBound
#print axioms gaussianBlock
#print axioms strictGain
#print axioms heatRoot
#print axioms overlapSquare
#print axioms steinCharge
#print axioms boxMixture
#print axioms blockBalance
#print axioms gaussianRate
#print axioms collisionLower
#print axioms fourCorners
#print axioms resampledLaw
#print axioms minMass
#print axioms weightedSymmetric
#print axioms totalChange
#print axioms tailClip

end Doubles221
