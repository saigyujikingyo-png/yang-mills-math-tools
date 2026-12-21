import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- NTR. Scalar implications and finite sum calculations, with the log remainder. -/
noncomputable section
namespace Trace200
open Finset
variable {ι κ : Type*}

-- NTR1–10
theorem weightedSquare (S : Finset ι) (p f : ι → ℝ) (hp : ∀ i, 0 ≤ p i)
    (hs : ∑ i ∈ S, p i = 1) :
    (∑ i ∈ S, p i*f i)^2 ≤ ∑ i ∈ S, p i*(f i)^2 := by
  have cs := sum_mul_sq_le_sq_mul_sq S (fun i => Real.sqrt (p i))
    (fun i => Real.sqrt (p i)*f i)
  simpa only [← mul_assoc, ← sq, mul_pow, Real.sq_sqrt (hp _), hs, one_mul] using cs

theorem weightedFourth (S : Finset ι) (p f : ι → ℝ) (hp : ∀ i, 0 ≤ p i)
    (hs : ∑ i ∈ S, p i = 1) :
    (∑ i ∈ S, p i*f i)^4 ≤ ∑ i ∈ S, p i*(f i)^4 := by
  have h := weightedSquare S p f hp hs
  have k := weightedSquare S p (fun i => (f i)^2) hp hs
  have sq4 (x : ℝ) : x^4 = (x^2)^2 := by ring
  simpa only [sq4] using (pow_le_pow_left₀ (sq_nonneg _) h 2).trans k

theorem fourLow (x y z w d u : ℝ) (hu : 8*u ≤ d)
    (hx : x < d) (hy : y < d) (hz : z < d) (hw : w < d) :
    x+y+z+w < 5*d-8*u := by linarith

theorem faceDot (a b s : ℝ) (h : s = 2+2*a) :
    b*a-b*s/2 = -b := by rw [h]; ring

theorem faceDiscount (β t x p q dot : ℝ) :
    β*dot+x*(p+q)-t*β*(2+2*dot)/2 =
    (1-t)*β*dot+x*p+x*q-t*β := by ring

theorem asymFace (β t c d a : ℝ) (h : c*d=1) :
    β*a-t*β*(c^2+d^2+2*c*d*a)/2 =
    (1-t)*β*a-t*β*(c^2+d^2)/2 := by
  linear_combination -t*β*a*h

theorem twoIncrements (x l m n d u : ℝ) (hx : x = l+m+n)
    (hl : d ≤ l) (hm : -u ≤ m) (hn : -u ≤ n) :
    d-2*u ≤ x := by linarith

theorem pointwiseChain (pab pa pb pbc pc pabc : ℝ)
    (h1 : 0 < pa) (h2 : 0 < pb) (h3 : 0 < pc)
    (h4 : 0 < pab)
    (h : pabc*pb = pab*pbc) :
    pbc/(pb*pc) = (pabc/(pa*pc))*(pa/pab) := by
  field_simp
  nlinarith only [h]

-- NTR11–26
theorem covarianceDerivative (f g m z : ℝ) (hz : 0 < z) :
    (m*z-f*g)/z^2 = m/z-(f/z)*(g/z) := by field_simp

theorem thermalQuotient (a b c z : ℝ) (hz : 0 < z) :
    a*b^2/z^3-c*b/z^2 = -((c*z-a*b)/z^2)*(b/z) := by
  field_simp
  ring

theorem referenceShift (L x d u : ℝ) (h : d-2*u ≤ L) (k : -u ≤ x) :
    d-3*u ≤ L+x := by linarith

theorem innovationDrift (x y : ℝ) :
    (x-y)*x-(x^2-y^2)/2 = (x-y)^2/2 := by ring

theorem mgExponent (h l : ℝ) (hh : 0 < h) :
    (l/(4*h))*(l/2)-(l/(4*h))^2*(2*h)/2 = l^2/(16*h) := by
  field_simp
  ring

theorem mgGate (h l a m : ℝ) (hh : 0 < h) (hl : 0 ≤ l)
    (h1 : h ≤ m+a/2) (h2 : a ≤ 2*h-l) :
    l^2/(16*h) ≤ (l/(4*h))*m-(l/(4*h))^2*a/2 := by
  rw [← mgExponent h l hh]
  have hp : 0 ≤ l/(4*h) := by positivity
  have p := mul_le_mul_of_nonneg_left (show l/2 ≤ m by linarith) hp
  have q := mul_le_mul_of_nonneg_left (show a ≤ 2*h by linarith) (sq_nonneg (l/(4*h)))
  linarith

theorem mgChoice (h u : ℝ) (hh : 0 < h) (hu : 0 ≤ u) :
    (4*Real.sqrt (h*u))^2/(16*h)=u := by
  rw [mul_pow, Real.sq_sqrt (mul_nonneg hh.le hu)]
  field_simp
  ring

theorem mgRange (h u : ℝ) (hh : 0 < h) (hu : 0 ≤ u) (hs : 4*u < h) :
    4*Real.sqrt (h*u) < 2*h := by
  have e := Real.sq_sqrt (mul_nonneg hh.le hu)
  nlinarith only [e, Real.sqrt_nonneg (h*u), hh, mul_lt_mul_of_pos_left hs hh]

theorem eraseNoise (s q a : ℝ) (ha : (1-q)*s ≤ a) (ht : a ≤ s/2) (hpos : 0 < s) :
    1/2 ≤ q := by
  by_contra! h'
  nlinarith only [ha, ht, mul_lt_mul_of_pos_right h' hpos]

theorem expectationChange (I A H M : ℝ) (hi : I = M+A/2)
    (hm : M=0) (hh : A=H) : H=2*I := by linarith

theorem meanLower (positive negative d u e : ℝ)
    (hp : (d-2*u)*(1-e) ≤ positive) (hn : negative ≤ 1) :
    2*(d-2*u)*(1-e)-2 ≤ 2*(positive-negative) := by linarith

-- NTR28–40
theorem splitSignal (p r x : ℝ) (h : p^2+r^2=1) :
    (p*x)^2+(r*x)^2=x^2 := by linear_combination x^2*h

theorem crossCharge (a b c d e f : ℝ) (h1 : a = c+d) (h2 : b = e+f) :
    c+e = (a+b)-d-f := by linarith

theorem jointLikelihood (d q z n : ℝ) :
    (d+(n+z)^2*q-n^2)/2 =
      (d-(1-q)+q*z^2)/2 + z*q*n - (n^2*(1-q)-(1-q))/2 := by ring

theorem logRemainderMono :
    MonotoneOn (fun x : ℝ => Real.log (1+x)-x+x^2/2) (Set.Ioi (-1)) := by
  have hd (x : ℝ) (hx : -1 < x) :
      HasDerivAt (fun t : ℝ => Real.log (1+t)-t+t^2/2) (x^2/(1+x)) x := by
    have hn : 1+x ≠ 0 := by linarith
    have h := ((((hasDerivAt_id' x).const_add 1).log hn).sub (hasDerivAt_id' x)).add
      (((hasDerivAt_id' x).pow 2).div_const 2)
    convert! h using 1
    field_simp
    ring
  refine monotoneOn_of_hasDerivWithinAt_nonneg (f' := fun x : ℝ => x^2/(1+x))
    (convex_Ioi (-1 : ℝ)) ?_ ?_ ?_
  · intro x hx
    exact (hd x hx).continuousAt.continuousWithinAt
  · intro x hx
    exact (hd x (interior_subset hx)).hasDerivWithinAt
  · intro x hx
    have ht : -1 < x := interior_subset hx
    exact div_nonneg (sq_nonneg _) (by linarith)

theorem posRemainder (v : ℝ) (hv : 0 ≤ v) :
    v-Real.log (1+v) ≤ v^2/2 := by
  have h := logRemainderMono (a := 0) (b := v) (by norm_num)
    (show -1 < v by linarith) hv
  norm_num at h
  linarith

theorem negRemainder (b : ℝ) (hb : 0 ≤ b) (hb1 : b < 1) :
    b^2 ≤ 2*(-Real.log (1-b)-b) := by
  have h := logRemainderMono (a := -b) (b := 0)
    (show -1 < -b by linarith) (by norm_num) (by linarith)
  norm_num only [add_zero, Real.log_one, sub_zero, zero_pow, OfNat.ofNat_ne_zero,
    not_false_eq_true, zero_div, neg_sq, ← sub_eq_add_neg] at h
  linarith

theorem traceEstimate (S : Finset ι) (b : ι → ℝ)
    (h : ∀ i ∈ S, 0 ≤ b i) (k : ∀ i ∈ S, b i < 1) :
    ∑ i ∈ S, b i ^ 2 ≤ 2*∑ i ∈ S, (-Real.log (1-b i)-b i) := by
  rw [mul_sum]
  exact sum_le_sum (fun i hi => negRemainder _ (h i hi) (k i hi))

theorem gaussianMgf (u v q l : ℝ) (h : u ≤ 2*v) :
    l^2*(u/4+q/2) ≤ l^2*((v+q)/2) := by
  exact mul_le_mul_of_nonneg_left (by linarith) (sq_nonneg _)

theorem fluctuation (L A U c x y : ℝ)
    (hl : L=A+c-x-y) (hx : -U ≤ x) (hy : -U ≤ y) :
    L-c-2*U ≤ A := by linarith

theorem residualPrice (d L L₀ p x y U C : ℝ) (hd : d-2*U ≤ L)
    (hL : L-L₀=p-x-y) (hx : -U ≤ x) (hy : -U ≤ y)
    (hp : p ≤ C+2*Real.sqrt C*Real.sqrt U+U) (hc : 0 ≤ C) (hu : 0 ≤ U) :
    d-4*U-(Real.sqrt C+Real.sqrt U)^2 ≤ L₀ := by
  nlinarith only [hd, hL, hx, hy, hp, Real.sq_sqrt hc, Real.sq_sqrt hu]

theorem determinantMean (l tr q : ℝ) (h : q = tr) : (l-tr+q)/2=l/2 := by linarith

theorem retainedDensity (d u x v l r b : ℝ) (h : d-2*u ≤ x)
    (hv : -u ≤ v) (hl : l ≤ b) (hr : r ≤ b) :
    d-3*u-2*b ≤ x+v-l-r := by linarith

theorem retainedInfo (rank H info all d u : ℝ)
    (h : all ≤ rank/2+H/2) (k : d-4*u ≤ info) (hi : info ≤ all) :
    2*d-8*u ≤ rank+H := by linarith

-- NTR41–48
theorem matrixDrift (S : Finset ι) (T : Finset κ) (v : ι → ℝ) (c : κ → ι → ℝ) :
    ∑ j ∈ T, (∑ i ∈ S, v i*c j i)^2 ≤
    (∑ i ∈ S, (v i)^2)*(∑ j ∈ T, ∑ i ∈ S, (c j i)^2) := by
  rw [mul_sum]
  exact sum_le_sum (fun j _ => sum_mul_sq_le_sq_mul_sq S v (c j))

theorem normalDrift (z b s k : ℝ) (hb : 0 < b) (hk : k ≤ z*s) :
    -(s/(2*b)+z*s/(2*b^2)) + s/(2*b)+k/(2*b^2) ≤ 0 := by
  have h := div_le_div_of_nonneg_right hk (show 0 ≤ 2*b^2 by positivity)
  linarith

theorem logTangent (v w : ℝ) (hv : 0 < v) (hw : 0 < w) :
    v*Real.log (w/v) ≤ w-v := by
  have h := mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos
    (div_pos hw hv)) hv.le
  calc
    _ ≤ v*(w/v-1) := h
    _ = w-v := by field_simp

theorem finiteJensen (S : Finset ι) (v w : ι → ℝ)
    (hv : ∀ i ∈ S, 0 < v i) (hw : ∀ i ∈ S, 0 < w i)
    (h : ∑ i ∈ S, v i = ∑ i ∈ S, w i) :
    ∑ i ∈ S, v i*Real.log (w i / v i) ≤ 0 := by
  have hn : ∑ i ∈ S, v i*Real.log (w i / v i) ≤ ∑ i ∈ S, (w i - v i) :=
    sum_le_sum (fun i hi => logTangent _ _ (hv i hi) (hw i hi))
  rw [sum_sub_distrib, h, sub_self] at hn
  exact hn

theorem scaledJensen (S : Finset ι) (v w : ι → ℝ) (V W : ℝ)
    (hv : ∀ i ∈ S, 0 < v i) (hw : ∀ i ∈ S, 0 < w i)
    (hV : ∑ i ∈ S, v i = V) (hW : ∑ i ∈ S, w i = W)
    (hp : 0 < V) (hq : 0 < W) :
    ∑ i ∈ S, v i*Real.log (w i / v i) ≤ V*Real.log (W/V) := by
  have p (i : ι) (hi : i ∈ S) :
      v i*Real.log (w i / v i) - v i*Real.log (W/V) ≤
       w i*(V/W)-v i := by
    have a := hv i hi
    have b := hw i hi
    have h := logTangent (v i) (w i*(V/W)) a (by positivity)
    rw [Real.log_div (by positivity) a.ne', Real.log_mul b.ne' (by positivity),
      Real.log_div hp.ne' hq.ne'] at h
    rw [Real.log_div b.ne' a.ne', Real.log_div hq.ne' hp.ne']
    linarith
  have z := sum_le_sum p
  rw [sum_sub_distrib, ← sum_mul, hV, sum_sub_distrib, ← sum_mul, hW] at z
  rw [show W * (V / W) = V by field_simp] at z
  linarith

theorem mixTwo (a b c d : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) :
    (a+b)*Real.log ((a+b)/(c+d)) ≤ a*Real.log (a/c)+b*Real.log (b/d) := by
  have h := logTangent a (c*((a+b)/(c+d))) ha (by positivity)
  have k := logTangent b (d*((a+b)/(c+d))) hb (by positivity)
  rw [Real.log_div (by positivity) ha.ne',
    Real.log_mul hc.ne' (by positivity)] at h
  rw [Real.log_div (by positivity) hb.ne',
    Real.log_mul hd.ne' (by positivity)] at k
  have e : c*((a+b)/(c+d))+d*((a+b)/(c+d))=a+b := by
    rw [← add_mul]
    field_simp
  rw [Real.log_div ha.ne' hc.ne', Real.log_div hb.ne' hd.ne']
  linarith

theorem halfWeight (a v f b : ℝ) (h : a/(2*v)=f+b/2) (hv : 0 < v) :
    a = 2*v*f+v*b := by
  rw [div_eq_iff (by positivity : (2:ℝ)*v ≠ 0)] at h
  linarith

theorem combineRows (a z b t m : ℝ)
    (ha : a=2*z+b) (hz : z ≤ b+t*m) :
    a ≤ 3*b+2*t*m := by linarith

theorem rowSmall (h H K B r : ℝ)
    (hh : 0 ≤ h) (hH : 0 ≤ H) (hhH : H ≤ h)
    (hk : H*K ≤ h) (hb : B ≤ H*K+(h+H)*r) (hr : r ≤ 1) :
    B ≤ 3*h := by
  have p := mul_le_mul_of_nonneg_left hr (add_nonneg hh hH)
  linarith

theorem rowExponent (h H B A v d j : ℝ) (hv : 1 ≤ v)
    (hh : 0 < h) (hH : 0 ≤ H) (hsmall : H ≤ h)
    (hb : B ≤ 3*h) (hj : j ≤ v) (hd : d = 16*v*h)
    (hu : A ≤ 3*B+2*(h+H)*j) : A < d := by
  have a := mul_le_mul_of_nonneg_left hj (add_nonneg hh.le hH)
  have b := mul_le_mul_of_nonneg_right hsmall (show 0 ≤ v by linarith)
  have c := mul_le_mul_of_nonneg_right hv hh.le
  linarith

theorem densityCost (x v : ℝ) (hx : 0 < x) (hv : 0 ≤ v) :
    v ≤ (x+v)*Real.log ((x+v)/x) := by
  have h := logTangent (x+v) x (by positivity) hx
  rw [Real.log_div hx.ne' (by positivity)] at h
  rw [Real.log_div (by positivity) hx.ne']
  linarith

theorem noEntropyGate (h H B A v d j : ℝ)
    (hv : 1 ≤ v) (hh : 0 < h) (hq : 0 ≤ H) (hr : H ≤ B)
    (hb : B ≤ h) (hj : j ≤ v) (hd : d = 16*v*h)
    (hu : A ≤ 3*B+2*(h+H)*j) : A < d :=
  rowExponent h H B A v d j hv hh hq (hr.trans hb) (by linarith) hj hd hu

-- NTR49–55
theorem innovationTransfer (c d b₁ b₂ : ℝ) :
    c*(d-b₁) = c*(d-b₂)+c*(b₂-b₁) := by ring

theorem columnCS (S : Finset ι) (f g : ι → ℝ) (a b : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hf : ∑ i ∈ S, (f i)^2 = a^2) (hg : ∑ i ∈ S, (g i)^2 = b^2) :
    ∑ i ∈ S, f i*g i ≤ a*b := by
  have c := sum_mul_sq_le_sq_mul_sq S f g
  rw [hf, hg, ← mul_pow] at c
  nlinarith only [mul_nonneg ha hb, c]

theorem orderedKernel (S : Finset ι) (T : Finset κ)
    (c : ι → ℝ) (d : κ → ι → ℝ) (k : κ → ℝ) (v : κ → ℝ) (r : ℝ)
    (hr : 0 ≤ r) (hk : ∀ j, 0 ≤ k j) (hv : ∀ j, 0 ≤ v j)
    (hc : ∑ i ∈ S, c i ^ 2 = r^2)
    (hd : ∀ j, ∑ i ∈ S, d j i ^ 2 = k j ^ 2) :
    ∑ i ∈ S, c i * (∑ j ∈ T, d j i*v j) ≤ r*∑ j ∈ T, k j*v j := by
  simp_rw [mul_sum]
  rw [sum_comm]
  apply sum_le_sum
  intro j _
  simp_rw [← mul_assoc, ← sum_mul]
  exact mul_le_mul_of_nonneg_right (columnCS S c (d j) r (k j) hr (hk j) hc (hd j)) (hv j)

theorem backwardFactor (g k f w : ℝ) (hw : 0 ≤ w) (d : ℝ)
    (h : -d ≤ k*f+k^2*g) : -(w*d+w*k^2*g) ≤ w*k*f := by
  have t := mul_le_mul_of_nonneg_left h hw
  linarith

theorem feedback (a b k e f H : ℝ) (hk : 0 ≤ k) (h : H=k^2)
    (ha : a ≤ f+k*b) (hb : b ≤ e*k*f) :
    a ≤ (1+H*e)*f := by
  rw [h]
  have p := mul_le_mul_of_nonneg_left hb hk
  linarith

theorem feedbackSquare (a b h : ℝ) (hh : 0 ≤ h) :
    (a+Real.sqrt h*b)^2 ≤ 2*(a^2+h*b^2) := by
  have p := sq_nonneg (a-Real.sqrt h*b)
  have q : (Real.sqrt h*b)^2 = h*b^2 := by rw [mul_pow, Real.sq_sqrt hh]
  nlinarith only [p, q]

theorem maximalCost (x y h : ℝ) (h1 : x ≤ 4*y) (h2 : y ≤ 4*h) :
    x ≤ 16*h := by linarith

theorem volterraTail (m n H h e p d : ℝ) (hh : 0 ≤ h)
    (hm : m ≤ 16*h) (hn : n ≤ 16*h) (ha : p*d ≤ 2*(1+h*e)^2*(m+h*n))
    (hd : 0 < d) (eq : H=32*h*(1+h)*(1+h*e)^2/d) :
    p ≤ H := by
  rw [eq, le_div_iff₀ hd]
  have z : m+h*n ≤ 16*h*(1+h) := by
    have q := mul_le_mul_of_nonneg_left hn hh
    linarith
  have t := mul_le_mul_of_nonneg_left z (sq_nonneg (1+h*e))
  linarith

theorem thresholdAverage (a b p : ℝ) (ha : a < b) (hb : 0 < b)
    (hp : (1-p)*b ≤ a) : 0 < p := by
  by_contra! h
  nlinarith only [hp, ha, mul_nonpos_of_nonpos_of_nonneg h hb.le]

-- NTR56–61
theorem selectedDrift (g l x y : ℝ) (hg : 0 < g) :
    2*l*x*y-y^2/(2*g) ≤ 2*g*l^2*x^2 := by
  rw [sub_le_iff_le_add, ← sub_le_iff_le_add', le_div_iff₀ (by positivity : (0:ℝ) < 2*g)]
  nlinarith only [sq_nonneg (y-2*g*l*x)]

theorem selectorBudget (g l x y : ℝ) (hg : 0 < g) :
    g*(1+l)*x^2+2*l*x*y-y^2/(2*g) ≤ g*(1+l+2*l^2)*x^2 := by
  linarith only [selectedDrift g l x y hg]

theorem filteredMass (a b p h e : ℝ) (hp : 0 < p)
    (ha : h*(p-e) ≤ a) (hb : a ≤ b) :
    h*(1-e/p) ≤ b/p := by
  field_simp
  linarith

theorem selectedTotal (A B d q u f : ℝ) (h1 : A ≤ B)
    (h2 : 2*d-2*q-u ≤ A) (hf : 2*q=f) :
    2*d-u ≤ f+B := by linarith

-- NTR62–72
theorem longitudinalMode (x y k m : ℝ)
    (h : 0 < m^2+k^2) :
    (x-k*y)^2+m^2*y^2 =
      (m^2+k^2)*(y-k*x/(m^2+k^2))^2+(m^2/(m^2+k^2))*x^2 := by
  field_simp
  ring

theorem halfNode (x y z lam : ℝ) (h : x+z=(2+lam)*y) :
    (y-x)^2+(z-y)^2+lam*y^2=(x-y)*x+(z-y)*z := by
  linear_combination -y*h

theorem conditionalContraction (x y c : ℝ)
    (hx : 0 ≤ x) (hxy : x ≤ y) (hc : 0 ≤ c) :
    c*x^2 ≤ c*y^2 := by
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hx hxy 2) hc

theorem conditionalRisk (r : ℝ) (hr : r^2 < 1) :
    -Real.log (1-r^2) ≤ r^2/(1-r^2) := by
  have h := Real.one_sub_inv_le_log_of_pos (show 0 < 1-r^2 by linarith)
  have k : r^2/(1-r^2) = (1-r^2)⁻¹-1 := by
    have hn : 1-r^2 ≠ 0 := by linarith
    field_simp
    ring
  rw [k]
  linarith

theorem amplitudeSquared :
    (3*(1:ℝ)+9+9+3*81)/8 - ((1+9)/2)^2 = 8 := by norm_num

theorem fluxThree : ((1:ℝ)/27)/((1:ℝ)/8)^2=64/27 := by norm_num

theorem conformalPair (u v p q : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2=p*q*u*v*(u-v)^2 := by ring

theorem twoTimes (a b v w : ℝ) :
    (a+b)*(v^2*a+w^2*b)-(v*a+w*b)^2=a*b*(v-w)^2 := by ring

-- NTR73–90
theorem projectionPoint (S : Finset ι) (z x : ι → ℝ) (k q : ℝ)
    (hz : ∑ i ∈ S, z i ^ 2 = 1) (hx : ∑ i ∈ S, x i ^ 2 = k*q) :
    (∑ i ∈ S, z i*x i)^2 ≤ k*q := by
  simpa only [hz, hx, one_mul] using sum_mul_sq_le_sq_mul_sq S z x

theorem clipGood (a z k f b : ℝ) (ha : 0 ≤ a) (hz : 0 ≤ z) (hf : f^2 ≤ k*b)
    (h : k*b ≤ a^2*z^2) : f*z ≤ a*z^2 := by
  have j : f ≤ a*z := by
    nlinarith only [hf, h, mul_nonneg ha hz]
  nlinarith only [mul_le_mul_of_nonneg_right j hz]

theorem clipError (v f x p : ℝ) (hv : 0 ≤ v)
    (h : v ≤ f+x) (hp : x^2 ≤ p) :
    v^2 ≤ 2*f^2+2*p := by
  have hl := pow_le_pow_left₀ hv h 2
  nlinarith only [hl, hp, sq_nonneg (f-x)]

theorem squaredBound (a b d : ℝ) (ha : 0 ≤ a) (hd : 0 ≤ d)
    (hb : a ≤ b) : d*a^2 ≤ d*b^2 := by
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ ha hb 2) hd

theorem transformedAction (β t j m r : ℝ) :
    β/2*(t+j)*r-β/2*(t+m)*r = β/2*(j-m)*r := by ring

theorem transformedSquare (β j m r : ℝ) (h : 0 < β) :
    (β/2*(j-m)*r)^2/β = β/4*r^2*(j-m)^2 := by
  field_simp
  ring

theorem highSpectral (S : Finset ι) (w l : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ S, a ≤ l i) :
    a*(∑ i ∈ S, w i ^ 2) ≤ ∑ i ∈ S, l i * w i ^ 2 := by
  rw [mul_sum]
  exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_right (h i hi) (sq_nonneg _))

theorem highMass (a m t e energy : ℝ) (ha : 0 ≤ a) (hm : m ≤ e)
    (h : a*(t-m) ≤ energy) : a*(t-e) ≤ energy := by
  have q := mul_le_mul_of_nonneg_left hm ha
  linarith

theorem heatBound (r t l z : ℝ) (hr : 0 < r)
    (hz : r*Real.exp (-t*l) ≤ z) :
    Real.log r-Real.log z ≤ t*l := by
  have h := Real.log_le_log (by positivity : 0 < r*Real.exp (-t*l)) hz
  rw [Real.log_mul hr.ne' (by positivity), Real.log_exp] at h
  linarith

theorem cutoffGradient (d m β j b r : ℝ) :
    d*r + m*(β/2*(j-b)*r) = (d+β/2*m*(j-b))*r := by ring

theorem cutoffEnergy (S : Finset ι) (f g : ι → ℝ) (a b : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hf : ∑ i ∈ S, f i ^ 2 = a^2) (hg : ∑ i ∈ S, g i ^ 2 = b^2) :
    ∑ i ∈ S, (f i+g i)^2 ≤ (a+b)^2 := by
  have h := columnCS S f g a b ha hb hf hg
  have h1 (i : ι) : (f i+g i)^2=f i^2+g i^2+2*(f i*g i) := by ring
  simp_rw [h1]
  rw [sum_add_distrib, sum_add_distrib, ← mul_sum, hf, hg]
  linarith

theorem inverseCost (v e l m : ℝ) (hl : 0 < l) (h1 : v ≤ e/l)
    (h2 : m ≤ v) : l*m ≤ e := by
  rw [le_div_iff₀ hl] at h1
  nlinarith only [h1, mul_le_mul_of_nonneg_left h2 hl.le]

theorem varianceDecomposition (S : Finset ι) (p m z : ι → ℝ) (a : ℝ)
    (hp : ∑ i ∈ S, p i = 1) (hm : ∑ i ∈ S, p i*m i = a) :
    (∑ i ∈ S, p i*z i)-a^2-(∑ i ∈ S, p i*(z i-m i^2))
      = ∑ i ∈ S, p i*(m i-a)^2 := by
  have h (i : ι) : p i*(m i-a)^2=p i*m i^2-2*a*(p i*m i)+a^2*p i := by ring
  simp_rw [h, mul_sub]
  rw [sum_sub_distrib, sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hp, hm]
  ring

theorem magneticResponse (mM m₁ m₂ t : ℝ) :
    t*mM-t*m₁*m₂ = t*(mM-m₁*m₂) := by ring

theorem conditionalBound (f q g : ℝ) (hq : 0 < q) (h : q*f ≤ g) :
    f ≤ g/q := by rw [le_div_iff₀ hq]; linarith

theorem responsePayment (b s l p r : ℝ) (hb : 0 ≤ b)
    (h1 : (1-r)*l ≤ b/4*s) (h2 : s ≤ b^2*p) :
    (1-r)*l ≤ b^3/4*p := by
  have t := mul_le_mul_of_nonneg_left h2 hb
  linarith

theorem covariantMetric (m k : ℝ) (h : 0 < m) :
    (1+k^2/m^2)*(m^2/(m^2+k^2))=1 := by
  field_simp

theorem schurTwo (d c : ℝ) (hd : 0 < d) :
    2*d-2*(d*c)^2/d = 2*d*(1-c^2) := by
  field_simp

theorem maxwellTrace (p a b d c : ℝ) (ha : 0 ≤ a) (hb : 0 < b)
    (h : 2*d*(1-c^2) ≤ p) :
    a*(2*d-p)/(4*b) ≤ a*d*c^2/(2*b) := by
  have t := mul_le_mul_of_nonneg_left h ha
  field_simp
  linarith

-- NTR91–96
theorem annulusYoung (x y b : ℝ) (hb : 0 < b) (hb1 : b < 1) :
    (x+y)^2 ≤ x^2/(1-b)+y^2/b := by
  have hd : 0 < 1-b := by linarith
  field_simp
  nlinarith only [sq_nonneg (b*x-(1-b)*y)]

theorem cutoffLow (z b h : ℝ) (hz : 0 ≤ z) (hzb : z ≤ b) (hb : 0 < b) :
    z^2*h^2/b ≤ b*h^2 := by
  rw [div_le_iff₀ hb]
  have p := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hz hzb 2) (sq_nonneg h)
  linarith

theorem annulusPayment (a b m e s : ℝ) (hab : a < b) (hb : b < 1)
    (h : m-e ≤ (s/(b-a)^2)/(1-b)+b*m) :
    (b-a)^2*(1-b)*((1-b)*m-e) ≤ s := by
  have hh : 0 < (b-a)^2 := sq_pos_of_pos (sub_pos.mpr hab)
  have hd : 0 < 1-b := by linarith
  have k : (1-b)*m-e ≤ (s/(b-a)^2)/(1-b) := by linarith
  rw [le_div_iff₀ hd, le_div_iff₀ hh] at k
  linarith

theorem layerRight (a b m p e : ℝ) (hmp : p ≤ m) :
    (b-a)^2*(1-b)*((1-b)*p-e) ≤ (b-a)^2*(1-b)*((1-b)*m-e) := by
  have t := mul_le_mul_of_nonneg_left hmp (mul_nonneg (sq_nonneg (b-a)) (sq_nonneg (1-b)))
  linarith

theorem partitionDual (S : Finset ι) (v w : ι → ℝ) (h : ∑ i ∈ S, v i*w i = 1) :
    1 ≤ (∑ i ∈ S, v i ^ 2)*(∑ i ∈ S, w i ^ 2) := by
  simpa only [h, one_pow] using sum_mul_sq_le_sq_mul_sq S v w

theorem minimizerTerm (d s Z : ℝ) (hd : 0 < d) (hs : 0 < s) (hz : 0 < Z) :
    s*((d^2/s/Z)/d)^2 = (d^2/s)/Z^2 := by
  field_simp

theorem partitionOptimal (S : Finset ι) (s : ι → ℝ) (Z : ℝ)
    (h : ∑ i ∈ S, s i=Z) (hp : 0 < Z) :
    ∑ i ∈ S, s i / Z^2 = 1/Z := by
  rw [← sum_div, h]
  field_simp

theorem shellGrowth (p q e s : ℝ)
    (h1 : p-e ≤ s) (h2 : 4*s ≤ q-p) : 5*p-4*e ≤ q := by linarith

theorem iteratedLayers (p : ℕ → ℝ) (e : ℝ) (m : ℕ)
    (h : ∀ i < m, 5*p i-4*e ≤ p (i+1)) :
    (5:ℝ)^m*(p 0-e) ≤ p m-e := by
  induction m with
  | zero => simp
  | succ m ih =>
    have h0 := ih (fun i hi => h i (Nat.lt_succ_of_lt hi))
    rw [pow_succ]
    linarith only [h0, h m (Nat.lt_succ_self m)]

theorem iterationEnd (p q e : ℝ) (m : ℕ)
    (h : (5:ℝ)^m*(p-e) ≤ q-e) (hq : q ≤ 1) (he : 0 ≤ e) :
    p ≤ 1/5^m+e := by
  rw [← sub_le_iff_le_add, le_div_iff₀ (by positivity : (0:ℝ)<5^m)]
  linarith

theorem orderedHessian (p q x y v b : ℝ) :
    ((-p+b*x)-(-q+b*y))*v = (-(p-q)+b*(x-y))*v := by ring

theorem exampleLayer (p e : ℝ) :
    ((1:ℝ)/2-1/4)^2*(1-1/2)*((1-1/2)*p-e)=p/64-e/32 := by ring

-- NTR97–108
theorem compareRow (S : Finset ι) (p x y : ι → ℝ)
    (h : ∑ i ∈ S, p i = 1) (a b : ℝ) :
    ∑ i ∈ S, p i*((a-x i)*(b-y i)) =
    a*b - a*(∑ i ∈ S, p i*y i) - b*(∑ i ∈ S, p i*x i) +
      (∑ i ∈ S, p i*(x i*y i)) := by
  have he (i : ι) : p i*((a-x i)*(b-y i)) =
     (a*b)*p i-a*(p i*y i)-b*(p i*x i)+p i*(x i*y i) := by ring
  simp_rw [he, sum_add_distrib, sum_sub_distrib, ← mul_sum, h, mul_one]

theorem posteriorDifference (S : Finset ι) (p x y : ι → ℝ)
    (h : ∑ i ∈ S, p i = 1) :
    (∑ i ∈ S, p i * ∑ j ∈ S, p j*((x i-x j)*(y i-y j)))/2 =
    (∑ i ∈ S, p i*(x i*y i)) - (∑ i ∈ S, p i*x i)*(∑ j ∈ S, p j*y j) := by
  simp_rw [compareRow S p x y h, mul_add, mul_sub]
  rw [sum_add_distrib, sum_sub_distrib, sum_sub_distrib]
  simp_rw [← mul_assoc, ← sum_mul, h]
  ring

theorem posteriorLogRefund (a b h q y z : ℝ) :
    a*h-a*q = (a-b)*h+b*(y-z)+b*(z-q)-b*(y-h)+(b-a)*q := by ring

theorem compressedUpper (L I I' d e r : ℝ)
    (hid : L = I+d+e/2-r) (hI : I ≤ I') (hr : 0 ≤ r) :
    L ≤ I'+d+e/2 := by linarith

theorem symmetricCenter (a b c d : ℝ) :
    (a-b)*(c-d)=a*c+b*d-(a*d+b*c) := by ring

theorem signedProjection (s t : ℝ) (h : 0 ≤ t) :
    s*t ≤ max s 0*t := mul_le_mul_of_nonneg_right (le_max_left _ _) h

theorem linearRisk (t : ℝ) (ht : 0 ≤ t) :
    (1-Real.sqrt t/(1+t)*Real.sqrt t)^2+(Real.sqrt t/(1+t))^2=1/(1+t) := by
  field_simp
  nlinarith only [Real.sq_sqrt ht, congrArg (fun x : ℝ => x^2) (Real.sq_sqrt ht),
    congrArg (fun x : ℝ => t*x) (Real.sq_sqrt ht)]

theorem largeModeLower (s t : ℝ) (hs : 0 < s) (ht : 0 ≤ t) :
    (1+Real.log (2*s))/2 ≤ Real.log (1+t)/2+s/(1+t) := by
  have h := Real.log_le_sub_one_of_pos (by positivity : 0 < 2*s/(1+t))
  rw [Real.log_div (by positivity) (by positivity), mul_div_assoc] at h
  linarith

theorem smallModeLower (s t : ℝ) (hs : s ≤ 1/2) (ht : 0 ≤ t) :
    s ≤ Real.log (1+t)/2+s/(1+t) := by
  have h := Real.log_le_sub_one_of_pos (by positivity : 0 < 1/(1+t))
  rw [Real.log_div (by norm_num) (by positivity), Real.log_one] at h
  have hd : 1-1/(1+t) = t/(1+t) := by field_simp; ring
  have h1 : s-s/(1+t) ≤ (1-1/(1+t))/2 := by
    rw [hd]
    field_simp
    linarith only [mul_le_mul_of_nonneg_right hs ht]
  linarith

theorem largeModeAttained (s : ℝ) (hs : 0 < s) :
    Real.log (1+(2*s-1))/2+s/(1+(2*s-1))=(1+Real.log (2*s))/2 := by
  rw [show (1:ℝ)+(2*s-1)=2*s by ring]
  field_simp
  ring

theorem retainedSpectrum (d u i g l err : ℝ)
    (h : d-err-1-l ≤ i) (hg : i ≤ l+g) (hu : err+1+2*l ≤ 2*u) :
    d-2*u ≤ g := by linarith

theorem positiveDifference (a b c d : ℝ) :
    (a*d+b*c)/2 = ((a+b)*(c+d)-(a-b)*(c-d))/4 := by ring

theorem columnVariance (x y : ℝ) : x*y ≤ (x+y)^2/4 := by
  nlinarith only [sq_nonneg (x-y)]

theorem gramDomination (x y : ℝ) : 4*x*y ≤ (x+y)^2 := by
  nlinarith only [sq_nonneg (x-y)]

theorem walshTrace (m v e : ℝ) (h : 0 < m) : m*(e*v/m)=e*v := by
  field_simp

-- NTR109–122
theorem endpointConstant (t p q c : ℝ) :
    p*(t-c)-q*(t-c)=(p-q)*t-(p-q)*c := by ring

theorem conditionalSpeed (k t m : ℝ) (hk : 0 ≤ k) :
    (Real.sqrt k*(t-m)/2)^2 = k*(t-m)^2/4 := by
  rw [div_pow, mul_pow, Real.sq_sqrt hk]
  ring

theorem schurInverseTrace (p a c : ℝ) (hp : 0 < p) (hc : 0 < 1-c^2)
    (h : a*(1-c^2) ≤ p) : a/p - 1 ≤ c^2/(1-c^2) := by
  field_simp
  linarith

theorem releaseLikelihood (w q y : ℝ) (hy : 0 < y) : w*y*(q/y)=w*q := by
  field_simp

theorem reportedEndpoint (i a e d u : ℝ) (hi : d ≤ i) (he : e-a ≤ u)
    (ha : a ≤ d-2*u) : u ≤ i-e := by linarith

theorem observedAngle (a e p d : ℝ) (hp : p ≤ a/(d+1))
    (h : 0 < d+1) (h' : a ≤ (1-e)*(d+1)) : p ≤ 1-e := by
  apply hp.trans
  rw [div_le_iff₀ h]
  exact h'

theorem releasePair (l d u v i k : ℝ) (hl : d-u ≤ i)
    (h : i ≤ k+v/2) (hk : k ≤ l/2) :
    2*d-2*u ≤ l+v := by linarith

theorem twoCorners (a b c d : ℝ) (h : c=d) :
    a-b-c+d = a-b := by linarith

theorem innerClosedCancel (S : Finset ι) (f g sign : ι → ℝ)
    (h : ∀ i ∈ S, f i=g i) :
    ∑ i ∈ S, sign i*(f i-g i)=0 := by
  exact sum_eq_zero (fun i hi => by rw [h i hi, sub_self, mul_zero])

theorem signedVariance (e x a b : ℝ) :
    (e-x^2)-(a-b^2) = e-a-(x-b)*(x+b) := by ring

theorem terminalTaylor (l l' score integral : ℝ)
    (h : l'=l-score+integral) : l-l'=score-integral := by linarith

theorem integratedVariance (S : Finset ι) (p s r : ι → ℝ)
    (h : ∑ i ∈ S, p i*s i=0) :
    ∑ i ∈ S, p i*(s i+r i)=∑ i ∈ S, p i*r i := by
  simp_rw [mul_add, sum_add_distrib, h, zero_add]

-- NTR123–129
theorem fourSlits (a b c d e l : ℝ) (h : l ≤ e-a) :
    l/4 ≤ b-a ∨ l/4 ≤ c-b ∨ l/4 ≤ d-c ∨ l/4 ≤ e-d := by
  by_contra! h0
  obtain ⟨h1,h2,h3,h4⟩ := h0
  linarith

theorem adjacentTimeScore (β v j a h : ℝ) :
    (β*v*j+h)-(β*v*a+h)=β*v*(j-a) := by ring

theorem openingChord (a b x t : ℝ) :
    ((1-t)*a+t*b)*x=a*x+t*((b-a)*x) := by ring

theorem gaussianProduct (S : Finset ι) (s : ι → ℝ) (h : ∀ i, 0 ≤ s i) :
    (∑ i ∈ S, s i) ≤ (∏ i ∈ S, (1+s i))-1 := by
  classical
  induction S using Finset.induction_on with
  | empty => simp
  | @insert i S hi ih =>
    rw [sum_insert hi, prod_insert hi]
    have hs : 0 ≤ ∑ j ∈ S, s j := sum_nonneg (fun j _ => h j)
    have hp : 0 ≤ s i * ((∏ j ∈ S, (1+s j))-1) :=
      mul_nonneg (h i) (hs.trans ih)
    linarith

-- NTR130–134
theorem centeredSwap (x a b c : ℝ) :
    (-1/2*(0-2*a+c))+(-1/2*(0-2*b+c))-2*(-1/2*(x-a-b+c))=x := by ring

theorem signedDifference (s x y : ℝ) :
    s*(x-y)^2 ≤ max s 0*(x-y)^2 :=
  signedProjection s _ (sq_nonneg _)

theorem optimizingRoot (s : ℝ) :
    (Real.sqrt (1+16*s^2)-4*s)^2+8*s*(Real.sqrt (1+16*s^2)-4*s)-1=0 := by
  linear_combination Real.sq_sqrt (show 0 ≤ 1+16*s^2 by positivity)

theorem reciprocalRoot (s : ℝ) :
    (Real.sqrt (1+16*s^2)-4*s)*(Real.sqrt (1+16*s^2)+4*s)=1 := by
  linear_combination Real.sq_sqrt (show 0 ≤ 1+16*s^2 by positivity)

theorem priceUpper (b s : ℝ) (hb : 0 < b) (he : b ≤ 1) (hs : 0 ≤ s) :
    4*s*b/(1+b) ≤ 2*s := by
  rw [div_le_iff₀ (by positivity : (0:ℝ) < 1+b)]
  linarith only [mul_le_mul_of_nonneg_left he hs]

theorem fourCornerError (a b c d e : ℝ)
    (ha : a ≤ e) (hb : b ≤ e) (hc : -e ≤ c) (hd : -e ≤ d) :
    a+b-c-d ≤ 2*e+2*e := by linarith

#print axioms weightedSquare
#print axioms weightedFourth
#print axioms fourLow
#print axioms faceDot
#print axioms faceDiscount
#print axioms asymFace
#print axioms twoIncrements
#print axioms pointwiseChain
#print axioms covarianceDerivative
#print axioms thermalQuotient
#print axioms referenceShift
#print axioms innovationDrift
#print axioms mgExponent
#print axioms mgGate
#print axioms mgChoice
#print axioms mgRange
#print axioms eraseNoise
#print axioms expectationChange
#print axioms meanLower
#print axioms splitSignal
#print axioms crossCharge
#print axioms jointLikelihood
#print axioms logRemainderMono
#print axioms posRemainder
#print axioms negRemainder
#print axioms traceEstimate
#print axioms gaussianMgf
#print axioms fluctuation
#print axioms residualPrice
#print axioms determinantMean
#print axioms retainedDensity
#print axioms retainedInfo
#print axioms matrixDrift
#print axioms normalDrift
#print axioms logTangent
#print axioms finiteJensen
#print axioms scaledJensen
#print axioms mixTwo
#print axioms halfWeight
#print axioms combineRows
#print axioms rowSmall
#print axioms rowExponent
#print axioms densityCost
#print axioms noEntropyGate
#print axioms innovationTransfer
#print axioms columnCS
#print axioms orderedKernel
#print axioms backwardFactor
#print axioms feedback
#print axioms feedbackSquare
#print axioms maximalCost
#print axioms volterraTail
#print axioms thresholdAverage
#print axioms selectedDrift
#print axioms selectorBudget
#print axioms filteredMass
#print axioms selectedTotal
#print axioms longitudinalMode
#print axioms halfNode
#print axioms conditionalContraction
#print axioms conditionalRisk
#print axioms amplitudeSquared
#print axioms fluxThree
#print axioms conformalPair
#print axioms twoTimes
#print axioms projectionPoint
#print axioms clipGood
#print axioms clipError
#print axioms squaredBound
#print axioms transformedAction
#print axioms transformedSquare
#print axioms highSpectral
#print axioms highMass
#print axioms heatBound
#print axioms cutoffGradient
#print axioms cutoffEnergy
#print axioms inverseCost
#print axioms varianceDecomposition
#print axioms magneticResponse
#print axioms conditionalBound
#print axioms responsePayment
#print axioms covariantMetric
#print axioms schurTwo
#print axioms maxwellTrace
#print axioms annulusYoung
#print axioms cutoffLow
#print axioms annulusPayment
#print axioms layerRight
#print axioms partitionDual
#print axioms minimizerTerm
#print axioms partitionOptimal
#print axioms shellGrowth
#print axioms iteratedLayers
#print axioms iterationEnd
#print axioms orderedHessian
#print axioms exampleLayer
#print axioms compareRow
#print axioms posteriorDifference
#print axioms posteriorLogRefund
#print axioms compressedUpper
#print axioms symmetricCenter
#print axioms signedProjection
#print axioms linearRisk
#print axioms largeModeLower
#print axioms smallModeLower
#print axioms largeModeAttained
#print axioms retainedSpectrum
#print axioms positiveDifference
#print axioms columnVariance
#print axioms gramDomination
#print axioms walshTrace
#print axioms endpointConstant
#print axioms conditionalSpeed
#print axioms schurInverseTrace
#print axioms releaseLikelihood
#print axioms reportedEndpoint
#print axioms observedAngle
#print axioms releasePair
#print axioms twoCorners
#print axioms innerClosedCancel
#print axioms signedVariance
#print axioms terminalTaylor
#print axioms integratedVariance
#print axioms fourSlits
#print axioms adjacentTimeScore
#print axioms openingChord
#print axioms gaussianProduct
#print axioms centeredSwap
#print axioms signedDifference
#print axioms optimizingRoot
#print axioms reciprocalRoot
#print axioms priceUpper
#print axioms fourCornerError

end Trace200
