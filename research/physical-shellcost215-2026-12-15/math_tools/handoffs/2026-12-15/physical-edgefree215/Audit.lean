import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-! Finite parts of the EG estimates. The lattice geometry is proved in the text. -/
noncomputable section
namespace EdgeFree215
open Finset
variable {ι : Type*}

def gvar (v : ℝ) := 49*v - 8
def postDen (a b c t s : ℝ) := (1+t*a)*(1+s*b) - t*s*c^2
def info (u v : ℝ) := Real.log (u/v) / 2

theorem scoreVariance (v : ℝ) : 7^2*v - 2*7 + 6 = gvar v := by
  unfold gvar
  ring

theorem scoreInterval (v : ℝ) (hv : 1/6 ≤ v) (hv' : v ≤ 1) :
    1/6 ≤ gvar v ∧ gvar v ≤ 41 := by
  unfold gvar
  constructor <;> linarith

theorem minorBound (v w c : ℝ) (hv : 1/6 ≤ v) (hw : 1/6 ≤ w)
    (hp : c^2 ≤ (v-1/6)*(w-1/6)) : 1/36 ≤ v*w-c^2 := by nlinarith

theorem scoreMinor (v w c : ℝ) (hv : 1/6 ≤ v) (hw : 1/6 ≤ w)
    (hp : c^2 ≤ (v-1/6)*(w-1/6)) : (49*c)^2 ≤ gvar v * gvar w := by
  unfold gvar
  nlinarith

theorem logRatioBounds (u v : ℝ) (hv : 0 < v) (hv' : v ≤ u) :
    (u-v)/u ≤ 2*info u v ∧ 2*info u v ≤ (u-v)/v := by
  have hu := lt_of_lt_of_le hv hv'
  have h := div_pos hu hv
  unfold info
  constructor
  · have q : (u-v)/u = 1-(u/v)⁻¹ := by
      rw [inv_div]
      field_simp
    rw [q]
    linarith [Real.one_sub_inv_le_log_of_pos h]
  · have q : (u-v)/v = u/v-1 := by
      field_simp
    rw [q]
    linarith [Real.log_le_sub_one_of_pos h]

theorem infoControl (u v : ℝ) (hv : 1/36 ≤ v) (hv' : v ≤ u) (hu : u ≤ 1) :
    (u-v)/2 ≤ info u v ∧ info u v ≤ 18*(u-v) := by
  have hv0 : 0 < v := by linarith
  have hu0 : 0 < u := by linarith
  obtain ⟨a,b⟩ := logRatioBounds u v hv0 hv'
  have hl : u-v ≤ (u-v)/u := (le_div_iff₀ hu0).2 (by nlinarith)
  have hr : (u-v)/v ≤ 36*(u-v) := (div_le_iff₀ hv0).2 (by nlinarith)
  constructor <;> linarith

theorem pairBound (v w c : ℝ) (hv : 1/6 ≤ v) (hw : 1/6 ≤ w)
    (hv' : v ≤ 1) (hw' : w ≤ 1) (hp : c^2 ≤ (v-1/6)*(w-1/6)) :
    c^2/2 ≤ info (v*w) (v*w-c^2) ∧ info (v*w) (v*w-c^2) ≤ 18*c^2 := by
  have h := infoControl (v*w) (v*w-c^2) (minorBound v w c hv hw hp)
    (by nlinarith) (by nlinarith)
  simpa only [sub_sub_cancel] using h

theorem denLower (a b c t s : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (ht : 0 ≤ t) (hs : 0 ≤ s) (hp : c^2 ≤ a*b) :
    1 ≤ postDen a b c t s := by
  unfold postDen
  nlinarith [mul_le_mul_of_nonneg_left hp (mul_nonneg ht hs)]

theorem denUpper (a b c t s : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 41)
    (hb : 0 ≤ b) (hb' : b ≤ 41)
    (ht : 0 ≤ t) (ht' : t ≤ 1) (hs : 0 ≤ s) (hs' : s ≤ 1) :
    postDen a b c t s ≤ 42^2 := by
  have x : 1+t*a ≤ 42 := by nlinarith
  have y : 1+s*b ≤ 42 := by nlinarith
  have h := mul_le_mul x y (by positivity) (by norm_num)
  unfold postDen
  nlinarith [mul_nonneg (mul_nonneg ht hs) (sq_nonneg c)]

theorem posteriorAlgebra (a b c t s : ℝ) (h : 1+t*a ≠ 0) :
    (1+t*a)*(1+s*(b-t*c^2/(1+t*a))) = postDen a b c t s := by
  unfold postDen
  field_simp
  ring

theorem posteriorPair (a b c t s : ℝ) (h : 1+t*a ≠ 0) :
    (c/(1+t*a))/(1+s*(b-t*c^2/(1+t*a))) = c/postDen a b c t s := by
  rw [div_div, posteriorAlgebra a b c t s h]

theorem posteriorScale (c d : ℝ) (h : 1 ≤ d) (h' : d ≤ 42^2) :
    |c|/36 ≤ |49*c/d| ∧ |49*c/d| ≤ 49*|c| := by
  have hd : 0 < d := by linarith
  rw [abs_div, abs_of_pos hd, abs_mul, abs_of_pos (show (0 : ℝ) < 49 by norm_num)]
  constructor
  · apply (le_div_iff₀ hd).2
    nlinarith [abs_nonneg c]
  · apply (div_le_iff₀ hd).2
    nlinarith [abs_nonneg c]

theorem calibration (v : ℝ) (hv : 1/6 ≤ v) :
    v-(7*v-1)^2/(1+gvar v)=1/7 := by
  unfold gvar
  have h : 1+(49*v-8) ≠ 0 := by linarith
  have step : (7*v-1)^2/(1+(49*v-8)) = v - 1/7 :=
    (div_eq_iff h).mpr (by ring)
  rw [step]
  ring

theorem oneNoiseDifference (v w t : ℝ)
    (a : 1+t*gvar v ≠ 0) (b : 1+t*gvar w ≠ 0) :
    gvar v/(1+t*gvar v) - gvar w/(1+t*gvar w)
    = 49*(v-w)/((1+t*gvar v)*(1+t*gvar w)) := by
  rw [div_sub_div _ _ a b]
  unfold gvar
  ring

theorem transformedNoise (j b c : ℝ) :
    (j+b)^2*c - 2*(j+b) + j + b = (j+b)^2*c - (j+b) := by ring

theorem stripComparison (a y b : ℝ) (hb : 0 < b)
    (hy : (16+b)*y ≤ 16*a) : b/(16+b)*a ≤ a-y := by
  rw [div_mul_eq_mul_div]
  apply (div_le_iff₀ (by positivity : (0 : ℝ) < 16+b)).2
  nlinarith

theorem doubleAmplification (x y z b d : ℝ) (hd : 0 < d)
    (h : y ≤ (1+16/b)*x) (k : z ≤ (1+16/d)*y) :
    z ≤ (1+16/b)*(1+16/d)*x := by
  have a := mul_le_mul_of_nonneg_left h (by positivity : 0 ≤ 1+16/d)
  nlinarith

theorem gaugeShift (u v w t : ℝ) :
    (u+t)+(v+t)+(w+t) = u+v+w+3*t := by ring

theorem gaugeProjection (a b c t s v w : ℝ)
    (ht : 0 < t) (hs : 0 ≤ s) (ha : a ≤ 1)
    (hlo : a/(t+s) ≤ v) (hhi : w ≤ b/t + c) :
    a-b-s/t-c*t ≤ t*(v-w) := by
  have hts : 0 < t+s := by positivity
  have hv := (div_le_iff₀ hts).mp hlo
  have hw : w*t ≤ b+c*t := by
    have h := mul_le_mul_of_nonneg_right hhi ht.le
    rwa [add_mul, div_mul_cancel₀ b ht.ne'] at h
  have aux : a*t/(t+s) ≤ t*v := by
    apply (div_le_iff₀ hts).mpr
    nlinarith [mul_le_mul_of_nonneg_left hv ht.le]
  have loss : a-s/t ≤ a*t/(t+s) := by
    apply (le_div_iff₀ hts).mpr
    rw [sub_mul, mul_add (s/t), div_mul_cancel₀ _ ht.ne']
    nlinarith [show 0 ≤ s/t*s by positivity]
  linarith

theorem gaugeWindow (q k t d : ℝ) (h : d-2*k ≤ t*q) (hk : 4*k ≤ d) :
    d/2 ≤ t*q := by linarith

theorem modeSplit (x y u m : ℝ) :
    (x-m*u)^2+y^2=(m*u-x)^2+y^2 := by ring

theorem roadSum (a b g h m : ℝ) :
    (m*a-g)+(m*b-h)=m*(a+b)-(g+h) := by ring

theorem seriesTelescoping (n : ℕ) (u a : ℕ → ℝ) (m : ℝ) :
    ∑ j ∈ range n, (m*a j - (u (j+1)-u j)) =
      m*∑ j ∈ range n, a j - (u n-u 0) := by
  rw [sum_sub_distrib, ← mul_sum, sum_range_sub]

def contrast (a b c d : ℝ) := a + b - c - d

theorem chargeLocal (a b c d u : ℝ) :
    contrast (a+u) (b+u) (c+u) (d+u) = contrast a b c d := by
  unfold contrast
  ring

theorem blockSplit (a b c d : ℝ) :
    (a-c)+(b-c)-(d-c)=contrast a b c d := by
  unfold contrast
  ring

theorem closingCost (a b c d l r : ℝ) (hl : 0 ≤ l) (hr : 0 ≤ r) :
    contrast a b c d-l-r ≤ contrast a b c d := by linarith

theorem localCancel (a b c d : ℝ)
    (h : (a=c ∧ b=d) ∨ (a=d ∧ b=c)) : contrast a b c d=0 := by
  unfold contrast
  rcases h with ⟨h₁,h₂⟩ | ⟨h₁,h₂⟩ <;> linarith

theorem cancelAll (s : Finset ι) (a b c d : ι → ℝ)
    (h : ∀ i ∈ s, (a i=c i ∧ b i=d i) ∨ (a i=d i ∧ b i=c i)) :
    (∑ i ∈ s, contrast (a i) (b i) (c i) (d i))=0 := by
  exact sum_eq_zero fun i hi => localCancel _ _ _ _ (h i hi)

theorem localError (a b c d x y z w ε : ℝ) (h : contrast x y z w=0)
    (ha : |a-x| ≤ ε) (hb : |b-y| ≤ ε)
    (hc : |c-z| ≤ ε) (hd : |d-w| ≤ ε) :
    |contrast a b c d| ≤ 4*ε := by
  unfold contrast at *
  rw [abs_le] at *
  constructor <;> linarith

theorem chargeByMode (s : Finset ι) (v e : ι → ℝ) (c : ℝ)
    (h : ∀ i ∈ s, v i ≤ c*e i) :
    ∑ i ∈ s, v i ≤ c*∑ i ∈ s, e i := by
  rw [mul_sum]
  exact sum_le_sum h

theorem sumLower (s : Finset ι) (v : ι → ℝ) (c : ℝ) (h : ∀ i ∈ s, c ≤ v i) :
    (s.card:ℝ)*c ≤ ∑ i ∈ s, v i := by
  calc
    _ = ∑ _i ∈ s, c := by simp
    _ ≤ _ := sum_le_sum h

theorem chargeAgainstPower (a r k m : ℝ) (h : k ≤ a*r) (hm : 0 ≤ m) :
    k*m ≤ a*(r*m) := by nlinarith

theorem squarePower (r : ℝ) : (r^3)^2=r^6 := by ring


theorem angleCoefficient (a : ℝ) :
    (a-1/2)^2-a^2 = 1/4-a := by ring

theorem angleSign (a : ℝ) (h : 1/2 ≤ a) :
    (a-1/2)^2-a^2 ≤ -(1/4) := by
  rw [angleCoefficient]
  linarith

theorem superBarrier (f g e : ℝ) (hf : |f| ≤ e) (hg : g ≤ -e) :
    f+g ≤ 0 ∧ 0 ≤ f-g := by
  rw [abs_le] at hf
  constructor <;> linarith

theorem deepExitMass (p u c h y : ℝ) (hu : p ≤ c)
    (hyp : y ≤ h*p+u) (hy : 2*h*c ≤ y) (hh : 0 ≤ h) :
    h*c ≤ u := by nlinarith

theorem survivalSplit (a b t p : ℝ) (ht : 0 < t) (h : p ≤ a+b/t)
    (h' : b ≤ a*t) : p ≤ 2*a := by
  have g := (div_le_iff₀ ht).mpr h'
  linarith

theorem terminalCost (k m t : ℝ) (ht : 0 < t) :
    2*k*m ≤ m^2*t+k^2/t := by
  rw [← sub_le_iff_le_add']
  apply (le_div_iff₀ ht).mpr
  nlinarith [sq_nonneg (k-m*t)]

theorem twoEscapes (p q g m a b : ℝ)
    (hp : 0 ≤ p) (hq : 0 ≤ q) (ha : p ≤ a) (hb : q ≤ b)
    (hm : 0 ≤ m) (hg : g ≤ m) : p*q*g ≤ a*b*m := by
  have hab := mul_le_mul ha hb hq (hp.trans ha)
  exact (mul_le_mul_of_nonneg_left hg (mul_nonneg hp hq)).trans
    (mul_le_mul_of_nonneg_right hab hm)

theorem slitPower (r : ℝ) :
    (r^4*r*r)^2=(r^2)^6 := by ring

theorem mixedPower (r : ℝ) :
    (r^4*r*r^2)^2=(r^2)^7 := by ring

theorem twoFlatPower (r : ℝ) :
    (r^4*r^2*r^2)^2=(r^2)^8 := by ring

theorem exteriorPower (r : ℝ) :
    (r^12*r^3*r^4)^2=r^38 := by ring

theorem shellBracket (v a b u : ℝ)
    (hu : 0 < u) (hub : u ≤ b) (ha : 0 ≤ a) (hv : a ≤ v) :
    a/b ≤ v/u := by
  apply (div_le_div_iff₀ (hu.trans_le hub) hu).mpr
  exact mul_le_mul hv hub hu.le (ha.trans hv)

theorem oddBoundary (v r l : ℝ) :
    (4*v-r-l-(-v))-(4*v-r-l-v) = 2*v := by ring

theorem highModeLower (u m : ℝ)
    (hm : 0 ≤ m) (h : u ≤ 1/(m+2)) :
    m/(m+2) ≤ 1-2*u := by
  have hm' : 0 < m+2 := by linarith
  have hu := (le_div_iff₀ hm').mp h
  apply (div_le_iff₀ hm').mpr
  nlinarith

theorem highModeUniform (m : ℝ) (hm : 1 ≤ m) :
    1/3 ≤ m/(m+2) := by
  apply (le_div_iff₀ (by linarith : 0 < m+2)).mpr
  linarith

theorem highInfo (u c l : ℝ) (hl : 0 < l)
    (hc : 1/3 ≤ c) (h : c^2/(2*l) ≤ u) :
    1/(18*l) ≤ u := by
  apply le_trans _ h
  apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
  have hsq : 1 ≤ 9*c^2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right hsq hl.le]

theorem compactErase (a b c d : ℝ)
    (h : a=b+c-d) (hd : 0 ≤ d) : a ≤ b+c := by linarith

theorem kernelAtZero (w m s : ℝ) (hw : w ≠ 0) (hm : w+m ≠ 0) :
    s/w - s/(w+m) = s*m/(w*(w+m)) := by
  rw [div_sub_div _ _ hw hm]
  congr 1
  ring

theorem sharedMode (v a b p : ℝ) :
    (v+a)*p+(v-b)*(1-p)=v+a*p-b*(1-p) := by ring

theorem projectedMass (c v r : ℝ)
    (h : 0 ≤ c) (h' : v ≤ r) : c*v ≤ c*r :=
  mul_le_mul_of_nonneg_left h' h

theorem tracePower (r : ℝ) (hr : 0 < r) :
    r^2*(1/r^3)=1/r := by field_simp

theorem volumeKernel (r : ℝ) (hr : 0 < r) :
    (1/r)*(1/r^2)=1/r^3 := by
  field_simp

theorem heatPower (r : ℝ) (hr : 0 < r) :
    (1/r)*(1/r^4)*r^2=1/r^3 := by
  field_simp

theorem weightedSubadditivity (u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    (u+v)^3 ≤ 4*(u^3+v^3) := by
  nlinarith [mul_nonneg (add_nonneg hu hv) (sq_nonneg (u-v))]

theorem productBudget (q a b c d u v : ℝ)
    (h : q ≤ 4*(a+b)) (hl : 0 ≤ u) (hr : 0 ≤ v)
    (hc : a*u ≤ c) (hd : b*v ≤ d) :
    q*(u*v) ≤ 4*(c*v+d*u) := by
  nlinarith [mul_le_mul_of_nonneg_right h (mul_nonneg hl hr),
    mul_le_mul_of_nonneg_right hc hr, mul_le_mul_of_nonneg_right hd hl]

theorem sumProducts (s : Finset ι) (u v p : ι → ℝ) (a b : ℝ)
    (h : ∀ i ∈ s, p i ≤ 4*(a*v i+b*u i)) :
    ∑ i ∈ s, p i ≤ 4*(a*(∑ i ∈ s, v i)+b*(∑ i ∈ s, u i)) := by
  rw [mul_sum, mul_sum, ← sum_add_distrib, mul_sum]
  exact sum_le_sum h

theorem interpolation (a b x : ℝ) (hx : 0 < x) (he : a=x^2*b) :
    x*b+a/x=2*x*b := by
  rw [he]
  field_simp
  ring

theorem inverseStep (j h s c k : ℝ) (hj : 0 ≤ j)
    (h₁ : k ≤ 4*(j*s+s*j)) (h₂ : s ≤ c*h) : k ≤ 8*c*j*h := by
  nlinarith [mul_le_mul_of_nonneg_left h₂ hj]

theorem dyadicExponent (a b c : ℝ) (h : b ≤ c+(3/2)*a) :
    b+2*c ≤ (3/2)*(a+2*c) := by linarith

theorem projectedResidual (a b c x : ℝ) (ha : 0 < a) :
    (a*x^2-2*b*x+c)-(c-b^2/a) = a*(x-b/a)^2 := by
  field_simp
  ring

theorem projectedMinimum (a b c x : ℝ) (ha : 0 < a) :
    c-b^2/a ≤ a*x^2-2*b*x+c := by
  have h := projectedResidual a b c x ha
  linarith [mul_nonneg ha.le (sq_nonneg (x-b/a))]

theorem residualNorm (a b : ℝ) (h : a/16 ≤ b) (hb : b ≤ 1) : a ≤ 16 := by
  linarith

theorem twoRegions (x y z : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (h : z^2 ≤ x*y) :
    x+y+2*z ≤ 2*x+2*y := by
  by_contra! bad
  have hpos : 0 < 2*z-(x+y) := by linarith
  have hplus : 0 < 2*z+(x+y) := by linarith
  nlinarith [mul_pos hpos hplus, sq_nonneg (x-y)]

theorem centeredResidual (n d q z : ℝ) (h : n ≤ q)
    (e : q-d ≤ z) : n-d ≤ z := by linarith

theorem schurDifference (a b m n k : ℝ) (hm : 0 ≤ m) (hn : n ≤ 16)
    (h : a-b ≤ m*n) (hc : m ≤ k) : a-b ≤ 16*k := by
  nlinarith

theorem rankOneLoss (v a c : ℝ) : v-(v-c^2/a)=c^2/a := by ring

theorem survivorIdentity (p g q : ℝ) (h : 2*p+g*q=1) :
    1-2*p=g*q := by linarith

theorem tentBound (v c r m : ℝ) (hv : 0 < v) (hr : 0 < r) (hm : 0 < m)
    (hc : 0 < c) (h : v ≤ c*r/m) : r*m/c ≤ r^2/v := by
  have hl := (le_div_iff₀ hm).mp h
  apply (div_le_div_iff₀ hc hv).mpr
  nlinarith [mul_le_mul_of_nonneg_left hl hr.le]

theorem sumLoss (q m r s a b : ℝ) (hm : 0 < m) (hr : 0 < r)
    (ha : 0 ≤ a) (hb : 0 < b)
    (h : q^2 ≤ a*m) (l : b*r*m ≤ s) :
    q^2/s ≤ (a/b)/r := by
  have hs := lt_of_lt_of_le (by positivity : 0 < b*r*m) l
  rw [div_div]
  apply (div_le_div_iff₀ hs (by positivity)).mpr
  nlinarith [mul_le_mul_of_nonneg_right h (by positivity : 0 ≤ b*r),
             mul_le_mul_of_nonneg_left l ha]

theorem shellOrders (c a b r : ℝ) (hr : 1 ≤ r)
    (ha : 0 ≤ a) (h : c ≤ a/r^3+16*b/r) :
    c ≤ (a+16*b)/r := by
  have hr' : 0 < r := by linarith
  have h3 : r ≤ r^3 := by nlinarith [mul_nonneg (sq_nonneg r) (show 0 ≤ r-1 by linarith)]
  have h' := div_le_div_of_nonneg_left ha hr' h3
  rw [add_div]
  exact h.trans (add_le_add_left h' _)


theorem sourceStep (p d u f m : ℝ)
    (h : f = d*(p-d*u)-m*u) : d*p=f+(m+d^2)*u := by
  rw [h]
  ring

theorem sourceResolvent (s v u a g h f : ℝ)
    (hv : s=v+a) (hg : h=g+a) (hf : g=f+u) :
    s-h=v-f-u := by linarith

theorem sourceBilinear (ss vv duv dvu ddu uu ff fu uf q m : ℝ)
    (a : ss=vv+duv+dvu+ddu)
    (b : q=ff+fu+uf+m*uu+ddu)
    (c : duv=fu+m*uu) (d : dvu=uf+m*uu) :
    ss-q=vv+m*uu-ff := by linarith

theorem sourceBound (a b c k : ℝ)
    (hk : 0 < k) (hb : 0 ≤ b)
    (h : a ≤ k) (w : b ≤ c/k^2) : a*b ≤ c/k := by
  calc
    a*b ≤ k*(c/k^2) := mul_le_mul h w hb hk.le
    _ = c/k := by field_simp

theorem productKernel (a b h c k : ℝ)
    (hk : 0 < k) (hb : 0 ≤ b) (hh : 0 ≤ h)
    (u : a ≤ h/k) (v : b ≤ c/k) :
    a*b ≤ h*c/k^2 := by
  have z := mul_le_mul u v hb (by positivity)
  calc
    _ ≤ _ := z
    _ = _ := by ring

theorem perturbationQuotient (a b x y : ℝ)
    (hx : x ≠ 0) (hy : y ≠ 0) :
    a^2/x-b^2/y=(a-b)*(a+b)/x+b^2*(y-x)/(x*y) := by
  field_simp
  ring

theorem pointEntry (x n c k : ℝ)
    (h : x ≤ c/k) (hn : n=k^2) :
    x/n ≤ c/k^3 := by
  rw [hn]
  calc
    _ ≤ c/k/k^2 := div_le_div_of_nonneg_right h (sq_nonneg _)
    _ = _ := by rw [div_div]; ring

theorem crossCorrection (k g p r c : ℝ) (hg : 0 ≤ g)
    (hp : p ≤ c) (h : g ≤ k^2) (hc : 0 ≤ c)
    (hr : r ≤ g*p) : r ≤ k^2*c := by
  have x := mul_le_mul_of_nonneg_left hp hg
  have y := mul_le_mul_of_nonneg_right h hc
  exact hr.trans (x.trans y)

theorem entrySum (s : Finset ι) (a b : ι → ℝ) (c : ℝ)
    (h : ∀ i ∈ s, |a i| ≤ c) :
    |∑ i ∈ s, a i*b i| ≤ c*∑ i ∈ s, |b i| := by
  rw [mul_sum]
  apply (abs_sum_le_sum_abs _ _).trans
  exact sum_le_sum fun i hi => by
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_right (h i hi) (abs_nonneg _)

theorem gramControl (q r z : ℝ) (hr : 0 < r)
    (h : q^2 ≤ r*z) : q^2/r ≤ z := by
  apply (div_le_iff₀ hr).mpr
  linarith

theorem roadLoop (a b f g u : ℝ)
    (h : b-a=u) : (2*a+f)-(2*b-g) = -2*u+f+g := by linarith

theorem twoLinkCorner (a b f : ℝ) :
    (a+b)+((a+b)-f)=2*a+2*b-f := by ring

theorem relativeMode (h y u : ℝ) : 2*(h+y)-2*(h+u)=2*(y-u) := by ring

theorem pureGaugeLower (a c ε k : ℝ) (he : 0 < ε) (hk : 0 < k)
    (hc : 0 < c) (ha : 0 < a) (h : a ≤ c*k^2) :
    4/(c*ε*k^2) ≤ 4/(ε*a) := by
  apply (div_le_div_iff₀ (by positivity) (by positivity)).mpr
  nlinarith [mul_le_mul_of_nonneg_left h he.le]

theorem regularCompletion (x y m q e : ℝ) (hq : q ≠ 0)
    (h : q^2=m^2+e) :
    (x-m*y)^2+e*y^2 = (q*y-m*x/q)^2 + e/q^2*x^2 := by
  field_simp
  linear_combination -(q^2*y^2-x^2)*h

theorem observationRecovery (x y m q : ℝ) (h : q ≠ 0) :
    ((q*y-m*x/q)+m*x/q)/q=y := by
  rw [sub_add_cancel, mul_div_cancel_left₀ _ h]

theorem positiveVolume (a x d : ℝ)
    (hx : 0 < x) (h : d*x ≤ x-a) : d ≤ 1-a/x := by
  have t : a/x ≤ 1-d := (div_le_iff₀ hx).mpr (by linarith)
  linarith

theorem independentIsolates (a b x y z w : ℝ) :
    contrast (x+a) (y+b) z (w+a+b) = contrast x y z w := by
  unfold contrast
  ring

theorem zeroIndexClosed : contrast 1 2 1 2 = 0 := by
  norm_num [contrast]

theorem zeroIndexOpen : contrast 1 1 1 2 = -1 := by
  norm_num [contrast]

theorem zeroWeight (x y : ℝ) :
    contrast (x+y) (x+y) (x+y) (2*x+y) = -x := by
  unfold contrast
  ring

theorem extrapolatedLog (x k : ℝ) (hx : 0 < x) (hk : 0 < k) :
    Real.log x - (-2*Real.log k) = Real.log (x*k^2) := by
  rw [Real.log_mul hx.ne' (by positivity), Real.log_pow]
  push_cast
  ring

theorem rawCost (ε k : ℝ) (he : 0 < ε) (hk : 0 < k) :
    -(Real.log ε+2*Real.log k)/2=Real.log (1/(ε*k^2))/2 := by
  rw [one_div, Real.log_inv, Real.log_mul he.ne' (by positivity), Real.log_pow]
  push_cast
  ring

theorem threeColors (x y : ℝ) (h : x ≤ y) : x+x+x ≤ 3*y := by linarith


theorem latentSplit (x y z p q : ℝ) (h : p=x+y-z+q)
    (hx : x ≤ z) (hy : y ≤ z) :
    p ≤ min x y + q := by
  rw [← min_add_add_right]
  exact le_min (by linarith) (by linarith)

theorem latentLower (x y z p q c : ℝ) (h : p=x+y-z+q)
    (hz : z ≤ max x y+c) (hq : 0 ≤ q) :
    min x y - c ≤ p := by
  have := min_add_max x y
  linarith

theorem channelBound (u v r : ℝ) (hr : 0 ≤ r) (hr' : r < 1) :
    1+(u^2+v^2)/(1-r) ≤ 2/(1-r)*max (1+u^2) (1+v^2) := by
  have he : 0 < 1-r := by linarith
  rw [div_mul_eq_mul_div]
  apply (le_div_iff₀ he).2
  rw [add_mul, div_mul_cancel₀ _ he.ne']
  linarith [le_max_left (1+u^2) (1+v^2), le_max_right (1+u^2) (1+v^2)]

theorem upperStrip (a b c v h y : ℝ)
    (ha : a ≤ h+2*c) (hb : b ≤ h+2*c) (hv : h ≤ v)
    (hy : y ≤ a+b-v) : y ≤ h+4*c := by linarith

theorem cappedStrip (v t c x : ℝ) (hc : 0 ≤ c) (hv : x ≤ v) (ht : x ≤ t+4*c) :
    x ≤ min v t+4*c := by
  rcases le_total v t with h | h
  · rw [min_eq_left h]
    linarith
  · rwa [min_eq_right h]

theorem unitStrip (a b m n c : ℝ) (h : b ≤ a+1)
    (hm : a ≤ m) (hn : n ≤ b+c) : n-m ≤ 1+c := by linarith

theorem weightGap (u z : ℝ) (hz : 0 ≤ z) (hu : 0 ≤ u)
    (hg : (1-u^2)*((4+z)^2*(1+z)) = z^3) : u ≤ 1 := by
  have hp : 0 < (4+z)^2*(1+z) := by positivity
  have hl : 0 ≤ (1-u^2)*((4+z)^2*(1+z)) := by rw [hg]; positivity
  have h := nonneg_of_mul_nonneg_left hl hp
  nlinarith

theorem weightSmall (u z : ℝ) (hz : 0 ≤ z) (hz' : z ≤ 1)
    (hu : 0 ≤ u) (hu' : u ≤ 1) (hg : 1-u^2 ≤ z^3) : (1-u)^2 ≤ z := by
  have h : z^2*z ≤ z^2*1 := mul_le_mul_of_nonneg_left hz' (sq_nonneg _)
  nlinarith

theorem crossHS (p x y : ℝ) (h : p=x+y) : p^2 ≤ 2*x^2+2*y^2 := by
  rw [h]
  nlinarith [sq_nonneg (x-y)]

theorem commonCDF (x y : ℝ) (hx : 0 < x) (hxy : x ≤ y) (hy : y < 1) :
    0 ≤ x/(1-x)*Real.log (y/x) ∧ x/(1-x)*Real.log (y/x) ≤ 1 := by
  have hx1 : 0 < 1-x := by linarith
  have h := Real.log_nonneg ((one_le_div hx).mpr hxy)
  have h' := Real.log_le_sub_one_of_pos (div_pos (hx.trans_le hxy) hx)
  constructor
  · exact mul_nonneg (by positivity) h
  · rw [div_mul_eq_mul_div]
    apply (div_le_iff₀ hx1).2
    have he := mul_le_mul_of_nonneg_left h' hx.le
    rw [mul_sub, mul_div_cancel₀ _ hx.ne', mul_one] at he
    linarith

theorem budgetDifference (p d a v c b : ℝ)
    (hp : |p-min a v| ≤ c) (hd : |d-min a v| ≤ b) : p-d ≤ c+b := by
  rw [abs_le] at hp hd
  linarith

theorem clippedLog (u a : ℝ) :
    a-max (a-u) 0 = min u a := by
  rcases le_total u a with h | h
  · rw [min_eq_left h, max_eq_left (by linarith)]
    ring
  · rw [min_eq_right h, max_eq_right (by linarith), sub_zero]

#print axioms scoreVariance
#print axioms scoreInterval
#print axioms minorBound
#print axioms scoreMinor
#print axioms logRatioBounds
#print axioms infoControl
#print axioms pairBound
#print axioms denLower
#print axioms denUpper
#print axioms posteriorAlgebra
#print axioms posteriorPair
#print axioms posteriorScale
#print axioms calibration
#print axioms oneNoiseDifference
#print axioms transformedNoise
#print axioms stripComparison
#print axioms doubleAmplification
#print axioms gaugeShift
#print axioms gaugeProjection
#print axioms gaugeWindow
#print axioms modeSplit
#print axioms roadSum
#print axioms seriesTelescoping
#print axioms chargeLocal
#print axioms blockSplit
#print axioms closingCost
#print axioms localCancel
#print axioms cancelAll
#print axioms localError
#print axioms chargeByMode
#print axioms sumLower
#print axioms chargeAgainstPower
#print axioms squarePower
#print axioms angleCoefficient
#print axioms angleSign
#print axioms superBarrier
#print axioms deepExitMass
#print axioms survivalSplit
#print axioms terminalCost
#print axioms twoEscapes
#print axioms slitPower
#print axioms mixedPower
#print axioms twoFlatPower
#print axioms exteriorPower
#print axioms shellBracket
#print axioms oddBoundary
#print axioms highModeLower
#print axioms highModeUniform
#print axioms highInfo
#print axioms compactErase
#print axioms kernelAtZero
#print axioms sharedMode
#print axioms projectedMass
#print axioms tracePower
#print axioms volumeKernel
#print axioms heatPower
#print axioms weightedSubadditivity
#print axioms productBudget
#print axioms sumProducts
#print axioms interpolation
#print axioms inverseStep
#print axioms dyadicExponent
#print axioms projectedResidual
#print axioms projectedMinimum
#print axioms residualNorm
#print axioms twoRegions
#print axioms centeredResidual
#print axioms schurDifference
#print axioms rankOneLoss
#print axioms survivorIdentity
#print axioms tentBound
#print axioms sumLoss
#print axioms shellOrders
#print axioms sourceStep
#print axioms sourceResolvent
#print axioms sourceBilinear
#print axioms sourceBound
#print axioms productKernel
#print axioms perturbationQuotient
#print axioms pointEntry
#print axioms crossCorrection
#print axioms entrySum
#print axioms gramControl
#print axioms roadLoop
#print axioms twoLinkCorner
#print axioms relativeMode
#print axioms pureGaugeLower
#print axioms regularCompletion
#print axioms observationRecovery
#print axioms positiveVolume
#print axioms independentIsolates
#print axioms zeroIndexClosed
#print axioms zeroIndexOpen
#print axioms zeroWeight
#print axioms extrapolatedLog
#print axioms rawCost
#print axioms threeColors
#print axioms latentSplit
#print axioms latentLower
#print axioms channelBound
#print axioms upperStrip
#print axioms cappedStrip
#print axioms unitStrip
#print axioms weightGap
#print axioms weightSmall
#print axioms crossHS
#print axioms commonCDF
#print axioms budgetDifference
#print axioms clippedLog

end EdgeFree215
