import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite scalar checks for DPU. The measure and transfer estimates are
   assumptions of the arithmetic lemmas, as specified in the paper. -/
namespace Pulse189
open Finset

theorem labelSwap (e a q : ℝ) (he : e ≤ 2*a) (ha : a ≤ q) : e ≤ 2*q := by
  linarith

theorem countScreen {ι : Type} (s : Finset ι) (d : ι → ℝ) (a C : ℝ)
    (ha : ∀ i ∈ s, a ≤ d i ^ 2) (hc : ∑ i ∈ s, d i ^ 2 ≤ C) :
    (s.card : ℝ) * a ≤ C := by
  have h := le_trans (sum_le_sum ha) hc
  simpa only [sum_const, nsmul_eq_mul] using h

theorem cumulativeMistakes {ι : Type} (s : Finset ι) (p : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, p i ≤ b) :
    ∑ i ∈ s, 2*p i ≤ 2*(s.card:ℝ)*b := by
  rw [← mul_sum, mul_assoc]
  have hu : ∑ i ∈ s, p i ≤ (s.card:ℝ)*b := by
    simpa only [sum_const, nsmul_eq_mul] using sum_le_sum h
  linarith

theorem screenExponent (a g : ℝ) (h : 8*g=a) (ha : 0 ≤ a) :
    3*g ≤ a ∧ 2*g ≤ a := by constructor <;> linarith

theorem gapWidth (d H l g : ℝ) (h : g*l/4 ≤ d*H)
    (h' : d*H ≤ g*l/2) :
    g*l/32 ≤ d*H/8 ∧ d*H-g*l ≤ -(g*l/2) := by constructor <;> linarith

theorem spectralScale (k K L : ℝ) (hK : 0 < K) :
    (k/(4*K))*(K*L)=k*L/4 := by field_simp

theorem bufferPrice (f r a b : ℝ) (hf : f ≤ r+a) (hr : r ≤ b) :
    f ≤ b+a := by linarith

theorem shiftFlat (u v b : ℝ) (h : u ≤ v+b) (hv : v ≤ 1) :
    u ≤ 1+b := by linarith

theorem lowerSpectrum (h l d a : ℝ) (hh : 0 ≤ h) (hd : h*l/2 ≤ d)
    (ha : 1/2 ≤ a) (hl : 0 ≤ l) : h*l/4 ≤ a*d := by
  have hp := mul_nonneg hh hl
  nlinarith [mul_le_mul_of_nonneg_right ha (show 0 ≤ d by linarith)]

theorem stepOdd (u v a h f b : ℝ) (hu : 0 ≤ u) (hh : 0 ≤ h)
    (ha : 8*a ≤ h) (hl : u-f ≤ b) (hs : v+h*f/4 ≤ u+a*u) :
    v ≤ (1-h/8)*u+h/4*b := by
  nlinarith [mul_le_mul_of_nonneg_right ha hu, mul_le_mul_of_nonneg_left hl hh]

theorem transferOdd (u : ℕ → ℝ) (h b : ℝ) (hh : h ≤ 8)
    (step : ∀ j, u (j+1) ≤ (1-h/8)*u j+h/4*b) (n : ℕ) :
    u n ≤ (1-h/8)^n*(u 0-2*b)+2*b := by
  induction n with
  | zero => simp
  | succ k ih =>
    have hm := mul_le_mul_of_nonneg_left ih (show 0 ≤ 1-h/8 by linarith)
    rw [pow_succ]
    nlinarith [step k]

theorem transferBound (u : ℕ → ℝ) (h b : ℝ) (hh : h ≤ 8) (hb : 0 ≤ b)
    (step : ∀ j, u (j+1) ≤ (1-h/8)*u j+h/4*b) (n : ℕ) :
    u n ≤ (1-h/8)^n*u 0+2*b := by
  have hpow := pow_nonneg (show 0 ≤ 1-h/8 by linarith) n
  nlinarith [transferOdd u h b hh step n, mul_nonneg hpow hb]

theorem blockGain (a b q : ℝ)
    (hq : 0 ≤ q) (h : a^2 ≤ b) (h' : b ≤ q^2) : a ≤ q := by
  nlinarith

theorem accumulate (s : ℕ → ℝ) (q : ℝ) (hq : 0 ≤ q)
    (h0 : s 0 ≤ 1) (hs : ∀ k, s (k+1) ≤ s k*q) (n : ℕ) :
    s n ≤ q^n := by
  induction n with
  | zero => simpa using h0
  | succ k ih =>
    rw [pow_succ]
    exact le_trans (hs k) (mul_le_mul_of_nonneg_right ih hq)

theorem countBlocks (n L c a b : ℝ) (hL : 0 ≤ L) (hc : c ≤ n)
    (ha : 0 ≤ a) (hb : 2*b ≤ a*L) (hn : 0 ≤ n) :
    a*c*L/2 ≤ n*(a*L-b) := by
  nlinarith [mul_le_mul_of_nonneg_left hc (mul_nonneg ha hL),
    mul_le_mul_of_nonneg_left hb hn]

theorem oddTrace (p q x e : ℝ) (h : p=x+e) (h' : q=x-e) :
    p-q=2*e := by linarith

theorem endColumns (a b c : ℝ) :
    (2*c*a*b)^2=4*c^2*(a^2*b^2) := by ring

theorem bufferNorm (x y z A B C : ℝ) (hx : x^2 ≤ A) (hy : y^2 ≤ B)
    (hz : z^2 ≤ C) : (x*y*z)^2 ≤ A*B*C := by
  have ha := le_trans (sq_nonneg x) hx
  have hb := le_trans (sq_nonneg y) hy
  rw [mul_pow, mul_pow]
  exact mul_le_mul (mul_le_mul hx hy (sq_nonneg y) ha) hz
      (sq_nonneg z) (mul_nonneg ha hb)

theorem scaleBuffer (x a b : ℝ) (hx : 0 < x) :
    (Real.sqrt (x*a) / x)^2 * (x*b) = (Real.sqrt (x*a))^2*b/x := by
  field_simp

theorem frequencyChoice (H C t : ℝ) (hc : 0 ≤ C)
    (ht : t^2 ≤ H/(8*(1+C))) : 8*C*t^2 ≤ H := by
  have hu := (le_div_iff₀ (by positivity : 0 < 8*(1+C))).mp ht
  nlinarith [sq_nonneg t]

theorem highTail (t V : ℝ) (ht : 1 ≤ t) (hv : V ≤ t^2) :
    (1+t)^2*V ≤ 4*t^4 := by
  nlinarith [mul_le_mul_of_nonneg_left hv (sq_nonneg (1+t)),
    mul_le_mul_of_nonneg_right
      (show (1+t)^2 ≤ 4*t^2 by nlinarith) (sq_nonneg t)]

theorem triangleSelector {ι : Type} (s : Finset ι) (f h : ι → ℝ)
    (a : ℝ) (ha : ∀ i ∈ s, f i ≤ h i) (hh : ∑ i ∈ s, h i ≤ a) :
    ∑ i ∈ s, f i ≤ a := le_trans (sum_le_sum ha) hh

theorem periodTail (b k : ℝ) (hb : 0 < b) (hk : 1 ≤ k) :
    1/(b+k)^2 ≤ 1/(b+k-1)-1/(b+k) := by
  have h₁ : 0 < b+k := by linarith
  have h₂ : 0 < b+k-1 := by linarith
  field_simp
  nlinarith

theorem telescopingTail (a : ℕ → ℝ) (n : ℕ) :
    ∑ j ∈ range n, (a j-a (j+1)) = a 0-a n := by
  induction n with
  | zero => simp
  | succ k ih => rw [sum_range_succ, ih]; ring

theorem commonPeriod (A c m r : ℝ) (hc : 0 ≤ c)
    (ha : A ≤ c*(1+m)) (hr : m ≤ r) : A ≤ c*(1+r) := by
  nlinarith [mul_le_mul_of_nonneg_left hr hc]

theorem droppingBranch (p q p' q' s d : ℝ)
    (hp : p ≤ p'+s) (hq : q' ≤ q) (hc : p'-q' ≤ d) :
    p-q ≤ s+d := by linarith

theorem deficientMass (a b t s : ℝ) (h : a-b=1-t)
    (ht : t ≤ 1) (hs : a ≤ s) : a+b ≤ 2*s := by linarith

theorem fixedMass (a b t s : ℝ) (h : b-a ≤ t) (hs : a ≤ s) :
    a+b ≤ 2*s+t := by linarith

theorem mobileTwice (a q c e : ℝ) (h : a ≤ 2*q+c) :
    2*a+2*e ≤ 4*q+2*e+2*c := by linarith

theorem heavySet (a w : ℝ) (ha : 0 < a) (hw : a*w ≤ 1) :
    w ≤ 1/a := (le_div_iff₀ ha).mpr (by nlinarith)

theorem tailRequired (D Q e u : ℝ) (h : D ≤ 4*Q+2*e+u) :
    (D-4*Q-u)/2 ≤ e := by linarith

theorem listOnRow (R A B : ℝ) (hR : 0 ≤ R) (h : A ≤ B) :
    R*A ≤ R*B := mul_le_mul_of_nonneg_left h hR

theorem prefixStep (x y a b c : ℝ) :
    (x-y*a)*b+(y-c)*a*b=(x-c*a)*b := by ring

theorem prefixThree (f g a b c : ℝ) :
    (f-g*c)+(g-a*b)*c=f-a*b*c := by ring

theorem prefixFour (f g h a b c d : ℝ) :
    (f-g*d)+(g-h*c)*d+(h-a*b)*c*d=f-a*b*c*d := by ring

theorem weightedProduct {ι : Type} (s : Finset ι) (p a : ι → ℝ) (K : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hk : ∀ i ∈ s, (a i)^2 ≤ K) :
    ∑ i ∈ s, p i*(a i)^2 ≤ (∑ i ∈ s, p i)*K := by
  rw [sum_mul]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hk i hi) (hp i hi)

theorem finiteCauchy {ι : Type} (s : Finset ι) (p a v w : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hv : ∀ i ∈ s, 0 ≤ v i) (hw : ∀ i ∈ s, 0 ≤ w i)
    (ha : ∀ i ∈ s, a i^2 ≤ v i*w i) :
    (∑ i ∈ s, p i*a i)^2 ≤ (∑ i ∈ s, p i*v i)*(∑ i ∈ s, p i*w i) := by
  refine sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (fun i hi => mul_nonneg (hp i hi) (hv i hi))
    (fun i hi => mul_nonneg (hp i hi) (hw i hi)) ?_
  intro i hi
  rw [mul_pow]
  nlinarith [mul_le_mul_of_nonneg_left (ha i hi) (sq_nonneg (p i))]

theorem adaptiveLength {ι : Type} (s : Finset ι) (p a v w : ι → ℝ) (R K : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hv : ∀ i ∈ s, 0 ≤ v i) (hw : ∀ i ∈ s, 0 ≤ w i)
    (ha : ∀ i ∈ s, a i^2 ≤ v i*w i)
    (hr : ∑ i ∈ s, p i*v i ≤ R) (hk : ∑ i ∈ s, p i*w i ≤ K) :
    (∑ i ∈ s, p i*a i)^2 ≤ R*K := by
  have h₁ := sum_nonneg fun i hi => mul_nonneg (hp i hi) (hv i hi)
  have h₂ := sum_nonneg fun i hi => mul_nonneg (hp i hi) (hw i hi)
  exact le_trans (finiteCauchy s p a v w hp hv hw ha)
    (mul_le_mul hr hk h₂ (le_trans h₁ hr))

theorem fullVolume (R b c X : ℝ) (hx : 0 < X) (hc : 0 < c)
    (h : b^2 ≤ R*(c/X)) : X*b^2/c ≤ R := by
  apply (div_le_iff₀ hc).mpr
  have ht := (le_div_iff₀ hx).mp (show b^2 ≤ R*c/X by simpa [mul_div_assoc] using h)
  nlinarith

theorem summedSquare (x y : ℝ) : (x+y)^2 ≤ 2*x^2+2*y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem classifyLoss (u v e : ℝ) (h : u ≤ v+e) (hu : 0 ≤ u) :
    u^2 ≤ 2*v^2+2*e^2 := by
  nlinarith [summedSquare v e]

theorem massRemainder (p q a b : ℝ) (h : p-q ≤ a) (h' : q ≤ b) :
    p ≤ a+b := by linarith

theorem clockInterface (D q e k s : ℝ) (hk : 0 < k) (h : D ≤ k*(q+e))
    (hs : q ≤ s) : D/k-e ≤ s := by
  have step := (div_le_iff₀ hk).mpr (show D ≤ (q+e)*k by nlinarith)
  linarith

theorem cosShift (s t a : ℤ) :
    (s+a)^2-(t+a)^2=(s-t)*(s+t+2*a) := by ring

theorem gaussDifference (s t : ℤ) : (s+t)^2-s^2=2*s*t+t^2 := by ring

theorem positiveChirp (x r u : ℝ) (hx : -1 ≤ x) (hr : r ≤ 1)
    (hu : 0 < u) (hu' : u < 1/2) : 0 < 1+u*(x-r) := by
  nlinarith [mul_le_mul_of_nonneg_left (show -2 ≤ x-r by linarith) hu.le]

theorem cosineMoment (x y : ℝ) (h : 2*x^2-1=y) : x^2=(1+y)/2 := by linarith

theorem chirpVariance (r m c : ℝ) (h : r^2 ≤ c^2) (hm : (1-c)/2 ≤ m) :
    (1-c)/2-c^2 ≤ m-r^2 := by linarith

theorem chirpAbs (x : ℝ) (h : |x| ≤ 2) : x^2 ≤ 2*|x| := by
  nlinarith [abs_nonneg x, sq_abs x]

theorem chirpFee (a b u : ℝ) (ha : a ≤ 2*b) (hu : 0 ≤ u) :
    u*a/4 ≤ u*b/2 := by nlinarith [mul_le_mul_of_nonneg_left ha hu]

theorem centeredKernel (z a b m : ℝ) :
    z-a-b+m=(z-a)-(b-m) := by ring

theorem doubleCenter (d w : ℝ) (h : d ≤ 3*w) :
    2*(2*d) ≤ 12*w := by linarith

theorem noiseDecoder (d e u : ℝ) (h : d ≤ u+2*e) (he : 4*e ≤ d) :
    d/2 ≤ u := by linarith

theorem countCollision (d b : ℝ) (hd : 0 < d) (h : d=2*b^2) :
    b^2/d=1/2 := by
  apply (div_eq_iff hd.ne').mpr
  linarith

theorem interpolateGrid (b d h : ℝ) (hb : b ≤ 1/8) (hh : d*h ≤ 1/8) :
    b+d*h ≤ 1/4 := by linarith

theorem hiddenFactor (p r : ℝ) (hp : 0 ≤ p) (hr : r ≤ 1/4) :
    1-p+p*r ≤ 1-3*p/4 := by nlinarith [mul_le_mul_of_nonneg_left hr hp]

theorem hiddenEnergy (p : ℝ) (hp : 0 ≤ p) (hp' : p ≤ 8/9) :
    (1-3*p/4)^2 ≤ 1-p := by nlinarith

theorem markerMoments (p : ℝ) : (1-p)+2*p=1+p := by ring

theorem thermalCount (L : ℝ) (hl : 0 < L) :
    (L^3/16*L)/L^4 = 1/16 := by field_simp

theorem resetRoot (q : ℝ) (hq : 0 ≤ q) (h : q ≤ 1) : q^2 ≤ q := by nlinarith

theorem traceSplit (x y z : ℝ) :
    (x+y)*(1+z)-(x+y)*(1-z)=2*(x+y)*z := by ring

theorem seamMass (r : ℝ) (hr : 0 ≤ r) :
    1-(1-r)/(1+r)=2*r/(1+r) := by field_simp; ring

theorem rareOverflow (m D u : ℝ) (hn : 0 ≤ m*D) (hu : u ≤ m*D) :
    u < 2*m*D+2 := by linarith

theorem twoBits (p q e f : ℝ) (h : 1-e ≤ p) (h' : 1-f ≤ q) :
    2-e-f ≤ p+q := by linarith

theorem twoOrders (x Y : ℝ) (hx : 0 < x) :
    (Y/x)*x=Y ∧ x/x=1 := by constructor <;> field_simp

theorem fluxRatio : (2:ℚ)^6/3^3=64/27 := by norm_num

theorem twoLoop : (2:ℚ)-40*(1/20)=0 := by norm_num

theorem heatGap (q : ℝ) : (1+3*q)*(1+3*q^3)-(1+3*q^2)^2=3*q*(1-q)^2 := by ring

theorem ultraviolet (x : ℝ) (h : x^2=1/2) : 8*x^2=4 := by linarith


theorem kernelCauchy (n t : ℝ) (hn : 0 < n) (ht : |t| ≤ n) :
    1 ≤ 2*n*(n/(n^2+t^2)) := by
  rw [← mul_div_assoc]
  have h : t^2 ≤ n^2 := by nlinarith [abs_nonneg t, sq_abs t]
  apply (le_div_iff₀ (by positivity : 0 < n^2+t^2)).mpr
  nlinarith

theorem envelopeSquare (b k C : ℝ) (hb : 0 < b) (hk : 0 ≤ k)
    (h : b^3*k ≤ C) : (b*k)^2 ≤ C*k/b := by
  apply (le_div_iff₀ hb).mpr
  nlinarith [mul_le_mul_of_nonneg_right h hk]

theorem bridgeScale (a b c : ℝ) :
    (a*b*c)^2=a^2*b^2*c^2 := by ring

theorem sameDenominator (a b m : ℝ) :
    a/m-b/m=(a-b)/m := by ring

theorem noiseWindow (u v e d h : ℝ)
    (ha : u ≤ v+e) (hb : 1-d ≤ u+h) : 1-v ≤ d+e+h := by linarith

theorem mixtureLower (a b u q c : ℝ) (hc : 0 < c) (hq : q ≤ u)
    (h : b ≤ c*q+a) : (b-a)/c ≤ u := by
  apply (div_le_iff₀ hc).mpr
  nlinarith [mul_le_mul_of_nonneg_left hq hc.le]

theorem overlapSquare (a b t : ℝ)
    (h : a^2 ≤ t*b) : a ≤ Real.sqrt (t*b) := by
  have hu : 0 ≤ t*b := le_trans (sq_nonneg a) h
  nlinarith [Real.sq_sqrt hu, Real.sqrt_nonneg (t*b)]

theorem gapCubic (K u : ℝ) (hK : 0 < K) (hu : 0 < u) :
    1/(K/u)^3=u^3/K^3 := by field_simp

theorem pressureError {ι : Type} (s : Finset ι) (a b : ι → ℝ) (c K : ℝ)
    (h0 : ∀ i ∈ s, 0 ≤ b i) (hb : ∀ i ∈ s, b i ≤ 1)
    (h : ∑ i ∈ s, b i ≤ c) (ha : ∑ i ∈ s, a i^2 ≤ K) :
    (∑ i ∈ s, a i * b i)^2 ≤ K*c := by
  have hK := le_trans (sum_nonneg fun i _ => sq_nonneg (a i)) ha
  have h₂ : ∑ i ∈ s, b i^2 ≤ c :=
    le_trans (sum_le_sum fun i hi => by nlinarith [h0 i hi, hb i hi]) h
  apply le_trans (sum_sq_le_sum_mul_sum_of_sq_le_mul s
      (f := fun i => a i^2) (g := fun i => b i^2)
      (fun _ _ => sq_nonneg _) (fun _ _ => sq_nonneg _)
      (fun _ _ => by rw [mul_pow]))
  exact mul_le_mul ha h₂ (sum_nonneg fun i _ => sq_nonneg _) hK

theorem positiveWindow (p q r d a : ℝ) (h : p-q ≤ r+d) (h' : r ≤ a) :
    p-q ≤ a+d := by linarith

theorem jointFee (p q r c : ℝ) (hp : p ≤ c) (hq : q ≤ c) (hr : r ≤ p+q) :
    r ≤ 2*c := by linarith

theorem uncoupledCosts (u v a b : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hv' : v ≤ 1) (ha : u ≤ a+v) (hb : a^2 ≤ b) :
    u^2 ≤ 2*b+2*v := by
  nlinarith [classifyLoss u a v ha hu]

theorem rootTranslation (s d c : ℝ) (h : s ≤ 1) (h' : s ≤ c*d) :
    s ≤ min 1 (c*d) := le_min h h'

theorem gridMargin (v h x m : ℝ) (h' : x ≤ m+(2*v)*h^2/2) :
    x ≤ m+v*h^2 := by linarith

end Pulse189

#print axioms Pulse189.labelSwap
#print axioms Pulse189.countScreen
#print axioms Pulse189.cumulativeMistakes
#print axioms Pulse189.screenExponent
#print axioms Pulse189.gapWidth
#print axioms Pulse189.spectralScale
#print axioms Pulse189.bufferPrice
#print axioms Pulse189.shiftFlat
#print axioms Pulse189.lowerSpectrum
#print axioms Pulse189.stepOdd
#print axioms Pulse189.transferOdd
#print axioms Pulse189.transferBound
#print axioms Pulse189.blockGain
#print axioms Pulse189.accumulate
#print axioms Pulse189.countBlocks
#print axioms Pulse189.oddTrace
#print axioms Pulse189.endColumns
#print axioms Pulse189.bufferNorm
#print axioms Pulse189.scaleBuffer
#print axioms Pulse189.frequencyChoice
#print axioms Pulse189.highTail
#print axioms Pulse189.triangleSelector
#print axioms Pulse189.periodTail
#print axioms Pulse189.telescopingTail
#print axioms Pulse189.commonPeriod
#print axioms Pulse189.droppingBranch
#print axioms Pulse189.deficientMass
#print axioms Pulse189.fixedMass
#print axioms Pulse189.mobileTwice
#print axioms Pulse189.heavySet
#print axioms Pulse189.tailRequired
#print axioms Pulse189.listOnRow
#print axioms Pulse189.prefixStep
#print axioms Pulse189.prefixThree
#print axioms Pulse189.prefixFour
#print axioms Pulse189.weightedProduct
#print axioms Pulse189.finiteCauchy
#print axioms Pulse189.adaptiveLength
#print axioms Pulse189.fullVolume
#print axioms Pulse189.summedSquare
#print axioms Pulse189.classifyLoss
#print axioms Pulse189.massRemainder
#print axioms Pulse189.clockInterface
#print axioms Pulse189.cosShift
#print axioms Pulse189.gaussDifference
#print axioms Pulse189.positiveChirp
#print axioms Pulse189.cosineMoment
#print axioms Pulse189.chirpVariance
#print axioms Pulse189.chirpAbs
#print axioms Pulse189.chirpFee
#print axioms Pulse189.centeredKernel
#print axioms Pulse189.doubleCenter
#print axioms Pulse189.noiseDecoder
#print axioms Pulse189.countCollision
#print axioms Pulse189.interpolateGrid
#print axioms Pulse189.hiddenFactor
#print axioms Pulse189.hiddenEnergy
#print axioms Pulse189.markerMoments
#print axioms Pulse189.thermalCount
#print axioms Pulse189.resetRoot
#print axioms Pulse189.traceSplit
#print axioms Pulse189.seamMass
#print axioms Pulse189.rareOverflow
#print axioms Pulse189.twoBits
#print axioms Pulse189.twoOrders
#print axioms Pulse189.fluxRatio
#print axioms Pulse189.twoLoop
#print axioms Pulse189.heatGap
#print axioms Pulse189.ultraviolet
#print axioms Pulse189.kernelCauchy
#print axioms Pulse189.envelopeSquare
#print axioms Pulse189.bridgeScale
#print axioms Pulse189.sameDenominator
#print axioms Pulse189.noiseWindow
#print axioms Pulse189.mixtureLower
#print axioms Pulse189.overlapSquare
#print axioms Pulse189.gapCubic
#print axioms Pulse189.pressureError
#print axioms Pulse189.positiveWindow
#print axioms Pulse189.jointFee
#print axioms Pulse189.uncoupledCosts
#print axioms Pulse189.rootTranslation
#print axioms Pulse189.gridMargin
