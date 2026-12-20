import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- NPU. 有限和、截幅、归一化及逐坐标高斯配方。 -/
noncomputable section
namespace Pulse198
open Finset
variable {ι κ : Type*}

-- NPU2–9
theorem priorWeight (a p W X c b : ℝ) (hp : 0 < p) (hW : 0 < W)
    (hX : 0 < X) (hc : 0 < c) (hb : 0 ≤ b) (h : a ≤ b) (ht : c/X ≤ p) :
    a/(p*W) ≤ b*X/(c*W) := by
  have hcp := (div_le_iff₀ hX).mp ht
  have hh := mul_le_mul h hcp hc.le hb
  field_simp
  nlinarith

theorem crossTrial (a b c d t : ℝ) (h : a-c < t) (k : b-d < t) :
    a-d < t ∨ b-c < t := by
  by_cases hh : a-d < t
  · exact Or.inl hh
  · exact Or.inr (by linarith)

theorem crossMeasure (e z x y : ℝ) (h : e^2 ≤ 2*z) (k : z ≤ x+y) :
    e^2 ≤ 2*x+2*y := by linarith

theorem spatialExponent (a : ℝ) (h : 0 ≤ a) :
    (a/16-a/4)/2 ≤ -a/16 := by linarith

theorem outerHS (b c : ℝ) (h : b^2 ≤ c+c*b) :
    b^2 ≤ 2*c+c^2 := by nlinarith [sq_nonneg (b-c)]

theorem wallWeight (w a W : ℝ) (hw : 0 < w) (hW : 0 < W) :
    (a/(W*w))^2 * w^2 = a^2/W^2 := by field_simp

theorem wallCS (S : Finset ι) (a b : ι → ℝ) :
    (∑ i ∈ S, a i*b i)^2 ≤ (∑ i ∈ S, a i ^ 2) * ∑ i ∈ S, b i ^ 2 :=
  sum_mul_sq_le_sq_mul_sq S a b

theorem bayes (p v g z : ℝ) (hp : 0 < p) (hv : 0 < v) (hg : 0 < g)
    (hz : 0 < z) :
    (p/v)/(g/z) = (p/g)/(v/z) := by field_simp

theorem likelihoodProduct (k q g j : ℝ) (hq : 0 < q)
    (hg : 0 < g) (hj : 0 < j) :
    k/q = (j/g)*(g/q)*(k/j) := by field_simp

theorem tripleLog (k q p z : ℝ) :
    k-q = (z-p)+(p-q)+(k-z) := by ring

theorem absorbTwo (a b d t u : ℝ) (h : t ≤ a) (hb : -u ≤ b) (hd : -u ≤ d) :
    t-2*u ≤ a+b+d := by linarith

theorem fourBelow (a b c d t u : ℝ) (hu : 10*u ≤ t)
    (ha : a < t/5) (hb : b < t/5) (hc : c < t/5) (hd : d < t/5) :
    a+b+c+d < t-2*u := by linarith

theorem squareMean (S : Finset ι) (p f : ι → ℝ) (hp : ∀ i, 0 ≤ p i)
    (hs : ∑ i ∈ S, p i = 1) :
    (∑ i ∈ S, p i*f i)^2 ≤ ∑ i ∈ S, p i*(f i)^2 := by
  have t := wallCS S (fun i => Real.sqrt (p i)) (fun i => Real.sqrt (p i)*f i)
  simpa only [← mul_assoc, ← sq, mul_pow, Real.sq_sqrt (hp _), hs, one_mul] using t

theorem fourthMean (S : Finset ι) (p f : ι → ℝ) (hp : ∀ i, 0 ≤ p i)
    (hs : ∑ i ∈ S, p i = 1) :
    (∑ i ∈ S, p i*f i)^4 ≤ ∑ i ∈ S, p i*(f i)^4 := by
  have a := squareMean S p f hp hs
  have b := squareMean S p (fun i => (f i)^2) hp hs
  have d (x : ℝ) : x^4 = (x^2)^2 := by ring
  simpa only [d] using (pow_le_pow_left₀ (sq_nonneg _) a 2).trans b

-- NPU10–25
theorem faceGap (a b : ℝ) : (a-b)^2 = a^2+b^2-2*a*b := by ring

theorem gaussianPin (a b z s β : ℝ) (hs : 0 < s) :
    β*a*b-β*(z-a-s*b)^2/(2*s) =
      -β*z^2/(2*s)-β*(a^2+s^2*b^2)/(2*s)+β*z*a/s+β*z*b := by
  field_simp
  ring

theorem unitCost (a b s : ℝ) (ha : a = 1) (hb : b = 1) :
    a+s^2*b = 1+s^2 := by rw [ha, hb, mul_one]

theorem publicScale (b t c m : ℝ) (hb' : b ≤ 1)
    (ht : 0 ≤ t) (hc : 0 < c) (hm : 0 < m) :
    b * min 1 (t/(16*c*m)) * (c*m) ≤ t/16 := by
  have h := mul_le_mul hb' (min_le_right 1 (t/(16*c*m)))
    (le_min zero_le_one (by positivity)) zero_le_one
  refine (mul_le_mul_of_nonneg_right h (by positivity : 0 ≤ c*m)).trans ?_
  field_simp
  exact le_rfl

theorem gaussianRatio (d n : ℝ) :
    ((d+n)^2-n^2)/2 = d^2/2+d*n := by ring

theorem gaussianTailRate (t m : ℝ) (hm : 0 < m) (h : m ≤ t/16) :
    t/64 ≤ (t/8-m)^2/(4*m) := by
  rw [le_div_iff₀ (by positivity : 0 < 4*m)]
  nlinarith [mul_nonneg (show 0 ≤ t-16*m by linarith)
                        (show 0 ≤ t-4*m by linarith)]

theorem pinDifference (g_b g g_bz g_z : ℝ) :
    (g_b-g)-(g_bz-g_z)=(g_z-g)-(g_bz-g_b) := by ring

theorem rawMinusPinned (pGB pG pB p pGBZ pGZ pBZ pZ : ℝ) :
    (pGB+p-pG-pB)-(pGBZ+pZ-pGZ-pBZ)
    = (pGZ+p-pG-pZ)-(pGBZ+pB-pGB-pBZ) := by ring

theorem posteriorRefinement (pY pYw pZ pQ : ℝ) :
    pY-pZ=(pYw-pQ)+(pY-pYw)+(pQ-pZ) := by ring

theorem changeOfLikelihood (pY pYw pZ pQ a b : ℝ)
    (h₁ : pYw-pQ ≤ a) (h₂ : pY-pYw ≤ b) (h₃ : pQ-pZ ≤ b) :
    pY-pZ ≤ a+2*b := by linarith

theorem noiseBill (d a b e t u : ℝ) (h : d = a+b+e)
    (ha : a ≤ u) (hb : b ≤ t/8) (he : e ≤ u) :
    d ≤ t/8+2*u := by linarith

theorem pinLower (a b c d t u : ℝ) (h : a-b=c-d) (ha : t ≤ a)
    (hc : c ≤ t/8+2*u) (hd : -u ≤ d) : 7*t/8-3*u ≤ b := by linarith

theorem rearrangeStep (u v a b : ℝ) (hu : v ≤ u) (ha : b ≤ a) :
    u*b+v*a ≤ u*a+v*b := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr ha)]

theorem gaussianPulse (a b z t : ℝ) :
    t^2*a*b-(z-t*(a+b))^2/2 =
      -z^2/2-t^2*(a^2+b^2)/2+t*z*a+t*z*b := by ring

theorem separateChain (l r x y u : ℝ) (hy : 0 < y) (hu : 0 < u) :
    l*r*x/(y*u) = (l/y)*(r*x/u) := by field_simp

theorem posteriorOutside (p q r : ℝ) (hq : 0 < q) (hr : 0 < r) :
    p*r/(q*r) = p/q := by field_simp

theorem chainDifference (a b c d : ℝ) : (a-b)-(c-d)=(a-c)+(d-b) := by ring

theorem pulseLower (a b c d e t u : ℝ) (h : a-b=c+d)
    (hb : 7*t/8-3*u ≤ b) (hc : -u ≤ c) (hd : -u ≤ d) (he : -u ≤ e)
    (ht : 48*u ≤ t) : 3*t/4 ≤ a+e := by linarith

theorem twoAxis (a e : ℝ) (h : a^2 = 1-e) :
    a^2+e=1 ∧ 1-a^2=e := by constructor <;> linarith

theorem decoderMiss (p a : ℝ) (ha : a < 1) (h : p ≤ a) :
    p ≤ a/(1-a)*(1-p) := by
  rw [div_mul_eq_mul_div, le_div_iff₀ (by linarith : 0 < 1-a)]
  nlinarith

-- NPU26–35
theorem cutWeight (d : ℝ) : d-d^2 ≤ min 1 d := by
  exact le_min (by nlinarith [sq_nonneg (d-1/2)]) (by nlinarith)

theorem cutTotal (C M W : ℝ) (hM : 0 ≤ M) (hW : 0 < W) (h : 4*M*C ≤ W^2) :
    M ≤ 2*M*(1-2*M*C/W^2) := by
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right h hM]

theorem cutDominated (a b d M : ℝ) (ha : 0 ≤ a) (hb : a ≤ b) (hD : b ≤ 2*M*d)
    (hM : 0 < M) : 0 ≤ a/M ∧ a/M ≤ 2*d := by
  constructor
  · exact div_nonneg ha hM.le
  · rw [div_le_iff₀ hM]
    linarith

theorem rowSupport (S : Finset ι) (q r : ι → ℝ) (b p n : ℝ) (hp : 0 < p)
    (h : ∀ i ∈ S, p*b*q i ≤ r i) (hf : ∑ i ∈ S, r i ≤ n*p) :
    b*(∑ i ∈ S, q i) ≤ n := by
  apply le_of_mul_le_mul_left _ hp
  rw [← mul_assoc, mul_sum, mul_comm _ n]
  exact (sum_le_sum h).trans hf

theorem finiteCompression (S : Finset ι) (T : Finset κ)
    (a : ι → κ → ℝ) (d : ι → κ → ℝ) (w : ι → ℝ) (v : κ → ℝ) (b : ℝ)
    (hw : ∀ i ∈ S, 0 ≤ w i)
    (ha : ∀ i ∈ S, (∑ j ∈ T, (a i j)^2) ≤ 1)
    (hc : ∀ j ∈ T, (∑ i ∈ S, w i*(d i j)^2) ≤ b) :
    (∑ i ∈ S, w i*(∑ j ∈ T, a i j*(d i j*v j))^2)
          ≤ b*(∑ j ∈ T, (v j)^2) := by
  calc
    _ ≤ ∑ i ∈ S, w i * ∑ j ∈ T, (d i j*v j)^2 := by
      refine sum_le_sum fun i hi => mul_le_mul_of_nonneg_left ?_ (hw i hi)
      have k := wallCS T (a i) (fun j => d i j * v j)
      exact k.trans (mul_le_of_le_one_left (sum_nonneg fun _ _ => sq_nonneg _) (ha i hi))
    _ = ∑ j ∈ T, (∑ i ∈ S, w i*(d i j)^2) * (v j)^2 := by
      simp only [mul_sum, mul_pow, sum_mul, mul_assoc]
      rw [sum_comm]
    _ ≤ _ := by
      rw [mul_sum]
      exact sum_le_sum fun j hj => mul_le_mul_of_nonneg_right (hc j hj) (sq_nonneg _)

theorem finiteHead (S : Finset ι) (s : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ S, s i ≤ a) : (∑ i ∈ S, s i) ≤ S.card*a := by
  simpa using (sum_le_sum h : ∑ i ∈ S, s i ≤ ∑ _i ∈ S, a)

theorem rankTriangle (s a b x y : ℝ) (hs : 0 ≤ s) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : s ≤ a+b) (hx : a^2 ≤ x) (hy : b^2 ≤ y) :
    s^2 ≤ (Real.sqrt x + Real.sqrt y)^2 := by
  have h₁ : a ≤ Real.sqrt x := by simpa [Real.sqrt_sq ha] using Real.sqrt_le_sqrt hx
  have h₂ : b ≤ Real.sqrt y := by simpa [Real.sqrt_sq hb] using Real.sqrt_le_sqrt hy
  exact pow_le_pow_left₀ hs (h.trans (add_le_add h₁ h₂)) _

theorem minSquare (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    min (a^2) (b^2) ≤ a*b := by
  rcases le_total a b with h|h
  · exact (min_le_left _ _).trans (by nlinarith)
  · exact (min_le_right _ _).trans (by nlinarith)

theorem clippedOverlap (a t q : ℝ) (ha : 0 ≤ t) (h : t ≤ a) (hq : 0 ≤ q) :
    min (a^2) (q^2) ≤ a^2-t^2+t*q := by
  have hm : min (a^2) (q^2) ≤ a^2-t^2+min (t^2) (q^2) := by
    rw [add_min]
    exact le_min ((min_le_left _ _).trans (by linarith))
                 ((min_le_right _ _).trans (by nlinarith))
  exact hm.trans (add_le_add_right (minSquare _ _ ha hq) _)

theorem finiteOverlap (S : Finset ι) (a t q : ι → ℝ)
    (ha : ∀ i ∈ S, 0 ≤ t i) (h : ∀ i ∈ S, t i ≤ a i) (hq : ∀ i ∈ S, 0 ≤ q i) :
    (∑ i ∈ S, min ((a i)^2) ((q i)^2)) ≤
       (∑ i ∈ S, (a i)^2) - (∑ i ∈ S, (t i)^2) + ∑ i ∈ S, t i*q i := by
  rw [← sum_sub_distrib, ← sum_add_distrib]
  exact sum_le_sum fun i hi => clippedOverlap _ _ _ (ha i hi) (h i hi) (hq i hi)

theorem clipSpectral (a b c d e r : ℝ) (hb : 0 ≤ b) (h : a ≤ c+b*d)
    (hd : 0 ≤ d) (he : d^2 ≤ e*r) :
    a ≤ c+b*Real.sqrt (e*r) := by
  have h₁ : d ≤ Real.sqrt (e*r) := by simpa [Real.sqrt_sq hd] using Real.sqrt_le_sqrt he
  linarith [mul_le_mul_of_nonneg_left h₁ hb]

-- NPU37–43
theorem overlapConcave (a b c s : ℝ) (hs : 0 ≤ s) (ht : s ≤ 1) :
    s*min a b + (1-s)*min a c ≤ min a (s*b+(1-s)*c) := by
  have h : 0 ≤ 1-s := by linarith
  refine le_min ?_ ?_
  · linarith [mul_le_mul_of_nonneg_left (min_le_left a b) hs,
              mul_le_mul_of_nonneg_left (min_le_left a c) h]
  · exact add_le_add (mul_le_mul_of_nonneg_left (min_le_right a b) hs)
                    (mul_le_mul_of_nonneg_left (min_le_right a c) h)

theorem bottomQuantile (f h b : ℝ) (hf : 0 ≤ f) (hf' : f ≤ 1) :
    f*b-max (b-h) 0 ≤ f*h := by
  rcases le_total b h with c|c
  · linarith [le_max_right (b-h) 0, mul_le_mul_of_nonneg_left c hf]
  · linarith [le_max_left (b-h) 0, mul_le_mul_of_nonneg_right hf' (sub_nonneg.mpr c)]

theorem bottomFinite (S : Finset ι) (f h ν : ι → ℝ) (b M : ℝ)
    (hν : ∀ i ∈ S, 0 ≤ ν i)
    (hf : ∀ i ∈ S, 0 ≤ f i) (hf' : ∀ i ∈ S, f i ≤ 1)
    (hs : ∑ i ∈ S, ν i*f i = M) :
    M*b - ∑ i ∈ S, ν i*max (b-h i) 0 ≤ ∑ i ∈ S, ν i*(f i*h i) := by
  rw [← hs, sum_mul, ← sum_sub_distrib]
  refine sum_le_sum fun i hi => ?_
  rw [mul_assoc, ← mul_sub]
  exact mul_le_mul_of_nonneg_left (bottomQuantile _ _ _ (hf i hi) (hf' i hi)) (hν i hi)

theorem bottomOn (h b : ℝ) (hh : h ≤ b) :
    b - max (b-h) 0 = h := by rw [max_eq_left (sub_nonneg.mpr hh)]; ring

theorem bottomOff (h b : ℝ) (hh : b ≤ h) :
    0*b-max (b-h) 0 = (0:ℝ) := by rw [max_eq_right (sub_nonpos.mpr hh)]; ring

theorem thresholdCost (a r t : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 1) :
    a*r ≤ a*t+max (r-t) 0 := by
  linarith [bottomQuantile a t r ha ha']

theorem thresholdOn (r t : ℝ) (h : t ≤ r) :
    t+max (r-t) 0 = r := by rw [max_eq_left (sub_nonneg.mpr h)]; ring

theorem wallPerturbation (a d : ℝ) :
    (a+d)^2 - a^2 = 2*a*d+d^2 := by ring

theorem weightedError (a b f : ℝ) (ha : 0 ≤ a) (hf : 0 ≤ f) :
    f*|b^2-a^2| ≤ 2*(f*a)*|b-a|+f*(b-a)^2 := by
  have k : |b^2-a^2| ≤ 2*a*|b-a|+(b-a)^2 := by
    have h : b^2-a^2=2*a*(b-a)+(b-a)^2 := by ring
    rw [h]
    refine (abs_add_le _ _).trans ?_
    rw [abs_mul, abs_of_nonneg (show 0 ≤ 2*a by positivity),
        abs_of_nonneg (sq_nonneg (b-a))]
  linarith [mul_le_mul_of_nonneg_left k hf]

theorem perturbRatio (x M d : ℝ) (h : |x-M| ≤ d) (hg : d ≤ M/2) :
    M/2 ≤ x ∧ x ≤ 3*M/2 := by
  have k := abs_le.mp h
  constructor <;> linarith

theorem emptySymbol (a b m v : ℝ) (hm : 1 ≤ m) (h : v ≤ 1-a) :
    v+(b-v)/m ≤ 1-a+(b-1+a)/m := by
  have hp : 0 < m := by linarith
  field_simp
  nlinarith [mul_nonneg (sub_nonneg.mpr hm) (sub_nonneg.mpr h)]

theorem affineIncidence (p n : ℝ) (hp : 0 < p) (hn : 1 < n) :
    1/n+(n-1)*((n/p-1)/(n*(n-1)))=1/p := by
  have h : 0 < n := by linarith
  have hu : 0 < n-1 := by linarith
  field_simp
  ring

theorem affineSpectrum (n x : ℝ) (hn : 1 < n) :
    x+(n-1)*((1-x)/(n-1))=1 := by
  have hu : 0 < n-1 := by linarith
  field_simp
  ring

-- NPU44–59
theorem candidateAverage (S : Finset ι) (q : ι → ℝ)
    (hq : ∀ i ∈ S, 0 ≤ q i) (i : ι) (hi : i ∈ S) :
    q i ≤ ∑ j ∈ S, q j := single_le_sum hq hi

theorem candidateRegret (a b c t : ℝ) (h : 3*t/4 ≤ a-b) (hc : c-b ≤ t/8) :
    5*t/8 ≤ a-c := by linarith

theorem holderSplit (w d e t : ℝ) (h : w ≤ d+e) (h₁ : d ≤ t) (h₂ : e ≤ t) :
    w ≤ 2*t := by linarith

theorem divergenceThreshold (u a b t : ℝ) (h : u ≤ a*t/6) (ha : 0 < a)
    (hb : a*t/2-u ≤ a*b) : t/3 ≤ b := by
  apply le_of_mul_le_mul_left _ ha
  linarith

theorem posteriorTilt (x f s : ℝ) (hs : 0 < s) :
    -(x-s*f)^2/(2*s) = -x^2/(2*s)+x*f-s*f^2/2 := by
  field_simp
  ring

theorem heatLogIdentity (α a b : ℝ) :
    ((α*a+(1-α)*b)^2-α*a^2-(1-α)*b^2)/2 =
       -α*(1-α)*(a-b)^2/2 := by ring

theorem heatNormalization (α v : ℝ) (h : α ≠ 1) :
    (-α*(1-α)*v/2)/(α-1) = α*v/2 := by
  have hu : α-1 ≠ 0 := sub_ne_zero.mpr h
  field_simp
  ring

theorem responseQuotient (a b c d : ℝ) (hc : 0 < c) :
    (d*c-a*b)/c^2=d/c-(a/c)*(b/c) := by
  field_simp

theorem centeredCovariance (S : Finset ι) (p u v : ι → ℝ)
    (hp : ∑ i ∈ S, p i = 1) (a b : ℝ)
    (ha : ∑ i ∈ S, p i*u i = a) (hb : ∑ i ∈ S, p i*v i = b) :
    (∑ i ∈ S, p i*((u i-a)*(v i-b))) = (∑ i ∈ S, p i*(u i*v i))-a*b := by
  have h (i : ι) : p i*((u i-a)*(v i-b)) =
      p i*(u i*v i) - p i*u i*b - p i*v i*a + p i*(a*b) := by ring
  simp_rw [h, sum_add_distrib, sum_sub_distrib]
  have h₁ : (∑ i ∈ S, p i*u i*b)=a*b := by rw [← sum_mul, ha]
  have h₂ : (∑ i ∈ S, p i*v i*a)=b*a := by rw [← sum_mul, hb]
  rw [h₁, h₂, ← sum_mul, hp]
  ring

theorem gaussianCoupling (α x a b : ℝ) :
    α*(x-a)^2+(1-α)*(x-b)^2 =
      (x-(α*a+(1-α)*b))^2+α*(1-α)*(a-b)^2 := by ring

theorem couplingTail (d t a z : ℝ) (ht : 0 ≤ t) (ha : a ≤ 1)
    (hd : t/3 ≤ d) (h : d ≤ a*t/6+z) : t/6 ≤ z := by
  nlinarith [mul_le_mul_of_nonneg_right ha ht]

theorem scoreVector (S : Finset ι) (T : Finset κ) (w : ι → ℝ) (f : ι → κ → ℝ)
    (hw : ∀ i, 0 ≤ w i) (hs : ∑ i ∈ S, w i = 1) :
    (∑ j ∈ T, (∑ i ∈ S, w i*f i j)^2) ≤ ∑ i ∈ S, w i*(∑ j ∈ T, (f i j)^2) := by
  simp only [mul_sum]
  rw [sum_comm (s := S)]
  exact sum_le_sum fun j _ => squareMean S w (fun i => f i j) hw hs

theorem boundTruncated (S : Finset ι) (m t : ι → ℝ)
    (hm : ∀ i ∈ S, 0 ≤ m i) (b : ℝ) (ht : ∀ i ∈ S, b ≤ t i) :
    b * (∑ i ∈ S, m i) ≤ ∑ i ∈ S, m i * t i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => by rw [mul_comm]; exact mul_le_mul_of_nonneg_left (ht i hi) (hm i hi)

theorem weightedMarkov (p a e : ℝ) (ha : 0 < a) (h : p*a ≤ e) :
    p ≤ e/a := (le_div_iff₀ ha).mpr h

theorem mixtureFailure (p x e c : ℝ) (h : p ≤ x+e) (hx : x ≤ c) : p ≤ c+e := by
  linarith

theorem noisyMean (u v s : ℝ) (hu : |u| ≤ 1) (hv : |v| ≤ 1) (hs : 0 ≤ s)
    (hs' : s ≤ 1) : |u+s*v| ≤ 2 := by
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_of_nonneg hs]
  nlinarith

-- NPU60–66
theorem physicalGap (b : ℝ) : 3*b/4-b/4=b/2 := by ring

theorem refineVariance (β s : ℝ) (h : 0 < β) :
    s/β+(1-s)/β=1/β := by field_simp; ring

theorem updateField (β z t x : ℝ) :
    β*z*x+t*x=(β*z+t)*x := by ring

theorem twoStages (a b c p q r s : ℝ) (h : a-b=p-q) (k : b-c=r-s) :
    a-c=p-q+r-s := by linarith

theorem positiveMoment (u t c : ℝ) (h : u ≤ t/32) (hc : 0 ≤ c) :
    c*(u-t/16) ≤ -c*t/32 := by
  linarith [mul_le_mul_of_nonneg_left h hc]

theorem coarseLower (a b c p q x y t u : ℝ) (ht : 48*u ≤ t)
    (ha : 7*t/8-3*u ≤ a) (h : a-b=p-q+x-y)
    (hp : p ≤ t/16+2*u) (hx : x ≤ t/16+2*u)
    (hq : -u ≤ q) (hy : -u ≤ y) (hc : b-3*u ≤ c) : t/2 ≤ c := by
  linarith

-- NPU67–71，物理标尺
theorem flatConvolution (a b : ℝ) :
    (1-a)*(1-b)+(1-a)*b+a*(1-b)=1-a*b := by ring

theorem flatEqual (a b n : ℝ) (hn : 0 < n) :
    ((1-a+n*a)*(1-b+n*b)+(n-1)*(1-a)*(1-b))/n=1-a*b+n*a*b := by
  field_simp
  ring

theorem flatUnequal (a b n : ℝ) (hn : 0 < n) :
    ((1-a+n*a)*(1-b)+(1-a)*(1-b+n*b)+(n-2)*(1-a)*(1-b))/n=1-a*b := by
  field_simp
  ring

theorem flatKernelUpper (n d : ℝ) (hn : 1 ≤ n) (hd : d ≤ 1) : 1-d+n*d ≤ n := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hn) (sub_nonneg.mpr hd)]

theorem matchedFloor (n a b d : ℝ) (hn : 1 ≤ n) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (ha' : a ≤ 1) (hb' : b ≤ 1) (hd : 0 < d) (hd' : d ≤ n) :
    n*a*b ≤ (1-a+n*a)*(1-b+n*b)/d := by
  have hnp : 0 ≤ n := by linarith
  rw [le_div_iff₀ hd]
  have h₁ := mul_le_mul_of_nonneg_left hd' (by positivity : 0 ≤ n*a*b)
  have h₂ := mul_le_mul (show n*a ≤ 1-a+n*a by linarith)
                        (show n*b ≤ 1-b+n*b by linarith)
                        (by positivity) (by nlinarith)
  linarith

theorem groupDensity (S : Finset ι) (p : ι → ℝ)
    (hp : ∀ i ∈ S, 0 ≤ p i) (hs : ∑ i ∈ S, p i = S.card)
    (i : ι) (hi : i ∈ S) : p i ≤ S.card := (single_le_sum hp hi).trans hs.le

theorem dihedralOrder (n : ℕ) (hn : 3 ≤ n) :
    2*(2*(2*n-3)) = 8*n-12 := by omega

theorem spectralObstruction (b e r : ℝ) (h : 1 ≤ b) (hc : b ≤ e+r) :
    1-r ≤ e := by linarith

theorem positivePair (p q a b : ℝ) :
    (p*a+q*b)*(p*a^3+q*b^3)-(p*a^2+q*b^2)^2=p*q*a*b*(a-b)^2 := by ring

theorem fluxRatio : (1:ℝ)/3^3/(1/2^3)^2=64/27 := by norm_num

theorem freePair (a b : ℝ) :
    (a+b)^2-4*a*b=(a-b)^2 := by ring

theorem timeCurvature (a b v w : ℝ) :
    (a+b)*(a*v^2+b*w^2)-(a*v+b*w)^2=a*b*(v-w)^2 := by ring

-- NPU72–90. The analytic differentiations are in the text.
theorem entropyCorners (a b c d : ℝ) :
    (a-c)-(b-d)=a-b-c+d := by ring

theorem entropyChain (a b l h : ℝ) (hh : 0 < h) :
    (l+1)*(-b/2)+((l+1)*b+a^2/h)/2=a^2/(2*h) := by
  field_simp
  ring

theorem mixedHeatSquare (a da h dh : ℝ) (hh : 0 < h) :
    da^2/h-2*a*da*dh/h^2+a^2*dh^2/h^3=h*((da*h-a*dh)/h^2)^2 := by
  field_simp
  ring

theorem centeredResponse (a b c d : ℝ) (hd : 0 < d) :
    (a*d-b*c)^2/d^3=d*(a/d-b/d*(c/d))^2 := by
  field_simp

theorem heatWeights (S : Finset ι) (T : Finset κ) (a : ι → ℝ) (b : κ → ℝ)
    (ha : ∑ i ∈ S, a i = 1) (hb : ∑ j ∈ T, b j = 1) :
    (∑ i ∈ S, ∑ j ∈ T, a i*b j)=1 := by
  simp_rw [← mul_sum, hb, mul_one]
  exact ha

theorem pulseCoupling (a s x : ℝ) :
    a*x-s*a*(2+2*x)/2=(1-s)*a*x-s*a := by ring

theorem pulseOrder (s a : ℝ) (hs : s ≤ 1) (ha : 0 ≤ a) :
    0 ≤ (1-s)*a := mul_nonneg (sub_nonneg.mpr hs) ha

theorem thresholdRows (d t p : ℝ) (ht : 0 ≤ t) (hp : p ≤ 1)
    (hd : t*p ≤ d) : t*p ≤ min t d :=
  le_min (by nlinarith) hd

theorem clippedGoodRows (S : Finset ι) (w p u : ι → ℝ) (t : ℝ) (ht : 0 ≤ t)
    (hw : ∀ i ∈ S, 0 ≤ w i) (hp : ∀ i ∈ S, p i ≤ 1)
    (h : ∀ i ∈ S, t * p i ≤ u i) :
    t * (∑ i ∈ S, w i*p i) ≤ ∑ i ∈ S, w i*min t (u i) := by
  rw [mul_sum]
  refine sum_le_sum fun i hi => ?_
  rw [mul_left_comm]
  exact mul_le_mul_of_nonneg_left (thresholdRows _ _ _ ht (hp i hi) (h i hi)) (hw i hi)

theorem conditionalAccuracy (t p a : ℝ) (ht : 8 ≤ t)
    (h : p ≤ 1/6) (ha : 3*t/4*(1-p)-1 ≤ a) : t/2 ≤ a := by nlinarith

theorem compactSource (d y h : ℝ) :
    d*h-(y-d-h)^2/2 = y*h-h^2/2-(y-d)^2/2 := by ring

theorem driveCost (a b c : ℝ) : a-c=(a-b)+(b-c) := by ring

theorem driveInformation (a b c d : ℝ) :
    (a-c)-(b-d)=(a-b)-(c-d) := by ring

theorem driveSuccess (t p a : ℝ) (ht : 16 ≤ t)
    (h : p ≤ 1/10) (ha : 5*t/8*(1-p)-1 ≤ a) : t/2 ≤ a := by nlinarith

theorem mixtureRadius (S : Finset ι) (w p l : ι → ℝ) (a b : ℝ) :
    (∑ i ∈ S, w i*(p i*(l i-a))) =
     (∑ i ∈ S, w i*(p i*(l i-b))) + (∑ i ∈ S, w i*p i)*(b-a) := by
  rw [sum_mul, ← sum_add_distrib]
  exact sum_congr rfl fun _ _ => by ring

theorem driveDerivative (a b c : ℝ) (h : a+b-c ≤ 0) : a+b ≤ c := by linarith

theorem radiusDual (S : Finset ι) (w f : ι → ℝ) (t : ℝ)
    (hw : ∀ i ∈ S, 0 ≤ w i) (hs : ∑ i ∈ S, w i = 1)
    (hf : ∀ i ∈ S, f i ≤ t) : (∑ i ∈ S, w i*f i) ≤ t := by
  have h := sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hf i hi) (hw i hi)
  simpa only [← sum_mul, hs, one_mul] using h

theorem maximumWitness (m a c t : ℝ) (h : t ≤ m) (hm : m ≤ a)
    (ha : a ≤ c) : t ≤ c := h.trans (hm.trans ha)

-- NPU91–102. Gauge energy estimates after the geometric decompositions.
theorem hardSourceProbability (t u p i : ℝ) (ht : 16 ≤ t) (hu : 16*u ≤ t)
    (h : p ≤ 1/16) (hi : (t-2*u)*(1-p)-1 ≤ i) : 3*t/4 ≤ i := by
  nlinarith [mul_nonneg (show 0 ≤ t-2*u by linarith) (show 0 ≤ 1/16-p by linarith)]

theorem pathOfThree (a b c : ℝ) : (a+b+c)^2 ≤ 3*(a^2+b^2+c^2) := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (b-c), sq_nonneg (c-a)]

theorem pathOfFour (a b c d : ℝ) : (a+b+c+d)^2 ≤ 4*(a^2+b^2+c^2+d^2) := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (c-d), sq_nonneg (a+b-c-d)]

theorem gaugeEdgeCount (q a b : ℝ) (hl : 2*q ≤ a) (hu : a ≤ 3*b)
    (hm : b ≤ 6*q) : 2*q ≤ a ∧ a ≤ 18*q := ⟨hl, by linarith⟩

theorem averageLayer (S : Finset ι) (e : ι → ℝ) (x : ι)
    (hx : ∀ i ∈ S, e x ≤ e i) : (S.card : ℝ)*e x ≤ ∑ i ∈ S, e i := by
  simpa only [sum_const, nsmul_eq_mul] using
    (sum_le_sum hx : (∑ _i ∈ S, e x) ≤ ∑ i ∈ S, e i)

theorem verticalHorizontal (a b n m p r q : ℝ)
    (h : n*p ≤ q) (ha : a ≤ 2*n^2*r+2*m^2*n*p) (hb : b ≤ n^2*r) :
    a+b ≤ 3*n^2*r+2*m^2*q := by
  nlinarith [mul_le_mul_of_nonneg_left h (sq_nonneg m)]

theorem haarAxis (r c : ℝ) : 1+r^2-2*r*c=(1-r)^2+2*r*(1-c) := by ring

theorem haarMiddle (r c : ℝ) (hr : 1/2 ≤ r) (hc : c ≤ 1) :
    1-c ≤ 1+r^2-2*r*c := by
  nlinarith [sq_nonneg (1-r), mul_nonneg (show 0 ≤ 2*r-1 by linarith)
     (sub_nonneg.mpr hc)]

theorem haarIntegrand (r c : ℝ) (hr : 1/2 ≤ r) (hl : -1 ≤ c) (hu : c < 1) :
    (1-c^2)/(1+r^2-2*r*c) ≤ 1+c := by
  have h := haarMiddle r c hr hu.le
  rw [div_le_iff₀ (by linarith : 0 < 1+r^2-2*r*c)]
  nlinarith [mul_le_mul_of_nonneg_left h (show 0 ≤ 1+c by linarith)]

theorem normalizePair (s d b : ℝ) (hs : 0 < s) (hb : 0 ≤ b)
    (h : s*b ≤ 2*d) : b^2 ≤ 4*d^2/s^2 := by
  rw [le_div_iff₀ (by positivity : 0 < s^2)]
  have hd : 0 ≤ 2*d := (mul_nonneg hs.le hb).trans h
  nlinarith [mul_self_le_mul_self (mul_nonneg hs.le hb) h]

theorem patchProduct (a u v : ℝ) (ha : a ≤ 2*(u+v)) (u0 : 0 ≤ a) :
    a^2 ≤ 8*(u^2+v^2) := by
  nlinarith [mul_self_le_mul_self u0 ha, sq_nonneg (u-v)]

theorem treeScale (s k : ℝ) (hs : 0 < s) (hl : s ≤ k) (hu : k ≤ 2*s) :
    1/k^2+k^2/s^4 ≤ 5/s^2 := by
  have hk : 0 < k := by linarith
  have h₁ : 1/k^2 ≤ 1/s^2 :=
    one_div_le_one_div_of_le (by positivity) (by nlinarith)
  have h₂ : k^2/s^4 ≤ 4/s^2 := by
    field_simp
    nlinarith
  exact (add_le_add h₁ h₂).trans_eq (by ring)

theorem tailSplit (u v d : ℝ) (h : d < u+v) : d/2 < u ∨ d/2 < v := by
  by_cases hh : d/2 < u
  · exact .inl hh
  · exact .inr (by linarith)

theorem transferEvent (r p a t : ℝ) (h : r^2 ≤ a*p) (ha : 0 ≤ a)
    (hp : p ≤ t) : r^2 ≤ a*t := h.trans (mul_le_mul_of_nonneg_left hp ha)

theorem dyadicSmallBall (n : ℕ) :
    (2:ℝ)^(2*n)*(1/16)^n=(1/4:ℝ)^n := by
  rw [pow_mul, ← mul_pow]
  norm_num

theorem sourceWitness (p q r a : ℝ) (h : 1/4+p+q+r < 1) (ha : 1 ≤ 1/4+p+q+r+a) :
    0 < a := by linarith

-- NPU103–107. Keep covariance order separate from entrywise control.
theorem layerRemainder (b n : ℝ) (hb : 0 < b) (hn : n^2 ≤ 4*b) :
    n^2/b^3 ≤ 4/b^2 := by
  field_simp
  linarith

theorem shellWeight (a j : ℝ) (hj : 0 ≤ j) (ha : a ≤ (1+j)^2) :
    a/(1+j)^2 ≤ 1 := by
  rw [div_le_iff₀ (by positivity : 0 < (1+j)^2)]
  simpa using ha

theorem quadraticRow (S : Finset ι) (w x : ι → ℝ) (a r : ℝ)
    (hw : ∀ i ∈ S, 0 ≤ w i) (hs : ∑ i ∈ S, w i ≤ r) :
    2*(∑ i ∈ S, w i*(a*x i)) ≤ r*a^2 + ∑ i ∈ S, w i*(x i)^2 := by
  have h := mul_le_mul_of_nonneg_right hs (sq_nonneg a)
  refine le_trans ?_ (add_le_add_left h _)
  rw [mul_sum, sum_mul, ← sum_add_distrib]
  refine sum_le_sum fun i hi => ?_
  nlinarith [mul_nonneg (hw i hi) (sq_nonneg (a-x i))]

theorem covarianceRows (S : Finset ι) (w : ι → ι → ℝ) (x : ι → ℝ) (r : ℝ)
    (hw : ∀ i ∈ S, ∀ j ∈ S, 0 ≤ w i j)
    (hr : ∀ i ∈ S, ∑ j ∈ S, w i j ≤ r)
    (hc : ∀ j ∈ S, ∑ i ∈ S, w i j ≤ r) :
    (∑ i ∈ S, ∑ j ∈ S, w i j*(x i*x j)) ≤ r*(∑ i ∈ S, (x i)^2) := by
  have h₁ := sum_le_sum fun i hi => quadraticRow S (w i) x (x i) r (hw i hi) (hr i hi)
  have h₂ : (∑ i ∈ S, ∑ j ∈ S, w i j*(x j)^2) ≤ r*(∑ i ∈ S, (x i)^2) := by
    rw [sum_comm, mul_sum]
    refine sum_le_sum fun j hj => ?_
    rw [← sum_mul]
    exact mul_le_mul_of_nonneg_right (hc j hj) (sq_nonneg _)
  rw [← mul_sum, sum_add_distrib, ← mul_sum] at h₁
  linarith

theorem eigenvalueScale (b k d c u : ℝ) (hb : 0 < b) (hk : 0 < k)
    (hc : 0 ≤ c) (hu : u ≤ d*k/b) (h : 4*c*d ≤ 1) : 2*c*b*u/k ≤ 1/2 := by
  have hi := mul_le_mul_of_nonneg_left hu (by positivity : 0 ≤ 2*c*b)
  field_simp at hi ⊢
  nlinarith [mul_le_mul_of_nonneg_right h hk.le]

theorem mgfTrace (S : Finset ι) (v l : ι → ℝ) (c t : ℝ) (hc : 0 ≤ c)
    (h : ∀ i ∈ S, l i ≤ c*v i) (ht : ∑ i ∈ S, v i ≤ t) : ∑ i ∈ S, l i ≤ c*t := by
  have hh := sum_le_sum h
  rw [← mul_sum] at hh
  exact hh.trans (mul_le_mul_of_nonneg_left ht hc)

theorem tailScale (b d l x c : ℝ) (hb : 0 < b) (hx : 0 < x) (hc : 0 < c)
    (h : x = c*(1+d*l/b)) : d*l/(b*x) ≤ 1/c := by
  field_simp
  have h₁ : b*x = c*(b+d*l) := by rw [h]; field_simp
  nlinarith

theorem combinedEvent (a b p : ℝ) (h : p^2 ≤ a+b) (ha : a ≤ 1/32)
    (hb : b ≤ 1/32) : p ≤ 1/4 := by nlinarith

-- NPU108–116. Threshold decoding and one common accepted event.
theorem competitorProbability (a q t m : ℝ) (ht : 0 < t) (hq : 0 < q)
    (ha : t*q*a ≤ m) (hm : m ≤ q) : a ≤ 1/t := by
  apply (le_div_iff₀ ht).mpr
  apply le_of_mul_le_mul_left _ hq
  linarith

theorem acceptedMass (S : Finset ι) (w e : ι → ℝ) (p : ℝ) (hp : 0 < p)
    (hw : ∀ i ∈ S, 0 ≤ w i) (ht : ∑ i ∈ S, w i ≤ 1)
    (he : ∀ i ∈ S, e i ≤ p/4) : (∑ i ∈ S, w i*e i)/p ≤ 1/4 := by
  have h := sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (he i hi) (hw i hi)
  rw [← sum_mul] at h
  rw [div_le_iff₀ hp]
  nlinarith

theorem cutLikelihood (a b c d : ℝ) : (a-c)-(b-c)+d=a-b+d := by ring

theorem codeMargin (a b c t : ℝ) (ha : 3*t/4 ≤ a) (hb : b ≤ t/3)
    (hc : -t/12 ≤ c) : t/3 ≤ a-b+c := by linarith

theorem eventSplit (x y a : ℝ) (h : a < x+y) (hx : x ≤ a/2) : a/2 < y := by
  linarith

theorem retainedChannel (i p b a t : ℝ) (ht : 24 ≤ t) (ha : 0 ≤ a)
    (hp : a/2 ≤ p) (hb : b ≤ 1/8) (hi : p*((1-b)*t/3-1) ≤ i) :
    a*t/8 ≤ i := by
  have h₁ : t/4 ≤ (1-b)*t/3-1 := by nlinarith
  have h₂ := mul_le_mul hp h₁ (by linarith) (by linarith)
  linarith

theorem codeRate (r e a : ℝ) (hr : r ≤ a) (he : e ≤ a) :
    2*(r+e) ≤ 4*a := by linarith

theorem acceptedError (p b e : ℝ) (hb : p ≤ e/8) (he : b ≤ e/8) (h : 0 ≤ e) :
    (8/3)*(p+b) ≤ e := by linarith

theorem coverContradiction (x y a : ℝ) (ha : a < 1/16)
    (hx : 1-4*a-x ≤ 1/4) (hy : 1-4*a-y ≤ 1/4) (hxy : x+y ≤ 1) :
    False := by linarith

theorem binaryRadius (x y d : ℝ) (hl : 2*(x-y)^2 ≤ d) (hu : d ≤ 1/8) :
    x-y ≤ 1/4 := by nlinarith

theorem twoRates (s t a z : ℝ) (h : s+t+a ≤ z) : t ≤ z-s-a := by linarith

theorem codingProduct (x y a b u v t : ℝ)
    (h₁ : a ≤ x+2*u) (h₂ : b ≤ y+2*u)
    (h : t < (a+4*v)+(b+4*v)+(u+v)) : t-9*v-5*u < x+y := by linarith

#print axioms priorWeight
#print axioms crossTrial
#print axioms crossMeasure
#print axioms spatialExponent
#print axioms outerHS
#print axioms wallWeight
#print axioms wallCS
#print axioms bayes
#print axioms likelihoodProduct
#print axioms tripleLog
#print axioms absorbTwo
#print axioms fourBelow
#print axioms squareMean
#print axioms fourthMean
#print axioms faceGap
#print axioms gaussianPin
#print axioms unitCost
#print axioms publicScale
#print axioms gaussianRatio
#print axioms gaussianTailRate
#print axioms pinDifference
#print axioms rawMinusPinned
#print axioms posteriorRefinement
#print axioms changeOfLikelihood
#print axioms noiseBill
#print axioms pinLower
#print axioms rearrangeStep
#print axioms gaussianPulse
#print axioms separateChain
#print axioms posteriorOutside
#print axioms chainDifference
#print axioms pulseLower
#print axioms twoAxis
#print axioms decoderMiss
#print axioms cutWeight
#print axioms cutTotal
#print axioms cutDominated
#print axioms rowSupport
#print axioms finiteCompression
#print axioms finiteHead
#print axioms rankTriangle
#print axioms minSquare
#print axioms clippedOverlap
#print axioms finiteOverlap
#print axioms clipSpectral
#print axioms overlapConcave
#print axioms bottomQuantile
#print axioms bottomFinite
#print axioms bottomOn
#print axioms bottomOff
#print axioms thresholdCost
#print axioms thresholdOn
#print axioms wallPerturbation
#print axioms weightedError
#print axioms perturbRatio
#print axioms emptySymbol
#print axioms affineIncidence
#print axioms affineSpectrum
#print axioms candidateAverage
#print axioms candidateRegret
#print axioms holderSplit
#print axioms divergenceThreshold
#print axioms posteriorTilt
#print axioms heatLogIdentity
#print axioms heatNormalization
#print axioms responseQuotient
#print axioms centeredCovariance
#print axioms gaussianCoupling
#print axioms couplingTail
#print axioms scoreVector
#print axioms boundTruncated
#print axioms weightedMarkov
#print axioms mixtureFailure
#print axioms noisyMean
#print axioms physicalGap
#print axioms refineVariance
#print axioms updateField
#print axioms twoStages
#print axioms positiveMoment
#print axioms coarseLower
#print axioms flatConvolution
#print axioms flatEqual
#print axioms flatUnequal
#print axioms flatKernelUpper
#print axioms matchedFloor
#print axioms groupDensity
#print axioms dihedralOrder
#print axioms spectralObstruction
#print axioms positivePair
#print axioms fluxRatio
#print axioms freePair
#print axioms timeCurvature
#print axioms entropyCorners
#print axioms entropyChain
#print axioms mixedHeatSquare
#print axioms centeredResponse
#print axioms heatWeights
#print axioms pulseCoupling
#print axioms pulseOrder
#print axioms thresholdRows
#print axioms clippedGoodRows
#print axioms conditionalAccuracy
#print axioms compactSource
#print axioms driveCost
#print axioms driveInformation
#print axioms driveSuccess
#print axioms mixtureRadius
#print axioms driveDerivative
#print axioms radiusDual
#print axioms maximumWitness
#print axioms hardSourceProbability
#print axioms pathOfThree
#print axioms pathOfFour
#print axioms gaugeEdgeCount
#print axioms averageLayer
#print axioms verticalHorizontal
#print axioms haarAxis
#print axioms haarMiddle
#print axioms haarIntegrand
#print axioms normalizePair
#print axioms patchProduct
#print axioms treeScale
#print axioms tailSplit
#print axioms transferEvent
#print axioms dyadicSmallBall
#print axioms sourceWitness
#print axioms layerRemainder
#print axioms shellWeight
#print axioms quadraticRow
#print axioms covarianceRows
#print axioms eigenvalueScale
#print axioms mgfTrace
#print axioms tailScale
#print axioms combinedEvent
#print axioms competitorProbability
#print axioms acceptedMass
#print axioms cutLikelihood
#print axioms codeMargin
#print axioms eventSplit
#print axioms retainedChannel
#print axioms codeRate
#print axioms acceptedError
#print axioms coverContradiction
#print axioms binaryRadius
#print axioms twoRates
#print axioms codingProduct

end Pulse198
