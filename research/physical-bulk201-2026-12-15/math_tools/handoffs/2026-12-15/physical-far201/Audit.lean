import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- NFA. Finite sums and real scalar implications only. -/
noncomputable section
namespace Far201
open Finset
variable {ι κ : Type*}

-- NFA4–14. Two conditional rows with a common normalizer.
theorem crossOrder (a b c d : ℝ) (ha : a < b) (hc : c < d) :
    a < d ∨ c < b := by
  by_contra! h
  linarith

theorem twoCross (a b c d t : ℝ)
    (ha : t ≤ a) (hb : t ≤ b) (hc : c ≤ t/2) (hd : d ≤ t/2) :
    t ≤ a+b-c-d := by linarith

theorem upperBudget (u : ℝ) (hu : 0 ≤ u) :
    2*(u/4)+2*(u/8)-u ≤ -u/8 := by linarith

theorem productNormalizer (a b z w : ℝ) (hz : 0 < z) (hw : 0 < w) :
    (a/z)*(b/w)/2 = a*b/(2*z*w) := by field_simp

theorem swapDelta (a b x y : ℝ) :
    a*x+b*y-b*x-a*y = (a-b)*(x-y) := by ring

theorem columnCancel (a b c d z w : ℝ) (hz : 0 < z) (hw : 0 < w)
    (hc : 0 < c) (hd : 0 < d) :
    ((a/z)*(b/w))/((c/w)*(d/z))=a*b/(c*d) := by field_simp

theorem symmetricPosterior (p q r : ℝ) (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) :
    (r*p-r*q)/(r*p+r*q) = (p-q)/(p+q) := by
  rw [← mul_sub, ← mul_add]
  field_simp

theorem posteriorVariance (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    1-((p-q)/(p+q))^2 = 4*p*q/(p+q)^2 := by
  field_simp
  ring

theorem reciprocalOdds (x : ℝ) (hx : 0 < x) :
    4*x/(x+1)^2 ≤ 4/x := by
  field_simp
  nlinarith

theorem gateCost (h x : ℝ) (hh : 0 < h) (hx : 0 ≤ x) :
    h/(h+x)*x ≤ h := by
  field_simp
  linarith

theorem gateKept (h x : ℝ) (hh : 0 < h) (hx : 0 ≤ x) (hxs : x ≤ 4*h^2) :
    1-h/(h+x) ≤ 4*h := by
  field_simp
  nlinarith only [hxs, mul_nonneg hh.le hx]

theorem gateAverage (S : Finset ι) (p x : ι → ℝ) (h : ℝ)
    (hp : ∀ i, 0 ≤ p i) (hx : ∀ i, 0 ≤ x i)
    (hs : ∑ i ∈ S, p i = 1) (hh : 0 < h) :
    ∑ i ∈ S, p i*(h/(h+x i)*x i) ≤ h := by
  calc
    _ ≤ ∑ i ∈ S, p i*h := sum_le_sum fun i _ =>
      mul_le_mul_of_nonneg_left (gateCost h (x i) hh (hx i)) (hp i)
    _ = h := by rw [← sum_mul, hs, one_mul]

theorem gateRatio (u h t : ℝ) (hu : u ≤ h) (ht : 0 < t) :
    u/t ≤ h/t := div_le_div_of_nonneg_right hu ht.le

theorem redraw (p : ℝ) :
    p*(1-p)+(1-p)*p = (1-(p-(1-p))^2)/2 := by ring

-- NFA16–23. Projection losses.
theorem jensenSq (S : Finset ι) (p x : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hs : ∑ i ∈ S, p i = 1) :
    (∑ i ∈ S, p i*x i)^2 ≤ ∑ i ∈ S, p i*(x i)^2 := by
  have z := sum_mul_sq_le_sq_mul_sq S (fun i => Real.sqrt (p i))
    (fun i => Real.sqrt (p i)*x i)
  simpa only [← mul_assoc, ← sq, mul_pow, Real.sq_sqrt (hp _), hs, one_mul] using z

theorem lossDifference (a b c : ℝ) (h : c = b) :
    a+b-2*c = a-b := by linarith

theorem finiteLoss (m : ℕ) (v g : ℕ → ℝ)
    (h : ∀ i < m, v (i+1) ≤ g i) :
    ∑ i ∈ range m, (v i - g i) ≤ v 0 - v m := by
  induction m with
  | zero => simp
  | succ m ih =>
    rw [sum_range_succ]
    have z := ih fun i hi => h i (Nat.lt_succ_of_lt hi)
    linarith [h m (Nat.lt_succ_self _)]

theorem averageColors (S : Finset ι) (v : ι → ℝ) (m e : ℝ)
    (hv : ∑ i ∈ S, v i ≤ e) :
    ∑ i ∈ S, v i / m^2 ≤ e/m^2 := by
  rw [← sum_div]
  exact div_le_div_of_nonneg_right hv (sq_nonneg _)

theorem projectionNorm (a b c : ℝ) (h : 0 ≤ a+b-2*c) :
    a-b ≤ 2*(a-c) := by linarith

theorem projectionCs (S : Finset ι) (a b : ι → ℝ)
    (d h : ℝ) (hd : d=∑ i ∈ S, a i*b i)
    (ha : ∑ i ∈ S, (a i)^2 ≤ h)
    (hb : ∑ i ∈ S, (b i)^2 ≤ 2*d) : d ≤ 2*h := by
  have cs := sum_mul_sq_le_sq_mul_sq S a b
  rw [← hd] at cs
  have ha0 : 0 ≤ ∑ i ∈ S, (a i)^2 := sum_nonneg fun _ _ => sq_nonneg _
  have hb0 : 0 ≤ ∑ i ∈ S, (b i)^2 := sum_nonneg fun _ _ => sq_nonneg _
  have p := cs.trans (mul_le_mul ha hb hb0 (ha0.trans ha))
  by_contra! hd'
  nlinarith only [p, mul_lt_mul_of_pos_right hd' (show 0 < d by linarith)]

theorem motionCost (a b c : ℝ) :
    (a+b+c)^2 ≤ 3*(a^2+b^2+c^2) := by
  nlinarith only [sq_nonneg (a-b), sq_nonneg (a-c), sq_nonneg (b-c)]

theorem signCost (a b c e w p : ℝ) (ha : a ≤ e) (hb : b ≤ 4*w*e)
    (hc : c ≤ e) (he : 0 ≤ e) (hp : 4*p ≤ 3*(a+b+c)) :
    p ≤ 3*e*(1+w) := by linarith

theorem goodWall (p q h t : ℝ) (hp : p*t ≤ h) (hq : p ≤ q)
    (ht : 1/2 ≤ t) (hp0 : 0 ≤ p) : p ≤ min q (2*h) := by
  exact le_min hq (by nlinarith only [hp, mul_le_mul_of_nonneg_left ht hp0])

-- NFA24–36. Cross terms and the positive conditional extension.
theorem faceSplit (b p q x : ℝ) :
    b*p*q+x*(p+q)-b*(p+q)^2/2 =
       (x*p-b*p^2/2)+(x*q-b*q^2/2) := by ring

theorem derivativeCenter (m a b z : ℝ) (hz : 0 < z) :
    (m*z-a*b)/z^2 = m/z-(a/z)*(b/z) := by field_simp

theorem quotientHeat (a z u v : ℝ) (hz : 0 < z) :
    u^2/z-2*a*u*v/z^2+a^2*v^2/z^3 = z*((u*z-a*v)/z^2)^2 := by
  field_simp
  ring

theorem pathLength (x y z : ℝ) :
    (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := motionCost x y z

theorem incidence (a b c : ℝ) (ha : a ≤ 3*b) (hb : b ≤ 4*c) :
    a ≤ 12*c := by linarith

theorem derivativeBound (t : ℝ) (ht : 0 ≤ t) (ht' : t ≤ 1) :
    1+12*(1+t)^2 ≤ 49 := by
  nlinarith only [ht, ht', mul_le_mul_of_nonneg_left ht' ht]

theorem integratedCost (e x y u v : ℝ)
    (he : e ≤ 4*49*(x-y)) (hx : x ≤ v) (hy : u ≤ y) :
    e ≤ 196*(v-u) := by linarith

theorem weightDiff (m z : ℝ) :
    z*(z+1)/(m*(m+1))-(z-1)*z/(m*(m+1)) = 2*z/(m*(m+1)) := by ring

theorem weightLower (m z : ℝ) (hm : 0 < m) (hz : 0 ≤ z) :
    (2*z/(m*(m+1)))^2 ≤ 4/m^2*(z*(z+1)/(m*(m+1))) := by
  field_simp
  nlinarith only [hz, mul_nonneg hm.le hz, sq_nonneg z]

theorem layerCost (m a w e d : ℝ) (hm : 0 < m)
    (h : a^2 ≤ 4/m^2*w) (he : e ≤ 196*d) (he0 : 0 ≤ e) :
    m^2/784*(a^2*e) ≤ w*d := by
  have hw : 0 ≤ w := by
    by_contra! hn
    have c : 0 < 4/m^2 := by positivity
    nlinarith only [h, mul_neg_of_pos_of_neg c hn, sq_nonneg a]
  have k := mul_le_mul_of_nonneg_left he hw
  rw [div_mul_eq_mul_div, le_div_iff₀ (by positivity : 0 < m^2)] at h
  nlinarith only [k, mul_le_mul_of_nonneg_right h he0]

theorem layerPrefix (n : ℕ) (v g : ℕ → ℝ)
    (h : ∀ i < n, v (i+1) ≤ g i) :
    ∑ i ∈ range (n+1), (v i - g i) ≤ v 0-g n := by
  rw [sum_range_succ]
  linarith [finiteLoss n v g h]

theorem layerWeightSum (S : Finset ι) (a e g : ι → ℝ) (v : ℝ)
    (ha : ∀ i, 0 ≤ a i) (hs : ∑ i ∈ S, a i = 1)
    (he : ∀ i ∈ S, e i ≤ v-g i) :
    ∑ i ∈ S, a i*e i ≤ v-∑ i ∈ S, a i*g i := by
  have k := sum_le_sum (s := S) fun i hi => mul_le_mul_of_nonneg_left (he i hi) (ha i)
  simp_rw [mul_sub] at k
  rw [sum_sub_distrib, ← sum_mul, hs, one_mul] at k
  exact k

theorem lowerSupport (v u e : ℝ) (hv : u ≤ v) (hu : 1-e ≤ u) :
    1-e ≤ v := by linarith

theorem energyLoss (m e f b : ℝ) (hm : 0 < m)
    (h : f+m^2/784*b ≤ 1) (hf : 1-e ≤ f) :
    b ≤ 784*e/m^2 := by
  rw [le_div_iff₀ (by positivity : 0 < m^2)]
  linarith

theorem resolventMultiplier (x l : ℝ) (hl : 0 ≤ l) :
    (x/(1+l))^2 + l*(x/(1+l))^2 = x^2/(1+l) := by
  field_simp

-- NFA37–49. Boundary score, positive spectrum and directional response.
theorem signDerivative (p q u v : ℝ) (hp : 0 < p) (hq : 0 < q) :
    ((u-v)*(p+q)-(p-q)*(u+v))/(p+q)^2 =
       (u-v)/(p+q)-(p-q)/(p+q)*((u+v)/(p+q)) := by
  field_simp

theorem pairedCovariance (p q x y : ℝ) (hp : 0 < p) (hq : 0 < q) :
    (p*x-q*y)/(p+q)-(p-q)/(p+q)*((p*x+q*y)/(p+q)) =
        2*p*q*(x-y)/(p+q)^2 := by
  field_simp
  ring

theorem secondLog (p r u v z : ℝ) (hp : 0 < p)
    (h : r=v+z) : (r*p-u^2)/p^2 = v/p+(z/p-(u/p)^2) := by
  rw [h]
  field_simp
  ring

theorem logRetention (h t x : ℝ) :
    -(0-2*t*x)/(h+1-t^2)=2*t*x/(h+1-t^2) := by ring

theorem normDifference (a b e : ℝ) (ha : a^2 ≤ e) (hb : b^2 ≤ e) :
    (a+b)^2 ≤ 4*e := by nlinarith only [ha, hb, sq_nonneg (a-b)]

theorem rayleighRoot (m e f a l : ℝ) (hm : 0 < m) (he : e < 1)
    (hf : 1-e ≤ f) (ha : a ≤ 784*e/m^2) (hl : l*f ≤ a) (hl0 : 0 ≤ l) :
    l ≤ 784*e/((1-e)*m^2) := by
  rw [le_div_iff₀ (by positivity : 0 < m^2)] at ha
  rw [le_div_iff₀ (by have := sub_pos.mpr he; positivity : 0 < (1-e)*m^2)]
  have k := mul_le_mul_of_nonneg_left hf hl0
  have u := mul_le_mul_of_nonneg_right (k.trans hl) (sq_nonneg m)
  linarith

theorem heatDifference (a b h t : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (he : a ≤ 2*h) (ht : b ≤ 28*t) :
    (a+b)^2 ≤ (2*h+28*t)^2 :=
  pow_le_pow_left₀ (add_nonneg ha hb) (add_le_add he ht) 2

theorem initialError (a b e x : ℝ)
    (ha : 1-e ≤ a) (hb : a-b ≤ x) : (1-b)/2 ≤ (e+x)/2 := by linarith

theorem heatSquare (r : ℝ) : (1-r)*(1+r)=1-r^2 := by ring

theorem integratedShort (i b t m e : ℝ)
    (h : 2*i ≤ b*e) (ht : 0 ≤ t) :
    t*m^2*i ≤ t/2*m^2*b*e := by
  have p := mul_le_mul_of_nonneg_left h (mul_nonneg ht (sq_nonneg m))
  linarith

theorem pairRootBound (e h z : ℝ)
    (he : e ≤ 1/256) (hh : h ≤ 1/16) (hz : z ≤ 1/4) :
    1-e-2*h-z ≥ 1/2 := by linarith

theorem highTailFraction (u t : ℝ) (ht : 0 < t) (hu : u ≤ t) :
    28*u/(112*t) ≤ 1/4 := by
  field_simp
  linarith

theorem inverseResponse (m h b : ℝ) (hm : 0 < m) (hh : 0 < h)
    (hp : 1/2 ≤ 28*h/m*b) :
    m/(56*h) ≤ b := by
  field_simp at hp ⊢
  linarith

theorem halfTimeResponse (m h b : ℝ) (hm : 0 < m) (hh : 0 < h)
    (hp : 1/4 ≤ 28*h/m*b) :
    m/(112*h) ≤ b := by
  field_simp at hp ⊢
  linarith

theorem harmonicSlot (v a e : ℝ) (hv : 0 < v) (h : a^2 ≤ 196*e*v^2) :
    a^2*(v^2)⁻¹ ≤ 196*e := by
  rw [← div_eq_mul_inv, div_le_iff₀ (by positivity : 0 < v^2)]
  exact h

theorem harmonicBudget (S : Finset ι) (v e : ι → ℝ) (a u : ℝ)
    (hv : ∀ i ∈ S, 0 < v i) (h : ∀ i ∈ S, a^2 ≤ 196*e i*(v i)^2)
    (hu : ∑ i ∈ S, e i ≤ u) :
    a^2*(∑ i ∈ S, ((v i)^2)⁻¹) ≤ 196*u := by
  rw [mul_sum]
  calc
    _ ≤ ∑ i ∈ S, 196*e i := sum_le_sum fun i hi =>
      harmonicSlot (v i) a (e i) (hv i hi) (h i hi)
    _ ≤ _ := by rw [← mul_sum]; linarith

-- NFA50–57. Label table and weights after retention.
theorem columnBudget (n d : ℝ) (h : n ≤ d/8) :
    2*n-d ≤ -3*d/4 := by linarith

theorem removeBad (u m k : ℝ) (hu : 0 < u) (h : k*u ≤ m*u^2) :
    k ≤ m*u := by
  apply le_of_mul_le_mul_right _ hu
  linarith

theorem columnOff (a b : ℝ) : (a-b)^2 ≤ 2*(a^2+b^2) := by
  nlinarith only [sq_nonneg (a+b)]

theorem columnRisk (S : Finset ι) (T : Finset κ) (p : ι → κ → ℝ)
    (a : ι → ℝ) (b : κ → ℝ) (d : ℝ)
    (hp : ∀ i j, 0 ≤ p i j)
    (hr : ∀ i ∈ S, ∑ j ∈ T, p i j ≤ d)
    (hc : ∀ j ∈ T, ∑ i ∈ S, p i j ≤ d) :
    (∑ i ∈ S, ∑ j ∈ T, p i j*(a i-b j)^2) ≤
      2*d*((∑ i ∈ S, (a i)^2)+(∑ j ∈ T, (b j)^2)) := by
  have z : (∑ i ∈ S, ∑ j ∈ T, p i j*(a i-b j)^2) ≤
      ∑ i ∈ S, ∑ j ∈ T, (2*p i j*(a i)^2+2*p i j*(b j)^2) := by
    apply sum_le_sum
    intro i _
    apply sum_le_sum
    intro j _
    linarith only [mul_le_mul_of_nonneg_left (columnOff (a i) (b j)) (hp i j)]
  simp_rw [sum_add_distrib] at z
  have r : (∑ i ∈ S, ∑ j ∈ T, 2*p i j*(a i)^2) ≤ 2*d*∑ i ∈ S, (a i)^2 := by
    rw [mul_sum]
    apply sum_le_sum
    intro i hi
    rw [← sum_mul, ← mul_sum]
    exact mul_le_mul_of_nonneg_right (by linarith [hr i hi]) (sq_nonneg _)
  have c : (∑ i ∈ S, ∑ j ∈ T, 2*p i j*(b j)^2) ≤ 2*d*∑ j ∈ T, (b j)^2 := by
    rw [sum_comm, mul_sum]
    apply sum_le_sum
    intro j hj
    rw [← sum_mul, ← mul_sum]
    exact mul_le_mul_of_nonneg_right (by linarith [hc j hj]) (sq_nonneg _)
  rw [mul_add]
  exact z.trans (add_le_add r c)

theorem tableWeights (S : Finset ι) (w : ι → ℝ) (z : ℝ) (hz : 0 < z)
    (hs : ∑ i ∈ S, w i = z) : ∑ i ∈ S, w i / z = 1 := by
  rw [← sum_div, hs]
  exact div_self hz.ne'

theorem labelRatio (w z p : ℝ) (hw : 0 < w) (hz : 0 < z) :
    (w/z)*(p/w) = p/z := by field_simp

theorem noGateError (a b k c : ℝ)
    (ha : a ≤ (c+b)*k) : a+4*b*k ≤ (c+5*b)*k := by linarith

theorem gatedError (t b r v p : ℝ) (ht : 0 < t) (hb : 0 ≤ b)
    (hr : t*r ≤ v) (hp : p ≤ 4*b*r) :
    p ≤ 4*b/t*v := by
  rw [div_mul_eq_mul_div, le_div_iff₀ ht]
  linarith only [mul_le_mul_of_nonneg_left hr hb, mul_le_mul_of_nonneg_right hp ht.le]

theorem tableTrace (a b n k t : ℝ) (ht : 0 < t)
    (ha : a ≤ n*t^2) (hb : 2*b ≤ n*t^2)
    (hk : k*t ≤ a+2*b) : k ≤ 2*n*t := by
  apply le_of_mul_le_mul_right _ ht
  linarith

-- NFA58–65. Affinity and coupling.
theorem polarScale (b : ℝ) (hb : 0 ≤ b) :
    b^2/(1+b)^3 ≤ 1 := by
  rw [div_le_iff₀ (by positivity : 0 < (1+b)^3)]
  nlinarith only [hb, sq_nonneg b, pow_nonneg hb 3]

theorem polarMean (p q x y : ℝ) (h : p+q=1) :
    p*x^2+q*y^2-(p*x+q*y)^2=p*q*(x-y)^2 := by
  linear_combination -(p*x^2+q*y^2)*h

theorem midpointModulus (x y a b c : ℝ)
    (h : c-((x+y)/2)^2/2 ≤ ((a-x^2/2)+(b-y^2/2))/2) :
    c-(a+b)/2 ≤ -(x-y)^2/8 := by linarith

theorem mixtureWeight (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    (p+q)/2*(1-((p-q)/(p+q))^2)=2*p*q/(p+q) := by
  rw [posteriorVariance p q hp hq]
  field_simp
  norm_num

theorem harmonicAffinity (p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    2*p*q/(p+q) ≤ Real.sqrt (p*q) := by
  have e := Real.sq_sqrt (mul_nonneg hp.le hq.le)
  have u : 2*Real.sqrt (p*q) ≤ p+q := by
    nlinarith only [e, sq_nonneg (p-q), hp, hq, Real.sqrt_nonneg (p*q)]
  rw [div_le_iff₀ (by positivity : 0 < p+q)]
  linarith only [mul_le_mul_of_nonneg_left u (Real.sqrt_nonneg (p*q)), e]

theorem pairAffinity (S : Finset ι) (a b : ι → ℝ) :
    ∑ i ∈ S, ∑ j ∈ S, (a i*b i)*(b j*a j) = (∑ i ∈ S, a i*b i)^2 := by
  simp_rw [← mul_sum, ← sum_mul]
  rw [show (∑ j ∈ S, b j*a j) = ∑ j ∈ S, a j*b j from
       sum_congr rfl (fun j _ => mul_comm _ _), sq]

theorem conditionalSuccess (p a : ℝ) (hp : 1/2 ≤ p) (ha : a ≤ 1) :
    1-p+p*a ≤ (1+a)/2 := by
  nlinarith only [mul_nonneg (sub_nonneg.mpr hp) (sub_nonneg.mpr ha)]

theorem uncutDynamics (e d b s : ℝ) (h : d ≤ b*e) (hs : 0 ≤ s) :
    e+s*d ≤ (1+s*b)*e := by
  linarith only [mul_le_mul_of_nonneg_left h hs]

theorem tvSecant (a b x : ℝ) (ha : a ≤ 1) (hb : 1 ≤ b)
    (hab : a < b) (h1 : a ≤ x) (h2 : x ≤ b) :
    max (x-1) 0 ≤ (x-a)*(b-1)/(b-a) := by
  rw [le_div_iff₀ (sub_pos.mpr hab)]
  rcases le_total 0 (x-1) with h | h
  · rw [max_eq_left h]
    nlinarith only [mul_nonneg (sub_nonneg.mpr ha) (sub_nonneg.mpr h2)]
  · rw [max_eq_right h, zero_mul]
    exact mul_nonneg (sub_nonneg.mpr h1) (sub_nonneg.mpr hb)

theorem tvMaximum (a b t : ℝ) (hab : a < b)
    (ht : 1 ≤ t) (hr : b ≤ t^2*a) :
    (1-a)*(b-1)/(b-a) ≤ (t-1)/(t+1) := by
  rw [div_le_div_iff₀ (sub_pos.mpr hab) (show 0 < t+1 by linarith)]
  rcases le_total 2 (a*(t+1)) with h | h
  · have z := mul_nonneg (sub_nonneg.mpr hab.le) (sub_nonneg.mpr h)
    nlinarith only [z, sq_nonneg (1-a), mul_nonneg (sq_nonneg (1-a)) (sub_nonneg.mpr ht)]
  · have z := mul_nonneg (sub_nonneg.mpr hr) (sub_nonneg.mpr h)
    nlinarith only [z, sq_nonneg (1-t*a), mul_nonneg (sq_nonneg (1-t*a)) (add_nonneg
      (show 0 ≤ t by linarith) (by norm_num : (0:ℝ) ≤ 1))]

theorem contractionIteration (p : ℕ → ℝ) (q : ℝ) (hq : 0 ≤ q)
    (h0 : p 0 ≤ 1) (h : ∀ i, p (i+1) ≤ q*p i) (n : ℕ) :
    p n ≤ q^n := by
  induction n with
  | zero => simpa using h0
  | succ n ih =>
    rw [pow_succ']
    exact (h n).trans (mul_le_mul_of_nonneg_left ih hq)

-- NFA66–76. Projected derivative and rank tails.
theorem rawReplica (p q u v : ℝ) :
    (p-q)*(u-v)/2+(q-p)*(v-u)/2 = p*u+q*v-p*v-q*u := by ring

theorem gradientIntegral (a t l : ℝ) (hl : 0 < l) :
    t*a+l*(1-t)/l*a = a := by
  field_simp
  ring

theorem rowBound (a b x y : ℝ) (h : a^2+b^2 ≤ 1) :
    (a*x+b*y)^2 ≤ x^2+y^2 := by
  nlinarith only [sq_nonneg (a*y-b*x),
    mul_le_mul_of_nonneg_right h (add_nonneg (sq_nonneg x) (sq_nonneg y))]

theorem matrixWeight (m x : ℝ) :
    (28/m*x)^2=784/m^2*x^2 := by ring

theorem eventHS (S : Finset ι) (p f : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ S, 0 ≤ p i) (hf : ∀ i ∈ S, a ≤ f i) (ha : 0 ≤ a) :
    a*(∑ i ∈ S, p i*f i) ≤ ∑ i ∈ S, p i*(f i)^2 := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  have z := mul_le_mul_of_nonneg_left (hf i hi)
    (mul_nonneg (hp i hi) (ha.trans (hf i hi)))
  linarith only [z]

theorem rankLoss (S : Finset ι) (f : ι → ℝ)
    (hf : ∀ i ∈ S, (f i)^2 ≤ 1) :
    ∑ i ∈ S, (f i)^2 ≤ (S.card : ℝ) := by
  simpa using sum_le_card_nsmul S (fun i => (f i)^2) (1:ℝ) hf

theorem tailComparison (t r a b x y m : ℝ)
    (hu : t ≤ 1+r) (hr : r-x-y ≤ a+784/m^2*b) :
    t-1-x-y ≤ a+784/m^2*b := by linarith

theorem tailResponse (t e r m : ℝ) (hm : 0 < m)
    (h : t-1-e ≤ 784/m^2*r) :
    m^2/784*(t-1-e) ≤ r := by
  rw [div_mul_eq_mul_div, le_div_iff₀ (by positivity : 0 < m^2)] at h
  linarith

theorem tailExponent (p j h a : ℝ) (hj : 0 < j) (hp : 0 ≤ p)
    (h1 : j/2*a ≤ h) : -p/j*h ≤ -p/2*a := by
  rw [div_mul_eq_mul_div, div_le_iff₀ hj]
  linarith only [mul_le_mul_of_nonneg_left h1 hp]

theorem finiteTail (u a b t v d : ℝ) (h : u ≤ a+b)
    (ha : a ≤ t) (hb : b ≤ d*v) : u ≤ t+d*v := by linarith

theorem hessianCount : (4:ℝ)*4+2*2=20 := by norm_num

theorem curvatureLower (b l : ℝ) (hb : 0 < b) (hl : 0 < l)
    (h : (2-20*b)*l ≤ b*l^2) : 2/b-20 ≤ l := by
  have u : 2-20*b ≤ b*l := by apply le_of_mul_le_mul_right _ hl; linarith
  rw [sub_le_iff_le_add, div_le_iff₀ hb]
  linarith

theorem spectralGain (l x s : ℝ) (hl : 0 < l) (hx : 0 ≤ x)
    (hx1 : x ≤ 1) (hs : x ≤ s*l) : x^2/l ≤ min s (1/l) := by
  rw [le_min_iff, div_le_iff₀ hl, div_le_div_iff_of_pos_right hl]
  constructor <;> nlinarith only [hx, hx1, hs, mul_le_mul_of_nonneg_left hx1 hx]

-- NFA77–82. Gaussian and physical controls.
theorem longitudinal (v h a k : ℝ) (ha : 0 < a) :
    (v-k*h)^2+a^2*h^2 =
      (a^2+k^2)*(h-k*v/(a^2+k^2))^2 + a^2/(a^2+k^2)*v^2 := by
  field_simp
  ring

theorem normalPair (r : ℝ) (hr : 0 < 1-r^2) :
    (2/(1-r^2)-1)^2-(2*r/(1-r^2))^2=1 := by
  field_simp
  ring

theorem quadraticHeat (x y : ℝ) (hx : 0 < x) (hy : 0 < y) (h : x ≠ y) :
    4*x*y/(x+y)^2 < 1 := by
  rw [div_lt_iff₀ (by positivity : 0 < (x+y)^2)]
  nlinarith only [sq_pos_of_ne_zero (sub_ne_zero.mpr h)]

theorem fluxRatio : ((2:ℝ)^2/3)^3 = 64/27 := by norm_num

theorem twoWeights (p q u v : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2=p*q*u*v*(u-v)^2 := by ring

theorem adjointFormal : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem twoExponentials (a b v w : ℝ) :
    (a+b)*(a*v^2+b*w^2)-(a*v+b*w)^2=a*b*(v-w)^2 := by ring

-- NFA83–89. Discrete response to one independent redraw.
theorem sourceProjection (p s m : ℝ) : s-(p*m+(1-p)*s)=p*(s-m) := by ring

theorem lagMass (x : ℝ) (n : ℕ) :
    ∑ k ∈ range n, (1-x)*x^k = 1-x^n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, ih, pow_succ]
    ring

theorem lagDecrease (x : ℝ) (hx : 0 ≤ x) (k : ℕ) :
    (1-x)*x^(k+1) ≤ (1-x)*x^k := by
  rw [pow_succ]
  nlinarith only [mul_nonneg (sq_nonneg (1-x)) (pow_nonneg hx k)]

theorem squaredResponse (g r v : ℝ) (hg : 0 < g) (h : r^2 ≤ v*g) :
    r^2/g ≤ v := (div_le_iff₀ hg).mpr h

theorem negativeLag (g r : ℝ) (hg : 0 < g) :
    max 0 (-r) ≤ (r-g)^2/g/4 := by
  rw [le_div_iff₀ (by norm_num : (0:ℝ)<4), le_div_iff₀ hg]
  rcases le_total 0 (-r) with h | h
  · rw [max_eq_right h]
    nlinarith only [sq_nonneg (r+g)]
  · rw [max_eq_left h, zero_mul, zero_mul]
    exact sq_nonneg _

theorem posMass (v a : ℝ) (hv : v ≤ 1) (ha : a ≤ (1-v)/4) :
    v+a ≤ 1 := by linarith

theorem localCS (S : Finset ι) (g r : ι → ℝ) (hg : ∀ i, 0 < g i) :
    (∑ i ∈ S, |r i|)^2 ≤ (∑ i ∈ S, g i)*(∑ i ∈ S, (r i)^2/g i) := by
  have h := sum_mul_sq_le_sq_mul_sq S (fun i => Real.sqrt (g i))
            (fun i => |r i|/Real.sqrt (g i))
  have q (i : ι) : Real.sqrt (g i)*(|r i|/Real.sqrt (g i))=|r i| := by
    have hx := hg i
    field_simp
  simpa only [q, div_pow, sq_abs, Real.sq_sqrt (hg _).le] using h

theorem earlyMass (a h b : ℝ) (ha : a ≤ 6*b) (hb : 0 ≤ b)
    (hh : h^2 ≤ a*b) : a+h ≤ 9*b := by
  nlinarith only [ha, hh, hb, sq_nonneg b, mul_le_mul_of_nonneg_right ha hb]

theorem earlySquared (a h b : ℝ) (ha : a^2 ≤ 6*b) (hh : h^2 ≤ b) :
    (a+h)^2 ≤ 12*b := by nlinarith only [ha, hh, sq_nonneg (2*a-5*h)]

theorem decreasingLag (S : Finset ι) (a : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ S, b ≤ a i) : (S.card : ℝ)*b ≤ ∑ i ∈ S, a i := by
  have q := sum_le_sum h
  simpa only [sum_const, nsmul_eq_mul] using q

theorem fullLagCost (q r s : ℝ) (hq : q ≤ 1) (hr : 0 ≤ r) (hs : s^2 ≤ q*r) :
    s^2 ≤ r := hs.trans (by nlinarith only [mul_le_mul_of_nonneg_right hq hr])

-- NFA90–102. Local chart, exchange across two rectangles and trace tails.
theorem clippedRankCost (a b k t r : ℝ)
    (h : a ≤ k*t+b) (hb : b ≤ r) :
    a ≤ k*t+r := by linarith

theorem chartError (m x y u v : ℝ) :
    m*x*y = m*(x-u)*(y-v)+m*u*y+m*(x-u)*v := by ring

theorem graphTaylor (a b d : ℝ) (ha : a ≤ 4*d) (hb : b ≤ 4*d) :
    a+b ≤ 8*d := by linarith

theorem graphFactor (a b h : ℝ) (hh : 0 < h) (ha : |a| ≤ h) (hb : |b| ≤ h) :
    |a*b|/h^2 ≤ 1 := by
  rw [abs_mul, div_le_iff₀ (by positivity : 0 < h^2), one_mul, sq]
  exact mul_le_mul ha hb (abs_nonneg _) hh.le

theorem graphFirst (a h : ℝ) (hh : 0 < h) (ha : a ≤ 4*(3*h^2)) :
    a/h^2 ≤ 12 := by
  rw [div_le_iff₀ (by positivity : 0 < h^2)]
  linarith

theorem chartBinCount (a b z : ℝ) (ha : |a| ≤ 2*z) (hb : |b| ≤ 3*z) :
    |9*a+b| ≤ 21*z := by
  have h := abs_add_le (9*a) b
  rw [abs_mul, abs_of_pos (by norm_num : (0:ℝ)<9)] at h
  linarith

theorem latticeCenters (a b : ℝ) :
    a*b-a^2 ≤ (b^2-a^2)/2 := by
  nlinarith only [sq_nonneg (a-b)]

theorem chartVector (S : Finset ι) (x w z : ι → ℝ)
    (h : ∀ i ∈ S, z i = 9*x i+w i) :
    (∑ i ∈ S, (x i*w i+8*(x i)^2)) ≤
         ((∑ i ∈ S, (z i)^2)-(∑ i ∈ S, (x i)^2))/2 := by
  rw [← sum_sub_distrib, sum_div]
  apply sum_le_sum
  intro i hi
  have a := latticeCenters (x i) (z i)
  rw [h i hi] at a ⊢
  linarith

theorem radiusComparison (x y : ℝ) :
    x^2 ≥ (x+y)^2/2-y^2 := by
  nlinarith only [sq_nonneg (x-y)]

theorem sameChartBin (z y n a q : ℝ) (hn : 0 ≤ n)
    (hy : a/2-3*n ≤ y) (hz : z ≤ 36^2*3*n) (hq : q ≤ (z-y)/2) :
    q ≤ 1946*n-a/4 := by linarith

theorem exchangeTwo (p q u v : ℝ) :
    p*q+u*v-p*v-u*q=(p-u)*(q-v) := by ring

theorem crossContraction (u v s a b : ℝ)
    (ha : 0 ≤ a) (hb : b ≤ 1) (ha1 : a ≤ 1)
    (hs : 0 ≤ s) (hu : u*v ≤ s*a*b) :
    u*v ≤ s := by
  linarith only [hu, mul_le_mul_of_nonneg_left hb (mul_nonneg hs ha),
    mul_le_mul_of_nonneg_left ha1 hs]

theorem chartLargest (u v z : ℝ) (hu : 0 ≤ u) (hv : u ≤ v) (hz : u*v ≤ z) :
    u^2 ≤ z := by nlinarith only [mul_le_mul_of_nonneg_left hv hu, hz]

theorem explicitConstant :
    (48:ℝ)+4*(24+1)+973+3*2+3+3*4 ≤ 1200 := by norm_num

theorem powerTail (n A x : ℝ) (hn : 0 < n) (ha : x*n ≤ A) :
    x ≤ A/n := (le_div_iff₀ hn).mpr ha

theorem cutoffCriterion (p a j : ℝ) (hp : 0 < p)
    (h : 2*a ≤ (2-p)*j) : j+2/p*(a-j) ≤ 0 := by
  rw [div_mul_eq_mul_div, ← le_sub_iff_add_le', div_le_iff₀ hp]
  linarith

theorem budgetFinite (r e a b : ℝ) (hr : r-1 ≤ a+b) (hb : b ≤ 1)
    (ha : a ≤ e) : r-2 ≤ e := by linarith

theorem cutoffPower (p l : ℝ) (h : p ≤ 1)
    (h1 : p*l ≤ 1) :
    2/(2-p)*l ≤ l+1 := by
  rw [div_mul_eq_mul_div, div_le_iff₀ (by linarith : 0 < 2-p)]
  linarith

-- NFA103–108. Either orientation, exact coin and true wall tilt.
theorem eitherOrientation (x : ℝ) (hx : 0 ≤ x) (h1 : x ≤ 1) :
    x ≤ 1-(1-x)^2 := by
  nlinarith only [mul_le_mul_of_nonneg_left h1 hx]

theorem oneSuccess (a b c e d : ℝ) (h1 : d ≤ a)
    (h2 : -d/4 ≤ b) (h3 : c ≤ d/4) (h4 : e ≤ d/4) :
    d/4 ≤ a+b-c-e := by linarith

theorem rejectionOdds (t : ℝ) :
    2*((1+t)/2)*((1-t)/2)=(1-t^2)/2 := by ring

theorem coinStop (h x : ℝ) (hh : 0 < h) (hx : 0 ≤ x) :
    (h/(h+2))/(h/(h+2)+(2/(h+2))*(x/2))=h/(h+x) := by
  have u : h/(h+2)+(2/(h+2))*(x/2)=(h+x)/(h+2) := by ring
  rw [u]
  field_simp

theorem conditionalProposal (r w h u : ℝ) (hr : 0 < r) (hh : 0 < h) :
    (r*w/h)*(u/r)=w*u/h := by field_simp

theorem massQuarter (p m e : ℝ) (h : 1/2-e ≤ m) (k : m ≤ p+(1-p)/4) :
    1/3-4*e/3 ≤ p := by linarith

theorem wallQuarter (t h z : ℝ) (ht : 1/4 ≤ t)
    (hz : 0 ≤ z) (h0 : t*z ≤ h) : z ≤ 4*h := by
  linarith only [h0, mul_le_mul_of_nonneg_right ht hz]

theorem tiltedAverage (S : Finset ι) (p t v : ι → ℝ) (z h : ℝ)
    (hp : ∀ i ∈ S, 0 ≤ p i) (hz : 0 < z) (hs : ∑ i ∈ S, p i=1)
    (hv : ∀ i ∈ S, t i*v i ≤ h) :
    ∑ i ∈ S, p i*t i/z*v i ≤ h/z := by
  calc
    _ = (∑ i ∈ S, p i*(t i*v i))/z := by
        simp_rw [sum_div, div_mul_eq_mul_div, mul_assoc]
    _ ≤ (∑ i ∈ S, p i*h)/z := div_le_div_of_nonneg_right
       (sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hv i hi) (hp i hi)) hz.le
    _ = h/z := by rw [← sum_mul, hs, one_mul]

theorem rawIncidence : (16:ℝ)*(1+4*3*6)=1168 := by norm_num

theorem doubling (a b x y : ℝ) : a*(x+y)-b*(x+y)=(a-b)*2*((x+y)/2) := by ring

-- NFA109–115. A separated open integral and a genuine four-strip common wall.
theorem separatorCross (a b u v p q r s : ℝ)
    (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) (hs : 0 < s) :
    (a*u/p)*(b*v/q)=((a*v/r)*(b*u/s))*(r*s/(p*q)) := by
  field_simp

theorem overlapProject (x : ℝ) : (x*x)^2=x^4 := by ring

theorem commonPrice (a b c d u v : ℝ) (ha : a < v/4-3*u/2)
    (hb : b < v/4-3*u/2) (hc : c < v/4-3*u/2)
    (hd : d < v/4-3*u/2) : a+b+c+d < v-6*u := by linarith

theorem squareTail (a b t : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (ht : 0 ≤ t)
    (h : a ≤ t^2*b) : a ≤ t*Real.sqrt (a*b) := by
  have r := Real.sq_sqrt (mul_nonneg ha hb)
  have w : (t*Real.sqrt (a*b))^2 = t^2*(a*b) := by rw [mul_pow, r]
  nlinarith only [w, mul_le_mul_of_nonneg_left h ha,
    mul_nonneg ht (Real.sqrt_nonneg (a*b))]

theorem tailPrice (o a h w : ℝ) (ho : -4*o ≥ a/4-3*h/2)
    (hw : w ≤ o+a/32) : w ≤ -a/32+3*h/8 := by linarith

theorem conditionalInfo (a b c d m n : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) (hn : 0 < n) :
    ((a*m)/b)/((c*n)/b*(d/b))=(m/n)*(a*b/(c*d)) := by
  field_simp

theorem extraColumns (a b c d e : ℝ)
    (ha : |a| ≤ 4*e) (hb : |b| ≤ 4*e) (hc : |c| ≤ 4*e) (hd : |d| ≤ 4*e) :
    |a+b-c-d| ≤ 16*e := by
  simp only [abs_le] at *
  constructor <;> linarith

theorem openFactor (a b p q z : ℝ) (hp : 0 < p) (hq : 0 < q) (hz : 0 < z) :
    (a*z/(p*q))/(b*z/(p*q))=a/b := by
  by_cases h : b=0
  · simp [h]
  · field_simp

theorem endpointDirection (x y a b : ℝ) (hx : 0 < x) (hy : 0 < y) :
    2*x*y*(a-b)/(x+y)^2=(1-((x-y)/(x+y))^2)/2*(a-b) := by
  rw [posteriorVariance x y hx hy]
  ring

-- NFA116–118. One-interface comparison and the finite response interval.
theorem twoSampleSwap (a b x y J : ℝ) (ha : a ≤ J) (hb : b ≤ J)
    (hx : -J ≤ x) (hy : -J ≤ y) : a+b-x-y ≤ 4*J := by linarith

theorem twoSiteLaw (a b c d J : ℝ)
    (ha : a ≤ J) (hb : b ≤ J) (hc : c ≤ J) (hd : d ≤ J) :
    a+b+c+d ≤ 4*J := by linarith

theorem bridgeExponent (a b J : ℝ) (ha : a ≤ 4*J) (hb : b ≤ 8*J) :
    a+b ≤ 12*J := by linarith

theorem chainCauchy (S : Finset ι) (x : ι → ℝ) :
    (∑ i ∈ S, x i)^2 ≤ (S.card : ℝ)*∑ i ∈ S, (x i)^2 := by
  simpa using sum_mul_sq_le_sq_mul_sq S (fun _ => (1:ℝ)) x

theorem threeBlocks (a b c : ℝ) :
    1-(a+b+c)/3 = ((1-a)+(1-b)+(1-c))/3 := by ring

theorem gapBound (A x y : ℝ) (hA : 0 < A)
    (h : x ≤ A*(x-y)) : y ≤ (1-1/A)*x := by
  rw [sub_mul, one_mul, div_mul_eq_mul_div, one_mul]
  rw [le_sub_comm, div_le_iff₀ hA]
  linarith

theorem lagTail (a b r t : ℝ) (hr : r^2 ≤ a*b) (ha : a ≤ t) (hb : b ≤ t)
    (hb0 : 0 ≤ b) (ht : 0 ≤ t) : r ≤ t := by
  have q := mul_le_mul ha hb hb0 ht
  nlinarith only [hr, q, ht]

theorem intervalReadout (v a b c e f z : ℝ)
    (hv : 1-e ≤ v) (h : v = a+b+c) (ha : a ≤ f) (hc : c ≤ z) :
    1-e-f-z ≤ b := by linarith

-- NFA119–121. Conditional Haar comparison.
theorem layerArea (n : ℝ) (hn : 2 ≤ n) :
    6*n+2*(n-1) ≤ 4*4*(n-1) := by linarith

theorem boundaryPrice (a b c J : ℝ)
    (ha : a ≤ 8*J) (hb : b ≤ 2*J) (hc : c ≤ 2*J) :
    a+b+c ≤ 12*J := by linarith

theorem haarTransfer (u a b l v : ℝ) (hu : 0 ≤ u) (hl : 0 < l)
    (ha : a ≤ u*b) (hb : 3*b ≤ v/l) : a ≤ (u/l)/3*v := by
  have h := mul_le_mul_of_nonneg_left hb hu
  rw [div_div, div_mul_eq_mul_div, le_div_iff₀ (by positivity)]
  rw [← mul_div_assoc, le_div_iff₀ hl] at h
  linarith only [h, mul_le_mul_of_nonneg_right ha hl.le]

theorem areaPoincare (k b h v e : ℝ) (hk : 0 < k) (hb : 0 < b) (hh : 0 < h)
    (hv : v ≤ k*h*((h/3)*(b*e))) :
    (3/(b*k*h^2))*v ≤ e := by
  rw [div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
  linarith

theorem activityPrice (m l v a e : ℝ)
    (hv : 1-e ≤ v) (ha : l*v ≤ a) (he : m^2*a ≤ 784*e) (hl : 0 ≤ l) :
    (1-e)*m^2/784*l ≤ e := by
  have q := mul_le_mul_of_nonneg_left hv hl
  have w := mul_le_mul_of_nonneg_left (q.trans ha) (sq_nonneg m)
  linarith

theorem finiteHorizon (a b c : ℝ) (hb : 0 < b)
    (h : a*b ≤ c) : a ≤ c/b := (le_div_iff₀ hb).mpr h

#print axioms crossOrder
#print axioms twoCross
#print axioms upperBudget
#print axioms productNormalizer
#print axioms swapDelta
#print axioms columnCancel
#print axioms symmetricPosterior
#print axioms posteriorVariance
#print axioms reciprocalOdds
#print axioms gateCost
#print axioms gateKept
#print axioms gateAverage
#print axioms gateRatio
#print axioms redraw
#print axioms jensenSq
#print axioms lossDifference
#print axioms finiteLoss
#print axioms averageColors
#print axioms projectionNorm
#print axioms projectionCs
#print axioms motionCost
#print axioms signCost
#print axioms goodWall
#print axioms faceSplit
#print axioms derivativeCenter
#print axioms quotientHeat
#print axioms pathLength
#print axioms incidence
#print axioms derivativeBound
#print axioms integratedCost
#print axioms weightDiff
#print axioms weightLower
#print axioms layerCost
#print axioms layerPrefix
#print axioms layerWeightSum
#print axioms lowerSupport
#print axioms energyLoss
#print axioms resolventMultiplier
#print axioms signDerivative
#print axioms pairedCovariance
#print axioms secondLog
#print axioms logRetention
#print axioms normDifference
#print axioms rayleighRoot
#print axioms heatDifference
#print axioms initialError
#print axioms heatSquare
#print axioms integratedShort
#print axioms pairRootBound
#print axioms highTailFraction
#print axioms inverseResponse
#print axioms halfTimeResponse
#print axioms harmonicSlot
#print axioms harmonicBudget
#print axioms columnBudget
#print axioms removeBad
#print axioms columnOff
#print axioms columnRisk
#print axioms tableWeights
#print axioms labelRatio
#print axioms noGateError
#print axioms gatedError
#print axioms tableTrace
#print axioms polarScale
#print axioms polarMean
#print axioms midpointModulus
#print axioms mixtureWeight
#print axioms harmonicAffinity
#print axioms pairAffinity
#print axioms conditionalSuccess
#print axioms uncutDynamics
#print axioms tvSecant
#print axioms tvMaximum
#print axioms contractionIteration
#print axioms rawReplica
#print axioms gradientIntegral
#print axioms rowBound
#print axioms matrixWeight
#print axioms eventHS
#print axioms rankLoss
#print axioms tailComparison
#print axioms tailResponse
#print axioms tailExponent
#print axioms finiteTail
#print axioms hessianCount
#print axioms curvatureLower
#print axioms spectralGain
#print axioms longitudinal
#print axioms normalPair
#print axioms quadraticHeat
#print axioms fluxRatio
#print axioms twoWeights
#print axioms adjointFormal
#print axioms twoExponentials
#print axioms sourceProjection
#print axioms lagMass
#print axioms lagDecrease
#print axioms squaredResponse
#print axioms negativeLag
#print axioms posMass
#print axioms localCS
#print axioms earlyMass
#print axioms earlySquared
#print axioms decreasingLag
#print axioms fullLagCost
#print axioms clippedRankCost
#print axioms chartError
#print axioms graphTaylor
#print axioms graphFactor
#print axioms graphFirst
#print axioms chartBinCount
#print axioms latticeCenters
#print axioms chartVector
#print axioms radiusComparison
#print axioms sameChartBin
#print axioms exchangeTwo
#print axioms crossContraction
#print axioms chartLargest
#print axioms explicitConstant
#print axioms powerTail
#print axioms cutoffCriterion
#print axioms budgetFinite
#print axioms cutoffPower
#print axioms eitherOrientation
#print axioms oneSuccess
#print axioms rejectionOdds
#print axioms coinStop
#print axioms conditionalProposal
#print axioms massQuarter
#print axioms wallQuarter
#print axioms tiltedAverage
#print axioms rawIncidence
#print axioms doubling
#print axioms separatorCross
#print axioms overlapProject
#print axioms commonPrice
#print axioms squareTail
#print axioms tailPrice
#print axioms conditionalInfo
#print axioms extraColumns
#print axioms openFactor
#print axioms endpointDirection
#print axioms twoSampleSwap
#print axioms twoSiteLaw
#print axioms bridgeExponent
#print axioms chainCauchy
#print axioms threeBlocks
#print axioms gapBound
#print axioms lagTail
#print axioms intervalReadout
#print axioms layerArea
#print axioms boundaryPrice
#print axioms haarTransfer
#print axioms areaPoincare
#print axioms activityPrice
#print axioms finiteHorizon

end Far201
