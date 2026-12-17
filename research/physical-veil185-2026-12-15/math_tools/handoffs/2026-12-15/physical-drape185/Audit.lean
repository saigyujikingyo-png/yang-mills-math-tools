import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite algebra for FD1–80. The analytic arguments are in README.md. -/
noncomputable section
namespace Drape185

-- FD4–12. Noncommuting transports, discrete integration by parts and patches.
theorem commutator {R : Type} [Ring R] (a b : R) :
    (a-1)*(b-1)-(b-1)*(a-1)=a*b-b*a := by noncomm_ring

theorem bochnerStep {R : Type} [Ring R] (x y p q : R) :
    p*q*y*x - p*x*q*y = p*(q*y-y*q)*x+p*(y*q*x-x*q*y) := by
  noncomm_ring

theorem bochnerSwap {R : Type} [Ring R] (x y p q : R) :
    p*q*y*x =
      p*x*q*y + p*(q*x-x*q)*y + p*q*(y*x-x*y) := by noncomm_ring

theorem unitDifference {G : Type} [Group G] (x y c : G) :
    y*c⁻¹*x⁻¹=(x*c*y⁻¹)⁻¹ := by simp [mul_assoc]

theorem bochnerAbsorb (b a f : ℝ) (ha : 0 ≤ a) (hf : 0 ≤ f)
    (h : b^2 ≤ a^2+f*b) : b ≤ a+f := by
  by_contra! hh
  nlinarith [mul_pos (sub_pos.mpr hh)
    (show 0 < b+a by linarith), mul_nonneg ha hf]

theorem fourthFromSecond (a b : ℝ) (hb : 0 ≤ b) (h : a^2 ≤ a*b) : a ≤ b := by
  nlinarith

theorem localNorm (a b : ℝ) (h : 1-b ≤ a) (hh : b ≤ 1/2) : 1/2 ≤ a := by
  linarith

theorem patchProduct {R : Type} [Ring R] (x y p q : R) :
    x*p-y*q=(x-y)*p+y*(p-q) := by noncomm_ring

theorem patchLaplacian {R : Type} [Ring R] (x y p q : R) :
    x*p-y*q=(x-y)*p+x*(p-q)-(x-y)*(p-q) := by noncomm_ring

theorem crossFourth (a b : ℝ) :
    2*(a*b)^2 ≤ a^4+b^4 := by linarith [sq_nonneg (a^2-b^2)]

theorem twoFourth (a b : ℝ) : (a+b)^4 ≤ 8*(a^4+b^4) := by
  linarith [sq_nonneg (a^2-b^2), sq_nonneg ((a-b)^2)]

theorem realEdgeDifference (a b x y : ℝ) (hx : x=1-a^2/2) (hy : y=1-b^2/2) :
    (x-y)^2 ≤ (a^4+b^4)/2 := by
  rw [hx, hy]
  linarith [sq_nonneg (a^2+b^2)]

theorem hodgeBlock (a b c d : ℝ) :
    (a-b)^2+(c+d)^2 = a^2+b^2+c^2+d^2+2*(c*d-a*b) := by ring

theorem hodgeSum {ι : Type} (s : Finset ι) (a b c d : ι → ℝ)
    (h : ∑ i ∈ s, c i*d i=∑ i ∈ s, a i*b i) :
    (∑ i ∈ s, ((a i-b i)^2+(c i+d i)^2)) =
    ∑ i ∈ s, (a i^2+b i^2+c i^2+d i^2) := by
  simp_rw [hodgeBlock]
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_sub_distrib, h]
  ring

-- FD16–26. Comparison of the insertions, including the mass trace.
theorem weakBlock (x a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hx : |x| ≤ a+b) : x^2 ≤ 2*(a^2+b^2) := by
  nlinarith [sq_abs x, sq_nonneg (a-b), abs_nonneg x]

theorem projectionSum {ι : Type} (s : Finset ι) (w v : ι → ℝ)
    (h : ∑ i ∈ s, w i ^2 = 1) :
    (∑ i ∈ s, w i*v i)^2 ≤ ∑ i ∈ s, v i^2 := by
  let t := ∑ i ∈ s, w i*v i
  have h1 : 0 ≤ ∑ i ∈ s, ((v i)^2 - 2*t*(w i*v i) + t^2*(w i)^2) := by
    apply Finset.sum_nonneg
    intro i _
    linarith [sq_nonneg (v i-t*w i)]
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
      ← Finset.mul_sum, h] at h1
  change t^2 ≤ _
  change 0 ≤ _ - 2*t*t + t^2*1 at h1
  linarith

theorem leftVelocity {R : Type} [Ring R] (x y w : R) :
    x*w-w*y = x*(w-1)-(w-1)*y+(x-y) := by noncomm_ring

theorem determinantLinear (a b j i : ℝ) (h : j*i=1) (e : a=j+b) :
    a*i-1=b*i := by rw [e, add_mul, h]; ring

theorem resolvent {R : Type} [Ring R] (a b i j : R)
    (ha : i*a=1) (hb : b*j=1) :
    i-j=i*(b-a)*j := by
  rw [mul_sub, sub_mul, ha, one_mul, mul_assoc, hb, mul_one]

theorem massTrace (a b m u : ℝ) (ha : a ≤ b+m*u) (hb : 0 ≤ m) :
    m*a ≤ m*b+m^2*u := by
  nlinarith [mul_le_mul_of_nonneg_left ha hb]

theorem massTraceExact (x y m : ℝ) (h : y*(x+m)=1) :
    (1-y*x)^2=m^2*y^2 := by
  have t : 1-y*x = m*y := by linarith
  rw [t]
  ring

theorem massCauchy (x y a : ℝ) : 2*x*y*a ≤ x^2+y^2*a^2 := by
  linarith [sq_nonneg (x-y*a)]

theorem rankBudget (c d t u v : ℝ)
    (h : c ≤ 3*t+u) (k : d ≤ c+v) :
    d-3*t ≤ u+v := by linarith

theorem highTail (x t : ℝ) (h : 0 ≤ t) (hx : t ≤ x) :
    t^3*x ≤ x^4 := by
  have a : t^2 ≤ x^2 := by nlinarith
  have b : t*x ≤ x^2 := by nlinarith
  nlinarith [mul_le_mul a b (mul_nonneg h (le_trans h hx)) (sq_nonneg x)]

theorem highQuadratic (x t : ℝ) (h : 0 ≤ t) (hx : t ≤ x) :
    t^2*x^2 ≤ x^4 := by
  nlinarith [mul_le_mul_of_nonneg_right (show t^2 ≤ x^2 by nlinarith) (sq_nonneg x)]

theorem quarticCut (x r : ℝ) (h : 0 ≤ x) (hx : x ≤ r) :
    x^4 ≤ r^4 := by
  have hr : x^2 ≤ r^2 := by nlinarith
  nlinarith [mul_le_mul hr hr (sq_nonneg x) (sq_nonneg r)]

-- FD27–43. Sign of the cross term, including deleted edges.
theorem steinCoefficient (g b t : ℝ) :
    ((g+t*b)^2-g^2)/2=t*g*b+t^2*b^2/2 := by ring

theorem contraction (q x s : ℝ) (h : 0 ≤ q) (hs : s ≤ 1/2)
    (hq : q ≤ x+s*q) : q ≤ 2*x := by nlinarith

theorem referenceOnly {R : Type} [Ring R] (c b d x y : R) :
    x*(c*d)*y-x*(b*d)*y=x*((c-b)*d)*y := by noncomm_ring

theorem forwardBackward {R : Type} [Ring R] (x y a b u v p q : R) :
    x*a*u*p-y*b*v*q =
      (x-y)*a*u*p+y*(a-b)*u*p+y*b*(u-v)*p+y*b*v*(p-q) := by noncomm_ring

theorem commonRotation {R : Type} [Ring R] (x y p q : R) :
    x*p*y-x*q*y=x*(p-q)*y := by noncomm_ring

theorem massCancellation {R : Type} [Ring R] (j b w t m l i : R)
    (h : j=w+m*l) :
    (b-w-t-m*l)*i+(j-(b+m))*i=(-t-m)*i := by
  rw [h]
  noncomm_ring

theorem relativeLogDet {R : Type} [Ring R] (a b i : R) (h : a*i=1) :
    1-b*i=(a-b)*i := by rw [sub_mul, h]

theorem signedTrace (v u m t r e : ℝ)
    (h : v+u=-m*t+e) (k : -m*t+3*m*r ≤ e) :
    v+u+3*m*r ≤ 2*e := by linarith

theorem entropySum (a b c d e p : ℝ)
    (ha : a ≤ p) (hb : b+c ≤ p) (hd : d+e ≤ p) :
    a+b+c+d+e ≤ 3*p := by linarith

-- FD44–57. Weighted Hessian and swap algebra.
theorem conjugateTrace {R : Type} [Ring R] (a b p q : R)
    (h : q*p=1) : (p*a*q)*(p*b*q)=p*(a*b)*q := by
  rw [← mul_assoc, ← mul_assoc, mul_assoc (p*a) q p, h, mul_one, mul_assoc p a b]

theorem weightPair (p q u v : ℝ) (h : p*q=1) :
    (p*u)*(q*v)=u*v := by linear_combination u*v*h

theorem symmetricWeight (p q : ℝ) (h : p*q=1) :
    p+q-2=(p-1)*(1-q) := by linarith

theorem hessianLower (a b c t : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : c ≤ 1/4) (h : a/2+b-c*(a+b) ≤ t) :
    (a+b)/4 ≤ t := by nlinarith

theorem completeSquare (a b : ℝ) : a*b ≤ a^2/8+2*b^2 := by
  linarith [sq_nonneg (a-4*b)]

theorem centeredCrossing (a b c d x y : ℝ) :
    (a+x)+(b+y)-(c+x)-(d+y)=a+b-c-d := by ring

theorem solvedPath {G : Type} [Group G] (l r w : G) :
    l*(l⁻¹*w*r⁻¹)*r=w := by simp [mul_assoc]

theorem solvedReversePath {G : Type} [Group G] (l r w : G) :
    l*(r*w⁻¹*l)⁻¹*r=w := by simp [mul_assoc]

theorem cutTail (n v h m : ℝ) (hm : m*h=1) :
    n*h*(m^4+m^2*v)=n*(m^3+m*v) := by
  linear_combination n*(m^3+m*v)*hm

theorem areaSaving (t m b : ℝ) (hm : m*t=1) (hb : b=t^2) :
    b*(m^3+m^2)=1+m := by
  rw [hb]
  linear_combination (1+m)*(t*m+1)*hm

theorem swapReciprocal (a b c d : ℝ) (ha : a ≠ 0) (hb : b ≠ 0)
    (hc : c ≠ 0) (hd : d ≠ 0) :
    1/(a*b/(c*d))=c*d/(a*b) := by field_simp

theorem positivePartComparison (x y t : ℝ) (h : x ≤ y) (ht : y ≤ t) (h0 : 0 ≤ t) :
    max x 0 ≤ t := max_le (h.trans ht) h0


-- FD58–62. Capped affinity and a finite mixture.
theorem capExcess (s u : ℝ) :
    s-min s u=max (s-u) 0 := by
  rcases le_total s u with h | h
  · rw [min_eq_left h, max_eq_right (sub_nonpos.mpr h), sub_self]
  · rw [min_eq_right h, max_eq_left (sub_nonneg.mpr h)]

theorem rootCompare (x y : ℝ) (hy : 0 ≤ y) (h : x^2 ≤ y^2) : x ≤ y := by
  nlinarith

theorem capLipschitz (x y r s t k : ℝ)
    (hx : 0 ≤ x) (hxy : x ≤ y) (hs : 0 ≤ s) (hk : 0 ≤ k)
    (ha : s^2=x*r) (hb : t^2=y*r) :
    min t (k*y) ≤ min s (k*x)+k*(y-x) := by
  rcases le_total (k*x) s with h | h
  · rw [min_eq_right h]
    linarith [min_le_right t (k*y)]
  rw [min_eq_left h]
  rcases hx.eq_or_lt with dx | px
  · rw [← dx, sub_zero]
    linarith [min_le_right t (k*y)]
  have pr : r ≤ k*s := by
    have hh : x*r ≤ x*(k*s) := by nlinarith [mul_le_mul_of_nonneg_right h hs]
    exact le_of_mul_le_mul_left hh px
  apply le_trans (min_le_left _ _)
  apply rootCompare _ _ (add_nonneg hs (mul_nonneg hk (sub_nonneg.mpr hxy)))
  nlinarith [mul_le_mul_of_nonneg_left pr (sub_nonneg.mpr hxy),
    sq_nonneg (k*(y-x)), mul_nonneg (mul_nonneg hk hs) (sub_nonneg.mpr hxy)]

theorem capSuperadditive (p q r s x y z k : ℝ)
    (hp : 0 ≤ p) (hq : 0 ≤ q) (hr : 0 ≤ r) (hs : 0 ≤ s) (hz : 0 ≤ z)
    (hx : x^2=p*r) (hy : y^2=q*s) (ht : z^2=(p+q)*(r+s)) :
    min x (k*p)+min y (k*q) ≤ min z (k*(p+q)) := by
  have a : (2*x*y)^2 ≤ (p*s+q*r)^2 := by
    rw [mul_pow, mul_pow, hx, hy]
    linarith [sq_nonneg (p*s-q*r)]
  have b := rootCompare _ _ (add_nonneg (mul_nonneg hp hs) (mul_nonneg hq hr)) a
  have c : x+y ≤ z := by
    apply rootCompare _ _ hz
    nlinarith
  apply le_min
  · linarith [min_le_left x (k*p), min_le_left y (k*q)]
  · linarith [min_le_right x (k*p), min_le_right y (k*q)]

theorem capMass (p s k : ℝ) (hp : 0 ≤ p) (h : s ≤ k) :
    min (p*s) (k*p)=p*s :=
  min_eq_left (by nlinarith)

theorem wasteLargeAtoms (s : ℝ) (h : 2 ≤ s) :
    s^2*(s-2) ≤ (s^2-1)^2 := by
  have t : 4 ≤ s^2 := by nlinarith
  nlinarith [mul_nonneg (sq_nonneg s) (show 0 ≤ s^2-s by nlinarith)]

theorem convexTangent (s t : ℝ) (hs : 0 ≤ s) (ht : 0 ≤ t) :
    3*s*t^2-s^3 ≤ 2*t^3 := by
  linarith [mul_nonneg (show 0 ≤ 2*t+s by linarith) (sq_nonneg (t-s))]

theorem mixtureFloor {ι : Type} (a : Finset ι) (t : ι → ℝ) (s X : ℝ)
    (hn : (a.card : ℝ)*s^2=X)
    (hm : ∑ i ∈ a, (t i)^2=X)
    (ht : ∀ i ∈ a, 0 ≤ t i) (hs : 0 ≤ s) :
    s*X ≤ ∑ i ∈ a, (t i)^3 := by
  have h := Finset.sum_le_sum (s := a)
    (fun i hi => convexTangent s (t i) hs (ht i hi))
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum,
      Finset.sum_const, nsmul_eq_mul, hm] at h
  linarith [congrArg (fun y : ℝ => y*s) hn]

theorem affinityLower (a b c d e k : ℝ)
    (h : a ≥ b-k*e) (h1 : c ≤ b) (h2 : d ≤ c) :
    d-k*e ≤ a := by linarith

theorem excessBound (s a b c u : ℝ) (ha : a ≤ s+c)
    (hb : 1-u ≤ b) : a-b ≤ s-1+c+u := by linarith

theorem averageExcess {ι : Type} (a : Finset ι) (u v : ι → ℝ) (s : ℝ)
    (h : s ≤ ∑ i ∈ a, u i) :
    max (s-∑ i ∈ a, v i) 0 ≤ ∑ i ∈ a, max (u i-v i) 0 := by
  apply max_le
  · apply le_trans (sub_le_sub h (le_refl _))
    rw [← Finset.sum_sub_distrib]
    exact Finset.sum_le_sum fun _ _ => le_max_left _ _
  · exact Finset.sum_nonneg fun _ _ => le_max_right _ _

theorem sumRoot {ι : Type} (a : Finset ι) (u : ι → ℝ) (s : ℝ)
    (hu : ∀ i ∈ a, 0 ≤ u i) (h : s^2=∑ i ∈ a, (u i)^2) :
    s ≤ ∑ i ∈ a, u i := by
  apply rootCompare _ _ (Finset.sum_nonneg hu)
  rw [h, sq, Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  rw [sq]
  exact mul_le_mul_of_nonneg_right (Finset.single_le_sum hu hi) (hu i hi)

theorem centerWeight (r k : ℝ) (h : r^2=8) : 8*k=r*(k*r) := by
  linear_combination -k*h

-- FD63–69. Lower and upper events, including one-column versions.
theorem crossingTail (x t k : ℝ) (hk : k*t ≤ x/2) :
    x/2 ≤ max (x-k*t) 0 := by linarith [le_max_left (x-k*t) 0]

theorem trueTail (a b u k : ℝ) (h : k+u < a) (hz : 0 ≤ b) :
    b*u ≤ b*max (a-k) 0 := by
  exact mul_le_mul_of_nonneg_left (by linarith [le_max_left (a-k) 0]) hz

theorem oneColumnThreshold (a b u v : ℝ) (ha : u ≤ a) (hb : b ≤ v)
    (hu : 0 ≤ u) (hp : 0 < b) (hv : 0 < v) :
    u/v ≤ a/b := by
  rw [div_le_div_iff₀ hv hp]
  exact mul_le_mul ha hb hp.le (hu.trans ha)

theorem twoRootThreshold (x y t : ℝ) (ht : 0 ≤ t) (hx : t ≤ x)
    (hy : t ≤ y) : t^2 ≤ x*y := by
  rw [sq]
  exact mul_le_mul hx hy ht (ht.trans hx)

theorem exactThreshold (x z k q : ℝ) (hz : 0 < z) (hx : 0 < x)
    (hk : 0 < k) (hq : 0 < q) :
    (x/(k+q/z)^2)/(4*q^2/(x*z^2))=x^2*z^2/(4*q^2*(k+q/z)^2) := by
  field_simp

theorem thresholdQuartic (k q z : ℝ) (hk : 0 ≤ k) (hq : 0 ≤ q)
    (hz : 0 < z) (hu : z ≤ 1) :
    z^2*(k+q/z)^2 ≤ (k+q)^2 := by
  rw [← mul_pow, mul_add, mul_div_cancel₀ _ hz.ne']
  have h : k*z ≤ k := by nlinarith
  nlinarith [mul_nonneg (show 0 ≤ k+q+(z*k+q) by positivity)
    (show 0 ≤ k+q-(z*k+q) by linarith)]

theorem twoRootFailure (a b c d z r : ℝ) (ha : a ≤ z) (hb : b ≤ z)
    (hc : c ≤ z+r) (hd : d ≤ z+r) :
    a+b+c+d ≤ 4*z+2*r := by linarith

theorem thetaWitness (u v t : ℝ) (hu : 0 ≤ u) (ht : 1-v ≤ t) :
    u*(1-v) ≤ u*t := mul_le_mul_of_nonneg_left ht hu

theorem cycleLower (a b n : ℝ) (hn : 0 ≤ n) (h : a ≥ 4*b) :
    2*n*b ≤ n*a/2 := by nlinarith

theorem inverseTail (s k : ℝ) (hs : 1 < s) (hk : 1 ≤ k) :
    1/2 ≤ (1- k/(2*s*k)) := by
  have h : k/(2*s*k)=1/(2*s) := by field_simp
  rw [h]
  have h1 : 1/(2*s) ≤ (1:ℝ)/2 := by
    rw [div_le_div_iff₀ (by positivity) (by norm_num)]
    linarith
  linarith


-- FD70–77. Quarter steps, the common center and direction of the upper bound.
theorem normalizedPair (a b c d p q : ℝ)
    (hp : p ≠ 0) (hq : q ≠ 0) :
    (a*b)*(c*d)/(p*q)=(a*c/p)*(b*d/q) := by field_simp

theorem wholeCirclePair (a b c d f u v : ℝ)
    (ha : a ≠ 0) (hb : b ≠ 0) (hf : f ≠ 0)
    (hu : u ≠ 0) (hv : v ≠ 0) :
    (a*b*c*d/f)/((a*u/f)*(b*v/f))=f*c*d/(u*v) := by field_simp

theorem singleSignAverage (x y u v : ℝ) :
    ((x+u)*(y+v)+(x-u)*(y-v))/2=x*y+u*v := by ring

theorem sharedSignDifference (x y u v : ℝ) :
    ((x+u)*(y+v)+(x-u)*(y-v))/2-
    ((x+u)+(x-u))*((y+v)+(y-v))/4=u*v := by ring

theorem diagonalCancellation (a b c d x y z w : ℝ) :
    (a+x+y)+(b+z+w)-(c+x+w)-(d+z+y)=a+b-c-d := by ring

theorem meanCancellation (p q x y z : ℝ)
    (hp : p=x-y) (hq : q=z-x) :
    p+q=z-y := by linarith

theorem slabDirection (a b d h k r : ℝ) (ha : h ≤ 2*d+r)
    (hd : d ≤ 2*(b-a)) (hk : k ≤ h) : k ≤ 4*(b-a)+r := by linarith

theorem sharedMinimum (x y a b m : ℝ)
    (hm : m ≤ x) (hx : x ≤ m+b) (hy : y ≤ b+2*a)
    (h : 0 ≤ y) (ha : 0 ≤ a) :
    |2*(x-y)-2*m| ≤ 2*b+4*a := by
  rw [abs_le]
  constructor <;> linarith

theorem quarterTrace {R : Type} [Ring R] (a : R) :
    (a*a)*(a*a)=a^4 := by noncomm_ring

theorem quarterRecover (p u v : ℝ) (hu : u^2=p) (hv : v^2=u) :
    v^4=p := by rw [show 4=2*2 by norm_num, pow_mul, hv, hu]

theorem jointLift (p q : ℝ) (h : q=p/8) : p=8*q := by linarith

-- FD78–80. Strictly positive finite examples and physical control arithmetic.
theorem twoCenterTable (a b : ℝ) :
    ((a+b)/2)^2+((a-b)/2)^2=(a^2+b^2)/2 := by ring

theorem antipodalCollision :
    (80/41 : ℝ)^2+(18/41)^2=2^2+(0:ℝ)^2 ∧
    (80/41 : ℝ)/4>18/41 ∧
    (16:ℝ)-(80/41)^2>1-(18/41)^2 := by norm_num

theorem offDiagonalSquareRoot (x y d a : ℝ)
    (hx : x^2=d+a) (hy : y^2=d-a) :
    (x-y)*(x^3-y^3)/4=(d^2+a^2-d*x*y)/2 := by
  have h : x^4=(d+a)^2 := by rw [show 4=2*2 by norm_num, pow_mul, hx]
  have k : y^4=(d-a)^2 := by rw [show 4=2*2 by norm_num, pow_mul, hy]
  linear_combination h/4+k/4-x*y*hx/4-x*y*hy/4

theorem rankOneProduct {R : Type} [CommRing R] (a b p : R) (hp : p*p=p) :
    (a+(1-a)*p)*(b+(1-b)*p)=a*b+(1-a*b)*p := by
  linear_combination (1-a)*(1-b)*hp

theorem traceDifference (u v p q : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2=p*q*u*v*(u-v)^2 := by ring

theorem rankOneHeat (r n : ℝ) :
    (1+n*r)*(1+n*r^3)-(1+n*r^2)^2=n*r*(1-r)^2 := by ring

theorem rankOneDefect (r n : ℝ) :
    (1+n)*(1+n*r^2)-(1+n*r)^2=n*(1-r)^2 := by ring

theorem rarePair (c x y : ℝ) (hc : c ≠ 0) (hx : x ≠ 0) (hy : y ≠ 0) :
    ((1+c*x^2)^2*(1+c*y^2)^2)/((c*x*y)^2*(c*x*y)^2) =
      ((1+1/(c*x^2))*(1+1/(c*y^2)))^2 := by
  field_simp
  ring

theorem eighthWindow (n : ℝ) (hn : n ≠ 0) :
    (n/(1/n))^4=n^8 := by field_simp

theorem fluxShapeRatio :
    ((1:ℝ)/1)^3 * (1/3)^3 / ((1/2)^3)^2=64/27 := by norm_num

theorem magneticMismatch (x y : ℝ) (h : x ≠ y) :
    4*x*y < (x+y)^2 := by nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr h)]

theorem conformalOrdinary (u v p q : ℝ) (hu : 0 < u) (hv : 0 < v)
    (hp : 0 < p) (hq : 0 < q) (hd : u ≠ v) :
    (p*u^2+q*v^2)^2 < (p*u+q*v)*(p*u^3+q*v^3) := by
  rw [← sub_pos, traceDifference]
  exact mul_pos (by positivity) (sq_pos_of_ne_zero (sub_ne_zero.mpr hd))

theorem formalZero : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem fixedThickness (x y a : ℝ) (ha : 0 < a) (h : y < x) :
    y*a < x*a := mul_lt_mul_of_pos_right h ha

-- FD65a–b. Low crossing bound and the phase-independent matching budget.
theorem twoRootArithmetic (a b : ℝ) :
    2*a^3*b^3 ≤ a^4*b^2+a^2*b^4 := by
  linarith [mul_nonneg (mul_nonneg (sq_nonneg a) (sq_nonneg b))
    (sq_nonneg (a-b))]

theorem twoCrossCut (x y z t : ℝ)
    (hz : 0 ≤ z) (ht : 0 ≤ t) :
    2*x^3*y^3*(z*t) ≤ (x^4*y^2+x^2*y^4)*(z*t) :=
  mul_le_mul_of_nonneg_right (twoRootArithmetic x y) (mul_nonneg hz ht)

theorem crossingCauchy {ι : Type} (s : Finset ι) (p x y : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    2*(∑ i ∈ s, p i * (x i*y i)) ≤
      (∑ i ∈ s, p i * (x i)^2)+(∑ i ∈ s, p i * (y i)^2) := by
  rw [Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro i hi
  linarith [mul_nonneg (hp i hi) (sq_nonneg (x i-y i))]

theorem cutExcess (h x p k : ℝ) (hc : k*p ≤ h*x/2) :
    h*x ≤ 2*max (h*x-k*p) 0 := by
  linarith [le_max_left (h*x-k*p) 0]

theorem manyMatch (c x y n u : ℝ) (hn : 0 ≤ n)
    (hx : x ≤ u) (hy : y ≤ c*n) :
    x*n ≤ u*n ∧ y+2*n*x ≤ c*n+2*n*u := by
  constructor <;> nlinarith

-- FD76a–k. Residual bounds for the square root and the real oblique seam.
theorem squareResidual {R : Type} [Ring R] (a b : R) :
    a*a-b*b=a*(a-b)+(a-b)*b := by noncomm_ring

theorem rootDiagonal (a b d : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h : d=a-b) : d^4 ≤ (d*(a+b))^2 := by
  linarith [show 0 ≤ d^2*a*b by positivity,
    show d^4=d^2*(a-b)^2 by rw [h]; ring]

theorem squareFourthSum {ι : Type} (s : Finset ι) (a b d : ι → ℝ)
    (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (h : ∀ i ∈ s, d i=a i-b i) :
    (∑ i ∈ s, (d i)^4) ≤ ∑ i ∈ s, (d i*(a i+b i))^2 := by
  exact Finset.sum_le_sum fun i hi => rootDiagonal _ _ _ (ha i hi) (hb i hi) (h i hi)

theorem rootTraceBound (u b d tau t r : ℝ) (hu : u ≤ tau) (hd : b-r*t ≤ d) :
    u+b-2*d ≤ tau-b+2*r*t := by linarith

theorem residualGap (e f d : ℝ) (hd : 0 < d) (he : 0 ≤ e) (hf : 0 ≤ f)
    (h : d*f^2 ≤ f*e) : f ≤ e/d := by
  rw [le_div_iff₀ hd]
  rcases hf.eq_or_lt with a | a
  · rw [← a, zero_mul]
    exact he
  exact le_of_mul_le_mul_left (by nlinarith) a

theorem spectralRetention (d e w : ℝ) (h : d-e ≤ w) (k : 2*w < d) :
    d ≤ 2*e := by linarith

theorem positiveContraction (l u x y : ℝ) (hl : l ≤ x) (hu : x ≤ u) :
    |x-max l (min y u)| ≤ |x-y| := by
  rcases le_total y l with h | h
  · rw [min_eq_left (h.trans (hl.trans hu)), max_eq_left h,
      abs_of_nonneg (sub_nonneg.mpr hl), abs_of_nonneg (sub_nonneg.mpr (h.trans hl))]
    linarith
  rcases le_total y u with t | t
  · rw [min_eq_left t, max_eq_right h]
  rw [min_eq_right t, max_eq_right (hl.trans hu),
    abs_of_nonpos (sub_nonpos.mpr hu), abs_of_nonpos (sub_nonpos.mpr (hu.trans t))]
  linarith

theorem twoPairMass (u v l r : ℝ)
    (hu : l^4 ≤ u) (hv : l^4 ≤ v) (k : u ≤ r^4) (h : v ≤ r^4) :
    l^8 ≤ u*v ∧ u*v ≤ r^8 := by
  have pu : 0 ≤ u := le_trans (by positivity) hu
  have pv : 0 ≤ v := le_trans (by positivity) hv
  rw [show 8=4*2 by norm_num, pow_mul, pow_mul, sq, sq]
  exact ⟨mul_le_mul hu hv (by positivity) pu, mul_le_mul k h pv (by positivity)⟩

theorem truncatedLower (p q x y l u k : ℝ) (hk : 0 ≤ k)
    (hp : l*p ≤ x) (hq : y ≤ u*q) :
    max (l*p-(k*u)*q) 0 ≤ max (x-k*y) 0 := by
  apply max_le_max _ le_rfl
  nlinarith

theorem logSlack (p h l s m : ℝ) (hl : 0 ≤ l) (hp : h-s*m ≤ p) :
    l*(h-s*m) ≤ l*p := mul_le_mul_of_nonneg_left hp hl

theorem sortedCrossing (x y u v k : ℝ) (hu : 0 < u) (hv : 0 < v) :
    k*(y/v) < x/u ↔ 0 < x*v-k*u*y := by
  rw [← mul_div_assoc, div_lt_div_iff₀ hv hu]
  constructor <;> intro h <;> linarith

theorem logarithmRatio (x a : ℝ) (hx : 1 ≤ x) (h : x ≤ 2)
    (ha : a=(x-1)/(x+1)) : 0 ≤ a ∧ a ≤ 1/3 := by
  rw [ha]
  constructor
  · exact div_nonneg (by linarith) (by linarith)
  rw [div_le_iff₀ (by linarith : 0 < x+1)]
  linarith

theorem halfSeam {R : Type} [Ring R] (x y : R) :
    (x+y)*(x-y) = x*x-y*y+(y*x-x*y) := by noncomm_ring

theorem seamTilt (a b x z : ℝ) (hb : b ≠ 0) (hz : z ≠ 0) :
    (x*b/z)*(a/b)=x*a/z := by field_simp

theorem seamDenominator (a b : ℝ) :
    (a/b)⁻¹=b/a := by rw [inv_div]

theorem twistedTwoSteps {G : Type} [Group G] (j x : G) (h : j*j=1) :
    j*(j*x)=x := by rw [← mul_assoc, h, one_mul]

-- FD76l and FD78a–b. KL splitting and the full eight-element obstruction.
theorem informationSplit (p q s t f d : ℝ)
    (h : p ≤ 4*s-f) (k : f-2*d ≤ q) (h1 : t ≤ p-2*q) :
    t ≤ 4*s+4*d-3*f := by linarith

theorem reverseMainTerm (x q i r z c : ℝ)
    (hi : i ≤ x+c) (h : 4*(x-q)-z ≤ 2*(i+r)) :
    x-2*q-c-z/2 ≤ r := by linarith

theorem reflectionAction {R : Type} [Ring R] (p : R) (h : p*p=p) :
    (2*p-1)*(2*p-1)=1 := by
  calc
    _ = 4*(p*p)-4*p+1 := by noncomm_ring
    _ = _ := by rw [h]; noncomm_ring

theorem simultaneousInsert {R : Type} [Ring R] (p a b d : R)
    (h : p*p=1) (k : p*d=d*p) :
    (p*a*p)*d*(p*b*p)=p*(a*d*b)*p := by
  calc
    _ = p*a*(p*d)*p*b*p := by noncomm_ring
    _ = p*a*d*(p*p)*b*p := by rw [k]; noncomm_ring
    _ = _ := by rw [h]; noncomm_ring

theorem positiveGenerator : (3:ℕ)*15^7>17^7 := by norm_num

theorem generatorDiagonal : (12:ℝ)>1-1/256 := by norm_num

theorem separateLogBounds (x y : ℝ)
    (hx : 273130/100000 < x) (hy : y < 273108/100000) :
    22/100000 < x-y := by linarith

theorem separateThetaBounds (x y : ℝ)
    (hx : 56334/100000 < x) (hy : y < 56317/100000) :
    17/100000 < x-y := by linarith

-- FD68a. The capped tangent does not require a bound on each orbit mass.
theorem cappedTangent (t s k : ℝ) (ht : 0 ≤ t) (hs : 0 ≤ s) (h : 3*s ≤ 2*k) :
    3*s*t^2-s^3 ≤ 2*t^2*min t k := by
  rcases le_total t k with h1 | h1
  · rw [min_eq_left h1]
    linarith [convexTangent s t hs ht]
  rw [min_eq_right h1]
  linarith [mul_le_mul_of_nonneg_right h (sq_nonneg t), show 0 ≤ s^3 by positivity]

theorem cappedFloor {ι : Type} (a : Finset ι) (t : ι → ℝ) (s k X : ℝ)
    (hn : (a.card : ℝ)*s^2 ≤ X)
    (hm : ∑ i ∈ a, (t i)^2=X) (ht : ∀ i ∈ a, 0 ≤ t i)
    (hs : 0 ≤ s) (hk : 3*s ≤ 2*k) :
    s*X ≤ ∑ i ∈ a, (t i)^2*min (t i) k := by
  have h := Finset.sum_le_sum (s := a)
    (fun i hi => cappedTangent (t i) s k (ht i hi) hs hk)
  simp_rw [mul_assoc (2:ℝ)] at h
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum,
      Finset.sum_const, nsmul_eq_mul, hm] at h
  linarith [mul_le_mul_of_nonneg_right hn hs]

#print axioms commutator
#print axioms bochnerStep
#print axioms bochnerSwap
#print axioms unitDifference
#print axioms bochnerAbsorb
#print axioms fourthFromSecond
#print axioms localNorm
#print axioms patchProduct
#print axioms patchLaplacian
#print axioms crossFourth
#print axioms twoFourth
#print axioms realEdgeDifference
#print axioms hodgeBlock
#print axioms hodgeSum
#print axioms weakBlock
#print axioms projectionSum
#print axioms leftVelocity
#print axioms determinantLinear
#print axioms resolvent
#print axioms massTrace
#print axioms massTraceExact
#print axioms massCauchy
#print axioms rankBudget
#print axioms highTail
#print axioms highQuadratic
#print axioms quarticCut
#print axioms steinCoefficient
#print axioms contraction
#print axioms referenceOnly
#print axioms forwardBackward
#print axioms commonRotation
#print axioms massCancellation
#print axioms relativeLogDet
#print axioms signedTrace
#print axioms entropySum
#print axioms conjugateTrace
#print axioms weightPair
#print axioms symmetricWeight
#print axioms hessianLower
#print axioms completeSquare
#print axioms centeredCrossing
#print axioms solvedPath
#print axioms solvedReversePath
#print axioms cutTail
#print axioms areaSaving
#print axioms swapReciprocal
#print axioms positivePartComparison
#print axioms capExcess
#print axioms rootCompare
#print axioms capLipschitz
#print axioms capSuperadditive
#print axioms capMass
#print axioms wasteLargeAtoms
#print axioms convexTangent
#print axioms mixtureFloor
#print axioms affinityLower
#print axioms excessBound
#print axioms averageExcess
#print axioms sumRoot
#print axioms centerWeight
#print axioms crossingTail
#print axioms trueTail
#print axioms oneColumnThreshold
#print axioms twoRootThreshold
#print axioms exactThreshold
#print axioms thresholdQuartic
#print axioms twoRootFailure
#print axioms thetaWitness
#print axioms cycleLower
#print axioms inverseTail
#print axioms normalizedPair
#print axioms wholeCirclePair
#print axioms singleSignAverage
#print axioms sharedSignDifference
#print axioms diagonalCancellation
#print axioms meanCancellation
#print axioms slabDirection
#print axioms sharedMinimum
#print axioms quarterTrace
#print axioms quarterRecover
#print axioms jointLift
#print axioms twoCenterTable
#print axioms antipodalCollision
#print axioms offDiagonalSquareRoot
#print axioms rankOneProduct
#print axioms traceDifference
#print axioms rankOneHeat
#print axioms rankOneDefect
#print axioms rarePair
#print axioms eighthWindow
#print axioms fluxShapeRatio
#print axioms magneticMismatch
#print axioms conformalOrdinary
#print axioms formalZero
#print axioms fixedThickness
#print axioms twoRootArithmetic
#print axioms twoCrossCut
#print axioms crossingCauchy
#print axioms cutExcess
#print axioms manyMatch
#print axioms squareResidual
#print axioms rootDiagonal
#print axioms squareFourthSum
#print axioms rootTraceBound
#print axioms residualGap
#print axioms spectralRetention
#print axioms positiveContraction
#print axioms twoPairMass
#print axioms truncatedLower
#print axioms logSlack
#print axioms sortedCrossing
#print axioms logarithmRatio
#print axioms halfSeam
#print axioms seamTilt
#print axioms seamDenominator
#print axioms twistedTwoSteps
#print axioms informationSplit
#print axioms reverseMainTerm
#print axioms reflectionAction
#print axioms simultaneousInsert
#print axioms positiveGenerator
#print axioms generatorDiagonal
#print axioms separateLogBounds
#print axioms separateThetaBounds
#print axioms cappedTangent
#print axioms cappedFloor

end Drape185
