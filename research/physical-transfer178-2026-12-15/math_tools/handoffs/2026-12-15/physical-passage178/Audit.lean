import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/- Passage 178. Only the real scalar and finite-sum statements below are formal.
   There are no analytic or lattice imports beyond these finite identities. -/
namespace Passage178
open Finset

section Wilson

theorem variationalIdentity (x a u : ℝ) (h : 0 ≤ x) :
    (a-u)^2+x*u^2 = x*a^2/(1+x)+(1+x)*(u-a/(1+x))^2 := by
  have hp : 0 < 1+x := by linarith
  field_simp
  ring

theorem orderedSwap (p q : ℝ) : p-q-(q-p)=2*(p-q) := by ring

theorem localVelocity (a b c : ℝ) (h : 0 < a^2+b^2+c^2) :
    a/(a^2+b^2+c^2)*a+b/(a^2+b^2+c^2)*b+c/(a^2+b^2+c^2)*c=1 := by
  field_simp

theorem inverseDerivative (r dr u du : ℝ) (hu : 0 < u) :
    dr/u-r*du/u^2=(dr*u-r*du)/u^2 := by
  field_simp

theorem scoreCurvature (p d t r : ℝ) (hp : 0 < p) :
    (p*(t-r))/p-((-p*d)/p)^2=t-d^2-r := by
  field_simp
  ring

theorem logFloor (var rd c : ℝ) (hv : 0 ≤ var) (hr : rd ≤ c) :
    -c ≤ var-rd := by linarith

theorem forceAverage {ι : Type*} (s : Finset ι) (f : ι → ℝ) (u : ℝ)
    (hu : 0 < u) (h : ∑ i ∈ s, (f i)^2 = u) :
    (∑ i ∈ s, (f i/u)*f i) = 1 := by
  have eq : (∑ i ∈ s, (f i/u)*f i) = (∑ i ∈ s, (f i)^2)/u := by
    rw [div_eq_mul_inv, Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro i _
    ring
  rw [eq, h, div_self hu.ne']

theorem conditionalAbsorption (p a b c g : ℝ) (hp : 0 < p)
    (ha : a ≤ p) (hc : 0 ≤ c) (he : g ≤ c*a) (h : p*b ≤ c*p+g) :
    b ≤ 2*c := by
  apply (mul_le_mul_iff_right₀ hp).mp
  nlinarith [mul_le_mul_of_nonneg_left ha hc]

theorem tiltBound (b t v c : ℝ) (_hb : 0 < b) (ht : 0 ≤ t)
    (ht' : t*b ≤ c) (hv : v ≤ b) : t*v ≤ c := by
  nlinarith [mul_le_mul_of_nonneg_left hv ht]

theorem shiftedLogRatio (l u v : ℝ) : -l*(u+v)-(-l*u) = -l*v := by ring

theorem tailFourth (r t : ℝ) (h : t^2 ≤ r^2) : r^2*t^2 ≤ r^4 := by
  nlinarith only [mul_le_mul_of_nonneg_right h (sq_nonneg r)]

theorem openLayer (l h v : ℝ) (hv : 0 < v) (hl : l < h) :
    6*v*(1-h)<6*v*(1-l) := by nlinarith

theorem adjointDerivative (p d q e f df : ℝ) :
    -( (-p*d)*q*f-p*(-q*e)*f+p*q*df) = p*q*((d-e)*f-df) := by ring

theorem bracketAtPartner (bk bl fk fl : ℝ) :
    fl*bk-fk*bl=bl*(-fk)-bk*(-fl) := by ring

theorem wedgeGram (a b c x y z : ℝ) :
    (a*y-b*x)^2+(a*z-c*x)^2+(b*z-c*y)^2 =
      (a^2+b^2+c^2)*(x^2+y^2+z^2)-(a*x+b*y+c*z)^2 := by ring

theorem mixedLower (a x y z : ℝ) :
    x^2+y^2+z^2 ≤
      (2+a^2)*(x^2+y^2+z^2)-(x^2+y^2+(a*z)^2) := by
  nlinarith only [sq_nonneg (a*x), sq_nonneg (a*y), sq_nonneg z]

theorem pairVelocity (a b c d : ℝ) (ha : a*c = 1) (hb : b*d = 1) :
    a*b*(d-c)=a-b := by
  calc
    _ = a*(b*d)-b*(a*c) := by ring
    _ = _ := by rw [ha,hb]; ring

theorem derivativeOneCross (a b x y v : ℝ) :
    b*(a*x*v)-a*(b*y*v)=a*b*v*(x-y) := by ring

theorem derivativeAngular (a b x v : ℝ) :
    b*(a*x*v)-a*(b*x*v)=0 := by ring

theorem tailLow (x n : ℝ) (hx : 0 ≤ x) (hn : 0 < n) :
    (x+1/n)⁻¹ ≤ n := by
  have hp : 0 < x+1/n := add_pos_of_nonneg_of_pos hx (one_div_pos.mpr hn)
  rw [← one_div]
  apply (div_le_iff₀ hp).mpr
  have he : n*(1/n)=1 := by field_simp
  nlinarith [mul_nonneg hn.le hx]

end Wilson

section Currents

theorem signedCurrent (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    (a-b)^2 ≤ (a+b)^2 := by nlinarith [mul_nonneg ha hb]

theorem budgetStep (q t g : ℝ) (hq : 0 ≤ q) (hg : 0 ≤ g)
    (ht : g ≤ t) : q*g^2 ≤ q*t*g := by
  nlinarith only [mul_le_mul_of_nonneg_left ht (mul_nonneg hq hg)]

theorem budgetLimit (a b n : ℝ) (ha : 0 ≤ a) (hn : 0 ≤ n)
    (hb : b ≤ a) (h : a^2 ≤ 2*n*b) : a ≤ 2*n := by
  by_cases h0 : a = 0
  · linarith
  have hp : 0 < a := lt_of_le_of_ne ha (Ne.symm h0)
  apply (mul_le_mul_iff_right₀ hp).mp
  nlinarith [mul_le_mul_of_nonneg_left hb hn]

theorem tangentBound (q a x : ℝ) (hq : 0 < q) :
    2*x*a-x^2*q ≤ a^2/q := by
  apply (le_div_iff₀ hq).mpr
  nlinarith only [sq_nonneg (a-q*x)]

theorem weightedCost {ι : Type*} (s : Finset ι) (a q : ι → ℝ)
    (hq : ∀ i ∈ s, 0 < q i) (m : ℝ) (hm : 0 < m)
    (h : ∑ i ∈ s, q i ≤ m) :
    (∑ i ∈ s, a i)^2/m ≤ ∑ i ∈ s, (a i)^2/q i := by
  let z := (∑ i ∈ s, a i)/m
  have hb : (∑ i ∈ s, (2*z*a i-z^2*q i)) ≤ ∑ i ∈ s, (a i)^2/q i := by
    exact Finset.sum_le_sum fun i hi => tangentBound _ _ _ (hq i hi)
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum] at hb
  have up := mul_le_mul_of_nonneg_left h (sq_nonneg z)
  have eq : (∑ i ∈ s, a i)^2/m =
      2*z*(∑ i ∈ s, a i)-z^2*m := by
    dsimp [z]
    field_simp
    ring
  rw [eq]
  linarith

theorem endpointDensity (a b p : ℝ) (ha : -p ≤ a ∧ a ≤ p)
    (hb : -p ≤ b ∧ b ≤ p) : -2*p ≤ b-a ∧ b-a ≤ 2*p := by
  constructor <;> linarith

theorem endpointMass (j : ℝ) (hj : 0 ≤ j) (hb : j ≤ 2) :
    j^2 ≤ 2*j := by nlinarith

theorem lowerDensityStrip (u v a : ℝ) (hv : 0 ≤ v) (hu : u ≤ a) :
    u*v ≤ a*v := mul_le_mul_of_nonneg_right hu hv

theorem currentDerivative (j f d e : ℝ) :
    (d-e)*f-(-j+(d-e)*f)=j := by ring

theorem currentSquare (j d e f : ℝ) :
    (-j+(d-e)*f)^2 ≤ 2*j^2+4*(d^2+e^2)*f^2 := by
  nlinarith only [sq_nonneg (j+(d-e)*f), sq_nonneg ((d+e)*f)]

theorem currentSplit (a b x y r t f j : ℝ) :
    f*((a+x+r)-(b+y+t))-(-j+(a-b)*f)=j+f*(x-y)+f*(r-t) := by ring

theorem resolventScale (x n : ℝ) (hx : 0 ≤ x) (hn : 0 < n) :
    1/(1+n*x)=(1/n)/(x+1/n) := by
  have hp : 0 < 1+n*x := by nlinarith
  have hq : 0 < x+1/n := add_pos_of_nonneg_of_pos hx (one_div_pos.mpr hn)
  field_simp
  ring

theorem resolventDifference (g u w z : ℝ) (h : g=(1+z)*w) (a : ℝ) :
    u*g-a*w=(u-a)*w+z*u*w := by rw [h]; ring

theorem resolventEstimate (z u w a : ℝ) (hz : 0 ≤ z) :
    ((u-a)*w+z*u*w)^2 ≤ ((u-a)^2+z*u^2)*((1+z)*w^2) := by
  nlinarith only [mul_nonneg hz (sq_nonneg (a*w))]

theorem productDecorrelation (a b c d : ℝ) :
    (a-b)*(c-d)=a*c+b*d-a*d-b*c := by ring

theorem signalOrientation (a b c d e f : ℝ) :
    (b-d)-(a-c)+(e+f)=b-a-d+c+e+f := by ring

theorem fluxBias (h d dbar : ℝ) : h*dbar-h*d = -h*(d-dbar) := by ring

theorem minorityScale (k q : ℝ) (hk : 0 < k) :
    (1/k)^2*(k^2*q)=q := by field_simp

theorem fourPointLoss (a : ℝ) (ha : 0 ≤ a) (hb : a ≤ 4) :
    a^2 ≤ 4*a := by nlinarith

theorem replaceError (a b : ℝ) : a^2 ≤ 2*(a-b)^2+2*b^2 := by
  nlinarith [sq_nonneg (a-2*b)]

theorem spectrumTail (x t n : ℝ) (ht : 0 < t) (hx : t ≤ x) (hn : 0 < n) :
    (x+1/n)⁻¹ ≤ 1/t := by
  rw [← one_div]
  have h0 : 0 < 1/n := one_div_pos.mpr hn
  have h1 : 0 < x+1/n := by linarith
  apply (div_le_div_iff₀ h1 ht).mpr
  linarith

end Currents


section Boxes

theorem blockUnroll (k m M g : ℝ) (hm : 0 < m) (hM : 0 < M) :
    (k/M)^2*g=m*(k/M)*(k/(m*M)*g) := by field_simp

theorem blockMass (K g r n : ℝ) (_hK : 0 ≤ K)
    (h : K*g ≤ r) (hh : r ≤ n) : K*g ≤ n := le_trans h hh

theorem halfMany (w x y : ℝ) (hw : 0 < w)
    (hx : w*x ≤ y) : x ≤ y/w := by
  apply (le_div_iff₀ hw).mpr
  linarith

theorem blockPrice (q k m M c : ℝ) (hm : 0 < m) (hM : 0 < M)
    (hk : 0 ≤ k) (h : k/(m*M)*q ≤ c) :
    (k/M)^2*q ≤ m*(k/M)*c := by
  rw [blockUnroll k m M q hm hM]
  exact mul_le_mul_of_nonneg_left h (mul_nonneg hm.le (div_nonneg hk hM.le))

theorem resetBlock (i k : ℝ) (hk : 0 < k) (_hi : i ≤ k) (_hi' : 0 ≤ i) :
    2*i*(k-i)/k ≤ k := by
  apply (div_le_iff₀ hk).mpr
  nlinarith [sq_nonneg (k-i)]

theorem sparseDegree (q M d r : ℝ) (hM : 0 < M) (hr : 0 < r)
    (h : q*r ≤ M*d) : q*(5/(4*M)) ≤ 5*d/(4*r) := by
  rw [← mul_div_assoc]
  apply (div_le_div_iff₀ (by linarith) (by linarith)).mpr
  linarith

theorem stepBound (R m K : ℝ) (hm : 0 < m) (hK : 0 < K)
    (h : R^2/(K/m) ≤ 2*m) : R^2 ≤ 2*K := by
  have he := (div_le_iff₀ (div_pos hK hm)).mp h
  have eq : 2*m*(K/m)=2*K := by field_simp
  linarith

theorem fewCrossings (r a b : ℝ) (_ha : 0 ≤ a) (hab : a ≤ b) (hr : 0 ≤ r) :
    r*a ≤ r*b := mul_le_mul_of_nonneg_left hab hr

theorem separatedCover (r x a b : ℝ) (hr : 0 < r)
    (hab : 16*r ≤ b-a) (ha : x-4*r ≤ a+r) : x+4*r < b-r := by
  linarith

theorem uncoveredLength (r a : ℝ) (h : a ≤ 2*r) : 6*r ≤ 8*r-a := by linarith

theorem resistanceIdentity (q z : ℝ) (hq : 0 < q) :
    q*(z/q)^2=z^2/q := by
  field_simp

theorem modulusWidth (D B x s : ℝ) (hb : 16*B ≤ D)
    (hx : D/4 ≤ x ∧ x ≤ 3*D/4) (hs : -2*B ≤ s ∧ s ≤ 2*B) :
    D/8 ≤ D+s-x ∧ D+s-x ≤ 7*D/8 := by
  constructor <;> linarith

theorem twoOffBands (d D B n : ℝ) (hD : 0 < D) :
    n/D^2*(d*(4*B*d/D))=4*n*B*d^2/D^3 := by field_simp

theorem shiftedPair (x y D : ℝ) : (x+D)+(y-D)=x+y := by ring

theorem plateauCost (D M d k : ℝ) (hm : 0 < M) (hd : 0 < d) (hD : 0 < D) :
    (1/M^2)^2/(d/(M*D))^2*(M^2*D*k)=(D^3/d^2)*k := by
  field_simp

theorem varianceIntegral (w t l r c : ℝ) (h : w ≤ c*t+r-l) :
    w+l-r ≤ c*t := by linarith

end Boxes

section PairedSpheres

theorem weightsTotal (M D d : ℝ) (hM : 0 < M) (hD : 1 < D) :
    M*((1-d)/M+(D-1)*(d/(M*(D-1))))=1 := by
  have h1 : 0 < D-1 := by linarith
  field_simp
  ring

theorem offMinimum (M D d : ℝ) (hM : 0 < M) (hD : 1 < D) (hd : 0 ≤ d) :
    d/(M*D) ≤ d/(M*(D-1)) := by
  have h1 : 0 < D-1 := by linarith
  have h2 : 0 < D := by linarith
  apply (div_le_div_iff₀ (mul_pos hM h2) (mul_pos hM h1)).mpr
  nlinarith only [mul_nonneg hd hM.le]

theorem labelCentered (J D i : ℝ) (h : D=2*J+1) :
    (J+i*D)-J=i*D ∧ (J+i*D)+J=(i+1)*D-1 := by
  constructor <;> rw [h] <;> ring

theorem twoProjectionLower (a b c : ℝ) (h : c^2 ≤ 2*a^2+2*b^2) :
    a^2+c^2 ≤ 3*(a^2+b^2) := by nlinarith [sq_nonneg b]

theorem commonMean (x y c : ℝ) :
    (x-y)^2 ≤ 2*((x-c)^2+(y-c)^2) := by
  nlinarith only [sq_nonneg (x+y-2*c)]

theorem firstHitScale (d D L M logM : ℝ) (h : d=D^2/(M*L^2*logM))
    (hD : 0 < D) (hM : 0 < M) (hL : 0 < L) (hl : 0 < logM) :
    D^2/d=M*L^2*logM := by
  rw [h]
  field_simp

theorem twoHitRatio (D d : ℝ) (hD : 0 < D) (hd : 0 < d) :
    (D^3/d^2)/(D^2/d)=D/d := by field_simp

theorem firstUnderPair (D d : ℝ) (hD : 0 < D) (hd : 0 < d) :
    (D^2/d)*d^2/D^3=d/D := by field_simp

theorem meanInSupport (l r a b x : ℝ)
    (ha : a+l < x ∧ x < a+r) (hb : b+l < x ∧ x < b+r) :
    max (a+l) (b+l) < x ∧ x < min (a+r) (b+r) := by
  exact ⟨max_lt ha.1 hb.1, lt_min ha.2 hb.2⟩

theorem conditionalShift (r p u v : ℝ) :
    r+u+(p+1+v)=r+1+u+(p+v) := by ring

theorem conditionalRadius (u v B : ℝ) (hB : 0 ≤ B)
    (hu : -B ≤ u ∧ u ≤ B) (hv : -B ≤ v ∧ v ≤ B) :
    -(3*B+3) ≤ u+1-(u+v+1)/2 ∧ u+1-(u+v+1)/2 ≤ 3*B+3 := by
  constructor <;> linarith

theorem shiftEndpoint (l r p : ℝ) :
    (r+l+1,p-l-1)=(r+(l+1),p-(l+1)) := by
  apply Prod.ext <;> dsimp <;> ring

theorem pathPrice (j D M d : ℝ) (hM : 0 < M) (hd : 0 < d) :
    (1/M^2)*(j*D)*j*(M*D/d)^2=j^2*D^3/d^2 := by field_simp

theorem orthogonalAverage (J : ℝ) (hj : 0 < J) :
    J*(1/J)^2=1/J := by field_simp

theorem limitHalf (x y z : ℝ) (h : x ≤ 1/4+y+z) (hy : y ≤ 1/10)
    (hz : z ≤ 1/10) : x ≤ 9/20 := by linarith

end PairedSpheres

section ManyGaps

theorem matchedShift (u v D E t a b : ℝ) (h : t=(D-E)/2) :
    (a+u)+(b+E-v)=(a+D-v-t)+(b+u-t) := by
  rw [h]
  ring

theorem matchedInside (u t B : ℝ) (hb : 0 < B)
    (hu : B/3 ≤ u ∧ u ≤ B/2) (ht : -B/8 ≤ t ∧ t ≤ B/8) :
    0 < u-t ∧ u-t < B ∧ 0 < u+t ∧ u+t < B := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem forwardLength (D u v t B : ℝ) (hb : 0 < B) (hd : 2*B ≤ D)
    (hu : u ≤ B/2) (hv : v ≤ B/2) (ht : t ≤ B/8) :
    0 < D-v-t-u := by linarith

theorem shiftBound (D E B : ℝ) (h : -B/4 ≤ D-E ∧ D-E ≤ B/4) :
    -B/8 ≤ (D-E)/2 ∧ (D-E)/2 ≤ B/8 := by
  constructor <;> linarith

theorem rectangleCost (D M d : ℝ) (hm : 0 < M) (hd : 0 < d) (hD : 0 < D) :
    (1/M^2)^2/(d/(M*D))^2*D=D^3/(M^2*d^2) := by field_simp

theorem activeAverage {ι : Type*} (s : Finset ι) (a : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, (1+a i+a j))=
      (s.card:ℝ)^2+2*(s.card:ℝ)*(∑ i ∈ s, a i) := by
  simp only [Finset.sum_add_distrib, Finset.sum_const, nsmul_eq_mul, mul_one,
             ← Finset.mul_sum]
  ring

theorem lossFromCurrent (m q k l : ℝ) (hm : 0 < m) (hk : 0 < k)
    (hl : 0 ≤ l) (h : m^2 ≤ l*(m+q)) (hq : q ≤ m*(k-1)) :
    m/k ≤ l := by
  apply (div_le_iff₀ hk).mpr
  apply (mul_le_mul_iff_right₀ hm).mp
  nlinarith only [h, mul_le_mul_of_nonneg_left hq hl]

theorem selectSmall {ι : Type*} (s : Finset ι) (a : ι → ℝ) (t : ℝ)
    (h : ∀ i ∈ s, a i ≤ t) : ∑ i ∈ s, a i ≤ s.card*t := by
  calc
    _ ≤ ∑ _i ∈ s, t := Finset.sum_le_sum h
    _ = _ := by simp

theorem divergenceNeeded (s t l u : ℝ) (ht : 0 < t) (hl : 0 < l)
    (h : u ≤ l*(1+t*(1+s))) (ha : 2*l*(1+t) ≤ u) :
    u/(2*t*l) ≤ s := by
  have hp : 0 < 2*t*l := mul_pos (by linarith) hl
  apply (div_le_iff₀ hp).mpr
  nlinarith only [h,ha]

theorem subtractHigh (u v a b : ℝ) (h : a ≤ u+v) (hv : 2*v ≤ a) (ha : b ≤ a/2) :
    b ≤ u := by linarith

theorem positiveWeight (q d K D n M : ℝ) (hn : 0 < n) (hM : 0 < M)
    (hd : 0 < D) (h : D*K ≤ n*q) (hδ : 0 ≤ d) :
    d*K/(M*n) ≤ d*q/(M*D) := by
  apply (div_le_div_iff₀ (mul_pos hM hn) (mul_pos hM hd)).mpr
  nlinarith only [mul_le_mul_of_nonneg_left h (mul_nonneg hδ hM.le)]

theorem keepGram (u v w c : ℝ) (hc : 0 < c) (h : u=v+w)
    (ht : 2*c*w ≤ c*u) : u/2 ≤ v := by
  apply (mul_le_mul_iff_right₀ hc).mp
  rw [h] at ht ⊢
  linarith

theorem uvPair (x y : ℝ) (h : x^2+y^2=1) : 2*x^2+2*y^2-2=0 := by linarith

theorem thermalConvex (z : ℝ) (hz : 0 < z) (hs : z < 1) :
    (1+3*z^2)^2 < (1+3*z)*(1+3*z^3) := by
  have hp : 0 < z*(1-z)^2 := mul_pos hz (sq_pos_of_pos (by linarith))
  nlinarith only [hp]

end ManyGaps


section ConditionalProfiles

theorem smoothDerivative (g d db u : ℝ) :
    u-g*d+g*db=u-g*(d-db) := by ring

theorem profileCauchy (x y z : ℝ) (hz : 0 ≤ z) :
    (x+y*z)^2 ≤ (1+z)*(x^2+y^2*z) := by
  nlinarith only [mul_nonneg hz (sq_nonneg (x-y))]

theorem pressureContribution (a b c e : ℝ) (h : a ≤ b+c)
    (hc : c ≤ e) : a-e ≤ b := by linarith

theorem endpointList (fail miss move ε : ℝ)
    (h : fail ≤ miss+move) (ha : miss ≤ ε/100) (hb : move ≤ ε/100) :
    fail ≤ ε/50 := by linarith

theorem localCoordinate (a b d : ℝ) (hd : 0 < d)
    (ha : 1/(2*d) ≤ a) (hab : a-b ≤ 1/(4*d)) :
    1/(4*d) ≤ b := by
  have he : 1/(2*d)=2*(1/(4*d)) := by field_simp; norm_num
  linarith

theorem localMass (u d M : ℝ) (hd : 0 < d) (hM : 0 < M)
    (h : u/(4*d) ≤ 5/(4*M)) : u ≤ 5*d/M := by
  have hb := (div_le_div_iff₀
       (show 0 < 4*d by linarith) (show 0 < 4*M by linarith)).mp h
  apply (le_div_iff₀ hM).mpr
  linarith

theorem pathLower (d k M v : ℝ) (hd : 0 < d) (hM : 0 < M)
    (hk : 20*d ≤ k) (h : k/(2*M) ≤ (1+4*d*v)*5*d/M) :
    k/(80*d^2) ≤ v := by
  have hb := (div_le_div_iff₀ (show 0 < 2*M by linarith) hM).mp h
  have hc : k ≤ 2*((1+4*d*v)*5*d) := by
    apply (mul_le_mul_iff_right₀ hM).mp
    linarith
  apply (div_le_iff₀ (show 0 < 80*d^2 from mul_pos (by norm_num) (sq_pos_of_pos hd))).mpr
  linarith

theorem blockCauchy (k c M m A R : ℝ)
    (hM : 0 < M) (hm : 0 < m) (hk : 0 < k)
    (h : (c*k)^2 ≤ R*(A*k/(M*m))) :
    c^2*k*M*m ≤ R*A := by
  rw [← mul_div_assoc] at h
  have hb := (le_div_iff₀ (mul_pos hM hm)).mp h
  apply (mul_le_mul_iff_right₀ hk).mp
  linarith

theorem relativeCost (u v C c k m M : ℝ)
    (hk : 0 < k) (hu : u ≤ C*m*M/k) (hv : c*k*m*M ≤ v)
    (hC : 0 ≤ C) (hc : 0 ≤ c) : c*k^2*u ≤ C*v := by
  have h0 := (le_div_iff₀ hk).mp hu
  nlinarith only [mul_le_mul_of_nonneg_left h0 (mul_nonneg hc hk.le),
                  mul_le_mul_of_nonneg_left hv hC]

theorem plateauVisibility (x y : ℝ)
    (hx : 7/8 < x) (hy : y ≤ 1/8) : 3/4 < x-y := by linarith

theorem responseLower (q c v F D : ℝ) (hD : 0 < D) (hF : 0 < F)
    (hv : 6*F ≤ c*v) (h : c*v*D ≤ F*(3*D+q)) :
    c*v/(2*F) ≤ q/D := by
  apply (div_le_div_iff₀ (show 0 < 2*F by linarith) hD).mpr
  nlinarith only [h, mul_le_mul_of_nonneg_right hv hD.le]

theorem responseNorm (W M c E t : ℝ) (hM : 0 < M)
    (hE : 0 < E) (ht : 0 < t) (h : c*t/E ≤ t*(M*E*W)) :
    c/(M*E^2) ≤ W := by
  have hb := (div_le_iff₀ hE).mp h
  apply (div_le_iff₀ (mul_pos hM (sq_pos_of_pos hE))).mpr
  apply (mul_le_mul_iff_right₀ ht).mp
  linarith

end ConditionalProfiles


section Unconditional

theorem varianceWidth (a m d t : ℝ) (h : t ≥ (1-a)*(m*d/2)^2) :
    (1-a)*m^2*d^2/4 ≤ t := by
  nlinarith only [h]

theorem projectedLower (x q v z e : ℝ) (h : x+v+z=q)
    (hz : z ≤ e) (hv : v ≤ e) : q-2*e ≤ x := by linarith

theorem hiddenLabel (prob a err : ℝ) (he : err ≤ a/2048)
    (hp : prob/64 ≤ err) : prob ≤ a/32 := by linarith

theorem cellLoss (a e f g : ℝ) (ha : 0 ≤ a)
    (he : e ≤ a/32) (hf : f ≤ a/16) (hg : g ≤ a/32) :
    a/2 ≤ a-e-f-g := by linarith

theorem labelCapacity (x M : ℝ) (hM : 0 < M)
    (h : (7/8)*x ≤ 5/(4*M)) : x ≤ 10/(7*M) := by
  have hb := (le_div_iff₀ (show 0 < 4*M by linarith)).mp h
  apply (le_div_iff₀ (show 0 < 7*M by linarith)).mpr
  linarith

theorem enoughIntervals (a M n r : ℝ) (ha : 0 < a) (hM : 0 < M)
    (hn : n ≤ a*M/32) (hr : a/2 ≤ r*(10/(7*M))) :
    a*M/4 ≤ r-n := by
  rw [← mul_div_assoc] at hr
  have hu := (le_div_iff₀ (show 0 < 7*M by linarith)).mp hr
  nlinarith only [hn,hu,mul_pos ha hM]

theorem trimTwo (a M n x y : ℝ) (hn : a*M/4 ≤ n)
    (hx : x ≤ a*M/16) (hy : y ≤ a*M/16) :
    a*M/8 ≤ n-x-y := by linarith

theorem sameClockResolvent (a k t C : ℝ)
    (ha : 0 ≤ a) (hk : 0 ≤ k) (ht : 0 < t)
    (hc : 1 ≤ C) (h : k ≤ C*a) :
    1/(C*(a+t)) ≤ 1/(k+t) := by
  have hp : 0 < C*(a+t) := mul_pos (by linarith) (by linarith)
  apply (div_le_div_iff₀ hp (by linarith)).mpr
  nlinarith

theorem fourthMomentClosure (x y : ℝ) (hx : 0 ≤ x)
    (h : x^2 ≤ 9*x*y) : x=0 ∨ x ≤ 9*y := by
  rcases eq_or_lt_of_le hx with h0 | h0
  · exact Or.inl h0.symm
  right
  apply (mul_le_mul_iff_right₀ h0).mp
  linarith

theorem cutoffSquare (x q : ℝ) (hq : 0 < q) (hx : q ≤ x) :
    (x-q)^2 ≤ x^4/q^2 := by
  apply (le_div_iff₀ (sq_pos_of_pos hq)).mpr
  have hu : (x-q)*q ≤ x^2 := by nlinarith [sq_nonneg (x-q)]
  have hl : 0 ≤ (x-q)*q := mul_nonneg (by linarith) hq.le
  nlinarith only [mul_self_le_mul_self hl hu]

theorem boundedSignal (p q e b : ℝ)
    (h : p ≤ q*b+e) (he : 2*e ≤ p) :
    p/2 ≤ q*b := by linarith

theorem boundedSquare (p q e b c : ℝ) (hp : 0 ≤ p)
    (h : p ≤ q*b+e) (he : 2*e ≤ p) (hc : c ≤ p^2) :
    c ≤ 4*q^2*b^2 := by
  have hb := boundedSignal p q e b h he
  nlinarith only [hc,mul_self_le_mul_self (show 0 ≤ p/2 by linarith) hb]

theorem costAfterClip (M Q D q c : ℝ) (hM : 0 < M) (hQ : 0 < Q)
    (hD : 0 < D) (h : c/(M*D^2) ≤ Q^2*D^2*q) :
    c/(M*Q^2*D^4) ≤ q := by
  have hb := (div_le_iff₀ (mul_pos hM (sq_pos_of_pos hD))).mp h
  have hp : 0 < M*Q^2*D^4 := mul_pos
    (mul_pos hM (sq_pos_of_pos hQ)) (pow_pos hD 4)
  apply (div_le_iff₀ hp).mpr
  linarith

theorem countSignal {ι : Type*} (s : Finset ι) (w : ι → ℝ) (r : ℝ)
    (h : ∀ i ∈ s, r ≤ w i) : s.card*r ≤ ∑ i ∈ s, w i := by
  calc
    _ = ∑ _i ∈ s, r := by simp
    _ ≤ _ := Finset.sum_le_sum h

end Unconditional


section Observables

theorem correlationIdentity (v q s : ℝ) : (v-q)-(s-q)=v-s := by ring

theorem smallTimeBranch (u x : ℝ) (hu : 0 ≤ u) (h : u ≤ 1) (hx : x ≤ u) :
    x ≤ 2*u/(1+u) := by
  apply (le_div_iff₀ (show 0 < 1+u by linarith)).mpr
  nlinarith

theorem largeTimeBranch (u x : ℝ) (hu : 1 ≤ u) (hx : x ≤ 1) :
    x ≤ 2*u/(1+u) := by
  apply (le_div_iff₀ (show 0 < 1+u by linarith)).mpr
  nlinarith

theorem measuredProjection {ι : Type*} (s : Finset ι)
    (p k : ι → ℝ) (c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hk : ∀ i ∈ s, c ≤ k i) :
    c*(∑ i ∈ s, p i) ≤ ∑ i ∈ s, p i*k i := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  nlinarith only [mul_le_mul_of_nonneg_left (hk i hi) (hp i hi)]

theorem descentTest (a q d x y : ℝ) (h : a ≤ q ∨ a ≤ y)
    (hq : q-x ≤ d) (hy : 0 ≤ y) (hd : 0 ≤ d) (hx : 0 ≤ x) :
    a ≤ d+x+y := by
  rcases h with h | h <;> linarith

theorem descentMargin (a d x y : ℝ) (h : a ≤ d+x+y)
    (hx : x ≤ a/4) (hy : y ≤ a/4) : a/2 ≤ d := by linarith

end Observables

#print axioms variationalIdentity
#print axioms orderedSwap
#print axioms localVelocity
#print axioms inverseDerivative
#print axioms scoreCurvature
#print axioms logFloor
#print axioms forceAverage
#print axioms conditionalAbsorption
#print axioms tiltBound
#print axioms shiftedLogRatio
#print axioms tailFourth
#print axioms openLayer
#print axioms adjointDerivative
#print axioms bracketAtPartner
#print axioms wedgeGram
#print axioms mixedLower
#print axioms pairVelocity
#print axioms derivativeOneCross
#print axioms derivativeAngular
#print axioms tailLow
#print axioms signedCurrent
#print axioms budgetStep
#print axioms budgetLimit
#print axioms tangentBound
#print axioms weightedCost
#print axioms endpointDensity
#print axioms endpointMass
#print axioms lowerDensityStrip
#print axioms currentDerivative
#print axioms currentSquare
#print axioms currentSplit
#print axioms resolventScale
#print axioms resolventDifference
#print axioms resolventEstimate
#print axioms productDecorrelation
#print axioms signalOrientation
#print axioms fluxBias
#print axioms minorityScale
#print axioms fourPointLoss
#print axioms replaceError
#print axioms spectrumTail
#print axioms blockUnroll
#print axioms blockMass
#print axioms halfMany
#print axioms blockPrice
#print axioms resetBlock
#print axioms sparseDegree
#print axioms stepBound
#print axioms fewCrossings
#print axioms separatedCover
#print axioms uncoveredLength
#print axioms resistanceIdentity
#print axioms modulusWidth
#print axioms twoOffBands
#print axioms shiftedPair
#print axioms plateauCost
#print axioms varianceIntegral
#print axioms weightsTotal
#print axioms offMinimum
#print axioms labelCentered
#print axioms twoProjectionLower
#print axioms commonMean
#print axioms firstHitScale
#print axioms twoHitRatio
#print axioms firstUnderPair
#print axioms meanInSupport
#print axioms conditionalShift
#print axioms conditionalRadius
#print axioms shiftEndpoint
#print axioms pathPrice
#print axioms orthogonalAverage
#print axioms limitHalf
#print axioms matchedShift
#print axioms matchedInside
#print axioms forwardLength
#print axioms shiftBound
#print axioms rectangleCost
#print axioms activeAverage
#print axioms lossFromCurrent
#print axioms selectSmall
#print axioms divergenceNeeded
#print axioms subtractHigh
#print axioms positiveWeight
#print axioms keepGram
#print axioms uvPair
#print axioms thermalConvex
#print axioms smoothDerivative
#print axioms profileCauchy
#print axioms pressureContribution
#print axioms endpointList
#print axioms localCoordinate
#print axioms localMass
#print axioms pathLower
#print axioms blockCauchy
#print axioms relativeCost
#print axioms plateauVisibility
#print axioms responseLower
#print axioms responseNorm
#print axioms varianceWidth
#print axioms projectedLower
#print axioms hiddenLabel
#print axioms cellLoss
#print axioms labelCapacity
#print axioms enoughIntervals
#print axioms trimTwo
#print axioms sameClockResolvent
#print axioms fourthMomentClosure
#print axioms cutoffSquare
#print axioms boundedSignal
#print axioms boundedSquare
#print axioms costAfterClip
#print axioms countSignal
#print axioms correlationIdentity
#print axioms smallTimeBranch
#print axioms largeTimeBranch
#print axioms measuredProjection
#print axioms descentTest
#print axioms descentMargin

end Passage178
