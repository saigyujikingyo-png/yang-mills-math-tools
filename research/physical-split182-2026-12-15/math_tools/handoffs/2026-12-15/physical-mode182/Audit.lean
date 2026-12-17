import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite algebra behind DMO1–70. The Haar, kernel and physical limit
   arguments remain in README.md. -/
namespace Mode182
open Finset

section Reflection

theorem cellQuarter (p : ℝ) : 4*(p/4)=p ∧ 2*(p/4)=p/2 := by
  constructor <;> ring

theorem foldedQuarter (a b c d : ℝ) :
    ((a+b)/2+(c+d)/2)/2=(a+b+c+d)/4 := by ring

theorem equivariantErr (a b q : ℝ) (ha : a ≤ q) (hb : b ≤ q) :
    a+b ≤ 2*q := by linarith

theorem proxyErr (a b q : ℝ) (ha : a ≤ 2*q) (hb : b ≤ 2*q) :
    a+b+a ≤ 6*q := by linarith

theorem truePrior {ι : Type} (s : Finset ι) (p l : ι → ℝ) (a : ℝ)
    (hp : ∀ i ∈ s, p i ≤ a) (hl : ∀ i ∈ s, 0 ≤ l i) :
    (∑ i ∈ s, p i * l i) ≤ a * ∑ i ∈ s, l i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hp i hi) (hl i hi)

theorem tiltScale (t b v : ℝ) (hv : 0 < v)
    (ht : -(v/4) ≤ b*t) (hu : b*t ≤ v/4) :
    3/4 ≤ 1-b*t/v ∧ 1-b*t/v ≤ 5/4 := by
  have h₁ : b*t/v ≤ 1/4 := (div_le_iff₀ hv).mpr (by linarith)
  have h₂ : -(1/4) ≤ b*t/v := (le_div_iff₀ hv).mpr (by linarith)
  constructor <;> linarith

theorem oppositeExponents (u h n t : ℝ) :
    t*(u+h-n)+t*(u-h-n)=2*t*(u-n) := by ring

theorem densityRatio (a b c t p : ℝ) (hc : 0 < c) (ht : 0 < t)
    (hp : 0 < p) : (a*t*p)*(b*t/p)/(c*t)^2=a*b/c^2 := by
  field_simp

theorem densityLower (a b c m : ℝ) (hc : 0 < c)
    (h : m ≤ a*b/c^2) : m*c^2 ≤ a*b := (le_div_iff₀ (by positivity)).mp h

theorem mixtureLower {ι : Type} (s : Finset ι) (p l r m : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hl : ∀ i ∈ s, 0 ≤ l i)
    (hr : ∀ i ∈ s, 0 ≤ r i) (hm : ∀ i ∈ s, m i ^ 2 ≤ l i * r i) :
    (∑ i ∈ s, p i * m i)^2 ≤
    (∑ i ∈ s, p i * l i)*(∑ i ∈ s, p i * r i) := by
  refine sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (fun i hi => mul_nonneg (hp i hi) (hl i hi))
    (fun i hi => mul_nonneg (hp i hi) (hr i hi)) ?_
  intro i hi
  rw [mul_pow, mul_mul_mul_comm (p i) (l i) (p i) (r i), ← sq]
  exact mul_le_mul_of_nonneg_left (hm i hi) (sq_nonneg _)

theorem midpointChange (u h : ℝ) :
    ((u+h)+(u-h))/2=u ∧ ((u+h)-(u-h))/2=h := by constructor <;> ring

theorem multiplierTwo (c t : ℝ) : 2*(2*(c*t^2))=4*c*t^2 := by ring

theorem midStays (a b x y : ℝ)
    (h : a ≤ x) (g : x ≤ b) (k : a ≤ y) (j : y ≤ b) :
    a ≤ (x+y)/2 ∧ (x+y)/2 ≤ b := by constructor <;> linarith

theorem reflectedCost (a b : ℝ) : 2*a*b ≤ a^2+b^2 := by
  nlinarith [sq_nonneg (a-b)]

theorem reflectedSum {ι : Type} (s : Finset ι) (a b : ι → ℝ)
    (h : (∑ i ∈ s, a i ^ 2) = ∑ i ∈ s, b i ^ 2) :
    (∑ i ∈ s, a i*b i) ≤ ∑ i ∈ s, a i ^ 2 := by
  have e := sum_le_sum (s := s) (fun i _ => reflectedCost (a i) (b i))
  simp_rw [mul_assoc] at e
  rw [← mul_sum, sum_add_distrib, ← h] at e
  linarith

theorem wrongMass (p z d f c : ℝ) (hd : 0 ≤ d)
    (h : p^2 ≤ z+2*d*f) (k : f ≤ c*z) : p^2 ≤ (1+2*c*d)*z := by
  have e := mul_le_mul_of_nonneg_left k hd
  linarith

theorem foldCauchy {ι : Type} (s : Finset ι) (p f z d : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hd : ∀ i ∈ s, 0 ≤ d i)
    (hz : ∀ i ∈ s, 0 ≤ z i) (h : ∀ i ∈ s, f i ^ 2 ≤ (1+d i)*z i)
    (hs : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*f i)^2 ≤ (1+∑ i ∈ s, p i*d i)*(∑ i ∈ s, p i*z i) := by
  have e := mixtureLower s p (fun i => 1+d i) z f hp
    (fun i hi => by linarith [hd i hi]) hz h
  simp_rw [mul_add, mul_one, sum_add_distrib, hs] at e
  exact e

theorem foldQuadratic (x b t : ℝ) (h : 0 ≤ x) (k : x ≤ b+t) :
    x^2 ≤ 2*(b^2+t^2) := by
  have e := pow_le_pow_left₀ h k 2
  nlinarith [sq_nonneg (b-t)]

theorem foldFourth (x b t : ℝ) (h : 0 ≤ x) (k : x ≤ b+t) :
    x^4 ≤ 8*(b^4+t^4) := by
  have e := pow_le_pow_left₀ (sq_nonneg x) (foldQuadratic x b t h k) 2
  nlinarith [sq_nonneg (b^2-t^2)]

theorem twoCuts (a b c r : ℝ) (h : b^2 ≤ r*a)
    (g : c^2 ≤ r*b) : c^4 ≤ r^3*a := by
  have e := pow_le_pow_left₀ (sq_nonneg _) g 2
  have f := mul_le_mul_of_nonneg_left h (sq_nonneg r)
  linarith

theorem twoCutsIndex (a b : ℕ) (h : b=2^a-1) :
    2*b+1=2^(a+1)-1 := by
  rw [pow_succ]
  have e : 0 < 2^a := by positivity
  omega

end Reflection

section Swap

theorem swapProduct (a b c d : ℝ) (ha : 0 ≤ a) (hc : 0 ≤ c)
    (h : a ≤ b) (g : c ≤ d) : a*c ≤ b*d :=
  mul_le_mul h g hc (ha.trans h)

theorem goodPair (s e : ℝ) : s^2-(s-e)^2 ≤ 2*s*e := by nlinarith [sq_nonneg e]

theorem pairBound (m r a b z : ℝ) (hm : 0 ≤ m) (hr : 0 ≤ r)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hz : 0 ≤ z)
    (h : z ≤ m^2) (k : z ≤ r^2*a*b) : z ≤ r*m*(a+b)/2 := by
  have h₁ : z*z ≤ m^2*(r^2*a*b) := mul_le_mul h k hz (sq_nonneg _)
  have h₂ : 0 ≤ r*m*(a+b)/2 := by positivity
  have h₃ := sq_nonneg (r*m*(a-b))
  nlinarith only [h₁, h₂, h₃, hz, sq_nonneg (z-r*m*(a+b)/2)]

theorem swapThree (x y a b r : ℝ) (h : x-a ≤ r) (g : a-y ≤ r)
    (k : y-b ≤ r) : x-b ≤ 3*r := by linarith

theorem minInterpolation (s y z : ℝ) (hz : 0 ≤ z) (h : z ≤ s^2)
    (g : z ≤ y) : z^7 ≤ s^6*y^4 := by
  have e := pow_le_pow_left₀ hz h 3
  have f := pow_le_pow_left₀ hz g 4
  have h₀ := mul_le_mul e f (by positivity) (by positivity)
  linarith only [h₀]

theorem intervalCharge (p b e : ℝ) (hp : 0 ≤ p) (he : e ≤ b) :
    2*p*e ≤ 2*p*b := mul_le_mul_of_nonneg_left he (by positivity)

theorem effectiveRank (s e p x : ℝ) (h : s-e-p ≤ x+e) :
    s-p-2*e ≤ x := by linarith

theorem lowerByFourth (f p c r q b : ℝ) (h : 0 ≤ f-p)
    (h₁ : f-p ≤ c*b) (h₂ : b^4 ≤ r^3*q) :
    (f-p)^4 ≤ c^4*r^3*q := by
  have e := pow_le_pow_left₀ h h₁ 4
  rw [mul_pow] at e
  rw [mul_assoc]
  exact e.trans (mul_le_mul_of_nonneg_left h₂ (by positivity))

theorem tailBudget (x k c : ℝ) (hx : 0 ≤ x) (hk : 1 ≤ k)
    (h : k*x ≤ c) : 2*x+k^2*x^2 ≤ 2*c+c^2 := by
  have f : 0 ≤ k := by linarith
  have g : x ≤ k*x := by nlinarith
  have e := pow_le_pow_left₀ (mul_nonneg f hx) h 2
  nlinarith

theorem responseCube (q a b y : ℝ) (hq : 0 ≤ q) (ha : 0 ≤ a)
    (hab : a ≤ b) (h : y ≤ a^3*q) : y ≤ b^3*q :=
  h.trans (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ ha hab 3) hq)

end Swap

section Modes

theorem replicaCut (a b c : ℝ) : a-b=(a+c)-(b+c) := by ring

theorem weightSplit (a b c d : ℝ) :
    (a+b)*(c+d)-a*c=b*c+a*d+b*d := by ring

theorem pulseAtStart (a b c : ℝ) : (2*a-b+c)-(2*a-b-c)=2*c := by ring

theorem pulseAtEnd (a b c : ℝ) : (-2*a+b-c)-(-2*a+b+c)= -2*c := by ring

theorem oddEvenPulse (d t : ℝ) : (2*(d+t)+2*(d-t))/4=d := by ring

theorem greenSecond (j n : ℝ) (hn : 0 < n) :
    -2*(j*(n-j)/(2*n))+(j-1)*(n-j+1)/(2*n)+(j+1)*(n-j-1)/(2*n)= -1/n := by
  field_simp
  ring

theorem greenOrigin (n : ℝ) (hn : 0 < n) :
    2*((n-1)/(2*n))=1-1/n := by field_simp

theorem greenBound (j n : ℝ) : 4*j*(n-j) ≤ n^2 := by
  nlinarith [sq_nonneg (n-2*j)]

theorem reconstruct (x y a b d t : ℝ) (ha : 0 < a) (hb : 0 < b)
    (h : x=2*a*(d+t)) (g : y=2*b*(d-t)) : (x/a+y/b)/4=d := by
  rw [h,g]
  field_simp
  ring

theorem frequencyCost (a b d c : ℝ) (h : a*b ≤ d) (hc : 0 ≤ c) :
    c*(1+a*b) ≤ c*(1+d) := mul_le_mul_of_nonneg_left (by linarith) hc

theorem angularLow (a b c d : ℝ) (h : a ≤ b+c+d)
    (hc : c ≤ a/4) (hd : d ≤ a/4) : a/2 ≤ b := by linarith

theorem phaseSquare (a b c : ℝ) (ha : 0 ≤ a) (h : a/2 ≤ b*c) :
    a^2 ≤ 4*b^2*c^2 := by
  have e := pow_le_pow_left₀ (by linarith : 0 ≤ a/2) h 2
  linarith

theorem timeBridge (p a c l q : ℝ) (hp : p ≤ q) (h : q-a ≤ c*l) :
    p ≤ a+c*l := by linarith

end Modes

section Tables

theorem starRadius (b : ℝ) (h : 0 < b) : 6*b*(8/b)=48 := by field_simp; ring

theorem uniformNumerator (a r : ℝ) (ha : 3 ≤ a)
    (h : 1 ≤ r) (g : r ≤ 2) : 2*a/4 ≤ r*(2*a-r) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr h) (show 0 ≤ 2*a-r by linarith)]

theorem histogramError (a b d p e : ℝ) (h : a ≤ p+d) (g : b ≤ e+d) :
    a+b ≤ p+e+2*d := by linarith

theorem minimumStable (x y t u a b : ℝ) (hx : x ≤ t+a) (hy : y ≤ u+b)
    (ha : 0 ≤ a) (hb : 0 ≤ b) : min x y ≤ min t u + (a+b) := by
  rcases le_total t u with h|h
  · rw [min_eq_left h]
    linarith [min_le_left x y]
  · rw [min_eq_right h]
    linarith [min_le_right x y]

theorem tensorLoss (u v d : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (h : u ≤ 1) (g : v ≤ 1) (hd : u-v ≤ d) :
    u^2-v^2 ≤ 2*max 0 d := by
  rcases le_total u v with e|e
  · nlinarith [le_max_left (0:ℝ) d]
  · have k := mul_le_mul_of_nonneg_left (show u+v ≤ 2 by linarith)
        (sub_nonneg.mpr e)
    nlinarith [le_max_right (0:ℝ) d]

theorem commonPart (x y : ℝ) (hy : 0 < y) :
    y * (min x y/y)=min x y := by field_simp

theorem meetLoss (a b c : ℝ) (ha : a ≤ b) :
    min b c - min a c ≤ b-a := by
  rcases le_total b c with h|h
  · rw [min_eq_left h, min_eq_left (ha.trans h)]
  · rw [min_eq_right h]
    rcases le_total a c with e|e
    · rw [min_eq_left e]
      linarith
    · rw [min_eq_right e]
      linarith

theorem twoWeights (a b : ℝ) (ha : a ≤ 1) (hb : b ≤ 1) :
    1-min a b ≤ (1-a)+(1-b) := by
  rcases le_total a b with h|h
  · rw [min_eq_left h]
    linarith
  · rw [min_eq_right h]
    linarith

theorem transferLoss (a b x y q : ℝ) (h : a ≤ x+6*q)
    (g : x ≤ y) (k : y ≤ b+6*q) : a ≤ b+12*q := by linarith

theorem twoTransfers (q e f g : ℝ) (he : e ≤ q)
    (hf : f ≤ e+12*q) (hg : g ≤ f+12*q) : 2*g ≤ 50*q := by linarith

theorem parityNoise (x : ℝ) (h : -8 ≤ x) (g : x ≤ 8) :
    -1/2 < x/100 ∧ x/100 < 1/2 := by constructor <;> linarith

theorem fourSpheres (a b c d : ℝ) :
    4*(a^2+b^2+c^2+d^2)-(a+b+c+d)^2=
    (a-b)^2+(a-c)^2+(a-d)^2+(b-c)^2+(b-d)^2+(c-d)^2 := by ring

theorem maxwellFlux : (4/3:ℝ)^3=64/27 := by norm_num

theorem banksZaks : 2-40*(1/20:ℝ)=0 := by norm_num

theorem conformalTrace (q : ℝ) :
    (1+3*q)*(1+3*q^3)-(1+3*q^2)^2=3*q*(1-q)^2 := by ring

end Tables

section Cubes

theorem halfInterpolation (s y z : ℝ) (hz : 0 ≤ z) (h : z ≤ s^2)
    (g : z ≤ y) : z^3 ≤ s^2*y^2 := by
  have f := pow_le_pow_left₀ hz g 2
  have e := mul_le_mul h f (by positivity) (by positivity)
  linarith only [e]

theorem cubeMass (u : ℝ) : (4*u)^4=256*u^4 := by ring

theorem plateau (v d e : ℝ) :
    (v-d/2)-(v-e/2)=(e-d)/2 := by ring

theorem nearShift (d e r : ℝ) (hd : 0 ≤ d) (he : 0 ≤ e) (hr : 0 ≤ r)
    (hr' : r ≤ 1) : r*((e-d)/2) ≤ e/2 := by
  nlinarith [mul_nonneg hr hd]

theorem farShift (c a b u : ℝ) (h : a-c ≤ u) (k : c-b ≤ u) :
    a-b ≤ 2*u := by linarith

theorem cubeVariance (b d f s t u : ℝ) (hf : 0 ≤ f)
    (hd : d ≤ 2*b) (ht : t ≤ f) (h : f^2*s ≤ f*d^2+t*b^2)
    (hu : 0 ≤ d) (k : u=f*b^2) : f^2*s ≤ 5*u := by
  have e := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hu hd 2) hf
  have y := mul_le_mul_of_nonneg_right ht (sq_nonneg b)
  linarith

theorem phaseBalance (t a b : ℝ) (ht : 0 < t) (h : a=t^2*b) :
    a/t+t*b=2*t*b := by
  rw [h]
  field_simp
  ring

theorem fourthMoment (x u v c : ℝ) (h : x^4/12 ≤ u+v)
    (hu : u ≤ c) (hv : v ≤ c) : x^4 ≤ 24*c := by linarith

theorem momentBudget (q w : ℝ) (hq : 0 < q) (hw : 0 ≤ w) :
    (q^4/(q^2+w))^2+(q^4/(q^2+w))*w ≤ q^4 := by
  have ht : 0 < q^2+w := by positivity
  field_simp
  nlinarith [mul_nonneg (sq_nonneg q) hw]

theorem pressureScale (q w : ℝ) (hq : 0 < q) (hw : 0 ≤ w) :
    q^2/(q^4/(q^2+w))=1+w/q^2 := by
  have ht : 0 < q^2+w := by positivity
  field_simp

theorem pressureCenter (a b c m : ℝ) :
    (a-c-m)+(b-c+m)=a+b-2*c := by ring

end Cubes
#print axioms halfInterpolation
#print axioms cubeMass
#print axioms plateau
#print axioms nearShift
#print axioms farShift
#print axioms cubeVariance
#print axioms phaseBalance
#print axioms fourthMoment
#print axioms momentBudget
#print axioms pressureScale
#print axioms pressureCenter
#print axioms cellQuarter
#print axioms foldedQuarter
#print axioms equivariantErr
#print axioms proxyErr
#print axioms truePrior
#print axioms tiltScale
#print axioms oppositeExponents
#print axioms densityRatio
#print axioms densityLower
#print axioms mixtureLower
#print axioms midpointChange
#print axioms multiplierTwo
#print axioms midStays
#print axioms reflectedCost
#print axioms reflectedSum
#print axioms wrongMass
#print axioms foldCauchy
#print axioms foldQuadratic
#print axioms foldFourth
#print axioms twoCuts
#print axioms twoCutsIndex
#print axioms swapProduct
#print axioms goodPair
#print axioms pairBound
#print axioms swapThree
#print axioms minInterpolation
#print axioms intervalCharge
#print axioms effectiveRank
#print axioms lowerByFourth
#print axioms tailBudget
#print axioms responseCube
#print axioms replicaCut
#print axioms weightSplit
#print axioms pulseAtStart
#print axioms pulseAtEnd
#print axioms oddEvenPulse
#print axioms greenSecond
#print axioms greenOrigin
#print axioms greenBound
#print axioms reconstruct
#print axioms frequencyCost
#print axioms angularLow
#print axioms phaseSquare
#print axioms timeBridge
#print axioms starRadius
#print axioms uniformNumerator
#print axioms histogramError
#print axioms minimumStable
#print axioms tensorLoss
#print axioms commonPart
#print axioms meetLoss
#print axioms twoWeights
#print axioms transferLoss
#print axioms twoTransfers
#print axioms parityNoise
#print axioms fourSpheres
#print axioms maxwellFlux
#print axioms banksZaks
#print axioms conformalTrace
end Mode182
