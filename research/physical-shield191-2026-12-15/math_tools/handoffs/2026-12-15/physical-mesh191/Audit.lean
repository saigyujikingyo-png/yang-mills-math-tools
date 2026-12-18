import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Scalar and finite portions of DM. No analytic, lattice or physical
   assertions are implicit in the hypotheses below. -/
namespace Mesh191
open Finset

theorem blindBit (p q a b : ℝ) :
    (p*a+q*b)-(q*a+p*b)=(p-q)*(a-b) := by ring

theorem oddChart (x y : ℝ) : (-x)*(-y)=x*y := by ring

theorem weightedMeans {ι : Type*} (s : Finset ι) (p f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i * f i)^2 ≤ (∑ i ∈ s, p i)*(∑ i ∈ s, p i*(f i)^2) := by
  let g (i : ι) := Real.sqrt (p i)
  have hg (i : ι) (hi : i ∈ s) : (g i)^2=p i := Real.sq_sqrt (hp i hi)
  have ha : (∑ i ∈ s, g i * (g i * f i)) = ∑ i ∈ s, p i * f i :=
    sum_congr rfl (fun i hi => by rw [← mul_assoc, ← sq, hg i hi])
  have hb : (∑ i ∈ s, (g i * f i)^2) = ∑ i ∈ s, p i * (f i)^2 :=
    sum_congr rfl (fun i hi => by rw [mul_pow, hg i hi])
  have h := sum_mul_sq_le_sq_mul_sq s g (fun i => g i * f i)
  rwa [ha, hb, sum_congr rfl hg] at h

theorem signalUpper {ι : Type*} (s : Finset ι) (p f a : ι → ℝ) (b : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hf : ∀ i ∈ s, 0 ≤ f i)
    (h : ∀ i ∈ s, a i ≤ b) :
    (∑ i ∈ s, p i * f i * a i) ≤ (∑ i ∈ s, p i * f i) * b := by
  rw [sum_mul]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi)
    (mul_nonneg (hp i hi) (hf i hi))

theorem precisionBand (x k B : ℝ) (h : |x-k| ≤ B) :
    k-B ≤ x ∧ x ≤ k+B := by
  rcases abs_le.mp h with ⟨h1,h2⟩
  constructor <;> linarith

theorem pathCost (a b x h : ℝ) (hx : 0 ≤ x) (ha : a ≤ b)
    (hc : h ≤ a*x) : h ≤ b*x := le_trans hc (mul_le_mul_of_nonneg_right ha hx)

theorem signPair (a b c : ℝ) (hb : b^2=1) :
    (a*b)*(b*c)=a*c := by
  calc
    _ = a*c*b^2 := by ring
    _ = _ := by rw [hb]; ring

theorem conditionalCode (a b r : ℝ) (hb : b^2=1) :
    a*b*(b*r)=a*r := signPair a b r hb

theorem parityCheck (a x y : ℝ) (ha : a^2=1) (hx : x^2=1) :
    (a*x*y)*x*a=y := by
  calc
    _=a^2*x^2*y := by ring
    _=_ := by rw [ha,hx]; ring

theorem entropyChain (joint info1 info2 u v : ℝ)
    (ha : joint=info1+u) (hb : joint=info2+v) (h : 0 ≤ v) :
    info2 ≤ info1+u := by linarith

theorem directSum {ι : Type*} (s : Finset ι) (a b c : ι → ℝ)
    (h : ∀ i ∈ s, a i ≤ b i + c i) (K : ℝ) (hc : ∑ i ∈ s, c i ≤ K) :
    ∑ i ∈ s, a i ≤ (∑ i ∈ s, b i)+K := by
  have h1 := sum_le_sum h
  rw [sum_add_distrib] at h1
  exact le_trans h1 (add_le_add_right hc _)

theorem constantFee {ι : Type*} (s : Finset ι) (a : ι → ℝ) (c : ℝ)
    (h : ∀ i ∈ s, c ≤ a i) :
    (s.card : ℝ)*c ≤ ∑ i ∈ s, a i := by
  simpa only [sum_const,nsmul_eq_mul] using sum_le_sum h

theorem weightedCap (a b c d : ℝ) (ha : a ≤ b*c) (hb : 0 ≤ b)
    (hc : c ≤ d) : a ≤ b*d := le_trans ha (mul_le_mul_of_nonneg_left hc hb)

theorem tiltedBudget (p b r : ℝ) (hb : 0 < b) (h : p ≤ b*r) : p/b ≤ r :=
  (div_le_iff₀ hb).mpr (by linarith)

theorem binarySuccess (p r : ℝ) :
    (p*(1+r)+(1-p)*(1-r))/2-(p*(1-r)+(1-p)*(1+r))/2 = (2*p-1)*r := by ring

theorem entropyTransfer (a c b m ε : ℝ) (h : a ≤ b+c) (hb : b ≤ m*ε) :
    a ≤ m*ε+c := by linarith

theorem twoBitLoss (a b c : ℝ) (ha : a ≤ b+c) (hb : b ≤ 2*c) :
    a ≤ 3*c := by linarith

theorem twoPortCount (m h r a : ℕ) (h₁ : m ≤ a+7*h+7) (h₂ : 7*h+7 ≤ r) :
    m ≤ a+r := by omega

theorem windows (m h : ℕ) : (m/h)*h ≤ m := Nat.div_mul_le_self m h

theorem tiltedDensity (k v t y z : ℝ) :
    k*(v*z)+t*(y*z)=(k*v+t*y)*z := by ring

theorem gradientIdentity (A B D E : ℝ) (hA : A=D+B/3)
    (hB : 2*A+B=E) : B=(3/5)*(E-2*D) := by linarith

theorem bochnerIdentity (a b c : ℝ) (h : a=b-2*c) :
    a=c+3/2*(a-b/3) := by linarith

theorem hessianMargin (x y z : ℝ) (h : z^2 ≤ x*y) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    9/25*y ≤ 3/2*x+3/5*(y-2*z) := by
  have hq : (5*x/2+2*y/5)^2 ≥ (2*z)^2 := by
    nlinarith [sq_nonneg (5*x/2-2*y/5)]
  have he : 2*z ≤ 5*x/2+2*y/5 := by nlinarith
  linarith

theorem fisherSlope (d i j : ℝ) (h : d = -8*j-4*i)
    (hj : i/4+(9/25)*(i/4)^2 ≤ j) :
    d ≤ -6*i-9/50*i^2 := by linarith

theorem fisherEntropy (d i E : ℝ) (hd : d ≤ -6*i-9/50*i^2)
    (hi : 0 ≤ i) (h : 6*E ≤ i) : d ≤ -(6+(27/25)*E)*i := by
  nlinarith [mul_le_mul_of_nonneg_right h hi]

theorem entropySlope (i E : ℝ) (h : 6*E+27/50*E^2 ≤ i) :
    -i ≤ -6*E*(1+9/100*E) := by linarith

theorem conductanceFormula (p x : ℝ) (hp : p < 1) (hx : 0 ≤ x) :
    (p/(1-p))*x/(1+p/(1-p)+x) = p*x/(1+(1-p)*x) := by
  have h₀ : 0 < 1-p := by linarith
  have h₁ : 0 < 1+(1-p)*x := by positivity
  have h₂ : 0 < 1+p/(1-p)+x := by
    have he : 1+p/(1-p) = 1/(1-p) := by field_simp; ring
    rw [he]
    positivity
  rw [div_eq_div_iff h₂.ne' h₁.ne']
  field_simp
  ring

theorem edgeConcavity (x a b : ℝ) (hx : 0 ≤ x) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    a*x/(1+a+x) + x*(1+x)/(1+a+x)^2*(b-a)-b*x/(1+b+x) =
        x*(1+x)*(b-a)^2/((1+a+x)^2*(1+b+x)) := by
  have hu : 0 < 1+a+x := by positivity
  have hv : 0 < 1+b+x := by positivity
  field_simp
  ring

theorem edgeMono (x a b : ℝ) (hx : 0 ≤ x) (ha : 0 ≤ a) (h : a ≤ b) :
    x*a/(1+x+a) ≤ x*b/(1+x+b) := by
  have hb : 0 ≤ b := by linarith
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_right h (show 0 ≤ x*(1+x) by positivity)]

theorem seriesResistance (x p : ℝ) (hp : 0 < p) (hu : p ≤ 1) (hx : 0 < x) :
    1/(p*x/(1+(1-p)*x)) = ((1-p)+1/x)/p := by
  have hf : 0 < 1+(1-p)*x := by
    nlinarith [mul_nonneg (show 0 ≤ 1-p by linarith) hx.le]
  field_simp
  ring

theorem parallelSquare (u v x : ℝ) (hu : 0 < u) (hv : 0 < v) :
    x^2/u + (1-x)^2/v - 1/(u+v) = ((u+v)*x-u)^2/(u*v*(u+v)) := by
  have hw : 0 < u+v := by positivity
  field_simp
  ring

theorem transportVariance (x y r : ℝ) (h : y=r*x) :
    y^2 + (1-r^2)*x^2=x^2 := by rw [h]; ring

theorem rootLower (d c : ℝ) (hc : 0 < c) (h : 1 ≤ d*(1+1/c)) :
    c/(1+c) ≤ d := by
  have h' : 1 ≤ d*((c+1)/c) := by
    rw [show (c+1)/c = 1+1/c by field_simp]
    exact h
  rw [← mul_div_assoc, le_div_iff₀ hc] at h'
  rw [div_le_iff₀ (by positivity)]
  linarith

theorem heatUpper (d i c : ℝ) (h₁ : d^2 ≤ 2*i) (h₂ : 9/100*i ≤ c) :
    d^2 ≤ 200/9*c := by linarith

theorem besselJensen (x y : ℝ) (h : x^2 ≤ y) (hy : y < 1) :
    x^2/(1-x^2) ≤ y/(1-y) := by
  have hq : 0 < 1-x^2 := by linarith
  have hr : 0 < 1-y := by linarith
  rw [div_le_div_iff₀ hq hr]
  linarith

theorem varianceConcentration (a b c : ℝ) (h : b = c-a^2) :
    c-b=a^2 := by linarith

theorem regularStep (x p b : ℝ) (hx : 0 < x) (hp : 0 < p)
    (hb : 0 < b) (hu : p < 1) :
    1/(b*(p*x/(1+(1-p)*x))) = (1/x + 1-p)/(b*p) := by
  have ha : 0 < 1-p := by linarith
  have hf : 0 < 1+(1-p)*x := by positivity
  field_simp
  ring

theorem criticalResistance (s : ℕ → ℝ) (a : ℝ) (h₀ : s 0=0)
    (h : ∀ k, s (k+1)=s k+a) (n : ℕ) : s n = n*a := by
  induction n with
  | zero => simp [h₀]
  | succ k ih => rw [h k, ih]; push_cast; ring

theorem regularLimit (r b p : ℝ) (hp : 1 < b*p)
    (h : r*(b*p)=r+1-p) : r=(1-p)/(b*p-1) := by
  rw [eq_div_iff (by linarith : b*p-1 ≠ 0)]
  linarith

theorem averageInformation (x y i : ℝ) (h : x ≤ y) (hi : i ≤ 2*x) :
    i ≤ 2*y := by linarith

theorem pairedSignal (d p h : ℝ) (hh : p ≤ 1)
    (hd : d=p*h) (ha : 0 ≤ h) : d ≤ h := by
  nlinarith [mul_le_mul_of_nonneg_right hh ha]

theorem twoRoom (x y w s d : ℝ) (h : x ≤ y+w+s) (hd : d ≤ x) (hs : s ≤ d/2) :
    d/2 ≤ y+w := by linarith

theorem conformal (u v p q : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2=p*q*u*v*(u-v)^2 := by ring

#print axioms blindBit
#print axioms oddChart
#print axioms weightedMeans
#print axioms signalUpper
#print axioms precisionBand
#print axioms pathCost
#print axioms signPair
#print axioms conditionalCode
#print axioms parityCheck
#print axioms entropyChain
#print axioms directSum
#print axioms constantFee
#print axioms weightedCap
#print axioms tiltedBudget
#print axioms binarySuccess
#print axioms entropyTransfer
#print axioms twoBitLoss
#print axioms twoPortCount
#print axioms windows
#print axioms tiltedDensity
#print axioms gradientIdentity
#print axioms bochnerIdentity
#print axioms hessianMargin
#print axioms fisherSlope
#print axioms fisherEntropy
#print axioms entropySlope
#print axioms conductanceFormula
#print axioms edgeConcavity
#print axioms edgeMono
#print axioms seriesResistance
#print axioms parallelSquare
#print axioms transportVariance
#print axioms rootLower
#print axioms heatUpper
#print axioms besselJensen
#print axioms varianceConcentration
#print axioms regularStep
#print axioms criticalResistance
#print axioms regularLimit
#print axioms averageInformation
#print axioms pairedSignal
#print axioms twoRoom
#print axioms conformal
theorem harmonicCircle (p m t : ℝ) (h : 2*(1-m) ≤ t^2) (hp : p ≤ m) :
    1-t^2/2 ≤ m ∧ p ≤ m := by constructor <;> linarith

theorem circleCard (k m n B : ℝ) (h : k*(m-1)+1 ≤ n) (hb : n ≤ 4*B) :
    k*(m-1) ≤ 4*B := by linarith

theorem angleWeights (k x : ℝ) (hk : 0 < k) (hx : 0 < x) :
    (k*x)^2*(1/(x^2*k^2))=1 := by field_simp

theorem blockCount (s a n : ℝ) (h : s ≤ n*(a+1)+a) (ha : 0 ≤ a) :
    (s-a)/(a+1) ≤ n := by
  rw [div_le_iff₀ (by positivity)]
  linarith

theorem boxError (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    x-y ≤ (x/(1+x)-y/(1+y))*(1+x)^2 := by
  have hp : 0 < 1+x := by positivity
  have hq : 0 < 1+y := by positivity
  have he : (x/(1+x)-y/(1+y))*(1+x)^2 - (x-y) = (x-y)^2/(1+y) := by
    field_simp
    ring
  have hz : 0 ≤ (x-y)^2/(1+y) := by positivity
  linarith

theorem angleProduct (x y : ℝ) (hx : x ≤ 1) (hy : y ≤ 1) :
    1-x*y ≤ (1-x)+(1-y) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy)]

theorem projectionTail (p m : ℝ) (h : p/2 ≤ 1-m) : p ≤ 2*(1-m) := by linarith

#print axioms harmonicCircle
#print axioms circleCard
#print axioms angleWeights
#print axioms blockCount
#print axioms boxError
#print axioms angleProduct
#print axioms projectionTail
end Mesh191
