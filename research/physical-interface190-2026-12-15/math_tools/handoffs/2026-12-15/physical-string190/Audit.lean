import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite identities from DSR. The hypotheses connecting them to Wilson
   transfer, conditional integrals and compact group analysis are in README.md. -/
namespace String190
open Finset

theorem besselSmall (r w : ℝ) (hr : 0 ≤ r) (h : r ≤ 1/2) (hw : 2 ≤ w) :
    3/4 ≤ w*(1-r^2) := by
  have hs : (3:ℝ)/4 ≤ 1-r^2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right hw (show 0 ≤ 1-r^2 by linarith)]

theorem besselLarge (r s : ℝ) (hr : 1/2 ≤ r)
    (ht : r ≤ 1) (h : 3*r ≤ s*(1-r^2)) :
    3/4 ≤ (2+s/2)*(1-r^2) := by
  have hn : 0 ≤ 1-r^2 := by nlinarith
  nlinarith

theorem besselGap (r w : ℝ) (hw : 0 ≤ w) (h : 3/4 ≤ w*(1-r^2)) :
    3/8 ≤ w*(1-r) := by
  nlinarith [mul_nonneg hw (sq_nonneg (1-r))]

theorem conditionalPosterior (m b c : ℝ) (h : 0 < 1-b^2*m^2) :
    (1+b*m)/2*(b*c/(1+b*m))^2+(1-b*m)/2*(b*c/(1-b*m))^2 =
    b^2*c^2/(1-b^2*m^2) := by
  have h₁ : 0 < 1+b*m := by nlinarith [sq_nonneg (b*m+1)]
  have h₂ : 0 < 1-b*m := by nlinarith [sq_nonneg (b*m-1)]
  field_simp
  ring

theorem binaryErasure (m b c : ℝ) (hm : m^2 < 1) (hb : b^2 ≤ 1) :
    b^2*c^2/(1-b^2*m^2) ≤ b^2*(c^2/(1-m^2)) := by
  have hu : 1-m^2 ≤ 1-b^2*m^2 := by
    nlinarith [mul_le_mul_of_nonneg_right hb (sq_nonneg m)]
  rw [← mul_div_assoc]
  exact div_le_div_of_nonneg_left (by positivity) (by linarith) hu

theorem signNoise (p n : ℝ) (h : 0 < p+n) :
    (p+n)/2*((p-n)/(p+n))^2 = ((p-n)/2)^2/((p+n)/2) := by
  field_simp

theorem signNoiseUnit (p n : ℝ) (hp : 0 ≤ p) (hn : 0 ≤ n) :
    (p-n)^2 ≤ (p+n)^2 := by nlinarith [mul_nonneg hp hn]

theorem cone {ι : Type*} (s : Finset ι) (p u : ι → ℝ)
    (hp : ∀ j ∈ s, 0 ≤ p j) :
    (∑ j ∈ s, p j * u j)^2 ≤ (∑ j ∈ s, p j) * (∑ j ∈ s, p j * (u j)^2) := by
  let v : ι → ℝ := fun j => Real.sqrt (p j)
  have hv (j : ι) (hj : j ∈ s) : (v j)^2 = p j := Real.sq_sqrt (hp j hj)
  have ha : (∑ j ∈ s, v j * (v j * u j)) = ∑ j ∈ s, p j * u j := by
    exact sum_congr rfl fun j hj => by rw [← mul_assoc, ← sq, hv j hj]
  have hh : (∑ j ∈ s, (v j * u j)^2) = ∑ j ∈ s, p j * (u j)^2 := by
    exact sum_congr rfl fun j hj => by rw [mul_pow, hv j hj]
  have ht := sum_mul_sq_le_sq_mul_sq s v (fun j => v j * u j)
  rwa [ha, hh, sum_congr rfl hv] at ht

theorem tvSquared {ι : Type*} (s : Finset ι) (p u : ι → ℝ)
    (hp : ∀ j ∈ s, 0 ≤ p j) (h : ∑ j ∈ s, p j = 1) :
    (∑ j ∈ s, p j * |u j|)^2 ≤ ∑ j ∈ s, p j * (u j)^2 := by
  simpa only [h, one_mul, sq_abs] using cone s p (fun j => |u j|) hp

theorem edgeGauge (a b x y : ℝ) (h : a*b = -1) :
    (a*x)*(b*y) = -(x*y) := by
  calc
    _ = (a*b)*(x*y) := by ring
    _ = _ := by rw [h]; ring

theorem edgeChain (a b c x y : ℝ) (h : b^2 = 1) :
    (a*x*b)*(b*y*c) = a*(x*y)*c := by
  calc
    _ = a*(x*y)*c*b^2 := by ring
    _ = _ := by rw [h]; ring

theorem cycleGauge (a x : ℝ) (h : a^2 = 1) : a*x*a = x := by
  nlinarith [congrArg (fun z : ℝ => z*x) h]

theorem arcLower (z : ℝ) (hz : 0 ≤ z) (h : z ≤ 1/4) :
    (95:ℝ)/48 * z ≤ 2*(z-z^3/6) := by
  have h₂ : z^2 ≤ 1/16 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right h₂ hz]

theorem expPartial : (7:ℝ) <
    1+95/48+(95/48)^2/2+(95/48)^3/6+(95/48)^4/24+(95/48)^5/120 := by
  norm_num

theorem evenStep (k : ℝ) (hk : 1 ≤ k) :
    (2*k+3)^2 ≤ (25/9)*(2*k+1)^2 := by
  nlinarith [sq_nonneg (k-1)]

theorem oddStep (k : ℝ) (hk : 0 ≤ k) :
    (2*k+4)^2 ≤ 4*(2*k+2)^2 := by nlinarith

theorem geometricEnvelope (s : ℕ → ℝ) (a b : ℝ) (hb : 0 ≤ b)
    (h : ∀ j, s (j+1) ≤ a+b*s j) (v : ℝ) (hv : s 0 ≤ v) (hup : a+b*v ≤ v)
    (n : ℕ) : s n ≤ v := by
  induction n with
  | zero => exact hv
  | succ n ih => nlinarith [h n, mul_le_mul_of_nonneg_left ih hb]

theorem evenEnvelope :
    (9:ℝ)/49+(25/9)/49*(81/416) = 81/416 ∧ (81:ℝ)/416 < 1/5 := by
  constructor <;> norm_num

theorem oddEnvelope :
    (4:ℝ)/49+4/2401*(196/2397) = 196/2397 ∧ (196:ℝ)/2397 < 1/12 := by
  constructor <;> norm_num

theorem erasureFee (x a : ℝ) (hx : 0 ≤ x) (ha : 4/5 ≤ a)
    (h : x*a ≤ 1/12) : x ≤ 5/48 := by
  nlinarith [mul_le_mul_of_nonneg_left ha hx]

theorem sevenWays (x : ℝ) (h : x ≤ 5/48) : 7*x ≤ 3/4 := by linarith

theorem fiveWays (x : ℝ) (h : x ≤ 5/48) : 5*x ≤ 25/48 := by linarith

theorem oneSheet (m t x z L : ℕ) (h : m ≤ 5*t*x*z) (ht : t ≤ L)
    (hx : x ≤ L) (hz : z ≤ L) : m ≤ 5*L^3 := by
  calc
    _ ≤ 5*t*x*z := h
    _ ≤ 5*L*L*L := Nat.mul_le_mul (Nat.mul_le_mul (Nat.mul_le_mul_left 5 ht) hx) hz
    _ = _ := by ring

theorem intersectionSheets (a b L : ℕ) (ha : a ≤ 5*L^3) (hb : b ≤ 5*L^3) :
    a+b ≤ 10*L^3 := by linarith

theorem reservedCount (d edges n : ℕ) (u r : ℕ) (h : d ≤ edges*(r-2))
    (he : edges ≤ 3*(n+1)*u^2) : d ≤ 3*(r-2)*(n+1)*u^2 := by
  calc
    _ ≤ 3*(n+1)*u^2*(r-2) := le_trans h (Nat.mul_le_mul_right _ he)
    _ = _ := by ring

theorem posteriorLoss (d eps q r a : ℝ) (hq : d^2 ≤ q)
    (hr : r ≤ eps) (ha : a+r = q) : d^2-eps ≤ a := by linarith

theorem allSheets {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (d eps : ℝ) (h : ∀ i ∈ s, d^2-eps ≤ p i) :
    (s.card : ℝ)*(d^2-eps) ≤ ∑ i ∈ s, p i := by
  simpa only [sum_const, nsmul_eq_mul] using sum_le_sum h

theorem traversal (s : ℕ → ℝ) (m : ℝ)
    (h : ∀ j, s (j+1) ≤ 3/4*s j) (h₀ : s 0 ≤ m)
    (n : ℕ) : s n ≤ (3/4)^n*m := by
  induction n with
  | zero => simpa using h₀
  | succ n ih =>
    rw [pow_succ]
    nlinarith [h n]

theorem twoCuts (x y z : ℝ) (h : x ≤ y+z) (a b : ℝ) (ha : y ≤ a) (hb : z ≤ b) :
    x ≤ a+b := by linarith

theorem projectedOdd (p n : ℝ) :
    ((p-n)/2)^2 + ((p+n)/2)^2 = (p^2+n^2)/2 := by ring

theorem densityNorm {ι : Type*} (s : Finset ι) (p w : ι → ℝ) (b : ℝ)
    (hp : ∀ j ∈ s, 0 ≤ p j) (hw : ∀ j ∈ s, 0 ≤ w j)
    (hb : ∀ j ∈ s, p j ≤ b) (h : ∑ j ∈ s, w j*p j = 1) :
    (∑ j ∈ s, w j*(p j)^2) ≤ b := by
  calc
    _ ≤ ∑ j ∈ s, w j*p j*b := by
      apply sum_le_sum
      intro j hj
      rw [sq, ← mul_assoc]
      exact mul_le_mul_of_nonneg_left (hb j hj) (mul_nonneg (hw j hj) (hp j hj))
    _ = b := by rw [← sum_mul, h, one_mul]

theorem layerProduct (s : ℕ → ℝ) (q b : ℝ) (hq : 0 ≤ q)
    (h : ∀ j, s (j+1) ≤ q*s j) (h₀ : s 0 ≤ b)
    (n : ℕ) : s n ≤ q^n*b := by
  induction n with
  | zero => simpa using h₀
  | succ n ih =>
    rw [pow_succ]
    nlinarith [h n, mul_le_mul_of_nonneg_left ih hq]

theorem orthogonalStacks {ι : Type*} (s : Finset ι) (p r : ι → ℝ)
    (b : ℝ) (h : ∀ j ∈ s, r j ≤ b*p j) :
    ∑ j ∈ s, r j ≤ b*∑ j ∈ s, p j := by
  rw [mul_sum]
  exact sum_le_sum h

theorem stretchMean (m r s : ℝ) (hr : 0 < r) :
    r*(m/r)+s*(m-r*(m/r)) = m := by
  field_simp
  ring

theorem stretchMass (q s : ℝ) (hq : q ≤ 1) (hs : s ≤ 1/2) :
    q+s*(1-q) ≤ (1+q)/2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hq) (sub_nonneg.mpr hs)]

theorem nodeFactor (j r : ℝ) (hj : j ≤ r) (hr : 0 < r) :
    r/(2*r-j) ≤ 1 := by
  rw [div_le_iff₀ (by linarith : 0 < 2*r-j)]
  linarith

theorem interpolationBound {ι : Type*} (s : Finset ι) (f l : ι → ℝ)
    (b k : ℝ) (hb : 0 ≤ b) (h : ∀ j ∈ s, |f j| ≤ b) (hc : ∑ j ∈ s, |l j| ≤ k) :
    |∑ j ∈ s, l j*f j| ≤ k*b := by
  calc
    _ ≤ ∑ j ∈ s, |l j*f j| := abs_sum_le_sum_abs _ _
    _ ≤ ∑ j ∈ s, |l j| * b := by
      apply sum_le_sum
      intro j hj
      rw [abs_mul]
      exact mul_le_mul_of_nonneg_left (h j hj) (abs_nonneg _)
    _ ≤ k*b := by rw [← sum_mul]; exact mul_le_mul_of_nonneg_right hc hb

theorem stretchRate (q w : ℝ) (h : 3/8 ≤ w*(1-q)) :
    3/16 ≤ w*(1-(1+q)/2) := by linarith

theorem centeringNorm (c : ℝ) :
    (1-c)^2 + 2*c*(1-c) = 1-c^2 := by ring

theorem bernoulliMoment (p x : ℝ) :
    (1-p)+p*x = 1-p*(1-x) := by ring

theorem lowTailCost (w W p x : ℝ) (hp : 0 ≤ p)
    (h : 3/4 ≤ w*p) (ht : w ≤ 2*W*(1-x)) :
    3/8 ≤ W*(1-((1-p)+p*x)) := by
  nlinarith [mul_le_mul_of_nonneg_left ht hp]

theorem markovExponent (h w : ℝ) (hw : 0 < w) :
    h/(4*w) - h*(3/(8*w)) = -h/(8*w) := by field_simp; ring

theorem highEnergy {ι : Type*} (s : Finset ι) (p z : ι → ℝ) (h : ℝ)
    (hp : ∀ j ∈ s, 0 ≤ p j) (hz : ∀ j ∈ s, h/4 ≤ z j) :
    h*(∑ j ∈ s, p j) ≤ 4*(∑ j ∈ s, z j*p j) := by
  rw [mul_sum, mul_sum]
  apply sum_le_sum
  intro j hj
  nlinarith [mul_le_mul_of_nonneg_right (hz j hj) (hp j hj)]

theorem varianceEnergy {ι : Type*} (s : Finset ι) (p w : ι → ℝ) (m : ℝ)
    (hw : ∑ j ∈ s, w j = 1) (hm : ∑ j ∈ s, w j*p j = m) :
    (∑ j ∈ s, w j*(p j-m)^2) = (∑ j ∈ s, w j*(p j)^2)-m^2 := by
  calc
    _ = ∑ j ∈ s, (w j*(p j)^2-2*m*(w j*p j)+w j*m^2) := by
      exact sum_congr rfl fun _ _ => by ring
    _ = _ := by
      rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← sum_mul, hw, hm]
      ring

theorem affinityAlgebra (p q : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    (Real.sqrt p - Real.sqrt q)^2 = p+q-2*Real.sqrt p*Real.sqrt q := by
  nlinarith [Real.sq_sqrt hp, Real.sq_sqrt hq]

theorem coupledEnergy (x y z t : ℝ) (h : 1-x ≤ t*z) (hy : 0 ≤ y) :
    2*(1-x)*y ≤ 2*t*(z*y) := by
  nlinarith [mul_le_mul_of_nonneg_right h hy]

theorem seriesSmall (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1/2) :
    (1+x)/(1-x)^3-1 ≤ 22*x := by
  have hd : 0 < (1-x)^3 := by
    have h : 0 < 1-x := by linarith
    positivity
  rw [sub_le_iff_le_add, div_le_iff₀ hd]
  have hm : 0 ≤ 22*x^2-54*x+36 := by
    nlinarith [sq_nonneg x]
  have h := mul_nonneg (show 0 ≤ x*(1/2-x) by
    exact mul_nonneg hx (by linarith)) hm
  nlinarith

theorem seriesLarge (x : ℝ) (h : 1/2 ≤ x) : 1 ≤ 22*x := by linarith

theorem resampleOne (r w τ u : ℝ) (hu : τ*w/2 ≤ u)
    (ht : 0 ≤ τ) (hr : r ≤ 1) (h : 3/8 ≤ w*(1-r)) :
    3*τ/16 ≤ u*(1-r) := by
  nlinarith [mul_le_mul_of_nonneg_left h ht,
    mul_le_mul_of_nonneg_right hu (sub_nonneg.mpr hr)]

theorem resampleMany (r w τ u : ℝ) (hu : τ*w/2 ≤ u)
    (ht : 0 ≤ τ) (hr : r^2 ≤ 1) (h : 3/4 ≤ w*(1-r^2)) :
    3*τ/16 ≤ u*(1-r^2)/2 := by
  nlinarith [mul_le_mul_of_nonneg_left h ht,
    mul_le_mul_of_nonneg_right hu (sub_nonneg.mpr hr)]

theorem freezingTV (a b c d x z : ℝ)
    (ha : a ≤ x) (hb : b ≤ z) (hc : c ≤ x) (hd : d ≤ a+b+c) :
    d ≤ z+2*x := by linarith

theorem necessaryCost (δ v h l I : ℝ) (hh : 0 ≤ h)
    (hv : 0 ≤ v) (hδ : 0 ≤ δ) (hd : δ ≤ 2*v)
    (hc : 3*h*v^2 ≤ 32*l*I) :
    3*δ^2*h ≤ 512*l*I := by
  have he : δ^2 ≤ 4*v^2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right he hh]

theorem jointCost (δ v h l I : ℝ) (hh : 0 ≤ h)
    (hv : 0 ≤ v) (hd : 0 ≤ δ) (hδ : δ/2 ≤ 2*v)
    (hc : 3*h*v^2 ≤ 32*l*I) :
    3*δ^2*h ≤ 2048*l*I := by
  have he : δ^2 ≤ 16*v^2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_right he hh]

theorem decoderCost (a b x y δ : ℝ) (ha : δ ≤ a) (hb : a ≤ b+x+y)
    (h : x+y ≤ δ/2) : δ/2 ≤ b := by linarith

theorem simultaneousCost {ι : Type*} (s : Finset ι) (p : ι → ℝ) (c : ℝ)
    (h : ∀ j ∈ s, c ≤ p j) :
    (s.card : ℝ)*c ≤ ∑ j ∈ s, p j := by
  simpa only [sum_const, nsmul_eq_mul] using sum_le_sum h

theorem roomTriangle (a b c d h : ℝ) (ha : a ≤ b+c) (hb : b ≤ d+h) :
    a ≤ c+d+h := by linarith

theorem roomThreshold (a b c d : ℝ) (h : d ≤ a+b+c) (hc : c ≤ d/2) :
    d/2 ≤ a+b := by linarith

theorem conformalCheck (q : ℝ) :
    (1+3*q)*(1+3*q^3)-(1+3*q^2)^2 = 3*q*(1-q)^2 := by ring

#print axioms besselSmall
#print axioms besselLarge
#print axioms besselGap
#print axioms conditionalPosterior
#print axioms binaryErasure
#print axioms signNoise
#print axioms signNoiseUnit
#print axioms cone
#print axioms tvSquared
#print axioms edgeGauge
#print axioms edgeChain
#print axioms cycleGauge
#print axioms arcLower
#print axioms expPartial
#print axioms evenStep
#print axioms oddStep
#print axioms geometricEnvelope
#print axioms evenEnvelope
#print axioms oddEnvelope
#print axioms erasureFee
#print axioms sevenWays
#print axioms fiveWays
#print axioms oneSheet
#print axioms intersectionSheets
#print axioms reservedCount
#print axioms posteriorLoss
#print axioms allSheets
#print axioms traversal
#print axioms twoCuts
#print axioms projectedOdd
#print axioms densityNorm
#print axioms layerProduct
#print axioms orthogonalStacks
#print axioms stretchMean
#print axioms stretchMass
#print axioms nodeFactor
#print axioms interpolationBound
#print axioms stretchRate
#print axioms centeringNorm
#print axioms bernoulliMoment
#print axioms lowTailCost
#print axioms markovExponent
#print axioms highEnergy
#print axioms varianceEnergy
#print axioms affinityAlgebra
#print axioms coupledEnergy
#print axioms seriesSmall
#print axioms seriesLarge
#print axioms resampleOne
#print axioms resampleMany
#print axioms freezingTV
#print axioms necessaryCost
#print axioms jointCost
#print axioms decoderCost
#print axioms simultaneousCost
#print axioms roomTriangle
#print axioms roomThreshold
#print axioms conformalCheck

end String190
