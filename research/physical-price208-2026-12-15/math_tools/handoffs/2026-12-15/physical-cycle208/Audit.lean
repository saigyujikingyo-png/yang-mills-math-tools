import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite identities in the DC audit. Densities are relative to counting measure. -/
noncomputable section
namespace Cycle208
open Finset
variable {ι κ : Type*}

section Density

theorem quotientSum (s : Finset ι) (f : ι → ℝ) (d : ℝ) :
    (∑ i ∈ s, f i)/d = ∑ i ∈ s, f i/d := by
  simp only [div_eq_mul_inv, sum_mul]

theorem bridgeNormalize (s : Finset ι) (l r : ι → ℝ)
    (hp : (∑ i ∈ s, l i * r i) ≠ 0) :
    (∑ i ∈ s, l i * r i / (∑ j ∈ s, l j * r j)) = 1 := by
  rw [← quotientSum]
  exact div_self hp

theorem ordinaryArc (n : ℕ) (a s l r : ℝ) (hs : s ≠ 0) :
    a / s^(2*n+1) * (l*s)^n * (s*r)^(n+1) = a*l^n*r^(n+1) := by
  rw [show 2*n+1 = n+(n+1) by omega, pow_add, mul_pow, mul_pow]
  field_simp

theorem rootDensity (p x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    p / Real.sqrt (x*y) / Real.sqrt (x*y) = p/(x*y) := by
  rw [← div_mul_eq_div_div, ← sq, Real.sq_sqrt (by positivity)]

theorem ringNormalize (s : Finset ι) (x a b : ι → ℝ)
    (ha : ∀ i ∈ s, a i ≠ 0) (hb : ∀ i ∈ s, b i ≠ 0)
    (hx : (∑ i ∈ s, x i) = 1) :
    (∑ i ∈ s, a i*b i*(x i/(a i*b i))) = 1 := by
  refine Eq.trans (sum_congr rfl ?_) hx
  intro i hi
  exact mul_div_cancel₀ _ (mul_ne_zero (ha i hi) (hb i hi))

theorem testPower (n : ℕ) (q x y s j h : ℝ)
    (hx : 0 < x) (hy : 0 < y) (hq : 0 < q) (hs : 0 < s) (hj : 0 < j)
    (hh : h^(2*(n+1)) = s^(2*(n+1))*(q/(s*j))) :
    (q / (Real.sqrt (x*y)*h))^(2*(n+1)) =
       j/s^(2*n+1) * q^(2*n+1) / (x*y)^(n+1) := by
  rw [div_pow, mul_pow, hh, pow_mul (Real.sqrt (x*y)), Real.sq_sqrt (by positivity)]
  rw [show 2*(n+1) = 2*n+1+1 by omega, pow_succ q, pow_succ s]
  field_simp

theorem directionalSplit (n : ℕ) (q u v : ℝ)
    (hu : 0 < u) (hv : 0 < v) :
    q^(2*n+1) / (u*v)^(n+1) = (q/v)^n * (q/u)^(n+1) / v := by
  rw [show 2*n+1 = n+(n+1) by omega, pow_add, mul_pow, div_pow, div_pow]
  field_simp
  ring

theorem shortBridgeCorrection (n : ℕ) (j f g l r z t : ℝ)
    (hl : 0 < l) (hr : 0 < r) (hz : 0 < z) (ht : 0 < t) :
    (j*l^n*r^(n+1)/t) * (f/l)^n * (g/r)^(n+1) * (t/z) =
    j*f^n*g^(n+1)/z := by
  rw [div_pow, div_pow]
  field_simp

theorem posteriorRatio (s : Finset ι) (p q : ι → ℝ)
    (hq : ∀ i ∈ s, q i ≠ 0) (hp : (∑ i ∈ s, p i) = 1) :
    (∑ i ∈ s, q i * (p i/q i)) = 1 := by
  refine Eq.trans (sum_congr rfl ?_) hp
  intro i hi
  exact mul_div_cancel₀ _ (hq i hi)

theorem directionBudget (n : ℝ) (a b t v : ℝ)
    (hn : 1 ≤ n) (ha : a ≤ v) (hb : b ≤ v) (ht : t ≤ v) :
    (n-1)*a+n*b+t ≤ 2*n*v := by
  nlinarith [mul_le_mul_of_nonneg_left ha (sub_nonneg.mpr hn),
    mul_le_mul_of_nonneg_left hb (by linarith : 0 ≤ n)]

theorem endpointCS (s : Finset ι) (f g : ι → ℝ)
    (hf : (∑ i ∈ s, f i ^ 2) = 1)
    (hg : (∑ i ∈ s, g i ^ 2) ≤ 1) :
    (∑ i ∈ s, f i * g i)^2 ≤ 1 := by
  have h := sum_mul_sq_le_sq_mul_sq s f g
  rw [hf, one_mul] at h
  exact h.trans hg

end Density

section Projection

theorem halfReflection (s : Finset ι) (a p : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : (∑ i ∈ s, p i) = 1) :
    (∑ i ∈ s, p i*a i)^2 ≤ ∑ i ∈ s, p i*(a i)^2 := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun i => Real.sqrt (p i))
    (fun i => Real.sqrt (p i)*a i)
  simp only [← mul_assoc, ← sq, mul_pow] at h
  have he (i : ι) (hi : i ∈ s) : Real.sqrt (p i)^2 = p i :=
    Real.sq_sqrt (hp i hi)
  simp only [sum_congr rfl he, hn, one_mul] at h
  have e₁ : (∑ i ∈ s, Real.sqrt (p i)^2*a i) = ∑ i ∈ s, p i*a i :=
    sum_congr rfl (fun i hi => by rw [he i hi])
  have e₂ : (∑ i ∈ s, Real.sqrt (p i)^2*a i^2) = ∑ i ∈ s, p i*a i^2 :=
    sum_congr rfl (fun i hi => by rw [he i hi])
  rwa [e₁,e₂] at h

theorem reflectToPower (n : ℕ) (a : ℕ → ℝ) (h : ∀ j, a j ^ 2 ≤ a (j+1)) :
    a 0 ^ (2^n) ≤ a n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, pow_mul]
    rcases n with _|n
    · simpa using h 0
    have hn : 0 ≤ a 0 ^ (2^(n+1)) := by
      rw [pow_succ, pow_mul]
      exact sq_nonneg _
    exact (pow_le_pow_left₀ hn ih 2).trans (h _)

theorem changeReference (n : ℕ) (p x y l r j : ℝ)
    (hx : 0 < x) (hy : 0 < y) (hp : 0 < p) :
    (j / p^(2*n+1) * (x*y)^(n+1)) * l^n * r^(n+1) / y =
      j * (l/(p/y))^n * (r/(p/x))^(n+1) := by
  rw [show 2*n+1 = n+(n+1) by omega, pow_add, mul_pow, div_pow, div_pow]
  simp only [div_pow]
  field_simp
  ring

theorem bothDirections (n r a b : ℝ) :
    min (r + (n-1)*a + n*b) (r + n*a + (n-1)*b) =
    r+n*(a+b)-max a b := by
  rcases le_total a b with h|h
  · rw [max_eq_right h, min_eq_right (by linarith)]
    ring
  · rw [max_eq_left h, min_eq_left (by linarith)]
    ring

theorem smallGains (n d b a c r : ℝ) (hn : 1 ≤ n)
    (ha : a ≤ b) (hc : c ≤ b) (hr : r ≤ d) :
    r + (n-1)*a + n*c ≤ d+(2*n-1)*b := by
  nlinarith [mul_le_mul_of_nonneg_left ha (sub_nonneg.mpr hn),
    mul_le_mul_of_nonneg_left hc (by linarith : 0 ≤ n)]

theorem columnContraction (s : Finset ι) (p z u : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hn : (∑ i ∈ s, p i*z i^2) ≤ 1) :
    (∑ i ∈ s, p i*z i*u i)^2 ≤ ∑ i ∈ s, p i*u i^2 := by
  have h := sum_mul_sq_le_sq_mul_sq s (fun i => Real.sqrt (p i)*z i)
    (fun i => Real.sqrt (p i)*u i)
  have hw (f : ι → ℝ) :
      (∑ i ∈ s, (Real.sqrt (p i)*f i)^2) = ∑ i ∈ s, p i*f i^2 :=
    sum_congr rfl (fun i hi => by rw [mul_pow, Real.sq_sqrt (hp i hi)])
  have he : (∑ i ∈ s, Real.sqrt (p i)*z i*(Real.sqrt (p i)*u i)) =
            ∑ i ∈ s, p i*z i*u i := by
    refine sum_congr rfl ?_
    intro i hi
    rw [mul_mul_mul_comm, ← sq, Real.sq_sqrt (hp i hi), mul_assoc]
  rw [he, hw, hw] at h
  exact h.trans (mul_le_of_le_one_left
    (sum_nonneg (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))) hn)

theorem squareColumnTilt (s : Finset ι) (p v : ι → ℝ)
    (hv : ∀ i ∈ s, 0 ≤ v i) (hn : 0 < ∑ i ∈ s, p i*v i) :
    (∑ i ∈ s, p i*(Real.sqrt (v i / (∑ j ∈ s, p j*v j)))^2) = 1 := by
  refine Eq.trans (sum_congr rfl ?_) (bridgeNormalize s p v hn.ne')
  intro i hi
  rw [Real.sq_sqrt (div_nonneg (hv i hi) hn.le), mul_div_assoc]

theorem posteriorChain (b a c d : ℝ) (hc : 0 < c) (hd : 0 < d) :
    b/c * (a/d) = (b*a)/(c*d) := by field_simp

theorem adaptiveAverage (s : Finset ι) (p q f : ι → ℝ)
    (hq : ∀ i ∈ s, q i ≠ 0) (hn : (∑ i ∈ s, p i*f i) ≠ 0) :
    (∑ i ∈ s, q i * ((p i/q i)*f i/(∑ j ∈ s, p j*f j))) = 1 := by
  refine Eq.trans (sum_congr rfl ?_) (bridgeNormalize s p f hn)
  intro i hi
  rw [← mul_div_assoc, ← mul_assoc, mul_div_cancel₀ _ (hq i hi)]

theorem actualCost (n t j c : ℝ) :
    t-(n-1)*c+2*n*j = t+(n+1)*j+(n-1)*(j-c) := by ring

end Projection

section Exchange

theorem cycleCorrection (s : Finset ι) (k f g : ι → ℝ)
    (hf : ∀ i ∈ s, f i ≠ 0) (he : (∏ i ∈ s, g i) = ∏ i ∈ s, f i) :
    (∏ i ∈ s, k i*g i/f i) = ∏ i ∈ s, k i := by
  rw [prod_div_distrib, prod_mul_distrib, he, mul_div_cancel_right₀]
  exact prod_ne_zero_iff.mpr hf

theorem crossRatio (a b c d l u r v : ℝ)
    (ha : 0 < a) (hd : 0 < d) (hl : 0 < l)
    (hu : 0 < u) (hr : 0 < r) (hv : 0 < v) :
    (l*b*v)*(u*c*r)/((l*a*r)*(u*d*v)) = b*c/(a*d) := by
  field_simp

theorem swapFull (s : Finset ι) (t : Finset κ) (a : ι → ℝ) (b : κ → ℝ)
    (p : ι → κ → ℝ) (q : ℝ) (hq : 0 < q)
    (hp : ∀ i ∈ s, ∀ j ∈ t, 0 < p i j) :
    (∑ i ∈ s, ∑ j ∈ t, p i j * (a i*b j/(q*p i j))) =
       (∑ i ∈ s, a i)*(∑ j ∈ t, b j)/q := by
  rw [sum_mul, quotientSum]
  refine sum_congr rfl ?_
  intro i hi
  rw [mul_sum, quotientSum]
  refine sum_congr rfl ?_
  intro j hj
  have h := hp i hi j hj
  field_simp

theorem rootedCycle (s : Finset ι) (p k h : ι → ℝ) (v : ℝ)
    (hv : v ≠ 0) (hk : ∀ i ∈ s, k i ≠ 0) :
    v * (∑ i ∈ s, p i * (h i/(v*k i)) * k i) = ∑ i ∈ s, p i*h i := by
  rw [mul_sum]
  refine sum_congr rfl ?_
  intro i hi
  have hn := hk i hi
  field_simp

theorem shortDonor (s : Finset ι) (l r : ι → ℝ)
    (a b : ℝ) (hb : 0 < b)
    (hl : ∀ i ∈ s, 0 < l i) :
    (∑ i ∈ s, (l i*b) * ((a*r i)/(l i*b))) = a*(∑ i ∈ s, r i) := by
  rw [mul_sum]
  exact sum_congr rfl (fun i hi => mul_div_cancel₀ _
          (mul_ne_zero (hl i hi).ne' hb.ne'))

theorem retainedAtom (a s t : ℝ) (ha : 0 < a)
    (he : a = a*s+t) (ht : 0 ≤ t) (hu : t ≤ 1-a) :
    1-(1-a)/a ≤ s ∧ s ≤ 1 := by
  constructor
  · rw [sub_le_comm, le_div_iff₀ ha]
    nlinarith
  · nlinarith

end Exchange

section Diagnostic

theorem markComplement (q e : ℝ) (hq : 0 < q) :
    (1-e)*q+e = 1+(1-e)*(q-1) ∧ (1-e)+q*(e/q) = 1 := by
  constructor
  · ring
  rw [mul_div_cancel₀ _ hq.ne']
  ring

theorem oddCoefficient (n : ℕ) (a b : ℝ) :
    (a^2*b)^n * a = a^(2*n+1)*b^n := by
  rw [mul_pow, ← pow_mul, pow_succ]
  ring

theorem oddIteration (n : ℕ) (p d k : ℝ) (f : ℕ → ℝ)
    (hf : f 0 = 1+p*(k-1))
    (h : ∀ i, f (i+1) = 1+p^2*d*(f i-1)) :
    f n = 1 + p^(2*n+1)*d^n*(k-1) := by
  induction n with
  | zero => simpa using hf
  | succ n ih =>
    rw [h n, ih, show 2*(n+1)+1 = (2*n+1)+2 by omega, pow_add, pow_succ d]
    ring

theorem tensorInterval (s : Finset ι) (f : ι → ℝ) (a b : ℝ)
    (ha : 0 ≤ a) (h : ∀ i ∈ s, a ≤ f i ∧ f i ≤ b) :
    a^s.card ≤ ∏ i ∈ s, f i ∧ (∏ i ∈ s, f i) ≤ b^s.card := by
  constructor
  · simpa using prod_le_prod (s := s) (f := fun _ => a) (g := f)
      (fun _ _ => ha) (fun i hi => (h i hi).1)
  · simpa using prod_le_prod (s := s) (f := f) (g := fun _ => b)
      (fun i hi => ha.trans (h i hi).1) (fun i hi => (h i hi).2)

theorem scalarRecovery {G : Type*} [AddCommGroup G] (u v t : G) :
    (u+v+t)-u-t = v := by
  rw [add_sub_right_comm, add_sub_cancel_left, add_sub_cancel_right]

theorem likelihoodSplit (s : Finset ι) (p q : ι → ℝ)
    (t a : ℝ) (ht : 0 ≤ t)
    (h : ∀ i ∈ s, p i ≤ t*q i) (hq : (∑ i ∈ s, q i) ≤ a) :
    (∑ i ∈ s, p i) ≤ t*a := by
  refine (sum_le_sum h).trans ?_
  rw [← mul_sum]
  exact mul_le_mul_of_nonneg_left hq ht

theorem errorUnion (n : ℕ) (e : ℝ) (he : 0 ≤ e) (hu : e ≤ 1) :
    1-(1-e)^n ≤ n*e := by
  induction n with
  | zero => simp
  | succ n ih =>
    have h := pow_le_one₀ (sub_nonneg.mpr hu) (sub_le_self 1 he) (n := n)
    rw [pow_succ, Nat.cast_succ]
    nlinarith [mul_le_mul_of_nonneg_right h he]

end Diagnostic

section ConditionalAverage

theorem inverseArc (n : ℕ) (f j z : ℝ) (hz : 0 < z) (he : j = z^n) :
    f*j*(1/z)^(n+1) = f/z := by
  rw [he, pow_succ, one_div, inv_pow]
  field_simp

theorem powerMass (n : ℕ) (x : ℝ) (h : x^(n+2) ≤ x) : x ≤ 1 := by
  by_contra! hx
  have hp : x^2 ≤ x^(n+2) := pow_le_pow_right₀ hx.le (by omega)
  nlinarith

theorem inverseMean (s : Finset ι) (a p f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) :
    (∑ i ∈ s, (p i*a i)*(f i/p i)) = ∑ i ∈ s, a i*f i := by
  refine sum_congr rfl ?_
  intro i hi
  have h := hp i hi
  field_simp

theorem conditionalDeficit (s : Finset ι) (p d : ι → ℝ) (D B : ℝ)
    (hD : (∑ i ∈ s, p i*d i) ≤ D)
    (hB : (∑ i ∈ s, p i*max (-d i) 0) ≤ B) :
    (∑ i ∈ s, p i*max (d i) 0) ≤ D+B := by
  refine le_trans ?_ (add_le_add hD hB)
  rw [← sum_add_distrib]
  apply sum_le_sum
  intro i _
  rcases le_total (d i) 0 with h | h
  · rw [max_eq_right h, max_eq_left (neg_nonneg.mpr h)]
    exact le_of_eq (by ring)
  · rw [max_eq_left h, max_eq_right (neg_nonpos.mpr h)]
    exact le_of_eq (by ring)

theorem conditionalUpper (s t : Finset ι) (p d : ι → ℝ) (D B : ℝ)
    (hB : 0 < B) (hp : ∀ i ∈ s, 0 ≤ p i) (ht : t ⊆ s)
    (h : ∀ i ∈ t, B ≤ d i)
    (hu : (∑ i ∈ s, p i * max (d i) 0) ≤ D) :
    (∑ i ∈ t, p i) ≤ D/B := by
  apply (le_div_iff₀ hB).mpr
  rw [sum_mul]
  refine le_trans ?_ hu
  apply le_trans (b := ∑ i ∈ t, p i * max (d i) 0)
  · exact sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left
       ((h i hi).trans (le_max_left _ _)) (hp i (ht hi)))
  · exact sum_le_sum_of_subset_of_nonneg ht
       (fun i hi _ => mul_nonneg (hp i hi) (le_max_right _ _))

theorem edgeEntropyGap (s : Finset ι) (p u v : ι → ℝ) (m : ℝ) :
    (∑ i ∈ s, p i*(m*u i-v i)) =
    m*(∑ i ∈ s, p i*u i) - (∑ i ∈ s, p i*v i) := by
  rw [mul_sum, ← sum_sub_distrib]
  exact sum_congr rfl (fun _ _ => by ring)

end ConditionalAverage

section Mixing

theorem dualExponent (m : ℝ) (hm : 1 ≤ m) :
    (2*m/(2*m-1))*(1-(1/m)/2) = 1 := by
  have hn : 0 < 2*m-1 := by linarith
  have hp : 0 < m := by linarith
  field_simp

theorem commonScale (r s t f : ℝ) (hr : 0 < r) (hs : 0 < s)
    (ht : 0 < t) :
    (Real.sqrt r/t)*Real.sqrt s*(Real.sqrt (r*s)*f) = r*s*f/t := by
  rw [Real.sqrt_mul hr.le]
  field_simp
  ring_nf
  rw [Real.sq_sqrt hr.le, Real.sq_sqrt hs.le]
  ring

theorem mixtureOdds (s : Finset ι) (p r t k f a : ι → ℝ)
    (v : ℝ) (hv : 0 < v) (hk : ∀ i ∈ s, 0 < k i)
    (ha : ∀ i ∈ s, 0 < a i) :
    (∑ i ∈ s, p i*r i*t i*f i/a i)/v =
      ∑ i ∈ s, (p i*r i*t i*k i/v)*(f i/k i/a i) := by
  rw [quotientSum]
  refine sum_congr rfl ?_
  intro i hi
  have hu := hk i hi
  have hw := ha i hi
  field_simp

theorem freshExterior (n j e a c x y r : ℝ) :
    r+a+(n-1)*x+n*y+2*n*e =
    r+(n-1)*(x-j+c)+n*(y-j+a)+2*n*e+j+(n-1)*((j-a)+(j-c)) := by ring

theorem priceDifference (n j e a c : ℝ) :
    (n+1)*(j+e)+(n-1)*(j+e-c) -
      (2*n*e+j+(n-1)*((j-a)+(j-c))) = j+(n-1)*a := by ring

end Mixing

#print axioms quotientSum
#print axioms bridgeNormalize
#print axioms ordinaryArc
#print axioms rootDensity
#print axioms ringNormalize
#print axioms testPower
#print axioms directionalSplit
#print axioms shortBridgeCorrection
#print axioms posteriorRatio
#print axioms directionBudget
#print axioms endpointCS
#print axioms halfReflection
#print axioms reflectToPower
#print axioms changeReference
#print axioms bothDirections
#print axioms smallGains
#print axioms columnContraction
#print axioms squareColumnTilt
#print axioms posteriorChain
#print axioms adaptiveAverage
#print axioms actualCost
#print axioms cycleCorrection
#print axioms crossRatio
#print axioms swapFull
#print axioms rootedCycle
#print axioms shortDonor
#print axioms retainedAtom
#print axioms markComplement
#print axioms oddCoefficient
#print axioms oddIteration
#print axioms tensorInterval
#print axioms scalarRecovery
#print axioms likelihoodSplit
#print axioms errorUnion
#print axioms inverseArc
#print axioms powerMass
#print axioms inverseMean
#print axioms conditionalDeficit
#print axioms conditionalUpper
#print axioms edgeEntropyGap
#print axioms dualExponent
#print axioms commonScale
#print axioms mixtureOdds
#print axioms freshExterior
#print axioms priceDifference

end Cycle208
