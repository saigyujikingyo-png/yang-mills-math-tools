import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite arithmetic, estimates and separation arguments for PSM.
   All assertions about Wilson kernels and real analytic limits are in README.md. -/
noncomputable section
namespace Prism258

open Finset
variable {ι κ : Type*}
variable {x y z a b c d u v w t : ℝ}

/- Period changes on the actual lattice. -/

theorem slantRoot (n d : ℤ) :
    ((n+d)-d, (n+d)+d) = (n,n+2*d) ∧
    ((n+d)+d, (n+d)-d) = (n+2*d,n) ∧
    n+(n+2*d) = 2*(n+d) := by
  simp only [Prod.mk.injEq]
  constructor
  · constructor <;> ring
  · exact ⟨by constructor <;> ring, by ring⟩

theorem slantPurePeriod (n l m h : ℤ) (he : l=m*n+h) :
    (-h+l) - m*n = 0 ∧ (-h-l) - m*n = -2*l := by
  subst l
  constructor <;> ring

theorem squareLower (h : 1 ≤ x) (hconv : x^3 ≤ y^2*z) :
    1 ≤ y^2*z := by
  exact le_trans (one_le_pow₀ h) hconv

theorem slideFour (n j : ℤ) :
    2*n + 4*j - 2*(n+2*j) = 0 := by ring

theorem oddLength (u v w : ℤ) :
    (2*u+1)*(2*v+1)*w + w = 2*((2*u*v+u+v+1)*w) := by ring

theorem oddFixesResidue (w m b : ℤ) :
    w+(2*m+1)*(2*b) = (w+2*b)+4*(m*b) := by ring

theorem dualTwist (w l q : ℤ) :
    q*w - q*w = 0 ∧ q*(-l)+q*l=0 ∧ (q*w)*l=w*(q*l) := by
  constructor
  · ring
  · constructor <;> ring

theorem foldedRange (n p b c : ℤ) (hn : n>0)
    (hp : -n ≤ 2*p ∧ 2*p ≤ n) (hb : -n < b ∧ b < n)
    (he : 4*p = b+c*n) : -2 ≤ c ∧ c ≤ 2 := by
  constructor
  · by_contra! h
    have hc : c ≤ -3 := by omega
    nlinarith [mul_le_mul_of_nonneg_right hc hn.le]
  · by_contra! h
    have hc : 3 ≤ c := by omega
    nlinarith [mul_le_mul_of_nonneg_right hc hn.le]

theorem noOddAlias (a c t : ℤ) (hc : -2 ≤ c ∧ c ≤ 2)
    (h : c*(2*a+1) = 4*t) : c = 0 := by
  rcases hc with ⟨h₁,h₂⟩
  interval_cases c <;> norm_num at h ⊢ <;> omega

theorem oddMatrixMoment (a b : ℝ) (m : ℕ) :
    a^(2*m+1)*b = a*b*(a^2)^m := by
  rw [← pow_mul, pow_succ]
  ring

theorem everyPhase (s : Finset ι) (g : ι → ℝ)
    (h : ∀ i ∈ s, g i ≤ 1) {i : ι} (hi : i ∈ s) :
    1 - g i ≤ s.card - ∑ j ∈ s, g j := by
  have hz : 1 - g i ≤ ∑ j ∈ s, (1 - g j) :=
    single_le_sum (f := fun j => 1 - g j) (fun j hj => sub_nonneg.mpr (h j hj)) hi
  simpa [sum_sub_distrib] using hz

theorem markedTrace (s : Finset ι) (g : ι → ℝ)
    (h : ∀ i ∈ s, g i ≤ 1) (h₁ : ∑ i ∈ s, g i = s.card) :
    ∀ i ∈ s, g i = 1 := by
  intro i hi
  linarith [everyPhase s g h hi, h i hi]

/- The mirror of a vertical cut and the slit reinserted in the rectangle. -/

theorem mirror (t x a : ℤ) :
    (a-x)+(a-t) = 2*a-(t+x) ∧ (a-x)-(a-t)=t-x ∧
    (a-(a-t),a-(a-x))=(t,x) := by
  simp only [Prod.mk.injEq]
  exact ⟨by ring, by ring, by ring, by ring⟩

theorem squareDouble (q l : ℤ) :
    (q*(4*l)-(4*q)*l,-q*(4*l)-(4*q)*l)=(0,-2*q*(4*l)) := by
  simp only [Prod.mk.injEq]
  constructor <;> ring

theorem frontAndMirror (p l a : ℤ) :
    (-p*(4*l)+(4*p)*l,p*(4*l)+(4*p)*l)=(0,2*p*(4*l)) ∧
    (a-p*(4*l)+(4*p)*l, a+p*(4*l)+(4*p)*l)=(a,a+2*p*(4*l)) := by
  simp only [Prod.mk.injEq]
  exact ⟨⟨by ring, by ring⟩, ⟨by ring, by ring⟩⟩

theorem twoMotions (y b : ℤ) :
    (y+b)+b=y+2*b ∧ (y+b)-b=y ∧ -b+b=0 := by
  exact ⟨by ring, by ring, by ring⟩

theorem mirrorSeparation (h : 0 < t) :
    t/2-t/3 = t/6 ∧ 0 < t/2-t/3 := by constructor <;> linarith

theorem HStransfer (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hx : |x| ≤ Real.sqrt a * Real.sqrt b) (hu : a ≤ u) (hv : b ≤ v) :
    |x|^2 ≤ u*v := by
  refine le_trans (pow_le_pow_left₀ (abs_nonneg x) hx 2) ?_
  rw [mul_pow, Real.sq_sqrt ha, Real.sq_sqrt hb]
  exact mul_le_mul hu hv hb (ha.trans hu)

theorem gapSquare (hk : 0 < a) (he : b ≤ a/10) :
    (-a + b/2)+b ≤ -(4*a/5) := by linarith

theorem projectionLoss (hp : 0 < u) (hs : 0 ≤ x) (ht : 0 ≤ y)
    (h : u*x+y ≤ 0) : x=0 := by
  by_contra! hx
  linarith [mul_pos hp (lt_of_le_of_ne hs (Ne.symm hx))]

theorem jointChebyshev (i j : ℕ) : i+j ≤ 2*max i j := by omega

theorem twoConstants (hc : 0 < c)
    (hw : 0 ≤ w) (ht : w*(b+a+c) ≤ a/2) :
    -(1-w)*a+w*b ≤ -a/2 := by
  nlinarith [mul_nonneg hw hc.le]

/- Finite operations in the compressed trace. -/

theorem positiveTraceIsLocal (s : Finset ι) (r : ι → ℝ)
    (hn : ∀ i ∈ s, 0 ≤ r i) (hz : ∑ i ∈ s, r i = 0)
    (g : ι → ℂ) : ∑ i ∈ s, (r i : ℂ)*g i = 0 := by
  exact sum_eq_zero (fun i hi => by
    rw [(sum_eq_zero_iff_of_nonneg hn).mp hz i hi]
    simp)

theorem pairedTrace (s : Finset ι) (m n : ι → ℂ)
    (h : ∀ i ∈ s, m i = n i) :
    ∑ i ∈ s, m i - ∑ i ∈ s, n i = 0 := by
  exact sub_eq_zero.mpr (sum_congr rfl h)

/- Evaluation at distinct nodes by the explicit separating products.
   Works over the complex numbers for the signed trace and odd moment steps. -/
theorem isolateNode [DecidableEq ι] (s : Finset ι) (f g : ι → ℂ)
    (h : ∀ i ∈ s, ∀ j ∈ s, i ≠ j → f i ≠ f j) {i : ι} (hi : i ∈ s)
    (hz : ∑ j ∈ s, g j * ∏ k ∈ s.erase i, (f j - f k) = 0) :
    g i = 0 := by
  have hn : (∏ k ∈ s.erase i, (f i-f k)) ≠ 0 := by
    apply prod_ne_zero_iff.mpr
    intro k hk
    exact sub_ne_zero.mpr (h i hi k (mem_erase.mp hk).2 (Ne.symm (mem_erase.mp hk).1))
  rw [sum_eq_single_of_mem i hi] at hz
  · exact (mul_eq_zero.mp hz).resolve_right hn
  · intro j hj hji
    have hmem : j ∈ s.erase i := mem_erase.mpr ⟨hji,hj⟩
    rw [prod_eq_zero hmem (by simp : f j - f j = 0), mul_zero]

theorem repeatedSelection (n j : ℕ) :
    (x*(y*z))^(n*j) = (x^n*y^n*z^n)^j := by
  simp only [pow_mul, mul_pow, mul_assoc]

theorem interiorCost (h : 0 ≤ x) (hy : x ≤ 1+a) (n : ℕ) :
    x^n ≤ (1+a)^n := pow_le_pow_left₀ h hy n

theorem repeatedError (M e x y : ℝ) (hm : 1 ≤ M)
    (hx : |x| ≤ M) (hy : |y| ≤ M) (he : |x-y| ≤ e) (n : ℕ) :
    |x^n - y^n| ≤ (n:ℝ)*e*M^n := by
  have hm₀ : 0 ≤ M := by linarith
  have he₀ : 0 ≤ e := (abs_nonneg _).trans he
  induction n with
  | zero => simp
  | succ n ih =>
    have hp : |y^n| ≤ M^n := by
      rw [abs_pow]
      exact pow_le_pow_left₀ (abs_nonneg y) hy n
    calc
      |x^(n+1) - y^(n+1)| =
          |(x^n-y^n)*x + y^n*(x-y)| := by rw [pow_succ, pow_succ]; ring_nf
      _ ≤ |(x^n-y^n)*x| + |y^n*(x-y)| := abs_add_le _ _
      _ ≤ ((n:ℝ)*e*M^n)*M + M^n*e := by
        rw [abs_mul, abs_mul]
        exact add_le_add (mul_le_mul ih hx (abs_nonneg _) ((abs_nonneg _).trans ih))
          (mul_le_mul hp he (abs_nonneg _) (pow_nonneg hm₀ _))
      _ ≤ ((n+1:ℕ):ℝ)*e*M^(n+1) := by
        rw [Nat.cast_succ, pow_succ]
        nlinarith [mul_le_mul_of_nonneg_left hm
         (mul_nonneg (pow_nonneg hm₀ n) he₀)]

theorem nearOneFilter (h : |1-x| ≤ a) (n : ℕ) :
    |(1-(1-x)^n) - 1| ≤ a^n := by
  rw [sub_right_comm, sub_self, zero_sub, abs_neg, abs_pow]
  exact pow_le_pow_left₀ (abs_nonneg _) h n

theorem atZeroFilter (n : ℕ) : (1:ℝ)-(1-0)^n=0 := by simp

theorem twoFilters (h : |x-1| ≤ a) (h' : |y-1| ≤ b) (hc : |y| ≤ c) :
    |x*y-1| ≤ a*c+b := by
  calc
    |x*y-1| = |(x-1)*y + (y-1)| := by ring_nf
    _ ≤ |(x-1)*y| + |y-1| := abs_add_le _ _
    _ ≤ a*c+b := by
      rw [abs_mul]
      exact add_le_add (mul_le_mul h hc (abs_nonneg _) ((abs_nonneg _).trans h)) h'

theorem totalExponent (a n d j v b : ℕ) :
    (a+1)*n*j*d + n*j*d + b*v*d =
             (a+2)*d*n*j + b*d*v := by ring

theorem principalRadius (n : ℝ) :
    (n^3)^2=n^6 ∧ (n^3)^3 * n^3 = n^12 := by constructor <;> ring

theorem filterPowers (n : ℝ) :
    n*n^2*n^9=n^12 ∧ n^2*n^10=n^12 := by constructor <;> ring

theorem separateSigns (p m : Finset ι)
    (h : ∑ _i ∈ p, (1:ℝ) + ∑ _i ∈ m, (-1:ℝ) = 0) :
    p.card=m.card := by
  simp at h
  exact_mod_cast (show (p.card:ℝ) = m.card by linarith)

theorem weightedSigns (p m : ℕ) (h : (p:ℝ)*x - (m:ℝ)*x = 0)
    (hx : x ≠ 0) : p=m := by
  rw [← sub_mul] at h
  exact_mod_cast sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_right hx)

theorem nonzeroNeedsPartner [DecidableEq ι] (s : Finset ι) (f : ι → ℂ)
    (h : ∑ i ∈ s, f i = 0) {i : ι} (hi : i ∈ s) (hn : f i ≠ 0) :
    ∃ j ∈ s, j ≠ i ∧ f j ≠ 0 := by
  by_contra! h'
  rw [sum_eq_single_of_mem i hi] at h
  · exact hn h
  · exact h'

theorem classIndicator (s : Finset κ) (a : κ → ℂ) (D : κ → ι → ℂ)
    (p : ι → ℂ) (h : ∀ i, p i = ∑ d ∈ s, a d * D d i)
    {i j : ι} (he : ∀ d ∈ s, D d i = D d j) : p i = p j := by
  rw [h, h]
  exact sum_congr rfl (fun d hd => by rw [he d hd])

/- Product majorants and finite rank lifting. -/

theorem spectralMajorant (hv : 0 ≤ v) (hl : v ≤ x)
    (h : 0 ≤ a) (m : ℕ) : a*v^m ≤ a*x^m :=
  mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hv hl m) h

theorem halfWeights (ha : 0 ≤ a) (hb : 0 ≤ b) :
    Real.sqrt (a*b)*Real.sqrt (a*b) = a*b :=
  Real.mul_self_sqrt (mul_nonneg ha hb)

theorem polarTrace (hx : 0 ≤ x) (hy : 0 ≤ y)
    (ht : t ≤ Real.sqrt x*Real.sqrt y) : 2*t ≤ x+y := by
  nlinarith [sq_nonneg (Real.sqrt x-Real.sqrt y),
    Real.sq_sqrt hx, Real.sq_sqrt hy]

theorem dropMatching (s : Finset ι) (f g : ι → ℝ)
    (hf : ∀ i ∈ s, 0 ≤ f i) (hg : ∀ i ∈ s, 0 ≤ g i) :
    ∑ i ∈ s, f i*g i ≤ (∑ i ∈ s, f i)*(∑ i ∈ s, g i) := by
  rw [sum_mul]
  exact sum_le_sum (fun i hi =>
    mul_le_mul_of_nonneg_left (single_le_sum hg hi) (hf i hi))

theorem finiteRankLift (s : Finset ι) (r : Finset κ)
    (a : ι → κ → ℝ) (h : ∀ i ∈ s, ∀ j ∈ r, |a i j| ≤ x) :
    |∑ i ∈ s, ∑ j ∈ r, a i j| ≤ (s.card:ℝ)*r.card*x := by
  calc
    _ ≤ ∑ i ∈ s, |∑ j ∈ r, a i j| := abs_sum_le_sum_abs _ _
    _ ≤ ∑ _i ∈ s, ∑ _j ∈ r, x :=
      sum_le_sum (fun i hi => le_trans (abs_sum_le_sum_abs _ _) (sum_le_sum (h i hi)))
    _ = _ := by simp [mul_assoc]

theorem smallDensity (s : Finset ι) (p q : ι → ℝ) (ht : 0 ≤ t)
    (hp : ∀ i ∈ s, p i ≤ t*q i) (hq : ∑ i ∈ s, q i ≤ 1) :
    ∑ i ∈ s, p i ≤ t := by
  refine le_trans (sum_le_sum hp) ?_
  rw [← mul_sum]
  simpa using mul_le_mul_of_nonneg_left hq ht

theorem permutationDiagonal (n : ℝ) :
    (n-1)+(n-1)^2 = n*(n-1) := by ring

theorem permutationZero (n : ℝ) (hn : 2 ≤ n) :
    (n-1) ≤ n ∧ 1 ≤ (n-1)^2 := by
  constructor
  · linarith
  · nlinarith

#print axioms slantRoot
#print axioms slantPurePeriod
#print axioms squareLower
#print axioms slideFour
#print axioms oddLength
#print axioms oddFixesResidue
#print axioms dualTwist
#print axioms foldedRange
#print axioms noOddAlias
#print axioms oddMatrixMoment
#print axioms everyPhase
#print axioms markedTrace
#print axioms mirror
#print axioms squareDouble
#print axioms frontAndMirror
#print axioms twoMotions
#print axioms mirrorSeparation
#print axioms HStransfer
#print axioms gapSquare
#print axioms projectionLoss
#print axioms jointChebyshev
#print axioms twoConstants
#print axioms positiveTraceIsLocal
#print axioms pairedTrace
#print axioms isolateNode
#print axioms repeatedSelection
#print axioms interiorCost
#print axioms repeatedError
#print axioms nearOneFilter
#print axioms atZeroFilter
#print axioms twoFilters
#print axioms totalExponent
#print axioms principalRadius
#print axioms filterPowers
#print axioms separateSigns
#print axioms weightedSigns
#print axioms nonzeroNeedsPartner
#print axioms classIndicator
#print axioms spectralMajorant
#print axioms halfWeights
#print axioms polarTrace
#print axioms dropMatching
#print axioms finiteRankLift
#print axioms smallDensity
#print axioms permutationDiagonal
#print axioms permutationZero

end Prism258
