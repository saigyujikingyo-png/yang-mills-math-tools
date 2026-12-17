import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Algebra for XL. The probability disintegrations, the physical transfer and
the limiting statements are proved in the text, not assumed as Lean axioms. -/
noncomputable section
namespace Slab180

-- XL6–10. Brier risk, conditional collision, and change of normalization.
theorem brierGain (p z : ℝ) : p^2 - (2*z*p-z^2)=(p-z)^2 := by ring

theorem brierOptimal (p z : ℝ) : 2*z*p-z^2 ≤ p^2 := by
  linarith [brierGain p z, sq_nonneg (p-z)]

theorem brierSum {ι : Type*} (s : Finset ι) (p z : ι → ℝ) :
    ∑ a ∈ s, (2*z a*p a-(z a)^2) ≤ ∑ a ∈ s, (p a)^2 :=
  Finset.sum_le_sum fun a _ => brierOptimal (p a) (z a)

theorem collisionVote (p m : ℝ) (hp : 0 ≤ p) (hm : p ≤ m) :
    p^2 ≤ m*p := by linarith [mul_le_mul_of_nonneg_right hm hp]

theorem diagonalDecompose {R : Type*} [Ring R] (d p : R) :
    d*p*d-p=(d-1)*p*d+p*(d-1) := by
  rw [sub_mul, one_mul, sub_mul, mul_sub, mul_one]
  rw [sub_add_sub_cancel]

theorem powerSplit {R : Type*} [Ring R] (p q : R) (n : ℕ) :
    p^(n+1)-q^(n+1)=(p^n-q^n)*p+q^n*(p-q) := by
  rw [pow_succ, pow_succ, sub_mul, mul_sub]
  rw [sub_add_sub_cancel]

theorem stabilityLedger (g d gd r : ℝ) (h : d-gd ≤ r) (h' : gd ≤ g) :
    d ≤ g+r := by linarith

-- XL11–15. Linear regression on copies and comparison of the two filters.
theorem repeatedMoments (t x : ℝ) :
    t*x+t*(t-1)*x^2=t*x*(1+(t-1)*x) := by ring

theorem projectionSquare (t x z : ℝ) :
    (t*x-(2*z*(t*x)-z^2*(t*x*(1+(t-1)*x)))*(1+(t-1)*x))
      = t*x*(1-z*(1+(t-1)*x))^2 := by ring

theorem regressionUpper (t x z : ℝ) (ht : 0 ≤ t) (hx : 0 ≤ x) :
    (2*z*(t*x)-z^2*(t*x*(1+(t-1)*x)))*(1+(t-1)*x) ≤ t*x := by
  have h := mul_nonneg (mul_nonneg ht hx) (sq_nonneg (1-z*(1+(t-1)*x)))
  linarith [projectionSquare t x z]

theorem regressionEquality (t x z : ℝ) (hz : z*(1+(t-1)*x)=1) :
    (2*z*(t*x)-z^2*(t*x*(1+(t-1)*x)))*(1+(t-1)*x) = t*x := by
  have h := projectionSquare t x z
  rw [hz] at h
  linarith

theorem filterPower (x : ℝ) (h : 0 ≤ x) (h' : x ≤ 1) (n : ℕ) :
    1-x^n ≤ (n:ℝ)*(1-x) := by
  induction n with
  | zero => simp
  | succ n ih =>
    have a := mul_le_mul_of_nonneg_right (pow_le_one₀ h h' (n := n))
      (show 0 ≤ 1-x by linarith)
    rw [pow_succ, Nat.cast_succ]
    linarith

theorem filterError (x t s y : ℝ) (hx : 0 ≤ x) (hx' : x ≤ 1)
    (ht : 0 ≤ t) (hs : 0 ≤ s) (hy : y ≤ 1) (hxy : y ≤ s*x) :
    t*(y*(1+(t-1)*x)-t*x) ≤ s*(1+(t-1)*x) := by
  have a := mul_nonneg (mul_nonneg ht (mul_nonneg ht hx)) (sub_nonneg.mpr hy)
  have b := mul_nonneg (mul_nonneg ht (sub_nonneg.mpr hxy)) (sub_nonneg.mpr hx')
  have c := mul_nonneg hs (add_nonneg (sub_nonneg.mpr hx')
    (mul_nonneg ht (sq_nonneg x)))
  linarith

theorem filterBound (x t : ℝ) (hx : 0 ≤ x) (hx' : x ≤ 1)
    (ht : 0 ≤ t) (s : ℕ) :
    t*((1-(1-x)^s)*(1+(t-1)*x)-t*x) ≤ (s:ℝ)*(1+(t-1)*x) := by
  apply filterError x t s _ hx hx' ht (Nat.cast_nonneg s)
  · linarith [pow_nonneg (sub_nonneg.mpr hx') s]
  · have h := filterPower (1-x) (sub_nonneg.mpr hx') (by linarith) s
    rw [sub_sub_cancel] at h
    exact h

theorem twoSamples (x : ℝ) (hx : 0 ≤ x) :
    (x-x^2)*(1+x) ≤ 2*(2*x-x*(1+x)) := by
  linarith [mul_nonneg hx (sq_nonneg (1-x))]

-- XL16–23. Two-copy noise and the maximum coordinate test.
theorem twinVariance (x y z : ℝ) :
    (x-y)^2 ≤ 2*((x-z)^2+(y-z)^2) := by
  linarith [sq_nonneg (x+y-2*z)]

theorem twinSquares (a b c : ℝ) :
    (a-c)^2 + (b-c)^2 - (a-b)^2/2 = 2*(c-(a+b)/2)^2 := by ring

theorem guessSplit (hi hj dij : ℝ) :
    hi*(hj-hi)=hi*(hj-dij)+hi*(dij-hi) := by ring

theorem twoErrors (a b e : ℝ) (ha : a^2 ≤ e) (hb : b^2 ≤ e) :
    (a+b)^2 ≤ 4*e := by linarith [sq_nonneg (a-b)]

theorem tensorExample (k z : ℝ) :
    (1-z)+z*k=1-z*(1-k) := by ring

theorem dualThreshold (a p g : ℝ) (ha : 3/4 ≤ a) (hp : 1/4+g ≤ p)
    (hap : a+p ≤ 1) : g ≤ 0 := by linarith

-- XL24–31. Row rounding, class counting and the joint projection.
theorem rowEnergy (x : ℝ) (hx : 0 ≤ x) (h : x ≤ 1) :
    0 ≤ x^2-x^3 ∧ x^2-x^3 ≤ x-x^2 := by
  constructor
  · linarith [mul_nonneg (sq_nonneg x) (sub_nonneg.mpr h)]
  · linarith [mul_nonneg hx (sq_nonneg (1-x))]

theorem squareIdentity (x y : ℝ) : (x-y)^2=x^2+y^2-2*x*y := by ring

theorem largeNeighbour (t w r : ℝ) (ht : 0 < t)
    (hw : t/2 ≤ w) (hr : 0 ≤ r) (he : w*r ≤ t^5/2) :
    r ≤ (t^2)^2 := by
  apply le_of_mul_le_mul_left _ ht
  linarith [mul_le_mul_of_nonneg_right hw hr]

theorem smallTail (t w : ℝ) (ht : 0 < t)
    (he : w*(t/2)^2 ≤ t^5/2) : w ≤ 2*t^3 := by
  apply le_of_mul_le_mul_right _ (sq_pos_of_pos ht)
  linarith

theorem sameCluster (t x y : ℝ) (ht : 0 < t) (hu : t ≤ 1/16)
    (hx : t-t^2 ≤ x) (hy : x-y ≤ 2*t^2) : t/2 < y := by
  linarith [mul_le_mul_of_nonneg_left hu ht.le]

theorem weightedBad (t e b : ℝ) (h : b*(t^5/2) ≤ 2*e) :
    b*t^5 ≤ 4*e := by linarith

theorem classResidual (mass x : ℝ) (h : x ≤ 6*mass) :
    x+x ≤ 12*mass := by linarith

theorem roundingTrace (d j dj a b : ℝ) (hd : d-j ≤ 7*a+b)
    (hj : j-dj ≤ 12*a) : d+j-2*dj ≤ 31*a+b := by linarith

theorem compressedTrace (r t pq q : ℝ) (h : r ≤ t) (hh : pq ≤ q) :
    r+pq ≤ t+q := add_le_add h hh

theorem classProjection (k x : ℝ) (hk : 1 ≤ k) (hx : 0 ≤ x) :
    x ≤ k*x := by linarith [mul_le_mul_of_nonneg_right hk hx]

theorem blockBoundary (p q k : ℝ) (hq : p ≤ q)
    (hk : 0 ≤ k) : k*p ≤ k*q := by
  exact mul_le_mul_of_nonneg_left hq (by linarith)

theorem blockDifference (x y z : ℝ) :
    (x-y)^2 + 2*(x-y)*(y-z) + (y-z)^2=(x-z)^2 := by ring

-- XL34–42. One shell, every chamber, and all thicknesses.
theorem varianceDrop (x y z : ℝ) :
    (x-y)^2 = x^2-y^2-2*y*(x-y) ∧ (x-z)-(y-z)=x-y := by
  constructor <;> ring

theorem shellOneStep (d a b u n Q : ℝ) (hn : 1 ≤ n) (ha : 0 ≤ a)
    (hb : b ≤ u) (hq : d-a-Q ≤ n*(b-a)) : d-Q ≤ n*u := by
  linarith [mul_le_mul_of_nonneg_left hb (show 0 ≤ n by linarith),
    mul_nonneg (sub_nonneg.mpr hn) ha]

theorem shellProjection (d a b q : ℝ) (ha : a ≤ b)
    (hq : q=(d-a)-(b-a)) : d-q=b ∧ q ≤ d-a := by constructor <;> linarith

theorem telescope (v : ℕ → ℝ) (m : ℕ) :
    ∑ i ∈ Finset.range m, (v (i+1)-v i)=v m - v 0 := by
  induction m with
  | zero => simp
  | succ m ih => rw [Finset.sum_range_succ, ih]; ring

theorem sumLoss (c f err : ℕ → ℝ) (m : ℕ) (n : ℝ)
    (h : ∀ i ∈ Finset.range m,
      c (i+1) - c i - f i ≤ n * err i) :
    c m - c 0 - ∑ i ∈ Finset.range m, f i ≤ n * ∑ i ∈ Finset.range m, err i := by
  have b := Finset.sum_le_sum h
  rw [Finset.sum_sub_distrib, telescope, ← Finset.mul_sum] at b
  exact b

theorem sumCopies (c err a : ℕ → ℝ) (R : ℕ)
    (h : ∀ j ∈ Finset.range R, err j ≤ 2*(c (j+1)-c j)+a j) :
    ∑ j ∈ Finset.range R, err j ≤ 2*(c R-c 0)+∑ j ∈ Finset.range R, a j := by
  have b := Finset.sum_le_sum h
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, telescope] at b
  exact b

theorem chamberLedger (N R : ℕ) (c f err a : ℕ → ℕ → ℝ)
    (n : ℝ) (hn : 0 ≤ n)
    (hl : ∀ j ∈ Finset.range R, ∀ i ∈ Finset.range N,
      c j (i+1)-c j i-f j i ≤ n*err j i)
    (hu : ∀ i ∈ Finset.range N, ∀ j ∈ Finset.range R,
      err j i ≤ 2*(c (j+1) (i+1)-c j (i+1))+a j i) :
    (∑ j ∈ Finset.range R,
      (c j N - c j 0 - ∑ i ∈ Finset.range N, f j i)) ≤
      n*(∑ i ∈ Finset.range N,
        (2*(c R (i+1)-c 0 (i+1))+∑ j ∈ Finset.range R, a j i)) := by
  have h₁ := Finset.sum_le_sum (s := Finset.range R)
    (fun j hj => sumLoss (c j) (f j) (err j) N n (hl j hj))
  rw [← Finset.mul_sum, Finset.sum_comm] at h₁
  refine h₁.trans (mul_le_mul_of_nonneg_left ?_ hn)
  exact Finset.sum_le_sum (fun i hi => sumCopies (fun j => c j (i+1))
    (fun j => err j i) (fun j => a j i) R (hu i hi))

theorem positiveMargin (B g : ℝ) (hb : B ≤ 1/4) (hg : 0 < g)
    (h : 1/4+g ≤ B) : False := by linarith

-- XL46–53. Reversed arrows and simultaneous correct decoding.
theorem powerFromOuter (x : ℝ) (hx : 0 ≤ x) (hu : x ≤ 1) (n : ℕ) :
    x-x^(n+1) ≤ (n:ℝ)*(1-x) := by
  have a := filterPower x hx hu n
  have b := pow_le_one₀ hx hu (n := n)
  rw [pow_succ]
  linarith [mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr b)]

theorem reverseBound (v w q n e : ℝ) (he : e ≤ w) (hn : 1 ≤ n)
    (h : v-w-q ≤ (n-1)*e) : v ≤ q+n*w := by
  linarith [mul_le_mul_of_nonneg_left he (sub_nonneg.mpr hn)]

theorem recursiveCost (x y z a b n m : ℝ) (hn : 0 ≤ n)
    (hx : x ≤ a+n*y) (hy : y ≤ b+m*z) : x ≤ a+n*b+(n*m)*z := by
  linarith [mul_le_mul_of_nonneg_left hy hn]

theorem classVital (d c m g b h : ℝ) (hh : d ≤ m+h) (hc : c ≥ m-b)
    (hg : g ≥ c-2*b) : d-g ≤ h+3*b := by linarith

theorem roundingCost (x d t r : ℝ) (h : d-x ≤ 7*t+r+2*(12*t)) :
    d-x ≤ 31*t+r := by linarith

theorem maximumMass {ι : Type*} (s : Finset ι) (e w : ι → ℝ) (total : ℝ)
    (h : ∀ i ∈ s, w i ≤ 2*e i) (he : ∑ i ∈ s, e i ≤ total) :
    ∑ i ∈ s, w i ≤ 2*total := by
  have h' := Finset.sum_le_sum h
  rw [← Finset.mul_sum] at h'
  linarith

theorem reverseMartingaleCost (p q e : ℝ) (hp : p ≤ e+q) (hq : q ≤ 2*e) :
    p ≤ 3*e := by linarith

theorem majorityMistake (p q : ℝ) (hq : p ≤ q) (h : p+q ≤ 1) :
    p ≤ 1/2 := by linarith

theorem balancedMass (p d a : ℝ) (ha : 0 ≤ a) (hp : 0 ≤ p)
    (hd : d ≤ (1-p)*(a/2)+p/2) (h : a ≤ d) : a ≤ p := by
  linarith [mul_nonneg hp ha]

theorem colourCost (a d : ℝ) : d-a*d=(1-a)*d := by ring

-- XL54–56. Scalar chain rule.
theorem chainIdentity (s t a x : ℝ) : (s-a)+(a-x)+(x-t)=s-t := by ring

-- XL57–72. Ordered class projections, moving signs and thresholding.
theorem nestingLeakage (k a b d : ℝ) (ha : 1 ≤ a) (hk : a ≤ k)
    (hb : 1 ≤ b) (hd : d ≤ a) (hg : d+1 ≤ b) :
    a*b ≤ k*(k+1)*(b-d) := by
  have hv : 0 ≤ k := by linarith
  have h₁ : a*b ≤ k*b := mul_le_mul_of_nonneg_right hk (by linarith)
  have h₂ : b ≤ (k+1)*(b-d) := by
    linarith [mul_nonneg hv (show 0 ≤ b-d-1 by linarith)]
  linarith [mul_le_mul_of_nonneg_left h₂ hv]

theorem splitProjector {R : Type*} [Ring R] (q p : R)
    (hq : q*q=q) (hp : p*p=p) (h : q*p=p) (hh : p*q=p) :
    (q-p)*(q-p)=q-p := by
  rw [sub_mul, mul_sub, mul_sub, hq, h, hh, hp, sub_self, sub_zero]

theorem orthogonalSteps {R : Type*} [Ring R] (p q r s : R)
    (hpr : p*r=p) (hps : p*s=p) (hqr : q*r=q) (hqs : q*s=q) :
    (q-p)*(s-r)=0 := by
  rw [sub_mul, mul_sub, mul_sub, hpr, hps, hqr, hqs, sub_self, sub_self, sub_zero]

theorem telescopingSteps {R : Type*} [Ring R] (p q r : R) :
    (r-q)+(q-p)=r-p := by rw [sub_add_sub_cancel]

theorem subspaceCompression (x y j q : ℝ)
    (h : j-x ≤ q) (h' : y ≤ j) : y-x ≤ q := by linarith

theorem maximalSquare (x y : ℝ) (hx : 0 ≤ x) (h : x^2 ≤ 2*y*x) :
    x^2 ≤ 4*y^2 := by
  rcases hx.eq_or_lt with a|a
  · rw [← a]
    linarith [sq_nonneg y]
  · have h' : x ≤ 2*y := by
      apply le_of_mul_le_mul_right _ a
      linarith
    linarith [mul_nonneg (show 0 ≤ 2*y-x by linarith) (show 0 ≤ 2*y+x by linarith)]

theorem commonVector (a b c : ℝ) :
    (a-b-c)^2 ≤ 3*(a^2+b^2+c^2) := by
  linarith [sq_nonneg (a+b), sq_nonneg (a+c), sq_nonneg (b-c)]

theorem signBound (p q : ℝ) (hp : -1 ≤ p) (hp' : p ≤ 1)
    (hq : -1 ≤ q) (hq' : q ≤ 1) :
    -1 ≤ (p-q)/2 ∧ (p-q)/2 ≤ 1 := by constructor <;> linarith

theorem signEnergy (p q : ℝ) :
    (p/2-q/2)^2=(p-q)^2/4 := by ring

theorem thresholdCross (x y : ℝ) :
    (y-x)^2/4 ≤ (x^2+y^2)/2 := by linarith [sq_nonneg (x+y)]

theorem thresholdPositive (x y : ℝ) (h : 0 ≤ x) (h' : x ≤ y) :
    (y-x)^2/4 ≤ (y^2-x^2)/2 := by
  linarith [mul_nonneg (sub_nonneg.mpr h') (show 0 ≤ y+3*x by linarith)]

theorem thresholdNegative (x y : ℝ) (h : y ≤ 0) (h' : x ≤ y) :
    (y-x)^2/4 ≤ (x^2-y^2)/2 := by
  linarith [mul_nonneg (sub_nonneg.mpr h') (show 0 ≤ -x-3*y by linarith)]

theorem thresholdVote (u a m : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 1)
    (hm : 0 ≤ m) (h : (1+u)*a ≤ 1+m) :
    2*u*a-2*m ≤ (1+u)*(2*a*(1-a)) := by
  linarith [mul_le_mul_of_nonneg_left h ha,
    mul_le_mul_of_nonneg_right ha' hm]

theorem thresholdBalance (t d q c e : ℝ) (ht : t ≤ 1)
    (hq : 0 ≤ q) (hc : 0 ≤ c) (h : d ≤ 4*(t*q))
    (hm : t*q-2*e ≤ (1+t)*c) :
    d ≤ 4*q ∧ d ≤ 8*c+8*e := by
  constructor
  · linarith [mul_le_mul_of_nonneg_right ht hq]
  · linarith [mul_le_mul_of_nonneg_right ht hc]

theorem jointBit (p d q c e : ℝ) (hp : p ≤ 4*d+e)
    (hq : d ≤ 4*q) (hc : d ≤ 8*c+8*e) (he : 0 ≤ e) :
    p ≤ 16*min q (2*c)+33*e := by
  rcases le_total q (2*c) with h|h
  · rw [min_eq_left h]
    linarith
  · rw [min_eq_right h]
    linarith

theorem classifierLoss (p t e : ℝ) (he : 0 ≤ e) (h : p ≤ t+2*e) :
    p-4*e ≤ t := by linarith

-- XL73–76. Local frames and centre references.
theorem lengths : max (3*4) (4+1+4+1) = (12:ℕ) := by decide

theorem relativeCentres (x y z : Bool) :
    xor (xor x z) (xor y z) = xor x y := by cases x <;> cases y <;> cases z <;> rfl

theorem doubleGate (x y z : Bool) (h : xor x z = xor y z) :
    x = y := by cases x <;> cases y <;> cases z <;> simp_all

-- XL77–100. Removing endpoints, two truncations and the fixed half-slab.
theorem annularCancel (a b c d l r u v : ℝ) :
    (l*a*r)*(u*b*v)*(c*d)=(l*c*v)*(u*d*r)*(a*b) := by ring

theorem intersectionKernel (p q x y : ℝ) :
    (p*x)*(q*y)=(p*q)*(x*y) := by ring

theorem posteriorLift (p q s k l a b : ℝ) (hk : 0 ≤ k)
    (hp : p ≤ k*q+a) (hq : q ≤ l*s+b) :
    p ≤ a+k*b+k*l*s := by
  linarith [mul_le_mul_of_nonneg_left hq hk]

theorem twoErrorsGate (d p a e : ℝ) (hd : d ≤ 2*p) (hp : p ≤ a+e) :
    d/2 ≤ a+e := by linarith

theorem posteriorRecursion (z w k l t a : ℝ) (hk : 0 ≤ k) (hl : 0 ≤ l)
    (h : z/2 ≤ w+t+k*l*a) (ha : a ≤ 2*w) :
    z ≤ 2*t+2*(1+2*k*l)*w := by
  linarith [mul_le_mul_of_nonneg_left ha (mul_nonneg hk hl)]

theorem fixedHalfSlab (z w y t u k l : ℝ) (hk : 0 ≤ k) (hl : 0 ≤ l)
    (h : z ≤ 2*t+2*(1+2*k*l)*w) (hw : w ≤ 2*u+y) :
    z ≤ 2*t+4*(1+2*k*l)*u+2*(1+2*k*l)*y := by
  linarith [mul_le_mul_of_nonneg_left hw (mul_nonneg hk hl), hw]

theorem cutoffCounterexample : (39:ℝ)/529 < 313/4025 := by norm_num

theorem radiiCheck : (1:ℝ)/4 < 9/32 ∧ (9:ℝ)/32 < 11/32 ∧ (11:ℝ)/32 < 3/8 := by
  norm_num

theorem tableError (k e : ℝ) : 2*e+k*(2*e)+e=(3+2*k)*e := by ring

-- Discretization and physical controls.

theorem binArrows (n a : ℝ) :
    (2*n+1)*a + 2*a+a = (2*n+4)*a := by ring

theorem hiddenPair : (1:ℝ)/2-1/6=1/3 ∧ (1:ℝ)/2+3*(1/6)=1 := by norm_num

theorem fluxRatio : (4:ℝ)^3/(3:ℝ)^3=64/27 := by norm_num

theorem affinityGap (x y : ℝ) : (x+y)^2-4*x*y=(x-y)^2 := by ring

theorem determinant (p q s t : ℝ) :
    (p*s+q*t)*(p*s^3+q*t^3)-(p*s^2+q*t^2)^2 = p*q*s*t*(s-t)^2 := by ring

theorem polynomialZero : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem tiltedVariance (p q x y : ℝ) (h : p+q=1) :
    p*x^2+q*y^2-(p*x+q*y)^2=p*q*(x-y)^2 := by
  linear_combination -(p*x^2+q*y^2)*h

end Slab180

#print axioms Slab180.brierGain
#print axioms Slab180.brierOptimal
#print axioms Slab180.brierSum
#print axioms Slab180.collisionVote
#print axioms Slab180.diagonalDecompose
#print axioms Slab180.powerSplit
#print axioms Slab180.stabilityLedger
#print axioms Slab180.repeatedMoments
#print axioms Slab180.projectionSquare
#print axioms Slab180.regressionUpper
#print axioms Slab180.regressionEquality
#print axioms Slab180.filterPower
#print axioms Slab180.filterError
#print axioms Slab180.filterBound
#print axioms Slab180.twoSamples
#print axioms Slab180.twinVariance
#print axioms Slab180.twinSquares
#print axioms Slab180.guessSplit
#print axioms Slab180.twoErrors
#print axioms Slab180.tensorExample
#print axioms Slab180.dualThreshold
#print axioms Slab180.rowEnergy
#print axioms Slab180.squareIdentity
#print axioms Slab180.largeNeighbour
#print axioms Slab180.smallTail
#print axioms Slab180.sameCluster
#print axioms Slab180.weightedBad
#print axioms Slab180.classResidual
#print axioms Slab180.roundingTrace
#print axioms Slab180.compressedTrace
#print axioms Slab180.classProjection
#print axioms Slab180.blockBoundary
#print axioms Slab180.blockDifference
#print axioms Slab180.varianceDrop
#print axioms Slab180.shellOneStep
#print axioms Slab180.shellProjection
#print axioms Slab180.telescope
#print axioms Slab180.sumLoss
#print axioms Slab180.sumCopies
#print axioms Slab180.chamberLedger
#print axioms Slab180.positiveMargin
#print axioms Slab180.powerFromOuter
#print axioms Slab180.reverseBound
#print axioms Slab180.recursiveCost
#print axioms Slab180.classVital
#print axioms Slab180.roundingCost
#print axioms Slab180.maximumMass
#print axioms Slab180.reverseMartingaleCost
#print axioms Slab180.majorityMistake
#print axioms Slab180.balancedMass
#print axioms Slab180.colourCost
#print axioms Slab180.chainIdentity
#print axioms Slab180.nestingLeakage
#print axioms Slab180.splitProjector
#print axioms Slab180.orthogonalSteps
#print axioms Slab180.telescopingSteps
#print axioms Slab180.subspaceCompression
#print axioms Slab180.maximalSquare
#print axioms Slab180.commonVector
#print axioms Slab180.signBound
#print axioms Slab180.signEnergy
#print axioms Slab180.thresholdCross
#print axioms Slab180.thresholdPositive
#print axioms Slab180.thresholdNegative
#print axioms Slab180.thresholdVote
#print axioms Slab180.thresholdBalance
#print axioms Slab180.jointBit
#print axioms Slab180.classifierLoss
#print axioms Slab180.lengths
#print axioms Slab180.relativeCentres
#print axioms Slab180.doubleGate
#print axioms Slab180.annularCancel
#print axioms Slab180.intersectionKernel
#print axioms Slab180.posteriorLift
#print axioms Slab180.twoErrorsGate
#print axioms Slab180.posteriorRecursion
#print axioms Slab180.fixedHalfSlab
#print axioms Slab180.cutoffCounterexample
#print axioms Slab180.radiiCheck
#print axioms Slab180.tableError
#print axioms Slab180.binArrows
#print axioms Slab180.hiddenPair
#print axioms Slab180.fluxRatio
#print axioms Slab180.affinityGap
#print axioms Slab180.determinant
#print axioms Slab180.polynomialZero
#print axioms Slab180.tiltedVariance
