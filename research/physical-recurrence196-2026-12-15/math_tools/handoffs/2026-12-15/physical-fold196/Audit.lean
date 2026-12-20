import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- NFD. Finite inequalities and identities only. -/
noncomputable section
namespace Fold196
open Finset

section
variable {ι κ : Type*}

-- Prior, label cost, and the conditional endpoint test.
theorem changeEnds (a b c s : ℝ) (h : -s ≤ a-b) (hc : c ≤ b) :
    c-s ≤ a := by linarith

theorem posteriorCharge (l r t u : ℝ) (h : t ≤ l) (hr : l-r ≤ u) :
    t-u ≤ r := by linarith

theorem lowLabelMass (S : Finset ι) (p : ι → ℝ) (t : ℝ)
    (h : ∀ i ∈ S, p i ≤ t) : ∑ i ∈ S, p i ≤ S.card*t := by
  simpa using (sum_le_sum h : ∑ i ∈ S, p i ≤ ∑ _i ∈ S, t)

theorem thresholdBudget (x y z t : ℝ) (hx : x ≤ t/2) (hy : y ≤ t/3)
    (hz : z ≤ t/6) : x+y+z ≤ t := by linarith

theorem conditionalMix (S : Finset ι) (m k : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ S, a*m i ≤ k i) (hn : ∑ i ∈ S, k i ≤ 1) :
    a * (∑ i ∈ S, m i) ≤ 1 := by
  rw [mul_sum]
  exact (sum_le_sum h).trans hn

theorem smallSection (N x : ℝ) (h : N*x ≤ 1) (hN : 0 < N) :
    x ≤ 1/N := by
  rw [le_div_iff₀ hN, mul_comm]
  exact h

theorem disintegrate (z m k u : ℝ) (hz : 0 < z) (hm : 0 < m)
    (hk : 0 < k) : (z/m)*(u/z)/(k/m)=u/k := by field_simp

theorem swapTwice (l r a b : ℝ) : (l*b)*(r*a)=(l*a)*(r*b) := by ring

theorem labelCS (S : Finset ι) (v w : ι → ℝ) :
    (∑ i ∈ S, v i*w i)^2 ≤ (∑ i ∈ S, (v i)^2)*(∑ i ∈ S, (w i)^2) :=
  sum_mul_sq_le_sq_mul_sq S v w

theorem labelNorm (S : Finset ι) (p : ι → ℝ) (f : ι → ι → ℝ)
    (h : ∀ i ∈ S, ∀ j ∈ S, (f i j)^2 ≤ p i*p j) (hp : ∑ i ∈ S, p i = 1) :
    ∑ i ∈ S, ∑ j ∈ S, (f i j)^2 ≤ 1 := by
  calc
    _ ≤ ∑ i ∈ S, ∑ j ∈ S, p i*p j :=
      sum_le_sum fun i hi => sum_le_sum fun j hj => h i hi j hj
    _ = 1 := by simp_rw [← mul_sum, hp, mul_one, hp]

theorem affinitySquare (S : Finset ι) (r : ι → ℝ) :
    (∑ i ∈ S, r i)^2 = ∑ i ∈ S, ∑ j ∈ S, r i*r j := by
  simp_rw [sq, ← mul_sum, ← sum_mul]

theorem jointExpansion (S : Finset ι) (p f : ι → ℝ) :
    (∑ i ∈ S, p i*f i)^2 =
    ∑ i ∈ S, ∑ j ∈ S, p i*p j*(f i*f j) := by
  rw [affinitySquare]
  exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring

-- NFD16 and NFD17. Row estimate, Schur bound and capped Ky Fan inequality.
theorem restrictedCS (S : Finset ι) (v w : ι → ℝ)
    (h : ∑ i ∈ S, (v i)^2 ≤ 1) :
    (∑ i ∈ S, v i*w i)^2 ≤ ∑ i ∈ S, (w i)^2 := by
  have h' : 0 ≤ ∑ i ∈ S, (w i)^2 := sum_nonneg (fun _ _ => sq_nonneg _)
  exact (labelCS S v w).trans (by simpa using mul_le_mul_of_nonneg_right h h')

theorem integrateSection (S : Finset ι) (T : Finset κ)
    (p z : ι → ℝ) (k : ι → κ → ℝ) (hp : ∀ i ∈ S, 0 ≤ p i)
    (h : ∀ i ∈ S, z i ≤ ∑ j ∈ T, k i j) :
    ∑ i ∈ S, p i*z i ≤ ∑ j ∈ T, ∑ i ∈ S, p i*k i j := by
  rw [sum_comm (s := T)]
  exact sum_le_sum fun i hi => by
    rw [← mul_sum]
    exact mul_le_mul_of_nonneg_left (h i hi) (hp i hi)

theorem fiberRare (S : Finset ι) (p k : ι → ℝ) (N : ℝ)
    (hN : 0 < N) (hk : ∀ i ∈ S, N*p i ≤ k i) (h : ∑ i ∈ S, k i ≤ 1) :
    ∑ i ∈ S, p i ≤ 1/N :=
  smallSection N _ (conditionalMix S p k N hk h) hN

theorem schurPoint (x y k : ℝ) (hk : 0 ≤ k) :
    k*x*y ≤ (k*x^2 + k*y^2)/2 := by
  nlinarith [mul_nonneg hk (sq_nonneg (x-y))]

theorem schurForm (S : Finset ι) (k : ι → ι → ℝ) (z p : ι → ℝ)
    (cap : ℝ) (hk : ∀ i ∈ S, ∀ j ∈ S, 0 ≤ k i j)
    (hs : ∀ i ∈ S, ∀ j ∈ S, k i j = k j i)
    (hr : ∀ i ∈ S, ∑ j ∈ S, k i j ≤ cap*p i) :
    ∑ i ∈ S, ∑ j ∈ S, k i j*z i*z j ≤ cap * ∑ i ∈ S, p i*(z i)^2 := by
  have h₁ : (∑ i ∈ S, ∑ j ∈ S, k i j*(z i)^2) ≤ cap * ∑ i ∈ S, p i*(z i)^2 := by
    rw [mul_sum]
    refine sum_le_sum ?_
    intro i hi
    rw [← sum_mul, ← mul_assoc]
    exact mul_le_mul_of_nonneg_right (hr i hi) (sq_nonneg _)
  have h₂ : (∑ i ∈ S, ∑ j ∈ S, k i j*(z j)^2) ≤ cap * ∑ i ∈ S, p i*(z i)^2 := by
    rw [sum_comm]
    apply le_trans _ h₁
    exact sum_le_sum fun i hi => sum_le_sum fun j hj => by rw [hs j hj i hi]
  have h₃ : ∑ i ∈ S, ∑ j ∈ S, k i j*z i*z j ≤
       ∑ i ∈ S, ∑ j ∈ S, (k i j*(z i)^2+k i j*(z j)^2)/2 :=
    sum_le_sum fun i hi => sum_le_sum fun j hj => schurPoint _ _ _ (hk i hi j hj)
  simp_rw [← sum_div, sum_add_distrib] at h₃
  linarith

theorem pairTrim (x : ℝ) : 1-(1-x)^2 ≤ 2*x := by nlinarith [sq_nonneg x]

theorem keepTwo (a b p : ℝ) (h : 0 ≤ a) (ha : a ≤ p) (hb : b ≤ p)
    (hp : 0 ≤ p) : a*b ≤ p^2 := by
  rw [sq]
  exact (mul_le_mul_of_nonneg_left hb h).trans (mul_le_mul_of_nonneg_right ha hp)

theorem capHead (S : Finset ι) (v t : ι → ℝ) (a b : ℝ)
    (hv : ∀ i ∈ S, a ≤ v i) (ht : ∀ i ∈ S, t i ≤ b) :
    ∑ i ∈ S, v i*t i ≤ b*(∑ i ∈ S, v i) - a*(S.card*b-∑ i ∈ S, t i) := by
  have h : ∑ i ∈ S, v i*t i ≤ ∑ i ∈ S, (b*v i-a*(b-t i)) := by
    refine sum_le_sum ?_
    intro i hi
    nlinarith [mul_nonneg (sub_nonneg.mpr (hv i hi)) (sub_nonneg.mpr (ht i hi))]
  simp_rw [sum_sub_distrib, ← mul_sum, sum_sub_distrib, sum_const, nsmul_eq_mul] at h
  exact h

theorem capTail (S : Finset ι) (v t : ι → ℝ) (a : ℝ)
    (hv : ∀ i ∈ S, v i ≤ a) (ht : ∀ i ∈ S, 0 ≤ t i) :
    ∑ i ∈ S, v i*t i ≤ a*(∑ i ∈ S, t i) := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hv i hi) (ht i hi)

theorem cappedKyFan (S T : Finset ι) (v t : ι → ℝ) (a b : ℝ)
    (ha : 0 ≤ a) (hb : S.card*b = 1)
    (hv : ∀ i ∈ S, a ≤ v i) (ht : ∀ i ∈ S, t i ≤ b)
    (hw : ∀ i ∈ T, v i ≤ a) (hu : ∀ i ∈ T, 0 ≤ t i)
    (hm : (∑ i ∈ S, t i) + ∑ i ∈ T, t i ≤ 1) :
    (∑ i ∈ S, v i*t i)+(∑ i ∈ T, v i*t i) ≤ b* ∑ i ∈ S, v i := by
  have hh := capHead S v t a b hv ht
  rw [hb] at hh
  have hh' := capTail T v t a hw hu
  linarith [mul_le_mul_of_nonneg_left hm ha]

-- Losses of truncated Gram matrices.
theorem normComplement (k q : ℝ) : 1-k+(k-q)=1-q := by ring

theorem squaredTriangle (x y : ℝ) : (x+y)^2 ≤ 2*x^2+2*y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem weightedSquare (x y : ℝ) : 2*x*y ≤ x^2+y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem removeCross (a b : ℝ) : 2*a*b ≤ 2*a^2+b^2/2 := by
  nlinarith [sq_nonneg (2*a-b)]

theorem trimLoss (t t₀ x y z q e : ℝ) (ht : t ≤ 1) (ht₀ : t-t₀ ≤ 2*e)
    (hx : x^2 ≤ 2*e) (hy : z^2 ≤ (y+x)^2) (hq : q=t₀-z^2) :
    1-q ≤ 2*(1-t+y^2)+6*e := by linarith [squaredTriangle y x]

theorem normLoss (k q g : ℝ) (h : q ≤ g) (h' : 1-q ≤ k) :
    1-g ≤ k := by linarith

theorem twoCosts (S : Finset ι) (p q x y : ι → ℝ)
    (hp : ∀ i ∈ S, 0 ≤ p i) (hq : ∀ i ∈ S, 1-q i ≤ 2*x i+6*y i) :
    ∑ i ∈ S, p i*(1-q i) ≤ 2*(∑ i ∈ S, p i*x i)+6*(∑ i ∈ S, p i*y i) := by
  simp_rw [mul_sum, ← sum_add_distrib]
  exact sum_le_sum fun i hi => by linarith [mul_le_mul_of_nonneg_left (hq i hi) (hp i hi)]

-- Replica normalizations and the single-arm square difference.
theorem fullWall (a b : ℝ) : 2*a*b ≤ 3*a^2+(a-b)^2 := by
  nlinarith [sq_nonneg (2*a-b)]

theorem cancelWall (p q z x : ℝ) (hz : 0 < z) : z^2*((p*x/z)*(q*x/z)) = p*q*x^2 := by
  field_simp

theorem wallWeight (S : Finset ι) (a F : ι → ℝ)
    (hF : ∀ i ∈ S, 0 ≤ F i) (ht : ∀ i ∈ S, F i ≤ 1) :
    (∑ i ∈ S, a i*F i)^2 ≤ (∑ i ∈ S, (a i)^2)*(∑ i ∈ S, F i) := by
  apply (labelCS S a F).trans
  exact mul_le_mul_of_nonneg_left (sum_le_sum fun i hi =>
    by nlinarith [mul_nonneg (hF i hi) (sub_nonneg.mpr (ht i hi))])
    (sum_nonneg fun _ _ => sq_nonneg _)

theorem oddDifference (x y : ℝ) :
    (x-y)*(x+y) = x^2-y^2 := by ring

theorem oneArmLoss (x y : ℝ) :
    (x^2+y^2)/2-x*y = (x-y)^2/2 := by ring

theorem oneArmSum (x y : ℝ) :
    (x^2+y^2)/2+x*y = (x+y)^2/2 := by ring

theorem integralLoss (S : Finset ι) (x y : ι → ℝ) :
    (∑ i ∈ S, ((x i)^2+(y i)^2))/2 - (∑ i ∈ S, x i*y i)
    = (∑ i ∈ S, (x i-y i)^2)/2 := by
  simp_rw [sum_div, ← sum_sub_distrib]
  exact sum_congr rfl fun _ _ => oneArmLoss _ _

theorem integralOdd (S : Finset ι) (x y : ι → ℝ) :
    ((∑ i ∈ S, ((x i)^2-(y i)^2))/2)^2 ≤
    ((∑ i ∈ S, (x i-y i)^2)/2)*((∑ i ∈ S, (x i+y i)^2)/2) := by
  have h := labelCS S (fun i => x i-y i) (fun i => x i+y i)
  simp_rw [oddDifference] at h
  linarith

theorem armDominate (S H : ℝ) (h : 0 ≤ H) (h' : H ≤ S) :
    (S-H)^2 ≤ (S-H)*S ∧ (S-H)*(S+H) ≤ 2*((S-H)*S) := by
  constructor
  · nlinarith [mul_nonneg h (sub_nonneg.mpr h')]
  · nlinarith [sq_nonneg (S-H)]

theorem evenHalf (p q : ℝ) : (p+q)^2/4+(p-q)^2/4=(p^2+q^2)/2 := by ring

theorem leftEven (l p q : ℝ) :
    l*((p+q)/2)+l*((q+p)/2)=l*p+l*q := by ring

theorem oddBudget (S : Finset ι) (a b : ι → ℝ)
    (h : ∀ i ∈ S, (a i)^2 ≤ 2*b i) :
    ∑ i ∈ S, (a i)^2 ≤ 2*∑ i ∈ S, b i := by
  rw [mul_sum]
  exact sum_le_sum h

theorem twoArms (p q x y : ℝ) :
    (p+q)*(x+y)-q*y=p*(x+y)+q*x := by ring

theorem traceBounds (a b c d : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    a*(c+d) ≤ (a+b)*(c+d)-b*d ∧
    (a+b)*(c+d)-b*d ≤ a*(c+d)+(a+b)*c := by
  constructor
  · nlinarith [mul_nonneg hb hc]
  · nlinarith [mul_nonneg ha hc]

theorem crossArm (x y u v : ℝ) : (x*u)*(y*v)=(x*y)*(u*v) := by ring

theorem twoArmUpper (a b e u d : ℝ) (ha : a ≤ 2*b+2*e+e^2)
    (hu : u ≤ b+e) (hd : d ≤ a+2*u) : d ≤ 4*b+4*e+e^2 := by linarith

theorem localTrace (b d u e : ℝ) (hd : u ≤ d) (h : b-u ≤ e) : b-e ≤ d := by linarith

theorem nonnegativeReplacement (l h q : ℝ) (hh : 0 ≤ h) (hq : 0 ≤ q) :
    l*q ≤ (l+h)*q := by nlinarith [mul_nonneg hh hq]

theorem armPairError (S : Finset ι) (w x y : ι → ℝ) (b e : ℝ)
    (hw : ∑ i ∈ S, (w i)^2 ≤ b) (he : ∑ i ∈ S, (x i-y i)^2 ≤ e) :
    ((∑ i ∈ S, w i*x i)-(∑ i ∈ S, w i*y i))^2 ≤ b*e := by
  rw [← sum_sub_distrib]
  simp_rw [← mul_sub]
  have hb : 0 ≤ b := (sum_nonneg fun _ _ => sq_nonneg _).trans hw
  exact (labelCS S w (fun i => x i-y i)).trans
    (mul_le_mul hw he (sum_nonneg fun _ _ => sq_nonneg _) hb)

-- Physical columns, control of clipping, and a self-absorbing error.
theorem subtractGram (r m b c : ℝ) :
    2*(m-c)=(m+b-2*c+r)+m-r-b := by ring

theorem countLeakage (r m s g b e : ℝ) (h : 2*s=g+m-r-b)
    (h1 : g ≤ e) (h2 : m-r ≤ e) (h3 : 0 ≤ b) : s ≤ e := by linarith

theorem clipOne (j u : ℝ) (h : j ≤ 1+u) : j-min 2 j ≤ u^2 := by
  rcases le_total 2 j with h'|h'
  · rw [min_eq_left h']
    nlinarith [sq_nonneg (u-1/2)]
  · rw [min_eq_right h']
    nlinarith [sq_nonneg u]

theorem clipAll (S : Finset ι) (j u : ι → ℝ) (hj : ∀ i ∈ S, j i ≤ 1+u i) :
    (∑ i ∈ S, j i)-(∑ i ∈ S, min 2 (j i)) ≤ ∑ i ∈ S, (u i)^2 := by
  rw [← sum_sub_distrib]
  exact sum_le_sum fun i hi => clipOne _ _ (hj i hi)

theorem clippedSize (S : Finset ι) (j : ι → ℝ) :
    ∑ i ∈ S, min 2 (j i) ≤ 2*(S.card:ℝ) := by
  rw [mul_comm]
  exact lowLabelMass S _ _ fun i _ => min_le_left _ _

theorem crossAbsorb (b x e : ℝ) (h : x^2 ≤ b*e) (hb : 0 ≤ b) (he : 0 ≤ e) :
    2*x ≤ b+e := by
  nlinarith [sq_nonneg (b-e), sq_nonneg (b+e-2*x)]

theorem absorbPositive (b j x e : ℝ) (hb : 0 ≤ b) (he : 0 ≤ e)
    (hx : x^2 ≤ b*e) (h : b-j ≤ x+e) : b ≤ 2*j+3*e := by
  linarith [crossAbsorb b x e hx hb he]

theorem absorbOther (b j x e : ℝ) (hb : 0 ≤ b) (he : 0 ≤ e)
    (hx : x^2 ≤ b*e) (h : j-b ≤ x+e) : j ≤ 2*b+2*e := by
  linarith [crossAbsorb b x e hx hb he]

theorem gapOrCost (g x e c : ℝ) (h : 1-g ≤ 2*x+6*e) (hc : c ≤ 1-g) :
    (c-6*e)/2 ≤ x := by linarith

theorem tailCharge (g x e d : ℝ) (h : 1-g ≤ x+6*(e+d)) (he : 0 ≤ e) :
    1-e ≤ 1-max (1-g-x-6*d) 0/6 := by
  have hh : max (1-g-x-6*d) 0 ≤ 6*e := max_le (by linarith) (by linarith)
  linarith

theorem finiteRankTail (r n δ : ℝ) (hn : 0 < n)
    (w : ℝ) (h : w ≤ r+(n-r)*(1-δ)) : (1-r/n)*δ ≤ 1-w/n := by
  field_simp
  linarith

-- The same compressed Gram vectors at every cut.
theorem conditionalJensen (S : Finset ι) (x w : ι → ℝ)
    (hw : ∑ i ∈ S, (w i)^2 = 1) :
    (∑ i ∈ S, w i*(w i*x i))^2 ≤ ∑ i ∈ S, (w i*x i)^2 := by
  have h := labelCS S w (fun i => w i*x i)
  rw [hw, one_mul] at h
  exact h

theorem projectedNorm (S : Finset ι) (p : ι → ℝ) (n : ℝ)
    (h : ∀ i ∈ S, p i ≤ 1/n) : ∑ i ∈ S, p i ≤ S.card/n := by
  simpa [div_eq_mul_inv] using lowLabelMass S p (1/n) h

theorem orthogonalError (a x : ℝ) (ha : 0 ≤ a) (h : a ≤ 1) (he : a ≤ x) :
    a^2 ≤ x := by nlinarith [mul_nonneg ha (sub_nonneg.mpr h)]

theorem signedApprox (q p m x y : ℝ) (h : q ≤ p+m) (hp : p ≤ x) (hm : m ≤ y) :
    q ≤ x+y := by linarith

theorem adaptiveRank (q r e : ℝ) (hq : q ≤ 1) (h : q ≤ r+e) :
    max (1-r-e) 0 ≤ 1-q := max_le (by linarith) (by linarith)

theorem missCount (n b ε : ℝ) (he : 0 < ε) (h : b*ε ≤ n*ε^2) :
    n*(1-ε) ≤ n-b := by
  have hk : b ≤ n*ε := le_of_mul_le_mul_right (by nlinarith) he
  linarith

theorem telescopingPath (g : ℕ → ℝ) (n : ℕ) :
    ∑ j ∈ range n, (g j - g (j+1)) = g 0-g n := by
  induction n with
  | zero => simp
  | succ k ih =>
    rw [sum_range_succ, ih]
    ring

theorem gramLoss (S : Finset ι) (v w : ι → ℝ)
    (hc : ∑ i ∈ S, v i*w i = ∑ i ∈ S, (w i)^2) :
    (∑ i ∈ S, (v i-w i)^2) = (∑ i ∈ S, (v i)^2)-(∑ i ∈ S, (w i)^2) := by
  simp_rw [show ∀ x y : ℝ, (x-y)^2 = x^2-2*(x*y)+y^2 from by intro x y; ring]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, hc]
  ring

theorem stableGram (d g x : ℝ) (hg : 0 < g) (hx : g ≤ x) (hd : 0 ≤ d) :
    d/x ≤ d/g := div_le_div_of_nonneg_left hd hg hx

theorem propagateBudget (S : Finset ι) (a b : ι → ℝ) (k : ℝ)
    (h : ∀ i ∈ S, a i ≤ k*b i) :
    ∑ i ∈ S, a i ≤ k*∑ i ∈ S, b i := by
  rw [mul_sum]
  exact sum_le_sum h

theorem auxiliaryWindow (S : Finset ι) (a z : ι → ℝ)
    (h : ∀ i ∈ S, min 1 (z i) ≤ 4*(1-a i)) :
    ∑ i ∈ S, min 1 (z i) ≤ 4*(S.card-(∑ i ∈ S, a i)) := by
  have h' := propagateBudget S (fun i => min 1 (z i)) (fun i => 1-a i) 4 h
  simpa [sum_sub_distrib] using h'

theorem halfAngle (x : ℝ) (hx : 0 ≤ x) (h : x ≤ 1) : x^2/4 ≤ x/4 := by
  nlinarith [mul_nonneg hx (sub_nonneg.mpr h)]

-- Positive approximate rows and coverage.
theorem normalizeEnvelope (x a y b M : ℝ) (ha : 0 < a) (hb : 0 < b)
    (h : x*b ≤ M*y*a) : x/a ≤ M*(y/b) := by
  rw [← mul_div_assoc, div_le_div_iff₀ ha hb]
  exact h

theorem densitySquared (p x c : ℝ) (hp : 0 < p) (hx : 0 ≤ x)
    (h : x ≤ c) : x^2/p ≤ c*(x/p) := by
  rw [← mul_div_assoc, div_le_div_iff_of_pos_right hp]
  nlinarith [mul_le_mul_of_nonneg_right h hx]

theorem envelopeSum (S : Finset ι) (w x : ι → ℝ) (p c : ℝ)
    (hp : 0 < p) (hx : ∀ i ∈ S, 0 ≤ x i) (hw : ∀ i ∈ S, 0 ≤ w i)
    (hc : ∀ i ∈ S, x i ≤ c) (hm : ∑ i ∈ S, w i*x i=p) :
    (∑ i ∈ S, w i*((x i)^2/p)) ≤ c := by
  calc
    _ ≤ ∑ i ∈ S, w i*(c*(x i/p)) :=
      sum_le_sum fun i hi => mul_le_mul_of_nonneg_left
        (densitySquared _ _ _ hp (hx i hi) (hc i hi)) (hw i hi)
    _ = ∑ i ∈ S, c/p*(w i*x i) := by
      exact sum_congr rfl fun i _ => by ring
    _ = c := by rw [← mul_sum, hm]; field_simp

theorem hitBound (q z e : ℝ) (h : q ≤ 1-z+e) : z ≤ 1-q+e := by linarith

theorem leakSquared (x y m : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h : x ≤ 1) (h' : y ≤ 1) (hd : x-y ≤ m) :
    x^2-y^2 ≤ 2*max m 0 := by
  have h₂ : 0 ≤ max m 0 := le_max_right _ _
  have h₃ : x-y ≤ max m 0 := hd.trans (le_max_left _ _)
  nlinarith [mul_le_mul_of_nonneg_right h₃ (add_nonneg hx hy),
             mul_le_mul_of_nonneg_left (show x+y ≤ 2 by linarith) h₂]

-- NFD49 to NFD53. Lower bound in one common physical subspace.
theorem timeCost (x : ℝ) : x-2*x^2+x^3=x*(1-x)^2 := by ring

theorem tinyBand (W y : ℝ) (hW : 0 < W) (h : 1/W ≤ y^2) :
    1 ≤ W*y^2 := by
  rw [div_le_iff₀ hW] at h
  linarith

theorem excludedCount (S : Finset ι) (u : ι → ℝ) (W e : ℝ)
    (h : ∀ i ∈ S, 1 ≤ W*(u i)^2)
    (he : ∑ i ∈ S, (u i)^2 ≤ e) (hW : 0 ≤ W) :
    (S.card:ℝ) ≤ W*e := by
  have h' := sum_le_sum h
  rw [← mul_sum] at h'
  simpa using h'.trans (mul_le_mul_of_nonneg_left he hW)

theorem symmetrize (a b : ℝ) : ((a+b)/2)^2 ≤ (a^2+b^2)/2 := by
  nlinarith [sq_nonneg (a-b)]

theorem cutoffTrace (b d e : ℝ) (hb : 0 < b) (he : 4*e ≤ b)
    (h : (d-b)^2 ≤ b*e) : b/2 ≤ d := by
  nlinarith [mul_le_mul_of_nonneg_left he hb.le]

theorem remainingTrace (b n t d : ℝ) (hn : 0 < n) (h : b/2 ≤ d)
    (hh : d-t ≤ n*(b/(4*n))) : b/4 ≤ t := by
  have h₁ : n*(b/(4*n)) = b/4 := by field_simp
  rw [h₁] at hh
  linarith

theorem commonDimension (b k t : ℝ) (hb : 0 < b)
    (ht : b/4 ≤ t) (h : t^2 ≤ k*b) : b/16 ≤ k := by
  apply le_of_mul_le_mul_right _ hb
  nlinarith [sq_nonneg (t-b/4)]

theorem spectralCount (S : Finset ι) (z : ι → ℝ) (b : ℝ) (hb : 0 < b)
    (hs : ∑ i ∈ S, (z i)^2 ≤ b) (ht : b/4 ≤ ∑ i ∈ S, z i) :
    b/16 ≤ S.card := by
  apply commonDimension b _ _ hb ht
  have h := labelCS S (fun _ => 1) z
  simpa using h.trans (mul_le_mul_of_nonneg_left hs (sum_nonneg fun _ _ => sq_nonneg _))

theorem pulseScale (W c₁ b X n : ℝ) (hn : 0 < n) (hX : 0 < X)
    (hc : 0 ≤ c₁) (he : n ≤ 2*X) (hb : c₁*W^2 ≤ b) :
    c₁*W^2/(8*X) ≤ b/(4*n) := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_left he (mul_nonneg hc (sq_nonneg W)),
             mul_le_mul_of_nonneg_right hb hX.le]

-- Flat examples and old interfaces.
theorem projectionTrace (q c z : ℝ) (hq : 0 < q) (hc : 0 < c) (hz : 0 < z) :
    (q/c)/(q/z)=z/c := by field_simp

theorem fullCenter (q c : ℝ) (hq : 0 < q) (hc : 0 < c) :
    q/c/q=1/c := by field_simp



theorem noncommutingWitness : (1:ℝ)*5 ≠ 2*3 := by norm_num

theorem rootWitness : (1:ℝ)*3+3*1 < 10 := by norm_num

theorem normalizedAgreement (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    ((x+y)/2)*(1-((x-y)/(x+y))^2) = 2*x*y/(x+y) := by
  have h : 0 < x+y := by linarith
  field_simp
  ring

theorem oldMarkov (u v w : ℝ) : u-v=(u-w)+(w-v) := by ring

theorem crossPressure (x x' y y' z z' w w' : ℝ) :
    (x*y)*(x'*y')*(z*w')*(z'*w) = (x*w')*(x'*w)*(z*y)*(z'*y') := by ring

theorem basisDeterminant (h b : ℝ) : (2*h)*(b) = h*(2*b) := by ring

theorem threeNode (p q u v : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2=p*q*u*v*(u-v)^2 := by ring

theorem twoTimes (a b v w : ℝ) :
    (a+b)*(a*v^2+b*w^2)-(a*v+b*w)^2=a*b*(v-w)^2 := by ring

theorem formalBeta : (2:ℝ)-40/20=0 := by norm_num

theorem threeFlux : ((1:ℝ)/3)^3 / (((1:ℝ)/2)^3)^2=64/27 := by norm_num

end

section
variable {ι κ : Type*}

-- Fubini on finite positive tables. These identities keep both endpoint arguments.
theorem squareWallExpansion (S : Finset ι) (T : Finset κ)
    (p : ι → ℝ) (k : ι → κ → ℝ) :
    (∑ j ∈ T, (∑ i ∈ S, p i*k i j)^2) =
       ∑ i ∈ S, ∑ l ∈ S, p i*p l*(∑ j ∈ T, k i j*k l j) := by
  simp_rw [jointExpansion, mul_sum]
  rw [sum_comm]
  exact sum_congr rfl fun _ _ => sum_comm

theorem composeEndpoints (S : Finset ι) (T : Finset κ)
    (h k : ι → κ → ℝ) (g : κ → κ → ℝ) :
    (∑ a ∈ T, ∑ b ∈ T, (∑ c ∈ S, h c a*k c b)*g b a) =
    ∑ c ∈ S, ∑ a ∈ T, h c a* (∑ b ∈ T, k c b*g b a) := by
  simp_rw [sum_mul, mul_sum, mul_assoc]
  rw [sum_comm (s := S)]
  exact sum_congr rfl fun _ _ => sum_comm

theorem transposeOuter (T : Finset κ) (a b : κ → ℝ) (g : κ → κ → ℝ)
    (h : ∀ x y, g x y=g y x) :
    (∑ i ∈ T, ∑ j ∈ T, a i*b j*g j i) =
      ∑ i ∈ T, ∑ j ∈ T, b i*a j*g j i := by
  rw [sum_comm]
  refine sum_congr rfl ?_
  intro i _
  refine sum_congr rfl ?_
  intro j _
  rw [mul_comm (a j), h i j]

theorem subtractBoth (T : Finset κ) (s h : κ → ℝ) (g : κ → κ → ℝ) :
    (∑ i ∈ T, ∑ j ∈ T, s i*s j*g j i) -
      (∑ i ∈ T, ∑ j ∈ T, h i*h j*g j i) =
    (∑ i ∈ T, ∑ j ∈ T, (s i-h i)*s j*g j i) +
      (∑ i ∈ T, ∑ j ∈ T, h i*(s j-h j)*g j i) := by
  simp_rw [← sum_sub_distrib, ← sum_add_distrib]
  exact sum_congr rfl fun _ _ => sum_congr rfl fun _ _ => by ring

theorem foldedTraceUpper (T : Finset κ) (s h : κ → ℝ) (g : κ → κ → ℝ)
    (hg : ∀ x y, g x y=g y x) (hg' : ∀ x y, 0 ≤ g x y)
    (hs : ∀ x, h x ≤ s x) :
    (∑ i ∈ T, ∑ j ∈ T, s i*s j*g j i) -
      (∑ i ∈ T, ∑ j ∈ T, h i*h j*g j i) ≤
    2*(∑ i ∈ T, ∑ j ∈ T, (s i-h i)*s j*g j i) := by
  rw [subtractBoth]
  have hx : (∑ i ∈ T, ∑ j ∈ T, h i*(s j-h j)*g j i) =
      ∑ i ∈ T, ∑ j ∈ T, (s i-h i)*h j*g j i :=
     transposeOuter T h (fun j => s j-h j) g hg
  rw [hx, two_mul]
  refine add_le_add le_rfl ?_
  refine sum_le_sum ?_
  intro i _
  refine sum_le_sum ?_
  intro j _
  exact mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_left (hs j) (sub_nonneg.mpr (hs i))) (hg' j i)

theorem foldedTraceLower (T : Finset κ) (s h : κ → ℝ) (g : κ → κ → ℝ)
    (hg : ∀ x y, 0 ≤ g x y) (hs : ∀ x, h x ≤ s x) (hh : ∀ x, 0 ≤ h x) :
    (∑ i ∈ T, ∑ j ∈ T, (s i-h i)*s j*g j i) ≤
    (∑ i ∈ T, ∑ j ∈ T, s i*s j*g j i) -
      (∑ i ∈ T, ∑ j ∈ T, h i*h j*g j i) := by
  rw [subtractBoth]
  exact le_add_of_nonneg_right (sum_nonneg fun i _ => sum_nonneg fun j _ =>
     mul_nonneg (mul_nonneg (hh i) (sub_nonneg.mpr (hs j))) (hg j i))

theorem rowLimitWeighted (S : Finset ι) (m F : ι → ℝ)
    (h : ∀ i ∈ S, 0 ≤ m i) (h' : ∀ i ∈ S, F i ≤ 1) :
    ∑ i ∈ S, m i*F i ≤ ∑ i ∈ S, m i := by
  exact sum_le_sum fun i hi => by simpa using mul_le_mul_of_nonneg_left (h' i hi) (h i hi)

theorem cosetAverage (S : Finset ι) (x : ι → ℝ) (q b : ℝ)
    (h : ∀ i ∈ S, x i = q/b) :
    (∑ i ∈ S, x i) = S.card*(q/b) := by
  rw [sum_congr (s₂ := S) (g := fun _ => q/b) rfl h]
  simp

theorem gradeSharp (q c z γ : ℝ) (hq : 0 < q) (hc : 0 < c) (hz : 0 < z)
    (hh : γ*(q/z)=q/c) : γ=z/c := by
  rw [← projectionTrace q c z hq hc hz, ← hh]
  field_simp

end

section
variable {ι : Type*}

-- NFD58--60. Inserting the prior in the complementary long arc.
theorem insertedWeight (a p Z : ℝ) (hp : 0 < p) (hZ : 0 < Z) :
    (a/(Z*p))^2*Z*p=a^2/(Z*p) := by field_simp

theorem longArcDifference (k x y : ℝ) :
    (k*x)^2-k^2*x*y=(k*x)*(k*(x-y)) := by ring

theorem longArcSquare (S : Finset ι) (k x y : ι → ℝ) :
    ((∑ i ∈ S, (k i*x i)^2)-(∑ i ∈ S, (k i)^2*x i*y i))^2 ≤
      (∑ i ∈ S, (k i*x i)^2)*(∑ i ∈ S, (k i*(x i-y i))^2) := by
  rw [← sum_sub_distrib]
  simp_rw [longArcDifference]
  exact labelCS S (fun i => k i*x i) (fun i => k i*(x i-y i))

theorem longArcBound (b c d : ℝ) (h : b^2 ≤ c+d*b) :
    b^2 ≤ 2*c+d^2 := by nlinarith [sq_nonneg (b-d)]

theorem weightedWallSquare (S : Finset ι) (a w f : ι → ℝ)
    (hf : ∀ i ∈ S, 0 ≤ f i) (hg : ∀ i ∈ S, f i ≤ 1) :
    (∑ i ∈ S, a i*(w i*f i))^2 ≤
      (∑ i ∈ S, (a i)^2)*(∑ i ∈ S, (w i)^2*f i) := by
  apply (labelCS S a (fun i => w i*f i)).trans
  apply mul_le_mul_of_nonneg_left _ (sum_nonneg fun _ _ => sq_nonneg _)
  apply sum_le_sum
  intro i hi
  rw [mul_pow]
  exact mul_le_mul_of_nonneg_left
    (by nlinarith [mul_nonneg (hf i hi) (sub_nonneg.mpr (hg i hi))]) (sq_nonneg _)

-- NFD62--66. Both cut pairs survive until after taking the modulus.
theorem twoReplacements (a b x y u v : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (a*x*y*b)*(u/x)*(v/y)=a*u*v*b := by field_simp

theorem productAcceptance (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    min 1 x * min 1 y ≤ min 1 (x*y) := by
  have hu : 0 ≤ min 1 y := le_min zero_le_one hy
  refine le_min ?_ ?_
  · simpa using mul_le_mul (min_le_left (1:ℝ) x) (min_le_left (1:ℝ) y) hu zero_le_one
  · exact mul_le_mul (min_le_right _ _) (min_le_right _ _) hu hx

theorem overlapPoint (p q x : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q) (hx : 0 ≤ x) :
    min p (x*q) ≤ Real.sqrt (p*x)*Real.sqrt q := by
  have h₁ := le_min hp (mul_nonneg hx hq)
  have h₂ : 0 ≤ Real.sqrt (p*x)*Real.sqrt q := by positivity
  apply (sq_le_sq₀ h₁ h₂).mp
  rw [mul_pow, Real.sq_sqrt (mul_nonneg hp hx), Real.sq_sqrt hq, sq, mul_assoc]
  exact mul_le_mul (min_le_left _ _) (min_le_right _ _) h₁ hp

theorem reverseOverlap (S : Finset ι) (p q x : ι → ℝ) (b : ℝ)
    (hp : ∀ i ∈ S, 0 ≤ p i) (hq : ∀ i ∈ S, 0 ≤ q i)
    (hx : ∀ i ∈ S, 0 ≤ x i) (h : ∑ i ∈ S, p i*x i ≤ b) :
    (∑ i ∈ S, min (p i) (x i*q i))^2 ≤ b*∑ i ∈ S, q i := by
  have h₁ : 0 ≤ ∑ i ∈ S, min (p i) (x i*q i) :=
    sum_nonneg fun i hi => le_min (hp i hi) (mul_nonneg (hx i hi) (hq i hi))
  have h₂ := sum_le_sum fun i hi => overlapPoint _ _ _ (hp i hi) (hq i hi) (hx i hi)
  apply le_trans (pow_le_pow_left₀ h₁ h₂ 2)
  apply (labelCS S (fun i => Real.sqrt (p i*x i)) (fun i => Real.sqrt (q i))).trans
  have h₃ : (∑ i ∈ S, (Real.sqrt (p i*x i))^2) = ∑ i ∈ S, p i*x i :=
    sum_congr rfl fun i hi => Real.sq_sqrt (mul_nonneg (hp i hi) (hx i hi))
  have h₄ : (∑ i ∈ S, (Real.sqrt (q i))^2) = ∑ i ∈ S, q i :=
    sum_congr rfl fun i hi => Real.sq_sqrt (hq i hi)
  rw [h₃, h₄]
  exact mul_le_mul_of_nonneg_right h (sum_nonneg hq)

theorem translatedTest (x y : ℝ) (hx : 0 ≤ x) (ht : x ≤ 1) :
    x^2 ≤ y*x+|x-y| := by
  nlinarith [mul_le_mul_of_nonneg_right (le_abs_self (x-y)) hx,
    mul_le_mul_of_nonneg_left ht (abs_nonneg (x-y))]

theorem translatedMean (S : Finset ι) (x y w : ι → ℝ)
    (hw : ∑ i ∈ S, (w i)^2 = 1)
    (hx : ∀ i ∈ S, 0 ≤ x i) (ht : ∀ i ∈ S, x i ≤ 1) :
    (∑ i ∈ S, w i*(w i*x i))^2 ≤
       (∑ i ∈ S, (w i)^2*(y i*x i))+(∑ i ∈ S, (w i)^2*|x i-y i|) := by
  apply (conditionalJensen S x w hw).trans
  rw [← sum_add_distrib]
  refine sum_le_sum ?_
  intro i hi
  rw [mul_pow, ← mul_add]
  exact mul_le_mul_of_nonneg_left (translatedTest _ _ (hx i hi) (ht i hi)) (sq_nonneg _)

-- NFD67--71. Positive insertions bound both the absolute and the clipped error.
theorem armExpansion (x y u v : ℝ) :
    u*v-x*y=(u-x)*y+x*(v-y)+(u-x)*(v-y) := by ring

theorem positiveExpansion (x y u v : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    |u*v-x*y| ≤ |u-x| *y+x*|v-y|+|u-x| *|v-y| := by
  rw [armExpansion]
  refine (abs_add_le _ _).trans (add_le_add (abs_add_le _ _) le_rfl |>.trans ?_)
  rw [abs_mul, abs_mul, abs_mul, abs_of_nonneg hx, abs_of_nonneg hy]

theorem insertedMean (W a b c : ℝ) (hW : 0 < W) (h : W*a-W ≤ b*c) :
    a ≤ 1+b*c/W := by
  rw [← sub_le_iff_le_add', le_div_iff₀ hW]
  linarith

theorem clippedDifference (x u : ℝ) (hx : 0 < x) :
    x*(1-min 1 (u/x)) ≤ |u-x| := by
  rcases le_total 1 (u/x) with h|h
  · rw [min_eq_left h, sub_self, mul_zero]
    exact abs_nonneg _
  · rw [min_eq_right h, mul_sub, mul_one, mul_div_cancel₀ _ hx.ne']
    exact (abs_sub_comm x u).symm ▸ le_abs_self (x-u)

theorem physicalLossSquare (w b m : ℝ) (h : m ≤ 1/2)
    (h' : w^2*(1-m)^2 ≤ b) : w^2/4 ≤ b := by
  have hh : 1/4 ≤ (1-m)^2 := by nlinarith [sq_nonneg (1/2-m)]
  nlinarith [mul_le_mul_of_nonneg_left hh (sq_nonneg w)]

theorem criterionScale (r t c b : ℝ) (hr : r^2 ≤ t^2) (hb : 0 ≤ b)
    (h : b ≤ 1+c*t) : r^2*b ≤ t^2+c*t^3 := by
  calc
    _ ≤ t^2*(1+c*t) := mul_le_mul hr h hb (sq_nonneg _)
    _ = _ := by ring

end

section
variable {ι : Type*}

-- NFD72--78. Tilt only the exterior column; keep the original high-value event.
theorem inverseTilt (a b W : ℝ) (hb : 0 < b) (hW : 0 < W) :
    a*b/W*(1+W*(a/b))=a*b/W+a^2 := by
  field_simp

theorem tiltWeight (a b W : ℝ) (ha : 0 ≤ a) (hb : 0 < b) (hW : 0 < W) :
    (a*b/W)/(1+W*(a/b)) ≤ b^2/W^2 := by
  rw [div_le_iff₀ (by positivity : 0 < 1+W*(a/b))]
  field_simp
  nlinarith [sq_nonneg b]

theorem overrunSquare (x : ℝ) (hx : 0 ≤ x) :
    x^2 ≤ 2+2*(max 0 (x-1))^2 := by
  rcases le_total 0 (x-1) with h|h
  · rw [max_eq_right h]
    nlinarith [sq_nonneg (x-2)]
  · rw [max_eq_left h]
    nlinarith

theorem weightedPair (x y w : ℝ) (hw : 0 ≤ w) :
    w*(x*y) ≤ w*(x^2+y^2)/2 := by
  nlinarith [mul_nonneg hw (sq_nonneg (x-y))]

theorem undoTilt (S : Finset ι) (r w h : ι → ℝ)
    (hw : ∀ i ∈ S, 0 < w i) (hh : ∀ i ∈ S, 0 ≤ h i)
    (ht : ∀ i ∈ S, h i ≤ 1) :
    (∑ i ∈ S, (r i)^2*h i)^2 ≤
      (∑ i ∈ S, (r i/w i)^2)*(∑ i ∈ S, (r i*w i)^2*h i) := by
  have h₁ : (∑ i ∈ S, (r i)^2*h i) =
      ∑ i ∈ S, (r i/w i)*(r i*w i*h i) := by
    refine sum_congr rfl ?_
    intro i hi
    have := hw i hi
    field_simp
  rw [h₁]
  exact weightedWallSquare S (fun i => r i/w i) (fun i => r i*w i) h hh ht

theorem tiltedFourth (x a b c : ℝ) (h : x^2 ≤ a*b)
    (h' : b^2 ≤ c) : x^4 ≤ a^2*c := by
  calc
    _ = (x^2)^2 := by ring
    _ ≤ (a*b)^2 := pow_le_pow_left₀ (sq_nonneg _) h 2
    _ ≤ _ := by rw [mul_pow]; exact mul_le_mul_of_nonneg_left h' (sq_nonneg _)

theorem relativeReadout (m n L : ℝ) (hm : 0 < m) :
    (n/m-1)^2*m*L=L/m*(m-n)^2 := by field_simp; ring

theorem signedModulus (m f : ℝ) (hm : 0 ≤ m) :
    (m-|f|)^2 ≤ (m-f)^2 := by
  rcases le_total 0 f with h|h
  · rw [abs_of_nonneg h]
  · rw [abs_of_nonpos h]
    nlinarith [mul_nonpos_of_nonneg_of_nonpos hm h]

theorem majorantTail (S : Finset ι) (p q x y : ι → ℝ)
    (hp : ∀ i ∈ S, 0 ≤ p i) (hq : ∀ i ∈ S, p i ≤ q i)
    (he : ∀ i ∈ S, (x i)^2 ≤ (y i)^2) :
    ∑ i ∈ S, p i*(x i)^2 ≤ ∑ i ∈ S, q i*(y i)^2 := by
  exact sum_le_sum fun i hi =>
    mul_le_mul (hq i hi) (he i hi) (sq_nonneg _) ((hp i hi).trans (hq i hi))

end

#print axioms changeEnds
#print axioms posteriorCharge
#print axioms lowLabelMass
#print axioms thresholdBudget
#print axioms conditionalMix
#print axioms smallSection
#print axioms disintegrate
#print axioms swapTwice
#print axioms labelCS
#print axioms labelNorm
#print axioms affinitySquare
#print axioms jointExpansion
#print axioms restrictedCS
#print axioms integrateSection
#print axioms fiberRare
#print axioms schurPoint
#print axioms schurForm
#print axioms pairTrim
#print axioms keepTwo
#print axioms capHead
#print axioms capTail
#print axioms cappedKyFan
#print axioms normComplement
#print axioms squaredTriangle
#print axioms weightedSquare
#print axioms removeCross
#print axioms trimLoss
#print axioms normLoss
#print axioms twoCosts
#print axioms fullWall
#print axioms cancelWall
#print axioms wallWeight
#print axioms oddDifference
#print axioms oneArmLoss
#print axioms oneArmSum
#print axioms integralLoss
#print axioms integralOdd
#print axioms armDominate
#print axioms evenHalf
#print axioms leftEven
#print axioms oddBudget
#print axioms twoArms
#print axioms traceBounds
#print axioms crossArm
#print axioms twoArmUpper
#print axioms localTrace
#print axioms nonnegativeReplacement
#print axioms armPairError
#print axioms subtractGram
#print axioms countLeakage
#print axioms clipOne
#print axioms clipAll
#print axioms clippedSize
#print axioms crossAbsorb
#print axioms absorbPositive
#print axioms absorbOther
#print axioms gapOrCost
#print axioms tailCharge
#print axioms finiteRankTail
#print axioms conditionalJensen
#print axioms projectedNorm
#print axioms orthogonalError
#print axioms signedApprox
#print axioms adaptiveRank
#print axioms missCount
#print axioms telescopingPath
#print axioms gramLoss
#print axioms stableGram
#print axioms propagateBudget
#print axioms auxiliaryWindow
#print axioms halfAngle
#print axioms normalizeEnvelope
#print axioms densitySquared
#print axioms envelopeSum
#print axioms hitBound
#print axioms leakSquared
#print axioms timeCost
#print axioms tinyBand
#print axioms excludedCount
#print axioms symmetrize
#print axioms cutoffTrace
#print axioms remainingTrace
#print axioms commonDimension
#print axioms spectralCount
#print axioms pulseScale
#print axioms projectionTrace
#print axioms fullCenter
#print axioms noncommutingWitness
#print axioms rootWitness
#print axioms normalizedAgreement
#print axioms oldMarkov
#print axioms crossPressure
#print axioms basisDeterminant
#print axioms threeNode
#print axioms twoTimes
#print axioms formalBeta
#print axioms threeFlux
#print axioms squareWallExpansion
#print axioms composeEndpoints
#print axioms transposeOuter
#print axioms subtractBoth
#print axioms foldedTraceUpper
#print axioms foldedTraceLower
#print axioms rowLimitWeighted
#print axioms cosetAverage
#print axioms gradeSharp
#print axioms insertedWeight
#print axioms longArcDifference
#print axioms longArcSquare
#print axioms longArcBound
#print axioms weightedWallSquare
#print axioms twoReplacements
#print axioms productAcceptance
#print axioms overlapPoint
#print axioms reverseOverlap
#print axioms translatedTest
#print axioms translatedMean
#print axioms armExpansion
#print axioms positiveExpansion
#print axioms insertedMean
#print axioms clippedDifference
#print axioms physicalLossSquare
#print axioms criterionScale
#print axioms inverseTilt
#print axioms tiltWeight
#print axioms overrunSquare
#print axioms weightedPair
#print axioms undoTilt
#print axioms tiltedFourth
#print axioms relativeReadout
#print axioms signedModulus
#print axioms majorantTail
end Fold196
