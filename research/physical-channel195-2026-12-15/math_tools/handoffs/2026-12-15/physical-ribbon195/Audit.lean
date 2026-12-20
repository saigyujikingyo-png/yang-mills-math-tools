import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Abel
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- DRB. Finite algebra and counting statements only. -/
noncomputable section
namespace Ribbon195
open Finset

section Score

theorem densityThreshold (p q r t u : ℝ)
    (hp : 0 ≤ p) (hr : r ≤ u*p) (hu : 0 ≤ u) (ht : p ≤ t*q) :
    r ≤ u*t*q ∧ 0 ≤ u*p := by
  exact ⟨hr.trans ((mul_le_mul_of_nonneg_left ht hu).trans_eq
    (mul_assoc u t q).symm), mul_nonneg hu hp⟩

theorem entropyLedger (l j ls a h b c r : ℝ)
    (he : l=j+ls-a+h-b+c*r) :
    j=l-ls+a-h+b-c*r := by linarith

theorem removeNearest (j l ls a h b r v s : ℝ)
    (h₁ : l=j+ls-a+h-b+r)
    (h₂ : -s ≤ l) (h₃ : ls ≤ s) (h₄ : -s ≤ a)
    (h₅ : h ≤ v+s) (h₆ : r ≤ s) : b-v-5*s ≤ j := by linarith

theorem sixteenSlack (u v s t : ℝ) (hs : 128*s ≤ v)
    (ht : 128*t ≤ v) (hv : 0 < v) (hu : v/4-12*s ≤ u) :
    16*t < u := by linarith

theorem scoreContradiction (k a e t s z : ℝ)
    (h : z ≤ k*t) (h₁ : a-s ≤ z) (h₂ : s ≤ e)
    (h₃ : k*t < a-e) : False := by linarith

theorem signedPairTest (b c u v : ℝ) :
    b*(u-(u+v)/2)-c*(v-(u+v)/2)=(b+c)*(u-v)/2 := by ring

theorem signedPairLower (b c u v d : ℝ)
    (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : d ≤ u-v) :
    (b+c)*d/2 ≤ b*(u-(u+v)/2)-c*(v-(u+v)/2) := by
  rw [signedPairTest]
  linarith [mul_le_mul_of_nonneg_left hd (add_nonneg hb hc)]

theorem removeCommonFailure (b d e : ℝ) (hd : 0 < d)
    (h : d*b ≤ d/2*b+e) : b ≤ 2*e/d := by
  apply (le_div_iff₀ hd).mpr
  linarith

theorem unnormalisedTail (x y t e f : ℝ)
    (he : x ≤ y) (ht : t < x) (hf : x ≤ f) (hb : f ≤ e) :
    t < y ∧ x ≤ e := ⟨ht.trans_le he,hf.trans hb⟩

theorem trueColumnBound {α : Type*} (s : Finset α) (p k : α → ℝ) (z q : ℝ)
    (hq : 0 < q) (hz : 0 < z)
    (h₁ : ∀ i ∈ s, 0 ≤ p i)
    (h₂ : ∀ i ∈ s, z*q ≤ k i)
    (h₃ : ∑ i ∈ s, p i*k i ≤ q) :
    ∑ i ∈ s, p i ≤ 1/z := by
  have h : (∑ i ∈ s, p i) * (z*q) ≤ q := by
    rw [sum_mul]
    exact (sum_le_sum fun i hi => mul_le_mul_of_nonneg_left
      (h₂ i hi) (h₁ i hi)).trans h₃
  apply (le_div_iff₀ hz).mpr
  apply le_of_mul_le_mul_right _ hq
  simpa only [one_mul, mul_assoc] using h

theorem failureOfBestBit (p a b u v x : ℝ) (ht : a+b ≤ p)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hv : v ≤ 1)
    (hx : x=min u v) : p*x ≤ a*u+b*v+(p-a-b) := by
  subst x
  have h₁ := mul_le_mul_of_nonneg_left (min_le_left u v) ha
  have h₂ := mul_le_mul_of_nonneg_left (min_le_right u v) hb
  have h₃ := mul_le_mul_of_nonneg_left ((min_le_right u v).trans hv)
    (show 0 ≤ p-a-b by linarith)
  linarith

theorem randomTable (x y z n e : ℝ)
    (h₁ : x ≤ y+z) (h₂ : y ≤ e) (h₃ : z ≤ (n-1)*e) :
    x ≤ n*e := by linarith

theorem expurgate (g n x : ℝ) (hg : 0 < g)
    (h : x*g ≤ g^2*n) : x ≤ g*n := by
  apply le_of_mul_le_mul_right _ hg
  linarith

theorem keepAClass (n d x s : ℝ) (h : d ≤ x*n) (hs : n-d ≤ 8*s) :
    (1-x)*n/8 ≤ s := by linarith

end Score

section Gauge

variable {V E F H : Type*} [AddCommGroup V] [AddCommGroup E]
   [AddCommGroup F] [AddCommGroup H]

theorem sparseDisagreement (m a b : ℕ) (hp : 0 < m)
    (h : m ≤ a+b) (ha : 200*a ≤ m) (hb : 200*b ≤ m) : False := by omega

theorem sameResidualSize (m n a b : ℕ)
    (ha : m+a ≤ m+b) (hb : n+b ≤ n+a) : a=b := by omega

theorem repairDifference (d : E →+ F) (a b t : E) (ht : d t=d b-d a) :
    d (a+t)=d b ∧ d (b-t)=d a := by
  rw [map_add,map_sub,ht]
  exact ⟨by abel,by abel⟩

theorem groundedRepair (d : E →+ F) (v : V →+ E) (p : E →+ H)
    (e : E) (x : V) (hd : d (v x)=0) (hp : p (v x)=0) :
    d (e-v x)=d e ∧ p (e-v x)=p e := by
  simp [map_sub,hd,hp]

theorem correctedCurvature (d : E →+ F) (e s t : E)
    (ht : d t=d e-d s) : d (e-t)=d s := by
  rw [map_sub,ht]
  abel

theorem componentSum {α : Type*} (z : Finset α) (θ : α → E) (h : α → F)
    (d : E →+ F) (hs : ∀ i ∈ z, d (θ i) = h i) :
    d (∑ i ∈ z, θ i) = ∑ i ∈ z, h i := by
  rw [map_sum]
  exact sum_congr rfl hs

theorem commonGround (a b c : E) : (a-c)-(b-c)=a-b := by abel

theorem relativePeriods (u v z : Bool) :
    xor (xor u z) (xor v z) = xor u v := by
  cases u <;> cases v <;> cases z <;> decide

theorem fourClasses (a b c d : Bool) :
    (xor a b = xor c d) ↔ xor a c = xor b d := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

theorem canonicalSigns (s t a f : E) (h : s-t-a=f) : s-f = a+t := by
  rw [← h]
  abel

theorem reconstruction (s f : E) : s-f+f=s := by abel

theorem fixedGround (v : V →+ E) (x y : V) (hv : Function.Injective v)
    (s t : E) (hx : s-v x=t) (hy : s-v y=t) : x=y := by
  apply hv
  calc
    v x = s - (s-v x) := by abel
    _ = s - (s-v y) := by rw [hx,hy]
    _ = v y := by abel

theorem signAction (d : E →+ F) (s v : E) (h : d v = 0) : d (s-v)=d s := by
  simp [map_sub,h]

theorem localWallBit (a b x y : Bool)
    (h : xor a b = xor x y) : (xor a x = xor b y) := (fourClasses a b x y).mp h

theorem sparseExponent (β j : ℝ) (hβ : 0 ≤ β) (hj : 0 ≤ j) :
    β*j/32000 ≤ β*(j/1000)/16 := by nlinarith [mul_nonneg hβ hj]

theorem improvedThreshold (b r t : ℝ)
    (hr : 100000000*t ≤ b*r) : 3125*t ≤ b*r/32000 := by linarith

end Gauge

section Spectral

theorem transitionNormalizes {α : Type*} (s : Finset α)
    (v w : α → ℝ) (x : ℝ) (hx : x ≠ 0)
    (h : ∑ i ∈ s, v i*w i=x) :
    ∑ i ∈ s, v i*w i/x = 1 := by
  simp only [div_eq_mul_inv, ← sum_mul]
  rw [h, mul_inv_cancel₀ hx]

theorem wrongDecode (x y : ℝ) :
    (x-y)^2 ≤ 2*x^2+2*y^2 := by linarith [sq_nonneg (x+y)]

theorem incomingCut (n r e x : ℝ) (he : 0 < e) (hr : 0 < r)
    (h : x*(e/r) ≤ n*e) : x ≤ r*n := by
  rw [← mul_div_assoc,div_le_iff₀ hr] at h
  apply le_of_mul_le_mul_right _ he
  linarith

theorem decodeEnergy (x a b e r z : ℝ)
    (h : x ≤ 2*a+2*b) (ha : a ≤ e*z) (hb : b ≤ e/r*z) :
    x ≤ 2*e*(1+1/r)*z := by
  calc
    x ≤ 2*(e*z)+2*(e/r*z) := by linarith
    _ = _ := by ring

theorem allDirections (n v η : ℝ)
    (h : n-v ≤ η*n) : (1-η)*n ≤ v := by linarith

theorem projectedLower (x y z : ℝ) (h : y ≤ x) (hs : z ≤ y) :
    z ≤ x := hs.trans h

theorem squaredWindow (x m a : ℝ) (hx : 0 ≤ x) (hm : 0 ≤ m)
    (h : 2*m*Real.sqrt x ≤ a) : 4*m^2*x ≤ a^2 := by
  have s : 0 ≤ 2*m*Real.sqrt x := by positivity
  have hc := mul_self_le_mul_self s h
  nlinarith [congrArg (fun v => (4:ℝ)*m^2*v) (Real.sq_sqrt hx)]

theorem differenceSquare (a b c : ℝ) (h : a=c) : a+b-2*c=b-a := by linarith

theorem trialBound (e z t w q d : ℝ)
    (hq : 0 < q) (he : d ≤ e*z) (ht : t*q^2 ≤ 2*w^2*d) :
    t ≤ 2*w^2*e*z/q^2 := by
  apply (le_div_iff₀ (sq_pos_of_pos hq)).mpr
  linarith [mul_le_mul_of_nonneg_left he (sq_nonneg w)]

theorem postAcrossAllCuts (g b f : ℝ)
    (hp : 0 ≤ f) (h : b/2+f ≤ g) : b ≤ 2*g := by linarith

theorem exclusiveDecoders (p q : ℝ) (h : p+q ≤ 1)
    (hp : 1/2 < p) : ¬1/2 < q := by linarith

end Spectral

section Permutations

theorem reorderUnique {α β : Type*} (test : α → β → Prop)
    (hu : ∀ i j y, test i y → test j y → i=j)
    (x : α → β) (p q : Equiv.Perm α)
    (hp : ∀ i, test (p i) (x i)) (hq : ∀ i, test (q i) (x i)) : p=q := by
  ext i
  exact hu _ _ _ (hp i) (hq i)

theorem firstHit {α : Type*} (s : Finset α) (mass bad : α → ℝ)
    (h : ∀ i ∈ s, mass i/2 ≤ bad i) :
    (∑ i ∈ s, mass i)/2 ≤ ∑ i ∈ s, bad i := by
  simp only [div_eq_mul_inv] at *
  rw [sum_mul]
  exact sum_le_sum h

theorem conditionalDisjoint {α : Type*} (s : Finset α) (x y : α → ℝ)
    (h : ∀ i ∈ s, x i ≤ y i) (b : ℝ) (hb : ∑ i ∈ s, y i ≤ b) :
    ∑ i ∈ s, x i ≤ b := (sum_le_sum h).trans hb

theorem crossingCancel (a b c d r s : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hr : 0 < r) (hs : 0 < s) :
    (r*c)/(r*a)*((s*d)/(s*b)) = (c*d)/(a*b) := by field_simp

theorem columnCancel (a b c d r s : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hr : 0 < r) (hs : 0 < s) :
    (s*c)/(r*a)*((r*d)/(s*b)) = (c*d)/(a*b) := by field_simp

theorem frozenSplit (w a b c : ℝ) (hw : 0 ≤ w) (h : b*c ≤ a) :
    (w*b)*c ≤ w*a := by rw [mul_assoc]; exact mul_le_mul_of_nonneg_left h hw

theorem accumulateCharge (t n d k l b : ℝ)
    (h : t*d ≤ k) (h₁ : t*n ≤ l) (h₂ : k+l ≤ b) :
    t*(n+d) ≤ b := by linarith

theorem deleteFraction (x y z w t : ℝ) (ht : 0 < t)
    (h : x ≤ y+z) (hw : t*z ≤ w) : x ≤ y+w/t := by
  have a : z ≤ w/t := (le_div_iff₀ ht).mpr (by linarith)
  linarith

theorem firstOrder {α : Type*} (s : Finset α) (x : α → ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) : 1 + ∑ i ∈ s, x i ≤ ∏ i ∈ s, (1+x i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp
  | @insert a s h ih =>
    have ha := hx a (mem_insert_self _ _)
    have hs : ∀ i ∈ s, 0 ≤ x i := fun i hi => hx i (mem_insert_of_mem hi)
    rw [sum_insert h,prod_insert h]
    have sm : 0 ≤ ∑ i ∈ s, x i := sum_nonneg hs
    nlinarith [ih hs, mul_nonneg ha sm]

theorem allPairCost {α : Type*} (s : Finset α) (x : α → ℝ)
    (hx : ∀ i ∈ s, 0 ≤ x i) (b : ℝ)
    (hb : ∏ i ∈ s, (1+x i) ≤ b) : ∑ i ∈ s, x i ≤ b-1 := by
  linarith [firstOrder s x hx]

theorem twoRawCosts (m g b e : ℝ)
    (h : m ≤ g+b) (hg : g ≤ 4*e) (hb : b ≤ 4*e) : m ≤ 8*e := by linarith

theorem sharedAssignment (n b r : ℕ) (h : b ≤ r+n) :
    b-r ≤ n := by omega

theorem factorialCharge (n : ℕ) : 2^n ≤ Nat.factorial (n+1) := by
  induction n with
  | zero => decide
  | succ n ih =>
    rw [pow_succ, Nat.factorial_succ]
    calc
      2^n * 2 ≤ (n+1).factorial * 2 := Nat.mul_le_mul_right _ ih
      _ ≤ _ := by
        rw [Nat.mul_comm (n+1).factorial]
        exact Nat.mul_le_mul_right _ (by omega)

theorem localRankMass {α : Type*} (s : Finset α) (x y : α → ℝ)
    (a b : ℝ) (h : ∀ i ∈ s, a*x i ≤ y i) (hb : ∑ i ∈ s, y i ≤ b) :
    a*(∑ i ∈ s, x i) ≤ b := by
  rw [mul_sum]
  exact (sum_le_sum h).trans hb

end Permutations

section Orthogonal

theorem gramStep (n k c d : ℝ) (h : c*(n-k)=d*(n+k+1)) :
    (c-d)*(n+k+1)=c*(2*k+1) := by linarith

theorem gramRecurrence (n k c : ℝ) (h : 0 < n+k+1) :
    c-c*((n-k)/(n+k+1))=c*(2*k+1)/(n+k+1) := by field_simp; ring

theorem scoreNorm (e f p : ℝ) (hp : 0 < p) (he : 1 ≤ e*p)
    (hf : e ≤ f) : 1/p ≤ f := by
  exact (div_le_iff₀ hp).mpr (he.trans (mul_le_mul_of_nonneg_right hf hp.le))

theorem rankProduct (n j : ℝ) :
    ((n+j+1)-(n-j))*2=2*(2*j+1) := by ring

theorem oddTelescopes (k : ℕ) :
    ∑ i ∈ Finset.range k, ((2:ℝ)*i+1) = (k:ℝ)^2 := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [sum_range_succ,ih,Nat.cast_succ]
    ring

theorem rankTail (x y z a b : ℝ)
    (h : x ≤ y) (h₁ : y ≤ z+a) (h₂ : z ≤ b) : x ≤ b+a := by linarith

theorem positiveWeight (g t p w : ℝ) (hw : 0 ≤ w)
    (ht : t ≤ p) (hg : 0 ≤ g) : t*g*w ≤ p*g*w :=
  mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right ht hg) hw

theorem weightedRows {α β : Type*} (s : Finset α) (u : Finset β)
    (t : α → ℝ) (g : α → β → ℝ) (w : β → ℝ) (z : ℝ)
    (hw : ∀ b ∈ u, 0 ≤ w b) (h : ∀ b ∈ u, ∑ i ∈ s, t i*g i b ≤ z)
    (hw' : ∑ b ∈ u, w b = 1) :
    ∑ i ∈ s, t i*(∑ b ∈ u, g i b*w b) ≤ z := by
  simp only [Finset.mul_sum,← mul_assoc]
  rw [sum_comm]
  have h₁ : ∑ b ∈ u, (∑ i ∈ s, t i*g i b)*w b ≤ ∑ b ∈ u, z*w b := by
    exact sum_le_sum fun b hb => mul_le_mul_of_nonneg_right (h b hb) (hw b hb)
  simpa only [sum_mul,← mul_sum,hw',mul_one] using h₁

theorem acceptPart (x p v : ℝ) (hp : 0 < p) (hx : x ≤ v/p) :
    p*x ≤ v := by linarith [(le_div_iff₀ hp).mp hx]

theorem oneCharge (a b x e r t : ℝ)
    (h : x ≤ a+b) (ha : a ≤ e) (hb : b ≤ r*t) :
    x ≤ e+r*t := by linarith

theorem lessFrequentBit (p l u v a b : ℝ)
    (hu : l ≤ u) (hv : l ≤ v) (hl : l ≤ 1)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : a+b ≤ p) :
    p*l ≤ a*u+b*v+(p-a-b) := by
  linarith [mul_le_mul_of_nonneg_left hu ha, mul_le_mul_of_nonneg_left hv hb,
    mul_le_mul_of_nonneg_left hl (show 0 ≤ p-a-b by linarith)]

end Orthogonal

section Checks

theorem markovDefect (e : ℝ) (he : 0 < e) : e ≠ 0 := ne_of_gt he

theorem momentTwo (a b u v : ℝ) :
    (a*u+b*v)*(a*u^3+b*v^3)-(a*u^2+b*v^2)^2=a*b*u*v*(u-v)^2 := by ring

theorem threeTimes : (4/3:ℝ)^3=64/27 := by norm_num

theorem uOneStrict (x y : ℝ) (hx : 0 < x) (hy : 0 < y) (hne : x ≠ y) :
    4*x*y/(x+y)^2 < 1 := by
  apply (div_lt_one (by positivity : 0 < (x+y)^2)).mpr
  nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr hne)]

theorem faceMean (r t : ℝ) :
    2*((1+r)/2*t-(1-r)/2*t)=2*r*t := by ring

end Checks


section OneFrame

theorem shortlistThreshold (u p : ℝ) (hu : 6*u < 1) (hp : 1-3*u < p) :
    1/2 < p := by linarith

theorem oneFrameGood (u a p q r : ℝ) (hu : 0 ≤ u)
    (hp : 0 ≤ p) (hq : q ≤ u) (hr : 1-u < r)
    (hg : r ≤ q+a*p) (ha : a ≤ 1+u) : 1-3*u < p := by
  by_contra! he
  have h₁ := mul_le_mul_of_nonneg_right ha hp
  have h₂ := mul_le_mul_of_nonneg_left he (by linarith : 0 ≤ 1+u)
  nlinarith [sq_nonneg u]

theorem nestedHit (h c u g q : ℝ) (hu : 0 < u)
    (hs : h*u ≤ g) (hq : c*u ≤ q) : h+c ≤ (g+q)/u := by
  apply (le_div_iff₀ hu).mpr
  linarith

theorem posteriorFailure (u loss x d : ℝ) (hu : 0 < u)
    (h : u*x ≤ loss+d) : loss+x ≤ (1+1/u)*loss+d/u := by
  have h₁ : x ≤ (loss+d)/u := (le_div_iff₀ hu).mpr (by linarith)
  calc
    loss+x ≤ loss+(loss+d)/u := by linarith
    _ = _ := by ring

theorem twoSlots (p q : ℝ) : (p+q)^2 ≤ 2*(p^2+q^2) := by
  linarith [sq_nonneg (p-q)]

theorem nonnegativeAverage {α : Type*} (s : Finset α) (p q : α → ℝ)
    (b : ℝ) (hp : ∀ i ∈ s, 0 ≤ p i) (hs : ∑ i ∈ s, p i=1) :
    2*b*(∑ i ∈ s, p i*q i)-b^2 ≤ ∑ i ∈ s, p i*(q i)^2 := by
  have h : ∑ i ∈ s, p i*(2*b*q i-b^2) ≤ ∑ i ∈ s, p i*(q i)^2 :=
    sum_le_sum fun i hi => mul_le_mul_of_nonneg_left
      (by linarith [sq_nonneg (q i-b)]) (hp i hi)
  have h' : ∑ i ∈ s, p i*(2*b*q i-b^2)
      = 2*b*(∑ i ∈ s, p i*q i) - (∑ i ∈ s, p i)*b^2 := by
    rw [mul_sum,sum_mul,← sum_sub_distrib]
    exact sum_congr rfl fun i _ => by ring
  rw [h',hs,one_mul] at h
  exact h

theorem listTrace (p e t : ℝ) (he : e ≤ 1)
    (hp : 1-e ≤ p) (ht : p^2 ≤ 2*t) : (1-e)^2/2 ≤ t := by
  nlinarith [mul_nonneg (show 0 ≤ p-(1-e) by linarith)
    (show 0 ≤ p+(1-e) by linarith)]

theorem sampleRival (p q n m : ℝ) (hn : 1 < n) (hm : 1 ≤ m)
    (hp : p*(n-1)=q*(m-1)) (hq : q ≤ 1) : p ≤ (m-1)/(n-1) := by
  apply (le_div_iff₀ (by linarith : 0 < n-1)).mpr
  linarith [mul_le_mul_of_nonneg_right hq (show 0 ≤ m-1 by linarith)]

theorem listThinning (y u r m : ℝ) (hu : 0 < u) (hr : 0 < r)
    (h : y*(2*u/r) ≤ 2*m*u) : m-y ≥ (1-r)*m := by
  have hh : y*(2*u) ≤ 2*m*u*r := by
    rw [← mul_div_assoc,div_le_iff₀ hr] at h
    exact h
  have hc : y ≤ r*m := by
    apply le_of_mul_le_mul_right _ hu
    linarith
  linarith

theorem weightedProjection (v a b u r : ℝ) (h : v ≤ 2*a+2*b)
    (he : a+b ≤ 2*u/r) : v ≤ 4*u/r := by
  calc
    v ≤ 2*(2*u/r) := by linarith
    _ = _ := by ring

theorem oneFrameUpdate (v a b t : ℝ) (h : v ≤ 2*a)
    (he : a ≤ b*t) : v ≤ 2*b*t := by linarith

theorem matchingRoot (n : ℝ) (hn : 1 < n) :
    (1-1/(n-1))/2 = (n-2)/(2*(n-1)) := by
  have hn' : 0 < n-1 := by linarith
  field_simp
  ring

end OneFrame


section SelectedFrame

theorem framePairMass (m a b z u : ℝ) (hu : 3*u < 1)
    (hm : (1-3*u)*m ≤ a+b) (ha : a ≤ z) (hb : b ≤ z) :
    m ≤ 2*z/(1-3*u) := by
  apply (le_div_iff₀ (by linarith : 0 < 1-3*u)).mpr
  linarith

theorem selectedProductMass {α : Type*} (S : Finset α) (m q : α → ℝ)
    (b : ℝ) (h : ∀ j ∈ S, m j ≤ b) (hq : ∀ j ∈ S, 0 ≤ q j)
    (hs : ∑ j ∈ S, q j = 1) :
    ∑ j ∈ S, m j*q j ≤ b := by
  calc
    _ ≤ ∑ j ∈ S, b*q j := sum_le_sum fun i hi =>
      mul_le_mul_of_nonneg_right (h i hi) (hq i hi)
    _ = b := by rw [← mul_sum,hs,mul_one]

theorem selectedScore (e t b s u z : ℝ) (hs : 0 ≤ s)
    (h : u ≤ e+s*b) (hb : b ≤ t) (hz : s*t=z) :
    u ≤ e+z := by linarith [mul_le_mul_of_nonneg_left hb hs]

theorem selectedTrace (g m q z : ℝ) (hg : g ≤ 1) (hq : 0 < q)
    (hm : 1-g ≤ m) (hz : m^2 ≤ q*z) : (1-g)^2/q ≤ z := by
  apply (div_le_iff₀ hq).mpr
  nlinarith [mul_nonneg (show 0 ≤ m-(1-g) by linarith)
      (show 0 ≤ m+(1-g) by linarith)]

theorem selectedRank (x y b g r t : ℝ)
    (h : x ≤ y+b) (hy : y ≤ g) (hb : b ≤ t*r) :
    x ≤ g+t*r := by linarith

theorem selectedBothBits (x y b g r s t : ℝ)
    (h : x ≤ y+b) (hy : y ≤ g+t*r) (hb : b ≤ t*s) :
    x ≤ g+t*(r+s) := by linarith

end SelectedFrame


section Scaling

theorem scaledTrace {α : Type*} (S : Finset α) (p d : α → ℝ)
    (b r : ℝ) (hp : ∀ i ∈ S, b ≤ p i)
    (hd : ∀ i ∈ S, 0 ≤ d i)
    (h : ∑ i ∈ S, d i*p i ≤ r) :
    (∑ i ∈ S, d i)*b ≤ r := by
  rw [sum_mul]
  exact (sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hp i hi)
    (hd i hi)).trans h

theorem signedRatio (n r b c : ℝ) (hn : 0 < n) (hc : 0 < c)
    (h : n*b/c ≤ r) : b ≤ c*r/n := by
  apply (le_div_iff₀ hn).mpr
  linarith [(div_le_iff₀ hc).mp h]

theorem capacityStep (q k u v z : ℝ) (hu : 0 < u) (hk : 0 < k)
    (h : q*u ≤ v) (hv : v ≤ k*z) : q/k ≤ z/u := by
  apply (div_le_div_iff₀ hk hu).mpr
  linarith

theorem scaledProduct {α : Type*} (S : Finset α) (a b : α → ℝ) :
    ∏ i ∈ S, (a i * b i) = (∏ i ∈ S, a i)*(∏ i ∈ S, b i) := by
  rw [prod_mul_distrib]

theorem capChoice (u v : ℝ) (hu : 0 < u) (hv : 0 < v) :
    v/u*(u/v)=1 := by field_simp

theorem irreducibleMass (v z t r b k : ℝ)
    (h : v ≤ z+t*r) (h₁ : k ≤ v) (h₂ : z ≤ b) :
    k-b ≤ t*r := by linarith

end Scaling

#print axioms densityThreshold
#print axioms entropyLedger
#print axioms removeNearest
#print axioms sixteenSlack
#print axioms scoreContradiction
#print axioms signedPairTest
#print axioms signedPairLower
#print axioms removeCommonFailure
#print axioms unnormalisedTail
#print axioms trueColumnBound
#print axioms failureOfBestBit
#print axioms randomTable
#print axioms expurgate
#print axioms keepAClass
#print axioms sparseDisagreement
#print axioms sameResidualSize
#print axioms repairDifference
#print axioms groundedRepair
#print axioms correctedCurvature
#print axioms componentSum
#print axioms commonGround
#print axioms relativePeriods
#print axioms fourClasses
#print axioms canonicalSigns
#print axioms reconstruction
#print axioms fixedGround
#print axioms signAction
#print axioms localWallBit
#print axioms sparseExponent
#print axioms improvedThreshold
#print axioms transitionNormalizes
#print axioms wrongDecode
#print axioms incomingCut
#print axioms decodeEnergy
#print axioms allDirections
#print axioms projectedLower
#print axioms squaredWindow
#print axioms differenceSquare
#print axioms trialBound
#print axioms postAcrossAllCuts
#print axioms exclusiveDecoders
#print axioms reorderUnique
#print axioms firstHit
#print axioms conditionalDisjoint
#print axioms crossingCancel
#print axioms columnCancel
#print axioms frozenSplit
#print axioms accumulateCharge
#print axioms deleteFraction
#print axioms firstOrder
#print axioms allPairCost
#print axioms twoRawCosts
#print axioms sharedAssignment
#print axioms factorialCharge
#print axioms localRankMass
#print axioms gramStep
#print axioms gramRecurrence
#print axioms scoreNorm
#print axioms rankProduct
#print axioms oddTelescopes
#print axioms rankTail
#print axioms positiveWeight
#print axioms weightedRows
#print axioms acceptPart
#print axioms oneCharge
#print axioms lessFrequentBit
#print axioms markovDefect
#print axioms momentTwo
#print axioms threeTimes
#print axioms uOneStrict
#print axioms faceMean
#print axioms shortlistThreshold
#print axioms oneFrameGood
#print axioms nestedHit
#print axioms posteriorFailure
#print axioms twoSlots
#print axioms nonnegativeAverage
#print axioms listTrace
#print axioms sampleRival
#print axioms listThinning
#print axioms weightedProjection
#print axioms oneFrameUpdate
#print axioms matchingRoot
#print axioms framePairMass
#print axioms selectedProductMass
#print axioms selectedScore
#print axioms selectedTrace
#print axioms selectedRank
#print axioms selectedBothBits
#print axioms scaledTrace
#print axioms signedRatio
#print axioms capacityStep
#print axioms scaledProduct
#print axioms capChoice
#print axioms irreducibleMass

end Ribbon195
