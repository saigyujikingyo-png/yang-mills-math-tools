import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.Prod
import Mathlib.Tactic.Abel
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite identities and inequalities used in DO. The existence of the
   primitives on the annulus and the Gibbs disintegrations are proved in prose. -/
namespace Odd193
open Finset

section Cochains
variable {E B P : Type*} [AddCommGroup E] [AddCommGroup B] [AddCommGroup P]

theorem relativeBoundary (d : E →+ B) (a : B) (s t : E) :
    (a+d s)-(a+d t)=d (s-t) := by rw [map_sub]; abel

theorem residualExact (d : E →+ B) (s t : E) (large small : B)
    (h : d s=large+small) (hs : d t=small) :
    d (s-t)=large := by rw [map_sub, h, hs]; abel

theorem samePeriods (per : E →+ P) (s t x y : E)
    (h : per (s+x)=per (t+y)) :
    per (s-t)=per (y-x) := by
  rw [map_add, map_add] at h
  rw [map_sub, map_sub]
  apply sub_eq_sub_iff_add_eq_add.mpr
  rw [h, add_comm (per t)]

theorem addFlat (per : E →+ P) (s x g : E) :
    per ((s+g)+x)=per (s+x)+per g := by
  simp only [map_add]; abel

theorem adjustEnds (inner outer : E →+ B) (d : E →+ P)
    (w x : E) (a b : B) (c : P)
    (hi : inner x=a-inner w) (ho : outer x=b-outer w)
    (hd : d w=c) (hf : d x=0) :
    inner (w+x)=a ∧ outer (w+x)=b ∧ d (w+x)=c := by
  simp only [map_add, hi, ho, hd, hf, add_zero]
  exact ⟨by abel, by abel, trivial⟩

theorem exchangeCurvature (d : E →+ B) (s t w : E) (a : B)
    (h : d w=d t-d s) :
    a+d (s+w)=a+d t ∧ a+d (t-w)=a+d s := by
  rw [map_add, map_sub, h]; exact ⟨by abel, by abel⟩

theorem relativeSignUnchanged (s t w : E) :
    (s+w)-(t+w)=s-t := by abel

theorem involution (x w : E) (hw : w+w=0) : x+w+w=x := by
  rw [add_assoc, hw, add_zero]

theorem periodObstruction (per : E →+ P) (s t w : E)
    (h : per (s-t)≠0) (h₀ : per w=0) : w ≠ s-t := by
  intro he
  rw [he] at h₀
  exact h h₀
end Cochains

theorem twoBitSwap (s t w : Bool) :
    xor (xor s w) (xor t w) = xor s t ∧ xor (xor s w) w = s := by
  cases s <;> cases t <;> cases w <;> decide

theorem selectedSigns (a s t : Bool) :
    xor a (xor s (xor s t)) = xor a t ∧
    xor a (xor t (xor s t)) = xor a s := by
  cases a <;> cases s <;> cases t <;> decide

theorem minimizer (x y z : ℕ) (h : x+z ≤ y+z) : x ≤ y := Nat.le_of_add_le_add_right h

theorem clusterPayment (n bad trash other extra : ℕ)
    (h : n ≤ bad+trash+other+extra) (ht : trash ≤ bad) :
    n ≤ 2*bad+other+extra := by omega

theorem largeFraction (n a b c : ℕ) (h : n ≤ 2*a+b+c) :
    n ≤ 4*a ∨ n ≤ 4*b ∨ n ≤ 4*c := by omega

theorem witnessComponent {ι : Type*} (s : Finset ι) (n a b c : ι → ℕ)
    (hne : s.Nonempty)
    (h : ∑ i ∈ s, n i ≤ ∑ i ∈ s, (2*a i+b i+c i)) :
    ∃ i ∈ s, n i ≤ 4*a i ∨ n i ≤ 4*b i ∨ n i ≤ 4*c i := by
  by_contra hn
  have hlt (i : ι) (hi : i ∈ s) : 2*a i+b i+c i < n i := by
    by_contra! hc
    exact hn ⟨i, hi, largeFraction _ _ _ _ hc⟩
  exact (not_lt_of_ge h) (sum_lt_sum_of_nonempty hne hlt)

theorem activationBudget (b d t : ℝ)
    (h : (1+b)*d^2 ≤ t) : 12*b*d^2 ≤ 12*t := by
  nlinarith [sq_nonneg d]

theorem graphNumerics : (2*2048^2 : ℕ)^4*12*2^4 < 2^200 * 2^200 := by decide

theorem markLoss (x y z t : ℝ) (h : x ≤ y+z) (hb : y ≤ 2*t) (hc : z ≤ 4*t) :
    x ≤ 6*t := by linarith

theorem mixtureError {ι : Type*} (s : Finset ι) (p d : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    |∑ i ∈ s, p i*d i| ≤ ∑ i ∈ s, p i*|d i| := by
  refine (abs_sum_le_sum_abs _ _).trans ?_
  exact le_of_eq (sum_congr rfl fun i hi => by rw [abs_mul, abs_of_nonneg (hp i hi)])

theorem errorAfterReweight {ι : Type*} (s : Finset ι) (p e : ι → ℝ) (M : ℝ)
    (hp : ∀ i ∈ s, p i ≤ M) (he : ∀ i ∈ s, 0 ≤ e i) :
    ∑ i ∈ s, p i*e i ≤ M*∑ i ∈ s, e i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hp i hi) (he i hi)

theorem oddBound (x y : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    |(x-y)/2| ≤ (x+y)/2 := by rw [abs_le]; constructor <;> linarith

theorem oddPaired (x y s : ℝ) : ((x-y)/2)*s+((y-x)/2)*(-s)=x*s+y*(-s) := by ring

theorem signTest (x y : ℝ) :
    (x-y)*(if x≥y then (1:ℝ) else -1)=|x-y| := by
  split
  · next h => rw [abs_of_nonneg (sub_nonneg.mpr h), mul_one]
  · next h => rw [abs_of_nonpos (by linarith : x-y ≤ 0)]; ring

theorem overlapBound (x y : ℝ) :
    min |x| |y| ≤ |x| := min_le_left ..

theorem capTail (a t : ℝ) :
    min a t + max (a-t) 0 = a := by
  rcases le_total a t with h|h
  · rw [min_eq_left h, max_eq_right (by linarith : a-t ≤ 0)]; linarith
  · rw [min_eq_right h, max_eq_left (by linarith : 0 ≤ a-t)]; linarith

theorem weightedSquare {ι : Type*} (s : Finset ι) (p f : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*f i)^2 ≤ (∑ i ∈ s, p i)*(∑ i ∈ s, p i*(f i)^2) := by
  let g i := Real.sqrt (p i)
  have h (i : ι) (hi : i ∈ s) : (g i)^2=p i := Real.sq_sqrt (hp i hi)
  have h₁ : (∑ i ∈ s, g i*(g i*f i)) = ∑ i ∈ s, p i*f i :=
    sum_congr rfl (fun i hi => by rw [← mul_assoc, ← sq, h i hi])
  have h₂ : (∑ i ∈ s, (g i*f i)^2) = ∑ i ∈ s, p i*(f i)^2 :=
    sum_congr rfl (fun i hi => by rw [mul_pow, h i hi])
  have h₃ := sum_mul_sq_le_sq_mul_sq s g (fun i => g i*f i)
  rwa [h₁, h₂, sum_congr rfl h] at h₃

theorem capArea {ι : Type*} (s : Finset ι) (v : ι → ℝ) (L : ℝ)
    (h : ∑ i ∈ s, v i=1) : (∑ i ∈ s, (8*L)*v i)=8*L := by
  rw [← mul_sum, h, mul_one]

theorem clippingThreshold (u y a : ℝ) (h : a ≤ 8*u) (hl : y < a) :
    y/8 < u := by linarith

theorem clippingLoss (δ e m t c : ℝ) (h : δ-2*e ≤ m)
    (hm : m ≤ t+2*e) (ht : t ≤ c) : δ-4*e ≤ c := by linarith

theorem projectedPair (a b k l : ℝ) :
    (a*k-a*l-b*l+b*k)/4=((a+b)/2)*((k-l)/2) := by ring

theorem projectedAbs (a b k : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    2*|((a+b)/2)*k|=a*|k|+b*|k| := by
  rw [abs_mul, abs_of_nonneg (by positivity : 0 ≤ (a+b)/2)]
  ring

theorem projectionError (a b c d : ℝ) :
    |(a-b-c+d)/4| ≤ (|a|+|b|+|c|+|d|)/4 := by
  rw [abs_le]
  constructor <;> linarith [le_abs_self a, le_abs_self b, le_abs_self c,
    le_abs_self d, neg_le_abs a, neg_le_abs b, neg_le_abs c, neg_le_abs d]

theorem weightedExcess (x y u v g : ℝ) (h : y ≤ g*v) (hg : 0 ≤ g) (hg' : g ≤ 1) :
    x-g*u ≤ |x-y|+|v-u| := by
  have h₁ : g*(v-u) ≤ |v-u| := by
    calc
      _ ≤ g*|v-u| := mul_le_mul_of_nonneg_left (le_abs_self _) hg
      _ ≤ _ := by simpa using mul_le_mul_of_nonneg_right hg' (abs_nonneg (v-u))
  linarith [le_abs_self (x-y)]

theorem supportCap {ι : Type*} (s : Finset ι) (v f : ι → ℝ) (L : ℝ)
    (h : ∀ i ∈ s, L*v i ≤ 8*f i) (ht : ∑ i ∈ s, f i ≤ 1) :
    L*(∑ i ∈ s, v i) ≤ 8 := by
  have a := sum_le_sum h
  rw [← mul_sum, ← mul_sum] at a
  linarith

theorem denominatorChange (k L p q : ℝ) (h : L*p/8 < k)
    (hL : 0 ≤ L) (hp : q ≤ 2*p) : L*q/16 < k := by
  linarith [mul_le_mul_of_nonneg_left hp hL]

theorem properPredictor (U t n q B : ℝ) (h : t*n < U) (hb : q ≤ B*n)
    (ht : 0 ≤ t) (hB : 0 < B) : (t/B)*q < U := by
  rw [div_mul_eq_mul_div, div_lt_iff₀ hB]
  linarith [mul_le_mul_of_nonneg_left hb ht, mul_lt_mul_of_pos_right h hB]

theorem calibration (r a b c : ℝ) (h : |a| ≤ c) (hl : b ≤ r) :
    b-c ≤ r-a := by linarith [le_abs_self a]

/- DO29 with a finite hidden state. Each row has mass already multiplied
   by its conditional mixing weight, and copies of the reference need not
   have comparable prior masses. -/
theorem rowComparison (d y u : ℝ) (hy : 0 < y) (hd : d ≤ y) (hu : 0 ≤ u) :
    d*(u/y) ≤ u := by
  rw [← mul_div_assoc, div_le_iff₀ hy, mul_comm u y]
  exact mul_le_mul_of_nonneg_right hd hu

theorem oneHiddenState {α β : Type*} (s : Finset α) (t : Finset β)
    (p : α → ℝ) (d y : β → ℝ) (u : α → β → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i=1)
    (hy : ∀ j ∈ t, 0 < y j) (hd : ∀ j ∈ t, d j ≤ y j)
    (hu : ∀ i ∈ s, ∀ j ∈ t, 0 ≤ u i j) (ht : ∀ i ∈ s, ∑ j ∈ t, u i j ≤ 1) :
    ∑ i ∈ s, p i * ∑ j ∈ t, d j*(u i j/y j) ≤ 1 := by
  calc
    _ ≤ ∑ i ∈ s, p i*1 := by
      refine sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left ?_ (hp i hi))
      exact (sum_le_sum (fun j hj => rowComparison _ _ _ (hy j hj) (hd j hj)
        (hu i hi j hj))).trans (ht i hi)
    _ = _ := by simpa using hn

theorem hiddenAlphabet {ι : Type*} (s : Finset ι) (f : ι → ℝ)
    (h : ∀ i ∈ s, f i ≤ 1) : ∑ i ∈ s, f i ≤ (s.card : ℝ) := by
  simpa using sum_le_sum h

theorem transferTail (p t z b e : ℝ) (hz : 0 < z) (h : p ≤ t+e) (ht : z*t ≤ b) :
    p ≤ b/z+e := by
  have := (le_div_iff₀ hz).mpr (show t*z ≤ b by rwa [mul_comm])
  linarith

theorem jointBudget (D n v h err J : ℝ) (ha : n+(D-1)*v ≤ h+J+err)
    (hb : h ≤ n+err) : (D-1)*v-2*err ≤ J := by linarith

theorem densityDifference (a b c d j : ℝ) :
    j+a-b-c+d=j+(a-b-c+d) := by ring

theorem klCoefficients (m p : ℝ) :
    1+(p-1)+(m-1)+(m-1)*(p-1)=m*p := by ring

theorem pivotalCharacter {ι : Type*} (s : Finset ι) (f : ι → ℝ) (d : ℝ)
    (hs : s.card=8) (h : d ≤ ∑ i ∈ s, f i) :
    ∃ i ∈ s, d/8 ≤ f i := by
  by_contra! hno
  have hn : s.Nonempty := card_pos.mp (by omega)
  have hl := sum_lt_sum_of_nonempty hn hno
  simp only [sum_const, nsmul_eq_mul, hs, Nat.cast_ofNat] at hl
  linarith

theorem columnEvent (p q a t : ℝ) (hq : 0 < q) (h : t*a*q ≤ p) (hp : p ≤ q) :
    t*a ≤ 1 := by
  apply le_of_mul_le_mul_right _ hq
  simpa using h.trans hp

theorem rankCancellation (v a b : ℝ) (h : v=0 ∨ a=v*b) (hv : v=0 → a=0) :
    a-v*b=0 := by
  rcases h with h|h
  · rw [hv h, h]; ring
  · rw [h]; ring

theorem rankTest (m f z : ℝ) (hz : |z| ≤ 1) :
    z*(|m|-|f|) ≤ |m-f| := by
  calc
    _ ≤ |z*(|m|-|f|)| := le_abs_self _
    _ = |z| * abs (|m| - |f|) := abs_mul ..
    _ ≤ 1*|m-f| := mul_le_mul hz (abs_abs_sub_abs_le m f)
      (abs_nonneg _) (by norm_num)
    _ = _ := one_mul _

theorem rankLower (mass loss proj r L : ℝ)
    (h : mass-proj ≤ loss) (h' : proj ≤ r*L) : mass ≤ loss+r*L := by linarith

theorem returnTrace (a p h L : ℝ) (hl : 0 ≤ L) (hp : L*p ≤ 1)
    (ha : a^2 ≤ p*h) (hh : 0 ≤ h) : L*a^2 ≤ h := by
  linarith [mul_le_mul_of_nonneg_left ha hl, mul_le_mul_of_nonneg_right hp hh]

theorem chainContraction (x a b : ℝ) (hx : |x| ≤ 1) :
    |(a-b)*x| ≤ |a-b| := by
  rw [abs_mul]
  simpa using mul_le_mul_of_nonneg_left hx (abs_nonneg (a-b))

theorem chainProbability {ι : Type*} (s : Finset ι) (b : ι → ℝ)
    (hb : ∀ i ∈ s, 0 ≤ b i) (hu : ∀ i ∈ s, b i ≤ 1) :
    ∏ i ∈ s, b i ≤ ∏ i ∈ s, (1+b i)/2 :=
  prod_le_prod hb (fun i hi => by linarith [hu i hi])

theorem hiddenModes (a b : ℝ) :
    (1+a)/2*((1+b)/2)+(1-a)/2*((1-b)/2)=(1+a*b)/2 := by ring

theorem chainTailBound (d a b e : ℝ) (h : d ≤ a+b) (hb : b ≤ e) :
    d-e ≤ a := by linarith

theorem maskBias (a b r : ℝ) :
    (1+a)/2 * (r*b) + (1-a)/2 * (-r*b) = a*b*r := by ring

theorem maskCharge (r b : ℝ) :
    r*(1+b)/2-r*(1-b)/2=r*b := by ring

theorem sharpTrace (r b n : ℝ) (hn : 0 < n) :
    n*((r*b/n)^2/(1/n* (1/n)))=n*r^2*b^2 := by
  field_simp

theorem threeTimes (p q u v : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2=p*q*u*v*(u-v)^2 := by ring

theorem fluxRatio : (2:ℝ)^6/3^3=64/27 := by norm_num

theorem twoChannelCollapse (p q r s f : ℝ) :
    p*f+q*f+r*f+s*f=(p+q+r+s)*f := by ring

theorem equalSignAverage (p q r s f : ℝ) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (hr : 0 ≤ r) (hs : 0 ≤ s) :
    |(p+q+r+s)*f| = |p*f|+|q*f|+|r*f|+|s*f| := by
  simp only [abs_mul, abs_of_nonneg hp, abs_of_nonneg hq, abs_of_nonneg hr,
    abs_of_nonneg hs, abs_of_nonneg (by positivity : 0 ≤ p+q+r+s)]
  ring

theorem unequalSector (x y : ℝ) : x*y+(-x)*y=0 := by ring

theorem sameSector (x y : ℝ) : (-x)*(-y)=x*y := by ring

theorem transferCoefficient (a b c d u v x y : ℝ) :
    u*(a*x+b*y)+v*(c*x+d*y)=(u*a+v*c)*x+(u*b+v*d)*y := by ring

theorem twoStateContraction (a b x y h : ℝ) (hx : |x| ≤ h) (hy : |y| ≤ h) :
    |a*x+b*y| ≤ (|a|+|b|)*h := by
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_mul, add_mul]
  exact add_le_add (mul_le_mul_of_nonneg_left hx (abs_nonneg a))
    (mul_le_mul_of_nonneg_left hy (abs_nonneg b))

theorem twoStateLabel (a b : ℝ) (ha : a^2=1) :
    a*(a*b)=b := by rw [← mul_assoc, ← sq, ha, one_mul]

theorem directionSelection (x : ℝ) : (if x ≥ 0 then (1:ℝ) else -1)*x=|x| := by
  split
  · next h => rw [one_mul, abs_of_nonneg h]
  · next h => rw [neg_one_mul, abs_of_nonpos (by linarith : x ≤ 0)]

theorem stoppedDirections {ι : Type*} (s : Finset ι) (p v good : ι → ℝ)
    (e : ℝ) (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i=1)
    (h : ∀ i ∈ s, v i ≤ good i + e) :
    (∑ i ∈ s, p i*v i)-e ≤ ∑ i ∈ s, p i*good i := by
  have hh : (∑ i ∈ s, p i*v i) ≤ ∑ i ∈ s, p i*(good i+e) :=
    sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi))
  simp only [mul_add, sum_add_distrib, ← sum_mul, hn, one_mul] at hh
  linarith

theorem phaseCoherence (a b x t : ℝ) (ha : a^2=1) (hb : b^2=1)
    (hx : 0 ≤ x) (ht : 0 < t) (h : t ≤ a*b*x) : a=b := by
  have h₀ : 0 < a*b := by
    by_contra! hn
    linarith [mul_nonpos_of_nonpos_of_nonneg hn hx]
  have h₁ : (a*b)^2=1 := by rw [mul_pow, ha, hb, mul_one]
  have h₂ : a*b=1 := by nlinarith
  nlinarith [sq_nonneg (a-b)]

theorem oppositeSignals (b : ℝ) :
    (b/2)*(b/2)+(-b/2)*(b/2)=0 := by ring

theorem routeProjection {ι : Type*} (s : Finset ι) (a b : ι → ℝ)
    (visits : ι → Bool) :
    (∑ i ∈ s, if visits i then |a i - b i| else 0) ≤
      ∑ i ∈ s, |a i - b i| := by
  apply sum_le_sum
  intro i _
  split
  · exact le_rfl
  · exact abs_nonneg _

theorem routeBudget {ι : Type*} (s : Finset ι) (cost : ι → ℝ)
    (η : ℝ) (h : ∀ i ∈ s, cost i ≤ 2 * η) :
    ∑ i ∈ s, cost i ≤ (s.card : ℝ) * (2 * η) := by
  calc
    ∑ i ∈ s, cost i ≤ ∑ _i ∈ s, 2 * η := sum_le_sum h
    _ = (s.card : ℝ) * (2 * η) := by rw [sum_const, nsmul_eq_mul]

theorem branchLookahead (p : ℝ) (h₀ : 0 < p) (h₁ : p < 1) :
    p < p + (1-p)*p := by
  exact lt_add_of_pos_right _ (mul_pos (sub_pos.mpr h₁) h₀)

#print axioms relativeBoundary
#print axioms residualExact
#print axioms samePeriods
#print axioms addFlat
#print axioms adjustEnds
#print axioms exchangeCurvature
#print axioms relativeSignUnchanged
#print axioms involution
#print axioms periodObstruction
#print axioms twoBitSwap
#print axioms selectedSigns
#print axioms minimizer
#print axioms clusterPayment
#print axioms largeFraction
#print axioms witnessComponent
#print axioms activationBudget
#print axioms graphNumerics
#print axioms markLoss
#print axioms mixtureError
#print axioms errorAfterReweight
#print axioms oddBound
#print axioms oddPaired
#print axioms signTest
#print axioms overlapBound
#print axioms capTail
#print axioms weightedSquare
#print axioms capArea
#print axioms clippingThreshold
#print axioms clippingLoss
#print axioms projectedPair
#print axioms projectedAbs
#print axioms projectionError
#print axioms weightedExcess
#print axioms supportCap
#print axioms denominatorChange
#print axioms properPredictor
#print axioms calibration
#print axioms rowComparison
#print axioms oneHiddenState
#print axioms hiddenAlphabet
#print axioms transferTail
#print axioms jointBudget
#print axioms densityDifference
#print axioms klCoefficients
#print axioms pivotalCharacter
#print axioms columnEvent
#print axioms rankCancellation
#print axioms rankTest
#print axioms rankLower
#print axioms returnTrace
#print axioms chainContraction
#print axioms chainProbability
#print axioms hiddenModes
#print axioms chainTailBound
#print axioms maskBias
#print axioms maskCharge
#print axioms sharpTrace
#print axioms threeTimes
#print axioms fluxRatio

#print axioms twoChannelCollapse
#print axioms equalSignAverage
#print axioms unequalSector
#print axioms sameSector
#print axioms transferCoefficient
#print axioms twoStateContraction
#print axioms twoStateLabel
#print axioms directionSelection
#print axioms stoppedDirections
#print axioms phaseCoherence
#print axioms oppositeSignals
#print axioms routeProjection
#print axioms routeBudget
#print axioms branchLookahead

end Odd193
