import Mathlib.Data.Real.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite algebra used by NCX. No measure-theoretic or physical axioms. -/
noncomputable section
namespace Central195
open Finset

-- Conditional single-edge smoothing and geometric increments.
theorem innerBall (r x y : ℝ) (hx : x ≤ r/4) (hy : y ≤ r/4) :
    x + y ≤ r/2 := by linarith

theorem pairLoss (a b : ℝ) : (a-b)^2≤2*(a^2+b^2) := by
  nlinarith [sq_nonneg (a+b)]

theorem increments {ι : Type*} (S : Finset ι) (d : ι → ℝ) :
    (∑ i ∈ S, d i)^2 ≤ (S.card : ℝ) * ∑ i ∈ S, (d i)^2 := by
  simpa using (sum_mul_sq_le_sq_mul_sq S (fun _ => (1:ℝ)) d)

theorem normalizeStep (v loss c B : ℝ) (hB : 0 < B)
    (h : c*v ≤ loss*B) : v-loss ≤ (1-c/B)*v := by
  have hc : c*v/B ≤ loss := by rw [div_le_iff₀ hB]; exact h
  rw [sub_mul, one_mul, div_mul_eq_mul_div]
  linarith

theorem conditionalFactor (u a x y : ℝ) (h : u ≤ a) (hx : 0 ≤ x)
    (hy : 0 ≤ y) : u*x*y ≤ a*x*y :=
  mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right h hx) hy

theorem addDistortion (l a b u x y : ℝ) (hl : 0 ≤ l)
    (ha : l ≤ a) (hb : a ≤ u) (hx : 0 ≤ x) (hy : x ≤ b) (hy' : b ≤ y) :
    l*x ≤ a*b ∧ a*b ≤ u*y := by
  constructor
  · exact mul_le_mul ha hy hx (le_trans hl ha)
  · exact mul_le_mul hb hy' (le_trans hx hy) (le_trans (le_trans hl ha) hb)

theorem centeredPair {ι : Type*} (S : Finset ι) (v : ι → ℝ)
    (hs : ∑ i ∈ S, v i = 0) :
    ∑ i ∈ S, ∑ j ∈ S, (v i-v j)^2 =
    2*(S.card:ℝ)*(∑ i ∈ S, v i ^2) := by
  simp_rw [show ∀ a b : ℝ, (a-b)^2 = a^2-2*a*b+b^2 from by
    intro a b; ring]
  simp_rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, hs]
  simp
  rw [← mul_sum]
  ring

-- Quaternion commutator and the two-axis test, with squared lengths.
theorem imaginaryComm (x y z a b c : ℝ) :
    ((y*c-z*b)-(b*z-c*y))^2 + ((z*a-x*c)-(c*x-a*z))^2 +
    ((x*b-y*a)-(a*y-b*x))^2 =
    4*((y*c-z*b)^2+(z*a-x*c)^2+(x*b-y*a)^2) := by ring

theorem crossGram (x y z a b c : ℝ) :
    (y*c-z*b)^2+(z*a-x*c)^2+(x*b-y*a)^2 =
    (x^2+y^2+z^2)*(a^2+b^2+c^2)-(x*a+y*b+z*c)^2 := by ring

theorem lowerEigen (u v d : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hs : 0 < u+v) (hd : d = u*v) : d/(u+v) ≤ u ∧ d/(u+v) ≤ v := by
  constructor
  · rw [div_le_iff₀ hs, hd]; nlinarith
  · rw [div_le_iff₀ hs, hd]; nlinarith

theorem anchoredGram (d t : ℝ) (hd : 1/16 ≤ d)
    (ht : 0 < t) (h : t ≤ 2) : 1/32 ≤ d/t := by
  rw [le_div_iff₀ ht]; linarith

theorem positivePole (a b : ℝ) (h : a^2+b=1) (ha : 0 ≤ a)
    (ha' : a ≤ 1) : (a-1)^2+b ≤ 2*b := by nlinarith

theorem negativePole (a b : ℝ) (h : a^2+b=1) (ha : a ≤ 0)
    (ha' : -1 ≤ a) : (a+1)^2+b ≤ 2*b := by nlinarith

theorem nearAxis (x p q ε : ℝ) (hx : x/32 ≤ p+q)
    (hp : 4*p ≤ ε^2) (hq : 4*q ≤ ε^2) : x ≤ 16*ε^2 := by linarith

theorem samePole (e z : ℝ) (he : e < 1/4) (hz : z ≤ e) :
    ¬ 2-2*e ≤ z := by linarith

theorem prefixSign (x y : ℝ) (hx : x = 1) (hy : x*y=1) : y=1 := by
  rw [hx, one_mul] at hy
  exact hy

theorem segmentSign (z e : ℝ) (h : z=1 ∨ z= -1)
    (he : e < 2) (hz : 1-z ≤ e) : z=1 := by
  rcases h with h|h
  · exact h
  · linarith

theorem rowRecovery (n K ε d : ℝ) (hn : n ≤ 2*K)
    (he : 0 ≤ ε) (hd : d ≤ n*ε) : d ≤ 2*K*ε :=
  hd.trans (mul_le_mul_of_nonneg_right hn he)

theorem shortAnchor (K e : ℝ) : 2*K*(K*e)+K*(2*K*e)=4*K^2*e := by ring

theorem likelihoodRound (p q a b c d Δ : ℝ)
    (hp : |p-q| ≤ Δ) (ha : |a-b| ≤ Δ) (hc : |c-d| ≤ Δ) :
    |(p-a-c)-(q-b-d)| ≤ 3*Δ := by
  rw [abs_le] at hp ha hc ⊢
  constructor <;> linarith

theorem twoTables (L F S F' S' t d : ℝ) (he : L=F+S) (ht : t ≤ L)
    (hf : F ≤ F'+3*d) (hs : S ≤ S'+3*d) : t-6*d ≤ F'+S' := by linarith

-- Probability estimates and chain decompositions. Inputs below are log densities.
theorem tvExcess (x y : ℝ) (hx : 2*y ≤ x) : x ≤ 2*(x-y) := by linarith

theorem probabilitySquare (x : ℝ) (hx : 0 ≤ x) (hy : x ≤ 1) :
    x^2 ≤ x := by nlinarith

theorem finiteError {ι : Type*} (S : Finset ι) (d : ι → ℝ) (ε : ℝ)
    (h : ∀ i ∈ S, d i ≤ ε) :
    ∑ i ∈ S, d i ≤ (S.card:ℝ)*ε := by
  simpa using (sum_le_sum h : ∑ i ∈ S, d i ≤ ∑ _i ∈ S, ε)

theorem bulkThickness (b h : ℝ) (hb : 0 ≤ b) (hh : 4*b ≤ h) :
    b ≤ h-2*b := by linarith

theorem powerMargin (α U c : ℝ) (h : c ≤ α*U) :
    c-2*α*U ≤ -c := by linarith

theorem localExtension (p q z t : ℝ) (h : t ≤ p-q)
    (hz : z-q ≤ 1) : t-1 ≤ p-z := by linarith

theorem signOfChain (p q z : ℝ) :
    (p-q)-(z-q) = p-z := by ring

theorem markovTwo (x y z t s : ℝ)
    (hx : t-1 ≤ x) (hy : -s ≤ y-x) (hz : -s ≤ z-y) :
    t-1-2*s ≤ z := by linarith

theorem publicSplit (xy x y ou oy xu o u : ℝ) :
    xy-x-y=(xy+ou-oy-xu)+(oy-o-y)+(xu-x-u)-(ou-o-u) := by ring

theorem totalCorrelation (pI pIY pY sI sIY tY : ℝ) :
    sIY-sI-tY=(pIY-pI-pY)+(pI-sI)-(pIY-pY-sIY+tY) := by ring

theorem interruptedChain (p0 p1 p2 p3 p4 : ℝ) :
    p0-p1=(p2-p1)-(p3-p0)+(p4-p2)-(p4-p3) := by ring

theorem collectF (f q t t' v u r w s : ℝ)
    (h : f=q+t-t') (hq : q=v-u+r-w)
    (ht : t ≤ 1) (hv : v ≤ 1)
    (ht' : -s ≤ t') (hu : -s ≤ u) (hw : -s ≤ w) :
    f ≤ r+2+3*s := by linarith

theorem largeSide (L R F H C t ρ s : ℝ) (he : L=R+F+H-C)
    (hl : t-1-2*s ≤ L) (hr : R < (1-ρ)*t) (hc : -s ≤ C)
    (hs : 3+9*s ≤ ρ*t) : ρ*t/3 < F ∨ ρ*t/3 < H := by
  by_contra h
  have hf : F ≤ ρ*t/3 := le_of_not_gt (fun f => h (Or.inl f))
  have hh : H ≤ ρ*t/3 := le_of_not_gt (fun f => h (Or.inr f))
  linarith

theorem columnSubset {ι : Type*} (S : Finset ι) (f : ι → ℝ)
    (u : ℝ) (h : ∀ i ∈ S, u ≤ f i) :
    (S.card : ℝ)*u ≤ ∑ i ∈ S, f i := by
  simpa using (sum_le_sum h : ∑ _i ∈ S, u ≤ ∑ i ∈ S, f i)

theorem lastBad (q ρ t s : ℝ) (hρ : 0 < ρ) (ht : 0 < t)
    (hs : 6+9*s ≤ t)
    (h : (q-1)*(ρ*t/3) ≤ t+2+3*s) : q ≤ 1+4/ρ := by
  have hh : (q-1)*ρ*t ≤ 4*t := by linarith
  have hk : (q-1)*ρ ≤ 4 := le_of_mul_le_mul_right hh ht
  have hm : q-1 ≤ 4/ρ := (le_div_iff₀ hρ).mpr hk
  linarith

theorem badFraction (q m ρ : ℝ) (hm : 0 < m)
    (h : q ≤ 2*m*(1+4/ρ)) : q/m^2 ≤ 2*(1+4/ρ)/m := by
  rw [div_le_div_iff₀ (by positivity) hm]
  nlinarith [mul_le_mul_of_nonneg_right h hm.le]

theorem aggregateBad {ι : Type*} (S : Finset ι) (f g : ι → ℝ)
    (B : ℝ) (hf : ∀ i ∈ S, f i ≤ B) (hg : ∀ i ∈ S, g i ≤ B) :
    ∑ i ∈ S, (f i+g i) ≤ 2*(S.card : ℝ)*B := by
  rw [sum_add_distrib]
  linarith [finiteError S f B hf, finiteError S g B hg]

theorem seamChain (p a b : ℝ) : p-a=(p-b)+(b-a) := by ring

theorem sharedFull (f g r t s : ℝ)
    (h : t ≤ f+g) (hf : f ≤ r+s) : t-r-s ≤ g := by linarith

theorem rankBudget (f g r q t s : ℝ) (h : t ≤ f+g)
    (hf : f ≤ r+s) (hg : g ≤ q+s) : t-2*s ≤ r+q := by linarith

theorem signedShift (p e r z : ℝ) (hz : 0 < z) (h : p ≤ e+r/z) :
    z*(p-e) ≤ r := by
  have ht : p-e ≤ r/z := by linarith
  rw [le_div_iff₀ hz] at ht
  linarith

theorem sectionZero (q x : ℝ) (h : 0 < q) : x - (x/q)*q = 0 := by
  field_simp
  ring

theorem signedError (p e x : ℝ) (hx : p-x ≤ e) : p ≤ e+x := by linarith

theorem conditionalRows {ι : Type*} (S : Finset ι) (f r : ι → ℝ)
    (s t : ℝ) (h : ∀ i ∈ S, f i ≤ r i+s) (ht : t ≤ ∑ i ∈ S, f i) :
    t-(S.card : ℝ)*s ≤ ∑ i ∈ S, r i := by
  have hh := sum_le_sum h
  rw [sum_add_distrib] at hh
  simp only [sum_const, nsmul_eq_mul] at hh
  linarith

theorem sideChain (p q r o : ℝ) :
    p-o=(p-q)+(q-r)+(r-o) := by ring

-- Separated records, bridge products and readout.
theorem replaceFactors (n d e : ℝ) : n*d+d+e=(n+1)*d+e := by ring

theorem productTV (a b c d : ℝ) (hb : 0 ≤ b) (hc : 0 ≤ c) :
    |a*b-c*d| ≤ |a-c| * b+c * |b-d| := by
  calc
    _ = |(a-c)*b+c*(b-d)| := by ring_nf
    _ ≤ |(a-c)*b| + |c*(b-d)| := abs_add_le _ _
    _ = _ := by rw [abs_mul, abs_mul, abs_of_nonneg hb, abs_of_nonneg hc]

theorem avgProduct {ι : Type*} (S : Finset ι) (w v : ι → ℝ)
    (hw : ∀ i ∈ S, 0 ≤ w i) (hs : ∑ i ∈ S, w i=1)
    (hv : ∀ i ∈ S, 0 ≤ v i) :
    ∏ i ∈ S, (v i) ^ (w i) ≤ ∑ i ∈ S, w i * v i :=
  Real.geom_mean_le_arith_mean_weighted S w v hw hs hv

theorem compareSubset (l B s f g : ℝ)
    (hf : f ≤ (l-1)*g+s) (hg : g ≤ -B+s) (hl : 1 ≤ l) :
    f ≤ -(l-1)*B+l*s := by
  nlinarith [mul_le_mul_of_nonneg_left hg (sub_nonneg.mpr hl)]

theorem listThreshold (l B s : ℝ) (h : 0 < l) :
    l*((1-1/l)*B-s)=(l-1)*B-l*s := by field_simp

theorem leftOver (h r B β s d : ℝ)
    (hh : h ≤ s+3*d) (hr : β*B-s ≤ r) : β*B-2*s-3*d ≤ r-h := by linarith

theorem listRank (i r B β s d : ℝ) (hi : β*B-2*s-3*d ≤ i)
    (hr : i ≤ r+s) : β*B-3*s-3*d ≤ r := by linarith

-- Independent scalar checks of the preceding round and limiting controls.
theorem jointUpper (a b : ℝ) : 2*a*b ≤ 3*a^2+(a-b)^2 := by
  nlinarith [sq_nonneg (2*a-b)]

theorem halfShift (h v : ℝ) :
    -(2*h)+2*h=0 ∧ -0+2*v=2*v := by constructor <;> ring

theorem threeTime (z : ℝ) : z-2*z^2+z^3=z*(1-z)^2 := by ring

theorem threeTimePos (z : ℝ) (hz : 0 ≤ z) : 0 ≤ z-2*z^2+z^3 := by
  rw [threeTime]; positivity

theorem twoRowVar (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    ((a+b)/2)*(1-((a-b)/(a+b))^2)=2*a*b/(a+b) := by
  field_simp
  ring

theorem selector (k v q r : ℝ) (hq : 0 < q) (hr : 0 < r) (hv : r*q ≤ v)
    (hk : 0 ≤ k) : k/v ≤ (k/q)/r := by
  calc
    _ ≤ k / (r*q) := div_le_div_of_nonneg_left hk (by positivity) hv
    _ = _ := by field_simp

theorem compactControl (a b : ℝ) (ha : 0 < a) (hb : 0 < b)
    (h : a ≠ b) : 4*a*b/(a+b)^2 < 1 := by
  rw [div_lt_iff₀ (by positivity)]
  nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr h)]

theorem conformalDifference (p q u v : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2=p*q*u*v*(u-v)^2 := by ring

theorem betaRoot : (2:ℝ)-40*(1/20)=0 := by norm_num

theorem maxwellFlux : ((1:ℝ)/1)^3*((1:ℝ)/3)^3/(((1:ℝ)/2)^3)^2=64/27 := by
  norm_num

theorem uvPair (a b : ℝ) (h : a^2+b^2=1) : 2*a^2+2*b^2=2 := by linarith

-- NCX39–46. Cellwise coefficient bounds and a positive series.
theorem stepBudget (u v t : ℝ) : (u+v+t)^2 ≤ 3*(u^2+v^2+t^2) := by
  nlinarith [sq_nonneg (u-v), sq_nonneg (u-t), sq_nonneg (v-t)]

theorem referenceEnergy (x y : ℝ) : (x+y)^2/2 ≤ x^2+y^2 := by
  nlinarith [sq_nonneg (x-y)]

theorem curvatureChord (a q : ℝ) (h : a^2+q=1) :
    (1-a)^2+q=2*(1-a) := by linarith

theorem tangentialSize (a v : ℝ) (h : a^2+v=1) :
    v ≤ 2*(1-a) := by nlinarith [sq_nonneg (1-a)]

theorem firstOrder (x t : ℝ) (hx : x^2 ≤ 2*t) :
    |x| ≤ 1+t := by
  rw [abs_le]
  constructor <;> nlinarith [sq_nonneg (x+1), sq_nonneg (x-1)]

theorem exactFirst (B β a v : ℝ) (hb : 0 ≤ β) (hB : β ≤ B)
    (hv : 0 ≤ v) (ha : v ≤ 2*(1-a)) :
    β^2*v ≤ B*(2*β*(1-a)) := by
  have ht := mul_le_mul_of_nonneg_left ha (sq_nonneg β)
  have hp := mul_le_mul_of_nonneg_left hB (mul_nonneg hb hv)
  nlinarith [mul_le_mul_of_nonneg_left ha (mul_nonneg hb (hb.trans hB))]

theorem signedSplit (c m : ℝ) :
    max c 0*(1+m)+max (-c) 0*(1-m) = |c|+c*m := by
  rcases le_total c 0 with h|h
  · rw [max_eq_right h, max_eq_left (neg_nonneg.mpr h), abs_of_nonpos h]; ring
  · rw [max_eq_left h, max_eq_right (neg_nonpos.mpr h), abs_of_nonneg h]; ring

theorem positiveSplit (c m : ℝ) (h : |m| ≤ 1) :
    0 ≤ max c 0*(1+m) ∧ 0 ≤ max (-c) 0*(1-m) := by
  rw [abs_le] at h
  exact ⟨mul_nonneg (le_max_right _ _) (by linarith),
         mul_nonneg (le_max_right _ _) (by linarith)⟩

theorem shiftedBound (c m : ℝ) (h : |m| ≤ 1) :
    |c|+c*m ≤ 2*|c| := by
  have hh := mul_le_mul_of_nonneg_left h (abs_nonneg c)
  rw [← abs_mul, mul_one] at hh
  linarith [le_abs_self (c*m)]

theorem shiftedSum {ι : Type*} (S : Finset ι) (c m : ι → ℝ)
    (h : ∀ i ∈ S, |m i| ≤ 1) :
    (∑ i ∈ S, (|c i| + c i * m i)) ≤ 2*(∑ i ∈ S, |c i|) := by
  rw [mul_sum]
  exact sum_le_sum (fun i hi => shiftedBound (c i) (m i) (h i hi))

theorem poissonTail (e v C t D : ℝ) (he : 1 ≤ e) (hv : v ≤ C*t)
    (ht : 0 ≤ t) (hc : 0 ≤ C) (hd : (2+e*C)*t ≤ D) :
    -D+(e-1)*v ≤ -t := by
  have h := mul_le_mul_of_nonneg_left hv (sub_nonneg.mpr he)
  linarith [mul_nonneg hc ht]

theorem positiveTrunc (A B ε x y : ℝ) (h : x ≤ y) (he : y-x ≤ ε*y)
    (hA : 0 ≤ A) (hB : 0 ≤ B) :
    A*x*B ≤ A*y*B ∧ A*y*B-A*x*B ≤ ε*(A*y*B) := by
  constructor
  · exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left h hA) hB
  · linarith [mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left he hA) hB]

theorem conditionalDeficit (p a : ℝ) (hp : 0 < p) :
    p*(1-a/p) = p-a := by field_simp

theorem tailFactor (M C t c : ℝ) (h : 2*C*M ≤ c*t) :
    C*M-c*t ≤ -c*t/2 := by linarith

theorem energyEvent (a b τ : ℝ) (h : τ < a+b) : τ/2 < a ∨ τ/2 < b := by
  rcases le_or_gt a (τ/2) with h'|h'
  · right; linarith
  · exact Or.inl h'

theorem weightedCap {ι : Type*} (S : Finset ι) (p d : ι → ℝ) (ε : ℝ)
    (hp : ∀ i ∈ S, 0 ≤ p i) (hd : ∀ i ∈ S, ε ≤ d i) :
    ε*(∑ i ∈ S, p i) ≤ ∑ i ∈ S, d i*p i := by
  rw [mul_sum]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hd i hi) (hp i hi)

-- Success labels may have a partner with a failure flag.
theorem localGamma (e e0 a v : ℝ) (h : -e = -e0-a+v) :
    -e-v = -e0-a := by linarith

theorem oneInsertion (a b : ℝ) (n : ℕ) :
    (a*b)^n = a^n*b^n := mul_pow _ _ _

theorem groupedInsertions {ι : Type*} (S : Finset ι) (a b : ι → ℝ) (n : ι → ℕ) :
    (∏ i ∈ S, (a i*b i)^n i) =
    (∏ i ∈ S, (a i)^n i)*(∏ i ∈ S, (b i)^n i) := by
  simp_rw [mul_pow]
  exact prod_mul_distrib

theorem localSplit (p b q r : ℝ) (hb : b = 0) (h : p+b=q+r) :
    p-q=r := by linarith

theorem localTransfer (p q r u v s : ℝ)
    (h : q-p=u) (h' : r-q=v) (hu : -s ≤ u) (hv : -s ≤ v) :
    p-2*s ≤ r := by linarith

theorem pairTransfer (a b f g t s : ℝ) (h : t ≤ a+b)
    (hf : a-2*s ≤ f) (hg : b-2*s ≤ g) : t-4*s ≤ f+g := by linarith

theorem localRank (p q t s : ℝ)
    (h : t-4*s ≤ p) (h' : p ≤ q+2*s) : t-6*s ≤ q := by linarith

theorem fastLayout : (1:ℝ)/32-1/5+1/16 = -17/160 ∧
    (1:ℝ)/32-1/16= -1/32 ∧ (1:ℝ)/5-1/4 < 0 ∧
    (1:ℝ)/4-1/3 < 0 := by norm_num

-- Replacing all intermediate sections by an exact finite-state chain.
theorem successBound (p d x : ℝ) (hp : 0 ≤ p) (hd : p ≤ d) (hx : 0 ≤ x) :
    0 ≤ p*x ∧ p*x ≤ d*x :=
  ⟨mul_nonneg hp hx, mul_le_mul_of_nonneg_right hd hx⟩

theorem trimThree (a b c t : ℝ) (ha : a ≤ t) (hb : b ≤ t) (hc : c ≤ t) :
    a+b+c ≤ 3*t := by linarith

theorem trimAll (a b c t : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (ht : a+b+c ≤ t) : a ≤ t ∧ b ≤ t ∧ c ≤ t := by
  constructor
  · linarith
  · constructor <;> linarith

theorem intervalSplit (a b c x y z : ℝ) :
    (a*x)*(b*y)*(c*z)=a*b*c*(x*y*z) := by ring

theorem relativeInfo (p a b c d s : ℝ) (ha : -s ≤ a) (hb : -s ≤ b)
    (hc : c ≤ 1) (hd : d ≤ 1) : p-2*s-2 ≤ p+a+b-c-d := by linarith

theorem wholeChain (t u v w s : ℝ) (hu : t-2*s-2 ≤ u)
    (hv : -s ≤ v-u) (hw : -s ≤ w-v) : t-4*s-2 ≤ w := by linarith

theorem hsEvent (q z h : ℝ) (hz : 0 < z) (hb : q^2 ≤ h/z) :
    q^2*z ≤ h := (le_div_iff₀ hz).mp hb

theorem compressedMoment {ι : Type*} (S : Finset ι) (z : ι → ℝ) (c : ℝ)
    (hz : ∑ i ∈ S, z i=1) : ∑ i ∈ S, z i*c = c := by
  rw [← sum_mul, hz, one_mul]

#print axioms innerBall
#print axioms pairLoss
#print axioms increments
#print axioms normalizeStep
#print axioms conditionalFactor
#print axioms addDistortion
#print axioms centeredPair
#print axioms imaginaryComm
#print axioms crossGram
#print axioms lowerEigen
#print axioms anchoredGram
#print axioms positivePole
#print axioms negativePole
#print axioms nearAxis
#print axioms samePole
#print axioms prefixSign
#print axioms segmentSign
#print axioms rowRecovery
#print axioms shortAnchor
#print axioms likelihoodRound
#print axioms twoTables
#print axioms tvExcess
#print axioms probabilitySquare
#print axioms finiteError
#print axioms bulkThickness
#print axioms powerMargin
#print axioms localExtension
#print axioms signOfChain
#print axioms markovTwo
#print axioms publicSplit
#print axioms totalCorrelation
#print axioms interruptedChain
#print axioms collectF
#print axioms largeSide
#print axioms columnSubset
#print axioms lastBad
#print axioms badFraction
#print axioms aggregateBad
#print axioms seamChain
#print axioms sharedFull
#print axioms rankBudget
#print axioms signedShift
#print axioms sectionZero
#print axioms signedError
#print axioms conditionalRows
#print axioms sideChain
#print axioms replaceFactors
#print axioms productTV
#print axioms avgProduct
#print axioms compareSubset
#print axioms listThreshold
#print axioms leftOver
#print axioms listRank
#print axioms jointUpper
#print axioms halfShift
#print axioms threeTime
#print axioms threeTimePos
#print axioms twoRowVar
#print axioms selector
#print axioms compactControl
#print axioms conformalDifference
#print axioms betaRoot
#print axioms maxwellFlux
#print axioms uvPair
#print axioms stepBudget
#print axioms referenceEnergy
#print axioms curvatureChord
#print axioms tangentialSize
#print axioms firstOrder
#print axioms exactFirst
#print axioms signedSplit
#print axioms positiveSplit
#print axioms shiftedBound
#print axioms shiftedSum
#print axioms poissonTail
#print axioms positiveTrunc
#print axioms conditionalDeficit
#print axioms tailFactor
#print axioms energyEvent
#print axioms weightedCap
#print axioms localGamma
#print axioms oneInsertion
#print axioms groupedInsertions
#print axioms localSplit
#print axioms localTransfer
#print axioms pairTransfer
#print axioms localRank
#print axioms fastLayout
#print axioms successBound
#print axioms trimThree
#print axioms trimAll
#print axioms intervalSplit
#print axioms relativeInfo
#print axioms wholeChain
#print axioms hsEvent
#print axioms compressedMoment
end Central195
