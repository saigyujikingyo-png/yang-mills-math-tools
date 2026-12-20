import Mathlib.Data.Real.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite algebra for NS. The operator bounds and the geometry are separate inputs. -/
noncomputable section
namespace Slit194
open Finset

-- NS1–7. The two full walls and the half-shifted circle.
theorem slitScale (H h U : ℝ) (hh : 0 < h)
    (hH : 0 < H) (ha : H^3 ≤ h^3 * U) : 1/h^3 ≤ U/H^3 := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  linarith

theorem normalizeWalls (k l p z : ℝ) (hk : 0 < k) (hz : 0 < z) :
    (k^2/z)*(l/k)*p=(k*l/z)*p := by field_simp

theorem dominateWalls (a b : ℝ) :
    a*b ≤ (3*a^2+(b-a)^2)/2 := by nlinarith [sq_nonneg (2*a-b)]

theorem eventCost (a b θ : ℝ) (ht : 0 ≤ θ) (h' : θ ≤ 1) :
    θ*(a*b) ≤ (3*θ*a^2+(b-a)^2)/2 := by
  nlinarith [mul_le_mul_of_nonneg_left (dominateWalls a b) ht,
             mul_le_mul_of_nonneg_right h' (sq_nonneg (b-a))]

theorem probSquare (x : ℝ) (h : 0 ≤ x) (h' : x ≤ 1) :
    x^2 ≤ x := by nlinarith

theorem weightedEvent {ι : Type*} (s : Finset ι) (w p : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hp : ∀ i ∈ s, 0 ≤ p i)
    (a : ℝ) (hb : ∀ i ∈ s, w i ≤ a) :
    0 ≤ (∑ i ∈ s, w i*p i) ∧ (∑ i ∈ s, w i*p i) ≤ a*∑ i ∈ s, p i := by
  constructor
  · exact sum_nonneg (fun i hi => mul_nonneg (hw i hi) (hp i hi))
  · rw [mul_sum]
    exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hb i hi) (hp i hi)

theorem seamBasis (h s : ℝ) : 2*(h+s)-2*h=2*s ∧ 2*(h+s)-2*s=2*h := by
  constructor <;> ring

theorem oddMass (p n : ℝ) : ((p+n)-(p-n))/2=n := by ring

theorem oddBound (a b X E : ℝ) (ha : |a-X| ≤ E)
    (hb : |b-X| ≤ E) : (a-b)/2 ≤ E := by
  have h := (abs_le.mp ha).2
  have h' := (abs_le.mp hb).1
  linarith

theorem threeTimes (x : ℝ) :
    x-2*x^2+x^3=x*(1-x)^2 := by ring

theorem traceError (a b c X E : ℝ) (ha : a ≤ X+E)
    (hb : X-E ≤ b) (hc : c ≤ X+E) : a-2*b+c ≤ 4*E := by linarith

theorem negativeTail (x : ℝ) (hx : 0 ≤ x) (h : x ≤ 1/2) :
    x/4 ≤ x*(1-x)^2 := by
  nlinarith [mul_le_mul_of_nonneg_left (show 1/4 ≤ (1-x)^2 by nlinarith) hx]

theorem positiveTail (x : ℝ) (hx : 2 ≤ x) :
    x ≤ x*(1-x)^2 := by
  nlinarith [mul_le_mul_of_nonneg_left (show 1 ≤ (1-x)^2 by nlinarith)
    (show 0 ≤ x by linarith)]

-- NS8–12. The reset only charges a fresh additive cost at each scale.
theorem splitRemainder (M m t : ℝ) (h : t ≤ 9*m/10) (ht : m=M+t) :
    m ≤ 10*M := by linarith

theorem zeroCost (M r : ℝ) (h : r ≤ 4*M) (hm : 0 ≤ M) :
    r/32 ≤ M/8 ∧ 0 ≤ M/8 := by constructor <;> linarith

theorem resetCost (r M C E z : ℝ) (hr : r ≤ 4*M)
    (ha : z ≤ r/32+C+E) (hb : C ≤ M/4+E) (hm : 0 ≤ M) :
    z ≤ M/2+2*E := by linarith

theorem absorbRoot (u v : ℝ) : u*v ≤ u^2/16+4*v^2 := by
  nlinarith [sq_nonneg (u-8*v)]

theorem resetInduction (a b t E : ℝ) (ha : a ≤ t+2*E)
    (hb : b ≤ a/2+E) : b ≤ t/2+2*E := by linarith

theorem rankCut (x : ℝ) (hx : 1/2 < x) : 1 ≤ 4*x^2 := by nlinarith

theorem overlapIdentity (rank n tr cross : ℝ) :
    rank+n+cross-2*tr=rank-n+cross+2*(n-tr) := by ring

theorem halfShift (v w : ℝ) : (v-w)^2+(v+w)^2=2*v^2+2*w^2 := by ring

theorem squareHellinger (u v : ℝ) : u^2 ≤ 2*v^2+2*(u-v)^2 := by
  nlinarith [sq_nonneg (u-2*v)]

theorem posteriorMass (X p E : ℝ) (hx : 0 < X) (h : X*p ≤ E) :
    p ≤ E/X := by rw [le_div_iff₀ hx]; linarith

theorem longList (p c w E m : ℝ) (h : (p*w)^2 ≤ c*(m+E))
    (hc : 0 < c) : (p*w)^2/c-E ≤ m := by
  rw [sub_le_iff_le_add, div_le_iff₀ hc]
  linarith

-- NS13–19. Common phases, clipped vectors and the batch count.
theorem centreGrid (n a b z : ℝ) (h : 8*n*b=a) :
    (a/4+z)+4*n*b+(a/4-z)=a := by linarith

theorem armLength (a z b : ℝ) (h : |z| ≤ b) (hb : 8*b ≤ a) :
    a/8 ≤ a/4+z ∧ a/8 ≤ a/4-z := by
  obtain ⟨hl, hr⟩ := abs_le.mp h
  constructor <;> linarith

theorem phaseDivision (g k offset : ℝ) :
    (2*(k*g+offset)+1)=(2*k+1)*g+(2*offset+1-g) := by ring

theorem phaseBound (g d : ℝ) (h : 0 ≤ d) (hg : d+1 ≤ g) :
    |2*d+1-g| ≤ g := by apply abs_le.mpr; constructor <;> linarith

theorem batchCut (s c : ℝ) (h : c ≤ 3*s/64) :
    c+s/64+s/16 ≤ s/8 := by linarith

theorem nextBatch (s : ℝ) (h : 0 ≤ s) : 2*s/8 ≤ s := by linarith

theorem lastBatch (s S : ℝ) (h : s ≤ 2*S) : s/8 ≤ S/4 := by linarith

theorem clipStep (a b d : ℝ) (hd : 0 ≤ d) (h : a ≤ b+d) : a-min a b ≤ d := by
  rcases le_total a b with hab|hab
  · rw [min_eq_left hab]; linarith
  · rw [min_eq_right hab]; linarith

theorem tiltError (η u τ : ℝ) (hu : u=η/16) (ht : τ=u*η/16) :
    2*u^2+2*τ ≤ u*η/4 := by rw [ht, hu]; nlinarith [sq_nonneg η]

theorem tiltCost (a b c d : ℝ) (ha : a ≤ c/4) (hb : b ≤ c/4)
    (h : d ≤ a+b) : d ≤ c/2 := by linarith

theorem contraction (u θ η : ℝ) (hu : 0 ≤ u) (h : θ+η ≤ 1) :
    u*(θ-1+η/2) ≤ -(u*η/2) := by nlinarith [mul_le_mul_of_nonneg_left h hu]

theorem twoArms (n u θ η : ℝ) :
    2*n*(u*(θ-1+η/2))+2*n*u*(1-θ-η) = -(n*u*η) := by ring

theorem rescaledError (s n u : ℝ) (hs : n ≤ 2*s)
    (h : 0 ≤ u) (hu : u ≤ 1/256) (hp : 0 ≤ s) :
    2*n*u-s/16 ≤ -(3*s/64) := by
  nlinarith [mul_le_mul_of_nonneg_right hs h, mul_le_mul_of_nonneg_left hu hp]

theorem badEndpoints (a b : ℝ) (hx : a < b/2) (hb : 0 ≤ b) :
    b^2 ≤ 4*(a-b)^2 := by nlinarith

theorem fractionOfBad (μ θ η t : ℝ) (h : μ ≤ θ+η+t)
    (hm : θ+2*η < μ) : η < t := by linarith

theorem blockExponent (s k c : ℝ) (h : 8 ≤ k*c) (hs : 0 ≤ s) :
    -(k*c*s) ≤ -(8*s) := by nlinarith [mul_le_mul_of_nonneg_right h hs]

theorem unionExponent (s t : ℝ) (h : t ≤ s) :
    -4*s+s+t ≤ -2*s := by linarith

theorem priorRank (m w : ℝ) (hm : 0 < m)
    (h : m*w ≤ 1) : w ≤ 1/m := by rw [le_div_iff₀ hm]; linarith

theorem splitWeights (w r : ℝ) (hw : 0 < w) (hr : 0 < r)
    (h : r ≤ w) : 1/w ≤ 1/r := by
  rw [div_le_div_iff₀ hw hr]; linarith

-- NS20–23. Gaussian covariance and the weighted posterior rule.
theorem posteriorSquare (w f l : ℝ) (hl : 0 < l) :
    l*(w*f^2/l)^2 = w*f^2*(w*f^2/l) := by field_simp

theorem squaredEntry (x y c : ℝ) (hx : 0 ≤ x) (hy : x ≤ y)
    (hc : 0 ≤ c) : c*x^2 ≤ c*x*y := by
  nlinarith [mul_le_mul_of_nonneg_left hy (mul_nonneg hc hx)]

theorem coordinateBound {ι : Type*} (s : Finset ι) (a : ι → ℝ) (m : ℝ)
    (hm : ∀ i ∈ s, a i^2 ≤ m) (h : (∑ i ∈ s, a i^2)=1) :
    (∑ i ∈ s, a i^4) ≤ m := by
  calc
    _ ≤ ∑ i ∈ s, m*a i^2 := by
      apply sum_le_sum
      intro i hi
      nlinarith [mul_le_mul_of_nonneg_right (hm i hi) (sq_nonneg (a i))]
    _ = m := by rw [← mul_sum, h, mul_one]

theorem twoRows (d v w : ℝ) (h : 0 ≤ w) :
    d+v+v+w ≤ d+2*(v+w) := by linarith

theorem covarianceLoss (tr a b c z : ℝ)
    (hl : tr-a ≤ b) (hu : a ≤ z+c) : tr-z ≤ b+c := by linarith

theorem normalization (x : ℝ) (h : 0 ≤ x) : 2 ≤ 2+2*x := by linarith

theorem evenDecision (a b : ℝ) : (a+b)/2=(b+a)/2 := by ring

theorem classificationLoss (p q r s t : ℝ) (h1 : p ≤ q+t)
    (h2 : q ≤ r) (h3 : r ≤ s+t) : p ≤ s+2*t := by linarith

-- NS24–26. The target is fixed outside the second slit.
theorem normalizedHit {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (m : ℝ) (hm : 0 < m) (h : (∑ i ∈ s, p i)=m) :
    (∑ i ∈ s, p i/m)=1 := by rw [← sum_div, h, div_self hm.ne']

theorem fixedTarget {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (m t : ℝ) (hm : 0 < m) (h : (∑ i ∈ s, q i) ≤ m) (ht : 0 ≤ t)
    (h' : ∀ i ∈ s, p i ≤ t*(q i/m)) : (∑ i ∈ s, p i) ≤ t := by
  calc
    _ ≤ ∑ i ∈ s, t*(q i/m) := sum_le_sum h'
    _ ≤ t := by
      rw [← mul_sum, ← sum_div]
      exact mul_le_of_le_one_right ht ((div_le_one hm).mpr h)

theorem normalizedProduct {ι : Type*} (s : Finset ι) (x : ι → ℝ)
    (m : ℝ) (hm : 0 < m) (hx : ∀ i ∈ s, 0 ≤ x i)
    (ha : (∑ i ∈ s, x i) = s.card*m) :
    (∏ i ∈ s, x i/m) ≤ 1 := by
  have he : (∑ i ∈ s, (x i/m-1))=0 := by
    rw [sum_sub_distrib, ← sum_div, ha, mul_div_cancel_right₀ _ hm.ne']
    simp
  calc
    _ ≤ ∏ i ∈ s, Real.exp (x i/m-1) := by
      apply prod_le_prod (fun i hi => div_nonneg (hx i hi) hm.le)
      intro i _
      linarith [Real.add_one_le_exp (x i/m-1)]
    _ = 1 := by rw [← Real.exp_sum, he, Real.exp_zero]

theorem posteriorAMGM {ι : Type*} (s : Finset ι) (x : ι → ℝ)
    (m : ℝ) (hm : 0 < m) (hx : ∀ i ∈ s, 0 ≤ x i)
    (ha : (∑ i ∈ s, x i) = s.card*m) (hs : 1 ≤ s.card) :
    (∏ i ∈ s, x i) / m^(s.card-1) ≤ m := by
  have he := normalizedProduct s x m hm hx ha
  rw [prod_div_distrib, prod_const, div_le_one (by positivity)] at he
  rw [div_le_iff₀ (by positivity), ← pow_succ', Nat.sub_add_cancel hs]
  exact he

theorem incidence {ι κ : Type*} (s : Finset ι) (t : Finset κ) (x : ι → κ → ℝ)
    (m : κ → ℝ) (hm : ∀ j ∈ t, 0 < m j)
    (hx : ∀ j ∈ t, ∀ i ∈ s, 0 ≤ x i j)
    (ha : ∀ j ∈ t, (∑ i ∈ s, x i j) = s.card*m j)
    (hs : 1 ≤ s.card) (ht : (∑ j ∈ t, m j) ≤ 1) :
    (∑ j ∈ t, (∏ i ∈ s, x i j)/(m j)^(s.card-1)) ≤ 1 :=
  (sum_le_sum (fun j hj => posteriorAMGM s (fun i => x i j) (m j)
    (hm j hj) (hx j hj) (ha j hj) hs)).trans ht

theorem posteriorRatio {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (h : (∑ i ∈ s, q i) ≤ 1) :
    (∑ i ∈ s, p i*(q i/p i)) ≤ 1 := by
  refine le_trans (le_of_eq (sum_congr rfl ?_)) h
  intro i hi
  have hx := hp i hi
  field_simp

theorem posteriorCost (b B y s z : ℝ) (hb : 1 ≤ b)
    (hy : B-s ≤ y) (hz : (b-1)*y-s ≤ z) :
    (b-1)*B-b*s ≤ z := by
  nlinarith [mul_le_mul_of_nonneg_left hy (show 0 ≤ b-1 by linarith)]

theorem localShortfall (z L a s : ℝ) (h : L-s ≤ z)
    (hz : z < a-2*s) : L < a-s := by linarith

theorem subsetContradiction {ι : Type*} (s : Finset ι) (L : ι → ℝ)
    (a d : ℝ) (hs : s.Nonempty)
    (ht : s.card*(a-d) ≤ ∑ i ∈ s, L i)
    (h : ∀ i ∈ s, L i < a-d) : False := by
  have hx : (∑ i ∈ s, L i) < ∑ _i ∈ s, (a-d) := sum_lt_sum_of_nonempty hs h
  simp only [sum_const, nsmul_eq_mul] at hx
  exact (not_lt_of_ge ht) hx

theorem subsetThreshold (b B s : ℝ) (hb : 0 < b) :
    b*((1-1/b)*B-s)=(b-1)*B-b*s := by field_simp

theorem badCount {ι : Type*} (s : Finset ι) (b : ℕ)
    (h : ∀ t ⊆ s, t.card = b → False) : s.card < b := by
  by_contra! hb
  obtain ⟨t, hts, ht⟩ := exists_subset_card_eq hb
  exact h t hts ht

theorem expectedFraction (a b k f : ℝ) (hk : 0 < k)
    (h : k*f ≤ b-1+k*a) : f ≤ (b-1)/k+a := by
  rw [← sub_le_iff_le_add, le_div_iff₀ hk]
  linarith

theorem placeSlits (d h k : ℝ) (hd : 0 ≤ d) (hh : 0 < h)
    (hk : k ≤ 1/(8*d+16*h)) : k*(2*d+4*h) ≤ 1/2 := by
  rw [le_div_iff₀ (by positivity)] at hk
  linarith

-- NS27–30. Two signed ranks, a public report and the one-shot information.
theorem rankCharge (B β z s r : ℝ)
    (h : β*B-2*s ≤ z) (hz : z ≤ r+s) : β*B ≤ r+3*s := by linarith

theorem signedTail (e r a b : ℝ) (ht : 0 < r) (h : a ≤ e+r*(b/r)) :
    a ≤ e+b := by rwa [mul_div_cancel₀ _ ht.ne'] at h

theorem conditionalList (z B r s β : ℝ) (hb : 0 < β)
    (h : β*B ≤ r+3*s) (hr : r ≤ β*z-3*s) : B ≤ z := by
  apply le_of_mul_le_mul_left _ hb
  linarith

theorem listCardinality {ι : Type*} (s : Finset ι) (p : ι → ℝ) (t : ℝ)
    (h : ∀ i ∈ s, t ≤ p i) (hp : (∑ i ∈ s, p i) ≤ 1) :
    s.card*t ≤ 1 := by
  simpa using le_trans (sum_le_sum h : (∑ _i ∈ s, t) ≤ ∑ i ∈ s, p i) hp

theorem publicScore (B x y l s R A : ℝ) (hx : x ≤ B+s)
    (hy : y-x ≤ R+s) (h : A ≤ l+y) : A ≤ l+B+R+2*s := by linarith

theorem signedRankProduct (A B r R l s β U : ℝ) (hb : 0 ≤ β) (hb' : β ≤ 1)
    (hs : 0 ≤ s) (h : 2*U-2*s ≤ A) (ha : A ≤ l+B+R+2*s)
    (hr : β*B ≤ r+3*s) :
    β*(2*U-2*s)-5*s ≤ r+β*(R+l) := by
  nlinarith [mul_le_mul_of_nonneg_left (h.trans ha) hb, mul_le_mul_of_nonneg_right hb' hs]

theorem publicBudget (U s γ ρ B l R : ℝ) (h : 2*U-2*s ≤ l+B+R+2*s)
    (hl : l ≤ γ*U+s) (hr : R ≤ ρ*U) :
    (2-γ-ρ)*U-5*s ≤ B := by linarith

theorem publicDensity (β γ ρ U B z s : ℝ) (hs : 0 ≤ s)
    (hb : 0 ≤ β) (hb' : β ≤ 1)
    (h : (2-γ-ρ)*U-5*s ≤ B) (hz : β*B-2*s ≤ z) :
    β*(2-γ-ρ)*U-7*s ≤ z := by
  nlinarith [mul_le_mul_of_nonneg_left h hb, mul_le_mul_of_nonneg_right hb' hs]

theorem meanCost (p e h z n : ℝ) (hn : n ≤ 1) (hp : 1-e ≤ p)
    (hh : 0 ≤ h) (hz : p*h-n ≤ z) : (1-e)*h-1 ≤ z := by
  nlinarith [mul_le_mul_of_nonneg_right hp hh]

-- NS31–33 and finite physical controls.
theorem flatTransport (v w b c : ℝ) : (v+c-b)-(w+c-b)=v-w := by ring

theorem flatExchange (v w : ℝ) : -w-(-v)=v-w := by ring

theorem publicProduct (p q : ℕ) : 1*q*p=p*q := by ring

theorem convolution (q a b z : ℝ) :
    1+a*((1+b*(q*z-1))-1)=1+(a*b)*(q*z-1) := by ring

theorem traceAxis (m l : ℕ) (e q : ℝ) :
    1+(q-1)*(1-e)^(m*l)=1+(q-1)*(1-e)^(l*m) := by rw [Nat.mul_comm]

theorem maxwellRatio : (4/3:ℝ)^3=64/27 := by norm_num

theorem twoRootGap (p q u v : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2=p*q*u*v*(u-v)^2 := by ring

theorem fluxRatio (a b : ℝ) (ha : 0 < a) (hb : 0 < b) (h : a ≠ b) :
    4*a*b/(a+b)^2 < 1 := by
  rw [div_lt_one (by positivity)]
  nlinarith [sq_pos_of_ne_zero (sub_ne_zero.mpr h)]


-- NS34–37. Ordered transport, the local frame and a partition bound.
theorem conjugacyTransport {G : Type*} [Group G] (b c v w : G) :
    (b⁻¹*v*c)*(b⁻¹*w*c)⁻¹=b⁻¹*(v*w⁻¹)*b := by simp [mul_assoc]

theorem reflectedProduct {G : Type*} [Group G] (v w : G) :
    w*v⁻¹=(v*w⁻¹)⁻¹ := by simp

theorem frameContinuation {G : Type*} [Group G] (g c : G) :
    g*c*(c⁻¹*g*c)⁻¹=c := by simp [mul_assoc]

theorem frameRightAction {G : Type*} [Group G] (v w g : G) :
    (v*g⁻¹)*(w*g⁻¹)⁻¹=v*w⁻¹ := by simp [mul_assoc]

theorem frameTransitive {G : Type*} [Group G] (v u : G) :
    v*(u⁻¹*v)⁻¹=u := by simp

theorem centralizerDifference {G : Type*} [Group G] (b c v w : G)
    (h : b*v=v*c) (h' : b*w=w*c) : b*(v*w⁻¹)=(v*w⁻¹)*b := by
  have hw : w⁻¹*b=c*w⁻¹ := by
    have hx := congrArg (fun t => w⁻¹*t*w⁻¹) h'
    simpa [mul_assoc] using hx
  rw [← mul_assoc, h, mul_assoc, mul_assoc v _ b, hw]

theorem classPrior (q s : ℝ) (hq : 0 < q) (hs : 0 < s) :
    (q/s)*(s/q)=1 := by field_simp

theorem projectionTrace (a x y : ℝ) :
    (1+(x-1)*a)-(1+(y-1)*a)=(x-y)*a := by ring

theorem partitionTerm (t k : ℝ) (ht : 0 < t) (hk : 0 < k) :
    1/(k*(Real.exp (t*k)-1)) ≤ 1/(t*k^2) := by
  have he : t*k ≤ Real.exp (t*k)-1 := by linarith [Real.add_one_le_exp (t*k)]
  apply one_div_le_one_div_of_le (by positivity)
  nlinarith [mul_le_mul_of_nonneg_left he hk.le]

theorem squareSeries (n : ℝ) (hn : 1 < n) :
    1/n^2 ≤ 1/(n-1)-1/n := by
  have hp : 0 < n-1 := by linarith
  have hn' : 0 < n := by linarith
  rw [div_sub_div _ _ hp.ne' hn'.ne']
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith

theorem partitionBound (t f : ℝ) (ht : 0 < t) (h : f*t^2=1) :
    t*f+2/t=3/t := by
  field_simp
  nlinarith

theorem factorialFloor (x f : ℝ) (hx : 0 ≤ x) (h : 2*x ≤ 3*f)
    : 4*x^2 ≤ 9*f^2 := by
  nlinarith [mul_nonneg (show 0 ≤ 3*f-2*x by linarith)
                         (show 0 ≤ 3*f+2*x by linarith)]


-- NS38–40. Counting fixed axes and commuting pairs.
theorem fixedAxes (n m : ℝ) (hm : 0 < m) :
    n/m*(m-1)=n*(1-1/m) := by field_simp

theorem commuteAxes (n m z : ℝ) (hm : 0 < m) :
    n/m*(z*(m-1))*(z*m)/2=n*z^2*(m-1)/2 := by field_simp

theorem classCount (n z t : ℝ) (hn : 0 < n) (hz : 0 < z) :
    (z*(n*z)+n*z^2*t/2)/(n*z)=z*(1+t/2) := by field_simp

theorem fourOrbits (a b c d t : ℝ)
    (ha : 1/2 ≤ a) (hb : 1/2 ≤ b) (hc : 1/2 ≤ c) (hd : 1/2 ≤ d)
    (ht : 0 < t) : 2-2*t < a+b+c+d := by linarith

theorem firstStabilizer (a b c : ℝ)
    (ha : a ≤ 1/3) (hb : b ≤ a) (hc : c ≤ b) : a+b+c ≤ 1 := by linarith

theorem secondStabilizer (b c : ℝ)
    (hb : b ≤ 1/4) (hc : c ≤ b) : 1/2+b+c ≤ 1 := by linarith

theorem thirdStabilizer (c : ℝ) (hc : c ≤ 1/6) : 1/2+1/3+c ≤ 1 := by linarith

theorem twoOrbitRatio (n : ℝ) : 1+((n-1)+(n-1))/2=n := by ring

theorem dihedralRatio (m : ℝ) (hm : 2 ≤ m) : 4*m/(m+3)<4 := by
  rw [div_lt_iff₀ (by linarith)]
  linarith

theorem threeRatios :
    (12:ℝ)/(1+(1+2+2)/2)=24/7 ∧ (24:ℝ)/(1+(1+2+3)/2)=6 ∧
    (60:ℝ)/(1+(1+2+4)/2)=40/3 := by norm_num

theorem subgroupStep (a b x y : ℝ) (hx : 0 < x) (hy : 0 < y)
    (h : a*y ≤ b*x) : a/x ≤ b/y := (div_le_div_iff₀ hx hy).mpr h

theorem subgroupPair (a b c : ℝ) (h : a ≤ b) (h' : b ≤ c) : a ≤ c := h.trans h'

theorem classMass {ι : Type*} (s : Finset ι) (c : ι → ℝ) (q : ℝ)
    (h : (∑ i ∈ s, c i)=q) : (∑ i ∈ s, c i/s.card)=q/s.card := by
  rw [← sum_div, h]

theorem wallExtension (x z t w c : ℝ) (h : x*t ≤ z)
    (hp : 0 < t) (hw : 0 < w) (h' : z*w ≤ c) : x ≤ c/(t*w) := by
  rw [le_div_iff₀ (mul_pos hp hw)]
  nlinarith [mul_le_mul_of_nonneg_right h hw.le]


-- NS41–44. The same report can be used at both conditional factorizations.
theorem afterReport (v a w z y : ℝ) :
    (v-w)-(a-z)+(y-z)=(v-a)+(y-w) := by ring

theorem afterReportTail (Z ZG T a b s : ℝ)
    (h : ZG-Z+T=a+b) (ha : -s ≤ a) (hb : -s ≤ b) :
    Z-2*s ≤ ZG+T := by linarith

theorem reportTwoRanks (Z ZG T r t s : ℝ)
    (h : Z-2*s ≤ ZG+T) (hr : ZG ≤ r+s) (ht : T ≤ t+s) :
    Z-4*s ≤ r+t := by linarith

theorem publicCells (Z r t C s : ℝ)
    (h : Z-4*s ≤ r+C) (hc : C ≤ t+s) :
    Z-t-5*s ≤ r := by linarith

theorem reportIdentity (L LG M T p q d β : ℝ)
    (h : L=LG+p-q) (ht : T=M-p-d) :
    T+β*L=M+β*LG-(1-β)*p-d-β*q := by rw [h, ht]; ring

theorem cancellationBill (p q d β s : ℝ) (hb : 0 ≤ β)
    (hb' : β ≤ 1) (hp : -s ≤ p) (hq : -s ≤ q) (hd : -s ≤ d) :
    -(1-β)*p-d-β*q ≤ 2*s := by
  nlinarith [mul_le_mul_of_nonneg_left hp (show 0 ≤ 1-β by linarith),
             mul_le_mul_of_nonneg_left hq hb]

theorem combinedPublicCost (r T β B L LG M e s : ℝ)
    (hr : β*B-5*s ≤ r+T) (h : T+β*L=M+β*LG+e) (he : e ≤ 2*s) :
    β*(B+L)-7*s ≤ r+M+β*LG := by linarith

theorem oneReport (r β B L LG M R c U s : ℝ)
    (hb : 0 ≤ β) (hb' : β ≤ 1) (hs : 0 ≤ s)
    (ha : 2*U-2*s ≤ B+L) (h : β*(B+L)-7*s ≤ r+M+β*LG)
    (hr : LG ≤ R+s) (hc : M ≤ c) :
    β*(2*U-2*s)-8*s ≤ r+β*R+c := by
  nlinarith [mul_le_mul_of_nonneg_left ha hb, mul_le_mul_of_nonneg_left hr hb,
             mul_le_mul_of_nonneg_right hb' hs]

theorem oneReportRank (r β R c Q U s : ℝ)
    (h : β*(2*U-2*s)-8*s ≤ r+β*R+c) (hc : c ≤ Q+s) :
    β*(2*U-2*s)-9*s ≤ r+β*R+Q := by linarith

#print axioms slitScale
#print axioms normalizeWalls
#print axioms dominateWalls
#print axioms eventCost
#print axioms probSquare
#print axioms weightedEvent
#print axioms seamBasis
#print axioms oddMass
#print axioms oddBound
#print axioms threeTimes
#print axioms traceError
#print axioms negativeTail
#print axioms positiveTail
#print axioms splitRemainder
#print axioms zeroCost
#print axioms resetCost
#print axioms absorbRoot
#print axioms resetInduction
#print axioms rankCut
#print axioms overlapIdentity
#print axioms halfShift
#print axioms squareHellinger
#print axioms posteriorMass
#print axioms longList
#print axioms centreGrid
#print axioms armLength
#print axioms phaseDivision
#print axioms phaseBound
#print axioms batchCut
#print axioms nextBatch
#print axioms lastBatch
#print axioms clipStep
#print axioms tiltError
#print axioms tiltCost
#print axioms contraction
#print axioms twoArms
#print axioms rescaledError
#print axioms badEndpoints
#print axioms fractionOfBad
#print axioms blockExponent
#print axioms unionExponent
#print axioms priorRank
#print axioms splitWeights
#print axioms posteriorSquare
#print axioms squaredEntry
#print axioms coordinateBound
#print axioms twoRows
#print axioms covarianceLoss
#print axioms normalization
#print axioms evenDecision
#print axioms classificationLoss
#print axioms normalizedHit
#print axioms fixedTarget
#print axioms normalizedProduct
#print axioms posteriorAMGM
#print axioms incidence
#print axioms posteriorRatio
#print axioms posteriorCost
#print axioms localShortfall
#print axioms subsetContradiction
#print axioms subsetThreshold
#print axioms badCount
#print axioms expectedFraction
#print axioms placeSlits
#print axioms rankCharge
#print axioms signedTail
#print axioms conditionalList
#print axioms listCardinality
#print axioms publicScore
#print axioms signedRankProduct
#print axioms publicBudget
#print axioms publicDensity
#print axioms meanCost
#print axioms flatTransport
#print axioms flatExchange
#print axioms publicProduct
#print axioms convolution
#print axioms traceAxis
#print axioms maxwellRatio
#print axioms twoRootGap
#print axioms fluxRatio
#print axioms conjugacyTransport
#print axioms reflectedProduct
#print axioms frameContinuation
#print axioms frameRightAction
#print axioms frameTransitive
#print axioms centralizerDifference
#print axioms classPrior
#print axioms projectionTrace
#print axioms partitionTerm
#print axioms squareSeries
#print axioms partitionBound
#print axioms factorialFloor
#print axioms fixedAxes
#print axioms commuteAxes
#print axioms classCount
#print axioms fourOrbits
#print axioms firstStabilizer
#print axioms secondStabilizer
#print axioms thirdStabilizer
#print axioms twoOrbitRatio
#print axioms dihedralRatio
#print axioms threeRatios
#print axioms subgroupStep
#print axioms subgroupPair
#print axioms classMass
#print axioms wallExtension
#print axioms afterReport
#print axioms afterReportTail
#print axioms reportTwoRanks
#print axioms publicCells
#print axioms reportIdentity
#print axioms cancellationBill
#print axioms combinedPublicCost
#print axioms oneReport
#print axioms oneReportRank

end Slit194
