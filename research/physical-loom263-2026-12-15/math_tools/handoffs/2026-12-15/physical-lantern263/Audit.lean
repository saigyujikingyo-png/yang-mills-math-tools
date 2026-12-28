import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp

/- Finite implications from support and the PSM zero-trace rule.
   No claim to formalize the Wilson geometry or the star limit. -/
noncomputable section
namespace Lantern263
open Finset
open scoped Classical

variable {ι κ σ ρ K : Type*}

section Bounds
variable {a b x y z u v c t L M : ℝ}

theorem binControl (hx : |x-y| ≤ t) (hc : 0 ≤ c) :
    |x*c-y*c| ≤ t*c := by
  rw [← sub_mul, abs_mul, abs_of_nonneg hc]
  exact mul_le_mul_of_nonneg_right hx hc

theorem binSum (s : Finset ι) (f g : ι → ℝ)
    (hf : ∀ i ∈ s, |f i| ≤ t * |g i|) :
    ∑ i ∈ s, (f i)^2 ≤ t^2 * ∑ i ∈ s, (g i)^2 := by
  rw [mul_sum]
  apply sum_le_sum
  intro i hi
  have h := pow_le_pow_left₀ (abs_nonneg (f i)) (hf i hi) 2
  simpa only [mul_pow, sq_abs] using h

theorem subspaceError (h : a^2+b^2 ≤ x^2+y^2)
    (hx : x^2 ≤ u) (hy : y^2 ≤ v) : a^2+b^2 ≤ u+v := by linarith

theorem mixError (h : |a-b| ≤ x) (h' : |b-c| ≤ y) :
    |a-c| ≤ x+y := by
  rw [abs_le] at h h' ⊢
  constructor <;> linarith

theorem classSelection (hx : 0 ≤ x) (hy : 0 ≤ y)
    (h : a ≤ b) (hx' : x ≤ a) (hy' : y ≤ a) :
    x*y ≤ a*b :=
  (mul_le_mul_of_nonneg_right hx' hy).trans
    (mul_le_mul_of_nonneg_left (hy'.trans h) (hx.trans hx'))

theorem gramControl (hf : 0 ≤ t) (hf' : t ≤ 1) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    0 ≤ x*t*y ∧ x*t*y ≤ x*y :=
  ⟨mul_nonneg (mul_nonneg hx hf) hy,
    mul_le_mul_of_nonneg_right (mul_le_of_le_one_right hx hf') hy⟩

theorem signedConjugation (h : a^2 = 1) :
    (a*x)*(a*y) = x*y := by
  calc
    _ = a^2 * (x*y) := by ring
    _ = _ := by rw [h, one_mul]

theorem sectionSquare (h : a*b=0) :
    (a+b)^2 = (a-b)^2 := by nlinarith

theorem capacityGap (ht : t > 0) (hx : 0 ≤ x)
    (h : t*x ≤ 0) : x = 0 := le_antisymm (nonpos_of_mul_nonpos_right h ht) hx

end Bounds

section PositiveBlocks
variable [Fintype ι]

def prodMat (A B : ι → ι → ℝ) (i j : ι) : ℝ := ∑ k, A i k * B k j
def diagSum (A : ι → ι → ℝ) : ℝ := ∑ i, A i i
def Supported (s : ι → ι → Prop) (A : ι → ι → ℝ) : Prop :=
  ∀ i j, ¬s i j → A i j = 0

theorem productNonnegative {A B : ι → ι → ℝ}
    (ha : ∀ i j, 0 ≤ A i j) (hb : ∀ i j, 0 ≤ B i j) (i j : ι) :
    0 ≤ prodMat A B i j := sum_nonneg fun k _ => mul_nonneg (ha i k) (hb k j)

theorem productStep {A B : ι → ι → ℝ}
    (ha : ∀ i j, 0 ≤ A i j) (hb : ∀ i j, 0 ≤ B i j)
    {i j k : ι} (hi : 0 < A i k) (hj : 0 < B k j) :
    0 < prodMat A B i j :=
  (mul_pos hi hj).trans_le
    (single_le_sum (f := fun r => A i r * B r j)
      (fun r _ => mul_nonneg (ha i r) (hb r j)) (mem_univ k))

theorem traceVanish {A B : ι → ι → ℝ}
    (ha : ∀ i j, 0 ≤ A i j) (hb : ∀ i j, 0 ≤ B i j)
    (hz : diagSum (prodMat A B) = 0) {i j : ι} (hij : 0 < B j i) :
    A i j = 0 := by
  have he : prodMat A B i i = 0 := (sum_eq_zero_iff_of_nonneg
    (s := univ) (f := fun t => prodMat A B t t)
    (fun t _ => productNonnegative ha hb t t)).mp hz i (mem_univ _)
  by_contra h
  exact (productStep ha hb (lt_of_le_of_ne (ha i j) (Ne.symm h)) hij).ne' he

omit [Fintype ι] in
theorem maskSupport {s : ι → ι → Prop} {A B : ι → ι → ℝ}
    (ha : Supported s A) (hb : ∀ i j, 0 ≤ B i j ∧ B i j ≤ A i j) :
    Supported s B := by
  intro i j h
  exact le_antisymm ((hb i j).2.trans_eq (ha i j h)) (hb i j).1

theorem supportProduct {s : ι → ι → Prop} {A B : ι → ι → ℝ}
    (hs : ∀ i j k, s i j → s j k → s i k)
    (ha : Supported s A) (hb : Supported s B) :
    Supported s (prodMat A B) := by
  intro i j h
  apply sum_eq_zero
  intro k _
  by_cases h' : s i k
  · rw [hb k j (fun hk => h (hs i k j h' hk)), mul_zero]
  · rw [ha i k h', zero_mul]

theorem supportWord {s : ι → ι → Prop} {B : ι → ι → ℝ} (R : κ → ι → ι → ℝ)
    (hs : ∀ i j k, s i j → s j k → s i k)
    (hr : ∀ t, Supported s (R t)) (hb : Supported s B) (l : List κ) :
    Supported s (l.foldr (fun t A => prodMat (R t) A) B) := by
  induction l with
  | nil => exact hb
  | cons k l ih => exact supportProduct hs (hr k) ih

theorem offTrace {s : ι → ι → Prop} {A B : ι → ι → ℝ}
    (ha : ∀ i j, s j i → A i j = 0) (hb : Supported s B) :
    diagSum (prodMat A B) = 0 := by
  apply sum_eq_zero
  intro i _
  apply sum_eq_zero
  intro j _
  by_cases h : s j i
  · rw [ha i j h, zero_mul]
  · rw [hb j i h, mul_zero]

theorem allContextTraces {s : ι → ι → Prop} {A B D : ι → ι → ℝ}
    (R : κ → ι → ι → ℝ) (hs : ∀ i j k, s i j → s j k → s i k)
    (hd : ∀ i j, 0 ≤ D i j) (hpos : ∀ i j, s i j → 0 < D i j)
    (ha : ∀ i j, 0 ≤ A i j) (hr : ∀ k, Supported s (R k)) (hb : Supported s B)
    (hz : diagSum (prodMat A D) = 0) (l : List κ) :
    diagSum (prodMat A (l.foldr (fun t W => prodMat (R t) W) B)) = 0 :=
  offTrace (s := s) (fun i j h => traceVanish ha hd hz (hpos j i h))
    (supportWord R hs hr hb l)

omit [Fintype ι] in
theorem diagonalCommutant {s : ι → ι → Prop} {A : ι → ι → ℝ} {r : ι → ℝ}
    (hs : ∀ i j, s i j → r i = r j) (ha : Supported s A) (i j : ι) :
    r i * A i j = A i j * r j := by
  by_cases h : s i j
  · rw [hs i j h, mul_comm]
  · rw [ha i j h, zero_mul, mul_zero]

theorem centerCriterion (D : ι → ι → ℝ) (p : ι → ι)
    (hd : ∀ i j, 0 ≤ D i j) :
    (∑ i, D i (p i)) = 0 ↔ ∀ i, D i (p i) = 0 := by
  simpa using (sum_eq_zero_iff_of_nonneg
    (s := univ) (f := fun i => D i (p i)) (fun i _ => hd i (p i)))

end PositiveBlocks

section Interpolation
variable [Field K]

/- Induction removes one unwanted value at a time. The weights may be
   elements of a fraction field of complex real-analytic germs. -/
theorem isolateValues (s : Finset σ) (v : σ → κ → K) (u : κ → K)
    (T : Finset σ) (w : σ → K)
    (hT : ∀ i ∈ s, v i ≠ u → i ∉ T → w i = 0)
    (hm : ∀ l : List κ, ∑ i ∈ s, w i * (l.map (v i)).prod = 0) :
    (∑ i ∈ s.filter (fun i => v i = u), w i) = 0 := by
  induction T using Finset.induction_on generalizing w with
  | empty =>
    have h := hm []
    simp only [List.map_nil, List.prod_nil, mul_one] at h
    rw [← h]
    apply sum_subset (filter_subset _ _)
    intro i hi hn
    exact hT _ hi (fun he => hn (mem_filter.mpr ⟨hi, he⟩)) (notMem_empty _)
  | @insert j T hj ih =>
    by_cases h : v j = u
    · apply ih w _ hm
      intro i hi hn ht
      have hne : i ≠ j := fun h' => hn (h' ▸ h)
      exact hT i hi hn (by simp [hne, ht])
    · obtain ⟨k, hk⟩ := not_forall.mp (fun h' : ∀ k, v j k = u k => h (funext h'))
      let w' := fun i => w i * (v i k - v j k)
      have hm' : ∀ l : List κ, ∑ i ∈ s, w' i * (l.map (v i)).prod = 0 := by
        intro l
        have h₁ := hm (k :: l)
        have h₂ := congrArg (fun a => v j k * a) (hm l)
        simp only [List.map_cons, List.prod_cons] at h₁
        have h₃ := congrArg₂ (fun a b : K => a-b) h₁ h₂
        simp only [mul_zero, sub_zero, mul_sum, ← sum_sub_distrib] at h₃
        refine Eq.trans ?_ h₃
        apply sum_congr rfl
        intro i _
        unfold w'
        ring
      have hT' : ∀ i ∈ s, v i ≠ u → i ∉ T → w' i = 0 := by
        intro i hi hn ht
        by_cases he : i = j
        · simp [he, w']
        · simp [w', hT i hi hn (by simp [he, ht])]
      have hw := ih w' hT' hm'
      apply (mul_eq_zero.mp (show (∑ i ∈ s.filter (fun i => v i = u), w i) *
          (u k - v j k) = 0 by
        rw [sum_mul]
        refine Eq.trans ?_ hw
        apply sum_congr rfl
        intro i hi
        simp only [w', (mem_filter.mp hi).2])).resolve_right (sub_ne_zero.mpr (Ne.symm hk))

theorem markedCancellation (s : Finset σ) (v : σ → κ → K) (u : κ → K)
    (w : σ → K) (a : κ) (ha : u a ≠ 0)
    (h : ∀ l : List κ, ∑ i ∈ s, w i * v i a * (l.map (v i)).prod = 0) :
    (∑ i ∈ s.filter (fun i => v i = u), w i) = 0 := by
  have h₀ := isolateValues s v u s (fun i => w i * v i a)
    (fun _ hi _ hn => (hn hi).elim) h
  have hz : (∑ i ∈ s.filter (fun i => v i = u), w i) * u a = 0 := by
    rw [sum_mul]
    refine Eq.trans ?_ h₀
    apply sum_congr rfl
    intro i hi
    rw [(mem_filter.mp hi).2]
  exact (mul_eq_zero.mp hz).resolve_right ha

theorem markedTraceRule [Fintype ι] (p : Finset σ) (v : σ → κ → K) (u : κ → K)
    (w : σ → K) (a : κ) (hu : u a ≠ 0)
    {s : ι → ι → Prop} {A D : ι → ι → ℝ} (R : κ → ι → ι → ℝ)
    (hs : ∀ i j k, s i j → s j k → s i k)
    (hd : ∀ i j, 0 ≤ D i j) (hpos : ∀ i j, s i j → 0 < D i j)
    (ha : ∀ i j, 0 ≤ A i j) (hr : ∀ k, Supported s (R k))
    (hz : diagSum (prodMat A D) = 0)
    (hPSM : ∀ l : List κ,
      diagSum (prodMat A (l.foldr (fun t B => prodMat (R t) B) (R a))) = 0 →
      ∑ i ∈ p, w i * v i a * (l.map (v i)).prod = 0) :
    (∑ i ∈ p.filter (fun i => v i = u), w i) = 0 :=
  markedCancellation p v u w a hu
    (fun l => hPSM l (allContextTraces R hs hd hpos ha hr (hr a) hz l))

theorem balancedSigns [CharZero K] (s : Finset σ) (b : σ → Prop)
    (h : (∑ i ∈ s, if b i then (1 : K) else -1) = 0) :
    (s.filter b).card = (s.filter fun i => ¬ b i).card := by
  have h' : ((s.filter b).card : K) - ((s.filter fun i => ¬ b i).card : K) = 0 := by
    have h₁ : ∀ d : Finset σ, (d.card : K) = ∑ _i ∈ d, (1 : K) :=
      fun d => by simp
    rw [h₁ (s.filter b), h₁ (s.filter (fun i => ¬ b i)),
        sum_filter, sum_filter, ← sum_sub_distrib]
    refine Eq.trans ?_ h
    apply sum_congr rfl
    intro i _
    by_cases hi : b i <;> simp [hi]
  exact_mod_cast sub_eq_zero.mp h'

end Interpolation

section Example
variable {p : ℝ}

theorem groupSize : ((p^2-1)*(p^2-p)) = (p-1)*(p*(p^2-1)) := by ring
theorem exceptionalCount : (p+1)*(p-1) = p^2-1 := by ring

theorem characterMoment : (p*(p^2-1)-p^2) + p^2 = p*(p^2-1) := by ring

theorem absoluteMoment (hp : 1 < p) :
    ((p*(p^2-1)-p^2) + p) / (p*(p^2-1)) = p/(p+1) := by
  have hp0 : p ≠ 0 := by linarith
  have hp1 : p+1 ≠ 0 := by linarith
  have hp2 : p^2-1 ≠ 0 := by nlinarith
  field_simp
  ring

theorem approximation (hp : 1 < p) :
    ((p-1)^2 + (p^2-1)) / (p*(p^2-1)) = 2/(p+1) := by
  have hp0 : p ≠ 0 := by linarith
  have hp1 : p+1 ≠ 0 := by linarith
  have hp2 : p^2-1 ≠ 0 := by nlinarith
  field_simp
  ring

theorem hiddenCoefficient (hp : 1 < p) :
    ((1-p)*(p+1)-(p^2-1)) / (p*(p^2-1)) = -2/p := by
  have hp0 : p ≠ 0 := by linarith
  have hp2 : p^2-1 ≠ 0 := by nlinarith
  field_simp
  ring

theorem noUniformBound (hp : 6 ≤ p) :
    p/16 ≤ ((p-3)/2)^3 * (4/p^2) := by
  have h0 : 0 < p^2 := by positivity
  rw [← mul_div_assoc, le_div_iff₀ h0]
  have hu : 0 ≤ p := by linarith
  have hv : p/4 ≤ (p-3)/2 := by linarith
  have hc := pow_le_pow_left₀ (show 0 ≤ p/4 by positivity) hv 3
  nlinarith

theorem parityOverlap (a b : ℝ) : (a+b)*(a-b) = a^2 - b^2 := by ring
theorem signedBias (a b : ℝ) : a^2-b^2 = (a-b)*(a+b) := by ring

end Example
section SignedAffine

/- For a real sign matrix J without zero entries, the twisted covariance
   identity forces the signs to agree at all fixed points. -/
theorem fixedPointProduct (g : ι → ι) (s : ι → ℝ) (J : ι → ι → ℝ)
    (hn : ∀ x y, J x y ≠ 0)
    (hc : ∀ x y, J (g x) (g y) = s x * s y * J x y)
    {i j : ι} (hi : g i = i) (hj : g j = j) : s i * s j = 1 := by
  have h := hc i j
  rw [hi, hj] at h
  apply mul_right_cancel₀ (hn i j)
  rw [one_mul]
  exact h.symm

theorem fixedTraceSquare (g : ι → ι) (s : ι → ℝ) (J : ι → ι → ℝ)
    (hn : ∀ x y, J x y ≠ 0)
    (hc : ∀ x y, J (g x) (g y) = s x * s y * J x y)
    (I : Finset ι) (hi : ∀ i ∈ I, g i = i) :
    (∑ i ∈ I, s i)^2 = (I.card : ℝ)^2 := by
  have h₁ : (I.card : ℝ) = ∑ _i ∈ I, (1 : ℝ) := by simp
  rw [h₁, sq, sq, sum_mul, sum_mul]
  apply sum_congr rfl
  intro i hii
  rw [mul_sum, mul_sum]
  apply sum_congr rfl
  intro j hjj
  rw [fixedPointProduct g s J hn hc (hi i hii) (hi j hjj), one_mul]

theorem rankSplit {N p q t : ℝ} (h : p+q=N) (h' : p-q=t) :
    p = (N+t)/2 ∧ q = (N-t)/2 := by constructor <;> linarith

theorem nonnegativeRows {f d : ℝ} (h : d^2=f^2) (hf : 0 ≤ f) :
    0 ≤ (f+d)/2 ∧ 0 ≤ (f-d)/2 ∧ ((f+d)/2)*((f-d)/2)=0 := by
  have hu : d ≤ f := by
    by_contra! hl
    nlinarith
  have hv : -f ≤ d := by
    by_contra! hl
    nlinarith
  refine ⟨by linarith, by linarith, ?_⟩
  nlinarith

theorem twoWallParity (f g d h : ℝ) :
    2*(((f+d)/2)*((g+h)/2) + ((f-d)/2)*((g-h)/2)) = f*g + d*h := by ring

theorem traceSquareMean (g : Finset ι) (F D : ι → ℝ)
    (hs : ∀ i ∈ g, F i ^ 2 = D i ^ 2)
    (h : (∑ i ∈ g, F i ^ 2) = 2 * (g.card : ℝ)) :
    (∑ i ∈ g, D i ^ 2) = 2 * (g.card : ℝ) :=
  (sum_congr rfl hs).symm.trans h

theorem commonTraceImpossible {s t x y a b c d r : ℝ}
    (hs : s ≠ t) (hx : x ≠ y) (hr : r ≠ 0)
    (h₁ : x*a-s*c=r) (h₂ : y*a-s*d=r)
    (h₃ : x*b-t*c=r) (h₄ : y*b-t*d=r) : False := by
  have hz : (s-t)*(x-y)*r = 0 := by
    calc
      _ = t*y*r - t*x*r - s*y*r + s*x*r := by ring
      _ = t*y*(x*a-s*c) - t*x*(y*a-s*d) - s*y*(x*b-t*c) + s*x*(y*b-t*d) := by
        rw [h₁, h₂, h₃, h₄]
      _ = 0 := by ring
  exact mul_ne_zero (mul_ne_zero (sub_ne_zero.mpr hs) (sub_ne_zero.mpr hx)) hr hz

end SignedAffine

section Separated

/- The analytic bounds and heat gap are inputs. These lemmas handle the
   covariance estimate and subtraction of the angular tail. -/
theorem crossingVariance {d a b x y z t c : ℝ}
    (hd : x+y-2*z ≤ d) (ha : t*a ≤ x) (hb : t*b ≤ y)
    (hz : |z| ≤ c*t^2) :
    t*(a+b)-2*c*t^2 ≤ d := by
  rw [abs_le] at hz
  nlinarith

theorem smallShift {x v c t : ℝ} (hc : c ≥ 0)
    (h : t*v - c*t^2 ≤ x) (ht : t = v/(2*(c+1))) :
    v^2/(4*(c+1)) ≤ x := by
  refine le_trans ?_ h
  rw [ht]
  have h0 : 0 < c+1 := by linarith
  field_simp
  nlinarith [sq_nonneg v]

theorem noSharedMark {a c : ℝ} (ha : 0 ≤ a) (hb : a ≤ 1)
    (hc : 0 ≤ c) (h : ∀ t : ℝ, 0 < t → t*(a*(1-a)) ≤ c*t^2) :
    a = 0 ∨ a = 1 := by
  by_contra! h'
  have h1 : 0 < a*(1-a) :=
    mul_pos (lt_of_le_of_ne ha (Ne.symm h'.1)) (sub_pos.mpr (lt_of_le_of_ne hb h'.2))
  let t := (a*(1-a))/(2*(c+1))
  have ht : 0 < t := div_pos h1 (by linarith)
  have hx := smallShift (x := 0) (v := a*(1-a)) hc
    (sub_nonpos.mpr (h t ht)) rfl
  exact (div_pos (pow_pos h1 2) (show 0 < 4*(c+1) by linarith)).not_ge hx

theorem angularTail {m b c t A : ℝ}
    (ha : 0 < A) (ht : 0 < t) (hc : 0 < c)
    (hs : b ≤ m/2) (h : c*t*(m-b) ≤ A*b + c*t*m/4) :
    c*t*m/(4*A) ≤ b := by
  apply (div_le_iff₀ (by positivity : 0 < 4*A)).mpr
  have h₁ := mul_le_mul_of_nonneg_left hs (mul_pos hc ht).le
  nlinarith

theorem covarianceTail {d b m c T r : ℝ} (hb : 0 < b) (hb' : b < 1)
    (hc : 0 ≤ c) (hT : 0 < T)
    (h : d^2 ≤ m*(b*(1-b))) (h' : c*m^2/T ≤ r) :
    c*d^4 / ((b*(1-b))^2*T) ≤ r := by
  have h0 := mul_pos hb (sub_pos.mpr hb')
  have hd := (div_le_iff₀ h0).mpr h
  have hs := pow_le_pow_left₀ (div_nonneg (sq_nonneg _) h0.le) hd 2
  have h4 : d^4 / (b*(1-b))^2 ≤ m^2 := by
    rw [div_pow, ← pow_mul] at hs
    exact hs
  have ht := div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left h4 hc) hT.le
  rw [← mul_div_assoc, div_div] at ht
  simpa only [mul_one] using ht.trans h'

theorem jumpWitness : (1:ℝ)/2 - (1/2)^2 = 1/4 := by norm_num

end Separated

#print axioms crossingVariance
#print axioms smallShift
#print axioms noSharedMark
#print axioms angularTail
#print axioms covarianceTail
#print axioms jumpWitness
#print axioms fixedPointProduct
#print axioms fixedTraceSquare
#print axioms rankSplit
#print axioms nonnegativeRows
#print axioms twoWallParity
#print axioms traceSquareMean
#print axioms commonTraceImpossible
#print axioms binControl
#print axioms binSum
#print axioms subspaceError
#print axioms mixError
#print axioms classSelection
#print axioms gramControl
#print axioms signedConjugation
#print axioms sectionSquare
#print axioms capacityGap
#print axioms productNonnegative
#print axioms productStep
#print axioms traceVanish
#print axioms maskSupport
#print axioms supportProduct
#print axioms supportWord
#print axioms offTrace
#print axioms allContextTraces
#print axioms diagonalCommutant
#print axioms centerCriterion
#print axioms isolateValues
#print axioms markedCancellation
#print axioms markedTraceRule
#print axioms balancedSigns
#print axioms groupSize
#print axioms exceptionalCount
#print axioms characterMoment
#print axioms absoluteMoment
#print axioms approximation
#print axioms hiddenCoefficient
#print axioms noUniformBound
#print axioms parityOverlap
#print axioms signedBias

end Lantern263
