import Mathlib.Analysis.Matrix.Order
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.Choose
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- GRD. Finite compression, interpolation, phase and trace lemmas.
   The analytic continuation, Hilbert space limits and Wilson geometry
   are proved on paper, not asserted in this file. -/
noncomputable section
namespace Grading259
open Finset
open scoped Classical

variable {ι κ τ G K : Type*}
variable {x y a b c e t : ℝ}

section Compression
variable [CommGroup G]

def Graded (g : ι → G) (d : G) (R : ι → ι → ℝ) : Prop :=
  ∀ i j, d * g i ≠ g j → R i j = 0

def matMul [Fintype ι] (R S : ι → ι → ℝ) (i j : ι) : ℝ :=
  ∑ k, R i k * S k j

theorem positiveSupport [Fintype ι] {R Q : ι → ι → ℝ}
    (hR : ∀ i j, 0 ≤ R i j) (hQ : ∀ i j, 0 ≤ Q i j)
    (hd : ∀ i, 0 < Q i i) {i j : ι} (h : matMul R Q i j = 0) :
    R i j = 0 := by
  have hz : R i j * Q j j = 0 :=
    (sum_eq_zero_iff_of_nonneg
      (s := univ) (f := fun k => R i k * Q k j)
      (fun k _ => mul_nonneg (hR i k) (hQ k j))).mp h j (mem_univ _)
  exact (mul_eq_zero.mp hz).resolve_right (hd j).ne'

theorem rightProjection [Fintype ι] {g : ι → G} {d : G} {R Q : ι → ι → ℝ}
    (hR : ∀ i j, 0 ≤ R i j) (hQ : ∀ i j, 0 ≤ Q i j)
    (hd : ∀ i, 0 < Q i i) (h : Graded g d (matMul R Q)) :
    Graded g d R :=
  fun i j hij => positiveSupport hR hQ hd (h i j hij)

theorem maskedGrade {g : ι → G} {d : G} {R F : ι → ι → ℝ}
    (h : Graded g d R) (hf : ∀ i j, 0 ≤ F i j ∧ F i j ≤ R i j) :
    Graded g d F := by
  intro i j hn
  exact le_antisymm ((hf i j).2.trans_eq (h i j hn)) (hf i j).1

theorem productGrade [Fintype ι] {g : ι → G} {d f : G} {R S : ι → ι → ℝ}
    (hR : Graded g d R) (hS : Graded g f S) :
    Graded g (d*f) (matMul R S) := by
  intro i j hij
  apply sum_eq_zero
  intro k _
  by_cases hk : d*g i = g k
  · have hkj : f*g k ≠ g j := by
      rw [← hk, ← mul_assoc, mul_comm f d]
      exact hij
    rw [hS k j hkj, mul_zero]
  · rw [hR i k hk, zero_mul]

theorem traceOff {g : ι → G} {d : G} {R : ι → ι → ℝ} (h : Graded g d R)
    (hd : d ≠ 1) (s : Finset ι) : ∑ i ∈ s, R i i = 0 := by
  apply sum_eq_zero
  intro i _
  apply h
  intro he
  apply hd
  exact mul_right_cancel (he.trans (one_mul _).symm)

theorem wordGrade [Fintype ι] {g : ι → G} (d : κ → G) (R : κ → ι → ι → ℝ)
    (h : ∀ k, Graded g (d k) (R k)) (B : ι → ι → ℝ)
    (hB : Graded g 1 B) (l : List κ) :
    Graded g (l.map d).prod (l.foldr (fun k T => matMul (R k) T) B) := by
  induction l with
  | nil => exact hB
  | cons k l ih =>
    simp only [List.foldr_cons, List.map_cons, List.prod_cons]
    exact productGrade (h k) ih

end Compression

section Mixed
variable [Field K]

/- Finite interpolation over any field, including a field of fractions of germs.
   Multiplicities are carried by the weights. -/
theorem productOfDifferences (s : Finset ι) (v : ι → κ → K) (w : ι → K)
    (hz : ∀ l : List κ, ∑ i ∈ s, w i * (l.map (v i)).prod = 0)
    (S : Finset τ) (k : τ → κ) (r : τ → K) (l : List κ) :
    ∑ i ∈ s, w i * (∏ j ∈ S, (v i (k j) - r j)) * (l.map (v i)).prod = 0 := by
  induction S using Finset.induction_on generalizing l with
  | empty => simpa using hz l
  | @insert j S hj ih =>
    have h₁ := ih (k j :: l)
    simp only [List.map_cons, List.prod_cons] at h₁
    have h₂ := congrArg₂ (fun x y : K => x-y) h₁ (congrArg (fun x : K => r j*x) (ih l))
    simp only [mul_zero, sub_zero, mul_sum, ← sum_sub_distrib] at h₂
    refine Eq.trans ?_ h₂
    apply sum_congr rfl
    intro i _
    rw [prod_insert hj]
    ring

theorem atomFromMoments [Nonempty κ] (s : Finset ι) (v : ι → κ → K) (w : ι → K)
    (hz : ∀ l : List κ, ∑ i ∈ s, w i * (l.map (v i)).prod = 0)
    (u : κ → K) :
    ∑ i ∈ s.filter (fun i => v i = u), w i = 0 := by
  let bad := s.filter (fun i => v i ≠ u)
  have sep : ∀ j, ∃ k, j ∈ bad → v j k ≠ u k := by
    intro j
    by_cases h : j ∈ bad
    · have hne := (mem_filter.mp h).2
      obtain ⟨k, hk⟩ := not_forall.mp (fun (h : ∀ k, v j k = u k) => hne (funext h))
      exact ⟨k, fun _ => hk⟩
    · exact ⟨Classical.arbitrary κ, fun h' => (h h').elim⟩
  choose k hk using sep
  let B := ∏ j ∈ bad, (u (k j) - v j (k j))
  have hB : B ≠ 0 := prod_ne_zero_iff.mpr (fun j hj => sub_ne_zero.mpr (hk j hj).symm)
  have h := productOfDifferences s v w hz bad k (fun j => v j (k j)) []
  simp only [List.map_nil, List.prod_nil, mul_one] at h
  have hmain : (∑ i ∈ s.filter (fun i => v i = u), w i) * B = 0 := by
    rw [sum_mul, sum_filter]
    refine Eq.trans ?_ h
    apply sum_congr rfl
    intro i hi
    by_cases hu : v i = u
    · simp [hu, B]
    · have hbad : i ∈ bad := mem_filter.mpr ⟨hi, hu⟩
      rw [if_neg hu, prod_eq_zero hbad (sub_self (v i (k i))), mul_zero]
  exact (mul_eq_zero.mp hmain).resolve_right hB

theorem repeatedCounts [Nonempty κ] [Fintype ι] [CharZero K]
    (v v' : ι → κ → K)
    (hm : ∀ l : List κ,
      ∑ i, (l.map (v i)).prod = ∑ i, (l.map (v' i)).prod)
    (u : κ → K) :
    (univ.filter (fun i => v i = u)).card =
      (univ.filter (fun i => v' i = u)).card := by
  let z : ι ⊕ ι → κ → K := Sum.elim v v'
  let w : ι ⊕ ι → K := Sum.elim (fun _ => 1) (fun _ => -1)
  have hz : ∀ l : List κ, ∑ i, w i * (l.map (z i)).prod = 0 := by
    intro l
    simp [Fintype.sum_sum_type, z, w, hm l]
  have h := atomFromMoments univ z w hz u
  rw [sum_filter, Fintype.sum_sum_type] at h
  simp only [z, w, Sum.elim_inl, Sum.elim_inr] at h
  rw [← sum_filter, ← sum_filter] at h
  simp at h
  exact_mod_cast eq_of_sub_eq_zero (show
    ((univ.filter (fun i => v i = u)).card : K) -
     ((univ.filter (fun i => v' i = u)).card : K) = 0 by simpa [sub_eq_add_neg] using h)

variable [CommGroup G]

def twist (χ : G →* K) (d : κ → G) (u : κ → K) : κ → K :=
  fun k => χ (d k) * u k

theorem twistProduct (χ : G →* K) (d : κ → G) (u : κ → K) (l : List κ) :
    (l.map (twist χ d u)).prod = χ (l.map d).prod * (l.map u).prod := by
  induction l with
  | nil => simp
  | cons k l h =>
    simp only [List.map_cons, List.prod_cons, h, map_mul]
    unfold twist
    ring

theorem twistedMoments (s : Finset ι) (χ : G →* K) (d : κ → G)
    (v : ι → κ → K)
    (hz : ∀ l : List κ, (l.map d).prod ≠ 1 → ∑ i ∈ s, (l.map (v i)).prod = 0)
    (l : List κ) :
    ∑ i ∈ s, (l.map (v i)).prod = ∑ i ∈ s, (l.map (twist χ d (v i))).prod := by
  simp only [twistProduct, ← mul_sum]
  by_cases h : (l.map d).prod = 1
  · rw [h, map_one, one_mul]
  · rw [hz l h, mul_zero]

theorem characterNonzero (χ : G →* K) (d : G) : χ d ≠ 0 := by
  intro h
  have he := map_mul χ d d⁻¹
  rw [mul_inv_cancel, map_one, h, zero_mul] at he
  exact one_ne_zero he

theorem twistInjective (χ : G →* K) (d : κ → G) :
    Function.Injective (twist χ d) := by
  intro u v h
  funext k
  exact mul_left_cancel₀ (characterNonzero χ (d k)) (congrFun h k)

theorem twistNonzero (χ : G →* K) (d : κ → G) {u : κ → K} (hu : u ≠ 0) :
    twist χ d u ≠ 0 := by
  intro h
  apply hu
  apply twistInjective χ d
  rw [h]
  funext k
  simp [twist]

theorem twistPairing [Nonempty κ] [Fintype ι] [CharZero K]
    (χ : G →* K) (d : κ → G) (v : ι → κ → K)
    (hz : ∀ l : List κ, (l.map d).prod ≠ 1 → ∑ i, (l.map (v i)).prod = 0)
    (hsep : ∀ i j, v i ≠ 0 → v i = v j → i = j) (i : ι) (hi : v i ≠ 0) :
    ∃! j, v j = twist χ d (v i) := by
  let u := twist χ d (v i)
  have hc := repeatedCounts v (fun j => twist χ d (v j))
    (twistedMoments univ χ d v hz) u
  have hpos : 0 < (univ.filter fun j => v j = u).card := by
    rw [hc]
    exact card_pos.mpr ⟨i, mem_filter.mpr ⟨mem_univ _, rfl⟩⟩
  obtain ⟨j, hj⟩ := card_pos.mp hpos
  have he := (mem_filter.mp hj).2
  refine ⟨j, he, ?_⟩
  intro k hk
  exact hsep k j (hk.symm ▸ twistNonzero χ d hi) (hk.trans he.symm)

/- This is the finite implication GRD3 + GRD12 → GRD15. The zero trace
   hypothesis is taken on all rows of C and the word moments on one P. -/
theorem gradedPermutation [Nonempty κ] [Fintype ι] [Fintype τ] [CharZero K]
    (χ : G →* K) (g : τ → G) (d : κ → G)
    (R : κ → τ → τ → ℝ) (B : τ → τ → ℝ) (v : ι → κ → K)
    (hR : ∀ k, Graded g (d k) (R k)) (hB : Graded g 1 B)
    (hz : ∀ l : List κ,
       (∑ i, l.foldr (fun k T => matMul (R k) T) B i i) = 0 →
       ∑ i, (l.map (v i)).prod = 0)
    (hsep : ∀ i j, v i ≠ 0 → v i = v j → i = j) :
    ∃ π : Equiv.Perm {i // v i ≠ 0}, ∀ i, v (π i).val = twist χ d (v i.val) := by
  have hm : ∀ l : List κ, (l.map d).prod ≠ 1 → ∑ i, (l.map (v i)).prod = 0 :=
    fun l hl => hz l (traceOff (wordGrade d R hR B hB l) hl univ)
  have hpair : ∀ i : {i // v i ≠ 0}, ∃ j : {i // v i ≠ 0},
      v j.val = twist χ d (v i.val) := by
    intro i
    obtain ⟨j, hj, _⟩ := twistPairing χ d v hm hsep i.val i.property
    have hne : v j ≠ 0 := by rw [hj]; exact twistNonzero χ d i.property
    exact ⟨⟨j, hne⟩, hj⟩
  choose f hf using hpair
  have hinj : Function.Injective f := by
    intro i j hij
    apply Subtype.ext
    apply hsep _ _ i.property
    apply twistInjective χ d
    rw [← hf i, ← hf j, hij]
  exact ⟨Equiv.ofBijective f (Finite.injective_iff_bijective.mp hinj), hf⟩

theorem productAction (χ ψ : G →* K) (d : κ → G) (v : ι → κ → K)
    (hsep : ∀ i j, v i ≠ 0 → v i = v j → i = j)
    (i j k l : ι) (hk : v k ≠ 0) (hj : v j = twist ψ d (v i))
    (h : v k = twist χ d (v j)) (hl : v l = twist (χ*ψ) d (v i)) :
    k = l := by
  apply hsep k l hk
  rw [h, hj, hl]
  funext a
  simp [twist, mul_assoc]

end Mixed

section Phase
variable [Field K] [StarRing K]

theorem sameOuter (u v : ι → K) (i : ι) (hi : u i ≠ 0)
    (h : ∀ k j, star (u k) * u j = star (v k) * v j) :
    ∃ c : K, c * star c = 1 ∧ ∀ j, v j = c * u j := by
  have h0 : star (u i) * u i ≠ 0 := mul_ne_zero (star_ne_zero.mpr hi) hi
  have hn : star (v i) ≠ 0 := by
    intro hz
    exact h0 ((h i i).trans (by rw [hz, zero_mul]))
  let c := star (u i) / star (v i)
  have hv : ∀ j, v j = c * u j := by
    intro j
    unfold c
    rw [div_mul_eq_mul_div, eq_div_iff hn, h i j, mul_comm]
  refine ⟨c, ?_, hv⟩
  have he := h i i
  rw [hv i, star_mul] at he
  apply mul_right_cancel₀ h0
  calc
    _ = star (u i) * star c * (c * u i) := by ring
    _ = _ := by rw [one_mul, ← he]

theorem mirrorSign (u v : ι → K) (σ : ι → ι) (i : ι) (hi : u i ≠ 0)
    {c : K} (hc : c * star c = 1) (h : ∀ j, v j = c * u j)
    (hu : u (σ i) = star (u i)) (hv : v (σ i) = star (v i)) :
    c = 1 ∨ c = -1 := by
  rw [h (σ i), h i, hu, star_mul, mul_comm (star (u i))] at hv
  have hr : c = star c := mul_right_cancel₀ (star_ne_zero.mpr hi) hv
  rw [← hr] at hc
  have he : (c-1)*(c+1) = 0 := by
    calc
      _ = c*c-1 := by ring
      _ = 0 := sub_eq_zero.mpr hc
  rcases mul_eq_zero.mp he with he | he
  · exact Or.inl (sub_eq_zero.mp he)
  · exact Or.inr (eq_neg_of_add_eq_zero_left he)

theorem orthogonalDisplacement (s : Finset ι) (u v χ : ι → K) {c : K}
    (hc : c ≠ 0) (hv : ∀ i ∈ s, v i = c * χ i * u i)
    (ho : ∑ i ∈ s, star (u i) * v i = 0) :
    ∑ i ∈ s, χ i * (star (u i) * u i) = 0 := by
  apply mul_left_cancel₀ hc
  rw [mul_zero, mul_sum, ← ho]
  refine sum_congr rfl ?_
  intro i hi
  rw [hv i hi]
  ring

theorem massInversion (s : Finset ι) (C : Finset τ) (χ : τ → G → K)
    (g : ι → G) (x : G) (w : ι → K) (a : τ → K) (N : K)
    (hf : ∀ h ∈ C, ∑ i ∈ s, χ h (g i) * w i = a h)
    (ho : ∀ i ∈ s,
      ∑ h ∈ C, star (χ h x) * χ h (g i) = if g i = x then N else 0) :
    N * (∑ i ∈ s.filter (fun i => g i = x), w i) =
      ∑ h ∈ C, star (χ h x) * a h := by
  calc
    _ = ∑ i ∈ s, (∑ h ∈ C, star (χ h x) * χ h (g i)) * w i := by
      rw [sum_filter, mul_sum]
      refine sum_congr rfl ?_
      intro i hi
      rw [ho i hi]
      by_cases he : g i = x <;> simp [he]
    _ = _ := by
      simp only [sum_mul]
      rw [sum_comm]
      refine sum_congr rfl ?_
      intro h hh
      rw [← hf h hh, mul_sum]
      exact sum_congr rfl (fun i _ => mul_assoc _ _ _)

end Phase

section Stabilizer
variable [CommGroup G] [Field K]

theorem constantOnCoset (χ : G →* K) (b x : G) :
    χ (b⁻¹*x) = 1 ↔ χ x = χ b := by
  constructor
  · intro h
    have he := map_mul χ b (b⁻¹*x)
    rwa [mul_inv_cancel_left, h, mul_one] at he
  · intro h
    rw [map_mul, h, ← map_mul, inv_mul_cancel, map_one]

theorem massOnCoset (s : Finset ι) (χ : G →* K) (g : ι → G) (b : G)
    (w : ι → K) (hm : ∑ i ∈ s, w i = 1)
    (h : ∀ i ∈ s, w i ≠ 0 → χ (b⁻¹*g i) = 1) :
    ∑ i ∈ s, χ (g i) * w i = χ b := by
  calc
    _ = ∑ i ∈ s, χ b * w i := by
      refine sum_congr rfl ?_
      intro i hi
      by_cases hw : w i = 0
      · rw [hw, mul_zero, mul_zero]
      · rw [(constantOnCoset _ _ _).mp (h i hi hw)]
    _ = _ := by rw [← mul_sum, hm, mul_one]

theorem centreSign (χ : G →* K) (g t : G) {s a b u v : K}
    (hv : v ≠ 0) (h : v = s * χ g * u) (ht : b * v = s * χ (t*g) * (a*u)) :
    b = χ t * a := by
  apply mul_right_cancel₀ hv
  rw [ht, h, map_mul]
  ring

theorem rebaseMirror (g b : G) :
    g⁻¹*b⁻¹ = (g*b⁻¹)⁻¹ ↔ b*b = 1 := by
  rw [mul_inv_rev, inv_inv, mul_comm b, mul_right_inj]
  constructor
  · intro h
    exact (congrArg (fun t => b*t) h.symm).trans (mul_inv_cancel b)
  · intro h
    exact mul_left_cancel ((mul_inv_cancel b).trans h.symm)

end Stabilizer

theorem centredBalance [Fintype ι] (π : Equiv.Perm ι) (ε : ι → ℝ)
    (h : ∀ i, ε (π i) = -ε i) : ∑ i, ε i = 0 := by
  have he := Equiv.sum_comp π ε
  simp only [h, sum_neg_distrib] at he
  linarith

theorem twoSidedLabels (i j k l : ℤ) :
    (-(-i), -(-i)-(i-j), (k-l)+l, l) = (i,j,k,l) := by
  simp only [Prod.mk.injEq]
  exact ⟨by ring, by ring, by ring, trivial⟩

section Bounds

theorem fourthLower (s : Finset ι) (z u : ι → ℝ) (hz : ∀ i ∈ s, 0 ≤ z i) :
    (∑ i ∈ s, z i * u i ^ 2)^2 ≤ (∑ i ∈ s, z i) * ∑ i ∈ s, z i * u i ^ 4 := by
  apply sum_sq_le_sum_mul_sum_of_sq_le_mul s hz
  · exact fun i hi => mul_nonneg (hz i hi) (by positivity)
  · intro i _
    exact le_of_eq (by ring)

theorem thirdLower {l r : ℝ} (hl : 0 ≤ l) (hr : 0 ≤ r)
    (h₁ : t^2 ≤ r*l) (h₂ : l^2 ≤ t*a) : l^3 ≤ r*a^2 := by
  rcases hl.eq_or_lt with h | h
  · rw [← h, zero_pow (by decide)]
    exact mul_nonneg hr (sq_nonneg _)
  apply le_of_mul_le_mul_left _ h
  calc
    l*l^3 = (l^2)^2 := by ring
    _ ≤ (t*a)^2 := pow_le_pow_left₀ (sq_nonneg _) h₂ 2
    _ ≤ (r*l)*a^2 := by rw [mul_pow]; exact mul_le_mul_of_nonneg_right h₁ (sq_nonneg _)
    _ = _ := by ring

theorem maskEstimate (s : Finset ι) (w f : ι → ℝ)
    (h : ∀ q : ι → ℝ, (∀ i, q i = 0 ∨ q i = 1) →
              |∑ i ∈ s, w i * q i * f i| ≤ e) :
    ∑ i ∈ s, w i * |f i| ≤ 2*e := by
  let q : ι → ℝ := fun i => if 0 ≤ f i then 1 else 0
  let q' : ι → ℝ := fun i => if 0 ≤ f i then 0 else 1
  have hp := (abs_le.mp (h q (fun i => by unfold q; split <;> simp))).2
  have hn := (abs_le.mp (h q' (fun i => by unfold q'; split <;> simp))).1
  calc
    _ = ∑ i ∈ s, w i * q i * f i - ∑ i ∈ s, w i * q' i * f i := by
      rw [← sum_sub_distrib]
      refine sum_congr rfl ?_
      intro i _
      by_cases hi : 0 ≤ f i
      · simp [q, q', hi, abs_of_nonneg hi]
      · simp [q, q', hi, abs_of_neg (lt_of_not_ge hi)]
    _ ≤ _ := by linarith

theorem degreeLeak (s : Finset ι) (u : ι → ℝ)
    (hu : ∀ i ∈ s, 0 ≤ u i) (hmax : ∀ i ∈ s, u i ≤ a) :
    (∑ i ∈ s, u i)^2 ≤ (s.card : ℝ) * ∑ i ∈ s, a * u i := by
  rw [sq, ← mul_sum, ← mul_assoc]
  apply mul_le_mul_of_nonneg_right _ (sum_nonneg hu)
  simpa using (sum_le_sum hmax)

theorem discardedPhases (hz : 0 < a) (h : |x| ≤ 2*a*y) :
    |x|^2 / a ≤ 4*a*y^2 := by
  apply (div_le_iff₀ hz).mpr
  exact le_trans (pow_le_pow_left₀ (abs_nonneg x) h 2) (le_of_eq (by ring))

end Bounds

section TraceStep
open Matrix
open scoped ComplexOrder
variable [Fintype ι] [DecidableEq ι]
variable {P : Matrix ι ι ℝ} {Q : Matrix ι ι ℂ}

theorem pathDomination (h : ∀ i j, ‖Q i j‖ ≤ P i j) (m : ℕ) (i j : ι) :
    ‖(Q^m) i j‖ ≤ (P^m) i j := by
  induction m generalizing i j with
  | zero =>
    rw [pow_zero, pow_zero, Matrix.one_apply, Matrix.one_apply]
    by_cases hij : i = j <;> simp [hij]
  | succ m ih =>
    rw [pow_succ', pow_succ', Matrix.mul_apply, Matrix.mul_apply]
    apply le_trans (norm_sum_le _ _)
    refine sum_le_sum ?_
    intro k _
    rw [norm_mul]
    exact mul_le_mul (h i k) (ih k j) (norm_nonneg _) ((norm_nonneg _).trans (h i k))

theorem pathDefect (h : ∀ i j, ‖Q i j‖ ≤ P i j) (m : ℕ) (i j : ι) :
    0 ≤ P i j * (P^m) j i - (Q i j * (Q^m) j i).re := by
  apply sub_nonneg.mpr
  refine (Complex.re_le_norm _).trans ?_
  rw [norm_mul]
  exact mul_le_mul (h i j) (pathDomination h m j i) (norm_nonneg _)
    ((norm_nonneg _).trans (h i j))

theorem diagonalDefect (hQ : Q.PosSemidef) (h : ∀ i j, ‖Q i j‖ ≤ P i j)
    (m : ℕ) (i : ι) :
    P i i * ((P^m) i i - ((Q^m) i i).re) ≤
      P i i * (P^m) i i - (Q i i * (Q^m) i i).re := by
  have hi : (Q i i).im = 0 := (Complex.nonneg_iff.mp hQ.diag_nonneg).2.symm
  have hj : 0 ≤ ((Q^m) i i).re := (Complex.nonneg_iff.mp (hQ.pow m).diag_nonneg).1
  rw [Complex.mul_re, hi, zero_mul, sub_zero, mul_sub]
  exact sub_le_sub_left (mul_le_mul_of_nonneg_right
    ((Complex.re_le_norm _).trans (h i i)) hj) _

theorem traceDefect (hQ : Q.PosSemidef) (h : ∀ i j, ‖Q i j‖ ≤ P i j)
    (m : ℕ) :
    ∑ i, P i i * ((P^m) i i - ((Q^m) i i).re) ≤
        (P^(m+1)).trace - (Q^(m+1)).trace.re := by
  simp only [pow_succ', Matrix.trace, Matrix.diag_apply, Matrix.mul_apply,
    Complex.re_sum, ← sum_sub_distrib]
  refine sum_le_sum ?_
  intro i _
  exact (diagonalDefect hQ h m i).trans
    (single_le_sum (f := fun j => P i j * (P^m) j i - (Q i j * (Q^m) j i).re)
      (fun j _ => pathDefect h m i j) (mem_univ i))

theorem vanishingColumn (hP : P.PosSemidef) {i : ι} (hi : P i i = 0) :
    ∀ j, P j i = 0 := by
  have hz := (hP.dotProduct_mulVec_zero_iff (Pi.single i 1)).mp (by
    simp [single_dotProduct, hi])
  intro j
  simpa [Matrix.mulVec_single_one] using congrFun hz j

/- Exact finite GRD31. In varying dimension this proof alone gives no
   uniform modulus since P i i may be arbitrarily small. -/
theorem finiteTraceStep (hP : P.PosSemidef) (hQ : Q.PosSemidef)
    (h : ∀ i j, ‖Q i j‖ ≤ P i j) (m : ℕ) (hm : 0 < m)
    (he : (P^(m+1)).trace = (Q^(m+1)).trace.re) :
    (P^m).trace = (Q^m).trace.re := by
  have hd (i : ι) : 0 ≤ (P^m) i i - ((Q^m) i i).re :=
    sub_nonneg.mpr ((Complex.re_le_norm _).trans (pathDomination h m i i))
  have hb := traceDefect hQ h m
  rw [he, sub_self] at hb
  have hzero := (sum_eq_zero_iff_of_nonneg
    (s := univ) (f := fun i => P i i * ((P^m) i i - ((Q^m) i i).re))
    (fun i _ => mul_nonneg hP.diag_nonneg (hd i))).mp
    (le_antisymm hb (sum_nonneg (fun i _ => mul_nonneg hP.diag_nonneg (hd i))))
  simp only [Matrix.trace, Matrix.diag_apply, Complex.re_sum]
  refine sum_congr rfl ?_
  intro i _
  rcases mul_eq_zero.mp (hzero i (mem_univ _)) with hp | heq
  · have hpi : (P^m) i i = 0 := by
      obtain ⟨n, rfl⟩ := Nat.exists_eq_succ_of_ne_zero hm.ne'
      rw [pow_succ, Matrix.mul_apply]
      exact sum_eq_zero (fun j _ => by rw [vanishingColumn hP hp j, mul_zero])
    have hqi : 0 ≤ ((Q^m) i i).re := (Complex.nonneg_iff.mp (hQ.pow m).diag_nonneg).1
    linarith [hd i]
  · exact sub_eq_zero.mp heq

end TraceStep

section Compactness

theorem neighbourhoodRatio (ha : 0 < a) (hb : b ≤ a) (hy : 0 ≤ y)
    (h : |a*x-b*y| ≤ a*e) : x-y ≤ e := by
  apply le_of_mul_le_mul_left _ ha
  rw [mul_sub]
  exact le_trans (sub_le_sub_left (mul_le_mul_of_nonneg_right hb hy) _)
    ((le_abs_self _).trans h)

theorem columnError (h : |x-y| ≤ e) (h' : |a-b| ≤ e)
    (hu : |y| ≤ t) (hv : |a| ≤ c) :
    |x*a-y*b| ≤ e*c+t*e := by
  calc
    _ = |(x-y)*a+y*(a-b)| := by ring_nf
    _ ≤ |(x-y)*a| + |y*(a-b)| := abs_add_le _ _
    _ ≤ _ := by
      rw [abs_mul, abs_mul]
      exact add_le_add (mul_le_mul h hv (abs_nonneg _) ((abs_nonneg _).trans h))
        (mul_le_mul hu h' (abs_nonneg _) ((abs_nonneg _).trans hu))

theorem traceTail (s : Finset ι) (p : ι → ℝ) (d j : ℕ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hu : ∀ i ∈ s, p i ≤ x)
    (hx : 0 ≤ x) (h : ∑ i ∈ s, p i ^ j ≤ t) :
    ∑ i ∈ s, p i ^ (d+j) ≤ x^d*t := by
  calc
    _ ≤ ∑ i ∈ s, x^d * p i^j := by
      apply sum_le_sum
      intro i hi
      rw [pow_add]
      exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (hp i hi) (hu i hi) d)
        (pow_nonneg (hp i hi) j)
    _ ≤ _ := by rw [← mul_sum]; exact mul_le_mul_of_nonneg_left h (pow_nonneg hx d)

theorem rankBound (s : Finset ι) (p : ι → ℝ) (h : ∀ i ∈ s, x ≤ p i)
    (hm : ∑ i ∈ s, p i ≤ 1) : (s.card : ℝ) * x ≤ 1 := by
  simpa using (sum_le_sum h).trans hm

theorem supToPowers (s : Finset ι) (p q : ι → ℝ) (d : ℕ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 ≤ q i)
    (h : ∀ i ∈ s, |p i - q i| ≤ x)
    (hx : 0 ≤ x) (h₁ : ∑ i ∈ s, p i ≤ 1) (h₂ : ∑ i ∈ s, q i ≤ 1) :
    ∑ i ∈ s, |p i - q i|^(d+1) ≤ x^d*2 := by
  apply traceTail s (fun i => |p i - q i|) d 1 (fun _ _ => abs_nonneg _) h hx
  calc
    _ ≤ ∑ i ∈ s, (p i + q i) := by
      apply sum_le_sum
      intro i hi
      simp only [pow_one]
      exact (abs_sub _ _).trans (by rw [abs_of_nonneg (hp i hi), abs_of_nonneg (hq i hi)])
    _ ≤ _ := by rw [sum_add_distrib]; linarith

/- Finite multiplicities from all moments of order at least two.
   The two arrays may even have different numbers of zero entries. -/
theorem positiveMultiplicity [Field K] [CharZero K] [Fintype ι] [Fintype κ]
    (f : ι → K) (g : κ → K)
    (hm : ∀ d : ℕ, ∑ i, f i^(2+d) = ∑ i, g i^(2+d))
    (u : K) (hu : u ≠ 0) :
    (univ.filter (fun i => f i = u)).card =
      (univ.filter (fun i => g i = u)).card := by
  let z : ι ⊕ κ → Unit → K := Sum.elim (fun i _ => f i) (fun i _ => g i)
  let w : ι ⊕ κ → K := Sum.elim (fun i => f i ^ 2) (fun i => -(g i ^ 2))
  have hp (l : List Unit) (a : K) :
      (l.map (fun _ => a)).prod = a^l.length := by
    simp
  have hz : ∀ l : List Unit, ∑ i, w i * (l.map (z i)).prod = 0 := by
    intro l
    simp only [Fintype.sum_sum_type, z, w, Sum.elim_inl, Sum.elim_inr, hp,
      neg_mul, sum_neg_distrib, ← pow_add, hm, add_neg_cancel]
  have h := atomFromMoments univ z w hz (fun _ => u)
  rw [sum_filter, Fintype.sum_sum_type] at h
  simp only [z, w, Sum.elim_inl, Sum.elim_inr, funext_iff, forall_const] at h
  rw [← sum_filter, ← sum_filter] at h
  have first : ∑ i ∈ univ.filter (fun i => f i = u), f i^2 =
      ∑ _i ∈ univ.filter (fun i => f i = u), u^2 :=
    sum_congr rfl (fun i hi => by rw [(mem_filter.mp hi).2])
  have second : ∑ i ∈ univ.filter (fun i => g i = u), -(g i^2) =
      ∑ _i ∈ univ.filter (fun i => g i = u), -(u^2) :=
    sum_congr rfl (fun i hi => by rw [(mem_filter.mp hi).2])
  rw [first, second] at h
  simp only [sum_const, nsmul_eq_mul, mul_neg, ← sub_eq_add_neg, ← sub_mul] at h
  exact_mod_cast sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_right (pow_ne_zero 2 hu))

end Compactness

theorem diffuseMass (ht : 0 ≤ t) (hu : t ≤ 1/2) :
    |(1+2*t)^2-(1+t)^2| + |(1-t)^2-(1+t)^2| + |(1-t)^2-(1-2*t)^2| = 8*t := by
  rw [abs_of_nonneg (show 0 ≤ (1+2*t)^2-(1+t)^2 by nlinarith),
      abs_of_nonpos (show (1-t)^2-(1+t)^2 ≤ 0 by nlinarith),
      abs_of_nonneg (show 0 ≤ (1-t)^2-(1-2*t)^2 by nlinarith)]
  ring

#print axioms positiveSupport
#print axioms rightProjection
#print axioms maskedGrade
#print axioms productGrade
#print axioms traceOff
#print axioms wordGrade
#print axioms productOfDifferences
#print axioms atomFromMoments
#print axioms repeatedCounts
#print axioms twistProduct
#print axioms twistedMoments
#print axioms characterNonzero
#print axioms twistInjective
#print axioms twistNonzero
#print axioms twistPairing
#print axioms gradedPermutation
#print axioms productAction
#print axioms sameOuter
#print axioms mirrorSign
#print axioms orthogonalDisplacement
#print axioms massInversion
#print axioms constantOnCoset
#print axioms massOnCoset
#print axioms centreSign
#print axioms rebaseMirror
#print axioms centredBalance
#print axioms twoSidedLabels
#print axioms fourthLower
#print axioms thirdLower
#print axioms maskEstimate
#print axioms degreeLeak
#print axioms discardedPhases
#print axioms pathDomination
#print axioms pathDefect
#print axioms diagonalDefect
#print axioms traceDefect
#print axioms vanishingColumn
#print axioms finiteTraceStep
#print axioms neighbourhoodRatio
#print axioms columnError
#print axioms traceTail
#print axioms rankBound
#print axioms supToPowers
#print axioms positiveMultiplicity
#print axioms diffuseMass

end Grading259
