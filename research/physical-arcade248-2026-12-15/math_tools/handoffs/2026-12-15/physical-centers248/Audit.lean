import Mathlib.Data.Real.Basic
import Mathlib.Data.Finset.Max
import Mathlib.Data.Fintype.Prod
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite and scalar checks. No axiomatization of fields, transfer spectra or limits. -/
noncomputable section
namespace Centers248

variable {a b c d e f g h i j k l m n p q r s t u v w x y z : ℝ}

/- A scalar part and a 3-vector in the quaternion multiplication rule. -/
def tripleRe (a b c x y z u v w l m n : ℝ) : ℝ :=
  (a*b-x*u-y*v-z*w)*c - (a*u+b*x+y*w-z*v)*l -
    (a*v+b*y+z*u-x*w)*m - (a*w+b*z+x*v-y*u)*n

def det3 (x y z u v w l m n : ℝ) : ℝ :=
  x*(v*n-w*m) + y*(w*l-u*n) + z*(u*m-v*l)

def probe (a x y z u v w l m n : ℝ) : ℝ :=
  a*(u*l+v*m+w*n)*det3 x y z u v w l m n

theorem trace_difference :
    tripleRe a c b x y z l m n u v w - tripleRe a b c x y z u v w l m n =
      2*det3 x y z u v w l m n := by
  unfold tripleRe det3
  ring

theorem time_odd :
    probe a (-x) (-y) (-z) u v w l m n = -probe a x y z u v w l m n := by
  unfold probe det3
  ring

theorem time_center :
    probe (-a) (-x) (-y) (-z) u v w l m n = probe a x y z u v w l m n := by
  unfold probe det3
  ring

theorem first_even :
    probe a x y z (-u) (-v) (-w) l m n = probe a x y z u v w l m n := by
  unfold probe det3
  ring

theorem second_even :
    probe a x y z u v w (-l) (-m) (-n) = probe a x y z u v w l m n := by
  unfold probe det3
  ring

theorem probe_point :
    probe (3/5) (4/5) 0 0 0 1 0 0 (3/5) (4/5) = 144/625 := by
  norm_num [probe, det3]

theorem probe_norm :
    (1/24:ℝ) * (5/8)^2 * (1/3-1/5) = 5/2304 := by norm_num

theorem spin_trace_first :
    (l*(z*m-y*n) + m*(x*n-z*l) + n*(y*l-x*m) : ℝ) = 0 := by ring

theorem spin_trace_second :
    (u*(y*w-z*v) + v*(z*u-x*w) + w*(x*v-y*u) : ℝ) = 0 := by ring

theorem magnetic_bound (h₁ : 0 ≤ a) (h₂ : 0 ≤ b) (h₃ : b ≤ c)
    (ht : a*c^2 ≤ t) : a*b^2 ≤ t := by
  have h : b^2 ≤ c^2 := by nlinarith
  exact (mul_le_mul_of_nonneg_left h h₁).trans ht

/- Orbit counts, projected heat defects, marked return tails. -/
theorem orbit_defect (hp : g = f+2*p) : (g-f)/2 = p := by linarith

theorem one_geometry (hn : 1 ≤ n) (hd : n ≤ d) (hb : d < 1) :
    False := by linarith

theorem moving_mass (h : u ≤ 2*b*n) (hb : 0 ≤ b) (hn : n ≤ d)
    (hs : z*p ≤ u+e) : z*p ≤ 2*b*d+e := by
  have := mul_le_mul_of_nonneg_left hn (show 0 ≤ 2*b by positivity)
  linarith

theorem weighted_cutoff (hr : 0 < r) (hs : r*a ≤ g) :
    a ≤ g/r := by
  rw [le_div_iff₀ hr]
  nlinarith

theorem fixed_tail (hr : 0 < r) (he : e ≤ b*c)
    (hd : x ≤ d+e/r) : x ≤ d + b*c/r := by
  exact hd.trans (add_le_add_right (div_le_div_of_nonneg_right he hr.le) d)

theorem graph_count (hv : 3*v ≤ 2*e) (hr : e ≤ v+b) : e ≤ 3*b := by linarith

theorem anchored_count (hv : 3*(v-1) ≤ 2*e) (hr : e ≤ v-1+b) :
    e ≤ 3*b := by linarith

theorem fresh_edges (hs : 19*a ≥ l) (hl : l ≥ 19*t) : t ≤ a := by linarith

/- Two-direction prediction. -/
theorem pair_gain (hs : p ≤ x) (ht : q ≤ y) (hp : p ≤ a) (hq : q ≤ a) :
    p+q-a ≤ min x y := by
  rw [le_min_iff]
  constructor <;> linarith

theorem pair_error (hs : p ≤ x) (ht : q ≤ y) (hp : p ≤ a) (hq : q ≤ b)
    (he : |a-b| ≤ e) : p+q-(a+b)/2 ≤ min x y+e/2 := by
  rcases le_total x y with h|h
  · rw [min_eq_left h]
    linarith [(abs_le.mp he).1]
  · rw [min_eq_right h]
    linarith [(abs_le.mp he).2]

theorem joint_square (hx : 0 ≤ x) (hy : 0 ≤ y) : min x y ^ 2 ≤ x*y := by
  rcases le_total x y with h|h
  · rw [min_eq_left h]
    nlinarith
  · rw [min_eq_right h]
    nlinarith

theorem gain_budget (h₁ : g ≤ v) (h₂ : v^2 ≤ e) (hg : 0 ≤ g) : g^2 ≤ e := by
  nlinarith

theorem recombine (h : z*q ≤ a+b*p) (hb : 0 ≤ b) (he : p ≤ e+v) :
    z*q ≤ a+b*(e+v) := by
  exact h.trans (add_le_add_right (mul_le_mul_of_nonneg_left he hb) a)

/- Open segment, swapping and the odd covariance test. -/
theorem swap_cost (he : a ≤ e) (hc : 0 ≤ c) (hb : b ≤ c*a + 2*v) :
    b ≤ c*e + 2*v := by
  exact hb.trans (add_le_add_left (mul_le_mul_of_nonneg_left he hc) _)

theorem disjoint_prediction (h : b ≤ e+t) (hc : p ≤ b) : p ≤ e+t := by linarith

theorem odd_average (h : x ≤ d ∧ -x ≤ d) (hs : |x-y| ≤ e)
    (ho : |x+y| ≤ e) : |x| ≤ min d e := by
  rw [le_min_iff, abs_le, abs_le]
  obtain ⟨h₁,h₂⟩ := abs_le.mp hs
  obtain ⟨h₃,h₄⟩ := abs_le.mp ho
  constructor <;> constructor <;> linarith [h.1,h.2]

theorem square_pair (x y : ℝ) : x*y ≤ (x^2+y^2)/2 := by nlinarith [sq_nonneg (x-y)]

theorem penalty (ht : 0 ≤ t) (hv : u^2 ≤ a-x^2) (hw : v^2 ≤ b-y^2)
    (hc : c ≤ x*y+t*u*v) :
    c-t*(a+b)/2 ≤ (1-t)*(x^2+y^2)/2 := by
  have h : 2*u*v ≤ a+b-x^2-y^2 := by nlinarith [sq_nonneg (u-v)]
  have h' := mul_le_mul_of_nonneg_left h ht
  nlinarith [sq_nonneg (x-y)]

theorem penalty_limit (ht : t < 1) (hs : x^2+y^2 ≤ 2*m)
    (hc : c-t*(a+b)/2 ≤ (1-t)*(x^2+y^2)/2) :
    (c-t*(a+b)/2)/(1-t) ≤ m := by
  rw [div_le_iff₀ (by linarith : 0 < 1-t)]
  nlinarith [mul_le_mul_of_nonneg_left hs (show 0 ≤ 1-t by linarith)]

theorem detect (ht : t < 1) :
    (m-t*(m+m)/2)/(1-t) = m := by
  have : 1-t ≠ 0 := by linarith
  field_simp
  ring

/- The row test for an oriented table with missing edges. -/
section Twins
variable {ι : Type*}
def Twin (a : ι → ι → ℤ) (i j : ι) : Prop :=
  a i j = 1 ∧ ∀ k : ι, k ≠ i → k ≠ j → a i k = a j k

theorem twin_next {a : ι → ι → ℤ} (ha : ∀ i j, a i j = -a j i)
    {i j k : ι} (hj : Twin a i j) (hk : Twin a i k) : j = k := by
  by_contra h
  have hj' : j ≠ i := by
    rintro rfl
    linarith [ha j j, hj.1]
  have hk' : k ≠ i := by
    rintro rfl
    linarith [ha k k, hk.1]
  linarith [ha j k, hj.1, hk.1, hj.2 k hk' (fun e => h e.symm), hk.2 j hj' h]

variable [Fintype ι]
def heightSet (a : ι → ι → ℤ) (i : ι) : Finset ι :=
  Finset.univ.filter (fun j => a i j = 1)

theorem twin_drop {a : ι → ι → ℤ} (ha : ∀ i j, a i j = -a j i)
    {i j : ι} (h : Twin a i j) : (heightSet a j).card < (heightSet a i).card := by
  apply Finset.card_lt_card
  constructor
  · intro k hk
    have h₁ := (Finset.mem_filter.mp hk).2
    have hk' : k ≠ i := by
      rintro rfl
      linarith [ha k j, h.1]
    have hk'' : k ≠ j := by
      rintro rfl
      linarith [ha k k]
    exact Finset.mem_filter.mpr ⟨Finset.mem_univ _, (h.2 k hk' hk'').trans h₁⟩
  · intro hsub
    have hj : j ∈ heightSet a i := Finset.mem_filter.mpr ⟨Finset.mem_univ _, h.1⟩
    have := (Finset.mem_filter.mp (hsub hj)).2
    linarith [ha j j]

theorem twin_count [Nonempty ι] {a : ι → ι → ℤ} (ha : ∀ i j, a i j = -a j i)
    (S : Finset (ι × ι)) (h : ∀ p ∈ S, Twin a p.1 p.2) :
    S.card < Fintype.card ι := by
  classical
  have inj : Set.InjOn Prod.fst (↑S : Set (ι × ι)) := by
    rintro ⟨i,j⟩ h₁ ⟨k,l⟩ h₂ e
    change i = k at e
    subst k
    exact Prod.ext rfl (twin_next ha (h _ h₁) (h _ h₂))
  rw [← Finset.card_image_of_injOn inj, ← Finset.card_univ]
  apply Finset.card_lt_card
  refine ⟨Finset.subset_univ _, ?_⟩
  intro hsub
  obtain ⟨i,hi,hmin⟩ := Finset.exists_min_image (Finset.univ : Finset ι)
      (fun k => (heightSet a k).card) Finset.univ_nonempty
  obtain ⟨⟨k,l⟩,hkl,hki⟩ := Finset.mem_image.mp (hsub hi)
  change k = i at hki
  subst k
  exact (not_lt_of_ge (hmin l (Finset.mem_univ l))) (twin_drop ha (h _ hkl))
end Twins

theorem twin_density (hm : 0 ≤ m) (ha : a ≤ 2*(m+1)) :
    a / ((m+2)*(m+1)) ≤ 2/(m+2) := by
  rw [div_le_div_iff₀ (by positivity : 0 < (m+2)*(m+1)) (by positivity : 0 < m+2)]
  nlinarith [mul_le_mul_of_nonneg_left ha (show 0 ≤ m+2 by positivity)]

theorem hash_collision (hq' : q ≤ 1) (h : c ≤ 1-d+a) :
    c + (1-c)*q ≤ 1-(1-q)*(d-a) := by
  nlinarith [mul_le_mul_of_nonneg_left h (show 0 ≤ 1-q by linarith)]

theorem balanced_bit (h : x^2 + (1-x)^2 ≤ c) : (1-c)/2 ≤ x*(1-x) := by
  nlinarith

theorem long_alphabet (h : c ≤ 1-(1-q)*(1-p)+e) (hp : 0 ≤ p) (hq : 0 ≤ q) :
    c ≤ q+p+e := by nlinarith

theorem code_block (ht : 0 ≤ t) (h₁ : a*b ≤ (a^2+b^2)/2)
    (h₂ : u*v ≤ (u^2+v^2)/2) (h₃ : c ≤ a*b+t*u*v) :
    c ≤ (a^2+b^2+t*(u^2+v^2))/2 := by nlinarith

theorem projection_rank (hn : 0 < n) (ha : a^2 ≤ n*c)
    (hd : 1 ≤ a+r) : 1/n ≤ c+2*r/n := by
  rw [div_le_iff₀ hn]
  have h : 2*r = 2*r/n*n := by field_simp
  nlinarith [sq_nonneg (1-a)]

theorem spectral_cost (hn : 1 ≤ n) (hr : 0 ≤ r) (ha : 1/n ≤ c+2*r/n) :
    1/n ≤ c+2*r := by
  have hn' : 0 < n := by linarith
  have h : 2*r/n ≤ 2*r := by
    rw [div_le_iff₀ hn']
    nlinarith
  linarith

theorem conditional_gate (h : u ≤ 1-m) (hx : x ≤ u) : m ≤ 1-x := by linarith

theorem finite_sum_gate {ι : Type*} (s : Finset ι) (a b f : ι → ℝ)
    (h : ∀ i ∈ s, f i ≤ a i + b i) :
    ∑ i ∈ s, f i ≤ ∑ i ∈ s, a i + ∑ i ∈ s, b i := by
  rw [← Finset.sum_add_distrib]
  exact Finset.sum_le_sum h

/- Conditional replicas on the complement of n time strips. -/
theorem replica_distinct (hp : 0 ≤ p+q) (hq : p+q ≤ 1) :
    (p+q)/2-(p-q)^2/2 ≤ 1-p^2-q^2-(1-p-q)^2 := by
  nlinarith [mul_nonneg hp (show 0 ≤ 1-(p+q) by linarith)]

theorem replica_swap (hz : z ≤ 2*e+a+b) (hb : b ≤ t*(2*e)) :
    z-2*(1+t)*e ≤ a := by linarith

theorem replica_overlap (hv : 0 ≤ v) (hg : (1-v)^2 ≤ (1+v)*g) :
    1-g ≤ 3*v := by
  apply le_of_mul_le_mul_left _ (by positivity : 0 < 1+v)
  nlinarith [sq_nonneg v]

theorem replica_dominated (hd : 0 < d) (hc : 0 < c)
    (ha : m/2 ≤ a+2*e+d) (hb : d*a ≤ c^2*b) :
    d*(m/2-2*e-d)/c^2 ≤ b := by
  rw [div_le_iff₀ (by positivity : 0 < c^2)]
  nlinarith [mul_le_mul_of_nonneg_left ha hd.le]

theorem replica_width (hn : 0 < n) (hh : 0 < h) (ha : 0 ≤ a)
    (hn' : n*h ≤ 2+h) (hb : a ≤ n*b) :
    a/(2+h) ≤ b/h := by
  have h₁ : a/(2+h) ≤ a/(n*h) := by
    rw [div_le_div_iff₀ (by positivity : 0 < 2+h) (by positivity : 0 < n*h)]
    exact mul_le_mul_of_nonneg_left hn' ha
  apply h₁.trans
  rw [div_le_div_iff₀ (by positivity : 0 < n*h) hh]
  nlinarith [mul_le_mul_of_nonneg_right hb hh.le]

/- Real two-arm polar decomposition, paired eigenvalues and fourth powers. -/
theorem polar_defect {ι : Type*} (s : Finset ι) (w a b : ι → ℝ)
    (eq : ∑ i ∈ s, w i * (a i)^2 = ∑ i ∈ s, w i * (b i)^2) :
    ∑ i ∈ s, w i * (a i - b i)^2 =
      2*((∑ i ∈ s, w i * (a i)^2) - ∑ i ∈ s, w i * a i * b i) := by
  calc
    _ = ∑ i ∈ s, ((w i*(a i)^2+w i*(b i)^2) - 2*(w i*a i*b i)) := by
      refine Finset.sum_congr rfl (fun i _ => ?_)
      ring
    _ = _ := by rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, eq]; ring

theorem pair_fit : (x-y)^2/2 ≤ (x-z)^2+(y-z)^2 := by
  nlinarith [sq_nonneg (x+y-2*z)]

theorem projected_unit (hx : 0 ≤ x) (ht : x ≤ 1) :
    2-2*x ≤ 2*(1-x^2) := by nlinarith

theorem polar_gap (ht : t < 1) (ha : a ≤ b)
    (hb : b ≤ 1-d+t*d) : d ≤ (1-a)/(1-t) := by
  rw [le_div_iff₀ (by linarith : 0 < 1-t)]
  nlinarith

theorem fourth_cost (ha : 0 ≤ a) (hb : 0 ≤ b) (ha' : a ≤ 4*t*d)
    (hb' : b ≤ 4*t*d) (hw : w ≤ a^2+b^2/2) : w ≤ 24*t^2*d^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr ha') (show 0 ≤ 4*t*d+a by linarith),
    mul_nonneg (sub_nonneg.mpr hb') (show 0 ≤ 4*t*d+b by linarith)]

theorem polar_reverse (ha : a ≤ 1) (hd : 0 ≤ d) (hb : a*(1-d) ≤ b)
    (he : e=b-f) : 1-f ≤ 1-a+d+e := by nlinarith

theorem polar_contraction (hr : 0 ≤ r) (hb : r*b < 1)
    (hx : (1-r)*t+r*u ≤ x) (hu : b*x ≤ u) :
    (1-r)*t/(1-r*b) ≤ x := by
  rw [div_le_iff₀ (by linarith : 0 < 1-r*b)]
  nlinarith [mul_le_mul_of_nonneg_left hu hr]

theorem schur_bound (hx : x ≤ t) (hy : y ≤ t)
    (hz : 2*z ≤ x+y) (ha : a ≤ x+y+2*z) : a ≤ 4*t := by linarith

theorem schur_escape (hx : 4*x^2 ≤ a) (ha : a ≤ 4*b) (hb : b ≤ 2*t*d) :
    x^2 ≤ 2*t*d := by linarith

#print axioms trace_difference
#print axioms time_odd
#print axioms time_center
#print axioms first_even
#print axioms second_even
#print axioms probe_point
#print axioms probe_norm
#print axioms spin_trace_first
#print axioms spin_trace_second
#print axioms magnetic_bound
#print axioms orbit_defect
#print axioms one_geometry
#print axioms moving_mass
#print axioms weighted_cutoff
#print axioms fixed_tail
#print axioms graph_count
#print axioms anchored_count
#print axioms fresh_edges
#print axioms pair_gain
#print axioms pair_error
#print axioms joint_square
#print axioms gain_budget
#print axioms recombine
#print axioms swap_cost
#print axioms disjoint_prediction
#print axioms odd_average
#print axioms square_pair
#print axioms penalty
#print axioms penalty_limit
#print axioms detect
#print axioms twin_next
#print axioms twin_drop
#print axioms twin_count
#print axioms twin_density
#print axioms hash_collision
#print axioms balanced_bit
#print axioms long_alphabet
#print axioms code_block
#print axioms projection_rank
#print axioms spectral_cost
#print axioms conditional_gate
#print axioms finite_sum_gate
#print axioms replica_distinct
#print axioms replica_swap
#print axioms replica_overlap
#print axioms replica_dominated
#print axioms replica_width
#print axioms polar_defect
#print axioms pair_fit
#print axioms projected_unit
#print axioms polar_gap
#print axioms fourth_cost
#print axioms polar_reverse
#print axioms polar_contraction
#print axioms schur_bound
#print axioms schur_escape

end Centers248
