import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

noncomputable section
namespace Flux297

open Real

/- Algebraic certificates for the clipped comparisons. All log densities
   and errors appear as arguments. No asymptotic or Wilson assumptions are
   asserted by this file. -/

def cut (a x : ℝ) := min a (max x 0)

theorem cut_nonneg {a : ℝ} (ha : 0 ≤ a) (x : ℝ) : 0 ≤ cut a x :=
  le_min ha (le_max_right _ _)

theorem cut_le (a x : ℝ) : cut a x ≤ a := min_le_left _ _

theorem cut_pos_le (a x : ℝ) : cut a x ≤ max x 0 := min_le_right _ _

theorem cut_mono (a : ℝ) {x y : ℝ} (h : x ≤ y) :
    cut a x ≤ cut a y := min_le_min_left _ (max_le_max_right _ h)

theorem cut_cap_mono {a b : ℝ} (h : a ≤ b) (x : ℝ) :
    cut a x ≤ cut b x := min_le_min_right _ h

theorem cut_as (a x : ℝ) (h : max x 0 ≤ a) : cut a x = max x 0 :=
  min_eq_right h

theorem cut_cost (a x : ℝ) : 0 ≤ max x 0 - cut a x :=
  sub_nonneg.mpr (cut_pos_le _ _)

theorem cut_sub (a x y : ℝ) (ha : 0 ≤ a) :
    cut a (x+y) ≤ cut a x + cut a y := by
  by_cases hx : max x 0 ≤ a
  · by_cases hy : max y 0 ≤ a
    · rw [cut_as a x hx, cut_as a y hy]
      exact le_trans (cut_pos_le a _) (max_le (add_le_add (le_max_left _ _) (le_max_left _ _))
        (add_nonneg (le_max_right _ _) (le_max_right _ _)))
    · have h : cut a y = a := min_eq_left (le_of_not_ge hy)
      rw [h]
      exact le_trans (cut_le _ _) (le_add_of_nonneg_left (cut_nonneg ha _))
  · have h : cut a x = a := min_eq_left (le_of_not_ge hx)
    rw [h]
    exact le_trans (cut_le _ _) (le_add_of_nonneg_right (cut_nonneg ha _))

theorem cut_change (a x t : ℝ) (ha : 0 ≤ a) :
    cut a (x+t) ≤ cut a x + max t 0 :=
  le_trans (cut_sub a x t ha) (add_le_add_right (cut_pos_le _ _) _)

theorem cut_exchange (a x y : ℝ) (ha : 0 ≤ a) :
    cut a x ≤ cut a (min x y) + max (x-y) 0 := by
  rcases le_total x y with h|h
  · rw [min_eq_left h]; exact le_add_of_nonneg_right (le_max_right _ _)
  · rw [min_eq_right h]
    convert cut_change a y (x-y) ha using 2
    ring_nf

theorem cut_double (a x : ℝ) : cut (2*a) x ≤ 2 * cut a x := by
  by_cases h : max x 0 ≤ a
  · rw [cut_as _ _ h]
    linarith [cut_pos_le (2*a) x, le_max_right x (0:ℝ)]
  · have e : cut a x = a := min_eq_left (le_of_not_ge h)
    rw [e]; exact cut_le _ _

theorem cut_higher (a x t : ℝ) (ht : 1 ≤ t) :
    cut (t*a) x ≤ t * cut a x := by
  by_cases h : max x 0 ≤ a
  · rw [cut_as _ _ h]
    exact le_trans (cut_pos_le _ _) (le_mul_of_one_le_left (le_max_right _ _) ht)
  · have e : cut a x = a := min_eq_left (le_of_not_ge h)
    rw [e]; exact cut_le _ _

theorem subadd_many {ι : Type*} (s : Finset ι) (a : ℝ) (ha : 0 ≤ a) (x : ι → ℝ) :
    cut a (∑ i ∈ s, x i) ≤ ∑ i ∈ s, cut a (x i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [cut, min_eq_right ha]
  | @insert v s hv ih =>
    rw [Finset.sum_insert hv, Finset.sum_insert hv]
    exact le_trans (cut_sub a _ _ ha) (add_le_add_right ih _)

theorem covered (b count affected : ℝ) (hb : 0 ≤ b) (h : affected ≤ 2*count) :
    affected*b ≤ count*(2*b) := by
  nlinarith

theorem saturated_add (a x t : ℝ) (ha : 0 ≤ a) (ht : 0 ≤ t) :
    min a (x+t) ≤ cut a x + t := by
  exact le_trans (min_le_min_left _ (le_max_left _ (0:ℝ)))
    (le_trans (cut_change a x t ha) (by rw [max_eq_left ht]))

theorem one_side {r t e w a : ℝ} (hr : r ≤ a) (h : r ≤ t+e+w)
    (he : 0 ≤ e) (hw : 0 ≤ w) :
    r ≤ cut a t + e + w := by
  by_cases hu : a ≤ max t 0
  · unfold cut; rw [min_eq_left hu]; linarith
  · rw [cut_as a t (le_of_not_ge hu)]
    linarith [le_max_left t (0:ℝ)]

theorem both_sides (s x y u v e t a : ℝ)
    (hx : x ≤ t + u + a) (hy : y ≤ t + v + a)
    (hs : s ≤ x + y + e) :
    s ≤ e + (u+v) + 2*t + 2*a := by linarith

theorem split_children (s x y e t : ℝ)
    (h : s ≤ e + x + t) (h' : x ≤ 2*e) (ht : t ≤ 2*y) :
    s ≤ 3*e + 2*y := by linarith

theorem parity_cost (s e f t h a : ℝ) (hp : 0 ≤ h)
    (hh : s ≤ e+f+h*t+a) (ht : t ≤ 2*a) :
    s ≤ e+f+(1+2*h)*a := by nlinarith

theorem chain_old (a b d e f : ℝ) (h : a = b + d - e - f) :
    a ≤ b + d + max (-e) 0 + max (-f) 0 := by
  linarith [le_max_left (-e) (0:ℝ),le_max_left (-f) (0:ℝ)]

theorem right_wall (joint left right r p q : ℝ)
    (h : joint = left + right - r - p - q) :
    joint ≤ left + right + max (-r) 0 + max (-p) 0 + max (-q) 0 := by
  linarith [le_max_left (-r) (0:ℝ),le_max_left (-p) (0:ℝ),le_max_left (-q) (0:ℝ)]

theorem right_neg (d v t a : ℝ) (ha : 0 ≤ a) (h : t = d - v) :
    cut a t ≤ cut a d + max (-v) 0 := by
  rw [h, sub_eq_add_neg]; exact cut_change _ _ _ ha

theorem whole_chain (j t x r y : ℝ)
    (ht : t = j + r) (hr : r = x - y) : t + y = j + x := by linarith

theorem odd_even_log (ij i j top bot : ℝ)
    (h : top = (ij-i)+(ij-j)) (g : bot = ij-i-j) :
    top = ij + bot := by linarith

theorem whole_budget (j t a s b e : ℝ)
    (h : 4*t ≤ j + 3*a + e) (g : a ≤ s + 2*b) :
    t ≤ j/4 + (3:ℝ)/4*(s+2*b)+e/4 := by linarith

theorem two_cells (x y z j t e f : ℝ)
    (h : x ≤ j/4+e) (g : y ≤ j/4+t) (k : z ≤ j/4+f) :
    x+y+z ≤ 3*j/4+(e+t+f) := by linarith

theorem grid_gap (m t x y : ℝ) (h : m*(t-x) ≥ t-y)
    (h' : y ≤ 3*t/4) : m*(t-x) ≥ t/4 := by linarith

theorem one_cut_cost (e v a : ℝ) (ha : 0 ≤ a) :
    cut a (e-v) ≤ cut a e + cut a (-v) := cut_sub _ _ _ ha


theorem rare_flip (p : ℝ) : 1 - (1-p)^3 = p*(3 - 3*p + p^2) := by ring

theorem sharp_linear {p : ℝ} (hp : 0 < p) : (3-3*p)*p < 1-(1-p)^3 := by
  linarith [pow_pos hp 3]

theorem sharp_obstruction {p t : ℝ} (hp : 0 < p) (ht : 3*p ≤ 2-t) :
    (1+t)*p < 1-(1-p)^3 := by
  nlinarith [sharp_linear hp]

theorem rate_le {p : ℝ} (h' : p ≤ 1) :
    1-(1-p)^3 ≤ 3*p := by
  nlinarith [mul_nonneg (sq_nonneg p) (sub_nonneg.mpr h')]

theorem bit_price {q : ℝ} (h : 4 ≤ q) :
    1/q ≤ 1 - q*(1-((q*q-1)/(q*q)+1/q^3)) := by
  have hp : 0 < q := by linarith
  field_simp
  nlinarith

theorem cap_two (a s : ℝ) (ha : 0 ≤ a) (hs : 1 ≤ s) :
    cut (s*a) a = a := by
  unfold cut
  rw [max_eq_left ha,min_eq_right (le_mul_of_one_le_left ha hs)]

theorem four_wall (a b d e f h i j k : ℝ)
    (h1 : e = b + d - h) (h2 : f = i + j - k)
    (h3 : a = e - f) :
    a + h + i + j = b + d + k := by linarith

theorem fine_bound (p q a b v : ℝ)
    (h : p ≤ 2*q+a) (h' : q ≤ 2*v*a+4*v*b) :
    p ≤ (1+4*v)*a+8*v*b := by linarith

theorem boxed_twice {s a b m c : ℝ}
    (h : s ≤ (1+4*m^2)*a+8*m^2*b)
    (g : b ≤ (1+4*(4*m)^2)*a+8*(4*m)^2*c) :
    s ≤ (1+12*m^2+512*m^4)*a + 1024*m^4*c := by
  linear_combination h + 8*m^2*g

theorem collision_bound {d c b p : ℝ} (hd : 0 < d) (hc : 0 ≤ c)
    (h : p ≤ √15 * √(b/d)) (hb : 15*b ≤ c^2*d) : p ≤ c := by
  have hb' : 15*(b/d) ≤ c^2 := by
    rw [← mul_div_assoc]
    exact (div_le_iff₀ hd).2 hb
  rw [← Real.sqrt_mul (by norm_num : (0:ℝ) ≤ 15)] at h
  exact h.trans (Real.sqrt_le_iff.mpr ⟨hc,hb'⟩)

theorem finite_cover {ι : Type*} (s : Finset ι) (p : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, p i ≤ b) :
    ∑ i ∈ s, p i ≤ s.card * b := by
  simpa using (Finset.sum_le_sum h)

theorem local_variation (p q d x : ℝ) (h : 0 ≤ p) (h1 : q ≤ d*p)
    (h2 : d ≤ 1+x) : q-p ≤ x*p := by nlinarith

theorem two_law (p q d x : ℝ) (h : 0 ≤ q) (h1 : p ≤ d*q)
    (h2 : d ≤ 1+x) : p-q ≤ x*q := by nlinarith

theorem phase_transfer {p i t d h : ℝ} (a : 0 < p)
    (b : p*i ≤ t+d) (k : t+d ≤ p*h) : i ≤ h := by
  exact le_of_mul_le_mul_left (le_trans b k) a

theorem slack (p t e f : ℝ) (a : p ≤ 3*t+e) (g : e ≤ 2*f) :
    p ≤ 3*t+2*f := by linarith

theorem covered_both (n f e r s t : ℝ)
    (h : n*s ≤ n*e+n*f+2*r+t) (g : r ≤ 2*f) :
    n*s ≤ n*e+(n+4)*f+t := by linarith


theorem patch_log (i e q u x : ℝ) (h : e = q + i + u) (g : x = e-i) :
    x = q + u := by linarith

theorem patch_absorb (i e q u : ℝ) (h : e = q+i+u) :
    i ≤ e + max (-q) 0 + max (-u) 0 := by
  linarith [le_max_left (-q) (0:ℝ),le_max_left (-u) (0:ℝ)]

theorem clipped_keep_neg (x h : ℝ) :
    cut h x ≤ x + max (-x) 0 := by
  refine le_trans (cut_pos_le h x) ?_
  exact max_le (le_add_of_nonneg_right (le_max_right _ _))
    (by linarith [le_max_left (-x) (0:ℝ)])

theorem clipped_bank (s x y h : ℝ) (h1 : s ≤ h) (h2 : s ≤ x+y)
    (h3 : 0 ≤ y) : s ≤ cut h x + y := by
  have t := one_side (t:=x) (e:=y) (w := 0) h1 (by simpa) h3 le_rfl
  simpa using t

theorem row_share {ι : Type*} (s : Finset ι) (x : ι → ℝ) (h : ℝ) :
    ∑ i ∈ s, cut h (x i) ≤ cut (s.card*h) (∑ i ∈ s, x i) + ∑ i ∈ s, max (-(x i)) 0 := by
  refine clipped_bank _ _ _ _ ?_ ?_ (Finset.sum_nonneg (fun i _ ↦ le_max_right _ _))
  · simpa using (Finset.sum_le_sum (s := s) (fun i _ ↦ cut_le h (x i)))
  · rw [← Finset.sum_add_distrib]
    exact Finset.sum_le_sum (fun i _ ↦ clipped_keep_neg _ _)

theorem erase_first (a b c d r : ℝ) (h : r = a + b + c + d - (a + b)) :
    r = c + d := by linarith

theorem first_cap (b x y z r e : ℝ) (h1 : x ≤ 3*b) (h2 : y ≤ 3*b)
    (h3 : z ≤ 3*b) (h : r ≤ x+y+z+e) : r ≤ 9*b+e := by linarith

theorem geometric_step (x y r j a : ℝ) (h : 4*y ≤ 3*x+j+a)
    (hx : x ≤ (1-3/4)*j+r) :
    y ≤ (1-(3/4)^2)*j+3/4*r+a/4 := by linarith

theorem geometric_end (i₁ i₂ i₃ j a b c : ℝ) (h : 4*i₁ ≤ j+a)
    (g : 4*i₂ ≤ 3*i₁+j+b) (t : 4*i₃ ≤ 3*i₂+j+c) :
    i₃ ≤ (1-27/64)*j+(9/16*a+3/4*b+c)/4 := by linarith

theorem grid_gap_strong (m t x y r : ℝ) (h : m*(t-x) ≥ t-y)
    (h' : y ≤ (1-27/64)*t+r) : m*(t-x) ≥ 27*t/64-r := by linarith

theorem relay (x y d t : ℝ) (h : 2*x-y ≤ (1-d)*x+t) :
    (1+d)*x-t ≤ y := by linarith

theorem at_barrier (x y d t : ℝ) (h : (1+d)*x-t ≤ y) (g : y ≤ x) :
    d*x ≤ t := by linarith

#print axioms cut_nonneg
#print axioms cut_le
#print axioms cut_pos_le
#print axioms cut_mono
#print axioms cut_cap_mono
#print axioms cut_as
#print axioms cut_cost
#print axioms cut_sub
#print axioms cut_change
#print axioms cut_exchange
#print axioms cut_double
#print axioms cut_higher
#print axioms subadd_many
#print axioms covered
#print axioms saturated_add
#print axioms one_side
#print axioms both_sides
#print axioms split_children
#print axioms parity_cost
#print axioms chain_old
#print axioms right_wall
#print axioms right_neg
#print axioms whole_chain
#print axioms odd_even_log
#print axioms whole_budget
#print axioms two_cells
#print axioms grid_gap
#print axioms one_cut_cost
#print axioms rare_flip
#print axioms sharp_linear
#print axioms sharp_obstruction
#print axioms rate_le
#print axioms bit_price
#print axioms cap_two
#print axioms four_wall
#print axioms fine_bound
#print axioms boxed_twice
#print axioms collision_bound
#print axioms finite_cover
#print axioms local_variation
#print axioms two_law
#print axioms phase_transfer
#print axioms slack
#print axioms covered_both
#print axioms patch_log
#print axioms patch_absorb
#print axioms clipped_keep_neg
#print axioms clipped_bank
#print axioms row_share
#print axioms erase_first
#print axioms first_cap
#print axioms geometric_step
#print axioms geometric_end
#print axioms grid_gap_strong
#print axioms relay
#print axioms at_barrier

end Flux297
