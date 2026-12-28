import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Finite identities and comparisons used in RLY. No field integral or limit. -/
noncomputable section
namespace Relay247

def md (ab a b o : ℝ) : ℝ := ab + o - a - b

theorem chain_second (abc ab a b bc o : ℝ) :
    md abc a bc o = md ab a b o + md abc ab bc b := by
  unfold md
  ring

theorem change_condition (abz ab az bz a b z o : ℝ) :
    md abz az bz z - md ab a b o = md abz az ab a - md bz z b o := by
  unfold md
  ring

theorem hole_cost (s t d e i u j l cost v : ℝ)
    (h : s-t = i-u) (hd : d+e = j+i+l) (he : e ≤ cost + 2*v)
    (hu : -v ≤ u) (hj : -v ≤ j) (hl : -v ≤ l) :
    s ≤ t+d+cost+5*v := by linarith

-- lu, rw are the outer groups. z consists of the two retained rows.
theorem move_walls (all luz rwz uwz uz wz lurw lu rw uw u w z o : ℝ)
    (h : all - lurw = uwz - uw) :
    md all luz rwz z - md uwz uz wz z =
    md lurw lu rw o - md uw u w o - md luz lu uz u - md rwz rw wz w := by
  unfold md
  linarith

theorem move_cost (old whole inner x y a b cost v : ℝ)
    (h : whole-inner = x-y-a-b) (ho : -5*v ≤ whole-old)
    (hx : x ≤ cost+2*v) (hy : -v ≤ y) (ha : -v ≤ a) (hb : -v ≤ b) :
    old ≤ inner+cost+10*v := by linarith

theorem row_cost (l mid d e f g v : ℝ)
    (h : l ≤ mid+e+9*v) (hm : mid ≤ d+f+6*v) (hd : d ≤ g+v) :
    l ≤ g+e+f+16*v := by linarith

-- RLY10, with the common conditioning variables implicit.
theorem tip (muq mu uq mq q m u o : ℝ) :
    md muq mq uq q = md mu m u o + md muq mu uq u - md mq m q o := by
  unfold md
  ring

theorem gain (mug mu mg ug m u g o : ℝ) :
    md mug mu ug u - md mg m g o = md mug mg ug g - md mu m u o := by
  unfold md
  ring

theorem forward_tail (omega lam xi term s psi b r y z p q c v : ℝ)
    (hc : 0 ≤ c) (hv : 0 ≤ v) (ho : omega-lam = xi-term)
    (hs : s=xi+y) (hp : s=psi+z) (hb : b=xi-z) (hr : xi=p+r-q)
    (ht : -v ≤ term) (hy : -v ≤ y) (hz : z ≤ c+2*v)
    (h₁ : p ≤ c+2*v) (h₂ : -v ≤ q) :
    omega ≤ lam + min xi (min s (min r (min psi b))) + c+4*v := by
  have h : omega-lam-c-4*v ≤ min xi (min s (min r (min psi b))) := by
    repeat' apply le_min
    all_goals linarith
  linarith

theorem forward_cost (lam rem omega row m d e a c f k v : ℝ)
    (hl : lam ≤ rem+d+a+5*v) (hr : rem ≤ omega+c+10*v)
    (ho : omega ≤ row+m+k+4*v) (hw : row ≤ e+f+16*v) :
    lam ≤ d+e+m+a+c+f+k+35*v := by linarith

theorem folded_chain (all ug wm gm ugm wgm g m o : ℝ) :
    md all ug wm o = md all ugm wgm gm + md gm g m o +
      md ugm ug gm g + md wgm gm wm m := by
  unfold md
  ring

theorem folded_tip_cost (omega xi r a b p q k v : ℝ)
    (he : omega = a+xi-b) (hr : xi=p+r-q) (ha : a ≤ k+2*v)
    (hb : -v ≤ b) (hp : p ≤ k+2*v) (hq : -v ≤ q) :
    omega ≤ xi+k+3*v ∧ omega ≤ r+2*k+6*v := by constructor <;> linarith

theorem folded_plain (omega theta psi a b c d e f k v : ℝ)
    (ht : theta = omega+a+b+c) (hp : theta = psi+d+e+f)
    (ha : -v ≤ a) (hb : -v ≤ b) (hc : -v ≤ c)
    (hd : d ≤ k+2*v) (he : e ≤ k+2*v) (hf : f ≤ k+2*v) :
    omega ≤ theta+3*v ∧ omega ≤ psi+3*k+9*v := by constructor <;> linarith

theorem folded_cost (lam mid tail omega m d e a c k v : ℝ)
    (hl : lam ≤ mid+d+a+5*v) (hr : mid ≤ tail+e+a+5*v)
    (ht : tail ≤ omega+c+10*v) (ho : omega ≤ m+3*k+9*v) :
    lam ≤ d+e+m+2*a+c+3*k+29*v := by linarith

-- Two endpoint copies. The one-sided occupancy saving uses the first two
-- binomial probabilities, with n+1 opportunities.
def firstTwo (n : ℕ) (z : ℝ) : ℝ :=
    (1-z)^(n+1)+(n+1:ℝ)*z*(1-z)^n

theorem occupancy_step (n : ℕ) (z : ℝ) :
    firstTwo (n+1) z = firstTwo n z - (n+1:ℝ)*z^2*(1-z)^n := by
  unfold firstTwo
  simp only [Nat.cast_succ, pow_succ]
  ring

theorem occupancy_loss (n : ℕ) (z : ℝ) (hz : z ≤ 1) :
    z - z*(1-(1-z)^n) ≤ 1/(n+1:ℝ) := by
  have h := sub_nonneg.mpr hz
  have hu : firstTwo n z ≤ 1 := by
    induction n with
    | zero =>
      unfold firstTwo
      simp only [Nat.cast_zero, zero_add, pow_zero]
      exact le_of_eq (by ring)
    | succ n ih =>
      rw [occupancy_step]
      exact le_trans (sub_le_self _ (by positivity)) ih
  unfold firstTwo at hu
  apply (le_div_iff₀ (by positivity : (0:ℝ) < n+1)).mpr
  linarith [pow_nonneg h (n+1)]

-- Standard weighted finite Jensen identity in the same normalization as CRN.
theorem weighted_square {α : Type*} (u : Finset α) (p x : α → ℝ)
    (hp : ∀ i ∈ u, 0 ≤ p i) (hs : ∑ i ∈ u, p i = 1) :
    (∑ i ∈ u, p i * x i)^2 ≤ ∑ i ∈ u, p i * (x i)^2 := by
  let a := ∑ i ∈ u, p i * x i
  have h : 0 ≤ ∑ i ∈ u, p i * (x i - a)^2 :=
    Finset.sum_nonneg (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
  have eq : ∑ i ∈ u, p i * (x i - a)^2 =
      ∑ i ∈ u, (p i * (x i)^2 - 2*a*(p i*x i) + a^2*p i) := by
    apply Finset.sum_congr rfl
    intro i _
    ring
  rw [eq, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
      ← Finset.mul_sum, hs] at h
  change a^2 ≤ _
  change 0 ≤ _ - 2*a*a + a^2*1 at h
  linarith

theorem square_transfer (x a c z e : ℝ) (hc : 0 ≤ c) (h : x ≤ a+c*z) (hb : z^2 ≤ e) :
    x ≤ a+c*Real.sqrt e := by
  have he := le_trans (sq_nonneg z) hb
  have hz : z ≤ Real.sqrt e := by
    nlinarith [Real.sq_sqrt he, Real.sqrt_nonneg e]
  exact le_trans h (add_le_add le_rfl (mul_le_mul_of_nonneg_left hz hc))

theorem reflection_defect (a b : ℝ) :
    a^2 = a*b+(a-b)^2/2+(a^2-b^2)/2 := by ring

theorem marked_bound (q p s pair loss err : ℝ) (hp : 0 ≤ p)
    (hq : q^2 ≤ p*s) (hs : 2*s ≤ 2*pair+loss+err) :
    q^2 ≤ p*(pair+loss/2+err/2) := by
  exact le_trans hq (mul_le_mul_of_nonneg_left (by linarith) hp)

theorem odd_blocks (a b c d : ℝ) :
    ((a-a)^2+(b-(-b))^2+(c-(-c))^2+(d-d)^2)/2 = 2*(b^2+c^2) := by ring

theorem trace_odd (total twisted even odd : ℝ)
    (h : total=even+odd) (hr : twisted=even-odd) :
    2*odd=total-twisted := by linarith

theorem gram_square {α : Type*} (u : Finset α) (v f : α → ℝ) :
    (∑ i ∈ u, ∑ j ∈ u, v i*v j*(f i*f j)) = (∑ i ∈ u, v i*f i)^2 := by
  rw [sq, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j _
  ring

theorem overlap_square {α : Type*} (u : Finset α) (p f g : α → ℝ) :
    (∑ i ∈ u, ∑ j ∈ u, p i*p j*((f i*f j)*(g i*g j))) =
      (∑ i ∈ u, p i*(f i*g i))^2 := by
  rw [sq, Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i _
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j _
  ring

theorem centered {α : Type*} (u : Finset α) (p f : α → ℝ) (b : ℝ)
    (hp : ∑ i ∈ u, p i = 1) (hb : ∑ i ∈ u, p i*f i = b) :
    ∑ i ∈ u, p i*(f i-b)^2 = (∑ i ∈ u, p i*(f i)^2)-b^2 := by
  have he : ∑ i ∈ u, p i*(f i-b)^2 =
      ∑ i ∈ u, (p i*(f i)^2 - 2*b*(p i*f i) + b^2*p i) := by
    apply Finset.sum_congr rfl
    intro i _
    ring
  rw [he, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
      ← Finset.mul_sum, hp, hb]
  ring

theorem retained (a b A B : ℝ) (hB : B ≤ b) :
    a ≤ a-A+b+|A-B| := by linarith [le_abs_self (A-B)]

theorem cap_mass (mass ref δ u : ℝ) (hd : 0 < δ)
    (hl : δ*mass ≤ ref) (hu : ref ≤ u) :
    mass ≤ u/δ := by
  apply (le_div_iff₀ hd).mpr
  linarith

theorem gram_tail (p big lost δ u err k : ℝ)
    (h : p ≤ big+lost+δ+u+err) (he : err^2 ≤ k*u/δ) :
    p ≤ big+lost+δ+u+Real.sqrt (k*u/δ) := by
  have hu := le_trans (sq_nonneg err) he
  have ht : err ≤ Real.sqrt (k*u/δ) := by
    nlinarith [Real.sq_sqrt hu, Real.sqrt_nonneg (k*u/δ)]
  linarith

theorem threshold_lower (a b t s : ℝ) (ha : 0 < a) (hb : 0 ≤ b)
    (ht : 0 < t) (hs : 0 ≤ s) (he : t*b ≤ a) :
    1/(1+s/t) ≤ a/(a+s*b) := by
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  field_simp
  linarith only [mul_le_mul_of_nonneg_left he hs]

theorem threshold_upper (a b t s : ℝ) (ha : 0 ≤ a) (hb : 0 < b)
    (ht : 0 ≤ t) (hs : 0 < s) (he : a ≤ t*b) :
    a/(a+s*b) ≤ t/s := by
  rw [div_le_div_iff₀ (by positivity) hs]
  linarith only [mul_le_mul_of_nonneg_right he hs.le, mul_nonneg ht ha]

theorem geometric_step (n : ℕ) (x : ℝ) :
    x^n*(1-x) = x^n-x^(n+1) := by rw [pow_succ]; ring

theorem geometric_error (n : ℕ) (x e l : ℝ)
    (hx : 0 ≤ x) (hu : x ≤ l) (hb : e ≤ 1) :
    e*x^n ≤ l^n :=
  le_trans (mul_le_mul_of_nonneg_right hb (pow_nonneg hx n))
    (by rw [one_mul]; exact pow_le_pow_left₀ hx hu n)


theorem joint_two_bounds (x a b : ℝ) (hx : 0 ≤ x) (ha : x ≤ a) (hb : x ≤ b) :
    x^2 ≤ a*b := by
  rw [sq]
  exact mul_le_mul ha hb hx (le_trans hx ha)

theorem union_switch (x a b : ℝ) (hx : 0 ≤ x) (ha : x ≤ 2*a) (hb : x ≤ 2*b) :
    x^2 ≤ 4*(a*b) := by
  linarith only [joint_two_bounds x (2*a) (2*b) hx ha hb]

theorem reverse_event (plus minus base a b w c : ℝ)
    (hp : plus=base+a) (hm : minus=base+b) (hl : plus ≤ c) (hw : b-a ≤ w) :
    minus ≤ c+w := by linarith

theorem fixed_sector (a : ℝ) (h : a*a ≤ 0) : a = 0 := by nlinarith

theorem quarter (q a b p x err : ℝ) (ha : 2*q ≤ a+err) (hb : 2*q ≤ b+err)
    (hi : a+b ≤ p+x) : 4*q ≤ p+x+2*err := by linarith

theorem noisy_pair (p e : ℝ) :
    p*(1-e)^2+e*(1-e)+e*(1-e)+e^2 = p*(1-e)^2 + (1-(1-e)^2) := by ring

theorem mixed_branch (p q e : ℝ) (h : 2*q = 1+p+(1-p)*e) :
    2*q-1 = p+(1-p)*e := by linarith


theorem cell_refinement (a b : ℝ) :
    max (a+b) 0 ≤ max a 0 + max b 0 := by
  apply max_le
  · exact add_le_add (le_max_left _ _) (le_max_left _ _)
  · exact add_nonneg (le_max_right _ _) (le_max_right _ _)

theorem cell_low (h a s b : ℝ) (hh : h ≤ a) (ha : a ≤ s*b) :
    max (h-s*b) 0 = 0 := max_eq_right (by linarith)

theorem cell_high (h a s t b : ℝ) (ht : 0 < t) (ha : s*t*b ≤ a) :
    h - a/t ≤ max (h-s*b) 0 := by
  apply le_trans _ (le_max_left _ _)
  have he : s*b ≤ a/t := (le_div_iff₀ ht).mpr (by linarith)
  linarith

theorem test_budget (a b d : ℝ) (h : b ≤ d*a) (hd : 0 ≤ d) (ha : a ≤ 1) :
    b ≤ d := le_trans h (by simpa only [mul_one] using mul_le_mul_of_nonneg_left ha hd)

theorem test_upper (a high low q s d : ℝ)
    (h : a ≤ high+low) (hl : low ≤ s*q) (hs : 0 ≤ s) (hq : q ≤ d) :
    a ≤ high+s*d := by linarith [mul_le_mul_of_nonneg_left hq hs]

end Relay247

#print axioms Relay247.chain_second
#print axioms Relay247.change_condition
#print axioms Relay247.hole_cost
#print axioms Relay247.move_walls
#print axioms Relay247.move_cost
#print axioms Relay247.row_cost
#print axioms Relay247.tip
#print axioms Relay247.gain
#print axioms Relay247.forward_tail
#print axioms Relay247.forward_cost
#print axioms Relay247.folded_chain
#print axioms Relay247.folded_tip_cost
#print axioms Relay247.folded_plain
#print axioms Relay247.folded_cost
#print axioms Relay247.occupancy_step
#print axioms Relay247.occupancy_loss
#print axioms Relay247.weighted_square
#print axioms Relay247.square_transfer
#print axioms Relay247.reflection_defect
#print axioms Relay247.marked_bound
#print axioms Relay247.odd_blocks
#print axioms Relay247.trace_odd
#print axioms Relay247.gram_square
#print axioms Relay247.overlap_square
#print axioms Relay247.centered
#print axioms Relay247.retained
#print axioms Relay247.cap_mass
#print axioms Relay247.gram_tail
#print axioms Relay247.threshold_lower
#print axioms Relay247.threshold_upper
#print axioms Relay247.geometric_step
#print axioms Relay247.geometric_error
#print axioms Relay247.joint_two_bounds
#print axioms Relay247.union_switch
#print axioms Relay247.reverse_event
#print axioms Relay247.fixed_sector
#print axioms Relay247.quarter
#print axioms Relay247.noisy_pair
#print axioms Relay247.mixed_branch
#print axioms Relay247.cell_refinement
#print axioms Relay247.cell_low
#print axioms Relay247.cell_high
#print axioms Relay247.test_budget
#print axioms Relay247.test_upper
