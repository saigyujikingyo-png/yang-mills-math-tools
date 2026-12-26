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

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Windowcut214

open Finset

def infod (xyz z xz yz : ℝ) : ℝ := xyz+z-xz-yz


theorem loopLoss (abl al bl l ablr alr blr lr : ℝ) :
    infod ablr lr alr blr - infod abl l al bl =
    infod ablr bl abl blr - infod alr l al lr := by
  unfold infod
  ring

theorem loopWhole (abl al bl l ablr alr blr lr : ℝ) :
    infod ablr lr alr blr - infod abl l al bl =
    infod ablr l abl lr - infod alr l al lr - infod blr l bl lr := by
  unfold infod
  ring

theorem bothGaps (j j₀ c₁ c₂ y₁ y₂ b s v : ℝ)
    (h : j₀ ≤ b) (k : b+s+v < j)
    (e₁ : j-j₀ = c₁-y₁) (e₂ : j-j₀ = c₂-y₂)
    (l₁ : -v ≤ y₁) (l₂ : -v ≤ y₂) : s < c₁ ∧ s < c₂ := by
  constructor <;> linarith

theorem halfArm (gve gv ge ev g v e l : ℝ) :
    infod gve v gv ev - infod ge l g e / 2 =
    infod ge l g e / 2 + infod gve e ge ev - infod gv l g v := by
  unfold infod
  ring

theorem localAccount (u d n m j a b : ℝ)
    (ex : u/2=m+d-n) (split : u+n=a+j+b) :
    j=2*m+2*d-n-a-b := by linarith

theorem localTail (j c n a b m v : ℝ)
    (id : j=2*m+2*c-n-a-b)
    (hd : c ≤ 2*v) (hn : -v ≤ n) (ha : -v ≤ a) (hb : -v ≤ b) :
    j-2*m ≤ 7*v := by linarith

theorem capBudget (j m m₁ t v : ℝ) (hx : j-2*m ≤ 7*v)
    (hy : m ≤ m₁+t+2*v) : j-2*m₁-2*t ≤ 11*v := by linarith

theorem hole (xyghw ghw xghw yghw xyw w xw yw xgw xygw : ℝ) :
    infod xyghw ghw xghw yghw =
      infod xyw w xw yw + infod xygw xw xgw xyw
       + infod xyghw xgw xghw xygw - infod yghw w ghw yw := by
  unfold infod
  ring

theorem aggregate (u b g h j y₀ y₂ m₀ m₂ v t : ℝ)
    (id : u=b+g+h-j) (adj : b ≤ t+2*v) (low : -v ≤ j)
    (l : g ≤ 2*m₀+y₀) (r : h ≤ 2*m₂+y₂) :
    u ≤ 2*(m₀+m₂)+t+3*v+y₀+y₂ := by linarith

theorem holderBudget (v j : ℝ) :
    3*v+2*((7+4*j)*v)=(17+8*j)*v := by ring

theorem lowProbability (a b q : ℝ) (ha : 0 ≤ a)
    (hb : a^2 ≤ b) (hq : b ≤ q) : a ≤ Real.sqrt q := by
  have hv : 0 ≤ q := le_trans (sq_nonneg a) (hb.trans hq)
  exact (Real.le_sqrt ha hv).mpr (hb.trans hq)

theorem shiftTv (p q r : ℝ)
    (h : p ≤ q*r) :
    q*(1-r) ≤ |p-q| := by
  apply le_trans _ (neg_le_abs (p-q))
  linarith

theorem shiftTvOther (p q r : ℝ)
    (hp : 0 ≤ p) (h : q ≤ p*r) (he : r ≤ 1) :
    q*(1-r) ≤ |p-q| := by
  apply le_trans _ (le_abs_self (p-q))
  have h₁ : q ≤ p := by nlinarith
  nlinarith

theorem denominators (a b c d u v x : ℝ)
    (h₀ : u=x+a+b-c-d) (h₁ : a ≤ v) (h₂ : b ≤ v)
    (h₃ : -v ≤ c) (h₄ : -v ≤ d) : u ≤ x+4*v := by linarith

theorem singleProbe (p r b s : ℝ)
    (h : p ≤ b) (km : 0 ≤ s) (hs : 3*s*b ≤ 4*r) :
    3*s*p/4 ≤ r := by nlinarith


theorem eraseEnds (gde dz gz z ez ge de g : ℝ) :
    infod g z gz dz - infod gde ez ge de =
    infod ge z gz ez - infod gde dz g de := by
  unfold infod
  ring

theorem trueLoss (a b g h d : ℝ) (h₀ : g ≤ a+b)
    (h₁ : a ≤ d) (h₂ : b ≤ h) : g ≤ d+h := by linarith

theorem rootTail (a b c : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (mx : a ≤ 1) (my : b ≤ 1) (h : a ≤ b + c) (hc : 0 ≤ c) :
    a^2 ≤ b^2 + 2*c := by
  nlinarith [mul_nonneg (show 0 ≤ b+c-a by linarith) (add_nonneg ha hb)]

theorem colLoss (normSq inner deficit : ℝ)
    (ctr : normSq ≤ 1) (h : 1-inner ≤ deficit) :
    1 - 2*inner + normSq ≤ 2*deficit := by linarith

theorem traceLoss {ι : Type*} (s : Finset ι) (r : ι → ℝ)
    (p : ∀ i ∈ s, 0 ≤ r i) (b : ∀ i ∈ s, r i ≤ 1)
    (i : ι) (hi : i ∈ s) : 1-r i ≤ 1-∏ j ∈ s, r j := by
  classical
  have e : ∏ j ∈ s.erase i, r j ≤ 1 := by
    exact Finset.prod_le_one (fun j hj => p j (Finset.mem_of_mem_erase hj))
      (fun j hj => b j (Finset.mem_of_mem_erase hj))
  rw [← Finset.mul_prod_erase s r hi]
  nlinarith [p i hi]

theorem normTrace (a b h x z : ℝ)
    (h₀ : 0 ≤ a) (h₂ : 0 < z)
    (k : h ≤ b*z) (u : a*b ≤ x) :
    a*(h/z^2) ≤ x/z := by
  have e : a*h ≤ x*z := by nlinarith [mul_le_mul_of_nonneg_left k h₀,
    mul_le_mul_of_nonneg_right u h₂.le]
  field_simp
  simpa only [mul_comm z x] using e

theorem squareLaw (a : ℝ) : 1-(1-a)^2=2*a-a^2 := by ring

theorem compressLower (a b : ℝ) (hab : a ≤ b) (hb : b ≤ 1) :
    2*a-a^2 ≤ 2*b-b^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hab) (show 0 ≤ 2-b-a by linarith)]

theorem fourTrace {ι : Type*} (s : Finset ι) (r : ι → ℝ)
    (p : ∀ i ∈ s, 0 ≤ r i) (M : ℝ) (b : ∀ i ∈ s, r i ≤ M)
    (h : ∑ j ∈ s, r j = 1) : ∑ j ∈ s, (r j)^2 ≤ M := by
  calc
    _ ≤ ∑ j ∈ s, M*r j := Finset.sum_le_sum fun j hj => by
      simpa [sq] using mul_le_mul_of_nonneg_right (b j hj) (p j hj)
    _ = M := by rw [← Finset.mul_sum,h,mul_one]

theorem lossWeighted {ι : Type*} (s : Finset ι) (r : ι → ℝ)
    (p : ∀ i ∈ s, 0 ≤ r i) (c d b : ι → ℝ)
    (h : ∀ i ∈ s, c i ≤ d i+b i) :
    ∑ j ∈ s, r j*c j ≤ ∑ j ∈ s, r j*d j + ∑ j ∈ s, r j*b j := by
  rw [← Finset.sum_add_distrib]
  exact Finset.sum_le_sum fun j hj => by
    rw [← mul_add]
    exact mul_le_mul_of_nonneg_left (h j hj) (p j hj)

#print axioms loopLoss
#print axioms loopWhole
#print axioms bothGaps
#print axioms halfArm
#print axioms localAccount
#print axioms localTail
#print axioms capBudget
#print axioms hole
#print axioms aggregate
#print axioms holderBudget
#print axioms lowProbability
#print axioms shiftTv
#print axioms shiftTvOther
#print axioms denominators
#print axioms singleProbe
#print axioms eraseEnds
#print axioms trueLoss
#print axioms rootTail
#print axioms colLoss
#print axioms traceLoss
#print axioms normTrace
#print axioms squareLaw
#print axioms compressLower
#print axioms fourTrace
#print axioms lossWeighted

end Windowcut214
