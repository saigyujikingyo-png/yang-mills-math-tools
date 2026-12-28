import Mathlib.Analysis.SpecificLimits.Normed
import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- PVT. Algebraic identities and the summability contradiction.
   The constructions of operators, limits of sectors, analytic extension
   and input Fourier estimates are mathematical hypotheses in this audit. -/

noncomputable section
namespace Pivot263

open Filter Topology

section Products
variable {R : Type*} [Ring R]

theorem contact (A X Y : R) (h : A*A=A) :
    (A*X*A)*(A*Y*A) = A*X*A*Y*A := by
  calc
    _ = A*X*(A*A)*Y*A := by noncomm_ring
    _ = _ := by rw [h]

theorem contactDefect (C X : R) :
    C*X*C*X*C - C*X*C*C*X*C = C*X*(C-C*C)*X*C := by
  noncomm_ring

theorem contactSquare [StarRing R] {C W X Z : R}
    (hC : star C=C) (hW : star W=W) (hX : star X=X) (hZ : star Z=Z)
    (h : W*W=C-C*C) :
    star (W*X*C*Z)*(W*X*C*Z) = Z*(C*X*(C-C*C)*X*C)*Z := by
  calc
    _ = Z*(C*X*(W*W)*X*C)*Z := by
      simp only [star_mul, hC, hW, hX, hZ]
      noncomm_ring
    _ = _ := by rw [h]

theorem embeddedLoss (p E : R) (hE : E*E=E) (hp : p*p=p) :
    p*E*(1-p)*E*p = p*E*p-(p*E*p)*(p*E*p) := by
  calc
    _ = p*(E*E)*p-p*E*p*E*p := by noncomm_ring
    _ = _ := by rw [hE, contact p E E hp]

theorem projectionProduct {X Y : R} (hx : X*X=X) (hy : Y*Y=Y) (h : X*Y=Y*X) :
    (X*Y)*(X*Y) = X*Y := by
  calc
    _ = X*(Y*X)*Y := by noncomm_ring
    _ = X*(X*Y)*Y := by rw [← h]
    _ = (X*X)*(Y*Y) := by noncomm_ring
    _ = _ := by rw [hx,hy]

theorem overlap {X Y Z : R} (hy : Y*Y=Y) :
    X*Y*(Y*Z) = X*Y*Z := by
  calc
    _ = X*(Y*Y)*Z := by noncomm_ring
    _ = _ := by rw [hy]

theorem rangeProduct {E X Y : R} (hx : X*E=E) (hy : Y*E=E) :
    X*Y*E=E := by rw [mul_assoc, hy, hx]

theorem complementKills {E T : R} (hE : E*E=E) (ht : E*T=T*E) :
    E*T*(1-E)=0 := by
  rw [ht,mul_assoc, mul_sub, mul_one, hE, sub_self, mul_zero]

theorem crossVanish {E V : R}
    (h : (1-E)*V*E=0) (k : E*V*(1-E)=0) : E*V=V*E := by
  have h' : (1-E)*V*E-E*V*(1-E) = V*E-E*V := by noncomm_ring
  rw [h,k,sub_self] at h'
  exact (sub_eq_zero.mp h'.symm).symm

end Products

section Scalars
variable {a b c d e p q r s t u v w x y : ℝ}

theorem detectorLoss (hd : d ≥ a+b-2*c) (hl : 2*e=a+b-d) : e≤c := by
  linarith

theorem endpointCost (ha : |a-d|≤e) (hb : |b-d|≤e) (hc : |c-d|≤e) :
    |a+b-2*c|≤4*e := by
  rw [abs_le] at ha hb hc ⊢
  constructor <;> linarith

theorem headDiscrepancy (h : a+b-2*c=0) (hc : b=c) : a=b := by linarith

theorem halfContact :
    (1/2:ℝ)^3 - (1/2:ℝ)^4 = 1/16 := by norm_num

theorem spectralDefect (h : x^2*(x-x^2)=0) :
    x=0 ∨ x=1 := by
  have k : x^3*(1-x)=0 := by linarith
  rcases mul_eq_zero.mp k with k | k
  · exact Or.inl (by_contra fun hne => (pow_ne_zero 3 hne) k)
  · exact Or.inr (by linarith)

theorem timeNumerator (h : x≠y) : 0 < (x-y)*(Real.exp x-Real.exp y) := by
  rcases lt_or_gt_of_ne h with h | h
  · exact mul_pos_of_neg_of_neg (sub_neg.mpr h) (sub_neg.mpr (Real.exp_lt_exp.mpr h))
  · exact mul_pos (sub_pos.mpr h) (sub_pos.mpr (Real.exp_lt_exp.mpr h))

theorem pairLower (ha : 0<a) (hd : 0<d) (ht : 1≤t) :
    (a/(x^2+d))/t^2 ≤ a/(x^2+d*t^2) := by
  rw [div_div]
  have ht' : 0 < t := by linarith
  refine div_le_div_of_nonneg_left ha.le (by positivity) ?_
  have hv : 0 ≤ t^2-1 := by nlinarith
  nlinarith [mul_nonneg (sq_nonneg x) hv]

theorem weightChange (ha : a≤c) (hb : b≤c) (hs : s≤t) :
    Real.exp (t*(a+b)/2) ≤ Real.exp ((t-s)*c)*Real.exp (s*(a+b)/2) := by
  rw [← Real.exp_add, Real.exp_le_exp]
  nlinarith [mul_nonneg (sub_nonneg.mpr hs) (show 0≤2*c-(a+b) by linarith)]

theorem twoCases (hd : 0≤d) (hu : 0≤u) (hr : 0<r)
    (h : w≤d ∨ w≤2*u/r) : w ≤ 2*u/r+d := by
  exact h.elim (fun h1 => h1.trans (le_add_of_nonneg_left (by positivity)))
    (fun h1 => h1.trans (le_add_of_nonneg_right hd))

theorem blockLower {v : ℕ → ℝ} (ha : 0<a) (h : ∀ n : ℕ, 0<n → a/(n:ℝ)≤v n)
    {n : ℕ} (hn : 0<n) :
    a/2 ≤ ∑ j ∈ Finset.range n, v (n+j) := by
  have hr : 0 < (n : ℝ) := by exact_mod_cast hn
  calc
    a/2 = ∑ _j ∈ Finset.range n, a/(2*(n:ℝ)) := by
      rw [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
      field_simp
    _ ≤ _ := by
      refine Finset.sum_le_sum ?_
      intro j hj
      have hk : 0<n+j := hn.trans_le (Nat.le_add_right n j)
      have hj' : (j:ℝ) < n := by exact_mod_cast (Finset.mem_range.mp hj)
      refine le_trans ?_ (h (n+j) hk)
      exact div_le_div_of_nonneg_left ha.le (by positivity) (by push_cast; linarith)

theorem harmonicImpossible {v : ℕ → ℝ} (ha : 0<a) (hv : Summable v)
    (h : ∀ n : ℕ, 0<n → a/(n:ℝ)≤v n) : False := by
  have hh := hv.hasSum.tendsto_sum_nat
  have hd : Tendsto (fun n : ℕ => n+n) atTop atTop :=
    tendsto_atTop_mono (fun n => Nat.le_add_right n n) tendsto_id
  have he : Tendsto (fun n : ℕ => ∑ j ∈ Finset.range n, v (n+j)) atTop (𝓝 0) := by
    simpa only [Function.comp_apply, Finset.sum_range_add, add_sub_cancel_left, sub_self]
      using (hh.comp hd).sub hh
  have hk : a/2 ≤ 0 := ge_of_tendsto he ((eventually_gt_atTop 0).mono
    fun _ hn => blockLower ha h hn)
  linarith

theorem exponentialCost (hc : 0<c) :
    Summable (fun n : ℕ => (n:ℝ)*Real.exp (-c*(n:ℝ)/2)) := by
  have h : ‖Real.exp (-c/2)‖ < 1 := by
    rw [Real.norm_eq_abs, abs_of_pos (Real.exp_pos _), Real.exp_lt_one_iff]
    linarith
  refine (summable_pow_mul_geometric_of_norm_lt_one 1 h).congr ?_
  intro n
  rw [pow_one, ← Real.exp_nat_mul]
  have hl : (n:ℝ)*(-c/2) = -c*(n:ℝ)/2 := by ring
  rw [hl]

theorem fourierObstruction {f : ℕ → ℝ} (ha : 0<a) (hc : 0<c) (hf : Summable f)
    (h : ∀ n : ℕ, 0<n → a/(n:ℝ)^2 ≤
      2*f n/(c*(n:ℝ))+b*Real.exp (-c*(n:ℝ)/2)) : False := by
  have hs := (hf.mul_left (2/c)).add ((exponentialCost hc).mul_left b)
  apply harmonicImpossible ha hs
  intro n hn
  have hr : 0 < (n:ℝ) := by exact_mod_cast hn
  calc
    a/(n:ℝ) = (n:ℝ)*(a/(n:ℝ)^2) := by field_simp
    _ ≤ (n:ℝ)*(2*f n/(c*(n:ℝ))+b*Real.exp (-c*(n:ℝ)/2)) :=
      mul_le_mul_of_nonneg_left (h n hn) hr.le
    _ = 2/c*f n + b*((n:ℝ)*Real.exp (-c*(n:ℝ)/2)) := by
      field_simp

/- PVT37-39. x and y stand for the two thermal exponents after multiplication by s.
   No positivity of the other matrix elements is implicit in this statement:
   the inequality on this single contribution is a hypothesis. -/
theorem noEnergyCrossing {f : ℕ → ℝ} (ha : 0<a) (hd : 0<d) (hc : 0<c)
    (hf : Summable f)
    (h : ∀ n : ℕ, 0<n → a*((x-y)*(Real.exp x-Real.exp y)) /
      ((x-y)^2+d*(n:ℝ)^2) ≤ 2*f n/(c*(n:ℝ))+b*Real.exp (-c*(n:ℝ)/2)) :
    x=y := by
  by_contra hxy
  have hp := mul_pos ha (timeNumerator hxy)
  have hq := div_pos hp (show 0 < (x-y)^2+d by positivity)
  apply fourierObstruction (b := b) hq hc hf
  intro n hn
  have hr : 1 ≤ (n:ℝ) := by exact_mod_cast (Nat.succ_le_iff.mpr hn)
  exact (pairLower hp hd hr).trans (h n hn)

end Scalars


end Pivot263

#print axioms Pivot263.contact
#print axioms Pivot263.contactDefect
#print axioms Pivot263.contactSquare
#print axioms Pivot263.embeddedLoss
#print axioms Pivot263.projectionProduct
#print axioms Pivot263.overlap
#print axioms Pivot263.rangeProduct
#print axioms Pivot263.complementKills
#print axioms Pivot263.crossVanish
#print axioms Pivot263.detectorLoss
#print axioms Pivot263.endpointCost
#print axioms Pivot263.headDiscrepancy
#print axioms Pivot263.halfContact
#print axioms Pivot263.spectralDefect
#print axioms Pivot263.timeNumerator
#print axioms Pivot263.pairLower
#print axioms Pivot263.weightChange
#print axioms Pivot263.twoCases
#print axioms Pivot263.blockLower
#print axioms Pivot263.harmonicImpossible
#print axioms Pivot263.exponentialCost
#print axioms Pivot263.fourierObstruction
#print axioms Pivot263.noEnergyCrossing
