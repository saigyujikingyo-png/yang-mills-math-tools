import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite real kernels on counting measure. DQ3 is proved from the two
   normalized arm kernels, with no positive operator assumption on S. -/
noncomputable section
namespace Quartet216
open Finset

theorem scalarRatio (a p r q z : ℝ) (ha : 0 < a) (hp : 0 < p)
    (hq : 0 < q) :
    (a*(p*r))*(a/p*r/q)*(z/a)^2 = r^2*(z^2/q) := by
  field_simp

theorem armUnit {V E : Type*} (t : Finset V) (u : Finset E)
    (c : V → ℝ) (b : V → E → ℝ) (r : V → ℝ) (d : E → ℝ)
    (hd : ∀ e ∈ u, ∑ v ∈ t, c v*b v e = d e)
    (hr : ∀ v ∈ t, ∑ e ∈ u, b v e*d e = r v)
    (hn : ∑ e ∈ u, (d e)^2 = 1) :
    ∑ v ∈ t, c v*r v = 1 := by
  calc
    _ = ∑ v ∈ t, ∑ e ∈ u, c v*b v e*d e := by
      refine sum_congr rfl (fun v hv => ?_)
      rw [← hr v hv, mul_sum]
      exact sum_congr rfl (fun _ _ => by ring)
    _ = ∑ e ∈ u, (d e)^2 := by
      rw [sum_comm]
      refine sum_congr rfl (fun e he => ?_)
      rw [← sum_mul, hd e he, sq]
    _ = 1 := hn

theorem externalCauchy {E : Type*} (u : Finset E)
    (b d h : E → ℝ) (r w : ℝ)
    (hb : ∀ e ∈ u, 0 ≤ b e) (hh : ∀ e ∈ u, 0 < h e)
    (hr : ∑ e ∈ u, b e*d e = r) (hw : ∑ e ∈ u, b e*h e = w)
    (hp : 0 < w) :
    r^2/w ≤ ∑ e ∈ u, b e*((d e)^2/h e) := by
  rw [div_le_iff₀ hp, mul_comm _ w, ← hr, ← hw]
  refine sum_sq_le_sum_mul_sum_of_sq_le_mul u
    (fun e he => mul_nonneg (hb e he) (hh e he).le)
    (fun e he => mul_nonneg (hb e he) (div_nonneg (sq_nonneg _) (hh e he).le)) ?_
  intro e he
  have hpos := hh e he
  apply le_of_eq
  field_simp

theorem externalNorm {V E : Type*} (t : Finset V) (u : Finset E)
    (c : V → ℝ) (b : V → E → ℝ) (d h : E → ℝ) (r w : V → ℝ)
    (hc : ∀ v ∈ t, 0 ≤ c v) (hb : ∀ v ∈ t, ∀ e ∈ u, 0 ≤ b v e)
    (hh : ∀ e ∈ u, 0 < h e) (hw : ∀ v ∈ t, 0 < w v)
    (hr : ∀ v ∈ t, ∑ e ∈ u, b v e*d e = r v)
    (ht : ∀ v ∈ t, ∑ e ∈ u, b v e*h e = w v)
    (hd : ∀ e ∈ u, ∑ v ∈ t, c v*b v e = h e)
    (hn : ∑ e ∈ u, (d e)^2 = 1) :
    ∑ v ∈ t, (r v)^2*(c v/w v) ≤ 1 := by
  calc
    _ ≤ ∑ v ∈ t, ∑ e ∈ u, c v*b v e*((d e)^2/h e) := by
      refine sum_le_sum (fun v hv => ?_)
      have k := externalCauchy u (b v) d h (r v) (w v)
        (hb v hv) hh (hr v hv) (ht v hv) (hw v hv)
      calc
        _ = c v*((r v)^2/w v) := by ring
        _ ≤ _ := (mul_le_mul_of_nonneg_left k (hc v hv)).trans_eq (by
          rw [mul_sum]
          exact sum_congr rfl (fun _ _ => by ring))
    _ = ∑ e ∈ u, (d e)^2 := by
      rw [sum_comm]
      refine sum_congr rfl (fun e he => ?_)
      rw [← sum_mul, hd e he]
      have hpos := hh e he
      field_simp
    _ = 1 := hn

theorem columnCauchy {G : Type*} (s : Finset G)
    (a l z : G → ℝ) (q : ℝ)
    (ha : ∀ h ∈ s, 0 < a h) (hl : ∀ h ∈ s, 0 < l h)
    (hq : 0 < q) (hn : ∑ h ∈ s, a h*l h = q) :
    (∑ h ∈ s, z h*a h)^2/q ≤ ∑ h ∈ s, (z h)^2*(a h/l h) := by
  rw [div_le_iff₀ hq, mul_comm _ q, ← hn]
  refine sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (fun h hh => mul_nonneg (ha h hh).le (hl h hh).le)
    (fun h hh => mul_nonneg (sq_nonneg _) (div_nonneg (ha h hh).le (hl h hh).le)) ?_
  intro h hh
  have hpos := hl h hh
  apply le_of_eq
  field_simp

theorem rowContraction {G V : Type*} (s : Finset G) (t : Finset V)
    (a l : G → V → ℝ) (z : G → ℝ) (r q : V → ℝ)
    (ha : ∀ h ∈ s, ∀ v ∈ t, 0 < a h v)
    (hl : ∀ h ∈ s, ∀ v ∈ t, 0 < l h v)
    (hq : ∀ v ∈ t, 0 < q v)
    (hn : ∀ v ∈ t, ∑ h ∈ s, a h v*l h v = q v)
    (hw : ∀ h ∈ s, ∑ v ∈ t, (r v)^2*(a h v/l h v) ≤ 1) :
    ∑ v ∈ t, (r v)^2*((∑ h ∈ s, z h*a h v)^2/q v) ≤ ∑ h ∈ s, (z h)^2 := by
  calc
    _ ≤ ∑ v ∈ t, ∑ h ∈ s, (z h)^2*((r v)^2*(a h v/l h v)) := by
      refine sum_le_sum (fun v hv => ?_)
      have k := columnCauchy s (fun h => a h v) (fun h => l h v) z (q v)
        (fun h hh => ha h hh v hv) (fun h hh => hl h hh v hv) (hq v hv) (hn v hv)
      apply (mul_le_mul_of_nonneg_left k (sq_nonneg (r v))).trans_eq
      rw [mul_sum]
      exact sum_congr rfl (fun _ _ => by ring)
    _ ≤ _ := by
      rw [sum_comm]
      refine sum_le_sum (fun h hh => ?_)
      rw [← mul_sum]
      simpa using mul_le_mul_of_nonneg_left (hw h hh) (sq_nonneg (z h))

theorem finiteDQ3 {G V E : Type*} (s : Finset G) (t : Finset V) (u : Finset E)
    (a : G → V → ℝ) (b : V → E → ℝ) (d : G → E → ℝ)
    (p : G → ℝ) (r : G → V → ℝ) (q : V → ℝ) (z : G → G → ℝ)
    (ha : ∀ i ∈ s, ∀ v ∈ t, 0 < a i v) (hp : ∀ i ∈ s, 0 < p i)
    (hb : ∀ v ∈ t, ∀ e ∈ u, 0 ≤ b v e)
    (hd : ∀ i ∈ s, ∀ e ∈ u, 0 < d i e)
    (hr : ∀ i ∈ s, ∀ v ∈ t, 0 < r i v) (hq : ∀ v ∈ t, 0 < q v)
    (he : ∀ i ∈ s, ∀ e ∈ u, ∑ v ∈ t, a i v/p i*b v e = d i e)
    (hv : ∀ i ∈ s, ∀ v ∈ t, ∑ e ∈ u, b v e*d i e = r i v)
    (hn : ∀ i ∈ s, ∑ e ∈ u, (d i e)^2 = 1)
    (hc : ∀ v ∈ t, ∑ i ∈ s, a i v*(p i*r i v) = q v) :
    ∑ i ∈ s, ∑ v ∈ t, (a i v*(p i*r i v))*(a i v/p i*r i v/q v)*
       ((∑ h ∈ s, z i h*a h v)/a i v)^2 ≤ ∑ i ∈ s, ∑ h ∈ s, (z i h)^2 := by
  refine sum_le_sum (fun i hi => ?_)
  calc
    _ = ∑ v ∈ t, (r i v)^2*((∑ h ∈ s, z i h*a h v)^2/q v) := by
      exact sum_congr rfl (fun v h => scalarRatio _ _ _ _ _ (ha i hi v h) (hp i hi) (hq v h))
    _ ≤ _ := by
      refine rowContraction s t a (fun h v => p h*r h v) (z i) (r i) q ha
        (fun h hh v h' => mul_pos (hp h hh) (hr h hh v h')) hq hc ?_
      intro h hh
      have k := externalNorm t u (fun v => a h v/p h) b (d i) (d h) (r i) (r h)
        (fun v h' => (div_pos (ha h hh v h') (hp h hh)).le)
        hb (hd h hh) (hr h hh) (hv i hi) (hv h hh) (he h hh) (hn i hi)
      refine le_trans (le_of_eq ?_) k
      exact sum_congr rfl (fun v _ => by ring)

-- The calibration solves a positive integral equation on the column side.
theorem calibratedColumn {G V : Type*} (s : Finset G) (t : Finset V)
    (a : G → V → ℝ) (u : G → ℝ) (f w : V → ℝ)
    (hu : ∀ i ∈ s, ∑ v ∈ t, w v*f v*a i v = u i)
    (hc : ∀ v ∈ t, f v*(∑ x ∈ t, (∑ i ∈ s, a i v*a i x)*(w x*f x)) = 1) :
    ∀ v ∈ t, f v*(∑ i ∈ s, u i*a i v) = 1 := by
  intro v hv
  have e : (∑ i ∈ s, u i*a i v) =
      ∑ x ∈ t, (∑ i ∈ s, a i v*a i x)*(w x*f x) := by
    calc
      _ = ∑ i ∈ s, ∑ x ∈ t, a i v*a i x*(w x*f x) := by
        refine sum_congr rfl (fun i hi => ?_)
        rw [← hu i hi, sum_mul]
        exact sum_congr rfl (fun _ _ => by ring)
      _ = _ := by
        rw [sum_comm]
        exact sum_congr rfl (fun _ _ => (sum_mul _ _ _).symm)
  rw [e]
  exact hc v hv

theorem trialNormalization {G : Type*} (s : Finset G) (a u : G → ℝ)
    (f : ℝ) (h : f*(∑ i ∈ s, u i*a i) = 1) :
    ∑ i ∈ s, u i*a i*f = 1 := by
  rw [← sum_mul, mul_comm, h]

theorem calibratedRow {V : Type*} (t : Finset V)
    (a f w : V → ℝ) (u : ℝ)
    (h : ∑ v ∈ t, w v*f v*a v = u) :
    ∑ v ∈ t, w v*(u*a v*f v) = u^2 := by
  calc
    _ = u*∑ v ∈ t, w v*f v*a v := by
      rw [mul_sum]
      exact sum_congr rfl (fun _ _ => by ring)
    _ = u^2 := by rw [h, sq]

theorem calibratedNorm {G V : Type*} (s : Finset G) (t : Finset V)
    (w : V → ℝ) (u : G → ℝ) (sg : G → V → ℝ)
    (hw : ∑ v ∈ t, w v = 1)
    (hr : ∀ i ∈ s, ∑ v ∈ t, w v*sg i v = (u i)^2)
    (hc : ∀ v ∈ t, ∑ i ∈ s, sg i v = 1) :
    ∑ i ∈ s, (u i)^2 = 1 := by
  calc
    _ = ∑ i ∈ s, ∑ v ∈ t, w v*sg i v :=
      sum_congr rfl (fun i hi => (hr i hi).symm)
    _ = ∑ v ∈ t, w v := by
      rw [sum_comm]
      refine sum_congr rfl (fun v hv => ?_)
      rw [← mul_sum, hc v hv, mul_one]
    _ = 1 := hw

theorem trialRowCost (p r n y j : ℝ) (hp : 0 < p) (hn : 0 < n)
    (h : p*(r*j*y^2) ≤ n) :
    r*(j*p/n)*y^2 ≤ 1 := by
  have h1 : p*(r*j*y^2)/n ≤ 1 := (div_le_one hn).mpr h
  have h2 : r*(j*p/n)*y^2 = p*(r*j*y^2)/n := by field_simp
  rw [h2]
  exact h1

theorem exponentialReverse {V : Type*} (t : Finset V)
    (r q sg : V → ℝ) (nu : ℝ)
    (hr : ∀ v ∈ t, 0 < r v) (hq : ∀ v ∈ t, 0 < q v)
    (hn : 0 < nu) (hc : ∑ v ∈ t, q v*sg v = nu) :
    ∑ v ∈ t, r v*((sg v/nu)/(r v/q v)) = 1 := by
  calc
    _ = ∑ v ∈ t, q v*sg v/nu := by
      refine sum_congr rfl (fun v hv => ?_)
      have hp := hr v hv
      have hq' := hq v hv
      field_simp
    _ = 1 := by rw [← sum_div, hc, div_self hn.ne']

theorem trialReverse {G : Type*} (s : Finset G)
    (mu sg : G → ℝ) (n : G → ℝ)
    (hm : ∀ i ∈ s, 0 < mu i) (hn : ∀ i ∈ s, 0 < n i)
    (hs : ∑ i ∈ s, sg i = 1) :
    ∑ i ∈ s, mu i*((sg i/n i)/(mu i/n i)) = 1 := by
  refine Eq.trans (sum_congr rfl ?_) hs
  intro i hi
  have hp := hm i hi
  have hn' := hn i hi
  field_simp

theorem trialCostSandwich (I D E : ℝ) (hl : I+D-2*E ≤ 0) (hr : E-(I+D) ≤ 0) :
    (I+D)/2 ≤ E ∧ E ≤ I+D := by constructor <;> linarith

theorem rankOneHS {G : Type*} (s : Finset G) (u : G → ℝ)
    (hn : ∑ i ∈ s, (u i)^2 = 1) :
    ∑ i ∈ s, ∑ h ∈ s, (u i*u h)^2 = 1 := by
  simp only [mul_pow, ← mul_sum, hn, mul_one]

theorem rankOneRatio {G : Type*} (s : Finset G) (u a : G → ℝ)
    (x y : ℝ) :
    (∑ i ∈ s, (x*u i)*a i)/y = x*(∑ i ∈ s, u i*a i)/y := by
  simp only [mul_assoc, ← mul_sum]

theorem trialSwap {G V : Type*} (s : Finset G) (t : Finset V)
    (a : G → V → ℝ) (u : G → ℝ) (w f : V → ℝ)
    (i : G) (v : V) (hi : i ∈ s) (hv : v ∈ t)
    (ha : ∀ h ∈ s, ∀ x ∈ t, 0 < a h x)
    (hu : ∀ h ∈ s, ∑ x ∈ t, w x*f x*a h x = u h) :
    (∑ h ∈ s, ∑ x ∈ t, (w x*(u h*a h x*f x))*
        (a h v*a i x/(a i v*a h x))) =
        u i*(∑ h ∈ s, u h*a h v)/a i v := by
  calc
    _ = ∑ h ∈ s, ∑ x ∈ t, w x*f x*a i x*(u h*a h v/a i v) := by
      refine sum_congr rfl (fun h hh => sum_congr rfl (fun x hx => ?_))
      have hp := ha i hi v hv
      have hk := ha h hh x hx
      field_simp
    _ = ∑ h ∈ s, u i*(u h*a h v/a i v) := by
      refine sum_congr rfl (fun h _ => ?_)
      rw [← sum_mul, hu i hi]
    _ = _ := by rw [← mul_sum, ← sum_div, mul_div_assoc]

theorem referenceSwap {G : Type*} (s : Finset G)
    (a b : G → ℝ) (x y z : ℝ) (hx : 0 < x) (hz : 0 < z)
    (hb : ∀ i ∈ s, 0 < b i) :
    ∑ i ∈ s, ((b i)^2/z)*(a i*y/(x*b i)) =
    y/x*((∑ i ∈ s, a i*b i)/z) := by
  rw [sum_div, mul_sum]
  refine sum_congr rfl (fun i hi => ?_)
  have hp := hb i hi
  field_simp

theorem signBelowRatio (x y : ℝ) (hx : 0 < x) (hy : 0 ≤ y) :
    (if x ≤ y then (1 : ℝ) else 0) ≤ y/x := by
  split
  · exact (one_le_div hx).mpr ‹x ≤ y›
  · exact div_nonneg hy hx.le

theorem trialMass (i y l : ℝ) (h : i-2*y ≤ l) : i ≤ 2*y+l := by linarith

theorem weightedRank {G : Type*} (s : Finset G) (a u : G → ℝ)
    (x : ℝ) (hx : 0 < x)
    (ha : ∀ i ∈ s, 0 < a i) (hu : ∀ i ∈ s, 0 < u i) :
    ∑ i ∈ s, (if x ≤ a i/u i then (u i)^2 else 0) ≤
      (∑ i ∈ s, u i*a i)/x := by
  rw [sum_div]
  refine sum_le_sum (fun i hi => ?_)
  have hp := hu i hi
  have hp' := ha i hi
  split
  · next h =>
      rw [le_div_iff₀ hx]
      have h' := (le_div_iff₀ hp).mp h
      nlinarith [mul_le_mul_of_nonneg_left h' hp.le]
  · positivity

theorem rankSet {G : Type*} (s : Finset G) (a w : G → ℝ)
    (t : ℝ) (ht : 0 ≤ t) (hw : ∀ i ∈ s, 0 ≤ w i) :
    (∑ i ∈ s, if (∑ j ∈ s, if a i ≤ a j then w j else 0) ≤ t then w i else 0) ≤ t := by
  classical
  let b := s.filter (fun i => (∑ j ∈ s, if a i ≤ a j then w j else 0) ≤ t)
  rw [← sum_filter]
  change (∑ i ∈ b, w i) ≤ t
  by_cases h : b.Nonempty
  · obtain ⟨i, hi, hm⟩ := exists_min_image b a h
    have hk : (∑ j ∈ s, if a i ≤ a j then w j else 0) ≤ t := (mem_filter.mp hi).2
    rw [← sum_filter] at hk
    apply le_trans _ hk
    apply sum_le_sum_of_subset_of_nonneg
    · intro j hj
      exact mem_filter.mpr ⟨(mem_filter.mp hj).1, hm j hj⟩
    · intro j hj _
      exact hw j (mem_filter.mp hj).1
  · rw [not_nonempty_iff_eq_empty.mp h, sum_empty]
    exact ht

-- Counting four corners under an arbitrary true pair law. Weights in
-- argument b are the density times the indicator of the retained event.
theorem squareJensen {I : Type*} (s : Finset I) (w x : I → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hn : ∑ i ∈ s, w i = 1) :
    (∑ i ∈ s, w i*x i)^2 ≤ ∑ i ∈ s, w i*(x i)^2 := by
  have k : (∑ i ∈ s, w i*x i)^2 ≤
      (∑ i ∈ s, w i)*(∑ i ∈ s, w i*(x i)^2) := by
    refine sum_sq_le_sum_mul_sum_of_sq_le_mul s hw
      (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _)) ?_
    exact fun _ _ => le_of_eq (by ring)
  simpa only [hn, one_mul] using k

theorem reverseIntegrals {I J : Type*} (s : Finset I) (t : Finset J)
    (p : I → ℝ) (q : J → ℝ) (f : I → J → ℝ) :
    ∑ i ∈ s, p i*(∑ j ∈ t, q j*f i j) =
    ∑ j ∈ t, q j*(∑ i ∈ s, p i*f i j) := by
  simp only [mul_sum]
  rw [sum_comm]
  exact sum_congr rfl (fun _ _ => sum_congr rfl (fun _ _ => by ring))

theorem pairJensen {I : Type*} (s : Finset I) (p : I → ℝ)
    (f : I → I → ℝ) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hn : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*(∑ h ∈ s, p h*f i h))^2 ≤
    ∑ i ∈ s, p i*(∑ h ∈ s, p h*(f i h)^2) := by
  refine (squareJensen s p _ hp hn).trans (sum_le_sum (fun i hi => ?_))
  exact mul_le_mul_of_nonneg_left (squareJensen s p (f i) hp hn) (hp i hi)

theorem fourCorners {G V : Type*} (s : Finset G) (t : Finset V)
    (p : G → ℝ) (q : V → ℝ) (b : G → V → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ v ∈ t, 0 ≤ q v)
    (hn : ∑ i ∈ s, p i = 1) (hm : ∑ v ∈ t, q v = 1) :
    (∑ i ∈ s, p i*(∑ v ∈ t, q v*b i v))^4 ≤
    ∑ i ∈ s, p i*(∑ h ∈ s, p h*(∑ v ∈ t, q v*(b i v*b h v))^2) := by
  have e : (∑ v ∈ t, q v*(∑ i ∈ s, p i*b i v)^2) =
      ∑ i ∈ s, p i*(∑ h ∈ s, p h*(∑ v ∈ t, q v*(b i v*b h v))) := by
    calc
      _ = ∑ v ∈ t, q v*(∑ i ∈ s, p i*(∑ h ∈ s, p h*(b i v*b h v))) := by
        refine sum_congr rfl (fun v _ => congrArg (fun x => q v*x) ?_)
        rw [sq, sum_mul]
        refine sum_congr rfl (fun i _ => ?_)
        rw [mul_sum, mul_sum]
        exact sum_congr rfl (fun _ _ => by ring)
      _ = _ := by
        rw [reverseIntegrals t s]
        exact sum_congr rfl (fun i _ => congrArg (fun x => p i*x)
          (reverseIntegrals t s q p (fun v h => b i v*b h v)))
  have j := squareJensen t q (fun v => ∑ i ∈ s, p i*b i v) hq hm
  rw [e] at j
  rw [reverseIntegrals s t, show (4 : ℕ) = 2*2 by norm_num, pow_mul]
  exact (pow_le_pow_left₀ (sq_nonneg _) j 2).trans
    (pairJensen s p (fun i h => ∑ v ∈ t, q v*(b i v*b h v)) hp hn)

theorem expandSquare {I : Type*} (s : Finset I) (p x : I → ℝ) :
    (∑ i ∈ s, p i*x i)^2 =
    ∑ i ∈ s, p i*(∑ j ∈ s, p j*(x i*x j)) := by
  rw [sq, sum_mul]
  refine sum_congr rfl (fun _ _ => ?_)
  rw [mul_sum, mul_sum]
  exact sum_congr rfl (fun _ _ => by ring)

theorem eitherDirection (a b d x y : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hd : 0 ≤ d)
    (hu : a ≤ d) (hv : b ≤ d) :
    a*b ≤ d*((if x ≤ y then a else 0) + (if y ≤ x then b else 0)) := by
  split <;> split
  · nlinarith [mul_le_mul_of_nonneg_left hv ha, mul_nonneg hd hb]
  · nlinarith [mul_le_mul_of_nonneg_left hv ha]
  · nlinarith [mul_le_mul_of_nonneg_left hu hb]
  · linarith

theorem cycleLossCell (x y a b k : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hk : 0 ≤ k)
    (hua : a ≤ k) (hub : b ≤ k) (hx : 0 < x) (hy : 0 < y) :
    a*b ≤ k*((if 1 ≤ y/x then a else 0) + (if 1 ≤ x/y then b else 0)) := by
  simp only [one_le_div hx, one_le_div hy]
  exact eitherDirection a b k x y ha hb hk hua hub

theorem finiteDQ19 {G V : Type*} (s : Finset G) (t : Finset V)
    (p : G → ℝ) (q : V → ℝ) (b : G → V → ℝ) (a : G → V → ℝ)
    (d : ℝ) (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ v ∈ t, 0 ≤ q v)
    (hn : ∑ i ∈ s, p i = 1) (hm : ∑ v ∈ t, q v = 1)
    (hb : ∀ i ∈ s, ∀ v ∈ t, 0 ≤ b i v)
    (hu : ∀ i ∈ s, ∀ v ∈ t, b i v ≤ d) :
    (∑ i ∈ s, p i*(∑ v ∈ t, q v*b i v))^4 ≤
    2*d^2*(∑ i ∈ s, p i*(∑ h ∈ s, p h*(∑ v ∈ t, q v*(∑ w ∈ t, q w*
      (if a i v*a h w ≤ a i w*a h v then b i v*b h w else 0))))) := by
  apply (fourCorners s t p q b hp hq hn hm).trans
  rw [mul_sum]
  refine sum_le_sum (fun i hi => ?_)
  rw [mul_left_comm _ (p i)]
  refine mul_le_mul_of_nonneg_left ?_ (hp i hi)
  rw [mul_sum]
  refine sum_le_sum (fun h hh => ?_)
  rw [mul_left_comm _ (p h)]
  refine mul_le_mul_of_nonneg_left ?_ (hp h hh)
  let y : V → V → ℝ := fun v w =>
    if a i v*a h w ≤ a i w*a h v then b i v*b h w else 0
  have swap : (∑ v ∈ t, q v*(∑ w ∈ t, q w*y v w)) =
       ∑ v ∈ t, q v*(∑ w ∈ t, q w*y w v) := reverseIntegrals t t q q y
  rw [expandSquare]
  calc
    _ ≤ ∑ v ∈ t, q v*(∑ w ∈ t, q w*(d^2*(y v w+y w v))) := by
      refine sum_le_sum (fun v hv => mul_le_mul_of_nonneg_left
        (sum_le_sum (fun w hw => mul_le_mul_of_nonneg_left ?_ (hq w hw))) (hq v hv))
      have hd : 0 ≤ d := (hb i hi v hv).trans (hu i hi v hv)
      have k := eitherDirection (b i v*b h w) (b i w*b h v) (d^2)
        (a i v*a h w) (a i w*a h v)
        (mul_nonneg (hb i hi v hv) (hb h hh w hw))
        (mul_nonneg (hb i hi w hw) (hb h hh v hv)) (sq_nonneg d)
        (by rw [sq]; exact mul_le_mul (hu i hi v hv) (hu h hh w hw) (hb h hh w hw) hd)
        (by rw [sq]; exact mul_le_mul (hu i hi w hw) (hu h hh v hv) (hb h hh v hv) hd)
      exact (show b i v*b h v*(b i w*b h w) = b i v*b h w*(b i w*b h v) by ring).trans_le k
    _ = d^2*((∑ v ∈ t, q v*(∑ w ∈ t, q w*y v w)) +
           (∑ v ∈ t, q v*(∑ w ∈ t, q w*y w v))) := by
      simp only [mul_add, sum_add_distrib, mul_sum]
      congr 1 <;> refine sum_congr rfl (fun _ _ => ?_) <;>
        exact sum_congr rfl (fun _ _ => by ring)
    _ = _ := by rw [← swap]; dsimp [y]; ring

-- A two-cycle with a weight on just the first row, DQ25--26.
theorem productInversion (x y z w a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    2*(x*y)*(z*w) ≤ (x^2*y^2)*(b/a)+(z^2*w^2)*(a/b) := by
  have k := sq_nonneg (x*y*b-z*w*a)
  field_simp
  nlinarith

theorem reversePairSum {I : Type*} (s : Finset I)
    (a b c : I → I → ℝ)
    (hp : ∀ i ∈ s, ∀ j ∈ s, 2*c i j ≤ a i j+b i j)
    (hr : ∀ i ∈ s, ∀ j ∈ s, b i j = a j i) :
    ∑ i ∈ s, ∑ j ∈ s, c i j ≤ ∑ i ∈ s, ∑ j ∈ s, a i j := by
  have h := sum_le_sum (s:=s) (fun i hi => sum_le_sum (s:=s) (hp i hi))
  have e : ∑ i ∈ s, ∑ j ∈ s, b i j = ∑ i ∈ s, ∑ j ∈ s, a i j := by
    rw [sum_comm]
    exact sum_congr rfl (fun i hi => sum_congr rfl (fun j hj => hr j hj i hi))
  simp only [← mul_sum, sum_add_distrib, e] at h
  linarith

theorem logWeightRing {V : Type*} (t : Finset V)
    (a b x y w : V → ℝ)
    (ha : ∀ v ∈ t, 0 < a v) (hb : ∀ v ∈ t, 0 < b v) :
    (∑ v ∈ t, w v*x v*y v)^2 ≤
    ∑ v ∈ t, ∑ l ∈ t, (w v*x v)^2*(y l)^2*(b v*a l/(a v*b l)) := by
  rw [sq, sum_mul]
  simp only [mul_sum]
  let f : V → V → ℝ := fun v l => (w v*x v)^2*(y l)^2*(b v*a l/(a v*b l))
  refine reversePairSum t f (fun v l => f l v) _ ?_ (fun _ _ _ _ => rfl)
  intro v hv l hl
  have k := productInversion (w v*x v) (y l) (w l*x l) (y v) (a v*b l)
    (b v*a l) (mul_pos (ha v hv) (hb l hl)) (mul_pos (hb v hv) (ha l hl))
  dsimp [f]
  rw [mul_comm (b l) (a v), mul_comm (a l) (b v)]
  exact (show 2*(w v*x v*y v*(w l*x l*y l)) =
    2*(w v*x v*y l)*(w l*x l*y v) by ring).trans_le k

theorem firstWeightBound {G V : Type*} (s : Finset G) (t : Finset V)
    (a x w : G → V → ℝ)
    (ha : ∀ i ∈ s, ∀ v ∈ t, 0 < a i v) :
    ∑ i ∈ s, ∑ h ∈ s, (∑ v ∈ t, w i v*x i v*x h v)^2 ≤
    ∑ i ∈ s, ∑ v ∈ t, (w i v*x i v)^2 *
      (∑ h ∈ s, ∑ l ∈ t, (x h l)^2*(a h v*a i l/(a i v*a h l))) := by
  refine sum_le_sum (fun i hi => ?_)
  calc
    _ ≤ ∑ h ∈ s, ∑ v ∈ t, ∑ l ∈ t,
        (w i v*x i v)^2*(x h l)^2*(a h v*a i l/(a i v*a h l)) :=
      sum_le_sum (fun h hh => logWeightRing t (a i) (a h) (x i) (x h) (w i)
        (ha i hi) (ha h hh))
    _ = _ := by rw [sum_comm]; simp only [mul_sum, mul_assoc]

theorem gramProjection {G : Type*} (s : Finset G)
    (d : G → ℝ) (v : G → G → ℝ) (hd : ∑ i ∈ s, (d i)^2 = 1) :
    (∑ i ∈ s, d i*(∑ h ∈ s, d h*v i h))^2 ≤
        ∑ i ∈ s, ∑ h ∈ s, (v i h)^2 := by
  have k := sum_mul_sq_le_sq_mul_sq s d (fun i => ∑ h ∈ s, d h*v i h)
  rw [hd, one_mul] at k
  refine k.trans (sum_le_sum (fun i _ => ?_))
  simpa only [hd, one_mul] using sum_mul_sq_le_sq_mul_sq s d (v i)

theorem weightedProjection {G V : Type*} (s : Finset G) (t : Finset V)
    (x w : G → V → ℝ) (d : G → ℝ) (m : V → ℝ)
    (hm : ∀ v ∈ t, ∑ h ∈ s, d h*x h v = m v)
    (hd : ∑ i ∈ s, (d i)^2 = 1) :
    (∑ i ∈ s, ∑ v ∈ t, d i*(w i v*x i v)*m v)^2 ≤
    ∑ i ∈ s, ∑ h ∈ s, (∑ v ∈ t, w i v*x i v*x h v)^2 := by
  have e : (∑ i ∈ s, ∑ v ∈ t, d i*(w i v*x i v)*m v) =
      ∑ i ∈ s, d i*(∑ h ∈ s, d h*(∑ v ∈ t, w i v*x i v*x h v)) := by
    refine sum_congr rfl (fun i _ => ?_)
    simp only [mul_sum]
    rw [sum_comm (s:=s) (t:=t)]
    refine sum_congr rfl (fun v hv => ?_)
    rw [← hm v hv, mul_sum]
    exact sum_congr rfl (fun _ _ => by ring)
  rw [e]
  exact gramProjection s d (fun i h => ∑ v ∈ t, w i v*x i v*x h v) hd

theorem dualSubstitution (a b c d : ℝ) (hc : 0 < c) (hd : 0 < d) :
    a*(a*b/(c*d)*c)*b = a^2*b^2/d ∧
       (a*b/(c*d)*c)^2*d = a^2*b^2/d := by
  constructor <;> field_simp

theorem finiteDQ26 {G V : Type*} (s : Finset G) (t : Finset V)
    (a x d2 : G → V → ℝ) (d : G → ℝ) (m : V → ℝ)
    (ha : ∀ i ∈ s, ∀ v ∈ t, 0 < a i v)
    (hx : ∀ i ∈ s, ∀ v ∈ t, 0 < x i v)
    (hr : ∀ i ∈ s, ∀ v ∈ t, 0 < d2 i v)
    (he : ∀ i ∈ s, ∀ v ∈ t, (∑ h ∈ s, ∑ l ∈ t,
       (x h l)^2*(a h v*a i l/(a i v*a h l))) = d2 i v)
    (hm : ∀ v ∈ t, ∑ h ∈ s, d h*x h v = m v)
    (hd : ∑ i ∈ s, (d i)^2 = 1) :
    ∑ i ∈ s, ∑ v ∈ t, (d i)^2*(m v)^2/d2 i v ≤ 1 := by
  let w : G → V → ℝ := fun i v => d i*m v/(x i v*d2 i v)
  have h := (weightedProjection s t x w d m hm hd).trans (firstWeightBound s t a x w ha)
  let R := ∑ i ∈ s, ∑ v ∈ t, (d i)^2*(m v)^2/d2 i v
  have ha' : (∑ i ∈ s, ∑ v ∈ t, d i*(w i v*x i v)*m v) = R :=
    sum_congr rfl (fun i hi => sum_congr rfl (fun v hv =>
      (dualSubstitution _ _ _ _ (hx i hi v hv) (hr i hi v hv)).1))
  have h' : R^2 ≤ R := by
    rw [ha'] at h
    refine h.trans_eq (sum_congr rfl (fun i hi => sum_congr rfl (fun v hv => ?_)))
    rw [he i hi v hv]
    exact (dualSubstitution _ _ _ _ (hx i hi v hv) (hr i hi v hv)).2
  change R ≤ 1
  nlinarith [sq_nonneg (R-1)]

theorem holderIdentity (j h d : ℝ) (hh : 0 < h) (hj : 0 < j) (hd : 0 < d) :
    (h^2/(j^2*d))*(1/(j*h))^2 = 1/(j^4*d) := by field_simp

theorem inverseYoung (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    3*(a*b^2) ≤ a^3+2*b^3 := by
  have h := mul_nonneg (sq_nonneg (a-b)) (show 0 ≤ a+2*b by linarith)
  nlinarith only [h]

theorem finiteDQ28 {I : Type*} (s : Finset I) (p a b : I → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (ha : ∀ i ∈ s, 0 ≤ a i) (hb : ∀ i ∈ s, 0 ≤ b i)
    (hl : ∑ i ∈ s, p i*(a i)^3 ≤ 1) (hr : ∑ i ∈ s, p i*(b i)^3 = 1) :
    ∑ i ∈ s, p i*(a i*(b i)^2) ≤ 1 := by
  have h : 3*(∑ i ∈ s, p i*(a i*(b i)^2)) ≤
      (∑ i ∈ s, p i*(a i)^3)+2*(∑ i ∈ s, p i*(b i)^3) := by
    rw [mul_sum, mul_sum, ← sum_add_distrib]
    refine sum_le_sum (fun i hi => ?_)
    have z := mul_le_mul_of_nonneg_left (inverseYoung _ _ (ha i hi) (hb i hi)) (hp i hi)
    linarith
  linarith

-- Positive transfer, report changes, and an adaptive reference.
theorem secondInsertion {G V : Type*} (s : Finset G) (t : Finset V)
    (a l : G → V → ℝ) (i : G) (v : V)
    (hi : i ∈ s) (hv : v ∈ t) (ha : ∀ h ∈ s, ∀ w ∈ t, 0 < a h w) :
    (∑ h ∈ s, ∑ w ∈ t, a h w*l h w*(a h v*a i w/(a i v*a h w))) =
     (∑ h ∈ s, (∑ w ∈ t, a i w*l h w)*a h v)/a i v := by
  rw [sum_div]
  refine sum_congr rfl (fun h hh => ?_)
  rw [sum_mul, sum_div]
  refine sum_congr rfl (fun w hw => ?_)
  have hx := ha i hi v hv
  have hy := ha h hh w hw
  field_simp

theorem mixedTrace {G V : Type*} (s : Finset G) (t : Finset V)
    (a l : G → V → ℝ) (z : G → G → ℝ)
    (ha : ∀ h ∈ s, ∀ v ∈ t, 0 < a h v) :
    (∑ i ∈ s, ∑ v ∈ t, a i v*l i v*((∑ h ∈ s, z i h*a h v)/a i v)) =
     ∑ i ∈ s, ∑ h ∈ s, z i h*(∑ v ∈ t, a h v*l i v) := by
  refine sum_congr rfl (fun i hi => ?_)
  simp only [mul_sum]
  rw [sum_comm (s:=s) (t:=t)]
  refine sum_congr rfl (fun v hv => ?_)
  rw [sum_div, mul_sum]
  refine sum_congr rfl (fun h _ => ?_)
  have hp := ha i hi v hv
  field_simp

theorem adaptiveCost {G : Type*} (s : Finset G) (u : G → G → ℝ)
    (hn : ∀ i ∈ s, ∑ j ∈ s, (u i j)^2 = 1) :
    ∑ i ∈ s, ∑ j ∈ s, (u i i*u i j)^2 = ∑ i ∈ s, (u i i)^2 := by
  refine sum_congr rfl (fun i hi => ?_)
  simp only [mul_pow, ← mul_sum, hn i hi, mul_one]

theorem chooseMinimum {G : Type*} (s : Finset G) (w u : G → ℝ)
    (hn : ∑ i ∈ s, (u i)^2 = 1) (hw : ∀ i ∈ s, (w i)^2 ≤ (u i)^2) :
    ∑ i ∈ s, (w i)^2 ≤ 1 := (sum_le_sum hw).trans_eq hn

theorem reportDenominator (a b c : ℝ) (ha : 0 < a) :
    a*b*(c/a) = b*c := by field_simp

theorem reportMarginal {E X : Type*} (s : Finset E) (t : Finset X)
    (p : E → ℝ) (q f : X → ℝ) (r : E → X → ℝ)
    (h : ∀ x ∈ t, ∑ i ∈ s, p i*r i x = q x) :
    ∑ i ∈ s, p i*(∑ x ∈ t, r i x*f x) = ∑ x ∈ t, q x*f x := by
  simp only [mul_sum]
  rw [sum_comm]
  refine sum_congr rfl (fun x hx => ?_)
  rw [← h x hx, sum_mul]
  exact sum_congr rfl (fun _ _ => by ring)

theorem reportCorrection {E X : Type*} (s : Finset E) (t : Finset X)
    (p : E → ℝ) (q : X → ℝ) (r y : E → X → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∀ x ∈ t, 0 < q x)
    (hr : ∀ i ∈ s, ∀ x ∈ t, 0 < r i x) :
    ∑ i ∈ s, ∑ x ∈ t, r i x*(y i x/(r i x/(p i*q x))) =
      ∑ x ∈ t, q x*(∑ i ∈ s, p i*y i x) := by
  rw [sum_comm]
  refine sum_congr rfl (fun x hx => ?_)
  rw [mul_sum]
  refine sum_congr rfl (fun i hi => ?_)
  have ha := hp i hi
  have hb := hq x hx
  have hc := hr i hi x hx
  field_simp

theorem reportChain (j a b c f : ℝ) :
    (j+b-c+2*f)/6 = ((j-a+2*f)+2*(a/2)+2*(b/2)-c)/6 := by ring

theorem reportPosterior (w y a b : ℝ) :
    (w+b-2*y)/5 = ((w-2*y-a)+2*(a/2)+2*(b/2))/5 := by ring

theorem reportUnclipped (j a b c f : ℝ) :
    (j+b-c+2*f)/9 = (2*(j/2-a+f)+4*(a/2)+2*(b/2)-c)/9 := by ring

theorem reportCycle (m : ℕ) (hm : 1 ≤ m) :
    2+4*(m-1)+2+1 = 4*m+1 ∧ 2*(m-1)+1+1 = 2*m := by omega

theorem reportTail (c j f d u : ℝ)
    (hc : c-j ≤ 6*u) (hj : j ≤ d) (hf : f ≤ c) : f ≤ d+6*u := by linarith

theorem bridgeLoss (x y : ℝ) : x^2-(x*(1-y))^2=x^2*(2*y-y^2) := by ring

theorem firstLoss (x y : ℝ) (hx : 0 ≤ x) (hy : y ≤ 1) :
    1-x ≤ 1-x*y := by nlinarith

theorem traceDefect (r c y : ℝ) (h : r=1-y) (h' : c ≤ r) :
    y+c ≤ 1 := by linarith

theorem projectionNearOne (a x y : ℝ) (h : a ≤ 1-2*x+y) (hy : y ≤ 1) :
    a ≤ 2*(1-x) := by linarith

theorem cycleTail (x y : ℝ) (hx : 0 < x)
    (h : x^4 ≤ x*y) : x^3 ≤ y := by
  apply le_of_mul_le_mul_left _ hx
  exact (show x*x^3=x^4 by ring).trans_le h

theorem conditionalMeanLog (i t y m : ℝ)
    (hl : i-2*y ≤ t) (hu : y-i ≤ (m-1)*i) :
    (i-t)/2 ≤ y ∧ y ≤ m*i := by constructor <;> nlinarith

-- DQ43--50, algebra of the exponential compensator and terminal posterior.
theorem heatRate (a b l : ℝ) :
    ((l*a+(1-l)*b)^2-l*a^2-(1-l)*b^2)/2 =
        l*(l-1)/2*(a-b)^2 := by ring

theorem vectorHeatRate {I : Type*} (s : Finset I) (a b : I → ℝ) (l : ℝ) :
    ((∑ i ∈ s, (l*a i+(1-l)*b i)^2) - l*(∑ i ∈ s, (a i)^2) -
        (1-l)*(∑ i ∈ s, (b i)^2))/2 =
    l*(l-1)/2*(∑ i ∈ s, (a i-b i)^2) := by
  simp only [mul_sum, ← sum_sub_distrib, sum_div]
  exact sum_congr rfl (fun i _ => heatRate _ _ _)

theorem terminalPosterior {G : Type*} (s : Finset G)
    (mu sg nu : G → ℝ) (z : ℝ) (hz : 0 < z)
    (hm : ∀ i ∈ s, 0 < mu i) (hn : ∀ i ∈ s, 0 < nu i)
    (h : ∑ i ∈ s, nu i*(sg i/nu i)^4 = z) :
    ∑ i ∈ s, mu i*((sg i/nu i)^4*(nu i/mu i)/z) = 1 := by
  calc
    _ = ∑ i ∈ s, nu i*(sg i/nu i)^4/z := by
      refine sum_congr rfl (fun i hi => ?_)
      have h1 := hm i hi
      have h2 := hn i hi
      field_simp
    _ = 1 := by rw [← sum_div, h, div_self hz.ne']

theorem densityUpdate (a b c x y z : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) :
    (a/b)^4*(b/c) =
      (x/y)^4*(y/z)*((a/x)/(b/y))^4*((b/y)/(c/z)) := by field_simp

theorem pathUpper (w y b : ℝ) :
    (w-6*b)/3 = ((4*y-w-6*b)+2*(w-2*y))/3 := by ring

theorem pathLower (w y b : ℝ) :
    (b-6*w)/10 = ((y/2-w+b/8)+(w-2*y)/4)/(1+1/4) := by ring

theorem pathTruth (j w y b k : ℝ) :
    (j-6*b-k)/4 = ((4*y-w-6*b-k)+2*(w-2*y)+(j-w))/4 := by ring

theorem pathCalibrated (j w y b : ℝ) :
    (b-12*j)/28 = ((y/2-w+b/8)+(w-2*y)+3/2*(y-j))/(1+1+3/2) := by ring

theorem pathMean (l w y b : ℝ) (hl : 0 ≤ l)
    (h : l*y-w-l*(l-1)*b/2 ≤ 0) (hw : w-2*y ≤ 0) :
    (l-2)*w ≤ l*(l-1)*b := by
  nlinarith [mul_nonpos_of_nonneg_of_nonpos hl hw]

theorem optimalPathConstants (r : ℝ) (hr : r^2=2) :
    (2+r)*(2+r-1) = r*(3+2*r) ∧ (2-r)*(2-r-1) = (-r)*(3-2*r) := by
  constructor <;> nlinarith

theorem pathTail (j b k h c z : ℝ)
    (hb : b ≤ h) (hk : k ≤ c) (hj : 6*h+c+4*z < j) :
    z < (j-6*b-k)/4 := by linarith

theorem terminalFourthCell (a b c d e : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hd : 0 < d) (he : 0 < e) :
    (a*b/d)*((a*c/e)/(a*b/d))^4 = d^3/e^4 * (a*c^4/b^3) := by field_simp

theorem cancelFirstMoments (f g x y z k : ℝ)
    (hx : x-(4*f-3*g) ≤ k) (hy : y-g ≤ k) (hz : f ≤ z) :
    x+3*y-4*z ≤ 4*k := by linarith

theorem terminalStep {I : Type*} (s : Finset I)
    (p t k : I → ℝ) (b c : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hc : 0 ≤ c)
    (hm : ∑ i ∈ s, p i*t i ≤ b)
    (ht : ∀ i ∈ s, 0 ≤ t i) (hk : ∀ i ∈ s, k i ≤ c) :
    ∑ i ∈ s, p i*(t i*k i) ≤ b*c := by
  calc
    _ ≤ ∑ i ∈ s, p i*t i*c := by
      refine sum_le_sum (fun i hi => ?_)
      rw [← mul_assoc]
      exact mul_le_mul_of_nonneg_left (hk i hi) (mul_nonneg (hp i hi) (ht i hi))
    _ ≤ _ := by rw [← sum_mul]; exact mul_le_mul_of_nonneg_right hm hc

theorem terminalScale (n b : ℝ) (hn : 0 < n) (hb : 0 < b) :
    n*b^2/(n*b^2) = 1 := by field_simp

theorem sampleWeight (w d n y : ℝ)
    (hw : 0 < w) (hd : 0 < d) (hn : 0 < n) :
    n*d*((w/(n*d))*(y/w)) = y := by field_simp

-- Controlling the last observation on good and exceptional radii.
theorem angularRescale (k b r t : ℝ) (hr : 0 < r) (ht : 0 < t)
    (h : t ≤ 2*r) : 3*(2*k^2*b^2/r) ≤ 12*k^2*b^2/t := by
  rw [← mul_div_assoc, div_le_div_iff₀ hr ht]
  nlinarith only [mul_le_mul_of_nonneg_left h (show 0 ≤ 6*k^2*b^2 by positivity)]

theorem angularExponent (x : ℝ) :
    1+2*x ≤ Real.exp (2*x) := by
  simpa only [add_comm] using Real.add_one_le_exp (2*x)

theorem angularFourth (f g x y z k : ℝ)
    (hx : x-(4*f-3*g) ≤ 12*84^2*k) (hy : y-g ≤ 12*12^2*k)
    (hz : f ≤ z) : x+3*y-4*z ≤ 89856*k := by linarith

theorem angularExceptional (a f g : ℝ)
    (hf : f ≤ 24*a) (hg : -24*a ≤ g) :
    3*(f-g) ≤ 144*a := by linarith

theorem rarePenalty (b c n : ℝ) (hn : 0 < n) :
    c*b ≤ n*b^2/16+4*c^2/n := by
  field_simp
  nlinarith [sq_nonneg (n*b-8*c)]

theorem gaussianRadius (x p c : ℝ)
    (hx : 0 ≤ x) (hu : x ≤ p) (hc : 0 ≤ c) :
    1-x+x*c ≤ Real.exp (p*c) := by
  have h := Real.add_one_le_exp (p*c)
  nlinarith [mul_le_mul_of_nonneg_right hu hc]

theorem independentTail {I : Type*} (s : Finset I) (x : I → ℝ)
    (p c : ℝ) (hc : 0 ≤ c)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hi : ∀ i ∈ s, x i ≤ 1) (hu : ∀ i ∈ s, x i ≤ p) :
    ∏ i ∈ s, (1-x i+x i*c) ≤ Real.exp (p*c)^s.card := by
  have h := prod_le_prod (s:=s) (f:=fun i => 1-x i+x i*c)
    (g:=fun _ => Real.exp (p*c))
    (fun i h => add_nonneg (sub_nonneg.mpr (hi i h)) (mul_nonneg (hx i h) hc))
    (fun i h => gaussianRadius _ _ _ (hx i h) (hu i h) hc)
  simpa using h

theorem badPower (j b k : ℝ) :
    (j-6*b)/5 = (4*((j-6*b-k)/4)+k)/5 := by ring

theorem meanCutoff (i d b k c : ℝ) (h : i+d-6*b-k ≤ 0) (hk : k ≤ c) :
    i+d ≤ 6*b+c := by linarith

-- Weak binary reads of individual coordinates.
theorem binaryProb (x : ℝ) (hl : -1 ≤ x) (hr : x ≤ 1) :
    7/16 ≤ (1+x/8)/2 ∧ (1+x/8)/2 ≤ 9/16 := by constructor <;> linarith

theorem binaryRatio (x y : ℝ)
    (hx : 7/16 ≤ x) (hu : x ≤ 9/16)
    (hy : 7/16 ≤ y) (hv : y ≤ 9/16) :
    -(2/7) ≤ x/y-1 ∧ x/y-1 ≤ 2/7 := by
  have h : 0 < y := by linarith
  constructor
  · rw [le_sub_iff_add_le, le_div_iff₀ h]
    linarith
  · rw [sub_le_iff_le_add, div_le_iff₀ h]
    linarith

theorem binaryVariance (p q : ℝ) (hl : 0 < q) (hu : q < 1) :
    q*(p/q-1)^2+(1-q)*((1-p)/(1-q)-1)^2 = (p-q)^2/(q*(1-q)) := by
  have hk : 0 < 1-q := by linarith
  field_simp
  ring

theorem binaryStandard (a b : ℝ) :
    (((1+a/8)/2-(1+b/8)/2)^2)/(((1+b/8)/2)*(1-(1+b/8)/2)) =
      ((a-b)^2/64)/(1-b^2/64) := by
  rw [show (1+a/8)/2-(1+b/8)/2 = (a-b)/16 by ring,
      show ((1+b/8)/2)*(1-(1+b/8)/2) = (1-b^2/64)/4 by ring, div_div_eq_mul_div]
  ring

theorem binaryFourth (d : ℝ) (hl : -(2/7) ≤ d) (hu : d ≤ 2/7) :
    (1+d)^4 ≤ 1+4*d+(6+8/7+4/49)*d^2 := by
  have h : 6+4*d+d^2 ≤ 6+8/7+4/49 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hl)]
  nlinarith only [mul_le_mul_of_nonneg_right h (sq_nonneg d)]

theorem binaryPrice (x b : ℝ) (hx : 0 ≤ x) (hb : b^2 ≤ 1) :
    (6+8/7+4/49)*(x/(1-b^2/64)) ≤ 8*x := by
  rw [← mul_div_assoc, div_le_iff₀ (show 0 < 1-b^2/64 by linarith)]
  nlinarith [mul_le_mul_of_nonneg_left hb hx]

theorem binaryAffinity (a b r : ℝ) (h : ((a-b)/16)^2 ≤ 1-r^2) :
    (a-b)^2/64/8 ≤ 1-r := by
  nlinarith [sq_nonneg (1-r)]

theorem binaryNormalize {I : Type*} (s : Finset I) (p r : I → ℝ)
    (c : ℝ) (hp : ∀ i ∈ s, 0 < p i) (hc : 0 < c)
    (hn : ∑ i ∈ s, r i = c) :
    ∑ i ∈ s, p i*(r i/c/p i) = 1 := by
  calc
    _ = ∑ i ∈ s, r i/c := by
      refine sum_congr rfl (fun i hi => ?_)
      have h := hp i hi
      field_simp
    _ = 1 := by rw [← sum_div, hn, div_self hc.ne']

theorem binaryUpper (j w y k : ℝ) :
    (j-k)/4 = ((4*y-w-k)+2*(w-2*y)+(j-w))/4 := by ring

theorem binaryLower (j w y k : ℝ) :
    (-2*k-3*j)/7 = ((y/2-w-k)+(w-2*y)+3/2*(y-j))/(1+1+3/2) := by ring

theorem binaryRate (j k b : ℝ) (h : b/8 ≤ -k) :
    (b-12*j)/28 ≤ (-2*k-3*j)/7 := by linarith

-- DQ54--55, the fourfold row budget and single-sample change of measure.
theorem conditionalFour (i w r c k : ℝ)
    (h : i ≤ w) (hc : w-2*r ≤ c)
    (ht : 4*r-w-k ≤ 0) : i ≤ k+2*c := by linarith

theorem oneBitPenalty (i j y a b : ℝ)
    (h : i ≤ j+b) (hk : j ≤ 6*y+a+2*(2*b)) :
    i ≤ 6*y+a+5*b := by linarith

theorem switchedMean (i y z n b e c : ℝ)
    (hi : i ≤ 6*y+c) (hy : y ≤ z+4*n*(n*b^2)*(2*e)) :
    i ≤ 6*z+c+48*n^2*b^2*e := by linarith

theorem switchedTail (a b x y c d h e : ℝ)
    (ha : a ≤ b+x) (hb : b ≤ y+2*c+d) (hy : y ≤ h+2*e) :
    a ≤ h+2*e+x+2*c+d := by linarith

#print axioms scalarRatio
#print axioms armUnit
#print axioms externalCauchy
#print axioms externalNorm
#print axioms columnCauchy
#print axioms rowContraction
#print axioms finiteDQ3
#print axioms calibratedColumn
#print axioms trialNormalization
#print axioms calibratedRow
#print axioms calibratedNorm
#print axioms trialRowCost
#print axioms exponentialReverse
#print axioms trialReverse
#print axioms trialCostSandwich
#print axioms rankOneHS
#print axioms rankOneRatio
#print axioms trialSwap
#print axioms referenceSwap
#print axioms signBelowRatio
#print axioms trialMass
#print axioms weightedRank
#print axioms rankSet
#print axioms squareJensen
#print axioms reverseIntegrals
#print axioms pairJensen
#print axioms fourCorners
#print axioms expandSquare
#print axioms eitherDirection
#print axioms cycleLossCell
#print axioms finiteDQ19
#print axioms productInversion
#print axioms reversePairSum
#print axioms logWeightRing
#print axioms firstWeightBound
#print axioms gramProjection
#print axioms weightedProjection
#print axioms dualSubstitution
#print axioms finiteDQ26
#print axioms holderIdentity
#print axioms inverseYoung
#print axioms finiteDQ28
#print axioms secondInsertion
#print axioms mixedTrace
#print axioms adaptiveCost
#print axioms chooseMinimum
#print axioms reportDenominator
#print axioms reportMarginal
#print axioms reportCorrection
#print axioms reportChain
#print axioms reportPosterior
#print axioms reportUnclipped
#print axioms reportCycle
#print axioms reportTail
#print axioms bridgeLoss
#print axioms firstLoss
#print axioms traceDefect
#print axioms projectionNearOne
#print axioms cycleTail
#print axioms conditionalMeanLog
#print axioms heatRate
#print axioms vectorHeatRate
#print axioms terminalPosterior
#print axioms densityUpdate
#print axioms pathUpper
#print axioms pathLower
#print axioms pathTruth
#print axioms pathCalibrated
#print axioms pathMean
#print axioms optimalPathConstants
#print axioms pathTail
#print axioms terminalFourthCell
#print axioms cancelFirstMoments
#print axioms terminalStep
#print axioms terminalScale
#print axioms sampleWeight
#print axioms angularRescale
#print axioms angularExponent
#print axioms angularFourth
#print axioms angularExceptional
#print axioms rarePenalty
#print axioms gaussianRadius
#print axioms independentTail
#print axioms badPower
#print axioms meanCutoff
#print axioms binaryProb
#print axioms binaryRatio
#print axioms binaryVariance
#print axioms binaryStandard
#print axioms binaryFourth
#print axioms binaryPrice
#print axioms binaryAffinity
#print axioms binaryNormalize
#print axioms binaryUpper
#print axioms binaryLower
#print axioms binaryRate
#print axioms conditionalFour
#print axioms oneBitPenalty
#print axioms switchedMean
#print axioms switchedTail

end Quartet216
