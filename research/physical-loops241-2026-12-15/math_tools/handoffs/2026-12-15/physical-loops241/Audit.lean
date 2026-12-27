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
namespace Loops241

/- No model of the Wilson integrals in this file. -/

open Finset
variable {ι κ : Type*}



section Entropy
theorem logCrossKL {x a p : ℝ} (hx : 0 < x) (ha : 0 < a) (hp : 0 < p) :
    x*Real.log p = x*Real.log (x/a) - x*Real.log (x/p) + x*Real.log a := by
  rw [Real.log_div hx.ne' ha.ne', Real.log_div hx.ne' hp.ne']
  ring

theorem twoLawKL (s : Finset ι) (m z a p : ι → ℝ)
    (hm : ∀ i ∈ s, 0 < m i) (hz : ∀ i ∈ s, 0 < z i)
    (ha : ∀ i ∈ s, 0 < a i) (hp : ∀ i ∈ s, 0 < p i)
    (he : ∑ i ∈ s, m i * Real.log (a i) = ∑ i ∈ s, z i * Real.log (a i)) :
    (∑ i ∈ s, (m i-z i)*Real.log (p i)) =
       (∑ i ∈ s, m i*Real.log (m i/a i)) - (∑ i ∈ s, m i*Real.log (m i/p i))
       - (∑ i ∈ s, z i*Real.log (z i/a i)) + (∑ i ∈ s, z i*Real.log (z i/p i)) := by
  have e₁ : ∑ i ∈ s, m i * Real.log (p i) =
      ∑ i ∈ s, (m i*Real.log (m i/a i) - m i*Real.log (m i/p i) + m i*Real.log (a i)) :=
    Finset.sum_congr rfl fun i hi => logCrossKL (hm i hi) (ha i hi) (hp i hi)
  have e₂ : ∑ i ∈ s, z i * Real.log (p i) =
      ∑ i ∈ s, (z i*Real.log (z i/a i) - z i*Real.log (z i/p i) + z i*Real.log (a i)) :=
    Finset.sum_congr rfl fun i hi => logCrossKL (hz i hi) (ha i hi) (hp i hi)
  simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib] at e₁ e₂
  simp only [sub_mul, Finset.sum_sub_distrib]
  linarith

theorem factorLog {a b c m n : ℝ} (ha : 0<a) (hb : 0<b)
    (hc : 0<c) (hm : 0<m) (hn : 0<n) :
    Real.log (a*b/(c*m*n)) =
    Real.log (a/m)+Real.log (b/n)-Real.log c := by
  simp only [Real.log_div (by positivity : a*b ≠ 0) (by positivity : c*m*n ≠ 0),
    Real.log_mul ha.ne' hb.ne', Real.log_mul (by positivity : c*m ≠ 0) hn.ne',
    Real.log_mul hc.ne' hm.ne', Real.log_div ha.ne' hm.ne',
    Real.log_div hb.ne' hn.ne']
  ring

theorem conditionalKL {m p r c : ℝ} (hm : 0<m) (hp : 0<p)
    (hr : 0<r) (hc : 0<c) (h : p ≤ c*r) :
    m*Real.log (m/r) ≤ m*Real.log (m/p) + m*Real.log c := by
  have hl := Real.log_le_log hp h
  rw [Real.log_mul hc.ne' hr.ne'] at hl
  rw [Real.log_div hm.ne' hr.ne', Real.log_div hm.ne' hp.ne']
  nlinarith

theorem polygonLoss {z j l pend : ℝ} (h : z ≤ l*j+l*j-pend) :
    z + pend ≤ 2*l*j := by linarith

theorem bridgePair {cost j pend : ℝ} (h : cost ≤ 2*j-pend) (hj : pend=j) :
    cost ≤ j := by linarith

theorem loopKL {n j loss endpt T b u v c : ℝ}
    (hz : loss+endpt ≤ n*j) (hp : 0 ≤ u)
    (hc : c=T-b-loss+u) (hs : v ≤ endpt) :
    T-b-n*j+v ≤ c := by linarith

theorem marginalBound {a b j d : ℝ} (h : a+2*b+j≤d) (hb : 0 ≤ b) :
    a+b+j ≤ d := by linarith

theorem posteriorTilt {n d a b j : ℝ} (hn : 1 ≤ n)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (h : a+2*b+j ≤ d) :
    b+n*j ≤ n*d := by
  have hh := mul_le_mul_of_nonneg_left h (show 0 ≤ n by linarith)
  nlinarith

theorem selectiveCost {n T b j C d : ℝ} (h : T-b-n*j≤C)
    (hc : b+n*j≤n*d) : T-n*d≤C := by linarith

theorem mixtureMarker {T D D' T' r a b l k n c : ℝ}
    (hd : D'=D+a+b) (ht : T'=T+b-l)
    (hl : 0 ≤ l) (ha : 0 ≤ a) (hk : k ≤ 0)
    (hn : 0 ≤ n) (h : D'-n*r+n*(-c-k) ≤ T') :
    D-n*(r+c) ≤ T := by
  nlinarith

theorem reduceSlits {n C c : ℝ} (hn : 1<n) (h : (n-1)*c≤C) :
    c ≤ C/(n-1) := by rw [le_div_iff₀ (by linarith : 0<n-1)]; nlinarith

theorem splitDefect {t t' t'' p x y : ℝ}
    (hp : p ≤ 1) (ht : 0 ≤ t'') (hy : 0 ≤ y)
    (h : t+x-y=p*t'+(1-p)*t'') : p*t'-x ≤ t := by nlinarith

theorem commonPart {eta xi m : ℝ} (h : eta-xi ≤ 1-m) :
    eta-1+m ≤ xi := by linarith

theorem oneTimeMean {C T D j a b d s : ℝ} (h : T-D-j ≤ C)
    (hD : D ≤ a+b+s) (hd : a+b+j ≤ d) : T-d-s ≤ C := by linarith

theorem sumVariational {C T d s : ℝ} (h : T-d-s ≤ C) (ht : 0 ≤ T) :
    -C-d ≤ s := by linarith

theorem exponentialTilt {c a b : ℝ} (h : -c-a ≤ b) :
    Real.exp (-c) ≤ Real.exp b * Real.exp a := by rw [← Real.exp_add]; exact Real.exp_le_exp.mpr (by linarith)

theorem doubledKL {a b d : ℝ} (h : a+b ≤ d) (ha : 0≤a) :
    a+2*b≤2*d := by linarith

theorem klCover {D T L : ℝ} (h : D ≤ L) (hT : T ≤ D) : T ≤ L := hT.trans h

theorem cylinderRank {T r j k d info : ℝ} (ht : T ≤ d+r)
    (hi : info ≤ T) (hd : d ≤ j+k) : info ≤ j+k+r := by linarith
end Entropy


section Rank
theorem finiteGauge (s : Finset ι) (mass rows cost : ι → ℝ)
    (h : ∀ i ∈ s, mass i ≤ rows i + cost i) :
    (∑ i ∈ s, mass i) ≤ (∑ i ∈ s, rows i) + ∑ i ∈ s, cost i := by
  rw [← Finset.sum_add_distrib]
  exact Finset.sum_le_sum h

theorem payOnce (s : Finset ι) (info inc fee : ι → ℝ)
    (h : ∀ i ∈ s, info i ≤ inc i + fee i) {d : ℝ}
    (hc : ∑ i ∈ s, inc i ≤ d) :
    ∑ i ∈ s, info i ≤ d + ∑ i ∈ s, fee i :=
  (finiteGauge s info inc fee h).trans (add_le_add_left hc _)

theorem prefixReroot {a b c : ℝ} (ha : 0<a) (hb : 0<b)
    (hc : 0<c) : Real.log (a/(b*c))=Real.log (a/b)-Real.log c := by
  rw [Real.log_div ha.ne' (mul_pos hb hc).ne',Real.log_div ha.ne' hb.ne',
    Real.log_mul hb.ne' hc.ne']
  ring

theorem minimumSeam (s : Finset ι) (q : ι → ℝ) (m : ℝ) :
    (∑ i ∈ s, (q i + m))= (∑ i ∈ s, q i) + (s.card : ℝ)*m := by
  simp [Finset.sum_add_distrib]

theorem closeBudget {n z r : ℝ} (hn : 2≤n) (H : z ≤ r)
    (s : ℝ) (hs : s≤n*r) : s+(n-2)*z≤2*(n-1)*r := by nlinarith

theorem retained {n a D b z : ℝ} (hn : 1<n) (ha : (n-1)*a≤D+z)
    (hd : D≤b) : a-b/(n-1) ≤ z/(n-1) := by
  rw [sub_le_iff_le_add,← add_div,le_div_iff₀ (by linarith : 0<n-1)]
  nlinarith

theorem latent (s : Finset ι) [Nonempty ι] (p : ι → ℝ) {C D J t : ℝ}
    (h : C+J-∑ i ∈ s,p i ≤ D)
    (ht : ∀ i ∈ s,p i ≤ t) (hj : ∀ i ∈ s,p i ≤ J)
    (hjt : J ≤ t) (h0 : s.Nonempty) :
    C ≤ D+((s.card : ℝ)-1)*t := by
  have hi : ∑ i ∈ s,p i ≤ (s.card : ℝ)*J := by
    exact (Finset.sum_le_sum hj).trans (by simp)
  have hs : 1 ≤ (s.card : ℝ) := by
    exact_mod_cast Finset.card_pos.mpr h0
  have h2 := Finset.sum_le_sum ht
  nlinarith

theorem crossConcentration {I i j k a b v w d t : ℝ}
    (h : I ≤ i+j+k) (h₁ : i+a≤v) (h₂ : j+b≤w)
    (h₃ : d=I+a+b) (h₄ : v+w+k≤t) : d≤t := by linarith

theorem eraseMarker {u v : ℝ} (hu : u≤1) (hv : v≤1) :
    1-u*v ≤ 1-u+(1-v) := by nlinarith

theorem exchangeNegates (u v x y : ℝ) :
    (x+y-u-v)=-(u+v-x-y) := by ring

theorem exactSingle (u v x y a b c d : ℝ) :
    (u+a+c)+(v+b+d)-(x+a+d)-(y+b+c)=u+v-x-y := by ring

theorem sumCuts (s : Finset ι) (f : ι → ℝ) {k : ℝ}
    (h : ∀ i ∈ s, 2*k ≤ f i) :
    2*(s.card : ℝ)*k ≤ ∑ i ∈ s, f i := by
  have h' := Finset.sum_le_sum h
  rw [Finset.sum_const, nsmul_eq_mul] at h'
  linarith

theorem signedLower (a b t C D eps : ℝ) (h : a*t ≤ C)
    (h' : -eps ≤ D) (h'' : a+b=1) : t-b*t-eps ≤ C+D := by
  nlinarith [congrArg (fun x : ℝ => x*t) h'']

theorem psiConvex {t : ℝ} (ht : 0 ≤ t) :
    -t ≤ Real.exp (-t) := by
  have := Real.exp_pos (-t)
  linarith
end Rank

section Examples
theorem isingCost (n a b t : ℝ) :
    (n-1)*a-(-a+n*(a+b)+t) = -n*b-t := by ring

theorem loopDefect (n t k u a v : ℝ) :
    (n-1)*a-(-a+n*(a+u)+v-n*k)-n*k*(1-t)
    =n*(k*t-u)-v := by ring

theorem sphereSum (s : Finset ι) (a : ι → ℝ) (c : ℝ)
    (hm : ∑ i ∈ s, a i = (s.card : ℝ)*c) :
    (∑ i ∈ s,(a i-c)^2) =
    (∑ i ∈ s,(a i)^2) - (s.card : ℝ)*c^2 := by
  simp only [sub_sq, Finset.sum_sub_distrib, Finset.sum_add_distrib, Finset.sum_const,
    nsmul_eq_mul, ← Finset.sum_mul, ← Finset.mul_sum, hm]
  ring

theorem endsEqual (x y a b : ℝ) (h : 0 ≤ b) (h₂ : (x-y)^2+b ≤ a)
    (h₃ : a=0) : x=y := by nlinarith [sq_nonneg (x-y)]

theorem packing {R d D : ℝ} (h : d≤D) (hR : R=2*D) :
    R/2 ≤ R-d := by linarith

theorem triangleRemainder {D lmb ε : ℝ} (hD : 1 ≤ D) (hlm : 0<lmb)
    (hε : ε ≤ 1) (h : 16*D^2*lmb ≤ ε) :
    (2*lmb*D)^2/(1-2*lmb*D) < lmb*ε := by
  have hp : 2*lmb*D ≤ 1/8 := by
    have hh : D≤D^2 := by nlinarith
    nlinarith
  have he : 0<ε := lt_of_lt_of_le (by positivity) h
  rw [div_lt_iff₀ (by linarith : 0<1-2*lmb*D)]
  have h₁ := mul_le_mul_of_nonneg_left h hlm.le
  have h₂ := mul_le_mul_of_nonneg_left hp (show 0 ≤ lmb*ε by positivity)
  nlinarith

theorem genPositive {a x U : ℝ} (h : |x-a| ≤ U) (ha : U<a) : 0<x := by
  exact sub_pos.mp (by linarith [(abs_le.mp h).1] : x-0>0)

theorem retainedLog {n T u e d : ℝ}
    (hn : (n-1)*u≤T+e) (h : 0≤d) : (n-1)*u-e-d≤T := by linarith
end Examples

#print axioms logCrossKL
#print axioms twoLawKL
#print axioms factorLog
#print axioms conditionalKL
#print axioms polygonLoss
#print axioms bridgePair
#print axioms loopKL
#print axioms marginalBound
#print axioms posteriorTilt
#print axioms selectiveCost
#print axioms mixtureMarker
#print axioms reduceSlits
#print axioms splitDefect
#print axioms commonPart
#print axioms oneTimeMean
#print axioms sumVariational
#print axioms exponentialTilt
#print axioms doubledKL
#print axioms klCover
#print axioms cylinderRank
#print axioms finiteGauge
#print axioms payOnce
#print axioms prefixReroot
#print axioms minimumSeam
#print axioms closeBudget
#print axioms retained
#print axioms latent
#print axioms crossConcentration
#print axioms eraseMarker
#print axioms exchangeNegates
#print axioms exactSingle
#print axioms sumCuts
#print axioms signedLower
#print axioms psiConvex
#print axioms isingCost
#print axioms loopDefect
#print axioms sphereSum
#print axioms endsEqual
#print axioms packing
#print axioms triangleRemainder
#print axioms genPositive
#print axioms retainedLog

end Loops241
