import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.Prod
import Mathlib.Tactic.Abel
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- DR. Finite identities, probability bounds, and the finite covering argument.
   The relative cellular geometry and the measure disintegrations are in the text. -/
namespace Relative194
open Finset

section RelativeSigns

variable {E F B P : Type*} [AddCommGroup E] [AddCommGroup F]
    [AddCommGroup B] [AddCommGroup P]

theorem exactDifference (d : E →+ F) (a : F) (s t : E) :
    (a+d s)-(a+d t)=d (s-t) := by rw [map_sub]; abel

theorem allLargeExact (d : E →+ F) (s x : E) (big small : F)
    (h : d s=big+small) (hx : d x=small) :
    d (s-x)=big := by rw [map_sub,h,hx]; abel

theorem noWrongPeriod (per : E →+ P) (s w : E) (hs : per s ≠ 0)
    (hw : per w = 0) : w ≠ s := by
  intro he
  exact hs (he ▸ hw)

theorem correctedAgreement (p : E →+ P) (s t u v : E)
    (h : p (s+u) = p (t+v)) : p (s-t) = p (v-u) := by
  rw [map_add,map_add] at h
  rw [map_sub,map_sub]
  apply sub_eq_sub_iff_add_eq_add.mpr
  rw [h,add_comm (p t)]

theorem simultaneousEnds (d : E →+ F) (i o wall : E →+ B)
    (w t : E) (x : B) (f : F)
    (hd : d w=f) (ht : d t=0) (hi : i t=x-i w)
    (ho : o w=0) (ho' : o t=0) (hw : wall w=0) (hw' : wall t=0) :
    d (w+t)=f ∧ i (w+t)=x ∧ o (w+t)=0 ∧ wall (w+t)=0 := by
  simp only [map_add,hd,ht,hi,ho,ho',hw,hw',add_zero]
  exact ⟨trivial,by abel,trivial,trivial⟩

theorem deleteComponent (d : E →+ F) (i o : E →+ B)
    (t s : E) (removed rest : F) (ht : d t=removed)
    (hs : d s=removed+rest) (hi : i t=0) (ho : o t=0) :
    d (s-t)=rest ∧ i (s-t)=i s ∧ o (s-t)=o s := by
  simp only [map_sub,hs,ht,hi,ho,sub_zero]
  exact ⟨by abel,trivial,trivial⟩

theorem oppositeCurvatures (d : E →+ F) (s t w : E)
    (h : d w=d t-d s) : d (s+w)=d t ∧ d (t-w)=d s := by
  rw [map_add,map_sub,h]; exact ⟨by abel,by abel⟩

theorem selfInverse (s w : E) (h : w+w=0) : s+w+w=s := by
  rw [add_assoc,h,add_zero]

theorem unchangedDifference (s t w : E) : (s+w)-(t+w)=s-t := by abel

theorem twoWallOrbits (a b c d : Bool) :
    (xor a b = xor c d) ↔ ((a=c ∧ b=d) ∨ (a=(!c) ∧ b=(!d))) := by
  cases a <;> cases b <;> cases c <;> cases d <;> decide

end RelativeSigns

section Clusters

theorem sparseUnion (size opt trueBad : ℕ) (hs : size=opt+trueBad)
    (ho : opt ≤ trueBad) : size ≤ 2*trueBad := by omega

theorem sparseEnlarge (j e t : ℕ) (hj : 0 < j)
    (he : e ≤ 2*t) (ht : 1000*t ≤ j+e) : 400*e < j := by omega

theorem sparseKnown (j e t n : ℕ) (he : 400*e ≤ j)
    (ht : 1000*t ≤ j) (hn : n ≤ e+t) : 200*n ≤ j := by omega

theorem centralDistance (r d x y : ℕ) (hr : 8*r ≤ d)
    (hl : 3*r ≤ x+r) (hu : x ≤ 3*r+r) (hd : d ≤ x+y) :
    2*r ≤ x ∧ 2*r ≤ y := by omega

theorem centralAlternatives (r a b c : ℕ) (h : r ≤ a+b+c) :
    r ≤ 4*a ∨ r ≤ 4*b ∨ r ≤ 2*c := by omega

theorem sparsePath (r t j n : ℕ) (hr : r ≤ 4*t)
    (hj : j ≤ t+r) (hn : 200*n ≤ j) :
    j ≤ 5*t ∧ 20*n ≤ t := by omega

theorem peierlsGain (b t u : ℝ) (hb : 0 ≤ b) (ht : 0 ≤ t)
    (hu : 20*u ≤ t) : b*t/12 ≤ 2*b*((t-u)/10-u) := by
  nlinarith [mul_le_mul_of_nonneg_left hu hb]

theorem peierlsRescale (b t j : ℝ) (hb : 0 ≤ b) (hj : j ≤ 5*t) :
    b*j/60 ≤ b*t/12 := by
  linarith [mul_le_mul_of_nonneg_left hj hb]

theorem activateNumerics : (2*2048^2 : ℕ)^2 * 12 * 2^2 < 2^200 * 2^200 := by decide

theorem activateBound (b x u : ℝ) (hx : (1+b)*x^2 ≤ u) :
    12*b*x^2 ≤ 12*u := by nlinarith [sq_nonneg x]

end Clusters

section Information

theorem goodSwap (a b f g e : ℝ) (he : a-f=b-g)
    (hf : f ≤ e*a) (hg : 0 ≤ g) : (1-e)*a ≤ b := by nlinarith

theorem eventRatio (a b e : ℝ) (he : e < 1)
    (ha : (1-e)*a ≤ b) (hb : (1-e)*b ≤ a) :
    (1-e)*b ≤ a ∧ a ≤ b/(1-e) := by
  refine ⟨hb,(le_div_iff₀ (by linarith : 0 < 1-e)).mpr ?_⟩
  linarith

theorem commonKernel (a b k r : ℝ) (hr : 0 ≤ r)
    (ha : a ≤ r*k) (hb : k ≤ r*b) : a ≤ r^2*b := by
  calc
    a ≤ r*(r*b) := ha.trans (mul_le_mul_of_nonneg_left hb hr)
    _ = r^2*b := by ring

theorem mixtureSameKernel {ι : Type*} [Fintype ι] (w p : ι → ℝ)
    (k : ℝ) (hw : ∀ i, 0 ≤ w i) (hs : ∑ i, w i = 1)
    (hp : ∀ i, p i ≤ k) : ∑ i, w i*p i ≤ k := by
  calc
    _ ≤ ∑ i, w i*k := sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hp i) (hw i)
    _ = k := by rw [← sum_mul,hs,one_mul]

theorem hiddenComparison (a k b t r : ℝ) (ht : 0 ≤ t) (hr : 0 ≤ r)
    (ha : a ≤ r*k) (hb : t*k ≤ r*b) : t*a ≤ r^2*b := by
  calc
    _ ≤ t*(r*k) := mul_le_mul_of_nonneg_left ha ht
    _ = r*(t*k) := by ring
    _ ≤ r*(r*b) := mul_le_mul_of_nonneg_left hb hr
    _ = r^2*b := by ring

theorem hiddenPayment {ι : Type*} [Fintype ι] (t a : ι → ℝ)
    (z r : ℝ) (h : ∀ i, z*(t i*a i) ≤ r) :
    z*(∑ i, t i*a i) ≤ (Fintype.card ι : ℝ)*r := by
  rw [mul_sum]
  have h' := sum_le_sum (s:=univ) fun i _ => h i
  simpa only [sum_const, card_univ, nsmul_eq_mul] using h'

theorem badBranch (a b c u : ℝ) (ha : a ≤ 12*u)
    (hb : -12*u ≤ b) (hc : -12*u ≤ c) : a-b-c ≤ 36*u := by linarith

theorem twoCuts (v x y d t u : ℝ) (hv : v ≤ x+2*d+t)
    (hx : x ≤ y+d+u) : v ≤ y+3*d+t+u := by linarith

theorem twoDensityCuts (v a x y s : ℝ) (h₁ : v=a)
    (h₂ : a ≤ x+s) (h₃ : x ≤ y+s) : v ≤ 2*s+y := by linarith

end Information


section ThinBand

theorem bandIdentity (m s b y h r x k j : ℝ)
    (hm : m = b+h-r) (hs : s = x+y-k*r) (hb : b = x+j) :
    m-s=j+h-y+(k-1)*r := by linarith

theorem firstPairCancellation (j l h a b r x z : ℝ)
    (hid : l = j+x+h-a-b+r) (hl : -z ≤ l) (hh : h ≤ a+z)
    (hx : x ≤ z) (hr : r ≤ z) : b-4*z ≤ j := by linarith

theorem subsetDeficit (k u s z : ℝ)
    (hz : (k-1)*u-s ≤ z) (hs : s < u) : (k-2)*u < z := by linarith

theorem variancePayment (v t p : ℝ) (hv : 4 ≤ v)
    (ht : t ≤ v/2) (hp : p*(v-2)^2 ≤ 2*t) (h0 : 0 ≤ p) :
    p*v ≤ 4 := by
  have hx : v^2 ≤ 4*(v-2)^2 := by nlinarith
  have h := mul_le_mul_of_nonneg_left hx h0
  have hc : p*v*v ≤ 4*v := by nlinarith
  exact (mul_le_mul_iff_left₀ (by linarith : 0 < v)).mp hc

theorem fourSteps (j s x y z : ℝ) (h₁ : j ≤ s+x)
    (h₂ : s+x ≤ 3*s+y) (h₃ : y ≤ 4*s+z) : j ≤ 7*s+z := by linarith

theorem minimumDeficit (a b c d m : ℝ) (ha : m ≤ 1/8-a)
    (hb : m ≤ 1/8-b) (hc : m ≤ 1/8-c) (hd : m ≤ 1/8-d) :
    4*m ≤ 1/2-(a+b+c+d) := by linarith

theorem fourthPowerTangent (x y : ℝ) : 4*x^3*y-3*x^4 ≤ y^4 := by
  have h := mul_nonneg (sq_nonneg (y-x))
    (add_nonneg (sq_nonneg (y+x)) (mul_nonneg (by norm_num : (0:ℝ) ≤ 2) (sq_nonneg x)))
  linarith

end ThinBand

section Packing

variable {A V : Type*} [DecidableEq V]

/-- Chosen rows for one fixed bit, with pairwise disjoint decoding regions. -/
inductive Code (ok : A → Bool → Finset V → Prop) (c : Bool) :
    ℕ → Finset V → Prop where
  | empty : Code ok c 0 ∅
  | next {n : ℕ} {S : Finset V} (prev : Code ok c n S)
      (a : A) (E : Finset V) (good : ok a c E) (sep : Disjoint S E) :
      Code ok c (n+1) (S ∪ E)

/-- The greedy procedure remembers whole high-density sets. -/
inductive Pick (T : A → Finset V) (ok : A → Bool → Finset V → Prop) :
    ℕ → Finset V → Prop where
  | empty : Pick T ok 0 ∅
  | next {n : ℕ} {S : Finset V} (prev : Pick T ok n S)
      (a : A) (c : Bool) (good : ok a c (T a \ S)) : Pick T ok (n+1) (S ∪ T a)

variable {ok : A → Bool → Finset V → Prop} {T : A → Finset V}
    {n : ℕ} {S : Finset V}

theorem extendCode {c : Bool} {Z : Finset V} {a : A}
    (p : Code ok c n Z) (h : Z ⊆ S) (g : ok a c (T a \ S)) :
    ∃ W, Code ok c (n+1) W ∧ W ⊆ S ∪ T a := by
  have d : Disjoint Z (T a \ S) := by
    apply disjoint_left.mpr
    intro x hx hy
    exact (mem_sdiff.mp hy).2 (h hx)
  refine ⟨_,Code.next p a _ g d,?_⟩
  intro x hx
  rcases mem_union.mp hx with hx | hx
  · exact mem_union.mpr (Or.inl (h hx))
  · exact mem_union.mpr (Or.inr (mem_sdiff.mp hx).1)

theorem splitPick (p : Pick T ok n S) :
    ∃ i j X Y, n=i+j ∧ Code ok false i X ∧ Code ok true j Y ∧ X ⊆ S ∧ Y ⊆ S := by
  induction p with
  | empty =>
    exact ⟨0,0,∅,∅,rfl,Code.empty,Code.empty,Subset.rfl,Subset.rfl⟩
  | @next n S prev a c good ih =>
    obtain ⟨i,j,X,Y,he,hx,hy,ix,iy⟩ := ih
    cases c with
    | false =>
      obtain ⟨W,hw,iw⟩ := extendCode (T:=T) hx ix good
      exact ⟨i+1,j,W,Y,by omega,hw,hy,iw,iy.trans subset_union_left⟩
    | true =>
      obtain ⟨W,hw,iw⟩ := extendCode (T:=T) hy iy good
      exact ⟨i,j+1,X,W,by omega,hx,hw,ix.trans subset_union_left,iw⟩

theorem pickBound (p : Pick T ok n S) (N : ℕ)
    (cap : ∀ c k Z, Code ok c k Z → k ≤ N) : n ≤ 2*N := by
  obtain ⟨i,j,X,Y,h,hx,hy,_,_⟩ := splitPick p
  have hx' := cap false i X hx
  have hy' := cap true j Y hy
  omega

theorem stoppingSet (T : A → Finset V) (ok : A → Bool → Finset V → Prop) (N : ℕ)
    (cap : ∀ c k Z, Code ok c k Z → k ≤ N) :
    ∃ n S, Pick T ok n S ∧ ∀ a c, ¬ ok a c (T a \ S) := by
  by_contra! h
  have grow (k : ℕ) : ∃ Z, Pick T ok k Z := by
    induction k with
    | zero => exact ⟨∅,Pick.empty⟩
    | succ k ih =>
      obtain ⟨Z,hz⟩ := ih
      obtain ⟨a,c,g⟩ := h k Z hz
      exact ⟨_,Pick.next hz a c g⟩
  obtain ⟨Z,hz⟩ := grow (2*N+1)
  have hh := pickBound hz N cap
  omega

theorem noDuplicate (q : V → ℝ) (E F : Finset V) (d : Disjoint E F)
    (h : ∑ v ∈ E ∪ F, q v ≤ 1) (a : 1/2 < ∑ v ∈ E, q v) :
    ∑ v ∈ F, q v < 1/2 := by
  rw [sum_union d] at h
  linarith

omit [DecidableEq V] in
theorem thresholdMass (q p : V → ℝ) (Z : Finset V) (z : ℝ)
    (hz : 0 < z) (h : ∀ v ∈ Z, z*q v ≤ p v) (hm : ∑ v ∈ Z, p v ≤ 1) :
    ∑ v ∈ Z, q v ≤ 1/z := by
  apply (le_div_iff₀ hz).mpr
  rw [mul_comm, mul_sum]
  exact (sum_le_sum h).trans hm

theorem coverWeight (p : Pick T ok n S) (q : V → ℝ) (u : ℝ)
    (hq : ∀ v, 0 ≤ q v) (h : ∀ a, ∑ v ∈ T a, q v ≤ u) :
    ∑ v ∈ S, q v ≤ n*u := by
  induction p with
  | empty => simp
  | @next n S _ a _ _ ih =>
    have h0 : 0 ≤ ∑ v ∈ S ∩ T a, q v := sum_nonneg fun v _ => hq v
    have he : (∑ v ∈ S ∪ T a, q v)+(∑ v ∈ S ∩ T a, q v) =
        (∑ v ∈ S, q v)+(∑ v ∈ T a, q v) := sum_union_inter
    push_cast
    linarith [h a]

theorem spillBound [Fintype A] (w : A → ℝ) (r : A → V → ℝ)
    (q : V → ℝ) (u : ℝ) (h0 : ∀ a v, 0 ≤ r a v)
    (hw : ∑ a, w a = 1) (hq : ∀ v, ∑ a, r a v ≤ q v)
    (h : ∀ a, ∑ v ∈ T a \ S, r a v ≤ w a*u) :
    ∑ a, ∑ v ∈ T a, r a v ≤ (∑ v ∈ S, q v)+u := by
  have localBound (a : A) :
      ∑ v ∈ T a, r a v ≤ (∑ v ∈ S, r a v)+w a*u := by
    rw [← sum_inter_add_sum_sdiff (T a) S (r a)]
    exact add_le_add (sum_le_sum_of_subset_of_nonneg inter_subset_right
      (fun v _ _ => h0 a v)) (h a)
  calc
    _ ≤ ∑ a, ((∑ v ∈ S, r a v)+w a*u) := sum_le_sum fun a _ => localBound a
    _ = (∑ v ∈ S, ∑ a, r a v)+u := by rw [sum_add_distrib,sum_comm,← sum_mul,hw,one_mul]
    _ ≤ _ := add_le_add_left (sum_le_sum fun v _ => hq v) _

theorem finitePacking [Fintype A] (T : A → Finset V)
    (ok : A → Bool → Finset V → Prop) (N : ℕ) (u z : ℝ)
    (q : V → ℝ) (w : A → ℝ) (r : A → V → ℝ)
    (cap : ∀ c k Z, Code ok c k Z → k ≤ N)
    (hz : 0 < z) (hm : ∀ a, ∑ v ∈ T a, q v ≤ 1/z)
    (hq0 : ∀ v, 0 ≤ q v) (h0 : ∀ a v, 0 ≤ r a v)
    (hw : ∑ a, w a = 1) (hq : ∀ v, ∑ a, r a v ≤ q v)
    (hs : ∀ S : Finset V, (∀ a c, ¬ ok a c (T a \ S)) →
       ∀ a, ∑ v ∈ T a \ S, r a v ≤ w a*u) :
    ∑ a, ∑ v ∈ T a, r a v ≤ 2*(N:ℝ)/z+u := by
  obtain ⟨n,S,hp,stop⟩ := stoppingSet T ok N cap
  have hn : (n:ℝ) ≤ 2*(N:ℝ) := by exact_mod_cast pickBound hp N cap
  have hb := coverWeight hp q (1/z) hq0 hm
  refine (spillBound w r q u h0 hw hq (hs S stop)).trans ?_
  have hx := mul_le_mul_of_nonneg_right hn (by positivity : 0 ≤ 1/z)
  rw [← mul_one_div (2*(N:ℝ)) z]
  linarith

end Packing

section Radius

theorem codeCost {A V : Type*} [DecidableEq V] {n : ℕ} {Z : Finset V}
    {ok : A → Bool → Finset V → Prop} {c : Bool}
    (p : Code ok c n Z) (q : V → ℝ) (u : ℝ)
    (h : ∀ a E, ok a c E → u ≤ ∑ v ∈ E, q v) :
    n*u ≤ ∑ v ∈ Z, q v := by
  induction p with
  | empty => simp
  | @next n S _ a E g d ih =>
    rw [sum_union d]
    push_cast
    linarith [h a E g]

theorem hiddenSpill (r t w a b p q u : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hw : a+b ≤ w)
    (hu : 0 ≤ u) (hr : r ≤ a*p) (ht : t ≤ b*q)
    (hp : p ≤ u) (hq : q ≤ u) : r+t ≤ w*u := by
  have x := mul_le_mul_of_nonneg_left hp ha
  have y := mul_le_mul_of_nonneg_left hq hb
  have z := mul_le_mul_of_nonneg_right hw hu
  linarith

theorem badWallGap (m r x y : ℝ) (hx : 0 ≤ x)
    (hr : 1 ≤ r) (ht : (r-1)+y ≤ x/2)
    (hm : m ≤ r*(1-x)+y) : m ≤ 1-x/2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hr) hx]

theorem wallMass (w x d : ℝ) (hx : 0 < x)
    (h : w*(1-x/2)+(1-w) ≥ 1-d) : w ≤ 2*d/x := by
  apply (le_div_iff₀ hx).mpr
  linarith

theorem decodedError (x y e : ℝ) (h₁ : x ≥ 1-e) (h₂ : x+y ≤ 1) :
    1-x+y ≤ 2*e := by linarith

end Radius

section RestrictedRows

theorem restrictedPacking (n z t g h u : ℝ) (hz : 0 < z)
    (hh : t-g ≤ h) (hp : h ≤ n/z + u*t) :
    z*((1-u)*t-g) ≤ n := by
  rw [mul_comm]
  apply (le_div_iff₀ hz).mp
  linarith

theorem signedRow (x b f m d u : ℝ) (h : x-b-(f-b*m) ≤ d)
    (hf : f=b*m) (hb : b ≤ u) : x ≤ d+u := by linarith

theorem commonMassRow (k l t v : ℝ) (h : t ≤ l+(1-k))
    (hl : l ≤ v) : k ≤ 1-t+v := by linarith

theorem chooseBenefit (x d o u : ℝ)
    (hs : x ≤ d+u) (hp : x ≤ 1-o+u) :
    x ≤ 1-max (1-d) o + u := by
  rcases le_total (1-d) o with h|h
  · rw [max_eq_right h]; linarith
  · rw [max_eq_left h]; linarith

theorem columnBound {A : Type*} [Fintype A] (w p : A → ℝ)
    (Z : Finset A) (q z : ℝ) (hq : 0 < q) (hz : 0 < z)
    (hw : ∀ a, 0 ≤ w a) (hp : ∀ a, 0 ≤ p a)
    (hm : ∑ a, w a*p a = q) (ht : ∀ a ∈ Z, z*q ≤ p a) :
    ∑ a ∈ Z, w a ≤ 1/z := by
  have step : (∑ a ∈ Z, w a)*(z*q) ≤ q := by
    rw [sum_mul]
    refine (sum_le_sum fun a ha => mul_le_mul_of_nonneg_left (ht a ha) (hw a)).trans ?_
    rw [← hm]
    exact sum_le_sum_of_subset_of_nonneg (subset_univ Z) (fun a _ _ => mul_nonneg (hw a) (hp a))
  apply (le_div_iff₀ hz).mpr
  apply (mul_le_mul_iff_left₀ hq).mp
  rw [mul_assoc,one_mul]
  exact step

theorem minBoth (p a b x y : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hp : a+b ≤ p) (hx : x ≤ 1) :
    a*(1-x)+b*(1-y) ≤ p*(1-min x y) := by
  have hm := min_le_left x y
  have hn := min_le_right x y
  have h := mul_le_mul_of_nonneg_right hp (show 0 ≤ 1-min x y by linarith)
  nlinarith [mul_le_mul_of_nonneg_left hm ha,mul_le_mul_of_nonneg_left hn hb]

theorem averageBenefit (x p d r z : ℝ) (hz : 0 < z)
    (h : 1-d ≤ p) (hp : p ≤ 1-x+2*r/z) :
    z*(x-d) ≤ 2*r := by
  rw [mul_comm]
  apply (le_div_iff₀ hz).mp
  linarith

end RestrictedRows

section LongWindows

theorem treeBlockSize (n u r d : ℕ) (h : n ≤ 1+d*r) (hu : u < r) :
    n+u ≤ (d+1)*r := by rw [add_mul, one_mul]; omega

theorem denseBlock {ι : Type*} (S : Finset ι) (bad size : ι → ℕ)
    (h : ∑ j ∈ S, size j < 1000*∑ j ∈ S, bad j) :
    ∃ j ∈ S, size j < 1000*bad j := by
  rw [mul_sum] at h
  by_contra! hn
  exact (not_lt_of_ge (sum_le_sum hn)) h

theorem countCharges (j r n b x : ℝ) (h : j ≤ 4*x+r)
    (hr : r ≤ 2*x+n) (hn : n ≤ 16*x+b) : j ≤ b+22*x := by linarith

theorem fourBadBelts (t d e : ℝ)
    (he : 8*e < d) (ht : d/4-e ≤ 16*t) : d/128 < t := by linarith

theorem unionBound (p t : ℝ) (ht : t ≤ 1/2) (hp : 0 ≤ p)
    (h : (1-t)*(1+p) ≤ 1) : p ≤ 2*t := by nlinarith

theorem binomialVariance (m p b : ℝ) (hm : 2 ≤ m) (hb : 0 ≤ b)
    (h : b*(m-1)^2 ≤ 2*p) (hp : p ≤ m) : b*m ≤ 8 := by
  have hx : m^2 ≤ 4*(m-1)^2 := by nlinarith
  have hy := mul_le_mul_of_nonneg_left hx hb
  have hz : b*m*m ≤ 8*m := by nlinarith
  exact (mul_le_mul_iff_left₀ (by linarith : 0 < m)).mp hz

theorem fixedFraction (a b t : ℝ) (ha : a+b ≥ 1-t) (ht : t ≤ 1/4) :
    3/8 ≤ max a b := by
  rcases le_total a b with h|h
  · rw [max_eq_right h]; linarith
  · rw [max_eq_left h]; linarith

theorem retainedOverlap (m x y : ℝ) (hm : 3/8 ≤ m)
    (hx : x ≤ 1/4) (hy : m-x ≤ y) : 1/8 ≤ y := by linarith

end LongWindows

#print axioms exactDifference
#print axioms allLargeExact
#print axioms noWrongPeriod
#print axioms correctedAgreement
#print axioms simultaneousEnds
#print axioms deleteComponent
#print axioms oppositeCurvatures
#print axioms selfInverse
#print axioms unchangedDifference
#print axioms twoWallOrbits
#print axioms sparseUnion
#print axioms sparseEnlarge
#print axioms sparseKnown
#print axioms centralDistance
#print axioms centralAlternatives
#print axioms sparsePath
#print axioms peierlsGain
#print axioms peierlsRescale
#print axioms activateNumerics
#print axioms activateBound
#print axioms goodSwap
#print axioms eventRatio
#print axioms commonKernel
#print axioms mixtureSameKernel
#print axioms hiddenComparison
#print axioms hiddenPayment
#print axioms badBranch
#print axioms twoCuts
#print axioms twoDensityCuts
#print axioms bandIdentity
#print axioms firstPairCancellation
#print axioms subsetDeficit
#print axioms variancePayment
#print axioms fourSteps
#print axioms minimumDeficit
#print axioms fourthPowerTangent
#print axioms extendCode
#print axioms splitPick
#print axioms pickBound
#print axioms stoppingSet
#print axioms noDuplicate
#print axioms thresholdMass
#print axioms coverWeight
#print axioms spillBound
#print axioms finitePacking
#print axioms codeCost
#print axioms hiddenSpill
#print axioms badWallGap
#print axioms wallMass
#print axioms decodedError
#print axioms restrictedPacking
#print axioms signedRow
#print axioms commonMassRow
#print axioms chooseBenefit
#print axioms columnBound
#print axioms minBoth
#print axioms averageBenefit
#print axioms treeBlockSize
#print axioms denseBlock
#print axioms countCharges
#print axioms fourBadBelts
#print axioms unionBound
#print axioms binomialVariance
#print axioms fixedFraction
#print axioms retainedOverlap

end Relative194
