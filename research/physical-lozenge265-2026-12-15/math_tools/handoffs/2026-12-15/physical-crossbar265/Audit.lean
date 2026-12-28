import Mathlib.Analysis.InnerProductSpace.Adjoint
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.MeanInequalities
import Mathlib.LinearAlgebra.Trace
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- CBR. 先核对全空间与压缩的代数，再在实有限维热根上核对秩和迹。
   真实窗口的极限、跨方向嵌套和条件分离秩输入见正文。 -/

noncomputable section
namespace Crossbar265

section Algebra
variable {R : Type*} [Ring R] {P Q A B p : R}

def skewPair (P Q : R) := P*Q - Q*P
def lowerPart (P Q : R) := (1-P)*(Q*P)
def upperPart (P Q : R) := (P*Q)*(1-P)

theorem compressedCommute (h : A*B=B*A) (hl : p*A=P) (hr : A*p=P)
    (hl' : p*P=P) (hr' : P*p=P) : p*B*p*P=P*(p*B*p) := by
  calc
    _ = p*B*(p*P) := by rw [mul_assoc]
    _ = p*B*(A*p) := by rw [hl', hr]
    _ = p*(B*A)*p := by noncomm_ring
    _ = (p*A)*B*p := by rw [← h]; noncomm_ring
    _ = _ := by rw [hl, ← mul_assoc P, ← mul_assoc P, hr']

theorem fixedProduct (hp : A*P=P) (hq : A*Q=Q*A) : A*(Q*P)=Q*P := by
  rw [← mul_assoc, hq, mul_assoc, hp]

theorem fixedWord {W : List R} (hp : A*P=P) (h : ∀ X ∈ W, A*X=X*A) :
    A*(W.prod*P)=W.prod*P := by
  induction W with
  | nil => simpa using hp
  | cons X W ih =>
    rw [List.prod_cons, mul_assoc X, ← mul_assoc A, h X (by simp), mul_assoc,
        ih (fun Y hY => h Y (List.mem_cons_of_mem X hY))]

theorem fixedBoth (hp : A*P=P) (hq : B*Q=Q)
    (h : A*Q=Q*A) (g : B*P=P*B) :
    A*B*(P*Q)=P*Q ∧ A*B*(Q*P)=Q*P := by
  constructor
  · rw [mul_assoc, fixedProduct hq g, ← mul_assoc, hp]
  · rw [mul_assoc, ← mul_assoc B, hq, fixedProduct hp h]

theorem liftFixed (hp : p*p=p) (hb : B*B=B) (h : p*B*p=p) :
    p*B*(1-p)*B*p=0 := by
  calc
    _ = p*(B*B)*p-(p*B*p)*(p*B*p) := by
      have e : p*B*p*B*p=(p*B*p)*(p*B*p) := by
        calc
          _ = p*B*(p*p)*B*p := by rw [hp]
          _ = _ := by noncomm_ring
      rw [← e]
      noncomm_ring
    _ = 0 := by rw [hb,h,hp,sub_self]

theorem splitPair (P Q : R) :
    skewPair P Q = upperPart P Q - lowerPart P Q := by
  unfold skewPair upperPart lowerPart
  noncomm_ring

theorem lowerFromPair (hp : P*P=P) :
    lowerPart P Q = skewPair P Q * (-P) := by
  unfold lowerPart skewPair
  rw [mul_neg, sub_mul (P*Q), mul_assoc Q, hp]
  noncomm_ring

theorem upperFromPair (hp : P*P=P) :
    upperPart P Q = skewPair P Q * (1-P) := by
  unfold upperPart skewPair
  rw [sub_mul, mul_assoc Q, mul_sub P, mul_one, hp, sub_self, mul_zero, sub_zero]

theorem lowerKilled (hp : P*P=P) : P*lowerPart P Q=0 := by
  unfold lowerPart
  rw [← mul_assoc, mul_sub, mul_one, hp, sub_self, zero_mul]

theorem upperFixed (hp : P*P=P) : P*upperPart P Q=upperPart P Q := by
  unfold upperPart
  rw [← mul_assoc, ← mul_assoc, hp]

theorem lowerGain (hp : P*P=P) (h : A*P=P) (c : A*Q=Q*A) :
    (A-P)*lowerPart P Q=lowerPart P Q := by
  rw [sub_mul, lowerKilled hp, sub_zero]
  unfold lowerPart
  rw [← mul_assoc, mul_sub, mul_one, h, sub_mul, fixedProduct h c,
      sub_mul, one_mul]

theorem skewLeft (hp : P*P=P) : P*skewPair P Q=skewPair P Q*(1-P) := by
  unfold skewPair
  rw [mul_sub, ← mul_assoc P, hp, mul_sub, mul_one, sub_mul, mul_assoc Q, hp]
  noncomm_ring

theorem skewRight (hq : Q*Q=Q) : Q*skewPair P Q=skewPair P Q*(1-Q) := by
  unfold skewPair
  rw [mul_sub, ← mul_assoc Q Q, hq, mul_sub, mul_one, sub_mul, mul_assoc P, hq]
  noncomm_ring

theorem skewStar [StarRing R] (hp : star P=P) (hq : star Q=Q) :
    star (skewPair P Q) = -skewPair P Q := by
  simp only [skewPair, star_sub, star_mul, hp, hq, neg_sub]

theorem pairPartsStar [StarRing R] (hp : star P=P) (hq : star Q=Q) :
    star (lowerPart P Q) = upperPart P Q := by
  simp only [lowerPart, upperPart, star_mul, star_sub, star_one, hp, hq]

/- A 是原基线。固定 A 后依次扩大横带，A ≤ B ≤ P。 -/
theorem gainNested (ha : A*A=A) (hba : B*A=A) (hab : A*B=A)
    (hpb : P*B=B) : (P-A)*(B-A)=B-A := by
  have hpa : P*A=A := by rw [← hba, ← mul_assoc, hpb]
  rw [sub_mul, mul_sub, mul_sub, hpb, hpa, hab, ha, sub_self, sub_zero]

theorem oneStrip (h : B*A=A) (ha : A=1) : B-A=0 := by
  rw [ha, mul_one] at h
  rw [h, ha, sub_self]

end Algebra

open Module LinearMap

section Root
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  [FiniteDimensional ℝ E]
variable {P Q A : E →ₗ[ℝ] E}

theorem disjointSum {U V : Submodule ℝ E} (h : Disjoint U V) :
    finrank ℝ ↥(U ⊔ V) = finrank ℝ U + finrank ℝ V := by
  have e := Submodule.finrank_sup_add_finrank_inf_eq U V
  rwa [h.eq_bot, finrank_bot, add_zero] at e

omit [FiniteDimensional ℝ E] in
theorem splitRange (hp : P*P=P) :
    (skewPair P Q).range = (upperPart P Q).range ⊔ (lowerPart P Q).range := by
  apply le_antisymm
  · rintro _ ⟨v, rfl⟩
    rw [splitPair, LinearMap.sub_apply]
    exact Submodule.mem_sup.mpr ⟨_, mem_range_self _ v, _,
      Submodule.neg_mem _ (mem_range_self _ v), (sub_eq_add_neg _ _).symm⟩
  · apply sup_le
    · rw [upperFromPair hp]
      exact range_comp_le_range _ _
    · rw [lowerFromPair hp]
      exact range_comp_le_range _ _

omit [FiniteDimensional ℝ E] in
theorem partsDisjoint (hp : P*P=P) :
    Disjoint (upperPart P Q).range (lowerPart P Q).range := by
  apply Submodule.disjoint_def.mpr
  rintro x ⟨u, hu⟩ ⟨v, hv⟩
  have hx : P x=x := by rw [← hu, ← Module.End.mul_apply, upperFixed hp]
  have hy : P x=0 := by rw [← hv, ← Module.End.mul_apply, lowerKilled hp, LinearMap.zero_apply]
  exact hx.symm.trans hy

theorem rankTwice (hp : P*P=P) (ps : star P=P) (qs : star Q=Q) :
    finrank ℝ (skewPair P Q).range = 2 * finrank ℝ (lowerPart P Q).range := by
  have same := finrank_range_adjoint (lowerPart P Q)
  rw [← star_eq_adjoint, pairPartsStar ps qs] at same
  rw [splitRange hp, disjointSum (partsDisjoint hp), same, two_mul]

theorem skewComplement (ps : star P=P) (qs : star Q=Q) :
    IsCompl (skewPair P Q).range (skewPair P Q).ker := by
  have h : IsCompl (skewPair P Q).range (skewPair P Q).rangeᗮ :=
    Submodule.isCompl_orthogonal _
  rwa [orthogonal_range, ← star_eq_adjoint, skewStar ps qs, ker_neg] at h

omit [FiniteDimensional ℝ E] in
theorem commonInKernel (hp : P*P=P) (hq : Q*Q=Q) :
    P.range ⊓ Q.range ≤ (skewPair P Q).ker := by
  rintro x ⟨xp,xq⟩
  have a := (LinearMap.IsIdempotentElem.isProj_range P hp).map_id x xp
  have b := (LinearMap.IsIdempotentElem.isProj_range Q hq).map_id x xq
  rw [mem_ker, skewPair, LinearMap.sub_apply, Module.End.mul_apply, Module.End.mul_apply, a,b,a,sub_self]

omit [FiniteDimensional ℝ E] in
theorem fixedSkew {A : E →ₗ[ℝ] E}
    (h : A*(P*Q)=P*Q) (g : A*(Q*P)=Q*P) :
    A*skewPair P Q=skewPair P Q := by rw [skewPair, mul_sub, h, g]

omit [FiniteDimensional ℝ E] in
theorem fixedRangeSum (hp : P*P=P) (hq : Q*Q=Q)
    (h : A*(P*Q)=P*Q) (g : A*(Q*P)=Q*P) :
    ∀ x ∈ ((skewPair P Q).range ⊔ (P.range ⊓ Q.range) : Submodule ℝ E), A x=x := by
  intro x hx
  obtain ⟨_, ⟨v, rfl⟩, y, ⟨yp,yq⟩, rfl⟩ := Submodule.mem_sup.mp hx
  have a := (LinearMap.IsIdempotentElem.isProj_range P hp).map_id y yp
  have b := (LinearMap.IsIdempotentElem.isProj_range Q hq).map_id y yq
  have c : (P*Q) y = y := by rw [Module.End.mul_apply,b,a]
  have d : A y=y := by
    calc
      _ = A ((P*Q) y) := by rw [c]
      _ = _ := by rw [← Module.End.mul_apply,h,c]
  rw [map_add, ← Module.End.mul_apply, fixedSkew h g, d]

/- 不要求 A 本身是投影，也不要求它是其他压缩的乘积。 -/
theorem traceNonneg (h : ∀ x, 0 ≤ inner ℝ x (A x)) : 0 ≤ trace ℝ E A := by
  let b := stdOrthonormalBasis ℝ E
  rw [trace_eq_matrix_trace ℝ b.toBasis, Matrix.trace]
  apply Finset.sum_nonneg
  intro i _
  rw [Matrix.diag_apply, toMatrix_apply, b.coe_toBasis_repr_apply, b.repr_apply_apply,
      b.coe_toBasis]
  exact h _

theorem traceOnFixed (U : Submodule ℝ E) (h : ∀ x, 0 ≤ inner ℝ x (A x))
    (hf : ∀ x ∈ U, A x=x) : (finrank ℝ U : ℝ) ≤ trace ℝ E A := by
  let F : E →ₗ[ℝ] E := U.starProjection
  have he : IsProj U F := ⟨U.starProjection_apply_mem, fun _ hx =>
    Submodule.starProjection_eq_self_iff.mpr hx⟩
  have hid : F*F=F := by
    ext x
    exact he.map_id _ (he.map_mem x)
  have ha : A*F=F := by
    ext x
    exact hf _ (he.map_mem x)
  have hs : (1-F).IsSymmetric :=
    (show (1 : E →ₗ[ℝ] E).IsSymmetric from fun _ _ => rfl).sub U.starProjection_isSymmetric
  have hi : (1-F)*(1-F)=1-F := by
    rw [sub_mul, one_mul, mul_sub F, mul_one, hid, sub_self, sub_zero]
  have ht : 0 ≤ trace ℝ E ((1-F)*A*(1-F)) := by
    apply traceNonneg
    intro x
    rw [Module.End.mul_apply, Module.End.mul_apply, ← hs]
    exact h _
  rw [trace_mul_cycle, hi, trace_mul_comm, mul_sub, mul_one, ha, map_sub, he.trace] at ht
  exact sub_nonneg.mp ht

theorem jointBound (hp : P*P=P) (hq : Q*Q=Q) (ps : star P=P) (qs : star Q=Q)
    (h : A*(P*Q)=P*Q) (g : A*(Q*P)=Q*P) (pos : ∀ x, 0 ≤ inner ℝ x (A x)) :
    ((finrank ℝ ↥(P.range ⊓ Q.range) + 2 * finrank ℝ (lowerPart P Q).range : ℕ) : ℝ)
      ≤ trace ℝ E A := by
  have d := Disjoint.mono_right (commonInKernel hp hq) (skewComplement ps qs).disjoint
  have htr := traceOnFixed _ pos (fixedRangeSum hp hq h g)
  rwa [disjointSum d, rankTwice hp ps qs, Nat.add_comm] at htr

theorem gainBound (hp : P*P=P) (h : A*P=P) (c : A*Q=Q*A)
    (pos : ∀ x, 0 ≤ inner ℝ x ((A-P) x)) :
    (finrank ℝ (lowerPart P Q).range : ℝ) ≤ trace ℝ E (A-P) := by
  apply traceOnFixed _ pos
  rintro _ ⟨v, rfl⟩
  rw [← Module.End.mul_apply, lowerGain hp h c]

omit [FiniteDimensional ℝ E] in
theorem reversedRank (P Q : E →ₗ[ℝ] E) :
    finrank ℝ (skewPair Q P).range = finrank ℝ (skewPair P Q).range := by
  have e : skewPair Q P = -skewPair P Q := by unfold skewPair; rw [neg_sub]
  rw [e, range_neg]

theorem sameGain (hp : P*P=P) (hq : Q*Q=Q) (ps : star P=P) (qs : star Q=Q) :
    finrank ℝ (lowerPart P Q).range = finrank ℝ (lowerPart Q P).range := by
  have h := reversedRank P Q
  rw [rankTwice hp ps qs, rankTwice hq qs ps] at h
  omega

/- 同一有限维空间里，两个固定子空间的交给出乘积的迹下端。 -/
theorem traceOnIntersection {U V : Submodule ℝ E}
    (h : ∀ x, 0 ≤ inner ℝ x ((P*Q) x))
    (hu : ∀ x ∈ U, P x=x) (hv : ∀ x ∈ V, Q x=x) :
    (finrank ℝ ↥(U ⊓ V) : ℝ) ≤ trace ℝ E (P*Q) := by
  apply traceOnFixed _ h
  intro x hx
  rw [Module.End.mul_apply, hv x hx.2, hu x hx.1]

theorem traceTailOnIdeal (U : Submodule ℝ E)
    (h : ∀ x, 0 ≤ inner ℝ x ((1-A) x)) (hu : ∀ x ∈ U, A x=0) :
    trace ℝ E A ≤ (finrank ℝ E : ℝ) - finrank ℝ U := by
  have ht := traceOnFixed U h (by
    intro x hx
    rw [LinearMap.sub_apply, Module.End.one_apply, hu x hx, sub_zero])
  rw [map_sub, trace_one] at ht
  linarith

end Root

section Square
variable {R : Type*} [Ring R] [StarRing R] {P Q : R}

def defect (P Q : R) := P + Q - P*Q - Q*P

theorem skewSquare (hp : P*P=P) (hq : Q*Q=Q) (ps : star P=P) (qs : star Q=Q) :
    star (skewPair P Q) * skewPair P Q = defect P Q * (1-defect P Q) := by
  have p2 (Z : R) : P*(P*Z)=P*Z := by rw [← mul_assoc, hp]
  have q2 (Z : R) : Q*(Q*Z)=Q*Z := by rw [← mul_assoc, hq]
  rw [skewStar ps qs]
  simp only [skewPair, defect, add_mul, mul_add, sub_mul, mul_sub, neg_mul, mul_one,
    mul_assoc, hp, hq, p2, q2]
  noncomm_ring

theorem squareGap (hp : P*P=P) (hq : Q*Q=Q) (ps : star P=P) (qs : star Q=Q) :
    let K := skewPair P Q
    let D := defect P Q
    1 - (star K*K+star K*K+star K*K+star K*K) = star (1-D-D)*(1-D-D) := by
  have ds : star (defect P Q) = defect P Q := by
    simp only [defect, star_sub, star_add, star_mul, ps, qs]
    noncomm_ring
  dsimp only
  rw [skewSquare hp hq ps qs, star_sub, star_sub, star_one, ds]
  noncomm_ring

end Square

section Heat
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  [FiniteDimensional ℝ E]
variable {P Q : E →ₗ[ℝ] E}

theorem hsRank (hp : P*P=P) (hq : Q*Q=Q) (ps : star P=P) (qs : star Q=Q) :
    2 * trace ℝ E (star (skewPair P Q) * skewPair P Q) ≤
      (finrank ℝ (lowerPart P Q).range : ℝ) := by
  let K := skewPair P Q
  let L := star K*K
  have pos : ∀ x, 0 ≤ inner ℝ x ((1-(L+L+L+L)) x) := by
    intro x
    unfold L K
    rw [squareGap hp hq ps qs, Module.End.mul_apply, star_eq_adjoint, adjoint_inner_right]
    exact real_inner_self_nonneg
  have htr := traceOnFixed K.ker pos (by
    intro x hx
    have h : K x=0 := mem_ker.mp hx
    have hL : L x=0 := by unfold L; rw [Module.End.mul_apply, h, map_zero]
    simp [hL])
  have h := K.finrank_range_add_finrank_ker
  rw [map_sub, map_add, map_add, map_add, trace_one] at htr
  unfold L K at htr
  unfold K at h
  rw [rankTwice hp ps qs] at h
  have h' := congrArg Nat.cast (α := ℕ) (β := ℝ) h
  push_cast at h'
  linarith

end Heat

section Compression
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
variable {p A B : E →ₗ[ℝ] E} {v : E}

/- 一个压缩在 v 上取一，逐向量还原到压缩之前。 -/
theorem liftVector (ps : p.IsSymmetric) (asym : A.IsSymmetric) (ha : A*A=A)
    (hv : p v=v) (hh : p (A v)=v) : A v=v := by
  have e : inner ℝ v (A v) = inner ℝ v v := by
    calc
      _ = inner ℝ (p v) (A v) := by rw [hv]
      _ = _ := by rw [ps,hh]
  have g : inner ℝ (A v) v = inner ℝ v v := by rw [asym,e]
  have k : inner ℝ (A v) (A v) = inner ℝ v v := by
    rw [asym, ← Module.End.mul_apply, ha,e]
  apply sub_eq_zero.mp
  apply (inner_self_eq_zero (𝕜 := ℝ)).mp
  rw [inner_sub_left, inner_sub_right, inner_sub_right, k,g,e,sub_self]

theorem liftIntersection (ps : p.IsSymmetric) (asym : A.IsSymmetric) (ha : A*A=A)
    (bsym : B.IsSymmetric) (hb : B*B=B) (hv : p v=v)
    (hx : p (A v)=v) (hy : p (B v)=v) : (A*B) v=v := by
  rw [Module.End.mul_apply, liftVector ps bsym hb hv hy, liftVector ps asym ha hv hx]

/- 嵌套投影的向量差。证明强收敛只对两只单独的投影使用此式。 -/
theorem nestedGap (asym : A.IsSymmetric) (ha : A*A=A)
    (bsym : B.IsSymmetric) (hb : B*B=B) (hab : A*B=A) (v : E) :
    inner ℝ (B v-A v) (B v-A v) = inner ℝ v (B v) - inner ℝ v (A v) := by
  have e : inner ℝ (A v) (B v) = inner ℝ v (A v) := by
    rw [asym, ← Module.End.mul_apply, hab]
  have f : inner ℝ (B v) (A v) = inner ℝ v (A v) := (real_inner_comm _ _).trans e
  have a : inner ℝ (A v) (A v) = inner ℝ v (A v) := by
    rw [asym, ← Module.End.mul_apply, ha]
  have b : inner ℝ (B v) (B v) = inner ℝ v (B v) := by
    rw [bsym, ← Module.End.mul_apply, hb]
  rw [inner_sub_left, inner_sub_right, inner_sub_right, a, b, e, f, sub_self, sub_zero]

end Compression

section RangeSum
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
  [FiniteDimensional ℝ E]
variable {P Q : E →ₗ[ℝ] E}

theorem productRange (hp : P*P=P) (hq : Q*Q=Q) (ps : star P=P) (qs : star Q=Q) :
    (P*Q).range ⊔ (Q*P).range =
      (skewPair P Q).range ⊔ (P.range ⊓ Q.range) := by
  let K := skewPair P Q
  have stable (u : E) (hu : u ∈ K.range) : P u ∈ K.range ∧ Q u ∈ K.range := by
    obtain ⟨v,rfl⟩ := hu
    unfold K
    rw [← Module.End.mul_apply, ← Module.End.mul_apply Q, skewLeft hp, skewRight hq]
    exact ⟨⟨_, rfl⟩, ⟨_, rfl⟩⟩
  have split (v : E) : ∃ u ∈ K.range, ∃ w ∈ K.ker, u+w=v :=
    Submodule.mem_sup.mp (by rw [(skewComplement ps qs).sup_eq_top]; trivial)
  have onker (w : E) (hw : w ∈ K.ker) :
      (P*Q) w=(Q*P) w ∧ (P*Q) w ∈ P.range ⊓ Q.range := by
    have eq := sub_eq_zero.mp (show (P*Q) w - (Q*P) w = 0 from mem_ker.mp hw)
    exact ⟨eq, ⟨⟨Q w,rfl⟩,⟨P w,eq.symm⟩⟩⟩
  apply le_antisymm
  · apply sup_le
    · rintro _ ⟨v,rfl⟩
      obtain ⟨u,hu,w,hw,rfl⟩ := split v
      rw [map_add]
      exact Submodule.mem_sup.mpr ⟨_, (stable _ (stable u hu).2).1, _, (onker w hw).2, rfl⟩
    · rintro _ ⟨v,rfl⟩
      obtain ⟨u,hu,w,hw,rfl⟩ := split v
      rw [map_add, ← (onker w hw).1]
      exact Submodule.mem_sup.mpr ⟨_, (stable _ (stable u hu).1).2, _, (onker w hw).2, rfl⟩
  · apply sup_le
    · rintro _ ⟨v,rfl⟩
      rw [skewPair, LinearMap.sub_apply, sub_eq_add_neg]
      exact Submodule.mem_sup.mpr ⟨_, mem_range_self _ v, _,
        Submodule.neg_mem _ (mem_range_self _ v), rfl⟩
    · apply le_trans _ le_sup_left
      rintro v ⟨vp,vq⟩
      have a := (LinearMap.IsIdempotentElem.isProj_range P hp).map_id v vp
      have b := (LinearMap.IsIdempotentElem.isProj_range Q hq).map_id v vq
      exact ⟨v, by rw [Module.End.mul_apply,b,a]⟩

end RangeSum

section Model
variable {F : Type*} [Field F]

theorem eliminate (c a t u : F) : (c+t*u)-(c+a*u)=(t-a)*u := by ring

theorem uniqueFiber {a t z w : F} (h : t ≠ a) :
    ∃! u, (t-a)*u = z-w := by
  have hn : t-a≠0 := sub_ne_zero.mpr h
  refine ⟨(t-a)⁻¹*(z-w), mul_inv_cancel_left₀ hn _, ?_⟩
  intro y hy
  rw [← hy, inv_mul_cancel_left₀ hn]

theorem fullFiber (t z w : F) : (∀ u : F, (t-t)*u=z-w) ↔ z=w := by
  simp [sub_eq_zero, eq_comm (a := (0 : F))]

theorem angleDeficit (r : ℝ) :
    1-4*r*(1-r) = (1-2*r)^2 := by ring

theorem incidenceOffDiagonal (d b : ℝ) (hd : d≠0) (h : d≠1) :
    b*(b-1)/(d*(d-1))-(b/d)^2 = -(b/d)*(1-b/d)/(d-1) := by
  have he : d-1≠0 := sub_ne_zero.mpr h
  field_simp
  ring

theorem productCost {a b : ℝ} (hb : 0≤b) (ha' : a≤1/2) (hb' : b≤1/2) :
    (1+a)*(1+b) ≤ 9/4 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr ha') (show 0≤1+b by linarith)]

end Model

section Holder
open Finset
variable {Ω ι : Type*}

/- 最后一块保留整个系数向量，其平方和给 L_h。 -/
theorem sliceEnvelope (s : Finset ι) (c u : ι → ℝ) {L H : ℝ}
    (hc : ∑ i ∈ s, c i ^ 2 = H) (hu : ∑ i ∈ s, u i ^ 2 = L) :
    (∑ i ∈ s, c i * u i)^2 ≤ H * L := by
  rw [← hc, ← hu]
  exact sum_mul_sq_le_sq_mul_sq s c u

theorem marginalCost (s : Finset Ω) (p : Ω → ℝ) {m L : ℝ}
    (hm : ∑ z ∈ s, p z=m) (hL : 0 ≤ L) : ∑ z ∈ s, p z * (L / m) ≤ L := by
  rw [← sum_mul, hm]
  by_cases h : m=0
  · simpa [h] using hL
  · exact le_of_eq (mul_div_cancel₀ L h)

theorem holderWeights {h : ℝ} (hh : 2 ≤ h) :
    (h-2)/(2*(h-1)) + h * (1/(2*(h-1))) = 1 := by
  have hn : h-1 ≠ 0 := by linarith
  field_simp
  ring

/- 用归一化的非负因子，不要求逐项有严格正下端。 -/
theorem holderNormalized (s : Finset Ω) (t : Finset ι)
    (w : ι → ℝ) (z : Ω → ι → ℝ) (f : Ω → ℝ) {c : ℝ}
    (hw : ∀ i ∈ t, 0 ≤ w i) (hs : ∑ i ∈ t, w i = 1)
    (hz : ∀ a ∈ s, ∀ i ∈ t, 0 ≤ z a i)
    (hm : ∀ i ∈ t, ∑ a ∈ s, z a i ≤ 1) (hc : 0 ≤ c)
    (hf : ∀ a ∈ s, f a ≤ c * ∏ i ∈ t, z a i ^ w i) :
    ∑ a ∈ s, f a ≤ c := by
  refine (sum_le_sum hf).trans ?_
  rw [← mul_sum]
  apply mul_le_of_le_one_right hc
  refine (sum_le_sum fun a ha =>
    Real.geom_mean_le_arith_mean_weighted t w (z a) hw hs (hz a ha)).trans ?_
  rw [sum_comm, ← hs]
  apply sum_le_sum
  intro i hi
  rw [← mul_sum]
  exact mul_le_of_le_one_right (hw i hi) (hm i hi)

theorem maskedDomination (s : Finset Ω) (f u : Ω → ℝ) (c : ℝ)
    (h : ∀ z ∈ s, |f z| ≤ c*u z) :
    ∑ z ∈ s, f z ^ 2 ≤ c ^ 2 * ∑ z ∈ s, u z ^ 2 := by
  rw [mul_sum]
  apply sum_le_sum
  intro z hz
  rw [← mul_pow, ← sq_abs (f z)]
  exact pow_le_pow_left₀ (abs_nonneg _) (h z hz) 2

theorem orderTransport (T : (Ω → ℝ) →ₗ[ℝ] (Ω → ℝ))
    (hp : ∀ x, 0 ≤ x → 0 ≤ T x) {f u : Ω → ℝ} (h : ∀ z, |f z| ≤ u z) :
    ∀ z, |T f z| ≤ T u z := by
  have h₁ : 0 ≤ u-f := sub_nonneg.mpr fun z => (le_abs_self _).trans (h z)
  have h₂ : 0 ≤ u-(-f) := sub_nonneg.mpr fun z => (neg_le_abs _).trans (h z)
  have a := hp _ h₁
  have b := hp _ h₂
  rw [map_sub] at a
  rw [map_sub, map_neg] at b
  intro z
  exact abs_le.mpr ⟨neg_le.mp ((sub_nonneg.mp b) z), (sub_nonneg.mp a) z⟩

end Holder
end Crossbar265

#print axioms Crossbar265.compressedCommute
#print axioms Crossbar265.fixedProduct
#print axioms Crossbar265.fixedWord
#print axioms Crossbar265.fixedBoth
#print axioms Crossbar265.liftFixed
#print axioms Crossbar265.splitPair
#print axioms Crossbar265.lowerFromPair
#print axioms Crossbar265.upperFromPair
#print axioms Crossbar265.lowerKilled
#print axioms Crossbar265.upperFixed
#print axioms Crossbar265.lowerGain
#print axioms Crossbar265.skewLeft
#print axioms Crossbar265.skewRight
#print axioms Crossbar265.skewStar
#print axioms Crossbar265.pairPartsStar
#print axioms Crossbar265.disjointSum
#print axioms Crossbar265.splitRange
#print axioms Crossbar265.partsDisjoint
#print axioms Crossbar265.rankTwice
#print axioms Crossbar265.skewComplement
#print axioms Crossbar265.commonInKernel
#print axioms Crossbar265.fixedSkew
#print axioms Crossbar265.fixedRangeSum
#print axioms Crossbar265.traceNonneg
#print axioms Crossbar265.traceOnFixed
#print axioms Crossbar265.jointBound
#print axioms Crossbar265.gainBound
#print axioms Crossbar265.reversedRank
#print axioms Crossbar265.sameGain
#print axioms Crossbar265.skewSquare
#print axioms Crossbar265.squareGap
#print axioms Crossbar265.hsRank
#print axioms Crossbar265.liftVector
#print axioms Crossbar265.liftIntersection
#print axioms Crossbar265.productRange
#print axioms Crossbar265.eliminate
#print axioms Crossbar265.uniqueFiber
#print axioms Crossbar265.fullFiber
#print axioms Crossbar265.angleDeficit
#print axioms Crossbar265.incidenceOffDiagonal
#print axioms Crossbar265.productCost
#print axioms Crossbar265.gainNested
#print axioms Crossbar265.oneStrip
#print axioms Crossbar265.traceOnIntersection
#print axioms Crossbar265.traceTailOnIdeal
#print axioms Crossbar265.nestedGap
#print axioms Crossbar265.sliceEnvelope
#print axioms Crossbar265.marginalCost
#print axioms Crossbar265.holderWeights
#print axioms Crossbar265.holderNormalized
#print axioms Crossbar265.maskedDomination
#print axioms Crossbar265.orderTransport
