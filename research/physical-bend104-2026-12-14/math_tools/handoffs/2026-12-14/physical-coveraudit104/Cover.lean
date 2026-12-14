/- SPDX-License-Identifier: Apache-2.0
   Adapted from the Wilson Yang–Mills distribution, revision 3456e5e.
   See NOTICE and LICENSE in this directory for sources and changes. -/
import YM.Gauge.Casimir

/-!
A replacement for the color hypotheses in the Wilson startup and reset arguments.
This module leaves the October definition of Gauge.Simple intact.
-/
noncomputable section
set_option autoImplicit false
open scoped InnerProductSpace Matrix.Norms.Frobenius
namespace YM.Gauge
open LinearMap
variable {G H : Gauge}

/-- Only ideals invariant under the *whole* compact group are tested. -/
structure Joint (G : Gauge) : Prop where
  nonabelian : ∃ x y : G.Color, G.ad x y ≠ 0
  stable : ∀ I : Submodule ℝ G.Color,
    (∀ x y, y ∈ I → G.ad x y ∈ I) →
    (∀ u y, y ∈ I → G.adjoint u y ∈ I) → I = ⊥ ∨ I = ⊤

theorem Simple.joint (h : G.Simple) : G.Joint :=
  ⟨h.nonabelian, fun I hI _ => h.ideals I hI⟩

namespace Joint
theorem matrices (h : G.Joint) :
    ∃ X ∈ G.lie, ∃ Y ∈ G.lie, X*Y-Y*X ≠ 0 := by
  obtain ⟨x,y,hxy⟩ := h.nonabelian
  refine ⟨_,G.colorMat_mem x,_,G.colorMat_mem y,?_⟩
  rw [← G.colorMat_ad]
  exact fun e => hxy (G.colorMat_injective (e.trans (map_zero G.colorMat).symm))

theorem nontrivial_color (h : G.Joint) : Nontrivial G.Color := by
  obtain ⟨x,y,hxy⟩ := h.nonabelian
  exact ⟨_,_,hxy⟩

theorem bracket_transport (g : G.El) (x y : G.Color) :
    G.adjoint g (G.ad x y) = G.ad (G.adjoint g x) (G.adjoint g y) := by
  apply G.colorMat_injective
  simp only [G.mat_adjoint,G.colorMat_ad,conjugate,mul_sub,sub_mul,Matrix.mul_assoc]
  rw [← Matrix.mul_assoc (star (G.mat g)) (G.mat g), G.mat_star_mul, one_mul,
      ← Matrix.mul_assoc (star (G.mat g)) (G.mat g), G.mat_star_mul, one_mul]

theorem perfect (h : G.Joint) (I : Submodule ℝ G.Color)
    (hI : ∀ x y, G.ad x y ∈ I) : I = ⊤ := by
  let S : Set G.Color := {z | ∃ x y, G.ad x y = z}
  let V := Submodule.span ℝ S
  have hv (x y : G.Color) : G.ad x y ∈ V := Submodule.subset_span ⟨x,y,rfl⟩
  have hs (g : G.El) (y : G.Color) (hy : y ∈ V) : G.adjoint g y ∈ V := by
    have he : V ≤ V.comap (G.adjoint g) := by
      apply Submodule.span_le.mpr
      rintro _ ⟨a,b,rfl⟩
      change G.adjoint g (G.ad a b) ∈ V
      rw [bracket_transport]
      exact hv _ _
    exact he hy
  obtain ⟨a,b,hab⟩ := h.nonabelian
  have htop := (h.stable V (fun x y _ => hv x y) hs).resolve_left
    (fun e => hab ((Submodule.mem_bot ℝ).mp (e ▸ hv a b)))
  rw [eq_top_iff,← htop]
  apply Submodule.span_le.mpr
  rintro _ ⟨x,y,rfl⟩
  exact hI x y

theorem linear_zero {W : Type*} [AddCommGroup W] [Module ℝ W]
    (h : G.Joint) (f : G.Color →ₗ[ℝ] W) (hf : ∀ x y, f (G.ad x y)=0) : f=0 :=
  ker_eq_top.mp (h.perfect f.ker hf)

theorem center (h : G.Joint) (z : G.Color) (hz : ∀ x, G.ad x z = 0) : z = 0 := by
  have he := h.linear_zero (innerₛₗ ℝ z) (fun x y => by
    change ⟪z,G.ad x y⟫_ℝ = 0
    rw [real_inner_comm,Gauge.ad_skew,hz,inner_zero_right,neg_zero])
  exact inner_self_eq_zero.mp (LinearMap.congr_fun he z)

theorem twist (g : G.El) (x y : G.Color) :
    ⟪G.adjoint g x,G.adjoint g y⟫_ℝ = ⟪x,y⟫_ℝ :=
  (LinearIsometry.inner_map_map (⟨G.adjoint g,G.norm_adjoint g⟩ :
      G.Color →ₗᵢ[ℝ] G.Color)) x y

theorem symmetric_scalar (h : G.Joint) (B : G.Color →ₗ[ℝ] G.Color →ₗ[ℝ] ℝ)
    (hs : ∀ x y, B x y = B y x)
    (hi : ∀ x y z, B (G.ad x y) z = - B y (G.ad x z))
    (hg : ∀ g x y, B (G.adjoint g x) (G.adjoint g y) = B x y) :
    ∃ c : ℝ, ∀ x y, B x y = c * ⟪x,y⟫_ℝ := by
  letI := h.nontrivial_color
  let A : Module.End ℝ G.Color :=
    ((InnerProductSpace.toDual ℝ G.Color).symm.toLinearEquiv.toLinearMap :
      (G.Color →L[ℝ] ℝ) →ₗ[ℝ] G.Color).comp (toContinuousLinearMap.toLinearMap.comp B)
  have ha (x y) : ⟪A x,y⟫_ℝ = B x y := InnerProductSpace.toDual_symm_apply
  have hav : A.IsSymmetric := fun x y => by rw [ha,real_inner_comm (A y),ha,hs]
  let n := Module.finrank ℝ G.Color
  let i : Fin n := ⟨0,Module.finrank_pos⟩
  let c : ℝ := hav.eigenvalues (rfl : Module.finrank ℝ G.Color = n) i
  have he : Module.End.eigenspace A c = ⊤ := by
    apply Or.resolve_left (h.stable _ ?_ ?_)
    · exact Module.End.hasEigenvalue_of_hasEigenvector (hav.hasEigenvector_eigenvectorBasis rfl i)
    · intro x y hy
      rw [Module.End.mem_eigenspace_iff] at hy ⊢
      apply ext_inner_right ℝ
      intro z
      rw [ha,hi,← ha,hy,real_inner_smul_left,real_inner_smul_left,Gauge.ad_skew,mul_neg]
    · intro g y hy
      rw [Module.End.mem_eigenspace_iff] at hy ⊢
      apply ext_inner_right ℝ
      intro z
      obtain ⟨w,rfl⟩ : ∃ w, G.adjoint g w = z :=
        ⟨G.adjoint g⁻¹ z,by rw [← G.adjoint_mul,mul_inv_cancel,G.adjoint_one]⟩
      rw [ha,hg,← ha,hy,real_inner_smul_left,real_inner_smul_left,twist]
  refine ⟨c,fun x y => ?_⟩
  have hx : x ∈ Module.End.eigenspace A c := he.symm ▸ Submodule.mem_top
  rw [← ha,Module.End.mem_eigenspace_iff.mp hx,real_inner_smul_left]


theorem velocity (x y : G.Color) :
    HasDerivAt (fun t : ℝ => G.adjoint (G.lieExp (t • x)) y) (G.ad x y) 0 := by
  let U := fun t : ℝ => G.mat (G.lieExp (t • x))
  have hx : HasDerivAt U (G.colorMat x) 0 := by
    unfold U
    simp only [G.mat_lieExp,map_smul]
    simpa using! hasDerivAt_exp_smul_const (G.colorMat x) (0:ℝ)
  have hd := G.projectColor.toContinuousLinearMap.hasFDerivAt.comp_hasDerivAt 0
    ((hx.mul_const (G.colorMat y)).mul hx.star)
  refine hd.congr_deriv ?_
  simp only [U,zero_smul,G.mat_lieExp,map_zero,NormedSpace.exp_zero,star_one,
    G.colorMat_skew,mul_one,one_mul,mul_neg]
  rfl

theorem infinitesimal (B : G.Color →ₗ[ℝ] G.Color →ₗ[ℝ] ℝ)
    (hg : ∀ g x y, B (G.adjoint g x) (G.adjoint g y) = B x y)
    (x y z : G.Color) : B (G.ad x y) z = - B y (G.ad x z) := by
  let L := LinearMap.toContinuousLinearMap
    (LinearMap.toContinuousLinearMap.toLinearMap ∘ₗ B)
  have he := (L.hasFDerivAt.comp_hasDerivAt 0 (velocity x y)).clm_apply (velocity x z)
  have hw (v : G.Color) : G.adjoint (G.lieExp ((0:ℝ) • x)) v = v := G.colorMat_injective (by simp [conjugate])
  change HasDerivAt (fun t => B (G.adjoint (G.lieExp (t • x)) y) (G.adjoint (G.lieExp (t • x)) z))
    (B (G.ad x y) _ + B _ (G.ad x z)) 0 at he
  simp_rw [hw,hg] at he
  exact eq_neg_of_add_eq_zero_left (he.unique (hasDerivAt_const ..))

theorem real_scalar (h : G.Joint) (B : G.Color →ₗ[ℝ] G.Color →ₗ[ℝ] ℝ)
    (hg : ∀ g x y, B (G.adjoint g x) (G.adjoint g y) = B x y) :
    ∃ c : ℝ, ∀ x y, B x y = c * ⟪x,y⟫_ℝ := by
  have hi := infinitesimal B hg
  apply h.symmetric_scalar B _ hi hg
  have flip_ad (x y : G.Color) : G.ad x y = -G.ad y x :=
    G.colorMat_injective (by simp)
  have cyc (x y z : G.Color) : B (G.ad x y) z = B x (G.ad y z) := by
    rw [flip_ad x y,map_neg,LinearMap.neg_apply,hi,neg_neg]
  have sym (x y z : G.Color) : B (G.ad x y) z = B z (G.ad x y) := by
    rw [hi,flip_ad x z,map_neg,neg_neg,← cyc,hi,flip_ad,map_neg,neg_neg]
  have h0 := h.linear_zero (B - B.flip) (by
    intro x y
    exact LinearMap.ext (fun z => sub_eq_zero.mpr (sym x y z)))
  exact fun x y => LinearMap.congr_fun (LinearMap.congr_fun (show B = B.flip from sub_eq_zero.mp h0) x) y

theorem killing_full (g : G.El) (x y : G.Color) :
    G.minusKilling (G.adjoint g x) (G.adjoint g y) = G.minusKilling x y := by
  let L := G.adjoint g
  let R := G.adjoint g⁻¹
  have prod : G.ad (L x) * G.ad (L y) = L * (G.ad x * G.ad y) * R := by
    ext1 z
    simp only [Module.End.mul_apply,L,R,bracket_transport,← G.adjoint_mul,mul_inv_cancel,
      G.adjoint_one]
  have inv : R * L = (1 : Module.End ℝ G.Color) := by
    ext1 z
    simp only [Module.End.mul_apply,L,R,← G.adjoint_mul,inv_mul_cancel,G.adjoint_one,
      Module.End.one_apply]
  change -(trace ℝ G.Color (G.ad (L x) * G.ad (L y))) = -trace ℝ G.Color (G.ad x * G.ad y)
  rw [prod,trace_mul_comm _ _ R,← mul_assoc,inv,one_mul]

theorem trace_adjoint (h : G.Joint) (x y : G.Color) :
    -trace ℝ G.Color (G.ad x * G.ad y) = G.casimir * ⟪x,y⟫_ℝ := by
  obtain ⟨c,hc⟩ := h.real_scalar G.minusKilling killing_full
  haveI := h.nontrivial_color
  let b := EuclideanSpace.basisFun G.ColorIndex ℝ
  have hs (i) : trace ℝ G.Color (G.ad (b i) ∘ₗ G.ad (b i)) = -c := by
    rw [← neg_eq_iff_eq_neg]
    change G.minusKilling (b i) (b i) = _
    rw [hc,b.inner_eq_one,mul_one]
  have hn : G.lieDim ≠ 0 := by
    rw [lieDim,← G.colorIso.finrank_eq]
    exact Module.finrank_pos.ne'
  have e : G.casimir = c := by
    change -(∑ i,trace ℝ G.Color (G.ad (b i) ∘ₗ G.ad (b i))) / G.lieDim = _
    simp only [hs,Finset.sum_const,Finset.card_univ,Fintype.card_fin]
    simp [hn]
  rw [e]
  exact hc x y

theorem casimir_pos (h : G.Joint) : 0 < G.casimir := by
  obtain ⟨x,y,he⟩ := h.nonabelian
  let b := EuclideanSpace.basisFun G.ColorIndex ℝ
  obtain ⟨i,hi⟩ : ∃ i, G.ad x (b i) ≠ 0 := by
    by_contra! hn
    have ht : G.ad x = 0 := b.toBasis.ext fun i => hn i
    simp [ht] at he
  have hk : 0 < G.minusKilling x x := by
    rw [minusKilling_sq x b]
    exact Finset.sum_pos' (fun _ _ => sq_nonneg _)
      ⟨i,Finset.mem_univ i,sq_pos_of_ne_zero (norm_ne_zero_iff.mpr hi)⟩
  change 0 < -trace ℝ G.Color (G.ad x * G.ad x) at hk
  rw [h.trace_adjoint] at hk
  exact pos_of_mul_pos_left hk (real_inner_self_nonneg)

theorem slopeConstant_pos (h : G.Joint) : 0 < G.slopeConstant := by
  have := h.casimir_pos
  unfold slopeConstant
  positivity


section Sheets
variable {E : Type} [DecidableEq E]
variable (e : H.Color ≃ₗ[ℝ] (E → G.Color))
def pin (i : E) : G.Color →ₗ[ℝ] H.Color :=
  e.symm.toLinearMap.comp (LinearMap.single ℝ (fun _ : E => G.Color) i)

theorem read_pin (i j : E) (x : G.Color) :
    e (pin e i x) j = if j = i then x else 0 := by
  simp [pin,Pi.single_apply]

theorem pin_injective (i : E) : Function.Injective (pin e i) := by
  intro x y h
  have hx := congrArg (fun z => e z i) h
  simpa only [read_pin,ite_true] using hx

variable (br : ∀ x y i, e (H.ad x y) i = G.ad (e x i) (e y i))
variable (tr : ∀ i j, ∃ u, ∀ x, H.adjoint u (pin e i x) = pin e j x)

include br in
theorem pin_ad (i : E) (x : G.Color) (z : H.Color) :
    H.ad (pin e i x) z = pin e i (G.ad x (e z i)) := by
  apply e.injective
  funext j
  rw [br,read_pin,read_pin]
  split
  · next h => rw [h]
  · simp

variable [Fintype E] [Nonempty E]
include br tr in
theorem ofSheets (h : G.Simple) : H.Joint := by
  constructor
  · obtain ⟨x,y,hxy⟩ := h.nonabelian
    let i := Classical.choice (inferInstance : Nonempty E)
    refine ⟨pin e i x,pin e i y,fun he => hxy ?_⟩
    have hz := congrArg (fun z => e z i) he
    simpa only [br,read_pin,ite_true,map_zero,Pi.zero_apply] using hz
  intro I hI hU
  by_cases hb : I = ⊥
  · exact Or.inl hb
  right
  obtain ⟨x,hx,h0⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hb
  obtain ⟨i,hi⟩ : ∃ i, e x i ≠ 0 := by
    by_contra! hh
    exact h0 (e.injective (by rw [map_zero]; exact funext hh))
  obtain ⟨y,hy⟩ : ∃ y, G.ad y (e x i) ≠ 0 := by
    by_contra! hn
    exact hi (h.joint.center _ hn)
  let K := I.comap (pin e i)
  have km (p q : G.Color) (hq : q ∈ K) : G.ad p q ∈ K := by
    have ht := hI (pin e i p) (pin e i q) hq
    rw [pin_ad e br,read_pin,if_pos rfl] at ht
    exact ht
  have htop : K = ⊤ := by
    apply (h.ideals K km).resolve_left
    intro he
    have ht := hI (pin e i y) x hx
    rw [pin_ad e br] at ht
    exact hy ((Submodule.mem_bot ℝ).mp (he ▸ (show G.ad y (e x i) ∈ K from ht)))
  have all (j : E) (z : G.Color) : pin e j z ∈ I := by
    obtain ⟨u,hu⟩ := tr i j
    rw [← hu]
    exact hU u _ (show z ∈ K from htop.symm ▸ Submodule.mem_top)
  apply top_unique
  intro z _
  have hz : (∑ j, pin e j (e z j)) = z := by
    apply e.injective
    funext k
    simp [map_sum,Finset.sum_apply,read_pin]
  rw [← hz]
  exact I.sum_mem (fun j _ => all j _)


omit [Fintype E] [Nonempty E] in
include br in
theorem pin_killing (i : E) (x y : G.Color) :
    H.minusKilling (pin e i x) (pin e i y) = G.minusKilling x y := by
  let F := (G.ad x * G.ad y).comp ((LinearMap.proj i).comp e.toLinearMap)
  have l : H.ad (pin e i x) * H.ad (pin e i y) = (pin e i).comp F := by
    ext1 z
    rw [Module.End.mul_apply,pin_ad e br,pin_ad e br,read_pin,if_pos rfl]
    rfl
  have r : F.comp (pin e i) = G.ad x * G.ad y := by
    ext1 z
    change (G.ad x * G.ad y) (e (pin e i z) i) = _
    rw [read_pin,if_pos rfl]
  change -trace ℝ H.Color (H.ad _ * H.ad _) = -trace ℝ G.Color (G.ad _ * G.ad _)
  rw [l,trace_comp_comm',r]

include br tr in
theorem scale (h : G.Simple) (a : ℝ)
    (metric : ∀ i x, a * ⟪pin e i x,pin e i x⟫_ℝ = ⟪x,x⟫_ℝ) :
    H.casimir = a * G.casimir ∧ H.slopeConstant = a * G.slopeConstant := by
  have j := ofSheets e br tr h
  let i := Classical.choice (inferInstance : Nonempty E)
  obtain ⟨x,y,hxy⟩ := h.nonabelian
  let z := G.ad x y
  have h0 : pin e i z ≠ 0 := fun he => hxy (pin_injective e i (he.trans (map_zero _).symm))
  have hx := pin_killing e br i z z
  change -trace ℝ H.Color (H.ad _ * H.ad _) = -trace ℝ G.Color (G.ad _ * G.ad _) at hx
  rw [j.trace_adjoint,Gauge.trace_adjoint h,← metric i z] at hx
  have eq : H.casimir = a * G.casimir := by
    apply mul_right_cancel₀ (show ⟪pin e i z,pin e i z⟫_ℝ ≠ 0 from
      fun he => h0 (inner_self_eq_zero.mp he))
    rw [hx]
    ring
  refine ⟨eq,?_⟩
  unfold slopeConstant
  rw [eq]
  ring
end Sheets

end Joint

namespace FixedBand

/-- A continuous trial displacement, with all evaluations allowed to be clipped
    to the local band, has a center strictly inside that band at every level. -/
theorem center {m N : ℕ} (hm : m ≤ N) (r : ℕ → ℝ → ℝ) (E w : ℕ → ℝ)
    (hc : Continuous (r m)) (htop : ∀ t, r N t = t)
    (hm0 : E m = 0) (he : ∀ i, m ≤ i → i ≤ N → E i < w i)
    (hs : ∀ i, m ≤ i → i < N → ∀ t,
      |r (i+1) t-r i t| ≤ E (i+1) - E i) :
    ∃ t : ℝ, r m t = 0 ∧ ∀ i, m ≤ i → i ≤ N → |r i t| ≤ E i ∧ |r i t| < w i := by
  have all (t : ℝ) (i : ℕ) (hi : m ≤ i) (hn : i ≤ N) : |r i t-r m t| ≤ E i := by
    induction i, hi using Nat.le_induction with
    | base => simp [hm0]
    | succ i hi ih =>
      calc
        _ ≤ |r (i+1) t-r i t| + |r i t-r m t| := abs_sub_le ..
        _ ≤ E (i+1)-E i + E i := add_le_add (hs i hi hn t) (ih (Nat.le_of_succ_le hn))
        _ = _ := sub_add_cancel _ _
  have h0 : 0 ≤ E N := (abs_nonneg _).trans (all 0 N hm le_rfl)
  have ends (t : ℝ) := abs_le.mp (all t N hm le_rfl)
  have hz : (0 : ℝ) ∈ Set.Icc (r m (-E N)) (r m (E N)) := by
    have h := ends (-E N)
    have k := ends (E N)
    rw [htop] at h k
    constructor <;> linarith
  obtain ⟨t,_,ht⟩ := intermediate_value_Icc (neg_le_self h0) hc.continuousOn hz
  refine ⟨t,ht,fun i hi hn => ?_⟩
  have h := all t i hi hn
  rw [ht,sub_zero] at h
  exact ⟨h,h.trans_lt (he i hi hn)⟩

end FixedBand
end YM.Gauge

#print axioms YM.Gauge.Simple.joint
#print axioms YM.Gauge.Joint.matrices
#print axioms YM.Gauge.Joint.nontrivial_color
#print axioms YM.Gauge.Joint.bracket_transport
#print axioms YM.Gauge.Joint.perfect
#print axioms YM.Gauge.Joint.linear_zero
#print axioms YM.Gauge.Joint.center
#print axioms YM.Gauge.Joint.twist
#print axioms YM.Gauge.Joint.symmetric_scalar
#print axioms YM.Gauge.Joint.velocity
#print axioms YM.Gauge.Joint.infinitesimal
#print axioms YM.Gauge.Joint.real_scalar
#print axioms YM.Gauge.Joint.killing_full
#print axioms YM.Gauge.Joint.trace_adjoint
#print axioms YM.Gauge.Joint.casimir_pos
#print axioms YM.Gauge.Joint.slopeConstant_pos
#print axioms YM.Gauge.Joint.read_pin
#print axioms YM.Gauge.Joint.pin_injective
#print axioms YM.Gauge.Joint.pin_ad
#print axioms YM.Gauge.Joint.ofSheets
#print axioms YM.Gauge.Joint.pin_killing
#print axioms YM.Gauge.Joint.scale
#print axioms YM.Gauge.FixedBand.center

