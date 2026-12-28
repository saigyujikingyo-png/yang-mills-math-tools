import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- KLD. Finite identities and scalar bounds only. The Wilson gluing and the
   limiting sector and translation arguments are in README.md. -/
noncomputable section
namespace Kaleido266

section Operations
variable {R : Type*} [Ring R] {A B C P Q : R}

theorem disjointProduct (hp : P*P=P) (hq : Q*Q=Q) (hc : Q*P=P*Q) :
    (P*Q)*(P*Q)=P*Q := by
  calc
    _ = P*(Q*P)*Q := by noncomm_ring
    _ = (P*P)*(Q*Q) := by rw [hc]; noncomm_ring
    _ = _ := by rw [hp,hq]

theorem complementCorners (hp : P*P=P) (hb : B*B=B) (hl : P*B=B) (hr : B*P=B) :
    (P-B)*(P-B)=P-B ∧ B*(P-B)=0 ∧ (P-B)*B=0 := by
  rw [sub_mul, mul_sub, mul_sub, hp, hl, hr, hb, sub_self, sub_zero,
      sub_mul, hl, hb, sub_self]
  exact ⟨rfl, rfl, rfl⟩

theorem disjointSquare (ha : A*A=B) (hc : C*C=C) (hl : A*C=0) (hr : C*A=0) :
    (A+C)*(A+C)=B+C := by
  rw [add_mul,mul_add,mul_add,ha,hc,hl,hr,add_zero,zero_add]

theorem threeValues (h : A*A*A=A) :
    (A*A)*(A*A)=A*A := by rw [← mul_assoc, h]

theorem differenceOfSquares (U V X : R) :
    (1+U)*X*(1+V)-(1-U)*X*(1-V)=(U*X+X*V)+(U*X+X*V) := by
  noncomm_ring

theorem mirrorSquare (X Y : R) (h : Y*X=X*Y) :
    (X*Y)*(X*Y)=X*X*(Y*Y) := by
  calc
    _ = X*(Y*X)*Y := by noncomm_ring
    _ = _ := by rw [h]; noncomm_ring
end Operations

variable {a b c d e g k l m n p r s t u w x y z τ : ℝ}

theorem seamWidth (hn : n=2*m) (hl : l=n*d) :
    l/2=m*d ∧ l/2+m*d=l := by constructor <;> rw [hl,hn] <;> ring

theorem halfBand (hd : 0<d) :
    0<d/4 ∧ d/4<3*d/4 ∧ 3*d/4<d ∧ d/4 + d/2 + d/4=d ∧ 2*(d/2)=d :=
  by refine ⟨?_,?_,?_,?_,?_⟩ <;> linarith

theorem traceAMGM (hz : 0≤z) : 2*(x*y)*z ≤ (x^2+y^2)*z := by
  have hm := mul_nonneg (sq_nonneg (x-y)) hz
  nlinarith only [hm]

theorem negativeChord (hc : -1 ≤ x) (hd : x ≤ 1) :
    0 ≤ (1-x)/2 ∧ ((1-x)/2)^2 ≤ 1 := by
  constructor
  · linarith
  · nlinarith [mul_nonneg (sub_nonneg.mpr hd) (add_nonneg (by linarith : 0≤1+x)
      (by norm_num : (0:ℝ)≤2))]

theorem gramMinor (hg : 0<g) (h : x^2 ≤ a*g) (hx : 0<x) : 0<a :=
  pos_of_mul_pos_left ((sq_pos_of_pos hx).trans_le h) hg.le

theorem pairedNorm (hh : x^2≤x*y) (hy : 0≤y) :
    x≤y := by
  by_cases h : 0<x
  · rw [pow_two] at hh
    exact le_of_mul_le_mul_left hh h
  · linarith

theorem crossBudget : 33/40*(x^2+x*y) ≤ x^2+y^2 := by
  nlinarith only [sq_nonneg (80*y-33*x),sq_nonneg x]

theorem crossTangent (hx : 0≤x) : (2/3)*x^2-7/108 ≤ (33/40)*x^3 := by
  have h := mul_nonneg (sq_nonneg (x-160/297)) (show 0≤x+80/297 by linarith)
  nlinarith only [h]

theorem reflectedBudget (hx : 0≤x) (h : x^3≤y^2+y*z) :
    (2/3)*x^2-7/108 ≤ y^2+z^2 := by
  linarith only [h,crossTangent hx,crossBudget (x := y) (y := z)]

theorem openSquare : x*y-3*y^2 ≤ x^2/12 := by
  nlinarith only [sq_nonneg (x-6*y)]

theorem weightedSign {i j yB yC hS W : ℝ}
    (hj : 0≤j) (ha : a= -i+yB) (hc : -k+t-a=j+yC)
    (hY : y≤hS+i/3+7*k/108+j)
    (hW : 3*hS+yB-7*yC-3*y≤W/12)
    (hm : W≤9*τ+b+49*c+6*t-42*u) (hT : b+c=τ) :
    245/3*k+96*a+90*(b-t)+42*(c+u) ≤ 100*τ := by
  linarith

theorem strictFromGram (hk : 0<k) (ht : t≤τ) (hg : 0<g)
    (hx : (k-t)^2≤a*g) (hy : 245/3*k+96*a≤100*τ) :
    49/60*k < τ := by
  by_cases hs : k≤τ
  · linarith
  · have h : 0<a := gramMinor hg hx (by linarith)
    linarith

theorem twoChords (hr : x≤1) :
    21*(1-x^2) ≤ 90*(1-x) ∧ 21*(1-x^2) ≤ 42*(1+x) := by
  constructor
  · nlinarith only [hr,sq_nonneg (1-x)]
  · nlinarith only [sq_nonneg (1+x)]

theorem hermitianLoss (hu : u^2 ≤ τ*x) (hτ : 0<τ)
    (h : y+x ≤ b) : y + u^2/τ ≤ b := by
  have h' : u^2/τ ≤ x := (div_le_iff₀ hτ).mpr (by nlinarith only [hu])
  linarith

theorem besselDual (h : ∀ i j : ℝ, (i*a+j*w)^2 ≤ (b*i^2+c*j^2)*s)
    (hb : 0<b) (hc : 0<c) :
    a^2/b+w^2/c ≤ s := by
  have h₁ : a/b*a+w/c*w = a^2/b+w^2/c := by ring
  have h₂ : b*(a/b)^2+c*(w/c)^2 = a^2/b+w^2/c := by
    rw [div_pow,div_pow,← mul_div_assoc,← mul_div_assoc]
    have he : ∀ u t : ℝ, 0<t → t*u^2/t^2=u^2/t := by
      intro u t ht
      apply (div_eq_div_iff (pow_ne_zero _ ht.ne') ht.ne').mpr
      ring
    rw [he a b hb, he w c hc]
  have h₃ := h (a/b) (w/c)
  rw [h₁,h₂] at h₃
  by_cases hp : 0<a^2/b+w^2/c
  · rw [pow_two] at h₃
    exact le_of_mul_le_mul_left h₃ hp
  · have hs := h 1 0
    have hh : 0≤s := nonneg_of_mul_nonneg_right
      ((sq_nonneg _).trans hs) (by simpa using hb)
    linarith

theorem dualZero (h : ∀ x : ℝ, (x*a)^2 ≤ (0:ℝ)) : a=0 := by
  have h₁ := h 1
  rw [one_mul] at h₁
  nlinarith [sq_nonneg a]

theorem gramYoung (h : z^2≤a*e) : 2*z^2≤a^2+e^2 := by
  nlinarith [sq_nonneg (a-e)]

theorem weightedCauchy (hb : 0<b) (hc : 0<c) :
    (z+w)^2 ≤ (b/2+c)*(2*z^2/b+w^2/c) := by
  have h : 0≤(2*c*z-b*w)^2 := sq_nonneg _
  apply le_of_mul_le_mul_left _ (show 0<2*b*c by positivity)
  have h₁ : b*(2*z^2/b)=2*z^2 := mul_div_cancel₀ _ hb.ne'
  have h₂ : c*(w^2/c)=w^2 := mul_div_cancel₀ _ hc.ne'
  have hp := congrArg (fun p : ℝ => p*(2*c)*(b/2+c)) h₁
  have hq := congrArg (fun p : ℝ => p*(2*b)*(b/2+c)) h₂
  nlinarith only [h,hp,hq]

theorem zeroSecondWeight (hb : 0<b) :
    z^2 = (b/2)*(2*z^2/b) := by
  have h := mul_div_cancel₀ (2*z^2) hb.ne'
  nlinarith only [h]

theorem lastCauchy (ha : 0<a) (h₁ : x^2≤a*(2-p^2)) (h₂ : u=y*p) :
    (u+x)^2 ≤ 2*(a+y^2) := by
  have h₃ : 0 ≤ (a*p-y*x)^2 := sq_nonneg _
  have h₄ := mul_le_mul_of_nonneg_left h₁
    (show 0≤a+y^2 from add_nonneg ha.le (sq_nonneg y))
  rw [h₂]
  apply le_of_mul_le_mul_left _ ha
  nlinarith only [h₃,h₄]

theorem imaginaryBudget (h : k^2 ≤ 2*(τ*b+(r+τ)*(τ-b/2)))
    (hb : 0≤b) (hτ : τ≤r) : k^2 ≤ 2*(r+τ)*τ := by
  nlinarith only [h,mul_le_mul_of_nonneg_right hτ hb]

theorem imaginaryCost (hr : 0≤r) (hτ : 0≤τ) (h : k^2 ≤ 2*(r+τ)*τ) :
    (Real.sqrt (r^2+2*k^2)-r)/2 ≤ τ := by
  have hh := Real.sq_sqrt (show 0 ≤ r^2+2*k^2 by positivity)
  by_contra! ht
  have hq := mul_pos (show 0<Real.sqrt (r^2+2*k^2)-(r+2*τ) by linarith)
      (show 0 < Real.sqrt (r^2+2*k^2)+(r+2*τ) by linarith)
  nlinarith only [hh,h,hq]

#print axioms disjointProduct
#print axioms complementCorners
#print axioms disjointSquare
#print axioms threeValues
#print axioms differenceOfSquares
#print axioms mirrorSquare
#print axioms seamWidth
#print axioms halfBand
#print axioms traceAMGM
#print axioms negativeChord
#print axioms gramMinor
#print axioms pairedNorm
#print axioms crossBudget
#print axioms crossTangent
#print axioms reflectedBudget
#print axioms openSquare
#print axioms weightedSign
#print axioms strictFromGram
#print axioms twoChords
#print axioms hermitianLoss
#print axioms besselDual
#print axioms dualZero
#print axioms gramYoung
#print axioms weightedCauchy
#print axioms zeroSecondWeight
#print axioms lastCauchy
#print axioms imaginaryBudget
#print axioms imaginaryCost

end Kaleido266
