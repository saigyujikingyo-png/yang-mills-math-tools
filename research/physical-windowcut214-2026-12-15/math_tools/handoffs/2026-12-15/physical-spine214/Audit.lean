import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Group
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- NS214. Finite certificates and algebraic implications only. -/
noncomputable section
namespace Spine214

open Finset

section Cube
variable {G : Type} [Group G]

theorem glue_path (a b c e f : G) :
    (a*e*b⁻¹)*(b*f*c⁻¹) = a*(e*f)*c⁻¹ := by group

theorem cancel_spoke (x y e : G) : (x*e)*(y*e)⁻¹ = x*y⁻¹ := by group

theorem far_face (a b c p q r : G) :
    c*(p*r⁻¹*c)⁻¹*a*(q*p⁻¹*a)⁻¹*b = r*q⁻¹*b := by group

theorem free_p (a c d e p : G) :
    p*(c*d⁻¹*p)⁻¹*c = d ∧ (e*a⁻¹*p)*p⁻¹*a = e := by
  constructor <;> group

theorem last_chair (a b c d e : G) :
    (c*d⁻¹*a*e⁻¹*b)*(c*a*b)⁻¹ = c*d⁻¹*a*e⁻¹*a⁻¹*c⁻¹ := by group

theorem cyclic_last (a c d e : G) :
    c*d⁻¹*a*e⁻¹*a⁻¹*c⁻¹ = (c*d⁻¹)*(d*a*e*a⁻¹)⁻¹*(c*d⁻¹)⁻¹ := by group

theorem row_chair (a b c d e : G) :
    (c*d⁻¹*a*e⁻¹*b)*b⁻¹ = (c*d⁻¹)*(d*(a*e⁻¹*c)⁻¹)⁻¹*(c*d⁻¹)⁻¹ := by group

theorem separate_e (a c e e' : G) (h : a*e⁻¹*c = a*e'⁻¹*c) : e = e' := by
  exact inv_injective (mul_left_cancel (mul_right_cancel h))

theorem fixed_ends (u v a b : G) : a⁻¹*(a*u*v*b⁻¹)*b = u*v := by group

end Cube

section Certificate
-- curlMinor uses columns 0,...,10,12. The integer construction is rechecked in check.py.
def curlMinor : List (List ℕ) :=
  [[18726, 24577, 29128, 0, 0, 0, 18726, 24577, 29128, 0, 0, 0],
   [45877, 38727, 60076, 0, 0, 0, 0, 0, 0, 45877, 38727, 0],
   [15125, 9363, 52430, 0, 0, 0, 0, 0, 0, 0, 0, 15125],
   [0, 0, 0, 63341, 575, 21482, 63341, 575, 21482, 63341, 575, 63341],
   [0, 0, 0, 2341, 18023, 18205, 2341, 18023, 18205, 0, 0, 0],
   [0, 0, 0, 29492, 32173, 49153, 0, 0, 0, 29492, 32173, 0],
   [0, 0, 0, 64277, 2809, 41507, 0, 0, 0, 0, 0, 64277],
   [14189, 7129, 32405, 0, 0, 0, 14189, 7129, 32405, 14189, 7129, 14189],
   [0, 0, 0, 0, 0, 0, 33849, 33939, 37866, 0, 0, 33849],
   [44617, 41536, 36046, 44617, 41536, 36046, 0, 0, 0, 44617, 41536, 44617],
   [0, 0, 0, 0, 0, 0, 0, 0, 0, 61000, 48089, 61000],
   [17466, 27386, 5098, 17466, 27386, 5098, 17466, 27386, 5098, 0, 0, 17466]]

def inverseColumns : List (List ℕ) :=
  [[56686, 3161, 11086, 54446, 22076, 40782, 16756, 29947, 26188, 9944, 12866, 13221],
   [530, 49519, 219, 43168, 63229, 37760, 4912, 15972, 43782, 21377, 3820, 8423],
   [27852, 12304, 25995, 31024, 52885, 14939, 2960, 7764, 57313, 32913, 15051, 52933],
   [1995, 17099, 58102, 28435, 6185, 31088, 32107, 16138, 57620, 3876, 21410, 9081],
   [41060, 22460, 15949, 38665, 20030, 34228, 17834, 12912, 8736, 42824, 58341, 11183],
   [40374, 1685, 35605, 58755, 31506, 2515, 60798, 27776, 15948, 26112, 28073, 37794],
   [33488, 47966, 13875, 49728, 4178, 17718, 23173, 41938, 46364, 734, 18189, 12144],
   [58464, 44759, 39465, 1331, 46214, 41228, 16904, 24130, 17144, 64229, 48378, 20827],
   [20295, 41912, 28985, 55076, 39521, 18148, 12175, 6965, 61918, 4886, 50920, 28287],
   [5811, 4763, 22842, 29864, 14220, 32979, 29912, 24873, 62470, 54888, 24434, 51657],
   [37202, 29750, 44228, 61491, 50909, 44426, 56403, 36991, 39895, 51453, 59703, 27954],
   [45539, 46937, 24952, 8362, 4703, 39433, 51395, 57928, 16894, 10951, 48767, 20867]]

def certEntry (i j : ℕ) : ℕ :=
  ((curlMinor[i]?.getD []).zipWith Nat.mul (inverseColumns[j]?.getD [])).sum % 65537

set_option maxRecDepth 8000 in
set_option maxHeartbeats 2000000 in
theorem modular_inverse :
    (List.range 12).all (fun i => (List.range 12).all
      (fun j => certEntry i j == (if i == j then 1 else 0))) = true := by decide +kernel

end Certificate

section Choices

-- Integer numerators. The denominators for A, D, E are 3, 5, 3.
abbrev Q4 := ℤ × ℤ × ℤ × ℤ

def qmul : Q4 → Q4 → Q4
  | (a,b,c,d), (x,y,z,w) =>
    (a*x-b*y-c*z-d*w, a*y+b*x+c*w-d*z, a*z+c*x+d*y-b*w, a*w+d*x+b*z-c*y)

def qconj : Q4 → Q4
  | (a,b,c,d) => (a,-b,-c,-d)

def qorient (t : Bool) (q : Q4) := if t then qconj q else q

def topNumerator (t i j : Bool) : ℤ :=
  let a := qorient t (-1,2,2,0)
  let d := qorient t (-4,2,-2,if i then 1 else -1)
  let e := qorient t (if j then (-2,-2,0,-1) else (-2,0,-2,1))
  (qmul (qmul (qmul d a) e) (qconj a)).1

theorem eight_numerators :
    [topNumerator false false false, topNumerator false false true,
     topNumerator false true false, topNumerator false true true,
     topNumerator true false false, topNumerator true false true,
     topNumerator true true false, topNumerator true true true] =
    ([117,27,115,29,69,75,99,45] : List ℤ) := by decide +kernel

theorem orientation_choice (t i j : Bool) :
    topNumerator t i j = 117 ↔ t = false ∧ i = false ∧ j = false := by
  cases t <;> cases i <;> cases j <;> decide +kernel

theorem stereo_norm (r : ℝ) (h : 0 ≤ r) :
    ((1-r)/(1+r))^2 + 4*r/(1+r)^2 = 1 := by
  have hh : 0 < 1+r := by linarith
  field_simp
  ring

theorem reflection_norm (n d r : ℝ) (hn : n ≠ 0) :
    r-2*(2*d/n)*d+(2*d/n)^2*n = r := by
  field_simp
  ring

theorem reflection_projection (p d n slope : ℝ) (hs : slope = 0) :
    p-2*d/n*slope = p := by rw [hs]; ring

end Choices

section Star

theorem affine_map (a b c d s t x y : ℝ) (ht : t ≠ 0)
    (h : a*b+s*x=c*d+t*y) :
    y=s/t*x+(a*b-c*d)/t := by
  field_simp
  linarith

theorem conjugated_affine (u e d a : ℝ) (hd : d ≠ 0) (ha : a*a=1) :
    a*(d*(a*((u-e)/d))+e) = u+(a-1)*e := by
  have h : d*(a*((u-e)/d))=a*(u-e) := by field_simp
  rw [h,mul_add,←mul_assoc,ha]
  ring

theorem flip_isolation (a b e : ℝ) :
    (a*b-1)*e-((a-1)*e+(b-1)*e)=(a-1)*(b-1)*e := by ring

theorem translation_axis (e : ℝ) :
    ((-1:ℝ)*(-1)-1)*e-(((-1)-1)*e+((-1)-1)*e)=4*e := by ring

theorem translation_off_axis (a e : ℝ) : (a-1)*(1-1)*e=0 := by ring

theorem walsh_extract {ι : Type} (s : Finset ι) (u v : ι → ℝ) (e : ℝ)
    (h : ∑ i ∈ s, u i=0) :
    (∑ i ∈ s, u i*((v i-1)*e))=(∑ i ∈ s, u i*v i)*e := by
  calc
    _ = ∑ i ∈ s, (u i*v i-u i)*e := Finset.sum_congr rfl (fun _ _ => by ring)
    _ = _ := by rw [←Finset.sum_mul,Finset.sum_sub_distrib,h,sub_zero]

theorem triangle_sign (a b c : ℝ) (hab : a*b=1) (hbc : b*c=1) (hca : c*a=1) :
    a=b ∧ b=c ∧ a*a=1 := by
  have hb : b ≠ 0 := by intro h; rw [h,mul_zero] at hab; linarith
  have hc : c ≠ 0 := by intro h; rw [h,mul_zero] at hbc; linarith
  have ac : a=c := mul_right_cancel₀ hb (by rw [hab,mul_comm c,hbc])
  have ab : a=b := mul_left_cancel₀ hc (by rw [hca,mul_comm c b,hbc])
  exact ⟨ab, ab.symm.trans ac, by rw [←hab,ab]⟩

theorem real_sign (a : ℝ) (h : a*a=1) : a=1 ∨ a= -1 := by
  have z : (a-1)*(a+1)=0 := by linarith
  rcases mul_eq_zero.mp z with h1|h1
  · left; linarith
  · right; linarith

theorem propagate_sign (a b : ℝ) (h : a*b=1) (hs : a*a=1) : b=a := by
  have hn : a ≠ 0 := by intro hn; rw [hn,zero_mul] at h; linarith
  exact mul_left_cancel₀ hn (h.trans hs.symm)

theorem cube_dimension (j b : ℕ) (hj : 2 ≤ j) (hb : 3*j ≤ 2*b) (ht : b ≤ 12) :
    3*(j-1)+2*(12-b)<24 := by omega

theorem monomial_excess : 12*2-3 < 24 ∧ 1+2+3*3 < 13 := by decide

end Star

section Rows

theorem two_solutions (a b x y z : ℝ)
    (hx : x^2+a*x+b=0) (hy : y^2+a*y+b=0) (hz : z^2+a*z+b=0)
    (hxy : x ≠ y) : z=x ∨ z=y := by
  have h : (x-y)*(x+y+a)=0 := by linarith
  have h' := (mul_eq_zero.mp h).resolve_left (sub_ne_zero.mpr hxy)
  have p : (z-x)*(z-y)=0 := by
    linear_combination hz-hx+(x-z)*h'
  simpa [sub_eq_zero] using mul_eq_zero.mp p

theorem row_enumeration (r e d : ℕ) (he : e ≤ 2*r) (hd : d ≤ 2*e) :
    d ≤ 4*r := by omega

theorem recover_prefix {X : Type} (n : ℕ) (truth candidate : ℕ → X)
    (hend : candidate n=truth n)
    (hstep : ∀ i, i<n → candidate (i+1)=truth (i+1) → candidate i=truth i) :
    ∀ i, i≤n → candidate i=truth i := by
  induction n with
  | zero =>
    intro i hi
    simpa [Nat.eq_zero_of_le_zero hi] using hend
  | succ n ih =>
    intro i hi
    rcases Nat.eq_or_lt_of_le hi with eq|lt
    · rwa [eq]
    · exact ih (hstep n (by omega) hend) (fun j hj => hstep j (by omega)) i (by omega)

theorem patch_count (v i : ℕ) (h : i≤v) :
    6*i+12*(v-i)=6*v+6*(v-i) := by omega

theorem frame_dimension (v : ℕ) : 3*(3*v-v)=6*v := by omega

theorem incidence_count (r : ℕ) (h : r+1≤4*6) : r ≤ 23 := by omega

theorem power_separation (x y u v w : ℝ)
    (hy : x ≤ |u|) (h : u+y*v=0) (hu : |v| ≤ w) :
    x ≤ |y| *w := by
  have b : |u| = |y| *|v| := by
    have p : u= -(y*v) := by linarith
    rw [p,abs_neg,abs_mul]
  rw [b] at hy
  exact hy.trans (mul_le_mul_of_nonneg_left hu (abs_nonneg _))

end Rows

section Information
def score (joint base left right : ℝ) := joint+base-left-right

theorem move_straights (q f l r d leRaw de er : ℝ) :
    score q f l r - score q de leRaw er =
      score er f d r + score leRaw d l de := by
  unfold score; ring

theorem strip_error (j j' a b da db : ℝ)
    (h : j'-j=a+b) (ha : |a| ≤ da) (hb : |b| ≤ db) :
    |j'-j| ≤ da+db := by
  rw [h]
  exact (abs_add_le _ _).trans (add_le_add ha hb)

theorem shared_code (x y xy z hx hy hxy hz : ℝ) :
    score hxy hz hx hy - score xy z x y =
      (hz-z)+(hxy-xy)-(hx-x)-(hy-y) := by
  unfold score; ring

theorem pair_of_signs (t half : ℝ) :
    (t+half)-half-half=t-half := by ring

theorem one_bit_odds (p : ℝ) : (p/2)/(1/2* (1/2))=2*p := by ring

theorem erase_flags (u v : ℝ) (hu : u ≤ 0) (hv : v ≤ 0) :
    |u-v| ≤ -u-v := by rw [abs_le]; constructor <;> linarith

theorem likelihood_negative (p n d tv : ℝ)
    (h : d=p-n) (hn : n≤tv) : p+n ≤ d+2*tv := by linarith

theorem finite_alphabet_tail {ι : Type} (s : Finset ι) (p : ι → ℝ)
    (v : ℝ) (h : ∀ i ∈ s, p i ≤ v) :
    ∑ i ∈ s, p i ≤ (s.card : ℝ)*v := by
  have b := Finset.sum_le_sum h
  simpa only [Finset.sum_const,nsmul_eq_mul] using b

theorem budget_sum (j z t h a b c : ℝ)
    (e₁ : j-z=t+a) (e₂ : z-b=h+c) :
    j-b-t-h=a+c := by linarith

theorem one_sided (j y l t h e : ℝ)
    (h₁ : j-y=l+t+h+e) (ht : t≤0) (hh : h≤0) :
    j≤y+l+|e| := by linarith [le_abs_self e]

theorem other_side (j y l t h e v : ℝ)
    (h₁ : j-y=l+t+h+e) (ht : -l-v≤t) (hh : -2*l-v≤h) :
    y≤j+2*l+2*v+|e| := by linarith [neg_le_abs e]

theorem mean_difference (t h l : ℝ) (ht : 0≤t) (ht' : t≤l)
    (hh : 0≤h) (hh' : h≤2*l) :
    -l≤t+h-l ∧ t+h-l≤2*l := by constructor <;> linarith

theorem decoded_public (raw observed adjusted t h c z : ℝ)
    (hr : raw-observed=t+h) (hm : observed-adjusted=c-z) :
    raw-adjusted=t+(h-z)+c := by linarith

theorem recover_estimate (u v uv : ℝ) :
    u-v=(uv-v)-(uv-u) := by ring

theorem matches_average {ι : Type} (s : Finset ι) (p : ι → ℝ)
    (h : ∀ i ∈ s, p i ≠ 0) :
    ∑ i ∈ s, p i*(p i)⁻¹=(s.card : ℝ) := by
  calc
    _ = ∑ _i ∈ s, (1 : ℝ) := Finset.sum_congr rfl
      (fun i hi => mul_inv_cancel₀ (h i hi))
    _ = _ := by simp

end Information

section Local

theorem posterior_step (t a b w : ℝ)
    (hw : w=(1-t)*a+t*b) (hne : w≠0) :
    t*b/w-t=t*(1-t)*(b-a)/w := by
  field_simp
  rw [hw]
  ring

theorem posterior_square (t a b w : ℝ) (hne : w≠0) :
    w*(t*(1-t)*(b-a)/w)^2=t^2*(1-t)^2*(b-a)^2/w := by
  field_simp

theorem posterior_average {ι : Type} (s : Finset ι) (w f : ι → ℝ) (t : ℝ)
    (hw : ∑ i ∈ s, w i=1) (ht : ∑ i ∈ s, w i*f i=t) :
    ∑ i ∈ s, w i*(f i-(1/2))^2 =
      (t-(1/2))^2+∑ i ∈ s, w i*(f i-t)^2 := by
  have a : (∑ i ∈ s, w i*(f i-(1/2))^2) - (∑ i ∈ s, w i*(f i-t)^2) =
      (2*t-1)*(∑ i ∈ s, w i*f i)+(1/4-t^2)*(∑ i ∈ s, w i) := by
    rw [←Finset.sum_sub_distrib,Finset.mul_sum,Finset.mul_sum,←Finset.sum_add_distrib]
    exact Finset.sum_congr rfl (fun i _ => by ring)
  rw [hw,ht] at a
  linarith

theorem posterior_bound (x : ℝ) (hx : 0≤x) (hu : x≤1) :
    (x-1/2)^2 ≤ 1/4 := by nlinarith

theorem posterior_ambiguity (x : ℝ) : x*(1-x) ≤ 1/4 := by
  nlinarith [sq_nonneg (x-1/2)]

theorem posterior_recovery (x z : ℝ) (hz' : z≤1/2)
    (hx : 1-z≤x ∨ x≤z) : (1/2-z)^2 ≤ (x-1/2)^2 := by
  rcases hx with hx|hx
  · nlinarith
  · nlinarith

theorem projected_price (v p : ℝ) (h : p/8*(1/2)^2≤v) : p/32≤v := by linarith

theorem screen_difference (t a b : ℝ) :
    ((1-t)*a^2+t*b^2)-t*(1-t)*(a+b)^2=((1-t)*a-t*b)^2 := by ring

theorem screen (t a b w : ℝ) (ht : 0≤t) (ht' : t≤1)
    (hw : w=(1-t)*a^2+t*b^2) :
    t^2*(1-t)^2*(b^2-a^2)^2/w ≤ t*(1-t)*(b-a)^2 := by
  have u : 0 ≤ t*(1-t)*(b-a)^2 :=
    mul_nonneg (mul_nonneg ht (sub_nonneg.mpr ht')) (sq_nonneg _)
  have v : 0 ≤ w := by
    rw [hw]
    exact add_nonneg (mul_nonneg (sub_nonneg.mpr ht') (sq_nonneg _))
      (mul_nonneg ht (sq_nonneg _))
  rcases v.eq_or_lt with h|h
  · rw [←h,div_zero]; exact u
  · apply (div_le_iff₀ h).mpr
    have hgap : t*(1-t)*(a+b)^2 ≤ w := by
      rw [hw]
      linarith [screen_difference t a b, sq_nonneg ((1-t)*a-t*b)]
    convert mul_le_mul_of_nonneg_left hgap u using 1
    ring

theorem square_average (a b c d : ℝ) :
    (a^2+b^2)*(c^2+d^2)-(a*c+b*d)^2=(a*d-b*c)^2 := by ring

theorem affinity_mixture (a b c d : ℝ) :
    a*c+b*d ≤ Real.sqrt ((a^2+b^2)*(c^2+d^2)) := by
  apply Real.le_sqrt_of_sq_le
  linarith [square_average a b c d, sq_nonneg (a*d-b*c)]

theorem overlap_restriction (a b : ℝ) (ha : 0≤a) (hb : 0≤b)
    (ha' : a≤1) (hb' : b≤1) :
    1-a-b≤Real.sqrt ((1-a)*(1-b)) := by
  have c : 0 ≤ (1-a)*(1-b) := mul_nonneg (sub_nonneg.mpr ha') (sub_nonneg.mpr hb')
  have d : (1-a)*(1-b) ≤ 1 := by nlinarith
  have e := Real.sq_sqrt c
  have f := Real.sqrt_nonneg ((1-a)*(1-b))
  have g : Real.sqrt ((1-a)*(1-b)) ≤ 1 := by nlinarith
  nlinarith [mul_nonneg ha hb]

theorem range_variance (x lo hi : ℝ) (hl : lo≤x) (hh : x≤hi) :
    (x-(lo+hi)/2)^2 ≤ (hi-lo)^2/4 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hl) (sub_nonneg.mpr hh)]

theorem centered_variance {ι : Type} (s : Finset ι) (w f : ι → ℝ)
    (m a : ℝ) (hw : ∑ i ∈ s, w i=1) (hm : ∑ i ∈ s, w i*f i=m) :
    ∑ i ∈ s, w i*(f i-m)^2 ≤ ∑ i ∈ s, w i*(f i-a)^2 := by
  have p : (∑ i ∈ s, w i*(f i-a)^2)-(∑ i ∈ s, w i*(f i-m)^2) =
      (2*m-2*a)*(∑ i ∈ s, w i*f i)+(a^2-m^2)*(∑ i ∈ s, w i) := by
    rw [←Finset.sum_sub_distrib,Finset.mul_sum,Finset.mul_sum,←Finset.sum_add_distrib]
    exact Finset.sum_congr rfl (fun i _ => by ring)
  rw [hw,hm] at p
  linarith [sq_nonneg (m-a)]

theorem midpoint_correction (a b c r : ℝ)
    (h : ((a-0^2*r/8)+(b-1^2*r/8))/2≤c-(1/2)^2*r/8) :
    (a+b)/2-c≤r/32 := by linarith

theorem local_overlap (p q a b r : ℝ) (u : q≤1) (hp' : p≤1)
    (hq : 1-p≤r/32) (ho : 1-a-b≤q) :
    2-2*p*q ≤ 2*(a+b)+r/16 := by
  linarith [mul_nonneg (sub_nonneg.mpr hp') (sub_nonneg.mpr u)]

theorem reverse_test (p v c : ℝ) (hl : p/32≤v) (hu : v≤c/4) : p/8≤c := by
  linarith

end Local

section Cycle

theorem even_orbit (p q : ℝ) (hq : 0<q) : (p/q)/((1/2)*(1/q))=2*p := by
  field_simp

theorem hidden_balance (w x y z : ℝ) :
    (w+z-x-y)+(x-w) = z-y := by ring

theorem recoded_balance (j y z l t h i d : ℝ)
    (hj : j-y=l+t-i) (hy : y-z=h+d) :
    j-z-(l+t)=h-i+d := by linarith

theorem full_mass_test (a p v c : ℝ) (h : p≤a)
    (hl : a/4≤v) (hu : v≤c/4) : p≤c := by linarith

end Cycle

section Harmonic

theorem dimension_counts (m : ℝ) :
    (m+1)*(m+2)*(2*m+3)/6 =
      (m+3)*(m+2)*(m+1)/6+(m+2)*(m+1)*m/6 := by ring

theorem shell_size (m : ℝ) :
    (m+1)*(m+2)*(2*m+3)/6-(m+1)*m*(2*m+1)/6=(m+1)^2 := by ring

theorem truncation_exponent (m b l y : ℝ) (hb : 0≤b) (hl : 0≤l)
    (hm : 32*(1+b+l)≤m) (hy : y≤m/2) : y+8*b-m≤ -12*l := by linarith

theorem heat_errors (a b c d e : ℝ)
    (h₁ : |a-c|≤e) (h₂ : |b-d|≤e) : |(a-b)-(c-d)|≤2*e := by
  rw [abs_le] at h₁ h₂ ⊢
  constructor <;> linarith

theorem entropy_error (p q e u : ℝ) (he : 0≤e) (hp : p≤u)
    (hl : (1-e)*p≤q) (hu : q≤(1+e)*p) : |q-p|≤e*u := by
  rw [abs_le]
  constructor <;> nlinarith

theorem posterior_score (p q a b : ℝ) (h : p*a+q*b=0) :
    p*(a-(p*a+q*b))^2+q*(b-(p*a+q*b))^2=p*a^2+q*b^2 := by
  rw [h]
  ring

theorem pair_score (p q a b : ℝ) (h : p+q=1) :
    p*(a-(p*a+q*b))^2+q*(b-(p*a+q*b))^2=p*q*(a-b)^2 := by
  have hq : q=1-p := by linarith
  rw [hq]
  ring

theorem Fourier_tail (d rho l u : ℝ) (hr : 0<rho)
    (hd : 2/rho*(u+4*l)≤d) : u-rho*d/2≤ -4*l := by
  rw [div_mul_eq_mul_div,div_le_iff₀ hr] at hd
  linarith

theorem gram_certificate {ι Ω : Type} (s : Finset ι) (t : Finset Ω)
    (w q f : Ω → ℝ) (v a : ι → ℝ) (b : ι → Ω → ℝ)
    (hv : ∀ j ∈ s, ∑ x ∈ t, w x*q x*b j x=v j)
    (hf : ∀ x ∈ t, f x=∑ j ∈ s, a j*b j x) :
    ∑ x ∈ t, w x*q x*f x = ∑ j ∈ s, a j*v j := by
  calc
    _ = ∑ x ∈ t, ∑ j ∈ s, a j*(w x*q x*b j x) := by
      apply Finset.sum_congr rfl
      intro x hx
      rw [hf x hx,Finset.mul_sum]
      exact Finset.sum_congr rfl fun j _ => by ring
    _ = _ := by
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl
      intro j hj
      rw [←Finset.mul_sum,hv j hj]

theorem projection_energy {Ω : Type} (s : Finset Ω) (w q f : Ω → ℝ) (u : ℝ)
    (h₁ : ∑ x ∈ s, w x*q x*f x=u)
    (h₂ : ∑ x ∈ s, w x*f x*f x=u) :
    (∑ x ∈ s,w x*(q x-f x)^2)=(∑ x ∈ s,w x*(q x)^2)-u := by
  calc
    _ = ∑ x ∈ s, (w x*(q x)^2-2*(w x*q x*f x)+w x*f x*f x) :=
      Finset.sum_congr rfl (fun _ _ => by ring)
    _ = _ := by
      rw [Finset.sum_add_distrib,Finset.sum_sub_distrib,←Finset.mul_sum,h₁,h₂]
      ring

theorem residual_bound {Ω : Type} (s : Finset Ω) (w r : Ω → ℝ) (a : ℝ)
    (hw : ∀ i ∈ s, 0≤w i) (ht : ∑ i ∈ s, w i=1)
    (h : ∀ i ∈ s, |r i|≤a) :
    ∑ i ∈ s, w i*(r i)^2 ≤ a^2 := by
  calc
    _ ≤ ∑ i ∈ s, w i*a^2 := by
      apply Finset.sum_le_sum
      intro i hi
      refine mul_le_mul_of_nonneg_left ?_ (hw i hi)
      have hk := abs_le.mp (h i hi)
      nlinarith
    _ = _ := by rw [←Finset.sum_mul,ht,one_mul]

theorem quadratic_completion (q a b c t : ℝ) (h : a*t=b) :
    a*q^2-2*q*b+c = a*(q-t)^2+(c-b^2/a) := by
  rw [←h]
  by_cases ha : a = 0
  · simp [ha]
  · field_simp
    ring

theorem moment_upper (u v q t l e : ℝ) (hl : 0≤l)
    (ha : v-u≤e) (hb : q≤t) (hc : t≤4*l*v) :
    q≤4*l*(u+e) := by nlinarith

theorem moment_lower (u v q t : ℝ)
    (ha : u≤v) (hb : 3*t/4≤q) (hc : 2*v≤t) :
    3*u/2≤q := by linarith

theorem probe_pay (q z e t : ℝ) (h : |q-z|≤e) (ht : t≤q) :
    t≤z+e := by linarith [abs_le.mp h]

theorem group_error (p u err v : ℝ) (h : p≤4*u+err) (hu : u≤v) :
    p/4≤v+err/4 := by linarith

end Harmonic

section VectorBound

theorem js_numerator (x t : ℝ) :
    ((1-t)*x^2+t)^2-4*t*(1-t)*x^2=((1-t)*x^2-t)^2 := by ring

theorem js_comparison (x t a : ℝ) (ht : 0≤t) (hu : t≤1)
    (ha : 0≤a) (h : a^2=t*(1-t)) :
    2*t*(1-t)*x≤a*((1-t)*x^2+t) := by
  have hh : 0≤a*((1-t)*x^2+t) := by
    exact mul_nonneg ha (add_nonneg (mul_nonneg (sub_nonneg.mpr hu) (sq_nonneg _)) ht)
  have e : (a*((1-t)*x^2+t))^2-(2*t*(1-t)*x)^2 =
            a^2*((1-t)*x^2-t)^2 := by
    rw [mul_pow a,h]
    ring
  nlinarith [mul_nonneg (sq_nonneg a) (sq_nonneg ((1-t)*x^2-t))]

theorem weight_bound (t a : ℝ) (h : a^2=t*(1-t)) : a ≤ 1/2 := by
  nlinarith [sq_nonneg (t-1/2)]

theorem radial_parts (u v c d : ℝ)
    (h₁ : u=3/2-c/2) (h₂ : v=5*u/2-d/2) :
    v-u^2=u-(d-u*c)/2 := by
  rw [h₂,h₁]
  ring

theorem radial_variance (u v c d : ℝ) (hc : 0≤c)
    (h₁ : u=3/2-c/2) (h₂ : v=5*u/2-d/2) (hcov : u*c≤d) :
    v-u^2≤3/2 := by linarith [radial_parts u v c d h₁ h₂]

theorem monotone_covariance (t u a b : ℝ) (ht : t≤u) (ha : a≤b) :
    0≤(u-t)*(b-a) := mul_nonneg (sub_nonneg.mpr ht) (sub_nonneg.mpr ha)

theorem shifted_radius (r a v : ℝ) (hr : 0≤r) (ha : 0≤a) (hs : a^2=3/2)
    (hv : v≤1) (hcap : r^2*v≤a^2) : (1+r)^2*v≤5 := by
  have hb : (1+a)^2≤5 := by nlinarith
  rcases le_total r a with h|h
  · have hh := mul_le_mul_of_nonneg_left hv (sq_nonneg (1+r))
    nlinarith
  · have h₁ : (1+r)*a ≤ (1+a)*r := by linarith
    have h₂ : ((1+r)*a)^2 ≤ ((1+a)*r)^2 := by
      nlinarith [mul_nonneg (by linarith : 0≤1+r) ha]
    have h₃ := mul_le_mul_of_nonneg_left hcap (sq_nonneg (1+r))
    have h₄ := mul_le_mul_of_nonneg_right hb (sq_nonneg r)
    have h₅ : (1+r)^2*v*r^2 ≤ 5*r^2 := by
      rw [mul_pow,mul_pow] at h₂
      linarith
    exact le_of_mul_le_mul_right h₅ (by nlinarith : 0<r^2)

theorem angular_difference (r s z : ℝ) :
    ((r+s)/2)^2-(r^2+s^2+2*r*s*z)/4=r*s*(2-2*z)/4 := by ring

theorem angular_price (r b d : ℝ) (hr : 0<r) (hb : 0≤b) (h : b≤r) (he : d=r^2-b^2) :
    r-b≤d/r := by
  rw [le_div_iff₀ hr]
  nlinarith [mul_nonneg hb (sub_nonneg.mpr h)]

theorem radial_price (r s a : ℝ)
    (h : a≤((r-s)^2)/8) : 2*a≤(r-s)^2/4 := by linarith

theorem log_price (x a : ℝ) (h : a≤5*(x/2)^2/2) :
    2*a≤5*x^2/4 := by linarith

theorem small_mouth (n c p l : ℝ) (h : p*l ≤ n*c/2) :
    2*p*l≤n*c := by linarith

theorem area_normalization (a x p z : ℝ) (ha : 0<a) (hx : 0<x)
    (h : p/4 ≤ 2*a*x*z) :
    p/(8*a*x) ≤ z := by
  rw [div_le_iff₀ (by positivity)]
  linarith

end VectorBound


section TruePrefix

theorem crossing_barrier (j k b : ℝ) (hk : k-j>3*b) :
    j < -b ∨ k>2*b := by
  by_cases h : j < -b
  · exact Or.inl h
  · exact Or.inr (by linarith)

theorem tiny_ratio (y t : ℝ) (ht : 0≤t) (hy : y≤1/2) :
    3≤1-2*t*(y-1)+48*(y-1)^2 := by
  nlinarith [mul_nonneg ht (by linarith : 0≤1-y)]

theorem truncated_mean (t h b : ℝ) (ht : t≤1) (hh : 0≤h) (hb : b≤h) :
    1-2*t*(-h/2)+48*b≤1+49*h := by nlinarith

theorem cumulative_stop (u a p v : ℝ) (ha : 0<a) (h₁ : a*(u-p)≤v) (h₂ : v≤p) :
    u≤(1+1/a)*p := by
  rw [add_mul,one_mul,div_mul_eq_mul_div,one_mul,← sub_le_iff_le_add', div_eq_mul_inv]
  rw [← div_eq_mul_inv,le_div_iff₀ ha]
  linarith

theorem potential_step (a c b : ℝ) (hb : 0<b) (h : 0<a+b*c) :
    a^2/(a+b*c)-a/(1+b)=
      b*(a-c)/(1+b)^2+b^2*(a-c)^2/((1+b)^2*(a+b*c)) := by
  have h₁ : 0<1+b := by linarith
  field_simp
  ring

theorem potential_square (x y b : ℝ) :
    (1+b)*(x^2+b*y^2)-b*(x+y)^2=(x-b*y)^2 := by ring

theorem potential_upper (x y b : ℝ) (hb : 0<b) (h : 0<x^2+b*y^2) :
    b^2*(x^2-y^2)^2/((1+b)^2*(x^2+b*y^2)) ≤ (x-y)^2 := by
  apply (div_le_iff₀ (by positivity)).mpr
  have e : (x-y)^2*((1+b)^2*(x^2+b*y^2))-b^2*(x^2-y^2)^2 =
      (x-y)^2*(b*(x-b*y)^2+(1+b)*(x^2+b*y^2)) := by ring
  have h₁ : 0≤(x-y)^2*(b*(x-b*y)^2+(1+b)*(x^2+b*y^2)) := by positivity
  linarith

theorem crossing_charge (a c z : ℝ) (h : z*c≤a) :
    a≤2*(a-z*c/2) := by linarith

theorem threshold_charge (a c t j : ℝ) (ha : 0≤a) (hc : 0≤c)
    (h : t-1≤j) : (t-3)*a≤a*j-a+c := by nlinarith

theorem clipping_budget (d k r : ℝ) (hk : 0≤k) (hr : 1≤r) (hd : 0≤d) (h : d≤r) :
    k*d≤k*r*min 1 d := by
  rw [mul_assoc]
  apply mul_le_mul_of_nonneg_left _ hk
  rcases le_total d 1 with h' | h'
  · rw [min_eq_right h']
    nlinarith
  · rw [min_eq_left h']
    linarith

end TruePrefix

section OneBridge

theorem two_candidates (r z : ℝ) (h : 0<r+z) :
    (r+z)/2*(1-4*(r/(r+z)-1/2)^2)=2*r*z/(r+z) := by
  field_simp
  ring

theorem harmonic_low (r z a : ℝ) (hr : 0≤r) (hz : 0≤z)
    (h : 0<r+z) (h₁ : r≤a) (h₂ : z≤a) :
    r*z/a ≤ 2*r*z/(r+z) := by
  have ha : 0<a := by linarith
  rw [div_le_div_iff₀ ha h]
  nlinarith [mul_le_mul_of_nonneg_left (show r+z ≤ 2*a by linarith) (mul_nonneg hr hz)]

theorem harmonic_high (r z a : ℝ) (hz : 0≤z) (ha : 0<a) (h : a≤r) :
    2*z/(r+z) ≤ 2*z/a := by
  rw [div_le_div_iff₀ (by linarith) ha]
  nlinarith

theorem finite_jensen {ι : Type} (s : Finset ι) (w f : ι → ℝ) (m : ℝ)
    (hw : ∀ i ∈ s, 0≤w i) (hn : ∑ i ∈ s, w i=1) (hm : ∑ i ∈ s, w i*f i=m) :
    m^2 ≤ ∑ i ∈ s, w i*(f i)^2 := by
  have h₁ : 0≤∑ i ∈ s, w i*(f i-m)^2 :=
    Finset.sum_nonneg (fun i hi => mul_nonneg (hw i hi) (sq_nonneg _))
  have h₂ : (∑ i ∈ s, w i*(f i-m)^2)=
      (∑ i ∈ s, w i*(f i)^2) - 2*m*(∑ i ∈ s, w i*f i)+m^2*(∑ i ∈ s, w i) := by
    rw [Finset.mul_sum,Finset.mul_sum,←Finset.sum_sub_distrib,←Finset.sum_add_distrib]
    exact Finset.sum_congr rfl (fun i _ => by ring)
  rw [h₂,hm,hn] at h₁
  linarith

theorem discard_factors (v w : ℝ) (hv : 0≤v) (hw : w≤1) : v*w≤v := by nlinarith

theorem transfer_mean (v u n : ℝ) (h₁ : 0≤u) (h₂ : u≤v)
    (h₃ : v-u≤n) (h₄ : v≤1/4) : 0≤4*u ∧ 4*u≤1 ∧ 1-4*u≤1-4*v+4*n := by
  constructor
  · linarith
  · constructor <;> linarith

end OneBridge

section PositiveCubature

theorem kernel_head (m s t : ℝ) (hm : m≤768*s^2) (h : (s*t)^2≤(1/64)^2) :
    1/2≤1-m*t^2/2 := by
  nlinarith [mul_le_mul_of_nonneg_right hm (sq_nonneg t)]

theorem cubature_cost (w x a d : ℝ) (hd : 0≤d) (h₁ : x≤d*a) (h₂ : a≤d*w) :
    x≤d^2*w := by nlinarith [mul_le_mul_of_nonneg_left h₂ hd]

theorem cubature_sqrt (w x a b d l r : ℝ) (hd : 0≤d)
    (h₁ : |w-a|≤l) (h₂ : |x-b|≤r) (h₃ : w≤d*x) (h₄ : x≤d*w) :
    b≤d*(a+l)+r ∧ a≤d*(b+r)+l := by
  rw [abs_le] at h₁ h₂
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left h₁.2 hd]
  · nlinarith [mul_le_mul_of_nonneg_left h₂.2 hd]

theorem rounding_error (a b t u x z : ℝ)
    (ha : |a-b|≤z) (hb : |t-u|≤z) (hx : |x|≤1) (ht : |t|≤1) :
    |(a-t*x)-(b-u*x)|≤2*z ∧ |t*x|≤1 := by
  have e : (a-t*x)-(b-u*x)=a-b-(t-u)*x := by ring
  rw [e]
  have aux : |(t-u)*x|≤z := by
    rw [abs_mul]
    nlinarith [abs_nonneg (t-u)]
  constructor
  · rw [abs_le] at ha aux ⊢
    constructor <;> linarith
  · rw [abs_mul]
    nlinarith [abs_nonneg t]

end PositiveCubature


section Gaussian

theorem gaussian_complete (y h v a u w : ℝ) (ha : 0<a)
    (hw : w=(h+a^2*u-v)/a) :
    h*u-(y-w)^2/2 =
    (v+a*y)*u-(y-(h-v)/a)^2/2-a^2*u^2/2 := by
  rw [hw]
  field_simp
  ring

theorem gaussian_sum {ι : Type} (s : Finset ι) (a : ℝ)
    (y h v u w : ι → ℝ) (ha : 0<a)
    (hw : ∀ i ∈ s, w i=(h i+a^2*u i-v i)/a)
    (hu : ∑ i ∈ s, u i^2=1) :
    (∑ i ∈ s, (h i*u i-(y i-w i)^2/2)) =
      (∑ i ∈ s, ((v i+a*y i)*u i-(y i-(h i-v i)/a)^2/2))-a^2/2 := by
  calc
    _ = ∑ i ∈ s, ((v i+a*y i)*u i-(y i-(h i-v i)/a)^2/2-a^2*u i^2/2) :=
      Finset.sum_congr rfl (fun i hi => gaussian_complete _ _ _ _ _ _ ha (hw i hi))
    _ = _ := by
      have hh : (∑ i ∈ s, a^2*u i^2/2) = a^2/2 := by
        simp only [div_eq_mul_inv]
        rw [← Finset.sum_mul, ← Finset.mul_sum,hu]
        ring
      rw [Finset.sum_sub_distrib,hh]

theorem guide_split (x c v a u : ℝ) :
    x+a*u-(c+a)*v=(x-c*u)+(c+a)*(u-v) := by ring

theorem guide_two (x z : ℝ) : (x+z)^2 ≤ 2*x^2+2*z^2 := by
  nlinarith [sq_nonneg (x-z)]

theorem guide_moment (x z r s : ℝ) (h : z≤s) (h₁ : x≤24*s+196*z)
    (hr : r≤x/880) : r≤s/4 := by linarith

theorem gaussian_score (t x m n : ℝ) (ht : 0<t) (h : n=t*x) :
    -( -n+t*m)/(2*t)=(x-m)/2 := by
  rw [h]
  field_simp
  ring

theorem weighted_derivative (p a b c d : ℝ)
    (h : b=d*a+p*c) : 2*a*b-a^2*d=d*a^2+p*(2*a*c) := by
  rw [h]
  ring

theorem covariance_integrand (a m q t : ℝ) (ht : 0<t) :
    (2*t*(q-a*m)*q-2*t*(q-a*m)*a*m)/(2*t)=(q-a*m)^2 := by
  field_simp

theorem entropy_difference (x a b : ℝ) :
    (x-a)/2-(x-b)/2=(b-a)/2 := by ring

theorem nonnegative_pair (z a n m x : ℝ) (hz : z≤a)
    (h : a≤n*m*x/2) : 2*z≤n*m*x := by linarith

theorem divergence_barrier (p d z w e : ℝ) (h₁ : d*p-1≤z)
    (h₂ : z≤w+e) (h₃ : e≤1) : d*p-2≤w := by linarith

theorem covariance_scale (j k c x n m : ℝ)
    (hx : 0≤x) (hk : n*m≤c*k^6) (h : 2*j≤n*m*x) :
    2*j≤c*(k^6*x) := by nlinarith [mul_le_mul_of_nonneg_right hk hx]

theorem gaussian_debit (a b c d u v w : ℝ) (h₁ : a-b=u)
    (h₂ : c-d=v) (h₃ : u-v=w) : a-b-c+d=w := by linarith

end Gaussian

#print axioms glue_path
#print axioms cancel_spoke
#print axioms far_face
#print axioms free_p
#print axioms last_chair
#print axioms cyclic_last
#print axioms row_chair
#print axioms separate_e
#print axioms fixed_ends
#print axioms modular_inverse
#print axioms eight_numerators
#print axioms orientation_choice
#print axioms stereo_norm
#print axioms reflection_norm
#print axioms reflection_projection
#print axioms affine_map
#print axioms conjugated_affine
#print axioms flip_isolation
#print axioms translation_axis
#print axioms translation_off_axis
#print axioms walsh_extract
#print axioms triangle_sign
#print axioms real_sign
#print axioms propagate_sign
#print axioms cube_dimension
#print axioms monomial_excess
#print axioms two_solutions
#print axioms row_enumeration
#print axioms recover_prefix
#print axioms patch_count
#print axioms frame_dimension
#print axioms incidence_count
#print axioms power_separation
#print axioms move_straights
#print axioms strip_error
#print axioms shared_code
#print axioms pair_of_signs
#print axioms one_bit_odds
#print axioms erase_flags
#print axioms likelihood_negative
#print axioms finite_alphabet_tail
#print axioms budget_sum
#print axioms one_sided
#print axioms other_side
#print axioms mean_difference
#print axioms decoded_public
#print axioms recover_estimate
#print axioms matches_average
#print axioms posterior_step
#print axioms posterior_square
#print axioms posterior_average
#print axioms posterior_bound
#print axioms posterior_ambiguity
#print axioms posterior_recovery
#print axioms projected_price
#print axioms screen_difference
#print axioms screen
#print axioms square_average
#print axioms affinity_mixture
#print axioms overlap_restriction
#print axioms range_variance
#print axioms centered_variance
#print axioms midpoint_correction
#print axioms local_overlap
#print axioms reverse_test
#print axioms even_orbit
#print axioms hidden_balance
#print axioms recoded_balance
#print axioms full_mass_test
#print axioms dimension_counts
#print axioms shell_size
#print axioms truncation_exponent
#print axioms heat_errors
#print axioms entropy_error
#print axioms posterior_score
#print axioms pair_score
#print axioms Fourier_tail
#print axioms gram_certificate
#print axioms projection_energy
#print axioms residual_bound
#print axioms quadratic_completion
#print axioms moment_upper
#print axioms moment_lower
#print axioms probe_pay
#print axioms group_error
#print axioms js_numerator
#print axioms js_comparison
#print axioms weight_bound
#print axioms radial_parts
#print axioms radial_variance
#print axioms monotone_covariance
#print axioms shifted_radius
#print axioms angular_difference
#print axioms angular_price
#print axioms radial_price
#print axioms log_price
#print axioms small_mouth
#print axioms area_normalization

#print axioms crossing_barrier
#print axioms tiny_ratio
#print axioms truncated_mean
#print axioms cumulative_stop
#print axioms potential_step
#print axioms potential_square
#print axioms potential_upper
#print axioms crossing_charge
#print axioms threshold_charge
#print axioms clipping_budget
#print axioms two_candidates
#print axioms harmonic_low
#print axioms harmonic_high
#print axioms finite_jensen
#print axioms discard_factors
#print axioms transfer_mean
#print axioms kernel_head
#print axioms cubature_cost
#print axioms cubature_sqrt
#print axioms rounding_error

#print axioms gaussian_complete
#print axioms gaussian_sum
#print axioms guide_split
#print axioms guide_two
#print axioms guide_moment
#print axioms gaussian_score
#print axioms weighted_derivative
#print axioms covariance_integrand
#print axioms entropy_difference
#print axioms nonnegative_pair
#print axioms divergence_barrier
#print axioms covariance_scale

#print axioms gaussian_debit

end Spine214
