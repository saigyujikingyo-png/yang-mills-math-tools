import Mathlib.Tactic.LinearCombination
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp

/- Finite identities and real inequalities for GRP.
   Disintegrations, the Wilson integrals, and the limiting steps are in README.md. -/
noncomputable section
namespace Grip242
open Finset Real
variable {ι κ μ ν : Type*}

/- GRP5. At fixed F, write q for the X,Y law and u,v for the two fillings. -/
theorem pair_mass (G : Finset ι) (H : Finset κ)
    (u : ι → ℝ) (v : κ → ℝ) (q : ℝ)
    (hu : ∑ g ∈ G, u g = 1) (hv : ∑ h ∈ H, v h = 1) :
    ∑ g ∈ G, ∑ h ∈ H, q * u g * v h = q := by
  simp only [← Finset.mul_sum, hv, mul_one, hu]

theorem first_view (Y : Finset μ) (H : Finset κ)
    (q : μ → ℝ) (v : μ → κ → ℝ) (u : ℝ)
    (hv : ∀ y ∈ Y, ∑ h ∈ H, v y h = 1) :
    ∑ y ∈ Y, ∑ h ∈ H, q y * u * v y h = (∑ y ∈ Y, q y) * u := by
  rw [Finset.sum_mul]
  refine Finset.sum_congr rfl fun y hy => ?_
  rw [← Finset.mul_sum, hv y hy, mul_one]

theorem second_view (X : Finset ν) (G : Finset ι)
    (q : ν → ℝ) (u : ν → ι → ℝ) (v : ℝ)
    (hu : ∀ x ∈ X, ∑ g ∈ G, u x g = 1) :
    ∑ x ∈ X, ∑ g ∈ G, q x * u x g * v = (∑ x ∈ X, q x) * v := by
  rw [Finset.sum_mul]
  refine Finset.sum_congr rfl fun x hx => ?_
  rw [← Finset.sum_mul, ← Finset.mul_sum, hu x hx, mul_one]

theorem paid_views (s : Finset ι) (p q x y z : ι → ℝ)
    (hx : ∑ i ∈ s, p i*x i = ∑ i ∈ s, q i*x i)
    (hy : ∑ i ∈ s, p i*y i = ∑ i ∈ s, q i*y i)
    (hz : ∑ i ∈ s, p i*z i = ∑ i ∈ s, q i*z i) :
    ∑ i ∈ s, p i*(x i+y i+z i) = ∑ i ∈ s, q i*(x i+y i+z i) := by
  simp only [mul_add, Finset.sum_add_distrib, hx, hy, hz]

/- GRP6. Zero probabilities are allowed in p. -/
theorem atom_kl (x y : ℝ) (hx : 0 ≤ x) (hy : 0 < y) :
    x-y ≤ x * (log x-log y) := by
  rcases hx.eq_or_lt with h|h
  · subst x
    simpa using hy.le
  have a := Real.log_le_sub_one_of_pos (show 0 < y/x by positivity)
  rw [Real.log_div hy.ne' h.ne'] at a
  have b := mul_le_mul_of_nonneg_left a h.le
  rw [mul_sub x (y/x), mul_div_cancel₀ _ h.ne', mul_one] at b
  linarith

theorem subprobability (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ i ∈ s, 0 < q i)
    (h1 : ∑ i ∈ s, p i = 1) (h2 : ∑ i ∈ s, q i ≤ 1) :
    0 ≤ ∑ i ∈ s, p i * (log (p i)-log (q i)) := by
  have hc := Finset.sum_le_sum
    (fun i hi => atom_kl (p i) (q i) (hp i hi) (hq i hi))
  rw [Finset.sum_sub_distrib, h1] at hc
  exact (sub_nonneg.mpr h2).trans hc

theorem bound_return (x y r : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hr : r^2 ≤ x^2*y^2) : r ≤ x*y := by
  nlinarith [mul_nonneg hx hy]

theorem normalize_action (s : Finset ι) (p w u v : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hw : ∀ i ∈ s, 0 < w i)
    (hu : ∀ i ∈ s, 0 < u i) (hv : ∀ i ∈ s, 0 < v i)
    (h1 : ∑ i ∈ s, p i = 1) (h2 : ∑ i ∈ s, w i*u i*v i ≤ 1) :
    0 ≤ ∑ i ∈ s, p i * (log (p i) - log (w i) - log (u i) - log (v i)) := by
  have hp' : ∀ i ∈ s, 0 < w i*u i*v i :=
    fun i hi => mul_pos (mul_pos (hw i hi) (hu i hi)) (hv i hi)
  refine (subprobability s p (fun i => w i*u i*v i) hp hp' h1 h2).trans_eq ?_
  refine Finset.sum_congr rfl fun i hi => ?_
  rw [Real.log_mul (mul_pos (hw i hi) (hu i hi)).ne' (hv i hi).ne',
    Real.log_mul (hw i hi).ne' (hu i hi).ne']
  ring

/- GRP7. x,y are the sums of the two whole-slice log densities.
   d is the change of their integrals. -/
theorem action_difference (s : Finset ι) (p q w x y : ι → ℝ) (d : ℝ)
    (hw : ∑ i ∈ s, p i*w i = ∑ i ∈ s, q i*w i)
    (hq : ∑ i ∈ s, p i*log (q i) = ∑ i ∈ s, q i*log (q i))
    (hd : (∑ i ∈ s, p i*x i) - (∑ i ∈ s, q i*y i) = d) :
    (∑ i ∈ s, p i*(log (p i)-w i-x i/2)) -
      (∑ i ∈ s, q i*(log (q i)-w i-y i/2)) =
      (∑ i ∈ s, p i*(log (p i)-log (q i))) - d/2 := by
  simp only [mul_sub, Finset.sum_sub_distrib, div_eq_mul_inv,
    ← mul_assoc, ← Finset.sum_mul, hw, hq]
  simp only [← div_eq_mul_inv]
  linarith

theorem entropy_difference (m n fg fh f : ℝ) :
    (m-fg-fh+f)-(n-fg-fh+f) = m-n := by ring

theorem conditioned_chain (all fgx fhy f fxy fx fy : ℝ) :
    all - (fxy + (fgx-fx) + (fhy-fy)) =
      (all + f - fgx - fhy) - (fxy + f - fx - fy) := by ring

theorem switch_chain (all fgx fhy f fgh fg fh : ℝ) :
    all - (fgh + (fgx-fg) + (fhy-fh)) =
      (all + f - fgx - fhy) - (fgh + f - fg - fh) := by ring

/- GRP8 and GRP9, using log densities. -/
theorem two_rows (all fg fh f u ag ah a v bg bh b : ℝ) :
    all + f - fg - fh =
      (u+a-ag-ah) + (v+b-bg-bh) + (all-u-v) -
      (fg-ag-bg) - (fh-ah-bh) + (f-a-b) := by ring

theorem bridge_density (uv u v total w l p q : ℝ) :
    (uv-u-v)-(total-w-(u+v)/2) =
      (l-(p+q)/2) - (total-uv-(w-l)) - ((u-p)+(v-q))/2 := by ring

theorem bridge_cost (b d e f a : ℝ) (hb : b+f ≤ a) (hd : d ≤ f) (he : e ≤ f) :
    b+(d+e)/2 ≤ a := by linarith

/- GRP10, including both favorable terms and both re-pairing residuals. -/
theorem bridge_identity (x z y d d' m n u t t' j k jf l b c : ℝ)
    (h1 : m-n=d-(t-t')/2) (h2 : d=z-x) (h3 : d'=z-y)
    (h4 : y=t+u-j-k+jf) (h5 : u-m=l-b-c) :
    x=l-j-k+jf-b-c+(t+t')/2+d'+n := by linarith

theorem bridge_bound (x l j k jf b c t t' d n a : ℝ)
    (h : x=l-j-k+jf-b-c+(t+t')/2+d+n)
    (h1 : 0 ≤ jf) (h2 : b+c ≤ a) (h3 : 0 ≤ t) (h4 : 0 ≤ t')
    (h5 : 0 ≤ d) (h6 : 0 ≤ n) : l-j-k-a ≤ x := by linarith

theorem insertion (s : Finset ι) (p q z x : ι → ℝ)
    (h : ∑ i ∈ s, p i*z i = ∑ i ∈ s, q i*z i) :
    ∑ i ∈ s, q i*x i = (∑ i ∈ s, q i*(x i-z i)) + ∑ i ∈ s, p i*z i := by
  simp only [mul_sub, Finset.sum_sub_distrib, h, sub_add_cancel]

theorem change_score (full base l r a : ℝ)
    (ha : full ≤ a) (hb : base ≤ l) (hr : 0 ≤ r) :
    full+base-l-r ≤ a := by linarith

theorem score_four (u x j k i a b c : ℝ)
    (h : u-j-k-a ≤ x) (hx : x ≤ i+a) (hj : j ≤ b+a) (hk : k ≤ c+a) :
    u-b-c-i ≤ 4*a := by linarith

theorem tilt_normal (s : Finset ι) (p z : ι → ℝ) (q : ℝ)
    (hq : 0 < q) (hs : ∑ i ∈ s, p i * Real.exp (z i) = q) :
    ∑ i ∈ s, p i * (Real.exp (z i)/q) = 1 := by
  simp only [div_eq_mul_inv, ← mul_assoc, ← Finset.sum_mul, hs, mul_inv_cancel₀ hq.ne']

theorem tilt_exponent (s : Finset ι) (p z : ι → ℝ) (hs : s.Nonempty)
    (hp : ∀ i ∈ s, 0 < p i)
    (h : ∀ u : ι → ℝ, (∀ i ∈ s, 0 < u i) → (∑ i ∈ s, p i*u i = 1) →
      ∑ i ∈ s, p i*u i*(z i-Real.log (u i)) ≤ 0) :
    ∑ i ∈ s, p i * Real.exp (z i) ≤ 1 := by
  let q := ∑ i ∈ s, p i * Real.exp (z i)
  have hq : 0 < q := Finset.sum_pos
    (fun i hi => mul_pos (hp i hi) (Real.exp_pos _)) hs
  have hn := tilt_normal s p z q hq rfl
  have hb := h (fun i => Real.exp (z i)/q) (fun _ _ => by positivity) hn
  simp only [Real.log_div (Real.exp_pos _).ne' hq.ne', Real.log_exp, sub_sub_cancel] at hb
  rw [← Finset.sum_mul, hn, one_mul] at hb
  exact (Real.log_le_iff_le_exp hq).mp hb |>.trans_eq Real.exp_zero

/- GRP14–17. -/
theorem gap_sum (d k a m n : ℝ) (h : d+m+n ≤ k+a) (hm : 0 ≤ m) (hn : 0 ≤ n) :
    d ≤ k+a := by linarith

theorem side_split (d b c f dp bp cp fp dn bn cn fn : ℝ) :
    d+f-b-c-((dp+fp-bp-cp)+(dn+fn-bn-cn)) =
      (d-dp-dn)+(f-fp-fn)-(b-bp-bn)-(c-cp-cn) := by ring

theorem side_bound (d f b c j a : ℝ) (hd : d ≤ a+j) (hf : f ≤ b) (hc : 0 ≤ c) :
    d+f-b-c ≤ a+j := by linarith

theorem physical_pair (l x g h p q i k j a : ℝ)
    (h0 : l-g-h-a ≤ x) (h1 : x-(p+q) ≤ a+j)
    (h2 : p ≤ i+a) (h3 : q ≤ k+a) : l-g-h-4*a-j ≤ i+k := by linarith

theorem score_six (l x y g h j a b c : ℝ)
    (h0 : l-g-h-4*a-j ≤ x+y) (h1 : g ≤ b+a) (h2 : h ≤ c+a) :
    l-b-c-x-y-j ≤ 6*a := by linarith

theorem reflection_variance (s : Finset ι) (p f : ι → ℝ) (m : ℝ)
    (hp : ∑ i ∈ s, p i = 1) (hm : ∑ i ∈ s, p i*f i = m) :
    ∑ i ∈ s, p i*(f i-m)^2 = (∑ i ∈ s, p i*(f i)^2)-m^2 := by
  have ht : ∀ i, p i*(f i-m)^2 = p i*(f i)^2 - 2*(p i*f i)*m + p i*m^2 := by
    intro i
    ring
  simp only [ht, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.sum_mul,
    ← Finset.mul_sum, hp, hm]
  ring

theorem reflection_square (s : Finset ι) (p f : ι → ℝ) (m : ℝ)
    (h : ∀ i ∈ s, 0 ≤ p i) (hp : ∑ i ∈ s, p i = 1)
    (hm : ∑ i ∈ s, p i*f i = m) : m^2 ≤ ∑ i ∈ s, p i*(f i)^2 := by
  exact sub_nonneg.mp ((reflection_variance s p f m hp hm).symm ▸
    Finset.sum_nonneg (s := s) fun i hi => mul_nonneg (h i hi) (sq_nonneg (f i-m)))

/- GRP18–27. -/
theorem tilted_hit (p q x b : ℝ) (h : p ≤ b*q) (hx : 0 ≤ x) :
    p ≤ p*(1-x)+b*q*x := by nlinarith

theorem retained_mass (p a b e : ℝ) (hp : e^2 < p) (ha : a ≤ e^2/8)
    (hb : b ≤ e^2/4) : e^2/2 < p-a-b := by nlinarith

theorem projection_price (g x d a : ℝ) (h : g+x ≤ d+a) (hx : 0 ≤ x) :
    g ≤ d+a := by linarith

theorem half_threshold (u p q g h j a b c : ℝ) (h0 : u-g-h-4*a-j ≤ p+q)
    (hg : g ≤ b+a) (hh : h ≤ b+a) (hp : p ≤ c) (hq : q ≤ c) :
    u-2*b-6*a-j ≤ 2*c := by linarith

theorem weighted_bands (s : Finset ι) (w a b : ι → ℝ) (c : ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hs : ∑ i ∈ s, w i = 1)
    (h : ∀ i ∈ s, c ≤ a i+b i) :
    c ≤ (∑ i ∈ s, w i*a i) + ∑ i ∈ s, w i*b i := by
  have hk := Finset.sum_le_sum fun i hi =>
    mul_le_mul_of_nonneg_left (h i hi) (hw i hi)
  simpa only [mul_add, Finset.sum_add_distrib, ← Finset.sum_mul, hs, one_mul] using hk

theorem entropy_refill (x y h k t e : ℝ) (h1 : y*h-t*(y-x)-e ≤ x*k)
    (hh : 0 ≤ h) (hxy : x ≤ y) : x*h-t*(y-x)-e ≤ x*k := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hxy) hh]

/- GRP28–34. -/
theorem new_score (f l r z : ℝ) : (z+f-l-r) = (z-l)+(f-r) := by ring

theorem new_score_bound (x y d f a b u v : ℝ) (h : y-x=d+f-a-b)
    (hd : -v ≤ d) (hf : -v ≤ f) (ha : a ≤ u) (hb : b ≤ u) :
    x-2*u-2*v ≤ y := by linarith

theorem swapped_score (x y a b t v : ℝ) (hx : t ≤ x) (hy : t ≤ y)
    (ha : a ≤ v) (hb : b ≤ v) : t-v ≤ (x+y-a-b)/2 := by linarith

theorem overlap_budget (o p c z e : ℝ) (ho : e ≤ o) (h : o ≤ p+c+z)
    (hp : p ≤ e/4) (hz : z ≤ e/4) : e/2 ≤ c := by linarith

theorem trace_budget (o p x e : ℝ) (ho : e ≤ o) (h : o ≤ p+x)
    (hp : p ≤ e/4) (he : 0 ≤ e) : (e/2)^2 ≤ x^2 := by nlinarith

theorem identity_mixture (a b : ℝ) : a*b+(1-a)*b=b := by ring

theorem channel_product (p b d x : ℝ) (h : x^2=(p-2)*x+(p-1)) :
    (1+b*x)*(1+d*x) = 1+(p-1)*b*d+(b+d+(p-2)*b*d)*x := by
  linear_combination b*d*h

theorem channel_defect (p b d : ℝ) :
    1+(p-1)*b*d-(b+d+(p-2)*b*d) = (1-b)*(1-d) := by ring

theorem incidence_hit (p z : ℝ) (h : 0 < p) :
    (1+z*(p-1))/p=z+(1-z)/p := by
  field_simp
  ring

theorem gram_within (p : ℝ) : (p-1)^2+(p-1)=p*(p-1) := by ring

theorem gram_between (p : ℝ) : -(p-1)-(p-1)+(p-2)= -p := by ring

theorem agreement (a b s : ℝ) (h : a+b=1) (hc : a-b ≤ s) :
    a ≤ (1+s)/2 := by linarith


/- GRP36–45. Three disjoint arms and four reflection positions. -/
theorem three_dual (x y z xy yz zx whole : ℝ) :
    2*(xy+yz+zx-2*whole)-(x+y+z-whole) =
      (xy+yz-y-whole)+(yz+zx-z-whole)+(zx+xy-x-whole) := by ring

theorem three_bipartitions (x y z xy yz zx whole : ℝ) :
    (x+yz-whole)+(y+zx-whole)+(z+xy-whole) =
      (x+y+z-whole)+(xy+yz+zx-2*whole) := by ring

theorem whole_refill (a b c t x y z w : ℝ) :
    (a-x)+(b-y)+(c-z)-(t-w)=(a+b+c-t)-(x+y+z-w) := by ring

theorem partial_refill (a b c t x y z w h k j : ℝ) :
    (h+a-x-(t-w))+(k+b-y-(t-w))+(j+c-z-(t-w)) =
      (a+b+c-2*t)-(x+y+z-2*w)+(h+k+j-(t-w)) := by ring

theorem three_rows_total (a b c t x y z w aa ab ac m f g q : ℝ) :
    (a+x-aa)+(b+y-ab)+(c+z-ac)-(t+w-m)-2*(f+g-q) =
     (a+b+c-t-2*f)+(x+y+z-w-2*g)+m-(aa+ab+ac)+2*q := by ring

theorem three_rows_dual (a b c t x y z w aa ab ac m f g q : ℝ) :
    (a+x-aa)+(b+y-ab)+(c+z-ac)-2*(t+w-m)-(f+g-q) =
     (a+b+c-2*t-f)+(x+y+z-2*w-g)+2*m-(aa+ab+ac)+q := by ring

theorem transport_total (a g e t u b c : ℝ)
    (ha : g ≤ a) (hg : t+u-3*b ≤ g) (hc : a-e ≤ c+t/2) :
    u+t/2-3*b-c ≤ e := by linarith

theorem transport_dual (a g e t d u b c k : ℝ)
    (ha : g ≤ a) (hg : d+2*u-3*b ≤ g) (hk : 0 ≤ k)
    (hc : a-e+k ≤ 3*c+(t+d)/2) : 2*u+(d-t)/2-3*b-3*c ≤ e := by linarith

theorem projection_total (a b e w : ℝ)
    (h : b-w ≤ e) : a-e ≤ a-b+w := by linarith

theorem projection_dual (a b e w : ℝ)
    (h : b-w ≤ e) : a+b-2*e ≤ a-b+2*w := by linarith

theorem combine_three (u t d b c w m te de : ℝ)
    (ht : u+t/2-3*b-c ≤ te) (hd : 2*u+(d-t)/2-3*b-3*c ≤ de)
    (hT : te ≤ m+w) (hD : de ≤ m+2*w) (h : t ≤ 2*d) :
    5*u/3-3*b-7*c/3-5*w/3 ≤ m := by linarith

theorem three_scores (l u m b c w a j r s : ℝ)
    (hm : 5*u/3-3*b-7*c/3-5*w/3 ≤ m)
    (hu : l-a+c ≤ u) (hc : c ≤ a+r) (hw : w ≤ a+j)
    (hs : m-3*a ≤ s) : 5*l/3-3*b-7*a-2*r/3-5*j/3 ≤ s := by linarith

theorem quarter_reflect (p q r s : ℝ) (hp : p^2 ≤ q)
    (hq : q^2 ≤ r) (hr : r ≤ s) : p^4 ≤ s := by
  have h : (p^2)^2 ≤ q^2 := pow_le_pow_left₀ (sq_nonneg p) hp 2
  nlinarith

theorem nine_denominator (l b v : ℝ) (h : 5*l/3-b ≤ 3*v) :
    5*l/9-b/3 ≤ v := by linarith


/- GRP46–62. The comparisons are made on the retained part of the path law. -/
theorem reflected_blocks (n : ℕ) (p q : ℝ) (hp : 0 ≤ p)
    (h : p^n ≤ q) : p^(n*2) ≤ q^2 := by
  rw [pow_mul]
  exact pow_le_pow_left₀ (pow_nonneg hp _) h 2

theorem diagonal_change (r x y : ℝ) (hy : 0 ≤ y)
    (hx : x ≤ 1/8) (hh : y ≤ 1/8) (h : r^2 ≤ x*y) :
    -(1/8) ≤ r ∧ r ≤ 1/8 := by
  have ht := mul_le_mul_of_nonneg_right hx hy
  constructor <;> nlinarith

theorem chain_return (d x y : ℝ) (hd : 0 ≤ d) (hu : d ≤ 1/2)
    (hx : 1-d^2/2 ≤ x) (hy : x-1/8 ≤ y) : 3/4 ≤ y := by
  nlinarith

theorem step_return (x y : ℝ) (hx : x ≤ 1) (hy : y ≤ x+1/8) :
    y ≤ 9/8 := by linarith

theorem sum_ends (n : ℕ) (u : ℕ → ℝ) :
    (∑ j ∈ Finset.range n, (u j+u (j+1)))+u 0 =
        2*(∑ j ∈ Finset.range n, u j)+u n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, Finset.sum_range_succ]
    linarith

theorem path_density (a b w x y s r z f g t : ℝ)
    (hx : x+y=a+b+2*s) (hf : f=w+(x+y)/2+r-t)
    (hg : g=w+(a+b)/2+z) :
    f-s-g=r-z-t := by linarith

theorem half_count (m p x : ℝ) (hm : 0 < m)
    (hl : (2*m-1)/2 ≤ x)
    (hu : x ≤ (m/2-1)*(1-p)+(2*m-1)*p) : 1/3 ≤ p := by
  by_contra h
  have he : p < 1/3 := lt_of_not_ge h
  nlinarith [mul_lt_mul_of_pos_left he hm]

theorem path_retention (p q u v : ℝ)
    (hp : 1/3 ≤ p) (hq : p^2 ≤ q)
    (hu : u ≤ 1/100) (hv : v ≤ 1/25) : 1/20 ≤ q-u-v := by
  nlinarith

theorem two_halves (m a b p q s : ℝ) (ha : (m/2)*a ≤ p)
    (hb : (m/2)*b ≤ q) (hs : p+q ≤ s) : (m/2)*(a+b) ≤ s := by
  linarith

theorem score_positive_part (s a x y v z c d u : ℝ)
    (hs : s=a+x+y-v-z) (hx : 0 ≤ x) (hy : 0 ≤ y)
    (hv : 0 ≤ v) (hz : 0 ≤ z) (hx' : x ≤ c) (hy' : y ≤ c)
    (hv' : v ≤ c) (hz' : z ≤ c) (hp : a ≤ u) (hq : u ≤ a+d) :
    |s-u| ≤ 2*c+d := by
  rw [abs_le]
  constructor <;> linarith

theorem endpoint_charge (m a b p q x y c t : ℝ) (hm : 0 ≤ m)
    (hp : a ≤ p+c) (hq : b ≤ q+c) (hx : (m/2)*(p+q) ≤ x)
    (hy : x ≤ y+t) : (m/2)*(a+b)-m*c-t ≤ y := by
  nlinarith [mul_le_mul_of_nonneg_left (add_le_add hp hq) hm]

theorem many_refills (m x y z u v : ℝ) :
    x+y-m*z-(u-(m-1)*v)=(x-(m-1)*z)-(u-(m-1)*v)+(y-z) := by ring

theorem time_dual_split (m x y z p q r : ℝ) :
    (x-p)-(m-1)*(y-q)-(z-r) =
        x-(m-1)*y-z+(m-1)*q-p+r := by ring

theorem path_dual_budget (m b a g e low cost c c₀ t u v f h : ℝ) (hm : 1 ≤ m)
    (ha : g ≤ a) (hg : g=h+(m-1)*u-v+f)
    (hf : 0 ≤ f) (hu : b*low-t ≤ u) (hh : cost-c₀ ≤ h)
    (he : a-e ≤ cost+m*c) :
    (m-1)*b*low-((m-1)*t+v+m*c+c₀) ≤ e := by
  nlinarith only [ha,hg,hf,hh,he,mul_le_mul_of_nonneg_left hu (sub_nonneg.mpr hm)]

theorem many_arms (m a b e w : ℝ) (hm : 1 ≤ m) (h : b-w ≤ e) :
    a+(m-2)*b-(m-1)*e ≤ a-b+(m-1)*w := by
  nlinarith only [mul_le_mul_of_nonneg_left h (sub_nonneg.mpr hm)]

theorem path_scores (m b low c e a w t : ℝ) (hm : 0 < m) (hb : 0 < b)
    (hl : (m-1)*b*low-c ≤ e) (hu : e ≤ m*b*(t+a)+(m-1)*w) :
    (1-1/m)*low-a-(c+(m-1)*w)/(m*b) ≤ t := by
  have h := le_trans hl hu
  field_simp
  linarith

theorem fixed_fraction (m d c x : ℝ) (hx : 0 ≤ x)
    (hd : 1/m ≤ d/2) (hc : c ≤ d*x/2) :
    (1-d)*x ≤ (1-1/m)*x-c := by
  linarith [mul_le_mul_of_nonneg_right hd hx]


/- GRP64–68. Uniform joint bins and one-sided finite messages. -/
theorem log_oscillation (x y t : ℝ) (ht : 0 ≤ t)
    (hx : |x| ≤ 6*t/(1+12*t)) (hy : |y| ≤ 6*t/(1+12*t)) :
    |x-y| ≤ 1 := by
  have hn : 0 < 1+12*t := by positivity
  have h : 6*t/(1+12*t) ≤ 1/2 := by
    rw [div_le_iff₀ hn]
    linarith
  rw [abs_le] at hx hy ⊢
  constructor <;> linarith

theorem crossing_mass (a m n u : ℝ) (hm : 0 < m) (hn : 0 < n)
    (h : a ≤ u*n*m) : a/(n*m) ≤ u := by
  rw [div_le_iff₀ (show 0 < n*m by positivity)]
  linarith

theorem high_cells (s : Finset ι) (f : ι → ℝ) (b c : ℝ)
    (hf : ∀ i ∈ s, b ≤ f i) (h : ∑ i ∈ s, f i ≤ c) :
    s.card*b ≤ c := by
  have h' := Finset.sum_le_sum hf
  simpa using le_trans h' h

theorem without_replacement (n m : ℝ) (hn : 1 < n) (hm : 1 ≤ m) :
    (n-1)/(n*m-1)*(n*m) ≤ n := by
  have h : n ≤ n*m := by nlinarith
  rw [div_mul_eq_mul_div, div_le_iff₀ (show 0 < n*m-1 by linarith)]
  linarith

theorem posterior_error (x q : ℝ) (h : x^2 ≤ q) :
    1-q ≤ 2*(1-x) := by nlinarith [sq_nonneg (1-x)]

theorem near_labels (n m t u d : ℝ) (ht : 0 < t)
    (hm : m*t ≤ d) (hd : d ≤ 2*n*u) :
    n*(1-2*u/t) ≤ n-m := by
  rw [mul_sub, mul_one, ← mul_div_assoc]
  have h : m ≤ n*(2*u)/t := by rw [le_div_iff₀ ht]; linarith
  linarith

theorem row_projection (n : ℝ) (hn : 0 < n) :
    (1-1/n)^2+(n-1)*(1/n)^2 = 1-1/n := by
  field_simp
  ring

theorem label_spectrum (n m x y z : ℝ) (hn : 1 < n) (hm : 0 < m)
    (h : n*m*(x-1/n)^2 ≤ m*(1-1/n)*y) (hu : y ≤ z) :
    (n*x-1)^2/(n-1) ≤ z := by
  have hn' : 0 < n := by linarith
  apply le_trans _ hu
  rw [div_le_iff₀ (show 0 < n-1 by linarith)]
  have h' := (mul_le_mul_iff_right₀ hm).mp
    (show m*(n*(x-1/n)^2) ≤ m*((1-1/n)*y) by linarith)
  field_simp at h'
  linarith

theorem sharp_side (p q : ℝ) (hp : 1 < p) :
    (p*(q+(1-q)/p)-1)^2/(p-1) = p^2*(p-1)*(q/p)^2 := by
  have hp' : 0 < p := by linarith
  have h : 0 < p-1 := by linarith
  field_simp
  ring

#print axioms pair_mass
#print axioms first_view
#print axioms second_view
#print axioms paid_views
#print axioms atom_kl
#print axioms subprobability
#print axioms bound_return
#print axioms normalize_action
#print axioms action_difference
#print axioms entropy_difference
#print axioms conditioned_chain
#print axioms switch_chain
#print axioms two_rows
#print axioms bridge_density
#print axioms bridge_cost
#print axioms bridge_identity
#print axioms bridge_bound
#print axioms insertion
#print axioms change_score
#print axioms score_four
#print axioms tilt_normal
#print axioms tilt_exponent
#print axioms gap_sum
#print axioms side_split
#print axioms side_bound
#print axioms physical_pair
#print axioms score_six
#print axioms reflection_variance
#print axioms reflection_square
#print axioms tilted_hit
#print axioms retained_mass
#print axioms projection_price
#print axioms half_threshold
#print axioms weighted_bands
#print axioms entropy_refill
#print axioms new_score
#print axioms new_score_bound
#print axioms swapped_score
#print axioms overlap_budget
#print axioms trace_budget
#print axioms identity_mixture
#print axioms channel_product
#print axioms channel_defect
#print axioms incidence_hit
#print axioms gram_within
#print axioms gram_between
#print axioms agreement
#print axioms three_dual
#print axioms three_bipartitions
#print axioms whole_refill
#print axioms partial_refill
#print axioms three_rows_total
#print axioms three_rows_dual
#print axioms transport_total
#print axioms transport_dual
#print axioms projection_total
#print axioms projection_dual
#print axioms combine_three
#print axioms three_scores
#print axioms quarter_reflect
#print axioms nine_denominator
#print axioms reflected_blocks
#print axioms diagonal_change
#print axioms chain_return
#print axioms step_return
#print axioms sum_ends
#print axioms path_density
#print axioms half_count
#print axioms path_retention
#print axioms two_halves
#print axioms score_positive_part
#print axioms endpoint_charge
#print axioms many_refills
#print axioms time_dual_split
#print axioms path_dual_budget
#print axioms many_arms
#print axioms path_scores
#print axioms fixed_fraction
#print axioms log_oscillation
#print axioms crossing_mass
#print axioms high_cells
#print axioms without_replacement
#print axioms posterior_error
#print axioms near_labels
#print axioms row_projection
#print axioms label_spectrum
#print axioms sharp_side

end Grip242
