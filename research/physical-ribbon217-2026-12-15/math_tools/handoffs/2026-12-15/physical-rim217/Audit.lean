import Mathlib.Analysis.MeanInequalities
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Group
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- NR217. Scalar algebra, finite arrays and group words.
   Geometry, analytic continuation and limits are proved or qualified in the paper. -/
noncomputable section
namespace Rim217
open Real Finset

section Props
def score (ab c a b : ℝ) : ℝ := ab+c-a-b

theorem tiltCancellation (xyf f xf yf a b c d z : ℝ) :
    score (xyf+a-z) (f+b-z) (xf+c-z) (yf+d-z) - score xyf f xf yf =
      a+b-c-d := by unfold score; ring

theorem fourTilt (l h a b c d : ℝ) (hl : l ≤ a) (hl' : l ≤ b)
    (hlc : l ≤ c) (hld : l ≤ d) (ha : a ≤ h) (hb : b ≤ h)
    (hc : c ≤ h) (hd : d ≤ h) : |a+b-c-d| ≤ 2*(h-l) := by
  rw [abs_le]
  constructor <;> linarith

theorem absoluteLogRatio (a b l h : ℝ) (hl : 0 < l) (h1 : l ≤ a)
    (h2 : a ≤ h) (h3 : l ≤ b) (h4 : b ≤ h) :
    |log (a/b)| ≤ log (h/l) := by
  have ha := lt_of_lt_of_le hl h1
  have hb := lt_of_lt_of_le hl h3
  have hh := lt_of_lt_of_le ha h2
  rw [Real.log_div ha.ne' hb.ne', Real.log_div hh.ne' hl.ne', abs_le]
  have t₁ := Real.log_le_log hl h1
  have t₂ := Real.log_le_log ha h2
  have t₃ := Real.log_le_log hl h3
  have t₄ := Real.log_le_log hb h4
  constructor <;> linarith

theorem tiltByConditional (a b x y : ℝ) (hx : x ≠ 0) (hy : y ≠ 0)
    (h : a*x=b*y) : a = b * (y/x) ∧ b = a * (x/y) := by
  constructor <;> field_simp <;> linarith

theorem twoFiberBounds (a b c d : ℝ) (hl : 0 ≤ a) (hc : 0 ≤ c)
    (h₁ : a ≤ b) (h₂ : c ≤ d) : a*c ≤ b*d :=
  mul_le_mul h₁ h₂ hc (hl.trans h₁)

theorem fiberProduct {ι : Type*} (s : Finset ι) (p : ι → ℝ) (l h : ℝ)
    (hl : 0 ≤ l) (hlo : ∀ i ∈ s, l ≤ p i) (hup : ∀ i ∈ s, p i ≤ h) :
    l^s.card ≤ ∏ i ∈ s, p i ∧ ∏ i ∈ s, p i ≤ h^s.card := by
  constructor
  · simpa using Finset.prod_le_prod (s := s) (f := fun _ => l) (fun _ _ => hl) hlo
  · simpa using Finset.prod_le_prod (s := s) (g := fun _ => h)
      (fun i hi => hl.trans (hlo i hi)) hup

theorem tiltDamping (k r m : ℝ) (hk : 0 ≤ k) (hm : 0 < m)
    (h : m*r ≤ 2*k*(1-r)) : r ≤ 2*k/(m+2*k) := by
  rw [le_div_iff₀ (by positivity)]
  nlinarith

theorem powerDecay (b : ℝ) (hb : 0 ≤ b) :
    4*b/(1+4*b) ≤ exp (-(1/(1+4*b))) := by
  apply le_trans _ (Real.add_one_le_exp _)
  have he : 4*b/(1+4*b) = -(1/(1+4*b))+1 := by field_simp; ring
  exact he.le

theorem cubicBound (x : ℝ) (hx : 0 ≤ x) (hm : x ≤ 1/2) :
    (1+x)/(1-x)^3 - 1 ≤ 32*x := by
  have hh : 0 < 1-x := by linarith
  rw [sub_le_iff_le_add, div_le_iff₀ (by positivity)]
  have hp : (1/2 : ℝ)^3 ≤ (1-x)^3 :=
    pow_le_pow_left₀ (by norm_num) (by linarith) _
  have he : 0 ≤ x^2*(3-x) := mul_nonneg (sq_nonneg _) (by linarith)
  nlinarith only [he, mul_le_mul_of_nonneg_left hp hx]

theorem pinsCount (c : ℝ) (a b d e : ℕ) :
    c^a*c^b*(c^d*c^e) = c^(a+b+d+e) := by simp only [pow_add]; ring

theorem normalizedPrice (j c l z : ℝ) (hl : 0 < l) (hz : 0 < z) :
    c*j/(l*z) = (c/l)*(j/z) := by field_simp

theorem changeEvent {ι : Type*} (s : Finset ι) (p q : ι → ℝ) (r : ℝ)
    (h : ∀ i ∈ s, p i ≤ r*q i) : ∑ i ∈ s, p i ≤ r*∑ i ∈ s, q i := by
  rw [Finset.mul_sum]
  exact sum_le_sum h

theorem pinBothEnds (xy yx x y o tx txty xyTX txY : ℝ)
    (hu : yx = xy) :
    score xy o x y =
      score yx txty xyTX txY + score txY o tx y + score xyTX tx x txty := by
  unfold score
  linarith

theorem sharpEnds (w w' a b d : ℝ) (he : w=w'+a+b)
    (ha : |a| ≤ d) (hb : |b| ≤ d) : |w-w'| ≤ 2*d := by
  rw [abs_le] at *
  constructor <;> linarith

end Props

section Transfer
theorem restrictedNorm (u v c : ℝ) (hc : 0 ≤ c) (hu : u^2 ≤ c*v)
    (hv : v ≤ 1) : u^2 ≤ c := by
  exact hu.trans (mul_le_of_le_one_right hc hv)

theorem splitNorm (n l r c d : ℝ) (hn : n^2 ≤ l^2*r^2)
    (hl : l^2 ≤ c) (hr : r^2 ≤ d) : n^2 ≤ c*d :=
  hn.trans (mul_le_mul hl hr (sq_nonneg _) ((sq_nonneg _).trans hl))

theorem oneBlockMass (u n x y c d g h : ℝ) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (hh : 0 ≤ h) (hn : n^2 ≤ c*d) (hx : x^2 ≤ c*h)
    (hy : y^2 ≤ d*g) (hu : u^2 ≤ n^2*x^2*y^2) :
    u^2 ≤ (c*d)^2*(g*h) := by
  have m := mul_le_mul hn hx (sq_nonneg _) (mul_nonneg hc hd)
  calc
    _ ≤ (c*d)*(c*h)*(d*g) := hu.trans (mul_le_mul m hy (sq_nonneg _) (by positivity))
    _ = _ := by ring

theorem pairedBlocks (l r a b g h : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hg : 0 ≤ g) (hh : 0 ≤ h) (hl : l^2 ≤ a^2*(g*h)) (hr : r^2 ≤ b^2*(g*h)) :
    l*r ≤ a*b*(g*h) := by
  have hsq : (l*r)^2 ≤ (a*b*(g*h))^2 := by
    rw [mul_pow]
    refine (mul_le_mul hl hr (sq_nonneg _) (by positivity)).trans_eq ?_
    ring
  nlinarith only [hsq, show 0 ≤ a*b*(g*h) by positivity]

theorem sandwich {ι : Type*} (s : Finset ι) (w u v : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i)
    (h : ∀ i ∈ s, |u i| ≤ v i) :
    |∑ i ∈ s, w i*u i| ≤ ∑ i ∈ s, w i*v i := by
  refine (abs_sum_le_sum_abs _ _).trans (sum_le_sum ?_)
  intro i hi
  rw [abs_mul, abs_of_nonneg (hw i hi)]
  exact mul_le_mul_of_nonneg_left (h i hi) (hw i hi)

theorem weightedCS {ι : Type*} (s : Finset ι) (p x y a : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hx : ∀ i ∈ s, 0 ≤ x i) (hy : ∀ i ∈ s, 0 ≤ y i)
    (ha : ∀ i ∈ s, (a i)^2 ≤ x i*y i) :
    (∑ i ∈ s, p i*a i)^2 ≤ (∑ i ∈ s, p i*x i)*(∑ i ∈ s, p i*y i) := by
  refine sum_sq_le_sum_mul_sum_of_sq_le_mul s
    (fun i hi => mul_nonneg (hp i hi) (hx i hi))
    (fun i hi => mul_nonneg (hp i hi) (hy i hi)) ?_
  intro i hi
  rw [mul_pow, mul_mul_mul_comm, ← sq]
  exact mul_le_mul_of_nonneg_left (ha i hi) (sq_nonneg _)

theorem dominantCell (p x y a b j : ℝ) (hp : 0 ≤ p) (hx : 0 < x)
    (hy : 0 < y) (h : p ≤ j*a*b) :
    (sqrt (p/(x*y)))^2 ≤ (a/x)*(j*b/y) := by
  rw [sq_sqrt (by positivity)]
  field_simp
  nlinarith

theorem compareMoment {ι : Type*} (s : Finset ι) (p x y a : ι → ℝ) (j : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hx : ∀ i ∈ s, 0 ≤ x i) (hy : ∀ i ∈ s, 0 ≤ y i)
    (ha : ∀ i ∈ s, (a i)^2 ≤ x i*y i) (hx' : ∑ i ∈ s, p i*x i = 1)
    (hy' : ∑ i ∈ s, p i*y i ≤ j) :
    (∑ i ∈ s, p i*a i)^2 ≤ j := by
  have h := weightedCS s p x y a hp hx hy ha
  rw [hx', one_mul] at h
  exact h.trans hy'

theorem conditionalMass {ι : Type*} (s : Finset ι) (p q k : ι → ℝ) (j : ℝ)
    (h : ∀ i ∈ s, p i*k i = j*q i) (hq : ∑ i ∈ s, q i = 1) :
    ∑ i ∈ s, p i*k i = j := by
  rw [Finset.sum_congr rfl h, ← Finset.mul_sum, hq, mul_one]

theorem wallMarkov (lr l r ad a d f lrf lf rf adf af df z : ℝ)
    (h : lrf-lr=adf-ad) :
    score lrf f lf rf =
       score adf f af df + score lr z l r - score ad z a d
          - score lf a l af - score rf d r df := by
  unfold score
  linarith

theorem contractBoth (lrf f lf rf xf yf xrf xyf : ℝ) :
    score lrf f lf rf = score xyf f xf yf + score lrf xf lf xrf +
      score xrf yf xyf rf := by unfold score; ring

theorem exposeRemainders (all common l r dl both xdlr ydlr : ℝ) :
    score all common l r =
      score all both xdlr ydlr + score ydlr common dl r + score xdlr dl l both := by
  unfold score
  ring

theorem sevenCharges (wo wi total l m c a b d e f g h : ℝ)
    (h1 : total=wi+l-a-b-d) (h2 : total=m+e+f)
    (h3 : m=wo+g+h) : wo-wi-c=l-c-a-b-d-e-f-g-h := by
  linarith

theorem budgetNine (w v a c d e f g h j : ℝ)
    (he : w=a-c-d-e-f-g-h-j) : w-v =
    (a-v)/2+(a-v)/2+(-c)+(-d)+(-e)+(-f)+(-g)+(-h)+(-j) := by
  rw [he]
  ring

theorem tangentExp (x y : ℝ) : exp y*(x-y+1) ≤ exp x := by
  refine (mul_le_mul_of_nonneg_left (Real.add_one_le_exp (x-y)) (exp_pos y).le).trans_eq ?_
  rw [← Real.exp_add, add_sub_cancel]

theorem expMeanNine {ι : Type*} (s : Finset ι) (x : ι → ℝ) (m : ℝ)
    (hn : s.card = 9) (h : ∑ i ∈ s, x i = 9*m) :
    9*exp m ≤ ∑ i ∈ s, exp (x i) := by
  have hh := sum_le_sum (s := s) (fun i _ => tangentExp (x i) m)
  rw [← mul_sum, sum_add_distrib, sum_sub_distrib, h, sum_const, sum_const,
    hn, nsmul_eq_mul, nsmul_eq_mul] at hh
  norm_num at hh
  linarith only [hh]

theorem expIntegralNine {ι Ω : Type*} (s : Finset ι) (t : Finset Ω)
    (x : Ω → ι → ℝ) (p m : Ω → ℝ) (hn : s.card = 9)
    (hp : ∀ a ∈ t, 0 ≤ p a)
    (hs : ∀ a ∈ t, ∑ i ∈ s, x a i = 9*m a)
    (hu : ∀ i ∈ s, ∑ a ∈ t, p a*exp (x a i) ≤ 1) :
    ∑ a ∈ t, p a*exp (m a) ≤ 1 := by
  have h : 9*(∑ a ∈ t, p a*exp (m a)) ≤ ∑ i ∈ s, (1 : ℝ) := by
    calc
      _ = ∑ a ∈ t, p a*(9*exp (m a)) := by
        rw [mul_sum]
        exact sum_congr rfl fun a _ => by ring
      _ ≤ ∑ a ∈ t, p a*∑ i ∈ s, exp (x a i) := sum_le_sum fun a ha =>
        mul_le_mul_of_nonneg_left (expMeanNine s (x a) (m a) hn (hs a ha)) (hp a ha)
      _ = ∑ i ∈ s, ∑ a ∈ t, p a*exp (x a i) := by
        simp only [mul_sum]
        rw [sum_comm]
      _ ≤ _ := sum_le_sum hu
  simp [hn] at h
  linarith

theorem thresholdCell (p x v : ℝ) (hp : 0 ≤ p) (hx : v ≤ x) :
    p ≤ exp (-v)*(p*exp x) := by
  calc
    _ = exp (-v)*(p*exp v) := by rw [Real.exp_neg]; field_simp
    _ ≤ _ := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left
      (Real.exp_le_exp.mpr hx) hp) (exp_pos _).le

theorem finiteTail {ι : Type*} (s : Finset ι) (p x : ι → ℝ) (v : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hv : ∀ i ∈ s, v ≤ x i)
    (h : ∑ i ∈ s, p i*exp (x i) ≤ 1) : ∑ i ∈ s, p i ≤ exp (-v) := by
  calc
    _ ≤ ∑ i ∈ s, exp (-v)*(p i*exp (x i)) :=
      sum_le_sum fun i hi => thresholdCell _ _ v (hp i hi) (hv i hi)
    _ ≤ _ := by
      rw [← mul_sum]
      exact mul_le_of_le_one_right (exp_pos _).le h

theorem nestedThreshold (o a b i j d e v : ℝ)
    (ha : o ≤ a+2*e+2*d) (hb : b ≤ i+2*e)
    (h : a ≤ b+j+e+9*v) :
    o ≤ i+j+(5*e+2*d)+9*v := by linarith

theorem reverseThreshold (o a b i j d e v : ℝ)
    (ha : o ≤ a+2*e) (hb : b ≤ i+2*e+2*d)
    (h : a ≤ b+j+e+9*v) :
    o ≤ i+j+(5*e+2*d)+9*v := by linarith

theorem eventPrice (a b p q r t w : ℝ) (ha : a ≤ r*(b+w))
    (hb : b ≤ t*p) (hr : 0 ≤ r) (ht : 1 ≤ t) (hw : 0 ≤ w)
    (hq : q=r*t) : a ≤ q*(p+w) := by
  rw [hq, mul_assoc]
  apply ha.trans
  apply mul_le_mul_of_nonneg_left _ hr
  rw [mul_add]
  exact add_le_add hb (le_mul_of_one_le_left hw ht)

theorem priceProduct (e d : ℝ) : exp (e+d)*exp e = exp (2*e+d) := by
  rw [← Real.exp_add]
  congr 1
  ring

end Transfer
section Gauge
variable {G : Type*} [Group G]

def act (g u h : G) : G := g*u*h⁻¹

theorem actInverse (g h u : G) : act g⁻¹ (act g u h) h⁻¹ = u := by
  unfold act
  group

theorem actMerge (g h u v x : G) :
    act g (act u x v) h = act (g*u) x (h*v) := by unfold act; group

theorem actBackward (g h u : G) : (act g u h)⁻¹ = act h u⁻¹ g := by
  unfold act
  group

theorem alignPath (g h k u v : G) :
    act g u h * act h v k = act g (u*v) k := by unfold act; group

theorem axialPin (g p : G) : act g p (g*p) = 1 := by unfold act; group

theorem plaquetteGauge (x y z t a b c d : G) :
    act x a y * act y b z * act z c t * act t d x = act x (a*b*c*d) x := by
  unfold act
  group

theorem faceAnchored (g h a v b : G) :
    act (a*g) v (b*h) = act a (act g v h) b := by rw [actMerge]

theorem rowFiber (e a b c g h i j : G) :
    act g e h * act h a i * act i b j * act j c g =
       g*(e*a*b*c)*g⁻¹ := by unfold act; group

theorem axialStaple (a b c d e : G) :
    (a*b*c⁻¹)*(d*b*e⁻¹)⁻¹ = a*b*c⁻¹*e*b⁻¹*d⁻¹ := by group

theorem edgeCentral (r s : G) (h : ∀ u : G, act r u s = u) :
    r=s ∧ ∀ u : G, r*u=u*r := by
  have h' : ∀ u : G, r*u=u*s := by
    intro u
    exact (mul_inv_eq_iff_eq_mul).mp (h u)
  have hr : r=s := by simpa using h' 1
  exact ⟨hr, hr.symm ▸ h'⟩

theorem commonActs (z : G) (hz : ∀ g : G, z*g=g*z)
    (a b u : G) : act (z*a) u (z*b) = act a u b := by
  rw [← actMerge]
  unfold act
  rw [hz]
  group

theorem temporalClosure (z : G) (hz : ∀ g : G, z*g=g*z)
    (a b c : G) : a*(z*b)*c = z*(a*b*c) := by rw [← mul_assoc a z, ← hz a]; group

theorem doubleFlip (z : G) (hz : z*z=1) (a b : G) :
    (a*z)*(z*b)=a*b := by
  rw [← mul_assoc, mul_assoc a, hz, mul_one]

theorem centerChanged (z a : G) (hn : z ≠ 1) : z*a ≠ a := by
  intro h
  apply hn
  exact mul_right_cancel (h.trans (one_mul a).symm)

theorem closurePreserved (z g p : G) (hz : z*g = g*z) (hx : z*z=1) :
    (z*g)*(z*p)=g*p := by rw [hz, doubleFlip _ hx]

theorem uniqueFrame (g a h b : G) (h₁ : act g a h = 1) (h₂ : h = g*b) :
    a=b := by
  have hl : g*a=1*h := (mul_inv_eq_iff_eq_mul).mp h₁
  rw [one_mul,h₂] at hl
  exact mul_left_cancel hl

theorem gaugePermutation {ι : Type*} [Fintype ι] (e : ι ≃ ι)
    (p f : ι → ℝ) (h : ∀ i, p (e i)=p i) :
    ∑ i, p i*f (e i) = ∑ i, p i*f i := by
  calc
    _ = ∑ i, p (e i)*f (e i) := sum_congr rfl fun i _ => by rw [h i]
    _ = _ := e.sum_comp fun i => p i*f i

theorem fiberIntegrate {ι κ : Type*} [Fintype κ] (s : Finset ι)
    (e : ι → κ ≃ κ) (w : ι → ℝ) (p : κ → ℝ) :
    (∑ i ∈ s, ∑ j, w i*p (e i j)) = (∑ i ∈ s, w i)*(∑ j, p j) := by
  rw [sum_mul]
  exact sum_congr rfl fun i _ => by rw [← mul_sum, Equiv.sum_comp]

theorem twistedShift (b y s : Bool) :
    ((b ^^ s) ^^ (y ^^ s))=(b ^^ y) := by cases b <;> cases y <;> cases s <;> rfl

theorem twoStepBits (b p q : Bool) :
    (b ^^ (!p) ^^ (!q)) = (b ^^ p ^^ q) := by cases b <;> cases p <;> cases q <;> rfl

theorem middleBit (a x y : Bool) :
    ((a ^^ (!x)) ^^ y) = !(a ^^ x ^^ y) := by cases a <;> cases x <;> cases y <;> rfl

theorem rowDimensions (n m : ℕ) (hn : 2 ≤ n) :
    (3*n-2)*m = (n-1)*m+(2*n-1)*m ∧
    (2*n-1)*m = 2*m+(2*n-3)*m := by
  rw [← add_mul, ← add_mul]
  constructor <;> congr 1 <;> omega

end Gauge

section Spectrum
theorem splitLinearSource (x y z s : ℝ) :
    s*(x*y+z*x) = s*x*(y+z) := by ring

theorem linearChange (x y a b s : ℝ) :
    (s*x*(a+b) - s*y*(a+b)) = s*(x-y)*(a+b) := by ring

theorem hiddenOnly (a b x h y t : ℝ) :
    exp (a+b+x+h+y+t) = exp a*exp b*exp x*exp h*exp y*exp t := by
  simp only [Real.exp_add]

theorem gramFinite {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (v : ι → ℝ) (a : ι → κ → ℝ) :
    ∑ i ∈ s, ∑ j ∈ s, v i*v j*∑ k ∈ t, a i k*a j k =
          ∑ k ∈ t, (∑ i ∈ s, v i*a i k)^2 := by
  simp only [mul_sum]
  rw [show (∑ i ∈ s, ∑ j ∈ s, ∑ k ∈ t, v i*v j*(a i k*a j k)) =
        ∑ i ∈ s, ∑ k ∈ t, ∑ j ∈ s, v i*v j*(a i k*a j k) by
        exact sum_congr rfl fun _ _ => sum_comm]
  rw [sum_comm]
  refine sum_congr rfl fun k _ => ?_
  rw [sq, sum_mul]
  refine sum_congr rfl fun i _ => ?_
  rw [mul_sum]
  exact sum_congr rfl fun j _ => by ring

theorem gramNonnegative {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (v : ι → ℝ) (a : ι → κ → ℝ) :
    0 ≤ ∑ i ∈ s, ∑ j ∈ s, v i*v j*∑ k ∈ t, a i k*a j k := by
  rw [gramFinite]
  exact sum_nonneg (fun _ _ => sq_nonneg _)

theorem crossTerm (x y : ℝ) :
    ((x+y)/2)^2+((x-y)/2)^2=(x^2+y^2)/2 ∧
    ((x+y)/2)^2-((x-y)/2)^2=x*y := by
  constructor <;> ring

theorem sectors (a b : ℝ) : (a+b)/2+(a-b)/2=a ∧ (a+b)/2-(a-b)/2=b := by
  constructor <;> ring

theorem sectorPositive (a b : ℝ) (h : |b| ≤ a) : 0 ≤ (a+b)/2 ∧ 0 ≤ (a-b)/2 := by
  rw [abs_le] at h
  constructor <;> linarith

theorem blockOrthogonal (x y : ℝ) (h : x^2=y^2) :
    ((x+y)/2)*((x-y)/2)=0 := by nlinarith

theorem massPair (a b c : ℝ)
    (h1 : a ≤ b) (h2 : b ≤ c*a) : 0 ≤ b-a ∧ b-a ≤ (c-1)*a := by
  constructor <;> nlinarith

theorem twoTracePins (s d t c e : ℝ) (hd : d ≤ c*s) (he : 0 ≤ e)
    (ht : t-d ≤ e*d) : t ≤ (1+e)*c*s := by
  nlinarith only [hd,ht,mul_le_mul_of_nonneg_left hd he]

theorem lowerDeviation (c l : ℝ) (h : 2 ≤ c+l) : 1-l ≤ c-1 := by linarith

theorem evenPower (x : ℝ) (hx : 0 ≤ x) (hy : x ≤ 1) (j : ℕ) :
    2 ≤ (1+x)^j+(1-x)^j ∧ (1-x)^j ≤ (1+x)^j := by
  induction j with
  | zero => norm_num
  | succ j ih =>
    constructor
    · rw [pow_succ,pow_succ]
      nlinarith only [ih.1,mul_le_mul_of_nonneg_left ih.2 hx]
    · exact pow_le_pow_left₀ (by linarith) (by linarith) _

theorem pointwiseDeviation (c l x y : ℝ) (hn : 0 ≤ x) (h : 2 ≤ c+l)
    (hl : l*x ≤ y) (hu : y ≤ c*x) : |y-x| ≤ (c-1)*x := by
  rw [abs_le]
  constructor <;> nlinarith [mul_le_mul_of_nonneg_right h hn]

theorem signedTrace {ι : Type*} (s : Finset ι) (p q w : ι → ℝ) (d : ℝ)
    (hd : 0 ≤ d) (hw : ∑ i ∈ s, |w i| ≤ 1)
    (h : ∀ i ∈ s, |p i-q i| ≤ d) :
    |(∑ i ∈ s, w i*p i)-(∑ i ∈ s, w i*q i)| ≤ d := by
  rw [← sum_sub_distrib]
  calc
    _ ≤ ∑ i ∈ s, |w i*p i-w i*q i| := abs_sum_le_sum_abs _ _
    _ ≤ ∑ i ∈ s, |w i| *d := sum_le_sum fun i hi => by
      rw [← mul_sub,abs_mul]
      exact mul_le_mul_of_nonneg_left (h i hi) (abs_nonneg _)
    _ ≤ _ := by rw [← sum_mul]; exact mul_le_of_le_one_left hd hw

theorem signedWord {ι : Type*} (s : Finset ι) (f : ι → ℝ)
    (hf : ∀ i ∈ s, |f i| ≤ 1) : |∏ i ∈ s, f i| ≤ 1 := by
  rw [abs_prod]
  exact prod_le_one (fun _ _ => abs_nonneg _) hf

theorem projectedError (a b c e : ℝ) (h : |a-b| ≤ e)
    (g : |c-a| ≤ e*(1+e)) : |c-b| ≤ 2*e+e^2 := by
  have k := abs_sub_le c a b
  nlinarith only [k,g,h]

theorem compressionLevel (m t d : ℝ) (h₀ : m ≤ 1+d)
    (h₁ : t ≤ m*d) (hd : 0 ≤ d) : t ≤ d*(1+d) := by
  nlinarith only [h₁,mul_le_mul_of_nonneg_right h₀ hd]

theorem multiplicityPrice {ι : Type*} (s : Finset ι) (a b : ι → ℝ) (c : ℝ)
    (h : ∀ i ∈ s, |a i-b i| ≤ c) :
    |(∑ i ∈ s, a i)-(∑ i ∈ s, b i)| ≤ s.card*c := by
  rw [← sum_sub_distrib]
  refine (abs_sum_le_sum_abs _ _).trans ?_
  simpa using sum_le_sum h

theorem positiveTraceTriangle (m d t : ℝ)
    (h : 0 ≤ t) (hd : 0 ≤ d) (ht : t ≤ m*d) (hm : 1 ≤ m) :
    |t-d| ≤ m*d := by
  rw [abs_le]
  constructor <;> nlinarith

end Spectrum

section Rigidity
def cross (a b c d : ℝ) : ℝ := a+d-b-c

theorem rowColumnFactors (a b c d x y r s : ℝ) :
    cross (a+x+r) (b+x+s) (c+y+r) (d+y+s) = cross a b c d := by
  unfold cross
  ring

theorem fixedReturn (a b c d r s t u x y z w : ℝ) :
    cross (a+x) (b+y) (c+z) (d+w)-cross (r+x) (s+y) (t+z) (u+w) =
      cross a b c d-cross r s t u := by unfold cross; ring

theorem extractFactor {ι κ : Type*} (a b : ι → κ → ℝ) (i₀ : ι) (j₀ : κ)
    (h : ∀ i j, cross (a i j) (a i j₀) (a i₀ j) (a i₀ j₀) =
                cross (b i j) (b i j₀) (b i₀ j) (b i₀ j₀)) :
    ∃ l : ι → ℝ, ∃ r : κ → ℝ, ∀ i j, a i j = b i j+l i+r j := by
  refine ⟨fun i => a i j₀-b i j₀, fun j => a i₀ j-b i₀ j-(a i₀ j₀-b i₀ j₀), ?_⟩
  intro i j
  have ht := h i j
  unfold cross at ht
  linarith

theorem normFactors (a b l r : ℝ) (h : a=b+l+r) :
    exp a = exp b*exp l*exp r := by rw [h, exp_add, exp_add]

theorem nonzeroTransport {E : Type*} [Zero E] (k : E → E)
    (h : Function.Injective k) (hz : k 0=0) (v : E) (hv : v ≠ 0) : k v ≠ 0 := by
  intro he
  exact hv (h (he.trans hz.symm))

theorem rightDenseFinite {E : Type*} (a b k : E → E)
    (hk : Function.Surjective k) (he : ∀ x, a (k x)=b (k x)) : a=b := by
  funext x
  obtain ⟨y, rfl⟩ := hk x
  exact he y

theorem cancelLeft {E : Type*} (a b k : E → E)
    (hk : Function.Injective k) (h : ∀ x, k (a x)=k (b x)) : a=b :=
  funext fun i => hk (h i)

theorem peelTwoSides {E : Type*} (a b k : E → E) (hk : Function.Bijective k)
    (he : ∀ x, k (a (k x))=k (b (k x))) : a=b :=
  rightDenseFinite a b k hk.2 (fun i => hk.1 (he i))

theorem finalMultiplier {ι : Type*} (m w : ι → ℝ) (r : ι → ι)
    (hm : ∀ i, m i ≠ 0) (h : ∀ f : ι → ℝ, ∀ i, m i*f i = w i*f (r i)) :
    m=w ∧ ∀ f : ι → ℝ, ∀ i, f i=f (r i) := by
  have e : m=w := funext fun i => by simpa using h (fun _ => 1) i
  refine ⟨e, fun f i => ?_⟩
  have hh := h f i
  rw [← e] at hh
  exact mul_left_cancel₀ (hm i) hh

theorem unitarityConstant (v c : ℝ) (hv : v ≠ 0) (h : v=c*v) : c=1 := by
  exact mul_right_cancel₀ hv (h.symm.trans (one_mul v).symm)

theorem noConstantColumnZero {ι : Type*} (s : Finset ι)
    (f : ι → ℝ) (h : 0 < ∑ i ∈ s, f i) :
    ∃ i ∈ s, f i ≠ 0 := by
  by_contra! h0
  exact h.ne' (Finset.sum_eq_zero h0)

theorem growthViaMean (m plus b lower : ℝ)
    (h : plus ≤ b) (l : lower ≤ m) : 2*plus-m ≤ 2*b-lower := by linarith

theorem logPositivePart (x : ℝ) : |x| = 2*max x 0-x := by
  rcases le_total 0 x with h|h
  · rw [max_eq_left h,abs_of_nonneg h]
    ring
  · rw [max_eq_right h,abs_of_nonpos h]
    ring

theorem excludeFrequency (a b c d : ℝ) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (h : ∀ t : ℝ, 1 ≤ t → |a*t+b| ≤ c+d) : a=0 := by
  by_contra hn
  let u := (c+d+|b|+1)/|a|
  have hp : 0 < |a| := abs_pos.mpr hn
  have hu : 0 ≤ u := by unfold u; positivity
  have h0 := h (1+u) (by linarith)
  have h1 : |a*(1+u)| ≤ c+d+|b| := by
    calc
      _ = |a*(1+u)+b-b| := by rw [add_sub_cancel_right]
      _ ≤ |a*(1+u)+b|+|b| := abs_sub _ _
      _ ≤ _ := add_le_add_left h0 _
  have he : |a| *u = c+d+|b|+1 := by unfold u; field_simp
  rw [abs_mul, abs_of_nonneg (by linarith : 0 ≤ 1+u)] at h1
  linarith

theorem eliminateFirstMode (a b c : ℝ)
    (h : ∀ x y : ℝ, x^2+y^2=1 → c+a*x+b*y=c-a*x-b*y) :
    a=0 ∧ b=0 := by
  have hl := h 1 0 (by norm_num)
  have hr := h 0 1 (by norm_num)
  constructor <;> linarith

theorem directionPair (a b : ℝ) (h : a+b=0) (hr : a-b=0) : b=0 := by
  linarith

theorem distinguishSource (a b c k : ℝ) (hk : 0 < k)
    (h₁ : k*(a-b) = c) (h₂ : -k*(a-b)=c) : a=b := by
  have hg : k*(a-b)=0 := by linarith
  exact sub_eq_zero.mp ((mul_eq_zero.mp hg).resolve_left hk.ne')

theorem targetRecover (a b v w : ℝ) (h : v=a-b) (g : w=b-a)
    (k : v=w) : a=b := by linarith

theorem independentFields (x y : ℝ) (n : ℕ) :
    ((n:ℝ)*x+(n:ℝ)*y) = n*(x+y) := by ring

theorem modeBound (x : ℝ) (hx : |x| < 1) : 0 < 1-x^2 := by
  rw [abs_lt] at hx
  nlinarith [mul_pos (sub_pos.mpr hx.2) (show 0 < 1+x by linarith)]

end Rigidity

section Menus

theorem commonPart (p q c : ℝ) (hq : 0 ≤ q)
    (hc : 1 ≤ c) (h : p ≤ c*q) :
    p - min p q ≤ (c-1)*q := by
  rcases le_total p q with hl|hl
  · rw [min_eq_left hl]
    nlinarith
  · rw [min_eq_right hl]
    nlinarith

theorem sharedSeam (a b c p q r t : ℝ)
    (h : t ≤ a+b+c+p) (ha : a ≤ q-1) (hb : b ≤ q-1) (hc : c ≤ r-1) :
    t ≤ 2*(q-1)+(r-1)+p := by linarith

theorem jointEnvelope {ι : Type*} (s : Finset ι) (f v : ι → ℝ)
    (bound : ∀ i ∈ s, f i ≤ exp (-v i)) :
    ∑ i ∈ s, f i ≤ ∑ i ∈ s, exp (-v i) := sum_le_sum bound

theorem sharedStep (wo wi a b k e x v : ℝ) (ha : wo ≤ a+2*e+2*x)
    (hb : b ≤ wi+2*e) (hk : wo>wi+k+(5*e+2*x)+9*v) :
    (a-b-k-e)/9>v := by linarith

theorem frameSeam {G : Type*} [Group G] (g h x y : G) :
    act g x h * act h y g = g*(x*y)*g⁻¹ := by
  rw [alignPath]
  rfl

theorem projectedRate (z t u w c r : ℝ) (hz : 0 < z)
    (ht : 0 ≤ t) (hw : z ≤ w) (hr : 0 ≤ r) (hc : 0 ≤ c)
    (hu : u ≤ c*r) : t*u/w ≤ t*c*r/z := by
  have hp : 0 < w := hz.trans_le hw
  rw [div_le_div_iff₀ hp hz]
  calc
    _ ≤ t*(c*r)*z := mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hu ht) hz.le
    _ ≤ t*(c*r)*w := mul_le_mul_of_nonneg_left hw (by positivity)
    _ = _ := by ring

theorem columnFactor (q s : ℝ) (hs : 1 ≤ s) (hq : 0 ≤ q) :
    q ≤ s*q := le_mul_of_one_le_left hq hs

theorem traceEnvelope (a b c z h s t : ℝ)
    (ha : 0 < a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hz : a ≤ z) (hh : h ≤ c*t) (ht : 0 ≤ t) (hs : 0 ≤ s)
    (hw : s ≤ b) : s*h/z ≤ b*c*t/a := by
  have hp : 0 < z := ha.trans_le hz
  rw [div_le_div_iff₀ hp ha]
  calc
    _ ≤ b*(c*t)*a :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hh hs |>.trans
        (mul_le_mul_of_nonneg_right hw (by positivity))) ha.le
    _ ≤ b*(c*t)*z := mul_le_mul_of_nonneg_left hz (by positivity)
    _ = _ := by ring

end Menus

section Arm
theorem independentArms (a b c d : ℝ) : exp (a+b+c+d)=exp (a+c)*exp (b+d) := by
  rw [← Real.exp_add]
  congr 1
  ring

theorem pairCross (a b c d e f g h : ℝ) :
    cross (a+e) (b+f) (c+g) (d+h) = cross a b c d + cross e f g h := by
  unfold cross
  ring

theorem upperDiagonal (x a b : ℝ) (h : x^2 ≤ a*b) :
    x ≤ sqrt (a*b) := by
  simpa [Real.sqrt_sq_eq_abs] using
    (le_abs_self x).trans (by rw [← Real.sqrt_sq_eq_abs]; exact Real.sqrt_le_sqrt h)

theorem pairWeight (a b x y r s : ℝ)
    (ha : 0 < a) (hb : 0 < b) (hr : a ≤ r) (hs : b ≤ s)
    (hx : 0 < x) (hy : 0 ≤ y) :
    (a*b*sqrt (a/x)*sqrt (y/(r*s)))^2 ≤ (a/sqrt x*sqrt (b*y))^2 := by
  have h1 := ha.trans_le hr
  have h2 := hb.trans_le hs
  rw [mul_pow, mul_pow, sq_sqrt (by positivity), sq_sqrt (by positivity), mul_pow, mul_pow,
    sq_sqrt (by positivity), div_pow, sq_sqrt hx.le]
  have h3 : a*b ≤ r*s := mul_le_mul hr hs hb.le h1.le
  field_simp
  nlinarith [mul_le_mul_of_nonneg_right h3 hy]

theorem trueMarginal {ι : Type*} (s : Finset ι) (p : ι → ℝ) (m q : ℝ)
    (hm : ∑ i ∈ s, p i = m) (hp : 0 < m) :
    ∑ i ∈ s, p i*(q/m) = q := by
  rw [← sum_mul, hm]
  field_simp

theorem twoSampleEstimate {ι κ : Type*} (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (q : κ → ℝ) (x y w : κ → ι → ℝ) (m : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hq : ∀ j ∈ t, 0 ≤ q j)
    (hx : ∀ j ∈ t, ∀ i ∈ s, 0 ≤ x j i)
    (hy : ∀ j ∈ t, ∀ i ∈ s, 0 ≤ y j i)
    (hw : ∀ j ∈ t, ∀ i ∈ s, (w j i)^2 ≤ x j i*y j i)
    (hn : ∑ j ∈ t, q j = 1) (hm : 0 ≤ m)
    (hd : ∑ j ∈ t, (∑ i ∈ s, p i*x j i)*(∑ i ∈ s, p i*y j i) ≤ m^2) :
    ∑ j ∈ t, sqrt (q j)*(∑ i ∈ s, p i*w j i) ≤ m := by
  have hs : (∑ j ∈ t, sqrt (q j)*(∑ i ∈ s, p i*w j i))^2 ≤
      (∑ j ∈ t, q j)*(∑ j ∈ t, (∑ i ∈ s, p i*x j i)*(∑ i ∈ s, p i*y j i)) := by
    refine sum_sq_le_sum_mul_sum_of_sq_le_mul t hq ?_ ?_
    · exact fun j hj => mul_nonneg
        (sum_nonneg fun i hi => mul_nonneg (hp i hi) (hx j hj i hi))
        (sum_nonneg fun i hi => mul_nonneg (hp i hi) (hy j hj i hi))
    · intro j hj
      rw [mul_pow,sq_sqrt (hq j hj)]
      exact mul_le_mul_of_nonneg_left
        (weightedCS s p (x j) (y j) (w j) hp (hx j hj) (hy j hj) (hw j hj)) (hq j hj)
  rw [hn, one_mul] at hs
  nlinarith only [hs.trans hd,hm]

theorem armIntegral {ι : Type*} (s : Finset ι) (p m e : ι → ℝ) (b : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, e i ≤ m i)
    (hb : ∑ i ∈ s, p i*m i ≤ b) : ∑ i ∈ s, p i*e i ≤ b :=
  (sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi)).trans hb

theorem sharedCondition {ι : Type*} (s : Finset ι) (p h : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h1 : ∑ i ∈ s, p i = 1) :
    (∑ i ∈ s, p i*h i)^2 ≤ ∑ i ∈ s, p i*(h i)^2 := by
  have h0 := weightedCS s p (fun _ => 1) (fun i => (h i)^2) h hp
    (fun _ _ => zero_le_one) (fun _ _ => sq_nonneg _) (fun i _ => by simp)
  simpa only [mul_one, h1, one_mul] using h0

theorem twoLowCross (w a b d v : ℝ) (ha : a ≤ d) (hb : b ≤ d)
    (h : 2*d+2*v < w) : v < (w-a-b)/2 := by linarith

theorem halfPowerGate (p q w b v : ℝ)
    (hp : p^2 ≤ q) (hq : q ≤ w+b*exp (-v)) : p^2 ≤ w+b*exp (-v) := hp.trans hq

theorem oneArmMass (x p : ℝ) (hx : 0 ≤ 1-x) (h : (1-x)^2 ≤ 1-p) :
    1-sqrt (1-p) ≤ x := by
  have hp : 0 ≤ 1-p := (sq_nonneg _).trans h
  have hh := (Real.le_sqrt hx hp).mpr h
  linarith

theorem longLimit (x p : ℝ) (hp : p=1) (h : 1-sqrt (1-p) ≤ x) : 1 ≤ x := by
  simpa [hp] using h

end Arm

section RawArm
theorem crossedPlaquette (a b x y : ℝ) :
    a*x+b*y-a*y-b*x=(a-b)*(x-y) := by ring

theorem cancelSingleWall (a b x y r t u v : ℝ) :
    cross (a+x+r) (a+y+t) (b+x+u) (b+y+v) = cross r t u v := by
  unfold cross
  ring

theorem signedPart (l r : ℝ) :
    max (l-r) 0 - max (r-l) 0 = l-r := by
  rcases le_total l r with h|h
  · rw [max_eq_right (sub_nonpos.mpr h), max_eq_left (sub_nonneg.mpr h)]
    ring
  · rw [max_eq_left (sub_nonneg.mpr h), max_eq_right (sub_nonpos.mpr h)]
    ring

theorem twoLayers (a b c d e f g h : ℝ)
    (hu : a-b=e-f) (hv : c-d=g-h) :
    (a*c+b*d)-(a*d+b*c)=(e*g+f*h)-(e*h+f*g) := by
  calc
    _ = (a-b)*(c-d) := by ring
    _ = _ := by rw [hu,hv]; ring

theorem survival (l r a b : ℝ) (hl : 0 < l) (hb : 0 ≤ b)
    (h : l-r=a-b) : 1-a/l ≤ r/l := by
  rw [sub_le_iff_le_add, ← add_div, le_div_iff₀ hl]
  linarith

theorem stepExp (r : ℝ) :
    max (1-r) 0 ≤ exp (-r) := by
  apply max_le
  · linarith [Real.add_one_le_exp (-r)]
  · exact (Real.exp_pos _).le

theorem productExp {ι : Type*} (s : Finset ι) (r : ι → ℝ) :
    ∏ i ∈ s, max (1-r i) 0 ≤ exp (-(∑ i ∈ s, r i)) := by
  rw [← sum_neg_distrib, Real.exp_sum]
  exact prod_le_prod (fun i _ => le_max_right _ _) (fun i _ => stepExp (r i))

theorem localReweight (p q a b : ℝ) (hp : 0 < p) (hq : 0 < q) :
    (p/q)*(a/p)*(b/a) = b/q ∨ a=0 := by
  by_cases ha : a=0
  · exact Or.inr ha
  left
  field_simp

theorem trueConditionalMean {ι : Type*} [Fintype ι] (p q : ι → ℝ)
    (e : ι ≃ ι) (hp : ∀ i, 0 < p i) :
    (∑ i, (p i/(∑ j, p j))*(q (e i)/p i)) = (∑ i, q i)/(∑ j, p j) := by
  calc
    _ = ∑ i, q (e i)/(∑ j, p j) := by
      refine sum_congr rfl fun i _ => ?_
      rw [div_mul_div_comm, mul_comm (p i), mul_div_mul_right _ _ (hp i).ne']
    _ = _ := by rw [← sum_div, e.sum_comp]

theorem concaveAverage {ι : Type*} (s : Finset ι) (p r : ι → ℝ) (m : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hn : ∑ i ∈ s, p i=1)
    (hm : ∑ i ∈ s, p i*r i=m) :
    ∑ i ∈ s, p i*(1-exp (-r i)) ≤ 1-exp (-m) := by
  have h : exp (-m) ≤ ∑ i ∈ s, p i*exp (-r i) := by
    calc
      _ = exp (-m)*(-∑ i ∈ s, p i*r i+(m+1)*∑ i ∈ s, p i) := by rw [hm,hn]; ring
      _ = ∑ i ∈ s, p i*(exp (-m)*(-r i- -m+1)) := by
        rw [← sum_neg_distrib, mul_sum (a := m+1), ← sum_add_distrib, mul_sum]
        exact sum_congr rfl fun _ _ => by ring
      _ ≤ _ := sum_le_sum fun i hi =>
        mul_le_mul_of_nonneg_left (tangentExp (-r i) (-m)) (hp i hi)
  simp only [mul_sub, mul_one, sum_sub_distrib, hn]
  linarith

theorem tailCell (u x : ℝ) (h : u ≤ x) :
    1-exp (-u) ≤ 1-exp (-x) := by
  exact sub_le_sub_left (Real.exp_le_exp.mpr (neg_le_neg h)) _

theorem twoArmFailure (p q r a b c : ℝ) (hp : 0 ≤ p)
    (hc : 0 ≤ c) (hq : p ≤ q) (hr : p ≤ r)
    (ha : c*q ≤ a) (hb : c*r ≤ b) :
    (c*p)^2 ≤ a*b := by
  rw [sq]
  have hv := (mul_le_mul_of_nonneg_left hq hc).trans ha
  have hw := (mul_le_mul_of_nonneg_left hr hc).trans hb
  exact mul_le_mul hv hw (mul_nonneg hc hp) ((mul_nonneg hc hp).trans hv)

theorem pairGate (c p a b : ℝ) (hc : 0 < c)
    (h : (c*p)^2 ≤ exp (-a)*exp (-b)) : p ≤ exp (-(a+b)/2)/c := by
  have hk : (c*p)^2 ≤ (exp (-(a+b)/2))^2 := by
    rw [sq (exp _), ← exp_add]
    rw [← exp_add] at h
    convert h using 2
    ring
  rw [le_div_iff₀ hc]
  nlinarith only [hk, exp_pos (-(a+b)/2)]

theorem thresholdArm (x a b w : ℝ) (h : w ≤ x) :
    exp (-(a+b)/2) ≤ exp (-w/2)*exp ((x-a-b)/2) := by
  rw [← exp_add,exp_le_exp]
  linarith

theorem arithmeticMean {ι : Type*} (s : Finset ι) (x : ι → ℝ)
    (m : ℝ) (h : ∑ i ∈ s, x i = s.card*m) :
    s.card*exp (-m) ≤ ∑ i ∈ s, exp (-x i) := by
  calc
    _ = exp (-m)*(-∑ i ∈ s, x i+s.card*(m+1)) := by rw [h]; ring
    _ = ∑ i ∈ s, exp (-m)*(-x i- -m+1) := by
      rw [← mul_sum, sum_add_distrib, sum_sub_distrib, sum_neg_distrib, sum_const, sum_const]
      simp only [nsmul_eq_mul]
      ring
    _ ≤ _ := sum_le_sum fun i _ => tangentExp (-x i) (-m)

end RawArm
#print axioms tiltCancellation
#print axioms fourTilt
#print axioms absoluteLogRatio
#print axioms tiltByConditional
#print axioms twoFiberBounds
#print axioms fiberProduct
#print axioms tiltDamping
#print axioms powerDecay
#print axioms cubicBound
#print axioms pinsCount
#print axioms normalizedPrice
#print axioms changeEvent
#print axioms pinBothEnds
#print axioms sharpEnds
#print axioms restrictedNorm
#print axioms splitNorm
#print axioms oneBlockMass
#print axioms pairedBlocks
#print axioms sandwich
#print axioms weightedCS
#print axioms dominantCell
#print axioms compareMoment
#print axioms conditionalMass
#print axioms wallMarkov
#print axioms contractBoth
#print axioms exposeRemainders
#print axioms sevenCharges
#print axioms budgetNine
#print axioms tangentExp
#print axioms expMeanNine
#print axioms expIntegralNine
#print axioms thresholdCell
#print axioms finiteTail
#print axioms nestedThreshold
#print axioms reverseThreshold
#print axioms eventPrice
#print axioms priceProduct
#print axioms actInverse
#print axioms actMerge
#print axioms actBackward
#print axioms alignPath
#print axioms axialPin
#print axioms plaquetteGauge
#print axioms faceAnchored
#print axioms rowFiber
#print axioms axialStaple
#print axioms edgeCentral
#print axioms commonActs
#print axioms temporalClosure
#print axioms doubleFlip
#print axioms centerChanged
#print axioms closurePreserved
#print axioms uniqueFrame
#print axioms gaugePermutation
#print axioms fiberIntegrate
#print axioms twistedShift
#print axioms twoStepBits
#print axioms middleBit
#print axioms rowDimensions
#print axioms splitLinearSource
#print axioms linearChange
#print axioms hiddenOnly
#print axioms gramFinite
#print axioms gramNonnegative
#print axioms crossTerm
#print axioms sectors
#print axioms sectorPositive
#print axioms blockOrthogonal
#print axioms massPair
#print axioms twoTracePins
#print axioms lowerDeviation
#print axioms evenPower
#print axioms pointwiseDeviation
#print axioms signedTrace
#print axioms signedWord
#print axioms projectedError
#print axioms compressionLevel
#print axioms multiplicityPrice
#print axioms positiveTraceTriangle
#print axioms rowColumnFactors
#print axioms fixedReturn
#print axioms extractFactor
#print axioms normFactors
#print axioms nonzeroTransport
#print axioms rightDenseFinite
#print axioms cancelLeft
#print axioms peelTwoSides
#print axioms finalMultiplier
#print axioms unitarityConstant
#print axioms noConstantColumnZero
#print axioms growthViaMean
#print axioms logPositivePart
#print axioms excludeFrequency
#print axioms eliminateFirstMode
#print axioms directionPair
#print axioms distinguishSource
#print axioms targetRecover
#print axioms independentFields
#print axioms modeBound
#print axioms commonPart
#print axioms sharedSeam
#print axioms jointEnvelope
#print axioms sharedStep
#print axioms frameSeam
#print axioms projectedRate
#print axioms columnFactor
#print axioms traceEnvelope
#print axioms independentArms
#print axioms pairCross
#print axioms upperDiagonal
#print axioms pairWeight
#print axioms trueMarginal
#print axioms twoSampleEstimate
#print axioms armIntegral
#print axioms sharedCondition
#print axioms twoLowCross
#print axioms halfPowerGate
#print axioms oneArmMass
#print axioms longLimit
#print axioms crossedPlaquette
#print axioms cancelSingleWall
#print axioms signedPart
#print axioms twoLayers
#print axioms survival
#print axioms stepExp
#print axioms productExp
#print axioms localReweight
#print axioms trueConditionalMean
#print axioms concaveAverage
#print axioms tailCell
#print axioms twoArmFailure
#print axioms pairGate
#print axioms thresholdArm
#print axioms arithmeticMean

end Rim217
