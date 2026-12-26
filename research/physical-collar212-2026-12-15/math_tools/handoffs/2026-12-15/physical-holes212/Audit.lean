import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset

/-! EH. Finite probability, loss accounting, plaquette counting and block estimates. -/
noncomputable section
namespace Holes212
open Finset
variable {α γ δ : Type*}

theorem splitScore (p q r : ℝ) (hp : 0 < p) (hq : 0 < q) (hr : 0 < r) :
    Real.log (p/q) - Real.log (r/q) = Real.log (p/r) := by
  rw [Real.log_div hp.ne' hq.ne', Real.log_div hr.ne' hq.ne', Real.log_div hp.ne' hr.ne']
  ring

theorem dropPublic (z zo a ao v vo : ℝ) (h : z = a-v) (k : zo = ao-vo) :
    z-zo = (a-ao)-(v-vo) := by rw [h,k]; ring

theorem outsideCut (p q r s : ℝ) (e : p=q) : (p-r)-(q-s) = s-r := by
  rw [e]; ring

theorem returnGap (u v a b j : ℝ) (e : u=a-b) (ha : a ≤ j+2*v)
    (hb : -v ≤ b) : u ≤ j+3*v := by linarith

theorem paidWall (z zo x y u v : ℝ)
    (e : (z+x)-(zo+y) = u-v) : z-zo = u-v+y-x := by linarith

theorem capMeans (u v j k : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hu' : u ≤ j) (hv' : v ≤ k) : -k ≤ u-v ∧ u-v ≤ j := by
  constructor <;> linarith

theorem capThreshold (z zc u x w j v : ℝ) (e : z-zc=u-x-w)
    (hu : u ≤ j+3*v) (hx : -v ≤ x) (hw : -v ≤ w) :
    z ≤ zc+j+5*v := by linarith

theorem scoreChange (p q x y : ℝ) :
    (p-x)-(q-y) = (p-q)-(x-y) := by ring

/-- Conditional on the public report, the simulated observation is a Markov image. -/
theorem refillChange (s : Finset α) (t : Finset γ) (r : Finset δ)
    (p : α → γ → ℝ) (k : γ → δ → ℝ) (q : α → δ → ℝ)
    (px : α → ℝ) (py : γ → ℝ) (qy : δ → ℝ)
    (hp : ∀ x ∈ s, ∀ y ∈ t, 0 < p x y)
    (hx : ∀ x ∈ s, 0 < px x) (hz : ∀ z ∈ r, 0 < qy z)
    (hpush : ∀ z ∈ r, (∑ y ∈ t, py y*k y z) = qy z)
    (hnorm : (∑ x ∈ s, ∑ z ∈ r, q x z) = 1) :
    (∑ x ∈ s, ∑ y ∈ t, ∑ z ∈ r,
      p x y*k y z*(q x z/(px x*qy z))*(px x*py y/p x y)) = 1 := by
  rw [← hnorm]
  refine sum_congr rfl fun x hxs => ?_
  rw [sum_comm]
  refine sum_congr rfl fun z hzr => ?_
  have hx' := hx x hxs
  have hz' := hz z hzr
  calc
    _ = ∑ y ∈ t, (py y*k y z)*(q x z/qy z) := by
      refine sum_congr rfl fun y hyt => ?_
      have hp' := hp x hxs y hyt
      field_simp
    _ = q x z := by rw [← sum_mul, hpush z hzr]; field_simp

theorem tvEvent (p q d u : ℝ) (hu : u < 1) (ht : p-q ≤ d) (hh : q ≤ u*p) :
    p ≤ d/(1-u) := by
  apply (le_div_iff₀ (by linarith)).mpr
  nlinarith

theorem scoreThreshold (z a b c v j : ℝ) (h1 : z ≤ a+v)
    (h2 : a ≤ b+2*v) (h3 : b ≤ c+v) :
    z ≤ (c-j-2*v)+j+6*v := by linarith

theorem reverseThreshold (z zo a c j v : ℝ) (e : z-zo=a-c)
    (ha : -v ≤ a) (hc : c ≤ j+2*v) : zo ≤ z+j+3*v := by linarith

theorem sameEvent (miss high other hidden band t e : ℝ)
    (hm : miss ≤ high-other+hidden) (ha : high ≤ other+4*t+e)
    (hb : hidden ≤ band+2*t) : miss ≤ band+6*t+e := by linarith

theorem disjointBands (s : Finset α) (u : α → ℝ) (m e : ℝ) (hs : 0 < (s.card : ℝ))
    (h : ∀ i ∈ s, m ≤ u i + e) (hc : ∑ i ∈ s, u i ≤ 1) :
    m ≤ 1/(s.card:ℝ)+e := by
  have he := sum_le_sum h
  rw [sum_add_distrib, sum_const, sum_const, nsmul_eq_mul, nsmul_eq_mul] at he
  apply sub_le_iff_le_add.mp
  apply (le_div_iff₀ hs).mpr
  nlinarith

theorem seamCost (q z p t a d : ℝ) (h : q^2-4*z ≤ 1-p)
    (k : z ≤ t+a+d) : q^2-4*t ≤ 1-p+4*(a+d) := by linarith

theorem boxCount (r : ℝ) :
    3*r*(r-1)^2 - (r-1)^3 = (r-1)^2*(2*r+1) := by ring

theorem loopSquare (s : Finset α) (a : α → ℝ) :
    (∑ i ∈ s, a i)^2 ≤ (s.card:ℝ) * ∑ i ∈ s, (a i)^2 := by
  simpa using sum_mul_sq_le_sq_mul_sq s (fun _ => (1 : ℝ)) a

theorem weightedUsage (s : Finset α) (t : Finset γ)
    (f : α → γ → ℝ) (p : γ → ℝ) (r : ℝ)
    (hp : ∀ j ∈ t, 0 ≤ p j) (count : ∀ j ∈ t, ∑ i ∈ s, f i j ≤ r) :
    (∑ i ∈ s, ∑ j ∈ t, f i j * p j) ≤ r * ∑ j ∈ t, p j := by
  rw [sum_comm, mul_sum]
  refine sum_le_sum fun j hj => ?_
  rw [← sum_mul]
  exact mul_le_mul_of_nonneg_right (count j hj) (hp j hj)

theorem stripPrice (r a b d : ℝ) (hr : 1 ≤ r) (hd : 0 ≤ d)
    (ha : a ≤ r^2*d) (hb : b ≤ r^3*d) : a+b ≤ 2*r^3*d := by
  nlinarith [mul_nonneg (sq_nonneg r) (mul_nonneg (sub_nonneg.mpr hr) hd)]

theorem normUpper (p q u v : ℝ) (hp : 0 < p) (hq : p ≤ q)
    (hu : 0 < u) (hv' : v ≤ 1) :
    (v/q)/(u/p) ≤ 1/u := by
  have hq' : 0 < q := by linarith
  field_simp
  nlinarith

theorem fourEdges (a b c d e : ℝ) :
    (a+b+c+d+e)^2 ≤ 5*(a^2+b^2+c^2+d^2+e^2) := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (a-c), sq_nonneg (a-d), sq_nonneg (a-e),
    sq_nonneg (b-c), sq_nonneg (b-d), sq_nonneg (b-e), sq_nonneg (c-d),
    sq_nonneg (c-e), sq_nonneg (d-e)]

theorem localPrice (x a b y r : ℝ) (hr : 1 ≤ r) (hy : 0 ≤ y)
    (ha : a ≤ 2*r^3*y) (hb : b ≤ y) (hx : x ≤ 5*b+60*a) :
    x ≤ 125*r^3*y := by
  have h3 := one_le_pow₀ (n := 3) hr
  nlinarith [mul_nonneg (sub_nonneg.mpr h3) hy]

theorem cutSquare (x m : ℝ) (hx : 0 ≤ x) (hm : 0 ≤ m) :
    min x m ^ 2 ≤ m*x := by
  rcases le_total x m with h|h
  · rw [min_eq_left h, sq]; exact mul_le_mul_of_nonneg_right h hx
  · rw [min_eq_right h, sq]; exact mul_le_mul_of_nonneg_left h hm

theorem squareMean [DecidableEq γ] (s : Finset α) (t : Finset γ)
    (p : α → ℝ) (f : γ → α → ℝ) (m : ℝ)
    (h : ∀ i ∈ t, ∀ j ∈ t, ∑ x ∈ s, p x*(f i x*f j x) ≤ if i=j then m else 0)
    :
    (∑ x ∈ s, p x*(∑ i ∈ t, f i x)^2) ≤ (t.card:ℝ)*m := by
  calc
    _ = ∑ i ∈ t, ∑ j ∈ t, ∑ x ∈ s, p x*(f i x*f j x) := by
      simp only [sq, sum_mul, mul_sum]
      rw [sum_comm]
      refine sum_congr rfl fun i _ => ?_
      rw [sum_comm]
      exact sum_congr rfl fun j _ => sum_congr rfl fun x _ => by rw [mul_comm (f j x) (f i x)]
    _ ≤ ∑ i ∈ t, ∑ j ∈ t, if i=j then m else 0 :=
      sum_le_sum fun i hi => sum_le_sum (h i hi)
    _ = _ := by simp

theorem clippedL1 (x y u v : ℝ) (hu : 0 ≤ u) (hv : 0 ≤ v)
    (h : x=y+u-v) : |x| ≤ |y|+u+v := by
  rw [abs_le]; constructor <;> linarith [le_abs_self y, neg_le_abs y]

theorem geometricDecay (a c b t : ℝ) (ht : 0 ≤ t) (h : a+c ≤ -b) :
    a*t+c*t ≤ -b*t := by nlinarith [mul_le_mul_of_nonneg_right h ht]

theorem collinearCharge (s e f : ℝ) (h : e/2 ≤ f) (k : e+f/2 ≤ s) :
    9/8*e ≤ 9/10*s := by linarith

theorem productCollision (a b m n : ℝ) (ha : 1 ≤ a)
    (h : b ≤ m/n) : 1+(a-1)*b ≤ 1+(a-1)*m/n := by
  have := mul_le_mul_of_nonneg_left h (sub_nonneg.mpr ha)
  rw [← mul_div_assoc] at this
  linarith

theorem densityVariance (s : Finset α) (p l : α → ℝ)
    (hp : ∑ x ∈ s, p x = 1) (hl : ∑ x ∈ s, p x*l x = 1) :
    (∑ x ∈ s, p x*(l x-1)^2) = (∑ x ∈ s, p x*(l x)^2)-1 := by
  calc
    _ = ∑ x ∈ s, (p x*(l x)^2 - 2*(p x*l x) + p x) := by
      refine sum_congr rfl fun x _ => ?_
      ring
    _ = _ := by rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, hp, hl]; ring

theorem tvSquare (s : Finset α) (p f : α → ℝ) (h : ∀ x ∈ s, 0 ≤ p x)
    (hn : ∑ x ∈ s, p x = 1) :
    (∑ x ∈ s, p x*|f x|)^2 ≤ ∑ x ∈ s, p x*(f x)^2 := by
  have e := sum_sq_le_sum_mul_sum_of_sq_le_mul s h
    (g := fun x => p x*(f x)^2) (r := fun x => p x*|f x|)
    (fun i hi => mul_nonneg (h i hi) (sq_nonneg _))
    (by intro i _; rw [mul_pow, sq_abs]; exact le_of_eq (by ring))
  rwa [hn, one_mul] at e

theorem noiseUnion (p q r : ℝ) (hp : 0 ≤ p) (hq : q ≤ 1)
    (hr : r = 1-(1-p)*q) : r ≤ 1-q+p := by nlinarith

theorem commonRecord (s : Finset α) (a b : α → ℝ)
    (ha : ∀ x ∈ s, 0 ≤ a x) (hb : ∀ x ∈ s, 0 ≤ b x) :
    ∑ x ∈ s, a x*b x ≤ (∑ x ∈ s, a x)*(∑ x ∈ s, b x) := by
  rw [sum_mul]
  refine sum_le_sum fun i hi => mul_le_mul_of_nonneg_left ?_ (ha i hi)
  exact single_le_sum hb hi

theorem eraseOne (q p : ℝ) (hq : 0 < q) :
    ((1-p+q*p) + (q-1)*(1-p))/q = 1 := by field_simp; ring

theorem signalMass (q p : ℝ) (hq : 0 < q) :
    (1-p+p*q)/q = p+(1-p)/q := by field_simp; ring

theorem directCross (a b x y : ℝ) :
    (a*x)*(b*y)=(a*y)*(b*x) := by ring

theorem qSquared (x : ℝ) : (1-x)^2 = 1-(2*x-x^2) := by ring


theorem weightedChoice (s : Finset α) (t : Finset γ) (u : α → ℝ) (v w : γ → ℝ)
    (f : α → γ → ℝ) (a e : ℝ) (ha : 0 ≤ a)
    (hu : 0 ≤ ∑ i ∈ s, u i) (hu' : ∑ i ∈ s, u i ≤ 1)
    (hv : ∑ j ∈ t, v j ≤ 1)
    (h : ∀ i ∈ s, ∀ j ∈ t, f i j ≤ a*u i*v j+3*e*w j) :
    (∑ i ∈ s, ∑ j ∈ t, f i j) ≤ a+3*e*s.card*(∑ j ∈ t, w j) := by
  have he' := mul_nonneg ha hu
  calc
    _ ≤ ∑ i ∈ s, ∑ j ∈ t, (a*u i*v j+3*e*w j) :=
      sum_le_sum fun i hi => sum_le_sum (h i hi)
    _ = a*(∑ i ∈ s, u i)*(∑ j ∈ t, v j)+3*e*s.card*(∑ j ∈ t, w j) := by
      simp only [sum_add_distrib, ← mul_sum, ← sum_mul, sum_const, nsmul_eq_mul]
      ring
    _ ≤ _ := by nlinarith [mul_le_mul_of_nonneg_left hv he',
      mul_le_mul_of_nonneg_left hu' ha]

theorem threeHits (x y z r : ℝ) (hz : 0 ≤ z)
    (hr : z ≤ r) : 2*x*y*z ≤ (x^2+y^2)*r := by
  nlinarith [mul_nonneg (sq_nonneg (x-y)) hz,
    mul_nonneg (add_nonneg (sq_nonneg x) (sq_nonneg y)) (sub_nonneg.mpr hr)]

theorem colorMoment (n m a b : ℝ)
    (hb : b ≤ m/n+(m/n)^2*a) : b ≤ m/n+m^2*a/n^2 := by
  rw [div_pow, div_mul_eq_mul_div] at hb
  exact hb

theorem rootProduct (q p r a b : ℝ) :
    (1-p+q*p*a)*(1-r+q*r*b) =
    (1-p)*(1-r) + q*p*(1-r)*a + q*r*(1-p)*b + q^2*p*r*(a*b) := by ring

theorem rootConvolution (s : Finset α) (f g : α → ℝ) (p r d : ℝ)
    (hf : ∑ i ∈ s, f i = 1) (hg : ∑ i ∈ s, g i = 1)
    (h : ∑ i ∈ s, f i*g i = d) :
    (∑ i ∈ s, (1-p+s.card*p*f i)*(1-r+s.card*r*g i)) =
    s.card*(1-p*r+s.card*p*r*d) := by
  simp_rw [rootProduct]
  simp only [sum_add_distrib, sum_const, nsmul_eq_mul, ← mul_sum, hf, hg, h]
  ring


theorem halfLikelihood (m a b l r c u v : ℝ)
    (hm : 0 < m) (ha : 0 < a) (hb : 0 < b) (hl : 0 < l) (hr : 0 < r)
    (hu : 0 < u) (hv : 0 < v) :
    ((m*a*b)*c/((a*l)*(b*r)))/(m/(u*v)) = c*(u*v)/(l*r) := by
  field_simp

theorem frameCS (s : Finset α) (p f g : α → ℝ) (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*f i*g i)^2 ≤
    (∑ i ∈ s, p i*(f i)^2)*(∑ i ∈ s, p i*(g i)^2) := by
  apply sum_sq_le_sum_mul_sum_of_sq_le_mul
  · exact fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  · exact fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  · intro i _
    exact le_of_eq (by ring)

theorem averageFrame (s : Finset α) (c a b d : α → ℝ)
    (hc : ∀ i ∈ s, 0 ≤ c i) (hab : ∀ i ∈ s, 0 ≤ a i*b i)
    (h : ∀ i ∈ s, c i*(d i)^2 ≤ a i*b i)
    (hn : ∑ i ∈ s, c i = 1) (h1 : ∑ i ∈ s, a i*b i ≤ 1) :
    ∑ i ∈ s, c i*d i ≤ 1 := by
  have e : (∑ i ∈ s, c i*d i)^2 ≤ (∑ i ∈ s, c i)*∑ i ∈ s, a i*b i := by
    apply sum_sq_le_sum_mul_sum_of_sq_le_mul s hc hab
    intro i hi
    nlinarith [mul_le_mul_of_nonneg_left (h i hi) (hc i hi)]
  rw [hn, one_mul] at e
  nlinarith

theorem tensorRoot (s : Finset α) (t : Finset γ) (u : α → ℝ) (v : γ → ℝ)
    (a : ∑ i ∈ s, (u i)^2 = 1) (b : ∑ j ∈ t, (v j)^2 = 1) :
    ∑ i ∈ s, ∑ j ∈ t, (u i * v j)^2 = 1 := by
  simp_rw [mul_pow, ← mul_sum, b, mul_one, a]

theorem removeFrame (z f c v x y w m d : ℝ)
    (e : z = c+v-x-y-w) (h : v-m=d-(f+c)/2) :
    z+f/2-m = d+c/2-x-y-w := by linarith

theorem frameThreshold (z f c v x y w m d t j : ℝ)
    (e : z = c+v-x-y-w) (h : v-m=d-(f+c)/2)
    (hd : d ≤ 2*t) (hc : c ≤ j+2*t)
    (hx : -t ≤ x) (hy : -t ≤ y) (hw : -t ≤ w) :
    z+f/2 ≤ m+j/2+6*t := by linarith

#print axioms splitScore
#print axioms dropPublic
#print axioms outsideCut
#print axioms returnGap
#print axioms paidWall
#print axioms capMeans
#print axioms capThreshold
#print axioms scoreChange
#print axioms refillChange
#print axioms tvEvent
#print axioms scoreThreshold
#print axioms reverseThreshold
#print axioms sameEvent
#print axioms disjointBands
#print axioms seamCost
#print axioms boxCount
#print axioms loopSquare
#print axioms weightedUsage
#print axioms stripPrice
#print axioms normUpper
#print axioms fourEdges
#print axioms localPrice
#print axioms cutSquare
#print axioms squareMean
#print axioms clippedL1
#print axioms geometricDecay
#print axioms collinearCharge
#print axioms productCollision
#print axioms densityVariance
#print axioms tvSquare
#print axioms noiseUnion
#print axioms commonRecord
#print axioms eraseOne
#print axioms signalMass
#print axioms directCross
#print axioms qSquared
#print axioms weightedChoice
#print axioms threeHits
#print axioms colorMoment
#print axioms rootProduct
#print axioms rootConvolution
#print axioms halfLikelihood
#print axioms frameCS
#print axioms averageFrame
#print axioms tensorRoot
#print axioms removeFrame
#print axioms frameThreshold

end Holes212
