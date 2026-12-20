import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Abel
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- DBD. Finite algebra of the bridge, return comparison and weighted accounting. -/
noncomputable section
namespace Band196
open Finset

section Frames

theorem commutatorXY (a b c x y z : ℝ) :
    b*x-y*a = -(a*y-b*x) ∧ c*x-z*a = c*x-a*z := by
  constructor <;> ring

theorem crossTrace (a b c x y z : ℝ) :
    -(((-c)*z+b*(-y))+(c*(-z)+(-a)*x)+((-b)*y+a*(-x)))/2 =
      a*x+b*y+c*z := by ring

theorem orientedVolume (a b c x y z : ℝ) :
    (b*z-c*y)^2+(c*x-a*z)^2+(a*y-b*x)^2 =
       (a^2+b^2+c^2)*(x^2+y^2+z^2)-(a*x+b*y+c*z)^2 := by ring

theorem secondFrameColumn (a b c x y z : ℝ) :
    (c*x-a*z)*c-(a*y-b*x)*b =
      (a^2+b^2+c^2)*x-(a*x+b*y+c*z)*a := by ring

theorem framePerpendicular (a b c x y z : ℝ) :
    a*(b*z-c*y)+b*(c*x-a*z)+c*(a*y-b*x) = 0 := by ring

theorem quaternionTrace (w a b c : ℝ) (hn : w^2+a^2+b^2+c^2=1) :
    (2*(w^2+a^2)-1)+(2*(w^2+b^2)-1)+(2*(w^2+c^2)-1)=4*w^2-1 := by
  linarith

theorem quaternionMixed (w a b c : ℝ) :
    (2*(a*b+w*c)-2*(a*b-w*c))/4=w*c ∧
    (2*(a*b+w*c)+2*(a*b-w*c))/4=a*b := by constructor <;> ring

theorem quaternionDiagonal (w a : ℝ) :
    (2*(w^2+a^2)-1)/2-(2*w^2-1)/2=a^2 := by ring

theorem quotientSign (a b : ℝ) : (-a)*(-b)=a*b := neg_mul_neg a b

theorem boxLower (a b u v d : ℝ)
    (ha : 1/4 ≤ a) (hu : a-d ≤ u) (hv : u ≤ v) (hb : v-d ≤ b) :
    1/4-2*d ≤ b := by linarith

theorem couplingPayment (s t u v d : ℝ)
    (h : s+t ≤ d) (h₁ : u ≤ d) (h₂ : v ≤ s+t+u) : v ≤ 2*d := by linarith

theorem likelihoodShift (r f e : ℝ) (he : 0 ≤ e) (h : f ≤ e*r) :
    (1-e)*r ≤ r-f ∧ 0 ≤ e := by exact ⟨by linarith, he⟩

theorem twoThresholds (x y z t : ℝ) (h : 4*t ≤ x) (h₁ : x-y ≤ t)
    (h₂ : y-z ≤ t) : 2*t ≤ z := by linarith

end Frames

section Bridge

theorem arcDistance (x y c : ℝ) (hx : x=1) (hy : y=1) :
    1-c=(x+y-2*c)/2 := by linarith

theorem bridgeGaussian (x y z u : ℝ) :
    (1-u)*(z-x)^2+u*(z-y)^2 =
      (z-((1-u)*x+u*y))^2+u*(1-u)*(x-y)^2 := by ring

theorem bridgeVariance (u b : ℝ) (hb : 0 < b) :
    u/b+(1-u)/b=1/b := by field_simp; ring

theorem fourSegments (x y z t : ℝ) :
    (x+y+z+t)^2 ≤ 4*(x^2+y^2+z^2+t^2) := by
  nlinarith [sq_nonneg (x-y), sq_nonneg (x-z), sq_nonneg (x-t),
    sq_nonneg (y-z), sq_nonneg (y-t), sq_nonneg (z-t)]

theorem faceDegree (q b c : ℝ) (hf : q ≤ 4*b) (hb : b ≤ 6*c) : q ≤ 24*c := by
  linarith

theorem affineGradient (u x y : ℝ) (hu : 0 ≤ u) (hv : u ≤ 1) :
    ((1-u)*x+u*y)^2 ≤ (1-u)*x^2+u*y^2 := by
  nlinarith [mul_nonneg (mul_nonneg hu (sub_nonneg.mpr hv)) (sq_nonneg (x-y))]

/- The quotient heat equation with the factor 2 beta folded into the time derivative. -/
theorem quotientHeat (h ht hxx r rt rx rxx hx : ℝ) (hh : ht=hxx)
    (hr : ht*r+h*rt=hxx*r+2*hx*rx+h*rxx) :
    h*(rt-rxx)=2*hx*rx := by linear_combination hr - r*hh

theorem fluxHeat (h ht hxx rt rx rxx hx p p' p'' : ℝ)
    (hh : ht=hxx) (hr : h*(rt-rxx)=2*hx*rx) :
    (ht*p+h*p'*rt)-(hxx*p+2*hx*p'*rx+h*(p''*rx^2+p'*rxx)) =
     -h*p''*rx^2 := by linear_combination p*hh + p'*hr

theorem massReduction {ι : Type*} (S : Finset ι) (w f r : ι → ℝ)
    (hw : ∀ i ∈ S, 0 ≤ w i) (hf : ∀ i ∈ S, f i ^ 2 ≤ r i)
    (h : ∑ i ∈ S, w i * r i = 1) : ∑ i ∈ S, w i * f i ^ 2 ≤ 1 := by
  rw [← h]
  exact sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (hf i hi) (hw i hi)

theorem virtualWeight (p r f q : ℝ) (hr : 0 < r) :
    (p*r)*q*(f^2/r)=p*f^2*q := by field_simp

theorem virtualProduct (p r q : ℝ) (hr : 0 < r) :
    p*r*(q/r)=p*q := by field_simp

theorem posteriorThreshold (r b a : ℝ) (hr : 0 < r) (hb : r ≤ b)
    (ha : b^2 ≤ a) (hn : 0 ≤ b) : b ≤ a/r := by
  rw [le_div_iff₀ hr]
  nlinarith [mul_le_mul_of_nonneg_left hb hn]

theorem positivePart (r h t : ℝ) (ht : t ≤ h*r) :
    (1-h)*r ≤ max (r-t) 0 := by
  exact le_trans (by linarith : (1-h)*r ≤ r-t) (le_max_left _ _)

theorem hingeDown (m t : ℝ) (hm : m ≤ t) : max (m-t) 0=0 :=
  max_eq_right (sub_nonpos.mpr hm)

theorem hingeJensen {ι : Type*} (S : Finset ι) (w r : ι → ℝ)
    (hw : ∀ i ∈ S, 0 ≤ w i) (hs : ∑ i ∈ S, w i = 1) (t : ℝ) :
    max ((∑ i ∈ S, w i * r i) - t) 0 ≤ ∑ i ∈ S, w i * max (r i - t) 0 := by
  apply max_le
  · calc
      _ = ∑ i ∈ S, w i * (r i - t) := by simp [mul_sub, sum_sub_distrib, ← sum_mul, hs]
      _ ≤ _ := sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (le_max_left _ _) (hw i hi)
  · exact sum_nonneg fun i hi => mul_nonneg (hw i hi) (le_max_right _ _)

theorem hingeCost (h c d : ℝ) (hh : h ≤ 1/2) (hc : 0 ≤ c)
    (hd : (1-h)*c ≤ d) : c ≤ 2*d := by nlinarith

theorem smoothRamp (x : ℝ) (hx : 0 ≤ x) (hy : x ≤ 1) :
    0 ≤ 3*x^2-2*x^3 ∧ 3*x^2-2*x^3 ≤ 1 := by
  constructor
  · nlinarith [mul_nonneg (sq_nonneg x) (by linarith : 0 ≤ 3-2*x)]
  · nlinarith [mul_nonneg (sq_nonneg (1-x)) (by linarith : 0 ≤ 1+2*x)]

theorem rampSlope (x : ℝ) (hx : 0 ≤ x) (hy : x ≤ 1) :
    0 ≤ 6*x-6*x^2 ∧ 6*x-6*x^2 ≤ 3/2 := by
  constructor <;> nlinarith [sq_nonneg (x-1/2)]

theorem localSlope (a b t : ℝ) (ha : 0 ≤ a) (ha' : a ≤ 1)
    (hb : -4 ≤ b) (hb' : b ≤ 4) (ht : 8 ≤ t) :
    -1 ≤ a/2+b/t ∧ a/2+b/t ≤ 1 := by
  have hp : 0 < t := by linarith
  have hu : b/t ≤ 1/2 := (div_le_iff₀ hp).mpr (by linarith)
  have hl : -(1/2) ≤ b/t := (le_div_iff₀ hp).mpr (by linarith)
  constructor <;> linarith

theorem bandEnergy (s d t : ℝ) (hs : s ≤ 48*d) (hd : d ≤ 4*t) :
    s ≤ 192*t := by linarith

end Bridge


section Return
variable {ι κ : Type*}

theorem schurPoint (x y u v : ℝ) :
    2*(u*x)*(v*y) ≤ x^2*v^2 + y^2*u^2 := by nlinarith [sq_nonneg (x*v-y*u)]

theorem schurSupport (p w c m : ℝ) (hc : 0 ≤ c)
    (hw : w=0 ∨ p ≤ m) (hz : w=0 → c=0) : c*p ≤ c*m := by
  rcases hw with h|h
  · simp [hz h]
  · exact mul_le_mul_of_nonneg_left h hc

theorem lowSplit (x y : ℝ) : (x+y)^2 ≤ 2*x^2+2*y^2 := by nlinarith [sq_nonneg (x-y)]

theorem highProjection (e g v : ℝ) (he : 0 < e) (h : e*v ≤ g) :
    v ≤ g/e := (le_div_iff₀ he).mpr (by linarith)

theorem priorCut (A : Finset ι) (p r : ι → ℝ) (m : ℝ)
    (hp : ∀ i ∈ A, 0 ≤ p i) (hr : ∀ i ∈ A, m ≤ r i)
    (hs : ∑ i ∈ A, p i*r i ≤ 1) : m * ∑ i ∈ A, p i ≤ 1 := by
  rw [mul_sum]
  exact (sum_le_sum fun i hi => (mul_comm m (p i)).le.trans
    (mul_le_mul_of_nonneg_left (hr i hi) (hp i hi))).trans hs

theorem lossConstant (a s l : ℝ) (hs : 0 ≤ s) (hl : 0 < l)
    (ha : a ≤ 192*l) : 32*s/l*a ≤ 6144*s := by
  calc
    _ ≤ 32*s/l*(192*l) := mul_le_mul_of_nonneg_left ha (by positivity)
    _ = _ := by field_simp; ring

theorem largeRatioCut (p m a d : ℝ) (hp : 0 ≤ p) (hm : m ≤ a)
    (hd : p*a ≤ d) : p*m ≤ d :=
  (mul_le_mul_of_nonneg_left hm hp).trans hd

theorem logTraceOrder (d g l : ℝ) (hd : g ≤ d) (hg : l ≤ g) : l ≤ d := hg.trans hd

/- Use K(x,y) = mu(x) P(x,y). No division by mu or by the observed Q. -/
def kernelPair (X : Finset ι) (K : ι → ι → ℝ) (f g : ι → ℝ) : ℝ :=
  ∑ x ∈ X, ∑ y ∈ X, K x y * f x * g y

def weightedPair (X : Finset ι) (μ f g : ι → ℝ) : ℝ :=
  ∑ x ∈ X, μ x * f x * g x

def collapse (B : Finset κ) (Q h : κ → ι → ℝ) (x : ι) : ℝ :=
  ∑ b ∈ B, Q b x * h b x

theorem pairSymm (X : Finset ι) (K : ι → ι → ℝ)
    (hK : ∀ x ∈ X, ∀ y ∈ X, K x y = K y x) (f g : ι → ℝ) :
    kernelPair X K f g = kernelPair X K g f := by
  unfold kernelPair
  rw [sum_comm]
  refine sum_congr rfl fun y hy => sum_congr rfl fun x hx => ?_
  rw [hK x hx y hy]
  ring

theorem shiftedPair (X : Finset ι) (K : ι → ι → ℝ) (f g : ι → ℝ) (q : ℝ) :
    kernelPair X K (fun x => f x-q*g x) (fun x => f x-q*g x) =
      kernelPair X K f f-q*kernelPair X K g f-q*kernelPair X K f g+
          q^2*kernelPair X K g g := by
  simp only [kernelPair, mul_sum, ← sum_sub_distrib, ← sum_add_distrib]
  refine sum_congr rfl fun x _ => sum_congr rfl fun y _ => ?_
  ring

theorem psdTangent (X : Finset ι) (K : ι → ι → ℝ) (f g : ι → ℝ) (q : ℝ)
    (hK : ∀ x ∈ X, ∀ y ∈ X, K x y = K y x)
    (hpos : ∀ v, 0 ≤ kernelPair X K v v) (hq : 0 < q) :
    2*kernelPair X K f g-q*kernelPair X K g g ≤ kernelPair X K f f/q := by
  have h := hpos (fun x => f x-q*g x)
  rw [shiftedPair, pairSymm X K hK g f] at h
  rw [le_div_iff₀ hq]
  nlinarith

theorem sumTensor (X : Finset ι) (B : Finset κ) (K : ι → ι → ℝ)
    (f : κ → ι → ℝ) (g : ι → ℝ) :
    ∑ b ∈ B, kernelPair X K (f b) g =
       kernelPair X K (fun x => ∑ b ∈ B, f b x) g := by
  unfold kernelPair
  rw [sum_comm]
  refine sum_congr rfl fun x _ => ?_
  rw [sum_comm]
  refine sum_congr rfl fun y _ => ?_
  simp only [mul_sum, sum_mul]

theorem psdAverage (X : Finset ι) (B : Finset κ) (K : ι → ι → ℝ)
    (v : κ → ι → ℝ) (q : κ → ℝ)
    (hK : ∀ x ∈ X, ∀ y ∈ X, K x y = K y x)
    (hpos : ∀ f, 0 ≤ kernelPair X K f f)
    (hq : ∀ b ∈ B, 0 < q b) (hs : ∑ b ∈ B, q b = 1) :
    kernelPair X K (fun x => ∑ b ∈ B, v b x) (fun x => ∑ b ∈ B, v b x) ≤
      ∑ b ∈ B, kernelPair X K (v b) (v b)/q b := by
  let g := fun x => ∑ b ∈ B, v b x
  have h := sum_le_sum (s := B) fun b hb => psdTangent X K (v b) g (q b) hK hpos (hq b hb)
  rw [sum_sub_distrib, ← mul_sum, sumTensor, ← sum_mul, hs] at h
  change 2*kernelPair X K g g-1*kernelPair X K g g ≤ _ at h
  change kernelPair X K g g ≤ _
  linarith

theorem columnSchur (X : Finset ι) (K : ι → ι → ℝ) (w f : ι → ℝ)
    (hK : ∀ x ∈ X, ∀ y ∈ X, K x y = K y x)
    (hn : ∀ x ∈ X, ∀ y ∈ X, 0 ≤ K x y) (hw : ∀ x ∈ X, 0 ≤ w x) :
    kernelPair X K (fun x => w x*f x) (fun x => w x*f x) ≤
      kernelPair X K (fun x => w x*f x^2) w := by
  let u := fun x => w x*f x
  let v := fun x => w x*f x^2
  have h : 2*kernelPair X K u u ≤ kernelPair X K v w + kernelPair X K w v := by
    simp only [kernelPair, mul_sum, ← sum_add_distrib]
    refine sum_le_sum fun x hx => sum_le_sum fun y hy => ?_
    have t := mul_nonneg (mul_nonneg (mul_nonneg (hn x hx y hy) (hw x hx))
      (hw y hy)) (sq_nonneg (f x-f y))
    dsimp [u, v]
    linarith
  rw [pairSymm X K hK w v] at h
  change kernelPair X K u u ≤ kernelPair X K v w
  linarith

theorem columnDiagonal (X : Finset ι) (K : ι → ι → ℝ) (w f μ d : ι → ℝ) (q : ℝ)
    (hq : 0 < q) (hd : ∀ x ∈ X, ∑ y ∈ X, K x y*w y = μ x*q*d x) :
    kernelPair X K (fun x => w x*f x^2) w/q =
      ∑ x ∈ X, μ x*w x*d x*f x^2 := by
  unfold kernelPair
  rw [div_eq_mul_inv, sum_mul]
  refine sum_congr rfl fun x hx => ?_
  rw [← div_eq_mul_inv]
  calc
    _ = w x*f x^2*(∑ y ∈ X, K x y*w y)/q := by
      rw [mul_sum]
      congr 1
      exact sum_congr rfl fun y _ => by ring
    _ = _ := by rw [hd x hx]; field_simp

/- DBD34, on arbitrary finite supports. -/
theorem returnDominance (X : Finset ι) (B : Finset κ) (K : ι → ι → ℝ)
    (μ : ι → ℝ) (Q h d : κ → ι → ℝ) (q : κ → ℝ)
    (hK : ∀ x ∈ X, ∀ y ∈ X, K x y = K y x)
    (hn : ∀ x ∈ X, ∀ y ∈ X, 0 ≤ K x y)
    (hpos : ∀ f, 0 ≤ kernelPair X K f f)
    (hQ : ∀ b ∈ B, ∀ x ∈ X, 0 ≤ Q b x)
    (hq : ∀ b ∈ B, 0 < q b) (hs : ∑ b ∈ B, q b = 1)
    (hd : ∀ b ∈ B, ∀ x ∈ X, ∑ y ∈ X, K x y*Q b y = μ x*q b*d b x) :
    kernelPair X K (collapse B Q h) (collapse B Q h) ≤
      ∑ x ∈ X, ∑ b ∈ B, μ x*Q b x*d b x*h b x^2 := by
  rw [sum_comm]
  apply le_trans (psdAverage X B K (fun b x => Q b x*h b x) q hK hpos hq hs)
  refine sum_le_sum fun b hb => ?_
  rw [← columnDiagonal X K (Q b) (h b) μ (d b) (q b) (hq b hb) (hd b hb)]
  exact div_le_div_of_nonneg_right (columnSchur X K (Q b) (h b) hK hn (hQ b hb))
    (hq b hb).le


theorem rowSquare (B : Finset κ) (p f : κ → ℝ)
    (hp : ∀ b ∈ B, 0 ≤ p b) (hs : ∑ b ∈ B, p b = 1) :
    (∑ b ∈ B, p b*f b)^2 ≤ ∑ b ∈ B, p b*f b^2 := by
  let a := ∑ b ∈ B, p b*f b
  have h : 0 ≤ ∑ b ∈ B, (p b*f b^2-2*a*(p b*f b)+a^2*p b) := by
    refine sum_nonneg fun b hb => ?_
    nlinarith [mul_nonneg (hp b hb) (sq_nonneg (f b-a))]
  rw [sum_add_distrib, sum_sub_distrib, ← mul_sum, ← mul_sum, hs] at h
  change 0 ≤ (∑ b ∈ B, p b*f b^2)-2*a*a+a^2*1 at h
  change a^2 ≤ _
  nlinarith

theorem liftedNorm (X : Finset ι) (B : Finset κ) (μ : ι → ℝ) (Q h : κ → ι → ℝ)
    (hm : ∀ x ∈ X, 0 ≤ μ x)
    (hQ : ∀ b ∈ B, ∀ x ∈ X, 0 ≤ Q b x) (hs : ∀ x ∈ X, ∑ b ∈ B, Q b x=1) :
    weightedPair X μ (collapse B Q h) (collapse B Q h) ≤
      ∑ x ∈ X, ∑ b ∈ B, μ x*Q b x*h b x^2 := by
  refine sum_le_sum fun x hx => ?_
  have t := rowSquare B (fun b => Q b x) (fun b => h b x)
    (fun b hb => hQ b hb x hx) (hs x hx)
  have u := mul_le_mul_of_nonneg_left t (hm x hx)
  simpa only [collapse, sum_mul, mul_sum, mul_assoc, sq] using u

theorem normTangent (X : Finset ι) (μ f g : ι → ℝ)
    (hμ : ∀ x ∈ X, 0 ≤ μ x) :
    2*weightedPair X μ f g-weightedPair X μ g g ≤ weightedPair X μ f f := by
  simp only [weightedPair, mul_sum, ← sum_sub_distrib]
  refine sum_le_sum fun i hi => ?_
  nlinarith [mul_nonneg (hμ i hi) (sq_nonneg (f i-g i))]

theorem variationalBound (X : Finset ι) (K : ι → ι → ℝ) (μ f g z : ι → ℝ) (r : ℝ)
    (hr : 0 ≤ r) (hm : ∀ x ∈ X, 0 ≤ μ x)
    (hK : ∀ x ∈ X, ∀ y ∈ X, K x y = K y x)
    (hpos : ∀ v, 0 ≤ kernelPair X K v v)
    (hz : ∀ v, weightedPair X μ f v=r*weightedPair X μ z v+kernelPair X K z v) :
    2*weightedPair X μ f g-r*weightedPair X μ g g-kernelPair X K g g ≤
      weightedPair X μ f z := by
  have t := psdTangent X K z g 1 hK hpos (by norm_num)
  rw [hz g, hz z]
  linarith [mul_le_mul_of_nonneg_left (normTangent X μ z g hm) hr]

theorem diagonalOptimal (w a b f d : ℝ) (hd : 0 < d) (hb : b=f/d) :
    w*a*(f^2/d) = 2*(w*f)*(a*b)-w*a*d*b^2 := by
  rw [hb]
  field_simp
  ring

theorem liftedObjective (X : Finset ι) (B : Finset κ) (μ f : ι → ℝ)
    (Q h d : κ → ι → ℝ) (r : ℝ) (hd : ∀ b ∈ B, ∀ x ∈ X, 0 < r+d b x)
    (hh : ∀ b ∈ B, ∀ x ∈ X, h b x=f x/(r+d b x)) :
    (∑ x ∈ X, ∑ b ∈ B, μ x*Q b x*(f x^2/(r+d b x))) =
      2*weightedPair X μ f (collapse B Q h) -
      r*(∑ x ∈ X, ∑ b ∈ B, μ x*Q b x*h b x^2) -
        ∑ x ∈ X, ∑ b ∈ B, μ x*Q b x*d b x*h b x^2 := by
  simp only [weightedPair, collapse, mul_sum, ← sum_sub_distrib]
  refine sum_congr rfl fun x hx => sum_congr rfl fun b hb => ?_
  rw [diagonalOptimal (μ x) (Q b x) (h b x) (f x) (r+d b x)
    (hd b hb x hx) (hh b hb x hx)]
  ring

/- DBD35. z is supplied by the ordinary weak resolvent equation on X. -/
theorem measuredResolvent (X : Finset ι) (B : Finset κ) (K : ι → ι → ℝ)
    (μ f z : ι → ℝ) (Q d : κ → ι → ℝ) (q : κ → ℝ) (r : ℝ)
    (hr : 0 < r) (hm : ∀ x ∈ X, 0 ≤ μ x)
    (hK : ∀ x ∈ X, ∀ y ∈ X, K x y = K y x)
    (hn : ∀ x ∈ X, ∀ y ∈ X, 0 ≤ K x y)
    (hpos : ∀ v, 0 ≤ kernelPair X K v v)
    (hQ : ∀ b ∈ B, ∀ x ∈ X, 0 ≤ Q b x)
    (hrow : ∀ x ∈ X, ∑ b ∈ B, Q b x=1)
    (hq : ∀ b ∈ B, 0 < q b) (hs : ∑ b ∈ B, q b = 1)
    (hd : ∀ b ∈ B, ∀ x ∈ X, ∑ y ∈ X, K x y*Q b y = μ x*q b*d b x)
    (hdp : ∀ b ∈ B, ∀ x ∈ X, 0 ≤ d b x)
    (hz : ∀ v, weightedPair X μ f v=r*weightedPair X μ z v+kernelPair X K z v) :
    (∑ x ∈ X, ∑ b ∈ B, μ x*Q b x*(f x^2/(r+d b x))) ≤ weightedPair X μ f z := by
  let h := fun b x => f x/(r+d b x)
  have hu := returnDominance X B K μ Q h d q hK hn hpos hQ hq hs hd
  have hv := mul_le_mul_of_nonneg_left (liftedNorm X B μ Q h hm hQ hrow) hr.le
  have ht := variationalBound X K μ f (collapse B Q h) z r hr.le hm hK hpos hz
  rw [liftedObjective X B μ f Q h d r (fun b hb x hx => add_pos_of_pos_of_nonneg hr
    (hdp b hb x hx)) (fun _ _ _ _ => rfl)]
  linarith

end Return


section Ledger
variable {ι κ : Type*}

theorem rootEnergy (a b c : ℝ) (ha : a ≤ 48*b) (hb : 4*b ≤ c) :
    a ≤ 12*c := by linarith

theorem shiftedCutoff (r l h : ℝ) (h₁ : l/4 ≤ r) (h₂ : h ≤ l/16) :
    l/8 ≤ max (r-h-l/16) 0 := by
  exact (show l/8 ≤ r-h-l/16 by linarith).trans (le_max_left _ _)

theorem clippedMass (p l t e s : ℝ) (hl : 0 < l)
    (h : p*(l/8) ≤ s*e+t) : p ≤ 8*t/l+8*s/l*e := by
  field_simp
  linarith

theorem lossImproved (a s l : ℝ) (hs : 0 ≤ s) (hl : 0 < l)
    (ha : a ≤ 192*l) : 8*s/l*a ≤ 1536*s := by
  calc
    _ ≤ 8*s/l*(192*l) := mul_le_mul_of_nonneg_left ha (by positivity)
    _ = _ := by field_simp; ring

theorem meanReturn (J L I E s d : ℝ) (hs : 0 ≤ s)
    (h₁ : J-L ≤ s*E) (h₂ : E ≤ 12*d) (h₃ : I ≤ J) :
    I-12*s*d ≤ L := by linarith [mul_le_mul_of_nonneg_left h₂ hs]

theorem tailLedger (a b c d g e s u : ℝ) (h₁ : b-e ≤ c)
    (h₂ : c-12*s*d ≤ g) (h₃ : a = b+u) :
    a ≤ g+e+u+12*s*d := by linarith

theorem weightCoefficient (u p v A : ℝ) (hu : u = v*p)
    (ha : u ≤ A) : v*p/8+12*(v*p)/96 ≤ A/4 := by
  linarith

theorem crossingBound (J : Finset ι) (w : ι → ℝ) (v q : ℝ)
    (hv : 0 ≤ v) (hw : ∀ j ∈ J, w j ≤ v) (hj : (J.card : ℝ) ≤ q) :
    ∑ j ∈ J, w j ≤ q*v := by
  calc
    _ ≤ ∑ _ ∈ J, v := sum_le_sum hw
    _ = (J.card : ℝ)*v := by simp
    _ ≤ q*v := mul_le_mul_of_nonneg_right hj hv

theorem triangleSwap (J : Finset ι) (R : Finset κ) (a : ι → ℝ) (d : κ → ℝ)
    (e : ι → κ → ℝ) :
    (∑ j ∈ J, a j*(∑ r ∈ R, e j r*d r)) =
      ∑ r ∈ R, (∑ j ∈ J, a j*e j r)*d r := by
  simp only [mul_sum, sum_mul, mul_assoc]
  rw [sum_comm]

theorem prefixSwap (J R : Finset ℕ) (a d I : ℕ → ℝ) (u : ℝ)
    (h : ∀ j ∈ J, I j-u = ∑ r ∈ R, (if j ≤ r then (1:ℝ) else 0)*d r) :
    (∑ r ∈ R, (∑ j ∈ J, a j*(if j ≤ r then (1:ℝ) else 0))*d r) =
      ∑ j ∈ J, a j*(I j-u) := by
  rw [← triangleSwap J R a d (fun j r => if j ≤ r then 1 else 0)]
  apply sum_congr rfl
  intro j hj
  rw [h j hj]

theorem weightedCharge (J : Finset ι) (R : Finset κ) (a : ι → ℝ) (d : κ → ℝ)
    (e p : ι → κ → ℝ)
    (hd : ∀ r ∈ R, 0 ≤ d r)
    (hc : ∀ r ∈ R, ∑ j ∈ J, a j*e j r ≤ (∑ j ∈ J, a j*p j r)/4) :
    4*(∑ j ∈ J, a j*(∑ r ∈ R, e j r*d r)) ≤
       ∑ j ∈ J, a j*(∑ r ∈ R, p j r*d r) := by
  rw [triangleSwap, triangleSwap J R a d p, mul_sum]
  refine sum_le_sum fun r hr => ?_
  linarith [mul_le_mul_of_nonneg_right (hc r hr) (hd r hr)]

theorem terminalCoefficient (S A U V B C L E : ℝ)
    (hS : A*V ≤ S) (hU : U ≤ V) (hA : 0 ≤ A)
    (hc : 4*C ≤ S-A*V) (h : S ≤ L+A*E+B+C) : A*U ≤ L+A*E+B := by
  linarith [mul_le_mul_of_nonneg_left hU hA]

/- All j are included, with the omitted prefix charged in b j. -/
theorem completeLedger (J : Finset ι) (R : Finset κ)
    (a I L b : ι → ℝ) (d : κ → ℝ) (e p : ι → κ → ℝ) (u v E : ℝ)
    (ha : ∀ j ∈ J, 0 ≤ a j) (hu : u ≤ v) (hv : ∀ j ∈ J, v ≤ I j)
    (hd : ∀ r ∈ R, 0 ≤ d r)
    (hc : ∀ r ∈ R, ∑ j ∈ J, a j*e j r ≤ (∑ j ∈ J, a j*p j r)/4)
    (hp : ∀ j ∈ J, I j-v = ∑ r ∈ R, p j r*d r)
    (ht : ∀ j ∈ J, I j ≤ L j+E+b j+∑ r ∈ R, e j r*d r) :
    (∑ j ∈ J, a j)*u ≤ (∑ j ∈ J, a j*L j)+(∑ j ∈ J, a j)*E+∑ j ∈ J, a j*b j := by
  refine terminalCoefficient (∑ j ∈ J, a j*I j) _ _ v _
    (∑ j ∈ J, a j*(∑ r ∈ R, e j r*d r)) _ _ ?_ hu (sum_nonneg ha) ?_ ?_
  · rw [sum_mul]
    exact sum_le_sum fun j hj => mul_le_mul_of_nonneg_left (hv j hj) (ha j hj)
  · apply le_trans (weightedCharge J R a d e p hd hc)
    rw [sum_mul, ← sum_sub_distrib]
    refine sum_le_sum fun j hj => ?_
    rw [← hp j hj, mul_sub]
  · simp only [sum_mul, ← sum_add_distrib]
    refine sum_le_sum fun j hj => ?_
    linarith [mul_le_mul_of_nonneg_left (ht j hj) (ha j hj)]

theorem normalizedEndpoint (A u L E B : ℝ) (ha : 0 < A)
    (h : A*u ≤ L+A*E+B) : u-E-B/A ≤ L/A := by
  field_simp
  linarith

theorem typicalEndpoint (t p b : ℝ) (ht : 4 ≤ t)
    (hp : p ≤ 1/4) (hb : b ≤ t/4) : t ≤ 2*t*(1-p)-1-b := by
  nlinarith [mul_le_mul_of_nonneg_left hp (by linarith : 0 ≤ t)]

theorem boundPower (p θ : ℝ) (h : 3 < θ*(p+1)) : 3-θ*(p+1) < 0 := by linarith

end Ledger


section Route
variable {ι : Type*}

theorem acceptanceChord (u : ℝ) : u*(1-u) ≤ 1/4 := by nlinarith [sq_nonneg (u-1/2)]

theorem geodesicCap (m u : ℝ) (hm : m ≤ 1) (hu : 0 ≤ u) (hv : u ≤ 1) :
    3*m*u*(1-u) ≤ 3/4 := by
  linarith [mul_le_mul_of_nonneg_right hm (mul_nonneg hu (sub_nonneg.mpr hv)),
    acceptanceChord u]

theorem twoColors (x y : ℝ) (hx : x ≤ 1) (hy : y ≤ 1) :
    1-x*y ≤ 1-x+(1-y) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy)]

theorem combineColors (x y z v : ℝ) (hx : x*y ≤ 1) (hy : z*v ≤ 1)
    (h₁ : x ≤ 1) (h₂ : y ≤ 1) (h₃ : z ≤ 1) (h₄ : v ≤ 1) :
    1-x*y*(z*v) ≤ 1-x+(1-y)+(1-z)+(1-v) := by
  linarith [twoColors (x*y) (z*v) hx hy, twoColors x y h₁ h₂, twoColors z v h₃ h₄]

theorem sweepRate (C v q : ℝ) (hv : 0 ≤ v) (hc : C ≤ 8) (hq : q ≤ C*v/8) :
    q ≤ v := by nlinarith

theorem reportRefinement (p r u : ℝ) (hp : 0 < p) (hr : 0 < r) :
    p*(r/p)*(u/r)=u := by field_simp

theorem noJumpFloor (z p a : ℝ) (hp : 0 < p) (hz : z ≤ a) :
    z/p ≤ a/p := div_le_div_of_nonneg_right hz hp.le

theorem logTangent (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    x*Real.log (y/x) ≤ y-x := by
  have h := mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos (div_pos hy hx)) hx.le
  calc
    _ ≤ _ := h
    _ = _ := by field_simp

theorem klCompare (x y g : ℝ) (hx : 0 < x) (hy : 0 < y) (hg : 0 < g) :
    x*Real.log (y/g) ≤ x*Real.log (x/g)+y-x := by
  have h := logTangent x y hx hy
  rw [Real.log_div hy.ne' hx.ne'] at h
  rw [Real.log_div hy.ne' hg.ne', Real.log_div hx.ne' hg.ne']
  linarith

theorem finiteEnvelope (B : Finset ι) (p q g : ι → ℝ) (v : ℝ)
    (hp : ∀ i ∈ B, 0 < p i) (hq : ∀ i ∈ B, 0 < q i) (hg : ∀ i ∈ B, 0 < g i)
    (hs : ∑ i ∈ B, p i=1) (ht : ∑ i ∈ B, q i ≤ 1+v) :
    ∑ i ∈ B, p i*Real.log (q i/g i) ≤ (∑ i ∈ B, p i*Real.log (p i/g i))+v := by
  have h := sum_le_sum (s := B) fun i hi => klCompare (p i) (q i) (g i)
    (hp i hi) (hq i hi) (hg i hi)
  rw [sum_sub_distrib, sum_add_distrib, hs] at h
  linarith

theorem logClip (q g v : ℝ) (hq : 0 < q) (hg : 0 < g) :
    max (Real.log (q/g)-v) 0 ≤ Real.log ((g+Real.exp (-v)*q)/g) := by
  apply max_le
  · have h := Real.log_le_log (show 0 < Real.exp (-v)*(q/g) by positivity)
      (show Real.exp (-v)*(q/g) ≤ (g+Real.exp (-v)*q)/g by
        rw [← mul_div_assoc]
        exact div_le_div_of_nonneg_right (by linarith) hg.le)
    rw [Real.log_mul (Real.exp_pos _).ne' (div_pos hq hg).ne', Real.log_exp] at h
    linarith
  · exact Real.log_nonneg ((le_div_iff₀ hg).mpr (by
      linarith [mul_pos (Real.exp_pos (-v)) hq]))

theorem finitePositiveTail (B : Finset ι) (p q g : ι → ℝ) (v : ℝ)
    (hp : ∀ i ∈ B, 0 < p i) (hq : ∀ i ∈ B, 0 < q i) (hg : ∀ i ∈ B, 0 < g i)
    (hs : ∑ i ∈ B, p i=1) (ht : ∑ i ∈ B, q i=1) (hu : ∑ i ∈ B, g i=1) :
    ∑ i ∈ B, p i*max (Real.log (q i/g i)-v) 0 ≤
      (∑ i ∈ B, p i*Real.log (p i/g i))+Real.exp (-v) := by
  let Q := fun i => g i+Real.exp (-v)*q i
  have hq' : ∀ i ∈ B, 0 < Q i := fun i hi => add_pos (hg i hi)
    (mul_pos (Real.exp_pos _) (hq i hi))
  have hsum : ∑ i ∈ B, Q i ≤ 1+Real.exp (-v) := by
    simp only [Q, sum_add_distrib, ← mul_sum, ht, hu, mul_one, le_refl]
  apply le_trans _ (finiteEnvelope B p Q g _ hp hq' hg hs hsum)
  refine sum_le_sum fun i hi => mul_le_mul_of_nonneg_left ?_ (hp i hi).le
  exact logClip _ _ v (hq i hi) (hg i hi)

theorem changeKernelPoint (p r g q m : ℝ)
    (hp : 0 < p) (hr : 0 < r) (hg : 0 < g) (hq : 0 < q) (hm : 0 < m) :
    p*Real.log (q/m) ≤ p*Real.log (p/r)+p*Real.log (q/g)+r*g/m-p := by
  have h := logTangent p (r*g/m) hp (by positivity)
  rw [Real.log_div (show r*g/m ≠ 0 by positivity) hp.ne',
      Real.log_div (mul_pos hr hg).ne' hm.ne', Real.log_mul hr.ne' hg.ne'] at h
  rw [Real.log_div hq.ne' hm.ne', Real.log_div hp.ne' hr.ne',
      Real.log_div hq.ne' hg.ne']
  linarith

theorem changeKernel (Y : Finset ι) (p r g : ι → ℝ) (q m : ℝ)
    (hp : ∀ i ∈ Y, 0 < p i) (hr : ∀ i ∈ Y, 0 < r i) (hg : ∀ i ∈ Y, 0 < g i)
    (hq : 0 < q) (hm : 0 < m) (hs : ∑ i ∈ Y, p i = 1)
    (ht : ∑ i ∈ Y, r i*g i=m) :
    Real.log (q/m) ≤ (∑ i ∈ Y, p i*Real.log (p i/r i))+
                         ∑ i ∈ Y, p i*Real.log (q/g i) := by
  have h := sum_le_sum (s := Y) fun i hi => changeKernelPoint _ _ _ _ _
    (hp i hi) (hr i hi) (hg i hi) hq hm
  have hu : ∑ i ∈ Y, r i*g i/m = 1 := by
    simp only [div_eq_mul_inv, ← sum_mul, ht, mul_inv_cancel₀ hm.ne']
  rw [← sum_mul, sum_sub_distrib, sum_add_distrib, sum_add_distrib, hs, hu] at h
  linarith

theorem reverseCost (x y d a : ℝ) (hx : x=d-a) (hy : y=d-a) : x=y := by linarith

theorem centerChart (b x y z : ℝ)
    (hx : x^2 ≤ b^2) (hy : y^2 ≤ b^2) (hz : z^2 ≤ b^2) :
    x^2+y^2+z^2 ≤ 3*b^2 := by linarith

theorem gaussianDerivative (x : ℝ) (hx : 0 ≤ x) (ht : x^2-1 ≤ 0) :
    x ≤ 1 := by nlinarith

theorem capTransfer (v b d : ℝ) (hv : 0 ≤ v) (hb : b ≤ 5) (hd : d ≤ 4*b*v/256) :
    d ≤ v/8 := by nlinarith

theorem returnCost (m c p g : ℝ) (hc : m*c ≤ 2*p) (hp : p ≤ g/8) :
    m*c ≤ g/4 := by linarith

theorem roundsBudget (r s g : ℝ) (hg : 0 ≤ g) (hr : r ≤ 4*s) :
    r*g/4 ≤ s*g := by nlinarith

end Route

section Trace

theorem middleColumnSquare (a b d : ℝ) :
    a^2*d-2*a*b*b+b^2*a=a*(a*d-b^2) := by ring

theorem comparePositive (n d z : ℝ) (hd : 0 < d) (hn : 0 ≤ n) (hz : 0 ≤ z) :
    n/d ≥ z ↔ n^2-z^2*d^2 ≥ 0 := by
  rw [ge_iff_le, le_div_iff₀ hd]
  have h := mul_nonneg hz hd.le
  constructor
  · intro t
    nlinarith [mul_le_mul t t h hn]
  · intro t
    by_contra! e
    nlinarith [mul_le_mul_of_nonneg_left e.le hn, mul_lt_mul_of_pos_right e (lt_of_le_of_lt hn e)]

theorem compareNegative (n d z : ℝ) (hd : 0 < d) (hn : n ≤ 0) (hz : z ≤ 0) :
    n/d ≥ z ↔ n^2-z^2*d^2 ≤ 0 := by
  rw [ge_iff_le, le_div_iff₀ hd]
  have h := mul_nonpos_of_nonpos_of_nonneg hz hd.le
  constructor
  · intro t
    have u : -n ≤ -(z*d) := by linarith
    nlinarith [mul_le_mul u u (neg_nonneg.mpr hn) (neg_nonneg.mpr h)]
  · intro t
    by_contra! e
    have u : -(z*d) < -n := by linarith
    nlinarith [mul_le_mul_of_nonneg_left u.le (neg_nonneg.mpr h),
      mul_lt_mul_of_pos_right u (lt_of_le_of_lt (neg_nonneg.mpr h) u)]

theorem traceSquare (a b c d : ℝ) (h : a^2+b^2+c^2+d^2=1) :
    4*a^2-1=1+2*(a^2-b^2-c^2-d^2) := by linarith

theorem traceProduct (a b c d w x y z : ℝ) :
    2*a*(2*w)=2*(a*w-b*x-c*y-d*z)+2*(a*w+b*x+c*y+d*z) := by ring

theorem cellDiameter (b e : ℝ) (hb : b ≤ e/1024) (he : 0 < e) :
    64*b < e := by linarith

theorem oneTime (K n s a H : ℝ) (hn : 0 < n) (hH : 0 < H)
    (hk : K ≤ 8*H) (ha : 0 ≤ a) (hs : s=a*n/H) :
    K*s/n ≤ 8*a := by
  rw [hs]
  field_simp
  nlinarith

theorem stepPower (x : ℝ) (hx : 0 ≤ x) (p : ℕ) :
    (x+1)^(p+1)-x^(p+1) ≤ ((p:ℝ)+1)*(x+1)^p := by
  induction p with
  | zero => simp
  | succ p ih =>
    have h : 0 ≤ x+1 := by linarith
    have hp : x^(p+1) ≤ (x+1)^(p+1) := pow_le_pow_left₀ hx (by linarith) _
    rw [Nat.cast_succ, pow_succ (x+1) (p+1), pow_succ x (p+1)]
    have hi := mul_le_mul_of_nonneg_right ih h
    rw [pow_succ (x+1) p] at hp ⊢
    rw [pow_succ (x+1) p] at hi
    linarith

theorem prefixLower (n p : ℕ) :
    (n:ℝ)^(p+1) ≤ ((p:ℝ)+1)*∑ i ∈ range n, ((i:ℝ)+1)^p := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Nat.cast_succ, sum_range_succ]
    linarith [stepPower n (Nat.cast_nonneg n) p]

end Trace

section Relative

theorem relativeLoss (x y : ℝ) (hx : 0 < x) (hy : 0 < y) :
    (x-y)/x ≤ Real.log x-Real.log y := by
  have h := Real.log_le_sub_one_of_pos (div_pos hy hx)
  rw [Real.log_div hy.ne' hx.ne'] at h
  rw [sub_div, div_self hx.ne']
  linarith

theorem relativeBudget (L I E c : ℝ) (hi : 0 < I) (hc : 0 ≤ c)
    (h : I ≤ L+E+c) : max (1-(L+E)/I) 0 ≤ c/I := by
  apply max_le
  · rw [sub_le_iff_le_add, ← add_div, le_div_iff₀ hi]
    linarith
  · exact div_nonneg hc hi.le

theorem relativeSum (I : ℕ → ℝ) (n : ℕ) (hi : ∀ j, 0 < I j) :
    ∑ j ∈ range n, (I j-I (j+1))/I j ≤ Real.log (I 0)-Real.log (I n) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ]
    linarith [relativeLoss _ _ (hi n) (hi (n+1))]

theorem relativeCount {ι : Type*} (S : Finset ι) (f : ι → ℝ) (η a : ℝ)
    (hc : ∀ j ∈ S, η ≤ f j) (ht : ∑ j ∈ S, f j ≤ (a+12*a)*3) :
    (S.card:ℝ)*η ≤ 39*a := by
  have hh := (sum_le_sum hc).trans ht
  simp only [sum_const, nsmul_eq_mul] at hh
  linarith

end Relative
#print axioms commutatorXY
#print axioms crossTrace
#print axioms orientedVolume
#print axioms secondFrameColumn
#print axioms framePerpendicular
#print axioms quaternionTrace
#print axioms quaternionMixed
#print axioms quaternionDiagonal
#print axioms quotientSign
#print axioms boxLower
#print axioms couplingPayment
#print axioms likelihoodShift
#print axioms twoThresholds
#print axioms arcDistance
#print axioms bridgeGaussian
#print axioms bridgeVariance
#print axioms fourSegments
#print axioms faceDegree
#print axioms affineGradient
#print axioms quotientHeat
#print axioms fluxHeat
#print axioms massReduction
#print axioms virtualWeight
#print axioms virtualProduct
#print axioms posteriorThreshold
#print axioms positivePart
#print axioms hingeDown
#print axioms hingeJensen
#print axioms hingeCost
#print axioms smoothRamp
#print axioms rampSlope
#print axioms localSlope
#print axioms bandEnergy
#print axioms schurPoint
#print axioms schurSupport
#print axioms lowSplit
#print axioms highProjection
#print axioms priorCut
#print axioms lossConstant
#print axioms largeRatioCut
#print axioms logTraceOrder
#print axioms pairSymm
#print axioms shiftedPair
#print axioms psdTangent
#print axioms sumTensor
#print axioms psdAverage
#print axioms columnSchur
#print axioms columnDiagonal
#print axioms returnDominance
#print axioms rowSquare
#print axioms liftedNorm
#print axioms normTangent
#print axioms variationalBound
#print axioms diagonalOptimal
#print axioms liftedObjective
#print axioms measuredResolvent
#print axioms rootEnergy
#print axioms shiftedCutoff
#print axioms clippedMass
#print axioms lossImproved
#print axioms meanReturn
#print axioms tailLedger
#print axioms weightCoefficient
#print axioms crossingBound
#print axioms triangleSwap
#print axioms prefixSwap
#print axioms weightedCharge
#print axioms terminalCoefficient
#print axioms completeLedger
#print axioms normalizedEndpoint
#print axioms typicalEndpoint
#print axioms boundPower
#print axioms acceptanceChord
#print axioms geodesicCap
#print axioms twoColors
#print axioms combineColors
#print axioms sweepRate
#print axioms reportRefinement
#print axioms noJumpFloor
#print axioms logTangent
#print axioms klCompare
#print axioms finiteEnvelope
#print axioms logClip
#print axioms finitePositiveTail
#print axioms changeKernelPoint
#print axioms changeKernel
#print axioms reverseCost
#print axioms centerChart
#print axioms gaussianDerivative
#print axioms capTransfer
#print axioms returnCost
#print axioms roundsBudget
#print axioms middleColumnSquare
#print axioms comparePositive
#print axioms compareNegative
#print axioms traceSquare
#print axioms traceProduct
#print axioms cellDiameter
#print axioms oneTime
#print axioms stepPower
#print axioms prefixLower
#print axioms relativeLoss
#print axioms relativeBudget
#print axioms relativeSum
#print axioms relativeCount

end Band196
