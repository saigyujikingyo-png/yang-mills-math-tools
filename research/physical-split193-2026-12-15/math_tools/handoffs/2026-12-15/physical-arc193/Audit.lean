import Mathlib.Data.Real.Basic
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- Finite inequalities for NA. Geometry, positive densities and transfer estimates
   have separate roles. No infinite volume claim is encoded here. -/
noncomputable section
namespace Arc193
open Finset

-- NA3–7. Short rectangles have two genuine enclosing faces.
theorem spacing (a t x : ℝ) (ha : 0 < a)
    (hx : x ≥ a/8 + t) : t < x := by linarith

theorem widenedColumn (x y a u v : ℝ) (ha : 0 < a)
    (h : x + a ≤ y) (hu : u ≤ x+a/8+a/16) (hv : y-a/8-a/16 ≤ v) :
    a/2 < v-u := by linarith

theorem missingArm (x y u a : ℝ) (h : |x-u| ≤ a/8)
    (h' : |x-y| ≤ a/32) : |y-u| ≤ 5*a/32 := by
  obtain ⟨h1,h2⟩ := abs_le.mp h
  obtain ⟨h3,h4⟩ := abs_le.mp h'
  apply abs_le.mpr
  constructor <;> linarith

theorem horizontalGap (r s g : ℝ) (h : r+g ≤ s) :
    r+g/4+g/2 ≤ s-g/4 := by linarith

theorem faceEnclosure (a b u v : ℤ) (h : a < u) (h' : u < b)
    (hl : u-1 ≤ v) (hr : v ≤ u+1) : a ≤ v ∧ v ≤ b := by omega

theorem exposedEdge (a b u v : ℤ) (h : a ≤ u) (h' : u ≤ b)
    (j : a ≤ v) (j' : v ≤ b) (hu : ¬(a < u ∧ u < b))
    (hv : ¬(a < v ∧ v < b)) (hd : 1 < b-a)
    (hl : u-1 ≤ v) (hr : v ≤ u+1) :
    (u=a ∧ v=a) ∨ (u=b ∧ v=b) := by omega

theorem countWalls (m b p : ℕ) :
    (b+2)*m*p=b*m*p+2*m*p := by ring

theorem shortHeat (a m U : ℝ) (h : a*m^3 ≤ U/2) :
    a*m^3-U ≤ -(U/2) := by linarith

theorem peelColumns (a p U c : ℝ) (h : a*p^3 ≤ c*U/2) :
    a*p^3-c*U ≤ -c*U/2 := by linarith

theorem jointScale (u : ℝ) : (u*u)*u^3=u^5 := by ring

theorem localScale (u : ℝ) : u*u^3=u^4 := by ring

theorem retainedFraction (b : ℝ) (hb : 0 < b) :
    b/(b+2)=1-2/(b+2) := by field_simp; ring

theorem rebase (d e e' : ℝ) (h : d ≤ e+e') (h' : e' ≤ e) :
    d ≤ 2*e := by linarith

theorem rowProjection (A B h k d : ℝ) (hk : 0 ≤ k)
    (e : |h-k| ≤ d) (m : |A*h-B*k| ≤ d) (ha : |A| ≤ 1) :
    |A-B| * k ≤ 2*d := by
  have b : |A*(h-k)| ≤ d := by
    rw [abs_mul]
    exact le_trans (mul_le_of_le_one_left (abs_nonneg _) ha) e
  rw [← abs_of_nonneg hk, ← abs_mul]
  obtain ⟨b1,b2⟩ := abs_le.mp b
  obtain ⟨m1,m2⟩ := abs_le.mp m
  apply abs_le.mpr
  constructor <;> linarith

theorem posteriorTail {ι : Type*} (s : Finset ι) (p q : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i) (hq : ∑ i ∈ s, q i=1) :
    ∑ i ∈ s, p i*(q i/p i)=1 := by
  refine Eq.trans (sum_congr rfl ?_) hq
  intro i hi
  have h := hp i hi
  field_simp

-- NA8–12. Centre pairs and exact cancellation of one innermost frame.
theorem centreTail (d δ low p : ℝ) (hd : δ ≤ d) (h : 2*d ≤ low + 2*p) :
    δ-low/2 ≤ p := by linarith

theorem lowWindow (L V W ε : ℝ) (hw : 0 < W) (hv : 0 ≤ V)
    (hl : L ≤ W*ε) : 2*L*V/W ≤ 2*ε*V := by
  rw [div_le_iff₀ hw]
  nlinarith [mul_le_mul_of_nonneg_right hl hv]

theorem shellEstimate (u a b e : ℝ) (ha : 0 < a)
    (h : u > e*a) (hb : 0 < b) (h' : u/b ≤ a) : e < b := by
  rw [div_le_iff₀ hb] at h'
  nlinarith

theorem sameKernel (p k w : ℝ) (hp : 0 < p) :
    (w*p)*(k/p)=w*k := by field_simp

theorem bayesStep (x y z q : ℝ) (hy : 0 < y) (hz : 0 < z) (hq : 0 < q) :
    (x/y)*(z/q)/(z/y)=x/q := by field_simp

theorem ratioCancel (j a h r single tail n : ℝ) :
    (j+a+h-r)-(single+h+tail-n*r) =
      j+a-single-tail+(n-1)*r := by ring

theorem firstCancellation {ι : Type*} (s : Finset ι) (j h : ι → ℝ) (r : ℝ) :
    ∑ i ∈ s, (j i+h i-r) =
         (∑ i ∈ s, j i) + (∑ i ∈ s, h i) - (s.card:ℝ)*r := by
  simp [sum_sub_distrib, sum_add_distrib]

theorem columnStep (J L many h r s n : ℝ) (hn : 1 ≤ n) (hr : r ≤ 1)
    (hJ : -s ≤ J + L - many - h + (n-1)*r)
    (hm : -n*s ≤ many) (hL : L ≤ 2*n+2) :
    h-(n+1)*s-(3*n+1) ≤ J := by
  nlinarith [mul_le_mul_of_nonneg_left hr (show 0 ≤ n-1 by linarith)]

theorem manyFrames (U s n J h : ℝ) (hs : 1 ≤ s) (hn : 1 ≤ n)
    (hj : h-(n+1)*s-(3*n+1) ≤ J)
    (hh : (n-1)*(U-3*s) ≤ h) : (n-1)*U-9*n*s ≤ J := by
  nlinarith [mul_nonneg (show 0 ≤ n-1 by linarith) (show 0 ≤ s-1 by linarith)]

-- NA13–17. One good event controls all subsets before taking the independent copies.
theorem insertEndFaces (u b t p : ℝ) (hb : 0 < b) (ht : 0 < t)
    (hp : 0 < p) : u/p=(b/t)*(u/b)*(t/p) := by field_simp

theorem localDensity {ι : Type*} (s : Finset ι) (p q : ι → ℝ) :
    ∏ i ∈ s, (p i/q i)=(∏ i ∈ s, p i)/(∏ i ∈ s, q i) := by
  rw [prod_div_distrib]

theorem shortScore (J L I x d : ℝ) (hx : x=J+I+L)
    (hI : -d ≤ I) (hL : -1 ≤ L) : J-d-1 ≤ x := by linarith

theorem lowSubset {ι : Type*} (s : Finset ι) (x : ι → ℝ)
    (k : ℕ) (b U η : ℝ) (hn : s.card=2*k)
    (h : ∀ i ∈ s, x i ≤ (b/2-η)*U) :
    (∑ i ∈ s, x i) ≤ (b*(k:ℝ)-2*k*η)*U := by
  calc
    _ ≤ ∑ _i ∈ s, (b/2-η)*U := sum_le_sum h
    _ = _ := by rw [sum_const, hn, nsmul_eq_mul]; push_cast; ring

theorem cannotFailBoth (b k η U d sum : ℝ)
    (h : (b*k-1)*U-d ≤ sum) (h' : sum ≤ (b*k-2*k*η)*U)
    (sep : d < (2*k*η-1)*U) : False := by linarith

theorem oneLowSide (x k μ : ℝ) (hk : x < k) (hm : 2*k ≤ μ)
    (hμ : 0 ≤ μ) : μ^2/4 ≤ (x-μ)^2 := by
  nlinarith [mul_nonneg (show 0 ≤ μ/2-x by linarith)
                      (show 0 ≤ 3*μ/2-x by linarith)]

theorem secondMomentBill {ι : Type*} (s : Finset ι) (p x : ι → ℝ)
    (μ : ℝ) (hp : ∀ i ∈ s, 0 ≤ p i)
    (h : ∀ i ∈ s, μ^2/4 ≤ (x i-μ)^2) :
    (∑ i ∈ s, p i)*μ^2/4 ≤ ∑ i ∈ s, p i*(x i-μ)^2 := by
  rw [mul_div_assoc, sum_mul]
  apply sum_le_sum
  exact fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi)

theorem twoSides (μ x y : ℝ) (hm : 0 < μ)
    (hx : x*μ^2/4 ≤ μ) (hy : y*μ^2/4 ≤ μ) :
    x+y ≤ 8/μ := by
  rw [le_div_iff₀ hm]
  apply le_of_mul_le_mul_right _ hm
  linarith

theorem rootRate (m q k : ℝ) (hm : 0 < m)
    (h : m*q < 2*k) : q < 2*k/m := by
  rw [lt_div_iff₀ hm]
  linarith

theorem expectedFailures {ι : Type*} (s : Finset ι) (p : ι → ℝ)
    (q : ℝ) (h : ∀ i ∈ s, p i ≤ q) :
    (∑ i ∈ s, p i) ≤ (s.card:ℝ)*q := by
  simpa using (sum_le_sum h : (∑ i ∈ s, p i) ≤ ∑ _i ∈ s, q)

theorem failureMass (d μ f ε : ℝ) (hf : d*f ≤ μ)
    (h : μ ≤ d*ε) (hd : 0 < d) : f ≤ ε :=
  le_of_mul_le_mul_left (hf.trans h) hd

theorem lostScores (s d n bad z total : ℝ)
    (h : (n-bad)*z - bad*s ≤ total) (hu : z+s ≤ d)
    (hb : 0 ≤ bad) : n*z-bad*d ≤ total := by
  nlinarith [mul_le_mul_of_nonneg_left hu hb]

theorem lossOnSupport {ι : Type*} (s : Finset ι) (z d : ι → ℝ) (b : ℝ)
    (h : ∀ i ∈ s, d i ≤ b/2-z i) :
    (∑ i ∈ s, d i) ≤ s.card*(b/2) - ∑ i ∈ s, z i := by
  simpa [sum_sub_distrib] using (sum_le_sum h :
    (∑ i ∈ s, d i) ≤ ∑ i ∈ s, (b/2-z i))

theorem pairBudget (b k x y u v : ℝ) (hx : x ≤ k*(b/2)-u)
    (hy : y ≤ k*(b/2)-v) (h : b*k-2 ≤ u+v) : x+y ≤ 2 := by linarith

theorem positiveSupports {ι : Type*} (s t : Finset ι) (d e : ι → ℝ)
    (hd : ∀ i ∈ s, 0 ≤ d i) (he : ∀ i ∈ t, 0 ≤ e i)
    (h : ∀ a ⊆ s, ∀ b ⊆ t, a.card=b.card →
        (∑ i ∈ a, d i) + (∑ i ∈ b, e i) ≤ 2) :
    (∑ i ∈ s, d i) ≤ 2 ∨ (∑ i ∈ t, e i) ≤ 2 := by
  rcases le_total s.card t.card with hst|hts
  · obtain ⟨u, hu, hc⟩ := exists_subset_card_eq hst
    have hn : 0 ≤ ∑ i ∈ u, e i := sum_nonneg fun i hi => he i (hu hi)
    exact Or.inl (le_trans (le_add_of_nonneg_right hn) (h s (Subset.refl _) u hu hc.symm))
  · obtain ⟨u, hu, hc⟩ := exists_subset_card_eq hts
    have hn : 0 ≤ ∑ i ∈ u, d i := sum_nonneg fun i hi => hd i (hu hi)
    exact Or.inr (le_trans (le_add_of_nonneg_left hn) (h u hu t (Subset.refl _) hc))

theorem boundedLoss (x b : ℝ) (hx : 0 ≤ x) (h : x ≤ b/2) :
    x^2 ≤ b*x/2 := by nlinarith [mul_le_mul_of_nonneg_right h hx]

theorem twoLossCounts (μ b x y : ℝ) (hm : 0 < μ)
    (hx : x*μ^2/4 ≤ b*μ/2) (hy : y*μ^2/4 ≤ b*μ/2) :
    x+y ≤ 4*b/μ := by
  rw [le_div_iff₀ hm]
  apply le_of_mul_le_mul_right _ hm
  linarith

-- NA18–20. The end faces are returned to the horizontal group before summation.
theorem denominatorMove (a b c : ℝ) (hb : 0 < b) (hc : 0 < c) :
    (a/c)/(b/c)=a/b := by field_simp

theorem horizontalEnlarge (J k u v d : ℝ) (h : J=u+k+v)
    (hu : -d ≤ u) (hv : -d ≤ v) : k-2*d ≤ J := by linarith

theorem eachColumn (J k L u v d : ℝ) (h : J=u+(k-L)+v)
    (hu : -d ≤ u) (hv : -d ≤ v) (hl : L ≤ 1) :
    k-2*d-1 ≤ J := by linarith

theorem sumColumns {ι : Type*} (s : Finset ι) (a b : ι → ℝ)
    (d : ℝ) (h : ∀ i ∈ s, a i-d ≤ b i) :
    (∑ i ∈ s, a i) - (s.card:ℝ)*d ≤ ∑ i ∈ s, b i := by
  simpa [sum_sub_distrib] using (sum_le_sum h :
       (∑ i ∈ s, (a i-d)) ≤ ∑ i ∈ s, b i)

theorem changeOrder (sum cond bare joint : ℝ) (h : joint=sum+cond-bare) :
    joint+bare=sum+cond := by linarith

theorem putBack (joint total score d L p s : ℝ)
    (h : joint=total+d-L) (ht : score-p*(2*s+1) ≤ total)
    (hd : -s ≤ d) (hl : L ≤ p+1) :
    score-p*(2*s+2)-s-1 ≤ joint := by linarith

theorem enlargeVertical (q b u d : ℝ) (h : b=q+u) (hu : -d ≤ u) :
    q-d ≤ b := by linarith

theorem addChamber (x y u v d : ℝ) (h : y-x=u-v)
    (hu : -d ≤ u) (hv : v ≤ 1) : x-d-1 ≤ y := by linarith

theorem capChange (x y u v w d : ℝ) (h : y-x=u-v+w)
    (hu : -d ≤ u) (hv : v ≤ 1) (hw : -d ≤ w) : x-2*d-1 ≤ y := by linarith

theorem dropOutside (N p q : ℝ) (hp : 0 < p) (hq : 0 < q) :
    (N/p)*(p/q)=N/q := by field_simp

theorem stripCount (b m p U : ℝ) : (b/2)*2*m*p*U=b*m*p*U := by ring

theorem maskCost (p l : ℝ) : p*l-(p-1)*l=l := by ring

theorem rankCost (z a r δ : ℝ) (hz : 0 < z)
    (h : δ ≤ a+r/z) : (δ-a)*z ≤ r := by
  rw [← le_div_iff₀ hz]
  linarith

-- NA21–31. The moved mirror is used only as a scalar test until v=0.
theorem shiftCoordinates (u w : ℝ) : (u-w)+(u+w)=2*u ∧
    (u-w)-(u+w)=-2*w := by constructor <;> ring

theorem returnTranslation (v : ℝ) :
    v/2-v/2=0 ∧ v/2+v/2=v := by constructor <;> ring

theorem diagonalGap (d H a B : ℝ) (hd : d=1/512)
    (hH : H ≤ d) (ha : a ≤ d) (hb : B ≤ d) :
    1/4 < 1/2-(1/16+H+B+a)-2*d := by linarith

theorem fourSlots (v x b a g : ℝ) (hv : 4*(x+b) ≤ v)
    (hg : g ≤ x) (ha : a=g/8) (hx : 0 < g) (hb : 0 ≤ b) :
    g/2 < v-x-b-a-2*(g/32) ∧ g/2 < g-a-2*(g/32) := by
  constructor <;> linarith

theorem twoAffine (P u w B : ℝ) :
    P-u*w*B=(P-u*B)+u*(B-w*B) := by ring

theorem twoAnchors (s b : ℝ) (hb : 0 < b) :
    let u := (b/2-s)/(b/4)
    let v := (s-b/4)/(b/4)
    u+v=1 ∧ u*(b/4)+v*(b/2)=s := by
  dsimp
  constructor <;> field_simp <;> ring

theorem removeAffine (a b s t u v x : ℝ) (h : a+b=1)
    (h' : a*s+b*t=x) :
    (u+v*x)-(a*(u+v*s)+b*(u+v*t))=0 := by
  linear_combination -u*h-v*h'

theorem twoSided (z t : ℝ) : z^2-(-t)^2=z^2-t^2 := by ring

theorem mirrorTarget (z r : ℝ) (hr : 0 < r) :
    z^2-r^2*(z/r)^2=0 := by field_simp; ring

theorem returnCharge (z : ℝ) (hz : 0 ≤ z) :
    2*z/(1+z^2) ≤ 2*z := by
  rw [div_le_iff₀ (by positivity : 0 < 1+z^2)]
  nlinarith [mul_nonneg hz (sq_nonneg z)]

theorem propagation (p z : ℝ) (hp : 0 < p) (hz : 4*z ≤ p) :
    1/2 ≤ 1-2*z/p := by
  rw [le_sub_comm, div_le_iff₀ hp]
  linarith

theorem doubledPower (θ x : ℝ) : (2*θ*x)/2=θ*x := by ring

theorem lens (D x y : ℝ) :
    x*(D-x)-y^2=(D/2)^2-((x-D/2)^2+y^2) := by ring

theorem taperLoss (C H : ℝ) (h : 0 ≤ C*H) (ht : C*H ≤ 1/4) :
    1/(1-C*H) ≤ 1+2*C*H := by
  rw [div_le_iff₀ (by linarith : 0 < 1-C*H)]
  nlinarith [mul_nonneg h (show 0 ≤ 1-2*C*H by linarith)]

theorem slitRatio (w t : ℝ) :
    (w+t)*(1-t*w)-(t-w)*(1+t*w)=2*w*(1-t^2) := by ring

theorem scaleBarrier (a p c U : ℝ) (hp : 0 < p) (h : 2*a*p^4 ≤ c*U) :
    a*p^3-c*U/p ≤ -a*p^3 := by
  rw [sub_le_comm, le_div_iff₀ hp]
  linarith

theorem binomialPeak (q : ℝ) (h : 1/2 ≤ q) :
    1-q ≤ q := by linarith

theorem scalarBalance (x g : ℝ) (hg : 0 < g) (h : 3*g ≤ x) :
    0 ≤ x/g-3 := by
  rw [sub_nonneg, le_div_iff₀ hg]
  linarith

-- Finite comparisons retained for the physical controls.
theorem maxwell : (4/3:ℝ)^3=64/27 := by norm_num

theorem conformal (p q u v : ℝ) :
    (p*u+q*v)*(p*u^3+q*v^3)-(p*u^2+q*v^2)^2 =
      p*q*u*v*(u-v)^2 := by ring

theorem twoModes (a b u v : ℝ) :
    (a+b)*(a*u^2+b*v^2)-(a*u+b*v)^2=a*b*(u-v)^2 := by ring

#print axioms spacing
#print axioms widenedColumn
#print axioms missingArm
#print axioms horizontalGap
#print axioms faceEnclosure
#print axioms exposedEdge
#print axioms countWalls
#print axioms shortHeat
#print axioms peelColumns
#print axioms jointScale
#print axioms localScale
#print axioms retainedFraction
#print axioms rebase
#print axioms rowProjection
#print axioms posteriorTail
#print axioms centreTail
#print axioms lowWindow
#print axioms shellEstimate
#print axioms sameKernel
#print axioms bayesStep
#print axioms ratioCancel
#print axioms firstCancellation
#print axioms columnStep
#print axioms manyFrames
#print axioms insertEndFaces
#print axioms localDensity
#print axioms shortScore
#print axioms lowSubset
#print axioms cannotFailBoth
#print axioms oneLowSide
#print axioms secondMomentBill
#print axioms twoSides
#print axioms rootRate
#print axioms expectedFailures
#print axioms failureMass
#print axioms lostScores
#print axioms lossOnSupport
#print axioms pairBudget
#print axioms positiveSupports
#print axioms boundedLoss
#print axioms twoLossCounts
#print axioms denominatorMove
#print axioms horizontalEnlarge
#print axioms eachColumn
#print axioms sumColumns
#print axioms changeOrder
#print axioms putBack
#print axioms enlargeVertical
#print axioms addChamber
#print axioms capChange
#print axioms dropOutside
#print axioms stripCount
#print axioms maskCost
#print axioms rankCost
#print axioms shiftCoordinates
#print axioms returnTranslation
#print axioms diagonalGap
#print axioms fourSlots
#print axioms twoAffine
#print axioms twoAnchors
#print axioms removeAffine
#print axioms twoSided
#print axioms mirrorTarget
#print axioms returnCharge
#print axioms propagation
#print axioms doubledPower
#print axioms lens
#print axioms taperLoss
#print axioms slitRatio
#print axioms scaleBarrier
#print axioms binomialPeak
#print axioms scalarBalance
#print axioms maxwell
#print axioms conformal
#print axioms twoModes

end Arc193
