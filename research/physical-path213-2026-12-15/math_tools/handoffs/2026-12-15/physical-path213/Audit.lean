import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/- Scalar checks only. The positive-operator and conditioning arguments are in the text. -/
noncomputable section
namespace Path213

open Finset

def infod (xyz z xz yz : ℝ) : ℝ := xyz+z-xz-yz

-- PA3. A,B are complete groups, X,Y the respective walls.
theorem innerReturn (abf ab xyf xy f af a bf b xf x yf y o : ℝ)
    (markov : abf - ab = xyf - xy) :
    infod abf f af bf =
    infod xyf f xf yf + infod ab o a b - infod xy o x y
    - infod af x a xf - infod bf y b yf := by
  unfold infod
  linarith



theorem dataProcessing (abf af bf f lbf lf lrf rf : ℝ) :
    infod abf f af bf =
      infod lrf f lf rf + infod abf lf af lbf + infod lbf rf lrf bf := by
  unfold infod
  ring

theorem wallCharge (j w m n x y z t b v : ℝ)
    (h : j=w+m-n-x-y-z-t) (hm : m ≤ b+2*v)
    (hn : -v ≤ n) (hx : -v ≤ x) (hy : -v ≤ y) (hz : -v ≤ z) (ht : -v ≤ t) :
    j ≤ w+b+7*v := by linarith

theorem shareBoth (ab lbr br la lr lar l o : ℝ) :
    infod ab o la br =
    infod ab lr lar lbr + infod lbr o l br + infod lar l la lr := by
  unfold infod
  ring

theorem rowShortening (j w t b v d e : ℝ)
    (h : j=w-d-e) (hw : w ≤ t+b+7*v) (hd : -v ≤ d) (he : -v ≤ e) :
    j ≤ t+b+9*v := by linarith

-- PA7. x is the old mouth. a is the traversed part. b is the new mouth.
theorem move (xaby xab aby ab sy s y z : ℝ) :
    infod xaby ab xab aby =
      infod xaby s xab sy + infod sy z s y - infod aby z ab y := by
  unfold infod
  ring

theorem movePrice (x b j m t h v : ℝ)
    (e : x=b+j-m) (hj : j ≤ t+h+9*v) (hm : -v ≤ m) :
    x ≤ b+t+h+10*v := by linarith

theorem rotate (abcd abc abd acd bcd ab ac ad bc bd cd a b c d o : ℝ) :
    infod abcd bd abd bcd - infod abcd ac abc acd =
    infod abc b ab bc + infod acd d ad cd + infod bd o b d -
    infod ac o a c - infod abd a ab ad - infod bcd c bc cd := by
  unfold infod
  ring

theorem switchPrice (x y j k a b c d J v w r : ℝ)
    (h : x-y=j+k+a-b-c-d) (hj : j ≤ w+J+9*v) (hk : k ≤ r+J+9*v)
    (ha : a ≤ J+2*v) (hb : -v ≤ b) (hc : -v ≤ c) (hd : -v ≤ d) :
    x ≤ y+w+r+3*J+23*v := by linarith

theorem menuBound (x y z l r p q s t J v : ℝ)
    (a : x ≤ y+p+q+3*J+23*v) (b : y ≤ z+s+J+10*v)
    (c : z ≤ l+t+J+10*v) (d : l ≤ r+2*v) :
    x ≤ r+(p+q+s+t)+5*J+45*v := by linarith

theorem menuError (w : ℝ) : 2*(8*w)+w+3*w+2*(9*w)+2*w=40*w := by ring

-- Coefficients at log marginals, the common R has been suppressed.
theorem twoHoles (xyhg hg xhg yhg xy xyh xyg h xh yh yg y : ℝ) :
    infod xyhg hg xhg yhg - infod xyhg xy xyh xyg =
      infod xyh h xh yh + infod xyg y xy yg -
      infod xhg h xh hg - infod yhg y yh yg := by
  unfold infod
  ring

theorem pairCharge (u d j k n t logJ logK v : ℝ)
    (h : u-d=j+k-n-t) (hj : j ≤ logJ+2*v) (hk : k ≤ logK+2*v)
    (hn : -v ≤ n) (ht : -v ≤ t) : u ≤ d+(logJ+logK)+6*v := by linarith

theorem sumLower {ι : Type} (s : Finset ι) (x y : ι → ℝ) (a : ℝ)
    (h : ∀ i ∈ s, a-y i ≤ x i) :
    (s.card:ℝ)*a - ∑ i ∈ s, y i ≤ ∑ i ∈ s, x i := by
  calc
    _ = ∑ i ∈ s, (a-y i) := by simp [sum_sub_distrib]
    _ ≤ _ := Finset.sum_le_sum h

theorem factorCount (m u c d p q v : ℝ) (h : d=p+q)
    (hp : (m-1)*(u-6*v)-c ≤ p) (hq : -(m-2)*v ≤ q) :
    (m-1)*u-c-(7*m-8)*v ≤ d := by
  nlinarith only [hp,hq,h]

theorem pairUnion (m v : ℝ) : (m-1)*4*v+(m-2)*v=(5*m-6)*v := by ring

-- Finite normalizations in PA17. The integral over g can be any finite measure.
theorem finiteAMGM {ι Ω : Type} (s : Finset ι) (t : Finset Ω)
    (w : ι → ℝ) (q : Ω → ι → ℝ) (μ : Ω → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hn : ∑ i ∈ s, w i = 1)
    (hq : ∀ g ∈ t, ∀ i ∈ s, 0 ≤ q g i)
    (hm : ∀ g ∈ t, 0 ≤ μ g)
    (hc : ∀ i ∈ s, ∑ g ∈ t, μ g * q g i ≤ 1) :
    ∑ g ∈ t, μ g * ∏ i ∈ s, (q g i) ^ (w i) ≤ 1 := by
  calc
    _ ≤ ∑ g ∈ t, μ g * ∑ i ∈ s, w i * q g i := by
      refine Finset.sum_le_sum ?_
      intro g hg
      exact mul_le_mul_of_nonneg_left
        (Real.geom_mean_le_arith_mean_weighted s w (q g) hw hn (hq g hg)) (hm g hg)
    _ = ∑ i ∈ s, w i * ∑ g ∈ t, μ g * q g i := by
      simp only [Finset.mul_sum]
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl
      intro i hi
      exact Finset.sum_congr rfl (fun g _ => by ring)
    _ ≤ ∑ i ∈ s, w i := by
      apply Finset.sum_le_sum
      intro i hi
      exact mul_le_of_le_one_right (hw i hi) (hc i hi)
    _ = 1 := hn

theorem missingCoordinate {ι : Type} (s : Finset ι) (a b : ι → ℝ) :
    ∑ i ∈ s, (a i + ((∑ j ∈ s, b j) - b i)) =
    ∑ i ∈ s, a i + ((s.card:ℝ)-1)*∑ j ∈ s, b j := by
  simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_const, nsmul_eq_mul]
  ring

theorem sumCertificate {ι Ω : Type} (s : Finset ι) (t : Finset Ω)
    (q : Ω → ι → ℝ) (w : ι → ℝ) (h : Ω → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i)
    (bound : ∀ j ∈ s, ∑ g ∈ t, q g j ≤ 1)
    (hpt : ∀ g ∈ t, h g ≤ ∑ j ∈ s, w j * q g j) :
    ∑ g ∈ t, h g ≤ ∑ j ∈ s, w j := by
  calc
    _ ≤ ∑ g ∈ t, ∑ j ∈ s, w j * q g j := Finset.sum_le_sum hpt
    _ = ∑ j ∈ s, w j * ∑ g ∈ t, q g j := by rw [Finset.sum_comm]; simp [Finset.mul_sum]
    _ ≤ _ := Finset.sum_le_sum fun j hj =>
      mul_le_of_le_one_right (hw j hj) (bound j hj)

theorem costLog (m w c v d eta : ℝ)
    (h : m*eta ≤ w+c+(7*m-8)*v-(m-1)*d) :
    (m-1)*d-c-(7*m-8)*v+m*eta ≤ w := by linarith

theorem errorEvents (p a e r f c : ℝ) (h : p ≤ a+e) (ha : a ≤ r+f)
    (he : e ≤ c) : p ≤ r+f+c := by linarith

theorem conditionalLoss (m q r t : ℝ) :
    (q-r) + (m-1)*(q-t)= m*q-r-(m-1)*t := by ring

theorem logLift (m p q t d : ℝ) :
    m*(q-p)+(d-(q-p)-(m-1)*(q-t)) = d+(m-1)*(t-p) := by ring

theorem expectationPrice (m d i u : ℝ) (h : d-i-(m-1)*u ≤ 0) :
    d ≤ i+(m-1)*u := by linarith

theorem thresholdLift (m d t v : ℝ)
    (h : d-t ≤ m*v) : d ≤ t+m*v := by linarith


theorem centralIdentity {ι : Type} (s : Finset ι) (p b : ι → ℝ) (z u : ℝ) :
    (((s.card:ℝ)-1)*z-∑ j ∈ s, p j) -
      (((s.card:ℝ)-1)*u-∑ j ∈ s, b j) =
      ((s.card:ℝ)-1)*(z-u) - ∑ j ∈ s, (p j-b j) := by
  rw [Finset.sum_sub_distrib]
  ring

theorem centerTail {ι : Type} (s : Finset ι) (h : 1 ≤ (s.card:ℝ))
    (w : ι → ℝ) (b v d : ℝ) (hd : d ≤ 0)
    (hw : ∀ i ∈ s, -(((s.card:ℝ)-1)*b+v) ≤ w i) :
    ((s.card:ℝ)-1)*d-∑ j ∈ s,w j ≤
      (s.card:ℝ)*((s.card:ℝ)-1)*b+s.card*v := by
  have a := Finset.sum_le_sum hw
  simp only [Finset.sum_const, nsmul_eq_mul] at a
  have c := mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.mpr h) hd
  linarith only [a,c]

theorem wallAttachments (xy yz x₀ y₀ y x w v : ℝ) :
    infod xy w x y - infod xy yz x₀ y₀ =
      infod y₀ w v y + infod x₀ v x yz := by
  unfold infod
  ring

theorem expectationSum (a b c d e f : ℝ)
    (h : a-b=c+d-e-f) (he : 0 ≤ e) (hf : 0 ≤ f) :
    a-c-d ≤ b := by linarith

theorem completeCut (m u c v d e : ℝ)
    (h : (m-1)*u-c-(7*m-8)*v ≤ d) (hd : d-e ≤ m*v) :
    (m-1)*u-c-(8*m-8)*v ≤ e := by linarith

theorem equalityAlphabet (m b : ℝ) :
    m*b-b=(m-1)*b := by ring

theorem linearDistinction (m b : ℝ) (hm : 2<m) (hb : 0<b) :
    b < (m-1)*b := by nlinarith

theorem pairOverlap (w b m t : ℝ)
    (h : m*w ≤ t-b) (hm : 0 < m) : w ≤ (t-b)/m := by
  rw [le_div_iff₀ hm]
  linarith

theorem limitMenu (p u x y a b v : ℝ) (h : p ≤ u+x*a+y*b+v)
    (ha : a=0) (hb : b=0) (hv : v=0) : p ≤ u := by
  simpa [ha,hb,hv] using h

theorem rareAlternative (p u q v : ℝ)
    (h : p ≤ u+2*q+v) : (p-u-v)/2 ≤ q := by linarith

theorem replicaNormalization {ι : Type} (s : Finset ι) (w : ι → ℝ)
    (q : ℝ) (h : ∑ i ∈ s,w i = 1) :
    ∑ i ∈ s, w i*q=q := by rw [← Finset.sum_mul,h,one_mul]

theorem stripFactor (l j h t : ℝ) (a : l ≤ j+t) (b : j ≤ h+t) :
    l ≤ h+2*t := by linarith


theorem fixedAlternative (p q ep t : ℝ)
    (h : 0 < t) (hh : p ≤ t*q*ep) (he : q*ep ≤ 1) :
    p ≤ t := by nlinarith

theorem firstError (p q e r c : ℝ) (h : p ≤ q+c*e) (hq : q ≤ 1-r) :
    r ≤ 1-p+c*e := by linarith

theorem groupSplit (g f mg mf all : ℝ) :
    all-mg-mf = (all-g-f)+(g-mg)+(f-mf) := by ring

theorem trimmedRatio (r s t v p : ℝ) (h : r=p-s-t)
    (hs : s ≤ v) (ht : t ≤ v) : p-2*v ≤ r := by linarith

theorem sharpNoise (n e : ℝ) (h : n ≠ 0) :
    ((1-e)*n+e)/n=(1-e)+e/n := by field_simp

theorem expense (q a b c h : ℝ) (h₁ : a-b ≤ q) (h₂ : q+c=h) (hc : 0 ≤ c) :
    a-b ≤ h := by linarith

theorem rowForces (p a b c : ℝ) (h : p-b ≤ a) (ha : 3*a/4 ≤ c) :
    3*(p-b)/4 ≤ c := by linarith

theorem massOdds (u d t s v : ℝ) (h : u=d+t-s) (hv : -v ≤ s) :
    u ≤ d+t+v := by linarith


-- PA34. lG, lH are the joint log densities in the row conditionals.
theorem rowColumnLedger {ι : Type} (s : Finset ι) (u v w c : ι → ℝ)
    (l lG lH t : ℝ) (hc : ∀ i ∈ s, u i=v i+w i-c i)
    (h : lG+lH-l=t) :
    (∑ i ∈ s, u i)-l =
      ((∑ i ∈ s, v i)-lG)+((∑ i ∈ s, w i)-lH)+t-∑ i ∈ s, c i := by
  rw [sum_congr (s₂ := s) rfl hc, sum_sub_distrib, sum_add_distrib]
  linarith

theorem payAcrossRows (m u v z t k e c d a b : ℝ)
    (h : (m-1)*u-c-(7*m-8)*e ≤ d)
    (h₁ : d=a+b+z-k) (h₂ : z≤v+t) (h₃ : t≤2*e)
    (h₄ : -m*e ≤ k) :
    (m-1)*u-v-c-(8*m-6)*e ≤ a+b := by linarith

theorem winningAxis (x y a b c d m : ℝ)
    (hx : (m-1)*x-y ≤ a+c) (hy : (m-1)*y-x ≤ b+d) :
    (m-2)*max x y ≤ max a b+max c d := by
  rcases le_total x y with h|h
  · rw [max_eq_right h]
    linarith [le_max_right a b, le_max_right c d]
  · rw [max_eq_left h]
    linarith [le_max_left a b, le_max_left c d]

theorem threeMouths (u z a b ab bc ac : ℝ) :
    2*u+z-ab-bc-ac =
    infod ab z a b + infod u b ab bc + infod u a ab ac := by
  unfold infod
  ring

theorem sixPrices (a b c d e f x : ℝ)
    (ha : a≤x) (hb : b≤x) (hc : c≤x) (hd : d≤x) (he : e≤x) (hf : f≤x) :
    a+b+c+(d+e+f)≤6*x := by linarith

theorem threeWindowCosts (m : ℝ) (h : m=3) :
    8*m-6=18 ∧ 6*m-4=14 ∧ 12*m-8=28 := by
  subst m
  norm_num

theorem exactTwoCuts (u z a c ab bc ac : ℝ) :
    2*u+z-ab-bc-ac =
    infod u z a bc + infod u z ab c - infod ac z a c := by
  unfold infod
  ring

theorem completeRow (d p q r a b e : ℝ)
    (hd : d=p+q-r) (ha : p≤a+2*e) (hb : q≤b+2*e) (hr : -e≤r) :
    d≤a+b+5*e := by linarith

theorem fourCompleteCuts (u v a b c d e f k r t : ℝ)
    (h : 2*u-v-k-18*t ≤ a+b) (hu : v≤u)
    (ha : a≤c+d+5*t) (hb : b≤e+f+5*t)
    (hc : c≤r) (hd : d≤r) (he : e≤r) (hf : f≤r) :
    u-k-28*t≤4*r := by linarith

theorem pairedOmissions {ι : Type} (S : Finset ι)
    (w : ι → ℝ) (d : ℝ)
    (h : ∀ i ∈ S, ∀ j ∈ S, i≠j → d<max (w i) (w j)) :
    (S.filter (fun i => w i≤d)).card ≤ 1 := by
  apply card_le_one.mpr
  intro i hi j hj
  have ai := mem_filter.mp hi
  have aj := mem_filter.mp hj
  by_contra hij
  exact (not_le.mpr (h i ai.1 j aj.1 hij)) (max_le ai.2 aj.2)

theorem perAxis (p e x y a b : ℝ)
    (hp : p≤4*x+4*y) (ha : x-e≤a) (hb : y-e≤b) :
    p/4-2*e≤a+b := by linarith

theorem menuAverage (k p s e : ℝ) (hk : 0<k)
    (h : (k-1)*p≤2*s+4*k*e) :
    (k-1)/(2*k)*p-2*e ≤ s/k := by
  field_simp
  linarith


theorem diameterSquare (x h p k r : ℝ) (hn : 0 < h) (hc : h*x^2≤p*r)
    (hk : r≤k) (hp : 0≤p) : x^2≤p*k/h :=
  (le_div_iff₀ hn).mpr (by rw [mul_comm]; exact hc.trans (mul_le_mul_of_nonneg_left hk hp))

theorem oneCutAtSquare (q p d e : ℝ)
    (h : p ≤ 8*q) (he : q-e≤d) : p/8-e ≤ d := by linarith

#print axioms innerReturn
#print axioms dataProcessing
#print axioms wallCharge
#print axioms shareBoth
#print axioms rowShortening
#print axioms move
#print axioms movePrice
#print axioms rotate
#print axioms switchPrice
#print axioms menuBound
#print axioms menuError
#print axioms twoHoles
#print axioms pairCharge
#print axioms sumLower
#print axioms factorCount
#print axioms pairUnion
#print axioms finiteAMGM
#print axioms missingCoordinate
#print axioms sumCertificate
#print axioms costLog
#print axioms errorEvents
#print axioms conditionalLoss
#print axioms logLift
#print axioms expectationPrice
#print axioms thresholdLift
#print axioms centralIdentity
#print axioms centerTail
#print axioms wallAttachments
#print axioms expectationSum
#print axioms completeCut
#print axioms equalityAlphabet
#print axioms linearDistinction
#print axioms pairOverlap
#print axioms limitMenu
#print axioms rareAlternative
#print axioms replicaNormalization
#print axioms stripFactor
#print axioms fixedAlternative
#print axioms firstError
#print axioms groupSplit
#print axioms trimmedRatio
#print axioms sharpNoise
#print axioms expense
#print axioms rowForces
#print axioms massOdds
#print axioms rowColumnLedger
#print axioms payAcrossRows
#print axioms winningAxis
#print axioms threeMouths
#print axioms sixPrices
#print axioms threeWindowCosts
#print axioms exactTwoCuts
#print axioms completeRow
#print axioms fourCompleteCuts
#print axioms pairedOmissions
#print axioms perAxis
#print axioms menuAverage
#print axioms diameterSquare
#print axioms oneCutAtSquare

end Path213
