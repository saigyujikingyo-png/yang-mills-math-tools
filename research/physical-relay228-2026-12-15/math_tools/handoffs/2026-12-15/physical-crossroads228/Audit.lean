import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.MeanInequalities
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/- 有限等式。条件律、紧群 Haar 与限序在正文证明。 -/
noncomputable section
namespace Crossroads228
open Finset
variable {ι κ : Type*}

theorem wallCount (j l : ℕ) : 8*j+8*l=8*(j+l) := by ring

theorem normalCount (j l : ℕ) :
    8*j+4+(8*l+4)=8*(j+(l+1)) := by ring

theorem pairedLength (j l i a b : ℕ) (hj : j=a+i) (hl : l+i=b) :
    j+l=a+b := by rw [hj, ← hl]; ring

theorem twoShoulders (n h : ℕ) : n+2*h+n=2*(n+h) := by ring

theorem angleWeights (x y : ℝ) :
    x/2+x/2+y=x+y := by ring

theorem bilinearCaps (s : Finset ι) (t : Finset κ) (u : ι → ℝ) (v : κ → ℝ) :
    (∑ i ∈ s, ∑ j ∈ t, u i*v j)=(∑ i ∈ s, u i)*(∑ j ∈ t, v j) := by
  simp_rw [← mul_sum, ← sum_mul]

theorem sharedCap (s : Finset ι) (u : ι → ℝ) :
    (∑ i ∈ s, ∑ j ∈ s, u i*u j)=(∑ i ∈ s, u i)^2 := by
  rw [bilinearCaps, pow_two]

theorem pairMass (m z r t : ℝ) (hz : 0 < z) (hr : 0 < r) (ht : 0 < t) :
    (m/z)/((r/z)*(t/z))=z*m/(r*t) := by field_simp

theorem capsRatio (z m r t : ℝ) :
    (z*m)^2/(r^2*t^2)=(z*m/(r*t))^2 := by rw [div_pow,mul_pow r]

theorem gramDifference (s : Finset ι) (u v : ι → ℝ) :
    ∑ i ∈ s, ∑ j ∈ s, (u i*v j-v i*u j)^2 =
      2*((∑ i ∈ s, (u i)^2)*(∑ j ∈ s, (v j)^2)-(∑ i ∈ s, u i*v i)^2) := by
  have expr : ∀ i j, (u i*v j-v i*u j)^2 =
      (u i)^2*(v j)^2+(v i)^2*(u j)^2-2*((u i*v i)*(u j*v j)) := by
    intro i j
    ring
  simp_rw [expr, sum_sub_distrib, sum_add_distrib, ← mul_sum]
  simp_rw [← sum_mul]
  ring

theorem gramBound (s : Finset ι) (u v : ι → ℝ) :
    (∑ i ∈ s, u i*v i)^2 ≤ (∑ i ∈ s, (u i)^2)*(∑ i ∈ s, (v i)^2) := by
  have hh := gramDifference s u v
  have h : 0 ≤ ∑ i ∈ s, ∑ j ∈ s, (u i*v j-v i*u j)^2 :=
    sum_nonneg fun _ _ => sum_nonneg fun _ _ => sq_nonneg _
  linarith

theorem gramLog (a l r : ℝ) (ha : 0 < a) (hl : 0 < l) (hr : 0 < r)
    (h : a^2 ≤ l*r) : Real.log a-(Real.log l+Real.log r)/2 ≤ 0 := by
  have hh := Real.log_le_log (pow_pos ha 2) h
  rw [Real.log_pow, Real.log_mul hl.ne' hr.ne'] at hh
  norm_num at hh
  linarith

theorem mixedChange (a l r x y z : ℝ) (ha : 0 < a) (hl : 0 < l) (hr : 0 < r)
    (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) :
    (Real.log a-(Real.log l+Real.log r)/2) =
    (Real.log (a*x)-(Real.log (l*y)+Real.log (r*z))/2) +
    ((Real.log y+Real.log z)/2-Real.log x) := by
  rw [Real.log_mul ha.ne' hx.ne',Real.log_mul hl.ne' hy.ne',Real.log_mul hr.ne' hz.ne']
  ring

theorem scoreUpper (z c a l r : ℝ) (hc : c ≤ 0)
    (h : z=c+(l+r)/2-a) : z ≤ (l+r)/2-a := by linarith

theorem pointCalibration (q a l r u v : ℝ) (h : q*a ≤ l*r)
    (hu : 0 ≤ u) (hv : 0 ≤ v) :
    q*a*(u*v) ≤ (l*u)*(r*v) := by
  have t := mul_le_mul_of_nonneg_right h (mul_nonneg hu hv)
  linarith

theorem scaledCauchy (s : Finset ι) (p f g : ι → ℝ) (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i*(f i*g i))^2 ≤
      (∑ i ∈ s, p i*(f i)^2)*(∑ i ∈ s, p i*(g i)^2) := by
  have h := gramBound s (fun i => Real.sqrt (p i)*f i) (fun i => Real.sqrt (p i)*g i)
  have e (a b : ι → ℝ) :
      ∑ i ∈ s, (Real.sqrt (p i)*a i)*(Real.sqrt (p i)*b i) =
        ∑ i ∈ s, p i*(a i*b i) := by
    refine sum_congr rfl ?_
    intro i hi
    rw [mul_mul_mul_comm, Real.mul_self_sqrt (hp i hi)]
  simp_rw [pow_two] at h ⊢
  rw [e f g,e f f,e g g] at h
  exact h

theorem averageTower (s : Finset ι) (t : Finset κ)
    (p : ι → ℝ) (k y : ι → κ → ℝ) :
    (∑ i ∈ s, p i*(∑ j ∈ t, k i j*y i j)) =
      ∑ i ∈ s, ∑ j ∈ t, (p i*k i j)*y i j := by
  simp_rw [mul_sum,mul_assoc]

theorem relabelOdds (p : ℝ) (hp : 0 < p) :
    p*((1-p)/p)=1-p := by field_simp

theorem tailOdds (v u t m : ℝ) (hv : 0 < v) (hu : 0 < u) (h : v*u*t ≤ m) :
    t ≤ m/(v*u) := by
  rw [le_div_iff₀ (mul_pos hv hu)]
  linarith

theorem flipZero (x : ℝ) (h : x = -x) : x=0 := by linarith

theorem endpointMeans (a b c : ℝ) :
    (a+b+c)-((a+b+c)+(a+b+c))/2=0 := by ring

theorem firstSlope (a b l r l' r' : ℝ) :
    ((a-(l+r)/2)+(b-(l'+r')/2))/2 =
    (a+b)/2-((l+l')/2+(r+r')/2)/2 := by ring

theorem slopeSquared (a u v : ℝ) :
    (a-u-v)^2+(u-v)^2 = a^2 + 2*(u^2-a*u)+2*(v^2-a*v) := by ring

theorem slopeProjection (s : Finset ι) (p a u v : ι → ℝ)
    (hu : ∑ i ∈ s, p i*((u i)^2-a i*u i) = 0)
    (hv : ∑ i ∈ s, p i*((v i)^2-a i*v i) = 0) :
    (∑ i ∈ s, p i*(a i-u i-v i)^2) + (∑ i ∈ s, p i*(u i-v i)^2) =
      ∑ i ∈ s, p i*(a i)^2 := by
  rw [← sum_add_distrib]
  have eq (i : ι) : p i*(a i-u i-v i)^2+p i*(u i-v i)^2 =
      p i*(a i)^2+2*(p i*((u i)^2-a i*u i))+2*(p i*((v i)^2-a i*v i)) := by ring
  simp_rw [eq,sum_add_distrib,← mul_sum]
  rw [hu,hv]
  ring

theorem signedCenter (a l r x y z : ℝ) :
    (l+r)/2-a = (x-(y+z)/2)+((l+y+(r+z))/2-(a+x)) := by ring

theorem varianceIdentity (m u : ℝ) (hm : 0 < m) :
    u/m^2 = 1+(u-m^2)/m^2 := by field_simp; ring

theorem dyadicLog (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    Real.log (a/b^2)=Real.log a-2*Real.log b := by
  rw [Real.log_div ha.ne' (pow_pos hb 2).ne', Real.log_pow]
  norm_num

theorem dyadicSum (n : ℕ) (f : ℕ → ℝ) :
    f 0 = (∑ i ∈ range n, 2^i*(f i-2*f (i+1)))+2^n*f n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, pow_succ]
    linarith

theorem dyadicScale (u a d : ℝ) (hu : 0 < u) (ha : a ≤ d^2/(8*u^2)) :
    u*a ≤ d^2/(8*u) := by
  calc
    u*a ≤ u*(d^2/(8*u^2)) := mul_le_mul_of_nonneg_left ha hu.le
    _ = _ := by field_simp

theorem signedRemainder (a l r e : ℝ)
    (ha : 0 ≤ a) (hl : 0 ≤ l) (hr : 0 ≤ r)
    (hea : a ≤ e) (hel : l ≤ e) (her : r ≤ e) :
    |(l+r)/2-a| ≤ e := by rw [abs_le]; constructor <;> linarith

theorem dyadicBudget (e d n : ℝ) (hn : 0 < n) (h : d^2 ≤ 8*n*e) :
    d^2/(8*n) ≤ e := by
  rw [div_le_iff₀ (by positivity : 0 < 8*n)]
  linarith

theorem signedFinite (z c m q r e : ℝ) (hc : c ≤ 0) (hr : |r| ≤ e)
    (h : z=c+m+q+r) : z ≤ m+q+e := by
  have b := (abs_le.mp hr).2
  linarith

theorem finiteAverage (s : Finset ι) (p z m q : ι → ℝ) (e : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (mass : ∑ i ∈ s, p i = 1)
    (hm : ∑ i ∈ s, p i * m i = 0) (h : ∀ i ∈ s, z i ≤ m i+q i+e) :
    (∑ i ∈ s, p i*z i) ≤ (∑ i ∈ s, p i*q i)+e := by
  have a := sum_le_sum (fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hp i hi))
  simp_rw [mul_add,sum_add_distrib,← sum_mul] at a
  rw [mass,hm] at a
  linarith

theorem fourPoint (p q h : ℝ) : p*h+q*h=(p+q)*h := by ring

theorem haarProjection (s : Finset ι) (p a b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i)
    (hab : ∑ i ∈ s, p i*(a i*b i) = ∑ i ∈ s, p i*(b i)^2) :
    ∑ i ∈ s, p i*(b i)^2 ≤ ∑ i ∈ s, p i*(a i)^2 := by
  have e (i : ι) (hi : i ∈ s) : 0 ≤ p i*(a i)^2 - 2*(p i*(a i*b i)) + p i*(b i)^2 := by
    rw [show p i*(a i)^2 - 2*(p i*(a i*b i)) + p i*(b i)^2 =
         p i*(a i-b i)^2 by ring]
    exact mul_nonneg (hp i hi) (sq_nonneg _)
  have q := sum_nonneg (s := s) (fun i hi => e i hi)
  rw [sum_add_distrib,sum_sub_distrib,← mul_sum,hab] at q
  linarith

theorem quarterMoment (x : ℝ) (h : x+x+x+x=1) : x=1/4 := by linarith

theorem siteCount (a y z : ℕ) : a*(2*y)*z=2*(a*y*z) := by ring

theorem sitesVariance (s : Finset ι) (x : ι → ℝ) (m : ℝ)
    (h : ∑ i ∈ s, x i=s.card*m) :
    (s.card:ℝ)*m^2 ≤ ∑ i ∈ s, (x i)^2 := by
  have e : 0 ≤ ∑ i ∈ s, ((x i)^2-2*m*x i+m^2) := by
    refine sum_nonneg fun i _ => ?_
    nlinarith [sq_nonneg (x i-m)]
  rw [sum_add_distrib,sum_sub_distrib,← mul_sum,h,sum_const,nsmul_eq_mul] at e
  linarith

theorem pointFloor (b d m : ℝ) (hd : 0 ≤ d) (hm : 1 ≤ m) :
    b^2*d/4 ≤ b^2*d*m^2/4 := by
  have e : 1 ≤ m^2 := by nlinarith
  nlinarith [mul_le_mul_of_nonneg_left e (mul_nonneg (sq_nonneg b) hd)]

theorem faceDefect (p q : ℝ) : 2-(p+q)=(1-p)+(1-q) := by ring

theorem goodFraction (s : Finset ι) (p z : ι → ℝ) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hz : ∀ i ∈ s, z i ≤ 2) :
    ∑ i ∈ s, (if z i < 1 then p i else 0) ≤ ∑ i ∈ s, p i*(2-z i) := by
  refine sum_le_sum fun i hi => ?_
  split_ifs with h
  · nlinarith [hp i hi]
  · exact mul_nonneg (hp i hi) (sub_nonneg.mpr (hz i hi))

theorem angularBudget (a b c : ℝ) (hb : 0 ≤ b) (ha : 1 ≤ a)
    (hc : -b/4 ≤ c) : b/4 ≤ b*a/2+c := by nlinarith

theorem gaugeErase (f g m n : ℝ) (h : f=g) : (f-m)-(g-n)=n-m := by linarith

theorem thermalUnits (a e k : ℝ) (ha : 0 < a) :
    (k*a)*(2/a*e)=2*k*e := by field_simp


theorem crossBudget (s : Finset ι) (p a b : ι → ℝ)
    (hp : ∀ i ∈ s, 0 < p i)
    (mp : ∑ i ∈ s, p i=1) (ma : ∑ i ∈ s, a i=1) (mb : ∑ i ∈ s, b i=1) :
    (∑ i ∈ s, a i*b i/p i) = 1 + ∑ i ∈ s, (a i-p i)*(b i-p i)/p i := by
  have eq : (∑ i ∈ s, (a i-p i)*(b i-p i)/p i) =
      ∑ i ∈ s, (a i*b i/p i-a i-b i+p i) := by
    refine sum_congr rfl fun i hi => ?_
    have h := hp i hi
    field_simp
    ring
  rw [eq,sum_add_distrib,sum_sub_distrib,sum_sub_distrib,ma,mb,mp]
  ring

theorem signedBit (x a b : ℝ) (h₁ : -1 < x) (h₂ : x < 1) :
    (1+a)*(1+b)/(2*(1+x))+(1-a)*(1-b)/(2*(1-x))-1 =
      (a-x)*(b-x)/(1-x^2) := by
  have h : 0 < 1+x := by linarith
  have k : 0 < 1-x := by linarith
  rw [show 1-x^2=(1+x)*(1-x) by ring]
  field_simp
  ring

theorem predictorMass (s : Finset ι) (u : ι → ℝ) (h : ℝ)
    (hh : 0 < h) (hm : ∑ i ∈ s, u i=h) :
    ∑ i ∈ s, u i/h=1 := by rw [← sum_div,hm,div_self hh.ne']

theorem revealPrice (x z g d a b c t : ℝ) (hx : 0 < x) (hz : 0 < z)
    (hg : 0 < g) (hd : 0 < d) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (ht : 0 < t) :
    (x*z/(g*d))/((x*c)*(z*t)/((g*a)*(d*b)))=a*b/(c*t) := by field_simp

theorem likelihood (s : Finset ι) (p q h : ι → ℝ) (z : ℝ)
    (hz : 0 < z) (he : ∀ i ∈ s, p i*z=q i*h i)
    (hh : ∀ i ∈ s, 0 < h i)
    (mp : ∑ i ∈ s, p i=1) (mq : ∑ i ∈ s, q i=1) :
    (∑ i ∈ s, p i/h i)=1/z ∧ (∑ i ∈ s, q i*h i)=z := by
  constructor
  · have eq : ∀ i ∈ s, p i/h i=q i/z := by
      intro i hi
      exact (div_eq_div_iff (hh i hi).ne' hz.ne').mpr (he i hi)
    rw [sum_congr rfl eq, ← sum_div, mq]
  · rw [sum_congr rfl (fun i hi => (he i hi).symm), ← sum_mul, mp, one_mul]

theorem optionalCrossing (s : Finset ι) (p e : ι → ℝ) (t : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (h : ∀ i ∈ s, t ≤ e i)
    (hb : ∑ i ∈ s, p i*e i ≤ 1) : t*(∑ i ∈ s, p i) ≤ 1 := by
  rw [mul_sum]
  refine le_trans (sum_le_sum ?_) hb
  intro i hi
  rw [mul_comm]
  exact mul_le_mul_of_nonneg_left (h i hi) (hp i hi)

theorem constantThree (a b c e : ℝ)
    (ha : |a| ≤ e) (hb : |b| ≤ e) (hc : |c| ≤ e) :
    |a+b-c| ≤ 3*e := by
  rw [abs_le] at *
  constructor <;> linarith

theorem wallRecords (r a : ℕ) : (2*r+6*r)*a=8*r*a := by ring


theorem unequalSlots (j l : ℕ) (he : Even (j+l)) :
    j ≠ l+1 := by
  obtain ⟨n, h⟩ := he
  omega

theorem slotsCount (l a : ℕ) : (l*4)*a=4*l*a := by ring

theorem probabilityLog (s : Finset ι) (p x : ι → ℝ) (z : ℝ)
    (hp : ∀ i ∈ s, 0 ≤ p i) (hx : ∀ i ∈ s, 0 < x i)
    (hz : 0 < z) (mass : ∑ i ∈ s, p i=1)
    (bar : ∑ i ∈ s, p i*x i=z) :
    ∑ i ∈ s, p i*Real.log (x i) ≤ Real.log z := by
  have one (i : ι) (hi : i ∈ s) :
      p i*Real.log (x i) - p i*Real.log z ≤ p i*x i/z-p i := by
    have h := Real.log_le_sub_one_of_pos (div_pos (hx i hi) hz)
    rw [Real.log_div (hx i hi).ne' hz.ne'] at h
    have r := mul_le_mul_of_nonneg_left h (hp i hi)
    rw [mul_sub,mul_sub,mul_one,← mul_div_assoc] at r
    exact r
  have h := sum_le_sum one
  rw [sum_sub_distrib,sum_sub_distrib,← sum_mul,← sum_div,mass,bar,div_self hz.ne'] at h
  linarith

theorem faceVariational (s : Finset ι) (p y f : ι → ℝ) (c : ℝ)
    (mass : ∑ i ∈ s, p i=1)
    (h : ∑ i ∈ s, p i*(y i+f i-c) ≤ 0) :
    (∑ i ∈ s, p i*f i) ≤ c-∑ i ∈ s, p i*y i := by
  simp_rw [mul_sub,mul_add,sum_sub_distrib,sum_add_distrib,← sum_mul] at h
  rw [mass] at h
  linarith

theorem tiltLower (u v a b m d : ℝ)
    (h : v ≤ a-b) (g : u ≥ -m-d*v) (hv : 0 ≤ d) :
    d*(b-a)-m ≤ u := by
  have y := mul_le_mul_of_nonneg_left h hv
  linarith

theorem bulkCost (s ε v z k : ℝ) (hs : s ≤ k*z) (hv : v ≤ ε)
    (h : 0 ≤ k) : k*(v-z) ≤ k*ε-s := by
  linarith [mul_le_mul_of_nonneg_left hv h]


theorem treeCorrection (s : Finset ι) (p y f : ι → ℝ) (n : ℝ)
    (h : ∑ i ∈ s, p i*y i*f i=n) :
    ∑ i ∈ s, p i*(y i*f i)=n := by
  simp_rw [← mul_assoc]
  exact h

theorem treeGain (s : Finset ι) (p y f : ι → ℝ) (n : ℝ) :
    (n-∑ i ∈ s, p i*y i) - (n-∑ i ∈ s, p i*(y i+f i)) =
      ∑ i ∈ s, p i*f i := by
  simp_rw [mul_add,sum_add_distrib]
  ring

theorem bestTree (s : Finset ι) (p f b : ι → ℝ)
    (h : ∀ i ∈ s, 0 < f i) (g : ∀ i ∈ s, 0 < b i)
    (j : (∑ i ∈ s, p i*Real.log (b i/f i)) ≤ 0) :
    ∑ i ∈ s, p i*Real.log (b i) ≤ ∑ i ∈ s, p i*Real.log (f i) := by
  have eq : (∑ i ∈ s, p i*Real.log (b i/f i)) =
      ∑ i ∈ s, p i*(Real.log (b i)-Real.log (f i)) := by
    refine sum_congr rfl ?_
    intro i hi
    rw [Real.log_div (g i hi).ne' (h i hi).ne']
  rw [eq] at j
  simp_rw [mul_sub,sum_sub_distrib] at j
  linarith

theorem sampleUpper (n p u r ε : ℝ) (hn : 0 ≤ n) (hp : p ≤ ε)
    (hu : u ≤ n*p+r) : u ≤ n*ε+r := by
  linarith [mul_le_mul_of_nonneg_left hp hn]

theorem samplePowers (D : ℝ) :
    Real.exp (D/16)*Real.exp (-D/8)=Real.exp (-D/16) := by
  rw [← Real.exp_add]
  congr 1
  ring

end Crossroads228
end

#print axioms Crossroads228.wallCount
#print axioms Crossroads228.normalCount
#print axioms Crossroads228.pairedLength
#print axioms Crossroads228.twoShoulders
#print axioms Crossroads228.angleWeights
#print axioms Crossroads228.bilinearCaps
#print axioms Crossroads228.sharedCap
#print axioms Crossroads228.pairMass
#print axioms Crossroads228.capsRatio
#print axioms Crossroads228.gramDifference
#print axioms Crossroads228.gramBound
#print axioms Crossroads228.gramLog
#print axioms Crossroads228.mixedChange
#print axioms Crossroads228.scoreUpper
#print axioms Crossroads228.pointCalibration
#print axioms Crossroads228.scaledCauchy
#print axioms Crossroads228.averageTower
#print axioms Crossroads228.relabelOdds
#print axioms Crossroads228.tailOdds
#print axioms Crossroads228.flipZero
#print axioms Crossroads228.endpointMeans
#print axioms Crossroads228.firstSlope
#print axioms Crossroads228.slopeSquared
#print axioms Crossroads228.slopeProjection
#print axioms Crossroads228.signedCenter
#print axioms Crossroads228.varianceIdentity
#print axioms Crossroads228.dyadicLog
#print axioms Crossroads228.dyadicSum
#print axioms Crossroads228.dyadicScale
#print axioms Crossroads228.signedRemainder
#print axioms Crossroads228.dyadicBudget
#print axioms Crossroads228.signedFinite
#print axioms Crossroads228.finiteAverage
#print axioms Crossroads228.fourPoint
#print axioms Crossroads228.haarProjection
#print axioms Crossroads228.quarterMoment
#print axioms Crossroads228.siteCount
#print axioms Crossroads228.sitesVariance
#print axioms Crossroads228.pointFloor
#print axioms Crossroads228.faceDefect
#print axioms Crossroads228.goodFraction
#print axioms Crossroads228.angularBudget
#print axioms Crossroads228.gaugeErase
#print axioms Crossroads228.thermalUnits
#print axioms Crossroads228.crossBudget
#print axioms Crossroads228.signedBit
#print axioms Crossroads228.predictorMass
#print axioms Crossroads228.revealPrice
#print axioms Crossroads228.likelihood
#print axioms Crossroads228.optionalCrossing
#print axioms Crossroads228.constantThree
#print axioms Crossroads228.wallRecords
#print axioms Crossroads228.unequalSlots
#print axioms Crossroads228.slotsCount
#print axioms Crossroads228.probabilityLog
#print axioms Crossroads228.faceVariational
#print axioms Crossroads228.tiltLower
#print axioms Crossroads228.bulkCost
#print axioms Crossroads228.treeCorrection
#print axioms Crossroads228.treeGain
#print axioms Crossroads228.bestTree
#print axioms Crossroads228.sampleUpper
#print axioms Crossroads228.samplePowers
