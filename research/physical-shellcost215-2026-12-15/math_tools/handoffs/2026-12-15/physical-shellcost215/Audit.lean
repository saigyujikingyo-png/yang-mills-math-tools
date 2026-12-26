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
namespace Shellcost215

open Finset

def infod (xyz z xz yz : ℝ) : ℝ := xyz+z-xz-yz


theorem shellChain (fh f ef efh fc efc fcd efcd fcdh efcdh : ℝ)
    (hm : efcdh + fh = efh + fcdh) :
    infod efh f ef fh - infod efcd fc efc fcd =
    infod efc f ef fc + infod efcdh fcd efcd fcdh := by
  unfold infod
  linarith only [hm]

theorem positiveShell (x y z : ℝ) : x^2 ≤ x^2 + y^2 + z^2 := by
  nlinarith only [sq_nonneg y, sq_nonneg z]

theorem liftCancellation (u h v y : ℝ) (hv : v ≠ 0) :
    h*u - (y-(v*u+h/v))^2/2 =
    -(v*u)^2/2+y*(v*u)+ (-(h/v)^2/2+y*(h/v))-y^2/2 := by
  field_simp
  ring

theorem crossingOne (a b y g : ℝ) :
    g^2*a*b-(y-g*(a+b))^2/2 =
      -(y^2)/2-g^2*(a^2+b^2)/2 + g*y*a + g*y*b := by ring

theorem crossingSum {ι : Type*} (I : Finset ι) (a b y : ι → ℝ)
    (ha : ∑ i ∈ I, a i ^ 2 = 1) (hb : ∑ i ∈ I, b i ^ 2 = 1) (g : ℝ) :
    ∑ i ∈ I, (g^2*a i*b i-(y i-g*(a i+b i))^2/2) =
      (∑ i ∈ I, (-(y i)^2/2 + g*y i*a i + g*y i*b i)) - g^2 := by
  have heq : ∀ i : ι, g^2*a i*b i-(y i-g*(a i+b i))^2/2 =
      (-(y i)^2/2 + g*y i*a i + g*y i*b i) - g^2/2*(a i^2+b i^2) := by
    intro i
    ring
  simp_rw [heq]
  have hs : ∑ i ∈ I, (a i^2+b i^2) = 2 := by
    rw [Finset.sum_add_distrib, ha, hb]
    norm_num
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, hs]
  ring

theorem twoStaple (b x u v : ℝ) :
    (b*(u+v) - 2*b*x)^2 ≤ (2*b^2)*((u-x)^2+(v-x)^2) := by
  nlinarith only [sq_nonneg (b*(u-v))]

theorem extraBound (c n b beta : ℝ) (hb : 0 < b) (hn : 0 < n) (hc : 0 ≤ c)
    (hp : 0 ≤ beta) (h : n*(1+beta) ≤ b) :
    c*n*beta^2/(b*(1+beta)) ≤ c := by
  apply (div_le_iff₀ (by positivity : 0 < b*(1+beta))).2
  have hh := mul_le_mul_of_nonneg_right h (by positivity : 0 ≤ 1 + beta)
  have hh' : n*beta^2 ≤ b*(1+beta) := by
    nlinarith only [hh,hn,mul_nonneg hn.le hp]
  linarith only [mul_le_mul_of_nonneg_left hh' hc]

theorem eraseDecomposition (x y l r xy lx ry lxr rxy lr rx : ℝ)
    (h₀ : lxr+x=lx+rx) (h₁ : rxy+y=ry+xy) :
    infod xy 0 x y = infod lr 0 l r + infod lxr l lx lr + infod rxy r rx ry := by
  unfold infod
  linarith only [h₀,h₁]

theorem mixedExactly (j jL jR jLR k kL kR : ℝ)
    (h : j=k+kL+kR) (hL : jL=jLR+kL) (hR : jR=kR) :
    j-jL-jR+jLR=k := by linarith only [h,hL,hR]

theorem shellGapLabel (I Y VK VKY U V Z : ℝ) (hm : VKY+Z=VK+Y)
    (h : I=U+V+Y-VKY) : I=U+V+Z-VK := by
  linarith only [hm,h]

theorem crossedCount (h w : ℕ) (hh : 3 ≤ h) (hw : 3 ≤ w) :
    2*(2*h+w-3)+(2*h+w-2)=6*h+3*w-8 := by omega


theorem reflectRadon (m a b c rho sigma gy de y d yd l j h al ze : ℝ)
    (h₀ : l=m+a+b+c-gy-de) (h₁ : j=2*m-rho-sigma) (h₂ : h=yd-y-d) :
    l-j/2-h =
       (a+rho/2-al-gy+y)+(c+sigma/2-ze-de+d)+(al+b+ze-yd) := by
  linarith only [h₀,h₁,h₂]

theorem reflectMass {ι : Type*} (I : Finset ι) (m a : ι → ℝ)
    (hm : ∑ i ∈ I, m i ^ 2 = 1) (ha : ∑ i ∈ I, a i ^ 2 = 1) :
    ∑ i ∈ I, m i*a i ≤ 1 := by
  have h : ∑ i ∈ I, 2*(m i*a i) ≤ ∑ i ∈ I, (m i ^ 2 + a i ^ 2) := by
    exact Finset.sum_le_sum fun i _ => by nlinarith only [sq_nonneg (m i-a i)]
  rw [← Finset.mul_sum, Finset.sum_add_distrib, hm, ha] at h
  linarith only [h]

theorem reflectMean (i j l d h : ℝ) (hi : i ≤ l) (hj : j ≤ l)
    (he : l=h+j/2-d) : i ≤ 2*h-2*d := by
  linarith only [hi,hj,he]

theorem reflectPoint (i j l h x y z a b c d : ℝ)
    (h₀ : l-j/2-h=x+y+z) (h₁ : l-i=a+b) (h₂ : l-j=c+d) :
    i-2*h=2*(x+y+z)-a-b-c-d := by
  linarith only [h₀,h₁,h₂]

theorem reflectTail (i h threshold t : ℝ)
    (hi : 2*threshold+10*t < i) (hh : h≤threshold) : t<(i-2*h)/10 := by
  linarith only [hi,hh]

theorem reflectWeights : (2:ℚ)/10*3+4/10=1 := by norm_num

theorem cappedDifferential (s : ℝ) (hs : 1 < s) :
    2/(1+s)*( (s^2-1)/(2*s)) - 1 - 2/(1+s)^2*((s^2-1)/(2*s))
       = -2/(1+s) := by
  have h : 0 < s := by linarith only [hs]
  field_simp
  ring

theorem cappedFisher (s : ℝ) (hs : 1 < s) :
    2/(1+s) - 2/(1+s)^2*((s^2-1)/(2*s)) = 1/s := by
  have h : 0 < s := by linarith only [hs]
  field_simp
  ring

theorem heatCoefficient (z s : ℝ) (hs : s^2 = 1+z) (hz : 0 < z) :
    - ((-z/(2*s^3))+(-z/(2*s^3)+3*z^2/(4*s^5)))/2
       = z*(4+z)/(8*s^5) := by
  have h : s ≠ 0 := by intro h0; rw [h0] at hs; nlinarith only [hs,hz]
  field_simp
  linear_combination 64*hs

theorem heatSquare (l h c p a : ℝ) (hl : 0<l) :
    h*c^2+2*p*c*a-l*a^2+l*(a-p/l*c)^2=(h+p^2/l)*c^2 := by
  field_simp
  ring

theorem heatPrice (z s : ℝ) (hs : s^2=1+z) (hz : 0<z) :
    1/s+(-z/(2*s^3))^2/(z*(4+z)/(8*s^5)) = (4+3*z)/((4+z)*s) := by
  have h : s ≠ 0 := by intro h0; rw [h0] at hs; nlinarith only [hs,hz]
  field_simp
  ring

theorem heatDamping (z s : ℝ) (hs : s^2=1+z) :
    ((4+z)*s)^2 - (4+3*z)^2 = z^3 := by
  linear_combination (4+z)^2*hs

theorem heatNeverAmplifies (z s : ℝ) (hs : s^2=1+z) (hp : 0<s) (hz : 0<z) :
    (4+3*z)/((4+z)*s) ≤ 1 := by
  apply (div_le_one (by positivity : 0 < (4+z)*s)).mpr
  nlinarith only [heatDamping z s hs,show 0 < z^3 by positivity,
      show 0 < (4+z)*s by positivity, hz]

theorem heatTail (z s : ℝ) (hp : 0<s) (hz : 0<z) :
    (4+3*z)/((4+z)*s) ≤ 3/s := by
  field_simp
  linarith

theorem heatBilinearScale (a b t s x y : ℝ) :
    ((t*a)*(s*b) + x*(t*s*y))^2 = t^2*s^2*(a*b+x*y)^2 := by ring

#print axioms shellChain
#print axioms positiveShell
#print axioms liftCancellation
#print axioms crossingOne
#print axioms crossingSum
#print axioms twoStaple
#print axioms extraBound
#print axioms eraseDecomposition
#print axioms mixedExactly
#print axioms shellGapLabel
#print axioms crossedCount
#print axioms reflectRadon
#print axioms reflectMass
#print axioms reflectMean
#print axioms reflectPoint
#print axioms reflectTail
#print axioms reflectWeights
#print axioms cappedDifferential
#print axioms cappedFisher
#print axioms heatCoefficient
#print axioms heatSquare
#print axioms heatPrice
#print axioms heatDamping
#print axioms heatNeverAmplifies
#print axioms heatTail
#print axioms heatBilinearScale

end Shellcost215
