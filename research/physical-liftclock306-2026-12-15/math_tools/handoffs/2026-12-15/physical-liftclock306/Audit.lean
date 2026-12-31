import Mathlib.Analysis.SpecialFunctions.ExpDeriv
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

noncomputable section
namespace Liftclock306
open Real

/- Local comparisons. The geometry, spectral estimates and the Wilson
   measure calculations are inputs to these scalar steps. -/
theorem normPair (x y : ℝ) (h : x^2 + y^2 = 1) :
    ((1-x)^2+y^2)+((1+x)^2+y^2)=4 := by nlinarith

theorem chartGain (e r M : ℝ) (hm : 1 ≤ M) (hr : 1 ≤ r) (he : 0 ≤ e) :
    e + 2*e*M*r ≤ 3*e*r*M := by
  have h : 1 ≤ r*M := one_le_mul_of_one_le_of_one_le hr hm
  have : e ≤ e*(r*M) := by nlinarith
  linarith

theorem seamWeights (x M : ℝ) :
    (x+1)/M-x/M=1/M := by ring

theorem longOverlap (e r : ℝ) (hr : 0 < r) :
    (e*r^2)/r=e*r := by field_simp

theorem seamEndpoint (M : ℝ) (hm : 0 < M) :
    (1-M/M, M/M) = ((0:ℝ), 1) := by simp [hm.ne']

theorem windingFloor (a b : ℝ) (ha : a ≤ b) :
    3-a ≥ 3-b := by linarith

theorem windingMean (p m s : ℝ) (hm : 0 < m)
    (hp : s ≤ p * m) (h : 4*m ≤ s * (1:ℝ)) :
    4 ≤ p := by nlinarith

theorem entropyShift (a b : ℝ) :
    a^2/2 - (a-b)^2 ≤ b^2 := by nlinarith [sq_nonneg (a-2*b)]

theorem shiftedGaussian {vF vY ef ey a b : ℝ}
    (hv : vY-ey^2 ≤ vF-ef^2) (he : (a-ef)^2 ≤ b) :
    vF - (vY-ey^2) ≥ a^2/2-b := by
  nlinarith [sq_nonneg (a-2*ef)]

theorem jensenMeanCost {vF vY ef ey a b β L Z c : ℝ}
    (hv : vY-ey^2 ≤ vF-ef^2) (he : (a-ef)^2 ≤ b)
    (hβ : 0 < β) (hj : Z+L+β/2*(vF-(vY-ey^2)) ≤ c) :
    Z ≤ c-L-β/4*a^2+β/2*b := by
  linarith [mul_le_mul_of_nonneg_left (shiftedGaussian hv he) hβ.le]

theorem crossingAbsorb {β : ℝ} (x y : ℝ) (hβ : 0 < β) :
    x*y ≤ β/8*x^2+2*y^2/β := by
  field_simp
  nlinarith [sq_nonneg (β*x-4*y)]

theorem fixedVolume {β f d T L W J K R : ℝ} (hβ : 0 < β)
    (hdet : L - K ≤ f*d)
    (hlo : W ≤ L+R)
    (hz : T ≤ J-K-β/4*f^2+R) :
    T ≤ J-W-β/8*f^2+2*R+2*d^2/β := by
  linarith [crossingAbsorb f d hβ]


theorem resolventBudget {r v : ℝ} (hr : 1 ≤ r) (hv : 1 ≤ v) (h : v ≤ r^4) :
    v*(1+r^2/v)^2 ≤ 4*r^4 := by
  have hp : 0 < v := by linarith
  have ha : v*(1+r^2/v)^2 = v+2*r^2+r^4/v := by field_simp; ring
  have hb : r^4/v ≤ r^4 := div_le_self (by positivity) hv
  have hc : r^2 ≤ r^4 := by nlinarith [sq_nonneg (r^2-1)]
  linarith

theorem volumeSwitch (w : ℝ) (hw : 0 < w) :
    (1/4 : ℝ) - 28*w < 1/4 := by linarith

theorem simultaneousSlack (ν w r s a : ℝ) (hw : 8*w = ν-1/16)
    (hr : r=s+w) (hs : s=1/2-4*ν+3*w) (ha : a=1/4-3*ν/2+w) :
    r=1/4-28*w ∧ 2*a+3*ν=1/2+2*w ∧ s+4*ν=1/2+3*w ∧
    2*a-ν-s= -w := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem endpointBlock {s r : ℝ} (hr : r < 1/4) (hrs : s < r) :
    s+4*((1:ℝ)/16) < 1/2 := by linarith


theorem foldEnergy (ν w s a : ℝ)
    (hs : s = 1/2-4*ν+3*w) (ha : a=1/4-3*ν/2+w) :
    2*(-2*a+3*(a-ν)/2)-a+1/2= -2*w ∧
    1/2-s-4*ν= -3*w ∧ a-ν+a-s = -w := by
  constructor
  · linarith
  constructor <;> linarith

theorem gridDistance (R N : ℝ) :
    (1+R/N)^3 = 1+3*(R/N)+3*(R/N)^2+(R/N)^3 := by
  ring

theorem lateLoss {a w : ℝ} (ha : a=1/4-28*w) (hw : 0 < w) :
    -1+4*a+4*(w/20) < 0 ∧ -2+8*a+12*(w/20)<0 ∧
    -3+12*a+24*(w/20)<0 := by
  constructor
  · linarith
  constructor <;> linarith

theorem gaussTailScale {a r : ℝ} (hr : 0 < r)
    (h : a ≤ r) : a / r ≤ 1 := by
  exact (div_le_iff₀ hr).mpr (by simpa using h)

theorem logVolume (s : ℝ) (hs : 0 ≤ s) : Real.log (1+s) ≤ s := by
  linarith [Real.log_le_sub_one_of_pos (show (0:ℝ)<1+s by linarith)]


theorem logLift {n r s : ℝ} (hn : n=1) (hr : r= -23/16) (hs : s= -11/4) :
    -2*r-3*n = -1/8 ∧ -s-4*n= -5/4 ∧
    2*r-n-s+1= -1/8 := by
  constructor
  · linarith
  constructor <;> linarith

theorem logChart {r e d f : ℝ} (hr : r= -3/2) (he : e=3/5)
    (hd : d=r+7/4) (hf : f=4/5) :
    2*r+f+1 = -6/5 ∧ 1+r+e-d= -3/20 ∧
    2+2*r+e= -2/5 ∧ 1+r+d= -1/4 ∧ 2*d-f= -3/10 := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> linarith

theorem logTraceBudget {r d f : ℝ} (hr : r= -3/2)
    (hd : d=r+7/4) (hf : f=4/5) :
    4*r+2*f+1= -17/5 ∧ 4*r+5= -1 ∧
    6*r+2*d+2= -13/2 ∧ 8*r+4*d+2= -9 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> linarith

theorem logTilt {s e r : ℝ} (hs : s= -11/4)
    (he : e=3/5) (hr : r= -3/2) :
    s+e+r= -73/20 ∧ r-s-1=1/4 :=
  ⟨by linarith, by linarith⟩

#print axioms normPair
#print axioms chartGain
#print axioms seamWeights
#print axioms longOverlap
#print axioms seamEndpoint
#print axioms windingFloor
#print axioms windingMean
#print axioms entropyShift
#print axioms shiftedGaussian
#print axioms jensenMeanCost
#print axioms crossingAbsorb
#print axioms fixedVolume
#print axioms resolventBudget
#print axioms volumeSwitch
#print axioms simultaneousSlack
#print axioms endpointBlock
#print axioms foldEnergy
#print axioms gridDistance
#print axioms lateLoss
#print axioms gaussTailScale
#print axioms logVolume
#print axioms logLift
#print axioms logChart
#print axioms logTraceBudget
#print axioms logTilt

end Liftclock306
