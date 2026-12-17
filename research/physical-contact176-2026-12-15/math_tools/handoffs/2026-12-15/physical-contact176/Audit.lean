import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Finite scalar audits for CT1–55. No physical hypotheses are axioms. -/
noncomputable section
namespace Contact176

theorem sourceBound (n m : ℝ) (hn : 2 ≤ n) (hm : m = 128*n) :
    m - 6*n - 1 - (n-1) > n+1 := by linarith

theorem twoSectors (n : ℝ) (h : 1 ≤ n) : 6*n+1 ≤ 8*n := by linarith

theorem fullCenter (n z x m : ℝ) (h : m = 128*n) (hn : 2 ≤ n)
    (hz : m - 2*n < z) (hx : m - 2*n < x) : m < x+z := by linarith

theorem weakCut (s z n : ℝ) (hz : 0 ≤ z) (hz' : z ≤ 1)
    (h : n < s+z) (h' : s+z < n+1) : n-1 < s ∧ s < n+1 :=
  ⟨by linarith, by linarith⟩

theorem genuineOne (n full fail : ℝ) (h : n ≤ full) (h' : fail ≤ n-1) :
    1 ≤ full - fail := by linarith

theorem minorityMax (n : ℝ) : (n + (n-1)) + 1 = 2*n := by ring

theorem absoluteRest (n m : ℝ) :
    m - (1+(m-2*n)-(n-1)) = 3*n-2 := by ring

theorem absoluteAnchor (n : ℝ) (h : 0 ≤ n) : 3*n - 2 < 4*n := by linarith

theorem secondCharge (n m : ℝ) (h : 1 ≤ n) :
    1 ≤ m-1-(m-2*n)-(n-1) := by linarith

theorem twoFifths (x y : ℝ) (h : x+y ≤ 1) (hx : 0 < 5*x-3) : 5*y-3 < 0 :=
  by linarith

theorem doseA (g a : ℝ) (h : g = a/2) : g-2*a = -3*a/2 := by linarith

theorem doseB (g a : ℝ) (h : g = a/2) : (g-a)/2 = -a/4 := by linarith

theorem chiA (a n : ℝ) (h : 12 ≤ n*a) : 1-3*n*a/4 ≤ -8 := by linarith

theorem chiB (a n : ℝ) (h : 16 ≤ n*a) : 1-n*a/4 ≤ -3 := by linarith

theorem covBound (p x y : ℝ) :
    p*x^2+y^2*p-2*p*x*y = p*(x-y)^2 := by ring

theorem disp (x y z : ℝ) (h : x^2+y^2 ≤ z) :
    (x+y)^2 ≤ 2*z := by nlinarith [sq_nonneg (x-y)]

theorem semigroup (s : ℝ) (h : 0 ≤ s) (h' : s ≤ 1) :
    (1-s)^2 ≤ 1-s := by nlinarith

theorem interpolation (p x y : ℝ) :
    (1-p)*x + p*y - x = p*(y-x) := by ring

theorem overlap (a b : ℝ) :
    a^2+b^2-2*a*b = (a-b)^2 := by ring

theorem exponentLoss (x y : ℝ) :
    (x^2-y^2)^2 - (x^2+y^2)*(x-y)^2 = 2*x*y*(x-y)^2 := by ring

theorem testVariance (p x y : ℝ) (h : 0 ≤ p) :
    0 ≤ p*(x-y)^2 := mul_nonneg h (sq_nonneg _)

theorem normCut (x y : ℝ) :
    2*(x*y) ≤ x^2+y^2 := by nlinarith [sq_nonneg (x-y)]

theorem twoRoot (p q x y : ℝ) :
    (x*q)^2+(y*p)^2 - 2*(p*q)*(x*y) = (x*q-y*p)^2 := by ring

theorem shortSchur (x y : ℝ) :
    (x/8+y/8)^2 ≤ (x^2+y^2)/32 := by nlinarith [sq_nonneg (x-y)]

theorem masked (z w b : ℝ) :
    (1/64+b^2/64)*(z^2+w^2)- (z/8+b*w/8)^2 = (b*z-w)^2/64 := by ring

theorem compressed (e : ℝ) (h : e ≤ 2) : 1/64+e/64 ≤ (3:ℝ)/64 := by linarith

theorem separation (k t : ℝ) (hk : 3/32 ≤ k) (ht : t ≤ 3/64) : t ≤ k/2 :=
  by linarith

theorem shortNumerator : (256:ℝ)/4/8 = 8 := by norm_num

theorem dualTilt (z w y : ℝ) :
    1-(z^2+w^2)/2+y^2+2*y*(z+w)+9*z*w/16 ≤ 1+17*y^2 := by
  nlinarith [sq_nonneg (z-w), sq_nonneg (z-8*y), sq_nonneg (w-8*y),
    sq_nonneg z, sq_nonneg w]

theorem centerTerm (p x y : ℝ) :
    p*(x-y)^2=p*x^2-2*(p*x)*y+p*y^2 := by ring

theorem pairedError (d v : ℝ) (h : v ≤ d) :
    -d/128 + 17*v/4096 ≤ -(15:ℝ)*d/4096 := by linarith

theorem powerGap (e D : ℝ) (h : 8192 < 15*D*e^2) :
    1-15*D*e^2/4096 < -1 := by linarith

theorem voteCover (s t : ℝ) (h : s+t ≤ 16) (h' : 8 < s) (h'' : 8 < t) :
    False := by linarith

theorem voteCost (x y e : ℝ) (hx : x ≤ 4*e) (hy : y ≤ 2*e) :
    x+y ≤ 6*e := by linarith

theorem dualYoung (y a d : ℝ) (h : y^2 ≤ d+y*a) :
    y^2 ≤ 2*d+a^2 := by nlinarith [sq_nonneg (y-a)]

theorem threeTerms (x y z : ℝ) :
    (x+y+z)^2 ≤ 3*(x^2+y^2+z^2) := by
  nlinarith [sq_nonneg (x-y),sq_nonneg (y-z),sq_nonneg (z-x)]

theorem hinge (x y : ℝ) (hx : 0 ≤ x) (h : y ≤ 1) :
    0 ≤ x*(1-y) := by nlinarith

theorem weightEquality (x y a b : ℝ) :
    x*a + y*b - (x-y)*a = y*(a+b) := by ring

theorem matchingTail (a b e t : ℝ) (h : b*t^2 ≤ e)
    (h' : 1/4 ≤ a+b) : (1/4-a)*t^2 ≤ e := by
  nlinarith [mul_le_mul_of_nonneg_right h' (sq_nonneg t)]

theorem orderTest (x y z : ℝ) (h : 0 ≤ x) (h' : y ≤ z) :
    x*(1-z) ≤ x*(1-y) := by nlinarith

end Contact176
end
#print axioms Contact176.sourceBound
#print axioms Contact176.twoSectors
#print axioms Contact176.fullCenter
#print axioms Contact176.weakCut
#print axioms Contact176.genuineOne
#print axioms Contact176.minorityMax
#print axioms Contact176.absoluteRest
#print axioms Contact176.absoluteAnchor
#print axioms Contact176.secondCharge
#print axioms Contact176.twoFifths
#print axioms Contact176.doseA
#print axioms Contact176.doseB
#print axioms Contact176.chiA
#print axioms Contact176.chiB
#print axioms Contact176.covBound
#print axioms Contact176.disp
#print axioms Contact176.semigroup
#print axioms Contact176.interpolation
#print axioms Contact176.overlap
#print axioms Contact176.exponentLoss
#print axioms Contact176.testVariance
#print axioms Contact176.normCut
#print axioms Contact176.twoRoot
#print axioms Contact176.shortSchur
#print axioms Contact176.masked
#print axioms Contact176.compressed
#print axioms Contact176.separation
#print axioms Contact176.shortNumerator
#print axioms Contact176.dualTilt
#print axioms Contact176.centerTerm
#print axioms Contact176.pairedError
#print axioms Contact176.powerGap
#print axioms Contact176.voteCover
#print axioms Contact176.voteCost
#print axioms Contact176.dualYoung
#print axioms Contact176.threeTerms
#print axioms Contact176.hinge
#print axioms Contact176.weightEquality
#print axioms Contact176.matchingTail
#print axioms Contact176.orderTest
