import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Data.Real.Basic

/- Finite scalar audits for TF1–30. No physical hypotheses are axioms. -/
noncomputable section
namespace Transfer178

theorem exponentOne (a:ℝ) : (a^2)^4 = a^8 := by ring
theorem exponentTwo (a:ℝ) : (a^4)^2*a^2 = a^10 := by ring
theorem threshold (x t:ℝ) (h : (2+x)*t^8=1) : (1+x)*t^8 ≤ 1 := by
  nlinarith [show 0 ≤ t^8 from sq_nonneg (t^4) |>.trans_eq (by ring)]
theorem crowd (r t:ℝ) (hr:0≤r) (h:r≤t) : r^2≤t^2 := by nlinarith
theorem vote : 9+9 > (16:ℕ) := by norm_num
theorem exclude : 2*4 = (8:ℕ) := by norm_num
theorem largeGroups : 1024 = 128*(8:ℕ) := by norm_num
theorem transfer (a x:ℝ) : 1+a^2-2*a*x=1-x^2+(a-x)^2 := by ring
theorem sine (t:ℝ) (h:0≤t) (g:t≤2) : t/2≤1-(1-t/2)^2 := by nlinarith
theorem ramp (a b:ℝ) : (a+b)^2≤2*(a^2+b^2) := by nlinarith [sq_nonneg (a-b)]
theorem tents (a b:ℝ) (h:1≤a+b) : (1-a) + (1-b)≤1 := by linarith
theorem weightedTrace (x t:ℝ) (hu:t≤1) (hx:0≤x) : t*x≤x := by nlinarith
theorem error (a b c:ℝ) : 2*a*b+2*a*c≤2*a^2+b^2+c^2 := by
  nlinarith [sq_nonneg (a-b), sq_nonneg (a-c)]
theorem secant (n:ℕ) : 3*(n:ℝ) ≤ (n:ℝ)^2 + 2 := by
  rcases n with _|n
  · norm_num
  rcases n with _|n
  · norm_num
  push_cast
  nlinarith [show (0:ℝ)≤n by positivity]
theorem envelope (n t:ℝ) (h:3*n≤n^2+2) (hl:0≤t) (hu:t≤1) :
    3*n*t ≤ n^2*t+2 := by nlinarith [mul_le_mul_of_nonneg_right h hl]
theorem generalEnvelope (a b t:ℝ) (h:a≤b) (hb:0≤b) (hl:0≤t) (hu:t≤1) :
    a*t≤b := by nlinarith
theorem dual (d b n p t c:ℝ) (hd:0<d) (h:d*n≤p+d*b) (hb:0≤b)
    (hl:0≤t) (hu:t≤1) (hc:p*t≤c) : d*n*t ≤ c+d*b := by
  nlinarith [mul_le_mul_of_nonneg_right h hl, mul_nonneg (mul_nonneg hd.le hb) (sub_nonneg.mpr hu)]
theorem quadraticLimit (v:ℝ) : (1+2*(3/4-v))/3=5/6-2*v/3 := by ring
theorem cubicLimit (v:ℝ) : (1+6*(3/4-v))/7=11/14-6*v/7 := by ring
theorem fourthLimit (v:ℝ) : (1+14*(3/4-v))/15=23/30-14*v/15 := by ring
theorem tightCost : (2:ℝ)/3+2^2/12=1 := by norm_num
theorem tightScore : (2:ℝ)/3+2/12=5/6 := by norm_num
theorem tightPart : (2:ℝ)/3+1/12=3/4 := by norm_num
theorem tightRest : (1:ℝ)-(2/3+2/12)=1/6 := by norm_num

end Transfer178
#print axioms Transfer178.exponentOne
#print axioms Transfer178.exponentTwo
#print axioms Transfer178.threshold
#print axioms Transfer178.crowd
#print axioms Transfer178.vote
#print axioms Transfer178.exclude
#print axioms Transfer178.largeGroups
#print axioms Transfer178.transfer
#print axioms Transfer178.sine
#print axioms Transfer178.ramp
#print axioms Transfer178.tents
#print axioms Transfer178.weightedTrace
#print axioms Transfer178.error
#print axioms Transfer178.secant
#print axioms Transfer178.envelope
#print axioms Transfer178.generalEnvelope
#print axioms Transfer178.dual
#print axioms Transfer178.quadraticLimit
#print axioms Transfer178.cubicLimit
#print axioms Transfer178.fourthLimit
#print axioms Transfer178.tightCost
#print axioms Transfer178.tightScore
#print axioms Transfer178.tightPart
#print axioms Transfer178.tightRest
