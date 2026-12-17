import Std

/- Finite algebra for TREE and MESH. No assertion here concerns an infinite-volume
   limit, a Wilson gap, a tree geometry or a differential identity on a group. -/
namespace Cut169
open Std Lean.Grind
attribute [local instance] Semiring.natCast Ring.intCast

variable {R : Type} [CommRing R] [LE R] [LT R] [LawfulOrderLT R]
  [IsLinearOrder R] [OrderedRing R]

/-- The quadratic bound in CT2, applied at a ≤ 6 β.
    Its positive root is exp(-asinh(1/(4β))). -/
theorem sphereBound (a beta u : R)
    (ha : a ≤ 6*beta) (hu : u^2 ≤ 1)
    (hibp : 3*u ≤ a*(1-u^2)) :
    u + 2*beta*u^2 ≤ 2*beta := by
  have h := OrderedRing.mul_nonneg (show 0 ≤ 6*beta-a by grind)
    (show 0 ≤ 1-u^2 by grind)
  grind

/-- The one-step integral of (p-q)^2/q in CT6, after clearing denominators.
    Here a and b are signed deviations from the same density one. -/
theorem likelihood (a b s : R) (ha : -s ≤ a) (ha' : a ≤ s)
    (hb : -s ≤ b) (hb' : b ≤ s) (hs : s ≤ 1) :
    (1-s)*(a-b)^2 ≤ 4*s^2*(1+b) := by
  have h₁ := OrderedRing.mul_nonneg (show 0 ≤ 2*s-(a-b) by grind)
                                  (show 0 ≤ 2*s+(a-b) by grind)
  have h₂ := OrderedRing.mul_nonneg (show 0 ≤ 1-s by grind) h₁
  have h₃ := OrderedRing.mul_nonneg (OrderedRing.sq_nonneg (a := s))
                                  (show 0 ≤ b+s by grind)
  grind

def twiceMixed : List (R × R) → R
  | [] => 0
  | (x,y) :: t => 2*x*y + twiceMixed t

def bothSquares : List (R × R) → R
  | [] => 0
  | (x,y) :: t => x^2 + y^2 + bothSquares t

/-- CT19 for any list of paired Schur entries, x=aᵢAᵢⱼ and y=aⱼAⱼᵢ. -/
theorem schur (l : List (R × R)) : twiceMixed l ≤ bothSquares l := by
  induction l with
  | nil => simp [twiceMixed, bothSquares]
  | cons p t ih =>
    have hs := OrderedRing.sq_nonneg (a := p.1 - p.2)
    simp only [twiceMixed, bothSquares]
    grind

/-- CT8 after multiplying by the number n of disjoint translates. -/
theorem translateCost (n e m d : R)
    (h : n*d ≤ (1+(n-1)*e)*m) :
    n*(m-d) ≥ (n-1)*(1-e)*m := by grind

/-- CT9 in each direction. Total derivative cost is unchanged. -/
theorem variationalCost (core newPart defect mass energy observed : R)
    (h : newPart ≤ defect*mass)
    (ho : observed = core + newPart) :
    energy + mass - core - defect*mass ≤ energy + mass - observed := by grind

/-- CT15: the positive mass forces the two unpaid errors to cover
    the residual, even when a third term was already paid. -/
theorem budget (target error charge J miss localCost : R)
    (he : 0 ≤ target - error)
    (h : target ≤ error + charge)
    (hs : charge^2 ≤ J*(miss+localCost)) :
    (target-error)^2 - J*localCost ≤ J*miss := by
  have h₀ := OrderedRing.mul_nonneg (show 0 ≤ charge-(target-error) by grind)
                                  (show 0 ≤ charge+(target-error) by grind)
  grind

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
/-- CT31: V E_min = 1 + rho, mass E_min = 1 and V a = V - mass. -/
theorem minimizerRatio (volume energy rho mass a : R)
    (h₁ : volume*energy = 1+rho) (h₂ : mass*energy = 1)
    (h₃ : volume*a = volume-mass) :
    (1+rho)*a = rho := by
  have h₄ : volume*energy*a = volume*energy-mass*energy := by
    grind
  grind

/-- CT41 after conjugation on the half sphere. -/
theorem reverseCap (a x : R) (ha : 8 ≤ a) (h : -1 ≤ x) (h' : 2*x ≤ 1) :
    6*a*x-a^2*(1-x^2) ≤ -3*a := by
  have h₁ := OrderedRing.mul_nonneg (show 0 ≤ 1+x by grind)
                                    (show 0 ≤ 1-x by grind)
  have h₂ := OrderedRing.mul_nonneg (show 0 ≤ a-8 by grind) h₁
  have h₃ := OrderedRing.mul_nonneg (show 0 ≤ 1-2*x by grind)
                                    (show 0 ≤ 5+4*x by grind)
  have h₄ := OrderedRing.mul_nonneg (show 0 ≤ a by grind)
    (show 0 ≤ a*(1-x^2)-6*x-3 by grind)
  grind

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
/-- Ordered-pair subtraction before normalization in CT45. -/
theorem subtractSwap (retained swapped : R) :
    retained-swapped-swapped+retained = 2*(retained-swapped) := by grind

/-- Threshold arithmetic in CT5--6. -/
theorem thresholds :
    2*(24:Rat)/16 = 3 ∧ 2*(48:Rat)/32 = 3 ∧ 2*(32:Rat)/32 = 2 ∧
    8*((1:Rat)/2)/4 = 1 ∧ 2*(6:Rat)/4 = 3 := by decide +kernel

#print axioms sphereBound
#print axioms likelihood
#print axioms schur
#print axioms translateCost
#print axioms variationalCost
#print axioms budget
#print axioms minimizerRatio
#print axioms reverseCap
#print axioms subtractSwap
#print axioms thresholds
end Cut169

