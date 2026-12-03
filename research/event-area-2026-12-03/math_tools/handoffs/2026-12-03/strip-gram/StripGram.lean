import Std

namespace StripGram
open Std Lean.Grind

theorem sameSide (x y : Rat) : x^2-y^2-(x-y)^2=2*y*(x-y) := by grind

theorem squareTriangle (x y : Rat) : 2*(x^2+y^2)-(x-y)^2=(x+y)^2 := by grind

theorem crossingCost (x y s : Rat) (b : s ≤ x^2) (c : s ≤ y^2)
    (z : s ≤ -(x*y)) : 4*s ≤ x^2+y^2-2*x*y := by grind

theorem pathBudget (a b x y u v : Rat) (s : x+y ≤ u+2*a)
    (t : 4*a ≤ b) (d : v ≤ 2*(x+y)) : v ≤ 2*u+b := by grind

theorem shiftedVariation (c1 ck k v w : Rat) (a : 2*(1-ck) ≤ 4*w + 2*k*(1-c1))
    (e : w=k*v) : (1-ck)-k*(1-c1) ≤ 2*k*v := by grind

theorem traceDistance (c : Rat) : (2-2*c)*(2+2*c)=4*(1-c^2) := by grind

theorem sharpTest : ((1-(4/5:Rat)^4)/4-(1-4/5)/2)=119/2500 := by grind

theorem taylorExp : (39499309789:Rat)/10986328125>25/7 := by grind

theorem constant : (5:Rat)/16*(1-7/25)=9/40 := by grind

theorem softSign (x y s : Rat) (e : s^2=(x+y)^2*(x-y)^2) :
    s^2=(x^2-y^2)^2 := by grind

theorem recovery (a b l c u : Rat) (h : a ≤ b+c) (e : 2*b ≤ a) (f : c=l*u) :
    a ≤ 2*l*u := by grind

theorem kernelError (a b t u v : Rat) (x : a ≤ b+t) (y : t ≤ u+v) :
    a ≤ b+u+v := by grind

theorem interference (a b : Rat) : (a+b)^2-(a-b)^2=4*a*b := by grind

theorem eventLoss (a b p q : Rat) (y : p ≤ q) :
    a-b ≤ (a-p)+(q-b) := by grind

theorem regularizer (x y z : Rat) (g : 0 ≤ y) (a : z ≤ x) :
    z ≤ x+y := by grind

theorem tailSeries (a b c : Rat) (h : a=2*b+1) (p : c=2*b-1) :
    a*c=4*b^2-1 := by grind

theorem rawSign (h n k z : Rat) (e : h-n*k=z) (g : 0 ≤ z) :
    n*k ≤ h := by grind

theorem clipBound (s t d : Rat) (h : s ≤ t) (g : d ≤ s) : d ≤ t := by grind

def ra (x : Rat) := if 0 ≤ x then x else -x
def signedSq (x : Rat) := if 0 ≤ x then x^2 else -x^2

theorem raTriangle (x y z : Rat) :
    ra (x-z) ≤ ra (x-y)+ra (y-z) := by unfold ra; grind

theorem posDiff (x y : Rat) (hx : 0 ≤ x) (hy : 0 ≤ y) :
    (x-y)^2 ≤ 2*ra (x^2-y^2) := by
  unfold ra
  by_cases h : x ≤ y
  · have a := Rat.mul_nonneg (show 0 ≤ y-x by grind) (show 0 ≤ y+3*x by grind)
    grind
  · have a := Rat.mul_nonneg (show 0 ≤ x-y by grind) (show 0 ≤ x+3*y by grind)
    grind

theorem crossDiff (x y : Rat) (hx : 0 ≤ x) (hy : y ≤ 0) :
    (x+y)^2 ≤ 2*ra (x^2-y^2) := by
  have a := posDiff x (-y) hx (by grind)
  have e : (-y)^2=y^2 := by grind
  rw [e] at a
  grind

theorem twiceDistance (x y : Rat) :
    (x-y)^2 ≤ 2*ra (signedSq x-signedSq y) := by
  have s : 0 ≤ (x+y)^2 := OrderedRing.sq_nonneg
  have sx : 0 ≤ x^2 := OrderedRing.sq_nonneg
  have sy : 0 ≤ y^2 := OrderedRing.sq_nonneg
  by_cases hx : 0 ≤ x <;> by_cases hy : 0 ≤ y
  · simpa only [signedSq, if_pos hx, if_pos hy] using posDiff x y hx hy
  · simp only [signedSq, if_pos hx, if_neg hy]
    unfold ra
    grind
  · simp only [signedSq, if_neg hx, if_pos hy]
    unfold ra
    grind
  · simp only [signedSq, if_neg hx, if_neg hy]
    have z := posDiff (-y) (-x) (by grind) (by grind)
    have e : ((-y)^2-(-x)^2 : Rat) = -(x^2) - (-(y^2)) := by grind
    rw [e] at z
    grind

theorem stepCharge (x y : Rat) :
    2*ra (signedSq x-signedSq y) ≤ 2*ra (x^2-y^2)+(x-y)^2 := by
  have s : 0 ≤ (x-y)^2 := OrderedRing.sq_nonneg
  have sx : 0 ≤ x^2 := OrderedRing.sq_nonneg
  have sy : 0 ≤ y^2 := OrderedRing.sq_nonneg
  by_cases hx : 0 ≤ x <;> by_cases hy : 0 ≤ y
  · simp only [signedSq, if_pos hx, if_pos hy]
    grind
  · simp only [signedSq, if_pos hx, if_neg hy]
    have e := crossDiff x y hx (by grind)
    unfold ra at *
    grind
  · simp only [signedSq, if_neg hx, if_pos hy]
    have e := crossDiff y x hy (by grind)
    unfold ra at *
    grind
  · simp only [signedSq, if_neg hx, if_neg hy]
    unfold ra
    grind

def charge (x : Rat) : List Rat → Rat
  | [] => 0
  | y::l => 2*ra (x^2-y^2)+(x-y)^2+charge y l

def finish (x : Rat) : List Rat → Rat
  | [] => x
  | y::l => finish y l

theorem cover (x : Rat) (l : List Rat) :
    2*ra (signedSq x-signedSq (finish x l)) ≤ charge x l := by
  induction l generalizing x with
  | nil => simp only [finish, charge, ra]; grind
  | cons y l ih =>
    simp only [charge,finish]
    have a := stepCharge x y
    have b := ih y
    have c := raTriangle (signedSq x) (signedSq y) (signedSq (finish y l))
    grind

theorem finitePath (x : Rat) (l : List Rat) :
    (x-finish x l)^2 ≤ charge x l := by
  have t := twiceDistance x (finish x l)
  have u := cover x l
  grind

end StripGram
