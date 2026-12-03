import Std

namespace PhaseFilter
open Std Lean.Grind

theorem reflectedPlus (x y : Rat) :
    (x+y)^2=x^2+y^2+2*x*y := by grind

theorem reflectedMinus (x y : Rat) :
    (x-y)^2=x^2+y^2-2*x*y := by grind

theorem oddPair (v a b c : Rat) (ha : 0≤a) (hb : 0≤b) (hc : 0≤c) :
    v≤v+a+b+c := by grind

theorem cancelFullTwist (u v w x : Rat)
    (hu : -x≤u) (hv : 0≤v) (hw : 0≤w) : 0≤u+v+w+x := by grind

theorem neutral (a b c d e f g h : Rat)
    (b1 : b≤a) (b2 : c≤a) (b3 : d≤a) (b4 : e≤a)
    (b5 : f≤a) (b6 : g≤a) (b7 : h≤a) :
    a+b+c+d+e+f+g+h≤8*a := by grind

theorem capIdentity (x t : Rat) :
    x^2-4*t*(x-t)=(x-2*t)^2 := by grind

theorem reverse2 (x : Rat) :
    1-(2*x-x^2)=(1-x)^2 := by grind

theorem reverseMax (x : Rat) :
    4-27*x*(1-x)^2=(1-3*x)^2*(4-3*x) := by grind

theorem firstMoment (a b c d : Rat) :
    (2*a-b)*(2*c-d)=4*a*c-2*a*d-2*b*c+b*d := by grind

theorem gramTrial (u v f g r : Rat) :
    4*f-4*r+f-2*u*(2*g-f)+u^2*v=(5*f-4*r)-(2*u*(2*g-f)-u^2*v) := by grind

theorem capTrace (t x : Rat) :
    x^2-(2*t*x-t^2)=(x-t)^2 := by grind

theorem rowBudget (p z w e : Rat)
    (hb : w≤z) (hc : z-w≤e) :
    p+w≤p+z ∧ p+z≤p+w+e := by grind

theorem jointCost (a b : Rat) :
    a+b-2*a≤0 ∨ a+b-2*b≤0 := by grind

theorem dualMix (a b : Rat) : (a+b)-2*((1:Rat)/2*a+(1:Rat)/2*b)=0 := by grind

theorem mass (p t h : Rat) (a : 0≤t) (b : h≤p-t) :
    h≤p := by grind

theorem selectedCost (p t h : Rat) (a : p≤1) (b : 0≤h) (c : h≤p-t) :
    t≤1 := by grind

theorem localWitness (a b c e : Rat)
    (h : e<a-c) (q : a-b≤e) : 0<b-c := by grind

theorem foldGap (q u : Rat) :
    (1-u)^2-(1-q-u)^2=2*(1-u)*q-q^2 := by grind

theorem foldPolynomial (x u : Rat) :
    (1-x)^2*((1-2*u)*x^2+2*x-1)=(1-2*u)*x^4+4*u*x^3-(4+2*u)*x^2+4*x-1 := by grind

theorem antipodal (x : Rat) :
    x^2+x^4-2*x^3=x^2*(1-x)^2 := by grind

theorem spectatorEight : (4:Rat)*7/64+8/64=9/16 := by grind

end PhaseFilter
