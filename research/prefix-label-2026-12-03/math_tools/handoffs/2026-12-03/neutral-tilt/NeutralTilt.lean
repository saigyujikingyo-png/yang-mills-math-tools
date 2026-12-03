import Std
namespace NeutralTilt
open Std Lean.Grind

theorem insertPositive (b u v : Rat) (h : 2*(b+u)=v) (p : 0≤v) :
    -b ≤ u := by grind

theorem insertNegative (b u v : Rat) (h : 2*(b-u)=v) (p : 0≤v) :
    u ≤ b := by grind

theorem deleteTwo (b u v : Rat) (l : -v ≤ u) (h : u ≤ v) (t : v ≤ b) :
    -b ≤ u ∧ u ≤ b := by grind

theorem pairRetain (a b c d t : Rat) (ht : 4*t=a+b+c+d)
    (ha : -a ≤ d) (hb : 0 ≤ b) (hc : 0 ≤ c) : 0 ≤ t := by grind

theorem eight (n a b c d e f g h : Rat) (s : n=a+b+c+d+e+f+g+h)
    (b1 : b ≤ a) (c1 : c ≤ a) (d1 : d ≤ a) (e1 : e ≤ a) (f1 : f ≤ a)
    (g1 : g ≤ a) (h1 : h ≤ a) : n ≤ 8*a := by grind

theorem twoAxis (a b c d e f g h : Rat) (bt : 0≤b) (cd : -c ≤ d)
    (ef : -e ≤ f) (gh : -g ≤ h) : a ≤ a+b+c+d+e+f+g+h := by grind

theorem rareSplit (i j x a : Rat) (r : i-j ≤ a) (t : j ≤ x) :
    i ≤ a+x := by grind

theorem shiftOrigin (p t r q d : Rat) (h : p-t=q*d) (w : r=p-d) :
    q*r=(q-1)*p+t := by grind

theorem midpoint (s r p : Rat) (h : 2*r=s+p) :
    p-r=r-s := by grind

theorem twoMoments (h v w : Rat) (e : w=(1+v)*h^2) :
    w-h^2=v*h^2 := by grind

theorem centered (x r : Rat) : (1-x)-r*(1-x*r)=1-r-x+x*r^2 := by grind

theorem bandRatio (x u r : Rat) (hr : r*u=x) :
    (1-x)-r*(1-u)=1-r := by grind

theorem conservation (x y : Rat) :
    (x-y)^2+(x+y)^2=2*(x^2+y^2) := by grind

theorem area (n c h : Rat) :
    2*(2*n+1)*(2*c*h^2)=4*c*(2*n+1)*h^2 := by grind

theorem firstHit (a v : Rat) (hv : v*(1-6*a)=12*a^2) :
    (1-12*a-2*v-2*(a+v))*(1-6*a)=(1-18*a)*(1-2*a) := by grind

theorem lip (k u v d : Rat) (h : 0 ≤ k) (g : u ≤ v+d) :
    k*u ≤ k*(v+d) := Rat.mul_le_mul_of_nonneg_left g h

end NeutralTilt
