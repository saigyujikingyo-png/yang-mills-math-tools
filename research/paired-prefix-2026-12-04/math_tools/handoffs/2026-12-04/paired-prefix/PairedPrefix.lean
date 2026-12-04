import Std
namespace PairedPrefix
open Std Lean.Grind

theorem timeNorm (u v w c : Rat) :
    (w-c*v)-c*(v-c*u)=w-2*c*v+c^2*u := by grind
theorem wordAndWave (a b c d t z : Rat) :
    (d-t*b)-z*(c-t*a)=d-z*c-t*(b-z*a) := by grind
theorem costCross (a b d t : Rat) :
    (d-t*b)-t*(b-t*a)=d-2*t*b+t^2*a := by grind
theorem blockCross (a b c d l r : Rat) :
    l*(a*l+b*r)+r*(c*l+d*r)=a*l^2+(b+c)*l*r+d*r^2 := by grind
theorem affineOld (g a : Rat) : 2*g-g+(a-a)=g := by grind
theorem forkPrice (a b c : Rat) : a-4*b+4*c=a+2*(-2)*b+(-2)^2*c := by grind
theorem squaredContrast (a b : Rat) :
    (2*b-a)^2=a^2-4*a*b+4*b^2 := by grind
theorem orthogonalRemainder (a b t : Rat) :
    (a-t*b)^2=a^2-2*t*a*b+t^2*b^2 := by grind
theorem noDiagonal (a b c : Rat) :
    (a+b+c)^2-(a^2+b^2+c^2)=2*(a*b+b*c+c*a) := by grind
theorem exactGate (a b c h : Rat) :
    (a-b)^2-c*h=a*a+b*b-2*a*b-c*h := by grind
theorem squaredSource (c : Rat) : ((2*c)^2-c*(2*c))^2=4*c^4 := by grind
theorem frameCount : 2*32*32=2048 ∧ 2*32=64 ∧ 8*7=56 := by decide
end PairedPrefix
