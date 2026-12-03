import Std
namespace WallRefresh
open Std Lean.Grind

theorem product_loss (x y t : Rat) :
 (1-(1-t*x)*(1-t*y))-t*(1-(1-x)*(1-y))=t*(1-t)*x*y := by grind

theorem affinity (l h m : Rat) :
 (h+l)^2*m^2-4*l*h*((h+l)*m-h*l)=((h+l)*m-2*l*h)^2 := by grind

theorem chord (m M u g : Rat) (hh : m*M=1) :
 (M+m-2)*u-(M-m)*g=(u-1)^2+((u-m)*(M-u)-(M-m)*g) := by grind

theorem area (m M x y : Rat) :
 2*(x-m)*(M-y)= (x-m)*(M-y)+(y-m)*(M-x)-(M-m)*(y-x) := by grind

theorem mirror (l v m M a b : Rat) (hh : m*M=1) (hl : l*a=1) (hv : v*b=1) :
 l*v*(b-m)*(M-a)=(l-m)*(M-v) := by grind

theorem strip (l v m M a e : Rat) (hh : m*M=1) (hl : l*a=1) :
 l*v*e*(M-a)=(l-m)*M*v*e := by grind

theorem overlap (M L u e : Rat) :
 (M*L-2*u*e)+(M*L*u^2-2*u*e)-2*M*e^2*u
 - u*(2*M*L-4*e-2*M*e^2)=M*L*(u-1)^2 := by grind

theorem multiple (b : Rat) : 1-b^2=(1-b)+b*(1-b) := by grind

theorem probe (x y t : Rat) :
 (x-y)^2 - (2*t*(x-y)-t^2)=(x-y-t)^2 := by grind

theorem low :
 let q := 1-(246142134:Rat)/1000000000
 1-q^2 > 431698317/1000000000 ∧ q^2*(1-q^2)>245334880/1000000000 := by decide +kernel

theorem high :
 let q := 1-(189297977:Rat)/1000000000
 1-q^2 > 342762229/1000000000 ∧ q^2*(1-q^2)>225276283/1000000000 := by decide +kernel
end WallRefresh
