import Std

namespace AngleBuffer
open Std Lean.Grind

theorem innovation (b z zc : Rat) :
    b^2-(2*z*b-z^2)-((b-zc)^2+(z-zc)^2) = 2*(b-zc)*(zc-z) := by grind

theorem oneCost (k c n : Rat) : n*c + (k-c) = k + (n-1)*c := by grind

theorem mixGram (a h n l c k : Rat) :
    a*h*((n-1)*c+k) - (a+(n-1)*h)*l^2 =
    (n-1)*h*(a*c-l^2)+a*(h*k-l^2) := by grind

theorem harmonic (a h n l c k : Rat)
    (ha : 0 ≤ a) (hh : 0 ≤ h) (hn : 1 ≤ n)
    (hc : l^2 ≤ a*c) (hk : l^2 ≤ h*k) :
    (a+(n-1)*h)*l^2 ≤ a*h*((n-1)*c+k) := by
  have z := mixGram a h n l c k
  have z1 : 0 ≤ (n-1)*h*(a*c-l^2) :=
    Rat.mul_nonneg (Rat.mul_nonneg (by grind) hh) (by grind)
  have z2 : 0 ≤ a*(h*k-l^2) := Rat.mul_nonneg ha (by grind)
  grind

theorem residual (l c : Rat) : l^2-c*(2*l-c)=(l-c)^2 := by grind

theorem compare (a x y n : Rat) :
    a*n*x*(a+(n-1)*y)-a*n*y*(a+(n-1)*x) = a^2*n*(x-y) := by grind

theorem torque (d c t n : Rat) :
    n*(d+c)-(n+t)*c=n*d-t*c := by grind

theorem tilted (s : Rat) :
    (1-s)^2+s*(1-s)=1-s := by grind

theorem pointwise (p : Rat) :
    2*(1+p^2)-(1+p)^2 = (1-p)^2 := by grind

theorem resolvent (p : Rat) :
    (1-p)^2+2*p = 1+p^2 := by grind

theorem cusp (p : Rat) :
    (1-p)*(2*p)*(p-1)=(1-p)^2*((1-p)-(1+p)) := by grind

theorem twoSided (x y a : Rat) (h : y ≤ 2*x) (hy : 0 ≤ y) (ha : 0 ≤ a) :
    -(a*x) ≤ a*(x-y) ∧ a*(x-y) ≤ a*x := by
  have z : 0 ≤ a*(2*x-y) := Rat.mul_nonneg ha (by grind)
  have w : 0 ≤ a*y := Rat.mul_nonneg ha hy
  grind

theorem thermalLine (u v w s : Rat) :
    (u+w)*(w*(1+2*s^2)-4*s*v+2*s^2*u) =
      (w*(u+w)-2*v^2)+2*(v-s*(u+w))^2 := by grind

theorem cycleModes (p t : Rat) :
    2*(1+p^2)-4*p*t = 2*(1-p)^2+4*p*(1-t) := by grind

theorem energyLeading : (3:Rat)-4*1+4=3 := by grind

theorem packet (p k t : Rat) :
    3*p*k-2*(k+t)=k*(3*p-2)-2*t := by grind

theorem shifted (x y z : Rat) : x-2*y+z+(y-z)=x-y := by grind

theorem tails : (2:Rat)*(1/50+22/4400)=1/20 := by grind

theorem coarse512 : 3396501176*292164 > 5866316^2 := by decide
theorem fine512 : 3410066051*1807973 > 2783544^2 := by decide
theorem coarse2048 : 3279330778*305412 > 7599141^2 := by decide
theorem fine2048 : 3293241464*3341293 > 8146585^2 := by decide
theorem rawEight :
    11*64*(208402460^2+166672389^2+186022954^2+350855073^2)
      < 40486236*4213706228941 := by decide
theorem rawTwelve :
    25*64*(124408255^2+122974590^2+91919895^2+307377526^2)
      < 52588179*4219693534338 := by decide

theorem inwardRescale (a u v : Rat) :
    u*v-a*v^2-(u-v)*v=(1-a)*v^2 := by grind

theorem inwardTrace (a g c j : Rat) :
    g*(a^2*(1-j)+j)-(c+(g-c)*j) = (1-j)*(a^2*g-c) := by grind

theorem inwardRatio (a r v w : Rat) :
    a*r^2*v-a*r*w = a*r*(r*v-w) := by grind

theorem twoCost (x y : Rat) :
    (x+y)*(x^2+y^2)-(x^3+y^3)=x*y*(x+y) := by grind

theorem scaleLoss (x y : Rat) :
    (x-y)^2*(x+y)^2=(x^2-y^2)^2 := by grind

theorem lagOne (x : Rat) :
    7*(1-x^5)-5*(1-x^7)=(1-x)^2*(2+4*x+6*x^2+8*x^3+10*x^4+5*x^5) := by grind

theorem lagLater (x y : Rat) :
    (1+x)*(1-y)-(1-y^2)=(x-y)*(1-y) := by grind

theorem coarseConstant : 450*14=1260*5 := by decide

end AngleBuffer
