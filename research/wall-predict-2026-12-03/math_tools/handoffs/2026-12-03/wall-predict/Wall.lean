import Std

/- Finite identities and rational margins. The conditional laws are proved in PROOF.md. -/
namespace Wall
open Std Lean.Grind

theorem signed_minor (a b c d : Rat) :
    (a+b)*(c+d)+(a-b)*(c-d)=2*(a*c+b*d) := by grind

theorem cross_minor (a b c d : Rat) :
    (a+b)*(c+d)-(a-b)*(c-d)=2*(a*d+b*c) := by grind

theorem center_sum (a b : Rat) :
    (1+a)*(1+b)+(1-a)*(1-b)=2*(1+a*b) := by grind

theorem center_diff (a b : Rat) :
    (1+a)*(1+b)-(1-a)*(1-b)=2*(a+b) := by grind

theorem opposite_parity (a b : Rat) :
    (a+b)*(1-a*b)-(a-b)*(1+a*b)=2*b*(1-a^2) := by grind

theorem parity_bad_unique (a b p : Rat) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hp : p ≤ 1) (h1 : a < b*p) (h2 : b < a*p) : False := by
  have h3 : b*p ≤ b := by simpa using Rat.mul_le_mul_of_nonneg_left hp hb
  have h4 : a*p ≤ a := by simpa using Rat.mul_le_mul_of_nonneg_left hp ha
  grind

theorem posterior_update (m u : Rat) :
    (m+u)^2*(1-m*u)+(m-u)^2*(1+m*u)
    =2*(m^2*(1-m^2*u^2)+u^2*(1-m^2)^2) := by grind

theorem posterior_remainder (m u : Rat) :
    (1-m^2*u^2)-(1-m^2)^2=m^2*((1-m^2)+(1-u^2)) := by grind

theorem tv_remainder (a r : Rat) :
    (r-1)^2*a-(1-a)*(r^2*a-1)=(r*a-1)^2 := by grind

theorem replica_moment (m s t : Rat) :
    4*m^2*s^2-4*m*s*t+t^2=(2*m*s-t)^2 := by grind

theorem pair_two (x y : Rat) :
    2*(x^2+y^2)-(x+y)^2=(x-y)^2 := by grind

theorem pair_four (x y : Rat) :
    8*(x^4+y^4)-(x+y)^4=(x-y)^2*(7*x^2+10*x*y+7*y^2) := by grind

theorem conditional_gap (d a b : Rat) :
    (d-a)^2+(d-b)^2-2*(d-(a+b)/2)^2=(a-b)^2/2 := by grind

theorem proj_disagreement (w b : Rat) :
    w*(w-b)-(w-b)^2=b*(w-b) := by grind

theorem contrast_bound (w b : Rat) :
    w^2-4*b*(w-b)=(w-2*b)^2 := by grind

theorem tangent_cost (w a : Rat) :
    w^2-(2*a*w-a^2)=(w-a)^2 := by grind

theorem pressure_cube : (106/100 : Rat)*12*7000=89040 := by decide +kernel
theorem margin_24 : (100000 : Rat)*21-89040*23=52080 := by decide +kernel
theorem margin_step : (100000 : Rat)-89040=10960 := by decide +kernel
theorem margin_n (n : Rat) :
    100000*(n-3)-89040*(n-1)=52080+10960*(n-24) := by grind
theorem small_argument : (12*4*8*7000*2 : Rat)/200000^2<1/2 := by decide +kernel
theorem purity4 : (1+(420/1000 : Rat)^2)/(1+420/1000)^2<583473007/1000000000 :=
  by decide +kernel
theorem purity6 : (1+(256/1000 : Rat)^2)/(1+256/1000)^2<675653956/1000000000 :=
  by decide +kernel
theorem factor4 : (420/1000 : Rat)^7<(188/400)^8 := by decide +kernel
theorem factor6 : (256/1000 : Rat)^7<(82/400)^6 := by decide +kernel

end Wall
