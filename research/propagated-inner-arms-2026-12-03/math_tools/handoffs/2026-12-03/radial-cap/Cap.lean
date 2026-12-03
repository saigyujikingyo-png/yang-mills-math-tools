import Std
namespace RadialCap
open Std Lean.Grind
theorem cf : (1:Rat)/(2+1/(3+1/(4+1/5)))=68/157 ∧
  16*(68/157:Rat)^2>3 := by decide +kernel

theorem complete (b l u : Rat) :
 (b+2)*(8*b*(1-2*l*u+l^2)+16*l^2)-8*b*(b+2)+8*b^2*u^2 =
 8*((b+2)*l-b*u)^2 := by grind

theorem old_coeff (x w : Rat) :
  2*w*x-x^2-(w/2-1/16)=(x-1/4)*(2*w-x-1/4) := by grind

theorem new_bound (w : Rat) :
  2*(24-20*w^2)+48+128/2+128/4=192-40*w^2 := by grind

theorem old_ends : (2:Rat)*(24-16*(68/157)^2-2*(68/157)+1/4)+144 < 185 ∧
  (5/2:Rat)*(24-16*(68/157)^2-2*(68/157)+1/4)+48+256/5+512/25 <185 := by decide +kernel

theorem new_ends : (192:Rat)-40*(68/157)^2 <369/2 ∧
  (5/2:Rat)*(24-20*(68/157)^2)+48+256/5+512/25 <369/2 := by decide +kernel

theorem high : (136:Rat)-98/5+184/5+512/25 <369/2 ∧
  (136:Rat)+92/3+128/9 <369/2 := by decide +kernel

theorem ratios : (19:Rat)/486/(369/2)=19/89667 ∧
  (19:Rat)/89667/(1+19/89667)=19/89686 := by decide +kernel

theorem counts : 61*6≤369 ∧ 369<62*6 ∧ 30*12≤369 ∧ 369<31*12 := by decide +kernel
end RadialCap
