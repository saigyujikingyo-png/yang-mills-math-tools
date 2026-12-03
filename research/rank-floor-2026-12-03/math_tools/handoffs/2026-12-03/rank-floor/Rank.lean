import Std

/- Scalar identities only. Probability, operator and symmetry proofs are in the notes. -/
namespace RankFloor
open Std Lean.Grind

theorem capacity_square (B D r x : Rat) :
    (B+r*x^2)*(D^2+r*B)-B*(D+r*x)^2=r*(B-D*x)^2 := by grind

theorem monotone_piece (a b x y r : Rat) :
    (b+r*x^2)*(a+r*y)^2-(b+r*y^2)*(a+r*x)^2 =
    r*(y-x)*(2*a*b+r*b*(x+y)-a^2*(x+y)-2*a*r*x*y) := by grind

theorem half_anchor (g t : Rat) :
    2*(1+g*t^2)-(1+g*t)=1-g/8+2*g*(t-1/4)^2 := by grind

theorem empty_cap : (1+2*(4/5 : Rat)^2)/(1+2*(4/5))^2=57/169 :=
  by decide +kernel

theorem triple_cap : (1 : Rat)/(3+169/57)=57/340 := by decide +kernel

theorem first_endpoint : (1+2*(4/5 : Rat)^2+3*(57/65)^2)/(1+2*(4/5)+3*(57/65))^2
    = 57/340 := by decide +kernel

theorem second_endpoint : (3+3*(57/65 : Rat)^2)/(3+3*(57/65))^2 < 57/340 :=
  by decide +kernel

theorem full_vs_missing (a b k : Rat) (hk : k=b-a^2) :
    b=a^2+k := by grind

theorem full_identity (a t h : Rat) :
    h-t*a=(h-a^2)+a*(a-t) := by grind

theorem schur_complete (a l : Rat) :
    a^2+2*a*l+l^2=(a+l)^2 := by grind

theorem rank_norm (a b c : Rat) :
    (a-b)^2/2+(a+b-2*c)^2/6 = a^2+b^2+c^2-(a+b+c)^2/3 := by grind

theorem rank_pair (a b c x y z : Rat) :
    (a-b)*(x-y)/2+(a+b-2*c)*(x+y-2*z)/6 =
    a*x+b*y+c*z-(a+b+c)*(x+y+z)/3 := by grind

theorem char_identity (m n : Rat) :
    2*((m+2*n)-(m-n))=3*(2*n) := by grind

theorem seam_probability : (7/32 : Rat)/(2*(1-7/32))=7/50 := by decide +kernel

theorem first_knot : ((4/5 : Rat)^2*2+2)/(2*(4/5)+2)^2=41/162 := by decide +kernel

theorem cycle_quarter : (1/2 : Rat)^2/2+(5/16)^2+(3/16)^2=33/128 :=
  by decide +kernel

theorem cycle_seven : (43/75 : Rat)^2/2+(43/120)^2+(41/600)^2=53537/180000 :=
  by decide +kernel

theorem cycle_check : (41/162 : Rat)<53537/180000 ∧ (53537/180000 : Rat)<3/10 :=
  by decide +kernel

theorem simple_trigger : (2527/8427 : Rat)<3/10 := by decide +kernel

theorem exact_new : (53509/196249 : Rat)<1105/3888 ∧ (1105/3888 : Rat)<551/1859 :=
  by decide +kernel

theorem false_match : (41/162 : Rat)<57/169 := by decide +kernel

theorem derivative_third : (1 : Rat)+9+18+6=34 ∧ (34 : Rat)<4^3 :=
  by decide +kernel

theorem rank_feature : (2 : Rat)*4^3*2^4=2^11 := by decide +kernel
theorem sign_feature : ((2 : Rat)*4^3)^3*2^12=2^33 := by decide +kernel
theorem haar_union : (3 : Rat)*2/12=1/2 := by decide +kernel
theorem tube : (1/4 : Rat)*(1/2)/12=1/96 := by decide +kernel
theorem residual : (1/4 : Rat)^2/96=1/1536 := by decide +kernel

end RankFloor
