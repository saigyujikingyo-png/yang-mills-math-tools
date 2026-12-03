import Std

namespace BandLoss
open Std Lean.Grind

theorem originTilt (x r : Rat) :
   (1-x)*(r-x)^2 - ((1-x)*(r-x))^2 = x*(1-x)*(r-x)^2 := by grind

theorem shiftedLoss (x : Rat) :
   (1-x)-(1-x)^2 = x*(1-x) := by grind

theorem geomGuard (y a : Rat) :
   2*(1+y^2-2*y*a)-(1-a)*(1+y)^2=(1+a)*(1-y)^2 := by grind

theorem combinedEnd (a t s : Rat) :
   4*a*t^4-(2*s+2)*(72/25)*t^2 =
   t^2*(4*a*t^2-(2*s+2)*(72/25)) := by grind

theorem shearDet (r s t b : Rat) :
    r*(t-2*b*s+b^2*r)-(s-b*r)^2=r*t-s^2 := by grind

theorem shearMoment (q a b c d t : Rat) :
   (q*c-d)-2*t*(q*b-c)+t^2*(q*a-b) =
   q*t^2*a-(t^2+2*t*q)*b+(2*t+q)*c-d := by grind

theorem gammaThree (y : Rat) :
   1-(1-y)*(4*y-1)^2 = y*(4*y-3)^2 := by grind

theorem gammaFive (y : Rat) :
   1-(1-y)*(16*y^2-12*y+1)^2=y*(16*y^2-20*y+5)^2 := by grind

theorem rankOne (p b d : Rat) :
   1-p-p*(b-1)*d^2 = 1-p*(1+(b-1)*d^2) := by grind

theorem signSplit (s z a : Rat) :
   1-(1-s)*a^2-(1+(z-1)*a^2)=(s-z)*a^2 := by grind

theorem denominator : (4 : Nat) + (9-4)*(9-1)^2 = 4*81 := by decide

theorem fiveStep : (10 : Nat)^2 * 3^5 < 25000 := by decide

theorem upTo1681 : (11 : Nat)^82 * 20 < 4^82 * 2^128 := by decide

theorem at2601 : (8 : Nat)^98 > 84 * 2^128 * 3^98 := by decide

theorem firstSlope : (13 : Nat)^4 < 1800 * 2^4 := by decide

theorem secondSlope : (22 : Nat)^4 > 10800 := by decide

theorem tiltMargin :
    (8 : Nat)*3600*2000 > 8*(2881+1)*2000 + 2881*3600 := by decide

theorem guard4_0 : (541528174344 : Nat) * 77070607 > 319367157^2 := by decide

theorem guard4_1 : (633276696147 : Nat) * 25790118 > 384271773^2 := by decide

theorem guard4_2 : (1088317709714 : Nat) * 9710064 > 468096176^2 := by decide

theorem guard6_0 : (638774670900 : Nat) * 133538645 > 213566915^2 := by decide

theorem guard6_1 : (427577062395 : Nat) * 47185779 > 219441085^2 := by decide

theorem guard6_2 : (322860757942 : Nat) * 25031157 > 236934996^2 := by decide

theorem guard6_3 : (1236070568745 : Nat) * 8608329 > 791340400^2 := by decide

end BandLoss
