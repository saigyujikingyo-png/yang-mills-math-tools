import Std

namespace EndpointCovariance
open Std Lean.Grind

theorem totalCross (raw a b : Rat) :
    (raw-a)-b=raw-(a+b) := by grind
theorem centeredCross (n b d : Rat) :
    n-b*d=(n-d)+(1-b)*d := by grind
theorem replicaDiff (f h f' h' : Rat) :
    (f-f')*(h-h')=f*h+f'*h'-f*h'-f'*h := by grind
theorem twoWordCost (s a b : Rat) :
    (s-a-b)^2=s^2-2*s*a-2*s*b+a^2+2*a*b+b^2 := by grind
theorem threeLayers (e v : Rat) :
    9*v- (9-6*e)*v=6*e*v := by grind
theorem cutProjection (a b c d e k : Rat) :
    (a-b-(c-d)/2) - ((a-b+d-e+k-c)/2) = (a+e-b-k)/2 := by grind
theorem squaredRuler (x y q : Rat) :
    x^2-2*q*x*y+q^2*y^2=(x-q*y)^2 := by grind
theorem polynomialIdentity (w p q : Rat)
    (h:(1+w)*(p-1) = -2*w*(1-q)) :
    (1+w)*p-(1-w)=2*w*q := by grind
theorem additiveLaw (x n : Rat) (h:(1+x)*n=1) :
    (1+x)*(1-2*x*n)=1-x := by grind
theorem distinguishedWave : (1:Rat)/512-11/256+1/8=43/512 := by grind
theorem waveAtOne : (1:Rat)/256-11/64+1=213/256 := by grind
theorem responsePlus : (1:Rat)/1682*(1682/2835)+2/2835=1/945 := by grind
theorem responseMinus : (1:Rat)/1682*(1682/2835)-2/2835= -1/2835 := by grind
theorem risk : (15+25+1+4+2 : Nat)=47 := by decide

end EndpointCovariance
