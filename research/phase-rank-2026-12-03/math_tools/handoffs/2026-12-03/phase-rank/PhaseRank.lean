import Std
namespace PhaseRank
open Std Lean.Grind

theorem column (i l m : Nat) (h : l < m*i) : l ≤ m*i := by omega
theorem later (f g r t u : Rat) (h : f ≤ r) (a : g ≤ t*u) :
    f+g ≤ t*u+r := by grind
theorem splitKeep (x y v : Rat) (h : x+y ≤ v) : x ≤ v-y := by grind
theorem dropping (x y z b : Rat) (a : x-y ≤ b) (h : y ≤ z) :
    x ≤ b+z := by grind
theorem emptyChild (a b c d k : Nat) (ha : a ≤ k) (hb : b ≤ k)
    (hc : c ≤ k) (hd : d ≤ k) (hz : a=0 ∨ b=0 ∨ c=0 ∨ d=0) :
    a+b+c+d ≤ 3*k := by omega
theorem zeroAndOne (a b c d e f g h : Rat) :
    (a+b+c+d+e+f+g+h)+(a+b-c-d+e+f-g-h)+
    (a+b+c+d-e-f-g-h)+(a+b-c-d-e-f+g+h)=4*(a+b) := by grind
theorem twoSector (n a b x y z : Rat) (h : 4*(a+b)=n+x+y+z)
    (p : 0 ≤ x) (q : 0 ≤ y) (r : 0 ≤ z) : n ≤ 4*(a+b) := by grind
theorem omitted (a b g h u v : Rat) (p : a ≤ g) (q : b ≤ h)
    (s : g+h ≤ u+v) : a+b ≤ u+v := by grind
theorem center (s t x : Rat) : s-x*s-t=(1-x)*s-t := by grind
theorem headCost (r k t : Rat) : r*t-k*t=(r-k)*t := by grind
theorem boundKeep (S L rem E c t : Rat)
    (h : L ≤ c*S+E) (a : rem ≤ t) :
    (1-c)*S-E-t ≤ S-L-rem := by grind
theorem scope (x y a b : Rat) (h : x ≤ a) (k : y ≤ b) :
    x+y ≤ a+b := by grind
end PhaseRank
