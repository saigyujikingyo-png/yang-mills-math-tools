import Std.Tactic

namespace PairedSurvivalValue
open Std Lean.Grind

variable {R : Type} [CommRing R]

/-- Twice the loss from using a fixed endpoint predictor instead of its true bias. -/
theorem predictorError (c q u d f : R) (hd : d = c*q) (hf : 2*f = c*(1+q*q)) :
    2*f - ((1-u*u)*c + 2*u*d) = c*(u-q)*(u-q) := by
  grind

/-- The center variational error, including the earlier prediction error. -/
theorem centerError (s lower v : R) :
    s*s-(2*v*lower-v*v) = (s-v)*(s-v)+2*v*(s-lower) := by
  grind

/-- Two signed draws, with the first sign retained when the later draw is zero. -/
theorem twoProposalMean (p n z : R) (h : p+n+z=1) :
    p*(p+z)-n*(n+z)=p-n := by
  grind

end PairedSurvivalValue
