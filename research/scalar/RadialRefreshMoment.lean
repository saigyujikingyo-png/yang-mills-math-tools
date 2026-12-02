import Std

namespace RadialRefreshMoment

/-- An upper bound for the log trace excess test at M=2 and h=1. -/
def traceTest (r k : Nat) : Prop :=
  let u : Rat := ((r : Rat) / ((r : Rat) + 1)) ^ 2
  let b : Rat := 1 / 54
  let t : Rat := (1 / 16 : Rat) ^ k
  b ^ (k - 1) * u * (1 + u) / ((1 - b ^ k) * (1 - u) ^ 3) < t / (1 + t)

instance (r k : Nat) : Decidable (traceTest r k) := by unfold traceTest; infer_instance

theorem sufficientOrders :
    traceTest 8 8 ∧ traceTest 64 13 ∧ traceTest 256 16 ∧
    traceTest 1000 20 ∧ traceTest 1000000 37 := by decide +kernel

def signs : List Int := [-1, 1]

def shellNodes (r : Int) : List (List Int) :=
  let axes := (List.range 4).flatMap fun i =>
    signs.map fun s => (List.range 4).map fun j => if i == j then s*r else 0
  let diagonal := signs.flatMap fun i => signs.flatMap fun j =>
    signs.flatMap fun k => signs.map fun l => [i,j,k,l].map (· * (r/2))
  axes ++ diagonal

def pairedDifferences : List (List Nat) :=
  (shellNodes 2).flatMap fun x =>
    (shellNodes 4).map fun y => List.zipWith (fun a b => (a-b).natAbs) x y

theorem discreteShellContact :
    pairedDifferences.length = 576 ∧
    (pairedDifferences.filter (fun u => u.all (· ≤ 1))).length = 16 ∧
    (pairedDifferences.filter (fun u => u.all (· ≤ 1) && u.contains 0)).length = 0 := by
  decide +kernel

#print axioms sufficientOrders
#print axioms discreteShellContact

end RadialRefreshMoment
