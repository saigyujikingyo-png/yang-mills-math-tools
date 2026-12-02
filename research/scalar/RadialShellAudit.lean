import YMTools

namespace RadialShellAudit

abbrev affinitySq := YMTools.shellAffinitySq

theorem totalSquaredCorrelation (xs : List Rat) (h : ∀ s ∈ xs, 0 ≤ s ∧ s ≤ 1) :
    0 ≤ xs.sum ∧ 0 ≤ affinitySq xs ∧ affinitySq xs ≤ 1 ∧
    1 - xs.sum ≤ affinitySq xs ∧ affinitySq xs * (1 + xs.sum) ≤ 1 :=
  YMTools.shell_affinity_budget xs h

#print axioms RadialShellAudit.totalSquaredCorrelation

end RadialShellAudit
