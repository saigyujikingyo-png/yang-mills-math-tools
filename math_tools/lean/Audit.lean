import YMTools

#print axioms YMTools.exchange_flip_cancellation
#print axioms YMTools.exterior_variance_split
#print axioms YMTools.independent_redraw_square

example (contrast beta e₁ e₂ : Rat) (h : 217/10000 ≤ contrast) (hb : beta ≤ 2511/1000)
    (h₁ : e₁ ≤ 60*beta/30000) (h₂ : e₂ ≤ 60*beta/30000) :
    1/100 < contrast-e₁-e₂ := by grind
#print axioms YMTools.purity_le_vacuum_weight
#print axioms YMTools.window_kernel_cap
#print axioms YMTools.window_kernel_outside
#print axioms YMTools.thermal_window_budget
#print axioms YMTools.six_step_pair_factor
#print axioms YMTools.six_step_pair_nonpos
#print axioms YMTools.midpoint_pair_factor
#print axioms YMTools.midpoint_kernel_cap
#print axioms YMTools.midpoint_thermal_budget
#print axioms YMTools.curvature_paired_floor
#print axioms YMTools.phase_coverage_atom
#print axioms YMTools.right_filter_event_budget
#print axioms YMTools.orbit_weighted_square
#print axioms YMTools.third_survival_budget
#print axioms YMTools.phase_coverage_finite

#print axioms YMTools.shell_affinity_budget

#print axioms YMTools.sum_nonneg
#print axioms YMTools.purity_nonneg

#print axioms YMTools.long_circle_weight
#print axioms YMTools.short_circle_weight
#print axioms YMTools.purity_to_long_circle
#print axioms YMTools.purity_deficit_le
#print axioms YMTools.long_circle_deficit
#print axioms YMTools.block_purity_budget
#print axioms YMTools.wall_pair_budget
#print axioms YMTools.cutoff_purity_budget
#print axioms YMTools.trace_cutoff_deficit
#print axioms YMTools.eight_sector_projection
#print axioms YMTools.dyadic_trace_interpolation
#print axioms YMTools.dyadic_entropy_telescope
#print axioms YMTools.dyadic_entropy_budget
#print axioms YMTools.band_witness_gain
#print axioms YMTools.endpoint_relative_budget
#print axioms YMTools.circle_change_budget
#print axioms YMTools.circle_loss_product
#print axioms YMTools.replica_error_budget
#print axioms YMTools.capped_retry_identity
#print axioms YMTools.capped_arm_bounds
#print axioms YMTools.paired_tail_width
#print axioms YMTools.tilt_chord_budget
#print axioms YMTools.offcenter_mismatch_budget
#print axioms YMTools.paired_law_bounds
#print axioms YMTools.casimir_relative_margin
#print axioms YMTools.hardy_window_telescope
#print axioms YMTools.jacobi_pivot_square
#print axioms YMTools.schur_ratio_bound
#print axioms YMTools.square_tail_weight
#print axioms YMTools.range_two_squares
#print axioms YMTools.range_five_moments
#print axioms YMTools.source_curvature_step
#print axioms YMTools.source_surplus_doubling
#print axioms YMTools.wilson_equal_time_peak
#print axioms YMTools.mass_variance_from_moments
#print axioms YMTools.mass_square_trial
#print axioms YMTools.midpoint_defect_bound
#print axioms YMTools.diagonal_offset_variance
#print axioms YMTools.anchor_block_exists
#print axioms YMTools.ward_weight_slack
#print axioms YMTools.overlap_tangent_square
#print axioms YMTools.electric_dressing_numerator
#print axioms YMTools.mixed_plaquette_splitting
#print axioms YMTools.fourth_power_tangent
#print axioms YMTools.fourth_power_tangent_le
#print axioms YMTools.positive_row_dual_upper

-- Lower rational bound for the shell density on [7/16,9/16] from the trace at 16h.
example : (1/8 : Rat) < 16^2*(7/16 : Rat)^2*((4/7 : Rat)^2-(1/2 : Rat)^2)^2*
    (1/4 : Rat)/(9*(1/2 : Rat)^4) := by decide +kernel

-- The fourth-power comparison for depth n/4, a=3/4 and r=12/5.
example : (3/4 : Rat)*((12/5 : Rat)+1)^2/(4*(12/5 : Rat)) = 289/320 ∧
    (4/3 : Rat)^4 < (12/5 : Rat)^4*(1-289/320) := by decide +kernel

-- Binary symmetric channel, unit amplitude, flip probability 1/5.
example (e : Rat) (he : 0 ≤ e) (hm : (8/25 : Rat)^2 ≤ 2*(8/25)*e) : (4/25 : Rat) ≤ e := by
  exact YMTools.replica_error_budget (8/25) (8/25) (8/25) (8/25) e (4/25)
    (by decide +kernel) (by decide +kernel) he (by decide +kernel) (by decide +kernel) hm
    (by decide +kernel)

-- A positive on-circle loss can be exactly offset by a change of circle.
example (u next loss : Rat) (hl : (1/10 : Rat) ≤ loss) (hu : next ≤ 4/5)
    (hchange : next+loss ≤ u*(9/8)) : next ≤ u := by
  have h := YMTools.endpoint_relative_budget loss next (1/10) (4/5) (1/9)
    (by decide +kernel) (by decide +kernel) hl hu (by decide +kernel)
  have hs := YMTools.circle_change_budget u next (next+loss) (1/9) (9/8)
    (by decide +kernel) (by grind) hchange
  rw [show (1-(1/9 : Rat))*(9/8) = 1 by decide +kernel, Rat.mul_one] at hs
  exact hs

example : YMTools.purity [1/10, 1/20] = 405/529 := by decide +kernel
example : YMTools.moment [1/10, 1/20] 3 = 9/8000 := by decide +kernel

example : YMTools.purity [1/2, 1/4] = 3/7 ∧
    YMTools.purity [(1/2)^2, (1/4)^2] = 13/21 := by decide +kernel

-- A constant log trace has zero increments and retains its entire endpoint.
example (c : Rat) (j : Nat) : YMTools.dyadicDrop (fun _ => c) j = 0 ∧
    YMTools.dyadicEntropy (fun _ => c) j = c := by
  unfold YMTools.dyadicDrop YMTools.dyadicEntropy
  constructor <;> grind

example : 8*(7 : Rat)^2 = 7*(7^2 + 7*(-1)^2) := by decide +kernel

-- At beta=2.299188, 6³ × 8, j<40, the separate Wilson calculation
-- bounds the relative n-trace error by 47/10^16. Keep that premise explicit.
example (u cut r s d : Rat) (hu : 0 ≤ u) (hc : 0 ≤ cut)
    (hd : 0 ≤ d) (hd1 : d ≤ 1) (hcut : 1-d ≤ cut)
    (hr : 1-(47/10^16 : Rat) ≤ r) (hs : s ≤ 1) (hi : r^2*cut = u*s) :
    1-u ≤ d + 94/10^16 := by
  have h := YMTools.trace_cutoff_deficit u cut r s (47/10^16) d hu hc
    (by decide +kernel) (by decide +kernel) hd hd1 hr hs hcut hi
  rw [show (2*(47/10^16) : Rat) = 94/10^16 by decide +kernel] at h
  exact h

example (xs : List Rat) (hx : ∀ x ∈ xs, 0 ≤ x ∧ x ≤ 1)
    (hp : (7/8 : Rat) ≤ YMTools.purity xs) :
    YMTools.moment xs 3 ≤ (1/7 : Rat)^3 := by
  apply YMTools.purity_to_long_circle xs (1/8) (1/7) 2 hx (by decide +kernel) _ (by decide +kernel)
  rw [show (1 - 1/8 : Rat) = 7/8 by decide +kernel]
  exact hp

-- Two IID proposals on each side: activity 1/2, unbiased active signs.
-- Population retention is 1/4; a cap of two gives [1/4, 9/16].
private def halfArm : YMTools.CappedArm := ⟨1/2, 1/4, 1/2⟩
private def halfPair : List YMTools.EndpointPair := [⟨1, halfArm, halfArm⟩]
example :
    YMTools.pairedMass YMTools.CappedArm.lower halfPair / YMTools.pairedMass YMTools.CappedArm.active halfPair = 1/4 ∧
    YMTools.pairedMass YMTools.CappedArm.upper halfPair / YMTools.pairedMass YMTools.CappedArm.active halfPair = 9/16 := by
  decide +kernel
