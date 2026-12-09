# Zero-count scoped cold review: TC1

Reviewer: same-model separate task `magnetic_residual36`, 2026-12-09.
Reviewed `../thermal_compression/TC1-PHYSICAL-ENERGY-OCCUPATION.md` as
written during this round. This is neither external-model review nor an
ETD event. Result: no blocking defect found in the displayed scope.

The regularized logarithm order is valid for compact injective A. Apply
operator monotonicity to A+epsilon and B+epsilon, shift minus logarithms
by a fixed scalar to obtain nonnegative forms, and take their monotone
form limit. This does not assert a bounded inverse of A. The resulting
energy-window compression includes every physical electric sector.

For the actual neutral trial 1, the Gauss projector drops exactly because
M1 is gauge invariant. The SU(2) ball probability is at least
1/(3*pi^3*beta^(3/2)) at r=1/(2*sqrt(beta)); the four-edge spatial cost is
2 per plaquette and the temporal-pair cost is 1/2 per edge. Consequently
the stated Rayleigh bound and E_vac constants check. Finally
4*sum_i(1-u dot v_i)-D = |sum_i v_i-4u|^2/2 and each spatial plaquette
has four incidences, giving sum_e D_e <=16 Delta.

Essential limits are already stated in TC1: untwisted static magnetic
background, unpinned physical Haar law, spatial staples, and sources in
the actual bounded-energy window. The review does not extend the cap
trial to frustrated magnetic backgrounds or prove an actual spectral gap.
