# Root scoped review — handle and source chains

Reviewer: `/root`, separate from the three generating subtasks. Date: 2026-12-07. This is same-team analytical review, not an external Fable/Neon run. It adds **zero ETD cycles**. Hashes of the final reviewed files and actual replays are recorded in the containing packet.

## HH1–HH3: pass with one repaired extension

I independently checked the Schur integration giving `E D_d([A,B])=I/d^2`, the heat coefficient `d^2`, and the parity ratio `E_even/E_odd`. The genus factor is `d^(2-2g)`, with no dropped gauge volume under probability Haar. The zero-time genus-9 value is exactly `1/65535`; the genus-one sums do not converge at zero time. The exterior identity retains `M_m` and the actual `Z0+Z1` tilt, so this is not a four-dimensional factorization theorem.

For HH2, the actual one-sided collision `E|chi_d(B)|^2/d^2` is nonnegative; the multiplication across handles needs the displayed conditional product prior. Center-even side weights can concentrate at the center and invalidate the small collision budget. I checked the integer-spin tail ratio `(5/3)q_*^2`, the zeta tail, and the rational checker. The all-tail g=9 side-heat certificate is approximately `2.4754558703e-5`, narrowly below `1/40000`.

For HH3, the unit-S3 conjugation multipliers are `exp[-2 l(l+1)s]`, hence the first nonscalar multiplier is `exp(-4s)`. Its operator inequality is stronger than complete positivity. The heat-times-one example and the full trace tail are correctly normalized; replay returned the all-tail bound `1.7148246058e-5`.

**Finding HH-R1 (repaired):** the original extension from heat A to an arbitrary law with the same Hilbert--Schmidt channel bound did not by itself preserve the scalar matrix `E D_d([A,B])=u_d I`. The trace inequality survives, but a later product of scalars requires centrality or a direct scalar-matrix assumption. The generator has added that condition.

An exact countercontrol makes the need concrete. In the d=3 real rotation representation take Q a pi/2 rotation around z, B Haar, and

`mu_A = (1/2)Haar + (1/4)delta_I + (1/8)delta_Q + (1/8)delta_(Q^-1)`.

On the nonscalar Hilbert--Schmidt space its conjugation channel is
`(1/4)I+(1/8)(Ad_Q+Ad_Q^*)`, whose spectrum lies in `[0,1/2]`; the scalar sector is fixed. Thus the claimed operator sandwich holds with epsilon=1/2. Nevertheless

`E D_3([A,B])=diag(11/36,11/36,7/18)`,

which is not scalar. Its trace average is `1/3`. This explicitly verifies that a scalar trace bound cannot replace the needed matrix condition. The concrete heat × heat theorem is unaffected.

Primary source independently opened by root: Kumar [arXiv:1407.6379](https://arxiv.org/pdf/1407.6379), §2 Eqs. (2.1)–(2.3). Aniello et al. [arXiv:1002.3507](https://arxiv.org/pdf/1002.3507) was opened for its twirling-semigroup scope; the SU2 multipliers above were checked directly by representation decomposition. Version-suffixed PDF URLs initially failed in the root tool; unsuffixed primary URLs resolved to the cited versions.

## HS1–HS3: pass within the explicit source and conditional-chain scope

HS1's support condition follows from `C=J triangle F`, with both boundary and label charge conserved. On a ring, the complement sum is exact and the private patch enters through a probability expectation, so its amplitude need not be small. The corrected-source result `1/96` does not improve the old fixed raw-source counterexample `11/86`; they are different prescribed source families. Physical dense source coverage remains unproved.

HS2's expansion has only the all-even and all-odd words: each internal sign integral forces adjacent parity labels to agree. Arbitrary even potentials retain the pointwise order interval; the source patch must be the same after relocation. The actual exterior weight `B E_buffer` is essential. Concentration at ±I saturates the Wilson product bound, so no free-chain spectral improvement is inferred.

HS3's odds-injection map `(p+eta)/(1+p eta)` has the correct order, and the four frozen transverse faces yield the genuine conditional field `4 beta Re g`. The Perron proof of a strictly deficient local twisted-bond ratio keeps all Wilson Fourier eigenvalues: if `f=V^(1/2)v` were even then `lambda f=V Kf` would force V even, a contradiction. The global twist's remaining exterior scalar is explicitly retained. Therefore this is a valid conditional obstruction, not a statement about its typical probability or the full global class balance.

The two-local-field micromodel and its finite complement tail are separate calibrations. A globally neutral cosh source still contains odd local field components. Neither neutrality nor filter forgetting proves a class-mass ratio tends to one. The formulas apply to explicit positive sources; arbitrary reflection products and all physical spectral sources are not silently covered.

## Gate decision

Promote only the displayed finite identities/conditional estimates to scoped internally reviewed status. The exact rational examples have their own finite all-tail certificate status. Actual four-dimensional private handle factorization, the source-weighted channel/collision estimates, the physical class scalar, P2 and P3 remain OPEN. This review does not promote the target mass gap.
