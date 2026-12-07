# Scoped cold review: PB1–PB3

2026-12-07. Reviewer: `tensor_relative_round`, separate from the PB author. **SCOPED PASS after the PB2 layer/bond and fixed-endpoint clarification. Zero new ETD cycles.** This is an internal mathematical cross-review, not an external Fable review, Lean replay, or independent Wilson simulation.

## Read targets and integrity

- PB1-ACTUAL-CERTIFICATE-COLLAPSE.md: SHA-256 `702d241546c7dc0db8367965ec364b53122064d2077f430a20e6172fd14e5b52`.
- PB2-INTERFACE-PRICE.md: SHA-256 `5055af86498447f07878d520ccd1ecb3e425d7030e58e9cfa6254b4143041aed`.
- PB3-COMMUTATOR-SCALAR.md: SHA-256 `6ab60f0804ccbedad9ab880cc313cfa631e668825b1eba2e6effaa537ebc0051`.

Also read the exact convention and R1 statement in repository ETD11-LOCAL-REPAIR-TOPOLOGY.md, and ETD16 R6–R10. This review checks transfer from the **stated** ETD11 joint tail; it does not independently re-prove its reflection-positivity/chessboard input or broaden its geometry.

## PB1: triangle bound, actual law, and the certificate limit

The true twist-corrected layer identity implies

`w-E_z <= |H_z| + sum_alpha |D_zalpha|`

for either mark and every configuration. Hence the stated lower bound on `|H_z|` is correct. If all layer deficits are at most `w/4` and `C_B<=beta w/4`, every `d_z<=w/4`, giving `|H_z|>=w/2` and `S_B<=3n/(beta w+3)`.

For a layer with m deficits at least `1/8`, the maximal total deficit is `w/8+15m/8`. Thus a deficit over `w/4` needs more than `w/15` such faces. The weaker witnessing size `ceil(w/16)` is valid. Union over subsets and the inherited specified-set joint tail produce PB1.8 without independence. The coordinate-H averaged corrected-field law, its even/dyadic site-reflection geometry, and its unnormalized static-label weights are essential; a fixed nonzero static twist or arbitrary endpoint conditioning is not covered.

The block-allocation transfer is consistent: center relocation of marks preserves each original corrected plaquette value, product Haar, and the tensor norms. Equal allocation multiplicity cancels after the full sum. The displayed `Q` is the retained marginal of that actual joint law, with true block sums present. The pointwise inclusion may therefore be integrated before disintegration; this does not substitute a reference law for `Q`.

Since `U(log 2)=11`, the small-absolute-price branch gives the trivial certificate `rho_B=1`. On the large-price branch `rho_B>=tanh(beta w/4)`, and `1-tanh x<=2e^-2x` gives PB1.10. The product inequality `1-prod rho<=sum(1-rho)` yields PB1.11. Under the stipulated refinement and a polynomial block count, both displayed error terms vanish. The conclusion concerns the **upper certificate**, not the actual bias; that distinction is stated correctly.

The source transfer is a valid Hölder estimate for retained nonnegative W with a finite moment. It gives no uniform statement for arbitrary source tilts or sources that change the rotor action.

## PB2: transverse interface price and repaired endpoint scope

An even periodic patch grid is bipartite. Center flipping one patch color reverses every interface half-trace exactly once and leaves same-patch terms unchanged on the full ring. Therefore the interface potential has paired values `F,-F`, proving its optimally constant-centered supremum cost is at least `|F(g)|`. The corrected plaquette deficit yields the lower bound `beta J/2` on the smooth event. The witnessing count `ceil(J/8)` follows from `E_I<=J/4+7m/4`; the actual-law tail transfer has the same restrictions as PB1.

I requested separation of transverse-layer count and longitudinal-bond count. The revised version now uses `J=2 n_layer w/h`, `S_patch<=3 n_bond/(beta h^2+3)`, and explicitly gives `n_layer=n_bond-1` for free layers of a fixed-endpoint interval. The derived lower price `w n_layer beta^(3/2)/sqrt(n_bond)` has the asserted physical scale when both longitudinal counts are asymptotic to `a^-1`.

The revised fixed-endpoint statement is also properly scoped: flipping the free interior layers reverses the interface term, but may change longitudinal collar terms. That still proves the oscillation lower bound for the omitted interface potential on the fixed-endpoint domain; it is not an identity of the full conditional partition functions. Boundary crosspatch terms are constants in that domain and can be centered separately. The argument excludes deleting interfaces at a small absolute price, not a reference that retains or integrates them.

## PB3: complete commutator integral and class scalar

For `A=a0+vec a`, `c=1-a0^2`, quaternion multiplication gives `Re[A,B]=1-2c t`; under Haar B, the squared perpendicular two-coordinate radius t is uniform on `[0,1]`. Integrating it gives PB3.3 and the exact conditional ratio `exp(-2 beta a0^2)`.

The actual ordinary-sector shape law is weighted by `Z_+(A)`, giving PB3.5. The source formula is correct for retained W(A). It is correctly distinguished from the sum-of-two-sectors common law required by container products.

Schur averaging gives `int chi_d([A,B])=1/d`. With Wilson coefficient `2d I_d(beta)/beta`, summing all representations yields `(e^beta-I0(beta))/beta` and `(I0(beta)-e^-beta)/beta`. The Bessel tails at fixed beta justify exchange of sums and integrals. I recomputed the a0 marginal and it agrees with the manuscript. Its limit is the arcsine law, so the surviving equatorial weight is polynomial rather than exponential. The Gaussian-rescaled I0 integral proves the stated `r~(2pi beta)^(-1/2)`.

The conditional `1^4` realization is clearly marked as degenerate and measure-zero in its frozen exterior, not a nondegenerate box or a typical four-dimensional Wilson law. U(1)'s commutator is identically one, giving the stated exponential ratio. Thus the non-Abelian improvement is real in this micro-model but does not establish class balance. No missing reference scalar was found.

## Remaining boundary

PB1–PB2 are conditional on the exact inherited joint tail and common-law geometry. PB3 is an exact finite conditional example. None supplies the actual relative tensor-shape balance, all-source physical contraction, volume extension, or continuum matching. The documents preserve those open gates. No additional numeric replay is claimed by this reviewer.
