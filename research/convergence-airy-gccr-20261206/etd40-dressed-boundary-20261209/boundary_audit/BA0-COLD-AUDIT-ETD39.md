# BA0 — cold audit of the incoming ETD39 boundary theorem

**Status:** scoped same-team cold audit; zero ETD event. No external review, Lean verification, or replay of the author's unavailable conversation archive is claimed.

## Exact source and dependencies read

- Full `ETD39-BOUNDARY-THERMAL-WINDOW-NONNEUTRAL.md` at `8a5d803433479bc1efd0893db475fa0bc1575880`, through the authorized GitHub connector.
- Live `AGENTS.md` at `e1a424c19cc205fcf4473c560eec08178b52f046`.
- ETD36-KINETIC R1/R2 at the inherited publication checkpoint, including the Bessel barrier, pointwise kinetic-kernel domination, form comparison before magnetic multiplication, and the normalized kinetic-image law.
- ETD38 source_dynamics SD3 and SD5 in full, including the Douglas factorization and source-free spatial-reflection argument; source-free ratio SD4 remains an inherited draft dependency.

## R1: the noncommutative step is explicitly paid

Let `V=K^(1/2) M`, `A=V*V`, `G=VV*`, and use only the exact positive spectral window. For unit `f in E_theta`, let `g=A^(-1/2) f`, `h=M g`, `psi=K^(1/2)h`. Then `psi` is unit in `F_theta`; `g` and `Ag` belong to the same `E_theta`. Since the plaquette deficit `d` commutes with the magnetic multiplier,

`Re <h,dKh> = Re <g,dAg>`.

The projected deficit bound controls this off-diagonal quadratic form by `||E_theta d E_theta|| ||g|| ||Ag||`, and `||g|| ||Ag|| <= theta^(-1/2)`. No positivity of `dA` or commutation between `d` and `A` is used.

On the four distinct original plaquette edges, `W` shifts each doubled spin by plus or minus one. The symmetric correction coefficient is exactly `cosh((log k_r-log k_s)/2)-1`. It is nonnegative, but the corresponding matrix elements are signed/complex; the proof bounds their absolute sum rather than assigning a sign to the correction. Outside-edge labels are diagonal spectators. Bessel ratio bounds and the degree-16 representation-neighbor graph give the stated correction envelope.

For the kinetic-image law the input vector is `g/||g||`, not `f` or `h` silently substituted into a coordinate source estimate. Its actual Rayleigh quotient is at least `theta lambda0`, so ETD36-R2 genuinely applies. Its second-through-fourth label moments pay the absolute convergence and yield `O(1/(theta beta))`. At a finite graph `M` is bounded and `h in L2`; finite complete representation approximants converge to both original forms. These observations close the local domain issue.

**Verdict:** no local algebraic blocker found. The complete-window assertion still inherits SD5's dyadic geometry, untwisted original unpinned law, source-free reflection positivity, and closing-tree free-energy ratio. This audit does not independently certify that last partition estimate. The vacuum-only proof has different hypotheses and cannot by itself imply an all-window Rayleigh no-go.

## R2: cap uncertainty is valid but quantitatively improvable

The central partial-gauge isotypic projection commutes with the full Gauss action. The individual partial group rotations need not preserve a physical vector; the orbit proof is performed in the original Haar link space and only the central projection is restricted back to the physical subspace. At a switch, Haar rotation makes the plaquette trace Haar-distributed. A finite Peter–Weyl charge set has evaluation dimension `D_S=sum_(m in S)(m+1)^2` even when ambient multiplicity is infinite or the orbit is not free. These are the appropriate dimensions.

The projection inequality follows from `||Q 1_E||=||1_E Q||` and a split at the actual curvature cap. Its optimized exponent is valid. However, taking a uniform inverse cap radius on the complement discards the integrability of the inverse deficit in a three-dimensional SU(2) orbit. BA1 records and attacks that specific quantitative loss.

## R3: joint measurement is not independence

Distinct-vertex partial gauge actions commute (left and right actions commute on a shared edge), hence their Casimir projections have a joint measurement. Physical Gauss matching forces the two partial fused labels at a boundary vertex to agree. Convexity gives the six-edge tail budget. The report uses only expectation/Markov to pass to a fraction of atypical vertices; no tensor-product probability law is asserted. The stated constants depend on the chosen source window and tolerance. This is an admission theorem, not the construction of coherent boundary amplitudes.

## R4: the deflation obstruction has the stated limited scope

The spectral split `G/lambda0 <= theta I+(1-theta) F_theta` gives the compression norm bound. It is crucial that R1 holds for all positive theta, since theta is later allowed to depend on beta. Under the report's independent-switch geometry, the orbit-Haar witness calculation has no assumption that actual Wilson faces are independent. Its event overlap estimate is sound.

For positive `H'`, `H' >= lambda0(H') |w><w|` gives the residual lower bound after projecting the actual top vector away from a proposed trial vector. The hypothesis that `H'` retains a fixed positive Perron-relative fraction is indispensable. The conclusion rules out the particular independently neutral deflation strategy; it gives no upper bound on the actual physical gap. A nonneutral trial remains unproved until its phases and full magnetic couplings are paid.

## Unresolved inherited gates

The audit leaves the full four-dimensional fixed-physical-time centered norm, volume extension, continuum field matching, and physical mass gap **OPEN**. All new uses of the complete ETD39 window below are **PROVED-DRAFT conditional on its displayed inherited assumptions**, not promotions of those assumptions.
