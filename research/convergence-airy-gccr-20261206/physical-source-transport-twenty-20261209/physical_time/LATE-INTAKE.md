# Late intake: T1--T5 against thermal compression and ETD37

**Historical bounded decision, superseded in part:** the later
`LATE-INTAKE-ETD38.md` withdraws T4 and T5 after actual duplicate
proofs arrived at `da43e85e6c456b289f5b06a260bd3ed579876578`.
The final retained count is three, not five.

2026-12-09. Bounded novelty/read audit requested by root after the
shared research head advanced. This audit adds **zero events** and
is not an independent proof audit of the incoming files.

## Snapshot and actual read scope

The requested remote ref
`origin/research/convergence-airy-gccr-20261206` resolved to
`1bdbe96df246fdcef722991d5b8fe195329328b1` at intake. Each file below
was read using `git show origin/research/convergence-airy-gccr-20261206:path`.
The root identified incoming commit `4c4a477` as adding the thermal
compression work; the actual comparison is against the displayed
remote-head contents, pinned further by these blob hashes.

| File under `research/convergence-airy-gccr-20261206/` | Git blob | Read scope |
|---|---|---|
| `etd36-low-energy-residual-20261208/thermal_compression/README.md` | `b044f44934abe4b76ad6c35605f8588ea6ff6a54` | Entire file |
| `etd36-low-energy-residual-20261208/thermal_compression/TC1-PHYSICAL-ENERGY-OCCUPATION.md` | `b161487d80ee133a3650fb8506d9718203695811` | Entire proof and scope |
| `etd36-low-energy-residual-20261208/thermal_compression/TC5-RADIATIVE-HEAT-BUDGET-CONTROL.md` | `d7dabc16e2530da639de509bb4a0d8158ed97dbf` | Entire proof and ordered limits |
| `etd36-low-energy-residual-20261208/thermal_compression/TC6-MEAN-PHYSICAL-ENERGY-ENTROPY.md` | `49db106ecf3dcc090c6a02c9d7545865936b9129` | Entire entropy proof, rare-event forms and control |
| `etd36-low-energy-residual-20261208/thermal_compression/TC7-LINEAR-HEAT-TRACE-DISCOVERY.md` | `d887d12abf46a7d8b89baa7406e01c8b4c7a04b4` | Entire operator-proxy proof, infinite-dimensional limit and scope |
| `ETD37-BOUNDARY-CHARGE-SPECTRAL-GLUING.md` | `7e5d68672ddc558fc7df49984af16fbc00c0f011` | Entire R1--R6 entry, contracts and provenance |

The first batched tool display truncated part of TC6/TC7/ETD37; those
files were re-read separately before making the decisions below.
TC2--TC4 were encountered through the README and the cross-references
in the requested cards, not independently audited in full here. No
claim is made to have rerun the incoming code or read its underlying
external papers during this bounded intake.

## Decision

**Retain the five T1--T5 event candidates at their precisely stated new
returns. None of the six incoming files pays the central proof
obligation of any of those five returns.** Their common background
mechanisms receive zero credit as specified below. This decision is
limited to the requested intake, not a claim of exhaustive literature
or repository novelty. Root retains the final round-level count.

| Our event | Closest incoming result | Decision and remaining distinct proof obligation |
|---|---|---|
| T1: all-spin Wilson kinetic logarithm | TC1 uses operator monotonicity of log to compare the full Wilson transfer with its magnetic multiplier; ETD37 reuses the exact kinetic multipliers and their tilt | **Retain.** Neither gives our explicit adjacent-order ratio sum, two-sided error against `n(n+2)/(2 beta)`, or the high-order obstruction to a quadratic lower generator. Existing Bessel coefficients and generic log calculus remain zero-credit inputs. |
| T2: complete kinetic powers with no link-count penalty | TC5 gives the exact Gaussian radiative dispersion and a fixed-box heat-trace bound; TC7 gives a probabilistic operator covariance approximation | **Retain.** Neither bounds the deterministic norm difference between the complete original compact-group kinetic power and its heat semigroup uniformly in the number of original links. T2's total-Casimir damping and high-label split are additional proof steps. |
| T3: full-action anisotropic magnetic temporal limit | TC1 defines the exact finite-lattice physical Hamiltonian as the logarithm of the given transfer; TC5 diagonalizes a specified quadratic transfer | **Retain.** Defining `-log(A/lambda0)` does not compare the compact Wilson transfer with `kappa D+V`. T3 proves this comparison using whole kinetic runs, actual magnetic insertions and a quantitative commutator estimate on each fixed spatial graph. True Perron subtraction itself is inherited and receives zero separate credit. |
| T4: complete isotropic square HS limit | TC5 derives the Gaussian Mehler spectrum; ETD37 R6 gives complete finite-coupling square/figure-eight spectral information and diagnostics through beta32 | **Retain only the compact-to-Gaussian operator limit and its exact singlet spectral consequence.** The Mehler identity, Gaussian normalization and finite spectral matrices are already paid. Neither incoming item proves convergence of the actual continuous SU(2) square kernel under a unitary Haar rescaling, with a uniform integrable domination controlling every spin as beta grows. |
| T5: complete adjacent-square HS limit | ETD37 R6 treats two squares sharing one vertex and separately verifies charge selection on the adjacent-square theta graph | **Retain only the exact shared-original-link kernel and its all-spin coupled HS limit.** A common vertex and a common original kinetic edge are different graphs. ETD37's theta checks do not prove the limiting covariance `[[4,1],[1,4]] tensor I_3`, its variances3 and5, or the limiting physical ratio `(23-5 sqrt21)/2`. |

## The closest overlap: Gaussian clocks and T4/T5

TC5 already derives the exact one-mode Mehler ratio of a symmetric
Gaussian time transfer, divides by its own true Perron eigenvalue,
and obtains the discrete dispersion rather than replacing it by its
continuum approximation. It also proves a meaningful fixed-box
refinement-uniform thermal budget with a massless spatial-extension
limit. These are substantive earlier results and must not be counted
again merely by changing an oscillator parameter or retelling the
same warning about finite heat trace and a mass gap.

Accordingly, no event credit in T4/T5 is attached to diagonalizing
the resulting Gaussian or to observing that U(1) can also contract
on a microscopic graph. The new work lies before that diagonalization:

1. Derive the exact actual Wilson kernels after legal finite-graph
   reduction, retaining the original Haar measure and original
   kinetic incidence counts.
2. Rescale the **compact-group Hilbert spaces unitarily**, retaining
   the Haar Jacobian and extending the rescaled operators to a common
   Euclidean Hilbert space.
3. Prove pointwise convergence and global integrable kernel domination,
   giving Hilbert--Schmidt convergence of the full operators. No
   fixed representation cutoff is allowed as a limiting premise.
4. In T5, perform the actual common-rotor integral before taking the
   limit. It gives a correlated covariance with two different
   oscillator variances. Independently multiplying square kernels
   would produce a different operator and a different answer.
5. Preserve the actual conjugation/simultaneous-conjugation invariant
   space while taking that norm limit, then apply compact min--max.

The second geometry is therefore not an extra event for a second
numerical parameter. Its encountered obstacle was the shared original
kinetic link, whose exact common latent integration changes the
limiting operator. The event ledger's T5 return is already restricted
to that mechanism.

ETD37 R6's figure-eight keeps two independent four-link loop kinetic
kernels and fuses their conjugation charges at one common vertex.
Its exact formula `max(q_neutral,q_charge^2)` concerns that graph.
T5's graph instead has seven original links, with one kinetic link
belonging to both faces. Its exact reduced kernel contains one
common integration variable Z multiplying both three-link kernels.
No product of separately normalized local spectra supplies that
shared-link integration.

## Other distinctions that must remain explicit

TC1's logarithmic inequality controls **magnetic action occupation**
on the exact physical energy space. It uses order of A and the
magnetic multiplier, plus a variational lower bound on the original
Perron scalar. T1's spectral logarithm controls the **kinetic clock**
representation by representation. Neither inequality can replace
the other, and the shared word “logarithm” is not a common paid proof
of their distinct statements.

TC6's entropy budget admits finite-mean-energy vectors against the
actual thermal diagonal, at an explicit trace price. T1--T5 neither
rederive that source admission theorem nor assert a thermal trace
bound for the interacting Wilson theory. TC7's variance-proxy
operator concentration theorem concerns sampling complete thermal
features. T2's deterministic whole-kinetic comparison has no sampling,
thermal trace or discovery-cost premise. Both are operator estimates,
but they answer different quantitative questions.

ETD37 R1 suppresses additional boundary-charge sectors in an expressly
face-deleted split reference. T3 includes every original spatial
magnetic face and pays its temporal approximation error; it does
not use the split reference as the full law. T3 also does not prove
the unproved block norms, charge-restoration dynamics or fixed
physical-scale gluing required by ETD37 R3--R5.

## Zero-credit amendments and unchanged open gate

The late intake confirms these items as explicitly inherited or
zero-credit throughout this stream:

- Gaussian Mehler diagonalization and correct Perron subtraction.
- Exact fixed-graph physical transfer, Gauss and electric-sector
  contracts.
- Earlier square/theta finite certificates and matrices, now also
  the incoming figure-eight finite certificates and angular-sector
  diagnostics.
- The general fact that a fixed-box thermal budget or finite local
  contraction does not establish a volume-uniform physical mass.
- This intake, sibling review, replay, formatting and source logging.

No extra theorem, rerun or replacement event was invented to preserve
the count. No T1--T5 event needs withdrawal on this bounded comparison;
if root finds a prior proof of one of the specifically retained
compact-operator or kinetic-clock mechanisms, that event must be
withdrawn rather than relabeled.

The four-dimensional isotropic fixed-physical-time and spatial-extension
gate remains open. T3's constants remain volume dependent; T4/T5
remain microscopic finite-graph limits. The incoming thermal and
boundary-gluing cards do not close those unpaid steps, and this
stream does not claim otherwise.
