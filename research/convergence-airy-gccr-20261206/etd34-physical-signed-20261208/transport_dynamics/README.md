# ETD34 transport dynamics — actual motion costs and a mixing countercontrol

**Five linked returns, TD2–TD6; TD1 is an inherited duplicate and counts zero.**
Status: PROVED-DRAFT. The physical mass-gap and actual physical-scale signed
transport gates remain OPEN. This stream pays geometric constraints in the
original Wilson law and prevents them being mistaken for rejection or
confinement estimates.

## Result and scope table

Let `M=N0 N1` be the canonical stack area for target magnetic bit `h23`.
An accepted opposite-class subcoupling Γ has mass `a` and both marginals
dominated by the **same actual normalized common law**. No class probability
is divided out to obtain these bounds.

| Return | New statement | Actual-law price / restriction |
|---|---|---|
| [TD2](TD2-ACTUAL-DISPLACEMENT.md) | `∫C_ch dΓ ≥ M(a−2epsilon)_+`; arbitrary diffuse collective moves are covered | Original isotropic R1 corrected mean; site-gauge alignment allowed |
| [TD3](TD3-ANNULAR-MOTION.md) | `∫C_geo dΓ ≥ (pi²Ma/32) log(2R+3)` if `(2R+1)^4 epsilon ≤a/8`; hence order `M log beta` for order-one accepted mass | Exact nested non-Abelian rectangles; same original R1 mean, no independent plaquettes. Fixed canonical central representative |
| [TD4](TD4-SOURCE-ENTROPY.md) | A whole A-face patch pays `E_rho sum delta ≤(K H+A L)/(t beta)`; `H=o(sqrt beta)` retains the annular radius `R~beta^(1/4)` | Restricted actual R2 MGF and a common source tilt. Fixed cycle-rank/degree scalar Wilson sources satisfy `H=O(log beta)` through SP5 |
| [TD5](TD5-INTRINSIC-CENTER-QUOTIENT.md) | Fully center-lift-invariant SO(3) link cost satisfies `∫C_proj dΓ ≥(pi²M/768)(a−2epsilon4)_+` | R2's actual correlated tail. Branching closed cellular Z2 cycles included. Only the area floor is promoted to this quotient |
| [TD6](TD6-EXACT-WILSON-COUNTERCONTROL.md) | Complete 2D SU(2) Wilson torus has `b≤r^A/(1−r^(2A))`; it admits accepted opposite-class mass `1−b→1` while every such large-mass coupling has diverging canonical motion | Exact full Haar character sewing and all-character tail; a controlled 2D implication test, not a 4D substitute |

Here `r=I2(beta)/I1(beta)` and `r≤exp(−arsinh(3/(2beta)))`. TD6 explicitly
retains the torus handle factor and the actual class scalar. Its maximal
subcoupling is constructed from true class conditionals, not from invented
independent original links. It is an existence statement, not an efficient
sampler.

## Why the chain changes the next transport experiment

The previous sparse-support obstruction can be evaded by changing very many
links a little. TD2 replaces support counting by a squared-displacement
budget that applies to any accepted coupling. TD3 then sees all disjoint
rectangles enclosing the same sheet, using the actual mean curvature at
both endpoints instead of a uniform low-field event. A fixed physical
four-torus has enough room for these radii on logarithmic-coupling
refinement, but their physical width still shrinks to zero. Thus this is a
short-distance motion requirement, not a physical correlation length.

The source extension is nontrivial: applying a source price separately to
every face would lose radius unnecessarily. TD4 pays one relative entropy
for the whole patch. The current R2 constants and prior restrictions are
kept visible, and only the source class already admitted by SP5 is claimed.

The coordinate audit in TD5 deliberately weakens the canonical logarithm.
The logarithm has not been proved invariant under separately moving every
center lift. An actual cohomology witness nevertheless gives an intrinsic
area floor after forgetting all link lifts and minimizing endpoint site
gauges. A closed witness here means a cellular mod-two cycle, including
branching/nonmanifold supports; no unjustified embedded-surface restriction
enters the event or counting argument.

Finally, TD6 shows why none of these geometric lower bounds is itself an
acceptance theorem. An exact interacting Wilson model can pair almost all
mass across its two center classes even while every such pairing moves
far. Any future no-go for a proposed transport must also prove that the
**particular proposal** has too small a motion budget, entropy price or
capacity. Conversely, a proposed positive transport must pay its full
joint action, source weights, gauge constraints and class scalar. Those
requirements cannot be bypassed by local Gram averages or flat-frame tests.

## Executed checks

Run from the repository root:

```bash
python research/convergence-airy-gccr-20261206/etd34-physical-signed-20261208/transport_dynamics/checks.py
```

Actual execution completed successfully. [checks.json](checks.json) contains
the seed, runtime versions, all numerical values and the exact scope flags;
[checks.log](checks.log) is the execution log. The tests are mathematical
diagnostics and no test result is substituted for an analytic probability
bound.

| Check | Actual executed coverage |
|---|---|
| Original 4D geometry | 3 period choices, 64 stack faces, 272 nested rectangles, 5,248 disjoint rectangle edges |
| Quaternion/gauge algebra | 1,200 face-pair tests; largest gauge-covariance error `9.996e−16` |
| Ordered non-Abelian Stokes | 420 explicit path swaps on 21 rectangles, including arbitrary center signs; largest product error `5.071e−14` |
| Flat twisted full-lattice control | All 6,144 original faces checked on a `4×4×8×8` lattice; four independent endpoint gauge pairs; no numerical gauge minimization claimed |
| Center-lift topology | 40 randomly generated exact coboundary changes, 96 closed connected components; target flux/systole and adjacency degree20 checked |
| Source/coupling algebra | 160 finite nonproduct entropy tests; 29 **exact rational** maximal subcouplings |
| Continuous Haar integrals | 150 character coefficient quadratures and 30 handle moments; maximum errors `1.311e−14` and `1.533e−14`; sphere Ward residual `2.665e−14` |
| All-character controls | 200 Bessel Turan/order checks at70 digits; three one-cell handle normalizers and six complete tori with explicit geometric truncation tails |

The one-cell tests check the handle/sewing normalization only; the full-torus
controls use `N>=4`. Floating quadrature and 70-digit values are not interval
certificates. Large-beta radius rows substitute the exact finite R1 bound;
they do not simulate a huge lattice. There was **no interacting Wilson Gibbs
sampling, no Lean proof and no external-model review**.

## Open physical gates

1. Construct a full four-dimensional actual class-changing or signed physical
   transport preserving the complete permitted source protocol and joint
   boundary interaction, with a useful accepted motion/entropy price.
2. Establish a source-uniform signed cancellation or phase reserve on a
   physical scale. Neither the area/logarithm motion floors nor the 2D
   character control imply it.
3. Pay full physical source coverage, vacuum normalization, spectral matching
   and continuous-limit stability. The finite scalar source family in TD4
   does not close those gates.

The detailed causal ledger is [EVENTS.json](EVENTS.json), source receipts are
in [SOURCES.md](SOURCES.md), and prior-to-search obstacles are in
[TRIGGERS.md](TRIGGERS.md). Ordinary validation, corrections and reviews add
zero research-cycle credit.
