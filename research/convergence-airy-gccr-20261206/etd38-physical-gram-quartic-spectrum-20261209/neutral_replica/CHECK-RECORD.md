# Executed check record

2026-12-09. Command, from this directory:

```bash
python checks.py --output checks.json > run.stdout 2> run.stderr
```

Actual execution returned exit code 0 in about 0.54 seconds. `run.stdout`
contains PASS and `run.stderr` is empty. Full details and package versions
are in `checks.json`. SHA256 values are recorded in `SHA256SUMS` after the
final local artifact write.

| Check | Actual evidence | Scope |
| --- | --- | --- |
| Exchange quotient | 12 exact rational cases, including diagonal pair atoms, both probability marginals, bounded marker, source intertwining and complete two-step powers | EXACT-FINITE-CERTIFICATE for finite algebra only |
| Exterior spectrum | Same 12 weighted finite matrices; maximum spectrum discrepancy `2.22e-16` | Floating diagnostic; not an interval certificate |
| SU2 relative-axis Haar integral | 12 ordinary 96-node continuous Gauss–Legendre integrals; maximum absolute closed-form discrepancy `4.53e-14` | Continuous Haar, not a finite-group replacement |
| SU2 negative triangle | At beta=4 the unnormalized minors are approximately `-0.00418433, 7.84867905, 7.84867905`; exact auxiliary lower bound `exp(2)>109/15>7` | Elementary analytic sign certificate plus floating display |
| SU2 bridge character | 16 ordinary 128-node continuous Haar radial integrals; maximum absolute Bessel discrepancy `2.22e-16` | Diagnostic of the exact character formula |
| Complete Gaussian source Gram | 36 cases `(q,d,k)` checked against both bounds in NR.14, with 96- and 144-node Gaussian/Gamma quadrature | Ordinary quadrature; largest order-change `1.87e-8` |
| U1 sector ordering | 8 exact-formula evaluations checking the charged-pair diagonal-center norm exceeds the actual one-body neutral norm | Floating guard; not another event |

The Gaussian test integrates the actual posterior square under the
forward binary Gaussian law, then the actual transported source weight.
It does not test only a monomial matrix diagonal. The high-dimension
values in the JSON are evaluations of the proved lower bound; no large
Gibbs sample is represented by those values.

No failure occurred in the final checker run. Before the final program
was written, an exploratory import of nonexistent `scipy.special.sinhc`
failed; the program uses the elementary continuous `sinh(x)/x` definition
with its value at zero. An exploratory text search included two missing
local root filenames; the already downloaded mid-intake metadata then
provided the exact source pins. Neither exploratory tool issue altered
the final mathematical hypotheses or is counted as an ETD event.

The actual target-lattice determinant metric, the connected cactus
complete-spectrum bound and the full transported-source asymptotics are
analytical proofs in `REPORT.md`. These finite/continuous controls do not
constitute their independent formal verification. No full4D Gibbs run,
interval spectral enclosure, external independent audit or Lean run was
performed. Same-model cross-reviews are explicitly labeled elsewhere.

## Additive NR3-D execution after late-intake deduplication

```bash
OPENBLAS_NUM_THREADS=1 python check_depth.py > depth_run.stdout 2> depth_run.stderr
```

Actually executed in the scratch late-work directory before the root-authorized
additive copy. Exit0, PASS, empty stderr, about0.31 seconds. The copied script
and JSON are unchanged; the first `checks.py` also remains byte-for-byte
unchanged. Root owns its independent replay record.

- 27 exact rational binary-divergence postprocessing certificates.
- 32 floating correlated two-cell Markov controls, retaining the tree
  orientation average and simultaneous projection. Complete finite source
  matrices are tested. Maximum commutator discrepancy `2.78e-17`, maximum
  data-processing excess `8.33e-17`. These are algebraic controls, not a
  finite-group replacement for SU2.
- Five continuous SU2 class kernels, each at64 and96 Haar quadrature nodes,
  with64 character terms, checking the actual Perron density, one-class
  spectral smoothing and Hellinger/eigenfunction lower bound. Maximum
  class-ratio resolution change `1.39e-16`. This is ordinary Nyström
  quadrature with no certified representation tail or full angular norm.
- 16 arithmetic checks of the displayed sufficient depth and its small-row
  prerequisite. These cases are evidence for the formula, not extra events.

The actual correlated SU2 all-source theorem remains analytical. The cold
complete rooted norm needed for a beta-independent spectral reserve is
inherited from the fully read ETD38 SC5, not inferred from these radial
quadratures. An exec-runtime replacement interrupted the first proof-file
write before it created the file; existence was checked and the write
reissued successfully. It did not interrupt or invalidate a checker run.
