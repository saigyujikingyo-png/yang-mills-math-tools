# Actual chiral source variance after full continuous group integration

Two retained research returns, both **PROVED-DRAFT** on specified
continuous Wilson cell complexes. Neither is a mass-gap proof for the
four-dimensional refining target.

1. [SV1](SV1-ACTUAL-CHIRAL-GRAM-SECTOR.md) identifies the entire
   inversion-odd physical sector on connected filled-cactus graphs.
   Its norm tends uniformly over the number/tree arrangement of cells
   to \((3-2\sqrt2)^3\). Full pair-Gram observation erases this sector
   exactly; a growing orthonormal determinant family gives explicit
   actual eigenmodes.
2. [SV2](SV2-ACTUAL-CHIRAL-SOURCE-VARIANCE.md) proves a quantitative
   lower bound for the actual conditional source-variance matrix on
   every coherent combination of those \(\binom M3\) sources. Scalar
   matching loss can vanish while this physical source variation
   remains positive. The exact bound pays the true Perron law and
   continuous bridge integration. Its fixed-depth cold constant is
   explicitly inadequate for the refining physical-time target.

The old Gram-orientation warning, paired angular transport factor,
filled-cactus overall gap, and EX3 variance identity are inherited and
count zero. [The event/source ledger](SOURCES-AND-EVENTS.md) records the
two retained returns, one rejected duplicate candidate, and a shortfall
of three relative to the provisional five-event aim for this stream.

## Reproduce

From the repository root:

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python research/convergence-airy-gccr-20261206/boundary-coherence-20261209/source_variance/check_source_variance.py

This produces [RESULTS.json](RESULTS.json) and
[EXECUTION.log](EXECUTION.log). It uses exact integer/rational algebra,
continuous SU(2) Haar quadrature, and actual rooted Wilson spectral
diagnostics. The floating spectral computations are not interval
certificates. It does not simulate the target four-dimensional Wilson
Gibbs measure.

## A small actual continuous-group diagnostic

Here \(r_\beta\) is the top actual rooted spin-one ratio and the chiral
source uses three adjacent cells with two original bridge edges.

| \(\beta\) | \(r_\beta\) | Chiral ratio \(r_\beta^3c_2(\beta)^2\) | Actual bounded class covariance |
|---:|---:|---:|---:|
| 4 | 0.1023045319 | 0.0001252036 | 0.0016538390 |
| 16 | 0.1581993784 | 0.0023660576 | 0.0014411837 |
| 64 | 0.1683962430 | 0.0042100813 | 0.0014039558 |
| 256 | 0.1707882655 | 0.0048280964 | 0.0013954473 |
| Analytic cold limit | 0.1715728753 | 0.0050506339 | 0.0013926747 |

The graph has no noncontractible electric sectors. It retains every
face of its defined cell complex, but does not pay restoration of
crossing faces on the target cubic lattice. Full source coverage and a
fixed-positive-physical-time nonperturbative estimate remain open.
