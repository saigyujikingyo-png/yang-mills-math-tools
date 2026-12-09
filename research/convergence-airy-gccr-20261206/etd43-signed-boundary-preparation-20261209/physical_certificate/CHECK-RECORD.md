# Executed checks and scope

The frozen script `checks.py` was executed successfully with

    python checks.py --out results.json

from this packet directory. Its unchanged bytes were then copied to a fresh
temporary directory inside the packet and executed there. The second run
exited 0, emitted empty stderr, and reproduced `results.json` byte for byte.
The actual command, temporary working directory, stdout, duration and hashes
are in REPLAY.json. The temporary duplicate work directory was removed after
the successful comparison; the record and results are retained.

## Exact finite algebra

- 121 exact SU(2) character fusion identities for 0<=n,m<=10.
- 31 exact character weight-square sums m(m+2)/3, 0<=m<=30.
- 31 exact finite trigonometric/Chebyshev character identities.
- 64 exact characteristic-polynomial checks of the shared-edge Casimir
  blocks for 0<=n,m<=7, including all allowed angular j channels.

These are exact finite algebra checks of the displayed formulas. They are
not substitutes for the complete basis and all-mode proofs.

## Outward scalar Bessel intervals

Eight beta values, 1,2,4,8,16,32,64,128. Positive rational I_n series are
summed through k=2 beta+100, and the first omitted term is bounded by its
exact geometric tail. Exact Fraction division encloses c_1=I_2/I_1. The
reported lower c_1^4 and upper c_1^3 decimals are rounded outward by integer
floor/ceiling. This is an **EXACT-SCALAR-INTERVAL** computation, conditional
on PC1's analytic proof for its spectral interpretation. It is not a
standalone interval eigensolver certification of a full Wilson spectrum.

## Continuous floating diagnostics

Six beta cases 2,4,8,16,32,64, each with complete angular basis in winding
blocks m=0,1,2,3,4. The magnetic factor is evaluated by actual continuous
Jacobi/Haar quadrature; it is not the exponential of a compressed
multiplication matrix. Shared-edge kinetic blocks use the full Casimir
matrix. The n cutoff is R=22,24,30,38,48,64 respectively. Its actual
all-n operator-tail bound c_(R+1)^3 c_m^3 is displayed, evaluated in floating
point. The complete m>=5 relative tail bound c_5^3 follows from PC1.
All these eigensolver/quadrature numbers are **NUMERICAL-DIAGNOSTIC**.

There are also 105 independent continuous quadrature checks of the
fundamental score identity, with maximum absolute error
`2.812750032887834e-13`; 500,050 sampled global character-deficit inequalities
(minimum observed slack zero); and 15 numerical evaluations of the
analytic physical-window rank lower bound. These computations test concrete
normalizations, coupling and character-cost claims; they do not raise the
evidence status of the analytic drafts to independent or formal validation.

No additional beta runs or optional tests were added after this validation.
All checks and replay earn zero new ETD events.

## Frozen execution hashes

- checks.py SHA256:
  `921ee2f7d7fe049e18b7955b7bc77f7a1d00b0ceaf02562024374408bcdb1cca`
- results.json SHA256:
  `bcfcff2880f425135c0f97ddd1b7974ccfee3f2cba26f8db2b323e12ef226694`

The complete packet manifest is HASHES.sha256 and deliberately does not
include its own hash. Root may add a separate publication/replay record
without changing the frozen source/results.
