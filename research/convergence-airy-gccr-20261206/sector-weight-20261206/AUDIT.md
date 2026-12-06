# Evidence, independent checks, and publication scope

2026-12-06. Base commit d363d825e7c77876e06b05859c178fe823218c2e.

## Mathematical status

| Item | Evidence and scope | Remaining input |
|---|---|---|
| Neutral purity plus charged weights implies full coarse norm contraction | Spectral proof for the same PSD compact transfer, finite traces and strict stated margins | Actual Wilson uniform margins |
| Heat-time amplification and purity monotonicity | Full positive spectral sums, Jensen and trace convergence | No spatial gluing follows |
| Three-coordinate seam adapter | Exact Fourier algebra at genuine positive Wilson temporal-twist circumferences | Three seam intervals and neutral purity |
| Complete positive electric heat-trace tail | Positive factorization, trace differentiation, min-max and Schatten bounds | Effective finite core and tail size |
| Magnetic approximation error | Operator and trace-norm bounds, finite return paths and Chebyshev remainder | Certified core arithmetic and chosen collar |
| Gauss/unicycle/homology tail | Representation-dimension inequality and positive cycle polynomial, rational infinite Bessel bounds | Large-graph efficiency and uniformity |
| 2^3 finite Wilson calibration | Actual isotropic operator, rank-one positive lower approximation, rational acceptance | Weak-coupling and volume scales |
| K4 relative spectra through jmax=6 | Actual finite-cutoff sparse calculations, independent 3j/CG normalization checks | Infinite cutoff and torus sector identification |
| Three-loop specification | All small magnetic matrix entries independently integrated over Haar | Larger cutoff and paid true-exponential/tail errors |
| SU(2) fixed orbit and U(1) flat path | Explicit gauge identities and zero-action path | No nodal conductance estimate follows |
| Four-background topology repair | Projector algebra; primary-source bundle formula | Actual background weights and dynamics |
| Single-twist neutral free purity | High-precision finite-mode oscillator sums | Tail interval, interactions and full-sector restoration |

The transfer is positive as an operator, not just Hermitian. Ordinary
Wilson A=MKM is PSD even with static signed plaquettes. General fractional
spectral time is valid for the purely spectral lemmas; Wilson Fourier
positivity is invoked only at an actual lattice circumference or with a
separately justified positive-integral representation.

The direct norm theorem does not assume a neutral Perron location: its
strict inequalities prove that location and simplicity. The neutral
electric sector is not the full centered physical-source space. The
Perron/Doob unitary and the direct sum over all charged sectors explicitly
close that bookkeeping step.

## Independent mathematical review

One internal agent developed the heat-trace certificate and reviewed the
root's actual finite Wilson calibration, including the 2^3 multigraph's
independent positive links, Jensen denominator, rank-one min-max, complete
trace tail, center neutrality, and rational acceptance gate.

A different agent developed the time-amplification and topology repair.
Root checked its interval adapter: the upper bound on neutral probability
must use upper seam endpoints. The final version includes that correction,
safe one-sided inputs, and exact checks. Root also removed the redundant
neutral Perron premise after independent confirmation.

The final cross-file review checked the magnetic error signs, positive
tail polynomial, and finite heat-trace interface. It added two scope
clarifications: repeated-edge magnetic words use their true step r=2,
and fractional powers do not automatically inherit a Wilson path-integral
seam representation.

These are internal independent derivations and reviews. They are not an
external Fable report, peer review, or a Lean-formalized theorem.

### Concurrent upstream integration

Before publication, the remote advanced through 16b3e51 and d1b5740.
These two commits added NEON-III-CENTER-BALANCE.md and
scalar/neon_iii_center_checks.py. They were fast-forwarded without
alteration. Separate internal reviews checked the untruncated one-vertex
odd-gap localization proof (sections 3a--3e), the 10/11 background barriers,
and the exact active-center common-law representation. The two review
notes here identify attribution, scope and explicit constants.

UPSTREAM-NEON3-CHECKS.json records only free_check() and center_check() from
the upstream script: 8,192 exact active-subset cases, actual 2^4 incidence
ranks and floating free sums. The upstream CG and spectrum functions were
not rerun in this additional check. This is separate from the nine-program
ROOT-REPLAY.json, and it is not counted as a tenth full-script replay.

## Actual numerical and exact execution

ROOT-REPLAY.json records a fresh replay of nine programs from the published
directory. No fixture was overwritten. It checks 3,562 output leaf values:

| Output type | Count | Comparison |
|---|---:|---|
| Integer | 1,308 | Exact |
| Boolean | 121 | Exact |
| String, including rational/rounded certified bounds | 601 | Exact |
| Null | 1 | Exact |
| Floating point | 1,531 | Numeric comparison; actual differences all zero |

Only execution timings and solver matvec work counters are excluded from
fixture comparison. The floating replay tolerance is the larger of a
1e-11 relative and a 1e-13 absolute allowance; this execution used none
of it. A replay
match is not an interval enclosure.

The scripts perform substantially more internal mathematical checks than
the number of summarized JSON leaves. For example:

- sector_trace_certificate_checks.py has 601 exact Fraction assertions;
- sector_time_controls.py checks 5,040 power-moment, 5,760 purity,
  1,680 Fourier-dominance, 720 interval-adapter, 720 one-sided-adapter,
  240 seam, 240 direct-contraction, 256 coordinate-order and 36
  four-term-projector cases;
- the 2^3 homology computation enumerates all 131,072 closed parity
  chains, and includes 4,096 local singlet multiplicity controls;
- three_loop_haar_check.py certifies the cubature moments in
  Q(sqrt(5)), then independently checks all entries of three 99-by-99
  matrices in floating arithmetic;
- the small K4 replay includes the previous packet's independent
  normalized 3j/CG implementation and 62 exact local sign identities.

The larger K4 batch jmax=4,5,6, beta=1,4,8,16 was actually executed earlier
in this same work session. It completed in about 248 seconds. Root's quick
replay does not repeat that batch; it pins SPARSE-K4-LARGE.json by SHA-256
and repeats the smaller construction/spectral cross-checks. The largest
solver residual divided by the leading eigenvalue is below 7e-16, which
does not bound the representation tail. The reported 31.56 MB is the
largest W CSR storage only, not measured peak memory.

SPARSE-EXECUTION.json is the sparse agent's execution provenance;
ROOT-REPLAY.json is the new directory's integrated reproduction. Neither
reports production Monte Carlo. No new Monte Carlo chain was run.

## Failed gates are preserved

The low-cutoff K4 spectral ordering can reverse again at a larger cutoff.
The three-loop bare magnetic truncation can yield p_odd>1/2, contradicting
the positive seam of the true Wilson model. Both outcomes are retained as
diagnostics; no logarithmic vortex free energy is inferred from an invalid
probability. The beta=1/4 finite Wilson rank-one estimate also explicitly
rejects its own gate.

An exact N-oscillator massive neutral control additionally records the
volume limitation of the purity method: its gap remains m while its
whole-box purity is [tanh(mt/2)]^N. The proposed finite-box input is uniform
under lattice refinement; a separate excitation-sensitive spatial
extension remains required. A global thermal purity floor in arbitrary
volume is not silently added as a physical premise.

The proof therefore does not infer a physical gap from a small solver
residual, a projected free oscillator sum, a zero-action configuration,
an unweighted nodal set, or an abstract positive-shadow comparison.

## Sources and continuity

SOURCES.json pins the incoming user attachment by SHA-256 and describes
the limited uses of primary literature. SciSpace discovery was used to
search truncation literature. Unverified mass-gap claims returned in broad
search were not adopted. The primary papers were checked directly.

The positive electric truncation is inherited from the earlier repository
packet and is explicitly credited in THERMAL-TRACE-CERTIFICATE.md. The new
contribution is its complete sector heat-trace enclosure, associated
certification and geometric corrections.

The parent research README receives a new latest-status section. Three
earlier SHA256SUMS files are refreshed solely because they include this
README and each other's manifests; old theorem/code/data contents remain
unchanged. The new manifest covers this packet, those manifests, the
parent README and the older independent K4 source files used for replay.

This is an additive research-branch update. Main is not merged. The
Chinese handoff is prepared for review; no message to an external
collaborator was sent.
