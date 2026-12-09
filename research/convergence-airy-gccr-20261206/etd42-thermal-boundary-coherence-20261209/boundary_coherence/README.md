# ETD41 — thermal boundary coherence subpacket

Date: 2026-12-09. Initial actual head:
`e1a424c19cc205fcf4473c560eec08178b52f046`. Public round name advanced
to ETD41 to preserve the concurrently arriving ETD40-PKR work. The work
directory name remains `etd40-work-20261209/boundary_coherence`.

## Main research return

Thermal boundary charges are necessary but are not enough to specify an
admissible joint vacuum. This packet provides two sharper obstructions:

1. In the original-link split, the SU(2) carrier singlets force a large
   raw Schmidt rank. The bound keeps arbitrary charge correlations and
   arbitrary internal multiplicities. For `s` switch vertices, a trial
   whose rank satisfies `R<=beta^((1/2-epsilon)s)` has vanishing true
   Perron-relative Rayleigh weight under ETD39's full-window hypothesis.
   The single-switch refinement already excludes `R=o(beta^(3/5))`.
2. Even the exact two reduced density matrices do not determine an
   adequate cross-boundary phase. A partial center rotation of the true
   kinetic vacuum preserves both complete marginals, every joint charge
   probability, every conditional multiplicity density and every global
   electric sector, but changes its actual Wilson Rayleigh ratio from
   one to `O(beta^(-1/2))`. Removing all parity coherence at `s` separated
   switches gives an actual positive operator with norm ratio between
   `2^(-s)` and `2^(-s)+O(beta^(-1/3))`.

These are statements about the original interacting operator, conditional
on the precise inherited full-window occupation inputs. They neither
replace the external links by independent samples nor delete crossing
magnetic interactions. They exclude specific trial/reference choices;
they do not prove an infrared contraction or a mass gap.

## Complete proofs and contract

| File | Content and logical status |
|---|---|
| `CONTRACT.md` | Actual law, original-link split, kinetic-image window, all sectors and explicit conditional inputs |
| `BC1-THERMAL-CARRIER-SCHMIDT.md` | Exact invariant carrier decomposition; correlated collective rank and entropy lower bounds |
| `BC2-LOW-RANK-RAYLEIGH-NOGO.md` | Complete-window rank obstruction to actual Perron Rayleigh reserve |
| `BC3-SAME-MARGINAL-WRONG-PHASE.md` | Same-two-marginals actual Wilson phase counterexample; exact phase curve and massive Gaussian control |
| `BC4-PARITY-PINCHING-LOSS.md` | Positive whole-operator parity pinching loses the actual Perron scale |
| `SOURCE-READING.md` | Exact original source reading scopes, discovery versus proof, access failures |
| `INITIAL-OBSTACLES.md` / `EVENT-LEDGER.json` | Triggers, returns, deduplication and conservative event accounting |
| `BW-COLD-REVIEW.md` | Separate derivation audit of the parent's BW1/BW2 band construction and no-go |
| `IR-COLD-REVIEW.md` | Separate audit of IR3/IR5; one truncated diagnostic upper label corrected and output provenance checked |
| `BDR-DEDUP-REVIEW.md` | Incoming stronger joint-capacity proof audited; BC1/BC2 assigned zero new event credit |

After the initial packet freeze, parallel BDR arrived at actual commit
`d40e0478e61623c76158b1da538c68f610002103`. Its R1 overlaps BC1/BC2 and
its R2 gives the stronger raw-rank floor `beta^(s-o(s))` on a growing
two-plane cut. The parent's central ledger therefore assigns **zero
new strict cycle credit to BC1 and BC2**, while preserving these proofs
as a cross-check and single-switch refinement. BC3/BC4 are distinct.
The initial trigger and candidate ledger is deliberately retained as
history; the arriving-work review records the current accounting.

The group decomposition, physical center commutations, exact marginal
identity, and finite-group pinching algebra are unconditional. The
whole-Wilson spectral consequences are **PROVED-DRAFT, CONDITIONAL** on
the ETD39 (O)/(PW) full-window input, which in turn retains ETD38-SD5's
RP/free-energy assumptions and unaudited draft status. The vacuum-only
overlap variant has the explicitly weaker AT2/no-RP dependence. We do
not upgrade those inherited statuses.

## Executed verification

Reproduce with:

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python etd40-work-20261209/boundary_coherence/check_boundary_coherence.py
```

The executed run wrote `boundary_coherence_results.json`,
`boundary_coherence_checks.log`, and an empty
`boundary_coherence_checks.stderr`; final status is `ALL_CHECKS_PASS`.

| Test family | Actually executed | Scope |
|---|---:|---|
| Exact complex carrier and both-marginal identities | 12 matrices | Rational/symbolic finite algebra |
| Arbitrarily correlated joint charge laws | 24 laws, 240 rank inequalities | Exact fractions; no independence |
| Complete parity pinching | 9 PSD matrices | Exact phase sum and Fourier projectors |
| Phase curve identities | 24 | Exact rational complex phases |
| Associated two-dimensional Ritz identities | 12 matrices | Exact rational eigenvalue identity |
| Original spatial torus geometry | 6 tori, 154 switches, 6,370 witness sign entries | All original faces retained |
| Continuous-group rational quaternion identities | 120 four-link configurations | Exact fractions, full gauge and partial center |
| Actual continuous SU(2) one-face spectrum | 9 couplings | Floating diagnostic, no interval core |
| Actual continuous U(1) one-face control | 3 couplings | Floating diagnostic; not thermodynamic Maxwell |
| Actual massive Gaussian spectral sum | 5 parameters | Exact fractions at physical time `log(2)` |

One early script run encountered an unevaluated symbolic trace equality;
explicit symbolic simplification repaired the check. The final run is
the recorded successful execution; no theorem or inequality was weakened.
The right reduced density matrix was also written explicitly in its
original ket basis, `T.T @ conjugate(T)`, instead of the transposed Gram
convention. Both have the same phase-invariance conclusion; the final
script checks the actual density matrix in that fixed basis.

The SU(2) calculation uses the full four original links and continuous
Haar character fusion. It is deliberately separate from the parent's
connected two-face graph calculation. The reproduced spectrum itself is
an inherited control and is **not** an extra ETD event. Its new checks are
the exact same-charge phase and parity pinching diagnostics:

| beta | Actual full second ratio | Wrong parity phase Rayleigh | Full parity-pinched norm ratio | Raw Schmidt rank for 90% fidelity |
|---:|---:|---:|---:|---:|
| 4 | 0.0391168691 | 0.253242710 | 0.748020759 | 4 |
| 8 | 0.0334060919 | 0.00251958031 | 0.519197912 | 10 |
| 16 | 0.0311883988 | 7.34073285e-8 | 0.500043341 | 26 |
| 64 | 0.0298407828 | unresolved below 1e-12 | 0.500000000 | 197 |
| 256 | 0.0295362293 | unresolved below 1e-12 | 0.500000000 | 1,590 |

The positive Haar factor computation of the original Rayleigh value
agrees with the eigenvector value to at most `1.9984e-15`. Sub-resolution
phase values are retained as raw diagnostics only. The omitted-operator
cap used here is the safe `2 c_(R+1)^2` after shifting the magnetic
multiplier below one; it is evaluated floating and is not an interval
certificate of the complete graph spectrum.

For the massive Gaussian control,
`H_r=S(r)(N_L+N_R)S(r)^*` has the exact complete gap one. At
`tau=log(2)` its complete nonvacuum norm is `1/2`, independent of `r`.
The wrong-phase Rayleigh ratios for `t=tanh^2(r)=1/4,1/2,3/4,9/10,99/100`
are approximately `0.42857,0.14286,0.02703,0.00369,0.00003367`, with the
same two marginals. Thus failed phase-blind trials are compatible with
an entirely well-behaved massive physical spectrum.

## Deductions, construction and remaining gap

The fixed carrier singlets can be encoded symbolically in a symmetry
adapted tensor. Hence the raw-rank bound is not a lower bound on the number
of free variational parameters. Conversely, even full carrier and marginal
information is insufficient without the actual relative phases. A coherent
two-parity span containing the exact vacuum provides an exact Ritz control,
but depends on the unknown vacuum and is not a constructive algorithm.

The parent BW2 supplies a genuine positive, paid finite charge-coherence
band construction, while the companion `boundary_dressed` agent supplies
an explicit continuous two-face dressed trial. This child independently
checked BW1/BW2's forms, domains and constants; it does not count or
republish those proofs as its own.

Still **OPEN**: independent audit of the inherited full-window inputs;
an explicit joint boundary state for the original growing Wilson lattice
with positive uniform actual Rayleigh reserve and complete residual
control; the full fixed-physical-time nonvacuum norm; spatial extension;
continuum existence and physical spectrum matching. No independent human
or model review, Lean execution, full 4D Wilson Gibbs sampling, or target
lattice interval spectrum is claimed.
