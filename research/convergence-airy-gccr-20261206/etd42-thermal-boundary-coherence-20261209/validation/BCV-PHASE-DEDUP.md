# BCV phase/coherence deduplication — ETD42-TBC

2026-12-09. Read-only reviewer: `boundary_coherence` agent.
Incoming proof commit: `b240c08e5058f83be01b110d23629f8db59e35bf`;
incoming live head supplied by the parent: `aa3c6a90`.
Read the complete incoming BCV main report and the full proofs
`BCV-IR1-SAME-CHARGE-PHASE-FAILURE.md` and
`BCV-IR2-COLLECTIVE-PARITY-COHERENCE.md`.

## Decision

**Agree with the parent's proposed zero new strict-event credit for both
local BC3 and local BC4 after this arrival.** The core original-Wilson
mechanism, inherited hypothesis, target quantity and quantitative return
are already present in incoming BCV IR1/IR2. Different primary-source
choices or independent derivation do not create a new mathematical event.
Preserve the frozen ETD41-named child package as historical work and
cross-check evidence; the current public round is ETD42-TBC. No frozen
code, results, proof files or checksum manifest was modified for this
review.

## Exact correspondence

| Incoming BCV | Local frozen result | Deduplication assessment |
|---|---|---|
| IR1 actual partial center `Z_x=R_L,x(-I)` | BC3 `U_x=R_L,x(-I)` | Identical operator on original links, same physical/electric-sector commutations and same crossing-face sign witness |
| IR1 equation (4), cross-window norm | BC3 equation (5) | Same cap separation and complete-window bound, including its `theta^-1/2+eta^-1/2` dependence |
| IR1 equations (5)–(6), actual Rayleigh collapse | BC3 equations (6)–(7) | Same spectral split and optimized `O(beta^-1/2)` vacuum loss; BCV also writes the direct fixed-theta extension explicitly |
| IR2 center Fourier projectors and `2^-b+3(C/beta)^(1/3)` density-state bound | BC4 complete pinched-operator bound | Exactly equivalent variational quantities; see below |

For a finite collection of parity involutions, let
`D(G)=sum_chi Q_chi G Q_chi`. Then, on the entire physical Hilbert space,

`sup_(rho>=0,tr rho=1,[rho,Z_i]=0) tr(G rho)
 =sup_chi ||Q_chi G Q_chi||=||D(G)||`.

This follows by decomposing a trace-one positive operator into its parity
blocks and taking pure-vector approximants to each block norm. It remains
valid for infinite-dimensional blocks. Therefore BC4's formulation as a
complete-operator norm does not distinguish it from BCV IR2's supremum
over all parity-incoherent states.

Local BC4 additionally records `D(G)>=2^-b G`, yielding the matching
fixed-b cold limit `2^-b`. This is the immediate positivity of the
identity term in the same unitary average and merits zero additional
event credit. Local BC3's equality of the two *complete* reduced density
matrices follows by the standard invariant carrier decomposition and the
scalar action `(-1)^m` on a charge block. It usefully sharpens the wording
of identical charge data, but does not add a separate dynamical mechanism
to the same center-phase construction. Its phase curve, oracle Ritz
compression and massive Gaussian control likewise remain zero-count
corollaries/controls.

BCV's geometry selects even `x_1` and arbitrary `x_2`, yielding
`b=(L_1/2)L_2`; local BC4 selected both transverse coordinates even.
The incoming denser selection is valid: each selected `01` witness
depends only on the two tangential neighboring normal links, so parity
separation in `x_1` already prevents another selected switch from flipping
that face. The extra local selection restriction was unnecessary, not
an inequivalent physical geometry or a reason for new credit.

## Mathematical cold checks

No error found in the incoming IR1/IR2 deductions under their displayed
ETD39/SD5 full-window hypothesis. Specifically:

- The partial center operations preserve full Gauss and commute with
  global electric sign transformations; they need not commute with G.
- The face-sign argument correctly separates spectral windows, and its
  Rayleigh conclusion requires the occupation estimate for every
  positive cutoff, not merely for the true vacuum.
- Nonempty products of selected center operations have a witness face,
  so the normalized character sum has error independent of the number
  of group elements. No Wilson independence enters.
- IR2's state-specific dephasing bound follows from the same IR1 bound.
  Its Parseval identity is correctly normalized by `2^-b`; the trace
  norm consequence uses the factor `1/2` for a trace-zero Hermitian
  difference tested against an effect `0<=G/lambda0<=I`.
- All scalar normalizations remain the actual common Perron root.
  No one-point bound for the coordinate vacuum has been transferred
  without cost to the kinetic-image window.

The independent proof reading is a same-session review, not an external
model audit or Lean replay. The main report's other BCV constructions,
interval calculations, source-variance theorems and thin-strip limits
were read for coordination only; their detailed proofs and programs were
not audited here. The inherited full-window input and the complete
four-dimensional fixed-physical-time contraction remain open at their
previous status.
