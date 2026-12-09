# BCV strip intake and deduplication

Date: 2026-12-09. Reviewer: `/root/infrared_dynamics`.
This is a read-only same-model concurrent intake, with **zero new event
credit**. No frozen subpacket or code was changed. The public integrator
had moved to ETD42-TBC when this intake was requested; final round naming
and the later concurrent ledger belong to the root.

## Material actually read

The complete incoming main report and all sections 1–6 of the DT results
were read, including the original-link kernel, compact-group tail proof,
fixed-b Hilbert–Schmidt lemma, DT1, DT2, DT3 and all scope controls.

| File | SHA256 |
| --- | --- |
| `incoming/BCV-ETD41-BOUNDARY-COHERENCE-SIGNED-SOURCES.md` | `a3a2f6eab0fa6c8e345cb4622e131d62e50fd1cd0f33f408ee4ebaffcb153e9c` |
| `incoming/BCV-RESULTS.md` | `1b7e2c4620a45924fd111e9ad7b305815534333de9b2839e7e9fe56cae99d778` |
| Frozen local `infrared_dynamics/REPORT.md` | `baeb7c996eb649c40738f8172ac60f628eb8187103039f57fb022c198f9fc268` |

The parent supplied abbreviated concurrent proof/live pins `b240c08e` /
`aa3c6a90`; the full commits were not independently retrieved by this
stream. The hashes above pin the actual bytes read. This review did not
rerun incoming code, audit external primary-source proofs claimed by the
incoming author, or review the separate BCV phase/Schmidt/SV proof files.

## Scope and mathematical return

No blocking error was found in DT2/DT3 at their explicitly stated
successive-limit scope. The one-cell-wide open strip has `3b+1` original
links and b faces, all retained, with complete Gauss projection. Exact
tree integration yields

`C_b=4I-A_b`, `sigma_k=4-2cos(k pi/(b+1)) in (2,6)`.

Its limiting physical first ratio is bounded by `(2-sqrt(3))^2`, because
the residual common SO(3) constraint removes degree-one vectors and
retains a degree-two radial excitation. The fixed lower covariance
endpoint is a transverse geometry scale. It is not a non-Abelian mass
generated on a growing-width spatial lattice.

The following steps were checked directly against the proof:

1. The Stieltjes formula for `f(t)=sqrt(1+4/t)/2` gives positive
   coefficients `a_k`. Since `||A_b||<=2`, its Neumann remainder is at
   most `C0 2^(-L-1)`, with `C0=(sqrt(3)-1)/2`.
2. Entrywise nonnegative coefficients and the row-sum bound `f(2)`
   imply diagonal dominance at least `1-sqrt(3)/2`. This pays the
   actual globally coercive compact-group trial and its Haar tails.
   Its rooted face transports are part of the construction.
3. Complete Gaussian normalization gives `1-F<=3b delta_L^2`.
   The actual map `V` from configuration to kinetic-Gram space improves
   this overlap. The full-space bound `q+(1-F)/F` then yields DT2 at
   the displayed logarithmic L(b). All normalizations are consistent.
4. DT3 uses the actual Gram trial, hence the ratio of the first two
   squeezed-state moments, rather than reusing the configuration-space
   Rayleigh value. Its positive Riemann integral gives
   `R_G=exp(-c_L b+o(b))` for each fixed L. The complete deflation
   lower bound then diverges, while the true cold spectrum remains
   uniformly separated from one.

The conclusion is `sup_b limsup_beta`, not `limsup_beta sup_b`. The
fixed-b Hilbert–Schmidt constants and the relative Perron error have
not been controlled uniformly in b. In particular this theorem cannot
be inserted into a physical refinement path by interchanging limits.

## Comparison with the frozen local IR packet

| Result | Incoming DT strip | Local IR1–IR5 |
| --- | --- | --- |
| Geometry | Width one, b adjacent filled faces | L by L filled planar square |
| Cold covariance endpoint | Stays above 2 | Tends to zero as L^(-2) |
| True complete physical gap | Constant cold reserve | Order 1/L |
| Failure examined | Fixed polynomial range gives Rayleigh fraction tending to zero | IR2 gives Rayleigh fraction tending to one while vacuum overlap tends to zero |
| Constructive repair | O(log b) polynomial range in rooted face coordinates | IR3 uses spatial-diameter actual propagation; IR5 uses O(log^2 L) global shifted solves |
| Limit order | Fixed b cold limit, then length | Fixed L cold limit, then square growth |

The contrast is already explained by the inherited rectangular sine
spectrum: at width W and length L the lowest covariance is
`4 sin^2(pi/(2(W+1)))+4 sin^2(pi/(2(L+1)))`. Width one leaves the first
term equal to 2; widening both directions removes that lower endpoint.
This observation and the old SK1/SK2 spectrum receive zero new credit.

### Conservative deduplication decision

- DT1 is the already identified two-face construction duplicate and
  remains zero; its deflation corollary is not a new event.
- Gaussian overlap formulas, squeezed-state moment identities, the
  general rank-one acceptance/lower inequalities, and the broad warning
  that fixed per-mode error can accumulate are shared tools, not fresh
  events on either side.
- DT2/DT3 should be preserved as already published incoming results.
  Their original-link strip construction is not an independent-cell
  simplification. This intake does not recount them locally.
- Local IR4's fixed-degree extensive-Rayleigh paragraph is a closely
  parallel mechanism and should not earn a separate event. Its separate
  quantitative soft-mode range obstruction has different hypotheses;
  final event credit is deferred to the latest concurrent ledger.
- DT2/DT3 do not by themselves contain IR2's two mesoscopic preparation
  exponents or its `R->1, O->0, Q>1` regime. Nor do they contain IR5's
  relative rational precision budget on an interval whose lower endpoint
  shrinks with the square size. These distinctions remain subject to
  additional incoming work, especially the later CBD packet.

The incoming U(1) control and the transverse boundary scale are essential
limitations. Both constructions repair collective vacuum coherence;
neither supplies the missing four-dimensional non-Abelian infrared
contraction. Analytic status remains **PROVED-DRAFT**, with no new
external, different-model, Lean or interval verification from this intake.
