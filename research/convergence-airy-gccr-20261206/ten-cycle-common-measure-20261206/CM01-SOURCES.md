# CM01 — retrieved source, operation, and scope ledger

Date: 2026-12-06. One genuine ETD cycle at `P1-PHYSICAL-BRIDGE-RATE`.
The trigger was written in `CM01-TRIGGER.md` before the targeted retrieval.

## Actual new retrieval

The obstacle was specific: ETD07 GF3's small finite-energy lower bound did
not show whether its whole-slice frame event is actually rare. The return
needed an upper bound under the same normalized Wilson even law, allowing
adaptive tree and axis selection.

1. **NIST DLMF, 10.32.2 and 10.25.2.**
   - https://dlmf.nist.gov/10.32.E2
   - https://dlmf.nist.gov/10.25.E2
   - Read the displayed integral and positive power series for modified
     Bessel functions. Substituting order one identifies the S3 normalized
     staple integral as `Z(kappa)=2 I1(kappa)/kappa`.
   - The polynomial supremum-density ceiling is proved directly by a
     spherical cap below CM4; no unquoted special-function inequality is
     needed. The series is used for finite rational checks only.

2. **Grid Python Toolkit: original SU(2) heatbath implementation.**
   - Fixed commit: `74d9c547d3d10f03248ae528859496f828cf3d5c`.
   - [Pinned source](https://github.com/lehner/gpt/blob/74d9c547d3d10f03248ae528859496f828cf3d5c/lib/gpt/algorithms/markov/su2_heat_bath.py).
   - Read the stated exponential staple target, subgroup normalization,
     scalar/quaternion generation, and update checks. Retrieved the fixed
     commit through the GitHub contents endpoint after the browser search
     endpoint could not reopen that pinned file. The full source was read;
     the upstream program was not executed or re-certified.
   - The toolkit's acronym GPT means Grid Python Toolkit. This is a lattice
     implementation by Christoph Lehner and collaborators, not an OpenAI
     model result. No such model attribution is made.
   - Distilled operation: normalize the exact conditional exponential law
     before estimating its density. Then use conditional-mixture domination,
     not an independent-Haar replacement of the Wilson ensemble.

3. **Kennedy–Pendleton (1985), scope limitation.**
   - [Publisher record](https://www.sciencedirect.com/science/article/abs/pii/0370269385916326).
   - The publisher metadata/abstract was accessible; the attempted PDF was
     not. We did not read its full proof, and do not use the abstract as a
     mathematical proof. The exact conditional Wilson formula is derived
     directly and checked on the original period-two cell in this packet.

Actual targeted web terms included the SU(2) heatbath staple density,
Kennedy–Pendleton normalization, and the S3/Bessel integral. SciSpace was
also queried for the normalized SU(2) single-link law. Its returned set
mostly concerned unrelated recent mass-gap claims and did not supply the
needed primary derivation; none is counted as verified mathematical input.

## Returned derivation

`CM01-ACTUAL-ALIGNMENT-RARITY.md` derives, in order:

- `||f_h||_infinity <= 32(1+6 beta)^(3/2)` for the actual free fine link;
- a joint chord density ceiling by iterated conditional mixtures;
- the exact Haar codimension-two simplex volume;
- the explicit adaptive-axis and spanning-tree union prices;
- an actual-even-law rational probability upper bound below `10^-300`
  at beta=23/10, V_s=128, even after all admitted tree/axis choices.

The geometric argument and rational acceptance are original derivations in
this packet. They are not attributed to the external sources. The result
excludes this specified full-slice microscopic certificate as a useful
positive-density mechanism; it does not exclude actual kernel contraction
or prove a physical mass gap.

## Public model method cards reused, not newly audited

The existing source atlas and preceding packets contain public OpenAI,
Anthropic and DeepMind capability cards. This cycle reuses their operational
lessons: identify the exact object and normalization, distinguish a failed
bound from a counterexample, construct a finite falsification target, and
make acceptance exact. It does not claim a new review of their remote
proofs, access to internal models, or a formal proof replay. The new external
retrieval above is the source trigger counted for CM01.
