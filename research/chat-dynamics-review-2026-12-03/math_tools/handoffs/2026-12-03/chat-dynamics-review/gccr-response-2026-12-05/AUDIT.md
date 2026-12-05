# Verification record and limits

## Fixed inputs and independent review

- Original joint request: PR #1, comment 7438975213, 2026-12-05 13:43:12 UTC; COL-66–68 at `59fbc6175f796068b8698b4bf366f91171bc10e8`.
- New update discovered during the work: comment 7439186222, 13:58:41 UTC; COL-69–71 at `51ed5183cc2acc7f291f85063a5f40b7b5586a50`.
- Parent of this response: `53b26a35da57f8c63ce85313de5b66934588c851` on the independent Chat review branch. The source branches are not merged.

Root read both pinned mathematical notes and all new proofs in this packet. Three GPT-6.2-sol sub-agents, using the user's previously authorized high reasoning setting, separately handled (a) the conditional/Schur audit and finite-contact certificate, (b) the original-action non-Abelian and second-colour analysis, and (c) the physical coarse-label failure tests. Cross-review covered the high-field Perron estimate, the nonrecursive contact residual, the low-curvature loop geometry, and the exact two-colour strip action and positive twisted trace. Two equation-number references in the coarse-label note were corrected. No blocking analytic error was found within this review; this is project-internal review, not external peer review or formal verification.

The final open-time strip variant fixes one common legitimate exterior with opposite direction-two endpoint fields. Root checked their exact cancellation and the common normalization. The raw periodic trace is explicitly distinguished from the physical gauge-projected thermal trace. Its row transfer runs in space, not in physical time.

## Reproduction

Run `python3 -I -B check.py` in this packet directory with NumPy and Node available. `CODEX_PRIMARY_RUNTIME_NODE` may point to Node. Python assertions must be enabled. The unified runner copies scripts and the two frozen inputs into a fresh temporary directory. It executes each script, compares newly generated output with the frozen report, and verifies the aggregate. It does not reuse a copied child report as if it had just been generated.

| Suite | What is checked | Arithmetic |
|---|---|---|
| `root/check.py` | 142 projection, Perron normalization, noncommuting split, Schur and high-field constant controls | Exact rational |
| `audit/check.py` | Original 1,648-assertion checker byte replay; 1,861 additional conditional-channel and contact/residual controls | Exact rational finite models |
| `physical/check.py` | Original lattice center/parity geometry, hidden low-curvature loops, original-kernel cap and scope controls | Exact quaternion, integer and rational controls |
| `nonabelian/check.py` | 25 quaternion Fricke pairs, 16 plane swaps, 576 center plaquettes, 504 oscillator allocations | Exact controls; radial quadrature separately floating point |
| `audit/latest_check.py` | Original 15,046-assertion checker byte replay; 30 additional randomized-contact, hybrid and threshold controls | Exact rational controls; two window estimates separately 60-digit decimal |
| `nonabelian/latest_check.py` | Two-colour Wilson plaquettes, electric bonds, open endpoints and exterior cancellation; six finite positive twisted traces | Exact rational controls; 12 Gaussian determinant comparisons separately floating point |

Root cold replay is recorded in `CHECKS.json`. Original Node output hashes and runtime versions are in the two audit reports. These exact checks are finite controls for identities and geometry. They do not establish any weak-coupling Wilson matrix entry or a statistical error bound. The floating-point diagnostics are neither interval enclosures nor proofs of a uniform asymptotic remainder. Original inputs are preserved byte-for-byte, with blob IDs and SHA-256 hashes in `SOURCES.json`.

## Remaining gates

1. The high-field cutoff is on total slice action density. It pays an original-action omitted block, not arbitrary small-block boundary conditions.
2. COL-70's mesoscopic deletion relies on the specified matching inequality for beta(a), uses a potentially enormous observation, and retains a finite but uncontrolled collective matrix.
3. A positive second-colour action difference is only a conditional background comparison. Uniform energy requires the actual remaining modes, kinetic part, sector coverage and physical ground subtraction. The single-strip relative difference can vanish as the strip grows.
4. The original-kernel coarse-label failure tests concern a sufficient worst-case comparison, not the actual omitted spectrum. The fixed-lattice winding upper bound concerns a regime that does not include the matched continuum trajectory.
5. Whole-source Schur positivity at a fixed physical target, uniform cutoff/volume passage, and the required continuum/phase identification remain open.

No new Wilson production chain, external-model session, Lean run, automatic main merge, controller wake-up or proof of the Yang–Mills mass gap occurred in this round.
