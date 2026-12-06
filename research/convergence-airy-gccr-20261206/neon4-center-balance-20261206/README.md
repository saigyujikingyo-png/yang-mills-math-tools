# Neon IV: exact center balance, corrected seam surgery, and a coarse-action gate

2026-12-06. Research proof and audit packet. The finite statements are proved
under their displayed hypotheses and accompanied by exact controls. They are
not a proof of the four-dimensional continuum mass gap or an externally
refereed/Lean-certified release.

## Result

The useful center-balance identity survives the fourth-round review. We now
have an explicit mixed-action sufficient criterion for making its unsigned
detector small, together with a corrected container identity and two exact
counterexamples that remove unjustified shortcuts.

For center-sensitive interaction activities `p_alpha`, specified filling
areas `a_alpha`, and their shared-edge adjacency graph, the criterion is

\[
 Q>1,\qquad
 \sup_\alpha\sum_{\gamma\sim\alpha}p_\gamma Q^{a_\gamma}\le\tfrac13.
\]

It implies, for `A=N2*N3`,

\[
 |b|\le\Pr_{\rm ref}(E_{\rm det})
 \le2Q^{-A}\sum_\alpha p_\alpha Q^{a_\alpha}.
\]

All terms must be taken from the actual coarse density, with common temporal
and magnetic twist normalizations. An arbitrary positive background is
allowed if it is independent of every summed or compared binary variable.
Long loops and pure twist interactions must remain in the criterion or be
paid as an explicit tail. See the full
[CB-3A theorem](CB3A-MIXED-CENTER-PEIERLS.md) and its
[independent analytic review](CB3A-INDEPENDENT-REVIEW.md).

For plaquettes alone, `p=1-exp(-2*beta)`, maximum degree 20 and filling area
one give the explicit sufficient range `p<1/60` and

\[
 b\le2N_p p(60p)^{A-1}.
\]

The rational version uses `p<=2*beta`, so
`b<=4*Np*beta*(120*beta)^(A-1)` when `120*beta<1`.
On the actual finite Wilson geometry `4^3 x 8`, at `beta=1/320`, this is
`b <= (192/5)*(3/8)^15 < 1/40000`. At `beta=1/400`, the bound improves from
the concurrent PW5 value `2.74877906944e-5` to `4.4079842304e-7`.
These are strong-coupling finite-box analytic calibrations, not measured
coarse couplings or continuum evidence.

Before publication, the research branch supplied a sharper concurrent
[rooted-stack bound](../CB3A-WEIGHTED-TOPOLOGY.md). Its
[independent review](CONCURRENT-CB3A-REVIEW.md) passed and its script was
replayed. With `z_*=18^18/19^19`, `v_*=19/18^2`, it gives

\[
 |b|\le N_0N_1v_*\left(p/z_*\right)^{N_2N_3},\qquad p<z_*.
\]

This is the current tighter plaquette certificate. On the same `4^3 x 8`
box, `beta=49/10000` has exact rational upper bound
`b<2.267718e-5<1/40000`; at `beta=1/200` this sufficient estimate fails
the budget. The 60-count result is retained as an independently derived,
more conservative mixed-action criterion. The actual physical RG entry
has not been established by either count.

## Audit changes

- **CB-0:** keep the exact binary witness and monopole-inactivity identities.
  The forced label is rigorously an obstruction on the active cell complex.
  A global `w_2` interpretation for every rough SO(3) configuration needs
  additional geometric hypotheses. An explicit rough SU(2) configuration
  shows why reference compatibility alone is insufficient.
- **CB-1:** keep `b=E_Q product_r b_r`, with the complete shared temporal
  label and genuine common skeleton measure. A boundary-correlation
  estimate is essential. An exact finite Z2 gauge model has both local
  signed means zero but a strictly positive product mean.
- **CB-2:** keep triangular Haar preservation. Independent RP2 transport
  signs do not guarantee a magnetic flip. A flat full-lattice SU(2)
  counterexample leaves every plaquette equal to the identity. The
  concurrent paired-seam construction retains the missing common sign and
  provides the correct relative-action budget.
- **CB-3:** the finite activity theorem is valid with arbitrary common
  center-blind background, but it is group-blind. The genuinely non-Abelian
  requirement remains a certified exact RG trajectory entering the
  activity window. A fitted `beta_eff=O(1)` is not that result.

The [Chinese fourth-round reply](NEON-ROUND4-REPLY.md) is the main handoff.
The [audit ledger](AUDIT.md) distinguishes proved identities, corrected
statements, exact finite controls and remaining physical inputs.

## Files and reproducibility

| File | Purpose |
|---|---|
| [CB01-AUDIT.md](CB01-AUDIT.md) | Corrected active-complex and multi-container proofs |
| [CB2-SURGERY-AUDIT.md](CB2-SURGERY-AUDIT.md) | Exact paired-sign correction and flat SU(2) counterexample |
| [CB3A-MIXED-CENTER-PEIERLS.md](CB3A-MIXED-CENTER-PEIERLS.md) | Mixed-action theorem, weighted tree count, tails and rational gate |
| [RG-INTERFACE-AND-LIMITS.md](RG-INTERFACE-AND-LIMITS.md) | Exact blocking requirements and relative partition-ratio error lemma |
| [CB3A-INDEPENDENT-REVIEW.md](CB3A-INDEPENDENT-REVIEW.md) | Separate proof review of the weighted witness bound |
| [CONCURRENT-CB3A-REVIEW.md](CONCURRENT-CB3A-REVIEW.md) | Review of the tighter nonbacktracking count, stack roots and mixed edge-incidence criterion |
| [P0-ANTIPODAL-COLLAR-REVIEW.md](P0-ANTIPODAL-COLLAR-REVIEW.md) | Focused confirmation that the existing S3 collar bound includes both scalar poles |
| [SOURCES.md](SOURCES.md) | Primary references and the limited claims supported by each |
| [ROOT-REPLAY.json](ROOT-REPLAY.json) | Actual root replay of all four new check programs |

Run from this directory, without Python optimization:

```bash
python -I -B replay_checks.py
```

The driver runs `cb01_checks.py`, `cb2_surgery_checks.py`,
`mixed_center_peierls_checks.py`, and `rg_interface_checks.py`, and compares
their parsed JSON with the recorded outputs. It also replays the inherited
`../../../scalar/paired_seam_check.py` and the concurrent
`../../../scalar/cb3a_checks.py`. Python 3.12.16, SymPy 1.14.0 and
NumPy 2.3.5 were used. The script outputs are deterministic; the replay
report additionally records elapsed times.

The new controls include exact GF(2) ranks, 6,144 twist-relocation face
identities, a complete finite Z2 container sum, 4,096 Pauli corner checks,
flat SU(2) lattices at sizes 2 and 4, 512 mixed-action inclusion bounds,
432 rooted connected-set bounds, and 512 relative-error budget checks.
No four-dimensional Wilson production Monte Carlo was run.

The manifest is checked from the repository root:

```bash
sha256sum -c research/convergence-airy-gccr-20261206/neon4-center-balance-20261206/SHA256SUMS
```

## Integration provenance and remaining gap

The incoming report refers to `d1b574040a362e00d228313540bffbc59d3ca68319`.
This packet was integrated after fetching the research branch at
`b6d33daa2c06226b2fc0adddb1343af4bbd93a17`, then fast-forwarded to
`a90178f4f0c8e61969ac3c2705c93301f82f6607` before publication. The earlier concurrent
[PAIRED-WEYL-SEAMS.md](../PAIRED-WEYL-SEAMS.md) already supplies PW1--PW5:
the valid paired seam, exact rejection/overlap formula, and original
80-count strong-coupling bound. We preserve and credit those results.
The new count improves that finite bound; it does not constitute a new
confinement mechanism.

The later `CB3A-WEIGHTED-TOPOLOGY.md` contribution is explicitly credited
for the tighter stack-root/nonbacktracking certificate, the edge-incidence
form of the mixed criterion, and the additional spatial-twist seam
counterexample. It is preserved, not replaced by the looser count here.

Internal parallel agents performed the separate audits; no external Fable
session or message to Neon was sent. No branch merge or main-branch change
is part of this packet.

The active physical input is now precise: prove small center-sensitive
activities, their complete tail, or an alternative signed/paired-seam
balance estimate at a fixed physical scale, uniformly in refinement.
Then retain neutral purity, the required electric sectors and the actual
Wilson spatial gluing estimates. The numerical `1/4097` ascent threshold
has not been imported as a theorem. The continuum and infinite-volume
problem remains open.
