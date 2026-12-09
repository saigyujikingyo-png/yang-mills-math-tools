# ETD38 — physical Gram admission and complete quartic low spectrum

**Full ID:** ETD38-PHYSICAL-GRAM-QUARTIC-SPECTRUM. **Date:** 2026-12-09.
Initial live baseline `fec2cdf76673dd65e90b7c738928c70026acb23c`;
concurrent intake through ETD38 proof `da43e85e6c456b289f5b06a260bd3ed579876578`
and PST20 proof `78e72c35b4196e35c9c2e6ab08cae549f28554a4`.

[中文主报告](../ETD38-PHYSICAL-GRAM-QUARTIC-SPECTRUM.md) ·
[21-event ledger](EVENT-LEDGER.json) · [eight-program replay](REPLAY.json) ·
[check scopes](CHECK-RECORD.md) · [same-model reviews](REVIEW.md) ·
[source index](SOURCES.md) · [concurrent intake](CONCURRENT-INTEGRATION.md) ·
[remaining physical inputs](OPEN-INPUTS.md) · [provenance](PROVENANCE.json).

## Results and their laws

| Stream | Retained returns | Main result | Scope |
| --- | --- | --- | --- |
| [GI](root/README.md) | 6 | Sharp joint adjoint inverse moments; dense anchors, paid bad-event inverse and uniform normalized Green trace; mean-energy countercontrol; unregularized actual Ward transport without singular flux | Original4D Wilson conditional/physical bridge for GI1–5/GI7, with explicit period/box-fit conditions. GI6 is a continuous electric-graph control. |
| [SK](spatial_kinetic/README.md) | 6 | Actual spatial soft mode, quartic center coercivity, actual smoothing, eight-center complete low-spectrum limit and explicit electric splitting upper bounds | Specified finite Wilson graphs. The strongest eight-center theorem is on a three-link one-site commutator cell, not the target periods>=4 family. |
| [OP](orbit_physical/README.md) | 6 | Exact Bingham root sampler and scalar estimator; whole spatial source Gram asymptotics, growing degree, quadratic retained-link stability, unavoidable source motion, exact centered-neutral exponent | Original complete seam conditional at a coherent retained exterior, with all original plaquettes. Typical exterior and physical Perron/open-law admission remain unpaid. |
| [NR](neutral_replica/README.md) | 3 | Unavoidable negative exchange triangle; actual connected Wilson pair/source locking and a paid complete-source depth of O(beta+log M) | NR1 is a local actual4D physical-kernel statement. NR2 and NR3-D are restricted to the specified filled-cactus family. |

All analytic claims remain **PROVED-DRAFT**. The central strict count is
**21 retained returns against the inherited minimum20**. GI2 overlaps
ETD38 SN3 and SK1 overlaps ETD38 SC5/SC6; both count zero. The old NR3
tree charge-fusion extension also stays excluded. Its
local workstream ledger's exploratory target and shortfall are not the global
quota. The global count does not rewrite any previous round's16/20 record.

## Inherited source admission and the new unregularized response

If a nonnegative gauge-invariant observable Phi has a uniform moment bound C
in the exact middle bridge of the actual physical A², then

    P_theta M_Phi P_theta <= C theta^(-2) P_theta,
    P_theta=1_[theta lambda0,lambda0](A).

This is independently derived GI2, now credited to the already published
ETD38 SN3 mechanism and assigned zero new count. It is a full-source quadratic-form statement. For physical energy
at most E*, the price is exp(2aE*). This does not estimate a signed physical
propagator merely because Phi is an adjoint connection inverse.

GI1 extends the actual four-holonomy inverse range to every p<3. GI7
then proves strong partial W1,2 convergence of the actual ridge fields,
an exact true-law Ward identity without Gram-singular flux, and a
closable skew-symmetric physical first-order operator. It does not
assert essential skew-adjointness or a finite sign-changing flow.

## Strongest scoped spectral theorem

On the complete three-link SU(2) commutator cell, h=beta^(-1/3), the actual
rescaled operator has a norm-resolvent limit of eight copies of the physical
quartic Hamiltonian. In every center character and every fixed spectral level,

    lambda_(chi,j)=1-h epsilon_j+o(h).

The normalized neutral gap is h(epsilon1−epsilon0)+o(h), while the seven
leading electric losses are o(h). The common Perron root is the actual one.
SK7 further pays a nonoptimal actual upper bound

    1-lambda_(chi,0)/lambda0 <= 54 pi² beta^(-1) exp(-c sqrt(beta))
                              +2^(15/2) exp(-beta/256).

The explicit sufficient beta threshold is approximately4.96e14; this is
an asymptotic mathematical control, not a moderate-beta numerical estimate.
There is no matching lower tunneling bound or growing4D theorem.

## Reproduce

Run `python replay.py` in this directory with Python, NumPy, SciPy, SymPy and mpmath
at the recorded versions. The runner copies each of the eight frozen scripts
into its own temporary working directory, keeps the original bytes, executes
them concurrently with one numerical thread each, and writes fresh results
under `replay/` and a machine-readable `REPLAY.json`. The recorded final
execution retained the already verified five-program run and used
`python replay.py --only-new` for the three added scripts, without
repeating unchanged mathematical programs.

Author outputs remain separately retained. Exact finite Fraction identities,
ordinary floating quadrature, high-precision special-function evaluations and
analytic proofs have distinct evidence labels. The initial wrapper status-name
error and its correction are preserved in [REPLAY-RUNNER-REPAIR.md](REPLAY-RUNNER-REPAIR.md).
No mathematical tolerance or program was changed by that repair.

No external model audit, Lean run, target4D interval spectrum or full interacting
Wilson Gibbs simulation occurred. Fable remains paused. Historical ETD11 tail
bounds were not independently audited; GI1–GI7 do not use them. The main gate
and physical continuum mass gap remain **OPEN**.
