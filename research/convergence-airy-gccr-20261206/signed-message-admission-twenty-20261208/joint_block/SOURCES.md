# Primary-source reading and transplant scope

All links below were actually retrieved during this round. These sources
supply mechanisms at the exact scopes stated; our21-face statements are
new draft derivations. Public OpenAI/Anthropic/Google artifact refresh is
centrally recorded by root and adds no event here.

| ID | Primary source and read location | Mechanism used | Boundary |
|---|---|---|---|
| J1 | Ilya Chevyrev, Christophe Garban, *Villain Action in Lattice Gauge Theory*, J.Stat.Phys.192:38(2025), [publisher PDF](https://link.springer.com/content/pdf/10.1007/s10955-025-03420-1.pdf), Section3 Lemmas3.2–3.3 and proofs, pp8–10 | Central convolution commutation and retaining the ordered boundary holonomy when merging exact Haar integrals | Their planar-volume theorem/carpet limit is not applied to a4D Wilson volume |
| J2 | David Tong, *Gauge Theory*, [author chapter4 PDF](https://davidtong.org/pdfs/teaching/gauge-theory/gauge4.pdf), Section4.2.1, Eq4.8 and closed-loop construction, printed pp206–208 | Original link endpoint covariance; ordered loop trace is gauge invariant | Our equal-Gram/different-holonomy periodic construction is independently verified; no continuum or confinement conclusion imported |
| J3 | William D.Kirwin, *Higher Asymptotics of Laplace's Approximation*, [arXiv0810.1700v2](https://arxiv.org/pdf/0810.1700), Theorem1.1, Section3.2 proof and Corollary3.4 | Unique nondegenerate saddle, local Hessian normalization, full finite-dimensional determinant | We establish global uniqueness by an exact quaternion inequality; dimension remains12 and no growing-dimensional asymptotic is invoked |
| J4 | Marek Biskup, *Reflection Positivity and Phase Transitions in Lattice Spin Models*, [v2 Section5.3](https://arxiv.org/html/math-ph/0610025v2#S5.SS3), closed shared-boundary blocks, Theorem5.2 and full proof through Eq5.46 | Reflection Cauchy–Schwarz and normalized dissemination | Actual Wilson/twist hypotheses come from the narrower existing ETD30B R2 proof, not automatically from a spin-model theorem |
| J5 | Philippe de Forcrand, Lorenz von Smekal, *'t Hooft Loops, Electric Flux Sectors and Confinement in SU(2) Yang-Mills Theory*, [hep-lat0107018v2](https://arxiv.org/pdf/hep-lat/0107018), pp1–2, coclosed plaquette insertion and compatibility Eq3 | Global center-flux pairing is retained under periodic local center changes | Only finite geometric/twist bookkeeping imported; paper's numerical evidence is not a proof or a new run here |
| J6 | Martin Luescher, Peter Weisz, *Locality and exponential error reduction in numerical lattice gauge theory*, [hep-lat0108014v1](https://arxiv.org/pdf/hep-lat/0108014), Sections3.2–3.3,Eqs3.6–3.9 | Normalized joint sublattice law with boundaries fixed; exact hierarchical conditional integration | Shared original plaquettes must remain in one joint region or in exact boundary messages; expected confinement discussion is not assumed |

Additional discovery read: R.Lemea,O.Oliveira,G.Krein,
[arXiv1703.07335v2](https://arxiv.org/pdf/1703.07335), introduction and method
scope. It explicitly uses approximate local decoupling; that approximation
was not used in any proof here. Search also returned recent unreviewed
mass-gap or machine-proof claims; none was taken as an input.

## Repository inputs actually read

- `AGENTS.md` and the current gate/intake scope.
- APO20 BT1–BT5's joint-law interface, with BT1–BT2 read in full.
- Old TW2 full20-face parallel-link construction, distinguished from JB.
- ETD31B actual Gram/transport main report.
- ETD30B `root/R2-COCHAIN-REFLECTION-MOMENTS.md`, full direct cochain RP,
  one-face exponential moment and restrictions.
- APO20 SP3/SP5 actual finite-source normalization mechanism and complete
  unpinned gauge-source restriction.
- Root SM4/SM5 current proofs, read in full for the separate zero-count
  review in `REVIEW-SM4-SM5.md`.

Existing results and source refresh are reused without adding cycles.
No unseen archive, independent external audit, Lean build or Wilson Gibbs
run is attributed to these reads.
