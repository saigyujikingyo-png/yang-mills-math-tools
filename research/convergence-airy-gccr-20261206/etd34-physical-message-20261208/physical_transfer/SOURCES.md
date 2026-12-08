# Physical-transfer source and proof ledger

Baseline `258468b8b26108fbc62546e775164deda46e52c3`; source retrievals occurred on 2026-12-08 UTC. The sequence is preserved by the tool transcript and `TRIGGERS.md`; early timestamps are clock brackets rather than invented per-request completion times.

## PT1: actual positive physical kernel

- S. P. Eveson and R. D. Nussbaum, **Applications of the Birkhoff–Hopf theorem to the spectral theory of positive linear operators**, Mathematical Proceedings of the Cambridge Philosophical Society 117 (1995), 491–512. [Author PDF](https://ow3.math.rutgers.edu/~nussbaum/Pubs/evesonnuss1995.pdf).
- Proof inspected: full Corollary 2.2 oscillation proof and Remark 2.4 Doob conjugation; Theorem 2.3 setup and portions of the spectral argument. The complete Theorem 2.3 proof was not read. Browser extraction refs: `turn886865013view0`, `turn263801628view0`, `turn263801628view1`, `turn567381662view0`, `turn567381662view1`.
- New use: actual Gauss-averaged Wilson transfer cross ratio, exact cancellation of the original endpoint magnetic factors, and continuous-eigenfunction Doob proof of the full physical L2 norm bound. This proof is given independently in PT1, so no unverified spectral theorem conditions are imported.
- Supporting notation only, zero extra event: Bas Lemmens and Roger Nussbaum, **Birkhoff's version of Hilbert's metric and its applications in analysis**, arXiv:1304.7921v1, §2.1, Theorem 2.9 and kernel cross-ratio formula. [PDF](https://arxiv.org/pdf/1304.7921). Refs `turn886865013view1`, `turn263801628view2`, `turn567381662view2`. The theorem statement is read, not a full proof in this survey.
- SciSpace was used for discovery with a query about Birkhoff–Hopf eigenvalue contraction, Doob transforms and positive integral kernels. Its paper listings are discovery evidence only, not proof verification.

## PT2: ordered magnetic sandwich — inherited, zero new count

- Martin Lüscher, **Construction of a selfadjoint, strictly positive transfer matrix for euclidean lattice gauge theories**, Communications in Mathematical Physics 54 (1977), 283–292, DOI [10.1007/BF01614090](https://doi.org/10.1007/BF01614090). [Original DESY PDF](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf).
- Proof inspected: §II.B equations (17), (20)–(23), Proposition 1 positivity proof, PDF pages 5–6. Character tensor-product multiplicities supply the positive Fourier coefficients. Refs `turn110731677view0`, `turn262858412view0` through `turn262858412view3`.
- Deduplication correction: baseline `sector-weight-20261206/THERMAL-TRACE-CERTIFICATE.md` §2 (C.1)–(C.3) already contains precisely this ordered sandwich and physical magnetic Gram, with all center sectors. It credits the still earlier `attack-update-20261206/TWO-PLAQUETTE-CHANNELS.md` §7–9. PT2 is a checked reopened dependency with zero new-event count. Reading methods/spin-cutoff.md alone had missed that earlier certificate. The present periodic Gauss and center contracts still come from ETD33; Lüscher's distinct boundary conventions were not imported without those contracts.

## PT3: actual Gauss-admissible tail

- John C. Baez, **Spin Network States in Gauge Theory**, arXiv:gr-qc/9411007v1, later Advances in Mathematics 117 (1996), 253–272. [PDF](https://arxiv.org/pdf/gr-qc/9411007).
- Proof inspected: §2, Lemmas 1–3 and the complete fixed-graph Peter–Weyl decomposition/reordered vertex-invariant argument, PDF pages 3–5. Ref `turn592315036view0`.
- New use: apply the two endpoint intertwiner constraints to the omitted physical kinetic spectrum; retain all intertwiner channels; exhibit the bridge network that invalidates a scalar-current shortcut.
- The Bessel order monotonicity and Turan inequality are inherited ETD26/ETD33 inputs, not a new retrieval/event. They are checked numerically here as a diagnostic, not proved by those samples.

## PT4: exact Schur inertia with actual magnetic variance

- Geneviève Dusson, Israel Michael Sigal and Benjamin Stamm, **The Feshbach–Schur map and perturbation theory**, arXiv:2105.02058v1. [PDF](https://arxiv.org/pdf/2105.02058).
- Proof inspected: Theorem 1.2 setup, equations (1.15)–(1.16), and §2 Lemma 2.1 complete block-resolvent proof, PDF pages 4–8. Refs `turn544776377view0`, `turn211395482view0`. The source's separate Schrödinger perturbation theorem is not used as a Wilson-dynamics theorem.
- New use: the exact physical isospectral operator K^(1/2) B K^(1/2), its actual magnetic variance matrix, and a finite positive-inertia test with a paid infinite high block. The completing-square proof needed for the present infinite compact block is written directly in PT4.

## PT5: exact finite polynomial residual closure

- Gerald B. Folland, **How to Integrate a Polynomial over a Sphere**, American Mathematical Monthly 108 (2001), 446–448, DOI [10.1080/00029890.2001.11919774](https://doi.org/10.1080/00029890.2001.11919774).
- Actual proof read: the primary article's theorem and Cartesian/polar Gaussian proof, printed pages 446–447, from a [reproduction of the article text](https://studylib.net/doc/10539914/how-to-integrate-a-polynomial-over-a-sphere). Ref `turn108612751view0`. [Publisher metadata](https://www.tandfonline.com/doi/abs/10.1080/00029890.2001.11919774) was verified. The author homepage was consulted for availability. This is **not** claimed to be inspection of a primary-host PDF.
- PT5 trigger time from `clock__curr_time`: **2026-12-08 23:10:13 UTC**. Routine search was followed by the stronger search engine because primary PDF coverage was incomplete. The exact S3 moment formula was then derived directly and checked with rational arithmetic.
- New use: construct the full finite off-block residual Gram C_R* C_R and pay its actual continuous-Wilson error in the Schur-inertia test. The positive Wilson/Poisson polynomial, prior finite magnetic-core/halo construction and general fixed-box completeness are inherited, zero extra credit. PT6 separately diagnoses why the unpinned polynomial finite band fails after a kernel restriction.

## PT6: positive kernel restriction with its actual evaluation price

- N. Aronszajn, **Theory of Reproducing Kernels**, Transactions of the AMS 68 (1950), 337–404, DOI [10.1090/S0002-9947-1950-0051437-7](https://doi.org/10.1090/S0002-9947-1950-0051437-7). [University-hosted primary-article facsimile](https://pages.stat.wisc.edu/~wahba/stat860public/pdf2/aronszajn.pdf).
- Trigger was saved at **23:24:45 UTC before lookup**. The publisher PDF open failed. The university PDF had no text lines in the browser reader; screenshot calls returned placeholder text rather than an inspectable image and were not counted as proof inspection. The actual PDF was then downloaded and printed pages 351–352 were locally rendered and visually read in full. The complete §5 restriction theorem proof uses the closed subspace of functions vanishing on the restricted set and its orthogonal complement with the minimum extension norm. Indexed primary proof text was also retrieved as `turn676945573search1`.
- New return: the bounded map R_W K^(theta/2), its exact unprojected norm H_theta^(|W|/2), the actual Gauss-tail factorization after pinning, the optimized logarithmic-tail price and the contractible-cycle alias obstruction. This is not an unbounded restriction of arbitrary original Haar L2 functions. Root's sharper pin-count factor and same-event optimization are jointly credited.
- Concurrent incoming source: [ETD34-OPEN-BRIDGE-PINNED-SPECTRAL-MATCH.md at 5f0f9b7c](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5f0f9b7c/research/convergence-airy-gccr-20261206/ETD34-OPEN-BRIDGE-PINNED-SPECTRAL-MATCH.md), full report read. R6's exact restricted features, raw trace tail and eigenvalue adapter are inherited here, zero new credit. R2/R3's open-bridge spectral matching is not re-proved or counted in this packet.

## Exact baseline deduplication after incoming R6

The baseline `sector-weight-20261206/README.md`, `THERMAL-TRACE-CERTIFICATE.md`, `ELECTRIC-HOMOLOGY-TAIL.md`, and `COLLAR-LEMMA.md` were retrieved in full at commit `258468b8b26108fbc62546e775164deda46e52c3`. Blob IDs respectively: `8b12f60f87cc609227ecf14f831e706c712a5431`, `f845e6bd352df229cf2f3754e57f87fa9380b760`, `dcdb3ea2aa5b125f5d038f03ada689cb7b496e06`, `e480e8316e745869d5bbbc5e352fb4a5a460b8d4`. These exact proofs caused PT2's count to be withdrawn and PT5's inherited scope to be broadened explicitly. PT3's two-endpoint operator tail is distinct from the earlier multiplicity/homology trace bound. The new PT6 trigger arose only after this reconciliation.

## Repository intake and deduplication

Read the original `ETD33-GAUSS-CHARGE-AND-PINNED-PHYSICAL-TRANSFER.md`, `methods/spin-cutoff.md`, and `methods/finite-spectra.md` through GitHub, at the supplied baseline. Local intake included APO20-README, research workflow, source atlas, and capability-chain context. The inherited exact physical transfer, legal positive kernel restriction, ring Birkhoff argument, representation compression, positive polynomial envelope, and Bessel properties are explicitly credited in the relevant proofs.

No source claims a uniform four-dimensional Yang–Mills mass gap in the form required here. No such claim is inferred from finite-volume positivity or the finite control models.

