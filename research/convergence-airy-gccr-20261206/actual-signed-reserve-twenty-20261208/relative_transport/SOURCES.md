# Sources and actual reading scope

All retrievals occurred during the active 2026-12-08 stream. The live baseline
is `2585ba1ca1a4ca6edbe2f1004f3b335e1f423bc8`. Source retrieval, source theorem,
our new finite derivation, numerical checking, and physical application have
separate status. No external model or Lean session was invoked.

## Primary sources used

| ID | Source / precise version | Actual read | Distilled mechanism and paid limit |
|---|---|---|---|
| RTS1 | Gavin E. Crooks, *Entropy production fluctuation theorem and the nonequilibrium work relation for free energy differences*, PRE 60 (1999) 2721–2726. [Author PDF](https://threeplusone.com/pubs/Crooks1999a.pdf) | Section II, especially likelihood reversal and the assumptions of stochastic microscopic reversibility; initial equations (2)–(5). | Forward/reversed likelihood ratios. We derive our stationary involution identity directly and import no dynamics or mixing theorem. |
| RTS2 | A. M. Hahn and H. Then, *A characteristic of Bennett's acceptance ratio method*, [arXiv:0904.0625v3](https://arxiv.org/pdf/0904.0625), 16 September 2009 | Section II, equations (2)–(8), harmonic overlap definition, normalization and expectation formulas. | Use harmonic overlap as a bounded score. No Monte Carlo error or convergence assertion is imported. |
| RTS3 | C. Jarzynski, *Targeted free energy perturbation*, [arXiv:cond-mat/0109461v1](https://arxiv.org/pdf/cond-mat/0109461), 25 September 2001; published PRE 65 (2002) 046122 | Equations (3)–(17) and their proof; equation (18) also read but not used as a separate return. | Keep exact Jacobian. Perfect transport of normalized measures leaves a constant free-energy scalar. We give an explicit conditional S3 CDF map and do not assume a perfect global Wilson map. |
| RTS4 | NIST DLMF, [§10.29](https://dlmf.nist.gov/10.29), [§10.32](https://dlmf.nist.gov/10.32), [§10.40](https://dlmf.nist.gov/10.40), version shown 1.2.8 | Equations 10.29.1–2, 10.32.2, 10.40.1 and displayed hypotheses. | Bessel recurrence, continuous sphere integral and fixed-order large-argument expansion. ODE comparison and radial information bounds are proved in RT3; floating evaluations are not interval certificates. |
| RTS5 | T. van Erven and P. Harremoës, *Rényi Divergence and Kullback-Leibler Divergence*, [arXiv:1206.2459v2](https://arxiv.org/pdf/1206.2459), 24 April 2014; [author erratum 2024-04-02](https://timvanerven.nl/assets/publications/2014/Renyi-errata-2024-4-2.pdf) | Proposition 1, Theorem 1 and proof, Example 2, Theorem 9 and proof; entire one-page erratum. | Conditional expectation/data processing and common conditional channels. Positive finite Wilson densities avoid the singular-component pitfall identified in the erratum. Our KL chain decomposition, variational attainment and harmonic counterpart are derived explicitly. |
| RTS6 | D. A. Edwards, *On the existence of probability measures with given marginals*, Ann. Inst. Fourier 28(4) (1978) 53–78, [primary Numdam PDF](https://www.numdam.org/item/10.5802/aif.717.pdf) | Theorem 3.1, Corollary 3.2, Proposition 3.3 and proofs, pp.55–58. | Transport support must be compatible with both actual marginals. Our robust-detector displacement bound is an elementary coupling consequence derived in RT5. No optimal-transport existence claim is needed for the actual gauge law. |

## Discovery and unsuccessful retrievals

SciSpace was actually queried for exact fluctuation/bidirectional work overlap.
Its results included Horowitz–Jarzynski, *Comparison of work fluctuation
relations*, [SciSpace result](https://scispace.com/papers/comparison-of-work-fluctuation-relations-519jfhiptg).
This was discovery context, not a proof source. Search results were then
resolved to RTS1–RTS2 primary documents.

The Project Euclid Rosenblatt PDF endpoint returned an iframe without
readable proof text. The Cover paper103 PDF had no extracted text; a requested
page image was not used to support any theorem. The UCLA-hosted Villani PDF
failed to open. These were **not** counted as primary proof reads. Edwards
RTS6 was the actual readable replacement. Generic catalog/search pages and
abstracts were not imported as Wilson estimates.

## Repository dependencies actually read

- `AGENTS.md`; `RESEARCH-WORKFLOW.md` contract and §8 quota; live baseline
  was supplied and independently confirmed by the parent checkout.
- `ETD30-RELATIVE-REFLECTION-SIGNED-MINCUT.md` contract and R1–R6.
- `ETD29-ACTUAL-ROUTE-SCALE-WEAK-SOURCE.md` contract, actual posterior leg
  marginals, R1–R3 short-scale route obstruction, R5–R6 holonomy warning.
- `etd28b-oriented-quotient-20261208/TWIST-CAPACITY.md` conditional Wilson
  law, exact signed comparison, capacity obstruction and holonomy support.
- The ETD28 flat toron hybrid configuration and retained commutator detector
  are inherited results identified in the parent intake. RT3 independently
  verifies their local staple values algebraically; RT5 uses the detector
  only on its stated flat support and leaves its actual robust probability
  as a hypothesis. This is not a new independent audit of that entire packet.

The round's all-three-lab methodology refresh is assigned to the separate
`row_occupation` stream. This stream does not claim to have executed it or
count it toward the five mathematical reattacks.

## RT6 additional primary retrieval and late intake

- **RTS7:** J. Gonzalez, Y. Low, A. Gretton and C. Guestrin, *Parallel Gibbs
  Sampling: From Colored Fields to Thin Junction Trees*, AISTATS/PMLR 15
  (2011) 324–332, [primary PDF](https://proceedings.mlr.press/v15/gonzalez11a/gonzalez11a.pdf).
  Actually read §2 conditional factorization and §3, Algorithm 2,
  Proposition 3.1 and its proof. The mechanism used is exact within-color
  conditional independence versus old-neighbor synchronous updates. No
  ergodicity or mixing-rate theorem is imported to Wilson.
- **RTS8:** A. Terenin, D. Simpson and D. Draper, *Asynchronous Gibbs Sampling*,
  AISTATS/PMLR 108 (2020) 144–154,
  [primary PDF](https://proceedings.mlr.press/v108/terenin20a/terenin20a.pdf).
  Actually read §2, Algorithm 1 and equation (1), the full correction for
  stale-context updates. The appendix convergence proof was not read and
  its theorem is not used.
- Incoming `ETD31-ACTUAL-LONG-HOLONOMY-TRANSPORT.md` R1–R5 was read at
  `0329d83a0ebe1fbab7baa1ee147ea8ee28cc2e58`. Its actual long-loop
  Haarization, word-flip optimal conditional transport, scalar cost and
  complement detour decoder are preserved and add zero cycles here.
  Its execution claims were not replayed. This late intake strengthens the
  decision to count RT4 as zero; RT6 is the distinct new gluing obstruction.

Final stream accounting: five genuine cycles **RT1, RT2, RT3, RT5, RT6**;
RT4 is an additional useful refinement with zero count.
