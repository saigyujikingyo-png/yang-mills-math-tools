# Sources, exact reading scope, and attribution

All sources below were actually retrieved after their corresponding trigger, except the explicitly identified inherited baseline and preliminary discovery items. This file does not claim every page of each source was read. Source summaries/distillations are confined to the listed mechanisms; all Wilson-specific theorems are derived in the BT drafts.

## BT1 — conditional transport

- G. Carlier, A. Galichon, F. Santambrogio, *From Knothe's transport to Brenier's map and a continuation method for optimal transport*, accepted version dated 4 November 2009: https://cvgmt.sns.it/media/doc/paper/1523/Knothe-Brenier-final.pdf . Read pp. 1–2, including the successive marginal/conditional definition, evaluation at transported coordinates, atomless hypothesis and triangular-Jacobian statement. Author version notice: https://cvgmt.sns.it/paper/1523/ . The notice flags an error in the earlier version; the accepted final PDF was used.
- SciSpace discovery actually queried exact joint transport on a compact sphere from successive conditional CDFs with the full Jacobian. It returned, among other leads, Baptista et al., arXiv:2511.04579, and a cube-to-symmetric-space measure-preserving mapping paper. Neither unread result is used as proof authority.
- Rosenblatt's 1952 original publisher PDF was attempted; a verification page blocked the content. It is bibliographic background only, not a claimed proof read.

## BT2 — true log-Haar Hessian and nonlinear message

- D. Ruiz-Antolín and J. Segura, *A new type of sharp bounds for ratios of modified Bessel functions*, https://arxiv.org/pdf/1606.02008 (printed v1, June 2016). Read Theorem 1 and its Riccati comparison proof, and section 2/Theorem 2 with proof, pp. 2–5. Distilled the lower barrier for I2/I1 and its derivative mechanism. The Hessian, self-consistent axis, Bregman remainder and exact normalized message bound are proved in BT2.
- An earlier exploratory query about vMF covariance/Poincare did not supply a theorem or count as a separate cycle. No unverified Poincare inequality from those results is used.

## BT3 — correlated occupation from subset bounds

- R. Impagliazzo and V. Kabanets, *Constructive Proofs of Concentration Bounds*, 24 August 2010, https://www2.cs.sfu.ca/~kabanets/papers/RANDOM2010.pdf . Read Theorem 1.1 and section 3.1, including Theorem 3.1 and its complete subset-sampling proof (pp. 6–7). It replaces independence by upper bounds for every specified subset. The original Wilson domino incidence and distinct-face witnesses are established in BT3.
- The stronger ETD11-type joint tail is inherited and remains CONDITIONAL. ASR20 AT2 mean-energy input was read in coarea_tail/REPORT.md. After the main chain, incoming ETD30B R2 was read completely and a restricted dyadic/uniform-coordinate-prior/source-free substitution was added at zero count. It uses p_eff=p_new^(1/1536), not the old tail constant.

## BT4 — normalized local Laplace and Gaussian dependence

- C. Schillings, B. Sprungk, P. Wacker, *On the Convergence of the Laplace Approximation and Noise-Level-Robustness of Laplace-based Monte Carlo Methods for Bayesian Inverse Problems*, https://arxiv.org/pdf/1901.03958 (printed v4, 26 June 2020). Read section 2.2, Assumption 2, Lemma 1's local/exterior decomposition, and Theorem 2 with its full normalized Hellinger proof, pp. 8–10. Appendix B.1's detailed bounds were not read in full; BT4 supplies its own compact fixed-dimensional localization argument.
- F. Nielsen, *Generalized Bhattacharyya and Chernoff upper bounds on Bayes error using quasi-arithmetic means*, https://arxiv.org/pdf/1401.4788 (printed v1, 20 January 2014). Read section 1.4, equations (33)–(36), and the centered determinant specialization. The equal-mean Gaussian formula used in BT4 is verified directly by Gaussian integration; the nonzero-mean case is not needed. The author-hosted journal-PDF URL failed and was replaced by the readable arXiv source.

## BT5 — product affinity and actual outer averaging

- T. van Erven and P. Harremoës, *Rényi Divergence and Kullback–Leibler Divergence*, https://arxiv.org/pdf/1206.2459 (printed v2, 24 April 2014). Read equation (5), Theorem 28 with its entire finite/product-density proof, and Theorem 29 with proof (printed pp. 15–16). Distilled finite affinity multiplication and the difference between a product law and a correlated mixture of product conditionals. Only the finite identity is used for the Wilson law.
- S. Kakutani's 1948 JSTOR page/PDF was attempted but returned no readable article content. The original is not recorded as read. The modern source above provides a primary authored proof of the needed mechanism.
- BT5's maximum product-affinity constant is a new direct calculation: a positive Gaussian eigenfunction and a weighted Cauchy–Schwarz estimate establish the square-root-density kernel norm. The actual mean-energy occupation and the retained-outer disintegration identity are proved in BT5.

## Inherited manuscripts and overlap audit — zero count

AGENTS.md and RESEARCH-WORKFLOW.md were consulted. ETD32's skeleton/pinning/retained-boundary contract, ASR20 RT2 and RT6, and incoming ETD30B H4/H5 and G1–G6 were read for scope and overlap. The initial pass identified the relevant sections; the remaining G1/G3/G4/G5/G6 full texts were read in a final overlap audit. H4/H5's angular clocks, G1's projective bridge coefficient, G2/G3's convex surrogate, and G4–G6's coherent antipodal zero modes are not counted as new BT results. Their external source references were not all independently retrieved.

The baseline at task entry was 10e058e3b34d2b09ab4b1ede226e79eb94182a45. Subsequent shared-head intake is handled by the coordinator; these additive files do not purport to certify later changes.

## Evidence limitations

This chain uses primary mathematics sources and the real finite Wilson action, not citations to claim a solved Yang–Mills gap. SciSpace supplied discovery metadata; its summaries were not substituted for proof texts. There was no external-model review, no Lean proof, and no full interacting Wilson Gibbs sampling. Same-team cold reviews are separately labeled and count zero cycles. Public laboratory-method refreshes, if present in the coordinator's report, are not claimed as this agent's own source reads.

Additional zero-count review: signed_admission independently rederived BT5’s Gaussian square-root-kernel norm, uniform fixed-dimensional near-flat localization, and sqrt(70) witness. The requested explicit source-free scope for the inherited mean-energy instance was incorporated; retained-source/cap tilts require a separate paid (E) input. Same-team review only.
