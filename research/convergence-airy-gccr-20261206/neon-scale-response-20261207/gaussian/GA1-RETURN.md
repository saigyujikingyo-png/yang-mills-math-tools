# GA1 — a quantitative local Gaussian certificate, with missing hypotheses exposed

Target: P1-COARSE-FORCED-LABEL-OVERLAP. Evidence: PROVED-DRAFT finite-dimensional theorem, CONDITIONAL cutoff-uniform extension. Source intake alone is not counted. The return follows actual reading of Dashti–Stuart, arXiv:1302.6989v4, Theorems 7.33/7.35 and Remark 7.36, pp.95–97, and the original Gaussian-field discussion in Schröfl–Floerchinger, arXiv:2307.15548v2, Appendix 10 and §2.2. No source proof package or Wilson continuum measure is validated here.

## 1. Exact finite theorem

Let P_i=N(m_i,C_i) be nondegenerate Gaussians on the SAME real Galerkin space. Put

E=C_0^{-1/2} C_1 C_0^{-1/2}-I, v=C_0^{-1/2}(m_1-m_0), q=||E||op<1, eta=||E||HS.

Completing the square after whitening gives their normalized affinity

A(P_0,P_1)=prod_j [(1+e_j)^(1/4)/(1+e_j/2)^(1/2)] exp[-v^T(I+E/2)^(-1)v/8],

where e_j are the eigenvalues of E. This identity follows by direct Gaussian integration, not a perturbation expansion. For h(e)=1/2 log(1+e/2)-1/4 log(1+e), h'(e)=e/[8(1+e/2)(1+e)]. Integrating this derivative from zero gives

eta²/[16(1+q/2)(1+q)] <= sum h(e_j) <= eta²/[16(1-q/2)(1-q)].

Therefore

-log A <= eta²/[16(1-q/2)(1-q)] + ||v||²/[8(1-q/2)].  (GA1.1)

The upper bound is uniform in the number of retained modes whenever q, eta and ||v|| are uniform. In particular eta=O(alpha²), v=0 implies -log A=O(alpha⁴), hence square-root spherical angle arccos(A)=O(alpha²).

## 2. What an infinite-dimensional use requires

The cited Gaussian equivalence criterion requires matching Cameron–Martin ranges, a mean difference in that space, and a Hilbert–Schmidt relative covariance. A four-dimensional free field is distribution-valued, so L² of the spatial window is not automatically the probability-support Hilbert space. One must use compatible distribution spaces or work with consistent finite tests and prove their limit. Uniform elliptic/gauge constants and a consistent zero-mode prescription are separate inputs.

A smooth kernel difference by itself supplies none of the needed inverse-covariance estimates. Exact countercontrol: on a compact periodic domain choose a real Fourier basis with covariance eigenvalues exp(-|k|²), and let C_1=(1+epsilon)C_0. Both kernels, and their difference, are analytic; all fixed smoothness norms of the difference become small with epsilon. But E=epsilon I, and on N modes eta²=N epsilon². For any fixed epsilon>0, affinity=[(1+epsilon)^(1/4)/(1+epsilon/2)^(1/2)]^N tends to zero, and the limiting Gaussians are singular. This does NOT refute the actual elliptic free-field local conjecture. It refutes the inference from smoothness alone, motivating GA2's elliptic and smoothing budget.

Even in one dimension, C_0=g⁴, C_1=g⁴+alpha²g² has a small absolute covariance difference but E=alpha²/g²; no g-uniform normalized estimate follows. It is a zero/soft-mode scaling countercontrol, not a Wilson zero-mode calculation.

## 3. Scope of Neon's route A

The flat SU(2) classical centers can be locally gauge-equivalent. This does not establish that their full local laws are centered Gaussians with the same g² prefactor or controlled CM ranges. Untwisted toron integration and nonlinear gauge-invariant observables are not replaced by a fixed Gaussian in this theorem. Nor does an endpoint affinity bound control the length of an arbitrary Wilson interpolation. These are the next two interfaces, not missing numerical precision.

Public source links:
- https://arxiv.org/pdf/1302.6989v4 — actual §§7.3.2 statements read, not all 107 pages.
- https://arxiv.org/html/2307.15548v2 — covariance/boundary and Gaussian measure statements read; different-boundary results are not directly transferred to a strictly interior restriction.
- SciSpace discovery: https://scispace.com/papers/equivalence-of-measures-and-asymptotically-optimal-linear-1h5i9qvv — index/abstract only, not its complete proof.

An attempted arXiv locator 2106.01712 resolved to an unrelated constrained-GMRF paper and was discarded. Source registration records this rather than silently treating it as the intended covariance-equivalence paper.
