# PK43-1 — Primary-source and actual-law adaptation review

**Verdict: SUPPORTABLE within the stated finite-slice scope; no substantive mathematical gap found in the reviewed argument.**

Reviewer: same-team agent `/root/boundary_prepare43`. Date: 2026-12-09.
Review event credit: **0**. This is a source and proof audit of PK43-1, not a new ETD return, external different-model certification, Lean verification, or numerical proof.

The frozen `boundary_prepare/` packet was not changed. No numerical tests were added or repeated for this review.

## 1. Exact reading scope and source identity

The complete `root/PK43-1-POSITIVE-FRACTIONAL-WILSON-BRIDGE.md` was cold-read, followed by its explicit finite-endpoint and Esscher-construction additions. The reviewed substantive version has SHA256:

`88101e5510a8e5b410a0f8db71d546938b63066dec386c958f076f883913a5d9`.

Primary PDF:
[Hartman, 1976, *Completely Monotone Families of Solutions of n-th Order Linear Differential Equations and Infinitely Divisible Distributions*](https://www.numdam.org/article/ASNSP_1976_4_3_2_267_0.pdf).

PDF SHA256:
`0274caa75322d7f93146d9b350739eb91c4b103aaf79bfd2f4dc9c833f79cb8a`.

Correction:
[Hartman, 1976, erratum, printed p.725](https://www.numdam.org/item/ASNSP_1976_4_3_4_725_0.pdf).

PDF SHA256:
`a8c811a8a27692fa0083d9b8ce5b6171cab33f8af2f80e85dfb5c4e419616d7b`.

The following original pages were inspected as rendered page images, including formulas omitted by OCR:

- Printed pp.267–277: Theorem 1.0; the assumptions and Theorems 1.1–1.2; the entire Green-function argument in Lemma 2.1; the boundary-solution construction and Propositions 3.1–3.2; the written proofs of Theorem 1.1(a,b), Theorem 1.2(a), and the explicit statement that the repetitive proof of Theorem 1.2(b) is omitted.
- Printed pp.285–287: the end of Appendix 2 and all of Appendix 3. Appendix 3 itself begins on p.286.
- The entire one-page erratum, with its corrected boundary-basis notation and deleted remark.

The review does not claim to have newly read every predecessor cited by Hartman. In particular, the standard infinitesimal-array theorem cited in the original proof and the predecessor principal-solution theorem are used at their ordinary stated level. The second-order specialization and the endpoint passage used here were separately checked below. The unrelated general higher-order applications are outside this review.

## 2. The source gives infinite divisibility, not only complete monotonicity

This is the decisive source check. On printed p.268, equation (1.2) explicitly asserts infinite divisibility of the probability law \(W(\,\cdot\,,t,\tau)\), including the endpoint \(\tau=\infty\). Equation (1.3) gives its convolution composition along an increasing sequence of spatial arguments. Theorem 1.0(a) therefore supplies more than a completely monotone Bessel-order function.

For finite \(T>\beta>0\), the normalized transform is

\[
 F_{\beta,T}(s)=
 \frac{I_{\sqrt{s}}(\beta)I_0(T)}
 {I_{\sqrt{s}}(T)I_0(\beta)},\qquad s\geq0.
\]

The probability normalization at \(s=0\) is essential. An unnormalized ratio involving \(I_\nu(\infty)\) would not be a meaningful way to write this endpoint.

The fully written proof of Theorem 1.1(b), printed pp.276–277, has the following relevant structure:

1. The completely monotone normalized solution ratio is the Laplace transform of a probability.
2. Multiplying ratios gives exact convolution composition.
3. Ratios for small spatial intervals approach one uniformly when the interval endpoints remain in a fixed compact set.
4. Finer partitions therefore yield uniformly infinitesimal convolution arrays whose row-sum law is the same interval law. The standard infinitesimal-array theorem gives infinite divisibility.

Thus the ID step is visible in the primary proof. It is not inferred from complete monotonicity alone.

Theorem 1.2(b)'s repeated proof is explicitly omitted in the source. PK43-1's added endpoint argument correctly handles the case actually needed: for each fixed \(s\geq0\), the fixed-order large-\(T\) Bessel asymptotic gives

\[
 F_{\beta,T}(s)\longrightarrow
 F_\beta(s)=\frac{I_{\sqrt{s}}(\beta)}{I_0(\beta)}.
\]

For every \(t>0\), infinite divisibility of the finite-\(T\) law makes \(F_{\beta,T}^{\,t}\) a probability Laplace transform. Its limit \(F_\beta^{\,t}\) is continuous at zero and equals one there. Probability-Laplace continuity retains a probability law. This proves exactly the endpoint convolution-power assertion used later. It does not require pretending that the source contains a separately written proof of Theorem 1.2(b).

## 3. Green proof, principal solution, and erratum

For the Bessel equation the second-order specialization is

\[
 x''+t^{-1}x'-(1+\lambda t^{-2})x=0,\qquad
 t>0,\quad \lambda\geq0.
\]

Here \(n=2,\ k=1\), \(q(t,\lambda)=1+\lambda/t^2\), and the required sign condition holds because \(\partial_\lambda q=t^{-2}>0\), with higher parameter derivatives zero. Disconjugacy can also be seen directly: if a real solution vanished at two positive endpoints, multiplication of
\((tx')'-(t+\lambda/t)x=0\) by \(x\), followed by integration, would force both nonnegative energy terms to vanish.

The positive solution \(I_{\sqrt{\lambda}}(t)\) is principal at \(t=0\). The time-reversal observation on printed p.271 converts the source's right-principal formulation into the required left-principal one. The fixed-order ratio \(I_\mu(T)/I_\nu(T)\to1\) at \(T\to\infty\) supplies the boundary normalization. Continuity at \(\lambda=0\) is enough for the probability statement; finiteness of unshifted order derivatives at zero is not being assumed.

In the Green argument, for \(n=2,k=1\) the Dirichlet Green kernel has the sign used in Lemma 2.1, and differentiating its resolvent equation gives the stated alternating parameter-derivative signs. The principal-solution passage in Proposition 3.2 and Appendix 3 is then the relevant boundary limit.

The erratum replaces the insufficiently indexed higher-order boundary basis by a basis carrying the boundary multiplicity, changes its use in (3.5) and (3.6), restricts the interpretation of the symbol in Proposition 3.1, and deletes the remark after Proposition 3.2. For the present \(n=2,k=1\) specialization there is only one boundary basis element. The required endpoint conditions and the Green-to-principal limit remain exactly the scalar ones used above. The deleted remark is neither necessary nor used in PK43-1.

No erratum-based obstruction to the Bessel ID specialization was found.

## 4. Esscher shift, all positive powers, and Casimir convention

Let \(\mu_{\beta,t}\) have Laplace transform \(F_\beta^t\). The added direct construction

\[
 d\nu_{\beta,t}(u)
 =\frac{e^{-u}}{F_\beta(1)^t}\,d\mu_{\beta,t}(u)
\]

is normalized and has transform

\[
 \int e^{-su}\,\nu_{\beta,t}(du)
 =\left(\frac{F_\beta(1+s)}{F_\beta(1)}\right)^t
 =\left(\frac{I_{\sqrt{1+s}}(\beta)}{I_1(\beta)}\right)^t.
\]

Convolution consistency follows either from uniqueness of Laplace transforms or directly from the multiplicative tilt \(e^{-(u+v)}\). The construction supplies every real \(t>0\), not only integer powers or one square root. In Lévy-exponent notation the same fact is
\(\phi_\beta(s)=\psi_\beta(1+s)-\psi_\beta(1)\); the Lévy measure is exponentially tilted. There is no assumption that a generic heat mixture has positive roots.

The manuscript's unit-\(S^3\) convention is consistent:

\[
 C_n=n(n+2),\qquad
 \sqrt{1+C_n}=n+1,\qquad
 c_n(\beta)=I_{n+1}(\beta)/I_1(\beta).
\]

Hence the subordinate heat operator has exactly the original Wilson eigenvalue \(c_n^t\) in every spin-\(n/2\) matrix-coefficient space. If Brownian generator \(\Delta/2\) is used instead, time must be \(2u\), as stated. Equivalently \(C_n=4j(j+1)\) for \(j=n/2\). No factor-of-two or factor-of-four mismatch was found.

## 5. Pointwise positivity and the full Gauss kernel

The displayed positive-series Bessel bound is valid: bounding the rising factorial in its \(k\)-th series term below by \((n+2)^k\) gives the stated exponential factor. Consequently \(\sum_n (n+1)^d c_n^t<\infty\) for every fixed polynomial degree \(d\), \(\beta>0\), and \(t>0\). This pays smoothness of the full, untruncated central kernel.

The limit of the clock Laplace transform at infinity is zero, so there is no atom at heat time zero. A compact positive-time interval has positive clock mass. Strict positivity of the heat kernel on that interval, together with the smooth kernel just obtained, gives strict positivity everywhere. This is stronger than Hilbert-space positive semidefiniteness.

On a finite original slice, central edge convolutions commute with both endpoint gauge actions. Therefore the complete Gauss projector \(Q\) commutes with the kinetic factors, and the positive Gauss-integrated kernel in (3.2) is correct. The zero extension to raw link space is consistent with \(Q T_\beta^t Q\) for \(t>0\); raw nonphysical null directions create no contradiction with positivity improvement on nonnegative functions.

Keeping \(M\) as the complete, real, strictly positive original magnetic multiplier makes \(V=K^{1/2}M\), \(A=V^*V\), and \(G=VV^*\) genuine positive-kernel operators. No crossing plaquette or angular channel is removed. Compactness and positivity improvement at each fixed finite slice justify the unique positive Perron vectors and the common true Perron root.

The argument correctly keeps the full Gauss space before decomposing electric-center sectors. Individual charged character projections need not have positive kernels; their modes remain available as signed or complex sources. No charged-sector positivity assumption is hidden here.

## 6. Actual joint law and source-conditional bridge

For

\[
 d\Pi(x,y)=\lambda_0^{-1/2}
 \Omega_A(x)V(y,x)\Omega_G(y)\,dx\,dy,
\]

the two eigenfunction identities give the marginals \(\Omega_A^2dx\) and \(\Omega_G^2dy\) exactly. The normalization is \(\lambda_0^{-1/2}\), and uses the actual Perron root.

Writing \(U_Af=\Omega_A f\) and \(U_Gg=\Omega_Gg\), the conditional operator is

\[
 C=\lambda_0^{-1/2}U_G^{-1}VU_A.
\]

Its weighted adjoint therefore gives \(C^*C=P_A\) and \(CC^*=P_G\). The conditional-variance identity for complex sources uses the modulus-square variance and retains phase interference. The statement applies to the complete weighted physical source space, with the original charge and representation multiplicities.

The integer-\(N\) construction also checks:

\[
 C_{2k}=P_A^k,\qquad C_{2k+1}=CP_A^k,\qquad C_N^*C_N=P_A^N.
\]

These are the endpoint conditional operators of the stationary alternating \(A/G\) chain. The manuscript correctly distinguishes \(N\) auxiliary half-step conditionings from \(N\) original physical steps: the original \(N\)-step transfer appears after forming \(C_N^*C_N\).

The polar isometry is not silently substituted for \(C\). Its additional \(P_A^{-1/2}\) factor and the \(\theta^{-1/2}\) spectral-window cost are retained. Thus this bridge does not grant free movement of arbitrary local multipliers between coordinate realizations.

## 7. Scope guards and remaining gap

The nondegenerate-clock check is sufficient. The Bessel series gives
\(-\log c_n=n\log n+O_\beta(n)\), while \(\phi_\beta(3)>0\). A deterministic clock would instead make \(\phi_\beta(s)\) linear in \(s\), contradicting these two facts. Exponential tilting gives finite clock moments and preserves nondegeneracy, so \(\phi_\beta''(s)\) is strictly negative. The four-link physical character test therefore correctly distinguishes independent edge clocks from one common slice clock.

The positive augmentation splits original kinetic factors only. It does not identify fractional powers of \(MKM\) with \(M^tK^tM^t\), and it preserves the original magnetic interaction. Equality of closed traces follows from the \(V^*V/VV^*\) relation; open sources and endpoints require the displayed transformations.

The paid conclusion is all-\(\beta\) positivity of fractional original SU(2) Wilson kinetics and an actual positive, source-complete \(A/G\) bridge on each finite slice. It supplies no refinement-uniform lower bound on conditional variance, no estimate for preparing or sampling the true Perron boundary, and no continuum physical mass gap. Strict kernel positivity at each finite regulator does not replace any of those estimates.

## 8. Review outcome and accounting

No blocking mathematical issue was found in the stated result. The finite-\(T\) endpoint paragraph, direct \(\mu_{\beta,t}\)-to-\(\nu_{\beta,t}\) tilt, and nondegenerate-clock argument are useful explicit qualifications, not repairs of a false theorem.

One source-scope wording refinement was sent to the author: in the read-scope paragraph, attribute the written convolution/infinitesimal-array proof to Theorem 1.1(b), and describe Theorem 1.2(b) as its stated endpoint extension with a repeated proof omitted. The earlier paragraph already states this limitation correctly. Appendix 3 itself starts on p.286; the broader pp.285–287 range includes the adjacent ending of Appendix 2.

This audit contributes **0 new ETD events**. It is a same-team cold read with direct primary-PDF inspection, not independent external verification. The PK43-1 event count remains the author's single substantive return.
