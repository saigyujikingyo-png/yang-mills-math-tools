# Concurrent targeted review: ETD09 R7 and R10

Project date: 2026-12-06. Reviewed commit: `4284254e276c0136220b2dd3b7e004c4b99aa3d9`.

Read using `git show`:

- `research/convergence-airy-gccr-20261206/ETD09-PARITY-ENTROPY-RESPONSE.md`, with focused line-by-line derivation checks of R7 and R10 and the shared conventions;
- `scalar/etd09_checks.py`, focused on `r7`, `r10` and the matrix helper;
- existing RR3 rooted-cluster normalization in `ten-cycle-common-measure-20261206/RR-RELATIVE-COARSE-TRANSFER.md`.

This is an internal parallel-agent mathematical review. It is **not a new ETD cycle**, not an external Fable review, and not a full replay of the ETD09 script or an upstream theorem/Lean audit. A small independent exact Fraction calculation is saved in `CONCURRENT-ETD09-SIGNED-CHECKS.json`.

## Verdict

| Item | Verdict | Scope |
|---|---|---|
| R7 mixed marked polymer estimate | **PASS, conditional on the explicitly stated source-locality and common enhanced-KP premises** | The factor 4, occurrence-root normalization, min of the two root budgets, and exponent sigma d/2 are valid. Source locality is substantive and must not be inferred from KP alone. |
| R10 variance identity, opposite-sign witness, and two-step Schur bound | **PASS under the stated common-Perron self-adjoint conventions** | Kernel absolute value must remain distinct from spectral absolute value and from the square of the one-step absolute kernel. |
| R10 three-state positive-center lift | **PASS, exact finite control** | Entries are strictly positive and the operator is positive semidefinite, with two zero eigenvalues. It is not positive definite. |
| Uniform actual Wilson response/sign-disagreement input | **OPEN** | Neither finite control nor the conditional KP representation supplies the physical probability or entropy estimate. |

No mathematical correction to the displayed R7 or R10 bounds was required. The clarifications below should travel with any standalone quotation of those bounds.

## 1. R7: sufficient assumptions, written without shorthand

Let the four marked configurations use one fixed polymer label set, one fixed hard-core incompatibility relation (including self-incompatibility), and fixed assigned supports. Write the connected logarithm with the same branch supplied by its absolutely convergent expansion:

\[
 \log\Xi_\theta
 =\sum_{n\ge1}\frac1{n!}\sum_{\gamma_1,\ldots,\gamma_n}
 \phi^T(\gamma_1,\ldots,\gamma_n)
 \prod_i z_{\gamma_i}^{\theta},\qquad \theta\in\{0,1\}^2.
\]

The precise common envelope is

\[
 |z_\gamma^\theta|\le w_\gamma,\qquad
 \widehat w_\gamma=w_\gamma e^{\sigma s_\gamma},\qquad
 \sum_{\gamma'\not\sim\gamma}
 \widehat w_{\gamma'}e^{a_{\gamma'}}\le a_\gamma.
 \tag{S1}
\]

It must cover every parameter value used in the comparison; for the PE6 symmetric difference this includes the axes and central value, not just the four extreme corners. The root sums should be finite for a nonvacuous bound.

Source locality can be imposed at the activity level: an activity whose support misses B is independent of the B mark, and similarly for A. More generally, it is enough to impose exactly the cluster-level cancellation assumption stated in R7: a cluster missing either mark has no mixed difference. This independence is in the **actual marked representation**, including its frozen background and all source-dependent normalizations. It is not an automatic conclusion from finite-range original plaquette interactions after arbitrary coarse integration.

If a parameter changes the incompatibility relation, the assigned support, a global constraint, or an omitted prefactor, the displayed activity-only proof no longer applies as written. Such dependence must be included in a common representation with a valid support/distance cost, or in the explicitly paid prefactor C.

## 2. R7: occurrence counting and the spatial factor

Only connected clusters touching both A and B survive the mixed difference. If a surviving tuple has total occurrence size S=sum_i s_gamma_i, connectedness supplies an incompatibility path between the two marked supports. Along that path,

\[
 d(A,B)\le\sum_{i\text{ on path}}\operatorname{diam}(\operatorname{supp}\gamma_i)
 +(\#\text{path vertices}-1)
 \le2S,
\]

using s_gamma≥1 and distance at most one between incompatible supports. Repeated polymer occurrences in the connected expansion are counted with multiplicity, as required.

For each surviving cluster,

\[
 \left|\Delta_A\Delta_B\prod_i z_{\gamma_i}\right|
 \le4\prod_iw_{\gamma_i}
 \le4e^{-\sigma d/2}\prod_i\widehat w_{\gamma_i}.
\]

The rooted KP bound with one fixed root occurrence is

\[
 \sum_{n\ge1}\frac1{(n-1)!}
 \sum_{\gamma_2,\ldots,\gamma_n}
 |\phi^T(\gamma,\gamma_2,\ldots,\gamma_n)|
 \prod_{i=2}^n\widehat w_{\gamma_i}
 \le e^{a_\gamma}.
\]

Since the indicator that a tuple touches A is bounded by the number of its A-root occurrences, the n possible root positions cancel the logarithmic 1/n! into 1/(n−1)!. Consequently the total enhanced cluster weight touching A is at most

\[
 M_A=\sum_{\gamma:\operatorname{supp}\gamma\cap A\ne\varnothing}
 \widehat w_\gamma e^{a_\gamma}.
\]

The same argument holds for B, proving precisely

\[
 |\Delta_A\Delta_B\log\Xi|
 \le4e^{-\sigma d/2}\min(M_A,M_B).
\]

The symmetric mixed second difference in PE6 is an average of four anchored rectangular mixed differences, so the same conservative constant is valid under the common envelope. The extra mixed difference of C must still be added. If A and B overlap, d=0; this is the actual situation for PE6's two rotations on the same marked links. There is no separated-source gain for that contact contribution.

### Why KP alone is insufficient

Take one polymer supported only near A, let d(A,B)=20, s=1 and sigma=a=log2. Set the four activities z00=z01=z10=0 and z11=1/40. The enhanced self-incompatibility KP sum is 1/10<log2. Nevertheless

\[
 \Delta_A\Delta_B\log\Xi=\log(41/40)\ge1/41,
\]

whereas the alleged separated-source right side would be

\[
 4(1/10)2^{-10}=1/2560.
\]

This deliberately violates source locality: a polymer missing B depends on its mark. It is **not** a counterexample to R7 as stated, because R7 assumes the necessary cancellation. It is an exact refusal control against weakening the premise to “KP holds, therefore distant source responses are small.”

### Script scope

The `r7` path model has activities bounded by 1/40, sigma=a=log2, s=1. There are at most three incompatible labels per root, so its enhanced KP sum is at most 3/10<log2 and its endpoint root budget is 1/10. Its exact ratio check uses

`4*M_A*2^(-floor((N-1)/2))`,

a slightly looser rounded version of the theorem's spatial factor. The rational inequality checked implies the corresponding logarithmic bound because |log R|≤|R−1|/min(R,1). This is a valid finite control, but it is not an automated certificate of arbitrary marked KP representations or a Wilson realization.

## 3. R10: actual bridge normalization and loss identity

Let q and s be kernels relative to the same Perron probability pi. Where q²(x,z)>0, the actual two-step bridge is

\[
 \mathbb P_{x,z}(dY)=
 \frac{q(x,Y)q(Y,z)}{q^{(2)}(x,z)}\,\pi(dY).
\]

With b=s/q and w=b(x,Y)b(Y,z), direct convolution gives

\[
 b_2(x,z)=\frac{s^{(2)}(x,z)}{q^{(2)}(x,z)}=\mathbb E_{x,z}w.
\]

For an independent copy w' under that **same conditional bridge**,

\[
 1-b_2^2
 =\mathbb E(1-w^2)+\frac12\mathbb E(w-w')^2.
\]

The identity and the conversion 1−|b2|≥(1−b2²)/2 are correct. On the event of opposite signs with both magnitudes at least c, (w−w')²≥4c². Combining the two factors of 1/2 gives exactly c² times the probability of that event, where the event is measured for the ordered pair (Y,Y'). No factor of two is missing.

Endpoint center sign changes multiply w and w' by the same endpoint sign; the intermediate sign cancels twice. Thus the squared defect is invariant. A coboundary b(x,y)=r a(x)a(y) has w=r²a(x)a(z) constant given endpoints. Its phase-variance term is zero, although an amplitude loss remains when |r|<1. R10 states this distinction correctly.

## 4. R10: three distinct absolute-value operations

Use the notation Abs_ker(S) for the integral operator with kernel |s(x,y)|. It is positivity-preserving and symmetric; it need not be positive semidefinite. It is different from both

\[
 |S|_{\mathrm{op}}=(S^2)^{1/2}
 \quad\text{and}\quad
 \operatorname{Abs}_{\mathrm{ker}}(S)^2.
\]

In particular, S is PSD here, so its **spectral** absolute value is just S; the useful envelope is the **kernel** absolute value. The coherent two-step operation is Abs_ker(S²), not Abs_ker(S)².

If the actual row loss obeys k2(x)≥h2, then Abs_ker(S²) has row mass at most 1−h2. Symmetry gives the matching column bound in L²(pi), hence Schur's estimate and absolute-kernel domination yield

\[
 \|S\|^2=\|S^2\|
 \le\|\operatorname{Abs}_{\mathrm{ker}}(S^2)\|
 \le1-h_2.
\]

Self-adjointness is essential to the first equality. PSD of S is stronger than necessary for this specific step, and is available from the stated common convention. Applying PE9 to Q²,S² is algebraically consistent: Q² is a self-adjoint PSD Markov operator, S² is PSD and |s²(x,z)|≤q²(x,z). The actual source/entropy hypotheses still have to be paid; this review does not discharge them.

## 5. R10 finite example: exact spectrum and units

The displayed matrices are coordinate transition matrices, not densities relative to pi. For uniform pi=(1/3,1/3,1/3), the density kernels are qij=3Qij and sij=3Sij; the operator norms and pointwise ratios used in R10 agree with the coordinate calculation.

Write J3 for the all-ones three-by-three matrix. Then

\[
 Q=J_3/3,\qquad
 S=\frac{13}{30}I-\frac{2}{15}J_3.
\]

Their eigenvalues are respectively (1,0,0) and (1/30,13/30,13/30). Direct rational multiplication gives

\[
 (S^2)_{ii}=113/900,\qquad
 (S^2)_{ij}=-14/225\ (i\ne j).
\]

Therefore

\[
 \|\operatorname{Abs}_{\mathrm{ker}}(S)\|=17/30,
 \qquad
 \|\operatorname{Abs}_{\mathrm{ker}}(S^2)\|=1/4,
 \qquad
 \|S\|=13/30<1/2<17/30.
\]

The absolute matrices have constant positive row sums, and their other eigenvalues have smaller modulus, so these are their exact norms. The full center lift P((i,s),(j,t))=(Qij+st Sij)/2 is symmetric, all entries strictly positive and row-stochastic. Center Fourier decomposition gives its spectrum

\[
 1,0,0,1/30,13/30,13/30.
\]

Thus “strictly positive PSD Markov” is correct when “strictly positive” means kernel entries; it must not be read as positive definite. This finite example conclusively demonstrates that coherent composition can improve the absolute-envelope estimate while retaining a bona fide positive center-symmetric lift. It does not establish such sign disagreement with a uniform actual Wilson probability.

## Final integration note

The accepted content is a conditional source-local mixed-polymer estimate plus an exact signed two-path mechanism. Retain R7's source-locality, common representation, prefactor and overlap qualifications; retain R10's common Perron law, self-adjointness and kernel-absolute conventions. Nothing in this review closes marked thermal entropy, all-source coverage, the heat trace, the physical bridge rate or a continuum gate.
