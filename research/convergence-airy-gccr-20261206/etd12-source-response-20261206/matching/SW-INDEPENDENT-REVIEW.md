# Independent mathematical review of SW1–SW3

Reviewer: `/root/etd12_pertmatch`, a separate concurrent agent from the generator. This is a same-turn agent review, not an external Fable/human review or a Lean replay. It is **not counted as a new ETD cycle**.

Files actually read in full: `SW1-RESULT.md`, `SW2-RESULT.md`, `SW3-RESULT.md` in `/workspace/scratch/1b8bce5f82c8/etd12-sweep-work`. Source-provenance auditing remains with the generating agent; this review independently checks the displayed deductions and their range.

## Verdict: PASS within the explicitly stated finite scopes

1. **SW1 neutral rank.** Edge-disjoint plaquette holonomies are independent Haar; the product characters give exactly 2^M orthonormal neutral gauge-invariant vectors. Electric convolution acts with the stated positive I_(2j+1)/I_1 eigenvalue. Multiplication by a strictly positive bounded magnetic weight preserves injectivity of M K M. This is an exact-rank obstruction; it supplies no effective-rank obstruction after private integration. The local-spin/global-width distinction is correct.

2. **SW2 electric mass and magnetic price.** A fundamental plaquette uses four spin-1/2 edge factors, hence eigenvalue r=(I_2/I_1)^4. The trace and Hilbert–Schmidt binomial sums are correct. The rank-R lower bound follows from the sum of discarded squared singular values and the fact that each retained singular value is at most one. The min-multiplication comparison gives the m^2 singular-value price; after squaring and Perron normalization the factor is exp(-4 omega), not exp(-2 omega). The statement properly retains its potentially devastating magnetic/source cost and does not replace T^b by K^b.

3. **SW3 positive tail and physical common law.** The shifted Taylor polynomial ratio is exactly a Poisson CDF. Its lower factor is pointwise uniform in the signed plaquette variable, so arbitrary positive internal sources, same indicators and positive coarse kernels preserve the sandwich. The normalized mixture-affinity estimate has exactly a factor kappa (one power), and the log sector-ratio error is eta, not 2 eta. The proof does not normalize sectors separately or remove the actual common scalar.

4. **Cutoff and rational certificate.** Markov at log 2 gives the advertised sufficient cutoff; the stronger convenient 4 beta+2 log(P/delta) condition is conservative. The rational tail bound uses the largest subsequent term ratio lambda/(J+2), and dividing by a partial exponential sum is in the correct direction. J=O(log(1/a)) is conditional on the stated beta/P scaling and is not a constant-dimensional physical truncation.

5. **Operator interface and rank guards.** The bound |(T-T_J)f| <= (1-kappa)T|f| implies the operator-norm estimate under the stated common-space positivity assumptions. Perron normalization contributes two terms, each at most 1-kappa. The fixed GCCR projection block errors then follow. For compact self-adjoint operators, the eigenvalue statement should be read as the corresponding ordered min–max eigenvalues, in particular the top physical ones; it is not a statement matching arbitrary negative eigenvalues by an informal global ordering. Ordinary reflection-positive Wilson blocks have the intended nonnegative-spectrum setting.

   The finite Peter–Weyl cap requires no arbitrary coupled source or class selector; that restriction is correctly made. Separable bounded endpoint multiplication preserves rank but can spread Peter–Weyl support; the revised text correctly distinguishes those facts. For the neutral-space reading of SW1–SW2, source/multiplication factors must preserve that subspace; otherwise the estimate is interpreted on the full boundary L2 space, not silently on the neutral restriction.

## Gate consequence

These results pay a real infinite-spin approximation and normalization error for a proposed finite calculation. They do not prove the finite calculation has a positive physical overlap or gap, and their validity for U(1) is consistent with that role. No contradiction or unpaid sign reversal was found in the displayed finite bounds. The source-uniform pointwise polynomial sandwich in SW3 is particularly complementary to PM3: it can survive internally dependent repair indicators where the independent-star source factorization used in PM3 is unavailable.
