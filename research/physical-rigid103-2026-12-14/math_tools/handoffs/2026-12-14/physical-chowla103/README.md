# A cube-root bound for the depth of cosine sums

**Research note for review · 14 December 2026.** The [five-page paper](chowla.tex) is self-contained. It requires neither numerical data nor the other project notes. [check.py](check.py) verifies algebra, constants and finite examples in exact rational arithmetic. [AUDIT.md](AUDIT.md) records the checks on the earlier proofs. The separate [transfer note](TRANSFER.md) gives consequences for two kernel estimates used in this project.

## Result

For \(N\ge1\) distinct positive integers \(m_j\) and \(c_j\in[1-\delta,1+\delta]\), put
\[
 d_c=-\min_{x\in\mathbb R}\sum_{j=1}^N c_j\cos(m_jx).
\]
Writing \(E=\{\pm m_j\}\), \(n=2N\), \(K=2d_c\), the argument gives
\[
             n<C K^2(K-1),\qquad d_c>(N/(4C))^{1/3}.
\]

| Allowed \(\delta\) | \(C\) | Simpler lower bound for \(d_c\) |
|---:|---:|---:|
| 0 | 41 | \(N^{1/3}/6\) |
| 0.01 | 69 | \(N^{1/3}/7\) |
| 0.02 | 102 | \(N^{1/3}/8\) |
| 0.03 | 190 | \(N^{1/3}/10\) |
| 0.04 | 888 | \(N^{1/3}/16\) |

No upper bound on \(\max m_j\) enters. The constants and the exponent have no optimality claim. In particular a lower bound of order \(N^{1/3}\) is compatible with a sequence of depths \(o(\sqrt N)\).

### How to read the proof

* Sections 1–3 already give \(n<51K^2(K-1)\) in the unit case. Use \(Q_s=(1-s^2\partial_x^2)^{-1}\), \(U=Q_s(K+F)\), \(W=Q_s U\), \(B=s\partial_x W\). Integrating the odd test over triangles gives an upper coefficient \(3/4\) relative to the full-scale energy of \(B\). A polynomial identity gives a lower coefficient \(8/9\) with a loss concentrated where \(W\) is small. Lemma 3 controls that loss by applying the squared negative part separately at each threshold.
* Section 4 uses positivity of the derivative of the kernel of \(sQ_s^2\) with respect to \(s\). The resulting threshold coefficient \(2/5\) gives \(C<40.737\) before rounding. This is an independent improvement to the last step of the unit case.
* Section 5 keeps the signed convolution error \(\Delta=F*F-F\). The denominator uses \((Q_s^2(D+\Delta))_+\), with \(D=K(K-1)\). Taking the positive part after smoothing leaves the threshold comparison linear in \(\Delta\). Dividing every coefficient by \(\eta=\sum c_m^3/\sum c_m^2\) ensures \(\int F'\Delta'=0\) for the rescaled sum and its defect. This cancels the constant part of a mixed derivative term across scales.
* In [TRANSFER.md](TRANSFER.md), the same threshold estimate improves the coefficients in [HEAT](../physical-mean103/HEAT.md) and [APPROX](../physical-mean103/APPROX.md) to \(1600\) and \(8300+300\int u\), respectively, under their original hypotheses. Any application to the Wilson spectrum still requires the auxiliary-circle construction and its limits. No inter-volume estimate or mass gap follows here.

## Reproduce

From the project root, the standard-library check needs Python 3.8 or later and writes no files.

~~~sh
python3 -B math_tools/handoffs/2026-12-14/physical-chowla103/check.py
~~~

The check verifies the one-frequency integrals, polynomial identities, the threshold weights, the four positive margins in the perturbation argument and the constants in the transfer note. It independently brackets the single-scale optimum from [OPTIMAL](../physical-mean103/OPTIMAL.md). It checks two obstructions to extending the result without the frequency hypotheses.

Ten continuous-circle tests use the squared modulus of a sum with exponents \(0,1,4,11\), whose nonzero ordered differences are distinct. The weights \(1+e,1-e,1-e,1+e\) with \(e=0\) or \(1/210\) force a zero at \(\pi\). At each of five rational scales the script computes the Laurent coefficients of the smoothed fields exactly. For \(z=1-R/\bar R\), the Fourier bound \(|z|\le\beta=\|\widehat z\|_1<1\) gives
\[
   \frac{1-\beta^{10}}R\ \le\ \frac1{\bar R}\sum_{j=0}^9 z^j\ \le\ \frac1R .
\]
Taking constant coefficients bounds the actual integrals without a sampling grid. The relative width of each enclosure of \(X_s\) is less than \(10^{-3}\). In these examples \(L>0\) at all points. A separate endpoint check permits signed \(H\). For the single frequency \(F=1.2\cos x\), which lies outside the theorem’s coefficient range, \(L\) changes sign at \(\cos x=25/32\) when \(s=1/2\). The analytic argument covers the general case, including derivative identities at a cutoff. These checks do not formally verify the proof.

An optional NumPy test reproduces the transfer calculation on three base points with noncommuting angular blocks. It also writes no files.

~~~sh
python3 -B math_tools/handoffs/2026-12-14/physical-chowla103/check_transfer.py
~~~

At cutoffs \(2\) and \(8\), \(S\simeq29.64981806\) in both runs. The high-spectrum charge \(p\) changes from about \(29.95327546\) to zero. The signed field \(L\) takes both signs on a single angular section for 130 of the 257 scales in each run. In addition to the integrated estimate, the script checks the projection identity and five separate thresholds. These are floating-point checks.

To compile the paper, install a TeX distribution with pdfLaTeX, latexmk, the AMS packages, mathpazo, microtype, geometry, xcolor and hyperref. This command writes the PDF and auxiliary files only under the output directory.

~~~sh
mkdir -p /tmp/physical-chowla103
latexmk -pdf -interaction=nonstopmode -halt-on-error -file-line-error \
  -outdir=/tmp/physical-chowla103 \
  math_tools/handoffs/2026-12-14/physical-chowla103/chowla.tex
~~~

## Literature and scope

The following comparisons refer to the versions linked. Searches on 14 December 2026 included the arXiv metadata queries [Chowla and cosine, sorted by latest update](https://export.arxiv.org/api/query?search_query=all%3AChowla%20AND%20all%3Acosine&sortBy=lastUpdatedDate&sortOrder=descending&max_results=25) and [cosine sums, cosine problem or cosine minimum](https://export.arxiv.org/api/query?search_query=all%3A%22cosine%20sums%22%20OR%20all%3A%22cosine%20problem%22%20OR%20all%3A%22cosine%20minimum%22&sortBy=submittedDate&sortOrder=descending&max_results=25). The first query returned nine records, led by Bu et al. v4 and Shankar v1. These searches cannot establish priority, publication status or independent verification.

| Source | Specific comparison |
|---|---|
| [Bedert, arXiv:2509.05260v3, Theorem 1.1 and p. 2](https://arxiv.org/pdf/2509.05260v3) | The unit-coefficient exponent is \(1/5-o(1)\). The question for \([0.99,1.01]\) allows a continuum of coefficient values. |
| [Shankar, arXiv:2609.05338v1, Theorem 1.1](https://arxiv.org/pdf/2609.05338v1) | A uniform bound of order \(N^{1/5}\) for unit coefficients. |
| [Shankar, arXiv:2611.11144v1, Theorems 1.1–1.3](https://arxiv.org/pdf/2611.11144v1) | The general depth bound is of order \((N/\log(2N))^{1/4}\). Theorem 1.2 gives \(n\ll K^3+K^4 E\log(2K)\) with a conditional-pair total variation \(E\). The bound \(E\le1\) leaves a fourth-power term. The additional hypotheses on triple counts in Theorem 1.3 matter. |
| [Bu, Khan, Yi, Barreto, Jha, Chandupatla and Nagpal, arXiv:2610.17160v4, Proposition 9.7 and Theorem 9.11](https://arxiv.org/pdf/2610.17160v4) | The quarter-power estimate assumes \(A\subset[1,CN]\). For \(f_A(x)=\sum_{a\in A}\cos(ax)\) and \(d_1=-\min f_A\), the general bound \(d_1^3\|f_A\|_1^2\gg N\) retains an extra factor. Using just \(\|f_A\|_1\le2d_1\) yields a fifth power. The author list here follows v4. |
| [Knowledge Sense, 12 October 2026, Theorem 1.1](https://github.com/KnowledgeSense/math/blob/91f1bdd2a10abeb28acc742ce3ee884874caf124/preprints/Chowlas-Cosine-Problem-with-Near-Unit-Coefficients-October-12-2026/build/source/chowlas-cosine-problem-with-near-unit-coefficients.tex) | On \([0.99,1.01]\) the preprint gives \(N^{1/9}/20\) for all sets of distinct positive frequencies. The proof here treats perturbations through the signed convolution error. |
| [A prime-square counterexample to Chowla’s cosine conjecture, Theorem 1 and (1)](https://github.com/shengtongz/chowla-cosine-counterexample/blob/23b05e1a1668ee82b595de99a9e870db95adb927/manuscript/chowla_prime_square.pdf) | For each \(\varepsilon>0\) there are arbitrarily large sets of depth below \(\varepsilon\sqrt N\). The auxiliary parameter is fixed before the prime tends to infinity. This supplies no conflicting upper bound of order \(o(N^{1/3})\). The [repository credits](https://github.com/shengtongz/chowla-cosine-counterexample/tree/23b05e1a1668ee82b595de99a9e870db95adb927) identify Astra 6.2, prompted by Shengtong Zhang, for the manuscript and Claude Opus 5.5 agents in Cursor for formalization. The [Lean statement](https://github.com/shengtongz/chowla-cosine-counterexample/blob/23b05e1a1668ee82b595de99a9e870db95adb927/Solution.lean) was inspected without rebuilding that project. |

A quantitative check on the order of parameters follows from the [prime-square manuscript, equation (1)](https://github.com/shengtongz/chowla-cosine-counterexample/blob/23b05e1a1668ee82b595de99a9e870db95adb927/manuscript/chowla_prime_square.pdf). Combining \(N\asymp P/T\) and \(d_1\ll(\log T)\sqrt{N/T}\) with the unit coefficient bound above forces \(N\gg T^3/(\log T)^6\) and hence \(P\gg T^4/(\log T)^6\). The manuscript permits \(P\) to be arbitrarily large for each fixed sufficiently large \(T\).

The earlier [source register](../physical-idemaudit103/SOURCES.md) also lists conditional results and records from aiXiv, which has its own identifier namespace. This note concerns the negative minimum of a trigonometric sum. It uses no statement about correlations of multiplicative functions.
