# AM1 — Actual six-face Wilson Haar parity, with a paid denominator

Base: `5cf5d30cb3be4117c765938f6e792a708ee44cdf`. Gate: P1-COARSE-MARKED-IR-BUDGET. Status: **PROVED-DRAFT**, finite conditional Wilson integral. The six independently introduced face signs below are not yet identified with a physical global twist.

## Trigger and retrieved mechanism

STAR3 rules out a uniformly small *uncombined log-Walsh activity* at high beta. We instead ask for the full sixth sign character **after** the positive Haar integral. DLMF [10.32.2](https://dlmf.nist.gov/10.32.E2) and [10.25.2](https://dlmf.nist.gov/10.25.E2) were retrieved and read: they provide the spherical integral and positive Bessel series. Hölder is derived/applied directly; no new external gauge theorem is invoked. The existing public-lab cards supply the discipline of retaining relative normalization, not a dynamical hypothesis.

## Actual conditional integral and normalization

Select one legal private link of the original four-dimensional Wilson lattice, with all other links frozen as Q. Its six face half-traces, with fixed original center/twist signs absorbed, are u dot v_i, where u and v_i lie on S^3. Let six **auxiliary independent face signs** s_i be summed with uniform counting measure. A nonnegative source measurable in Q is allowed; it multiplies the numerator and denominator equally. No source depending on u may be silently inserted.

Define

\[
I_Q(s)=\int_{S^3}\exp\{\beta u\cdot\sum_{i=1}^6s_i v_i\}\,du,
\quad b_6(Q)=\frac{\sum_s(\prod_i s_i)I_Q(s)}{\sum_s I_Q(s)}.
\]

All sums and integrals are finite/positive. Therefore exactly

\[
b_6(Q)=\frac{\int\prod_i\sinh(\beta u\cdot v_i)\,du}
 {\int\prod_i\cosh(\beta u\cdot v_i)\,du}.
\tag{AM1.1}
\]

Let Z4(r)=2 I1(r)/r, Z4(0)=1, and

\[
M_6(\beta)=\frac{Z4(6\beta)-6Z4(4\beta)+15Z4(2\beta)-10}{32},
\quad D_6(\beta)=6Z4(\beta)-5+\frac{3\beta^4}{16}.
\]

Then for **every** frozen staple geometry,

\[
|b_6(Q)|\le\min\{\tanh(\beta)^6,\ M_6(\beta)/D_6(\beta)\}.
\tag{AM1.2}
\]

Proof: Hölder with six equal exponents gives absolute numerator at most E sinh^6(beta u_0)=M6; the displayed hyperbolic identity follows by expanding powers of exponentials. Write c_i=cosh(beta u.v_i)-1 >=0. Product expansion retains 1+sum c_i+sum_{i<j} c_i c_j, and c_i>=beta²(u.v_i)²/2. With g_ij=v_i.v_j,

\[
E(u\cdot v_i)^2(u\cdot v_j)^2=(1+2g_{ij}^2)/24.
\]

The 6x6 Gram matrix has trace 6, rank <=4, so sum_{i<j}g_ij² >=3/2. Hence sum_{i<j}E(...)>=3/4, paying the 3 beta^4/16 term. The other pointwise bound is |prod tanh(beta u.v_i)|<=tanh(beta)^6 under the positive cosh-tilted measure. QED.

For beta tending to zero, M6=(5/64) beta^6+O(beta^8), while D6=1+3 beta²/4+7 beta^4/32+O(beta^6). This retains a spherical sixth-moment gain compared with the crude pointwise tanh bound. A rational-series checker supplies certified finite-beta upper values; these are not Monte Carlo results.

## Exact finite checks and next obstruction

`am_checks.py` uses rational positive-series enclosures of Z4 at rational arguments; no floating quadrature is used for the accepted bound. Additional numerical evaluations, if present, are diagnostics only. All staple directions can be realized on a legal exterior on periods >=4 by choosing the six distinct neighboring parallel links and transverse links as in TC1.

The output is an **auxiliary local sign-character bound**. Independently flipping six plaquettes need not define closed twist 2-cochains. Nor does the conditional source theorem cover arbitrary private-link sources. It is not legitimate to insert AM1.2 into CMH2 until the mark cohomology and all shared rows are checked. That concrete type mismatch triggers AM2. U(1) has an analogous sphere S^1 inequality, so AM1 is not a non-Abelian infrared input.
