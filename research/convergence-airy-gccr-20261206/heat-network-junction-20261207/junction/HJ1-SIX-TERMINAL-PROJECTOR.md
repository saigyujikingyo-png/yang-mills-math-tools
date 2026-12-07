# HJ1 — The complete six-terminal heat junction

**Status:** PROVED-DRAFT. Exact finite character/fusion checks accompany this note.  
**Base:** `7de8affd7c2d737a21c5365babd26f9e0e21b5d0`.  
**Gate:** `P1-POSITIVE-HEAT-NETWORK`; physical mass gap **OPEN**.

## Event and source return

The trigger recorded in `HJ1-TRIGGER.json` is the absence of an exact two-factor convolution rule for six positive factors sharing one Haar variable. After the trigger, Oeckl–Pfeiffer, *The dual of pure non-Abelian lattice gauge theory as a spin foam model*, arXiv:hep-th/0008095v2 (15 January 2001), was retrieved. Section 2.4, Proposition 2.5, including its proof (PDF pp. 8–9), describes Haar integration as the orthogonal projection onto invariant vectors. This is a finite representation-theoretic identity; it supplies no quantitative infrared estimate. The construction below applies that identity to the complete heat series and independently computes the six-terminal moments.

Primary source: <https://arxiv.org/pdf/hep-th/0008095>. Retrieval refs: `turn106731715view0`, `turn838295474view0`.

## Frozen object and normalization

Identify SU(2) with the unit round three-sphere and normalize Haar measure to mass one. The generator is \(\Delta_{S^3}/2\); hence

\[
H_t(g)=\sum_{d=1}^{\infty}d\,e^{-(d^2-1)t/2}\chi_d(g),\qquad t>0,
\tag{HJ1.1}
\]

where \(\chi_d\) is the character of the dimension-\(d\) irreducible representation. In particular \(\chi_2(g)=2\operatorname{Re}g\), and its heat eigenvalue is \(e^{-3t/2}\).

For retained data \(R\), six orientations \(\epsilon_i\), and six center marks \(\sigma_i\in\{\pm1\}\), the actual conditional junction is

\[
K_{\boldsymbol\sigma}[W;R]
=\int W(u,R)\prod_{i=1}^{6}
 H_{t_i}(\sigma_i A_i u^{\epsilon_i}B_i)\,du.
\tag{HJ1.2}
\]

All clocks and boundary matrices remain arguments. Set

\[
v_i=\begin{cases}(B_iA_i)^{-1},&\epsilon_i=+1,\\
B_iA_i,&\epsilon_i=-1.
\end{cases}
\]

Centrality and inversion symmetry of \(H_t\) give exactly

\[
K_{\boldsymbol\sigma}[W;R]
=\int W(u,R)\prod_i H_{t_i}(u^{-1}\sigma_iv_i)\,du.
\tag{HJ1.3}
\]

No endpoint is averaged in this identity. An exterior-measurable \(W(R)\) factors out. An internal \(W(u,R)\) does not.

## HJ1-A: the full invariant tensor

Let \(\pi_d\) be unitary, \(V_{\bf d}=\bigotimes_i\mathbb C^{d_i}\), and

\[
P_{\bf d}=\int\bigotimes_i\pi_{d_i}(u^{-1})\,du.
\]

Then \(P_{\bf d}=P_{\bf d}^*=P_{\bf d}^2\), and its range is precisely
\(\operatorname{Inv}(V_{\bf d})\). Thus, with \(W=1\),

\[
K_{\boldsymbol\sigma}(\mathbf v)
=\sum_{\mathbf d\ge1}\left[\prod_i d_i e^{-(d_i^2-1)t_i/2}
\sigma_i^{d_i-1}\right]
\operatorname{Tr}\!\left[P_{\bf d}\bigotimes_i\pi_{d_i}(v_i)\right].
\tag{HJ1.4}
\]

This is the six-terminal junction, including its common scalar. If \(\{\iota_a\}\) is an orthonormal invariant basis, the trace is
\(\sum_a\langle\iota_a,(\bigotimes_i\pi_{d_i}(v_i))\iota_a\rangle\). These terms need not be individually positive even though the original integral is positive.

**Proof.** Haar invariance proves that the average maps into the invariant space and acts identically there. Inversion invariance proves self-adjointness. Expand the six characters as traces and interchange sums with the Haar integral. This interchange is justified uniformly by

\[
\sum_{\bf d}\prod_i d_i^2e^{-(d_i^2-1)t_i/2}
=\prod_iH_{t_i}(I)<\infty.
\]

Finally \(\pi_d(-I)=(-1)^{d-1}I\) preserves every center mark in (HJ1.4). In particular, the Haar projector vanishes if the total center parity \(\sum_i(d_i-1)\) is odd. \(\square\)

For a bounded internal source replace \(P_{\bf d}\) by the exact source matrix

\[
Q_{{\bf d},W}(R)=\int W(u,R)\bigotimes_i\pi_{d_i}(u^{-1})\,du.
\tag{HJ1.5}
\]

The same expansion converges absolutely. In general \(Q_{{\bf d},W}\) is not a Haar projector and need not be self-adjoint. The original positive integral, not an invented positivity of (HJ1.5), remains the reference. The formula extends to integrable \(W\) since the heat factors are bounded.

## HJ1-B: exact connected four- and six-terminal responses

The following auxiliary law is only a calibration of the complete kernel. Give the six endpoints independent Haar reference measure and density

\[
K_{\mathbf t}(\mathbf v)=\int\prod_iH_{t_i}(u^{-1}v_i)du.
\]

Its integral is one. Equivalently, draw a uniform root \(U\), then draw six independent Brownian endpoints conditional on that root. This endpoint law is **not** claimed to be the surrounding Wilson marginal. Its cumulants below are not coefficients of the bare boundary function \(\log K(\mathbf v)\) or its Fourier expansion; replacing them by such coarse-action coefficients would require a separate derivation.

Write \(X_i=\chi_2(V_i)\), \(a_i=e^{-3t_i/2}\). For any distinct subset \(S\),

\[
\mathbb E\prod_{i\in S}X_i
=\left(\prod_{i\in S}a_i\right)\int\chi_2(u)^{|S|}du.
\tag{HJ1.6}
\]

The relevant Haar moments are

\[
\int\chi_2^2=1,\qquad \int\chi_2^4=2,\qquad
\int\chi_2^6=5,
\tag{HJ1.7}
\]

and odd moments vanish. Hence the distinct-variable joint cumulants are

\[
\operatorname{cum}(X_1,X_2,X_3,X_4)=-\prod_{i=1}^4a_i,
\qquad
\operatorname{cum}(X_1,\ldots,X_6)=5\prod_{i=1}^6a_i.
\tag{HJ1.8}
\]

**Proof.** Conditional heat evolution of \(\chi_2\) gives (HJ1.6). For \(u\in S^3\), the normalized marginal of \(x=\operatorname{Re}u\) is \((2/\pi)\sqrt{1-x^2}\,dx\). Therefore
\(\int(2x)^{2m}du=\frac1{m+1}\binom{2m}{m}\). This proves (HJ1.7). The fourth cumulant is \(2-3=-1\). The sixth is \(5-15\cdot2+30=5\); each term carries the same product of \(a_i\). \(\square\)

The two-endpoint marginals really are \(H_{t_i+t_j}(v_i^{-1}v_j)\). Nevertheless, replacing the joint kernel by a product of three disjoint pair marginals predicts sixth moment \(\prod_i a_i\), whereas the correct value is \(5\prod_i a_i\). A Gaussian Wick rule predicts \(15\prod_i a_i\), also incorrect. This rejects those two specific reductions. It does not assert that every imaginable pairwise latent-variable representation is impossible.

Representation-theoretically, the fundamental six-leg invariant space has dimension five. One exact fusion calculation is

\[
(\tfrac12)^{\otimes6}=5(0)\oplus9(1)\oplus5(2)\oplus1(3),
\]

whose dimensions sum to \(5+27+25+7=64\). Keeping only a chosen singlet pairing loses channels.

## What this changes and what it does not

The legal local coarse object is a six-terminal scalar/tensor together with its full mark record, rather than a scalar function of the sum of six clocks. HJ1 supplies exact character truncation targets and detects a sixth-order connected contribution even with no internal source. It gives neither a favorable relative marked scalar nor a probability estimate for favorable boundary configurations. That latter obstruction triggers HJ2.

The Haar projector also exists for U(1); there it enforces integer charge conservation instead of a multi-dimensional intertwiner space. HJ1 alone is not a mass-gap criterion and does not purport to reject the U(1) Coulomb phase. Massive Gaussian and rare-sector checks are consistent: the Gaussian Wick comparison is an explicitly different auxiliary law, and no physical sector is discarded here.
