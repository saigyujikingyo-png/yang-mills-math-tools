# SD3 — Exact magnetic exponential moment for the full physical source window

Status: **PROVED-DRAFT**. Same-team draft; inherited inputs retain their own recorded status.

## Statement

Let \(A\) be the actual positive Gauss-projected Wilson transfer on one finite spatial slice, with probability Haar, a fixed static magnetic background and no pinned links. Let \(D(U)\ge0\) be a bounded, gauge-invariant sum of **original spatial plaquette deficits**, and let

\[
 A^{(D,s)}=e^{sD/2}A e^{sD/2},\qquad s\ge0.
\]

For instance, if \(D=\sum_{p\in\mathcal P_0}(1-W_p)\) and original magnetic coupling is \(\beta\), this is the actual transfer with magnetic coupling \(\beta-s\) on \(\mathcal P_0\), with the temporal kinetic kernel and all remaining couplings unchanged. Use the same common action normalization. Set \(\lambda_0=\|A\|\), \(\Lambda_s=\|A^{(D,s)}\|\), and \(Q_\theta={\bf1}_{[\theta\lambda_0,\lambda_0]}(A)\). Then

\[
 \boxed{Q_\theta e^{sD}Q_\theta
 \preceq\frac{\Lambda_s}{\theta\lambda_0}Q_\theta.}
 \tag{SD3.1}
\]

In particular every normalized true physical low-energy vector obeys

\[
 \boxed{\mathbb E_{|\psi|^2dU}e^{sD}\le
 \frac{\lambda_0(A^{(D,s)})}{\theta\lambda_0(A)}.}
 \tag{SD3.2}
\]

The result holds for arbitrary interference among low-energy modes, and for every density matrix supported in the spectral window. There is one global \(\theta^{-1}\) source cost, not one source cost for each altered plaquette.

## Proof using range factorization

Put \(C=e^{-sD/2}\). Positivity of the physical transfer gives

\[
 \theta\lambda_0Q_\theta\preceq A
 =C A^{(D,s)}C\preceq\Lambda_s C^2.
 \tag{SD3.3}
\]

Thus \(Q_\theta Q_\theta^*\preceq c CC^*\), where \(c=\Lambda_s/(\theta\lambda_0)\). Douglas factorization gives \(Q_\theta=CR\) with \(\|R\|^2\le c\). Here \(C\) is boundedly invertible at each finite lattice, so \(R=C^{-1}Q_\theta\). Therefore

\[
 Q_\theta e^{sD}Q_\theta=R^*R\preceq cQ_\theta,
\]

where the last restriction follows from \(R=RQ_\theta\). This proves (SD3.1). Equivalently, inverse quadratic-form order gives
\(\Lambda_s^{-1}e^{sD}\preceq A^{-1}\) on its form domain, but the factorization proof avoids a domain ambiguity at zero eigenvalue.

## Actual source Gram form

For any finite family \(\psi_i\in\mathcal H_\theta\), and its genuine Gram \(G_{ij}=\langle\psi_i,\psi_j\rangle\),

\[
 [\langle\psi_i,e^{sD}\psi_j\rangle]_{ij}
 \preceq\frac{\Lambda_s}{\theta\lambda_0}G.
 \tag{SD3.4}
\]

Hence for \(E\subset\{D\ge u\}\),

\[
 G_E\preceq e^{-su}\frac{\Lambda_s}{\theta\lambda_0}G.
 \tag{SD3.5}
\]

This is already a source-uniform positive matrix statement on the original physical space; no raw coefficient Gram or cap-law normalization has been inserted. It is stronger in source scope than inherited polynomial-degree admission, but its free-energy ratio still has to be paid.

## Primary proof retrieval

The SD3 trigger preceded search. Read R. G. Douglas, *On majorization, factorization, and range inclusion of operators on Hilbert space*, Proc. AMS **17** (1966), 413–415, Theorem 1 and its full proof (pp. 413–414). The direct AMS endpoint failed; the scanned original paper was read from the university-hosted copy:

https://home.agh.edu.pl/~rudol/Operat/DouglasFactorizationLemma.pdf

Its majorization-to-factorization construction is the mechanism used in (SD3.3). No conclusion about Wilson free-energy ratios is imported from that operator theorem.

## New obstruction

The Perron ratio in (SD3.2) might grow exponentially in the full spatial volume. A source theorem with an unspecified ratio is not a paid occupation theorem. The next event returns to the original four-dimensional Wilson partition function to pay that ratio in the untwisted vacuum sector while retaining fixed temporal normalization.
