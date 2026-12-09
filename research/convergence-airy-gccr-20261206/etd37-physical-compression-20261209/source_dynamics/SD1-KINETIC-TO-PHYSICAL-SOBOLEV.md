# SD1 — Kinetic-image concentration pays physical low-energy electric regularity

Status: **PROVED-DRAFT**. Same-team draft; inherited inputs retain their own recorded status.

## Claim and scope

Use probability Haar on all original spatial SU(2) edges of a finite three-dimensional periodic slice, with each period at least four. Fix any static magnetic center background. The full, unpinned physical transfer is

\[
 A=M P_G K M,\qquad V=K^{1/2}P_GM,\qquad V^*V=A,
\]

where \(M=\exp[-\beta\sum_{p\ \mathrm{spatial}}(1-W_p)/2]\), \(K\) is the product of normalized Wilson convolutions and \(P_G\) is the Gauss projector. A common scalar shift of the action changes none of the statements below. Write \(\lambda_0=\|A\|\) on the physical Hilbert space, and

\[
 \mathcal H_\theta=\operatorname{Ran}{\bf1}_{[\theta\lambda_0,\lambda_0]}(A),\qquad 0<\theta\le1.
\]

For \(\beta\ge1\), **every** \(\psi\in\mathcal H_\theta\), and each original spatial edge \(e\),

\[
 \boxed{\|\nabla_e\psi\|_2^2\le
 \beta\left(6+\frac{16\sqrt2}{\theta^2}\right)\|\psi\|_2^2.}
 \tag{SD1.1}
\]

The metric is the unit-round \(S^3\) metric: representation degree \(n\) has Casimir \(n(n+2)\). This is an electric coordinate Sobolev estimate, **not** a lower bound for the physical Hamiltonian \(-a^{-1}\log(A/\lambda_0)\), and not a bound for \(F=\psi/\Omega\) in the vacuum law. It applies uniformly to all linear combinations in the true spectral window. For energy window \([0,E]\), take \(\theta=e^{-aE}\).

## Inherited input and novelty

ETD36 proves the actual kinetic tilt, with

\[
 \Phi_\beta(n)=\frac{n(n+2)}{4\beta+n+2},\qquad C_\beta\le2^{3/2},
\]

and, for one original edge,

\[
 V^*2^{\Phi_\beta(n_e)}V\preceq A^{\{e\}},\qquad
 \|A^{\{e\}}\|\le C_\beta\lambda_0.
 \tag{SD1.2}
\]

That theorem controls kinetic-image labels. The new step returns to the actual physical wavefunction, cancels the Perron denominator, and avoids the naive \(\beta^2\) derivative cost of \(M\).

## Proof

It suffices to normalize \(\psi\). Let \(f=A^{-1}\psi\) on \(\mathcal H_\theta\), \(g=Vf\), and \(h=K^{1/2}g\). The spectral window is finite dimensional and bounded away from zero, so this inverse is unambiguous. Central Wilson convolution is smoothing and commutes with left-invariant derivatives. Since \(g\) is gauge invariant,

\[
 \psi=V^*g=Mh,\qquad \|f\|^2\le(\theta\lambda_0)^{-2}.
\]

For \(x=n(n+2)\), \(y=\Phi_\beta(n)\), and \(\beta\ge1\),

\[
 x=y(4\beta+n+2)\le y(6\beta+\sqrt x)
 \le6\beta y+\tfrac12x+\tfrac12y^2.
\]

Thus \(x/\beta\le12y+y^2\). Since

\[
 \sup_{y\ge0}(12y+y^2)2^{-y}
 \le\frac{12}{e\log2}+\frac4{e^2(\log2)^2}<8,
\]

\(n(n+2)\le8\beta2^{\Phi_\beta(n)}\). Applying (SD1.2),

\[
 \|\nabla_eg\|^2\le8\beta\langle g,2^{\Phi_\beta(n_e)}g\rangle
 \le\frac{8\beta C_\beta}{\theta^2\lambda_0}.
 \tag{SD1.3}
\]

The positive raw transfer \(T=MKM\), before Gauss projection, has a continuous strictly positive kernel. Its normalized positive Perron vector is unique. Every gauge transform preserves that vector by uniqueness, so the raw Perron vector is physical and \(\|T\|=\lambda_0\). Consequently

\[
 \|K^{1/2}M^2K^{1/2}\|=\|MKM\|=\lambda_0.
 \tag{SD1.4}
\]

This raw-space observation is necessary: an individual derivative of a gauge-invariant function need not be gauge invariant.

For a positive smooth multiplier \(M\), integration by parts on a compact group gives the weighted IMS identity

\[
 \|\nabla_e(Mh)\|^2
 =\int M^2|\nabla_eh|^2-\int M\Delta_eM\,|h|^2.
 \tag{SD1.5}
\]

The product-rule cross term equals \(-\int(|\nabla_eM|^2+M\Delta_eM)|h|^2\), cancelling the explicit squared multiplier gradient. Each spatial edge meets exactly four original spatial plaquettes, and \(\Delta_eW_p=-3W_p\), including a fixed center sign. Hence

\[
 -\frac{\Delta_eM}{M}
 =-\Delta_e\log M-|\nabla_e\log M|^2
 \le\frac{3\beta}{2}\sum_{p\ni e}W_p\le6\beta.
 \tag{SD1.6}
\]

For each of the three left-invariant unit derivatives \(X_{e,j}\), centrality gives \(X_{e,j}h=K^{1/2}X_{e,j}g\). Equations (SD1.4)–(SD1.6) therefore give

\[
 \|\nabla_e\psi\|^2
 \le\lambda_0\|\nabla_eg\|^2+6\beta\|\psi\|^2
 \le\beta(6+8C_\beta/\theta^2),
\]

which proves (SD1.1). No source degree cutoff, source support assumption, vacuum lower bound or independent-edge sampling is used.

## Primary proof retrieval

The new trigger was recorded in `TRIGGERS.md` before search. Read Avramska-Lukarska–Hundertmark–Kovařík, *Absence of positive eigenvalues of magnetic Schrödinger operators*, CRC preprint 2022/39, Appendix C, Theorem C.1 and its complete product-rule proof, PDF pp. 50–51 (printed pp. 48–49):

https://www.waves.kit.edu/downloads/CRC1173_Preprint_2022-39.pdf

The retrieved proof supplies the quadratic-form product-rule mechanism. Equation (SD1.5) is derived above on the actual compact link group; no Euclidean Schrödinger spectral conclusion is imported.

## Remaining obstacle

The estimate costs \(O(\beta)\) per edge and concerns \(|\psi|^2dU\). It does not yet give a usable nonlinear concentration budget for growing source blocks, nor any regularity of the density \(|F|^2\) relative to the interacting vacuum law. The next event tests whether compact-group Sobolev structure improves this into a logarithmic source entropy cost without replacing the Wilson law.
