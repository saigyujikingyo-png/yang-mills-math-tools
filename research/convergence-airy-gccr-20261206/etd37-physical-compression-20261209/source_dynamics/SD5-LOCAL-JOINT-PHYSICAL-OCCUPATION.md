# SD5 — Localize the magnetic price before returning to all physical sources

Status: **PROVED-DRAFT**. Same-team draft; inherited inputs retain their own recorded status.

## Geometry and statement

Assume \(\beta\ge1\). Keep the untwisted, original, unpinned SU(2) Wilson transfer of SD4. Assume the three spatial periods \(L_j\) are powers of two. Choose a power-of-two block side \(\ell\ge4\) with \(2\ell\le\min_j L_j\). The closed spatial blocks

\[
 B_b=\ell b+[0,\ell]^3
\]

are indexed by \(\mathcal B=\prod_j\mathbb Z/(L_j/\ell)\mathbb Z\), with
\(B=|\mathcal B|=V_s/\ell^3\). Neighboring blocks share boundary vertices. Define

\[
 D_b(U)=\sum_{p:\,\text{every vertex of }p\text{ lies in }\ell b+(0,\ell)^3}
 \left(1-\tfrac12\operatorname{Tr}U_p\right).
\]

These are original **spatial** plaquettes strictly inside the block. Their supports are disjoint, all reflected copies have the same form, and

\[
 \sum_{b\in\mathcal B}D_b\le D_{\rm sp}.
 \tag{SD5.1}
\]

For any set \(I\subset\mathcal B\), \(q=|I|\), and every normalized \(\psi\) in the complete physical window \(\mathcal H_\theta\),

\[
 \boxed{\mathbb E_{|\psi|^2dU}
 \exp\left(\frac\beta2\sum_{b\in I}D_b\right)
 \le\theta^{-1}\exp(K_0q\ell^3).}
 \tag{SD5.2}
\]

No independence of blocks is used. The source cost is one \(\theta^{-1}\), including all interference among electric and neutral window modes.

For any \(d\ge0\),

\[
 \boxed{\mathbb P_{|\psi|^2dU}\left(D_b\ge d\ell^3\text{ for every }b\in I\right)
 \le\min\{1,\theta^{-1}e^{-q\ell^3(\beta d/2-K_0)}\}.}
 \tag{SD5.3}
\]

At the thermal scale \(D_b\ge u\ell^3/\beta\), the exponent is \(-q\ell^3(u/2-K_0)\). Every assertion is also an actual source-Gram inequality by testing arbitrary linear combinations, and holds for density matrices supported in \(\mathcal H_\theta\).

## 1. Reflection positivity is used only before source admission

On the original four-dimensional untwisted torus of temporal period \(N\), reflect through two parallel **spatial site** planes. A link or plaquette has width at most one in the normal direction, so none meets both open halves. Holding the boundary links fixed, Haar integration and the Wilson action split into a positive-half part, its reflected copy, and a common positive boundary weight. Thus, for half-supported complex functions,

\[
 \int F\,\overline{\Theta G}\,d\mu_{N,\beta}
 =Z^{-1}\int db\,w_0(b)I_F(b)\overline{I_G(b)},
\]

which is a positive semidefinite form. Oriented links reversed by the reflection are inverted; \(\tfrac12\operatorname{Tr}U_p\) and Haar are invariant. This is also the untwisted specialization of ETD30 R2's explicit cochain proof. No twist-sector average or arbitrary source reflection positivity is imported.

Treat the entire temporal column as part of the local variables. The usual repeated Cauchy–Schwarz chessboard argument applies in the three spatial directions. It is unaffected by the temporal length, which is kept finite in this step.

## 2. Local source-free free-energy ratio

Set

\[
 D_I=\sum_{b\in I}D_b,\qquad s=\beta/2,\qquad
 f_{N,b}=\exp\left(s\sum_{t=0}^{N-1}D_b(U_t)\right).
\]

The exact chessboard inequality for distinct blocks gives

\[
 \mathbb E_{\mu_{N,\beta}}\prod_{b\in I}f_{N,b}
 \le\left[\mathbb E_{\mu_{N,\beta}}
 \prod_{b\in\mathcal B}f_{N,b}\right]^{q/B}.
 \tag{SD5.4}
\]

The strict-interior definition eliminates face multiplicity: by (SD5.1),

\[
 \mathbb E\prod_{b\in\mathcal B}f_{N,b}
 \le\frac{Z_N(\beta/2,\beta)}{Z_N(\beta,\beta)}.
 \tag{SD5.5}
\]

The left side of (SD5.4) is exactly the partition ratio obtained by decreasing spatial coupling on the original faces of \(I\) at every time slice. Its physical transfer is

\[
 A_I=e^{\beta D_I/4}A_{\beta,\beta}e^{\beta D_I/4}.
\]

Use SD4's exact temporal normalization cancellation and take the \(N\)-th root, at fixed \(\beta,V_s,\ell,I\). Equations (SD5.4)–(SD5.5) and SD4.1 yield

\[
 \frac{\lambda_0(A_I)}{\lambda_0(A_{\beta,\beta})}
 \le\left[\frac{\lambda_0(A_{\beta/2,\beta})}
 {\lambda_0(A_{\beta,\beta})}\right]^{q/B}
 \le e^{K_0qV_s/B}=e^{K_0q\ell^3}.
 \tag{SD5.6}
\]

This is the missing localization: the price depends on the selected blocks, not the whole spatial volume.

## 3. Return to the actual low-energy source law

Only now apply SD3 to \(A_I\) and \(D_I\). Its factorization statement gives (SD5.2). On the intersection in (SD5.3), \(D_I\ge qd\ell^3\); exponential Markov proves the tail. There was no reflection step on \(|\psi|^2dU\), which need not be reflection positive.

For a finite source family, with genuine Gram \(G\), the full matrix statement is

\[
 [\langle\psi_i,e^{\beta D_I/2}\psi_j\rangle]_{ij}
 \preceq\theta^{-1}e^{K_0q\ell^3}G.
 \tag{SD5.7}
\]

In particular an arbitrary growing family needs no union bound over its basis size: (SD5.7) already holds for all its linear combinations. A union bound over **geometric block subsets**, when desired, gives

\[
 \mathbb P_{|\psi|^2dU}\bigl(\#\{b:D_b\ge d\ell^3\}\ge k\bigr)
 \le\min\{1,\theta^{-1}{B\choose k}
 e^{-k\ell^3(\beta d/2-K_0)}\}.
\]

## 4. Exact scope at the Gram gate

The bound pays actual equal-time **spatial curvature occupation** for complete low-energy physical states. For four spatial staples \(v_1,\ldots,v_4\), the original unit link \(u\), and \(\delta_i=1-u\cdot v_i\), the exact identity is
\[
 4\sum_{i=1}^4\delta_i-\sum_{i<j}(1-v_i\cdot v_j)
 =\frac12\left|\sum_{i=1}^4v_i-4u\right|^2\ge0.
\]
Thus spatial four-staple Gram defects are bounded by four times their four original face deficits and can be admitted when those faces lie in the chosen interiors. The six-staple spacetime Gram variable of ETD27 includes temporal faces and is not automatically covered by this equal-time theorem.

The block boundary layers are omitted, not deleted from the Wilson action. Every original face is strictly inside a block of at least one of the eight meshes obtained by shifting each coordinate by either zero or \(\ell/2\); this elementary covering can be used with a finite union/color price if the target requires full spatial face coverage. Equations (SD5.2)–(SD5.3) refer to one stated mesh.

Neither the transported signed posterior \(H\) nor an arbitrary conditioned bridge is proved to be \(|\psi|^2dU\) for \(\psi\in\mathcal H_\theta\). This theorem cannot be applied to those sources by renaming them. It also leaves the neutral signed exchange/bridge contraction and fixed-physical-time spectral matching open. The center-even geometry bound has Abelian analogues, so it supplies no non-Abelian mass-gap discriminator by itself.

## Primary proof retrieval

The SD5 trigger preceded retrieval. Read Biskup's primary notes, *Reflection Positivity and Phase Transitions in Lattice Spin Models*, arXiv:math-ph/0610025v2, §5.3 in full through Theorem 5.2's proof: closed blocks sharing boundary vertices, the normalized multilinear maximizer argument in one dimension, Cauchy–Schwarz (5.42), and induction in spatial directions. The proof is applied to the explicitly checked Wilson reflection algebra above, not by identifying gauge links with independent spins.

https://arxiv.org/html/math-ph/0610025v2#S5.SS3

Also re-read Faria da Veiga–O'Carroll, arXiv:2205.07376v2, §VI.5 (PDF pp. 34–35), multireflection of actual Wilson plaquette generating functions. Its mechanism motivates the source-free ratio localization; the physical spectral-window transfer is new here and supplied by SD3.

https://arxiv.org/pdf/2205.07376v2

## Status

A paid local and joint original physical-source geometry theorem has been obtained, with all normalization and block overlap costs explicit. The next unproved admission is whether the **actual transported signed posterior source** admits a representation or domination by these physical-window source matrices with controlled constants. Improving the numerical size of \(K_0\) is not that missing dynamical theorem.
