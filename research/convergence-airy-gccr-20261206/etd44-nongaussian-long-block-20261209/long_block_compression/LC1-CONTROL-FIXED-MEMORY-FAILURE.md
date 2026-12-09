# LC1 control — Fixed return depth fails even with a uniform spectral gap

2026-12-09. **PROVED-DRAFT.** A generic positive-operator control for LC1, not an original Wilson model and not a separately counted ETD event. This prevents interpreting a failure of a shallow long-block compression as failure of a physical mass gap.

## A finite, exactly normalized family

Fix \(0<r\le1/16\), and put

\[
 b=\frac{r}{(1+r)^2},\qquad a=2b,\qquad\delta=4b<1.
\]

On a chain with \(L\) high vertices, let \(D_L\) be the real tridiagonal matrix with diagonal \(a\) and off-diagonal \(b\). It satisfies \(0\prec D_L\prec\delta I\). Define

\[
 f_L(z)=\langle e_1,(z-D_L)^{-1}e_1\rangle,\qquad
 a_{0,L}=1-b^2f_L(1),
\]

\[
 T_L=\begin{pmatrix}a_{0,L}&be_1^*\\be_1&D_L\end{pmatrix},
 \qquad P=|e_0\rangle\langle e_0|.
 \tag{1}
\]

Since \(1=a+b(r+r^{-1})\), the elementary second-order recurrence for the inverse tridiagonal matrix gives

\[
 f_L(1)=\frac rb\frac{1-r^{2L}}{1-r^{2L+2}}.
 \tag{2}
\]

For completeness, solve \((I-D_L)v=be_1\) with endpoint conditions \(v_0=1\), \(v_{L+1}=0\). Its solution is

\[
 v_j=\frac{r^j-r^{2L+2-j}}{1-r^{2L+2}},\qquad 1\le j\le L.
\]

The first coordinate is \(bf_L(1)\), proving (2) without an imported approximation formula.

The Schur complement of \(I-D_L\) in \(I-T_L\) is zero by definition, so \(T_L\preceq I\) and \(1\) is an eigenvalue. Also \((D_L^{-1})_{11}=L/[b(L+1)]\). Thus the Schur complement for positivity of \(T_L\) is at least

\[
 (1-br)-b>0.
\]

Consequently \(0\prec T_L\preceq I\), with simple Perron eigenvalue exactly one. Every other eigenvalue is at most \(\delta\), by interlacing with \(D_L\). This is a uniform one-step gap of at least \(1-\delta\). The entries are nonnegative and irreducible; conjugation by the strictly positive Perron eigenvector gives a reversible birth–death Markov chain.

Its Perron vector is proportional to \((1,v_1,\ldots,v_L)\). Since \(0\le v_j\le r^j\), its normalized weight at \(e_0\) is at least \(1-r^2\). Therefore

\[
 PT_L^NP\succeq(1-r^2)P\qquad(N\ge1).
 \tag{3}
\]

## The retained return space and its exact missing Perron weight

For \(m<L\), the LC1 return space is exactly the first \(m\) high vertices, because all tridiagonal couplings are nonzero. Thus \(S_{m,L}\) is the leading \((m+1)\)-by-\((m+1)\) principal block of \(T_L\). Its top eigenvalue \(\mu_{m,L}\) lies below one and above \(a_{0,L}\ge1-br>\delta\).

Write

\[
 e_j=b^2\left(\frac rb-f_j(1)\right)
 =\frac{b r^{2j+1}(1-r^2)}{1-r^{2j+2}}.
\]

The scalar Schur equation \(h_m(z)=z-a_{0,L}-b^2f_m(z)\) vanishes at \(\mu_{m,L}\) and satisfies

\[
 h_m(1)=e_m-e_L,
 \qquad 1\le h'_m(z)\le
 K_r:=1+\frac{b^2}{(1-br-\delta)^2}
\]

throughout \([\mu_{m,L},1]\). For \(L\ge m+1\), \(e_L\le r^2e_m\). The mean-value theorem gives the uniform lower bound

\[
 1-\mu_{m,L}\ge c_r r^{2m},\qquad
 c_r=\frac{br(1-r^2)^2}{K_r}>0.
 \tag{4}
\]

Using (3), (4), and \(S_{m,L}^N\preceq\mu_{m,L}^NI\),

\[
 \boxed{\displaystyle
 \|PT_L^NP-PS_{m,L}^NP\|
 \ge1-r^2-\exp(-c_rNr^{2m}).}
 \tag{5}
\]

For \(m=o(\log N)\), with any \(L\ge m+1\), the right side tends to \(1-r^2\). Thus a logarithmic return depth is necessary in the worst case for the original-Perron-normalized full-block approximation of LC1, even for this uniformly gapped positive family. The upper theorem and this lower control have different constants but the same logarithmic order in time.

Rescaling the compressed matrix by its own top eigenvalue changes the object in (5). That rescaling is not a proof of a small error relative to the original Perron normalization. The following two-sector control shows that it can also misrepresent normalized non-vacuum propagation.

## Why simply renormalizing each approximation is not a universal repair

Fix \(m\) and a finite \(L>m\). Choose \(r_1>0\), then a smaller \(r_2>0\) such that the corresponding compressed roots satisfy \(\mu_1<\mu_2<1\); this is possible since \(\mu_1<1\) and \(\mu_2\to1\) as \(r_2\downarrow0\). Consider the full positive two-sector operator

\[
 \mathcal T_N=T_L(r_1)\oplus(1-N^{-1})T_L(r_2),\qquad N\ge2.
\]

Its true top eigenvalues are \(1\) and \(1-N^{-1}\), once \(N\) is sufficiently large, so its normalized second eigenvalue after \(N\) steps tends to \(e^{-1}\). All other eigenvalues lie below a fixed \(\delta_*<1\). The shallow compression has two candidate top roots \(\mu_1\) and \((1-N^{-1})\mu_2\). For large \(N\), its top root comes from the second sector. Every other compressed root is bounded by a fixed fraction below that root. Consequently its internally normalized second eigenvalue after \(N\) steps tends to zero.

This control has a unique actual Perron root but invariant sectors, as all-sector comparisons are supposed to allow. It is not offered as a Wilson or Gaussian model. It shows exactly why an unbudgeted one-step root error, even after normalizing the approximation itself, cannot certify the original fixed-physical-time spectrum. LC1 pays that error through real return moments; it does not assume it away.

## Scope and count

The finite chain is a deliberately transparent massive control. Its purpose is to test the new approximation, not to supply non-Abelian dynamics. Equations (1)–(5) are self-contained elementary recurrence and Schur calculations. This is part of the adversarial check and repair of the LC1 source-to-return event, with **zero additional event credit**. A separate massless Maxwell verification is not claimed; LC1's abstract assumptions are group-blind, which already prevents using it alone as a non-Abelian mass mechanism.
