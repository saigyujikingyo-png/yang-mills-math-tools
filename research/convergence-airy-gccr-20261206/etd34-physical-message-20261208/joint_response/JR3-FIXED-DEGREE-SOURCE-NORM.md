# JR3 — Fixed-degree internal sources preserve a conditional norm reserve

Status: analytic finite-dimensional/continuous-kernel proof; constants existential.
This is a theorem about the actual eleven-face conditional Wilson law, not
about the retained exterior marginal or the physical transfer spectrum.

## Statement

Let

\[
 dp_{\beta,A,B}(u,v)=Z^{-1}
 e^{\beta(u\cdot v+A\cdot u+B\cdot v)}\,du\,dv,\qquad
 4\leq |A|,|B|\leq5,\quad (u,v)\in S^3\times S^3.
\]

For fixed integer \(L\), let \(F(u,v)\) be any nonzero complex polynomial
restricted to the two spheres, of degree at most \(L\) separately in
each variable. Its coefficients may depend arbitrarily on \(\beta,A,B\).
Use the *actual normalized joint tilt*

\[
 dp^F=\frac{|F|^2\,dp}{E_p|F|^2},
\]

and its own two marginal laws. There exist \(c_L>0\) and
\(\beta_L<\infty\), independent of all those coefficients and of \(A,B\),
such that the centered conditional-expectation norm satisfies

\[
 \boxed{\ \|\mathbb E_{p^F}[\,\cdot\mid u]\|_{L^2_0(p^F_v)
       \to L^2_0(p^F_u)}\leq1-c_L,\quad \beta\geq\beta_L.\ }
\]

No explicit numerical \(c_L,\beta_L\), bound uniform in growing \(L\),
or physical mass-gap consequence is asserted.

## 1. A thermal Christoffel bound on the actual sphere

Write \(p_h(du)=e^{h n\cdot u}du/F_0(h)\), \(h\geq1\), and let
\(\Pi_L(S^3)\) denote restricted polynomials of degree at most \(L\).
The evaluation norm is

\[
 K_{h,L}(u)=\sup_{P\ne0}
  \frac{|P(u)|^2}{E_h|P|^2}.
\]

We prove

\[
 \boxed{\ K_{h,L}(u)\leq \mathsf C_L[1+h(1-n\cdot u)]^{2L}. \ }       \tag{1}
\]

Set \(t=n\cdot u\), \(w=u-tn\in\mathbb R^3\), and take an orthonormal
solid-harmonic basis \(H_{\ell,a}\) in the three tangent coordinates.
The following is a basis of \(\Pi_L(S^3)\):

\[
 \phi^{(h)}_{j\ell a}(u)
   =h^{j+\ell/2}(1-t)^jH_{\ell,a}(w),
 \qquad j+\ell\leq L.                                      \tag{2}
\]

Indeed harmonic decomposition in \(w\), followed by
\(|w|^2=1-t^2\), gives the spanning statement; its dimension is
\(\sum_{\ell=0}^L(2\ell+1)(L-\ell+1)=\sum_{n=0}^L(n+1)^2\).
Writing \(r=h(1-t)\), one has \(h|w|^2\leq2r\), hence

\[
 |\phi^{(h)}_{j\ell a}(u)|^2\leq C_{L}(1+r)^{2L}.             \tag{3}
\]

Under the chart \(u=\exp_n(x/\sqrt h)\), the normalized measure \(p_h\)
converges with every fixed polynomial moment to the standard Gaussian
on \(\mathbb R^3\), and (2) tends to
\((|x|^2/2)^jH_{\ell,a}(x)\). These limiting polynomials are linearly
independent by harmonic decomposition. The corresponding Gram matrix
is therefore positive definite. Polynomial moment convergence follows
directly from the radial density
\(r^{1/2}e^{-r}(1-r/(2h))^{1/2}\), \(0<r<2h\), after normalization;
its moments are uniformly bounded for \(h\geq1\).

Thus the least eigenvalue of the Gram matrix in (2) stays bounded
away from zero as \(h\to\infty\). On any remaining compact \(h\)-interval
the same conclusion follows from continuity and strict positivity of
the spherical density. Rotation invariance removes dependence on \(n\).
The inverse-Gram evaluation identity, together with (3), proves (1).
Complex coefficients cause no change: use the Hermitian Gram form.

The inverse-Gram variational identity and the need to use the polynomial
quotient on an algebraic support were inspected in Pauwels--Putinar--
Lasserre, arXiv:1810.08480v2, §2 Lemma 1 and §3.3. The harmonic
decomposition was checked against Dai--Xu, arXiv:1304.2585, Theorem 1.3
and Corollary 1.5. The thermal, uniform estimate (1) is proved here.

## 2. Pay the two conditional source denominators

Let \(B_\beta=p/\sqrt{p_up_v}\) be the half-density kernel of JR1.
Define the exact conditional moments

\[
 M_u(u)=E_p(|F|^2\mid u),\qquad M_v(v)=E_p(|F|^2\mid v).
\]

The normalized tilted kernel is exactly

\[
 B_\beta^F(u,v)
   =B_\beta(u,v)\frac{|F(u,v)|^2}{\sqrt{M_u(u)M_v(v)}}.        \tag{4}
\]

The common normalization \(E_p|F|^2\) cancels in this expression.
Conditionally on \(u\), \(v\) has the von Mises--Fisher law with field
\(\beta(B+u)\); conditionally on \(v\), the other field is
\(\beta(A+v)\). The two Christoffel inequalities applied separately
to (4) give

\[
 |B_\beta^F|^2
 \leq |B_\beta|^2
 K_{\beta|B+u|,L}^{\,\widehat{B+u}}(v)
 K_{\beta|A+v|,L}^{\,\widehat{A+v}}(u).                      \tag{5}
\]

Polynomial sections that vanish identically cause zero marginal
density; define the kernel to be zero there. Their exceptional set is
null unless \(F\) is the zero polynomial on the product sphere, which
was excluded. This handles the conditional normalizers without a
lower bound on the pointwise amplitude.

Let \(u_*,v_*\) be the unique maximizing pair of JR1 and use its
\(\sqrt\beta\)-charts \(x,y\). The two best-response maps are
\(1/3\)-Lipschitz. Since their field lengths lie in \([3,6]\),
both conditional thermal radii in (5) are at most
\(C(|x|^2+|y|^2)\). After the same Haar half-density transformation
and zero extension as JR1, its global bound gives

\[
 |\widetilde B_\beta^F(x,y)|^2
 \leq \mathsf C_L(1+|x|^2+|y|^2)^{4L}
      e^{-c(|x|^2+|y|^2)}.                                \tag{6}
\]

This bound is uniform in every coefficient of \(F\); in particular it
controls rare high test-function modes. Weak convergence of measures
alone would not supply (6).

## 3. Compactness of the entire fixed-degree source family

Normalize \(E_p|F|^2=1\) and expand \(F\) in the product of the bases
(2), centered at \(u_*,v_*\), with \(h=\beta\). The joint Gram matrices
converge uniformly over the compact \(A,B\)-parameter set to positive
definite Gaussian polynomial Gram matrices.

For completeness, the joint density has a direct global domination.
Put \(\alpha=|A+v_*|\), \(\gamma=|B+u_*|\). Expanding about the maximum
gives the exact identity

\[
 S_* - S(u,v)
 =\frac{\alpha}{2}|u-u_*|^2+\frac{\gamma}{2}|v-v_*|^2
   -(u-u_*)\cdot(v-v_*)
 \geq |u-u_*|^2+|v-v_*|^2.                                \tag{7}
\]

Together with a local lower bound on the normalizer this proves all
required rescaled moment limits, including varying exterior fields.
The limiting Gaussian precision is

\[
 Q=\begin{pmatrix}\alpha I&-M\\-M^\top&\gamma I\end{pmatrix},
 \quad M=E^\top F_{\rm tan},\quad Q\geq2I,
\]

and ranges over a compact positive-definite set.

Consequently the normalized coefficient vectors are bounded and,
along every subsequence, admit a further limit to a nonzero
normalized complex polynomial \(P(x,y)\), of degree at most \(2L\)
in each variable. The tilted joint densities and marginals then
converge almost everywhere to those of

\[
 d\gamma_{Q,P}
  = |P(x,y)|^2\,d\gamma_Q/E_{\gamma_Q}|P|^2.                 \tag{8}
\]

Their exact half-density kernels converge almost everywhere. Bound
(6) proves convergence in Hilbert--Schmidt norm, not merely weak
convergence. Frames can be chosen along convergent subsequences;
operator norms are unchanged by the resulting rotations.

## 4. A strict and uniform limiting reserve

Every nonzero real or complex polynomial has a null zero set unless
it vanishes identically. Thus (8) has a density positive almost
everywhere on the full product space. Its half-density kernel is
Hilbert--Schmidt by the Gaussian analogue of (5). Equality in the
conditional-expectation contraction would require
\(f(x)=g(y)\) jointly almost everywhere. Positivity on the product
then forces both functions to be constant. Hence the singular value
one is simple, and compactness of the kernel gives a second singular
value strictly below one.

The family of normalized polynomials of bidegree at most \(2L\)
together with the compact precision family is compact in coefficient
coordinates. The same polynomial domination proves Hilbert--Schmidt
continuity on that family, including limits having polynomial zero
sets. Therefore its largest second singular value \(q_L^*\) is
strictly smaller than one.

If the stated uniform finite-\(\beta\) theorem failed, a sequence of
normalized sources and exterior fields would converge as above to a
limit with second singular value one, contradicting this compact
maximum. Taking, for example, \(c_L=(1-q_L^*)/2\) after a sufficiently
large \(\beta_L\) proves the claim.

## Boundary of use

The result admits arbitrary interference between internal polynomial
source terms and arbitrary coefficients, with the actual tilted
normalizers. It concerns mixing *inside the conditional block*.
JR2 shows why it does not bound the integrated boundary message.
Occupation of strong-field blocks under a global source law requires
an additional actual-law estimate; MC3 supplies one geometric
entropy budget but does not prove the target signed cancellation.
The constants are not uniform over growing degree or all smooth
sources. Those are separate obstacles, investigated next.
