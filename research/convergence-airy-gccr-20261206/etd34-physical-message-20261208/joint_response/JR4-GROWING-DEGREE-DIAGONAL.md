# JR4 — Growing source degree destroys the conditional reserve

Status: exact Haar reduction and fixed-beta endpoint asymptotics.
This diagnoses the source quantifier in JR3; it is not a counterexample
to a physical mass gap.

Fix \(\beta>0\) and the actual coherent eleven-face conditional law

\[
 dp_\beta(u,v)\propto
 e^{\beta u\cdot v+5\beta n\cdot u+5\beta n\cdot v}\,du\,dv.
\]

Take the internal source amplitude
\(F_L(u,v)=(1+u\cdot v)^L\). Its bidegree is \(L\). In the original
domino geometry \(u\cdot v\) is the normalized trace of the corrected
shared plaquette. On an untwisted shared plaquette this is a
gauge-invariant, target-label-independent local source. Whether it is
admitted on a selected physical time slice is a separate geometry
condition and is not asserted here.

## Exact one-dimensional reduction

Put \(r=u\cdot v\). The probability-Haar pair measure has radial
density \((2/\pi)\sqrt{1-r^2}\), \(-1<r<1\). At fixed \(r\), write

\[
 u=\sqrt{\frac{1+r}{2}}\,w+\sqrt{\frac{1-r}{2}}\,z,\qquad
 v=\sqrt{\frac{1+r}{2}}\,w-\sqrt{\frac{1-r}{2}}\,z,
\]

where \(w\) is uniform on \(S^3\) and \(z\) is uniform on the unit
\(S^2\subset w^\perp\). This follows by rotation invariance and the
orthogonality of \(u+v,u-v\), or directly by spherical slicing.
Consequently the *actual normalized source-tilted radial law* is

\[
 d\pi_{\beta,L}(r)=
 \frac{\sqrt{1-r^2}\,e^{\beta r}(1+r)^{2L}
       F_0(5\beta\sqrt{2+2r})\,dr}
 {\int_{-1}^1\sqrt{1-t^2}\,e^{\beta t}(1+t)^{2L}
       F_0(5\beta\sqrt{2+2t})\,dt}.                         \tag{1}
\]

All eleven original Wilson factors and the source normalization
are included. Conditionally on \(r\), \(w\) has field
\(h(r)=5\beta\sqrt{2+2r}\) in direction \(n\); \(z\) stays uniform
in its tangent sphere.

At fixed \(\beta\), putting \(t=1-r\) gives a positive analytic
prefactor times \(t^{1/2}(1-t/2)^{2L}\). The endpoint mechanism,
after \(s=-2\log(1-t/2)\), is an ordinary Laplace integral with
leading power \(s^{1/2}\). The Taylor remainder is dominated near
zero and the complementary interval is exponentially small.
Watson's lemma therefore gives

\[
 E_{\pi_{\beta,L}}(1-r)=\frac{3}{2L}+O_\beta(L^{-2}).         \tag{2}
\]

More generally the source-tilted pair converges weakly to \(u=v=w\)
with \(dw\propto e^{10\beta n\cdot w}dw_{\rm Haar}\). This is a
singular diagonal limit; it is not a replacement of the finite-\(L\)
joint law by an independent product.

## A normalized test already has correlation tending to one

Choose \(n=e_0\), and test \(u_1,v_1\). Their means vanish by
transverse rotations. Set

\[
 a(h)=I_2(h)/(hI_1(h)),\qquad a(0)=1/4,\qquad
 a_\beta=a(10\beta)>0.
\]

The exact conditional moments from the preceding coordinates are

\[
\begin{aligned}
 E(u_1^2\mid r)&=\frac{1+r}{2}a(h(r))
                 +\frac{1-r}{6}[1-a(h(r))],\\
 E(u_1v_1\mid r)&=\frac{1+r}{2}a(h(r))
                 -\frac{1-r}{6}[1-a(h(r))].
\end{aligned}                                             \tag{3}
\]

Indeed \(Ew_1^2=a(h)\) and \(E(z_1^2\mid w)=(1-w_1^2)/3\).
Equations (1)--(3) imply

\[
 1-\operatorname{Corr}_{p_\beta^{F_L}}(u_1,v_1)
 =\frac{1-a_\beta}{2a_\beta L}+O_\beta(L^{-2}).              \tag{4}
\]

Since maximal correlation is at least this test correlation,

\[
 \boxed{\ \lim_{L\to\infty}q(p_\beta^{F_L})=1
                 \quad\text{for every fixed }\beta>0.\ }   \tag{5}
\]

Thus no source-degree-independent version of JR3 is possible.
By choosing \(L\) separately for each member of any sequence
\(\beta_j\to\infty\), one also obtains source degrees \(L_j\)
with \(q\to1\). No estimate uniform in a joint \(L,\beta\)
scaling follows from the fixed-beta remainder in (4).

## The price of this particular source

Its exact normalized squared-gradient cost is

\[
 \mathcal D_{\beta,L}
 =\frac{E_{p_\beta}(|\nabla_uF_L|^2+|\nabla_vF_L|^2)}
        {E_{p_\beta}|F_L|^2}
 =2L^2E_{\pi_{\beta,L}}\frac{1-r}{1+r}
 =\frac32 L+O_\beta(1).                                  \tag{6}
\]

Here \(|\nabla_u r|^2=|\nabla_v r|^2=1-r^2\).
This source family therefore pays a diverging Sobolev cost.
Equation (6) alone does not establish that a bounded Sobolev budget
would rescue a uniform conditional gap; that is the next obstacle.

## Primary mechanism actually inspected

R. Koekoek's TU Delft teaching proof, *Watson's lemma*, lines defining
the Taylor remainder through the explicit Gamma-integral remainder:
https://tudelft.roelofkoekoek.nl/teaching/specfunc/asymptotics/watson.html
(accessed 2026-12-08). Its endpoint proof mechanism, rather than a
table of asymptotic values, was read. The change of variable,
normalized ratio, exact spherical coordinates, test covariance and
source-energy identity above are the returns to this Wilson problem.
The supplementary Costin course-note PDF was opened; no additional
event or theorem is claimed from its unread later pages.
