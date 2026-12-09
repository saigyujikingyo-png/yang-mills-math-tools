# SK7 — actual Perron localization and quantitative electric upper bounds

2026-12-09. Status: **PROVED-DRAFT**, with separately recorded same-model cold
reviews. This return follows the new trigger in TRIGGERS.md after late ETD38
deduplication. It advances SK6's electric splitting bound from o(beta^(−1/3))
to an explicit exponentially small **upper bound** on the original operator.
It does not establish a matching lower bound, an optimal exponent, a tunneling
asymptotic, or a result on a growing spatial lattice.
The separate analytic reads are recorded in [REVIEW-SK7-OP.md](REVIEW-SK7-OP.md)
and [ROOT-REVIEW-SK7.md](ROOT-REVIEW-SK7.md).

The primary mechanism reading is Klein–Léonard–Rosenberger, *Agmon-type
estimates for a class of jump processes*, arXiv:1309.3918, Lemma 2.1 with its
complete cosh/reversibility proof and Lemma 2.3 with its complete weighted-norm
proof. Their full Euclidean/Finsler theorem is not applied to this compact
non-Abelian problem. The needed Wilson inequalities are proved directly below.

## 1. Exact physical object and conclusion

The geometry and normalization are exactly SK3–SK6: three original SU(2)
links on a one-site spatial three-torus, all three commutator faces, and the
complete simultaneous-conjugation physical space. Put

\[
V(U)=2\sum_{i<j}|u_i\times u_j|^2,\qquad
M_\beta=e^{-\beta V/2},\qquad
A_\beta=(M_\beta K_\beta M_\beta)|_{\mathcal H_{\rm phys}},
\]

where every kinetic increment has probability density
\(p_\beta(W)=e^{\beta\operatorname{Re}W}/F_0(\beta)\), and Haar measure is
probability measure. The true unit Perron vector is \(\Omega_\beta>0\), its
root is \(\lambda_0\), and \(d\pi_\beta=\Omega_\beta^2dU\).

Let \(\lambda_{\chi,0}\) denote the leading actual eigenvalue in a nontrivial
character \(\chi\) of \((\mathbb Z_2)^3\). There are explicit constants
\(c>0\) and \(\beta_0<\infty\), given in Section 6, such that **all seven**
characters obey

\[
\boxed{
0<1-\frac{\lambda_{\chi,0}(\beta)}{\lambda_0(\beta)}
\le \frac{54\pi^2}{\beta}e^{-c\sqrt\beta}
       +2^{15/2}e^{-\beta/256},\qquad \beta\ge\beta_0.
}
\tag{SK7.1}
\]

Strict positivity of the left side follows from Perron uniqueness at each
finite beta. The right side is a rigorous nonoptimal upper bound, not an
identification of its true leading order. The neutral excited gap remains the
different quantity proved in SK6.

## 2. A global actual-transfer barrier

Write

\[
R(U)=\sum_{i=1}^3|u_i|,\quad 0\le R\le3,\qquad
D(f)=\langle f,(I-A_\beta)f\rangle.
\]

Apply the homogeneous SK5 smoothing inequality with
\(\psi=K_\beta^{1/2}M_\beta f\), whose output is \(g=A_\beta f\). It gives

\[
\langle Af,\mathscr H_\beta Af\rangle
\le9\langle f,A(I-A)f\rangle\le9D(f).
\]

The exact compact comparison from SK5 is
\(\mathscr H_\beta\ge\sqrt2 R-3/\beta\). Thus

\[
\int R|Af|^2\le\frac{9D(f)+3\beta^{-1}\|f\|^2}{\sqrt2}.
\]

Since \(0\le A\le I\), \(\|f-Af\|^2\le D(f)\). Applying the triangle
inequality to \(R^{1/2}f\), then squaring with factor 2, yields

\[
\int R|f|^2
\le 2\int R|Af|^2+6\|f-Af\|^2
\le(9\sqrt2+6)D(f)+\frac{3\sqrt2}{\beta}\|f\|^2.
\]

Therefore, as a form on the complete physical space,

\[
\boxed{I-A_\beta\ \ge\ \frac{R}{C_0}-\frac{b_0}{\beta}I,
\qquad C_0=9\sqrt2+6,\quad b_0=\frac{3\sqrt2}{C_0}.}
\tag{SK7.2}
\]

This is an actual transfer barrier outside the centers. It does not replace
the nonlocal kinetic operator by a Laplacian. Its origin is the already paid
non-Abelian transverse uncertainty and Wilson smoothing estimate.

## 3. Original Wilson increment exponential moments

Let \(\theta_i=d(W_i,I)\in[0,\pi]\) be the three original independent
kinetic increment angles and put \(Z^2=\beta\sum_i\theta_i^2\). The
independence here is the exact tensor structure of K, not an independence
assumption about the interacting Perron law.

As proved in SK3, under one normalized p_beta the variable
\(t=1-\operatorname{Re}W\) is a Gamma(3/2, rate beta) density tilted by the
decreasing factor \(\sqrt{2-t}\,\mathbf1_{[0,2]}\). Consequently it is
stochastically dominated by that Gamma law. The exact elementary inequality
\(\theta^2\le\pi^2t/2\), applied to the three independent increments,
implies domination of Z² by \((\pi^2/2)G\), where G has Gamma shape 9/2 and
rate 1. In particular

\[
\mathbb E e^{sZ^2}\le(1-s\pi^2/2)^{-9/2},
\qquad0\le s<2/\pi^2.
\tag{SK7.3}
\]

The same domination applies to the increasing function \(z e^{sz}\); no
derivative of an inequality is being taken. For \(0\le\alpha\le1/\pi\),
use \(\cosh t-1\le(t^2/2)e^{|t|}\) and
\(\alpha Z\le Z^2/(2\pi^2)+\alpha^2\pi^2/2\). This gives

\[
\boxed{\mathbb E[\cosh(\alpha Z)-1]\le C_m\alpha^2,
\quad C_m=\frac{9\pi^2}{8}e^{1/2}(4/3)^{11/2}.}
\tag{SK7.4}
\]

Also, (SK7.3) at \(s=1/\pi^2\) gives

\[
\Pr\{\sqrt{\textstyle\sum_i\theta_i^2}\ge r\}
\le2^{9/2}e^{-\beta r^2/\pi^2},\qquad
\mathbb E\sum_i\theta_i^2\le\frac{9\pi^2}{4\beta}.
\tag{SK7.5}
\]

All of these are estimates of actual normalized kinetic increments, uniform
for beta≥1. The magnetic factors will be retained in the next identity.

## 4. Exact Perron weighted identity and a paid Agmon weight

There is a useful legal raw-kernel representation for invariant functions.
The operator \(A^{\rm raw}=MKM\) on full \(L^2(SU(2)^3)\) commutes with
Gauss and all center actions, and has a strictly positive kernel. Its unique
positive Perron vector is therefore invariant and is precisely the physical
\(\Omega\); its root equals the physical root. On every invariant vector
used below the actual Gauss-projected quadratic form equals this raw form.
Thus we may use

\[
a(U,V)=M(U)k_\beta(U,V)M(V),\qquad 0<a(U,V)\le k_\beta(U,V),
\]

inside the exact quadratic identity. This is not the false pointwise claim
that the separately Gauss-averaged kernel is bounded by k, and it is not a
replacement of the physical stationary law by product Haar.

For any real bounded w, the Perron equation and symmetry give

\[
D(w\Omega)=(1-\lambda_0)\|w\Omega\|^2
 +\frac12\iint a(U,V)\Omega(U)\Omega(V)(w(U)-w(V))^2\,dU\,dV.
\tag{SK7.6}
\]

For \(w=e^\rho\), put \(g=w\Omega\). The second term is
\(\iint a(U,V)g(U)g(V)(\cosh(\rho(U)-\rho(V))-1)\).
Using \(g(U)g(V)\le(g(U)^2+g(V)^2)/2\), symmetry, and a≤k bounds it by

\[
\int |g(U)|^2\int k_\beta(U,V)
 [\cosh(\rho(U)-\rho(V))-1]dV\,dU.
\]

Equip the product group with its product geodesic metric d. If rho has
Lipschitz constant \(\alpha\sqrt\beta\), (SK7.4) proves

\[
D(g)\le(1-\lambda_0+C_m\alpha^2)\|g\|^2.
\tag{SK7.7}
\]

Now fix \(\delta=1/4\), \(\mathcal C_\delta=\{R\le\delta\}\), and

\[
v=\delta/C_0,\qquad
\alpha=\min\{1/\pi,\sqrt{v/(4C_m)}\}>0,\qquad
\rho(U)=\alpha\sqrt\beta\,d(U,\mathcal C_\delta).
\tag{SK7.8}
\]

The distance is a bounded 1-Lipschitz function on this compact configuration
space. It is invariant under Gauss and every center flip, so g is physical.
The weight is finite for each beta. No unbounded-weight domain approximation
is required because I−A is a bounded operator.

Let \(g_{\rm in}\) and \(g_{\rm out}\) be its restrictions to
\(\mathcal C_\delta\) and its complement. Combining (SK7.2) and (SK7.7),

\[
v\|g_{\rm out}\|^2
\le[1-\lambda_0+C_m\alpha^2+b_0/\beta]\|g\|^2.
\]

SK3 supplies \(1-\lambda_0\le C_*\beta^{-1/3}\), with its explicit
constant \(C_*\). For beta such that
\(C_*\beta^{-1/3}\le v/8\) and \(b_0/\beta\le v/8\), the bracket is
at most v/2. Hence \(\|g_{\rm out}\|^2\le\|g_{\rm in}\|^2\le1\),
because rho=0 on the inner set. We have proved the actual Perron estimate

\[
\boxed{\int e^{2\alpha\sqrt\beta\,d(U,\mathcal C_\delta)}d\pi_\beta(U)
\le2,\qquad
\pi_\beta\{d(U,\mathcal C_\delta)\ge r\}
\le2e^{-2\alpha r\sqrt\beta}.}
\tag{SK7.9}
\]

This pays the complete interacting vacuum weight. The rate is deliberately
nonoptimal and comes from a global barrier, not a claimed solution of an
optimal eikonal equation.

## 5. A legal trial in every nontrivial center character

Let \(r_0=\pi/16\), \(\mathcal N=\{d(U,\mathcal C_\delta)<r_0\}\), and
\(c=2\alpha r_0=\alpha\pi/8\). Define the odd clipped function

\[
\zeta(t)=\max\{-1,\min\{1,\sqrt2\,t\}\},\qquad
F_S(U)=\prod_{i\in S}\zeta(\operatorname{Re}U_i),
\quad\varnothing\ne S\subset\{1,2,3\}.
\tag{SK7.10}
\]

These are bounded Lipschitz physical functions in exactly the seven characters
specified by S. Their Lipschitz constants for d are at most \(\sqrt6\).
Indeed each scalar factor has Lipschitz constant at most sqrt2, all factors
have absolute value at most one, and the product gradient bound is
\(\sqrt{2|S|}\); a.e. differentiability and geodesic integration give the
global Lipschitz estimate.

Every point of \(\mathcal C_\delta\) is within product geodesic distance
\(\pi\delta/2=\pi/8\) of one center triple. This follows from
\(\theta_i\le(\pi/2)\sin\theta_i\) for the nearest-center angles in
\([0,\pi/2]\). A point U in N is therefore within 3pi/16 of that center.
If d(U,V)<r0, then V is within pi/4 of the same center. On both points every
factor in (SK7.10) equals its center sign. Therefore

\[
F_S(U)^2=1\quad(U\in\mathcal N),\qquad
F_S(U)=F_S(V)\quad(U\in\mathcal N,\ d(U,V)<r_0).
\tag{SK7.11}
\]

The actual unit vacuum is center invariant, so \(F_S\Omega\) is a legal
nontrivial electric trial and is exactly orthogonal to the vacuum. Its norm
obeys

\[
\|F_S\Omega\|^2\ge1-2e^{-c\sqrt\beta}.
\tag{SK7.12}
\]

Set the nonnegative trial Dirichlet loss

\[
\mathcal E_S=\frac12\iint a(U,V)\Omega(U)\Omega(V)
                  (F_S(U)-F_S(V))^2dU\,dV.
\]

Using a≤k and \(\Omega(U)\Omega(V)\le(\Omega(U)^2+\Omega(V)^2)/2\),

\[
\mathcal E_S\le\frac12\int d\pi_\beta(U)
\int k_\beta(U,V)(F_S(U)-F_S(V))^2dV.
\]

For U outside N, the Lipschitz bound and (SK7.5) bound the inner integral by
\(27\pi^2/(2\beta)\). For U inside N, (SK7.11) and \(|F_S|\le1\) bound it
by \(4\Pr_K(d(U,V)\ge r_0)\le2^{13/2}e^{-\beta/256}\). Consequently

\[
\mathcal E_S\le
\frac{27\pi^2}{4\beta}\pi_\beta(\mathcal N^c)
       +2^{11/2}e^{-\beta/256}
\le\frac{27\pi^2}{2\beta}e^{-c\sqrt\beta}
       +2^{11/2}e^{-\beta/256}.
\tag{SK7.13}
\]

By (SK7.6), the actual normalized Rayleigh quotient in character S is

\[
\frac{\langle F_S\Omega,A F_S\Omega\rangle}
     {\lambda_0\|F_S\Omega\|^2}
=1-\frac{\mathcal E_S}{\lambda_0\|F_S\Omega\|^2}.
\]

When \(\lambda_0\ge1/2\) and \(2e^{-c\sqrt\beta}\le1/2\), min–max and
(SK7.13) give precisely (SK7.1). The same constants cover every nonempty S.
There is no rare-class denominator and no independent sampling of the vacuum.

## 6. Explicit constants, scope, and remaining rate question

Use the exact constant from SK3,

\[
C_*=\frac{\pi^2}{8}\,96(96/95)^6+6.
\]

With C0, b0, Cm, v, alpha and c defined above, the following threshold is
sufficient:

\[
\boxed{\beta_0=
\max\left\{64,\ (8C_*/v)^3,\ 8b_0/v,
                    (\log4/c)^2\right\}.}
\tag{SK7.14}
\]

It is finite and intentionally crude. Since \(v<1\), the bound
\(1-\lambda_0\le v/8\) already implies \(\lambda_0\ge1/2\).
Thus every denominator in the proof is paid by this explicit threshold.
Separate arithmetic review gives approximately c=0.0024036643 and
beta0=4.96335×10^14. These decimals only describe how conservative the exact
displayed constants are; they are not interval certificates or a useful
moderate-coupling numerical estimate.

The conclusion is an actual exponential **upper estimate** for all seven
relative electric splittings. It does not prove their matching exponential
order, an optimal action or a prefactor. Combining it with SK6 confirms a
quantitative separation from the neutral gap of order beta^(−1/3) on this
specific fixed graph. The Abelian one-site commutator model has V=0, no
barrier (SK7.2), a uniform vacuum and polynomial electric gap of order beta^(−1);
it therefore does not satisfy this localization argument.

No inference about a four-dimensional mass gap follows: the geometry has
spatial period one, its center triple is a global zero-mode system, and no
spatial-gluing or refinement-uniform estimate has been supplied. The result,
its barrier, weighted localization, seven trial functions and corollaries
together constitute one event. The elementary inherited Gamma domination and
SK5 smoothing are reused and receive no additional event credit.
