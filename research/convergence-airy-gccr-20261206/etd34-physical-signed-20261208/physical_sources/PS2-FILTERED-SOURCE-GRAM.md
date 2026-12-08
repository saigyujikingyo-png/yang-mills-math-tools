# PS2 — actual time-filtered sources and the relative Gram price

Status: **PROVED-DRAFT**. The Wilson application uses the same physical
transfer and source subspace as PS1. The finite Markov example is an explicitly
labeled control, not an interacting-Wilson replacement.

## 1. Source filtering changes the normalizer

For a finite source synthesis map F:c -> sum c_i f_i into the actual centered
L2(pi) physical space define, at physical filtering time tau>=a,

\[
 G_0=F^*F,\quad G_\tau=F^*e^{-2\tau H}F,\quad
 C_{\tau,t}=F^*e^{-(2\tau+t)H}F,\qquad t\ge0.             \tag{PS2.1}
\]

Null directions are removed. The actual normalized physical propagation on
the time-filtered source span is the Hermitian matrix pencil

\[
 B_{\tau,t}=G_\tau^{-1/2}C_{\tau,t}G_\tau^{-1/2},
 \qquad 0\preceq B_{\tau,t}\preceq I.                     \tag{PS2.2}
\]

This is the usual transfer/GEVP construction, with the **actual vacuum** and
all interference retained. G_tau must not be replaced by the Haar norm, G_0,
or a separately normalized sector mass.

If range(F) is in PS1's graph subspace, contraction after the first step gives

\[
 0\prec G_\tau\preceq\delta_\Gamma^2G_0.                 \tag{PS2.3}
\]

Thus a bare unit source produces a filtered vector of norm at most delta.
Any rescaling giving unit filtered norm has magnitude at least delta^-1.
For a macroscopic bare graph this price is exponentially large in 1/(a beta).
This is a lower bound on a normalization price, not an upper estimate of it.
There can be additional much smaller singular directions.

## 2. Which errors survive the tiny physical normalization

Suppose Hermitian approximations Gtilde,Ctilde obey, on the same coefficient
space and for the same original physical sources,

\[
 -\epsilon_G G_\tau\preceq\widetilde G-G_\tau
                \preceq\epsilon_G G_\tau,\qquad 0\le\epsilon_G<1,
\]
\[
 -\epsilon_C G_\tau\preceq\widetilde C-C_{\tau,t}
                \preceq\epsilon_C G_\tau.                 \tag{PS2.4}
\]

Then Gtilde is positive and every ordered generalized eigenvalue changes by
at most

\[
 \boxed{\frac{\epsilon_C+\epsilon_G}{1-\epsilon_G}.}       \tag{PS2.5}
\]

Proof: for every nonzero c put q=(c*C c)/(c*G c) in [0,1]. The perturbed
quotient is (q+u)/(1+v), |u|<=epsilon_C, |v|<=epsilon_G, so its difference
from q is at most (epsilon_C+epsilon_G)/(1-epsilon_G). Apply the finite
Hermitian min--max characterization. This needs no minimum Gram eigenvalue
and no rare class denominator, because (PS2.4) already uses the right Gram.

By contrast suppose only additive bounds are certified in the unfiltered
metric: |Gtilde-G_tau|<=eta_G G_0 and |Ctilde-C|<=eta_C G_0. The valid
conversion is

\[
 \epsilon_G=\eta_G/\alpha_\tau,\qquad
 \epsilon_C=\eta_C/\alpha_\tau,\qquad
 \alpha_\tau=\lambda_{\min}(G_0^{-1/2}G_\tau G_0^{-1/2}).  \tag{PS2.6}
\]

PS1 implies alpha_tau<=delta_Gamma^2, not a lower bound. Consequently a
generic additive certificate does not pay the physical source normalization
at a polynomial error scale when delta is exponentially small. This does not
show that every approximation actually makes a large error: it identifies
the necessary missing lower-Gram/relative-form input of that proof route.

If an exact half-block message method keeps G_tau itself, it does not incur
this artificial substitution error. A pointwise envelope for a positive
kernel alone is not automatically a Loewner-relative bound for oscillating
source quadratic forms. Any use of (PS2.4) must prove that stronger form bound
or compute the actual finite Gram and its error directly.

## 3. A strictly positive reversible control where filtering recovers a slow mode

Let x,y in {-1,1}, q_eta(y|x)=(1+eta xy)/2, 0<eta<1. Put

\[
 \pi(x,y)=q_\eta(y|x)/2,\qquad
 K_r(x,x')=(1+rxx')/2,\qquad 0<r<1,
\]
\[
 P((x,y),(x',y'))=K_r(x,x')q_\eta(y'|x').                 \tag{PS2.7}
\]

This is a strictly positive finite transition matrix, reversible in pi and
positive semidefinite. It first forgets y conditionally on x, evolves x by
K_r, and redraws y'. Its centered graph source space of all functions of y
is exactly span{y}; ||y||=1. Directly,

\[
 Py=r\eta x,\quad \|P\Pi_y^0\|=r\eta,\quad
 G_1=\|Py\|^2=r^2\eta^2,\quad
 C_{1,t}=r^{t+2}\eta^2.                                  \tag{PS2.8}
\]

After filtering and true normalization, y becomes x, with propagation
eigenvalue r^t, even as the complete unfiltered observation correlation
r eta tends to zero. Taking r to one leaves arbitrarily slow dynamics.
An additive error of order eta^2 can erase the whole filtered Gram or change
its normalized ratio by order one. All of these statements use exact rational
matrices when eta,r are rational.

If strict positive *operator* eigenvalues are also desired, replace P by
P_zeta=zeta I+(1-zeta)P with 0<zeta<<eta. Its entries remain strictly positive,
all eigenvalues are positive, and the same limiting separation holds. We do
not assign it Wilson geometry; its job is to prevent the invalid inference
from PS1's source escape to absence of a physical slow spectrum.

## Primary-source return

B. Blossier, M. Della Morte, G. von Hippel, T. Mendes and R. Sommer,
*On the generalized eigenvalue method for energies and matrix elements in
lattice field theory*, arXiv:0902.1265v2, inspected Introduction eqs.(1.1)--(1.2)
and Sec.2 eqs.(2.1)--(2.17): https://arxiv.org/pdf/0902.1265v2 .
The transplanted mechanism is the Euclidean-filtered state and its genuine
correlation Gram. Their asymptotic GEVP spectral extraction assumes its own
overlap conditions; none is imported as a Wilson gap theorem. The uniform
relative-error theorem and the complete-observation reversible example above
are derived here. PS1 alone supplies only the upper Gram scale, so the
physical completion input remains explicit.
