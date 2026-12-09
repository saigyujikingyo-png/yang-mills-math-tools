# GI7 — removing the Gram ridge without a hidden singular flux

2026-12-09. **PROVED-DRAFT.** Actual finite-volume continuous SU(2)
Wilson transfer, all magnetic plaquettes and the full Gauss constraint.
This is a local first-order transport statement, not a finite category
exchange or a physical spectral-gap theorem.

## Trigger, inheritance and the new return

The late parallel ETD38 packet, proof `da43e85e6c456b289f5b06a260bd3ed579876578`,
already establishes SN3's actual Perron-row source admission, SN4's mixed
inverse/source derivative, and SN5's smooth ridge field with its true-law
Jacobian. Our independently derived GI2 is therefore **zero-count**.
SN5 only used inverse moments below two. A pointwise removal of its ridge
would not justify differentiation, integration by parts, or the absence of
a measure-valued flux at the singular Gram set.

After this obstacle was recorded, the complete proofs of Lemmas 2 and 3 in
Dupaigne–Ponce, *Singularities of Positive Supersolutions in Elliptic PDEs*,
Section 2, printed p. 6, were read at
<https://perso.uclouvain.be/augusto.ponce/06.pdf>. Their cutoff/removability
mechanism is adapted below; none of their elliptic supersolution theorems
is invoked. GI1's sharp four-holonomy tail supplies the missing second
moment. We prove strong partial Sobolev convergence of the **actual** ridge
fields, exact weak Ward integration by parts, and a closable physical
skew-symmetric first-order operator. The original singularity is not
discarded on the grounds that it has probability zero.

## 1. The actual law and four original links

Write the physical transfer as \(\mathcal A=M P_G K M\), its positive
Perron eigenfunction as \(\Omega\), and
\(\pi(dU)=\Omega(U)^2dU\), with \(\|\Omega\|_2=1\).
The true Doob Markov operator is \(P\). Its complete physical window is
\(\mathcal W_E=\mathbf1_{[0,E]}[-a^{-1}\log P]L^2(\pi)\).
Put \(\Theta=e^{2aE}\) and \(C_\beta=32(1+6\beta)\).

Use exactly GI1's two separated plaquette pairs, their four noncofacial
private links and private-link-avoiding stem. Their four rooted holonomies
\(A_i\) are Haar-preserving isometric coordinates for those original
links when the exterior is fixed. Inversion, if present, merely pulls back
the corresponding left invariant frame. We always differentiate in these
twelve orthonormal, Haar-divergence-free private-coordinate fields. No
exterior variable is moved. This is a partial Sobolev derivative on the
original configuration space; it is not a claim about all exterior
derivatives with the same constants.

Define

\[
 B_i=I-\operatorname{Ad}A_i,\quad B=[B_1\ B_2\ B_3\ B_4],
 \quad G=BB^T,\quad \lambda=\lambda_{\min}G,\quad w=\lambda^{-1},
 \quad b=\operatorname{Im}A_1.
\]

GI1, applied inside SN3's genuine latent Perron-row mixture, gives

\[
 P\mathbf1_{\{\lambda\le t\}}\le\min(1,4(C_\beta t)^3),
 \qquad Pw^p\le K_p:=4^{p/3}C_\beta^p\frac3{3-p},\quad0<p<3.
 \tag{7.1}
\]

Consequently, for every \(F\in\mathcal W_E\),

\[
 \int w^p|F|^2d\pi\le\Theta K_p\|F\|_\pi^2,
 \qquad
 \int_{\lambda\le t}|F|^2d\pi
 \le4\Theta(C_\beta t)^3\|F\|_\pi^2.
 \tag{7.2}
\]

All cross terms between sources are retained. Equation (7.2) is the
inherited SN3 source adapter applied to the new GI1 tail, not a separately
counted return. For the first moment one may use the sharper
\(K_1^{\rm sharp}=2(\log2)C_\beta\); below either valid first-moment
constant suffices. In particular
\(K_2=3\,4^{2/3}C_\beta^2\). The same estimates with \(F=1\)
hold under the actual stationary law.

## 2. Exact unregularized field and stable derivative

On \(\lambda>0\), put

\[
 R=G^{-1},\quad V=B^TR,\quad\Pi=VB,\quad v=Vb.
 \tag{7.3}
\]

Here \(\Pi\) is an orthogonal projection, \(\|V\|=\sqrt w\),
\(|v|^2\le w\), and **\(Bv=b\)**. Define the field arbitrarily,
say zero, on the null singular set. The four blocks of \(v\) are the
left-trivialized velocities of \(A_i\), hence define an actual original-link
field \(\mathscr V\). It is gauge covariant and respects the electric
center transformations, exactly as the inherited SN5 ridge field.

For any private-coordinate tangent derivative, direct differentiation of
\(G=BB^T\) gives the stable identity

\[
 dv=(I-\Pi)(dB)^TRb-V(dB)v+Vdb.
 \tag{7.4}
\]

Thus \(|dv|\le2w\|dB\|+\sqrt w|db|\). In the unit-\(S^3\)
metric, each of the twelve unit directions has \(\|dB\|\le2\),
and only the three directions in \(A_1\) differentiate \(b\), each
with \(|db|\le1\). Therefore, for the array of all coefficient
derivatives in the stated private frame,

\[
 |D_Tv|^2\le384w^2+6w.                    \tag{7.5}
\]

This square-integrable derivative is precisely what the old \(p<2\)
estimate did not pay. It uses the complete joint four-axis Gram matrix.

## 3. Strong ridge removal, with a complete-source rate

Let \(v_\epsilon=B^T(G+\epsilon I)^{-1}b\), \(\epsilon>0\),
the globally smooth SN5 field. Set \(m=\min(1,\epsilon w)\).
Singular-value calculus gives

\[
 |v_\epsilon-v|\le\sqrt w\,m,
 \quad\|V_\epsilon-V\|\le\sqrt w\,m,
 \quad\|R_\epsilon-R\|\le w m,
 \quad\|\Pi_\epsilon-\Pi\|\le m.
\]

Subtract the two versions of (7.4). The first pair of terms costs at most
\(2w m\|dB\|\), the second pair at most the same, and the final term
at most \(\sqrt w m|db|\). Since \(G\preceq16I\), we have
\(w\ge1/16\). Summing the twelve directions yields

\[
 |D_Tv_\epsilon-D_Tv|^2
 \le(1536w^2+6w)m^2\le1632w^2m^2.        \tag{7.6}
\]

For any fixed \(2<p<3\), \(m^2\le(\epsilon w)^{p-2}\),
and also \(m^2\le(\epsilon w)^{p-1}\). Hence

\[
 \boxed{\begin{aligned}
 \int|v_\epsilon-v|^2|F|^2d\pi
 &\le\Theta K_p\epsilon^{p-1}\|F\|^2,\\
 \int|D_Tv_\epsilon-D_Tv|^2|F|^2d\pi
 &\le1632\Theta K_p\epsilon^{p-2}\|F\|^2.
 \end{aligned}}                                                   \tag{7.7}
\]

For example \(p=5/2\) pays the derivative-square error by
\(O(\Theta\beta^{5/2}\sqrt\epsilon)\). Constants may grow with
\(\beta\); no uniform ridge limit on an unspecified joint path is
asserted. At each finite volume and \(\beta\), (7.7) with \(F=1\)
shows strong \(W^{1,2}_T(\pi)\) convergence. Closedness of the private
weak derivatives follows directly by testing against smooth functions
and passing to the limit in the integration-by-parts formula for each
smooth \(v_\epsilon\). Thus (7.5) is its **distributional** derivative
on the whole space, rather than merely the classical derivative off a
null set.

### Explicit singular-shell check

The cutoff mechanism can also be seen without the ridge sequence.
The smallest eigenvalue is locally Lipschitz. At differentiability points,
the variational formula and \(G=BB^T\) imply

\[
 |D_T\lambda|^2\le4\lambda\sum_{j=1}^{12}\|D_jB\|^2
 \le192\lambda.
\]

Take a Lipschitz \(\chi\) which is zero on \(( -\infty,1]\),
one on \([2,\infty)\), with \(|\chi'|\le1\). The additional
derivative of \(\chi(\lambda/\epsilon)v\) is supported on
\(\epsilon<\lambda<2\epsilon\) and has square at most
\(192/\epsilon^2\). By (7.2),

\[
 \int|v\otimes D_T\chi(\lambda/\epsilon)|^2|F|^2d\pi
 \le6144\Theta C_\beta^3\epsilon\|F\|^2\longrightarrow0.
 \tag{7.8}
\]

The other derivative terms converge by (7.5) and the paid second moment.
This quantitatively removes the possible singular-boundary flux. The
cutoff is Lipschitz, which suffices for the weak formula; alternatively it
can be smoothed away from the singular set. No capacity assumption is
imported without verification.

## 4. True weighted divergence and the Ward identity

The inherited exact Perron-score bound is
\(|\nabla_e\log\Omega|\le3\beta\) for each original spatial link.
Consequently the twelve-dimensional private score of \(\pi\) has
norm at most \(12\beta\). Put

\[
 d=\operatorname{div}_\pi\mathscr V
  =\operatorname{div}_{\rm Haar}\mathscr V
    +\mathscr V\log\pi.
\]

The private frames have zero Haar divergence and the field has no
exterior component. Therefore

\[
 |d|^2\le9216w^2+(144+288\beta^2)w.         \tag{7.9}
\]

In particular its complete-source multiplier obeys

\[
 \int|d|^2|F|^2d\pi
 \le\Theta\{9216K_2+(144+288\beta^2)K_1^{\rm sharp}\}\|F\|^2.
 \tag{7.10}
\]

The smooth divergences \(d_\epsilon\) converge in \(L^2(\pi)\),
and more generally their squared source-weighted difference is at most

\[
 \Theta K_p\{39168\epsilon^{p-2}
                   +288\beta^2\epsilon^{p-1}\}\|F\|^2.
 \tag{7.11}
\]

Passing to the limit from the smooth actual fields proves, for every
smooth test function on the original compact configuration space,

\[
 \boxed{\int\mathscr V f\,d\pi=-\int f d\,d\pi.}       \tag{7.12}
\]

There is no extra measure supported on \(\det G=0\). On the dense
smooth gauge-invariant domain in \(L^2(\pi)\),

\[
 \mathscr D f=\mathscr V f+\tfrac12df
\]

is a well-defined skew-symmetric operator and is therefore closable.
For completeness, if \(f_n\to0\) and \(\mathscr Df_n\to h\)
in \(L^2\), then for every smooth physical \(g\),
\(\langle g,h\rangle=-\lim\langle\mathscr Dg,f_n\rangle=0\);
density gives \(h=0\). Gauge covariance ensures that this operator maps
the dense smooth physical domain into the physical \(L^2\) space; its
singular coefficients need not preserve smoothness. The center action
preserves the domain, and the operator intertwines that action there.

## 5. What is and is not paid for an actual physical source

The inherited SN4 threshold proof remains valid for any \(p>1\)
with a row moment. Inserting (7.1), now for \(1<p<3\), gives

\[
 \|\mathscr V F\|_\pi^2
 \le4\beta^2p(p-1)^{1/p-1}
       (\Theta K_p)^{1/p}(\Theta-1)^{1-1/p}\|F\|_\pi^2.
 \tag{7.13}
\]

At fixed \(E\), this is \(O(\beta^3a^{1-1/p})\). At \(p=5/2\)
the physical power is \(a^{3/5}\). This stronger substitution is a
**zero-count corollary**, not the new GI7 event. The exact field now has
zero response defect and its weak divergence and all source multipliers
are legitimate. However (7.10) is of order \(\beta^3\); it does not
vanish with the physical spacing. For instance

\[
 \|\mathscr D F\|^2\le2\|\mathscr V F\|^2
                         +\tfrac12\|dF\|^2
\]

exhibits the unpaid law term. Square-integrable divergence does not supply
an exponentially integrable Jacobian along trajectories. Closability is
not essential skew-adjointness and does not construct a global unitary
flow. No global regular Lagrangian flow, order-one transport, center-odd
sign reversal, or accumulated many-band law bound is inferred.

The new obstacle is now sharply located: use this legitimate exact local
response in a finite signed transport while paying its cumulative
stationary-law change and its relation to the actual target category.
All physical sectors, spatial extension, the growing-volume limit and the
continuum spectral comparison remain open.
