# Actual seam deformations and paid intersecting sources

ETD33, 2026-12-08. Agent `/root/seam_response`. Five linked local
obstacle/source/return events SR1–SR5. Finite statements below are
**PROVED-DRAFT**; the physical source budget and P1/P2/P3 remain **OPEN**.
No assertion of twenty completed cycles, independent external review,
Lean verification, or interacting Gibbs simulation is made.

## Contract and result

The measure is the original four-dimensional periodic SU(2) Wilson measure,
with probability Haar on every positive link, even periods at least four,
corrected face traces

\[
 W_p=\operatorname{Re}(\tau_p U_p),\quad \tau_p\in\{\pm1\},
 \qquad d\mu_{\ell,h}=Z_h^{-1}a_\ell |h_\ell(U)|^2
 e^{\beta S_\ell(U)}dU,\quad S_\ell=\sum_p W_p. \tag{0.1}
\]

Here \(\ell\) includes all original twist/class labels, with their actual
nonnegative prior weights \(a_\ell\). Source amplitudes may be complex;
smoothness or the explicitly stated finite Sobolev energy is required when
differentiated. All mixed faces and source factors remain in the integral.
Finite-dimensional conditional versions have exactly the same meaning,
with all fixed coordinates held fixed by the vector fields used below.

There are two different regularity mechanisms, with different domains.

* A full transverse seam can be deformed using only its private links. The
  resulting cost is a covariant three-dimensional profile energy, including
  actual curvature. Its exact symmetries are constrained by boundary
  holonomy. A true corrected-flat toron has a nonzero three-dimensional
  **quadratic point capacity**; spreading a root deformation over the whole
  sheet does not automatically make it cheap.
* A long original straight path permits a transported deformation spread
  over its original links. This gives the actual, source-weighted bound

\[
 \boxed{\sqrt{I_{\ell,H}}\le
 \sqrt{18\beta\sum_e w_e^2+\mathcal D_w(h)}+
 \sqrt{\mathcal D_w(h)},\qquad \sum_e w_e=1.} \tag{0.2}
\]

Unlike the source-independent conditional convolution from ETD31/32,
(0.2) allows sources to intersect every path link, with a paid derivative
cost. It cannot be used while fixing exterior coordinates moved by its
vector field. Neither mechanism estimates the remaining class scalar.

Read-only intake: ETD30 `GEOMETRY-CONTINUATION.md`; incoming ETD32
`ETD32-SKELETON-PINNING-BOUNDARY-ENTROPY.md`; separate-branch collective
polar README at `b3278f2bb9a50f2ff3f895fa0fcc5de61676d37a`. The separate
branch was not merged and its check code was not replayed. Source records
and precise reading scope are in `SOURCES.md` and `EVENTS.json`.

## SR1 — the actual collective symmetry is a holonomy centralizer

**Obstacle.** A common left rotation cancels many two-private-link face
terms on a coherent exterior. This does not justify the same cancellation
for a generic frozen connection, nor after ignoring the four-private
junctions of the full three-seam integral.

**Primary return.** Fleischhack, *Gauge Orbit Types for Generalized
Connections*, Propositions 6.2 and 6.5, identifies connection stabilizers by
root evaluation and holonomy centralizers. The finite graph proof needed
here is elementary and is given next; no continuum measure result is used.

Choose direction 2. Temporarily condition on all other original links,
including the 0- and 3-seam links. Write \(X_y\) for the 2-wrap link at
transverse coordinate \(y=(x_0,x_1,x_3)\). For a positive transverse edge
\(f:y\to z\), let \(A_f\) and \(B_f\) be its head-face and tail-face links
at \(x_2=0\) and \(x_2=N_2-1\). Exactly the following part of the original
score depends on this sheet:

\[
 S_2(X;A,B)=\sum_{f:y\to z}\tau_f
 \operatorname{Re}\bigl(X_y A_f X_z^{-1}B_f^{-1}\bigr). \tag{1.1}
\]

Changing orientation to put direction 2 first only inverts the original
plaquette word and leaves its real trace unchanged. Thus (1.1) includes
every original incident face. In particular, a full four-private junction
has two variable \(X\)'s and two conditioned links here; it has not vanished.

For \(X_y\mapsto g_yX_y\), each individual face of (1.1) is invariant for
all sheet configurations if and only if

\[
 g_z=B_f^{-1}g_yB_f. \tag{1.2}
\]

To prove necessity, cyclically move \(g_y\) through the trace. Equality for
all \(X_y A_fX_z^{-1}\in SU(2)\) identifies the quaternion coefficient
\(g_z^{-1}B_f^{-1}g_y=B_f^{-1}\). Sufficiency follows by substitution.
Transport along a spanning tree determines every \(g_y\) from \(g_o\).
Compatibility on non-tree edges is exactly commutation of \(g_o\) with
each based \(B\)-holonomy. Hence

\[
 \{\hbox{facewise collective left symmetries}\}
 \simeq C_{SU(2)}(\operatorname{Hol}(B)). \tag{1.3}
\]

The infinitesimal statement is the same with the Lie algebra centralizer.
Right rotations obey the corresponding head-connection condition. This
theorem concerns facewise invariance for all configurations; it does not
claim that every accidental symmetry of a summed score must be facewise.

For \(B=I\), (1.3) is all SU(2). For the boundary connection with holonomies
\(i\) in direction 0 and \(j\) in direction 3, it is \(\{\pm I\}\).
Indeed \(\operatorname{Ad}_i=\operatorname{diag}(1,-1,-1)\) and
\(\operatorname{Ad}_j=\operatorname{diag}(-1,1,-1)\), whose common fixed
Lie algebra is zero. A 03 twist corrects their commutator \(-I\), making
this a corrected-flat original field. This obstruction survives genuine
adjoint gauge alignment. For U(1), the adjoint action is trivial. The
distinction is group-theoretic and is not a proof of non-Abelian confinement.

## SR2 — private-only covariant profile cost for the integrated kernel

**Obstacle.** SR1 removes a presumed free collective motion. A useful
replacement must differentiate the actual full kernel while preserving its
other root variables and the exterior; an arbitrary path deformation
through retained links would differentiate a different conditional object.

**Primary return.** The Dirichlet variational principle in Doyle–Snell,
*Random Walks and Electric Networks*, §1.3.5, suggests minimizing an energy
over extensions of a prescribed root displacement. The actual connection
and curvature contributions below are derived directly, rather than
replaced by an independent scalar network.

Choose frames \(O_y\in SO(3)\), nonnegative profiles \(w_y\), and
\(w_o=1\). They may depend on all off-sheet variables, but **not on any
\(X_y\)**. Take \(O_o=I\), or the fixed rotation needed to identify the
root wrap link with the based holonomy \(P\). Define divergence-free fields

\[
 Y_j=\sum_y w_y(O_y e_j)^L_{X_y},\qquad j=1,2,3. \tag{2.1}
\]

These induce a unit left derivative in \(P\) and leave \(Q,R_3,z\) fixed
in the full-seam kernel of ETD30. Their dependence on other private seam
variables causes no divergence, since they do not differentiate those
variables. Integrating those variables later is therefore legitimate.

For a face set \(\widetilde U_f=\tau_fX_yA_fX_z^{-1}B_f^{-1}\),
\(D_f=1-\operatorname{Re}\widetilde U_f\), and

\[
 a_j=w_yO_ye_j,\quad b_j=w_z\operatorname{Ad}_{B_f}O_ze_j,
 \quad d_f=3-\operatorname{tr}(O_y^T\operatorname{Ad}_{B_f}O_z).
\]

Quaternion multiplication gives the exact second derivative

\[
 -Y_j^2 W_f=|a_j-b_j|^2W_f+
 2(a_j\mathbin{\times}b_j)\cdot\operatorname{Im}\widetilde U_f. \tag{2.2}
\]

Here \(0\le d_f\le4\),
\(\sum_j|a_j-b_j|^2=3(w_y-w_z)^2+2w_yw_zd_f\),
\(\sum_j|a_j\times b_j|\le w_yw_z\sqrt{6d_f}\), and
\(|\operatorname{Im}\widetilde U_f|\le\sqrt{2D_f}\). Consequently

\[
 -\sum_jY_j^2W_f\le
 3(w_y-w_z)^2+2w_yw_zd_f+
 4w_yw_z\sqrt{3d_fD_f}=:\mathcal Q_f. \tag{2.3}
\]

This is an actual bound for the original face, with no independence
assumption between curvature and the transported boundary frame.

For source one, the score of the integrated \(P\)-density is the
conditional expectation of \(\beta Y_jS\). Jensen and Haar integration by
parts give

\[
 I_P\le\beta^2\mathbb E\sum_j(Y_jS)^2
 =-\beta\mathbb E\sum_jY_j^2S
 \le\beta\mathbb E\sum_f\mathcal Q_f. \tag{2.4}
\]

The expectation is under the actual joint positive kernel, normalized at
the stated conditioning. It may also include all other private links.
Equivalently, average the conditional Fisher bounds over their actual
conditional masses and use convexity; this is not an independent averaging.

Tree-parallel frames make \(d_f=0\) on every tree edge. Non-tree
connection holonomy and the curvature term remain. At a corrected-flat
configuration (2.2) is exactly its covariant Dirichlet Hessian. A profile
supported only at the root gives the existing one-link estimate \(18\beta\);
we do not count that special case as a new result. A genuinely better
bound needs an actual-law estimate on the profile energy.

For a source, apply the proof of SR4 to the same fields. If
\(B_{\rm sheet}=\beta\mathbb E_h\sum_f\mathcal Q_f\) and
\(D_{\rm sheet}=Z_h^{-1}\int e^{\beta S}\sum_j|Y_jh|^2\), then

\[
 \sqrt{I_P}\le\sqrt{B_{\rm sheet}+D_{\rm sheet}}+
 \sqrt{D_{\rm sheet}}. \tag{2.5}
\]

Choosing frames or profiles as functions of the sheet variables would
introduce derivatives/divergences and is not covered. In particular, one
cannot minimize (2.3) pointwise over the same random sheet and retain
(2.4) without paying those terms.

## SR3 — an actual toron realizes the three-dimensional point-capacity wall

**Obstacle.** Even after replacing a symmetry by a smooth profile, it is
tempting to assume that a larger seam forces the minimal root response to
zero. That is a dimension-sensitive statement about a point constraint.

**Primary return.** Doyle–Snell's recurrence/transience comparison in
§§2.2.3–2.2.9 identifies why point resistance differs in dimensions one,
two, and three. We now compute the signed connection problem directly.
It is not being assumed to be an ordinary positive resistor network.

Set every retained non-wrap link to \(I\), all 0-wrap links to \(i\), all
3-wrap links to \(j\), and all 1-links to \(I\). Choose \(h_{03}=1\) and
the other twist bits zero. Let the 2-sheet be
\(X_y=\exp(\phi_y k)\), \(M=N_0N_1N_3\). Direct evaluation of every
original face gives

\[
 S(U)=6V-3M+\sum_{f:y\to z}\cos(\phi_y-s_f\phi_z), \tag{3.1}
\]

where \(s_f=-1\) on transverse wrap edges in directions 0 and 3, and
\(s_f=1\) otherwise. All outside faces are corrected \(I\), including the
03 junctions. Thus (3.1) is an identity in the actual four-dimensional
action, not a surrogate lattice model. It is a restriction to a circle in
each SU(2) variable; its circle measure is **not** asserted to equal the
full Haar conditional measure.

The exact tangent Hessian at \(\phi=0\) is the positive signed Laplacian
\(L_\theta\) with \(\theta=(1/2,0,1/2)\). Its Gaussian tangent integral,
with only the root value \(t\) retained, is exactly

\[
 \int e^{-\beta\phi^TL_\theta\phi/2}\prod_{y\ne o}d\phi_y
 =C\exp\{-\tfrac\beta2\operatorname{cap}_\theta(o)t^2\},
\quad
 \operatorname{cap}_\theta(o)=\frac1{(L_\theta^{-1})_{oo}}
 =\min_{\phi_o=1}\phi^TL_\theta\phi. \tag{3.2}
\]

The equality follows by completing the square or the Schur complement.
For an isotropic \(n^d\) transverse torus with at least one antiperiodic
coordinate,

\[
 G_{oo}(n,\theta)=\frac1{n^d}\sum_{r\in\{0,\ldots,n-1\}^d}
 \frac1{4\sum_{\nu=1}^d\sin^2(\pi(r_\nu+\theta_\nu)/n)}. \tag{3.3}
\]

The twisted Fourier functions have constant modulus, so all Green diagonal
entries agree. The sum has no zero denominator. In dimension one the
elementary shifted cosecant identity yields \(G_{oo}=n/4\). In dimension
two, compare a fixed small neighborhood of zero in the Brillouin zone
with \(|q|^{-2}\): summing annuli between radii \(n^{-1}\) and a fixed
constant gives \(G_{oo}=(2\pi)^{-1}\log n+O(1)\). The rest is bounded.
In dimension three the same singularity is integrable. Its contribution
inside radius \(\delta\) is bounded uniformly by \(C\delta+C/n\), using
dyadic shells; ordinary Riemann convergence applies outside that ball.
Thus

\[
 \begin{array}{c|c|c}
 d&G_{oo}(n,\theta)&\operatorname{cap}_\theta(o)\\\hline
 1&n/4&4/n\\
 2&(2\pi)^{-1}\log n+O(1)&(2\pi+o(1))/\log n\\
 3&g_3+o(1)&g_3^{-1}+o(1)>0
 \end{array} \tag{3.4}
\]

Here
\(g_3=(2\pi)^{-3}\int_{[-\pi,\pi]^3}[6-2\sum_\nu\cos q_\nu]^{-1}dq\).
The other two tangent Lie algebra components have twists in direction 3
only and direction 0 only. All three have a positive limiting capacity.

This identifies a precise failure of a cost-free collective-root argument.
It is distinct from the separate-branch transverse-constant collective
mode whose stiffness was proportional to \(M\beta\). A root point is
allowed to relax nonuniformly here and has order-\(\beta\) tangent cost.
We do **not** claim a lower bound for the full nonlinear integrated
Wilson kernel, a typical-exterior statement, or control uniform in the
simultaneous \(n,\beta\) limit. Integrating the frozen 0/3 sheets can lower
the effective cost; nonlinear fluctuations require their own analysis.

## SR4 — transported Ward fields pay sources that meet the path

**Obstacle.** The fixed-exterior private sheet does not provide a long
one-dimensional cheap motion. Original winding paths do, but ETD32's
selected-link convolution required source independence of its private
links. A general source must be differentiated rather than dropped.

**Primary return.** Pollard, *A note on insufficiency and the preservation
of Fisher information*, Theorem 7 and §5, proves that the reduced score is
the conditional expectation of the complete score, with information lost
by orthogonal projection. We use this mechanism and a direct Wilson Ward
calculation. The result is not an assertion of statistical sufficiency.

Let \(U_0,\ldots,U_{L-1}\) be distinct edges of a straight original path
or a once-winding straight loop. No original face contains two of these
edges. Put \(A_e=U_0\cdots U_{e-1}\), \(H=U_0\cdots U_{L-1}\). For a unit
imaginary quaternion \(n\), define

\[
 X_e^n U_e=(A_e^{-1}nA_e)U_e,\qquad
 Y_n=\sum_e w_e X_e^n,\qquad \sum_e w_e=1. \tag{4.1}
\]

Each \(X_e^n\) induces the same derivative \(\dot H=nH\). Its coefficient
is independent of \(U_e\), so it is divergence-free. For \(f<e\),
\(X_f^n\) changes \(A_e\) by left multiplication by \(e^{tn}\), which
leaves \(A_e^{-1}nA_e\) unchanged. Thus all these fields commute for a
fixed axis \(n\). A face involving edge \(e\) involves no other path
edge, so the cross second derivatives of its score vanish, including
the derivatives of the transported coefficients. For the orthonormal
imaginary axes,

\[
 -\sum_{n=i,j,k}Y_n^2S
 =3\sum_e w_e^2\sum_{p\ni e}W_p
 \le18\sum_e w_e^2. \tag{4.2}
\]

Every link has its original six faces. Twists cause no change because
\(W_p\in[-1,1]\) and a single quaternion-axis second derivative is
\(-W_p\). This remains true in a full interacting Wilson lattice.

Define the actual source derivative energy

\[
 D=\mathcal D_w(h)=\frac1{Z_h}\sum_{\ell,n}a_\ell
 \int e^{\beta S_\ell}|Y_nh_\ell|^2dU,
 \qquad B=18\beta\sum_e w_e^2. \tag{4.3}
\]

For clarity, use a single Hilbert space consisting of the three-axis,
label-indexed amplitudes with inner product \(Z_h^{-1}\sum_\ell a_\ell
\int e^{\beta S_\ell}\cdot\,dU\). Let
\(a_n=\beta(Y_nS)h\), \(b_n=Y_nh\). Integration by parts gives

\[
 G:=-\beta\mathbb E_h\sum_nY_n^2S
 =\|a\|^2+2\operatorname{Re}\langle a,b\rangle\le B,
 \qquad \|a+b\|^2=G+D\le B+D. \tag{4.4}
\]

The complete density derivative is
\(\beta(Y_nS)|h|^2+2\operatorname{Re}(\bar hY_nh)\).
By \(|\operatorname{Re}(\bar h(a_n+2b_n))|\le|h||a_n+2b_n|\), its
Fisher information is at most \(\|a+2b\|^2\). Pushforward to \((\ell,H)\)
contracts that information. Hence

\[
 \boxed{I_{\ell,H}\le(\sqrt{B+D}+\sqrt D)^2\le2B+4D.} \tag{4.5}
\]

The first inequality retains the exact source-free bound \(I\le B\).
Zeros of a smooth source are handled through the amplitude inequality,
or by Sobolev approximation and lower semicontinuity. No division by a
rare category mass occurs. The label probabilities in the marginal are
the original source-weighted partition probabilities.

Uniform weights give \(B=18\beta/L\). With source one this is a weaker
all-spin shape statement than the earlier ETD31/32 exponential conditional
convolution estimate and is not claimed as a new source-free theorem.
The substantive extension is \(D\), which admits source dependence on all
path links. In fact if \(C_h\) is the actual positive source Gram matrix
\((C_h)_{ef}=Z_h^{-1}\sum_{\ell,n}a_\ell\int e^{\beta S}
\operatorname{Re}\overline{X_e^nh}X_f^nh\), then
\(D=w^TC_hw\). A computable upper certificate is

\[
 I_{\ell,H}\le \min_{\mathbf1^Tw=1}
 w^T(36\beta I+4C_h)w
 =\bigl[\mathbf1^T(36\beta I+4C_h)^{-1}\mathbf1\bigr]^{-1}. \tag{4.6}
\]

This last formula assumes \(\beta>0\); it is an upper bound, not an
identity for Fisher information. Negative weights are allowed in SR4.
It can adapt to low-influence edges without imposing an independent law.

A conditioned observation \(Z\) can be retained only when \(Y_n Z=0\)
for every field used. The full fine complement of a seam generally fails
this condition for long-path fields. Thus (4.5) cannot be substituted into
the fixed-\(z\) kernel bound (2.4) by changing the set of differentiated
coordinates without saying so.

## SR5 — a growing skeleton with a paid actual source budget

**Obstacle.** A single long path bound does not pay for a growing number
of observed paths. Nor does density of smooth sources in \(L^2\) supply a
uniform derivative budget for a physically complete source family.

**Primary return.** Dolbeault–Esteban–Kowalczyk–Loss, *Sharp interpolation
inequalities on the sphere: new methods and consequences*, Corollary 2
and the proof in §3.2, give
\(\operatorname{Ent}_{S^d}(u^2)\le(2/d)\int|\nabla u|^2\) for probability
sphere measure. In the unit-quaternion metric this is
\(D(f\|H_{SU(2)})\le I(f)/6\). The tensorized application below concerns
the actual joint Wilson marginal, not independent physical links.

Take edge-disjoint straight coarse paths \(P_j\) of lengths \(L_j\),
with holonomies \(H_j\). Distinct paths may share original plaquettes.
The fields \(Y_{j,n}\) of SR4 act only on path \(j\), drive only \(H_j\),
and have the same diagonal second-derivative identity. Mixed path
derivatives are not needed for the Fisher trace. Therefore (4.5) holds
for the full growing joint observation with

\[
 B=18\beta\sum_jL_j^{-1},\qquad
 D=Z_h^{-1}\sum_{\ell,j,n}a_\ell\int e^{\beta S_\ell}
 |Y_{j,n}h_\ell|^2dU. \tag{5.1}
\]

If \(W\) is the union of the path edges, define the actual fine-link
source energy

\[
 \mathcal E_W(h)=Z_h^{-1}\sum_\ell a_\ell\int e^{\beta S_\ell}
 \sum_{e\in W}|\nabla_eh_\ell|^2dU.
\]

Pointwise Cauchy–Schwarz and rotation invariance of the three-axis norm
give, for uniform weights on each path,

\[
 D\le\sum_j L_j^{-1}\mathcal E_{P_j}(h)
 \le\mathcal E_W(h)/L_{\min}. \tag{5.2}
\]

Let \(p_\ell=Z_{\ell,h}/Z_h\) and \(f_\ell\) be the normalized actual
joint density of the observed \(H_j\)'s in that sector. Tensorization of
the sphere inequality yields

\[
 \sum_\ell p_\ell D(f_\ell\|H^{\otimes J})\le I_{\ell,\mathbf H}/6,
 \qquad
 \|\mathcal L_h(\ell,\mathbf H)-p_\ell\otimes H^{\otimes J}\|_{TV}
 \le\sqrt{I_{\ell,\mathbf H}/12}. \tag{5.3}
\]

For completeness, tensorization follows by the two-factor entropy chain
rule and \(|\nabla\sqrt{\int fdx}|^2\le\int|\nabla\sqrt f|^2dx\), then
induction. Labels are averaged with their true probabilities. The mutual
information between labels and \(\mathbf H\) is at most \(I/6\), since
the left side of (5.3) equals that mutual information plus the entropy of
the pooled \(\mathbf H\) law relative to Haar.

For the binary target let \(b_h=\mathbb E_hs\) and
\(b_h(\mathbf H)=\mathbb E_h[s\mid\mathbf H]\). Pinsker applied to the
label/observation joint law gives

\[
 \mathbb E_h|b_h(\mathbf H)-b_h|\le\sqrt{I/3}. \tag{5.4}
\]

It does not give \(|b_h|\ll1\). The original scalar \(Z_{0,h}/Z_{1,h}\)
is still present even when the entire observed shape is Haar.

On a four-torus of fine side \(N\), take a uniform coarse mesh of side
\(\ell\mid N\), \(1\ll\ell<N\), in every direction. There are
\(J=4(N/\ell)^4\) edge-disjoint paths of length \(\ell\), so

\[
 B=72\beta N^4/\ell^5. \tag{5.5}
\]

Along a stipulated logarithmic coupling path, choose comparable integer
mesh intervals \(\ell\asymp N^\alpha\) with \(4/5<\alpha<1\).
Then \(B\to0\), while their physical width \(\ell/N\to0\). If the
actual source family also satisfies \(\mathcal E_W(h)=o(\ell)\), then
\(D\to0\), and (5.3) pays the whole growing joint bare skeleton. The
divisibility condition can instead be met on dyadic refinements. This
criterion covers sources intersecting all paths, but at a much larger
blocking length than ETD32's logarithmic-squared theorem for sources
independent of selected links. It neither improves that theorem in its
own domain nor supplies renormalized physical source coverage.

There is an exact obstruction to treating the new source cost as
automatic. For \(h=\varphi(H_1,\ldots,H_J)\), every transported derivative
on path \(j\) is the same coarse derivative. Consequently

\[
 D=Z_h^{-1}\sum_\ell a_\ell\int e^{\beta S_\ell}
 \sum_j|\nabla_j\varphi(\mathbf H)|^2dU,
\]
\[
 \mathcal E_W(h)=Z_h^{-1}\sum_\ell a_\ell\int e^{\beta S_\ell}
 \sum_jL_j|\nabla_j\varphi(\mathbf H)|^2dU. \tag{5.6}
\]

Increasing path length alone does not reduce a coarse source's intrinsic
derivative cost. An unbounded high-frequency family can have unbounded
cost. Completion of a physically relevant source space therefore requires
an actual uniform source-energy or tail theorem, including its
normalization; it cannot follow merely from \(L^2\) density.

## Validation and remaining gap

`checks.py` uses exact original four-dimensional face incidence,
continuous quaternion identities, a direct signed-Laplacian calculation,
one-link SU(2) quadrature, and finite skeleton checks. It does not sample
the interacting Wilson Gibbs law. Gaussian tests verify the stated
tangent model only. Float checks are diagnostics, not interval proofs.
The recorded output is `checks.log`, with structured details in
`CHECKS.json`; the analytic proofs above carry the theorem claims.

The executed run completed all seven groups:

| Check | Executed scope | Largest reported discrepancy |
|---|---|---|
| Actual toron action | 36 configurations, 406,656 original face evaluations | \(5.83\times10^{-11}\) for the extensive score |
| Face profile Hessian | 2,000 continuous cases, 6,000 axis derivatives | \(3.56\times10^{-15}\) between algebraic jets; \(1.50\times10^{-7}\) for finite differences |
| Tree/gauge frame identity | 192 edges, 63 tree edges | \(4.45\times10^{-15}\) |
| Point capacity | Three exact rational inverses and six-size Fourier table | \(8.89\times10^{-16}\) for Schur/Fourier/energy comparison |
| Original path Ward | 60 flows, 20 full lattice action tests, 30,720 face-incidence checks | \(7.26\times10^{-7}\) for action second differences |
| Continuous SU(2) source integral | 36 independent one-link quadratures, real/complex sources | \(2.85\times10^{-13}\) for the Ward identity |
| Growing skeleton/source pullback | 64 paths, 256 distinct links, 24,576 faces, 40 pullbacks | \(1.43\times10^{-11}\) for source-energy equality |

For example the exact \(n=4\) capacities are \(1\), \(8/3\), and
\(1344/299\) in dimensions one, two and three with the specified twists.
At \(n=128\), their floating Fourier values are respectively
\(0.03125\), \(1.07376327\), and \(3.97123817\). This checks the
finite formulas and illustrates the dimension distinction; the
asymptotic claim rests on the shell argument above.

The next actual input is either a useful bound on the covariance/profile
cost in (2.5), or an actual source-family bound for (5.2) compatible with
physical source completeness. The collective stabilizer and point
capacity calculations show why neither input is supplied by formal
continuous integration alone. Class-scalar contraction, physical spectral
estimates, spatial extension, full spectrum matching, and the continuum
construction remain open.

Late concurrent head `78d53ec6dc32fb2fff26dba7d650534e2e83fe46` was read
only for the two main files requested by the parent. The scoped
`LATE-INTAKE-COMPATIBILITY.md` credits its paid non-Gauss source complement
and legal physical pinned transfer, while distinguishing the retained
physical Gauss/electric problem and the full-lattice adjoint lower bound
from our seam Fisher upper bound. This adds zero local ETD events.
