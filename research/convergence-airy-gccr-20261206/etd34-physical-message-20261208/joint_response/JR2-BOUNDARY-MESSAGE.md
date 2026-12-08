# JR2 — fast conditional mixing coexists with a stiff integrated message

Status: **PROVED-DRAFT**. Exact local Wilson conditional family;
the normalization below is a diagnostic of its message, not a
replacement for the actual retained exterior law.

## 1. Exact full message

In the eleven-face domino take coherent five-staple vectors
\(A=5n,B=5m\), \(n,m\in S^3\). All eleven terms remain:
\[
Z_\beta(n,m)=\int e^{5\beta n\cdot u+\beta u\cdot v+
                         5\beta v\cdot m}\,du\,dv .
\tag{1}
\]
Such frozen five-staple choices can be realized locally by taking
the shared transverse transporters to be identity and the other
neighboring parallel links to be the specified unit quaternions.
Any additional original faces lie in the frozen exterior; their
action is retained when these parameters are allowed to vary.

Let \(f_h(g)=e^{h\operatorname{Re}g}/F_0(h)\), probability Haar
normalized. Since \(u\cdot v=\operatorname{Re}(uv^{-1})\),
\[
{Z_\beta(n,m)\over F_0(5\beta)^2F_0(\beta)}
 =(f_{5\beta}*f_\beta*f_{5\beta})(nm^{-1})=:z_\beta(nm^{-1}).
\tag{2}
\]
The integral of \(z_\beta(nm^{-1})\) in \(m\) is1. Equation (2)
is an exact computation of this message only. It does not assert
that the retained \(m\) has Haar distribution in the full lattice.

For the full SU2 irrep indexed by \(j=n/2\), write
\(d_n=n+1\), \(c_n(h)=I_{n+1}(h)/I_1(h)\). Character orthogonality
gives the complete expansion
\[
z_\beta(g)=\sum_{n\ge0}d_n b_n(\beta)\chi_{n/2}(g),\qquad
b_n=c_n(5\beta)^2c_n(\beta).
\tag{3}
\]
Indeed the character expansion of each probability density is
\(\sum d_nc_n\chi_{n/2}\), and integrating a shared representation
matrix contributes \(1/d_n\). All modes, including multiplicity
\(d_n^2\), remain. The smooth exponential factors justify the
convolution and termwise derivatives at fixed positive \(\beta\).
Hnybida1508.01416v2 §II, eq(4), was read for the normalization;
we use exact Schur orthogonality, not its informal large-spin
heat approximation.

The auxiliary normalized message operator on Haar has
\[
\|\mathcal Z_\beta\|_{\mathbf1^\perp}=b_1(\beta),\qquad
1-b_1(\beta)={21\over10\beta}+O(\beta^{-2}).
\tag{4}
\]
Monotonicity of \(I_{\nu+1}/I_\nu\) in order yields \(b_n\le b_1\)
for \(n\ge1\). The fixed-order asymptotic (DLMF10.40.1) is
\(c_n(h)=1-n(n+2)/(2h)+O(h^{-2})\); applying it only to \(n=1\)
gives (4). We do not interchange that fixed-order expansion with
an unbounded representation sum.

## 2. Exact boundary stiffness and its asymptotic scale

By simultaneous rotation symmetry the message depends only on
\(t=n\cdot m\). Define its angular stiffness at aligned endpoints:
\[
\varkappa_\beta=-{d^2\over d\theta^2}
 \log Z_\beta(n,\cos\theta\,n+\sin\theta\,e)\bigg|_{\theta=0},
\qquad e\perp n,\ |e|=1.
\]
Since \(\chi_{n/2}(t)=U_n(t)\) and
\(U_n'(1)=d_nn(n+2)/3\), (3) gives the positive exact formula
\[
\varkappa_\beta=
{\sum_{n\ge0}d_n^2n(n+2)b_n\over
 3\sum_{n\ge0}d_n^2b_n}>0.
\tag{5}
\]
An equivalent formula from the full continuous integral is
\[
\varkappa_\beta
=5\beta\,{\mathbb E}v_0-25\beta^2{\mathbb E}v_1^2
=25\beta^2{\mathbb E}(u_1v_1)
\tag{6}
\]
at \(n=m=I\), with expectations under the true joint domino.
The second identity uses simultaneous rotational invariance;
transverse means vanish. Thus the apparent cancellation of two
large terms in the first expression is exact.

The rescaled joint tangent precision is
\[
Q=\begin{pmatrix}6&-1\\-1&6\end{pmatrix}\otimes I_3,\qquad
Q^{-1}={1\over35}\begin{pmatrix}6&1\\1&6\end{pmatrix}\otimes I_3.
\]
The global tail control in JR1, or a direct compact Laplace
estimate of these polynomial moments, proves
\(\beta{\mathbb E}u_1v_1\to1/35\). Hence
\[
\boxed{\varkappa_\beta/\beta\longrightarrow5/7.}
\tag{7}
\]
This is also the Schur complement of the quadratic three-spring
action
\[
{\beta\over2}\{5|x-\xi|^2+|x-y|^2+5|y-\eta|^2\};
\]
eliminating \(x,y\) gives
\(\beta(5/7)|\xi-\eta|^2/2\). The derivation of Schur elimination
as boundary response was inspected in Levitt's original research
note, §§1,7,10. The finite continuous proof is (6), not an
unpaid Gaussian replacement of the full lattice.

## 3. Center flip still costs order beta

The same condition \(|A|=|B|=5\) holds at both \(m=n\) and
\(m=-n\). JR1 gives conditional centered norms tending to1/6
and1/4 respectively. Yet the exact block masses satisfy
\[
\boxed{{Z_\beta(n,-n)\over Z_\beta(n,n)}
 =\left({7\over3}\right)^{3/2}e^{-2\beta}
   (1+O(\beta^{-1})).}
\tag{8}
\]
For aligned endpoints the unique maximum has action11 and tangent
precision determinants \(35^3\). For opposite endpoints it has
action9 and determinant \(15^3\). Both lie in the uniform strong
parameter family of JR1; the same probability-Haar prefactors
cancel in their ratio. A fixed-dimensional compact Laplace
expansion gives (8), including its normalization.

Thus even **uniform full-L2 conditional** mixing does not give
an order-one price for reversing the retained endpoints. A global
center-changing proposal must still pay the sum of the actual
block log-normalizers and the whole exterior action, exactly as
in APO20 BT1. Equation(8) is not an assertion about the actual
probability of an antipodal exterior or the global target bias.

The analogue on \(S^1=U(1)\) has the same springs and boundary
stiffness5beta/7; its normalized first-harmonic message gap is
7/(10beta)+O(beta^-2), and the mass prefactor in(8) has exponent1/2.
The phenomenon therefore does not distinguish non-Abelian
confinement from an Abelian weak-coupling model.
