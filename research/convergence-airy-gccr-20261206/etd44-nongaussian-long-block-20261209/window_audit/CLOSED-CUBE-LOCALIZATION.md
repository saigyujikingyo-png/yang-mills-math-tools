# WA1 — Closed unit cubes localize the actual Wilson price on every even torus

Status: **PROVED-DRAFT**, one linked geometric return. Inherits the audited closing-tree/global ratio input in `AUDIT.md`. It improves the domain and locality bookkeeping of ETD38 SD5. It supplies no new non-Abelian infrared contraction.

## 1. Trigger and return

The audit exposed two avoidable restrictions in SD5: only powers-of-two spatial periods, and strictly interior block faces, requiring eight shifted meshes. Re-reading Biskup's original chessboard proof, §5.3, showed that its one-dimensional maximizer argument requires only an even number of blocks and permits closed blocks sharing boundary variables. The remaining task is to verify that the actual Wilson link algebra and the **disseminated insertion** obey this version. Mere quotation of the spin-system theorem would not do this.

We use closed unit spatial cubes and include their six original plaquette faces. The exact overlap multiplicity is two, so the allowed tilt is beta/4. This payment retains every spatial face and every temporal interaction.

## 2. Original geometry and exact incidence

Let the spatial torus have periods `L1,L2,L3`, all even and at least four. Put `V_s=L1 L2 L3`. The temporal period N is initially finite, at least four; it need not be a power of two or even. All original Wilson couplings equal beta, with beta at least one. No twist or pin is present.

For each spatial vertex x let

\[
 C_x=x+[0,1]^3,
 \qquad D_x^\square=\sum_{p\text{ a face of }C_x}(1-W_p).
\]

There are six distinct original spatial plaquettes in this sum. Every spatial plaquette is a face of exactly two cubes, one on each side in its missing coordinate. Hence, pointwise on every configuration,

\[
 \sum_xD_x^\square=2D_{\rm sp}. \tag{1}
\]

For a subset I of q distinct cube anchors write `D_I=sum_(x in I) D_x^square`. It is a multiplication operator on the actual physical space. A face can appear zero, one or two times. We neither identify the neighboring cubes as independent nor delete their common boundary faces.

The lower bound four on the periods avoids identified faces and links in a single unit cube and fits the original closing-tree contract. Rectangular tori are allowed. The checker verifies both the face multiplicity and reflection covariance, including periods six and ten.

## 3. The reflections are site reflections, not bond reflections

For a spatial direction j and an integer c, the reflection is

\[
 x_j\longmapsto 2c-x_j\pmod {L_j}.
\]

Its fixed planes are the spatial **site** planes `x_j=c` and `x_j=c+L_j/2`. Because `L_j` is even, both planes contain sites. No bond-reflection or nontrivial Wilson character-positivity theorem is needed here.

A unit link or plaquette has normal extent at most one; thus no original plaquette meets both open halves. Boundary links lie in the planes. Normal links adjacent to the plane belong to one closed half, not to the boundary algebra. Reflecting a normal link reverses its orientation and inverts its group coordinate. Haar measure and `Re Tr` are preserved.

Condition on every boundary link, including all temporal links lying in the two spatial planes. The remaining original action is a sum of a positive-half action, its reflected copy, and an action on the common boundary. Consequently its full interacting source-free measure is reflection positive in the half-link algebra. Functions may depend on common boundary links: the conditional identity is still an integral of `I_F(b) overline(I_G(b))` against a positive boundary weight. This reflection argument uses the **ungauge-fixed** original Wilson variables. The auxiliary tree gauge used to estimate partition functions is not presumed to preserve the reflection algebra and is not used here.

A reflected unit cube has anchor `x_j'=2c-x_j-1` in the normal direction and unchanged other coordinates. Its six-face deficit is exactly the reflected six-face deficit. A face contained in the reflection plane is unchanged as an unoriented Wilson face and remains included in both adjacent cubes. A face normal to the plane is sent to the corresponding normal face of the neighboring reflected cube. Thus the reflected-block pattern consists of **all translated closed unit cubes with precisely the same observable**, not a staggered subset or a different orientation-dependent source.

These checks also apply to the column observable containing every temporal slice: the reflection acts spatially, leaves the temporal circle intact, and retains all temporal plaquettes. This is why the chessboard localization is valid at each fixed N.

## 4. Why even periods suffice

The one-dimensional chessboard proof applies to a circular sequence of `2n` block functions. After normalizing each function by its fully disseminated expectation, maximize the multilinear expectation over the finite set of choices of functions in each slot. Choose a maximizer having a longest constant consecutive block. Reflection Cauchy–Schwarz through the ends of an appropriate half-circle produces another maximizer with a strictly longer constant block unless the whole circle is constant. Hence the normalized expectation is at most one.

This argument never requires n to be a power of two. Applying it in each coordinate gives the rectangular multidimensional inequality. Closed blocks may share boundary variables because the reflection-positive sesquilinear form above includes those variables. The same proof works for the Wilson block algebras; the original link variables have not been replaced by independent site spins.

For our positive block function

\[
 f_{N,x}=\exp\left[\frac\beta4\sum_{t=0}^{N-1}D_x^\square(U_t)\right],
\]

all reflection-disseminated copies are its ordinary translated copies. For any distinct cube set I,

\[
 \mathbb E_{\mu_{N,\beta}}\prod_{x\in I}f_{N,x}
 \le\left(\mathbb E_{\mu_{N,\beta}}\prod_x f_{N,x}\right)^{q/V_s}.
 \tag{2}
\]

The insertion is source free at this stage. There is no claim that a low-window source density is reflection positive.

## 5. Full dissemination pays the overlap exactly

By (1), the right-hand disseminated insertion is exactly

\[
 \prod_x f_{N,x}
 =\exp\left[\frac\beta2\sum_t D_{\rm sp}(U_t)\right].
\]

Therefore

\[
 \mathbb E\prod_x f_{N,x}
 =\frac{Z_N(\beta/2,\beta)}{Z_N(\beta,\beta)}. \tag{3}
\]

The temporal coupling remains beta. For the selected set I the coupling on an original spatial face of multiplicity `m_p(I)` becomes `beta-(beta/4)m_p(I)`, which stays in `[beta/2,beta]`. Thus both sides are genuine positive original-link Wilson partition functions; all magnetic and temporal interactions survive.

In deficit normalization the selected transfer operator is

\[
 A_I=e^{\beta D_I/8}A e^{\beta D_I/8}.
\]

The trace identities use exactly the same kinetic scalar `f(beta)^(-3NV_s)` on every term. It cancels in (2)–(3). Take Nth roots at fixed beta, spatial graph and I, and use the source-free global ratio already established in `AUDIT.md`:

\[
 \boxed{\frac{\|A_I\|}{\|A\|}\le e^{K_0q}.} \tag{4}
\]

There is one constant per selected unit cube, not per spatial site and not per source vector. The ratio bound is uniform in every even allowed spatial period.

## 6. Full-window and source-Gram conclusions

Apply SD3's proved form admission only now, with `s=beta/4`. For every unit vector `psi` in the complete original physical window `E_theta`,

\[
 \boxed{\langle\psi,e^{\beta D_I/4}\psi\rangle
 \le\theta^{-1}e^{K_0q}.} \tag{5}
\]

Equivalently,

\[
 E_\theta e^{\beta D_I/4}E_\theta
 \le\theta^{-1}e^{K_0q}E_\theta. \tag{6}
\]

Thus it holds for arbitrary coherent source superpositions and any density matrix supported in the window. For any family `psi_i` in that window its exact matrix form is

\[
 [\langle\psi_i,e^{\beta D_I/4}\psi_j\rangle]_{ij}
 \preceq\theta^{-1}e^{K_0q}
 [\langle\psi_i,\psi_j\rangle]_{ij}. \tag{7}
\]

Jensen gives

\[
 \|E_\theta D_I E_\theta\|
 \le\frac4\beta[K_0q+\log(1/\theta)]. \tag{8}
\]

For any original spatial face p, choose either adjacent unit cube. Since `0<=1-W_p<=D_x^square`,

\[
 \boxed{\|E_\theta(1-W_p)E_\theta\|
 \le\frac4\beta[K_0+\log(1/\theta)].} \tag{9}
\]

No shifted mesh or face-covering union is needed. The beta/4 tilt, compared with SD5's beta/2 interior tilt, is precisely the price of counting shared faces twice.

For a set I of q selected cubes, joint large-deficit events satisfy

\[
 \mathbb P_{|\psi|^2}
 (D_x^\square\ge u/\beta\text{ for all }x\in I)
 \le \min\{1,\theta^{-1}e^{-q(u/4-K_0)}\}. \tag{10}
\]

This remains an actual correlated-source bound. It does not imply independence or conditional exterior-uniform estimates.

## 7. Direct finite-mean-energy corollary — zero extra ETD credit

The same local price also admits states without a hard spectral cutoff, in the **A representation**. Define the dimensionless physical Hamiltonian

\[
 H_A=-\log(A/\lambda).
\]

From `A=e^{-sD_I/2}A_I e^{-sD_I/2} <= ||A_I||e^{-sD_I}`, operator monotonicity of log yields the quadratic-form inequality

\[
 \boxed{\frac\beta4D_I\le H_A+K_0q I.} \tag{11}
\]

For completeness, regularize both positive operators by epsilon times the identity. The right-hand logarithm converges in norm because `D_I` is bounded on a fixed graph. The left-hand logarithm converges in the quadratic-form sense; for finite `H_A` expectation the limit is legitimate. No spectral gap or inverse of A is required.

Consequently every normalized physical state of finite mean energy obeys

\[
 \langle D_I\rangle\le\frac4\beta
 (\langle H_A\rangle+K_0q).
\]

This is the local version of the older TC1 operator-log mechanism, with the newly paid local price. It is a direct corollary and receives zero separate event credit. If `H_A=a H_phys`, a fixed mean physical energy contributes `a E` in this formula.

The polar image transports (11) only to `J D_I J*` in the G representation. It does **not** by itself prove an original-plaquette bound in G for arbitrary finite-mean-energy states. The window-to-window commutator argument in the companion file is still needed for original `W_p`.

## 8. Scope and next unresolved input

The results hold for the original, untwisted, unpinned positive Wilson transfer on any even rectangular spatial torus with periods at least four. All original spatial and temporal interactions, full Gauss constraints, and all admitted electric-sector components are retained. The boundary charges, intertwiners and phases are not projected away.

The construction is center even. Abelian Wilson/Maxwell analogues have the same reflection and local-energy architecture. This result improves source admission and removes an artificial lattice-size restriction; it supplies neither a dressed-vacuum Rayleigh reserve nor non-vacuum contraction at fixed physical time. Those remain the main gate.

Primary source re-read: M. Biskup, *Reflection Positivity and Phase Transitions in Lattice Spin Models*, arXiv:math-ph/0610025v2, §5.3, definitions through the multidimensional proof of Theorem 5.2. The above Wilson overlap and source-free transfer construction is written out rather than imported from the spin-model statement.

https://arxiv.org/html/math-ph/0610025v2#S5.SS3
