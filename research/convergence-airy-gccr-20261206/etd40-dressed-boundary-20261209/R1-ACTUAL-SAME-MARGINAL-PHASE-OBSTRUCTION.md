# R1 — identical regional states can have vanishing actual gluing reserve

2026-12-09. **PROVED-DRAFT**, conditional on the explicitly inherited
full-window theorem ETD39-R1; its vacuum-only consequence is identified
separately. Gate: P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING.
This is one substantive original-Wilson return. The several consequences
below are not separate ETD events. No four-dimensional mass gap is proved.

## 1. Actual law, space and hypothesis

Use the original unpinned untwisted finite spatial SU(2) Wilson torus,
with all original spatial and temporal factors, probability Haar, and
the Gauss physical subspace. Keep ETD39's full-window geometry (dyadic
periods at least eight), beta >= 1 and its stated inherited dependencies.
Write

\[
A=MKM,\qquad G=K^{1/2}M^2K^{1/2},\quad
\lambda=\|G\|,\qquad F_\theta=\mathbf1_{[\theta\lambda,\lambda]}(G).
\]

No positivity of the integral kernel of \(K^{1/2}\) is assumed.
The normalized top vector \(\Omega_G\) is the exact kinetic image of the
true positive Perron vector of A. Its eigenvalue is simple by that exact
intertwining. In particular \(F_\theta\Omega_G=\Omega_G\).

Fix a partition of the ORIGINAL edges into L and R and a boundary vertex
x at which some original spatial plaquette p switches sides. Put
\(W=W_p=\frac12\operatorname{Tr}U_p\) and \(D=1-W\). ETD39-R1 is the input

\[
0\preceq F_\theta D F_\theta
\preceq\frac{C_*}{\theta\beta}F_\theta,\qquad 0<\theta\le1.       \tag{1}
\]

The constant is independent of volume and theta. The full-window statement
inherits ETD38-SD5's site reflection positivity/free-energy argument and
ETD36's actual kinetic-image tail. We do not promote those drafts here.

## 2. A legal physical operation invisible to both separate regions

Define the partial center operation

\[
U_x=R_{L,x}(-I).
\]

On configuration space it multiplies by -I precisely the L edges
incident at x (with the appropriate left/right action; centrality makes
the sign independent of orientation). It is a selfadjoint unitary,
commutes with the full gauge action and K, and preserves the full physical
space. A switching plaquette has exactly one of its two edges at x in L,
so

\[
U_x W U_x=-W,\qquad U_xW=-WU_x.                              \tag{2}
\]

This is not a symmetry of the crossed magnetic action. All changed
plaquettes remain in G; none is deleted or replaced by a reference law.

For every physical vector \(\psi\), let its raw-edge regional reductions be
\(\rho_L=\operatorname{Tr}_R|\psi\rangle\langle\psi|\) and similarly
\(\rho_R\). Full Gauss invariance implies

\[
R_{L,x}(g)\rho_LR_{L,x}(g)^*=\rho_L\quad(g\in SU(2)),          \tag{3}
\]

by simultaneously moving the R action through the partial trace. Hence
\(U_x\psi\) has EXACTLY the same two reduced density matrices as \(\psi\):

\[
\rho_L[U_x\psi]=\rho_L[\psi],\qquad
\rho_R[U_x\psi]=\rho_R[\psi].                               \tag{4}
\]

In the one-cut Gauss decomposition
\(\mathcal H_{\rm phys}=\bigoplus_{\boldsymbol m}
\mathcal M_{L,\boldsymbol m}\otimes\mathcal M_{R,\boldsymbol m}\),
with normalized representation singlets understood,

\[
U_x\psi_{\boldsymbol m}=(-1)^{m_x}\psi_{\boldsymbol m}.         \tag{5}
\]

Consequently the entire joint boundary-charge law, every unnormalized
within-charge reduced multiplicity matrix on either side, both regional spectra and all their
regional observables are unchanged. Only relative phases between charge
blocks are changed. This is substantially stronger than matching each
vertex's charge histogram. Formula (4) uses the specified original-edge
tensor embedding; no operational entanglement interpretation is needed.

## 3. Complete-window uncertainty and the actual Rayleigh loss

For a projection F and any selfadjoint contraction W anticommuting with
a selfadjoint unitary U, set D=1-W. The exact identity

\[
U=\tfrac12(DU+UD)
\]

and \(D^2\preceq2D\) give

\[
\|FUF\|\le\|DF\|\le\sqrt{2\|FDF\|}.
\]

For the original Wilson objects this proves

\[
\boxed{\|F_\theta U_x F_\theta\|^2
\le\min\{1,2C_*/(\theta\beta)\}.}                          \tag{6}
\]

Let \(v=U_x\Omega_G\). For every integer N >= 1, the spectral theorem
gives the full-space operator inequality

\[
(G/\lambda)^N\preceq F_\theta+\theta^N(1-F_\theta).
\]

Thus its actual normalized Rayleigh reserve obeys

\[
\boxed{r_N(v):=\langle v,(G/\lambda)^Nv\rangle
\le\theta^N+(1-\theta^N)\frac{2C_*}{\theta\beta}
\le\theta^N+\frac{2C_*}{\theta\beta}.}                       \tag{7}
\]

For one step, choosing \(\theta=\sqrt{2C_*/\beta}\) when it is <=1
gives \(r_1(v)\le2\sqrt{2C_*/\beta}\). For fixed positive physical time
\(N(a)=\lceil\tau/a\rceil\), choosing theta=1/2 gives

\[
\boxed{r_{N(a)}(v)\le2^{-N(a)}+4C_*/\beta(a)\longrightarrow0}
                                                               \tag{8}
\]

whenever beta(a) -> infinity. All electric and center-neutral physical
states are retained. There is no gap assumption and no volume factor.

Yet the original vector has \(r_N(\Omega_G)=1\), and (4) says both vectors
have precisely the same complete regional states. Therefore no criterion
depending only on these two states, even if known exactly, can certify a
nonvanishing true joint Rayleigh reserve for every compatible gluing.
This is a counterexample to that proposed reconstruction criterion, not
to existence of a good coherent reconstruction.

ETD39's positive-operator deflation bound also gives, for N >= 1,

\[
\frac{\|P_{v^\perp}G^NP_{v^\perp}\|}{\langle v,G^Nv\rangle}
\ge r_N(v)^{-1}-1.                                           \tag{9}
\]

It diverges along (8), regardless of the true complete physical gap.
An accurate residual computation cannot fix the deliberately wrong
relative phase.

## 4. Correlated phase families and dephasing (consequences, zero extra count)

Choose b boundary switches with private witness plaquettes: witness p_i
is flipped by U_i and is fixed by every U_j, j != i. ETD39's disjoint
switch geometry supplies such families. The U_i commute. For
\(t\in\mathbb F_2^b\), set \(U_t=\prod_iU_i^{t_i}\).

Every nonzero t reverses at least one original witness. Equations (4),
(6) and (7) apply with U_t, with the SAME constant and no sum over b.
Every member \(U_t\Omega_G\) has the same two complete regional states.
The uniform center-dephased state

\[
\bar\rho=2^{-b}\sum_tU_t|\Omega_G\rangle\langle\Omega_G|U_t
\]

therefore has those same regional reductions, while

\[
\boxed{\operatorname{Tr}[\bar\rho(G/\lambda)^N]
\le2^{-b}+(1-2^{-b})\left(\theta^N+\frac{2C_*}{\theta\beta}\right).}  \tag{10}
\]

This uses a positive average of individually bounded exact trials, not
independence of boundary charges or of Wilson plaquettes. At fixed
physical time it is at most \(2^{-b}+2^{-N}+4C_*/\beta\).
No exponentially accumulated error is introduced.

From (6) with theta=1, the vacuum alone has
\(|\langle\Omega_G,U_t\Omega_G\rangle|\le\sqrt{2C_*/\beta}\).
This is an individual boundary-parity Fourier bound, NOT a
dimension-free total-variation estimate for all 2^b parity probabilities.
Do not infer that the complete charge law is a product law.

The same overlap proof holds for an individual vacuum with only
\(\langle\Omega_G,D\Omega_G\rangle\le C_{\rm vac}/\beta\): applying the
anticommutator to the one-dimensional projection proves it. That weaker
hypothesis does NOT prove (7) or (8), which require the complete windows.

## 5. What this establishes and what it leaves open

The original weak-coupling Wilson model needs cross-interface coherence
even after exact thermal charges, all multiplicity data inside each
charge sector and both regional density matrices have been retained.
This identifies a quantitative target for constructive joint trials.
It neither proves that every dressing fails nor supplies a physical IR
contraction. The operation z=-1 also exists in U(1); the uncertainty
mechanism is therefore not an SU(2) mass-generation discriminator.

The separate DV construction tests actual positive coherent dressing on
a connected two-face Wilson graph. The Gaussian/Maxwell comparison
tests accumulation of dressing error and genuine physical depth.
Those tests cannot replace a uniform growing four-dimensional proof.

## 6. Primary-source intake and attribution

- W. Donnelly, *Decomposition of entanglement entropy in lattice gauge
  theory*, [arXiv:1109.0036v2](https://arxiv.org/pdf/1109.0036v2),
  section II, equations (14)–(27), proof read. The Schur block form
  distinguishes representation probabilities and multiplicity matrices.
  Its split-link convention is adapted here to the original-edge
  partition, using the direct proof (3).
- S. Ghosh, R. M. Soni, S. P. Trivedi, *On The Entanglement Entropy For
  Gauge Theories*, [arXiv:1501.02593v4](https://arxiv.org/pdf/1501.02593v4),
  section 4, equations (4.13)–(4.18), proof read. Their original-link
  partition and equality of inside/outside boundary Casimirs supply the
  appropriate physical decomposition. No energy or gap statement is
  imported from that source.
- SciSpace additionally discovered H. Ma, arXiv:2609.40171. Its metadata
  reports coherence-preserving regulated SU(3) ladder reconstruction.
  The primary PDF/HTML was inaccessible in this retrieval, so this is
  discovery only and is NOT used as a proved mathematical input.

The anticommutator estimate and its original-Wilson full-window return
are proved above; source readings are not claimed as independent audits.
