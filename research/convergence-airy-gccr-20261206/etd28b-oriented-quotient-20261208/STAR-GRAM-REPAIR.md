# ETD28B-SG — integrated-star exchange obstruction and oriented Gram completion

**Date:** 2026-12-08. **Base:** ETD27 at `09a6e00cb4e0a00bf80f17fb86662e703b468a88`.
**Status:** PROVED-DRAFT; exact finite quaternion checks and separately labelled floating diagnostics.
These statements neither prove a high-probability property of the interacting Wilson marginal nor a physical mass gap.

## SG1. Exact private-link integration does not itself remove replica gauge locking

### Obstacle and retrieval

ETD27 R6 excludes the raw-link minimum-factor exchange graph. A tempting next step is to integrate its private links exactly and then control exchange activity by the three *original* staple Gram defects. The failed candidate would bound hybrid activity by a function of \(D^{(1)}+D^{(2)}+D^{(3)}\) that vanishes when those defects vanish.

We retrieved the exact continuous Haar formula (NIST DLMF 10.32.2) and its fixed-order large-argument asymptotic (10.40.1), and reattacked the original six-staple factor rather than a discrete group approximation. Both formulas are read from the primary NIST entries. The construction and bounds below are our derivation, not a theorem imported from those entries.

### Setting

At an isotropic ETD27 private link, all six coefficients equal \(\beta>0\). After actual Haar integration and radial normalization its factor is
\[
 f(v_1,\ldots,v_6)=\frac{F_0(|\beta\sum_jv_j|)}{F_0(6\beta)}
 =e^{-\psi},\qquad F_0(t)=2I_1(t)/t,\quad F_0(0)=1.
\]
All outer links, other original factors, sources and twist labels remain. This is one factor in the actual reduced factor law; it is not a claim of independent staple distributions.

Take two flat replicas with \(v_j^{(1)}=q_1\) and \(v_j^{(2)}=q_2\) for every \(j\). A third flat replica can be left unchanged. Every original Gram defect is zero and every original normalized factor is one. These exterior tuples are realizable: six length-three staple paths between the endpoints of an integrated link have mutually disjoint outer edges; pure gauge fields make all six path transports equal. In the checkerboard construction no edge on those paths is another integrated private link, since otherwise an original plaquette would contain two private links.

Swap all three retained links along one selected staple path between replicas 1 and 2. This is a permitted product of local color permutations on actual retained variables, and therefore is among the configurations over which the minimum of this star factor is taken. Other factors changed by the same permutation must still be included in the complete augmented graph.

Write \(x=q_1\cdot q_2\). The two new source lengths agree:
\[
 h=\beta|5q_1+q_2|=\beta\sqrt{26+10x}.
\]
The ratio of the product of the swapped star factors to the original product is exactly
\[
 \mathcal R_\beta(x)=
 \left[\frac{F_0(\beta\sqrt{26+10x})}{F_0(6\beta)}\right]^2.
 \tag{SG1.1}
\]
It is strictly below one whenever \(x<1\). If \(m_e\) is the minimum of the three-color star factor over all allowed local permutations, its inactivity probability at the original tuple satisfies
\[
 P(e\hbox{ inactive}\mid\hbox{flat tuple})=\frac{m_e}{f_1f_2f_3}
 \leq\mathcal R_\beta(x).
 \tag{SG1.2}
\]
This is an upper bound, not an asserted exact formula for the full permutation minimum.

For \(x<1\), \(\mathcal R_\beta(x)\to0\) as \(\beta\to\infty\). Thus no bound forcing small activity from original per-replica \(D=0\) can hold, even **after exact continuous private-link integration and exact radial cancellation**.

### Haar average and a finite-\(\beta\) bound

Independently gauge-rotate the two replica endpoints. The relative quaternion is Haar, so \(x=\cos\theta\) has probability density \(2\sin^2\theta/\pi\), \(0\leq\theta\leq\pi\). Set
\[
 \overline{\mathcal R}_\beta
 =\frac2\pi\int_0^\pi \sin^2\theta\,
   \mathcal R_\beta(\cos\theta)\,d\theta.
\]
Dominated convergence already proves \(\overline{\mathcal R}_\beta\to0\).

There is also an elementary nonasymptotic estimate for \(\beta\geq1\). With \(A=I_2/I_1\), its tilted-sphere interpretation gives \(A'\geq0\). Its series gives \(I_2(1)\geq1/8\), while \(2I_1(1)=F_0(1)\leq e<3\). Hence \(A(h)\geq A(1)>1/12\) for \(h\geq1\). Here \(h\geq4\beta\), and
\[
 6\beta-h
 =\frac{10\beta(1-x)}{6+\sqrt{26+10x}}
 \geq \frac56\beta(1-x).
\]
Consequently
\[
 \mathcal R_\beta(x)
 \leq \exp[-(5/36)\beta(1-x)],\qquad
 \overline{\mathcal R}_\beta
 \leq e^{-5\beta/36}F_0(5\beta/36).
 \tag{SG1.3}
\]
The right side is \(O(\beta^{-3/2})\).

The sharper asymptotic is
\[
 \overline{\mathcal R}_\beta
 \sim \frac{1}{2\sqrt{\pi}}\left(\frac65\right)^{3/2}
       \beta^{-3/2}.
 \tag{SG1.4}
\]
To justify it, use the fixed-order Bessel asymptotic uniformly for \(h/\beta\in[4,6]\), then put \(t=\sqrt{\beta}\theta\). The exponential ratio converges to \(\exp(-5t^2/6)\); the ratio of prefactors tends to one; and SG1.3 together with \(1-\cos\theta\geq2\theta^2/\pi^2\) gives an integrable dominating Gaussian after multiplication by \(t^2\). The Gaussian integral gives the displayed coefficient.

This is a flat-configuration conditional control under auxiliary Haar gauges. We do **not** promote it to a typical-exterior Wilson theorem. Its logical purpose is to refute the uniform original-\(D\)-only hybrid estimate.

### Abelian control

For a flat \(U(1)\) star the same exchange has
\[
 \mathcal R^{U(1)}_\beta(\cos\theta)
 =\left[\frac{I_0(\beta\sqrt{26+10\cos\theta})}{I_0(6\beta)}\right]^2.
\]
The uniform-circle average is asymptotic to
\[
 \frac{1}{2\sqrt\pi}\sqrt{\frac65}\,\beta^{-1/2}.
\]
Thus this exchange pathology is also present in an Abelian flat model. It cannot serve as evidence for non-Abelian confinement.

## SG2. Repair: use the relative hybrid Gram oscillation, with every factor retained

This is the constructive return from SG1, not a separate counted ETD cycle.

For nonnegative fixed staple coefficients \(\gamma_j\), define
\[
 L=\sum_j\gamma_j,\quad
 Q(v)=\sum_{i<j}\gamma_i\gamma_j(1-v_i\cdot v_j)
     =\frac{L^2-h^2}{2},\quad h=|\sum_j\gamma_jv_j|.
\]
Then
\[
 \psi(Q)=\log F_0(L)-\log F_0(\sqrt{L^2-2Q}),\qquad
 \frac{d\psi}{dQ}=\frac{A(h)}h,
 \tag{SG2.1}
\]
with value \(1/4\) at \(h=0\). Coefficient comparison in the power series gives \(I_2(h)\leq(h/4)I_1(h)\), and the tilted-sphere mean gives \(A(h)\leq1\). Therefore
\[
 0\leq \frac{A(h)}h\leq\min\{1/4,1/h\}.
\]

For any two legal hybrid assignments \(v,w\), put \(h_*=\min(h(v),h(w))\), interpreting \(1/h_*=\infty\) at zero. Since \(h^2\) is affine in \(Q\) along the interval between the two endpoints,
\[
 |\psi(v)-\psi(w)|
 \leq \min\{1/4,1/h_*\}\,|Q(v)-Q(w)|.
 \tag{SG2.2}
\]
This controls a **relative** factor change; a common large mismatch need not be charged twice.

For the exact three-replica minimum split, let \(\tau\) range over allowed color permutations of the *actual retained variables* in this factor's support. Include the identity. Let
\[
 \Psi_\tau=\sum_{a=1}^3\psi(v^{(a,\tau)}),\quad
 \Delta_e=\max_\tau\Psi_\tau-\Psi_{\rm id}\geq0.
\]
Exactly,
\[
 p_e^{\rm active}=1-e^{-\Delta_e}.
 \tag{SG2.3}
\]
Let
\[
 \Gamma_e=\max_\tau\sum_{a=1}^3
 |Q(v^{(a,\tau)})-Q(v^{(a,{\rm id})})|,\qquad
 h_e^{\min}=\min_{\tau,a}h(v^{(a,\tau)}).
\]
Then
\[
 0\leq p_e^{\rm active}
 \leq1-\exp\!\left[-\min\{1/4,1/h_e^{\min}\}\Gamma_e\right].
 \tag{SG2.4}
\]
The exact \(\Delta_e\) is preferable when cancellation inside \(\Psi_\tau-\Psi_{\rm id}\) matters. SG2.4 is a sufficient envelope, not an assertion of its smallness.

At an isotropic low-mismatch hybrid with \(h_e^{\min}\gtrsim\beta\), the coefficient improves from \(O(1)\) to \(O(1/\beta)\), while \(Q\) contains \(\beta^2\). One still needs an actual **hybrid** invariant alignment estimate strong enough to pay a quantity of order \(\beta\) times a Gram difference. Small original \(\mathbb E D=O(\log\beta/\beta)\) does not pay it. Nor does it control joint active-path probabilities or sources.

All nonstar factors, global label supports, cross-star compatibility and source hyperedges are part of the genuine reduced measure. No graph of independently sampled Gram tuples has been substituted.

## SG3. Pairwise Gram data alone are not the full SU(2) boundary quotient

### Obstacle and retrieval

After SG1 it is natural to exchange only gauge invariants. However, declaring the fifteen Gram entries of six staple vectors to be the complete gauge-invariant boundary state silently enlarges the local gauge quotient from \(SO(4)\) to \(O(4)\).

We retrieved Kraft–Procesi, *Classical Invariant Theory — A Primer*, July 1996, §10.2, printed pp.114–115, from the author's University of Basel page. Its orthogonal invariant theorem distinguishes pairwise inner products for \(O(n)\) from inner products **and \(n\)-vector determinants** for \(SO(n)\). The example and real orbit argument below are elementary and are derived here; no confinement theorem is imported.

### A four-path Wilson witness

Represent oriented path transports from the same vertex \(x\) to the same vertex \(y\) by unit quaternions \(a,b,c,d\). Endpoint gauge transformations act as
\[
 v\longmapsto g_xv g_y^{-1}.
\]
This is an orientation-preserving orthogonal action on \(\mathbb R^4\): it preserves the norm and its determinant is \(+1\), by continuity from the identity. In particular
\[
 \Omega(a,b,c,d)=\det[a\ b\ c\ d]
\]
is gauge invariant.

The closed four-path Wilson word is also gauge invariant and obeys the exact quaternion identity
\[
 W(a,b,c,d)=\operatorname{Re}(a b^{-1}c d^{-1})
 =(a\!\cdot b)(c\!\cdot d)
 -(a\!\cdot c)(b\!\cdot d)
 +(a\!\cdot d)(b\!\cdot c)
 -\Omega(a,b,c,d).
 \tag{SG3.1}
\]
The sign convention is the standard right-handed quaternion basis \((1,i,j,k)\); the executable check uses that convention.

Take
\[
 (a,b,c,d)=(1,i,j,k),\qquad
 (a',b',c',d')=(1,-i,-j,-k).
\]
The two Gram matrices both equal \(I_4\). Their oriented determinants are \(+1\) and \(-1\), while
\[
 W(a,b,c,d)=-1,\qquad W(a',b',c',d')=+1.
 \tag{SG3.2}
\]
The reflection \(v\mapsto\bar v\) has determinant \(-1\) and is not a common endpoint gauge transformation. Four of the six independent staple paths already realize this example on the actual star boundary; take the last two staple transports to be 1 in both configurations (or reflect all six transports).

Consequently, pairwise Gram data determine the **single integrated star factor** and its response exactly, but they do not determine every gauge-invariant boundary observable or arbitrary common source. A pushed-forward law on Gram variables is legitimate only if the omitted orientations, overlapping-path compatibility and source conditional expectations are actually integrated with their correct conditional weights.

This does not invalidate ETD27 R2/R3: those identities retain the complete exterior law. It prevents an unjustified next step from “the insertion is a function of Gram data” to “the whole effective Wilson model is a product of local Gram states.”

### Minimal real quotient repair

If two real \(4\times n\) matrices \(V,W\) have equal Gram matrix, there is an orthogonal map sending every column of \(V\) to the corresponding column of \(W\). This follows by defining an isometry on their column spans and extending it to the orthogonal complements.

If their common rank is four, the map is unique, and one nonzero ordered four-column determinant fixes its orientation. Equal signs of that determinant give an \(SO(4)\) map. If the common rank is less than four, an orientation-reversing extension can be corrected by reflecting a vector in the unused orthogonal complement, leaving all columns fixed. Thus Gram data alone suffice in the lower-rank case; the full-rank case needs orientation.

A globally safe observable collection is all inner products and all oriented four-volumes, subject to their algebraic relations. For example
\[
 \Omega_{i_1i_2i_3i_4}^{\,2}
 =\det G_{\{i_1,i_2,i_3,i_4\}}.
\]
It is not a set of freely independent coordinates. Choosing a single determinant as a local chart can be ill-conditioned near its zero set; we do not assume a uniform chart.

For paths lying in a common embedded \(U(1)\), all quaternions lie in a real two-dimensional plane, so \(\Omega=0\). The example SG3.2 is therefore a useful noncommutative boundary-information control, while the gauge-lock example SG1 also exists in \(U(1)\). Neither statement establishes a confining mass scale.

## Evidence, dependencies and next gate

Executed `star_gram_checks.py`:

- 240 exact rational unit-quaternion quadruples check SG3.1, reflection, endpoint gauge invariance and determinant orientation.
- The basis witness SG3.2 is exact.
- Seven continuous \(SU(2)\) flat-exchange Haar integrals, each checked with a rescaled integration variable, and four \(U(1)\) controls check the stated asymptotics.
- 2,400 floating legal path-color permutations check SG2.2 on random continuous tuples and couplings.
- Eight independent continuous \(S^3\) angular integrals check the scaled Bessel normalization.

Random tuples are diagnostics, not samples of the interacting four-dimensional Wilson measure. QUADPACK errors are not interval certificates. The proof does not depend on the statistical quality of those tuples.

Two genuine retrieval/reattack cycles are counted: SG1→SG2 (hybrid gauge-lock obstruction and relative-oscillation repair), then SG3 (incomplete invariant quotient and orientation repair). Deriving the intermediate identities, running checks and reviewing them add zero cycles.

**Next quantitative requirement:** construct a legal gauge-covariant exchange or signed comparison on the actual retained law, retaining oriented/holonomy data wherever required, and bound its *relative hybrid* factor oscillations or its signed source quadratic form at physical scale. No such weak-coupling joint envelope is proved here.

## Primary sources actually used

1. NIST DLMF [10.32.2](https://dlmf.nist.gov/10.32.E2): integral representation, read in this turn.
2. NIST DLMF [10.40.1](https://dlmf.nist.gov/10.40.E1): fixed-order Bessel asymptotic, read in this turn.
3. Kraft–Procesi [author-hosted primer](https://dmi.unibas.ch/fileadmin/user_upload/dmi/Personen/Kraft_Hanspeter/Classical_Invariant_Theory.pdf), §10.2, printed pp.114–115; author provenance [page](https://dmi.unibas.ch/de/personen/hanspeter-kraft/). The search first returned an inaccessible IIT mirror and a community pointer; the author-hosted original was then retrieved.
4. ETD27 R2/R3/R5/R6, fixed base above; inheritance is limited to the explicitly restated star geometry and finite group augmentation. No ETD11 probability tail is used in SG1–SG3.
