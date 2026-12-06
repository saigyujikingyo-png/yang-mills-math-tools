# BC1–BC3: actual common-law killing, grounded transport, and a paid Perron approximation

Date: 2026-12-06. Repository baseline: `15292b34e8eb039e0c0a5b41ccbfdfa1ac7eefe9`.
Target: **P1-PHYSICAL-BRIDGE-RATE / ETD08**, following `ETD07-FIVE-TRIGGERS.md`.

This is a three-event research chain. The events were recorded before their respective source searches in `ETD-TICKETS.json`. Sources, exact read scope, and non-imported results are recorded separately. The proofs below are self-contained. They are finite mathematical results and conditional interfaces; no Wilson continuum rate has been proved.

## 0. What has changed

The microscopic finite-energy certificate from ETD07 gives an exponentially small all-slice minorization. Replacing it by an equilibrium average of good slices is invalid: long surviving paths can concentrate elsewhere. BC1 proves that failure inside strictly positive, center-symmetric, positive-definite transfer matrices. BC2 supplies an alternative: pay the resistance and congestion needed to reach killing, separately inside every slowly communicating basin. BC3 removes the need to know the exact Perron eigenfunction, while explicitly paying the error made by a positive trial function.

The final new sufficient input is

$$
\boxed{\ d_h-\varepsilon_h>0,\qquad
 \frac{\|T_-\|}{\lambda_+(T_+)}\le1-d_h+\varepsilon_h.\ }
\tag{BC3.0}
$$

Here all conductances are built from the **original** even and odd transfer kernels; $d_h$ is a grounded transport certificate and $\varepsilon_h$ is a computable local residual. An even-sector spectral gap is never assumed. Producing a useful, physical-scale-uniform value of the left-hand margin for Wilson theory remains **OPEN**.

## 1. Exact setting and scope

Initially let $\Omega$ be finite, with counting measure. Let $T=T_+$ be a symmetric, strictly positive kernel, with Perron eigenpair

$$
T\phi=\lambda\phi,\qquad \phi>0,\qquad \sum_x\phi_x^2=1.
$$

Let $S=T_-$ be symmetric, and assume the pointwise envelope condition

$$
|S_{xy}|\le T_{xy}.
$$

Set $B_{xy}=|S_{xy}|$. Any other symmetric nonnegative envelope satisfying $|S|\le B\le T$ also works. The absolute-value operation is **entrywise**, not the operator absolute value. No assertion that $B$ is positive semidefinite is needed.

For a symmetric nonnegative matrix,

$$
|\langle f,Bf\rangle|\le\langle |f|,B|f|\rangle,
$$

so its operator norm is its largest eigenvalue. The same inequality with $S$ gives $\|S\|\le\|B\|$. When the physical odd transfer is positive semidefinite, $\|S\|$ is its largest physical eigenvalue, so this bounds the odd/even Perron ratio.

At a fixed finite Wilson lattice, the configuration space is compact but **not finite**. With a continuous strictly positive even kernel and a bounded symmetric odd kernel, the Perron transform and quadratic-form identities below hold as integrals with normalized Haar measure. A continuous, strictly positive trial $h$ is bounded above and away from zero. The grounded finite graph theorem must then be replaced by the edge-occupation domination statement in §3.4; unvalidated finite quadrature does not certify the Haar-integral theory.

All statements are for the actual static background/neutral projection used to define $T_\pm$. A mixture over backgrounds can only be handled with a uniform bound in the actual mixture, or a separately proved weighted bound. Changing background weights is not an allowed shortcut.

## 2. BC1 — stationary mean killing does not control the surviving law

### Trigger and source return

The attempted replacement was: use the equilibrium frequency of useful boundary slices instead of the ETD07 all-other-slices finite-energy minimum. The obstruction is the difference between equilibrium and the law conditioned on long survival.

The actual retrieval was Diaconis–Houston-Edwards–Saloff-Coste, *Analytic-geometric methods for finite Markov chains with applications to quasi-stationarity*, §7.1, Lemma 7.1 and its proof. The useful operation is to normalize with the actual positive eigenfunction and retain its invariant weights. No quasi-stationary convergence theorem or pre-assumed mixing rate is imported.

### Proposition BC1.1 — actual Perron–Doob soft-killing representation

Define

$$
\pi_x=\phi_x^2,\qquad
P_{xy}=\frac{T_{xy}\phi_y}{\lambda\phi_x},\qquad
r_{xy}=\frac{B_{xy}}{T_{xy}},\qquad
K_{xy}=P_{xy}r_{xy},\qquad
\kappa_x=1-\sum_yK_{xy}.
$$

Then $P$ is Markov and reversible with respect to $\pi$, $K$ is reversible and substochastic, and

$$
\frac{\|S\|}{\lambda}\le\frac{\|B\|}{\lambda}
=\rho(K)=1-\delta,
\tag{BC1.1}
$$

where

$$
\delta=\inf_{f\ne0}\frac{\mathcal E_K(f)}{\|f\|_\pi^2},
\quad
\mathcal E_K(f)=
\frac12\sum_{x,y}\pi_xK_{xy}(f_x-f_y)^2
+\sum_x\pi_x\kappa_x f_x^2.
\tag{BC1.2}
$$

**Proof.** The equation for $\phi$ gives $\sum_yP_{xy}=1$. Symmetry gives
$\pi_xP_{xy}=\phi_xT_{xy}\phi_y/\lambda=\pi_yP_{yx}$.
Since $0\le r\le1$, $K$ is substochastic, and the same equality holds for $K$. The unitary map $f\mapsto\phi f$ from $\ell^2(\pi)$ to $\ell^2$ conjugates $K$ to $B/\lambda$. Expanding the square in (BC1.2), using reversibility, gives

$$
\mathcal E_K(f)=\langle f,(I-K)f\rangle_\pi.
$$

The variational principle and the nonnegative-kernel norm fact above prove (BC1.1). ∎

The probabilistic interpretation is exact:

$$
(K^n1)(x)=\mathbb E_x^P\prod_{i=0}^{n-1}r(X_i,X_{i+1}).
$$

Under the actual stationary Doob path law,

$$
\mathbb E_\pi^P\prod_i r(X_i,X_{i+1})
=\langle1,K^n1\rangle_\pi\le\rho(K)^n.
$$

For a fixed pair of endpoints, the original envelope bridge ratio is instead

$$
\frac{B^n(x,y)}{T^n(x,y)}=\frac{K^n(x,y)}{P^n(x,y)}.
\tag{BC1.3}
$$

Thus the operator estimate does not silently supply a uniform endpoint prefactor. Such a prefactor, if needed for a finite-time bridge statement, remains an extra interface. At a fixed compact geometry, Perron asymptotics give the corresponding long-time exponential rate; their constants are not asserted to be uniform in refinement or volume.

### Corollary BC1.2 — the equilibrium mean points in the wrong variational direction

The test function $f\equiv1$ gives

$$
\delta\le\sum_x\pi_x\kappa_x.
\tag{BC1.4}
$$

A positive equilibrium mean is an upper bound on the principal killing gap, not a lower bound.

### Exact counterexample BC1.3 — all positivity and center conditions retained

For $0<e\le1/4$, take

$$
P_e=\begin{pmatrix}1-e&e\\e&1-e\end{pmatrix},\quad
D_e=\operatorname{diag}(1/2,1-e),\quad B_e=D_eP_eD_e.
$$

Both matrices are positive definite, and $0<B_e<P_e$ entrywise. The Perron function for $P_e$ is constant, so the actual Doob law is uniform. Entrywise increasing the second diagonal entry of $D_e$ to $1$ can only increase survival. Therefore

$$
\pi(\kappa)\ge 1-\frac12\left(\frac54-\frac e4\right)
=\frac38+\frac e8\ge\frac38.
$$

Nevertheless, the test vector at the second state gives

$$
\rho(B_e)\ge(B_e)_{22}=(1-e)^3,
\qquad \delta_e\le1-(1-e)^3\le3e\longrightarrow0.
$$

This is realized by a four-state positive center-symmetric transfer. Add $s\in\mathbb F_2$, and define

$$
\mathcal T_{(x,s),(y,t)}
=\tfrac12\big(P_{xy}+(-1)^{s+t}B_{xy}\big).
\tag{BC1.5}
$$

Every entry is strictly positive. Center Fourier decomposition gives exactly the two blocks $P$ and $B$, so $\mathcal T$ is positive definite and has the stated even and odd transfers. Its row sums are one. This refutes an algebraic implication from stationary mean killing to relative gap even under these transfer-positivity constraints. It is not claimed to be a Wilson ensemble.

**Decision:** equilibrium mean-good statistics alone cannot replace ETD07 GF3. One must pay the paths from every relevant surviving region to killing.

## 3. BC2 — a grounded transport certificate without an even-sector gap

### Trigger and source return

BC1 leaves a concrete obstacle: a global even Poincaré estimate would control escape from the bad region, but inserting a uniform physical even gap would risk assuming the sought phenomenon. The next retrieval was Aldous–Fill, Ch. 8 §1, Theorem 8.1 and its telescoping/Cauchy–Schwarz proof. The return below sends mass to killing, rather than between all pairs of states.

### Proposition BC2.1 — resistance-weighted grounded paths

Let $K$ be any reversible substochastic kernel with stationary reference probability $\pi$. Form an undirected graph on $\Omega\cup\{\partial\}$, where $\partial$ is absorbing ground and $f_\partial=0$. For $x\ne y$, put

$$
c_{\{x,y\}}=\pi_xK_{xy},\qquad
c_{\{x,\partial\}}=\pi_x\kappa_x.
$$

Zero-weight edges are omitted. Self loops do not appear in the resistance graph. Suppose for every $x$ a distribution $\nu_x$ over finite simple positive-conductance paths $\gamma:x\to\partial$ is specified. Define

$$
R(\gamma)=\sum_{e\in\gamma}\frac1{c_e},\quad
A=\max_e\sum_x\pi_x
\sum_{\gamma\ni e}\nu_x(\gamma)R(\gamma).
\tag{BC2.1}
$$

If $A<\infty$, then

$$
\|f\|_\pi^2\le A\mathcal E_K(f),\qquad
\delta\ge A^{-1},\qquad
\frac{\|T_-\|}{\lambda_+}\le1-A^{-1}.
\tag{BC2.2}
$$

**Proof.** Along each path, telescope from $f_x$ to zero and apply weighted Cauchy–Schwarz:

$$
f_x^2\le
\left(\sum_{e\in\gamma}c_e^{-1}\right)
\left(\sum_{e\in\gamma}c_e(\nabla_e f)^2\right).
$$

Average in $\nu_x$ and $\pi_x$, then interchange the finite nonnegative sums. The coefficient of each $c_e(\nabla_e f)^2$ is at most $A$. The sum of these edge energies, including the edges to ground, is exactly (BC1.2). The variational principle completes the proof. ∎

The formula deliberately exposes both the killing anchor and transport bottlenecks. It makes no assumption about mixing between two different already-anchored basins. One can omit unused positive edges to obtain a more conservative valid certificate.

### Exact control BC2.2 — even gap vanishes while grounded killing stays positive

Take two basin states and two local states, with uniform $\pi=1/4$. For $0<e\le1/4$, set

$$
P=P_{\rm bas}(e)\otimes P_{\rm loc},\quad
P_{\rm bas}(e)=\begin{pmatrix}1-e&e\\e&1-e\end{pmatrix},
\quad P_{\rm loc}=\begin{pmatrix}3/4&1/4\\1/4&3/4\end{pmatrix},
$$

$$
B=(1-e)P_{\rm bas}(e)\otimes B_{\rm loc},\qquad
B_{\rm loc}=\begin{pmatrix}3/8&1/4\\1/4&3/4\end{pmatrix}.
$$

The local eigenvalues of $B_{\rm loc}$ are $7/8$ and $1/4$, with positive Perron vector $(1,2)$. Thus

$$
\operatorname{gap}(P)=2e\longrightarrow0,
\qquad \rho(B)=\tfrac78(1-e),
\qquad \delta=1-\tfrac78(1-e)\ge\tfrac18.
$$

Both $P$ and $B$ are positive definite and $0<B<P$ entrywise. Their center lift (BC1.5) is a strictly positive eight-state center-symmetric transfer with those exact blocks.

Write $g$ for the first local state and $b$ for the second. In each basin,

$$
\kappa_g=(3+5e)/8,\quad \kappa_b=e,
\quad c_{bg}=(1-e)^2/16\ge9/256,
\quad c_{g\partial}=(3+5e)/32\ge3/32.
$$

Choose the routes $g\to\partial$ and $b\to g\to\partial$, separately in each basin. The ground edge is the maximal-congestion edge, and

$$
A=\frac1{4c_{bg}}+\frac1{2c_{g\partial}}
\le\frac{64}{9}+\frac{16}{3}=\frac{112}{9}.
$$

Consequently the grounded certificate gives $\delta\ge9/112$ uniformly while the global even gap tends to zero. This explicitly excludes the claim that BC2 secretly assumes a global even gap.

### 3.4 The corresponding statement for continuous Wilson configuration space

Let $\pi$ be the actual Doob probability measure. Define an undirected edge measure $\mathfrak c$ by pushing the ordered measure $\pi(dx)K(x,dy)/2$ to unordered internal pairs and adding the ground-edge measure $\pi(dx)\kappa(x)$. Then

$$
\mathcal E_K(f)=\int(\nabla_e f)^2\,\mathfrak c(de).
$$

Assign to $\pi$-almost every starting point a probability law $\nu_x$ on finite paths to ground, and a positive measurable resistance function $a(e)$. Set $R_a(\gamma)=\sum_{e\in\gamma}a(e)$. Form the weighted edge-occupation measure

$$
\mathfrak n(F)=\int\pi(dx)\,\mathbb E_{\nu_x}
\left[R_a(\gamma)\sum_{e\in\gamma}
\frac{\mathbf1_F(e)}{a(e)}\right].
\tag{BC2.3}
$$

If the **measure domination** $\mathfrak n\le A\mathfrak c$ holds, then the same telescoping argument and Tonelli give $\|f\|_\pi^2\le A\mathcal E_K(f)$. Finiteness and the validity of telescoping are required on a core; extension to the form domain follows by closure or by a direct bounded-function approximation where applicable.

For a finite graph, choose $a(e)=1/c_e$; then (BC2.3) reduces exactly to (BC2.1). For Haar configuration space, routing through isolated points generally creates a singular occupation measure and fails this condition. A finite discretization is not a substitute. The needed Wilson object is a family of absolutely continuous local block paths with a proved domination constant, or another direct form certificate.

**Decision:** BC2 gives a legal replacement target for whole-slice mean-good probability. Its Wilson physical constant remains unpaid.

## 4. BC3 — approximate Perron functions with an explicit residual price

### Trigger and source return

BC2 still contains the unknown exact $\phi$ and $\lambda$. Replacing $\phi^2$ by a convenient trial law without a comparison price repeats the wrong-law error. The actual next retrieval was Keller–Pinchover–Pogorzelski, *Criticality theory for Schrödinger operators on graphs*, Proposition 4.8 and its proof, including its ground-state remainder. The return is a trial-function identity for the same kernels $T,B$, not a new assumed Markov chain.

### Proposition BC3.1 — residual-paid grounded transport

Let $h_x>0$ be arbitrary. Put

$$
H=\sum_xh_x^2,\qquad
\lambda_h=\frac{\langle h,Th\rangle}{H}>0,\qquad
\pi_h(x)=h_x^2/H,
$$

$$
r_h(x)=\frac{(Th)_x}{\lambda_hh_x},\qquad
\varepsilon_h=\max_x(r_h(x)-1)\ge0.
\tag{BC3.1}
$$

The last inequality follows because $\sum_x\pi_h(x)r_h(x)=1$. Define actual-kernel conductances and ground weights by

$$
c^h_{xy}=\frac{h_xB_{xy}h_y}{\lambda_hH}\quad(x\ne y),
\qquad
g^h_x=\frac{h_x[(T-B)h]_x}{\lambda_hH}\ge0,
$$

and define

$$
\mathcal E_h(f)=\sum_{x<y}c^h_{xy}(f_x-f_y)^2
+\sum_xg^h_xf_x^2.
\tag{BC3.2}
$$

Suppose a direct form estimate, grounded-path certificate, or continuous occupation certificate proves

$$
\mathcal E_h(f)\ge d_h\|f\|_{\pi_h}^2\quad\text{for all }f.
\tag{BC3.3}
$$

Then

$$
\boxed{\frac{\|S\|}{\lambda_+(T)}\le
\min\{1,\,1-d_h+\varepsilon_h\}.}
\tag{BC3.4}
$$

In particular, $d_h>\varepsilon_h$ gives a strict relative contraction without either an exact Perron function or an assumed even spectral gap.

**Proof.** Expanding (BC3.2) gives the exact remainder identity

$$
\mathcal E_h(f)
=\sum_x\pi_h(x)r_h(x)f_x^2
-\frac{\langle hf,B(hf)\rangle}{\lambda_hH}.
\tag{BC3.5}
$$

Indeed the internal-edge expansion contributes the diagonal multiplier $h_x(Bh)_x/(\lambda_hH)$, including the cancellation of the diagonal matrix entries against the off-diagonal quadratic term. Adding the ground term replaces $Bh$ by $Th$.

Combining (BC3.3) with $r_h\le1+\varepsilon_h$ gives

$$
\langle hf,B(hf)\rangle
\le\lambda_h(1-d_h+\varepsilon_h)\|hf\|_2^2.
$$

Since multiplication by positive $h$ is bijective on the finite space, this bounds the top eigenvalue of $B$, which equals $\|B\|$. Also $\lambda_h\le\lambda_+(T)$ by the Rayleigh principle. The coefficient $1-d_h+\varepsilon_h$ is necessarily nonnegative under the hypotheses, since $B$ has a nonnegative top eigenvalue. Divide by $\lambda_+(T)$, use $\|S\|\le\|B\|$, and combine with the elementary domination bound $\|B\|\le\lambda_+(T)$. ∎

For compact finite-lattice Wilson configuration space, replace sums by Haar integrals and maximum by essential supremum. Continuous $h>0$ makes multiplication by $h$ invertible on $L^2$. The ground and internal edge measures follow the same formulas. A **proved** measure-occupation domination or form inequality supplies (BC3.3). No stochasticity is asserted for the naive trial transform: its row sums are precisely $r_h$, and the deviation from one is paid in (BC3.4).

### Exact calibration BC3.2

Use four underlying states, the positive vector $\phi=(1,2,3,4)$, and

$$
T=\tfrac12I+\frac{\phi\phi^T}{60},\quad
D=\operatorname{diag}(1/2,1/2,999/1000,999/1000),\quad B=DTD.
$$

Here $\lambda_+(T)=1$ exactly. Both blocks are positive definite and $0<B<T$; the center lift is strictly positive and positive definite. Routes are

$$
0\to\partial,\quad1\to\partial,\quad2\to1\to\partial,
\quad3\to1\to\partial.
$$

The reproducible script uses only rational arithmetic for identities, path loads, inequalities, and LDL certificates. Decimal values below are diagnostics of those rational results.

| Positive trial $h$ | $d_h$ | $\varepsilon_h$ | $d_h-\varepsilon_h$ | Decision |
|---|---:|---:|---:|---|
| $(1,2,3,4)$ | 0.01402874 | 0 | 0.01402874 | Valid strict contraction |
| $(1,2,3001/1000,4)$ | 0.01402640 | 0.00005001 | 0.01397639 | Valid ratio bound $\le0.98602362$ |
| $(10,20,1,1)$ | 0.40936558 | 6.07389808 | negative | Certificate correctly declines |

The bad trial also produces a strict counterexample to dropping the residual. Doing so would claim

$$
\rho(B)/\lambda_+(T)\le1-d_h
=\frac{769881661403}{1303482554375}\approx0.59063442.
$$

But the rational vector $v=(1,2,9,12)$ gives

$$
\rho(B)\ge\frac{\langle v,Bv\rangle}{\langle v,v\rangle}
=\frac{102149099}{110400000}\approx0.92526358.
$$

Their exact positive difference is
$77047412916373693/230247158404800000$.
Thus an unpriced change of common measure gives a quantitatively false result even for strictly positive center-symmetric positive-definite transfers.

## 5. What this does and does not pay for Wilson theory

The finite-lattice integral identities use the actual even kernel and an absolute envelope of the actual odd kernel. They automatically retain Perron weighting; (BC3.5) records precisely the cost if a computable positive trial is used. They therefore identify a legitimate next input:

1. Choose a physical block/slab and a positive, gauge-invariant trial function $h$, retaining every static/background projection weight.
2. Prove a local residual bound $\varepsilon_h$ for the actual even kernel.
3. Construct actual surviving-edge transports to local killing anchors, with a form or occupation certificate $d_h$.
4. Obtain a uniform positive margin $d_h-\varepsilon_h$ for the relevant physical step.

If the step corresponds to fixed physical thickness $\ell$, a certified margin $m\in(0,1)$ gives the relative odd/even energy lower bound $-\ell^{-1}\log(1-m)$ on that sector. If the step is a microscopic slice of thickness $a$, the scaling of $m(a)$ must be explicitly paid; no fixed physical conclusion follows merely from positivity at every finite lattice.

Several remaining issues are separate and **OPEN**:

- No Wilson path-occupation domination constant uniform in cutoff or physical transverse volume has been produced here.
- A local anchor in one basin does not protect another basin unless transport is paid. BC1 is the counterexample.
- A bound on stationary good-event frequency or on an unrelated projected measure does not certify either $d_h$ or $\varepsilon_h$.
- Entrywise absolute values may discard useful signed cancellation. Failure of this envelope certificate is not a no-go theorem for the actual signed transfer.
- The relative odd/even estimate concerns the indicated center-parity split. It does not control all center-even slow excitations, prove full $\mathcal H_0$ contraction, establish the independent Wilson box-gluing inequality, or justify a numerical AIRY threshold.
- Coarse-graining does not automatically preserve the actual kernel class, short-range action, reflection positivity, or the trial residual; any proposed RG lift must prove those interfaces.
- For fixed-endpoint bridge bounds, endpoint constants must be controlled separately; they cannot be read off from the stationary average in BC1.

No U(1)/SU(2) discrimination has been manufactured by the algebra: these certificates are group-agnostic. Any specifically non-Abelian content must enter through a proved Wilson estimate of the grounded conductances, anchors, and trial residual. This is a deliberate test against importing the desired conclusion through a convenient law.

## 6. Reproducibility and cycle accounting

Run `python bridge_capacity_checks.py`. The script writes `bridge_capacity_checks.json` and passed all exact assertions: four BC1 parameters, four BC2 parameters, and three BC3 trials, including strict wrong-measure refutation. These are finite controls supporting the proofs, not Wilson simulations.

The three counted events are:

| Event | Concrete blockage | Actual retrieved proof operation | Returned result |
|---|---|---|---|
| BC1 | Equilibrium average fails to control long survival | Actual Doob normalization and its invariant weights | Exact killing form and center-positive counterexample |
| BC2 | Would otherwise need an even-sector gap to escape bad basins | Resistance-weighted path comparison proof | Grounded certificate, tested with even gap tending to zero |
| BC3 | Exact Perron law is unknown; free replacement is invalid | Ground-state transform with residual potential | Paid trial-function theorem and strict unpaid-law counterexample |

These events form one dependency chain, not three independent searches counted as progress. All source-derived claims are limited to the stated read scope; the present specialized finite lemmas are proved above.
