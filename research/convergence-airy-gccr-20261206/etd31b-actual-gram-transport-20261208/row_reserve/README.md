# ETD31B — actual row transport, grounded flows, and a local-input obstruction

Date: 2026-12-08. Chain: row reserve. Baseline: ETD30 at
2585ba1ca1a4ca6edbe2f1004f3b335e1f423bc8.

This packet contains five linked obstacle–literature–reattack cycles. It does
not count retrieval, algebra review, finite testing, writing, or publication as
additional cycles. Its proofs are finite-kernel or measure-theoretic
**PROVED-DRAFT** results. The original Wilson application still needs an
actual mesoscopic row-loss reservoir and an actual transport certificate.
No physical mass gap, complete source coverage, independent external review,
Lean verification, or interacting Wilson Gibbs experiment is claimed.

During this work a separate ETD31 packet,
`ETD31-ACTUAL-LONG-HOLONOMY-TRANSPORT.md`, appeared at concurrent HEAD
0329d83a. Its long bare-loop Haarization is credited to that packet. This
chain is therefore called ETD31B. Section 8 gives a narrow compatibility
review; it adds zero cycles.

## 1. Actual-law contract and notation

Fix the genuine outer variables and an admitted positive external source.
The source is supported outside both private seams and explicitly
independent of the target label \(m=t_{23}\). At fixed other label \(k\), the
target prior is equal. Keep the actual weights of all \(k\), all original
Wilson factors, all conditional messages, and the actual outer law. This is
the ETD28–30 source contract. A bounded propagated parity marker below is
not permission to remove an arbitrary physical insertion.

Let \(\pi_X,\pi_Y\) be the **actual** one-slice marginals and let
\(q(x,y)\pi_X(dx)\pi_Y(dy)\) be their actual joint law. Thus \(q\) is
bistochastic relative to these marginals. Set

\[
 Qf(x)=\int q(x,y)f(y)\,\pi_Y(dy),\qquad
 Tf(x)=\int q(x,y)\xi(x,y)f(y)\,\pi_Y(dy),
 \qquad |\xi|\leq1.
\]

The even and signed two-route kernels on \(L^2(\pi_Y)\) are

\[
 D=Q^*Q,\qquad B=T^*T,\qquad C(y,z)=|B(y,z)|,
 \qquad d(y)=1-\int C(y,z)\,\pi_Y(dz).
\]

Here \(D\) is a symmetric Markov kernel, \(B\) is a positive semidefinite
operator, and \(0\leq C\leq D\) pointwise. The kernel \(C\) need not be a
positive semidefinite operator. All integrals below use the same actual
\(\pi=\pi_Y\). No comparison marginal is introduced.

For real \(f\), put \(g=|f|\), \(m=\|f\|_2^2\), and

\[
 L_C(g)=m-\langle g,Cg\rangle,\qquad
 \mathcal E_D(g,g)=\frac12\iint D(y,z)(g(y)-g(z))^2\,d\pi(y)d\pi(z).
\]

Three elementary inequalities will be used:

\[
 m-\|Tf\|_2^2\geq L_C(g),\qquad
 \mathcal E_D(g,g)\leq L_C(g),\qquad
 \int d\,g^2\,d\pi\leq L_C(g).                         \tag{1.1}
\]

The first is the triangle inequality for \(B\). For the second,
\(\langle g,Dg\rangle\geq\langle g,Cg\rangle\), since \(g\geq0\).
For the third, expand
\[
 L_C(g)=\frac12\iint C(y,z)(g(y)-g(z))^2\,d\pi(y)d\pi(z)
          +\int d\,g^2\,d\pi.
\]
These are inherited elementary ingredients, not separately counted results.

ETD30 R6 uses only the distribution of a lower estimate \(0\leq\ell\leq d\).
Its bound can be zero when a bounded source fits inside low-loss rows.
The new question is whether actual transport between rows can move that
source towards rows where loss is already certified.

## 2. Cycle 1 — actual killed paths transport a row reserve

**Obstacle.** A one-step quantile discards the location of the low-loss rows
in the actual kernel \(D\). It cannot distinguish an isolated low-loss trap
from a row one actual transition away from a killing reservoir.

**Primary-source distillation.** The hitting-set and killed-chain
variational formulations in Aldous–Fill [S3] and the restricted-set
viewpoint of Goel–Montenegro–Tetali [S1] suggest retaining reachability.
We do not import a mixing theorem or assume a global spectral gap.

### 2.1 Exact multi-step reserve

For an integer \(k\geq1\), define
\[
 h_k=1-C^k1.
\]
Then, for every \(f\in L^2(\pi)\),
\[
 \boxed{\quad
 \|Tf\|_2^2
 \leq m^{1-1/k}\left(m-\int h_k|f|^2\,d\pi\right)^{1/k}
 \leq m-\frac1k\int h_k|f|^2\,d\pi .
 \quad}                                                     \tag{2.1}
\]
For \(m=0\) the assertion is immediate. For \(m>0\), apply Jensen to the
spectral probability measure of the positive operator \(B\):
\[
 \langle f,Bf\rangle^k
 \leq m^{k-1}\langle f,B^kf\rangle.
\]
Pointwise domination gives \(|B^k|\leq C^k\). Symmetry and
\(2g(y)g(z)\leq g(y)^2+g(z)^2\) give
\[
 \langle f,B^kf\rangle
 \leq\langle g,C^kg\rangle
 \leq\int g^2C^k1\,d\pi.
\]
The final inequality in (2.1) is concavity of the \(k\)-th root.

Suppose \(d\geq\alpha\) on a measurable set \(A\), where \(0\leq\alpha\leq1\).
Let \(Y_t\) be the genuine \(D\)-chain and
\(\tau_A=\inf\{t\geq0:Y_t\in A\}\). Then
\[
 \boxed{\quad h_k(y)\geq
 \alpha\,\mathbb P_y^D(\tau_A\leq k-1).\quad}                 \tag{2.2}
\]

To prove this, run a \(D\)-path, and on each proposed edge \(y\to z\)
retain the path with probability \(C(y,z)/D(y,z)\). A zero-\(D\) edge is
irrelevant. Until killing, the retained transition kernel is exactly
\(C\); its survival probability for \(k\) steps is \(C^k1(y)\).
If \(A\) is reached by time \(k-1\), either killing has already occurred,
or the next step has conditional killing probability \(d(Y_{\tau_A})\geq
\alpha\). The strong Markov property is applied to the original \(D\)
path; no independent-boundary assumption is used. This proves (2.2).

Consequently, if
\[
 \pi\{y:\mathbb P_y^D(\tau_A\leq k-1)<p\}\leq r,
 \qquad |f|\leq1,
\]
then
\[
 \boxed{\quad
 \|Tf\|_2^2\leq m-\frac{\alpha p}{k}(m-r)_+ .
 \quad}                                                     \tag{2.3}
\]
This permits a small reservoir \(A\) with large actual reachability.
It does not require loss on most rows at time zero.

### 2.2 A real improvement over the one-step quantile

Consider two \(X\)-states of mass \(1/2\), three \(Y\)-states of masses
\((1/4,1/2,1/4)\), and conditional transition matrix
\[
 Q_0=\begin{pmatrix}1/2&1/2&0\\0&1/2&1/2\end{pmatrix}.
\]
Let \(T=Q_0\operatorname{diag}(1,1,0)\). Then \(C=B\), the row-loss
vector is \(d=(0,1/4,1)\), and
\[
 h_2=(1/8,3/8,1).
\]
At source mass \(m=1/4\), the original row quantile gives no reserve.
The quantile of \(h_2/2\) gives reserve \(1/64\). This is a gain from
actual transport, rather than a renamed one-step loss.

The checker uses a strictly positive version: replace the joint law by
\((1-\varepsilon)J_0+\varepsilon\pi_X\otimes\pi_Y\), and replace the first
two amplitudes by \(1-\varepsilon\), with
\(\varepsilon=10^{-4}\). All colored factors are then strictly positive.
The transported quantile reserve remains more than 100 times the
one-step reserve. Exact rational arithmetic verifies this comparison.

### 2.3 A tempting replacement that fails

One must not replace \(C\) by the row-thinned kernel
\((1-d(y))D(y,z)\). The two kernels have the same row masses but can have
different conditional destinations.

Take uniform two-state marginals,
\[
 Q=\begin{pmatrix}19/20&1/20\\1/20&19/20\end{pmatrix},
 \qquad T=\operatorname{diag}(9/10,0).
\]
This is a strictly positive admissible colored model, since
\(|T_{ij}|<Q_{ij}\). Here \(D=Q^2\) and
\(C=\operatorname{diag}(81/100,0)\). From the first state,
\[
 C^21=\frac{6561}{10000},
 \qquad
 \bigl[\operatorname{diag}(1-d)D\bigr]^21
       =\frac{1187541}{2000000}
       <\frac{6561}{10000}.
\]
Thus repeated independent row killing would overestimate actual loss.
Equations (2.1)–(2.2) use the actual \(C\) and an explicit coupling.

**Return.** There is a quantitative transport-based extension of ETD30 R6.
Its new unpaid input is genuine \(D\)-hitting of a certified loss set.
It neither assumes nor supplies a uniform full-spectrum gap.

## 3. Cycle 2 — an explicit grounded flow pays bounded-source contraction

**Obstacle.** The useful set \(A\) may be irregular, and a uniform finite-time
hitting estimate may be more expensive than an average transport estimate.
Normalizing rare starting sets can accidentally reintroduce a full
relaxation-time requirement.

**Primary-source distillation.** Doyle–Snell's current-energy and Thomson
principle [S2] and Aldous–Fill's set-hitting formulations [S3] suggest a
distributed current, with a ground attached only where loss is proved.
Hermon's large-set hitting theorem [S5] is a scope check: maximizing over
all large sets with conditional normalization would recover relaxation
time. We do not take that maximum.

### 3.1 A finite-energy certificate on the actual state space

Choose \(0\leq\ell\leq d\) and a measurable source set \(S\).
Let \(j(y,z)=-j(z,y)\) and \(j_0(y)\) obey
\[
 \int j(y,z)\,d\pi(z)+j_0(y)=1_S(y).                         \tag{3.1}
\]
Define the current energy
\[
 R_S=
 \frac12\iint\frac{j(y,z)^2}{D(y,z)}\,d\pi(y)d\pi(z)
 +\int\frac{j_0(y)^2}{\ell(y)}\,d\pi(y).                     \tag{3.2}
\]
The convention is \(0/0=0\); a nonzero numerator over zero has infinite
energy. The certificate is useful only when \(0<R_S<\infty\); take
\(\pi(S)>0\). A null source set gives only the trivial contraction.
It is a condition on the actual conductance and actual loss, not a
replacement Markov chain.

For every nonnegative \(g\),
\[
 \begin{aligned}
 \int_S g\,d\pi
 &=\frac12\iint j(y,z)(g(y)-g(z))\,d\pi(y)d\pi(z)
   +\int j_0g\,d\pi,\\
 \left(\int_S g\,d\pi\right)^2
 &\leq R_S\left[\mathcal E_D(g,g)+\int\ell g^2\,d\pi\right]
 \leq2R_SL_C(g).                                         \tag{3.3}
 \end{aligned}
\]
The first equality is antisymmetry and (3.1); the second is weighted
Cauchy–Schwarz; the last is (1.1).

If \(0\leq g\leq1\), \(m=\int g^2\,d\pi\), and \(r=\pi(S^c)\), then
\(\int_Sg\,d\pi\geq\int_Sg^2\,d\pi\geq(m-r)_+\).
We obtain the main certificate:
\[
 \boxed{\quad
 \|Tf\|_2^2\leq m-\frac{(m-r)_+^2}{2R_S},
 \qquad |f|\leq1.
 \quad}                                                     \tag{3.4}
\]
No minimization is necessary to use (3.4): any explicitly constructed
current satisfying (3.1) gives a valid upper bound on \(R_S\).

In a finite irreducible space with a nonempty ground, the optimal current
has the useful characterization
\[
 H=I-D+\operatorname{diag}\ell,\quad
 u=H^{-1}1_S,\quad
 j(y,z)=D(y,z)(u(y)-u(z)),\quad j_0=\ell u,
\]
and
\[
 R_S^{\min}=\langle1_S,H^{-1}1_S\rangle_\pi.                 \tag{3.5}
\]
This follows directly by the same integration by parts: the displayed
current is feasible and attains equality in the current-energy
variational problem. Equation (3.5) is not permission to declare a
resolvent bounded without a witness or estimate.

### 3.2 Propagation without a uniform even gap

Consider the actual nonstationary band sequence, with exactly compatible
actual marginals. Conditional on its actual outer configuration, the
propagated parity marker stays bounded because
\(|Tf|\leq Q|f|\leq1\).

Suppose each selected step has a certificate with \(\pi(S_i^c)\leq r<1\).
Increase its resistance, if necessary, to
\(\overline R_i=\max(R_{S_i},1-r)\). The map
\[
 F_i(m)=m-\frac{(m-r)_+^2}{2\overline R_i}
\]
is nondecreasing on \([0,1]\), so it can safely propagate upper bounds.
Writing \(e=(m-r)_+\), and using
\[
 \frac1{e-e^2/(2\overline R_i)}
 \geq\frac1e+\frac1{2\overline R_i},
\]
gives, from terminal mass at most one,
\[
 \boxed{\quad
 m_0\leq r+
 \frac{1-r}{1+(1-r)\sum_i(2\overline R_i)^{-1}} .
 \quad}                                                     \tag{3.6}
\]
If \(e=0\) at a step, retain the zero upper envelope thereafter and do
not divide by \(e\). Equivalently, the reciprocal argument is used only
while \(e>0\), with its final bound extended continuously at zero.

If \(S\) is the full space, any finite feasible current already satisfies
\(R_S\geq1/\int\ell\,d\pi\geq1\), by testing (3.3) before its last
inequality at \(g=1\). No inflation is then needed.

On a good outer event of actual probability at least \(1-\varepsilon\),
suppose the sum in (3.6) is at least \(K\). Cauchy–Schwarz at the scalar
endpoint and the actual outer average yield
\[
 |b|\leq\varepsilon+(1-\varepsilon)
 \sqrt{\,r+\frac{1-r}{1+(1-r)K}\,}.                         \tag{3.7}
\]
No independence of the different bands or their boundaries is assumed.

### 3.3 Why this is weaker than a full spectral-gap hypothesis

The following strictly positive family is an exact scope test. Put
\[
 p=\varepsilon^2,\quad\pi=(p,1-p),\quad
 Q=(1-\varepsilon)I+\varepsilon\Pi,\quad
 \kappa=2\varepsilon-\varepsilon^2,\quad
 D=(1-\kappa)I+\kappa\Pi ,
\]
where every row of \(\Pi\) is \(\pi\). Let
\[
 a=1-\varepsilon^2,\qquad
 T=Q\operatorname{diag}(a,0),\qquad \ell=(0,1).
\]
All \(|\xi|<1\), and \(C=B=\operatorname{diag}(a^2D_{00},0)\).
Thus \(\ell\leq d\). The even gap is \(\kappa\to0\), while
\(\|T\|^2=a^2D_{00}\to1\).

Nevertheless the full-space distributed grounded resistance is
\[
 \boxed{\quad R_\pi=\frac{1+p/\kappa}{1-p}\longrightarrow1.\quad} \tag{3.8}
\]
Indeed \(Hu=1\) is solved by
\[
 u_1=\frac1{1-p},\qquad
 u_0=u_1+\frac1{\kappa(1-p)},
\]
and \(\langle1,u\rangle_\pi\) is (3.8).
The trap has a very large pointwise potential, but its actual mass is
\(\varepsilon^2\). A normalized trap vector has supremum norm
\(1/\varepsilon\) and is outside the bounded-marker contract.

For the bounded trap indicator, \(m=p\) and the true loss is
\(p(1-a^2D_{00})\); the certified loss \(p^2/(2R_\pi)\) is smaller and
valid. Six exact rational instances verify the identities. This
demonstrates that a bounded distributed resistance does not secretly
assume a cutoff-uniform even or odd operator gap.

**Return.** A concrete current, rather than a full Poincare inequality,
can pay cumulative bounded-marker contraction. An actual Wilson current
with controlled energy is still required.

## 4. Cycle 3 — coarse averages can hide traps; exact balanced lifting repairs them

**Obstacle.** A proposed practical implementation is to partition rows
into a few geometric bins and compute an averaged coarse conductance.
This can miss slow fine states inside a well-connected bin.

**Primary-source distillation.** Jerrum–Son–Tetali–Vigoda [S4] explicitly
retain restrictions and comparisons of transition-conditioned marginals
in their decomposition analysis. Their discussion of fractional matching
motivates paying the fine marginals rather than just cell averages.
The following counterexample and current lift are proved here directly.

### 4.1 A bounded-source counterexample to averaging

Take four states with uniform \(\pi\), and
\[
 Q_0=\operatorname{diag}(1,J_3),\qquad
 Q_\varepsilon=(1-\varepsilon)Q_0+\varepsilon J_4,
\]
where \(J_n\) has every entry \(1/n\). Put
\[
 D=Q_\varepsilon^2,\quad
 T=Q_\varepsilon\operatorname{diag}
 (1-\varepsilon^2,1-\varepsilon^2,0,0),\quad
 \ell=(0,0,1,1).
\]
For every \(\varepsilon>0\) the colored kernel is strictly positive and
\(\ell\leq d\). Partition into \(A=\{0,1\}\), \(B=\{2,3\}\).
As \(\varepsilon\to0\), the averaged coarse chain and ground converge to
\[
 \overline D=\begin{pmatrix}2/3&1/3\\1/3&2/3\end{pmatrix},
 \qquad\overline\pi=(1/2,1/2),\qquad\overline\ell=(0,1).
\]
Their full-source grounded resistance is \(7/2\).

But the actual bounded source \(f=1_{\{0\}}\), of mass \(1/4\), has loss
tending to zero. Naively inserting the coarse resistance in (3.4)
would assert a loss of at least \(1/112\). At
\(\varepsilon=10^{-5}\), the actual loss is approximately
\(3.75003\times10^{-6}\), while the false coarse lower bound is
\(8.92861\times10^{-3}\).

This is not a rare-source normalization issue: the missed source has
fixed mass \(1/4\) and is bounded by one.

### 4.2 A sufficient fine-marginal certificate

Let \(\{A_a\}\) be a finite measurable partition, with masses
\(p_a=\pi(A_a)>0\) and exact conditional probabilities
\(\mu_a=\pi(\,\cdot\,|A_a)\).
For each used edge \(a\leftrightarrow b\), supply a probability coupling
\(J_{ab}\) of \(\mu_a,\mu_b\), with \(J_{ba}=J_{ab}^{\mathsf T}\), and a
capacity \(\kappa_{ab}>0\) such that, as measures,
\[
 \boxed{\quad
 \kappa_{ab}J_{ab}(dy,dz)
 \leq D(y,z)\pi(dy)\pi(dz)\big|_{A_a\times A_b}.
 \quad}                                                     \tag{4.1}
\]
For a ground cell require a pointwise bound
\(\ell\geq\alpha_a>0\) on \(A_a\), and set
\(\kappa_{a0}=\alpha_ap_a\).

Let \(S\) be a union of cells. Choose coarse antisymmetric currents
\(F_{ab}\) and ground currents \(F_{a0}\) satisfying
\[
 \sum_bF_{ab}+F_{a0}=p_a1_{\{A_a\subset S\}}.                \tag{4.2}
\]
Lift the edge current as the signed measure \(F_{ab}J_{ab}\), and the
ground current as \(F_{a0}\mu_a\). Because the coupling marginals are
exactly \(\mu_a,\mu_b\), the lifted divergence is exactly
\(1_S\,d\pi\), not merely correct on average in each cell.

The energy of the lift is bounded by
\[
 \boxed{\quad
 R_S\leq
 \sum_{a<b}\frac{F_{ab}^2}{\kappa_{ab}}
 +\sum_a\frac{F_{a0}^2}{\kappa_{a0}}.
 \quad}                                                     \tag{4.3}
\]
Indeed, if \(c\geq\kappa J\), then
\[
 \int\left(\frac{d(FJ)}{dc}\right)^2dc
 \leq\frac{F^2}{\kappa}\int dJ=\frac{F^2}{\kappa}.
\]
For the ground use \(\ell\,d\pi\geq\alpha_ap_a\,d\mu_a\).
Disjoint cell rectangles make the energies add. Equations (4.1)–(4.3)
are valid for continuous state spaces as measure inequalities.

**Return.** A small network may certify the actual flow, but only after
its currents are lifted with true conditional marginals and actual
conductance domination. Ordinary coarse cell averages do not suffice.

## 5. Cycle 4 — capacitated matching pays couplings without a global density minimum

**Obstacle.** The repair (4.1) still asks for a coupling. The easiest
choice, \(\mu_a\otimes\mu_b\), can have negligible capacity because of a
few poorly connected pairs, even when balanced transport is plentiful.
This is a new obstruction to implementing the preceding result.

**Primary-source distillation.** Ford–Fulkerson's minimal-cut theorem
[S7], read in its original proof, converts an edge-capacity problem into
verifiable cut conditions. This is an application of that theorem, not a
new max-flow theorem.

### 5.1 Exact finite criterion

Let \(\mu_i,\nu_j\) be probability vectors and let \(c_{ij}\geq0\)
be verified capacities. A coupling \(J\) with those marginals and
\(\kappa J_{ij}\leq c_{ij}\) exists if and only if
\[
 \boxed{\quad
 c(U,V)\geq
 \kappa\,[\mu(U)+\nu(V)-1]_+
 \quad\hbox{for every }U,V.
 \quad}                                                     \tag{5.1}
\]
Consequently the largest possible capacity is
\[
 \boxed{\quad
 \kappa_*=
 \min_{\mu(U)+\nu(V)>1}
 \frac{c(U,V)}{\mu(U)+\nu(V)-1}.
 \quad}                                                     \tag{5.2}
\]

Necessity follows from the marginals:
\(J(U,V)\geq\mu(U)+\nu(V)-1\).
For sufficiency, join a source to row \(i\) with capacity
\(\kappa\mu_i\), join row \(i\) to column \(j\) with capacity \(c_{ij}\),
and join column \(j\) to a sink with capacity \(\kappa\nu_j\).
A cut whose source side contains rows \(U\) and columns \(V^c\) has
capacity
\[
 \kappa(1-\mu(U))+c(U,V)+\kappa(1-\nu(V)).
\]
It is at least \(\kappa\) exactly when (5.1) holds. The finite max-flow
min-cut conclusion gives a flow of value \(\kappa\), saturating every
source and sink edge; divide the middle flow by \(\kappa\).

For completeness, the finite real-capacity flow conclusion needs no
integrality assumption: a maximum exists in the compact flow polytope.
If its residual graph had a source-to-sink path, it could be augmented.
Otherwise the vertices reachable from the source give a cut saturated
in the forward direction and carrying no residual reverse flow, whose
capacity equals the flow value.

### 5.2 Why this can beat a Doeblin minimum

Take three states on each side, uniform marginals, and capacities
\[
 c_{ij}=\frac1{30}1_{\{i=j\}}.
\]
The pointwise product minorant is zero, but the diagonal probability
coupling has \(\kappa_*=1/10\).
With strictly positive capacities
\[
 c_{ij}=\frac1{30}1_{\{i=j\}}+
 \varepsilon\mu_i\nu_j,
\]
the product minorant is only \(\varepsilon\), while a balanced coupling
has capacity \(1/10+\varepsilon\).
Thus capacity can be paid by matching alternative routes rather than by
requiring every pair to communicate equally well.

The checker compares the exact rational cut minimum against an independent
linear program on 64 finite capacity systems, enumerating 2,661
positive-excess cuts. It reconstructs coupling marginals in all 52
positive-capacity systems.

### 5.3 What is required in the continuous Wilson problem

Equation (5.1) cannot be applied to arbitrary empirical cell averages and
then declared a fine-space witness; Section 4.1 already disproves that
shortcut.

One sufficient implementation is to subdivide each of the two cells into
\(A_i,B_j\), use their exact conditional measures \(\mu_i,\nu_j\), and
prove an actual submeasure bound
\[
 D(y,z)\pi(dy)\pi(dz)\big|_{A\times B}
 \ \geq\ \sum_{i,j}c_{ij}\,\mu_i(dy)\nu_j(dz).               \tag{5.3}
\]
Apply (5.1) with target masses
\(\mu(A_i)=\pi(A_i)/\pi(A)\) and
\(\nu(B_j)=\pi(B_j)/\pi(B)\).
If the finite transport is \(F_{ij}\), then
\[
 J=\frac1\kappa\sum_{i,j}F_{ij}\,\mu_i\otimes\nu_j
\]
has the exact required fine marginals and satisfies (4.1).
Only the rectangles used by the verified lower submeasure need a
positive density bound. Alternatively one can construct a
measure-valued coupling directly.

**Return.** There is a constructive cut/capacity criterion for the
balanced couplings needed in Cycle 3. The open physical input becomes a
specific actual-conductance submeasure estimate such as (5.3), not a
global pointwise Doeblin constant or an assumed global spectral gap.

## 6. Cycle 5 — local noncommutation does not by itself pay center-sensitive loss

**Obstacle.** The concurrent root chain establishes genuine local Wilson
noncommutation and angular Gram-response occupation. It is tempting to
treat the plentiful local events as the ground set needed above.
The target ground, however, concerns the actual center-sensitive two-route
posterior, not just a local curvature statistic.

**Primary-source distillation.** The flux-sector construction in
von Smekal–de Forcrand [S6] distinguishes partition-function sector data
from local gauge-invariant observables. This motivates a direct
independence counterexample and then a return to ETD30's actual
short-band obstruction. No numerical confinement claim from that source
is used.

### 6.1 A continuous Haar counterexample to a free bridge

For independent Haar \(A,B\in SU(2)\), define
\[
 N=1-\tfrac12\operatorname{Tr}[A,B]
   =2|\operatorname{Im}A\times\operatorname{Im}B|^2.
\]
The moments are exactly
\[
 \mathbb EN=\frac34,\qquad
 \mathbb EN^2=\frac56.
\]
One derivation uses
\(\mathbb E|\operatorname{Im}A|^2=3/4\),
\(\mathbb E|\operatorname{Im}A|^4=5/8\), and independent uniform
directions in \(S^2\), whose squared sine has first and second moments
\(2/3\) and \(8/15\). Paley–Zygmund gives
\[
 \mathbb P(N\geq3/8)\geq\frac{27}{160}.                     \tag{6.1}
\]

Now tensor this continuous Haar factor with a center channel having
\(q=1\), \(\xi=t\), \(0<t<1\). All colored factors remain positive.
Its row loss is
\[
 d=1-t^2\longrightarrow0,
\]
while (6.1) remains unchanged. Both \(A\mapsto-A\) and \(B\mapsto-B\)
leave \(N\) unchanged.

This is an abstract positive product model, **not** a construction of the
original interacting Wilson law. Its purpose is logically precise:
local noncommutation moments or occupation alone cannot imply a
nonvanishing center-sensitive row loss. Some additional joint
center-posterior/geometry relation is essential. Center invariance alone
does not forbid such a relation in the genuine Wilson model.

The same logical issue remains for a positive local angular response.
Removing the radial response does not turn the remaining nonnegative
one-point response into a signed cumulant estimate or a two-route
parity-disagreement estimate. The root chain's local moment proofs and
their review are not counted again here.

### 6.2 An actual short-band obstruction to a polynomial bridge

Under precisely ETD30 R5's inherited ETD11 hypotheses and its unweighted
actual common law,
\[
 w^2\leq\frac{\beta}{512\log\beta}
 \quad\Longrightarrow\quad
 \overline\delta
 \leq\exp[-(19/8-o(1))M\log\beta].                         \tag{6.2}
\]
This inherited statement is conditional on its joint-tail input; it has
not been independently re-proved in this chain.

Suppose one tried to prove, on those same actual rows and posterior
fibers,
\[
 d(y)\geq a_\beta\,\mathbb P(G\mid y),
\]
where \(G\) is a local noncommutation event with actual mass at least
\(p_0>0\), and \(a_\beta\) is only polynomially small. Averaging would give
\(\overline\delta\geq a_\beta p_0\), contradicting (6.2) in its stated
refinement regime.

The phrase “same actual rows and posterior fibers” is essential. A local
Wilson expectation is not automatically an expectation under the
doubled-route law \(D\,\pi\otimes\pi\). If the laws have not been matched,
the proposed implication has failed even before applying (6.2).

This rules out a simple uniform polynomial conversion on those UV-scale
bands. It says nothing against a mesoscopic conversion outside the
short-band regime, a transport that moves the projected endpoints, or
genuine signed cancellation across distinct quotient points.

**Return.** The local non-Abelian input is real but cannot be inserted as
ground conductance for free. The next bridge must jointly control the
actual center-posterior loss and actual row transport at mesoscopic
scale. This obstruction is counted in this chain only, not again by the
root local-moment chain.

## 7. Concrete Wilson entry points and remaining payments

For an actual mesoscopic Wilson band, the following objects would make
the new criteria operational:

1. A row lower estimate \(\ell\leq d\) under the true two-route law. ETD30
   supplies exact candidates from signed ghost events, actual relative
   min-cut, overlap, or signed entropy. Their useful size remains unpaid.
2. Either actual \(D\)-hitting of a loss set as in (2.2), or an explicit
   actual finite-energy grounded current as in (3.1)–(3.2).
3. For a coarse current, exact conditional-marginal couplings dominated
   by the actual conductance. The finite cut test helps construct them
   once genuine submeasure estimates are available.
4. Enough cumulative reserve on an event of high probability under the
   actual outer law, with every admitted source and label weight
   preserved.

These are measurable probability/transport targets, with finite
witnesses when an appropriate coarse decomposition is available.
They do not assert that physical Wilson dynamics already satisfies
them. Auxiliary \(D\)-time is a two-route bookkeeping time, not physical
transfer-matrix time. Spatial extension, full source coverage, neutral
and electric spectral matching, and the continuum mass-gap argument
remain open.

The flow and hitting statements are group-blind. A successful SU(2)
application must use an actual non-Abelian estimate to pay their input;
mere availability of these functional inequalities distinguishes neither
SU(2) from U(1) nor a confining from a nonconfining phase.

## 8. Scoped compatibility review of concurrent ETD31

The concurrent packet's R1/R2 integrates original selected links with at
most one selected link per plaquette. Under its source contract, those
conditional link laws factor exactly, and its all-representation
convolution bound supplies a uniform density envelope for selected long
bare holonomies. Mixing over a coarser \(R_0=R_0(R)\) at fixed \(m\)
preserves that normalized conditional envelope and retains the actual
scalar \(Z_m(R)\). This is consistent with the present actual-law
contract.

It does not, by itself, bound the actual two-route conductance
\(D=Q^*Q\), its fine conditional fibers, or the row loss \(d\).
A potential use in Section 4 is to prove a conditional submeasure
comparison for some factors of a coupling witness. The remaining factors,
messages, class masses, and exact conditional marginals must still be
paid. One may not substitute an independent Haar law for \(q\) or for its
outer law. This scope review claims no audit of the concurrent packet's
full decoder argument and contributes zero research cycles.

## 9. Executed verification and reproducibility

Run:

```bash
OPENBLAS_NUM_THREADS=1 python checks.py
```

The script writes `CHECKS.json` and prints the same report. The saved
`CHECKS.log` is stdout from the final successful run. Tests use fixed
seeds. In the finite code, a matrix \(D_{ij}\) denotes the Markov
transition \(D(i,j)\pi_j\), so its adjoint is weighted by the actual
marginal; it is not silently replaced by an unweighted transpose.

The executed checks comprise:

- 60 exact rational positive kernels and 720 source/power cases for the
  killed-path and hitting inequalities; exact row-thinning failure and
  strictly positive transport-improvement examples.
- 600 floating finite-source grounded-flow checks, including divergence,
  energy, the two-term form comparison, and the bounded-source inequality.
- 40 balanced coarse-flow lifts on actual finite positive kernels;
  maximal divergence error \(2.78\times10^{-16}\), and all fine energies
  below their coarse upper bounds; the explicit coarse-average failure.
- 64 finite capacitated transport problems, 2,661 exact rational cut
  evaluations, and independent floating linear programs; maximal
  cut/LP difference \(1.11\times10^{-16}\), maximal reconstructed marginal
  error \(1.67\times10^{-16}\).
- Six exact rare-trap families and four exact center-channel parameter
  choices with the continuous Haar moments evaluated algebraically.

All final assertions pass. The additional matching code initially had
an unclosed parenthesis; it was corrected before the final successful
run. This was a syntax error, not an altered mathematical tolerance or a
discarded failing counterexample. Numerical residuals are ordinary
floating diagnostics, not interval certificates.

`SOURCES.json` records actual primary-source scope and SciSpace discovery.
`EVENT-LEDGER.json` records five genuine cycles and excludes ancillary
review/test/write events from the count. `SHA256SUMS` identifies the
final artifact bytes. No repository files outside this directory were
edited by this chain.

## References and read scope

**[S1]** S. Goel, R. Montenegro, P. Tetali, “Mixing Time Bounds via the
Spectral Profile.” [Primary preprint](https://arxiv.org/pdf/math/0505690).
Read introduction and the Dirichlet/restricted-set/spectral-profile
definitions. Used as methodological guidance; no unchecked quantitative
theorem is transplanted.

**[S2]** P. G. Doyle, J. L. Snell, “Random Walks and Electric Networks.”
[Primary author text](https://arxiv.org/pdf/math/0001057).
Read current-energy integration by parts and Thomson's principle,
including its proof around printed pages 48–50. The distributed
grounded-current inequality here is derived explicitly.

**[S3]** D. Aldous, J. A. Fill, “Reversible Markov Chains and Random Walks
on Graphs,” [Chapter 3.6](https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch3.S6.html)
and [Chapter 3.7](https://www.stat.berkeley.edu/~aldous/RWG/Book_Ralph/Ch3.S7.html).
Read the variational, set-hitting, and Thomson formulations, including
Theorem 3.36 and Proposition 3.39.

**[S4]** M. Jerrum, J.-B. Son, P. Tetali, E. Vigoda, “Elementary bounds
on Poincare and log-Sobolev constants for decomposable Markov chains,”
Annals of Applied Probability 14 (2004), 1741–1765.
[Primary preprint](https://arxiv.org/pdf/math/0503537),
DOI [10.1214/105051604000000639](https://doi.org/10.1214/105051604000000639).
Read Theorem 1, the conditional-marginal comparison near equation (18),
Corollaries 2–3, and the fractional-matching discussion.

**[S5]** J. Hermon, “Relaxation times are stationary hitting times of
large sets.” [Primary preprint](https://arxiv.org/pdf/2304.05878).
Read Theorem 1.1 and its scope. Used to avoid silently replacing a fixed
distributed reservoir problem by the maximum over normalized
large-set hitting problems.

**[S6]** L. von Smekal, P. de Forcrand, “Electric flux sectors and
confinement.” [Primary preprint](https://arxiv.org/pdf/hep-lat/0209149).
Read the opening section and center/twist sector construction.
No confinement claim or numerical result is used as a premise.

**[S7]** L. R. Ford Jr., D. R. Fulkerson, “Maximal Flow Through a
Network,” Canadian Journal of Mathematics 8 (1956), 399–404.
[Primary publisher PDF](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/5D6E55D3B06C4F7B1043BC1D82D40764/S0008414X00036890a.pdf/maximal_flow_through_a_network.pdf),
DOI [10.4153/CJM-1956-045-5](https://doi.org/10.4153/CJM-1956-045-5).
Read Section 1 and its complete minimal-cut proof. The capacitated
coupling criterion is a direct finite-network application.
