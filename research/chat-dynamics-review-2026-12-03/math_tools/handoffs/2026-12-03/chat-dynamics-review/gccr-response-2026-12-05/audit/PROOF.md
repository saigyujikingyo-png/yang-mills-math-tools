# Independent audit of COL-66–68 and a stable finite contact certificate

Audited the GCCR packet pinned at repository commit **59fbc6175f796068b8698b4bf366f91171bc10e8**. The main original-law omission, target-energy Schur, and powered probability comparisons pass. Two additions below improve the omitted tail and give an explicit finite-moment error budget without recursively inferring noisy return coefficients. They do not verify a weak-coupling Wilson retained margin.

## P0. Original-law orbit-cell omission

**Kernel and physical space.** With probability Haar on links and at vertices, simultaneous local gauge action on both arguments preserves the raw electric pairing and the Wilson spatial factor. Its electric kernel is PSD by the nonnegative tensor-power expansion, and its gauge averaging is a commuting orthogonal projection. Integrating the second raw endpoint over its gauge orbit therefore gives the kernel of the same restricted transfer on the quotient with product Haar pushed forward. The kernel is strictly positive and continuous. The unique positive Perron vector of the raw transfer is invariant since the transfer commutes with the gauge averages. The normalized stationary transition has density relative to \(\pi=\psi^2m\)
\[
 p(x,y)=\frac{M(x)M(y)\bar K_\beta(x,y)}{\lambda_0\psi(x)\psi(y)}.
\]
This is symmetric, strictly positive, and Markov. Both ends' scalar factors cancel from the cross ratio. This construction covers the full centered invariant Hilbert space of the specified ordinary finite pure-gauge action. It does not project out gauge-invariant states in other sectors of a global symmetry of that action. External charges or independently imposed boundary sectors are outside that statement.

**Metric and cross ratios.** The compact vertex group acts isometrically on the sum of link chords. Taking the minimum distance between the two orbits is a metric on this quotient. Chord aligning one of the compared \(x\) configurations leaves \(\bar K_\beta\) invariant, and for every \(y\) the integrand ratio before integration is in \([e^{-\beta d_1},e^{\beta d_1}]\). The same bounds hold after averaging. Comparing this ratio at arbitrary outputs \(y,y'\) gives the stated \(2\beta\delta\) cross-ratio cap for a diameter-\(\delta\) cell. This is an actual Wilson argument with no assumed physical gap. A tree representative chooses the tree links to be identity and leaves \(2V+1\) non-tree \(SU(2)\) coordinates on an ordinary periodic spatial graph. This is sufficient for the orbit covering count. For chord radius \(r\le1/2\), the positive-hemisphere projection lifts the imaginary Euclidean ball of radius \(r/\sqrt2\) into that chord ball, giving normalized Haar mass at least \(2r^3/(3\pi\,2^{3/2})>r^3/48\). This justifies the disjoint-ball cardinality bound used by the packet. It does not imply a volume-uniform number of nontrivial labels or a coarse physical-scale cap.

**Two conditional channels.** Fix a positive-mass cell \(b\), and use the actual pair given \(X\in b\). For fixed \(x,x'\in b\), the forward conditional rows on the full \(Y\) retain the bounded cross ratio. For fixed \(y,y'\), the reverse rows on \(X\in b\) have the same cross ratios with the variables interchanged. Restriction to \(b\) and row normalizations cancel. If a normalized likelihood ratio takes values in \([l,u]\), with \(l\le1\le u\), its total variation excess is at most \((1-l)(u-1)/(u-l)\) by the secant inequality and its unit mean. Taking \(u/l\le e^\Delta\), the extremum occurs at \(l=e^{-\Delta/2}\) and \(u=e^{\Delta/2}\), with value \(\theta=\tanh(\Delta/4)\). Both conditional row-TV bounds therefore apply with the same \(\theta\).

**Variance and omitted operator.** On the two \(L^2\) spaces of the conditional pair, forward-to-output conditional expectation and reverse conditional expectation are adjoints and each contracts oscillation by \(\theta\). The round trip \(A^*A\) on centered input functions is self-adjoint positive. For bounded centered \(f\), its \(n\)-th power has supremum norm bounded by \(\theta^{2n}\operatorname{osc}f\); centering is preserved. The spectral moment estimate then excludes spectral measure above \(\theta^2\) for every bounded centered \(f\), and by density on that centered \(L^2\). In particular the retained variance after observing \(Y\) is at most \(\theta^2\) times the input centered variance. Integrating the complementary variance first over the cell and then over the true pair yields
\[
 (1-\theta^2)\,\mathbb E\operatorname{Var}(w(X)\mid B)
 \le \mathbb E\operatorname{Var}(w(X)\mid B,Y)
 \le \mathbb E\operatorname{Var}(w(X)\mid Y)
 =\langle w,(I-P^2)w\rangle .
\]
Here \(B=C(X)\) is deterministic and invariant. In the centered positive-mass label space with its true marginal weights, its adjoint pulls label functions back as \(Jf=f(C(X))\). It is exactly isometric and \(JQ\) is the orthogonal cell projection. Write \(O=I-JQ\). On its range the left-hand source variance is the whole source norm. Thus
\[
 \|PO\|\le\theta,\qquad
 O\preceq (1-\theta^2)^{-1}(I-P^2)
       \preceq 2(1-\theta^2)^{-1}(I-P).
\]
There is no analog of the independent window replicas from the prior randomized slab observation for this deterministic one-slice label. The two-time table for this \(Q P^j J\) is exactly the original stationary pair of label times. A finite thermal ring or an unenclosed simulation still does not certify that table.

## P1. Ordered return moments, pivots, and clocks

Let \(A=OPO\) on the omitted subspace, \(F=OPJ\), and \(K_j=QP^jJ\). The name \(A\) now denotes the omitted transfer, separate from the conditional channel used in P0. For \(\zeta>\theta\), \(D_\zeta=\zeta I-A\) is strictly positive. Completing the square in \(\zeta I-P\) gives the stated exact Schur complement \(S(\zeta)=\zeta I-K_1-F^*D_\zeta^{-1}F\). The positive derivative \(S'=I+F^*D_\zeta^{-2}F\) follows by differentiating with respect to the same spectral target. A nested parent pivot costs at least \(\zeta-\theta_{\rm parent}\) under the stated cap: in the minimizing description, every lift of a vector in the next omitted band lies in the original parent's omitted space, and its norm is at least the retained norm. Consecutive minimizations therefore give the direct Schur complement on that one fixed Hilbert space. Partition nesting at a fixed cutoff does not establish a pivot for a changed cutoff or for an enlarged parent cell.

Insert \(I=JQ+O\) between each pair of transfers. Reading return words from the **left endpoint** gives \(K_n=\sum_{j=1}^n B_j K_{n-j}\), \(B_1=K_1\), \(B_j=F^*A^{j-2}F\) for \(j\ge2\). Reading from the right gives the adjoint order in the sum; this does not justify reversing individual noncommuting products in a computation. Each \(B_j\succeq0\) follows from \(P\succeq0\). The first \(N\) omitted Neumann terms are \(j=2,\ldots,N+1\), leaving \(F^*(A/\zeta)^N D_\zeta^{-1}F\). Functional calculus gives the relative upper bound in (67.3).

In COL-68 each \(Q_j P_j^{m_j}J_j\) preserves the actual pushed-forward probability, the constant source, self-adjointness, positivity and the Markov property. It is generally a new operator. A power preserves an existing row cross-ratio cap for the same row pair because its new pointwise likelihood ratio is an average of the previous ratio against the denominator row continued by the common kernel. To average rows and columns, integrate the cross-multiplied inequality over the four actual conditional measures. This preserves a cap common to all original rows in a specified parent of a nested hierarchy. It supplies no sharper cap for genuinely large parents. Applying the prior proved spectral sandwich at each step gives \(1-\rho_{j+1}\le(m_j+C_j)(1-\rho_j)\). Since \(\prod(1+C_j/m_j)\le\exp(\sum C_j/m_j)\), the stated clock lower bound follows. A terminal contraction, bounded total clock and controlled cumulative projection price are all actual inputs for this comparison. It is not an identification of the pushed-forward powers with the original time evolution.

The separate reduced non-Abelian oscillator inequality also has the stated kinetic factors. For an ordered pair the transverse two-dimensional oscillator has bottom \(\sqrt{\kappa\nu/(d-1)}|x_i|\). Summing over the \(d-1\) partners per fixed \(i\) gives the displayed linear confinement, retaining half of the kinetic energy. Compact form embedding and the positive ground state concern this reduced Euclidean model. They do not establish a ground-subtracted inequality in the Wilson transfer.

## An omitted-channel bound specific to the fast norm

The proved \(\|PO\|\le\theta\) is stronger than separate bounds on \(A\) and \(F\). It gives
\[
 A^2+FF^*=OP^2O\preceq\theta^2 I .
 \tag{A}
\]
For any nonnegative continuous \(f\) on \([0,\theta]\), the two positive products of \(f(A)^{1/2}F\) imply
\[
 \|F^*f(A)F\|
 \le\sup_{0\le x\le\theta}(\theta^2-x^2)f(x).
\]
For the Neumann tail \(N\ge1\), choosing \(f(x)=(x/\zeta)^N/(\zeta-x)\) gives the new scalar bound
\[
 \boxed{\;
 0\preceq S_N-S \preceq
 \left(\frac{\theta}{\zeta}\right)^N
 \min\left(2\theta,\frac{2\theta^2}{(\zeta-\theta)(N+1)}\right)I .
 \;} \tag{B}
\]
Indeed \((\theta-x)/(\zeta-x)\le1\), and
\(\sup_{[0,\theta]}x^N(\theta-x)
 =\theta^{N+1}N^N/(N+1)^{N+1}\le\theta^{N+1}/(N+1)\).
Keep the inherited relative \(B_2\) bound as a separate option; neither Loewner bound requires entrywise minima. The scalar prefactor in (B) stays finite as the pivot margin shrinks. For the energy derivative one similarly gets the bound
\[
 0\preceq S'(\zeta)-I\preceq
       \frac{\theta^2}{\zeta^2-\theta^2}I
\]
by maximizing \((\theta^2-x^2)/(\zeta-x)^2\) at \(x=\theta^2/\zeta\).

## A contact-moment certificate without recursive return subtraction

For \(i\ge1\) use the actual trial operators \(U_i=OP^iJ\). Define the contact Gram
\[
 G_{ij}=U_i^*U_j=K_{i+j}-K_iK_j .
\]
Then \(U_1=F\), \(A U_i=U_{i+1}-U_1K_i\), and
\(H_{ij}=U_i^* D_\zeta U_j=\zeta G_{ij}-G_{i,j+1}+G_{i1}K_j\).
Let \(V=\sum_{i=1}^m U_iL_i\) for arbitrary retained-space matrices \(L_i\). They may come from an approximate or regularized finite solver. No independence between the choice of \(L_i\) and the measured table is needed once the table has a simultaneous deterministic enclosure. Set
\[
 \mathcal B=F^*V+V^*F-V^*D_\zeta V,\qquad
 \mathcal R=F-D_\zeta V .
\]
The exact residual identity and positive pivot give the enclosures
\[
 0\preceq F^*D_\zeta^{-1}F-\mathcal B
     =\mathcal R^* D_\zeta^{-1}\mathcal R
 \preceq(\zeta-\theta)^{-1}\mathcal R^*\mathcal R .
 \tag{C}
\]
Every form on the right uses original contacts through lag \(2m+2\). For example \(\mathcal R=\sum_{i=1}^{m+1}U_i R_i\), where the block coefficient list is \(e_1 I+\sum_i(e_{i+1}L_i-\zeta e_iL_i-e_1 K_iL_i)\) and \(e_i\) denotes injection at block \(i\). Then \(\mathcal R^*\mathcal R=R^*GR\). No return recursion, inverse of the contact Gram, or rank condition is necessary to certify a given trial.

### Explicit deterministic moment perturbation budget

Suppose a joint rigorous enclosure gives \(\|\widehat K_j-K_j\|\le\epsilon\) for each needed lag, \(0\le\epsilon\le1\) in the true probability-weighted label Hilbert norm. Use Hermitian representatives of the measured contacts; taking their Hermitian parts does not worsen this error. No PSD clipping is required. Put
\[
 g_\epsilon=3\epsilon+\epsilon^2,\qquad
 h_\epsilon=(\zeta+2+\epsilon)g_\epsilon+\epsilon,\qquad
 \ell=\sum_i\|L_i\|.
\]
The product perturbation bounds are \(\|\widehat G_{ij}-G_{ij}\|\le g_\epsilon\) and \(\|\widehat H_{ij}-H_{ij}\|\le h_\epsilon\), using \(\|K_j\|,\|G_{ij}\|\le1\). Thus \(\|\widehat{\mathcal B}-\mathcal B\|\le 2g_\epsilon\ell+h_\epsilon\ell^2\). Let \(\widehat R\) be the coefficient list using measured \(\widehat K_i\), \(q=\sum_i\|\widehat R_i\|\), and \(\widehat{\mathcal G}=\widehat R^*\widehat G\widehat R\). Since \(\|U_1\|\le\theta\), the actual residual differs from \(U\widehat R\) in norm by at most \(\theta\epsilon\ell\). Consequently, for any \(u>0\),
\[
 \mathcal R^*\mathcal R
 \preceq(1+u)(\widehat{\mathcal G}+g_\epsilon q^2 I)
       +(1+u^{-1})\theta^2\epsilon^2\ell^2 I.
 \tag{D}
\]
Combining (C)–(D) gives a lower enclosure for \(S(\zeta)\): from \(\zeta I-\widehat K_1-\widehat{\mathcal B}\) subtract \((\epsilon+2g_\epsilon\ell+h_\epsilon\ell^2)I\) and the upper bound in (D) divided by \(\zeta-\theta\). Certify this whole retained matrix PSD. The error is polynomial in the recorded trial coefficient norms, without a recursive amplification bound in the number of returns. Large trial coefficients can still consume the margin. The assumed input \(\epsilon\) is a joint operator bound in the correct label metric; these formulas do not derive it from samples, finite-circle data, or marginal estimates.

### Faster analytic trial at fixed pivot

For \(0<\theta<\zeta\) choose the real polynomial
\[
 r_m(x)=\frac{T_m(2x/\theta-1)}{T_m(2\zeta/\theta-1)},\qquad
 p_{m-1}(x)=\frac{1-r_m(x)}{\zeta-x}.
\]
It satisfies \(r_m(\zeta)=1\), so \(p_{m-1}\) is indeed a polynomial. The recurrence for \(AU_i\) puts the exact trial \(V=p_{m-1}(A)F\) in the preceding space. Its residual is \(r_m(A)F\). Consequently (C) bounds the actual error by
\[
 0\preceq F^*D_\zeta^{-1}F-\mathcal B
 \preceq
 \frac{B_2}{(\zeta-\theta)T_m(2\zeta/\theta-1)^2}
 \preceq
 \frac{4B_2}{\zeta-\theta}
 \left(\frac{\sqrt{\zeta}-\sqrt{\zeta-\theta}}
            {\sqrt{\zeta}+\sqrt{\zeta-\theta}}\right)^{2m}.
\]
The last ratio is strictly below \(\theta/\zeta\). At maximum contact lag \(2m+2\), the geometric base per lag is therefore smaller than the inherited Neumann bound's base. The residual enclosure remains valid for other trial coefficients, including approximations to this polynomial. This improves a controlled finite omitted charge. It supplies neither the unresolved retained positivity nor a feasible label-table size.

## Verification and scope

Run **python3 -I -B research_round15/audit/check.py** from the workspace to reproduce **CHECKS.json**. It replays the unmodified pinned Node suite, compares its archived output bytes and separately checks the new algebra with exact rational controls. The inherited 1,648 assertions and its 17 positive and 7 negative finite target decisions reproduce exactly. The inherited direct row-TV loop checks forward rows only, although its operator omission checks pass; the independent controls add direct reverse-row tests. The new finite checks are neither proofs of the continuous argument nor determinations of any Wilson label spectrum. No public writes or production chains were run.
