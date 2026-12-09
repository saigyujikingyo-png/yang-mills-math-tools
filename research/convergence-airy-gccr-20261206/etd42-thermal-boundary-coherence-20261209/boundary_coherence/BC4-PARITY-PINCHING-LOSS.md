# BC4 — Removing all boundary parity coherence loses actual Perron weight

**PROVED-DRAFT; target Wilson application CONDITIONAL on CONTRACT (O).**

## Obstacle and source return

After BC3, a plausible phase-blind repair is to retain every thermal charge
and multiplicity block but erase their relative parity phases, producing
a positive block-diagonal reference. Positivity alone does not price this
change of operator. Watrous, *The Theory of Quantum Information*,
Definition 4.4 and complete proof of Proposition 4.6, represents pinching
as an exact unitary phase average. Re-entering the same Wilson gate with
that identity gives a complete-operator estimate, stronger than merely
testing the dephased true vacuum.

## 1. Original-link witness geometry

Choose \(s\) boundary switches \(x_i\) and original crossing faces \(p_i\)
with
\[
U_jW_{p_i}U_j=(-1)^{\mathbf1_{i=j}}W_{p_i},\qquad
U_j=R_{L,x_j}(-I).
\tag{1}
\]
The \(U_j\) commute and preserve the complete physical space and all
electric sectors, as in BC3. Condition (1) is an incidence condition on
original links, not a deletion of the other interacting faces.

An explicit planar example uses spatial directions \(0,1,3\), even
periods \(N_0,N_1,N_3\), and assigns a positively oriented link to \(L\)
when its starting coordinate satisfies \(0\le x_0<N_0/2\); assign all
other links to \(R\). At
\(x_i=(N_0/2,2j,2k)\), choose the \(01\)-face starting at
\(x_i-e_0\). Its only selected switch vertex is \(x_i\).
At that vertex the partial \(L\) center rotation flips the incoming
\(0\)-link only. Thus (1) holds for
\(s=N_1N_3/4\), or any subset of these switches. All faces in the
original torus remain in \(M\). In particular no assumption about their
probabilistic independence has entered.

For \(A\subseteq\{1,\dots,s\}\), write \(U_A=\prod_{i\in A}U_i\).
Every nonempty \(A\) flips at least one witness \(W_{p_i}\), so BC3
gives
\[
\|F_\theta U_AF_\theta\|
\le\epsilon_\theta:=\min\{1,2\sqrt{C_{\rm occ}/(\theta\beta)}\}.
\tag{2}
\]

## 2. Complete parity-block spectral estimate

Let \(r=2^s\). The simultaneous parity projectors are
\[
Q_\sigma=r^{-1}\sum_A\chi_\sigma(A)U_A,
\qquad\sigma\in\{\pm1\}^s.
\tag{3}
\]
They are orthogonal and sum to the identity, including any zero sectors.
The exact phase pinching is
\[
\mathcal D_s(G)=r^{-1}\sum_AU_AGU_A
                =\sum_\sigma Q_\sigma GQ_\sigma.
\tag{4}
\]
Its positivity is exact; it is still a changed physical operator, and is
not automatically an approximation to the original one.

Equation (3), the triangle inequality and (2) give
\[
\|F_\theta Q_\sigma F_\theta\|
\le r^{-1}+(1-r^{-1})\epsilon_\theta.
\tag{5}
\]
For every unit \(v\in\operatorname{ran}Q_\sigma\), the actual spectral
split then yields
\[
\frac{\langle v,Gv\rangle}{\lambda_0}
\le\theta+(1-\theta)
      [r^{-1}+(1-r^{-1})\epsilon_\theta].
\tag{6}
\]
Taking the supremum over each complete, generally infinite-dimensional
parity block controls the norm of the entire pinched operator.
For \(\beta\ge C_{\rm occ}\), choose
\(\theta=(C_{\rm occ}/\beta)^{1/3}\). Positivity of the unitary average
also gives \(\mathcal D_s(G)\ge G/r\). Therefore
\[
\boxed{\qquad
2^{-s}\le\frac{\|\mathcal D_s(G)\|}{\lambda_0}
\le\min\{1,\,2^{-s}+3(C_{\rm occ}/\beta)^{1/3}\}.
\qquad}
\tag{7}
\]
For fixed \(s\), the exact cold-limit ratio is \(2^{-s}\). If
\(s\to\infty\) and \(\beta\to\infty\) in the inherited uniform
regime, the ratio tends to zero. No factor exponential in \(s\) appears
in the error; each nonempty group element needs only one witness face,
and the average is normalized before estimating.

In particular,
\[
\frac{\|G-\mathcal D_s(G)\|}{\lambda_0}
\ge1-2^{-s}-3(C_{\rm occ}/\beta)^{1/3}.
\tag{8}
\]
The right side demonstrates an order-one relative approximation error,
despite exact retention of every spin label inside each parity block.
The conclusion applies to any trial confined to one joint parity block,
and to the norm of a reference that keeps all such blocks but deletes
their off-diagonal couplings.

## 3. What this does and does not change

BC4 rules out an actual operator replacement, whereas BC3 supplies pairs
of pure states with identical marginals and different true Rayleigh
weights. They return to the same phase-coherence obstacle from different
attempted repairs. These results motivate retaining the original
cross-charge off-diagonal matrix elements. They do not show how to bound
the complete centered physical propagation after retaining them.

At fixed \(s\), the loss in (7) is an ultraviolet coherence cost, not the
physical mass. The argument also has a U(1) center-sign counterpart under
its corresponding occupation input. The non-Abelian representation
dimension obstruction in BC1 is additional, but neither mechanism by
itself distinguishes confinement from a gapless gauge theory.

The full-window dependence in (2) is essential. A bound only on
\(\langle\psi_0,1-W_p\,\psi_0\rangle\) would control the dephased
vacuum's expectation, but would not control the supremum over all
parity-block trial vectors in (6).
