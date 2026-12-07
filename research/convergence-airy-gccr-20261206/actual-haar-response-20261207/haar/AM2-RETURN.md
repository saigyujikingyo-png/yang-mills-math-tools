# AM2 — Closed-mark topology and exact private-coboundary collapse

Status: **PROVED-DRAFT**, with exact finite cell-complex checks. This is a conditional original-Wilson obstruction, not a no-go for center confinement or for container factorization with genuine retained boundaries.

## Retrieved source and new return

Kovács–Tomboulis, *Vortex structure of the vacuum and confinement*, [hep-lat/0010076](https://arxiv.org/pdf/hep-lat/0010076), §2, equations (1)–(2), was retrieved and read. Its mechanism is that a coclosed winding plaquette set can be moved by center changes of link integration variables, and multiple homologous twists add modulo the center. The source does not assert independence of the resulting allocations. We apply this exact move **conditionally on a retained exterior** below, preserving the source. SciSpace discovery also surfaced Haymaker–Alexandru's SO(3)×Z(2) formulation; its abstract alone is not used as a proof.

## AM2.1 — The six local face signs do not describe six vortex containers

Let St(e) be the six plaquettes containing a fixed directed edge e in a four-dimensional periodic cubical lattice whose side lengths are at least two, with positive parallel bonds retained as distinct cells. If a binary 2-cochain t is supported on St(e) and closed, then

\[
t=0\quad\text{or}\quad t=\delta 1_e.
\tag{AM2.1}
\]

Proof: every elementary cube incident to e contains exactly two star plaquettes; its closure equation makes their coefficients equal. The adjacency graph on the six signed transverse directions is the connected octahedral graph (opposite directions are not directly adjacent, but are connected through any third transverse direction). Therefore all six coefficients agree. The all-one choice is precisely the coboundary of e. It is exact and carries no global 2-cohomology class. Exact GF2 enumeration on 2^4, 3^4 and 4^4 returns only masks 0 and 63, including the period-two positive-bond convention.

Thus AM1's 64 independent face assignments include 62 nonclosed ones. Restricting them to the two closed choices makes their sixth sign product identically +1. The small AM1 character cannot be passed off as the physical homological parity.

## AM2.2 — Private-coboundary mark collapse, including the source

Split all links into retained Q and private u. Fix any original temporal/other twist background b. Let t be a closed target twist, and choose K homologous representatives

\[
t_j=t+\delta v_j,
\]

where every 1-cochain v_j is supported entirely on the **private** links. Insert a fixed nonnegative retained-measurable source H(Q), and integrate all private links in the original Wilson weight:

\[
W_Q(m_1,\ldots,m_K)=H(Q)\int du\,
\exp\{\beta\sum_p(-1)^{b_p+\sum_jm_jt_{j,p}}w_p(Q,u)\}.
\]

The Haar-preserving transformation

\[
u_e\mapsto(-1)^{\sum_jm_jv_j(e)}u_e
\]

does not change Q or H and gives exactly

\[
W_Q(m_1,\ldots,m_K)=W_Q^{\rm base}(m),
\qquad m=\sum_jm_j\pmod2.
\tag{AM2.2}
\]

For positive conditional weights this means

\[
\log W_Q=c_0(Q)+c_K(Q)\prod_js_j,
\quad c_K=\tfrac12\log[W_Q^{\rm base}(0)/W_Q^{\rm base}(1)],
\quad s_j=(-1)^{m_j}.
\tag{AM2.3}
\]

For K>=2 every proper nonempty mark character has expectation zero, while the complete parity has expectation tanh(c_K), which can be arbitrarily near one. For example the exact positive law W(s)=exp(c prod s) has all one-mark marginals fair and parity tanh c. The actual Wilson proof above shows why this pattern, rather than a product of cheap local fields, is forced by private-only relocation. All original source and sector scalar factors remain.

This is narrower than the previously recorded CMH1 global partition identity: (AM2.2) holds **pointwise in Q**, hence identifies the complete conditional log action and its surviving high-order interaction. It blocks replacing that interaction by singleton fairness or by a low-order marginal scan. CMH2 correctly charges it as a K-mark term.

## Repair and next trigger

To gain a real container product, different homologous stacks must be separated through links that remain in the conditional exterior, or one must pay the joint boundary action by another argument. Their private integrations may then factor without satisfying the private-only hypothesis above. This creates the AM3 target: select separated closed winding stacks compatible with the actual STAR1 erasure geometry, calculate their true singleton field bound, and retain the actual outer Wilson/source law.

The algebra applies to any compact group with the corresponding finite center, including U(1) with its Z2 subgroup. It is a topology/normalization guard, not the requested non-Abelian physical mass-gap input.
