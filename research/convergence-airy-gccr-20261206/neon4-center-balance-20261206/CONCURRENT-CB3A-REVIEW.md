# Independent audit of concurrent CB-3A topology and tree bounds

2026-12-06. Reviewed repository commit `a90178f` (inheriting `7bb16a1`),
`research/convergence-airy-gccr-20261206/CB3A-WEIGHTED-TOPOLOGY.md`,
principally section 4. This is a derivation review, not a script replay or
a Wilson Monte Carlo experiment. No repository files were modified.

## Verdict

**PASS, within the explicitly stated conditional effective-action scope.**
The pure-plaquette nonbacktracking bound, the restriction of roots to the
fixed magnetic twist stack, and the mixed filling-edge incidence condition
are valid. The pure-plaquette result is stronger than the earlier rational
60-count bound and should be used as the primary available certificate.
The earlier 60 bound remains a valid, less sharp independent certificate.

No filling-graph, critical-tree, or root-counting defect was found. The
following proof details make the critical point and the root restriction
independently checkable.

## 1. Geometry of a detecting component

Work on the stated cellular rectangular four-torus with every period
`N_i >= 2`. At period two the two distinct positive-direction parallel
links must remain distinct cells; the argument does not identify them.

For each interaction `r`, its specified binary two-chain `F_r` supplies
both its binary boundary row and its temporal/magnetic twist evaluations.
This is part of the actual action hypothesis. A loop boundary alone would
not fix the twist evaluations, and the text correctly supplies fillings.

Detection supplies active terms `Y` with zero total edge-boundary row and
odd total pairing against the magnetic cocycle `t23`. Define the graph by
overlap of **edges incident to full filling supports**, as in the draft.
Two distinct connected components have disjoint such edge sets.
Consequently no edge boundary can cancel between components, and the
summed two-chain `F_C = sum_(r in C) F_r` of each component is closed.
At least one component has odd pairing against `t23`.

Projection to the 23 torus is a cellular chain map. The odd pairing says
the projected closed two-chain is nonzero. The only nonzero closed binary
two-chain on that two-dimensional torus is its full fundamental cycle.
Writing `A=N2*N3` and `s_r=|supp F_r|` therefore gives

    sum_(r in C) s_r >= |supp F_C| >= A.

The first inequality allows all cancellations between fillings. Moreover
the odd pairing forces at least one of these fillings to contain a face
of the fixed `t23` stack. It is valid to use all terms meeting that stack
as the enlarged root set `R_t`.

There is no requirement that an individual component annihilate every
temporal cocycle. Such annihilation holds for the original full witness,
but is unnecessary for the necessary magnetic-component event used in
the upper bound. The draft does not insert that extra requirement.

For a pure-plaquette action, each term is a single face. The stack has
exactly `N0*N1` faces, so there are only `N0*N1` possible roots. Counting
all `6*N0*N1*N2*N3` lattice faces as roots is unnecessary.

## 2. Nonbacktracking tree majorant at its critical point

The simple graph of plaquettes sharing an edge has maximum degree
`Delta <= 20`: each of the four edges of a face belongs to at most five
other faces. Repeated neighbors only decrease this degree. This remains
valid for periods two with the cellular convention above.

Root a canonical spanning tree of each connected face set at a chosen
root. A nonroot tree vertex excludes its actual parent from its possible
children. The canonical tree therefore injects into a neighbor-port tree
whose root has at most `Delta` child slots and whose other vertices have
at most `Delta-1` child slots. Repeated graph labels in different branches
or at larger depths are allowed in the majorant, and only increase its
positive sum. Every actual connected set occurs with its correct weight
`z^(number of faces)`.

For `Delta=20`, the finite-depth branch sums obey

    u_0 = z,
    u_(h+1) = z (1+u_h)^19.

Set exactly

    u_* = 1/18,
    z_* = 18^18/19^19,
    v_* = 19/18^2.

The algebraic identities are

    z_* (1+u_*)^19 = u_*,
    z_* (1+u_*)^20 = v_*.

Because `u_0=z_* <= u_*`, induction gives `u_h <= u_*` for every finite
depth. Thus the sum of all root trees through any depth is at most
`v_*`. In a graph with `M` vertices, depth `M-1` already includes every
canonical spanning tree of an actual connected set. The proof therefore
does not require convergence from a strict contraction, an assumption of
an infinite graph, or a limiting analyticity argument.

The branch recursion derivative is indeed one at `u_*`; this is not an
obstruction to the finite-depth supersolution argument. Equivalently its
nonnegative infinite-tree sum is bounded by monotone convergence.

The active-set joint inclusion bound from the exact positive expansion is

    Pr(C subset B) <= p^|C|.

For `0<p<z_*`, every detecting component has `|C|>=A`, so

    p^|C| <= (p/z_*)^A z_*^|C|.

Summing only over twist-stack roots now proves

    |b| <= Pr(Det)
         <= N0*N1 * (19/324) * (p/z_*)^(N2*N3).

This is exactly CB3A.4. It uses no independence of the marginalized active
set. The case `p=0` is handled separately and gives `b=0`.

For the Wilson envelope `p=1-exp(-2 beta_eff)`, the stated sufficient
threshold `beta_eff < -log(1-z_*)/2` is consequently valid. Replacing
`p` by the rational upper bound `2 beta_eff` is also valid wherever the
resulting ratio is below one. This audit did not rerun the numerical
finite-box table; its structural formula and rational constants pass.

## 3. Mixed filling-edge incidence and root sum

Let `H_r` be the set of edges incident to at least one face of the full
support of `F_r`, so `|H_r|<=4s_r`. This is not merely the nonzero algebraic
boundary of `F_r`; closed fillings still have nonempty `H_r`.

With the draft's notation,

    w_r = p_r exp(kappa s_r),
    X_r = p_r exp[(kappa+alpha)s_r],

assume

    sup_e sum_(r: e in H_r) X_r <= alpha/4.

Every neighbor of `r` has some edge in common with `H_r`. Therefore

    sum_(j neighbor r) X_j
      <= sum_(e in H_r) sum_(j: e in H_j) X_j
      <= |H_r| alpha/4
      <= alpha s_r.

Including `r` itself in the overcounted incidence sum is harmless. It
follows that

    w_r prod_(j neighbor r) (1+X_j)
      <= w_r exp(alpha s_r)
      = X_r.

Thus the stated rooted-tree supersolution applies. The full filling
supports used in the graph make the incidence implication conservative
but valid even when fillings have cancellations, shared plaquettes,
several components, or topological support.

For the improved root sum, let `S_t` be the fixed stack. For each face
`f in S_t`, choose any one edge `e(f)` of that face. Every interaction
whose filling contains `f` satisfies `e(f) in H_r`. Hence

    sum_(r in R_t) X_r
      <= sum_(f in S_t) sum_(r: f in supp F_r) X_r
      <= sum_(f in S_t) sum_(r: e(f) in H_r) X_r
      <= |S_t| alpha/4
      = N0*N1*alpha/4.

No matching between distinct roots and distinct edges is needed. A root
meeting several stack faces is simply overcounted, which is safe.
Consequently the combined explicit mixed bound is

    |b| <= (N0*N1*alpha/4) exp[-kappa N2*N3].

It holds whenever the actual weighted local incidence hypothesis holds.
The actual root sum can be retained when smaller.

## 4. Scope and the dense-side paragraph

The arbitrary background may be absorbed only when it is independent of
all retained binary variables, including temporal and magnetic twist
bits. The draft states this correctly. Specified fillings and a valid
joint active-inclusion envelope remain indispensable. A pure twist term
cannot be silently put into the common background; a nontrivial closed
filling can represent it only with its actual topology and corresponding
activity cost included.

The section 1 dense-side bound is a **conditional dual version** of the
same counting result. It requires its own joint inactive-set estimate.
Neither the proved active-set domination nor a small marginal inactive
density supplies that hypothesis. The draft makes this distinction.

The new constants prove a sharper group-independent low-activity endpoint.
They do not prove that the four-dimensional SU(2) Wilson RG reaches it,
do not make the criterion itself reject weak-coupling U(1), and do not
settle the projected thermal-purity or spatial-extension gates. These
limitations are already explicit in the reviewed text.

**Recommended integration:** retain CB3A.4 as the strongest current
pure-plaquette certificate, retain the mixed local incidence theorem as
the effective-action endpoint, and label their RG reachability and the
dense-side inactive envelope as unproved inputs.
