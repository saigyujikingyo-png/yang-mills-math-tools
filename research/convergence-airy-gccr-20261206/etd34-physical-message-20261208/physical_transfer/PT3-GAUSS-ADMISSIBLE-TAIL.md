# PT3 — physical representation tails obey two endpoint constraints

**PROVED-DRAFT.** Cubic three-dimensional spatial torus with periods at least4, so the underlying graph is simple, degree6, and has girth4. This concerns the exact electric factor inside the actual Wilson transfer, not the interacting physical spectrum by itself.

Let c_n=I_{n+1}(beta)/I_1(beta), c_0=1. In the spin-network decomposition of the Gauss-invariant Hilbert space, each edge has highest weight n_e and the exact kinetic multiplier is product_e c_{n_e}. At every vertex, a nonzero invariant tensor requires

    n_e <= sum_{f incident to v, f!=e} n_f

for every incident edge e, and the incident sum is even. The inequality follows because the highest weight appearing in a tensor product is at most the sum of its highest weights. These are necessary local constraints; no stronger global scalar-current representation is assumed.

## Tail theorem

Put n=J+1, q=floor(n/5), r=n-5q, and

    g_J = c_n [c_q^(5-r) c_(q+1)^r]^2,
    t_J = min(c_1^4, g_J).

Then, on the full physical Gauss space,

    ||G K(I-P_J)G|| <= t_J.

Accordingly PT2's actual full physical operator error improves to

    0<=A-A_J <= t_J M_B,
    delta_J <= B_max t_J.

This includes all physical electric sectors. No local-charge mode is put back into the estimate.

## Proof

Take any admissible spin network omitted by P_J and an edge of label m>=n. Its two endpoints have disjoint sets of five other incident edges. Each set's labels sum to at least m. By the strict Turan inequality I_nu^2>I_(nu-1) I_(nu+1), the increments log(c_(j+1))-log(c_j) decrease in j. Therefore, among five nonnegative integers with sum at least m, the product of their c-values is largest at total sum exactly m with labels differing by at most one. Its value is h(m)=c_floor(m/5)^(5-(m mod5)) c_(floor(m/5)+1)^(m mod5). Dropping every other factor, all at most1, bounds the full multiplier by c_m h(m)^2. Both factors decrease with m, giving g_J.

A nontrivial admissible network's support has no vertex of degree1: a single nontrivial irrep has no invariant vector. Every nonempty finite simple graph with minimum degree at least2 contains a cycle. On this torus its length is at least4. Hence at least4 edges are nontrivial and product c_n<=c_1^4. A fundamental spin network around one plaquette attains c_1^4. Thus the exact unweighted physical electric factor obeys

    ||K|_{G H intersect 1^perp}||=c_1^4.

This last equality is a calibration for K only. Multiplication by the actual magnetic B changes the vacuum and couples these networks. It does not imply q_phys<=c_1^4 for A.

## A rejected global shortcut

Local SU2 admissibility is not an oriented conserved scalar-current law. On two simple plaquette loops joined by a bridge, assign highest weight1 to each loop edge and weight2 to the bridge. At each bridge endpoint the labels (1,1,2) admit an invariant; elsewhere (1,1) admit one. Thus a nonzero Gauss-invariant spin network can carry an even representation on a graph-theoretic bridge. There is no nonzero conserved scalar flow through that bridge. One cannot replace the above two endpoint constraints by an unproved effective-resistance current law. This is precisely a non-Abelian recoupling distinction; it does not itself produce confinement.

## Scope / literature

Primary source inspected: John C. Baez, *Spin Network States in Gauge Theory*, arXiv:gr-qc/9411007v1, §2, Lemmas1–3 and their Peter–Weyl/reordered-vertex proof, pp.3–5: https://arxiv.org/pdf/gr-qc/9411007. The complete fixed-graph invariant Hilbert decomposition is used. The Bessel order-ratio/Turan property is inherited from the repository's ETD26/ETD33 chain and is independently checked numerically here; that inherited mechanism is zero additional novelty credit. No quantum-gravity dynamics is imported.
