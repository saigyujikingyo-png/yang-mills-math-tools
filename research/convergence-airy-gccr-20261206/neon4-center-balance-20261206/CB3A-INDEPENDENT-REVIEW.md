# Independent review of the weighted CB-3A witness bound

2026-12-06. Read-only analytic review of sections 3--5 of
CB3A-MIXED-CENTER-PEIERLS.md and its accompanying exact-control source.
No new execution of that script is claimed in this review.

**Verdict: passed.** The neighbor-port tree construction correctly
overcounts rooted connected sets without an unordered-tree factorial.
The rational neighbor criterion gives the stated 60-activity gate.
The component and filling-chain arguments are correct on the specified
cubical torus with independent positive-direction links.

## 1. Rooted connected sets and the tree majorant

Let G be a finite simple interaction graph, with M vertices and
nonnegative weights v_alpha. For a root alpha define

    W_alpha=sum_(S connected, alpha in S) product_(gamma in S)v_gamma.

Fix a deterministic choice of rooted spanning tree for every such S,
for example using a fixed order of graph vertices and edges. At each
node of that tree, children have distinct vertex labels, hence occupy
distinct neighbor ports of the parent.

Define the port-tree recursion

    F_alpha^(0)=v_alpha,
    F_alpha^(n+1)
      =v_alpha product_(beta adjacent alpha)(1+F_beta^(n)).

Each port can be absent or contain one child tree. Distinct ports are
distinguishable. The recursion allows the same graph label to recur
in separate branches or deeper levels; this only adds positive terms.
The canonical tree of a connected set uses every label exactly once.
Different connected sets have different label supports, so their
chosen trees cannot be identified in this encoding. Their weights
are exactly product v_gamma, with coefficient one or larger.

Consequently

    W_alpha<=F_alpha^(M-1).

It is permissible to use the monotone infinite-depth limit, but it is
not necessary: depth M-1 already contains every canonical finite
spanning tree. No claim of independence between the physical active
variables enters this combinatorial counting.

For T_alpha=v_alpha exp(h_alpha), the condition

    sum_(beta adjacent alpha) T_beta<=h_alpha

gives

    v_alpha product_(beta adjacent alpha)(1+T_beta)
    <=v_alpha exp(sum T_beta)<=T_alpha.

Induction from F^(0)<=T proves W_alpha<=T_alpha. The bound remains
valid for isolated vertices and zero weights.

## 2. Entirely rational version

If

    sum_(beta adjacent alpha) v_beta<=1/3

for every alpha, then T_alpha=2v_alpha is a supersolution:

    product_neighbor(1+2v_beta)<=exp(2/3)<2.

The strict transcendental comparison has an elementary rational proof.
In the positive exponential series, the term at order two is 2/9,
and every subsequent term ratio is at most 2/9. Hence

    exp(2/3)
    <=1+2/3+(2/9)/(1-2/9)
    =41/21<2.

Thus

    W_alpha<=2v_alpha.                                (R.1)

The alternative h=1 criterion and the constant e Delta are valid too,
but are not needed by this rational certificate.

## 3. Why detection supplies a large connected component

Each center-sensitive interaction needs an explicit binary plaquette
filling c_alpha with

    edge boundary row = boundary c_alpha,
    temporal entries = <c_alpha,t_0i>,
    magnetic entry = <c_alpha,t_23>,
    a_alpha=|support c_alpha|.

This data is essential. A loop boundary alone does not fix a twist
pairing, since different fillings can differ by a nontrivial closed
surface. A wrapping or pure topological term cannot be assigned a
fictitious bounded-area filling.

Build adjacency using shared NONZERO edge-boundary support. For a
detecting row set, the total edge boundary is zero. Its connected
components also each have zero boundary: any edge appearing in two
components would join those components. Since the total magnetic
pairing is odd, at least one component has odd magnetic pairing.

Such a component need not have vanishing individual temporal pairing.
The Peierls estimate deliberately discards that condition, passing to
a larger event, so it makes no invalid inference about separate
component membership in the original detection kernel.

The sum of its fillings is a closed binary 2-chain with odd t_23
pairing. Projection to the 23 torus is a cellular chain map: mixed
faces project to zero and their projected boundaries cancel, while
23 faces map to the corresponding base face. A nonzero 2-cycle on
the 23 torus is its full binary fundamental cycle. Therefore

    sum_(alpha in the component)a_alpha>=N2 N3=:A.    (R.2)

Cancellation of filling faces only lowers support size, so the
inequality points in the required direction.

## 4. Weighted inclusion and the final estimate

Assume the actual joint active construction gives the uniform inclusion
bound

    Pr(S subset B)<=product_(alpha in S)p_alpha.

This follows from conditional Bernoulli domination before averaging
the arbitrary common center-blind background. It is stronger than
a collection of marginal bounds and does not assume independence
after conditioning constraints are integrated out.

Choose Q>1 and v_alpha=p_alpha Q^(a_alpha). Every connected component
from (R.2) has

    product p_alpha
      <=Q^(-A) product v_alpha.

Sum over all possible connected components and then over all roots.
The rooting sum counts a component at least once, so it is a valid
upper bound. Equation (R.1) then gives

    Pr(E_det)<=2 Q^(-A) sum_alpha p_alpha Q^(a_alpha). (R.3)

The result is uniform in arbitrary positive common background weights
provided those weights are independent of every binary center and
twist bit and all sensitive terms are represented explicitly. The
sign b>=0 needs the separate Wilson comparison; the generic mixed
law estimate is |b|<=Pr(E_det).

## 5. Plaquette geometry, short periods and constants

For the standard four-dimensional cubical torus with every period
N_i>=2, keep each positive-direction edge as its own variable.
At period two, the two parallel wrapping bonds are independent; they
must not be identified as inverses.

A plaquette has four distinct boundary links. Each link lies in at
most 2(d-1)=6 plaquettes, so the distinct-neighbor degree is bounded
by 4(6-1)=20. Some short-period neighbors share two edges, which
decreases the distinct degree; it cannot increase it. The degree is
18 on the all-length-two torus. The cellular projection argument
also remains valid: the 23 base torus retains its distinct parallel
edges and its top cycle still contains all N2 N3 faces.

For a_alpha=1, uniform p_alpha<=p and Np plaquettes, take

    Q=1/(60p)>1.

The neighbor sum is <=20pQ=1/3, and (R.3) becomes

    |b|<=2 Np p (60p)^(A-1).                          (R.4)

For actual Wilson p<=2 beta, the entirely rational version is

    120 beta<1,
    |b|<=4 Np beta (120 beta)^(A-1).                 (R.5)

On (N0,N1,N2,N3)=(8,4,4,4), Np=3072 and A=16,
beta=1/320 gives the exact expression

    (192/5)(3/8)^15

which is about 1.566030587128e-5. This is a sufficient strong-coupling
bound, not a computed critical coupling, a non-Abelian exclusion
theorem, or evidence that a coarse physical Wilson action enters
this range.

## 6. Reproducibility and limitations

The accompanying Peierls script was read and its intended tests
checked against the proof:

- direct connected-set enumeration on small paths, cycles, complete
  and random graphs, with exact Fraction weights;
- exact mixed-background active inclusion and detection controls;
- explicit rank checks on independent-edge torus cell complexes;
- rational Wilson acceptance calculations.

Those finite checks are appropriate diagnostics of implementation,
not substitutes for the argument above. For future extensions, the
most informative controls are anisotropic weights at the neighbor
budget, repeated rows treated as distinct interaction labels, and
isolated twist-sensitive rows with their full filling cost. A
pure-twist term with large nonlocal filling must remain visible.

The explicit volume prefactor sum_alpha v_alpha and any long-loop
tail must be retained. Small individual inactive marginals do not
control a global topological event. Neither an arbitrary RG
truncation nor unweighted smearing is covered without an exact
action or a separately certified relative partition-ratio error.
