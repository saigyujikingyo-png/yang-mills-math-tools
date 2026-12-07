# EC1 — Exact transport wires retain the mixed Wilson action, but lose positive loop weights

Date: 2026-12-07. Base: `381d76408692ff6cf1a804bfe19ef8db49d34b57`.
Gate: `P1-ACTUAL-RANDOM-COARSE-CIRCUIT`. Status: **PROVED-DRAFT**;
the rational examples are **EXACT-FINITE-CERTIFICATE**. No physical RG
entry or continuum theorem is asserted.

## Trigger and primary-source return

The exact one-color slab elimination produces
`prod_x Z4(|sum_y J_xy epsilon_xy R_xy u_y|)`.
STAR1–3 already establish that this generates higher center characters;
that fact is inherited and is not a new cycle. The new attempted shortcut
was to replace all those characters by a positive random-pairing O(4)
wire measure. Benassi–Ueltschi, *Loop Correlations in Random Wire Models*,
§6, Proposition 6.1 and its proof (especially (6.6)–(6.9)), was actually
read. Its operation is to pair the endpoints in the spherical moment
tensor. Its positive loop multiplicity is valid for identity transports.
The calculation below retains the actual SO(4) transports and finds the
precise failure of positivity. We reuse the previously audited public
three-lab method cards for source/denominator accounting and independent
counterexample checking; they do not prove this adapter.

Primary source: https://doi.org/10.1007/s00220-019-03474-9

## Frozen original law

Let G be the finite transverse slab graph, with oriented transports
`R_xy in SO(4)`, `R_yx=R_xy^T`, coupling `J_e>=0`, and center signs
`epsilon_e(h)=(-1)^(t_e dot h)`. The true Wilson slab has degree six and
unit quaternions `u_x in S^3`. For fixed actual exterior R,

`Z_h(R)= integral prod_x du_x exp(sum_e J_e epsilon_e(h) u_x^T R_e u_y)`.

Haar is probability Haar. A source depending only on the fixed exterior
is allowed. An arbitrary internal source changes the spherical moment
tensors and is not covered for free. The constants belonging to the
original Wilson action and all external positive weights are retained.
All twists are evaluated with the same normalization.

## EC1.1 — Exact all-orders transported wire identity

Choose nonnegative integer multiplicities `m_e` on every edge. Put
`2 n_x=sum_(e incident x) m_e`; terms with odd degree vanish. Label the
individual edge copies, and choose a pairing `pi_x` of the endpoints at
every vertex. Their union consists of unoriented routed loops. For such
a loop l let H_l be its ordered product of R matrices, using transposes
when an edge is traversed backwards. Then

```
Z_h(R) = sum_(m even at every vertex) [prod_e J_e^m_e/m_e!]
         [prod_x 1/(2^n_x (n_x+1)!)]
         sum_(all vertex pairings pi)
         prod_l { Tr(H_l) (-1)^(<t,l> dot h) }.
```

The trace does not depend on the choice of orientation of a loop. The
total center character is `(-1)^(sum_e m_e t_e dot h)` and therefore does
not depend on the routing. There is no spin cutoff or omitted local
four-/six-body term in this identity.

Proof: expand each edge exponential in its absolutely convergent Taylor
series. For normalized S^3 measure,

```
integral u_(a1)...u_(a2n) du
 = [1/(2^n (n+1)!)] sum_(pairings pi) prod_(i,j in pi) delta_ai,aj.
```

One proof takes a four-dimensional standard Gaussian `g=r u`, uses its
pairing formula, and divides by `E r^(2n)=2^n(n+1)!`. Contracting delta
tensors with edge transport matrices leaves exactly the loop traces.
Taking absolute values of those traces bounds the resulting sum by the
same wire sum with every R equal to I, since `|Tr H_l|<=4`. That sum is
the ordinary ferromagnetic O(4) partition function and is at most
`exp(sum_e J_e)`. This proves absolute convergence at every finite graph
and finite coupling. This upper bound is not a relative-denominator
estimate and cannot be used to discard an extensive volume cost.

## EC1.2 — A negative routed coefficient in an actual allowed transport

On a four-edge cycle use identity transports except for left quaternion
multiplication by `q=(-3/5,4/5,0,0)` on one edge. This is an SO(4) matrix
with `Tr H=4 Re(q)=-12/5`. Such a transport is realized by choosing the
two actual slab boundary link factors to be q and I. The coefficient of
the multilinear monomial `J_1 J_2 J_3 J_4` is

`Tr H/4^4 = -3/320`.

It is negative despite strict positivity of the original Wilson
integrand. A gauge change conjugates H and cannot alter this trace.
Consequently the usual positive-wire deletion/probability argument
cannot be imported for arbitrary true exterior links. This statement is
about a coefficient, not about the sign of a partition function.

The analogous two-dimensional real rotation can have negative trace in
U(1), so the existence of signed wires is not itself a non-Abelian gap
mechanism. Quantitative cancellation under the actual exterior law
would be an additional physical input.

## Verification and next obstacle

`checks.py` checks the spherical moment normalization, the negative
four-cycle coefficient, and rational gauge-conjugation invariance. No
sampling is used for these acceptances.

The next obstruction is sharper than positivity: even when each
individual loop trace is zero, their common-vertex routings can have a
nonzero connected contribution. EC2 computes that term before using a
connected-support ledger. Neither a product of isolated-loop traces nor
a fitted effective pair beta retains the actual coarse action.
