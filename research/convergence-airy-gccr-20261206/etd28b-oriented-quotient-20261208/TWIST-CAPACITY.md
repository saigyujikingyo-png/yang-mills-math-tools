# ETD28B-TC — signed smooth twist comparison and its capacity obstruction

2026-12-08. Baseline `09a6e00cb4e0a00bf80f17fb86662e703b468a88`.
**PROVED-DRAFT**, finite actual conditional Wilson identity and explicit
limitation of an absolute comparison certificate. Physical occupation remains
**OPEN**. The initial two-rotation identity was proposed by root and
independently verified here. The source-based variational capacity analysis,
holonomy-support qualification, and controls are the subsequent reattack.

## TC1. Actual band and source contract

After freezing the true exterior of one ETD27 full band, its internal variables
are independent Haar integration variables `u_v in S3` and its action is

\[
 S(u)=\sum_{e=(v,w)}\gamma_e u_v^{\mathsf T}O_eu_w,
 \qquad \gamma_e\ge0,\quad O_e\in SO(4).
\]

The matrices are the original retained-link transports, with all static center
signs absorbed; they are not replaced by independent matrices. Lower boundary
spins are fixed to `A`, upper boundary spins to `B`. Write `K(A,B)` for the
positive full Haar integral. Endpoint transverse factors may be included;
they are invariant when a whole endpoint map is negated. The target comparison
is `K(A,-B)/K(A,B)`, exactly the endpoint change in ETD27-R4.

The theorem allows an arbitrary common frozen exterior/source multiplier.
An internal source is allowed only if it is carried by both changes of
variables and is invariant under them, or if its additional likelihood price
is explicitly included. No arbitrary internal source is silently removed.
Other labels, the true outer normalization, and interactions outside the band
are retained by the ETD27 orbit construction.

## TC2. Exact average of opposite rotations

Choose a fixed orthogonal complex structure `J_v` at each band vertex:
`J_v^T=-J_v`, `J_v^2=-I`. These choices may depend on the frozen exterior but
not on the integrated spin configuration. Choose `theta_v in [0,pi]`, equal
to zero on the lower boundary and pi on the upper boundary. Set

\[
 R_v^\pm=\cos\theta_v I\pm\sin\theta_v J_v.
\]

These are orthogonal Haar-preserving maps of `S3`; each sends the lower
boundary to itself and the upper boundary to its negative. Therefore both
signs give the exact identity

\[
 \frac{K(A,-B)}{K(A,B)}
 =\mathbb E_{A,B}\exp[S(R^\pm u)-S(u)].
 \tag{TC2.1}
\]

No comparison measure has been substituted. Average the two signs. Direct
matrix multiplication gives

\[
 \frac{(R_v^+)^{\mathsf T}O_eR_w^+
 +(R_v^-)^{\mathsf T}O_eR_w^-}{2}-O_e
 =M_e,
\]
\[
 \boxed{M_e=(\cos(\theta_w-\theta_v)-1)O_e
 +\sin\theta_v\sin\theta_w
       (O_eJ_w-J_vO_e)J_w.}
 \tag{TC2.2}
\]

First average the exponentials, then apply Jensen. Put
`B_(A,B)=E_(A,B) sum_e gamma_e u_v^T M_e u_w`. Applying the same construction
to the opposite boundary gives the exact signed comparison

\[
 \boxed{
 B_{A,B}\le\log\frac{K(A,-B)}{K(A,B)}\le-B_{A,-B}.}
 \tag{TC2.3}
\]

The two B terms use their specified actual conditional laws. They are not
identified or assumed independent. This keeps thermal signs and correlations
that the following absolute envelope discards.

## TC3. Explicit conditional comparison with all noncommuting costs

Because both endpoint spins have unit norm,

\[
 |u_v^{\mathsf T}M_eu_w|\le
 1-\cos(\theta_w-\theta_v)
 +|\sin\theta_v\sin\theta_w|\,
      \|O_eJ_w-J_vO_e\|_{\rm op}.
\]

Consequently

\[
 \left|\log\frac{K(A,-B)}{K(A,B)}\right|
 \le\mathcal C(\theta,J):=
 \sum_e\gamma_e\left[
 1-\cos\Delta_e\theta+
 |\sin\theta_v\sin\theta_w|\|O_eJ_w-J_vO_e\|_{\rm op}
 \right].
 \tag{TC3.1}
\]

This is a genuine finite-beta bound for the fully integrated original band,
uniform in its fixed endpoint maps, with its actual transports. One may
minimize the displayed deterministic cost over the allowed schedules and
complex structures, without inferring that the resulting minimum is small.

If a nonnegative internal source obeys a two-sided multiplicative comparison
with price `c_src` under both rotations and the reverse boundary comparison,
the same proof adds `c_src` to the cost. If the source has zeros or only a
one-sided bound, the corresponding one-sided statement and possible infinite
price must be retained.

## TC4. Angle optimization cannot remove the transverse-area cost

The preceding profile in T1 might appear unnecessarily expensive. To decide
whether angle optimization improves the scale, use the Dirichlet principle on
the actual scalar graph. Define its conductance between the two complete
boundary layers by

\[
 \operatorname{Cap}_\gamma=
 \min_{f|_{\rm lower}=0,\ f|_{\rm upper}=1}
       \sum_e\gamma_e(f_v-f_w)^2,
 \tag{TC4.1}
\]

where each unoriented edge is counted once. The minimizing voltage is harmonic
at every free vertex. A direct proof is obtained by writing `f=h+g`, with `g`
zero at the boundaries: the cross term vanishes by the harmonic equations,
leaving `E(f)=E(h)+E(g)`.

For every schedule `theta in [0,pi]`, the elementary bound
`1-cos x >= 2x^2/pi^2` on `[-pi,pi]` yields

\[
 \sum_e\gamma_e(1-\cos\Delta_e\theta)
 \ge2\operatorname{Cap}_\gamma.
 \tag{TC4.2}
\]

If every increment is at most `epsilon<=pi` in absolute value, the sharper
bound is

\[
 \sum_e\gamma_e(1-\cos\Delta_e\theta)
 \ge\pi^2\frac{1-\cos\epsilon}{\epsilon^2}
         \operatorname{Cap}_\gamma.
 \tag{TC4.3}
\]

Here `(1-cos x)/x^2` decreases on `[0,pi]`: differentiating reduces the sign to
`x cos(x/2)-2 sin(x/2)<=0`, or `tan(x/2)>=x/2`. The limit at zero is `1/2`.

For the ETD27 band with `M` columns, `w` longitudinal bonds per column, all
longitudinal weights beta, and *arbitrary nonnegative transverse weights*,

\[
 \boxed{\operatorname{Cap}_\gamma=\frac{\beta M}{w}.}
 \tag{TC4.4}
\]

Proof: along each column, Cauchy--Schwarz bounds its energy below by `beta/w`;
sum the columns and discard nonnegative transverse energy. The voltage `f=t/w`
attains equality, because transverse differences vanish and longitudinal
differences are `1/w`.

If a compatible complex structure exists, the same linear schedule achieves

\[
 \mathcal C=\beta Mw[1-\cos(\pi/w)]
 \sim\frac{\pi^2\beta M}{2w}.
\]

For all schedules and J fields, (TC4.2) gives
`C(theta,J)>=2 beta M/w`. In the small-increment regime the lower bound
approaches `pi^2 beta M/(2w)`, matching the compatible construction. Thus
optimizing this *absolute-envelope certificate* cannot provide a fixed
`L_*` on ETD27's `w=O(beta log M)` bands. Its price is at least of order
`M/log M`, even when every holonomy residual is zero.

This is **not** a lower bound on the actual absolute log kernel ratio. The
bound may be loose because TC2.3 kept signed thermal terms that TC3.1 discarded.
It also does not exclude changes of variables outside this scalar-angle/
complex-structure family, probabilistic overlap, or signed cancellation.

## TC5. The exact holonomy obstruction and its qualification

For a connected subgraph, a parallel complex structure satisfies

\[
 O_eJ_w=J_vO_e\quad\text{for every edge }e=(v,w).
\]

Choose a root and a spanning tree, and let `P_v` transport the root to vertex
v with the convention `J_v=P_v J_* P_v^-1`. Such a field exists if and only if
there is an orthogonal complex structure `J_*` commuting with every rooted
holonomy `P_v^-1 O_e P_w`. Necessity follows by transporting the compatibility
condition to the root; sufficiency uses the displayed construction. Tree
edges are automatically satisfied; the fundamental non-tree loops suffice.

For vanishing residual in TC3.1, this criterion is needed only on edges where
`gamma_e sin(theta_v) sin(theta_w) != 0`. Zero-weight and boundary-touching edges have zero residual
regardless of their holonomy. Imposing the criterion on the whole band is a
sufficient but unnecessarily stronger condition.

In quaternion coordinates one must distinguish the two endpoint groups.
Noncommuting **left** SU(2) holonomies alone still commute with every **right**
quaternionic complex structure. Therefore noncommutativity of one side alone
does not force a residual. In contrast the four holonomies

\[
 L(i),\ L(j),\ R(i),\ R(j)
\]

have no common orthogonal complex structure. Indeed any real linear map
commuting with the first two is right multiplication by a quaternion; commuting
also with the last two forces that quaternion to be real. The common
skew-symmetric commutant is therefore zero. The checker verifies this as rank
six on the six-dimensional space of skew-symmetric four-by-four matrices.

A generic band may retain nontrivial holonomy in both endpoint connections;
no statement about its actual probability or residual scale is made here.
The covariant residual is a real non-Abelian data requirement, while the
capacity obstruction already occurs in compatible and Abelian controls.

## TC6. Source retrieval, actual return and next input

The trigger was recorded in `TWIST-CAPACITY-EVENT.md` before searching. The
following primary passages were read:

* Vettorazzo--de Forcrand, *The helicity modulus in gauge field theories*,
  hep-lat/0311007v1, §§3--4, equations (4)--(8),
  <https://arxiv.org/pdf/hep-lat/0311007>. The source distributes an Abelian
  flux by a change of variables and retains a fluctuation subtraction in its
  free-energy curvature. Its projected non-Abelian discussion uses additional
  hypotheses; none is imported here.
* Doyle--Snell, *Random walks and electric networks*, v3.02, §1.3.5 and
  Exercise 1.3.11 (printed pp.49--50),
  <https://arxiv.org/pdf/math/0001057>. The Dirichlet variational principle
  is adapted to complete boundary layers and re-proved above with the exact
  edge-counting convention.
* SciSpace discovery also surfaced finite-twist and vortex-ratio warnings;
  these were not used as theorem inputs. Searches alone count zero cycles.

This is **one** obstacle/retrieval/reattack cycle: T1's unpaid integrated mass
leads to the exact conditional comparison, and capacity optimization proves
that the natural absolute certificate cannot pay the requested physical
scale. Algebra verification, source reopening and tests add no further cycles.

The useful next input is a bound on the actual signed expectations TC2.3 or a
different relative comparison that avoids paying the complete microscopic
conductance, while retaining both endpoint holonomies, sources and the true
outer law. No physical mass-gap or occupation claim is obtained.

## Verification

`twist_capacity_checks.py` verifies exact rational rotation identities,
orthogonality and the rank-six holonomy witness; exact rational harmonic
energy/capacity controls; floating operator-norm budgets; and actual continuous
one-spin Haar kernel comparisons with their signed Jensen bounds. The latter
are analytic F0 evaluations, not finite-group replacements or Wilson samples.
Execution details are in `twist_capacity_checks.json` and `.log`.

Executed: 120 exact rational rotation identities; 72 exact harmonic-energy
decompositions on three weighted periodic transverse bands; exact common-skew
commutant dimensions 3 (left-only), 0 (both irreducible sides), and 2 (common
axis); 600 floating operator budgets; 240 continuous one-spin kernel checks.
All passed. Maximum matrix-identity error was `4.440892098500626e-16`; no
positive signed-Jensen violation was observed. Script SHA256:
`b7b96db2917e9b1295bf24f4d8683684a1542a2cbae5f97c5b0e35d9dc044acb`.
