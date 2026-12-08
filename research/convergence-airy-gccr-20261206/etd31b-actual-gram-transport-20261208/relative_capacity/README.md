# ETD31B relative transport and weak-curvature locking

Baseline: `2585ba1ca1a4ca6edbe2f1004f3b335e1f423bc8`, including
`ETD30-RELATIVE-REFLECTION-SIGNED-MINCUT.md`. This is an additive same-model
research handoff. No GitHub mutation, Wilson Gibbs production sample, independent
model review, interval certificate, Lean replay, or physical mass-gap claim.

The five linked returns below revisit the actual fixed-endpoint parity-transport
gate. They prove one finite obstruction to restricting transport to cuts, an
exact conditional entropy formula, a moving-volume conditional entropy
obstruction for a specified smooth involution, and a weak-curvature Wilson
exterior with a width-independent nonlinear classical barrier. The last two
geometric results do NOT establish a typical exterior or a free-energy barrier.

## RC1. Large signed cut entropy does not preclude parity balance

The ETD30 cut bound is sufficient. Even its signed entropy cannot be treated as
a necessary measure of parity imbalance. A strictly positive signed Ising
example makes the distinction quantitative.

Pin a lower spin to +1, retain an upper spin s, and take n independent diamonds
with internal spins a_j,b_j. Their exponent is

`S_J(s,a,b)=J sum_j [a_j(1+s)+b_j(1-s)]`, `J>0`.

For either s the conditional mass is `(4 cosh(2J))^n`. Thus the upper parity is
exactly fair for every n,J. Every deterministic sign cut containing the upper
spin and excluding the pinned lower spin has absolute capacity `2nJ`. More
strongly, every one of these cuts has the SAME actual signed entropy:

`KL(nu || F_cut*nu)=2nJ tanh(2J)`.

Proof: independently in each diamond the cut may contain neither, either, or
both internal spins. Its signed crossing sum is respectively
`Js(a-b)`, `J(a-sb)`, `J(b+sa)`, or `J(a+b)`. All four have mean
`J tanh(2J)`, using conditional means `E[a|s=+]=tanh(2J)`,
`E[b|s=-]=tanh(2J)`, and the other two conditional means zero.

Nevertheless the involution

`F(s,a_1,b_1,...)=(-s,b_1,a_1,...)`

preserves the exponent and product prior exactly. It reverses the terminal
parity without moving the fixed endpoint data and has KL=0. It permutes internal
branches rather than flipping a fixed subset of signs. This is a finite
signed-graph control within the general algebra of ETD30 R1--R4, not a claim
that such a graph is typical under the Wilson posterior. In particular a
negative coupling at large beta cannot be called typical using this example.

### Exact distinction between parity imbalance and transport-shape mismatch

Write an arbitrary positive actual parity law as
`nu=p_+ nu_+ + p_- nu_-`, with conditional laws on the two sign fibers.
For a parity-reversing involution F, the KL chain rule gives

`KL(nu||F_*nu)`
` = (p_+-p_-) log(p_+/p_-)`
`   + p_+ KL(nu_+ || F_*nu_-) + p_- KL(nu_- || F_*nu_+)`.

The first term is precisely ETD30's binary lower bound; the last terms are
nonnegative mismatch of conditional shapes. A Markov transport which resamples
the opposite sign fiber from its true conditional law attains the binary lower
bound exactly. It is generally computationally unavailable and is not a proof
of small bias. The diamond example shows that cut transport can pay arbitrarily
large shape mismatch even when this minimum is zero.

Research consequence: failure of every available cut certificate need not force
moving projected endpoints. A source-preserving, paid internal rearrangement is
another legitimate possibility. In the actual Wilson problem its change of
measure, caps, and geometric asymmetries must all be paid.

Source return: Houdayer's primary two-replica energy-preserving construction,
section 2.1, motivates looking for an interior rearrangement instead of a fixed
cut. No mixing theorem is imported. Canonne's KL/TV derivation motivates keeping
the actual density ratio. The KL chain rule and example are derived here.

## RC2. Exact soft-twist entropy with the actual connection and current retained

Consider any actual finite conditional SU2 band law

`dnu(v) proportional to exp[sum_e beta_e v_i^T O_e v_j] dHaar(v)`,

with all exterior matrices, labels, and allowed fixed projective endpoints
retained. Any additional cap/source must either be invariant under the maps
below or contribute its exact log-density ratio. In the doubled-route setting
one may twist one leg, taking theta=0 on the middle and lower slices and pi on
the upper slice. This preserves the middle projective value as well as the
terminal projective value. Both axes and angles must be fixed from the retained
data and/or the first route, independently of the second-route spins being
transformed; optimizing them after seeing that route would require a new
Jacobian/change-of-measure proof.

Let `J_i=L(n_i)` be left multiplication by a unit imaginary quaternion. Thus
`J_i^T=-J_i`, `J_i^2=-I`. Set `G_i(theta)=exp(theta_i J_i)` and define
`F_+ v=G_i v_i`, `F_- v=G_i^{-1}v_i`. Both maps preserve the Haar prior and
reverse upper parity if the endpoint angles are 0 and pi.

Put

`W_e(v)=v_i^T O_e v_j`,
`C_e(v)=W_e(v)-(J_i v_i)^T O_e(J_j v_j)`.

The EXACT average of the two forward KL costs is

`[KL(nu||F_+*nu)+KL(nu||F_-*nu)]/2`
` = sum_e beta_e { [1-cos(theta_i-theta_j)] E_nu W_e`
`                  + sin(theta_i)sin(theta_j) E_nu C_e }`.

Proof: Haar invariance gives `KL(nu||F_*nu)=E[S(v)-S(F^{-1}v)]`.
Expanding the two rotations cancels the terms odd in theta. The displayed
formula follows from `cos(theta_i-theta_j)=cos_i cos_j+sin_i sin_j`.
This is a signed thermal identity, not a worst-configuration energy envelope.

For the mixture `nu'=(F_+*nu+F_-*nu)/2`, convexity in the second KL argument
gives `KL(nu||nu')` no larger than this average. Both components reverse parity,
so this is a legitimate possible input to ETD30's entropy-overlap inequality.
An UNBOUNDED upper bound does not establish a large KL for the mixture.

### A connection estimate which pays actual plaquette energy

For a Wilson spin edge `O_e=L(A_e)R(B_e^{-1})`, define

`kappa_e=|n_i-Ad(A_e)n_j|^2`.

Right multiplication commutes with the left generators. After transporting to
the j frame, the product of two unit imaginary left generators has symmetric
part equal to their scalar dot product. Consequently, for every v,

`|C_e(v)-kappa_e/2| <= sqrt(2 kappa_e [1-W_e(v)])`.

To see this, write `v_i=O_e v_j+e`, `|e|^2=2(1-W_e)`. At e=0 the expression
is exactly kappa_e/2, independently of v_j. The remaining matrix has operator
norm sqrt(kappa_e). Therefore

`E C_e <= kappa_e/2 + sqrt(2 kappa_e E(1-W_e))`

when kappa is fixed under the conditional expectation. If the axes depend on
retained/reference randomness, the unconditional version uses
`(E kappa_e)/2 + sqrt(2 E kappa_e E(1-W_e))` by Cauchy--Schwarz.

For theta in [0,pi] this gives a positive computable envelope for the exact KL.
The second term is the cost of failing to find a parallel adjoint axis. Weak
original plaquette curvature alone does not make that accumulated cost small.
Dropping it would replace the true quenched connection by a ferromagnet.

If an exactly parallel axis exists (`J_i O_e=O_e J_j`), the extra term vanishes.
A layer-constant linear twist on a width-w, M-column band then has

`average KL <= beta M w [1-cos(pi/w)] <= beta pi^2 M/(2w)`.

This is valid for every finite beta,M,w and hence needs no fixed-geometry
Laplace limit. At w~beta log M it is still of order M/log M and provides no
uniform positive overlap by itself.

Source return: the primary Messager--Miracle-Sole--Ruiz paper, section 2,
Lemma 1 and its small-rotation variational estimate, supplies the deformation
mechanism. Here rotations are real and the resulting relative entropy is kept
under the actual law; no complex-rotation correlation theorem is imported.

## RC3. A genuine moving-volume entropy obstruction for a smooth involution

The preceding upper envelope being large is not a no-go. For the following
coherent frozen Wilson exterior a specific Haar-preserving involution has a
provably large ACTUAL signed entropy, uniformly as M,w grow.

Take O_e=I, lower endpoint map all +I, upper endpoint map all sI with a single
uniform prior sign s. Integrate all n=M(w-1) interior SU2 spins. Keep every
transverse nearest-neighbor edge in the two-dimensional torus and every
longitudinal edge. Endpoint transverse factors are constant. Write

`E=M(3w-2)`, `S_def=sum_edges (1-v_i dot v_j)`.

This is an exact conditional Wilson band at a coherent exterior; it is not
asserted to be a typical quenched exterior. Its normalized deficit partition
has `Z_def(0)=1`. On the s=+ fiber, restrict every interior spin to Euclidean
distance beta^{-1/2} from I. For beta>=1 its Haar mass is at least
`(6pi)^(-1) beta^(-3/2)` per spin, and every edge deficit is at most 2/beta.
Thus

`Z_def(beta) >= (1/2)(6pi)^(-n) beta^(-3n/2) exp(-2E)`.

Convexity of log Z_def gives the uniform finite estimate

`E_nu S_def <= A(M,w,beta)/beta`,
`A=log2+n log(6pi)+(3n/2)log beta+2E`.

No dimension is held fixed in this inequality.

Choose a fixed imaginary axis i, let `J=L(i)`, and choose the orthogonal
quaternion conjugation `R=Ad(j)`. It fixes I and obeys `RJR^{-1}=-J`.
At layer t put

`F_t(v)=exp[(pi t/w)J] Rv`.

Then F is an involution, preserves product Haar, fixes the lower map, and flips
the upper sign. Within each layer it applies the same orthogonal matrix, so
all transverse energies are unchanged. Global R symmetry of the original
coherent law makes the antisymmetric current mean zero. Therefore

`KL(nu||F_*nu)=beta [1-cos(pi/w)] E_nu sum_longitudinal W_e`.

Using the actual thermal mean estimate,

`[beta Mw-A][1-cos(pi/w)] <= KL(nu||F_*nu)`
`                              <= beta Mw[1-cos(pi/w)]`.

Since `A/(Mw)<=log2/(Mw)+log(6pi)+(3/2)log beta+6`, this is

`KL = beta Mw[1-cos(pi/w)] [1-O(log beta/beta)]`

uniformly for arbitrary M and w>=2. At `w~beta log M`, this particular genuine
fixed-endpoint involution has KL of order `M/log M`, which diverges. The result
does not lower-bound the optimum over all parity-reversing transports or the
KL of the two-map mixture in RC2; the diamond control explains why that would
be an invalid inference. Nor is it a moving-volume kernel-ratio asymptotic.

Source return: Froehlich--Simon--Spencer's primary finite-volume Gaussian
domination proof makes clear which ferromagnetic/periodic structure its
infrared result needs. We do not import it into the quenched Wilson strip.
Instead the actual coherent conditional law admits the direct Haar-cap and
convexity repair above, avoiding the invalid fixed-geometry Laplace exchange.

## RC4. Weak-curvature Wilson exteriors can lock an adjoint direction

Let the transverse x0 period be a multiple of four, and x1 period at least four.
Set all outside links to I except direction-1 links, independent of x1,x2,x3,
with the repeating pattern in x0

`A_0=I, A_1=exp(epsilon i), A_2=I, A_3=exp(epsilon j)`.

The original 01 plaquette holonomies are successively
`exp(epsilon i), exp(-epsilon i), exp(epsilon j), exp(-epsilon j)`.
Thus every nonzero outside corrected plaquette deficit is exactly
`1-cos epsilon <= epsilon^2/2`. All other exterior faces are flat. With the X
seam spins equal to I, every mixed and longitudinal strip face is flat too.
This is an explicit original four-dimensional Wilson configuration, not an
invented independent collection of transport matrices.

The transverse action on an X slice uses `O_0=I`, `O_1=Ad(A_x0)` on imaginary
quaternion coordinates, while leaving the real coordinate fixed. For an
arbitrary vector field b_y in R3 let

`E_conn(b)=sum_transverse_edges |b_y-R_e b_y'|^2`.

At every vertex there are two based loops with lengths at most ten: move in
direction 0 within its four-column cell to the plaquette at offset 0 or 2,
traverse it, and return. Their holonomies are rotations by 2epsilon about
orthogonal axes i and j. Therefore

`sum_{two loops}|(I-R_H)b_y|^2 >= 4 sin^2(epsilon)|b_y|^2`.

Loop telescoping and Cauchy--Schwarz bound each left term by loop length times
the sum of squared edge defects. Summing over all roots, each unoriented edge
is used at most sixteen times, counting repeated traversals. Hence

`E_conn(b) >= lambda_epsilon sum_y |b_y|^2`,
`lambda_epsilon=sin^2(epsilon)/40`.

Here is the uniform incidence count, independent of the finite checks. Partition
the x0 circle into four-column cells and put the two anchor plaquettes at
offsets 0 and 2 in each cell. At a fixed x1 row, horizontal edges whose lower
x0 offsets are `(0,1,2,3)` are used by the outgoing/returning connector paths
`(8,8,4,0)` times: for each root offset r and anchor a, count the interval
between r and a twice. Plaquette boundary paths add `(8,0,8,0)` uses, four
roots from this row for the lower side and four roots from the preceding row
for the upper side. The total horizontal counts are `(16,8,12,0)`.
Each vertical edge is in exactly one of the two anchor plaquettes and is used
once for each of the four root offsets, giving four uses. No path uses an
inter-cell horizontal edge. Tiling these counts proves the bound for every
x0 period divisible by four and every allowed transverse x1 period.

This is a volume-uniform covariant Laplacian lower bound, even though every
curvature defect tends to zero with epsilon. It uses two weak noncommuting
holonomies, not independent gauge-frame noise. It vanishes at epsilon=0 as it
must. It does not assert a fixed positive local anchor under the actual law.

Source return: Bandeira--Singer--Spielman's connection-Laplacian quadratic form
in section 1.3 is the correct mechanism; the explicit loop multiplicities and
Wilson realization above are derived here. Their synchronization theorem is
not used as a Wilson probability statement.

## RC5. Nonlinear antipodal transport pays a width-independent barrier

A covariant linear gap alone is not a topological barrier. The unit-quaternion
constraint supplies the missing nonlinear step.

Suppose a transverse connection fixes the real coordinate and obeys
`E_conn(b)>=lambda sum|b|^2`, lambda>0. Write spins as `u=(a,b)` with
`a^2+|b|^2=1`, fix every lower spin +I and every upper spin -I, and keep identity
longitudinal transports. The transverse deficit at each layer is at least
`(lambda/2)sum|b|^2`.

For one longitudinal edge put
`X=|u'-u|^2/2`, `Y=lambda(|b|^2+|b'|^2)/4`.
Decomposing the real-coordinate vector into its projection on u and its
tangent part, and then averaging the analogous endpoint bound, gives

`|a'-a| <= X+(|b|+|b'|)|u'-u|/2`
`          <= X+2 sqrt(XY/lambda)`
`          <= (1+1/sqrt(lambda))(X+Y)`.

The sum of Y counts each interior potential exactly once, while boundary
imaginary parts vanish. Each column must have total variation of a at least
two. Consequently the exact original conditional classical deficit obeys

`S_def >= 2M sqrt(lambda)/(1+sqrt(lambda))`.

This is independent of the strip width w and permits arbitrary transverse
inhomogeneous paths. For RC4's actual Wilson exterior it becomes

`S_def >= 2M |sin epsilon|/(sqrt(40)+|sin epsilon|)`.

The scaling is attainable up to constants when w is large. A uniform transverse
path `u_t=cos theta_t+i sin theta_t` costs exactly

`S_def/M=sum_t [1-cos(theta_{t+1}-theta_t)]`
`           +(sin^2 epsilon/2) sum_interior sin^2 theta_t`.

Choose a linear rotation on L consecutive bonds and constants outside it. For
`1<=L<=w`, this is at most
`pi^2/(2L)+(sin^2 epsilon/2)L`. Taking L of order 1/|sin epsilon| gives a cost
of order M|sin epsilon|. Together with the elementary longitudinal lower bound
2M/w, the crossover is of order `M max(1/w,|epsilon|)` up to fixed constants
in the weak-curvature range `0<|epsilon|<=1`.

In particular epsilon=beta^{-1/2} makes every nonzero exterior face deficit
O(1/beta), yet the conditional opposite-boundary ACTION is at least a constant
times `M sqrt(beta)` for every w, including `w~beta log M`. This strengthens a
classical coherent-exterior control and shows that weak genuine non-Abelian
curvature can increase center locking rather than produce disagreement.

This is deliberately not converted to a partition-ratio or entropy lower
bound: integrating O(Mw) continuous fluctuations can change free energies, and
no uniform determinant/entropy comparison was proved. Neither the typical
weight of this exterior under the true pooled Wilson law nor an actual
mesoscopic row-loss distribution follows from this example.

Source return: Modica's primary lower-bound mechanism in Proposition 1,
especially equation (26), combines gradient energy and an induced double-well
potential to control total variation. The finite quaternion edge inequality
above is proved directly and does not import a continuum Gamma limit.

For the two explicit anchor holonomies in RC4, the commutator deficit is
exactly `1-Re[exp(epsilon i),exp(epsilon j)]=2 sin^4(epsilon)`.
At epsilon=beta^{-1/2}, its order is beta^{-2}, while the nonlinear classical
action bound is of order M sqrt(beta). Thus ultraviolet-sized noncommutativity
and a strong antipodal restoring cost can coexist in one actual original-link
configuration. This is a pointwise obstruction to a deterministic inference;
it does not say that the configuration has a proved positive outer probability.

## What is now a concrete unpaid input

For an actual long band, RC2 exhibits the required signed conditional current
and connection terms explicitly, instead of assuming a ferromagnetic exterior.
RC1 warns that even large cost for every cut does not exhaust possible internal
rearrangements. RC3 shows that a natural smooth involution still has a divergent
actual entropy in a coherent moving-volume conditional law. RC4--RC5 show why
positive density of small noncommuting holonomies alone cannot supply a row
loss: the same weak local feature can create a covariant restoring force.

What remains OPEN is an actual source-compatible distributional estimate of
the signed transport cost or a paid internal rearrangement under the true
outer/posterior law at `w~beta log M`. No ferromagnetic infrared theorem, local
plaquette mean, classical minimizer, or finite signed-graph example pays this
input. Physical P1/P2/P3, full sources, and continuum/volume matching remain
open.

## Evidence

`checks.py` and its JSON stdout record finite exact diamond enumerations,
continuous quaternion entropy identities, exact loop-incidence counts,
covariant-spectrum diagnostics, nonlinear wall inequalities, explicit upper
paths, and a continuous one-column Haar quadrature. Exact arithmetic and
floating diagnostics are separately labelled. See `EVENT-LEDGER.json` and
`SOURCES.json` for source scope and the five obstacle/reattack records.
