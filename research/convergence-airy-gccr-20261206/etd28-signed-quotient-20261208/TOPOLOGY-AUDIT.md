# ETD28 topology audit: erased-band ambiguity and a sharp classical control

2026-12-08. Baseline `09a6e00cb4e0a00bf80f17fb86662e703b468a88`.
Same-model delegated mathematical analysis; this is not an external-model review.
New finite deductions below are **PROVED-DRAFT**, pending independent review.
They do not prove a probability estimate for the interacting Wilson law.

## 1. What ETD27 already establishes

ETD27 R4 already proves, for the invariant sigma-field `I` of its commuting
band flips,

\[
F=s\prod_i\xi_i=\mathbb E_\mu[s\mid\mathcal I],\qquad
\mu|_{\mathcal I}=\mu_{\rm ev}|_{\mathcal I}.
\]

Thus the minimum error among `I`-measurable binary detectors is

\[
\varepsilon_\star
=\frac12\left(1-\mathbb E_{\mu_{\rm ev}}\prod_i|\xi_i|\right).
\]

This identity is inherited, not a new ETD28 theorem. In particular, an accurate
statistical detector would rule out unsigned product contraction, while it
would not rule out cancellation in `E F`. Since `s` changes under every band
flip, no orbit invariant can recover `s` pointwise on an entire orbit. A
statistical detector succeeds only if the actual conditional weights
concentrate on one parity of that orbit.

The question left by ETD27 is whether the **actual** orbit weights do so after
complete band integration. The small-curvature construction below rules out a
particular deterministic route to proving that they do. It does not answer the
statistical question by itself.

## 1a. ETD28-T0: retained-loop detector on exactly corrected-flat fields

Complete integration of internal band links still retains each band endpoint
map. Choose a retained longitudinal slice `z_*` of the `X` seam and a
retained longitudinal slice `x_*` of the `Y` seam. At a fixed transverse
position `y`, the direction-2 loop at `z_*` and the direction-3 loop at `x_*`
can both be based at `v=(y,x_*,z_*)`. Denote their ordered holonomies by
`P2` and `P3`. Each loop crosses its own seam only at a retained link, so the
two loops are completely measurable from the retained variables.

The observable

\[
C(z)=\frac12\operatorname{ReTr}
\bigl(P_2P_3P_2^{-1}P_3^{-1}\bigr)
\tag{T0}
\]

is gauge invariant. Every `X`-band flip changes `P2` by at most a central
minus sign and leaves `P3` unchanged; every `Y`-band flip has the analogous
effect on `P3`. Hence `C` belongs to the full ETD27 invariant sigma-field.

If **every corrected plaquette is exactly the identity**, the face relations
on the chosen `23` torus give

\[
P_2P_3=(-1)^m P_3P_2,\qquad C=(-1)^m.
\]

One proof is to multiply the row-by-row parallel-transport face identities:
all plaquette corrections are central, all interior transports cancel, and
the coordinate twist stack contributes its single factor `(-1)^m` in that
plane. Other coordinate twist bits do not enter its `23` face relation. Thus
`sign C` is a retained invariant detector on the exactly corrected-flat
subset. Erasing complete band interiors does not automatically remove all
geometric detecting observables.

This does not contradict the orbit observation above: applying `T_i` to the
retained data of a flat completion need not yield retained data that admit a
flat completion in the opposite class. Section 2 constructs opposite-class
completions with a small amount of curvature instead.

For nonflat fields, multiplying transported plaquette holonomies and using
the bi-invariant angle triangle gives the sufficient condition

\[
\sum_{p\text{ in the chosen }23\text{ torus}}
\arccos W_p<\frac\pi2
\quad\Longrightarrow\quad \operatorname{sign}C=(-1)^m.
\]

This is an accumulated-holonomy condition, not a consequence of a useful
single-plaquette energy mean. In the explicit construction below `P3=I`, so
`C=1` for every choice of band parity, while odd total parity has `m=1`.
For one odd band the accumulated corrected angle is exactly `pi`, even
though each nonzero plaquette angle is only `pi/w`. Therefore the detector
is exact on flat fields but already fails on the displayed `O(w^-2)`
small-deficit fields. Its actual Wilson-law error remains an open estimate.

## 2. ETD28-T1: all band parities share a small-curvature quotient fiber

Use the ETD26/27 geometry. The `X` seam consists of direction-2 links at
`x2=N2-1`, indexed by `y=(x0,x1)` and `z=x3`. Choose disjoint bands
`[a_i,b_i]` strictly inside the open seam, with integer width
`w_i=b_i-a_i>=2`; integrate all `X` links on their internal slices, retaining
the endpoint maps. Set every non-`X` link to the identity, including the entire
`Y` seam, and set every other twist bit to zero. Put `M=N0 N1`.

Fix a unit imaginary quaternion `n`, with `n^2=-1`. For each binary vector
`epsilon=(epsilon_1,...,epsilon_r)` define an angle `theta_epsilon(z)` that
starts at zero, increases linearly by `pi epsilon_i` across band `i`, and is
constant between bands. Set

\[
X_{y,z}=\cos\theta_\epsilon(z)+n\sin\theta_\epsilon(z),
\qquad m_\epsilon=\sum_i\epsilon_i\pmod2.
\]

This is an actual continuous `SU(2)` configuration; no discrete-group
replacement is being used. It also lies inside one common `U(1)` subgroup.

### Exact plaquette calculation

All `01`, `02`, `12`, `03`, and `13` corrected plaquettes equal the identity.
For transverse faces this follows because `X` is independent of `y`. The
`23` faces crossing the `X` seam and lying on a bond within band `i` have

\[
W_p=\cos(\pi\epsilon_i/w_i).
\]

Every other ordinary `23` face equals the identity. At the double crossing,
the raw plaquette is `(-1)^(sum epsilon_i)`; multiplying by the target twist
`(-1)^m_epsilon` makes its corrected value the identity as well. Consequently

\[
\max_p(1-W_p)\leq
\max_{i:\epsilon_i=1}\{1-\cos(\pi/w_i)\},
\]

and the total Wilson deficit is exactly

\[
\mathcal D_\epsilon
=M\sum_i\epsilon_i w_i[1-\cos(\pi/w_i)].
\tag{T1}
\]

On every retained `X` slice the angle is an integer multiple of `pi`, so the
retained links are `+I` or `-I`. Relative to the all-identity, `m=0`
configuration, the retained data are precisely

\[
z_\epsilon=T_1^{\epsilon_1}\cdots T_r^{\epsilon_r}z_0.
\]

Therefore all `2^r` retained exteriors have the **same full ETD27 orbit
invariant data**, not merely the same projective-link observation. Their
target class parities run over both values.

### Consequence and its limit

For any `delta` at least `1-cos(pi/w_i)` for one available band, the event
`1-W_p<=delta` for every plaquette contains both target classes above one and
the same invariant observation. No deterministic argument using just this
local good-face event can establish that the observation determines the
class. The explicit construction is robust under sufficiently small
perturbations, by continuity, but no scale-uniform probability for either
completion is claimed.

On the ETD27 scale `w=O(beta log M)`, the displayed local deficit is of order
`1/(beta^2 log^2 M)`, much smaller than the previously available
`log(beta)/beta` energy scale. Inserting a threshold of order `w^-2` in the
inherited ETD11 bound gives no useful estimate: its negative exponent is only
of order `beta/w^2`, while its positive prefactor logarithm is of order
`log(beta)`. Thus the old local-defect premise cannot simply be reused to
construct a detector across these complete bands.

Conversely, the Wilson action cost in (T1) is `beta D_epsilon`, which can be
large despite every individual plaquette being close to the identity. This
construction does **not** show that either parity has substantial conditional
mass, that an accurate statistical detector is absent, or that the unsigned
occupation gate is true. All those questions require the actual conditional
Haar integrals.

## 3. ETD28-T2: exact coherent-band classical barrier

Freeze all retained transports in one band to the identity. Put its lower
endpoint map at `I` and its upper endpoint map at `-I`. Keep all transverse
Wilson couplings nonnegative, including their isotropic value. Then the
minimum total deficit inside the band is exactly

\[
\boxed{\inf\mathcal D_{+-}=Mw[1-\cos(\pi/w)].}
\tag{T2}
\]

The same-endpoint minimum is zero. Formula (T2) sharpens the rough lower
bound `2M/w` used in ETD27, only for this specified coherent exterior.

### Proof by the antiperiodic Fourier spectrum

For a single transverse column write its unit quaternions as
`q_0,...,q_w in S^3`, with `q_w=-q_0`. Extend them to a periodic sequence of
length `2w` by

\[
q_{t+w}=-q_t.
\]

Only odd Fourier frequencies occur. The periodic discrete Laplacian has
eigenvalues `4 sin^2(pi k/(2w))`; hence on this antiperiodic subspace its
smallest eigenvalue is `4 sin^2(pi/(2w))`. Applying Parseval componentwise to
the four real quaternion coordinates gives

\[
\sum_{t=0}^{2w-1}\|q_{t+1}-q_t\|^2
\geq4\sin^2\!\left(\frac\pi{2w}\right)
\sum_{t=0}^{2w-1}\|q_t\|^2
=8w\sin^2\!\left(\frac\pi{2w}\right).
\]

The left side is four times the one-column deficit
`sum_(t=0)^(w-1)(1-q_t dot q_(t+1))`, so that deficit is at least
`w[1-cos(pi/w)]`. Sum over all `M` columns. All transverse deficits are
nonnegative. Equality is attained by using the same great-circle path
`q_t=cos(pi t/w)+n sin(pi t/w)` in every transverse column; all transverse
deficits then vanish. This proves (T2).

Its asymptotic form is

\[
\beta\inf\mathcal D_{+-}
=\frac{\pi^2\beta M}{2w}
\left(1+O(w^{-2})\right).
\]

This is a classical variational identity. It is **not** the logarithm of the
ratio of the two integrated kernels at moving `M,w,beta`. The growing number
of internal integration variables and the full entropy cannot be omitted.
It may be used as a mandatory coherent-boundary control for any proposed
integrated estimate.

## 4. ETD28-T3: why a full non-Abelian seam update has a different classical cost

Now permit both entire seams to vary and hold all non-seam links at the
identity. Choose constant seam maps `X=P`, `Y=Q`. Every corrected plaquette
away from the double crossing is the identity. At the crossing the corrected
plaquette is

\[
(-1)^m P Q P^{-1}Q^{-1}.
\]

For `m=0`, choose `P=Q=I`. For `m=1`, choose the unit quaternions `P=i` and
`Q=j`; they anticommute, and their commutator is `-I`. The corrected
plaquette is again `I`. Thus both sectors have exact zero-deficit
configurations at the same frozen non-seam exterior.

This twist-eater calculation is already implicit in ETD25 R7/R8; it is
reverified here as the appropriate control for (T2), not presented as a new
confinement theorem. It identifies a concrete non-Abelian option unavailable
to the one-band fixed-endpoint move. One cannot infer equality of the
integrated sector weights from equality of their minima. ETD25 R8 already
provides the fixed-lattice coherent conditional control in which a ratio of
integrated weights has order `beta^-1/2` despite both minima being zero.

### An exact Abelian comparison with the same seam geometry

For `U(1)`, a commutator is always one. Let

\[
L=N_2+N_3-1
\]

be the number of `23` plaquettes touching at least one seam in each fixed
transverse plane. The product of the raw Abelian plaquettes over the torus is
one. If `m=1` and all non-seam links are fixed to the identity, the product of
the `L` corrected seam-plaquette phases is `-1`. Order these phases in any
way, and use their cumulative products to form a unit complex sequence with
antiperiodic boundary. The same Fourier argument as in (T2) proves

\[
\sum_{\text{seam }23\text{ faces at }y}(1-W_p)
\geq L[1-\cos(\pi/L)].
\]

Equality can be attained: assign corrected phase `pi/L` to each of the `L`
faces by letting the `X` seam angle decrease by `pi/L` along its open chain,
the `Y` seam angle increase by `pi/L` along its open chain, and using the
target correction at the crossing. Repeat identically at each transverse
site, so that every transverse plaquette is the identity. Therefore the exact
Abelian minimum in the same full-double-seam conditional geometry is

\[
\boxed{\inf\mathcal D^{U(1)}_{m=1}
=ML[1-\cos(\pi/L)]>0.}
\tag{T3}
\]

No such positive minimum exists for `SU(2)` because the anticommuting pair
above attains zero. This comparison concerns conditional classical actions,
not quantum fluctuation determinants, typical exterior probabilities,
infinite-volume phases, or a physical spectral gap.

## 5. Routing conclusion

The complete-band geometry defeats the old deterministic small-defect
decoder argument, but no actual-law detector/no-detector theorem has been
obtained. Retain both of the following as open alternatives:

1. Construct an invariant statistical detector with a quantitative error
   under the true Wilson law. The inherited Bayes identity would then rule
   out unsigned product contraction for that observation.
2. Control the signed quotient expectation directly, or prove genuine
   overlap of the two conditional band parities while paying all Haar
   normalizers and the actual exterior distribution.

Any additional application of the original `T_i` flips alone leaves `F`
unchanged. Hence a proposed sign-cancellation transport on the quotient must
act on residual geometry beyond that already-averaged center orbit. The
full-seam non-Abelian zero-action example is a structural candidate for such
a collective move, but a source-compatible map, its Jacobian and relative
effective action are all still unpaid.

## Sources and evidence boundary

Primary repository inputs at the pinned baseline: ETD27 R4, ETD26 R1,
ETD25 R6-R8, ETD25B C4-C6, and ETD11 R1-R2. The new proofs above use explicit
Wilson plaquette multiplication and the elementary finite cyclic Fourier
spectrum. No external theorem on Wilson probabilities has been imported.
No independent external model, Lean kernel or interacting Gibbs sampler was
run for this note. The root integration record owns executable checks and
their final logs; no numerical result is asserted here without that record.
