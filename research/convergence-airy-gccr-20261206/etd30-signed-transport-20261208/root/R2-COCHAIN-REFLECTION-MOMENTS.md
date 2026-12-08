# R2 — Direct cochain reflection positivity and actual scaled Gram moments

**Status:** finite-volume, source-free theorem for the original isotropic
SU(2) Wilson law, with a **uniform prior on a coordinate subgroup of
twists**, on rectangular tori whose periods are powers of two at least
four. This is a new direct proof for the stated law. It neither assumes
the inherited ETD11 tail nor retroactively audits every ETD11 assertion.

## 1. Why R1 alone is insufficient

The local expansion of the exact star action contains `Q^2`. The actual
bound `E Q=O(1)` cannot control that term. A pointwise bounded variable
`Q<=3 beta` could still have second moment of order beta. We need actual
scaled moments, with the global class constraints retained.

The multireflection procedure was retrieved in Faria da Veiga–O'Carroll,
[arXiv:2205.07376v2, Section VI.5](https://arxiv.org/pdf/2205.07376), and
Biskup's [primary notes, Section 5.3, Theorem 5.2](https://arxiv.org/html/math-ph/0610025v2#S5.SS3).
The latter explicitly permits closed blocks sharing their site boundaries.
Here the nontrivial extra hypothesis check is reflection positivity with
our *pooled global twist constraints*. We prove it instead of transferring
an untwisted theorem without its hypotheses.

## 2. Exact closed-cochain representation of the same law

Let `H` be the subgroup of `H^2(T^d;Z2)` obtained by allowing an arbitrary
specified subset of the coordinate flux bits and fixing every other bit
to zero. Give its `|H|` elements equal prior. In particular the trivial
subgroup and the full group are both allowed, and `pi_0=1/|H|`.

Introduce a sign `sigma_p` for every plaquette, subject to

\[
 \prod_{p\subset\partial c}\sigma_p=1\quad\text{for every elementary cube},
 \qquad [\sigma]\in H.                                  \tag{R2.1}
\]

Use uniform counting measure on these closed two-cochains and independent
Haar links, with weight

\[
 \exp\{-\beta\sum_p(1-\sigma_p\operatorname{Re}U_p)\}.
 \tag{R2.2}
\]

This is exactly the same distribution of all corrected plaquettes as the
original uniform pooled twist law. To see this, each allowed class has
the same number `|B^2|` of representatives and every representative is
`eta_kappa (d a)` for a link-center cochain `a`. Replacing `U_e` by
`a_e U_e` preserves product Haar and turns the corrected plaquette back
into `eta_(kappa,p) U_p`. The count `|B^2|` is common and cancels.
Neither a new sector prior nor an independent plaquette approximation
has been introduced. We need this equivalence only for corrected
plaquette observables, not for arbitrary untransformed link sources.

## 3. Site reflection positivity, including forbidden fluxes

Reflect in a pair of parallel planes of lattice sites, perpendicular to
coordinate `nu`, separated by half the period. Reflect oriented link
variables by the geometrically reflected edge, taking the inverse when
its positive orientation reverses. Reflect `sigma` by its plaquette;
orientation is immaterial in Z2. Haar measure and each corrected trace
are invariant under this operation.

Every link, plaquette and cube lies in the positive closed half, negative
closed half, or their shared boundary. None crosses both open halves:
its width in the normal direction is at most one. Thus the local Wilson
weight and every cube-closure constraint factor into positive-half,
negative-half and boundary factors. All boundary-only factors are
nonnegative and can be kept in a common weight `w_0(b)`.

The global restrictions also have a positive reflection decomposition:

- A forbidden coordinate flux in a plane not containing `nu` can be
  represented on the boundary plane; closure makes its value independent
  of transverse displacement. Its zero-flux indicator belongs to `w_0`.
- A forbidden coordinate flux in a plane containing `nu` is the product
  `F_j^+ F_j^-` of its two half-surface products. Reflection exchanges
  these products. Its constraint is exactly

\[
 \mathbf1_{\{F_j^+F_j^-=1\}}
 =\tfrac12(1+F_j^+F_j^-).                                \tag{R2.3}
\]

There is no constraint on an allowed flux. If there are `q` forbidden
normal fluxes, expanding their product proves the explicit square formula

\[
 \int F\,\Theta G\,d\widetilde\mu_{unnorm}
 =C\int db\,w_0(b)\,2^{-q}
   \sum_{S\subset\{1,\ldots,q\}}
       I_{F,S}(b)\,\overline{I_{G,S}(b)}.                 \tag{R2.4}
\]

Here `I_(F,S)` integrates the positive-half Haar/sign coordinates with
`F`, all its Wilson and cube factors, and the real character
`prod_(j in S) F_j^+`. Boundary variables are held fixed. The constant
`C` is a positive counting normalization. Complex conjugation is part
of `Theta`. Formula R2.4 gives a positive semidefinite form and hence
Cauchy–Schwarz. It uses actual global constraints, rather than assuming
that the halves are independent without them.

This proof does **not** cover arbitrary sector weights, an affine sector
condition with a forbidden normal flux fixed to minus one, a general
noncoordinate allowed subspace, or an arbitrary source. No assertion
about their reflection positivity is made.

## 4. A conservative one-face exponential moment

Set

\[
 t_d=2^{-(d+1)},\qquad B=V/2^d.
\]

Place one plaquette in the closed cell `[0,2]^d` and start with
`F=exp(t_d beta delta_p)`. In each direction repeatedly reflect the
current source product in the site plane at its occupied far boundary,
doubling the occupied side from 2 to 4, 8, and finally the period.
At each step the current product is supported in a closed half-torus,
so R2.4 with the second argument 1 gives
`E F_current <= (E F_current Theta F_current)^(1/2)`.
After all directions there are exactly `B` reflected factors and the
outer exponent is `1/B`.

Closed cells share boundary faces. We keep their multiplicity: any one
original face lies in at most `2^d` of these cells, each carrying one
image. Consequently the sum of all image deficits is at most
`2^d Delta`. Positivity of the deficits and `t_d 2^d=1/2` now give

\[
 \boxed{E_\beta e^{t_d\beta\delta_p}
 \le \left(\frac{z_{\beta/2}}{z_\beta}\right)^{2^d/V}.}
 \tag{R2.5}
\]

This deliberately loses some harmless multiplicity constants. It never
treats the disseminated faces as independent. Powers-of-two periods
were imposed to make this direct dyadic proof sufficient; we do not
claim a rectangular all-even-period extension here.

With the notation of R1 define

\[
 A_{\beta,V}=\frac{3d}{2}\log\beta+
 \frac m2\log(16/\pi)-n\log c+8P-\log\pi_0,
 \qquad M_{\beta,V}=\exp(2^d A_{\beta,V}/V).
\]

Then, for `beta>=1`,

\[
 E e^{t_d\beta\delta_p}\le M_{\beta,V},\qquad
 E(\beta\delta_p)^k\le M_{\beta,V}\,k!\,t_d^{-k}.
 \tag{R2.6}
\]

`M_(beta,V)` is uniformly finite when `log(beta)/V` is bounded. The
constants are large and not useful as fitted numerical estimates; the
result is an analytic uniformity statement.

## 5. Actual integrated-star remainders

The pointwise R1 bound gives `Q<=beta sum_(j=1)^6 delta_j`. Generalized
Holder, on the original common measure, therefore yields

\[
 E e^{t_d Q/6}\le
 \prod_{j=1}^6(Ee^{t_d\beta\delta_j})^{1/6}
 \le M_{\beta,V},\qquad
 E Q^k\le M_{\beta,V} k!(6/t_d)^k.                        \tag{R2.7}
\]

Since `Q` depends only on the remaining staples, these are also exactly
the bounds under the true private-link marginal after Haar integration.
They imply

\[
 P(h<L/2)\le M_{\beta,V}e^{-3t_d\beta/8},\qquad L=6\beta.
 \tag{R2.8}
\]

On `h>=L/2`, the preserved ETD28 deterministic expansions imply

\[
 |\psi-Q|\le\frac{4Q+(8/9)Q^2}{6\beta},\qquad
 |R-q|\le\frac{2(Q+Q^2)}{\beta^2}.
\]

On the complement use `0<=psi<=6beta`, `0<=Q<=3beta`, and
`0<=R,q<=8`. Thus the *actual isotropic endpoint* satisfies

\[
 \boxed{
 E|\psi-Q|\le\frac{4EQ+(8/9)EQ^2}{6\beta}
       +6\beta M_{\beta,V}e^{-3t_d\beta/8}=O(\beta^{-1}),}
 \tag{R2.9}
\]

\[
 \boxed{
 E|R-q|\le\frac{2(EQ+EQ^2)}{\beta^2}
       +8M_{\beta,V}e^{-3t_d\beta/8}=O(\beta^{-2}).}
 \tag{R2.10}
\]

The big-O statements in R2.9–R2.10 require `M_(beta,V)` uniformly
bounded, as on the stated `log(beta)=O(V)` refinement paths. They do
not assert those rates from this bound alone at fixed `V`.
Here `q=partial_lambda Q` is evaluated at `lambda=beta`; the partial
derivative holds the two longitudinal couplings fixed. The expectations
are at the isotropic endpoint, not along the entire two-parameter
defect interpolation or an artificial action homotopy.

These bounds pay local moments and a local actual-mean expansion. They
do not pay the difference between two complete class-conditioned band
free energies, a boundary-source envelope, or a volume-summed measure
replacement. R3 attacks precisely that remaining inference.

## 6. Joint bad-face tail from the same reflection proof

This is a corollary of the R2 mechanism, not an additional ETD cycle.
It also gives a new, deliberately conservative input for later decoder
arguments without importing the old ETD11 joint-tail constants.

Color every positively oriented plaquette by its orientation and its
base vertex modulo four in every coordinate. There are

\[
 K_d=\binom d2 4^d
\]

colors. Within a color, place each face in a closed side-two block with
the same offset. Different faces occupy different blocks and their
block indices differ by even integers. Thus the usual reflected block
functions in the multi-function chessboard inequality are precisely
the same translated face function. Shared boundary faces are allowed;
their multiplicities have already been retained in R2.5.

For a set `S` of faces of one color, the repeated reflection
Cauchy–Schwarz argument (Biskup, Theorem 5.2, with the reflection
positivity proved in R2.4) gives

\[
 E\exp\left(t_d\beta\sum_{p\in S}\delta_p\right)
 \le M_{\beta,V}^{|S|}.
\]

Consequently, with any threshold `d_0>0`, put

\[
 p_{\rm new}=\min\{1,M_{\beta,V}e^{-t_d\beta d_0}\}.
\]

For an arbitrary finite set `F` of distinct original faces, choose its
largest color class and apply Markov's inequality. This proves

\[
 \boxed{P(\delta_p\ge d_0\ \text{for all }p\in F)
       \le p_{\rm new}^{\lceil |F|/K_d\rceil}.}       \tag{R2.11}
\]

Equivalently one may use the joint base
`p_eff=p_new^(1/K_d)` with exponent `|F|`. No face independence is
asserted. This has exactly the dyadic, uniform-coordinate-prior,
source-free scope of R2, not the larger scope or constants of every
historical ETD11 statement.

For the incoming ETD31 detour argument, **conditional on that argument's
separate topology and witness-counting hypotheses**, substituting this
base gives `p_rec<=min(1,2 p_new^(1/(6 K_d)))`. Its resulting leading
decoder exponent is `t_d d_*/(12 K_d)`, where
`d_*=1-cos(pi/4)`. In four dimensions this is `d_*/589824`, rather than
the inherited `d_*/48`. This comparison records the correct weaker
constant; it is not a complete independent audit of that decoder.

## 7. Whole-path moment adapter after late ASR20 intake

This is another corollary of the same R2 reflection mechanism, with
**zero additional cycle count**. The incoming
[ASR20 AT3](../../actual-signed-reserve-twenty-20261208/coarea_tail/REPORT.md)
retains total negative-route action instead of selecting one bad face
per column. Its unit-cell moment theorem has an inherited RP premise.
We supply a separate, weaker coefficient using only the RP and side-two
color classes already proved here.

For any finite set F of distinct original faces, generalized Holder
over the \(K_d\) colors in Section 6 gives
\[
 \boxed{E\exp\!\left(\frac{t_d\beta}{K_d}
                      \sum_{p\in F}\delta_p\right)
 \le M_{\beta,V}^{|F|/K_d}.}                              \tag{R2.12}
\]
Indeed each color expectation with exponent \(t_d\beta\) is at most
\(M_{\beta,V}^{|F_{\rm color}|}\); take its \(1/K_d\) power and
multiply, including empty colors. This argument does not require
independent faces.

Now use the original L-leg posterior experiment, with each full leg
having the actual source-free marginal after outer averaging. Let
\(M_{\rm col}\) be its transverse column count and w its band length.
Each leg has \(M_{\rm col}w\) distinct longitudinal faces. A negative
sewn center path has antipodal endpoints in every column, so the
elementary squared-chord bound gives
\[
 \sum_{\ell=1}^L E_\ell\ge \frac{2M_{\rm col}}{Lw}.
\]
This is the same actual marginal/geometry hypothesis as ASR20 AT3;
L=4 is supplied by the inherited actual route construction. Holder
over the L legs applies even when they are dependent. R2.12 and
exponential Markov therefore give
\[
 \boxed{
 E_{\rm out}P_{\rm neg}
 \le\min\left(1,\exp\left\{\frac{M_{\rm col}}{K_d}
 \left[w\log M_{\beta,V}-\frac{2t_d\beta}{L^2w}\right]\right\}\right).
 }                                                       \tag{R2.13}
\]
When
\[
 w^2\le\frac{t_d\beta}{L^2\log M_{\beta,V}},
\]
the right side is at most
\[
 \exp\!\left[-\frac{t_d\beta M_{\rm col}}{K_d L^2w}\right].
                                                               \tag{R2.14}
\]
For d=4,L=4 the coefficient \(t_d/(K_dL^2)\) is \(1/786432\).
With uniformly bounded M, this excludes accumulation of the stipulated
four-route reserve on sufficiently small fixed multiples of
\(\sqrt\beta\), including a deterministic collection of at most N3
bands on the stated logarithmic-coupling physical refinement:
the exponential in \(M_{\rm col}\sqrt\beta\) dominates that band count.

Only the dyadic, uniform-coordinate-prior, source-free scope of R2
has been proved here. The wider unit-cell geometry, its stronger ASR20
constants, arbitrary sources, and the intended mesoscopic
\(w=O(\beta\log M_{\rm col})\) regime do not follow. Attribution:
ASR20 supplies the coincident matched-normalization and whole-path
attack; our periodic closing-tree exponent and cochain RP proof are
separately derived inputs. No exclusive novelty is claimed.

## 8. Review and evidence scope

An independently tasked same-team review reconstructed R2.4 including
the forbidden normal flux characters and checked the closed-cell
multiplicity. It is an internal review, not a different-model or Lean
certificate. The associated geometric program checks cell support,
twist flux relocation and dissemination multiplicity on explicit tori;
the proof above covers the stated family. No Gibbs data or inherited
joint-tail numerical count is used.
