# ETD17 R1–R2 — actual alignment and O(4) polar reference review

2026-12-07. Inspected repository HEAD:
`aa1ab7f2ee49fe6f4ecc0a6d21b187b2bb4f745b`.
Reviewed file:
`research/convergence-airy-gccr-20261206/ETD17-BINGHAM-HEAT-CLOCK.md`,
principally R1–R2; R6–R9 read for physical routing only.

Reviewer: physical-block workstream, separately from the ETD17 author in the
current shared research collaboration. **Internal scoped analytical review;
zero new ETD cycles.** No external Fable audit or Lean verification. The
ETD17 archive/script was **not** re-run, and none of its reported numerical
counts are certified by this review.

## Disposition

**SCOPED PASS for R1–R2**, conditional on the already reviewed ETD11 R1 joint
tail in its original admitted law and geometry. No blocking algebraic error
was found. The statements correctly exclude a specific bare full-width
absolute-price rotor strategy; they do not exclude confinement or all possible
collective coarse-graining schemes.

Two explicit interpretation guards should accompany integration:

1. R1–R2 probability statements use the **untilted coordinate-H periodic
   common Wilson law**. The general introductory promise to retain sources
   must not be read as making this tail estimate source-uniform. Additional
   source weights require a separate density/moment price. The pointwise
   alignment statements remain valid without that probability conclusion.
2. An O(4) isometry is a legal radial **comparison reference** on S3. It is
   not being asserted to be a gauge symmetry of every original Wilson term.
   All changed terms, endpoint transport and mark-dependent scalars remain
   payable.

## 1. Energy notation and the true mark

ETD17 writes

\[
E_z^{\rm align}=\sum_{x=1}^{w}W_{z,x},
\]

where W is the original twist-corrected `(2,3)` Wilson half-trace. PB1 instead
writes

\[
E_z^{\rm def}=\sum_x(1-W_{z,x})=w-E_z^{\rm align}.
\]

These are different quantities, with opposite monotonicity. With
`d_z=sum_alpha |D_(z,alpha)|`, both papers use precisely the same inequality:

\[
E_z^{\rm align}\le |H_z|+d_z
\quad\Longleftrightarrow\quad
|H_z|\ge w-E_z^{\rm def}-d_z.                         \tag{A1}
\]

The central sign must multiply both the H and D terms of the exact R6
identity. Using uncorrected plaquette traces in the alignment event would
break the inference under twisted sectors; ETD17's stated corrected-field
convention avoids that error.

## 2. R1 joint-event estimate and rounding

If at most `w/8` faces satisfy `W<3/4`, then the worst allowed values on them
are -1 and hence

\[
E_z^{\rm align}\ge \frac34\frac{7w}{8}-\frac w8
=\frac{17w}{32}>\frac w2.                            \tag{A2}
\]

Consequently, `E_z^align<w/2` requires more than `w/8` faces with deficit
`1-W>1/4`. Selecting a witness of size `ceil(w/8)` is legitimate, including
when w is not a multiple of 8; the strict inequality can only strengthen the
witness count. The ETD11 event with deficit at least 1/4 contains this
strict-deficit event. Thus

\[
\mu\{\exists z:E_z^{\rm align}<w/2\}
\le\delta_{\rm align}
:=\min\{1,N_3 2^w p_\beta(1/4)^{w/8}\}.              \tag{A3}
\]

One may use `ceil(w/8)` in the exponent for a slightly stronger bound.
For `0<=p<=1`, replacing it by `w/8` only weakens the upper bound. The
`2^w` combinatorial estimate is conservative and valid. No independence of
faces or layers is used.

The inherited tail applies to specified corrected faces under the full
coordinate-subgroup H mixture, with its original partition-weighted label
law and the admitted dyadic/even site-reflection geometry. It cannot be
applied after fixing an arbitrary static twist, arbitrary endpoints, a
private source, or a modified coarse effective action.

## 3. Retained-shape event and actual common mass

On the high-alignment event, `C_B<=1/4` implies

\[
|H_z|\ge w/2-1/(4\beta)\ge w/4
\]

once `beta w>=1`. Therefore

\[
S_B\le\frac{6n_B}{\beta w}\le\frac{6N_3}{\beta w}.  \tag{A4}
\]

All intervals are covered simultaneously because the high-alignment event
was imposed on all longitudinal layers. An adaptive choice of interval
cannot evade (A4), and no union bound over exponentially many intervals is
needed.

The fact that `E_z^align` depends on private roots does not invalidate the
retained-shape implication. For sufficiently fine spacing, no full
configuration extending a good retained record can lie in the
high-alignment event. Its marginal probability under the true retained law
is therefore bounded by (A3). The retained law must be obtained by actual
disintegration, including the outer factor and the true block masses:

\[
dQ(R)\propto A(R)\prod_B[Z_{B,0}(R)+Z_{B,1}(R)]dR.
\]

Moving allocated center marks to a canonical total-parity representative
preserves corrected plaquettes and the relevant tensor norms. Equal
allocation multiplicities then recover the same admitted coordinate-H
joint law. Neither uniform Haar shapes nor unweighted normalized block
kernels can replace this Q. R1 is consistent with this requirement; it does
not prove a new tail bound for the conditional slab law at each fixed
exterior.

## 4. Physical refinement really makes the displayed bounds degenerate

For fixed positive physical lengths,

\[
w=N_0N_1\asymp a^{-2},\quad N_3\asymp a^{-1},\quad
\beta(a)=(b+o(1))\log(1/a),\quad b=11/(3\pi^2)>0.
\]

Then `N3/(beta w)=O(a/beta)->0`. With
`log p_beta(1/4)=-beta/16+O(log beta)`, eventually

\[
\log\delta_{\rm align}
\le \log N_3+w\log2-\frac{\beta w}{128}
                +O(w\log\beta)\longrightarrow-\infty.
\]

Thus R1's simultaneous good-event exclusion is a true consequence at the
stipulated cutoff tuning. It is not a constructive proof that this tuning
selects the required physical continuum theory. Collapsing a transverse
physical dimension, changing w's scaling, or inserting an unpriced source
would change the conclusion's hypotheses.

## 5. R2 polar minimization and compensation

Write the true marked longitudinal form as
`eta_z g_z^T T_z g_(z+1)`, with unit quaternion coordinate vectors. If
`sigma1>=...>=sigma4>=0` are T's singular values, every `c>=0,O in O4`
satisfies

\[
\|T-cO\|_{\rm op}\ge
\max\{|\sigma_1-c|,|\sigma_4-c|\}.
\]

For an SVD `T=U diag(sigma) V^T`, take `O=UV^T`. Its residual norm is exactly
the right-hand side, also when T is singular after an orthogonal completion.
Minimization over c gives

\[
c_*=(\sigma_1+\sigma_4)/2,\qquad
\min_{c,O}\|T-cO\|_{\rm op}=(\sigma_1-\sigma_4)/2.    \tag{A5}
\]

The absence of a determinant constraint is justified for this comparison:
S3 Haar is invariant under all O(4) isometries, the radial kernel
`exp(beta c g dot h)` is O(4)-invariant, and every such isometry commutes
with the antipodal center action. On each spherical harmonic degree its
pullback is unitary. Hence the inherited all-mode radial-kernel estimate is
unchanged by the successive endpoint transports. One must keep every
`Z4(beta c)` and any common scalar removed from a site potential.

The same eta must multiply T and its `cO` reference. The comparison does
not authorize independent relabeling of one sector's endpoint transport
or deletion of a marked scalar. It also does not imply that all original
Wilson interactions are invariant under the chosen O(4) transformations.
Their actual residuals remain in the paid comparison.

Since

\[
\sigma_1(T_z)\ge|g_z^TT_zg_{z+1}|=|E_z^{\rm align}|,
\]

the high-alignment event forces `sigma1>=w/2`. For **any** candidate
reference with `beta sum_z ||T_z-c_zO_z||<=1/4`,

\[
c_z\ge\sigma_1(T_z)-\|T_z-c_zO_z\|
\ge w/2-1/(4\beta).                                 \tag{A6}
\]

Thus R2's same inverse-stiffness obstruction follows. Midpoint subtraction
of a Bingham site potential is a valid absolute-price improvement only when
its scalar midpoint and half-oscillation are both accounted for. It does
not weaken (A6).

## 6. What PB1 adds beyond R1–R2

The concurrent ETD17 result excludes the **fixed small-price/large-reserve
good event**. PB1 proves a stronger statement about the entire displayed
absolute comparison envelope, including configurations with large price:

\[
\mathbb E_Q\prod_B\rho_B\longrightarrow1.
\]

The extra step is the small-price/large-price dichotomy. A large discarded
price does not rescue a contraction certificate: it drives its tanh upper
bound back toward one. This is not a conclusion about the true twist bias.
The difference in strength should be retained in the integration record;
the overlapping energy-alignment lemma should not be counted twice as a
new discovery.

### Zero-cycle extension to the O(4) adapter

The same PB1 argument applies to an R9-style envelope built from the R2
radial reference. Let its paid price C_B dominate
`beta sum ||T_z-c_z O_z||`. On the R1 alignment event:

* If `C_B<=beta w/4`, then `c_z>=w/4` and
  `S_B<=6n_B/(beta w)<=log2` eventually. Its R7 envelope is trivial.
* Otherwise, its tanh envelope is at least `1-2 exp(-beta w/2)`.

For K such blocks with a common width w, it follows under the same original
untilted law that

\[
\mathbb E_Q\prod_{B=1}^K\rho_B^{\rm polar}
\ge1-\delta_{\rm align}-2K e^{-\beta w/2}
\longrightarrow1                                      \tag{A7}
\]

for polynomially many blocks. This is an **integration corollary of PB1's
proof**, not an additional ETD cycle or a claimed replay of ETD17's numerical
experiments. Arbitrary even reweightings or arbitrary source tilts are not
covered; an eligible source requires the separately stated Hölder price.

## 7. Physical handoff to R6–R9

The positive auxiliary heat clocks offer a different exact representation,
and the pointwise posterior truncation mechanism can preserve sources that
the chessboard probability estimate does not allow. These are distinct
claims and should remain separately scoped.

For physical routing, R8 correctly retains the four-dimensional shared-link
obstruction: a free lattice link participates in several face factors, so
positive times alone do not turn the full network into a series convolution.
R9's corrected-sign posterior also explains why short-clock exclusion is
not itself a small active-bond estimate: aligned positive plaquettes still
have mean center bias at least the original `tanh(beta |Re g|)`.

These notes do not constitute a full independent proof audit of R6–R9.
They support the common next target: retain high longitudinal stiffness,
then integrate the class-changing shared shapes and transverse interfaces
with their original mass and source, or prove a genuinely relative
correction-weighted tensor comparison. Merely replacing the reference by its
optimal O(4) radial factor, or absorbing large center-even cores, does not
pay that input.

**Final status:** R1–R2 pass in the displayed scope; PB1 supplies the
additional whole-envelope degeneration. Physical class balance, source/full
spectrum, spatial extension and continuum phase matching remain OPEN.

