# Reconciliation with the concurrent 6.2 ETD08 packet

Date 2026-12-06. Concurrent input:
[ETD08-TEN-TRIGGERS.md at de79e8b2fd76d502db07bb3ac80af6baf71c0fe7](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/de79e8b2fd76d502db07bb3ac80af6baf71c0fe7/research/convergence-airy-gccr-20261206/ETD08-TEN-TRIGGERS.md).

That packet arrived after our ten cycles had completed. It was fetched and
fast-forwarded without overwriting the four local governance changes or
the new packet. Its ten cycles are **not** added to our ten-cycle count.
Three targeted mathematical reviews were then performed; they are reviews,
not new ETD cycles. Its later executable and check record arrived in
commits 91c454d and 2f69cf2; the state update 223ea1e was fast-forwarded
as well. The author check record was read and preserved. Its complete
outside-source audit and executable were not independently replayed here;
our separate exact law-normalization check is recorded in REPLAY.json.

## 1. Which results reinforce or upgrade our interfaces

| Concurrent result | Relation to this packet | Review |
|---|---|---|
| R1–R2 actual thin-holonomy mixing and convex microscopic frame obstruction | Reinforces CM01. R2 covers a broader pointwise convex-frame family in its small-epsilon asymptotic regime; CM01 supplies a separate explicit finite-beta probability bound for the tree/axis family. Neither is a lower bound on actual free energy | [UV review](CONCURRENT-ETD08-UV-REVIEW.md) |
| R3–R4 raw odd-observation screening and incomplete raw coordinates | A fast observable subspace does not cover every slow source. This is compatible with WS single-use attenuation and its repeated-source/normalization limits | Same review |
| LF1 exact longitudinal-layer product | Pays one specific joint-observable interface demanded by RR: after restoring fine links and fixing the genuine non-longitudinal skeleton, the private layers factor exactly | [Layer review](CONCURRENT-ETD08-LAYER-REVIEW.md) |
| LF2 actual layer boundary connectivity | A legitimate same-skeleton local target. Its bare high-temperature envelope still has no useful weak-coupling physical value | Same review |
| SK1/SK2 and EB1–EB3 | A localized heat-trace/marked-entropy route complementary to BC grounded occupation. Both reject stationary average loss as sufficient | [Entropy review](CONCURRENT-ETD08-ENTROPY-REVIEW.md) |

LF1 must not be broadened to an arbitrary coarse factorization. Equality
of allocations having the same parity is established **after integrating
the skeleton**, by a top-endpoint center gauge transformation which also
changes the last temporal links. Seam relocation at a fixed skeleton is
not asserted. Conditional independence is then used only in the explicit
fine-link layer representation, with the original boundary terms and
static backgrounds retained.

## 2. A useful joint corollary: relative layer errors cost only one half

This is an integration of already derived lemmas, not an eleventh ETD
cycle or a newly paid physical input.

Fix physical bridge endpoints $A,B$ and an actual LF1 skeleton $\eta$
(including its discrete labels). Write the actual positive layer weights
as $Z_j(s\mid\eta,A,B)$, $s\in\{0,1\}$. Suppose computable positive
comparison weights $\widehat Z_j$ have a **proved same-condition** error

$$
R_j(s)=\log\frac{Z_j(s)}{\widehat Z_j(s)},\qquad
|R_j(0)-R_j(1)|\le\kappa_j.
\tag{CI1}
$$

RR2 or RR3 may provide this error only after all actual marked integrals,
label-dependent prefactors, exceptional backgrounds and hypotheses are
paid. It is not an assumed consequence of a small unmarked RG residual.

Put $F_j=\log[Z_j(0)/Z_j(1)]$, and define $\widehat F_j$ similarly. Then

$$
|F_j-\widehat F_j|\le\kappa_j,
\qquad
C(F_j)\le C(\widehat F_j)+\kappa_j/2,
\quad C(F)=\log\cosh(F/2).
\tag{CI2}
$$

The first assertion is the exact difference of CI1 at the two signs.
The second follows from $C'(F)=\tfrac12\tanh(F/2)$, hence the global
one-half Lipschitz constant.

Choose a measurable tie-broken index

$$
j_*(\eta)=\arg\min_j\{C(\widehat F_j(\eta))+\kappa_j(\eta)/2\}.
$$

Keep the **actual** skeleton marginal, all other conditional layer sign
laws, and every actual interior conditional on its sign. Replace only
the sign of layer $j_*$ by a fair bit. LF1 gives conditional independence
of these signs, so the resulting reference has balanced total parity.
The conditional KL chain rule gives exactly

$$
D(\widehat\nu_{A,B}\Vert\nu_{A,B})
=\mathbb E_{\eta\mid A,B}^{\rm actual}C(F_{j_*}(\eta))
\le
\mathbb E_{\eta\mid A,B}^{\rm actual}
\min_j\left[C(\widehat F_j)+\frac{\kappa_j}{2}\right].
\tag{CI3}
$$

If the allocation space is pushed to canonical parity variables, data
processing changes equality to a valid upper bound. The minimum stays
inside the actual skeleton expectation. There is no sum over all layer
errors because only one sign is changed; the original skeleton, however,
has not been approximated for free.

For EB3 the outer measure is specifically

$$
\varpi_m(dA,dB)
=\pi_{\rm therm,m}(dA)\,Q(A,dB),
\tag{CI4}
$$

where $Q$ is the actual Perron-normalized even block kernel. Thus CI3
identifies the concrete target

$$
\mathcal K_m=
\mathbb E_{(A,B)\sim\varpi_m}
\mathbb E_{\eta\mid A,B}^{\rm actual}
\min_j\left[\log\cosh(\widehat F_j/2)+\kappa_j/2\right]<\infty
\tag{CI5}
$$

uniformly in the required refinement at fixed physical geometry. A
separate actual heat-trace bound is still needed by EB3. CI5 has not
been proved for weak-coupling Wilson theory. If CI1 is known only on a
certified set of skeletons, its complement requires its **actual entropy
contribution**; a bare reference bad probability cannot replace it.

CI1–CI5 apply at a fixed static background. Combining the backgrounds
requires uniform bounds for every required background, or an explicitly
constructed joint operator with its own Perron and thermal laws. A bare
prior mixture of separately Perron-normalized kernels is not that law.

The relative-RG agent independently checked CI1–CI3, including the
one-half constant, conditional independence, direction of KL and the
position of the minimum. See its layer review.

## 3. Three actual laws that must not be interchanged

With $Q$ reversible relative to $\pi$, define $H_m=\operatorname{Tr}Q^m$.

| Law | Role |
|---|---|
| $\pi(dA)Q(A,dB)$ | Stationary Doob pair; its average loss or entropy can miss rare slow modes |
| $\pi_{\rm therm,m}(dA)Q(A,dB)$ | EB3 thermal weighting of the starting point, followed by the original even transition; this is CI4 |
| $\omega(dA,dB)=Q(A,B)^2\pi(dA)\pi(dB)/H_2$ | Reflected two-block/HS comparison; its marginal is thermal at power two, but its conditional transition is generally not $Q$ |

The entropy review supplies an explicit reversible positive center
control showing why this distinction matters. For stationary rare mass
$\pi(B)=\epsilon$, let $Q=(1-\epsilon)I+\epsilon\Pi$ and let the odd block
have only $S_{BB}=(1-\epsilon)Q_{BB}$. The stationary mean of the minimal
balanced-reference entropy tends to zero although $\|S\|\to1$.
For fixed $m$, the actual thermal mass of $B$ tends to $1/2$ and the
corresponding entropy mean diverges logarithmically. The correct thermal
law therefore detects precisely the slow mode missed by the stationary
average. This is a finite control, not a claimed Wilson realization.

## 4. Small but necessary repair: the bad set must act on the right space

A freely chosen balanced reference need not be gauge/center equivariant.
Consequently its endpoint entropy $D_A$ is not automatically invariant.
If SK2 is applied only on the physical/even Hilbert space, multiplication
by $\mathbf1_{\{D_A>d_0\}}$ cannot be used without this qualification.

There is a repair with no increase of the thermal average. Let $G$ be the
compact symmetry group, assume the actual kernel and thermal law have the
stated symmetry, and replace

$$
D_A\quad\hbox{by}\quad
\overline D_A=\int_G D_{gA}\,dg.
$$

The actual killing $k(A)$ is invariant. From the endpoint entropy bound
$k(A)\ge\tfrac12e^{-2D_{gA}}$ for every $g$, integration and Jensen give

$$
k(A)\ge\tfrac12e^{-2\overline D_A},\qquad
\mathbb E_{\pi_{\rm therm,m}}\overline D
=\mathbb E_{\pi_{\rm therm,m}}D.
$$

The bad set defined by $\overline D$ is invariant and the original
thermal budget is unchanged. An alternative is to state SK2's compression
on the full ambient $L^2(\pi)$, where invariance of the multiplier is
unnecessary. The targeted review records both options; the qualification
must travel with a physical-space application of EB3.

## 5. Joint next attack

The most concrete merged target is now CI5 on the exact LF1 marked
skeleton, with RR source-relative prices and all endpoint/thermal weights
kept. BC3 supplies a parallel direct form route through $d_h-\varepsilon_h$;
it may be preferable when a useful local occupation certificate is
available without a global excitation-trace estimate. WS3 remains the
route for recovering signed cancellation discarded by either absolute
envelope. None of these alternatives has yet supplied the missing
uniform non-Abelian physical constant, full spectral coverage, spatial
extension or continuum matching.
