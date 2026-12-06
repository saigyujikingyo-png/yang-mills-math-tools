# Exact coarse action, relative error budget, and remaining physical inputs

2026-12-06. This is a conditional interface and finite-dimensional algebraic
derivation for the fourth Neon reply. It does not assert a completed
four-dimensional Yang--Mills renormalization construction. The incoming text
omits several displayed formulas; the definitions below are explicit
reconstructions, not quotations of those missing formulas.

## 1. What an exact RG output must retain

Fix a finite physical box and all eight temporal twist labels
`k=(k1,k2,k3)`, together with the compared spatial magnetic bit `m=m23`.
An exact blocking kernel, normalized for each fine configuration and compatible
with these boundary conditions, can push each unnormalized Wilson measure to
the same coarse configuration space. Integrating the coarse measure must give
the original `Z(k,m)`, including its relative normalization. Separately
normalizing each sector and forgetting its normalization constant destroys
the quantity to be estimated.

Assume that this output has a positive density relative to a common coarse
Haar measure. Write each coarse SU(2) edge as
`Q_E=(-1)^Sigma_E q_E`, with a measurable SO(3) lift `q`. At fixed `q`, every
strictly positive density on the finite binary variables
`y=(Sigma,k,m)` has the exact Walsh expansion

\[
 \log W_\ell(q,y)
 =J_0(q)+\sum_{a\ne0}J_a(q)(-1)^{a\cdot y}.
\tag{R1}
\]

This elementary expansion establishes existence of a positive active-constraint
representation: for each real coefficient, put
`j_a=|J_a|` and `(-1)^z_a=sign J_a`, and use

\[
 e^{j_a(-1)^{z_a+a\cdot y}}
 =e^{-j_a}\bigl[1+(e^{2j_a}-1)
          \mathbf1_{a\cdot y=z_a}\bigr].
\tag{R2}
\]

It does **not** establish locality, bounded activities, sparse incidence,
reflection positivity of an effective transfer, or the weighted Peierls
condition in `CB3A-MIXED-CENTER-PEIERLS.md`. General blocking produces multi-loop and higher
representation interactions. In SU(2), every integer-spin character is
center-blind, and every half-integer-spin character is center-sensitive.
For a loop or spin-network term, its actual binary row is determined by
the total edge parities; repeated traversals can cancel these parities.
There is no justification for retaining only spin `1/2` among the latter.

The common background `e^{J_0(q)}dq` must be blind to **all** binary variables
being compared or summed, including `k` and `m`. Being invariant only under
coarse link-center flips is insufficient. For example, a term with binary row
`d_a=0, t_a=1` depends only on `m`; it may have no coarse link boundary at all,
but contributes directly to the imbalance. It cannot be hidden in a common
SO(3) background or discarded as a vacuum constant.

For a local loop term, its bounding 2-chain and its twist coupling must be
specified consistently. The loop boundary alone does not fix its pairing
with a nontrivial torus twist. Global rows that do not satisfy the local
filling hypotheses must be bounded separately.

The finite check `rg_interface_checks.py` integrates a positive four-leg
binary star. Its effective log density has a nonzero four-spin coefficient:

\[
 e^{16J_{1234}}
 =\frac{41^2\,9^6}{15^8}\ne1.
\tag{R3}
\]

This is a simple exact counterexample to closure of a pair-interaction
ansatz under marginalization, not a simulation of a gauge RG. A second exact
example generates a twist-only factor `1+(-1)^m/6` after integrating one
binary variable; dropping it changes `b=1/6` to zero.

## 2. A partition-ratio error lemma

Let `bar Z_m` be a proposed coarse approximation and `Z_m` the exact result,
on a common space for each sector, with positive densities related by

\[
 w_m=e^{R_m}\bar w_m.
\]

Suppose a common constant can be subtracted so that, for every sector and
every configuration (including all shared temporal labels `k` before
neutral averaging),

\[
 R_{\min}\le R_m\le R_{\max},\qquad
 \omega=R_{\max}-R_{\min}.
\tag{R4}
\]

Writing `F=log(Z_0/Z_1)` and `bar F=log(bar Z_0/bar Z_1)`, positivity gives

\[
 \boxed{|F-\bar F|\le\omega.}
\tag{R5}
\]

Indeed, each `Z_m/bar Z_m` lies in `[exp(R_min),exp(R_max)]`.
The difference of its two logarithms therefore lies in `[-omega,omega]`.
For `b=tanh(F/2)` and `bar b=tanh(bar F/2)`, this yields

\[
 \boxed{|b|\le
 \tanh\!\left(\operatorname{artanh}|\bar b|+\omega/2\right).}
\tag{R6}
\]

Equivalently, if the multiplicative remainder lies in the common interval
`r_min <= exp R_m <= r_max`, define
`d=(r_max-r_min)/(r_max+r_min)`. Then the bound is purely rational whenever
the input bounds are rational:

\[
 |b|\le\frac{|\bar b|+d}{1+|\bar b|d}.
\tag{R7}
\]

The same result holds if (R5) is proved directly for the relative free
energy, without a global pointwise oscillation estimate. This latter route
can be much stronger: a sum of local absolute errors usually grows with the
number of cells, whereas most vacuum contributions must cancel in the
magnetic-sector comparison. Sector-dependent additive constants cannot be
subtracted independently without paying their difference in (R5).

For the illustrative target `b_* = 1/40000` and an approximate bound
`|bar b| <= 1/100000`, the permissible error in (R5) is

\[
 \omega\le2\left[\operatorname{artanh}(1/40000)
                 -\operatorname{artanh}(1/100000)\right]
 \simeq3.000000000975\times10^{-5}.
\tag{R8}
\]

This example displays the size of the missing relative-error budget. It
does not establish that an RG construction achieves it, nor that this
illustrative `b_*` suffices for an unproved spatial-ascent theorem.

## 3. APE or block-smoothed configurations do not provide this certificate

A deterministic gauge-covariant smoothing map has a well-defined pushforward
law. It is useful for diagnostics. Applying the bare Wilson activation rule
with a fitted coupling to its output generally creates a different active
ensemble from the exact pushforward law in (R1). Consequently, a measured
decrease of a redefined coarse detector cannot by itself be substituted for
the original `b`.

A valid diagnostic records which law is sampled and can compare several
candidate coarse actions. A valid certificate additionally supplies either
the complete relevant effective action with its twist incidences and
relative normalizations, or a bound such as (R5) for the replacement. The
same care is needed at both time lengths `T` and `2T`: independently fitted
actions need not arise from powers of one positive transfer operator.
If the output keeps only a time-dependent common factor `c(T)`, it
cancels between magnetic sectors at the same `T`, but its contribution
`2 log c(T)-log c(2T)` must still be retained in an absolute thermal
purity comparison. Twist-ratio accuracy alone does not pay that budget.

## 4. Two limits that must remain distinct

The existing `NEON-III-CENTER-BALANCE.md` proves detection tends to one on a
**fixed finite lattice** as `beta -> infinity`. It uses compactness, the
actual corrected Wilson action, and a finite union of activation failures.
It does not exchange this limit with lattice refinement.

At fixed physical box size, `a -> 0` increases the number of plaquettes.
The classical estimate `1-|w_p|=O(a^4)` for a smooth background is not a
uniform assertion about unsmoothed quantum Wilson samples. Nor does a
vanishing one-plaquette inactivity probability prove persistence of a
winding active witness on a growing torus. The exact deleted-stack example
in `CB3A-MIXED-CENTER-PEIERLS.md` has each 23 face inactive with probability
`1/(N2*N3) -> 0`, while the detector is zero in every realization.
This example refutes the inference from marginals alone; it does not assert
that this deletion law is a Wilson ensemble.

The coefficient in the incoming one-loop scaling expression is consistent
with the convention `beta=4/g_0^2`: using
`b0=11/(24*pi^2)` and `1/g_0^2 ~ 2*b0*log(1/(a*Lambda))` gives
`exp(-2*beta) ~ (a*Lambda)^(22/(3*pi^2))`, up to logarithmic corrections.
Correctness of this formal leading coefficient does not supply the missing
many-plaquette probability estimate. See the primary-source inventory in
`SOURCES.md` for the convention and the distinction between perturbative
scaling and a proved uniform RG bound.

Likewise, fixing a small but nonzero physical box fixes its renormalized
scale and does not itself take `g(L)` to zero. A small-volume semiclassical
limit and a continuum limit at that fixed volume are separate operations.
No universal numerical Casimir barrier is inferred here from the incoming
order-of-magnitude ranges.

## 5. What the finite theorem accomplishes and what is still required

The Peierls theorem is group-blind once its positive binary representation
and activity bounds hold. It applies to a sufficiently strongly coupled
U(1) model with the same incidence data as well. It must not be advertised
as a new group-theoretic exclusion of U(1).

The proposed non-Abelian input is instead a proof that the **actual** SU(2)
Wilson trajectory reaches a fixed physical scale where the complete
center-sensitive activity family, including its tails and twist-only
terms, satisfies the criterion with a controlled relative error. A running
coupling described only as `O(1)` does not prove that criterion. Classical
twist eaters, local monopole density, or a small average plaquette are also
insufficient substitutes for its quantified hypothesis.

Bałaban's 1989 paper is a primary source on ultraviolet stability. The
publisher abstract explicitly identifies that scope. We do not extract
from its abstract a quantitative continuation into the infrared activity
window used here. No new implementation of the Bałaban--Dimock program has
been completed in this packet.

Finally, a small single magnetic imbalance is only one input to the desired
physical contraction. The actual neutral heat-trace purity, all required
electric sectors, transfer compatibility at the two time lengths, and a
Wilson spatial gluing/ascent theorem remain separate obligations. The
`sector-weight-20261206` packet gives the conditional spectral interface.
Its fixed-box purity floor must not be imposed on an arbitrarily large
physical volume: even independent massive oscillators violate that global
purity-floor demand while retaining their mass gap.

The current concrete endpoint is therefore a certified finite-box
center-balance criterion and an explicit budget for transporting it through
an approximate coarse action. The continuum mass gap is still open.
