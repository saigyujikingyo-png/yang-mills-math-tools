# Late concurrent ASR20 and ETD30B intake

Date: 2026-12-08. Observed live head:
`10e058e3b34d2b09ab4b1ede226e79eb94182a45`.
The complete ASR20 and ETD30B top reports were read. Collaborators performed
the scoped checks below. This is not a full audit of either new packet or its
twenty-event ledger; their executable suites were not replayed here. Intake
and the direct adapters below add ZERO ETD31B events.

## Versions preserved

- ASR20 proof/data: `264a3e45d7f725b119e2b24fc198d1fce0ea4cd6`;
  its navigation commit `a2ab6fc7dd543155b6affefe624bcf6f0e9583b8`.
- ETD30B proof/data: `225e6dd21bf81c0ffccbd47c58b6a7dac0b55e47`;
  shared navigation reconciliation `10e058e3b34d2b09ab4b1ede226e79eb94182a45`.

These arrive after the earlier ETD30 reflection, ETD31 long-holonomy,
ETD30-WORD-FIBER and ETD32 skeleton work. Publication preserves all histories,
gate IDs and source contracts. The shared current collective-quotient,
phase-cycle row-occupation, word-fiber and pinned-boundary gates remain OPEN.

## 1. ASR20's signed potential can be used by our actual grounded flow

The actual operators agree: `B=T* T`, `D=Q* Q`, pointwise `C=|B|`,
and `d=1-C1`. ASR20 constructs a normalized actual-D four-cycle measure
and obtains a nonnegative multiplication potential

\[
 I-B\succeq M_\ell,\qquad \ell=d+\kappa_4/8.
\]

The four-cycle phase is the product of signs of B, weighted by products C/D.
It is not the earlier raw four-leg posterior frustration probability. Their
energy/tail estimates cannot be moved between definitions without a comparison.
The original-law distribution and accumulated lower tail of ell are still open.

Our row proof was stated with a ground `ell<=d`. The following immediate
variant uses the stronger signed potential without pretending that `ell<=d`.
For `g=|f|`, set `L_T(f)=||f||^2-||Tf||^2`. Pointwise domination gives

\[
 \mathcal E_D(g,g)
 \le\|f\|^2-\langle g,Cg\rangle
 \le L_T(f),\qquad
 \int\ell g^2\,d\pi\le L_T(f).
\]

For any actual flow to ground ell with the same divergence and energy R_S as
in RR2, weighted Cauchy--Schwarz therefore yields

\[
 \left(\int_S g\,d\pi\right)^2
 \le R_S\left[\mathcal E_D(g,g)+\int\ell g^2d\pi\right]
 \le2R_SL_T(f).
\]

Thus the SAME bounded-marker estimate survives:

\[
 \|Tf\|^2\le m-\frac{(m-r)_+^2}{2R_S},
 \qquad |f|\le1,\quad m=\|f\|^2,\quad r=\pi(S^c).
\]

The proof now uses L_T rather than claiming both terms are controlled by
`L_C(|f|)`. This is a direct uncounted adapter; it does not construct an actual
Wilson flow or give an occupation estimate. It preserves the original
compatible actual q, pi, source and outer law.

The killed-C route remains different: `h_k=1-C^k1` and its actual D-hitting
proof use the literal killing probability d. Replacing d by the larger ell
in that hitting argument is not justified without a new domination theorem.
ASR20's stale-neighbor transport counterexample also reinforces the need to
recompute actual conditional messages after moving neighboring variables.

## 2. The new actual energy upper bound matches our local lower scale

ETD30B was additionally read at its full packet README and R2 sections1--5
contract/formula level. Its R1 matched periodic-tree upper energy estimate is
source-free and isotropic, with positive zero-class prior pi0 and the specified
`log beta=O(V)`, `-log pi0=O(V)` regime. In this scope, the existing pointwise
Gram/plaquette comparison gives `E R_e=O(1/beta)`, sharper than the older
`O(log beta/beta)` upper bound quoted in our local proof. ASR20 independently
records a matched original-law energy bound with its own stated hypotheses.

Combining that imported upper bound with ETD31B's actual
`E R_e>=m_beta~3/(4 beta)` gives

\[
 \mathbb E R_e=\Theta(\beta^{-1})
\]

in the INTERSECTION of the source-free isotropic, prior and scale contracts.
The upper-bound proof is attributed to the concurrent packets, not recounted
as ETD31B. This strengthens the ultraviolet interpretation of the remaining
angular response. It still does not estimate a signed two-band cumulant.

ETD30B R2's exponential scaled-Gram and local expansion-error estimates have
a narrower contract: source-free uniform coordinate-flux subgroup prior,
remaining flux bits fixed to zero, periods powers of two at least four, and
the stated uniformly bounded moment constant. We do not extend them to our
arbitrary admitted external sources, fixed-label conditional laws, general
periods, or anisotropic GA1 setting.

No duplication was found for our conditional lower moments, projection
log-concavity and fixed probability1/16, or actual every-box coverage and the
full four-dimensional adjoint energy bound. The concurrent near-traceless
orbital-anchor route asks for different actual occupancy and residual weights.

## 3. What the intake did not certify

The two top reports and specified related sections were compared for contracts
and overlap. Their full analytic appendices, independent reflection-positivity
claims in their stated special geometry, all twenty-event records and executable
archives were not independently certified by this intake. Our new local and
global occupation theorems do not rely on those tail/reflection results.
Complete physical source coverage, physical transfer matching, spatial extension
and the continuum mass gap remain open.

## Final publication preservation: ETD33

The branch advanced through d4ff9997 to
`6e48f2bc1c63e148cf7345eee2866a0366188355`, adding the ETD33 Gauss-charge /
pinned physical-transfer report and a vacuum-Doob probability-normalization
clarification. Its bytes are preserved by publication on this new parent.
A scoped comparison of operator and source spaces is recorded; ETD31B does
not import its new transfer claims as premises, audit its full proof, or replay
its author archive. In particular GA1 remains a classical full-lattice adjoint
test-field energy theorem, with no automatic physical-sector identification.
