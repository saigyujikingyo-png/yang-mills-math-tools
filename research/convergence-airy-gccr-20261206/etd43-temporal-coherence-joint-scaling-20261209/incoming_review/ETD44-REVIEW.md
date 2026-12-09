# Cold review of incoming ETD44: actual commuting-valley transport

Date: 2026-12-09. Reviewer: the existing `nonabelian_ir43` subagent in the
current ETD43-TCJS collaboration. This is an internal cross-review, **not an
outside independent-model audit**, a Lean proof, or a new ETD event.

Reviewed incoming commit: `cc5605c3a7a51490b64a918e92a32c310f7c1130`.
All five supplied files were checked byte-for-byte against their Git objects
at that commit. The full incoming `README.md`, both complete Python checkers,
and both stored result files were read. The two scripts were then executed
unchanged in a new temporary directory, with outputs retained under
`incoming_review/replay44/`. Neither the incoming packet nor the frozen NI
packet was modified.

## Verdict

**No blocking mathematical error found in the new R1–R3 lower-bound chain, in
its stated one-site model and conditional on the inherited SK3/SK7 actual
transfer estimates.** The source localization, original positive-kernel tube,
actual Doob normalization, and complete physical cube comparison fit together.
The matching logarithmic order for seven electric splittings and the complete
physical gap follows when the inherited SK7 upper bounds are also accepted.

Retain the PROVED-DRAFT/conditional designation. This review does not newly
establish the inherited SK7 coercive form or Agmon estimate, or SK6's complete
neutral spectral limit. It does not extend the result to growing spatial
periods or the four-dimensional physical mass gap.

Two interpretation qualifications should accompany any combined summary:

1. The ETD44 exponential time is a bound for the **complete physical
   non-vacuum operator norm**. It does not, without an initial overlap bound,
   give a uniform normalized preparation time for arbitrary chosen seeds.
2. The NI4 magnetic seed is exactly center-even. Its evolution never enters
   the seven nontrivial electric sectors, so ETD44's slow electric modes must
   not be presented as a necessary preparation time for that particular seed.

## 1. Complete low-loss sources and actual vacuum occupy the same caps

The inherited physical form is

\[
 I-A\ge \frac{R-3\sqrt2/\beta}{C_b},\qquad C_b=9\sqrt2+6.
\]

For a unit physical source with
`<psi,A psi> >= lambda_0(1-h)`, `h=beta^(-1/3)`, the SK3 estimate gives

\[
 \langle I-A\rangle\le(C_*+1)h,
 \qquad
 \langle R\rangle\le[C_b(C_*+1)+3\sqrt2]h=Bh/4.
\]

The step `beta^-1 <= h` is valid in the stated large-beta range. Markov's
inequality therefore puts at least `3/4` of the source's **own** squared norm
in `C={R<=Bh}`. Applying the same argument to the actual Perron vector gives
`pi(C)>=3/4`. This is genuinely a complete source estimate, not just a vacuum
probability estimate.

When `Bh<1`, the nearest-center labels give disjoint eight caps. Each link's
distance to its labeled center is `arcsin |u_i| <= pi |u_i|/2`, hence
`d(U,sigma)<=pi R(U)/2`. Exact center invariance of the unique positive Perron
vector gives `pi(C_sigma)=pi(C)/8`. No symmetry of an excited source is used.

The raw Perron vector is physical: the raw positive operator commutes with
simultaneous conjugation and center transformations, so uniqueness fixes its
positive normalized eigenvector under those transformations. Working with its
raw kernel on physical functions is legitimate; no equality of raw and
separately gauge-averaged pointwise kernels is needed.

For `f=psi/Omega`, mean zero and norm one in actual `pi`, localization of both
measures yields exactly

\[
 E_C=\pi(C)\int_C|f|^2d\pi-\left|\int_C f\,d\pi\right|^2
 \ge(3/4)^2-(1/4)^2=1/2.
\]

The last subtraction uses `int_C f=-int_(C^c) f` and Cauchy–Schwarz on `C^c`.
This closes the rare-normalized-mode loophole that would remain if only the
vacuum cap mass were controlled.

## 2. The kernel tube keeps every original factor and normalizes correctly

### 2.1 Kinetic bounds and actual Perron supremum

With `t=1-Re U`, normalized Haar has density
`(2/pi)sqrt[t(2-t)]`. Bounding `sqrt(2-t)<=sqrt2` and extending the Gamma
integral proves
`z_beta <= sqrt(2/pi) beta^-3/2`, with the stated sharp upper coefficient.
The geodesic ball argument gives the stated lower normalization bound. Thus
the full three-link kinetic kernel obeys both displayed pointwise bounds.

The Perron supremum follows from the **raw actual Perron equation**:

\[
 \Omega(U)^2
 \le\lambda_0^{-2}\int k(U,W)M(W)^2\Omega(W)^2dW
 \le\lambda_0^{-2}\sup k.
\]

Here one first applies Cauchy–Schwarz using `int k(U,W)dW=1`; then
`||Omega||_2=1`, `M<=1`, and eventually `lambda_0>=1/2` give the claimed
`4(6pi e^(1/2))^3 beta^(9/2)` upper bound. No artificial vacuum density appears.

### 2.2 Adjacent-center action costs

For adjacent centers, the chosen exact commuting path changes at most one
link; the other two stay central before tube perturbation. The following
costs were independently checked:

| Contribution | Bound | Reason |
| --- | --- | --- |
| Each interior kinetic transition | `(s+2r)^2/2+4r^2` | One moving link, two nonmoving links; product metric |
| Each intermediate magnetic full weight | `4r^2+2r^4/beta` | At least two imaginary quaternion norms are at most `r/sqrt(beta)` |
| Both endpoint kinetic transitions | `(pi^2 B^2/2) beta^(1/3)+6r^2` | Product distance triangle and `(a+b)^2<=2a^2+2b^2` |
| Both endpoint magnetic half weights | `B^4 beta^-1/3` | `V<=R^4`, and there is one half weight at each external endpoint |

There are `m+2=N` kinetic edges and `m+1=N-1` integrated intermediate
configurations. Every intermediate magnetic weight is `M^2`; none is reduced
to `M`. The endpoint magnetic factors remain halves. These counts agree with
the proof's `D_beta` and with the actual product expansion of `A^N`.

### 2.3 Haar volume and the true Doob kernel

Each integrated product ball has normalized Haar mass at least
`v_r beta^(-9/2)`. Multiplying the `N` kinetic density factors by the `N-1`
ball volumes leaves exactly one factor `beta^(9/2)`:

\[
 A^N(U,U')\ge
 \beta^{9/2}k_0^N v_r^{N-1}e^{-D_\beta}.
\]

The true density relative to `pi` is

\[
 p_N(U,U')=
 \frac{A^N(U,U')}{\lambda_0^N\Omega(U)\Omega(U')}.
\]

The actual Perron supremum bound cancels the remaining power of beta;
`lambda_0^N<=1` has the favorable direction. The resulting lower bound is
precisely the displayed `eps_beta` on same/adjacent cap pairs.

All integration restrictions select a subset of a positive original integral.
The construction does not assume the tube is typical under a Gibbs law and
does not sample independent typical boundary fields.

Finally,

\[
 -\log\varepsilon_\beta/\sqrt\beta
 \longrightarrow
 \frac\pi s\left[
 \frac{(s+2r)^2}{2}+8r^2+3\log(6\pi c_U)-9\log r\right].
\]

The endpoint `B` terms are lower order because `B` is a fixed, beta-independent
constant. Their large size still matters at finite beta: `21.3997011541` is a
leading asymptotic coefficient in this lower bound, not a practical uniform
finite-beta tunneling action or an optimal instanton action.

## 3. The cube comparison controls the complete physical complement

Let `w=pi(C)/8`. Conditional means and variances with respect to the **actual**
within-cap distributions give

\[
 E_{\rm adj}=w^2\left[4\sum_\sigma v_\sigma+
 \sum_{\{\sigma,\tau\}\in\mathrm{edges}}
       |a_\sigma-a_\tau|^2\right],
\]

\[
 E_C=8w^2\left[\sum_\sigma v_\sigma+
                    \sum_\sigma|a_\sigma-\bar a|^2\right].
\]

The coefficient `4` comprises one same-cap variance contribution and three
adjacent-cap contributions per vertex. The cube Laplacian gap is `2`, so
`E_adj >= E_C/4 >= 1/8`. This retains arbitrary within-cap source variation;
it is not a compression to eight constant cap values. The identity and
inequality extend to complex sources by their real and imaginary parts.

Consequently the actual normalized N-step Dirichlet form is at least
`eps_beta/8` for any localized physical source orthogonal to the Perron vector.
For an eigenmode with `rho>1-h`,

\[
 1-\rho^N\ge\varepsilon_\beta/8,
 \qquad
 1-\rho\ge\varepsilon_\beta/(8N),
\]

using `1-rho^N <= N(1-rho)`. The remaining eigenmodes have gap at least `h`.
Compactness and positivity of the actual transfer therefore yield

\[
 1-\|(A/\lambda_0)|_{\Omega^\perp}\|
 \ge\min\{h,\varepsilon_\beta/(8N)\}.
\]

In particular this is a **full physical** lower bound, not only a bound in a
fixed source family. Positivity is used to identify the complement norm with
the largest non-Perron spectral ratio; an uncontrolled negative spectrum is
not being ignored.

## 4. What follows from the inherited electric upper estimates

Each electric-sector leading gap is at least the complete physical gap, and
each of the seven has the stated SK7 upper bound. Thus all seven have
`exp[-Theta(sqrt(beta))]` splitting in the logarithmic-order sense stated in
ETD44. The full physical non-vacuum gap has the same logarithmic order, since
one of these sectors also supplies an upper bound for it. This does not give
an optimal exponent coefficient, matching prefactor, or equality of sectors.

The neutral first excitation is a different object; its `Theta(beta^-1/3)`
scale still depends on the inherited SK6 complete fixed-cell result. Center
selection alone must not be called the full physical gap.

The U(1) comparison is appropriate for this cell: commutators vanish, the
kinetic operator is the product three-circle convolution, and its first
Fourier gap is `1-I_1(beta)/I_0(beta) ~ 1/(2beta)`. The non-Abelian distinction
comes from the actual transverse localization together with the SK7 upper
estimate, rather than from the generic positive-tube method alone.

## 5. Relationship to the frozen NI4 result

Both packets use the same actual one-site Wilson `A=MKM` and the same
inherited SK7 physical form. NI4 uses its Perron first moment to prove
separation of `|M1|^2/||M1||^2` from `Omega^2`. NI4 then pays an actual
magnetic-seed Rayleigh lower bound to conclude that `N=o(log beta)` propagation
cannot repair that seed's vanishing vacuum overlap.

There is no contradiction with ETD44. In fact:

- The seed `M1` is invariant under every center flip and belongs entirely to
  the trivial electric character. Since `A` commutes with these flips, its
  propagation has zero component in all seven nontrivial sectors.
- ETD44's exponentially slow electric ratios therefore cannot be used as a
  necessary preparation time for this specific seed. A sharper necessary or
  sufficient time for it would require neutral spectral weights and an actual
  overlap estimate.
- ETD44's full complement norm controls absolute propagation error for unit
  sources. Passing to a **normalized** propagated seed introduces its Perron
  overlap in the denominator. A uniform relative preparation claim requires
  that additional overlap budget.
- NI4's weak necessary depth, ETD44's complete operator relaxation bound, and
  the inherited neutral time scale describe different, compatible statements.

No result here supplies the joint growing-lattice estimate. Restricting a
small product ball around every original fine link pays a constant to the
number of links at each step. ETD44 correctly identifies that as a limitation
of this lower-bound construction, not an upper bound on the probability of
all possible coarse corridors. The raw-link `R` estimate is gauge invariant
for this conjugation-only cell but does not automatically become a valid
large-lattice physical localization observable.

## 6. Exact replay evidence and its limits

Fresh temporary execution used the unchanged source files read from the
incoming directory. `cube_checks.py` imported its sibling temporary
`checks.py`; no original directory was used for generated Python caches or
results. Detailed source hashes, commit comparisons and run records are in
`replay44/execution.json`.

| Script | Exit | Status | stderr | Output comparison |
| --- | ---: | --- | ---: | --- |
| `checks.py` | 0 | PASS | 0 bytes | Exact byte equality with committed `checks.json` |
| `cube_checks.py` | 0 | PASS | 0 bytes | Exact byte equality with committed `cube_checks.json` |

The first output hash is
`b41aa9be815ec298e83b5e8fa3cb3e42c00f0b7807ccb007ef2c489d5afa982e`;
the second is
`9e33c9648579801a2466096624c8a1dc431f2069d4e851a885a7a2b42a5640b9`.

The replay reproduces the stated 1,280 all-pair and 640 adjacent paths,
1,200 rational complex variance identities, 800 rational cube disintegrations
and 64 exact cube-character identities. The finite geometry diagnostics use
`B=3`, as the scripts disclose, rather than the theorem's large inherited
constant `B`. Their cap configurations are pointwise test configurations,
not Haar/Gibbs samples. The real general-parameter inequalities come from the
analytical proof, not from these checks. No interval eigenvalue certificate
or numerical computation of the complete SU(2)^3 spectrum is claimed.

The published README's hash is
`9ef84041bf9656372920cf8181535819f41445f9a0136fa1ab787d6fbf0c50e4`.
Its different quoted local proof hash is not a replay mismatch: the README
explicitly identifies itself as a condensation rather than that local file.
All five supplied files match their pinned incoming Git objects.

## 7. Research accounting and disposition

This cold review and replay contribute **zero** new ETD cycles. Incoming
ETD44 itself expressly reports one focused reattack, not twenty. Its public
source record says that several new external reads were abstracts or indexed
introductory excerpts; that record alone does not establish a complete new
primary-proof retrieval cycle under the strict repository protocol. This is
an event-accounting limitation, not a mathematical flaw in the self-contained
new tube/cube argument.

Recommended disposition: preserve and integrate the incoming result as a
**conditionally checked actual finite-cell two-sided tunneling draft**, with
the inherited proof dependencies, one-site restriction, neutral/electric
distinction, and preparation-versus-operator-norm distinction explicit.
Whether and how to merge remains the root's decision. The original
fixed-physical-time growing-volume Yang–Mills gate remains OPEN.
