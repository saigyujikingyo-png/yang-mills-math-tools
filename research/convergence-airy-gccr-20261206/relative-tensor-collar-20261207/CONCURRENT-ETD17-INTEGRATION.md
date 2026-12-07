# Concurrent ETD17 integration: preserve positive heat clocks and relative class scalars

2026-12-07. Our twelve-return work began on `cd345b45b030d20de2c8f64762bc9dc0a29a729c`. Before publication, the shared branch received the other head's independently authored ETD17 through **`aa1ab7f2ee49fe6f4ecc0a6d21b187b2bb4f745b`**. The local branch was fast-forwarded, its original manuscript and governance additions preserved, and the old unstamped tree based on cd345b45 was not published. ETD17's own ten-cycle ledger is not merged with our twelve. All review, reconciliation, counterexample checks and publication here count **zero new ETD cycles**.

Incoming proof: [ETD17-BINGHAM-HEAT-CLOCK.md, pinned dfc261b](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/dfc261b06b0ef22f5e3114f19fd6fadbf75814a4/research/convergence-airy-gccr-20261206/ETD17-BINGHAM-HEAT-CLOCK.md). The author's `/mnt/data/etd17/checks.py` ZIP was not available in this workspace or repository. Its recorded hashes/execution remain author-reported; we make no replay claim for that archive. New analytical reviews and explicitly reconstructed checks below are separately identified.

## 1. Actual-law alignment: independent overlap, and a stronger product statement

ETD17 R1 and our PB1 independently return to the same actual full-width bare-slab obstruction. They use different E notation: `E_align=sum W` in R1 and `E_def=sum(1-W)=w-E_align` in PB1. Both keep the corrected Wilson signs and inherit the **specified untilted coordinate-H/dyadic periodic joint tail**. Neither can be silently applied under arbitrary endpoint conditioning or source tilting.

R1 excludes a fixed small-C/large-S good event; PB1 additionally proves that the complete absolute block envelope, and its product over polynomially many physical blocks, tend to one. The latter is an obstruction to that upper-bound certificate, not a lower bound on the true center bias. R2's optimal O4 polar reference does not repair the large-stiffness/small-residual dilemma. Its O4 change is a legitimate radial comparison construction, not a new gauge symmetry of the actual interactions.

PB2 shows why simply shrinking transverse patches and discarding their joining action is not a cheap repair. Keep the joining factors or prove a genuinely relative comparison. These statements do not exclude thick physical-block integration with the full interaction intact.

## 2. Bingham input: preserve both derivations and compose their actual scalars

ETD17 R3–R5/R10 give useful regularized gap, orientation and transverse Schur bounds. TR1–TR3 independently give a sharper global envelope and a finite high-gap remainder:

- ETD17's all-gap scalar factors `1/50,42` are valid. TR1 improves them to `4/(3 pi e),4/e`, reducing the relative log remainder from `log2100` to `log(3 pi)`.
- ETD17's positive-gap Gaussian estimate is valid. TR2 retains its first explicit correction and proves relative-error certificates `0.003` at minimum gap64 and `0.0002` at gap256, uniformly in anisotropy.
- ETD17 R10 can use a large common top-eigenvalue gap to suppress transverse perturbations. This remains a coupling input under the actual G-tilted laws; the sector reference scalar is not thereby balanced.
- TR2's full-rank tensor with a repeated minimizing quaternion eigenvalue and TR3's weighted-wall example identify a distinct failure mode. Matrix rank and small **unweighted** bad-set probability are not the relevant acceptance conditions.

One normalization guard matters when composing R4 estimates: the high-gap Gaussian scalar `pi^(-1/2) product r_i^(-1/2)` differs from the regularized proxy `product(1+r_i)^(-1/2)` by `pi^(-1/2) product sqrt(1+1/r_i)`. The near-one error belongs to the former; do not silently transfer it to the latter. Fixed endpoints instead produce ES1's linear-plus-quadratic Fisher–Bingham carrier. Free-root formulas cannot erase its field or source.

R10's perturbation norm and common gap are exponent parameters and already contain beta. For a common exponent gap of order beta, its sufficient `e=o(sqrt(gamma))` condition requires an actual tensor difference of order `o(beta^(-1/2))`, not merely a fixed small difference.

## 3. Positive heat mixture: an actual new route, consistent with the old no-go

The primary Hartman–Watson Laplace identity in [Matsumoto–Yor, §2, printed p.316](https://arxiv.org/pdf/math/0511517) supplies the positive law. For the unit-radius S3 convention used by ETD17,

f_beta(g)=exp(beta Re g)/Z4(beta)=int H_t(g)nu_beta(dt),
int exp[-(d²-1)t/2]nu_beta(dt)=I_d(beta)/I_1(beta).

R7 then proves a bound for the **posterior** clock, not merely its prior:

Pr(T<=1/(16 beta) | corrected g) <= delta_beta,
delta_beta=4(17 beta)^3 exp(-20 beta), beta>=1.

With P face factors, truncation at that time gives `c=(1-delta_beta)^P`, pointwise retention between c and1, sector log-ratio error at most `-log c`, and same-source TV error at most `1-c`. This is uniform for fixed nonnegative integrable W(U,h), even internal sources, as long as W does not depend on the new clocks and is not changed during comparison. At the stipulated logarithmic tuning and fixed physical volume, P delta_beta tends to zero. No constructive RG tuning theorem is supplied by this calculation.

MR3 remains true: the exact finite-beta Wilson kernel has no fixed positive heat prefix with a finite-measure remainder. The new mixture uses arbitrarily short times, and its positive fixed prefix belongs to the **truncated** weight only. The discarded small mass cannot be set to zero; it controls an arbitrarily high representation tail. Different heat-time conventions rescale positive time and do not change this distinction.

The [root analytical review](reviews/ROOT-ETD17-HEAT-REVIEW.md) records the full-order tail and normalization checks. The new route earns an actual positive representation and an affordable approximation, not yet an isotropic four-dimensional gluing theorem.

## 4. Required R9 repair: arbitrary positive sources can create open currents

R9's posterior identities conditional on full links/labels are valid for arbitrary fixed W(U,h). Its displayed **source-free typed-circuit** bound has a narrower source scope. It cannot inherit arbitrary-W coverage from R6–R8.

An exact four-cycle control makes the issue quantitative. Give each positive sign interaction bias theta_i=1/4. Insert the positive globally center-neutral source

W(sigma)=1+(1/2) sigma_0 sigma_3.

If the marked edge has bias theta_* and the other three have product L, its normalized class imbalance is

b_W=theta_* (L+epsilon)/(1+epsilon L),

not theta_* L. For theta_i=1/4 and epsilon=1/2 this is **11/86**, while the source-free closed-cycle weight is **1/256**. The source is positive and does not depend on any clock. Its two endpoints change the admissible parity flow. This is a conditional finite-kernel counterexample to the overly broad source inference, not a statement that an arbitrary physical Wilson source violates a proved gap.

Repair: require the same private-center/mark invariance that legitimizes the closed-circuit expansion, or decompose the actual source in both erased center signs and label characters. If `a=(k,m)`, let `W_(A,r)` denote its exact Fourier coefficient for `sigma_A (-1)^(a dot r)`. For a projected label character `r0`, the exact retained mass is

`Z_(r0)[W] = product_e c_e · sum_(J subset E) W_(partial J, t(J)+r0) product_(e in J) theta_e`,

where `c_e=(H_t(g_e)+H_t(-g_e))/2` and `theta_e=(H_t(g_e)-H_t(-g_e))/(H_t(g_e)+H_t(-g_e))`. Both the numerator and denominator use this same source. For a label-independent source this reduces to the `W_A, partial J=A` current ledger of ES3. Global neutrality does not imply separate invariance under every private center flip. The independent ES review specifies the admissible conditional slab embedding and an exact enumeration.

## 5. Joint live gate and next acceptance contract

Preserve **P1-POSITIVE-HEAT-NETWORK** as the shared primary gate. Add **P1-RELATIVE-PHYSICAL-CLASS-SCALAR** as the explicit complementary downstream target of **P1-PHYSICAL-COLLECTIVE-TENSOR**. All remain OPEN.

The next actual four-dimensional integration must retain the six plaquettes incident on an internal link, complete center marks, source currents, endpoint carriers and unnormalized class masses. Legal series/2D sewing adds auxiliary heat times; a generic six-face shared link does not. PB2's crosspatch price, RN2's common-tree ledger, ES3's source currents and TR3's weighted scalar correction are compatible tools for paying this remaining operation.

Do not infer a physical Euclidean-time contraction from an auxiliary heat time, normalize away the remaining class scalar, or replace a shared holonomy by independent copies. RN3's complete-Haar mixed-mark enhancement is an explicit regression control for the last shortcut. Physical P2 spectrum, dense/all-sector source coverage, volume ascent and P3 continuum remain open obligations.

Scoped separate-task reviews: [actual alignment/polar reference](reviews/ETD17-PB-ALIGNMENT-REVIEW.md), [Bingham/gap/Schur](reviews/ETD17-TR-BINGHAM-REVIEW.md), [positive heat prefix and source repair](reviews/ETD17-ES-HEAT-REVIEW.md). Their [record](CONCURRENT-REVIEW-RECORD.json) distinguishes analytical review from the reconstructed counterexample checker. They are internal analytical reviews, not an independently run Fable session, production Wilson MC, or Lean replay.
