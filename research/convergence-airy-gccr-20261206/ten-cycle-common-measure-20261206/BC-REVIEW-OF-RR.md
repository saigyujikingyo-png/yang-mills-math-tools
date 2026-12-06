# Independent BC review of RR1–RR3

Date: 2026-12-06. Reviewed file: `etd10-relative-work/RR-RELATIVE-COARSE-TRANSFER.md` at its current scratch version. This review is not counted as a new ETD cycle.

**Verdict: the three finite/conditional statements pass the mathematical checks below. No missing factor or reversed inequality was found. Wilson applicability remains conditional exactly as the note states.**

## 1. RR1: conditional event odds

The normalization is correct. At fixed exterior condition, writing the tilted event and complement masses as `p A` and `(1-p) B` gives the stated logistic bounds from `exp(-kappa) <= A/B <= exp(kappa)`. The extremal two-level weights attain both endpoints. The price is the oscillation in the updated variables after conditioning, not the absolute log density and not a global-volume norm.

The cancellation statement is also correct: only a term constant in the updated variable cancels from that conditional law. The two-background example correctly refutes annealed cancellation of a common positive factor. Center invariance alone is irrelevant to that cancellation.

Small clarification for formalization: all conditional statements should be understood for the common exterior conditions for which the conditional kernels and density ratio are defined (or for explicitly chosen everywhere-defined finite positive kernels). Essential oscillations suffice. This does not alter the finite theorem.

## 2. RR2: tilted conditional laws and matrix orientation

The interpolation identity is correct because the logarithmic moment-generating functions are zero at interpolation time zero. The remainder must be the same function in the two fast ensembles, as the theorem explicitly assumes. If the remainder also changes with the coarse value, its explicit variation needs a separate budget; the existing theorem does not claim otherwise.

The influence convention `C[i,j] = effect on conditional i of changing variable j` leads to a disagreement recursion `v <= C v + u`; therefore `d^T (I-C)^(-1) u` has the correct transpose orientation. For the finite direct proof, one may avoid any claim of convergence of the coupled chain: preserve both stationary marginals at every random-scan step, bound their fixed expectation difference by `d^T v_n`, and take the limit in the deterministic upper bound on `v_n`. This also removes an unnecessary compactness discussion.

The local corollary needs the **column-sum norm** exactly as stated. A useful strict check is the star matrix with `C[i,0]=q` for `i>0`, all other entries zero, and `u=(1,0,...,0)`. Its maximum row sum is `q<1` and its spectral radius is zero, yet

$$
\|(I-C)^{-1}u\|_1=1+(N-1)q.
$$

Thus row control alone does not justify the volume-independent local bound. The note correctly avoids this error.

For the Ising path control, each nearest-neighbor TV coefficient is bounded by `tanh J=1/4` uniformly in all local fields, including the interpolation field. The boundary discrepancy is at most `1/4`, so the resolvent has total response at most `1/2`. Multiplication by the coordinate oscillation `2|h|` gives exactly `|h|`; no factor of two is missing.

## 3. RR3: rooted clusters and the residual margin

I independently opened the primary Ueltschi PDF, §2, Theorem 1, equations (2)–(7), and the beginning of the root-removal proof:

https://arxiv.org/pdf/math-ph/0304003v3

Tool reference for the independent read: `turn628485855view0`.

The coefficient convention includes `1/n!`, while the rooted estimate includes the compensating factor `n`. Therefore differentiating with respect to one activity yields the stated bound `|partial_gamma log Xi| <= exp(a_gamma)`. Summing over a distinguished occurrence of any source-touching polymer bounds the total absolute weight of all source-touching clusters by `M_B`, with no additional uncontrolled size or factorial factor.

The relative-oscillation proof correctly cancels all clusters containing no member of `A_B`: both their base activities and residuals are independent of the updated coarse value. For a remaining cluster of total size `S`, the factor

$$
(e^{\epsilon S}-1)e^{-\sigma S}
\le \epsilon S e^{-(\sigma-\epsilon)S}
\le \frac{\epsilon}{\sigma-\epsilon}
$$

is valid. Applying it at both compared values gives the displayed factor two. The strict inequality `sigma>epsilon` is needed and is present. The constant could be sharpened, but that is not needed for correctness.

The common weighted KP envelope gives absolute convergence along the relevant interpolation and a consistent logarithm. For formalization, it is simplest to define the log by the connected expansion on the controlled polydisc, then identify it with the real physical log wherever the partition function is positive. Endpoint positivity by itself would not establish this, but the KP envelope supplies the missing analytic control here.

The rational numerical constants also check: `3/5 < 2/3 <= log 2`; `M_B<=1/5`; and

$$
\frac25\frac{\log(9/8)}{\log(16/9)}
\le\frac25\frac{1/8}{14/25}=\frac5{56}.
$$

## 4. Bad backgrounds and the actual likelihood budget

Equation (4.7) is correct. After normalization by the lower weight on the certified set, the unnormalized good certified mass is at least `p`; the other certified mass is at most `exp(kappa)*(c_C-p)`; and the exceptional mass is at most `B`. Monotonicity of `a/(a+b+c)` gives the claimed lower bound. The same subtraction constant must be used when defining `B`; the note does so.

Replacing `B` by a bare reference bad probability would be invalid, and the `N^-2` probability / `N^3` likelihood example correctly demonstrates failure. This is the important common-measure protection in the result.

## 5. Reproduction and interface assessment

I read the complete finite-check script and reran it independently with output saved as `etd10-bridge-work/RR-REVIEW-CHECKS.json`. It passed all exact Fraction checks. The script's finite interpolation checkpoints do not alone verify a continuum of interpolation times, but the accompanying uniform Ising single-edge bound does; the note does not use checkpoint sampling as that proof.

The note correctly retains two separate physical interfaces:

1. The density ratio and every prefactor must refer to the actual even bridge with its background and sewing weights.
2. A coarse density comparison does not justify factoring the conditional expectation of a product of microscopic source ratios. The coarse transfer/source observable must be identified independently.

These conditions are compatible with BC1–BC3. RR certificates can supply local grounded conductance or residual comparisons, but stationary/reference good mass alone still cannot replace a grounded transport bound. Conversely, the BC trial-function theorem cannot excuse an unpaid RG likelihood term: the residual is evaluated with the actual kernel.

No revision is required to the displayed RR1–RR3 bounds on the basis of this review. The minor formalization clarifications above can be added without changing their conclusions. This is a human-readable mathematical audit and exact finite rerun, not a Lean/Fable formal verification or a Wilson continuum proof.
