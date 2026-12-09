# BW4 cold review of the final analytic manuscript

Date: 2026-12-09. Reviewer: `/root/boundary_dressed`, within the same research
agent/model workflow as the author. Review status: **NO BLOCKING ISSUE FOUND
IN THE STATED SCOPE**. This is internal mathematical review, not an external
audit, independent-model verification or Lean verification. It adds zero new
ETD event credit.

## Exact reviewed artifact

File: `root/BW4-COLLECTIVE-COHERENCE-COST.md` relative to
`etd40-work-20261209/`.

SHA256 of the final text read for this record:

```text
1778e97da7a07d7d2af99c58d458d09e8d219b4ff9283ae95bae64e559001407
```

The complete manuscript, Sections 1–5, was read. This final pass followed an
earlier complete reading and a request to make the positive-square-root
argument explicit. The final text contains the requested self-adjointness
and dense-range argument, as checked below. The frozen `boundary_dressed/`
payload was not changed to create this review record.

## 1. Retained actual bridge/Gauss channel and the Gram operator

The starting original-tree integration identity NR3-D is an inherited input,
not independently re-derived in this review. Given that identity, I checked
the subsequent operator steps and their domains for beta>0.

Write `D=(K^4)^(tensor M)` and `B=R_beta Pi`. Every one-link coefficient
`c_n` is strictly positive at finite beta>0, so D is positive, injective and
has dense range. The stated conjugation/central-convolution symmetries give
`DB=BD`. The original actual Wilson kinetic factor `DB` is positive.

The revised manuscript now explicitly obtains self-adjointness before taking
a square root: from `(DB)*=DB` and the commutation one obtains
`D(B-B*)=0`. Injectivity of D implies `B=B*`. For `y=D^(1/2)x`,

```text
<y,B y> = <x,DB x> >= 0.
```

The range of `D^(1/2)` is dense; B is bounded, so B is positive on the whole
rooted space, including the Gauss-null complement. This is not an invalid
cancellation by an unbounded inverse of D.

The positive square root `S=B^(1/2)` commutes with D and the class magnetic
multiplier by functional calculus. Consequently the actual kinetic square
root is `D^(1/2)S`; moving S through the actual magnetic factor gives exactly

```text
G_M = G^(tensor M) R_beta Pi.
```

The final manuscript contains both the self-adjointness step and the
dense-range positivity step. No additional independence assumption is needed.

## 2. Complete rooted angular-sector comparison

I checked the Gegenbauer normalization substitution and the normalized
three-term recurrence. The displayed off-diagonal coefficient satisfies

```text
(k+ell+1)(k+ell+2)-(k+1)(k+2ell+2)=ell(ell+1),
```

which proves `0<a_(k,ell)<=1/2=a_(k,0)`. The matrices have nonnegative
entries and represent the bounded multiplier `x=Re U`, hence have norm at
most one. The operator-norm-convergent exponential series therefore permits
entrywise comparison of every power and its sum. No interchange with an
uncontrolled unbounded operator is used.

Combining the actual monotonicity `c_(k+ell)<=c_k` with the nonnegative
Jackson coefficients gives the filtered entrywise inequality in every ell
sector. The filter argument is `n-n'=k-k'`, so the ell offset does cancel.
For finite-support complex vectors, componentwise absolute values give the
claimed quadratic-form norm bound. Boundedness and density extend it to all
radial vectors. The bound is uniform in ell, so the complete infinite direct
sum and each angular carrier are covered. This is not a finite-spin check.

The monotonicity of the Wilson Bessel coefficients and the BW2 Jackson
coefficient properties remain inherited inputs. This review checks their
use here; it does not claim a new independent proof of those inputs.

## 3. Exact complete-physical product norm

The partial charges N_i are functions of the individual rooted harmonic
degrees and commute with every conjugation and Pi. The phase average can
therefore be moved through the retained correlated channel R_beta Pi, giving
the displayed filtered tensor operator times that channel.

The upper bound uses the norm contraction of R_beta Pi and the full rooted
angular comparison. The lower bound uses top class radial vectors: at each
finite beta the cell operator is compact and positive, as is its phase
average, so the nonzero class-block top norm is attained. Their tensor
product lies in the physical space and is fixed by both R_beta and Pi.
Thus the two norm bounds coincide. Applying the same argument without the
filter gives the true unfiltered normalization `lambda_beta^M`.

This reasoning retains all nonclass relative-orientation sectors in the
upper estimate and does not assert that the original interacting measure or
all physical states factorize.

## 4. Collective asymptotics and claim boundary

Given the stated BW3 scalar expansion, multiplying it by M gives the
displayed `-C_0 M/c^2+O(M/c^3)`. I checked its use in all three regimes:
`c=d sqrt(M)`, `c/sqrt(M)->0` with c tending to infinity, and
`c/sqrt(M)->infinity`. In the middle regime the error is smaller than the
leading term by `O(1/c)`, even when the absolute error need not vanish.

The final text correctly says a fixed tolerance has a **minimum bandwidth
order** `sqrt(beta M)`. This concerns the stated positive Jackson
approximation and the successive limits, not every possible coherent trial.
There is no uniform beta,M rate or deduction along the prescribed
four-dimensional refinement path. The BW3 cold-kernel convergence, strict
single-cell contraction and exact coefficient C_0 are inherited here; they
were not independently re-proved in this review.

## Verification boundary

This record covers the analytic text and the explicit arguments above.
It does not claim to have executed `check_cactus_band.py`, re-audited NR3-D
tree integration, re-proved BW2/BW3, or performed an independent review of
the complete research repository. The author's numerical check counts and
primary-source reading claims are not converted into new reviewer execution
claims. No blocking mathematical issue was found in the reviewed BW4 return
conditional on its explicitly identified inherited inputs.
