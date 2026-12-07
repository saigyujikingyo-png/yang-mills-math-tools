# Scoped cold review of OM1–OM3

Date: 2026-12-07. Reviewer: `/root/actual_strip_extension`, independently assigned by the root after the OM author completed the drafts and checker. This is a same-session cross-agent proof/code review, not an external Fable review, Lean replay, new ETD cycle, or independent recreation of the reported numerical output.

Reviewed files in `../actual-moment-work`: `OM1-ACTUAL-ENDPOINTS.md`, `OM2-FIBER-CERTIFICATE.md`, `OM3-SCALAR-AMPLIFICATION.md`, and the complete `om_checks.py`. Scope requested: actual conditional Wilson law and source eligibility; denominator and information-bound directions; conditional product normalization. No costly certificate was rerun, since the line-by-line inspection exposed no concrete unresolved arithmetic risk requiring a rerun.

## Decision

**SCOPED PASS for the displayed finite conditional statements.** OM1–OM2 retain the common source and evaluate the original score. OM2 encloses the actual positive fiber denominator and produces a genuine upper information bound. OM3 is a valid original-Wilson finite-container countercontrol to the inference that normalized Fisher overlap alone pays sector masses. None of these statements closes a coclosed magnetic-twist, thermal-boundary, or physical continuum gate; the drafts expressly keep those distinctions.

## OM1: geometry, Haar reduction, and the scalar

For two parallel free links on opposite sides of one plaquette in an ordinary 4D box, there are exactly eleven incident plaquettes in their union. Five factors belong only to U, five only to V, and one is shared. Taking four U-only factors positive and reversing its fifth gives the coefficient `4+s`; the five V-only factors give `h(V)=exp(5 beta v0)`. With all other links fixed to the identity, the shared trace can be written `u dot v` by choosing the inverse convention for V. Its trace coordinate and Haar law are unchanged by inversion. Thus the eleven-face weight in OM1 is an admissible Dirichlet conditional of the original Wilson model, rather than a fitted coarse action.

The six-face `h=1` case is a different open complex. The drafts correctly prohibit transferring its numbers to the eleven-face conditional without paying h. They also correctly restrict the simple Haar reduction to sources independent of private U and fixed in the interpolation parameter. The retained trace is meaningful with the fixed boundary frame; no claim of a complete physical observation dictionary follows.

The derivative identity `F'(r)/F(r)=I2(r)/I1(r)` agrees with `F(r)=2I1(r)/r`. With `c=5-2t` and `q=beta^2(c^2+1+2cw)`, differentiating the unnormalized fiber integral gives

`m_t(w)=-4 beta^2(c+w)f'(q)/f(q)=E[-2 beta u0 | V]`.

The normalized observed score is `m_t-E m_t`; its variance is exactly the quantity used in OM2. The source contributes no t-derivative because it is fixed. For h=1, integrating V first contributes the common factor F(beta), which cancels from the endpoint scalar ratio but remains accounted for in the individual Z values.

The half-length convention is consistent: `L=(1/2) integral sqrt(I_t)dt`; since the original t-score is `-2X`, Cauchy–Schwarz and the linear exponential interpolation give `L_full^2 <= (E_plus X-E_minus X)/2`. This agrees with OM1.2 and the environment computation. The formulas for b, normalized affinity H, and common-mixture affinity A preserve their distinct normalizations.

## OM2: actual denominator and upper-bound direction

The central direction check passes. If `Wlo_j <= integral_cell z dH <= Whi_j` and `m(w)` lies in the cell interval, then for any fixed rational g,

`Var(m) <= E[(m-g)^2] <= sum_j Whi_j max_cell(m-g)^2 / Zlo`.

This is an upper bound on the true original conditional response. It is not a regression lower bound. The lower estimate subtracting the maximum possible `(E m-g)^2` from the lower second-moment enclosure is also valid. An imprecise rational center merely widens the enclosure.

The source-tilted denominator in `environment_cells` is enclosed using positive weights including `exp(5 beta w)`, the normalized SU(2) trace Haar density `(2/pi)sqrt(1-w^2)`, and the full Bessel fiber f(q). It is not replaced by the h=1 denominator. All f denominators stay positive, with f(q)>=1.

There is a sign-sensitive step in the code which is correct as written. Every m interval is nonpositive. Thus

`Nlo=sum Whi*mlo <= N=integral zm <= sum Wlo*mhi=Nhi <=0`.

Consequently `Nlo/Zlo <= N/Z <= Nhi/Zhi`, exactly the ordering used in the code. Substituting the usual positive-numerator quotient rule here would have been wrong; the implementation has not done that.

The direct h=1 calculation centers by an interval enclosing its exact actual mean. Enclosing `(m-mean)^2` pointwise and integrating its lower/upper bounds is valid even though both m and the mean are enclosed simultaneously. The whole-path conclusion is correctly withheld: c=3,4,5 samples alone do not bound the path integral.

Arithmetic inspection: the f-derivative term and subsequent positive-tail ratios match the stated formulas. Integer square-root endpoints are outward; Machin's formula uses opposite interval endpoints for its subtracted arctangent; exp uses reciprocal intervals for negative arguments; grid rounding is outward; the source/environment sums and displayed scalar endpoint bounds preserve these directions. This review does not claim to have independently regenerated the certificate JSON values.

## OM3: finite product obstruction

The coefficient comparison `f'(q)<=f(q)/8` is correct term by term. For c in [3,5] and w in [-1,1], it yields `m_t in [-3 beta^2,0]`. Popoviciu's interval variance bound then gives `I_Y<=9 beta^4/4` and the stated half-length `L_Y<=3 beta^2/4`, uniformly in any fixed nonnegative retained source h.

For beta<=1/8, `q<=9/16`, `f(q)<=exp(q/8)<2`, and `f'(q)>=1/8`, so `(log f)' >=1/16`. Since `q5-q3=beta^2(16+4w)>=12 beta^2`, the pointwise endpoint ratio is at least `exp(3 beta^2/4)`. Integrating against the same positive h preserves that scalar lower bound. The checker later uses the weaker `log(Zplus/Zminus)>=2 beta^2/3`; this is a legitimate deliberate weakening, not a mismatch invalidating the result.

K disjoint copies separated by fixed Dirichlet links do factorize **conditional on the shared sign s**. The common mixture of the two signs does not factorize, and OM3 never substitutes a product mixture. For identical conditional copies, observed Fisher information is K times the one-copy value at each t, giving exactly `L_K=sqrt(K)L_1`. Meanwhile the odds multiply, so `b_K=tanh((K/2)log(Zplus/Zminus))`. The common affinity is therefore

`A_K=sech((K/2)log(Zplus/Zminus))*H_1^K`,

not `A_1^K` with a separately normalized sign prior. This is the required common-measure accounting.

With `K=2^(8m)` and `beta=2^(-3m)`, the claimed limits follow: normalized half-length tends to zero, sector bias tends to one, and common affinity tends to zero. These are valid finite Wilson countercontrols at varying container count and coupling. They do not assert factorization for a connected periodic thermal model or a magnetic cocycle insertion.

## Remaining admissibility boundaries

1. The insertion reverses one local face, not an admissible global magnetic cocycle. Its scalar cannot be substituted directly for the physical neutral-sector b.
2. Identity Dirichlet surroundings are fixed. Their occurrence and source weight under the actual thermal boundary law are unpaid.
3. OM2 response samples are pointwise time certificates. A full Fisher path needs the separate uniform interpolation control referenced by the draft.
4. OM3 rules out an inference from normalized overlap alone. It does not rule out a theorem which additionally controls the scalar, genuine twist allocation, or parity reserve under the actual common law.

These boundaries are already present in the author drafts. No corrective mathematical change was required by this scoped review.
