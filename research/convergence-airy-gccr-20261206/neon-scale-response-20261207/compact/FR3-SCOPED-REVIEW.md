# SC agent's scoped analytical review of FR3

Date: 2026-12-07. Reviewer: a separate assistant subagent in the same root research session. This is not external Fable review or Lean kernel replay.

Reviewed file: `/workspace/scratch/1b8bce5f82c8/scale-fisher-work/FR3-CERTIFIED-RESPONSE.md`.

## Decision

**PASS** for the finite positive-law comparison in FR3.1–FR3.2 and its stated limitations. No physical coarse coupling threshold, actual Wilson response upper bound or mass gap has been certified by this review.

## Independent derivation and constants

Put r=w_J/w in [kappa,1]. On any fixed observation fiber Y=y, normalize by the conditional mean of r. The resulting Radon–Nikodym ratio satisfies p_J(.|y)<=kappa^(-1)p(.|y); therefore p(.|y)>=kappa p_J(.|y). The mixture decomposition gives TV<=1-kappa. An unnormalized score S of oscillation at most R then satisfies

    |E_p[S|Y]-E_pJ[S|Y]| <= R(1-kappa).

The same unconditional domination and its pushforward give p_Y<=kappa^(-1)p_J,Y. Writing a=E_p[S|Y], b=E_pJ[S|Y], standard deviation as the quotient L2 norm modulo constants yields

    sd_p(a) <= sd_p(b)+sd_p(a-b)
            <= kappa^(-1/2)sd_pJ(b)+R(1-kappa).

This reproduces equation (3), including the exponent of kappa and without differentiating w_J. The normalized score equals S-E_p S, so its projected variance equals Var_p(E_p[S|Y]); the use of the original unnormalized score is correct.

For A changed Wilson factors, dot(lambda_p)=-2beta and w_p in [-1,1] imply osc(S)<=4beta A. The geometric Fisher length convention is one half of the integrated score norm. A uniform kappa>=1-delta therefore gives precisely

    L_Y <= (1-delta)^(-1/2)L_probe,J + 2beta A delta.

The endpoint partition-ratio error is at most -log kappa, rather than twice that number: each log(Z_J/Z) lies in [log kappa,0], and subtracting two such values has absolute value at most the interval length.

The polynomial factor ratio is a Poisson lower tail with mean at most 2B. The Chernoff bound using E[2^N]=exp(2B) gives Pr(N>J)<=exp(2B)2^(-(J+1)), which implies the stated union-budget cutoff. This bound is conservative but valid.

## Scope conditions checked

- The observation or observation kernel is fixed along the path. A parameter-dependent smoothing map introduces a transport score and is outside the stated derivation.
- The source/event factor is common on the compared support. In FR3.2, it must be fixed in t for the displayed Wilson-only score; any parameter-dependent source contribution belongs in the original score and its oscillation bound.
- A pointwise weight envelope alone does not control derivatives. The two-state counterexample is correct; the probe retains the actual original score and therefore avoids the counterexample.
- The result compares a certified probe with the actual response. It does not turn an uncontrolled effective-action fit or a Monte Carlo conditional regression into a rigorous upper enclosure.
- The normalized score comparison does not by itself pay class-prior imbalance; the endpoint scalar remains required.
- Large center-even interactions can be retained in a common weight algebraically, but this does not prove a small conditional variance under that weight.

FR3.4's star-decimation arithmetic also checks: at K=log2, exp(8J_4)=32896/83521<1. This supports the caution that a true coarse action can contain nontrivial higher-center interactions. It is not itself a Wilson RG theorem.

No correction to the reviewed formulas is required.
