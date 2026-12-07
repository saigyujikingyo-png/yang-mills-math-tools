# ETD12 sweep line handoff

Three substantive cycles completed after saved pre-retrieval triggers: SW1, SW2, SW3. Target remains `P1-REPAIRED-PHYSICAL-CLASS-BALANCE`, baseline `474aa90ee9d2a8e119bbfeb50c74b05243977103`. No repository files were edited or pushed.

## Main deliverable

SW3 replaces an unpriced fixed-spin calculation by a strictly positive polynomial approximation to each actual Wilson factor. With r=Pr(Poisson(2 beta)>J), P replaced factors and kappa=(1-r)^P,

    kappa z_s <= z_{s,J} <= z_s,
    A >= kappa A_J,
    |log sector-ratio error| <= -log kappa.

These statements retain every actual nonnegative source, coarse integration, class indicator and common scalar. Combined with already paid AS3 restriction, A >= (1-exp(-t)) kappa A_{G,J}. The needed positive A_{G,J} is still unknown.

For a symmetric actual block kernel, the normalized operator error is <=2(1-kappa); fixed GCCR blocks inherit it. Additional finite-rank/Peter–Weyl statements have narrower source and indicator hypotheses, explicitly stated in SW3.4.

## Exact budget examples

| beta | P | polynomial J | certified kappa lower bound | normalized symmetric-kernel error |
| --- | ---: | ---: | --- | --- |
| 4 | 3072 | 31 | 0.999999 | <=0.000002 |
| 8 | 24576 | 48 | 0.999999 | <=0.000002 |
| 16 | 393216 | 78 | 0.999999 | <=0.000002 |

J/2 is the largest plaquette representation spin, not the boundary-link spin. A conservative four-dimensional boundary-link spin cap is 3J for the ordinary polynomial block. This numerical envelope also works for U(1) and therefore is not claimed to be the missing nonabelian mechanism.

## What Family 381 actually supplies

The exact full commit is `14ea6cac63e09eabec378c78c21b8c106640cc33`. The dimension theorem is a bound exp[C n²log(2+n)]-1 for global skein width on a fixed triangulation, not a physical Wilson interface rank bound. Its coefficient C is not uniform across refinements in the inspected statement. The sweep leading term is an isomorphism in a Verdier quotient, without a Hilbert norm. Lean scope is distinct and no replay was performed.

SW1 gives an actual Wilson neutral 2^M rank obstruction at local spin 1/2; SW2 adds exact weighted spectral mass and the magnetic/source price. These results remove the illicit direct rank inference without refuting the topology theorem.

## Files to integrate

- `SW1-TRIGGER.json`, `SW2-TRIGGER.json`, `SW3-TRIGGER.json`
- `SW1-RESULT.md`, `SW2-RESULT.md`, `SW3-RESULT.md`
- `SOURCE-AUDIT.md`, `CARD-OAI381-SWEEP-AUDIT.md`, `LEDGER.json`
- `sweep_checks.py`, `SW-CHECKS.json`, `MANIFEST.json`
- `PM-INDEPENDENT-REVIEW.md` (review only; not a fourth cycle)

`source-scratch/` contains retrieval copies, not a new deliverable; do not publish it as our research output. `review-pm/` contains a copied diagnostic runner/output for the independent rerun, not a new source module. `SOURCE-RETURN-LEDGER.json` is the original ledger; `LEDGER.json` is the handoff copy.

Root independently checked the SW1–SW3 core derivations and requested the source-multiplier scope clarification now included in SW3.4. This is a separate-agent scoped review within the same team, not external Fable review or Lean certification.
