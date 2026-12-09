# Late ETD43 intake: KT/NG overlap and scope audit

Date: 2026-12-09. This is a **same-model scope/deduplication review**, not a
new ETD return, an independent external audit, or a replay of incoming code.
No incoming file was modified.

## 1. Exact intake and reading scope

The shared branch is now
`e008ecb38153443593d16f9566e94eccdf619335`.
The incoming proof/data commit is
`8cc63fe8f74c416ea820a79a4489cdd03b5d3a5b`, with publication parent
`66aee05806622036bd6eec2b56ee8e5b82d9145d`.

Read in full:

- [ETD43-POSITIVE-BRIDGE-SIGNED-DYNAMICS.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8cc63fe8f74c416ea820a79a4489cdd03b5d3a5b/research/convergence-airy-gccr-20261206/ETD43-POSITIVE-BRIDGE-SIGNED-DYNAMICS.md).
- [boundary_prepare/REPORT.md](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8cc63fe8f74c416ea820a79a4489cdd03b5d3a5b/research/convergence-airy-gccr-20261206/etd43-signed-boundary-preparation-20261209/boundary_prepare/REPORT.md), all sections1–8, including the all-order weighted Fourier remainder, actual character-grid issue, residual realization, exact cactus identities and simultaneous limits.
- Our `root/KT1-COMPLETE-KINETIC-COMPARISON.md`, `root/KT2-MAGNETIC-PERRON-PRICE.md`, their event ledger, and NG1–NG3 in `local_nongaussian/REPORT.md` and its event ledger.

The incoming main report's conditional-variance and positive-bridge claims
were read as intake. Their separate detailed proof packets were not fully
audited by this NG review. No numerical conclusion is promoted by this
scope check.

## 2. Outcome for the five requested KT/NG events

**No main theorem counted by KT1, KT2, NG1, NG2 or NG3 is already proved in
BP43-1. Retain these five events, with the shared ingredients below explicitly
receiving zero additional novelty credit.** This finding does not allocate
any incoming event to our ledger and does not change the root's global quota.

| Our event | Incoming overlap | Distinct substantive return that remains |
|---|---|---|
| KT1 | Actual Wilson coefficients, complete representation spaces, thermal Fourier asymptotics and exact heat-mixture context are shared inputs | The complete arbitrary-product kinetic norm bound `||K_W^t−K_H^t||<=min(1,2/beta)`, uniformly in every graph, multiplicity, representation and real t>=1. Incoming BP43-1 does not prove this joint energy/power estimate. |
| KT2 | Its first-order thermal Bessel symbol is contained in the stronger incoming fixed-order Fourier expansion. Isolated eigenvalue perturbation and the exact cactus Perron factorization also overlap or are inherited. | Comparison of **two different magnetically interacting operators** with identical original Wilson magnetic multiplier: the actual Wilson kinetic operator versus a deterministic heat kinetic comparator. The original-Perron ratio has order M/beta loss; scalar/one-clock calibration leaves the computed normalized excitation mismatch5/(24beta). BP43-1 does not state or prove this two-operator comparison. |
| NG1 | Both works show that small local finite-beta discrepancies can accumulate on growing systems | NG1 compares the **actual Wilson Gibbs/path probability law** with specified private-link conditional Gaussian replacements, allowing an arbitrary retained reference marginal. Its positive-density private geometry is available on the original4D lattice. BP43-1 compares a specified character-space trial vector with the true vacuum on a filled cactus. These are different laws, normalizers, geometries and error quantities. |
| NG2 | Both isolate a nonzero quartic component after a quadratic calibration | NG2 changes the **coordinate chart of the original Haar conditional density**, exactly quadratizes the Wilson exponent, optimizes the radial Gaussian precision and pays the remaining square-root Jacobian. Its h^-4 affinity cost and all-exterior bound are not the BP vacuum perturbation coefficients. |
| NG3 | Both seek a repair after fixed-order Gaussian/cold approximations fail | NG3 has a uniform positive rational approximation to the Haar Jacobian with degree `O(log²(r/epsilon))`, paying all h including0 and the chart boundary. Incoming BP43-1 explicitly leaves a growing perturbation-order remainder unpaid. NG3 is a different representation result and **does not solve that vacuum-preparation problem**. |

## 3. The exact shared symbol must be attributed, not counted twice

Incoming BP43-1 §3 establishes, for every fixed J,p, a weighted all-integer
Fourier expansion, then the complete same-grid Hilbert–Schmidt remainder
(3.5). Its first coefficient is

`c_n=e^(−x_n²/2)[1+(x_n^4−6x_n²+12)/(24beta)+O(beta^-2)]`,

where `x_n=(n+1)/sqrt(beta)` and the full remainder has the stated polynomial
weight. Our KT2 uses the ratio to
`exp[−n(n+2)/(2beta)]=exp[−x_n²/2]exp[1/(2beta)]`.
Dividing removes12/24, leaving precisely

`f(x)=(x^4−6x²)/24`.

Thus KT2 cannot claim the thermal Bessel coefficient, or a stronger all-order
Wilson symbol, as an additional discovery. The incoming proof is stronger
in fixed expansion order. Our KT2 still separately supplies the scaled
**difference** of the Wilson and heat magnetic operators and calculates its
Perron and excitation consequences. Our argument subtracts the two moving
operators before taking its scaled Hilbert–Schmidt limit; it does not assert
an unjustified beta^-1 Taylor expansion of the step-function embedding.
That distinction agrees with the incoming warning in §2.

Likewise, both use the inherited original cactus identity with its correlated
bridge rotations, common Gauss projection and all relative angular channels.
No separate new credit is given for that factorization, the complete cold
Mehler spectrum, standard simple-eigenvalue perturbation, or taking an exact
cell-product logarithm.

## 4. Why BP trial fidelity is not the KT2 Perron comparison

BP43-1 leaves the original operator unchanged and uses the explicitly
constructed vector

`v_beta^[k]=normalized S_beta(sum_(j=0)^k beta^-j f_j)`.

Its two observables are

`F=|<v_beta^[k],Omega_W>|²`,
`R=<v_beta^[k],G_W v_beta^[k]>/lambda_W`.

Their cell losses begin at beta^(-2k-2), and the exact cactus amplifies those
losses by M. BP's scalar heat-width retuning remains a retuning of that
**trial vector**.

KT2 instead changes the kinetic operator while keeping the magnetic Wilson
factor, defining `G_H,b` and its own true Perron root `lambda_H,b` and true
class excitation ratio `q_H,b`. A heat-character trial is not the finite-beta
vacuum of this heat-kinetic/Wilson-magnetic operator. Trial fidelity alone
cannot identify `lambda_W/lambda_H,b`; normalized trial observables are
unchanged by scalar multiplication of their operator. Nor do they identify
the two true normalized excitation ratios.

The incoming weighted symbol is a useful common ingredient from which one
could derive the new comparator calculation. The derived conclusion is not
already contained in BP's trial statement. Consequently KT2 remains **one**
event; its clock tuning, scalar normalization and cactus consequences remain
parts of that event, rather than separate returns.

## 5. Why the NG repair does not claim to finish incoming BP43-1

NG1/NG2 are coordinate-density affinity comparisons. They apply to private
link conditionals of the actual finite Wilson law, with sources exterior to
those links. Their conclusions must not be substituted for a theorem about
vacuum fidelity or the complete physical spectral window.

NG3 preserves the exact quadratic chord exponent and approximates only the
Haar Jacobian. It retains all original exterior interactions and obtains
an integrated fixed-endpoint kernel sandwich. It supplies neither a trial
vector nor a new small-dimensional subspace. The remaining collective
integrations and centered spectrum are still unpaid. In particular it does
not bound BP's constants uniformly in its perturbative order k, does not
justify k growing like log M in BP's expansion, and does not turn the
incoming all-orders fixed-k theorem into a continuum preparation result.

The two packets therefore address complementary defects: BP diagnoses
finite-order **vacuum preparation** on a genuinely gapped actual graph;
NG diagnoses and repairs a specified **conditional representation of the
actual path measure**. Their common warning about logarithmic coupling and
growing volume receives no extra generic-event credit.

## 6. Conservative ledger consequences

- Incoming BP43-1 retains its author's one-event count. Its width repair,
  higher fixed orders, time extension and numerical parameters are not
  imported as our events.
- Our KT1 and KT2 remain two events; our NG1–NG3 remain three. Their shared
  Fourier/Mehler/cactus ingredients and this audit count zero.
- Root has separately identified CC3 as overlapping the incoming positive
  fractional Wilson bridge. That deletion is consistent with the incoming
  main claim; this review does not re-add it or recount its standard
  conditional-expectation consequences.
- The root's provisional9/20 total is compatible with this limited audit.
  This file reviews only the requested KT/NG overlap; it is not a fresh
  independent audit of all nine events.
- All analytic conclusions retain **PROVED-DRAFT**, the complete physical
  Yang–Mills mass gap remains **OPEN**, and there was no new code replay,
  external-model/human audit or Lean execution in this late intake.
