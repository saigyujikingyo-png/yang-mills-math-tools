# Growing source degree, an actual conditional reserve, and the Perron-cap price

ETD36 working packet, baseline59566bd0a01a4edcf7ea95d2c4be81c0e2a95921.
Five documented obstacle → primary proof retrieval → substantive return
events. **PROVED-DRAFT** within the stated actual-law contracts. All
operators here are the ordinary centered conditional-expectation operators
of an exact two-link Wilson conditional; they are not the target-class
signed kernel or the four-dimensional physical transfer Hamiltonian.

## What changes the source-admission question

The gap between ETD34's fixed-degree reserve and ETD35's increasing
polynomial spaces is now quantitative. A bidegree-L source can lock an
actual Wilson conditional even when L=o(beta). Conversely every such
polynomial source retains an explicit, exponentially degree-dependent
reserve once beta>=256(L+1). Bounded conditional entropy and a bounded
beta-normalized source gradient do not remove the growing-degree
obstruction. Physical energy must be admitted using the complete actual
Hamiltonian and its Perron normalization.

| Event | New return | Prior result not recounted |
|---|---|---|
| [GS1](GS1-SUBTHERMAL-DEGREE-LOCKING.md) | For F=(u1 v1)^L, L→infinity, L=o(beta), the sign-error rate is exp[-2L log(7/5)+o(L)]. A legal gauge-invariant neutral winding-loop realization is given. | JR4 fixed-beta degree→infinity diagonal source. |
| [GS2](GS2-THERMAL-POLYNOMIAL-OVERLAP.md) | Complete polynomial-tilted conditional rows in a common thermal cap have overlap at least kappa_L=(3/64)e^[-1200(L+1)]48^(-4L), uniformly over every complex coefficient. | MC1's source thermal moment and JR3's fixed-degree compactness. |
| [GS3](GS3-GROWING-DEGREE-FULL-L2-RESERVE.md) | For beta>=256(L+1), the full centered L2 norm satisfies q<=1-kappa_L/8. Actual source-conditioned drift controls the rare rows, so no test modes are truncated. | JR3's existential c_L and beta_L. |
| [GS4](GS4-BOUNDED-BUDGET-POLYNOMIAL-COMPLETION.md) | For any diverging degree ceiling, actual polynomial amplitudes can have q→1 while conditional KL<=11 and local thermal gradient cost<=25. | JR5's nonpolynomial smooth shared-label source. |
| [GS5](GS5-RATIONAL-CAP-PRICE.md) | The exact conditional reserve after division by a positive cap pays (min Q/max Q)². Degree-four positive denominators can already lock a constant numerator. | ETD35's physical Haar-wavefunction polynomial projection. |

## The actual conditional law and its source

All polynomial statements use

\[
 dp_{\beta,A,B}\propto
 e^{\beta(u\cdot v+A\cdot u+B\cdot v)}du\,dv,
 \qquad u,v\in SU(2)=S^3,\quad4\le|A|,|B|\le5,
\]

and the exact normalized common tilt |F|²p/E_p|F|². Both conditional
marginals change with F. GS1/GS4/GS5 use the coherent choice A=B=5e0,
realized by two adjacent original links and all eleven original incident
plaquettes in a flat toron exterior. The source is the appropriate
polynomial or rational function of two genuine initial-spatial-slice
winding Wilson half traces. Its simultaneous parity is even, so it is
neutral under the spatial center symmetry. The exterior is prescribed
and Haar-null; no actual typical-exterior occupation is inferred.

For GS1 the sharper normalized odds, when L²/beta→0, are

\[
 \frac{p^-}{1-p^-}=(5/7)^{2L+1/2}
 [1+O(L^{-1})+O(L^2/\beta)],\qquad q\ge1-2p^-.
\]

The two sign sectors have different exact thermal saddles. This mechanism
already has an Abelian rotor analogue and is not a diagnostic of
non-Abelian confinement. GS4 shows that the obstruction can also be
approximated inside slowly growing polynomial spaces without making
conditional entropy or thermal gradient cost diverge.

## Complete-norm bridge

GS2 uses original continuous Haar integration and exact stereographic
clearing of polynomial denominators; its Remez argument never replaces
a polynomial with a pointwise positive amplitude. GS3 then uses the
source-conditioned drift

\[
 PV\le(4/81)V+7(L+1),\quad V(u)=\beta|u-u_*|^2,
\]

and a pairwise coupling on V(u)+V(u')<=32(L+1). Weighted contraction
gives a complete L2 spectral bound because the two-step conditional
operator is positive self-adjoint. Only fixed finite beta is needed for
the prefactor; no uniform prefactor in the continuum limit is assumed.

## Why polynomial wavefunctions and polynomial observables differ

If psi is a physical Haar wavefunction, its stationary observable is
psi/Omega with the true positive Perron vector Omega. An approximate
positive polynomial cap can turn a polynomial numerator into a rational
observable. GS5 gives the exact price

\[
 1-q(p^{P/Q})\ge
 (\inf Q/\sup Q)^2[1-q(p^P)].
\]

The family Q_epsilon=epsilon+(u1-v1)²+(u1²-1/4)² proves that degree
and positivity alone cannot supply a uniform cap price. This family is
not claimed to be an actual Perron cap. The full physical low-energy
admission, outer source law and any useful structure of Omega remain
separate inputs, coordinated in the parent packet.

## Evidence

[checks.py](checks.py) replays all authored checks. [checks.json](checks.json)
and [execution.log](execution.log) record the successful complete run.
[VERIFICATION.md](VERIFICATION.md) distinguishes exact algebra from
ordinary continuous quadratures; [DEVELOPMENT-FAILURES.md](DEVELOPMENT-FAILURES.md)
retains the initial quadrature and test-threshold corrections.

The checks include the full4^4 original plaquette action and toron loops,
16 exact complex stereographic identities,2040 rational coupling cases,
12 actual continuous source thermal moments,6 full Haar monomial
integrations,6 Gaussian Hermite completion diagnostics,4 actual continuous
rational-cap integrations and160 finite comparison regressions. The
Gaussian completion rows are not mislabeled as finite-beta Wilson samples.
No full interacting Wilson Gibbs sampling, interval arithmetic, Lean or
external independent model review is claimed.

## Remaining target

**P1-PHYSICAL-LOW-ENERGY-SOURCE-ADMISSION:** obtain actual source control
from the full physical energy projector, with the complete spatial source
space, true Perron cap and outer marginal retained. A mere degree cutoff,
or a finite conditional entropy/thermal-gradient budget, cannot serve as
that admission theorem. The four-dimensional continuum mass gap remains
OPEN.

[Triggers](TRIGGERS.md) · [Event ledger](EVENTS.json) ·
[Primary proof scopes](SOURCES.md) · [File hashes](SHA256SUMS)
