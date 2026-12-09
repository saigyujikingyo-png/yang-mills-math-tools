# Physical-time chain: exact Wilson clocks and connected magnetic limits

2026-12-09. Base `fec2cdf76673dd65e90b7c738928c70026acb23c`.
This stream completed five linked **PROVED-DRAFT** returns. After the
final concurrent intake, **three new events remain: T1--T3**.
T4/T5 duplicate the complete operator limits in incoming ETD38 SC5/SC6
and receive zero event credit; their proofs and checks are preserved.
See [the final withdrawal record](LATE-INTAKE-ETD38.md).
The stream proves an exact kinetic
clock with no link-count penalty, pays the full magnetic action in a
fixed-lattice anisotropic temporal limit, and resolves two actual
isotropic magnetic finite graphs without a representation cutoff in
the limiting proof. The four-dimensional isotropic physical gap remains
**OPEN**.

## 1. Complete kinetic powers have a quantitative clock

For the original normalized SU(2) Wilson convolution, put

\[
c_n(\beta)=I_{n+1}(\beta)/I_1(\beta),\qquad C_n=n(n+2).
\]

[T1](T1-ALL-SPIN-KINETIC-CLOCK.md) proves all-spin logarithmic bounds,
including

\[
-\frac{C_n(2C_n+3)}{48\beta^3}
\le -\log c_n(\beta)-\frac{C_n}{2\beta}
\le\frac{n(n+3)}{2\beta^2}.
\]

The left error grows quartically in the representation label. It cannot
be discarded: at fixed beta the exact logarithm grows only as
`n log n`, so a global lower bound by a positive multiple of the
quadratic Casimir is false, even on gauge-invariant loop states.

[T2](T2-DIMENSION-FREE-KINETIC-POWER.md) resolves the useful propagator
question instead. On **any finite number of original links**, with
`D=sum(-Delta_e)`, `t=N/(2 beta)` and beta>=1,

\[
\|K_\beta^N-e^{-tD}\|
\le\min\left\{1,
\frac{10}{3e\beta}+
\frac{25}{12e^2t\beta^2}+
\frac5{16e\beta^2}+2e^{-2t\beta^2/7}\right\}.
\]

The proof sums the actual joint kinetic generator and then uses its
spectral damping; it does not sum errors over links. All Gauss and
electric-center restrictions inherit the bound. At fixed positive t,
the error is O(1/beta) uniformly in the number of links. This result
concerns the kinetic propagator and does not identify `1/(2 beta)`
with the physical lattice spacing of the isotropic theory.

## 2. Original magnetic terms can be inserted, with their price exposed

[T3](T3-ACTUAL-ANISOTROPIC-MAGNETIC-LIMIT.md) uses every spatial
plaquette and a fixed static magnetic background on a fixed spatial
torus. Set

\[
H=\kappa D+V,\quad
V=v\sum_p(1-\eta_p\operatorname{Re}U_p),\quad
\beta_t=(2\kappa h)^{-1},\quad\beta_s=hv,
\]

and use the actual transfer
`A_h=exp(-hV/2) K_beta_t exp(-hV/2)`.
For `t=Nh`, `B=||V||`, `L=|| |grad V| ||` and `M=||DV||`,

\[
\|A_h^N-e^{-tH}\|
\le\epsilon_h(t)
=\delta_{\beta_t}(1+tB)e^{tB}
 +t\left[\kappa Mh+\frac73\sqrt{2\kappa/e}\,L\sqrt h\right],
\]

where `delta_beta` is the explicit O(1/beta) bound for every complete
kinetic run in T2. Magnetic insertions are expanded exactly and whole
runs are replaced; this avoids accumulating a one-step norm error N
times. A separate heat-commutator estimate pays the magnetic splitting.

The normalization is the true global Perron root:

\[
\left\|\frac{A_h^N}{\lambda_0(h)^N}
     -e^{-t(H-E_0)}\right\|
\le 2e^{t\int V\,dU}\epsilon_h(t).
\]

This supplies a genuine complete physical propagator comparison for a
fixed graph, including the neutral nonvacuum and electric sectors.
The constants grow with volume. In isotropic refinement, formally
setting `h=a`, `beta_t=beta_s=beta(a)` makes `kappa` and `v` diverge in
this bound. No uniform isotropic physical-time consequence has been
proved by this calculation.

## 3. Actual isotropic magnetic graphs have coupled Gaussian limits

The anisotropic clock cannot calibrate a fixed isotropic magnetic cell:
its magnetic multiplier becomes a steep well at large beta. A finite
representation matrix is insufficient to justify that limit because
relevant representations grow with beta.

[T4](T4-ISOTROPIC-SQUARE-MEHLER.md) proves a direct Hilbert--Schmidt
limit of the **complete continuous-Haar operator** for the isolated
four-link square. After rescaling the exact holonomy by `beta^-1/2`
and subtracting only a common scalar, its kernel tends to a
three-dimensional Mehler kernel of kinetic variance4. The physical
space consists of the simultaneous-rotation singlets. Consequently,

\[
\lim_{\beta\to\infty}\frac{\lambda_1}{\lambda_0}
 =17-12\sqrt2=0.0294372515228594\ldots.
\]

[T5](T5-CONNECTED-TWO-FACE-MEHLER.md) retains the original shared link
of two adjacent squares. Its exact reduced kinetic kernel has a common
latent SU(2) rotor:

\[
\int p_\beta(Z)\,p_\beta^{*3}(A'ZA^{-1})
                    p_\beta^{*3}(B'ZB^{-1})\,dZ.
\]

Its Gaussian limit has covariance
`[[4,1],[1,4]] tensor I_3`, with variances3 and5. The shared edge
therefore survives as a real soft mode. After the actual simultaneous
Gauss constraint, the first nonvacuum ratio is

\[
\lim_{\beta\to\infty}\frac{\lambda_1}{\lambda_0}
 =\left(\frac{5-\sqrt{21}}2\right)^2
 =\frac{23-5\sqrt{21}}2
 =0.0435607626104\ldots.
\]

Both limits follow from exact kernels, Gaussian domination, unitary
Haar rescaling, and Hilbert--Schmidt convergence. The analytic proofs
include every representation. The earlier finite one- and two-face
certificates and representation bases are inherited at zero novelty.
The new sparse spin-network computation is only a regression diagnostic.

Compact U(1) has the same Gaussian oscillator parameters but no SO(3)
singlet restriction: its first ratios are the unsquared values
`3-2 sqrt2` and `(5-sqrt21)/2`. Thus these finite magnetic contractions
also occur in the Abelian control. They are microscopic calibration
results; extending a graph, admitting boundary charges and controlling
fixed physical time are additional dynamical tasks.

## 4. Executed checks and exact scope

[checks.py](checks.py) completed with [PASS output](checks.json) and
an empty [stderr log](checks.stderr). The final replay took about
12.40 seconds in this environment. [CHECKS.md](CHECKS.md) specifies
the checked matrices, cutoffs and arithmetic.

| Check class | Cases | Status |
|---|---:|---|
| Casimir sums, noncommuting expansions, squared Racah coefficients, covariance/Mehler identities | 446 | Exact finite algebra |
| Bessel barriers and joint kinetic powers | 736 | 70-digit or floating diagnostics |
| Anisotropic one-square spectra | 6 | Floating diagnostic |
| Isotropic one-square spectra at two cutoffs | 7 | Floating diagnostic |
| Connected two-face spectra at two cutoffs | 5 | Floating diagnostic |

At beta64 the two-face diagnostic gives about0.043559485; its largest
two-cutoff change in the top three eigenvalues is about9.36e-10. Neither
cutoff stability nor an ordinary floating eigensolver is an interval
certificate. No full four-dimensional Gibbs sampling, external model
review or Lean verification is claimed.

## 5. What this leaves for the main attack

The kinetic clock can now be used without a raw link-count norm penalty,
and fixed-graph magnetic normalization can be paid explicitly. The
remaining implication is still substantial: physical-source occupation
and actual signed or matrix-valued local losses must control the
Perron-normalized propagator at a fixed positive physical time as the
spatial lattice refines. Neither local Gaussian confinement in a
microscopic cell nor kinetic heat convergence supplies that implication.

The other round streams address source occupation and physical signed
transport. This stream does not reuse their results as already-proved
gap inputs. Its next concrete targets are a volume-uniform magnetic
insertion estimate after true vacuum subtraction, and an exterior-aware
physical block comparison that passes the U(1) control.

See [EVENT-LEDGER.json](EVENT-LEDGER.json), [TRIGGERS.md](TRIGGERS.md)
and [SOURCES.md](SOURCES.md) for the five actual obstacle/retrieval/return
events, their final three-retained/two-withdrawn accounting, the rejected
inherited midpoint proposal, precise source scopes
and unproved dependencies. Root completed a scoped internal review of
T1--T5 and reported no blocking defect. This is same-model review, not
an outside audit. Root's final novelty decision remains the round-level
authority for the inherited twenty-event target.
