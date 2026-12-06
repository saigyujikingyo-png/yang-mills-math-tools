# Complete sector-weight certificates and the third Neon reply

2026-12-06. Research packet built on commit
`d363d825e7c77876e06b05859c178fe823218c2e`.

**New result:** neutral-sector purity and complete charged-sector heat weights
give a direct all-source coarse-step norm bound. A positive electric
truncation, a magnetic return-path collar and explicit Gauss-law tail bounds
make these quantities certifiable on a fixed finite Wilson box. The
certificate is actually passed at two strong-coupling finite-box points.
The weak-coupling, fixed-physical-scale and large-volume estimates remain open.

This packet also incorporates the user-supplied third Neon reply, checks its
new three-loop specification independently, and corrects three geometric or
topological inferences. No external message to Neon or Fable was sent.

## 1. A direct target with a less demanding threshold

Use one actual positive transfer \(A\), one magnetic background and one heat
time \(t\). Let \(A_e\) be the eight center-character restrictions, with

\[
Z_e(t)=\operatorname{Tr}A_e^t,\qquad
u_0(t)=\frac{Z_0(2t)}{Z_0(t)^2},\qquad
r_e(t)=\frac{Z_e(t)}{Z_0(t)}\quad(e\ne0).
\]

If \(u_0(t)\ge u_*>1/2\) and every \(r_e(t)\le r_*<u_*\), then the full
Perron root \(\ell_0\) is simple and neutral, and

\[
\boxed{
\left\|(A/\ell_0)^t\big|_{\Omega^\perp}\right\|
\le \frac{\max\{1-u_*,r_*\}}{u_*}<1 .
}
\]

The largest neutral Gibbs weight is at least its purity; all other neutral
weights total at most \(1-u_*\). Each charged maximum is bounded by its
complete heat trace. This proves the result without a hidden state count or
an assumed neutral Perron location. Under the Perron/Doob unitary
identification it is the centered physical transfer norm required by GCCR.

Only uniform inputs at fixed physical thickness would give the desired
physical contraction on that family. The first target is a fixed physical
finite box, uniformly under lattice refinement. Whole-box thermal purity
need not stay above 1/2 in arbitrarily large volumes even in a massive
theory: N independent neutral oscillators have gap m but purity
\([\tanh(mt/2)]^N\). A separate excitation-sensitive spatial extension is
therefore required. The small threshold \(\psi\le1/4097\) is unnecessary
for this norm implication. If a later purity interface requires that
threshold, thermal-time amplification gives, for \(n\ge2\),

\[
r_e(nt)\le\frac{r_e(t)^n}{u_0(t)^{n-1}},\qquad
R(nt)\le R_*\left(\frac{r_*}{u_*}\right)^{n-1},
\]

where \(R=\sum_{e\ne0}r_e\). This pays the complete density of states.
It increases time at fixed spatial geometry; it is not a spatial-doubling
theorem. Three independent temporal center seams give explicit interval
bounds on the seven ratios. One \(C_{123}\) seam alone can miss three
near-vacuum charged states, as an exact positive-kernel countermodel shows.

Full proof, interval adapters and countermodels:
[SECTOR-TIME-AMPLIFICATION.md](SECTOR-TIME-AMPLIFICATION.md).

## 2. What converts a finite matrix into an actual Wilson certificate

The existing repository factorization is preserved:

\[
T=MKM,\qquad G=M^2\le gI,\qquad
T_N=MP_NKP_NM,\qquad T-T_N\ge0.
\]

The finite matrix with the same nonzero spectrum as \(T_N\) is

\[
B_e=P_NQ_eK^{1/2}G K^{1/2}Q_eP_N.
\]

It contains the **actual compressed magnetic exponential**. Directly
exponentiating \(P_NWP_N\) is a different approximation and needs its own
error bound. With \(b_e\ge\|B_e\|\),

\[
\delta_e=g\|R_NKQ_e\|,\qquad
\tau_e\ge g\operatorname{Tr}(R_NKQ_e),
\]

the complete trace obeys

\[
\operatorname{Tr}B_e^m\le Z_e(m)
\le \operatorname{Tr}B_e^m+
m(b_e+\delta_e)^{m-1}\tau_e.
\]

The proof differentiates a trace along a positive operator segment; it does
not assert operator monotonicity of \(x^m\). A complementary Schatten bound
and magnetic core error give computable \(L_e(m)\le Z_e(m)\le U_e(m)\), hence

\[
r_e(m)\le\frac{U_e(m)}{L_0(m)},\qquad
u_0(m)\ge\frac{L_0(2m)}{U_0(m)^2}.
\]

For each fixed finite graph, coupling and time, all errors can tend to zero.
Every strict finite-box inequality is eventually certifiable in principle;
there is no uniform complexity claim.

Supporting advances:

- [THERMAL-TRACE-CERTIFICATE.md](THERMAL-TRACE-CERTIFICATE.md): positive-tail,
  magnetic-error and finite-arithmetic enclosures; exact infinite-dimensional
  non-Wilson controls that both accept and reject the target as appropriate.
- [ELECTRIC-HOMOLOGY-TAIL.md](ELECTRIC-HOMOLOGY-TAIL.md): a spanning-unicyclic
  Gauss multiplicity bound, closed parity cycles, all eight homology sectors,
  and positive-polynomial tail subtraction with rational Bessel bounds.
- [COLLAR-LEMMA.md](COLLAR-LEMMA.md): finite magnetic return paths and a
  Chebyshev/Skellam remainder. The physical magnetic norm bound must not be
  assigned automatically to an absolute-value or Metzler shadow.

## 3. An actual finite Wilson calibration, including infinite spin

The periodic \(2^3\) spatial graph has 24 independent positive links and
24 spatial plaquettes. Each plaquette uses four distinct links. With

\[
G=e^{\beta(W-24)}\le1,\qquad
T_0=M|1\rangle\langle1|M,
\]

Jensen gives \(\ell_0(T)\ge e^{-24\beta}=:L\). For \(\beta\le1\), every
nonvacuum invariant spin network has at least two nonzero edges, so

\[
\|T-T_0\|\le(\beta/4)^2=:\kappa,\qquad
\operatorname{Tr}(T-T_0)\le\tau.
\]

The certified complete electric trace supplies \(\tau\). Rank-one min-max
and the trace bound give

\[
S_m=\sum_{i\ge1}(\lambda_i/\lambda_0)^m
\le(\tau/L)(\kappa/L)^{m-1},\qquad
u_{\rm full}(m)\ge(1+S_m)^{-2}.
\]

All arithmetic used for acceptance is rational, including the exponential
enclosure for \(L\). These are actual isotropic Wilson results, with the
same electric and magnetic coupling, all center sectors and the complete
infinite-spin tail:

| beta | heat time | aspect | certified full purity lower | charged/neutral heat ratio upper |
|---:|---:|---:|---:|---:|
| 1/10 | 4 | 2 | 0.99999898678116 | 0.000000265396452 |
| 1/5 | 14 | 7 | 0.99996609775174 | 0.000009665034247 |
| 1/4 | no accepted time from this bound | — | no claim | no claim |

The first two pass \(u\ge4097/4098>e^{-1/4097}\). The last row rejects the
coarse estimate, not the model's gap. These calibrations are in strong
coupling at fixed lattice size. The factor \(e^{\beta N_p}\) in the crude
vacuum bound prevents a weak-coupling or volume-uniform conclusion.

Proof and exact output:
[FINITE-WILSON-CALIBRATION.md](FINITE-WILSON-CALIBRATION.md),
[FINITE-WILSON-CALIBRATION.json](FINITE-WILSON-CALIBRATION.json).

## 4. K4 to jmax=6; three-loop Haar agreement and a failed positivity gate

The complete six-edge, four-face K4 model was computed sparsely at
\(j_{\max}=4,5,6\), \(\beta=1,4,8,16\). At the largest cutoff its dimension
is 109,900 and the magnetic CSR matrix occupies about 31.56 MB, excluding
Krylov workspace. Its relative spectra show a cutoff-dependent reversal:

| beta | jmax | true lambda1/lambda0 | absolute-shadow lambda1/lambda0 |
|---:|---:|---:|---:|
| 8 | 4 | 0.02842958204 | 0.04128111300 |
| 8 | 5 | 0.03365057310 | 0.05270249157 |
| 8 | 6 | 0.03414090165 | 0.05404735119 |
| 16 | 4 | 0.008426553988 | 0.002976093030 |
| 16 | 5 | 0.01877637406 | 0.01203203122 |
| 16 | 6 | 0.02598718614 | 0.02789692640 |

The beta=16 order flips at jmax=6. Low-cutoff failure cannot falsify the
infinite model, and high-cutoff success cannot certify it. K4 also has no
torus electric-sector decomposition, so this table is not an odd/even
electric-flux estimate.

The incoming \(L^2(\mathrm{SU}(2)^3/\mathrm{Ad})\) three-loop model was
implemented at jmax=1 and 1.5, with all relevant center/inversion blocks and
four static backgrounds. A separate quaternion/CG Haar computation agrees
with **every entry of all three 99-by-99 magnetic face matrices** within
\(2.0\times10^{-15}\). The cubature moment identities through degree eight
are exact in \(\mathbb Q(\sqrt5)\); final matrix contractions are floating
diagnostics.

At jmax=1.5, beta=4, the bare compressed magnetic exponential yields a
weighted odd probability 0.5684582741 at time 2, exceeding 1/2. The true
Wilson temporal seam is positive, so such a value cannot be its actual
probability. The newly paid magnetic collar and electric tail are necessary
before interpreting the reduced spectrum as a Wilson sector-weight bound.

Details and data:
[SPARSE-AND-THREE-LOOP-REPORT.md](SPARSE-AND-THREE-LOOP-REPORT.md),
[SPARSE-K4-LARGE.json](SPARSE-K4-LARGE.json),
[THREE-LOOP-SPECTRA.json](THREE-LOOP-SPECTRA.json),
[THREE-LOOP-HAAR-CHECKS.json](THREE-LOOP-HAAR-CHECKS.json).

## 5. Third-reply corrections and retained contributions

The single m23 twist and the detailed three-loop matrix specification are
useful. Four further distinctions are needed:

1. The U(1) path \(U_3(x;s)=e^{i\pi s/L_3}\), with transverse links 1,
   has every plaquette equal to 1. A nonzero quotient distance to a center
   flip therefore does not imply a magnetic action barrier.
2. An SU(2) center-fixed orbit exists. Varying the axis of \(i\mathbf n\cdot
   \boldsymbol\sigma\) gives conjugate configurations, not an S2 of quotient
   points. A nodal set also needs a Perron-weighted conductance/capacity
   estimate before it yields a spectral bound for all physical sources.
3. The odd-projector heat trace is a **difference** of integer- and
   half-integer-twist partition functions. It is not a positive path
   integral supported only at half-integer topological charge. The four
   backgrounds must retain their actual thermal weights.
4. Full projected free oscillator sums give
   \(\psi_{\rm free}(2)=1.41385055122\times10^{-4}\) and
   \(\psi_{\rm free}(2.5)=6.04722492583\times10^{-6}\). The incoming
   numbers are their leading-level terms. These remain free diagnostics,
   without an interacting bound or a chimney spatial-ascent theorem.

See [NEON3-GEOMETRY-AUDIT.md](NEON3-GEOMETRY-AUDIT.md),
[FOUR-BACKGROUND-TOPOLOGY-REPAIR.md](FOUR-BACKGROUND-TOPOLOGY-REPAIR.md),
and the self-contained [Chinese handoff](NEON-ROUND3-REPLY.md).

## 6. Concurrent upstream work: an actual reduced-model obstruction

Before publication the branch advanced through 16b3e51 and d1b5740.
Both commits were fast-forwarded and preserved. Their
[NEON-III center-balance note](../NEON-III-CENTER-BALANCE.md) adds two
important results which were independently reviewed here:

- In the actual untruncated, untwisted one-vertex three-loop model, the
  \(C_3\)-odd, \(C_0\)-even gap obeys
  \(0<1-\lambda_-/\lambda_+\le Ce^{-c\sqrt\beta}\) for sufficiently
  large beta. This excludes the proposed polynomial odd-gap lower bounds
  in that fixed reduced model. The proof localizes the actual Perron
  measure and uses a gauge-invariant odd sign source, independently of
  any spin cutoff. Constants are very conservative, not numerical
  estimates at beta=1--16.
- An exact SO(3)/binary-center active-constraint expansion expresses the
  projected magnetic imbalance as \(b=\mathbb E_\nu[\chi 1_D]\) in one
  positive common measure, with \(p=b/(1+b)\). The issue is balance of
  the two forced labels, not merely the frequency of detecting surfaces.
  A conditional label-exchange lemma here gives
  \[
  |b|\le\nu(D\setminus G)+\nu(G)\tanh(\varepsilon/2)
  \]
  if an actual common-law involution flips the label on \(G\) with
  log-density distortion at most epsilon. Such a uniformly controlled
  involution has not been constructed.

See [UPSTREAM-ODD-LOCALIZATION-REVIEW.md](UPSTREAM-ODD-LOCALIZATION-REVIEW.md)
for the first independent review and
[UPSTREAM-NEON3-INTEGRATION.md](UPSTREAM-NEON3-INTEGRATION.md) for the
second, including 10/11 static-background checks. These results are
credited to the concurrent upstream derivation; this packet adds review,
the exchange budget, and the connection to complete sector certification.
Neither reduced-model obstruction disproves a collective mechanism on
growing four-dimensional physical lattices.

## 7. Verification and next concrete mathematical target

From the repository root, run:

```bash
python research/convergence-airy-gccr-20261206/sector-weight-20261206/replay_sector_checks.py
```

The replay runs the rational controls, geometric/free controls, small K4
cross-checks and three-loop spectra/Haar comparison. It does not repeat the
already executed larger K4 batch. [AUDIT.md](AUDIT.md) and
[ROOT-REPLAY.json](ROOT-REPLAY.json) state exact-versus-floating scope;
[SOURCES.json](SOURCES.json) pins the incoming text and primary-source scope.
The final SHA256SUMS manifest can be checked with `sha256sum -c` from the
repository root.

The next hard input is now explicit: prove useful \(L_0(2t)/U_0(t)^2>1/2\)
and \(\max_{e\ne0}U_e(t)/L_0(t)<u_*\) for the actual Wilson transfer, with
strict margins on a fixed physical finite box, uniformly in lattice
refinement. Then prove a boundary/spatial extension of the excitation or
norm bound, without demanding a positive global thermal-purity floor at
arbitrarily large volume. H1 can contribute only through such actual
sector quantities or the retained/omitted Schur budget; a common shift of
vacuum and excited free energies is insufficient. The reduced three-loop
model is a diagnostic until its coupling to the full spatial graph is
controlled. Spatial gluing, RG-uniformity and the continuum field/phase
matching remain distinct unproved steps.
