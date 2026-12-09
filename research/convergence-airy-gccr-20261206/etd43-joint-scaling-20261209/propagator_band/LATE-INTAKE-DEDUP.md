# Late intake and scoped deduplication: incoming positive bridge and signed dynamics

2026-12-09. Same-team review by `physical_power`. **Zero new ETD events.**
This is a comparison and accounting record, not another proof audit of every
incoming dependency, numerical replay, or external-model review.

## 1. Incoming identity and actual reading

The shared worktree acquired:

- Proof commit `8cc63fe8f74c416ea820a79a4489cdd03b5d3a5b`,
  `research: ETD43 positive Wilson bridge and signed dynamics`.
- Navigation/integration commit
  `e008ecb38153443593d16f9566e94eccdf619335`.
- Main report `ETD43-POSITIVE-BRIDGE-SIGNED-DYNAMICS.md` and packet
  `etd43-signed-boundary-preparation-20261209/`.

Read the complete incoming main report, the complete root
`PK43-1-POSITIVE-FRACTIONAL-WILSON-BRIDGE.md`, complete signed-loss cards
SL1, SL2, SL3, and complete physical-certificate `REPORT.md` (PC1) and
`PC2-COMPLETE-WINDING-WINDOW.md`. Rechecked the relevant formulas in our
PB1/PB2 report and the already cold-reviewed CC1/CC2 report. Targeted search
of incoming Markdown found no additional Jackson/Boolean/Fejer band result
or isolated closed-cube orientation theorem omitted from those reports.

The incoming boundary-preparation result BP43-1 was read in full in the
main report's exposition for this comparison; its separate complete proof
was not independently reread in this intake. No incoming code or archive
was rerun. No incoming file was edited.

## 2. Exact CC3/KB1 overlap: withdraw novelty, preserve correctness

Incoming PK43-1 and our CC3/KB1 use the same added classical input:
`I_sqrt(s)(beta)/I0(beta)` is an infinitely divisible Laplace transform.
Both tilt at one, evaluate at the unit-S3 Casimir `n(n+2)`, prove smooth
strictly positive kernels for every positive fractional Wilson kinetic
power, preserve Gauss, and use the same true A/G Perron pair.

Write Q=K^(1/2), V=QM. The incoming bipartite density is

`lambda^(-1/2) Omega_A(Z) Q(U,Z) M(Z) Omega_G(U) dZ dU`.

Conditioning its G endpoint on Z gives

`Q(U,Z) Omega_G(U) dU / (Q Omega_G)(Z)`.

Two conditionally independent draws U,V from this law, with latent marginal
`Omega_A(Z)^2 dZ`, have density

`lambda^(-1) Omega_G(U) Q(U,Z) M(Z)^2 Q(Z,V) Omega_G(V) dU dZ dV`,

using `Omega_A=M Q Omega_G/sqrt(lambda)`. This is exactly our KB1 triple.
The incoming identities `C*C=P_A` and `CC*=P_G` give our source variance,
centering, and positive-window singular values immediately. Writing a triple
instead of a bipartite law, reversing the variance direction, or spelling out
the same window map does not create another return.

**Final verdict: CC3/KB1 is a duplicate, count 0 here.** Its proof and
same-team scoped PASS are retained as reconstruction/review value. The prior
novelty paragraph in `REVIEW-KB1.md` is explicitly superseded by an appended
late note. The earlier conditional-variance ETD43 packet at `66aee058` did
not contain this bridge result; the present correction is caused by the new
incoming packet, not by silently changing the earlier read scope.

The incoming root's erratum intake and explicit finite-endpoint limit are
additional source diligence within the same bridge event. They are not
recounted here, and this intake does not claim an independent reading of the
erratum PDF.

## 3. Remaining result comparisons

| Our result | Closest incoming result | Scoped novelty verdict |
|---|---|---|
| PB0: inherited moment domination gives an N-independent direct full-power Jackson upper bound | PK43-1 exact positive half-step realization | PB0 stays 0. Positive half-step realization is unnecessary for the already used operator-order argument, and does not turn that direct corollary into a new event. |
| PB1: every positive phase average with finite Fourier band has a finite-beta actual-vacuum distortion price | PC2 complete winding-window rank necessity; SL1 complete-window projector diagonal | Retain 1. Neither incoming theorem controls Fourier coefficients of positive phase measures or bounds the loss of the actual vacuum under this whole channel class. |
| PB2: one signed Boolean correction of the joint charge channel yields a fixed-order, full-power approximation at the same endpoint band | BP43-1 finite-order trial corrections; PC1/PC2 positive residuals | Retain 1. The object, cost, and admissible positivity class differ; the incoming results do not supply the complete mixed-commutator bound or this collective channel cancellation. |
| CC1: exact original six-face cube law, ordered Bianchi product, orientation bias and finite-beta Ward observable | SL2/SL3 relative-frame occupation; inherited cactus chiral-source family mentioned in SL1 | Retain 1. Incoming results do not derive the closed-cube signed orientation law, its nonzero Ward mean, or its thermal response coefficient. |
| CC2: exponentially locked regular Gram fiber under the same exact cube law, with centered source localization | SL2/SL3 actual soft spectral sources despite good relative frames | Retain 1. The conditional observation, source admission and conclusion differ; neither result implies the other's explicit actual-law estimate. |
| CC3/KB1: fractional kinetic positivity and A/G bridge | PK43-1 | Withdraw; 0. Exact mechanism and return coincide. |

### PB1 is a bandwidth obstruction, not the incoming spectral-rank obstruction

PB1 ranges over probability phase measures with Fourier support `[-W,W]`.
Fejer–Riesz and the finite-shift numerical radius imply
`|mu_hat(k)|<=cos(pi/(floor(W/k)+2))`. Combined with the actual vacuum's
partial-charge atom cap, this yields a lower distortion of order
`beta/(W+c sqrt(beta))^2`. The complete charge blocks and their internal
multiplicities are retained. The additional full-power statement has its
explicit unknown `1-q_t` factor and makes no gap claim.

PC2 instead produces one actual eigenvector in each of several winding-spin
blocks of a particular seven-link cell and infers a rank requirement for
`0<=F<=L_N`. A banded phase-channel output need not have finite rank at all;
it can retain infinitely many charge-diagonal blocks. Conversely, merely
retaining the PC2 number of eigenvectors does not imply a Fourier-band
constraint or the PB1 channel coefficient bound. PC2's populated-window
scale is `N=o(beta)` on its fixed hole cell. These are distinct paid
necessities, with neither a valid free identification nor an independent
mass-gap conclusion.

### PB2 is an operator-channel correction with an explicit loss of positivity

PB2 applies `I-(I-Phi)^r` to the joint phase channel, for fixed r. Its
endpoint band is unchanged, and its complete actual-law error is bounded
by an explicit fixed-r constant times `(beta sum_x w_x^(-2))^r`, uniformly
in the full-power time parameter. Complete mixed-generator domains and
moments are paid in that report. The actual one-face negative minor shows
that the corrected operator need not remain positive.

BP43-1 corrects a selected local Perron trial by fixed-order polynomials in
the rescaled representation variable and propagates its overlap/Rayleigh
loss across a cactus. That is not the same approximation map or an operator
bound over all source sectors. PC1/PC2 require positive residual order;
PB2 does not satisfy that hypothesis automatically. The two uses of a
fixed-order signed polynomial should not be merged merely because both
improve an asymptotic error. Neither report permits its correction order
to grow without further remainder control.

### CC1/CC2 and SL2/SL3 address different actual conditional observations

CC1 is an isolated original cube's magnetic Gibbs calculation, without a
kinetic spectral theorem. Integrating two of its five independent tree-gauge
links leaves the exact factor `p_beta(A)p_beta(B)p_beta(C) p_beta^{*3}(ABC)`.
Pair Grams retain two orientation orbits, with actual bias determined by
`h(t-chi)/h(t+chi)`. The finite-beta Ward sum and the coefficient
`sqrt(beta) xi -> -det(x,y,z)/3` are specific to that retained Bianchi word.

CC2 uses the regular fiber `(i,j,k)` and the actual convolution saddle to
obtain `h(-1)/h(1)~9 beta exp(-3 beta/2)`. It constructs centered sources
whose residual after conditioning on the full specified Gram observation
is at most `4r/(1+r)^2+delta`. Their kinetic low-energy admission is
explicitly unpaid.

SL2/SL3 instead use actual physical low eigenbranches on growing fully
filled planar graphs. They prove that optimized SO(3) relative frames are
good under the actual source weight, locally or over all faces, while the
complete time-bridge source loss becomes small in an ordered cold limit.
That is a stronger dynamical admission in a different graph and conditional
operator, not a derivation of the cube's orientation posterior or rare-fiber
scale. CC2 does not reprove their slow eigenbranch result, and their good-frame
occupation does not determine CC2's conditional two-orbit variance.

The shared warning “unsigned geometry alone does not produce all-source
dynamics” is inherited project discipline, not the unit of credit. The
explicit law, paid mechanism, source class and returned quantitative
conclusion above are the basis for retaining the four distinct PB/CC
results after removing CC3.

## 4. Final accounting and unchanged limits

This scoped intake retains PB1, PB2, CC1, CC2 and removes CC3/KB1 from new
credit. PB0, all reviews, the source refresh and this deduplication record
remain zero. Parent owns the aggregate ledger; this verdict is compatible
with the parent's provisional nine retained returns for the joint-scaling
packet and does not recount the incoming seven-event packet.

No target four-dimensional physical gap, refinement-uniform signed loss,
actual Perron sampler, or missing collective/source transport cost has been
paid by this intake. The existing same-team correctness reports remain
limited to their explicitly recorded proof and source scopes.
