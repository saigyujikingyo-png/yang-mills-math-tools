# ETD29 detector analysis: what a completely integrated seam band actually erases

This note independently analyses the ETD27 R4 observation. It is not a proof of
the required physical occupation or signed cancellation estimate. The conditional
expectation identity below is already in ETD27 R4; the new contributions here are
the exact erasure certificate, its observable-class rank, the retained non-Abelian
holonomy stability estimate, and the explicit sharp coherent energy cost. The
smooth ambiguous collar also appears independently in concurrent ETD28 R1;
that overlap is credited in CONCURRENT-INTEGRATION.md and is not counted twice.

## 1. Exact criterion for retained plaquette topology

Work over F2 on the periodic four-dimensional cell complex. Let P be the set of
integrated links and let F0 contain precisely the plaquettes with no edge in P.
Write D0 for the coboundary from retained link cochains to F0 plaquette cochains.
For a target twist cocycle tau, the following are equivalent:

1. tau|F0 lies in im D0.
2. Every retained two-cycle C satisfies <C,tau>=0.
3. No product of retained plaquette signs which is invariant under all choices
   of SU2 lifts pairs oddly with the target twist.

The equivalence of 1 and 2 is the elementary annihilator identity
`(im D0)^perp = ker D0^T`. The equivalence with 3 uses that changing a link lift
changes the incident plaquette signs by its coboundary. This concerns the
plaquette-sign / cohomology observation. It does not characterize all nonlinear
statistics of the retained continuous variables or their actual induced law.

For all six coordinate twist classes, define

`Phi_P : F2^6 -> C^2(F0)/im D0`,  h -> [tau_h|F0].

Its kernel consists of exactly the classes invisible to these retained linear
topological constraints. It is a design test for a proposed erasure, not a
probabilistic assertion about Wilson dynamics. In relative-cohomology language,
these are the classes which restrict trivially to the observed subcomplex. This
can be checked using only the displayed finite-dimensional map; no unproved
identification of a more general relative theory is needed.

Conversely, if a retained C has <C,tau>=1 and known other-class pairing zero,
then `D_C = product_{p in C} sign(ReTr U_p)` is lift invariant and changes neither
under arbitrary center link flips nor under the ETD27 transformations. If the
product of corrected plaquette signs over C equals +1, then D_C=s. Thus

`Pr(D_C != s) <= Pr(at least one corrected nonpositive plaquette in C)`.

This probability still has to be bounded under the actual measure. Degenerate
zero traces can be assigned a deterministic sign and charged to the bad event.
The criterion is sufficient for this explicit detector, not necessary for an
arbitrary statistical detector.

## 2. A full transverse band kills precisely the target coordinate class

The original target representative is

`tau23(p)=1` for 23 plaquettes based at `x2=N2-1, x3=N3-1`, for every `(x0,x1)`.

Take an X band with retained endpoint slices a and b, all links
`U2(y,N2-1,z)` with `a<z<b` integrated, and endpoints away from the junction.
Choose z* such that the 23 plaquettes based at `x3=z*` touch an integrated slice.
Let c be the link cochain which is one precisely on seam-direction-2 links with
`x3 >= z*+1`, including every transverse y. Then, on the original full lattice,

`delta c = tau23 + tau23(z*)`,

where the relocated tau23(z*) is supported on the M=N0 N1 plaquettes at
`x2=N2-1, x3=z*`. All those plaquettes are erased, because each touches an
integrated seam link. Consequently

`tau23|F0 = D0(c|retained links)`.

The target is therefore invisible to all retained two-cycle sign detectors.
Equivalently, the erased set contains a complete nontrivial dual transverse
sheet. No long-detour estimate, statistical independence, curvature bound, or
ETD11 tail is used. The Y-band argument interchanges directions 2 and 3. One
complete X or Y band suffices; additional separated bands do not restore the
lost class.

The five other coordinate classes remain visible for the stated ETD27 bands:
take each corresponding full coordinate two-torus with the remaining fixed
coordinates zero, away from the integrated slices. Its links are all retained,
and its six twist pairings are the relevant standard basis vector. Thus

`ker Phi_P = span(t23)`,  `rank Phi_P = 5`.

In a control erasure that leaves even one transverse y column untouched, its
full 23 coordinate torus survives and detects the target; the rank remains 6.
This is why erasing all transverse columns, rather than a small transverse
patch, materially changes the observation.

The retained original marked corner is not a counterexample. Its bare trace is
odd under the partial seam flip: delta c=1 on that original corner. Its sign is
therefore not an orbit invariant. Multiplication by s makes the corrected face
invariant, but positivity of the corrected face is not a detector of s.

## 3. Two smooth admissible completions with identical retained observation

Set all outside links to I, all other twist bits to zero, and choose one X band
of width w=b-a. The m=0 completion has all links I. For m=1, on the seam set

`U2(y,N2-1,z) = exp(i theta_z sigma3)` independently of y,

where theta_z is zero below the band, pi*(z-a)/w inside it, and pi above it.
The original marked corner has bare -I, cancelled by the target sign. Every
transverse corrected plaquette has trace 1; every other retained corrected
plaquette has trace 1. Each of the M*w longitudinal band plaquettes has corrected
half-trace cos(pi/w).

The retained SU2 links of these two configurations differ by the ETD27 partial
center flip, together with m -> m+1. They lie in the same retained orbit, and
their retained projective links coincide exactly. Nevertheless their targets
are opposite. All plaquettes in both completions obey

`1-W_p <= 1-cos(pi/w) <= pi^2/(2w^2)`.

Thus no deterministic detector from the retained orbit can be justified merely
by assuming all fine plaquette deficits are below a fixed threshold delta once
`1-cos(pi/w) <= delta`. If the threshold is strictly larger, continuity supplies
open neighbourhoods of the two completions; this is not a single isolated
pathology. This does not prove that the two neighbourhoods have comparable
Wilson probability. Their action difference is substantial, as shown next.

## 4. Sharp coherent-band action and finite-geometry Laplace asymptotics

For coherent identity transports and endpoint spin maps +I,+I versus +I,-I,
the exact minimum total Wilson deficit in the opposite-endpoint band is

`Delta_min(M,w) = M*w*[1-cos(pi/w)]`.

Every transverse deficit is nonnegative. For each fixed y, let theta_t be the
spherical distances between consecutive S3 spins. The spherical triangle
inequality gives sum theta_t >= pi. Reducing their values to total pi can only
reduce sum(1-cos theta_t). For any two angles whose sum is at most pi,

`cos a + cos b = 2 cos((a+b)/2) cos((a-b)/2) <= 2 cos((a+b)/2)`.

Pair averaging therefore decreases the deficit and converges to equal angles
pi/w. Each column costs at least w*[1-cos(pi/w)]. The y-independent geodesic
from section 3 attains this lower bound and makes every transverse deficit zero.

In particular,

`2M/w <= Delta_min(M,w) <= pi^2 M/(2w)`.

At fixed finite M,w, compactness and positivity of Haar measure on nonempty
open sets give the elementary Laplace principle

`lim_{beta->infinity} beta^{-1} log(K_same/K_opposite) = Delta_min(M,w)`.

Hence the coherent band has |xi| -> 1 in that fixed-geometry limit. This sharpens
the coherent action lower bound already in ETD27 R4. It supplies neither a
uniform asymptotic when M,w grow nor a theorem about the typical interacting
exterior. Substituting w~beta log M into this fixed-geometry limit is invalid.

The contrast has a precise role: complete band erasure removes the simple
topological detector, while an actual integrated band can still be strongly
biased at some retained exteriors. Absence of the former does not establish
occupation of bounded relative responses.

## 5. Non-Abelian holonomy survives the linear erasure test

There is nevertheless a different, nonlinear invariant detector in the exactly
flat regime. Fix one transverse y. Let P2 be the full direction-2 loop at x3=0
and P3 the full direction-3 loop at x2=0, both based at the same vertex. These
loops are retained because the integrated band interiors stay away from the
junction endpoints. Put

`C = P2 P3 P2^{-1} P3^{-1}` and `D_hol = sign(ReTr C)`.

C is unchanged when either P2 or P3 is multiplied by a center sign. Its trace
is therefore independent of all SU2 lift choices for the retained projective
links, invariant under all ETD27 flips, and invariant under local gauge changes.
This is not a product of local plaquette signs. The rank-five result in section
2 does not rule it out.

Non-Abelian lattice Stokes on the cut-open coordinate rectangle expresses C as
an ordered product of conjugated bare plaquette holonomies. The product of
central target signs on this plane is s. Write K=N2*N3 and
`S_plane=sum_{p in plane}(1-W_p)`. Telescoping the product of unitary factors and
using conjugation invariance of the operator norm gives the deterministic bound

`||C-sI||op <= sum_p sqrt(2(1-W_p)) <= sqrt(2*K*S_plane)`.

One explicit ordering removes any ambiguity in this identity. Let H_{i,j} be
the horizontal row prefix of length i, H_j its full row holonomy, and T_j the
vertical prefix at x2=0 of length j. Write V_j=U3(0,j). The row rectangle is

`R_j = H_j V_j H_{j+1}^{-1} V_j^{-1}`
`    = product_{i=N2-1,...,0} H_{i,j} U_p(i,j) H_{i,j}^{-1}`.

Then `C=product_{j=0,...,N3-1} T_j R_j T_j^{-1}` by consecutive telescoping.
Each plaquette occurs exactly once. Replacing each bare plaquette by its
corrected one contributes the single central factor s; conjugation preserves
its distance from I. The code independently multiplies this ordered Stokes
product and compares it with the two-loop commutator on every quaternion case.

For SU2, `||C-sI||op^2 = 2(1-s ReTr C/2)`. Hence

`1_{D_hol != s} <= K*S_plane`,

where a zero trace can be charged as a decoding failure. In particular, if all
corrected plaquettes on the full plane are exactly I, then C=sI and the detector
is exact. A sufficient uniform deficit criterion is `1-W_p < 1/K^2` for every
plane face. This criterion pays the full area; it is not uniform at fixed
physical volume as the lattice is refined.

There are exact flat representatives for both targets. For m=0 take all links
I. For m=1 take all direction-2 seam links equal to the unit quaternion i, all
direction-3 seam links equal to j, and all other links I. Since `[i,j]=-I`, the
bare double-corner plaquette is -I and its target correction makes it I. Every
other corrected plaquette is I. The retained commutator is respectively +I and
-I. The same construction is impossible using commuting U1 holonomies; this
observation distinguishes non-Abelian flat holonomy, without implying anything
about confinement or a mass gap.

### Actual fixed-lattice probability consequence, using only the cap mean bound

For the unweighted pooled coordinate-twist Wilson law with a positive zero-class
prior p0, ETD24's elementary Haar-cap / convexity argument yields, at beta>=1,

`E S_all <= [log(1/p0)+V(48+4 log(6pi)+6 log beta)]/beta`.

Translation covariance of corrected plaquettes, including the center-link change of variables that moves a translated canonical twist sheet back to its recorded position, gives
`E S_plane = (K/V) E S_23 <= (K/V) E S_all`, even though plaquettes are not
independent. Therefore

`epsilon_hol <= min(1, K^2 [48+4log(6pi)+6log beta+log(1/p0)/V]/beta)`.

At fixed finite lattice this tends to zero as beta->infinity. By the already
established ETD27 detector criterion, the actual unsigned product obeys
`E_ev product |xi_i| >= 1-2 epsilon_hol`, so it tends to one in this limit despite
complete integration of any of the stated bands. No inherited joint chessboard
tail, RP premise, or endpoint-independence assumption is needed for this
fixed-lattice consequence.

Along the stipulated continuum path, K is of order a^{-2} and beta of order
log(1/a), and the displayed error bound becomes useless. Thus this result does
not close, or exclude, unsigned occupation on that path. A source-weighted law
also requires a separately paid energy estimate. At fixed finite geometry the
ETD26 small-reference-eta construction cannot at the same time keep increasing
w with beta; the present assertion is about xi, with no such reference promise.

The smooth collar in section 3 is a useful adverse control: its commutator is
I for both completions, so it misclassifies the m=1 completion even while every
face deficit tends to zero as w grows. The area factor in the stability bound
cannot simply be dropped by appealing to pointwise near flatness.

## 6. Statistical detector test and an exact distance translation

For completeness, ETD27 R4 already proves, for its full invariant sigma-field I,

`B = s product_i xi_i = E_mu[s|I]`,

and the I marginals of mu and mu_ev agree. Therefore the optimal I-measurable
classification error is exactly

`epsilon_opt = (1-E_ev product_i |xi_i|)/2`.

For any I-measurable sign D one also has the exact identity `E_ev |B-D|=2 Pr_mu(s!=D)`, hence `|b-E_ev D|<=2 Pr_mu(s!=D)`. This follows from `|B-D|=1-DB` and conditional expectation. With D_hol it gives a signed holonomy reduction only in the fixed-lattice regime where the displayed detection error is controlled.

For a coarser observation J contained in I, replace B by `E_ev[B|J]`. Thus a
particular detector can rule out unsigned occupation, but failure of one
detector cannot prove unsigned contraction.

Substituting D_hol also proves that the actual signed band product approaches
the retained holonomy sign in L1 in the fixed-lattice cold limit. Its signed
expectation under the actual orbit measure has not been bounded.

Let lambda be the common I marginal, b=E_lambda B, and pi_+=(1+b)/2,
pi_-=(1-b)/2. The two class subprobabilities have lambda densities
`(1+B)/2` and `(1-B)/2`. Their signed difference has variation norm E|B|.
If both class probabilities are nonzero, the normalized class laws obey

`TV(mu_+^I,mu_-^I) = E_lambda |B-b|/(1-b^2)`,

`Affinity(mu_+^I,mu_-^I) = E_lambda sqrt(1-B^2)/sqrt(1-b^2)`.

For b=0 these reduce to TV=E|B| and the stated affinity without normalization.
Using unweighted TV when b is not zero would conflate prior imbalance and
conditional detectability. These finite identities do not bound their actual
values in the isotropic Wilson model.

Using ETD29's strengthened reference transfer, let
`eta=max_i eta_i` and `e_ref=2 eta/(1+sqrt(1-eta^2))`. Then an I-detector of error epsilon forces

`E_ev product_i |d_i| >= 1-2 epsilon-e_ref`.

If G is the event of at least k bands with `|log(A_i/A_i')|<=L`, putting
`q=tanh(L/2)` gives the necessary occupation restriction

`Pr_ev(G) <= (2 epsilon+e_ref)/(1-q^k)`.

Neither the erased-face rank result nor the smooth completion constructs an
accurate statistical detector; this remaining question is still OPEN.

## 7. Executed finite evidence

`geometry_checks.py` uses exact F2 elimination on original four-dimensional
plaquette boundaries, carries all six twist columns, verifies the explicit
partial-seam cochains, and verifies retained coordinate-cycle controls. Cases
include a single X band, a single Y band, multiple X/Y bands, no erasure, and a
partially erased transverse section. It additionally evaluates the explicit
coherent S3 geodesic filling for eight widths, eight exact flat twist-eater
planes, and 400 perturbed holonomy/stability controls with independent auxiliary
site gauge changes and center lift changes. Those trigonometric and quaternion
diagnostics are floating point, not interval certificates or interacting Gibbs
samples. The F2 boundary, quotient-rank, and cochain certificates are exact.
