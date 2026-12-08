# ETD30 geometry continuation: full target coverage and paid positive overlap

2026-12-08. Baseline `e3581554d0722292821d91de3c0fea03be494dde`.
This is an additive continuation of WILSON-WORD-GEOMETRY.md, not a revision
of its completed three cycles. The finite deductions below are
**PROVED-DRAFT**, pending independent review. The actual physical-scale
word-fiber comparison remains **OPEN**.

## WG4 trigger — the local word region leaves a genuine global-mark factor

The earlier whole-plane fiber and cross-plane shared-P candidate retain
original transverse faces but leave a distant untouched target torus. Thus
they do not realize an entire single-target class kernel. Enlarging the
private region can cover the mark, but may create an interacting junction
network rather than a Haar word with a common terminal action.

Return target: construct a global three-seam private region; enumerate every
original incident plaquette; retain all twists, boundary/source factors and
the exact Haar conditioning onto three based holonomies. Determine which
surviving interactions are invisible to the shared word.

Retrieved mechanism: exact compact-group link integration and
the invariant tensors joining every incident plaquette leg, rather than
independent face or surface substitutions. Oeckl--Pfeiffer, original PDF
<https://arxiv.org/pdf/hep-th/0008095>, Proposition 2.5 and equations
(3.5)-(3.8), was opened and read. Its Haar projector acts on the tensor
product of every incident representation; in four dimensions there are
six plaquette legs per link. We use this as an incidence-preservation
mechanism and return to a positive continuous integral below. No positivity
of a spin-foam expansion or weak-coupling estimate is imported.

## WG5 trigger — a positive common subkernel may pay the exposed twist area

After WG4 covers the target, the direct same-private-configuration comparison
between the two target sectors is positive but may be exponentially small.
The elementary uniform action oscillation gives only an area-dependent
minorization. Need the actual two normalizers and the optimal common-part
or bridge coefficient, not a conditional ratio with discarded sector masses.

Return target: obtain the exact positive overlap formula for the full kernel,
compute its finite-volume large-beta rate on a legitimate retained exterior,
and distinguish that limit from lattice refinement. A failed positive bridge
on exposed private data must not be promoted to a no-go for signed or
coarsened word observables.

Retrieved mechanism: positive bridge/Hellinger identities for
normalized exponential-family measures and their partition functions.
Nielsen, original PDF <https://arxiv.org/pdf/1102.2684>, section 1,
equations (2)-(6), and section 4, equation (19) and its derivation, was
opened and read. The extraction is the exact normalized geometric-mixture
identity, including both endpoint partition functions. All Wilson
geometry, rates and transformation costs below are new deductions here.

## C1. A complete three-seam private region

Let all N_d>=4, V=product_d N_d, D={0,2,3}, and

\[
 R=\{(x,d):d\in D,\ x_d=N_d-1\},\qquad
 L=|R|=\sum_{d\in D}V/N_d.
\]

Every wrap link in these three directions is private, for every value of
all transverse coordinates. All other original links are retained as z.
Write X_d(x) for a private link, with x_d fixed at its seam value. Put

\[
 A_{de}=V/(N_dN_e),\quad
 F_4=A_{02}+A_{03}+A_{23},\quad
 F_2=3L-2F_4,\quad N_I=F_2+F_4=3L-F_4. \tag{C1}
\]

The incident set I(R) contains exactly F_2 faces with two private links
and F_4 faces with four private links. There are no faces with one or
three private links. Each private link still occurs in six original faces.

For arbitrary retained z, use the full ordered Wilson face word. On the
coherent exterior z=I it reduces to the following **exact** factors for
a face (x,mu,nu), mu<nu:

| Seam incidence | Original face word |
|---|---|
| Neither direction is on a selected seam | I |
| Only mu is on its selected seam | `X_mu(x) X_mu(x+nu)^(-1)` |
| Only nu is on its selected seam | `X_nu(x+mu) X_nu(x)^(-1)` |
| Both are on selected seams | `X_mu(x) X_nu(x+mu) X_mu(x+nu)^(-1) X_nu(x)^(-1)` |

Periodic shifts in this table are literal, including their wrap endpoints.
Every face retains its original sign `(-1)^(h dot t(p))`. In particular
the 03 junctions are four-link interactions, not a product of independent
0 and 3 factors. The standard t23 stack is wholly inside I(R). Indeed all
six standard twist stacks are inside I(R), since every pair of distinct
four-dimensional directions meets D. Thus the untouched-torus obstruction
G2 no longer applies to this enlarged region.

Fix a root o. The based direction-0,2,3 loops each contain precisely one
private wrap link, and their other links lie in z. Call their holonomies
Q,P,R_3 respectively. A retained product B_d relates the root wrap link to
its holonomy by `H_d=B_d X_d`. Left Haar invariance gives a genuine
coordinate change

\[
 dU_R=dP\,dQ\,dR_3\,d\eta,
\]

where eta comprises the other L-3 original seam links. The three base
coordinates are independent Haar **before** the action is applied.
For any actual private source factor Phi, define

\[
 K_{h,m}^{\Phi}(P,Q,R_3;z)
 =\int \Phi(U_R,z,h,m)
 \exp\!\left\{\beta\sum_{p\in I(R)}
      (-1)^{t(h,m)_p}\operatorname{Re}U_p\right\}d\eta. \tag{C2}
\]

This is a positive continuous kernel for Phi=1, or for a strictly positive
continuous source. General nonnegative integrable sources remain inside
the integral, without a claim of continuity or strict positivity. An
outside source/prior factor omega_(h,m)(z), and the outside action, remain
outside C2 when the actual global class masses are reconstructed:

\[
 Z_m=\sum_h\int dz\,\omega_{h,m}(z)e^{\beta S_{out}(z)}
       \int K_{h,m}^{\Phi}(P,Q,R_3;z)\,dP\,dQ\,dR_3. \tag{C3}
\]

The bare outside action has no canonical twist-stack signs in this region;
this fact does not authorize dropping class-dependent sources or priors.
The exact word kernel is the pushforward of C2 by
`w(P,Q,R_3)=[P,Q][P,R_3]`. This constructs an actual fully marked word-graph
kernel. It does **not** identify it with the free-Haar shared-word density,
nor move all its m dependence into a common terminal function.

## C2. A 03 action survives even after all other seam variables are integrated

For this theorem set z=I, source one, and all twist labels zero. Write
K_0 for C2. The three-seam network contains the coherent constant-sheet
family `X_0=Q, X_2=P, X_3=R_3`. If only labels h02=k, h03=l, h23=m may be
nonzero, its full original Wilson score is

\[
 6V-F_4+(-1)^k A_{02}\operatorname{Re}[Q,P]
 +(-1)^l A_{03}\operatorname{Re}[Q,R_3]
 +(-1)^m A_{23}\operatorname{Re}[P,R_3]. \tag{C4}
\]

The 03 term is real curvature information. The triples `(I,I,I)` and
`(I,i,j)` have the same shared word I, but the latter has 03 commutator -I.
Pointwise action dependence alone would not prove that a later Haar
integration fails to remove it. The following argument does prove survival.

Let n03=N0+N3-1. In the rooted 03 torus there are only n03 potentially
nonidentity faces, since every other link there belongs to z=I. Peeling
the cut fundamental rectangle expresses its boundary commutator as an
ordered product of transported face holonomies. Bi-invariance of the
quaternion distance and Cauchy--Schwarz give

\[
 \|[Q,R_3]-I\|\le\sum_{p\in\Sigma_{03}}\|U_p-I\|,
 \qquad
 \sum_{p\in\Sigma_{03}}(1-\operatorname{Re}U_p)
 \ge\frac{1-\operatorname{Re}[Q,R_3]}{n03}. \tag{C5}
\]

Conjugating a face during peeling does not change its distance from I.
At `(P,Q,R_3)=(I,i,j)`, C5 forces at least 2/n03 total defect, regardless
of eta. Consequently

\[
 K_0(I,i,j)\le e^{\beta(N_I-2/n03)}. \tag{C6}
\]

For comparison define the angular Haar-ball volume

\[
 v(\epsilon)=\frac{\epsilon-\sin\epsilon\cos\epsilon}{\pi},
 \quad 0<\epsilon\le1,
 \qquad C=2F_2+8F_4=6L+4F_4. \tag{C7}
\]

Around the all-I configuration, put the L-3 free eta links in these balls.
A face with q private links has quaternion displacement at most q epsilon
and therefore defect at most q^2 epsilon^2/2. This proves

\[
 K_0(I,I,I)\ge v(\epsilon)^{L-3}
          e^{\beta(N_I-C\epsilon^2)},
\]
\[
 \frac{K_0(I,i,j)}{K_0(I,I,I)}
 \le v(\epsilon)^{-(L-3)}
       e^{-2\beta/n03+\beta C\epsilon^2}. \tag{C8}
\]

Choosing epsilon proportional to beta^(-1/2) makes C8 tend to zero at each
fixed finite geometry. Thus, for sufficiently large finite beta, the
integrated actual kernel distinguishes two triples with identical w.

There is also an almost-everywhere version, not merely a zero-measure
fiber observation. At `(I,i,j)` the derivative of w in the P variable is

\[
 2I-\operatorname{Ad}_i-\operatorname{Ad}_j
       =\operatorname{diag}(2,2,4), \tag{C9}
\]

so w is a submersion there. If the continuous K_0 equaled a measurable
function g(w) almost everywhere, a small bad-point product chart would
force g to be small for Haar-almost every w in a neighborhood of I.
A good-point neighborhood of `(I,I,I)` has K_0 strictly larger and maps
into that same neighborhood. Its Haar pushforward is absolutely continuous,
because it is dominated by the full product-Haar word pushforward, whose
L^2 density is proved in WEIGHTED-WORD-CHANNEL.md, W1. This is a contradiction.

Hence **K_0 is not a measurable function of the shared word alone**, for
the stated exterior and sufficiently large finite beta. It can of course
be disintegrated over w; its nonconstant conditional fiber weight is the
quantity which must be paid. No high-probability claim about z has been made.

## C3. A true positive class subkernel and both of its normalizers

Keep z=I and source one; all other labels remain zero. Let M=A23=N0 N1,
and write the full private scores as

\[
 S_\pm(X)=S_{rest}(X)\pm T(X),\qquad
 T=\sum_{p:t_{23,p}=1}\operatorname{Re}U_p,
 \qquad |T|\le M.
\]

Set f_\pm=exp(beta S_\pm), Z_\pm=int f_\pm dX, and

\[
 H(P,Q,R_3)=\int\min\{f_+(X),f_-(X)\}\,d\eta
     \le\min\{K_+(P,Q,R_3),K_-(P,Q,R_3)\}. \tag{C10}
\]

This is an actual positive common subkernel, with all 03 interactions still
present. Its mass B and its pooled equal-prior fraction are

\[
 B=\int e^{\beta(S_{rest}-|T|)}dX,\qquad
 c=\frac{2B}{Z_++Z_-}. \tag{C11}
\]

It is the maximal common part when **all** private X are exposed. After
eta or w is integrated out it remains a valid subkernel but need not be
maximal. With different actual exterior priors, replace f_\pm by their
weighted versions before taking the minimum; C11 does not erase those priors.

The normalized Hellinger affinity of the two exposed private laws is

\[
 \rho=\int\sqrt{(f_+/Z_+)(f_-/Z_-)}\,dX
   =\frac{Z_{mid}}{\sqrt{Z_+Z_-}},\qquad
 Z_{mid}=\int e^{\beta S_{rest}}dX. \tag{C12}
\]

The reference midpoint removes only the M marked face couplings. No other
face is deleted. C12 follows directly by multiplying the actual normalized
densities; it does not assert that the midpoint is the physical measure.

## C4. Exact fixed-geometry exponential rate, with a refinement warning

The following three maxima are attained:

\[
 \max S_+=\max S_-=N_I,\qquad
 \max S_{rest}=\max(S_{rest}-|T|)=N_I-M. \tag{C13}
\]

The upper bounds follow face by face. Explicit constant-sheet witnesses are
`(P,Q,R_3)=(I,I,I)` for S_+, `(i,I,j)` for S_-, and
`(i,I,exp(j pi/4))` for the final two maxima. In the last case all unmarked
faces are I and every marked face has real part zero. All these are
actual four-dimensional link configurations with the retained z=I.

For a continuous score on a compact product group with full-support Haar,
beta^(-1) log int exp(beta S) tends to max S: the upper bound is immediate,
and any neighborhood of a maximizer has positive Haar mass and scores at
least max S minus an arbitrary fixed epsilon. Applying this elementary
Laplace argument to C13 proves the exact fixed-geometry rates

\[
 \boxed{\lim_{\beta\to\infty}-\frac1\beta\log c
       =\lim_{\beta\to\infty}-\frac1\beta\log\rho=M.} \tag{C14}
\]

An explicit uniform lower bound is

\[
 c\ge\frac{2}{1+e^{2\beta M}}=1-\tanh(\beta M). \tag{C15}
\]

An explicit upper bound from the two actual flat neighborhoods is

\[
 c,\rho\le\min\{1,
      v(\epsilon)^{-L}e^{-\beta M+\beta C\epsilon^2}\}. \tag{C16}
\]

For c a lower ball estimate around the midpoint witness is
`c >= v(delta)^L exp[-beta M-6 beta L delta]`: the total first-order
Lipschitz loss in S_rest-|T| is at most 6L delta. These finite bounds also
prove C14 without an unquantified interchange of limits.

On isotropic side length N, L=3N^3, M=N^2 and C=18N^3+12N^2. With
epsilon of order beta^(-1/2), the error in C16 is O(N^3 log beta), while
the leading area cost is beta N^2. At beta of order log N the displayed
upper bound is eventually vacuous. **C14 is therefore not a lattice-
refinement or typical-exterior no-go.** The all-geometry guarantee C15
does vanish on that path, so it cannot itself pay a fixed positive budget.

For completeness, even the maximal same-root common part after eta
integration tends to zero at fixed geometry. Put n23=N2+N3-1 and
u=Re[P,R_3]. Applying C5 to the corrected rooted 23 torus gives

\[
 K_s(P,Q,R_3)\le
    e^{\beta[N_I-(1-su)/n23]},\quad s=\pm1,
\]

so its pooled mass is at most
`v(epsilon)^(-L) exp[-beta/n23+beta C epsilon^2]`. This bound again becomes
useful only in its stated fixed-geometry high-beta regime. It concerns
comparison at the same raw root coordinates, not a freely transformed
or center-corrected word kernel.

## C5. A collective twist-eater Haar map has an exactly sharp raw action price

One can try to avoid the same-state overlap by changing classes together
with a genuine Haar-preserving map. In the coherent exterior, set

\[
 \Phi:\quad X_0\mapsto X_0,\quad X_2\mapsto iX_2,
                   \quad X_3\mapsto jX_3. \tag{C17}
\]

Every original two-private-link face keeps its real trace by conjugation.
Only the F_4 four-private-link junctions can change; the target sign is
also reversed. Consequently the exact action difference satisfies

\[
 |S_+(X)-S_-(\Phi X)|\le2F_4,
\]
\[
 e^{-2\beta F_4}K_+(P,Q,R_3)
 \le K_-(iP,Q,jR_3)
 \le e^{2\beta F_4}K_+(P,Q,R_3). \tag{C18}
\]

The **raw action** constant is sharp. Start with constant sheets
`Q=P=k=ij, R_3=I`. This is an untwisted flat configuration. Under Phi,
`Q=k, P=-j, R_3=j`; the 02 and 03 commutators become -I, and the corrected
23 commutator in the flipped class is also -I. Every one of the F_4
junction faces loses two score units, while all other faces remain I.
Thus the loss is exactly 2F_4. In contrast Phi maps `(I,I,I)` to the
corrected-flat twisted triple `(i,I,j)` with zero action loss.

The axes i,j may be transformed together under root conjugation; the
failure persists for the correspondingly transported physical holonomies.
No independent gauge-coordinate randomization is used. This is a scoped
test of C17, not a proof that every adaptive class-changing map fails.

For arbitrary retained z the two-link trace invariance need not hold.
A safe finite-energy bound must count every face incident to the changed
2/3 sheets:

\[
 N_{aff}=3(V/N_2+V/N_3)-A_{23},\qquad
 |S_+(X,z)-S_-(\Phi X,z)|\le2N_{aff}. \tag{C19}
\]

Sources must either be invariant under Phi or have their additional ratio
included. The coherent-area estimate cannot be averaged over the actual
outer Wilson law as if C19 had disappeared.

For isotropic N, the coherent raw price is exactly 6 beta N^2, and the
generic retained-exterior bound is 2 beta(6N^3-N^2). The resulting
pointwise common-component guarantees tend to zero along beta~c log N.
This rejects this unrenormalized uniform finite-energy certificate at the
required refinement scale. It does not exclude improvement after the
actual fiber integration or an actually proved signed cancellation.

## Scope comparison with concurrent ETD31 R5 (zero additional events)

The subsequently supplied concurrent draft
`../ETD31-ACTUAL-LONG-HOLONOMY-TRANSPORT.md` constructs its R5 decoder after
erasing isolated checkerboard links. Its one-face pivot contains exactly
one erased edge, so the other three boundary edges form a fully retained
detour. Its statistical guarantee additionally assumes the inherited
ETD11 joint tail; that assumption was not independently audited here.

Our R removes this geometric premise: every incident original face has
two or four private edges. Hence no private edge has such a fully retained
one-face detour. The cut cubical complex consisting of retained links and
all their fully retained higher cells is homotopy equivalent to the
direction-1 circle; its H^2 vanishes. This assertion is about that full
cut complex, not its isolated two-skeleton. Also the same z=I has both
m=0 and m=1 corrected-flat completions, as C13 exhibits.

Thus the particular R5 retained-detour decoder does not apply to this
complete-seam kernel. This is compatible with R5's explicit full-band
scope exclusion. It does not show that the actual exterior z has zero
statistical class information or that a different decoder cannot exist.

## Executed checks and internal review

`seam_kernel_checks.py` completed with exit code zero and its real output
is retained in `seam_kernel_checks.log`. On the 4^4 control geometry it
verified 192 private links, 480 two-private-edge faces, 48 four-private-edge
faces and coverage of every standard twist stack. Twenty random seam
configurations supplied 30,720 original-face checks against the explicit
network, with zero observed quaternion error. Ninety-six prescribed
holonomies on 32 arbitrary retained exteriors were recovered with maximum
error `7.31e-16`. The 25 constant-sheet controls were checked against all
64 original twist labels (1,600 action identities; maximum error
`9.10e-13`).

All three score maximizers, the sharp raw Phi loss 96=2F4 and its zero-loss
control, 50 arbitrary-exterior safe comparisons, 100 rooted Stokes controls,
and the submersion Jacobian were checked. The Jacobian error was `1.07e-11`.
Seven fixed-geometry parameter rows and five logarithmic-refinement rows
evaluate the proved analytic bounds. For N=4 and beta=16384, C8 gives the
numerically evaluated log ratio upper bound `-912.37...`, already strictly
separating the two integrated kernels. This is evaluation of an analytic
bound, not a numerical evaluation of the multidimensional kernel itself.
The logarithmic-refinement C16 upper bounds were all vacuous, as the
displayed entropy term predicts.

The root coordinator read C1-C19 analytically, including the almost-
everywhere submersion argument, normalizations, sharp map price and limit
scope, and reported no substantive error. This is same-model internal
review, not external review or an additional ETD event. No interval
arithmetic certification or interacting Gibbs simulation was performed.

## Result and remaining input

WG4 removes the untouched-target geometry defect by a genuine full-seam
kernel, and proves that a 03-dependent fiber survives its complete eta
integration. WG5 supplies a normalized positive bridge and an actual
class-changing Haar map, with their finite-volume rates and explicit
refinement costs. The remaining task is to exploit the **integrated**
weighted fibers or source-relative signed cancellation; none of these
positive raw comparisons establishes the physical contraction.

All external labels, sources and outside weights in C3 remain required.
No interacting Gibbs sampler, external-model review, Lean replay, or
continuum mass-gap proof is claimed. Execution details are recorded in
the accompanying seam_kernel_checks.py and seam_kernel_checks.log.
