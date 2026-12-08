# CP4 — typical covariant cap pinning under the original Wilson law

Status PROVED-DRAFT, with the inherited ETD30B R1 mean-energy input in its
stated source-free scope. No RP, joint-tail theorem or independent exterior
sampling is used. This is an obstruction to sparse-corridor lift parity,
not a lower bound for magnetic class bias or physical mass gap.

## Actual geometry and conditioning

Take the separated open direction-2 lines of CP3, w>=2, N0>=w+3, periods
>=4 and transverse centers separated by4. All original plaquettes remain.
Let R consist of every link outside these lines and all twist labels.
At either endpoint e, exactly five faces have no other private link.
Their corrected staples v_e1,...,v_e5 depend only on R; the sixth face
contains the neighboring private link. Set

    B_e(R)=beta sum_(i=1)^5 v_ei,  h_e=|B_e|,  n_e=B_e/h_e.

Ordinary gauge transformations act on B_e and u_e by the same orthogonal
left/right quaternion map, so h_e and n_e dot u_e are gauge invariant.
No arbitrary comparison of raw links in different gauge coordinates occurs.
The twist labels in R are held at their true values. On the canonical
representatives one may put the lines at x2=0; their incident faces then
avoid every canonical twist stack involving direction2, so B_e itself is
label-independent. Either choice obeys the proof; neither identifies the
new parity below with m.

Let delta_p be the realized corrected face deficit. Pointwise for the
original link u_e,

\[
 5-h_e/\beta\le\sum_{i=1}^5(1-u_e\cdot v_{ei}).\tag{CP4.1}
\]

This follows from |sum v_i|>=u dot sum v_i and is valid before private
integration. If the original source-free measure obeys E delta_p<=epsilon
for every incident face, then P_R(h_e<4beta)<=5epsilon. ETD30B R1 proves
such epsilon=epsilon_(beta,V)=O(1/beta) on its displayed refinement paths:
periods>=4, fixed prior with positive untwisted mass, log beta=O(V),
−log pi0=O(V). We use that already-paid SU(2) theorem, not an extension of
Chatterjee's U(N) free-energy statement to an arbitrary source law.

For each end t=0,w define G_t(R)={j:h_(j,t)>=4beta}. By Markov and a union
bound, without independence of either endpoint events or outside fields,

\[
 \boxed{P_R(|G_0|\ge M/2,\ |G_w|\ge M/2)\ge1-20\epsilon.}\tag{CP4.2}
\]

If the right side is negative use zero. Integer counts mean the relevant
ceiling. The sets G_t and all coefficients below are R-measurable, not
chosen after observing private endpoint links.

## Exact conditional concentration with the private interior retained

Given R and all nonendpoint private links, the endpoint links are a legal
original-plaquette independent set. The complete conditional field is

    H_e=B_e+beta v_e,  |v_e|=1,

where v_e may depend on the neighboring private link and frozen parallel
transporters. At a good endpoint, h_e>=4beta and

\[
 E[e^{-B_e\cdot u_e}\mid R,\text{nonendpoints}]
   =F_0(\beta)/F_0(|H_e|)
   \le q_\beta:=F_0(\beta)/F_0(3\beta)<1.\tag{CP4.3}
\]

Conditional independence multiplies these factors only for the legal
endpoint set. The interior chains and external law are not replaced by
independent samples. Define the section signs

    epsilon_t=sign(sum_(j in G_t) B_(j,t) dot u_(j,t)).

If G_t is empty use any measurable antipodal section; on the good R event
it is nonempty. Hyperplane ties have zero conditional Haar mass. The
section flips under the simultaneous center change of all endpoints,
and its sign is invariant under ordinary local gauge transformations.
By exponential Markov inequality followed by exact interior integration,

\[
 P(\epsilon_t=-1\mid R)\le q_\beta^{|G_t(R)|}.\tag{CP4.4}
\]

On the R event in CP4.2 both errors are<=q_beta^(M/2). Let T_R be the
signed conditional-expectation channel for eta=epsilon_0 epsilon_w on
the two global-center quotient endpoint spaces with actual marginals.
Testing1 on both sides gives

\[
 \boxed{\|T_R\|^2\ge(1-4q_\beta^{M/2})_+^2
 \quad\text{for an actual R set of mass at least }1-20\epsilon.}\tag{CP4.5}
\]

Consequently every signed-power row reserve obeys, on that event,

\[
 \langle1,B_R1\rangle=\|T_R1\|^2
 \ge (E[\eta\mid R])^2
 \ge(1-4q_\beta^{M/2})^2,
 \qquad B_R=T_R^*T_R,
\]

when the last lower bound before squaring is nonnegative. Positive spectral
Jensen gives
`<1,B_R^k1> >= <1,B_R1>^k`, and the absolute row integral satisfies
`int u_(k,R) d pi_R >= <1,B_R^k1>`. Thus the source test, rather than a
norm lower bound alone, proves

\[
 \int h_{k,R}\,d\pi_R\le8kq_\beta^{M/2}
 \quad\text{if }4q_\beta^{M/2}\le1.\tag{CP4.6}
\]

Since q_beta~3sqrt3 exp(−2beta), any k subexponential in beta M leaves
this mean reserve tiny. This is a high-probability **actual-exterior**
result; it no longer relies on the rare engineered flat/cancelling exterior.
It holds for arbitrary allowed w, not just w=o(sqrt beta). Lengthening a
sparse corridor does not remove a record stored in its frozen caps.

## Source and physics boundaries

1. A source g(R)>=0 outside all private lines does not change CP4.3–6
   at fixed R, but CP4.2 must then be repriced under g(R)mu_R/Eg. The
   source-free energy theorem is not silently used under this tilt.
2. No target label was changed by the conditional endpoint signs. A useful
   magnetic-class proof must retain its actual topological source/label
   identification. A center quotient by itself supplies no such identity.
3. A complete transverse band has many mixed private faces and does not
   obey this five-exterior-staple endpoint geometry. Therefore this theorem
   does not exclude full-band or full-three-seam collective transport.
4. The mechanism uses small corrected curvature and a strong covariant
   staple field; it exists in Abelian sphere/rotor controls too. It is not
   a non-Abelian confinement signature.

Primary mechanism used: Luescher–Weisz hep-lat/0108014v1 §3.2–3.3,
(3.6)–(3.9), normalized sublattice integration and true outer averaging.
The actual probability price is derived above from inherited R1; the
primary paper's simulation efficiency is not a physical mixing bound.

The covariant choice of endpoint section does not manufacture a new norm:
relative to any fixed antipodal section its ratio is a quotient-measurable
sign, so the two T operators differ by unitary sign multipliers. Thus CP4.5
is section invariant. The role of the staple frame is to exhibit a useful
source test proving a pre-existing conditional norm lower bound.
