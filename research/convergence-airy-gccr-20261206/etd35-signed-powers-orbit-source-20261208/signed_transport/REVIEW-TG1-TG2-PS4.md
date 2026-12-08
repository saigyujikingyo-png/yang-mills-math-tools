# Scoped same-team review: TG1, TG2, and PS4

Reviewer: `/root/signed_transport`, 2026-12-08. This is a separate-task
analytical reconstruction within the same model/team. It is not an external
peer review, a Lean run, or a new ETD event. Reviewed current local drafts
`root/THERMAL-ADJOINT-SLICES.md` §§0–2 and
`physical_sources/REPORT.md` PS4. Read the root adjoint checker, but did not
claim an independent rerun of its numerical output. TG3/TG4 are outside this
review's assigned scope and were reviewed by the cycle-dynamics task.

## TG1

Reconstructed the exact expectation from the independent conditional imaginary
second-moment matrices. With `M_A=a_A I+b_A xx^T` and likewise for B,
`E N=2(tr M_A tr M_B-tr(M_A M_B))` gives all four displayed terms.
The bound `E N>=2 min(a_A,a_B) E L` is correct: its constant part reduces to
`2 a_A a_B>=min(a_A,a_B)(a_A+a_B)`, while the two linear parts have additional
slack and the cross-product part is nonnegative.

The inherited moment ratio `E N^2<=9(E N)^2`, applied conditionally, gives
the Paley–Zygmund probability `1/36` at half the mean. Markov removes at most
`1/72` for `L>72 E L`. On the intersection, `kappa>=2N/L` gives strength
`min(a_A,a_B)/36`. Monotonicity of the inherited a(h), together with the full
six-face field bound `h<=6 beta`, gives the stated uniform
`a(6 beta)/36` at probability at least `1/72`. No unconditional moment ratio
is smuggled into this step. Its large-beta strength is `1/(216 beta)`.

The claim uses the full continuous conditional Wilson law and source avoidance
of its private links. It is an adjoint anchor, not a center-odd transfer gap.
No blocking issue found in this scope, conditional on the explicitly inherited
and separately proved LI1 second/fourth-moment facts.

## TG2

Checked the two spatial loops at transfer time tau=2. Their private links have
direction 0 and relative base offset `hat1-hat3`, so cannot share an original
plaquette. The common edge U0(x) is retained. Seeds spaced four in spatial
coordinates avoid mutual cofaciality, including the periodic last gap, and
each observed loop contains only its assigned private link. This justifies
conditional independence under the common actual exterior, not unconditional
independence.

The one-axis partition has seed counts in `[r,2r-1]`. Its final physical width
is at most `4(2r-1)+3=8r-1`; thus both loops lie in their box, and the stated
M and D bounds hold. Each four-edge loop telescopes with a factor four, and
the shared edge permits the safe factor eight in the pair's energy bound.
Coordinate paths are internal and have at most M D weighted congestion.
The displayed Minkowski comparison and its square give exactly
`kappa0/[M (sqrt(8)+sqrt(kappa0 D))^2]`.

The box edge sets are disjoint; dropping cross-box edges only lowers a positive
Dirichlet energy. The event simultaneously controls every adjoint field because
the selected seed depends only on U. Conditional no-anchor probabilities
multiply within each fixed slice and box, and the union over slices needs no
cross-slice independence. Thus the failure probability
`N_tau B_box (1-p0)^P` is correct. The balanced logarithmic geometry follows
once the separately reviewed TG3 value p0=1/2 is used. No physical Hamiltonian
or center-mode conclusion is implied by this connection-Laplacian result.

## PS4

Under the stated original finite physical transfer contract, P is positive
self-adjoint, has a continuous positive kernel, and commutes with the center
projector. Therefore `0<=E_- P^v<=q^(v-r)P^r`. On the compact physical
configuration space with full-support reference measure, positivity of the
continuous-kernel difference follows by approximate point-mass testing.
Multiplying by the positive definite kernel k_w preserves this order. The
actual h_N half-density conjugation is correct, and the common trace really
cancels from both endpoint marginals.

For the comparison kernel, positivity of k_w and k_r permits the elementary
two-variable absolute-value bound; integrating the product gives the exact
semigroup diagonal k_(w+r). This verifies the form bound by H_r and the norm
bound with the independently available conditional-operator contraction 1.
The vacuum is center even, so h_N>=Omega^2; the intrinsic diagonal at time
2l is indeed the squared Doob `L2(pi)->L-infinity(pi)` norm. This is an
additional price, not a consequence of the spectral norm q alone.

Requested clarification, communicated to both parent and the source task:
write the finite-frame matrix explicitly as
`A_ab=E[s conjugate(phi_a(X)) phi_b(Y)]` and
`B_ab=E[conjugate(phi_a(X)) phi_b(X)]`.
This two-endpoint cross matrix is not the same object as ST4's
same-configuration signed Gram `E[s Phi^* Phi]`. Either statement is valid
in its own contract, but composition must preserve that distinction. The
uniform-other-temporal-pooling extension should continue to specify its
positive projector rather than allowing an arbitrary label-positive prior.

No blocking mathematical issue found in the displayed main PS4 contract.
The physical scaling of q and the actual source-weighted H_r remain unpaid.
