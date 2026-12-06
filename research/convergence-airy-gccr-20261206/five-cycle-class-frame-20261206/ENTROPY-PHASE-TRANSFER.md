# Cycle 3 — Symmetric reverse entropy controls every odd phase channel

2026-12-06. Baseline 52a56fa0f82c8cab32da432da231fa4862b282c2,
after Cycle 2 / EC1–EC6. Status: **REVIEWED** by the root integrator; see ENTROPY-TRANSFER-REVIEW.md;
the displayed finite controls are **EXACT-FINITE-CERTIFICATE**.
The actual Wilson affine-mixture and sewing inputs remain **CONDITIONAL**.

## 0. Construct → attack → repair

**Construct.** A symmetric feasible entropy reference suggests that the
actual affine relation phases should cancel. Apply Cycle 2 to the
actual positive relation weights, then compare that law with its
input-shift partner.

**Attack.** A small entropy averaged under an arbitrary boundary prior
does not control the common law after block scalars and the even trace
are inserted. Even with the right law, correlated bad skeletons do not
allow a product of separately averaged local contractions. A small
global mean does not give a uniform bound on every retained skeleton.

**Repair.** First prove the exact symmetric-reference / affinity
variational identity. It controls the complete odd operator norm
pointwise. Glue under the actual reflected law with the original
dimension and even-trace denominator. If using an averaged entropy
instead, certify it for the actual **joint** skeleton-and-relation law;
a separate joint bound then applies. Positive exact counterexamples
fix all three limitations.

## 1. An exact symmetric-reference identity

Let \(\mathcal A\) be a finite state space with an involution J.
Fixed points are allowed. Let \(\pi_a>0\) be the actual normalized
state weights, and let \(s_a\ge0\) be a J-invariant probability.
Define

\[
\mathfrak a=\sum_a\sqrt{\pi_a\pi_{Ja}},\qquad
\gamma_a=\frac{\sqrt{\pi_a\pi_{Ja}}}{\mathfrak a}.
\]

The probability \(\gamma\) is J-invariant.

### EP1. Symmetry entropy and affinity

\[
\boxed{
D(s\Vert\pi)=D(s\Vert\gamma)-\log\mathfrak a.
} \tag{EP1}
\]

Consequently

\[
\inf_{s:J_*s=s}D(s\Vert\pi)=-\log\mathfrak a,\qquad
D(s\Vert\pi)\le\delta\ \Longrightarrow\ \mathfrak a\ge e^{-\delta}.
\tag{EP2}
\]

**Proof.** J-invariance gives
\(\sum s_a\log\pi_{Ja}=\sum s_a\log\pi_a\). Insert
\(\log\gamma_a=(\log\pi_a+\log\pi_{Ja})/2-\log\mathfrak a\)
in \(D(s\Vert\gamma)\). Nonnegativity of relative entropy and the
choice \(s=\gamma\) give the infimum. ∎

The identity permits zeros in s using \(0\log0=0\). With zeros in π
one can restrict to the common support for a finite divergence; the
positive formulation above suffices for the certificate.

The elementary affinity/TV bound is

\[
\begin{split}
\operatorname{TV}(\pi,J_*\pi)
&=\frac12\sum_a|\sqrt{\pi_a}-\sqrt{\pi_{Ja}}|
                   (\sqrt{\pi_a}+\sqrt{\pi_{Ja}})\\
&\le \sqrt{1-\mathfrak a^2}.
\end{split} \tag{EP3}
\]

This is Cauchy–Schwarz; the two squared sums are
\(2-2\mathfrak a\) and \(2+2\mathfrak a\).

## 2. Full odd-space bound, with strong relations retained

Use AC1–AC7 from AFFINE-CHARACTER-TRANSFER.md: the relation A has
full left and right projections; \(U_A\) is its bistochastic normalized
operator, and \(\pi_x\) is the **actual** conditional law on relation
states at retained skeleton x, including all rank and scalar factors.
Let \(C_v\) be the target input translation, \(P_-=(I-C_v)/2\), and
let J act on relations by \(A\mapsto A+(0,v)\). Then

\[
U_{JA}=U_A C_v,\qquad U_{JA}P_-=-U_AP_-.
\]

As in AC13,

\[
T_xP_-=\frac12\sum_A(\pi_x(A)-\pi_x(JA))U_AP_-,
\qquad
\|T_xP_-\|\le\operatorname{TV}(\pi_x,J_*\pi_x).
\]

### EP2. Entropy-to-full-odd contraction

If there is a J-invariant reference \(s_x\) with
\(D(s_x\Vert\pi_x)\le\delta(x)\), then

\[
\boxed{
\rho(x)^2:=\|T_xP_-\|^2
\le1-\exp[-2\delta(x)].
} \tag{EP4}
\]

If Cycle 2 supplies this reverse divergence from an exactly feasible
affine residual of oscillation \(\omega(x)\), one may use

\[
\rho(x)^2\le1-\exp[-\omega(x)^2/4]. \tag{EP5}
\]

These inequalities control every odd linear combination. They are not
diagonal Walsh tests, and there is no factor \(2^{\operatorname{rank}A}\).
The indispensable price is the actual phase-weight entropy. The
involution must preserve the allowed relation-state support; discarded
partners cannot be silently reinstated with a different normalization.

For an actual finite mixture, the weights to put into Cycle 2 are
\(w_x(A)=2^{-r(A)}\lambda_x(A)\), so
\(\pi_x=w_x/\sum_A w_x(A)\). Extra constraints are allowed only when
this actual law satisfies them. A symmetric reference is not obtained
merely by declaring the target phase to be uniformly distributed.

### Sharp positive phase control

For two translation relations \(I,C_v\), take
\(\pi=((1+t)/2,(1-t)/2)\), \(|t|<1\), and \(s=(1/2,1/2)\).
Then

\[
D(s\Vert\pi)=-\tfrac12\log(1-t^2),\quad
\mathfrak a=\sqrt{1-t^2},\quad
\operatorname{TV}=|t|,\quad
\|TP_-\|=|t|.
\tag{EP6}
\]

Thus EP4 is sharp. On a one-bit boundary the corresponding kernel is
strictly positive, and a reflected n-block chain has exact bias \(t^{2n}\).

The script also retains the prior rare-mode geometry: average the
shears \((u_0,u')\mapsto(u_0+a\cdot u',u')\), and pair each shear with
its input-center translate. Give its two partners probabilities
\((1\pm t)/(2D_-)\). The complete odd Gram is the rank-one matrix
whose entries are \(t^2/D_-\); its norm is \(t^2\), although every
diagonal entry is smaller by \(D_-\). The symmetric entropy correctly
returns \(-\frac12\log(1-t^2)\), independent of that spurious diagonal
gain. Taking \(t\) near one does not pass a small-entropy test.

## 3. The correct reflected common-law interface

Retain the actual matched sewing hypothesis

\[
Z_m=\int\nu(dx)c_{\rm sew}(x)
       \operatorname{Tr}(S_x^*S_x C_v^m),
\quad S_x=T_n(x)\cdots T_1(x),
\]

with center-equivariant blocks and the finite positive even-trace
normalization specified in AC14. Write
\(h_\pm=\|S_xP_\pm\|_{\rm HS}^2\), \(D_-=\dim P_-\), and

\[
dQ(x)=\frac{d\nu(x)c_{\rm sew}(x)h_+(x)}
                    {\int d\nu\,c_{\rm sew}h_+},\qquad h_+\ge1.
\]

Set \(a_j(x)=1-e^{-2\delta_j(x)}\). EP4 and AC17 give

\[
\boxed{
b\le E_Q\min\!\left\{1,\,
\frac1{h_+(x)}
\min\!\left[
D_-\prod_j a_j(x),\
\min_j\left\{\eta_j(x)\prod_{\ell\ne j}a_\ell(x)\right\}
\right]\right\},
} \tag{EP7}
\]

where \(\eta_j=\|T_jP_-\|_{\rm HS}^2\) may be supplied by a separate
exact Gram certificate. The operator factors share the same x.
No independent re-sampling of x or normalization by \(\nu\) is inserted.

The cap at one uses more than positive semidefiniteness. Here S has a
nonnegative Markov kernel and \(C_v\) is the actual permutation of
boundary states. In the normalized-counting orthonormal coordinate
basis, its ordinary trace satisfies
\[
h_+-h_-=\operatorname{Tr}(S^*S C_v)
=\sum_{i,k}S_{ki}S_{k,C_vi}\ge0.
\]
Thus \(0\le h_-/h_+\le1\), as required. An arbitrary positive
semidefinite reflected matrix would not by itself justify this cap.

For one block, concavity of \(1-e^{-2t}\) permits the weaker but valid
\[
b\le\min\{1,\ D_-[1-e^{-2E_Q\delta}]\}. \tag{EP8}
\]
For several correlated blocks, their product cannot in general be
replaced by the product of the averages. If \(a_j\) is adapted to a
filtration under the actual Q and
\(E_Q[a_j\mid\mathcal F_{j-1}]\le r_j\), with all previous factors
\(\mathcal F_{j-1}\)-measurable, tower conditioning does give
\(E_Q\prod_j a_j\le\prod_j r_j\). This conditional hypothesis must be
proved; it is stronger than separate mean bounds.

## 4. An averaged certificate can work, but its joint law must be correct

There is also a useful alternative to uniform conditional certificates.
For finite skeleton space define the actual joint law

\[
\mu(x,A)=Q(x)\pi_x(A),\qquad J(x,A)=(x,JA).
\]

Suppose a J-invariant joint reference \(\sigma\) satisfies
\(D(\sigma\Vert\mu)\le\Delta\). Its skeleton marginal need not equal Q.
The joint affinity is
\(\mathfrak a_{\rm joint}=\sum_xQ(x)\mathfrak a_x\), so EP1–EP3 and
Cauchy–Schwarz/Jensen yield

\[
\begin{split}
E_Q\rho(x)^2
&\le E_Q(1-\mathfrak a_x^2)\\
&\le1-\left(E_Q\mathfrak a_x\right)^2\\
&\le1-e^{-2\Delta}.
\end{split} \tag{EP9}
\]

Thus a one-block reflected bias obeys
\(b\le\min\{1,D_-(1-e^{-2\Delta})\}\).
This does not give a bound on \(\sup_x\rho(x)\).

The same argument can be applied to a whole path of relation states
representing \(S_x\), provided the actual conditional sequence law is
retained, each path operator is a contraction, and its involution
anticommutes with the target input shift. One example is translating
the input relation in the first block of a compatible affine chain.
All full-path scalar, skeleton and even-trace factors remain inside
the actual joint law. An entropy certificate for a simpler prior is
not a substitute for that joint certificate.

## 5. Countercontrol: small entropy under the wrong prior

Let the skeleton be good or bad, with prior \(\nu(\mathrm{bad})=s\).
Use one-bit blocks with \(T_{\mathrm{good}}\) the uniform reset and
\(T_{\mathrm{bad}}=\frac{1+t}{2}I+\frac{1-t}{2}C_v\), \(0<t<1\).
Both kernels are strictly positive and \(h_+=1\).
Choose actual block scalars \(c_{\mathrm{good}}=1\),
\(c_{\mathrm{bad}}=s^{-1}\); reflected sewing has \(c_{\rm sew}=c^2\).
Then

\[
E_\nu D(s_0\Vert\pi_x)
=s[-\tfrac12\log(1-t^2)]\longrightarrow0,
\]

but
\[
Q(\mathrm{bad})=\frac1{1+s(1-s)},\qquad
b=Q(\mathrm{bad})\,t^2\longrightarrow t^2. \tag{EP10}
\]

Here \(s_0=(1/2,1/2)\). This refutes replacing Q by the bare prior.
The entropy under the actual Q stays of order one, correctly declining
to certify a vanishing bias.

## 6. Countercontrol: a common bad event prevents multiplication of means

Now take all scalars one, so \(Q=\nu\), and let n blocks share the same
good/bad skeleton. Each bad block has odd eigenvalue t; each good block
has odd eigenvalue zero. Then

\[
b=s\,t^{2n},\qquad
\prod_jE_Q\rho_j^2=s^n t^{2n}. \tag{EP11}
\]

For \(n>1,0<s<1\) the product of means is strictly smaller than the
actual answer. EP7 retains the correct \(s t^{2n}\). On the same
family \(E_Q\delta=s[-\frac12\log(1-t^2)]\to0\), while
\(\sup_x\rho_x=t\); this also rejects upgrading an averaged certificate
to a uniform one. EP9, which bounds the average, remains valid.

## 7. Physical scope and evidence

This cycle converts the finite entropy operation into a phase-sensitive
full-space certificate and identifies the correct source weights for
using it. It does not prove that the physical Wilson affine-state law
admits a sufficiently close symmetric reference, nor that the proposed
kernel is the whole physical transfer operator. It does not remove
the reflected-sewing hypothesis, boundary dimension, representation
tails, or continuum/volume matching requirements.

The public method card is the same pinned AlphaEvolve/FE operation used
in Cycle 2. EP1–EP3 are proved here directly; classical information
inequalities are not claimed as novel. No outside model session,
production Wilson sampling, or Lean replay is asserted.

Run python -I -B entropy_transfer_checks.py; Cycle-3 output is
ENTROPY-PHASE-CHECKS.json. Checks use exact rational probabilities,
formal prime-log identities, exact affinity when rational square
weights are chosen, full odd Walsh/Gram arithmetic on the shear
example, and the two actual-skeleton countercontrols. Floating
eigenvalues and optimizer tolerances play no role.
