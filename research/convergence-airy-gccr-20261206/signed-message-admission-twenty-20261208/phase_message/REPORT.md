# PM — Posterior powers, source memory, and matrix-valued actual messages

2026-12-08. Baseline `afbccabc773be13c5164844eda5b67dc888bc015`.
Five linked returns PM1–PM5, all **PROVED-DRAFT** at the displayed scopes.
The target is `P1-ACTUAL-SIGNED-CYCLE-SOURCE-ADMISSION` and the compatible
`P1-ACTUAL-SIGNED-MESSAGE-GRAM` interface. No typical physical-scale Wilson
posterior estimate, physical transfer matching, or continuum mass gap is
proved here.

## Contract and notation

An actual positive joint law of X,Y has probability marginals mu,pi and
pair density q relative to mu tensor pi. It defines Q f(x)=int q(x,y)f(y)dpi.
A real actual conditional mark xi=E[s|X,Y], |s|<=1, defines T=q xi.
All static labels and original class masses belong to this joint law. Set
B=T* T and D=Q* Q, with densities relative to pi. Then B is selfadjoint
positive, D is reversible Markov, and |B|<=D. All powers below are operator
composition powers on the **original** pi, not separately normalized laws.
Theorems also apply to any selfadjoint B dominated by a reversible Markov D,
except statements explicitly using B>=0 or B=T* T.

The inherited APO20 PG4 object is

    J_k(y)=int B^k(y,z)^2 / D^k(y,z) dpi(z),  k>=1.       (0.1)

On null denominators set the ratio to zero: |B^k|<=D^k ensures no omitted
mass. J_k is between 0 and1. It is a signed endpoint posterior second moment,
not an independently sampled loop observable. The scalar B has already
integrated all actual variables and mark conditionals specified by the block.

## PM1 — Direct posterior powers remove the cycle telescoping scale loss

### Trigger and primary mechanism

APO20 PG4 produces a positive 2k-cycle numerator at k=O(log M), but pays
k^2 in a telescoping estimate while its exact conditional odd norm has a
constant reserve. The natural attack is to retain the squared signed return
in J_k and use conditional-operator norm calculus directly. Raginsky,
arXiv:1411.3575v4, Section3.2, Theorem3.2 and proof (printed pp.13–14),
identifies chi-square contraction with a conditional-operator Rayleigh
quotient. We use that norm mechanism; its discrete-channel theorem is not
invoked as a Wilson mixing theorem. The following continuous inequality is
proved directly.

### Actual posterior-power majorant

For every f in L2(pi), weighted Cauchy–Schwarz gives

    |B^k f(y)|^2 <= J_k(y) D^k(|f|^2)(y).

Integrating and using reversibility yields

    <f,B^(2k) f> <= int [D^k J_k](z)|f(z)|^2 dpi(z).

Consequently

    B^(2k) <= M_(D^k J_k),
    ||B|| <= ||D^k J_k||_infty^(1/(2k))
           <= ||J_k||_infty^(1/(2k)).                  (PM1.1)

The inequality is valid by truncation for all L2 functions. In particular,
for the actual B=T* T, the right side bounds ||T||^2. There is no lower
bound on a rare class mass and no even-channel Poincare assumption.

There is also a literal positive two-lift interpretation. The kernel

    P((y,e),(z,f)) = D(y,z)[1+ef B(y,z)/D(y,z)]/2

where the displayed value is a transition density in z and a transition
probability mass in f, is reversible with stationary law pi tensor
uniform{+1,-1}. Its odd sector is B.
Its k-step parity posterior is B^k/D^k, so (0.1) is exactly its conditional
second moment. This lift is an algebraic realization of an already derived
kernel; it must not be substituted for the original magnetic label m or its
unequal posterior masses.

### Dimension-uniform return in the full-action APO20 conditional

Reuse APO20 PG1's exact full four-dimensional conditional, including every
side face and both caps, and its *one global* endpoint center quotient.
No new geometric realization is claimed. Reuse its full-spin bound

    a_n(beta)<=q^(n-1), q=beta/(beta+3/2).

Its B^k=T_(2wk), D^k=Q_(2wk). Put z=q^(2wk). For z<=1/8, the complete
character tail gives

    e=||k_(2wk)-1||_infty <=8z.

Choose

    k=max(1, ceil(log(16M)/(w log(1/q)))).              (PM1.2)

Then z<=(16M)^(-2), e<=1/(32M^2), and

    |B^k/D^k| <= tanh[M artanh(e)]
                <=2Me <=16M q^(2wk).

Here the product density lies between (1-e)^M and (1+e)^M and the single
shared center flip changes every coordinate. Since D^k is Markov,

    J_k <= (16M q^(2wk))^2,
    ||T||^2=||B|| <=(16M)^(1/k)q^(2w)<=q^w.           (PM1.3)

Thus at fixed positive w/beta the certified reserve 1-q^w remains positive
as M grows. This recovers a dimension-uniform certificate from posterior
mixing at k=O(log M); the previous cycle numerator alone lost log^2 M.
It is a change of certificate, not a new value of the exact spectrum.

For beta=32,w=8,M=1024, (PM1.2) chooses k27 and (PM1.3) gives a reserve 0.3068274, compared with APO20's conservative 1/1536 cycle-energy reserve.
The exact conditional reserve is still about0.533. The conditional exterior
remains engineered and rare; no actual typical occurrence is inferred.

### Remaining obstruction

An averaged J_k is not an operator certificate. Rare rows may support
normalized sources. This is the trigger of PM2.

## PM2 — Transported bad-row source Gram and one-sided full-source completion

### Source mechanism and new issue

Cohen–Migliorati, *Optimal weighted least-squares methods* (2017), Section1.2
and Section2.2, formulate finite spaces using their true L2 Gram and
reproducing envelope. We retain only this basis-independent norm mechanism;
their independent sampling theorem is not a claim about Wilson samples.
The old finite-source event adapter and ETD33 separator are reused. The new
quantity is the **transported actual posterior** D^k J_k and its conversion
through a positive B power to the original one-block source norm.

### A strictly positive rare-mode control

On two states let pi=(1-epsilon,epsilon), Q=(1-delta)I+delta Pi, where Pi
resamples pi. Take xi(x,y)=(1-delta)1_(y=b), so T=Q M_xi. Every positive
pair mass and both binary mark masses can be kept positive when delta>0.
Then B=M_xi Q^2 M_xi has one nonzero eigenvalue approaching1 as delta->0,
whereas J_k is supported only at b and int J_k dpi<=epsilon. Epsilon can
be arbitrarily small. This is a positive finite posterior control, not an
assertion that this particular rare mode occurs in Wilson theory.

### Exact finite source budget

Let F=span{f_1,...,f_r} in L2(pi), after quotienting null functions. Define

    G_ab=int conj(f_a)f_b dpi,
    H_ab=int [D^k J_k] conj(f_a)f_b dpi,
    theta_F=||G^(-1/2) H G^(-1/2)||.                  (PM2.1)

All cross terms use the same original pi. From (PM1.1), for a unit f in F,
<f,B^(2k)f><=theta_F. Since B>=0, scalar Jensen on its spectral measure
implies <f,Bf>^(2k)<=<f,B^(2k)f>. Thus

    ||T P_F||^2=||P_F B P_F||<=theta_F^(1/(2k)).        (PM2.2)

No invariance of F under B has been assumed. It would be incorrect to use
(P_F B P_F)^k in place of the complete B^k when calculating H.

If J_k<=j off E and J_k<=1 everywhere, let

    E_ab=int [D^k 1_E] conj(f_a)f_b dpi,
    theta_E=||G^(-1/2) E G^(-1/2)||.

Then the explicit criterion is

    theta_F <= j+(1-j)theta_E.                        (PM2.3)

The bad event is transported by the actual even kernel. If the existing
actual finite-source density price is R_F, then theta_E<=min(1,R_F pi(E)).
This follows by moving D^k to |f|^2 and preserving the actual pi; no source
law or class normalization is replaced.

### Full-source adapter with a quadrature error budget

Suppose the inherited ETD33 separator produces T0 with ||T-T0||<=epsilon,
and F contains the range of T0*. Then T0(I-P_F)=0, hence
||T(I-P_F)||<=epsilon. Orthogonal domain decomposition gives

    TT*=T P_F T*+T(I-P_F)T*,
    ||T||^2 <= ||T P_F||^2+epsilon^2.

Combined with the actual posterior Gram,

    ||T||^2 <= theta_F^(1/(2k))+epsilon^2.             (PM2.4)

For the positive separator envelope epsilon may be1-kappa, with the same
original actual marginals as ETD33. A sufficient strict acceptance budget is

    theta_F < (1-epsilon^2)^(2k).                     (PM2.5)

This is an all-L2 operator statement once its finite actual H is bounded.
It does not assume that the exact half-block messages are polynomial or that
the frame is small. A growing k requires an exponentially decreasing
posterior Gram budget, or a different paid completion; the error is visible.
The actual interacting H at physical scale is still OPEN.

The separately authored root SM1–SM2 conditional polynomial moment results
can be used as a source-event adapter where their actual private-link and
degree hypotheses have been verified; see
`../source_moments/SM2-PRIVATE-SOURCE-MATRIX.md`. This is reused with zero new
count. It does not automatically cover nonlinear half-block messages, and
its original outer source matrix remains to be bounded.

## PM3 — Integrating an intermediate source record creates a memory term

### Trigger and primary reading

PM2 needs the complete B^k. Iterating a compressed coarse message can erase
its unresolved output at every step, which is not the original integration.
Chorin–Hald–Kupferman, *Optimal prediction with memory* (2002), Section2,
equations(3)–(7), derives the projection/orthogonal-dynamics memory identity.
Only its orthogonal decomposition mechanism is used here; no Hamiltonian
mixing property is borrowed. The following bounded discrete identities are
proved directly.

### Exact noncommutation and a paid leakage budget

Let P be an orthogonal projection in the actual Hilbert space and Q0=I-P.
Then

    P T* T P - (PTP)*(PTP)=P T* Q0 T P>=0.            (PM3.1)

The right side is the squared norm of the discarded intermediate message.
It need not vanish when a coarse one-step signed response is small.

Write A=PTP,E=PTQ0,F=Q0TP,H=Q0TQ0 and M_n=PT^nP. Eliminating the unresolved
component from two block recurrences yields

    M_0=P, M_1=A,
    M_(n+1)=A M_n +sum_(j=0)^(n-1) E H^(n-1-j) F M_j. (PM3.2)

This is exact for every bounded T. In particular M_2=A^2+EF. If ||T||<=1,
q=||A||<1 and eta=||Q0TP||, telescoping gives

    ||T^nP-A^n|| <= eta sum_(j=0)^(n-1)q^j
                  =eta(1-q^n)/(1-q).                 (PM3.3)

The nonvanishing leakage floor is a source-range price. If P is the complete
physical Gauss projector and the true physical transfer intertwines gauge
transformations, P commutes with T and this memory term is zero. That known
symmetry fact must not be transferred to a projection onto only a selected
set of Wilson loops, coarse traces, or finite messages.

### Continuous SU2 Haar control with zero compressed odd step

Take probability Haar x,y in S3 and the strictly positive joint density

    q_R(x,y)=exp[beta x dot R y]/F0(beta),             (PM3.4)

where R is left multiplication by the unit quaternion i. Both marginals are
exactly Haar. This is an exact continuous Wilson-type single-face kernel;
no full four-dimensional action admission is claimed for this control.
The kernel is invariant under simultaneous center inversion. Work in its
center-odd L2 sector, and let P be conditional expectation onto x0 (within
that odd sector).

For every odd scalar function f(y0), rotation covariance of the spherical
integral says T_R f(x)=h((R^-1 x)_0)=h(x1) for an odd function h. Haar
conditional on x0 is symmetric in x1. Therefore

    P T_R P=0 on the entire observed odd source space. (PM3.5)

Nevertheless f(x)=2x0 has Haar L2 norm1 and

    ||T_R f||^2=a_2(beta)^2,
    P T_R* T_R P f=a_2(beta)^2 f.                    (PM3.6)

The erased mode is precisely2x1. As beta grows this hidden return approaches
one despite the zero compressed step. This control addresses an invalid
operator composition, not a physical gauge-invariant Wilson source no-go.
Every application to physical source loops must establish its own source
algebra and time direction; the accompanying band_source stream does that
separately. It is legitimate to hide variables for a single expectation,
but repeated hidden-state resampling changes the multi-block law unless
( PM3.1 ) or a corresponding memory budget is paid.

## PM4 — Normalized matrix phase cycles retain source interference

### Trigger, actual construction, and source scope

Internal finite sources need matrix messages; a scalar sign or a trace of a
holonomy can miss an invariant direction. Bandeira–Singer–Spielman,
arXiv:1204.3873v1, Section1.1 and equation(1), supplies the covariant energy
normalization. APO20 supplies the normalized two-bridge law. The new return
allows anisotropic matrix amplitudes, complex source fibers, and actual
bridge normalization. Existing two-axis adjoint anchoring is only a control,
not recounted or promoted to a physical transfer estimate.

An actual fiber message is obtained, for example, from a unitary mark V of
the original joint variables:

    T f(x)=int q(x,y) E[s V|x,y] f(y) dpi(y), |s|<=1.

Each conditional matrix is a contraction. Its B=T* T has the form
B(y,z)=D(y,z)R(y,z), where D=Q*Q and R is an average of products of those
contractions under the true shared-X posterior. Thus

    ||R(y,z)||<=1, R(z,y)=R(y,z)*.                    (PM4.1)

No auxiliary independent unitary or fresh category prior is introduced.
Whether a specified Wilson physical source admits such a unitary fiber
representation is an explicit admission hypothesis, not a consequence of
having a finite numerical Gram matrix.

### Polar energy and normalized holonomy loss

For a general selfadjoint matrix kernel satisfying(PM4.1), take the left
polar factorization R=H U, H=(RR*)^(1/2), 0<=H<=I. Complete the partial
isometry to a unitary, choosing U_zy=U_yz*. Set

    K(y)=I-int D(y,z)H(y,z)dpi(z)>=0.

Expanding squares gives the exact energy

    <f,(I-B)f> = int f* K f dpi
      +1/2 int D(y,z)[f(y)-U_yz f(z)]*
                    H_yz[f(y)-U_yz f(z)] dpi(y)dpi(z). (PM4.2)

For L=2k>=4 use APO20's actual normalized two-k-bridge law nu_L. On each
edge put a_e=lambda_min(H_e); let a_gamma=product a_e and
W_gamma=U_01 U_12 ... U_(L-1,0). Define the positive matrix at the root

    A_L(y0)=E_nuL[a_gamma (I-W_gamma)*(I-W_gamma)|y0]. (PM4.3)

Unitary telescoping and Cauchy–Schwarz imply

    ||(I-W_gamma)f(y0)||^2
       <=L sum_edges ||f(yi)-U_i,i+1 f(yi+1)||^2.

Multiply by a_gamma. It is at most each selected a_e, and a_e I<=H_e.
Every edge marginal of nu_L is exactly D dpi dpi. Thus

    int f* A_L f dpi <=2L^2 [<f,(I-B)f>-int f* K f dpi],
    I-B >= M_(K+A_L/(2L^2)).                         (PM4.4)

For scalar R this is exactly the previous d+kappa_(2k)/(2k^2), since
(I-W)^2=4 on a negative cycle and zero otherwise. For a unitary source-frame
change O(y), orthogonal in real fibers, R transforms as O(y)R(y,z)O(z)*;
both K and A_L conjugate at the root. The fiber Hilbert metric is fixed.
A pure coordinate connection R(y,z)=O(y)*O(z) has K=0,W_gamma=I and no
false holonomy reserve. Null singular values cause no ambiguity in the
bound: a_gamma is then zero on that path.

### Matrix occupation cannot be replaced by a trace

An SO3 rotation by pi about e1 has
(I-W)*(I-W)=diag(0,4,4): its positive trace leaves one exact fixed direction.
Equal positive occurrence of pi rotations about e1 and e2 gives the average
diag(2,2,4), which is positive in every direction. More generally two axes
n,m, rotation angles at least theta away from0 modulo2pi and each weighted
occurrence at least p give the lower bound

    A_L >=4p sin^2(theta/2)(1-|n dot m|) I.            (PM4.5)

This is a conditional matrix occupation criterion. Its occurrence must be
proved under the actual endpoint/bridge/source law, with the path amplitude
and original class scalar retained. Local adjoint occupation alone does not
supply it. Abelian scalar fibers recover the scalar cycle theorem; no
non-Abelian confinement conclusion is made.

## PM5 — Directional loss propagation survives singular matrix messages

### Trigger and primary mechanism

The least-singular-value product in(PM4.3) can vanish whenever a path crosses
a rank-deficient edge. It then misses contraction caused by transport into
different lossy directions. Watrous, *The Theory of Quantum Information*,
author's2018 draft, Theorem2.22 and its Kraus proof (printed pp.82–84),
supplies the completely-positive order-preservation mechanism. We use only
that matrix algebra, not a quantum mixing theorem.

### A positive propagation on the actual state and source fiber

For B=D R as above define, on positive matrix fields X,

    L(X)(y)=int D(y,z) R(y,z)X(z)R(y,z)* dpi(z).       (PM5.1)

It is completely positive, L(I)<=I, and is selfadjoint for the integrated
Hilbert–Schmidt pairing because D is reversible and R_zy=R_yz*. Jensen for
the actual conditional D row gives

    (Bf)(y)(Bf)(y)* <= L(ff*)(y).

Applying the positive map inductively gives

    (B^n f)(B^n f)* <= L^n(ff*).

After integrating the trace and using the adjoint relation,

    B^(2n) <= M_(L^n I),
    ||B|| <= [ess sup_y ||L^n I(y)||]^(1/(2n)).        (PM5.2)

The first line means quadratic-form domination; B is selfadjoint. For an
actual B=T* T, the second line bounds ||T||^2. At no point is R inverted or
replaced by its minimum singular value. The map uses the **already integrated
conditional mean matrices** R; replacing them by unintegrated unitary marks
would give a different, often lossless, majorant.

Write V=I-L(I)>=0. Then the loss after n steps has the exact positive sum

    I-L^n(I)=sum_(j=0)^(n-1) L^j(V).                 (PM5.3)

Thus sufficient occupation is matrix order of the sum of transported losses,
not merely a count of edges with scalar loss. This sum may have a positive
minimum even when each local V has a null direction.

### Exact rank-deficient finite control

Take two states of equal pi and D transition matrix

    D = [[3/4,1/4],[1/4,3/4]].

Use a three-dimensional real fiber, P=diag(1,0,0), E=e1 e2^T, and set

    R11=R22=diag(1,2/3,2/3), R12=E, R21=E^T.

The full6x6 B is symmetric positive. Its largest eigenvalue is
(5+sqrt5)/8, about0.904508. Every nontrivial closed path connecting the two
states has a rank-one edge, so the amplitude in(PM4.3) vanishes; staying
paths have U=I. Therefore A_L=0 at every length. The local K has a null
direction at state1, so its essential minimum alone is also zero.

Nevertheless direct rational matrix multiplication gives

    L(I)(1)=diag(1,1/3,1/3),
    L(I)(2)=diag(3/4,7/12,1/3),
    L^2(I)(1)=diag(43/48,1/9,1/9),
    L^2(I)(2)=diag(9/16,4/9,1/9).

Hence

    ||B|| <=(43/48)^(1/4)<1.                         (PM5.4)

All matrices R lie in the convex hull of SO3: P and E are rotated axis
averages, and R11=(2/3)I+(1/3)P. Thus this is a positive classical
representation-channel control rather than a negative matrix-weight trick.
It is not an interacting Wilson sample or a proved physical embedding.
A single rank-one matrix can preserve a direction, and unitary R can make
L(I)=I despite frustrated holonomy; PM4 and PM5 detect complementary
mechanisms. Neither uniformly dominates the other.

## Physical scope and next quantitative object

The scalar PM1/PM2 interface applies directly to an actual signed Wilson
block once that block and its source space have been constructed. PM3
prevents unpriced repeated coarse erasure. PM4/PM5 apply when the actual
message admits the displayed matrix contraction representation in its true
Hilbert metric. Their finite controls test these operator claims, not typical
Wilson occupation. The original target scalar and all electric/neutral/source
contracts remain explicit. The immediate dynamical target is a bound on the
actual transported posterior Gram H or the actual matrix loss sum (PM5.3),
with the separator tail and complete physical source admission paid.
