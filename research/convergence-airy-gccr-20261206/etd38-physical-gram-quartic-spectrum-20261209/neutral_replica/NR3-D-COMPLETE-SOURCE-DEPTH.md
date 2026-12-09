# NR3-D — paid many-body depth for the actual Wilson exchange source Gram

2026-12-09. **PROVED-DRAFT.** New return after the dedicated trigger in
`TRIGGER-NR3-DEPTH.md` and primary proof retrieval. The graph is the exact
connected Wilson cactus from NR2: M disjoint filled square loops joined at
designated roots by M−1 bridge edges forming a tree. All original magnetic
faces, temporal Wilson links and Gauss constraints of this graph remain.
The graph is not a periodic three-dimensional spatial slice. No target4D
magnetic crossing term is removed or compared without payment.

The late incoming ETD38 R1 already gives the actual physical exchange law,
and R3 gives massive-Gaussian typical matching lock. Those are inherited.
ETD37 charge fusion and late ETD38 SC5 supply the rooted-cell spectral
inputs below. The new content is a quantitative **complete-source** bound
on the actual correlated many-cell Wilson posterior, with an explicit
beta/volume price, and a corresponding necessary depth at fixed beta.
It is not another count for the general logarithmic product-mixing principle.

## 1. Exact original tree integration leaves a Markov postprocessing

Let `p_beta(U)=exp(beta Re U)/F0(beta)` be the normalized original one-link
kinetic density and put

    k_beta=p_beta^(*4),
    T_beta=m_beta K_beta^4 m_beta,
    m_beta(U)=exp[-beta(1-Re U)/2].

T acts on the complete rooted-loop `L2(SU2)`, before its residual
conjugation constraint. Let lambda, Omega be its actual Perron root and
unit Haar Perron vector. Omega is a positive class function by uniqueness.
Define its exact Doob transition P, stationary law pi=Omega²dU, and

    q=||P-Pi||<1,
    q0=||P-Pi|| on the class-function subspace,  0<q0<=q.

Tree gauge and integration of the three bivalent vertices on each square
give, before the final simultaneous conjugation projection G,

    A_M=T_beta^(tensor M) R_beta,
    R_beta=int prod_(ij in tree) p_beta(g_i g_j^(-1))
                 tensor_i C_(g_i) prod_(i != root) dg_i,
    g_root=I.                                           (D.1)

This is the already recorded exact bridge formula. The bridge weight has
total mass one by leafwise Haar integration. Each C_g is conjugation of
the original holonomy, preserves pi, and commutes with T and with P.
Consequently R is a genuine Markov operator preserving pi^(tensor M).
It is generally correlated across the loop factors; independence of its
g_i is not assumed. R also commutes with simultaneous conjugation.

The product Perron vector survives R and G; the physical root is exactly
lambda^M. After the *actual* product Perron transformation the complete
physical operator, represented on all rooted holonomies with its Gauss-null
complement retained, is therefore

    P_M=P^(tensor M) W,       W=R_beta G,
    P_M^n=(P^n)^(tensor M) W^n.                         (D.2)

W is a pi-product-preserving Markov operator commuting with P^(tensor M).
Equation D.2 is postprocessing of a proved integrated product operator;
it is not an assertion that the final physical rows are independent.
Relative-orientation physical states are retained. The final G must not
be replaced by separate class projections on the individual loops.

## 2. A one-cell intrinsic density bound with its Perron factors paid

Normalized convolution averages a density, so

    min p_beta <= k_beta(U) <= max p_beta,
    max k_beta/min k_beta <= exp(2 beta).              (D.3)

Put f=m_beta Omega and F=int f dU. The Perron equation gives
`Omega(U)=m_beta(U)(K_beta^4 f)(U)/lambda`, while
`lambda=int f(U)k_beta(U,V)f(V)dUdV`. Thus the exact density of P
relative to pi is

    p(U,V)=lambda k_beta(U,V)/[(K_beta^4 f)(U)(K_beta^4 f)(V)].

Bounding the three actual positive integrals by the extrema in D.3 gives

    exp(-4 beta) <= p(U,V) <= exp(4 beta)=:kappa_beta. (D.4)

The magnetic and Perron factors have not been approximated. This bound
has a beta price but no number-of-cells price.

For `n>=2`, reversibility and the complete spectral norm q imply

    p_n(U,V)-1
      =<p(U,.)-1, P^(n-2)[p(V,.)-1]>_pi,

    sup_(U,V)|p_n(U,V)-1|
       <= (kappa_beta-1) q^(n-2)=:delta_n.            (D.5)

Indeed `||p(U,.)-1||²=int p(U,z)² dpi(z)-1<=kappa_beta-1`.
This is two-sided L2 smoothing of the actual rooted transfer. It does
not use the slow raw-link gauge modes as a physical spectrum.

## 3. Binary divergence contracts under the retained bridge/Gauss law

For probability densities a,b define

    J(a,b)=int (a-b)^2/[2(a+b)].

It is the f-divergence for `phi(t)=(t-1)^2/[2(t+1)]`, with
`phi''(t)=4/(t+1)^3>0`. If a Markov kernel W is applied to both
probabilities, the new likelihood ratio is the conditional expectation
of the old ratio under the b-law. Conditional Jensen therefore gives

    J(aW,bW)<=J(a,b).                                 (D.6)

This continuous proof is the direct extension of the primary lumping/
convexity proof in Csiszar–Shields, Lemma4.1 and equation4.1. It permits
singular deterministic conjugation channels, as in W. No density of W
with respect to an independently chosen law is needed.

Fix two input M-loop configurations x,y. For P_M^n their two ordered
matching laws are the pushforwards, through `W^n tensor W^n`, of the
two matching laws formed from the rooted product `(P^n)^(tensor M)`.
The pushforward kernel is the same for the two labels. Equation D.6
therefore bounds the *actual* matching posterior-square row J_n(x,y)
by that of the integrated rooted product.

If delta_n<=1/2, each rooted row density u lies in
`[1-delta_n,1+delta_n]`. For two such rows u,v,

    KL(u||v)+KL(v||u)
       =int(u-v)(log u-log v)
       <=4 delta_n²/(1-delta_n).

The elementary inequality
`2(a-b)^2/(a+b)<=(a-b)log(a/b)` shows that the matching J is at most
one half of this row Jeffreys divergence. Relative entropy is additive
on the actual rooted product. Consequently, with all bridge and Gauss
postprocessing still present,

    sup_(x,y) J_n(x,y)
      <= min{1,4 M (exp(4 beta)-1)^2 q^(2n-4)}=:j_n,
                whenever delta_n<=1/2.               (D.7)

The estimate is uniform in the arrangement and depth of the bridge tree.
Its M dependence is linear before the known temporal decay; there is no
uncontrolled global density ratio of order exp(cM).

## 4. The whole transported source Gram, not a chosen source list

Let eta_M be the true unordered-pair marginal from
`pi_M=pi^(tensor M)`, and let Q and S be its actual one-step exchange
kernels. Composition on symmetric and antisymmetric tensors gives

    Q_n=Q^n,        S_n=S^n,
    J_n(x)=int S_n(x,z)^2/Q_n(x,z) d eta_M(z).

For every source F in L2(eta_M), weighted Cauchy–Schwarz and reversibility
give

    ||S_n F||² <= int (Q_n J_n)|F|² d eta_M.

For any finite source family, including arbitrary interference and all
physical sectors, write

    G_ij=int conj(F_i) F_j d eta_M,
    H_(n),ij=int (Q_n J_n) conj(F_i) F_j d eta_M.

Since Q_n is the true Markov kernel, D.7 proves the complete form bound

    0 <= H_n <= j_n G.                                (D.8)

No source dimension, L-infinity bound or independence assumption is used
in this upper estimate. A singular G is treated on its actual quotient.
For the inherited `B=S*S, D=Q*Q` interface take n=2k; then this is exactly
the full signed-power transported Gram, not the power of a pointwise
absolute kernel.

At any fixed beta, q<1 is already a genuine rooted compact-operator fact.
For every desired `q<q_*<1`, D.7 gives `H_n<=q_*^(2n)G` as soon as

    delta_n<=1/2,
    n >= log[4M(exp(4beta)-1)^2 q^(-4)]
                       /[2 log(q_*/q)].              (D.9)

Thus a complete-source depth of order log M suffices at fixed beta.

### Cold beta with an explicit volume/beta price

Incoming SC5 proves, on the complete rooted Hilbert space and with its
actual Perron normalization,

    q(beta) -> r4=3-sqrt(8)<1/4.

This is an inherited fixed-cell norm limit, not reproved or counted here.
It supplies a finite, not numerically certified beta0 such that
q<=1/4 for all beta>=beta0. For such beta and every tree with M>=1,

    n >= ceil[5+(log M+8 beta)/log 4]                 (D.10)

implies both delta_n<=1/2 and

    H_n <= 4^(-n) G.                                 (D.11)

Indeed D.7 is at most
`4M exp(8beta) 4^(-2n+4)`, which is <=4^(-n) exactly under D.10.
The delta condition follows with room to spare from the same inequality.
If n must equal 2k, round upward to the next even integer.

For a control refinement with beta=O(log(1/a)) and M bounded by a fixed
power of 1/a, this preliminary depth is O(log(1/a)) and its physical time
`a n` tends to zero. Every fixed positive physical step count of order
1/a eventually exceeds it. This is a valid scaling observation on this
specific graph family, not a comparison with the target4D Wilson spectrum.

## 5. A logarithmic depth is necessary for this posterior criterion

Fix beta. Choose a real normalized, centered class eigenfunction f of the
actual rooted Doob operator with eigenvalue q0>0. Compact smoothing makes
`B=||f||_infinity<infinity`. Observing only each square holonomy class in
D.2 gives the exact product of its true class-function transitions: both
R and G act trivially on those observations.

For two observed one-loop n-step rows u_x,u_y let
`h_n(x,y)=int sqrt(u_x u_y) dpi_class`, and put
`t_n=E_(pi_class^2) h_n²`. Then

    q0^n |f(x)-f(y)|
       =|int f(u_x-u_y)|
       <=sqrt[8 B²(1-h_n(x,y))].

Averaging the square, using Var(f)=1 and `1-h²>=1-h`, gives

    1-t_n >= q0^(2n)/(4 B²).                          (D.12)

For the regular physical one-square pair source
`F=(f(U_1)-f(U_2))/sqrt(2)`, its true pair norm is one and
`||F||_infinity²<=2 B²`. Observation decreases J, hence actual posterior
loss is at most observed posterior loss. For the latter,
`1-J=int 2ab/(a+b)<=int sqrt(ab)`; the observed product affinity is the
product of the M squared one-loop affinities. Therefore

    theta_F,n := int (Q_n J_n)|F|² d eta_M
       >=1-2 B² t_n^M
       >=1-2 B² exp[-M q0^(2n)/(4 B²)].              (D.13)

Here U_1 and U_2 denote the two replica holonomies of one fixed square;
they are not two different loop indices in the M-loop spatial graph.

This preserves the real transported source: reversibility moves Q_n
onto |F|², whose supremum is at most 2B². No new independent source draw
is introduced. Thus, for any delta>0, if

    n <= (1-delta) log M/[2 |log q0|],

the actual coefficient tends to one as M grows. In particular n=o(log M)
cannot pay a uniform complete-source posterior reserve. Equations D.9 and
D.13 establish the order of the required depth at fixed beta. The lower
bound is not claimed uniform in beta, because B and q0 have their actual
beta dependence.

## 6. Meaning, controls and unpaid scope

This return repairs a specific overly strong sufficient criterion on an
explicit family where the physical gap is already known. It is not a new
four-dimensional gap theorem. It shows that the criterion's typical
volume lock can be removed at a paid, submacroscopic preprocessing depth,
while retaining complete actual source coverage and the correlated Gauss
law. The upper proof uses genuine positive postprocessing; simply
declaring different Wilson bands independent would not prove it.

On a U1 filled cactus the bridge conjugation channel is trivial, so the
same bound follows with its true rooted spectrum. This is not a
non-Abelian confinement diagnostic. A massive Gaussian product has the
corresponding logarithmic matching cost, already incoming R3/old controls.
Adding an unfilled connector cycle destroys the rooted product/tree law
and introduces the genuine free rotor modes; D.10 is not asserted for
that graph. Crossing magnetic faces on the target lattice destroy D.2;
their price remains the original unresolved dynamics.

No external audit, Lean proof, interval spectral enclosure or full4D
Gibbs sample is claimed. The whole proof uses the original continuous
Haar transfer; finite diagnostics are labeled separately.

## Sources and exact reading scope

- Csiszar–Shields, *Information Theory and Statistics: A Tutorial* (2004),
  [author institute PDF](https://www.renyi.hu/~csiszar/Publications/Information_Theory_and_Statistics:_A_Tutorial.pdf),
  Section4, equation4.1 and the complete Lemma4.1 lumping/convexity proof,
  printed page448. The subsequent Theorem4.1 proof and its warning about
  varying small reference masses were also read. Only the elementary
  conditional-convexity mechanism is used; D.6 supplies its continuous
  Markov version explicitly. Relevant retrieval `turn936276644view1/2`.
- Incoming ETD38 SC5 Sections1–3, including the full Haar-rescaled
  Hilbert–Schmidt domination and Hermite spectrum, read in full. The
  complete rooted-cell norm limit in D.10 is credited to it.
- Incoming ETD38 main/R1/R3 were read in full before this trigger;
  physical exterior admission and Gaussian typical locking are inherited.
- Three lab/community cards in `../neutral_replica/SOURCES.md` are reused
  with their exact recorded scopes and zero new count.
- The author-hosted Levin–Peres Markov-mixing PDF and two alternate
  retrieval routes failed. No proof from that inaccessible file is
  claimed read. D.5 is proved directly above.
