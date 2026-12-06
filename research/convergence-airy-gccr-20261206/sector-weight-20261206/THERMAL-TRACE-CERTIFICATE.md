# A finite Wilson sector-weight certificate with the complete electric tail

2026-12-06. This note advances the sector-weight task following commit
`d363d825e7c77876e06b05859c178fe823218c2e`. It reuses the positive electric
truncation already proved in `attack-update-20261206/TWO-PLAQUETTE-CHANNELS.md`
S7--S9. The new part is a complete thermal-trace and sector-weight enclosure,
including magnetic approximation error, computable acceptance conditions,
and convergence for every fixed finite box. No uniform continuum or
infinite-volume estimate is asserted.

## 1. Exact operator and sector hypotheses

Work in the finite spatial lattice's physical gauge-invariant Hilbert space
H. Center projectors Q_e commute with the normalized electric transfer K,
the magnetic multiplier M, and each other. In one fixed magnetic background
and with one common transfer normalization, write

    T = M K M,    G=M^2,    0<G<=g I,    0<=K<=I.

K is trace class on a finite lattice. M is bounded and self-adjoint. The
usual harmless magnetic scalar shift permits g=1 for Wilson theory:
if W=sum_p z_p Tr(U_p)/2 and N_p is the number of spatial plaquettes, use

    G=exp[beta(W-N_p I)],    -N_p I<=W<=N_p I.

Use the SAME shift in all magnetic backgrounds when comparing partition
functions. Independently normalizing each background by its Perron root
would change those ratios.

Let P_N be a finite representation projection that includes all admissible
intertwiners of the retained labels. It commutes with K and all Q_e. Put
R_N=I-P_N. For each sector e, available positive numbers are

    k_e = ||P_N K Q_e||,
    s_e = Tr(P_N K Q_e),
    k_tail,e >= ||R_N K Q_e||,
    t_tail,e >= Tr(R_N K Q_e),
    t_tail,e(n) >= Tr[R_N K^n Q_e].

These are ELECTRIC quantities, not assumptions about the interacting gap.
They can be bounded from the explicit Bessel eigenvalues and physical
representation multiplicities. Dropping Gauss constraints gives a valid
but often expensive upper bound; cycle/homology filtering improves it.

## 2. Positive truncation avoids a square-root coupling loss

Define

    T_N=M P_N K P_N M.

Because P_N commutes with K,

    E_N=T-T_N=M R_N K R_N M >=0.                         (C.1)

This is the important truncation. It is NOT P_N T P_N, and it does not
replace the magnetic multiplier by its compression. In sector e,

    ||E_N Q_e|| <= delta_e := g k_tail,e,
    Tr(E_N Q_e) <= tau_e := g t_tail,e.                 (C.2)

The nonzero spectrum of T_N Q_e is exactly the spectrum of the finite
matrix

    B_e=P_N Q_e K^(1/2) G K^(1/2) Q_e P_N.             (C.3)

Indeed take X=M P_N K^(1/2) Q_e and use XX* versus X*X. The matrix in (C.3)
contains the EXACT compressed magnetic exponential. Computing
exp(beta P_N W P_N) instead does not compute it.

## 3. Exact-core complete heat-trace enclosure

Let n>=1 be an integer heat circumference, z_e(n)=Tr[(T Q_e)^n],
z_N,e(n)=Tr(B_e^n), and let b_e>=||B_e||. Then

    z_N,e(n) <= z_e(n)
       <= z_N,e(n) + n (b_e+delta_e)^(n-1) tau_e.       (C.4)

**Proof.** In the sector, T=T_N+E_N with E_N>=0. Along
A_t=T_N+tE_N, trace cyclicity gives

    d/dt Tr(A_t^n)=n Tr(E_N A_t^(n-1)).

This is nonnegative, even though the two factors need not commute.
It is at most n ||A_t||^(n-1) Tr E_N, and
||A_t||<=||T_N||+||E_N||<=b_e+delta_e. Integrate t from 0 to 1.
Equivalently the lower bound follows from min--max. Trace-class
approximation justifies the same calculation in the infinite-dimensional
physical Hilbert space.

There is no uncounted density-of-states constant in (C.4): tau_e counts
ALL omitted electric states, including multiplicities and center sectors.
No exact Perron root is assumed known. A genuine finite neutral Rayleigh
trial or its complete finite heat trace supplies the denominator below.

### 3.1 A complementary Schatten bound

The nonzero spectrum of E_N equals that of
R_N K^(1/2) G K^(1/2) R_N. The latter is <=g R_N K R_N.
Therefore Tr(E_N^n Q_e)<=g^n t_tail,e(n). Schatten triangle inequality yields

    z_e(n) <= [ z_N,e(n)^(1/n)
                  + g t_tail,e(n)^(1/n) ]^n.          (C.5)

Use the minimum of (C.4) and (C.5). The two bounds pay different costs;
neither uniformly dominates the other. Positive rational root enclosures
can evaluate (C.5) without trusting floating fractional powers.

## 4. Magnetic core error, including omitted return paths

Suppose an actual positive finite matrix C_e approximates (C.3), and its
magnetic construction has proved

    ||P_N Q_e (G-G_hat) Q_e P_N|| <= eta_e,
    C_e=P_N Q_e K^(1/2) G_hat K^(1/2) Q_e P_N >=0.

Then

    -eta_e P_N K Q_e <= B_e-C_e <= eta_e P_N K Q_e,
    ||B_e-C_e|| <= d_e := eta_e k_e,
    ||B_e-C_e||_1 <= h_e := eta_e s_e.                 (C.6)

For the last inequality write the difference as D^(1/2) Y D^(1/2),
||Y||<=1 and D=eta_e P_N K Q_e, and apply Schatten Holder. This bound
does not require G_hat to commute with K.

Assume certified arithmetic supplies

    a_e >= ||C_e||,
    c_e^-(n) <= Tr(C_e^n) <= c_e^+(n).

A uniformly bounded fallback is a_e=(g+eta_e)k_e; a sharper certified
finite spectral bound may replace it. Thus growth of a crude matrix
row-sum bound need not obstruct the fixed-box convergence argument.

The magnetic-only comparison gives

    L_e(n)=max(0, c_e^-(n)-n(a_e+d_e)^(n-1) h_e)
       <= z_e(n).                                    (C.7)

A known positive Rayleigh lower bound ell_e for B_e may improve this to
max(L_e(n),ell_e^n). Such ell_e can come from a retained trial v:

    ell_e := max(0, <v,C_e v>-eta_e <v,Kv>),    ||v||=1,

where the right-hand side must actually be positive. It is a bound on the
TRUE sector's spectral radius by min--max, not a separately normalized
shadow vacuum.

For the upper bound combine the positive electric tail and the magnetic
trace-norm error:

    U_lin,e(n)=c_e^+(n)
       +n(a_e+d_e+delta_e)^(n-1)(h_e+tau_e).           (C.8)

For a sometimes smaller upper bound first put

    U_core,e(n)=c_e^+(n)+n(a_e+d_e)^(n-1)h_e,
    U_sch,e(n)=[U_core,e(n)^(1/n)
                     +g t_tail,e(n)^(1/n)]^n.         (C.9)

Then L_e(n)<=z_e(n)<=U_e(n):=min(U_lin,e,U_sch,e).
All symbols on the right are finite certified quantities or explicit
electric tails. No physical mass-gap premise has entered this statement.

The derivatives used here run along the convex segment from B_e to C_e;
both matrices are positive, so the segment is positive. Its derivative is
bounded in absolute value by n max(||B_e||,||C_e||)^(n-1)||B_e-C_e||_1.
This proves (C.7)--(C.9) without a false operator-monotonicity claim for x^n.

## 5. Direct acceptance gates for the H3 weights

For one temporal center involution, use the actual plus/minus sectors.
If L_+(n)>0, then

    R_odd(n)=z_-(n)/z_+(n) <= U_-(n)/L_+(n).           (C.10)

For all eight electric sectors use e=0 for the neutral sector; n remains
the heat circumference and N remains the representation cutoff:

    R_rest(n)=sum_(e!=0) z_e(n)/z_0(n)
        <= R_cert(n):=sum_(e!=0)U_e(n)/L_0(n),
    p_0(n) >= 1/(1+R_cert(n)).                         (C.11)

In a neutral projected H3 bridge this pays the full-trace restoration term:

    -2 log p_0(n) <= 2 log(1+R_cert(n)).                (C.12)

It also gives a projected purity enclosure directly:

    u_e(n)=z_e(2n)/z_e(n)^2
             >= L_e(2n)/U_e(n)^2.                    (C.13)

Any ratio between distinct magnetic backgrounds must use the same action
normalization. Subject to that, for instance,

    F_(S,m)(n)<=log[U_(S,0)(n)/L_(S,m)(n)].            (C.14)

The coordinate-even comparison already proved in the preceding packet can
be used for its nonnegative sign; the upper bound here is a separate
numerically verifiable estimate. The functions U,L are certificates of
the actual Wilson trace, not substitutes defining a new model.

## 6. A completely finite positive magnetic construction

For the scaled Wilson G above put H=W+N_p I>=0 and x=2 beta N_p. Let
S_m(x)=sum_(r=0)^m x^r/r!, and obtain a rigorous E_plus>=exp(x), for example
from the positive exponential series and a geometric tail. Define

    G_m = E_plus^(-1) sum_(r=0)^m beta^r H^r/r!.

Functional calculus gives

    0<=G_m<=G,
    ||G-G_m||<=eta_m:=1-S_m(x)/E_plus.                 (C.15)

Proof: each coefficient of G-G_m in powers of H is nonnegative because
1/E_plus<=exp(-x). The scalar error is increasing on [0,2N_p] and at the
right endpoint equals 1-S_m(x)/E_plus. For rational beta, E_plus and the
coefficient bounds can be rational. Spin-network matrix entries may still
be algebraic; their finite sums need exact or interval arithmetic.

There is a finite return-path halo. Write doubled edge spins as n_e=2j_e,
retain all n_e<=J, and note that a fundamental plaquette multiplication
changes each n_e by at most one. A matrix element of P_J H^r P_J can only
visit labels n_e<=J+floor(r/2): it has to return to a retained label at the
other endpoint. Thus every power r<=m in (C.15) is exactly computable in
the finite halo J+floor(m/2), retaining every admissible intertwiner.
This is not exp(P_J W P_J). More efficient collar/Chebyshev constructions
may replace (C.15) whenever they provide the eta_e required by (C.6).

The step-one halo statement assumes that each fundamental plaquette uses
distinct edge variables, as on the present 2^3 graph and K4. For a word
with repeated edges, use its maximum doubled-spin step r and the halo
J+r floor(m/2). In particular the three-loop commutator model has r=2;
COLLAR-LEMMA.md states the corresponding general return-path estimate.

## 7. What convergence does and does not establish

Fix a finite spatial lattice, finite beta>0 and a positive integer heat
circumference. The SU(2) electric eigenvalues

    r_j=I_(2j+1)(beta)/I_1(beta)

have the factorial bound r_(n/2)<=(beta/2)^n/(n+1)!, already proved from
the positive Bessel series in the earlier repository packet. Hence the
complete electric trace tail tends to zero on a fixed finite graph,
including all polynomial representation multiplicities. The operator tail
does too. Choose magnetic eta_e->0 and tighter finite arithmetic enclosures.
Then U_e(n)-L_e(n)->0 and both converge to the actual finite-box trace.

Consequently a STRICT finite-box sector-weight inequality is eventually
certifiable by this procedure, assuming unlimited finite computation and
arbitrarily accurate core arithmetic. If the actual ratio is below a target
with positive margin, (C.10) or (C.11) will eventually prove it. Equality at
the threshold is not promised to terminate.

This is a completeness statement for fixed finite boxes, not a feasible
complexity guarantee or a continuum theorem. As lattice spacing vanishes,
the number of links, beta, heat-step count, inverse vacuum lower bound and
required cutoffs can all grow. A physical-volume or RG-uniform estimate
remains the substantive Yang--Mills input. The certificate also applies to
Abelian models; it cannot by itself supply a non-Abelian physical gap.

## 8. Independent exact infinite-dimensional control

`sector_trace_certificate_checks.py` constructs an infinite-rank positive
operator on l2(N_0) in each of two center sectors:

    K_q=q diag(s^j),    G_a=I+a |v><v|,    v_j=r^j,
    s=1/4, r=1/2, a_+=1, a_-=1/2, q_+=1, q_-=1/4.

Its equivalent B is q[D+a|w><w|], w_j=(sqrt(s)r)^j. Every integer moment
has a closed exact rational formula. In the word expansion, a cyclic word
with k rank-one factors and D-run lengths l_i contributes

    q^N a^k product_i [1-r^2 s^(l_i+1)]^(-1),

and the all-D word contributes q^N/(1-s^N). Thus the true infinite heat
traces are known independently of any cutoff. Finite core traces, electric
tails, linear bounds, rational-root Schatten bounds, ratio and purity
certificates are all checked with Fraction arithmetic. This is an exact
infinite-dimensional control of the certificate, not a Wilson numerical
result. A separate two-step path check records the first return contribution
lost by naive magnetic compression.

At heat circumference 6 the independently known odd/even trace ratio is
approximately 4.0888272980e-5. The complete-tail upper bound is about
1.89131e-4 with a one-state core, so that cutoff honestly FAILS a 1e-4
target. A two-state core certifies an upper bound about 6.11909e-5. With
nine retained states per sector the certificate also proves the FULL
two-sector purity target psi<=1/4097, including the omitted-sector weight;
the acceptance is an exact rational comparison, using
u_full>=4097/4098>exp(-1/4097). These are abstract operator controls only.
