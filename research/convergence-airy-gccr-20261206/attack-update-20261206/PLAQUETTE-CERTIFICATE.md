# Exact finite magnetic certificates and their boundary-law consequence

2026-12-06. Input: convergence commit `4b24ff1b1b0a60cd77f7351bb813c4e09370d898`.
This is a finite-graph result with an infinite-dimensional gauge-invariant Hilbert
space. The parameter set below is discrete. No assertion of four-dimensional,
spatial-volume, or continuum uniformity is made.

## 1. Exact operator, exact sector

The spatial graph consists of one square and four oriented SU(2) links. Its
gauge-invariant Hilbert space is the space of class functions of the square
holonomy, with orthonormal characters `chi_n`, spin `n/2`, `n=0,1,...`.
Let the temporal coupling be `beta>0`, and the one spatial plaquette coupling
be `lambda>=0`. The isotropic choice for this graph is `lambda=beta`.

Use the harmless scalar normalization

    M(theta)=exp(lambda (cos(theta)-1)/2),
    D chi_n = r_n(beta)^4 chi_n,
    r_n(beta)=I_(n+1)(beta)/I_1(beta),
    T=M D M.

Thus `0<M<=1`. The exponent four counts the spatial links. The gauge projection
and magnetic factors are included. See [the transfer derivation](MAGNETIC-TRANSFER-AND-CLOCK.md).
The top eigenfunction `psi_0>0` determines the stationary probability
`pi=psi_0^2 dHaar` and the physical Markov transfer

    P f = T(psi_0 f)/(ell_0 psi_0).

Multiplication by `psi_0` unitarily identifies P with `T/ell_0`.
The norm of P on its entire centered class-function sector is therefore
`rho=ell_1/ell_0`. No finite list of tested sources is substituted for this norm.

## 2. Truncate the electric diagonal, retain the magnetic multiplication

Write `D_N=sum_(n=0)^N r_n^4 |chi_n><chi_n|` and `T_N=M D_N M`.
The nonzero eigenvalues of `T_N` equal those of

    B_N[m,n]=r_m^2 r_n^2 e^(-lambda)
              [I_|m-n|(lambda)-I_(m+n+2)(lambda)],  0<=m,n<=N.

This follows from the nonzero-spectrum equality of `A A*` and `A* A` for
`A=M D_N^(1/2)`. In particular, it is not a hard truncation of both magnetic
matrices. Positivity gives `0<=T_N<=T`. The discarded operator obeys

    ||T-T_N|| <= r_(N+1)^4.

For the certificate it is useful to multiply by `e^lambda`, so write
`T_tilde=e^lambda T`, `B_tilde=e^lambda B`. The scalar cancels from rho.

## 3. Exact rational computation, without trusting an eigensolver

Choose a nonzero vector v with nonnegative rational entries and finite support
in `0,...,N`. If `L` is a certified lower bound for

    v^T B_tilde_N v/(v^T v),

then `L<=ell_tilde_0` by Rayleigh's principle and the operator comparison above.
If `S` is an upper bound for `Tr T_tilde`, positivity yields

    ell_tilde_1 <= Tr T_tilde-ell_tilde_0,
    rho <= (S-L)/L.                                    (PC)

The trial vectors were selected with exploratory floating-point calculations.
After selection, their verification uses only integer/rational arithmetic.
They need not be exact eigenvectors, or have certified residuals.

### 3.1 Enclose every required Bessel value

For integer nu>=0 and rational x>=0,

    I_nu(x)=sum_(k>=0) (x/2)^(2k+nu)/(k!(k+nu)!).

All terms are nonnegative. Sum the first K terms exactly. If a_K is the first
omitted term and `q_K=x^2/[4(K+1)(K+nu+1)]<1`, the omitted sum lies between
zero and `a_K/(1-q_K)`, because the subsequent term ratios decrease.
The analogous positive Taylor-series bound encloses `e^lambda`.

Positive interval arithmetic then encloses the r_n. For the magnetic matrix
entry use the lower difference `I_|m-n|^lower-I_(m+n+2)^upper`, or zero if that
is negative. The exact difference is nonnegative: the SU(2) character product
decomposes into characters with nonnegative multiplicities, and all their
exponential-weight integrals are positive. Since v has nonnegative entries,
entrywise lower bounds give a valid Rayleigh lower bound.

### 3.2 Pay the full infinite-rank trace tail

Termwise comparison of the positive Bessel series gives

    I_(k+1)(beta)/I_k(beta) <= beta/[2(k+1)].

Set `q=beta/[2(N+3)]<1`. Starting with `r_(N+1)=I_(N+2)/I_1`,

    sum_(n>N) r_n^4 <= r_(N+1)^4/(1-q^4).

Since `||M chi_n||^2<=1`, an explicit trace upper bound is

    S = sum_(n=0)^N [r_n^4 (I_0(lambda)-I_(2n+2)(lambda))]^upper
        + [e^lambda]^upper [r_(N+1)]_upper^4/(1-q^4).

Every operation in this expression and (PC) is rational at the chosen integer
couplings. Thus the acceptance comparison `(S-L)/L < 1/16` is exact.

## 4. Certified result at five isotropic couplings

The [standard-library checker](../../../scalar/one_plaquette_certificate.py)
and [recorded exact output](PLAQUETTE-CERTIFICATES.json) give:

| beta=lambda | N | Outward-rounded upper bound on rho |
|---:|---:|---:|
| 1 | 16 | 0.002950158981 |
| 2 | 16 | 0.022107477417 |
| 4 | 16 | 0.041083810048 |
| 8 | 20 | 0.034849319380 |
| 16 | 24 | 0.032291477048 |

All five certify

    rho < 1/16,           gamma=-log(rho)>log(16).

The displayed decimals are rounded upward using integer arithmetic; the gate
is the rational inequality, not those decimals. `gamma` is dimensionless
energy per temporal step on this fixed graph. The listed cases do not prove
an interval of beta values.

Negative controls also behave correctly: at beta=16, removing the magnetic
term does not pass this gate; at beta=lambda=16 the poor trial vector `v=(1)`
does not pass it either. The latter failure reflects an insufficient Rayleigh
lower bound, not a false claim that the magnetic model is gapless.

## 5. All-source finite-model boundary stability

Let the stationary path of P run on `[-m,m]`, and let `f>=0`, `||f||_pi=1`.
For `c=<f,P^(2m)f>>=1/2`, tilt by

    dnu_bd=f(X_-m)f(X_m)dmu/c.

For an internal window with buffers bL,bR>=b, its exact density relative to
the stationary window is

    (P^bL f)(X_t1)(P^bR f)(X_t2)/c.

Put `a=pi f`, `g=f-a`, `sigma=||g||`, and let u,v be the two centered
propagated endpoint sources. Then `||u||,||v||<=rho^b sigma`, and

    2c TV <= a(E|u|+E|v|)+E|uv-Euv|
           <= 2a sigma rho^b+2sigma^2 rho^(2b).

Use `a sigma<=1/2`, `sigma<=1`, `2c>=1` to get

    TV <= rho^b+2rho^(2b).

At the five certified couplings, one temporal step on each side suffices:

    TV < 1/16+2/256 = 9/128 < 1/8.

Any observation of the internal window obeys the same bound by data
processing. This covers every qualifying source in the exact infinite
class-function Hilbert space, including arbitrarily rare sources when they
satisfy the stated normalization c>=1/2. It does not just test a plaquette
mean or a handful of low characters. The mean restriction `pi f<=1/sqrt(2)`
in the main COL97 target can be imposed, but is not needed for this upper bound.

## 6. What the finite certificate does and does not pay

This is a positive control for the magnetic/Perron interface and the all-source
boundary-law criterion. It pays the infinite character tail and preserves
the actual finite-graph physical transfer. It gives no comparison to an embedded
block with arbitrary exterior fields, no interaction control between shared
plaquettes, and no fixed physical buffer as a->0 or spatial volume grows.

In particular, the trace-minus-vacuum argument is an efficient one-square
tool, not an immediate volume-uniform strategy: even an independent product
of many gapped systems accumulates excited trace weight with volume. A
multiblock extension must control a retained-space complement/Schur margin
or source-weighted boundary influence, rather than simply demand a uniformly
small global thermal trace.

The companion [numerical table](PLAQUETTE-NUMERICS.json) explores further
couplings with a floating eigensolver and compares the magnetic model with
the exactly diagonal no-magnetic circle. Those extra rows are diagnostics;
the five rationally certified cases above have a different proof status.
