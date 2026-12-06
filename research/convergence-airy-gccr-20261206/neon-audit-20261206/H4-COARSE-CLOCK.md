# H4: a corrected coarse-clock theorem and an all-source endpoint operator

2026-12-06. This is a conditional theorem and exact countermodel audit, not a
proof of the four-dimensional Wilson mass gap. The supplied Neon text loses
several formulas; all conventions used here are specified explicitly.

## 1. The actual stationary physical pair

Let P be the reversible Perron-normalized physical transfer on L2(pi), with
0 <= P <= I, and use its actual joint law

    (X,Y) ~ pi(dx) P^b(x,dy).

Here b is chosen so that b a approaches a fixed physical thickness. An
auxiliary Langevin transition with the same invariant measure cannot replace
P^b in this definition. Work on the real centered space H0=L2_0(pi).
For w in H0 with norm one, set

    r_w=<w,P^b w>,  d_w=1-r_w,
    U=(w(X)+w(Y))/2,  D=(w(X)-w(Y))/2.

Let S(X,Y) be a finite-dimensional observable satisfying S(X,Y)=S(Y,X),
independent of w. Observe it through the Gaussian channel

    Z_t=t S+B_t,

where B is standard Brownian motion independent of the pair. One may
equivalently use the sufficient statistic t S+sqrt(t)G at each fixed t.
Assume the ordinary Gaussian-channel differentiation identities are valid
and the stated covariance budgets are finite. Bounded S at a fixed finite
lattice, with w in L2, is a useful sufficient finite-dimensional setting;
passages to unbounded or limiting observables require their own integrability.

Swap invariance gives E[D|Z_t]=0. Consequently, exactly,

    E Var(D|Z_t)=d_w/2,
    V_w(t):=E Var(U|Z_t)=d_w/2+C_w(t),
    C_w(t):=E Cov(w(X),w(Y)|Z_t),
    V_w(0)=1-d_w/2.                                      (H4.1)

No conditional-independence hypothesis has been used here.

## 2. Conditional coarse-clock theorem

The Gaussian observation identity is

    -V_w'(t)=E ||Cov(U,S|Z_t)||^2.                        (H4.2)

For any conditional law and vector S, conditional Cauchy--Schwarz gives

    ||Cov(U,S|z)||^2
       <= Var(U|z) lambda_max(Cov(S|z)).                  (H4.3)

Indeed take the unit vector in the direction of Cov(U,S|z) and apply scalar
Cauchy--Schwarz to its projection of S. If

    lambda_max(Cov(S|Z_t=z)) <= alpha(t)  for almost every z,
    I=integral_0^tau alpha(t) dt < infinity,

then integration of (H4.2)-(H4.3) yields

    V_w(tau) >= exp(-I)(1-d_w/2).                         (H4.4)

Suppose, in addition, that the SAME observation satisfies, for every unit w
in the whole target physical H0,

    C_w(tau) <= eta < exp(-I).

Writing q=exp(-I), (H4.1) and (H4.4) imply

    d_w >= 2(q-eta)/(1+q).                               (H4.5)

Thus the centered physical operator norm obeys

    ||P^b||_(H0) <= 1-2(q-eta)/(1+q).

If the two endpoints are conditionally independent given the observation,
eta=0 and the bound is 2/(exp(I)+1). The source-uniform endpoint bound is a
separate hypothesis; neither finite observable dimension nor gauge
invariance proves it.

For fixed physical thickness t_phys=b a, a uniform positive right side
delta in (H4.5) would give the physical energy bound

    m >= -log(1-delta)/t_phys.

For a mode whose positive physical mass is already known, d_w can remain of
order one at such a coarse step. That observation cannot be assumed for all
w when the goal is precisely to prove a gap.

### A weaker covariance budget that still respects rare sources

The essential-supremum-in-z estimate can be replaced by

    alpha_w(t)=
      E[Var(U|Z_t) lambda_max(Cov(S|Z_t))]/V_w(t),
    sup_(||w||=1,w centered) integral_0^tau alpha_w(t)dt <= I.

The same proof works. A bad observation set cannot simply be discarded on
the basis of its unweighted probability: the factor Var(U|Z_t) depends on
the source and may concentrate there. This is the source-relative budget
needed by the existing AIRY/GCCR interface.

## 3. The endpoint gap as an operator, with a GCCR bridge

Define the bounded conditional-expectation map

    R_tau:H0 -> L2_0(law(Z_tau)),
    R_tau w=E[w(X)|Z_tau]=E[w(Y)|Z_tau].

Its norm is at most one. The exact endpoint covariance operator is

    C_tau=P^b-R_tau^* R_tau,
    C_w(tau)=<w,C_tau w>.                                (H4.6)

Hence the missing terminal hypothesis is the concrete all-source inequality

    C_tau <= eta I on H0,  eta<exp(-I).                   (H4.7)

This is stronger than checking a list of chosen sources. It is also
testable in a certified retained/omitted decomposition. For an orthogonal
projection Pi on H0, Q=I-Pi, suppose

    Pi C_tau Pi <= a Pi,
    Q C_tau Q <= d Q,
    ||Pi C_tau Q|| <= c.

Then

    C_tau <= eta_block I,
    eta_block=(a+d+sqrt((a-d)^2+4c^2))/2.                  (H4.8)

Proof: bound the quadratic form on f=Pi f+Q f by
`a||Pi f||^2+2c||Pi f||||Q f||+d||Q f||^2` and diagonalize the 2-by-2 real
matrix. If eta>d, the sharper exact Schur criterion is

    eta I_Pi-Pi C_tau Pi
      -Pi C_tau Q (eta I_Q-Q C_tau Q)^(-1) Q C_tau Pi >=0. (H4.9)

This supplies a precise adapter to GCCR. It does not supply a bound for the
omitted sector or for its return coupling. Those must use the original
physical kernel and the actual observation, including all center sectors.

## 4. Exact Gaussian control: bounded susceptibility can coexist with a slow mode

Take a centered jointly Gaussian pair (X,Y) with unit variances and
Cov(X,Y)=r in [0,1), and choose S=X+Y. Set s=2(1+r). Direct conditioning gives

    Cov(S|Z_t)=s/(1+t s),
    V(t)=s/[4(1+t s)],
    I(t)=log(1+t s),  q(t)=1/(1+t s),
    C(t)=(1+r)/[2(1+2t(1+r))]-(1-r)/2.                  (H4.10)

The covariance is independent of z and never exceeds 4. For any fixed finite
t its integral is uniformly bounded even when r approaches one. Nevertheless,

    q(t)-C(t)=(1-r)(1+q(t))/2 ->0 as r->1.

Using the exact terminal value in (H4.5) recovers d=1-r with equality. The
failure occurs in the positive terminal margin, not in covariance boundedness.
This is an exact counterexample to inferring the needed Abelian rejection
from a bounded coarse-observation susceptibility alone.

### Free-photon diagnostic with a specified observable

The phrase "a massless photon makes every local smeared magnetic
susceptibility diverge" is too broad. In the free Maxwell theory, in
orthonormal Fourier normalization and with its harmonic zero modes treated
separately, the transverse vector potential has vacuum covariance
`P_T(k)/(2|k|)`. Taking a curl on each side gives the equal-time covariance
of a smoothly smeared magnetic field,

    C_B,ij(k)=|k| |fhat_ell(k)|^2/2
              * (delta_ij-k_i k_j/|k|^2),  k!=0.         (H4.11)

For fixed smooth Gaussian smearing this multiplier has a finite maximum
independent of the spatial box and tends to zero as k tends to zero.
For a Gaussian law, linear tilts do not change this covariance. Meanwhile
the normalized temporal correlation of the same mode is
`exp(-t_phys |k|)`, which tends to one at small momentum. Formula (H4.11)
follows by Fourier diagonalization of the free quadratic Hamiltonian; it is
not a claim about all nonlinear tilted compact-U(1) measures.

Thus a meaningful U(1) control must specify the observable, normalization,
tilt class, harmonic sectors and endpoint test. A derivative observable can
have bounded covariance while failing to screen the slow normalized mode.
The Gaussian control (H4.10) already makes this point without any field
theory limiting argument.

## 5. Exact hidden-mode control: a local dictionary need not cover H0

Take a four-state product chain with states (v,h) in {-1,1}^2 and uniform
stationary law. Let the visible bit have nonconstant eigenvalue 1/3 and the
hidden bit eigenvalue r in (0,1). Its one-step kernel is

    P((v,h),(v',h'))=(1+v v'/3)(1+r h h')/4.

It is reversible, entrywise strictly positive, and has nonnegative spectrum
1, 1/3, r, r/3. Observe only S=v+v', through any independent Gaussian noise
or even exactly. For the unit centered hidden source w(v,h)=h,

    R_tau w=0,
    C_w(tau)=r.

This remains true at arbitrarily high observation precision. Finite
dimension and bounded visible covariance therefore do not imply an all-source
endpoint bound. The exact script verifies the joint and conditional moments
at r=99/100 using rational arithmetic. The product example is an information
loss control, not a proposed Wilson configuration or a claim that every
finite-dimensional observable necessarily loses information.

## 6. Relation to Polchinski/Riccati results

The relevant primary source is Bauerschmidt--Bodineau--Dagallier,
*Stochastic dynamics and the Polchinski equation*,
https://arxiv.org/pdf/2307.07619 . Theorem 3.20 includes an explicit
continuity requirement (3.99) in the manifold setting and a time-dependent
weighted-curvature hypothesis. The related tilted-covariance criteria are
conditional inputs. They do not construct a Wilson coarse measure satisfying
these hypotheses, identify an auxiliary diffusion time with physical transfer
time, or verify (H4.7) for a finite Wilson observable dictionary.

The cited two-dimensional result, Piazza--Shen,
https://arxiv.org/abs/2610.35286 , concerns 2D SU(N) at fixed coupling, with
constants depending on coupling and N. Its spatial-volume uniformity is not
a four-dimensional continuum-uniform estimate.

## 7. Deliverables and next test

`coarse_clock_controls.py` performs exact rational checks of (H4.10), the
hidden-mode conditional expectations, and a retained/omitted covariance
example. These checks protect against normalization and all-source mistakes;
the general assertions are proved above. No claimed high-beta magnetic
Monte Carlo clock result from Neon has been independently reproduced here.

The productive next task is to choose a real gauge-invariant dictionary S
and calculate or bound C_tau=P^b-R_tau^*R_tau on a complete small-graph basis,
including a certified omitted-space bound. A good covariance budget without
a positive q-eta margin is not an accepted H4 success.

For a true midpoint dictionary the concurrent construction gives the more
structured positive operator `P^m(I-M^*M)P^m`. See
`MIDPOINT-OBSERVATION-LEMMA.md` for a compactness obstruction to recovering
all infinite-dimensional label functions at finite precision, and for the
retained/omitted repair `||C_mid||<=delta^2+theta^2`.
