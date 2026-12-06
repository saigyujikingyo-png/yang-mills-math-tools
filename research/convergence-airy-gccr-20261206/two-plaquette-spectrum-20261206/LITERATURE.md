# Two-square implementation sources and independent certificate audit

Date: 2026-12-06. Repository baseline supplied by root: `a50bf5fb4fc5092e1db46f5b4a0db68f5d34d63e`.

This note contains literature verification and independent derivations. It does not claim a four-dimensional mass gap, a boundary-uniform estimate, or an executed spectral certificate. This is the independent literature reviewer's record; the root subsequently integrated and executed the separate certificate and basis-check scripts.

## 1. Directly applicable primary sources

### 1.1 Complete invariant basis and multiplication

P. D. Jarvis and G. Rudolph, *Spin chain techniques for angular momentum quasicharacters*, arXiv:2407.01066 (2024).

- Primary full text: https://arxiv.org/html/2407.01066v1
- Proposition 2.2: orthonormal basis of `L2(G^N)^G`.
- Equation (2.16): normalization of the invariant trace functions.
- Proposition 2.4 and Lemma 2.5: normalized multiplication and recoupling coefficients.
- Lemma 4.4 and Appendix A.3: the `N=2` product rule, involving squared Wigner `9j` symbols.
- Section 4 uses unnormalized projector traces and switches to Dynkin labels. Do not copy its coefficients into the orthonormal basis without converting both normalization and spin labels.
- SciSpace ID: `spin-chain-techniques-for-angular-momentum-quasicharacters-4f0o39i981`.
- SciSpace record: https://scispace.com/papers/spin-chain-techniques-for-angular-momentum-quasicharacters-4f0o39i981

P. D. Jarvis, G. Rudolph and M. Schmidt, *Quasicharacters, recoupling calculus, and Hamiltonian lattice quantum gauge theory*, J. Math. Phys. 62, 033514 (2021); preprint title includes “costratifications”.

- Primary full text: https://arxiv.org/pdf/2007.04855
- Proposition 2.2 and equations (2.6)-(2.7): complete normalized invariant basis.
- Corollary 3.10: multiplication law through recoupling.
- Section 4: matrix elements of invariant multiplication operators; Appendix A gives a direct Clebsch-Gordan proof.
- This covers the full invariant Hilbert space, not just products of individual-loop class functions.
- SciSpace ID: `quasicharacters-recoupling-calculus-and-hamiltonian-lattice-pn4zz8jcki`.
- SciSpace record: https://scispace.com/papers/quasicharacters-recoupling-calculus-and-hamiltonian-lattice-pn4zz8jcki

G. Burgio, R. De Pietri, H. A. Morales-Tecotl, L. F. Urrutia and J. D. Vergara, *The basis of the physical Hilbert space of lattice gauge theories*, Nucl. Phys. B 566 (2000), 547-561; arXiv:hep-lat/9906036.

- Primary full text: https://arxiv.org/pdf/hep-lat/9906036
- Section 3, especially equation (19): complete gauge-invariant spin-network expansion from Peter-Weyl and vertex intertwiners.
- Section 4: explicit plaquette matrix elements and recoupling reductions for SU(2).
- Useful as the general lattice basis reference; the `N=2` quasicharacter papers give a more direct implementation for this graph.
- SciSpace ID: `the-basis-of-the-physical-hilbert-space-of-lattice-gauge-4yj5ymcupa`.
- SciSpace record: https://scispace.com/papers/the-basis-of-the-physical-hilbert-space-of-lattice-gauge-4yj5ymcupa

### 1.2 Gegenbauer separation and exact angular-momentum arithmetic

A. V. Meremianin, *Hyperspherical harmonics with arbitrary arguments*, J. Math. Phys. 50, 013526 (2009), DOI 10.1063/1.3054274.

- Primary full text: https://arxiv.org/pdf/0807.2128
- Section III.B.1, equations (44)-(45): explicitly normalized four-dimensional harmonics, with radial factor `(sin omega)^ell C_(n-ell)^(ell+1)(cos omega)` and ordinary spherical harmonics.
- Section III.B.2 connects the same harmonic spaces with Wigner matrix functions.
- Use the explicit four-dimensional formula (44), rather than relying on dimension conventions in the general formulas.
- SciSpace ID: `hyperspherical-harmonics-with-arbitrary-arguments-1qgoyrur13`.
- SciSpace record: https://scispace.com/papers/hyperspherical-harmonics-with-arbitrary-arguments-1qgoyrur13

NIST DLMF supplies exact formula references:

- https://dlmf.nist.gov/34.7.E1 — a `9j` symbol with a zero entry reduces to a `6j` symbol, with its dimension factors.
- https://dlmf.nist.gov/34.4.E2 — finite factorial Racah sum for `6j` symbols. Its squared value is rational for admissible half-integer labels.
- https://dlmf.nist.gov/18.3 — Table 18.3.1 gives the Gegenbauer weight and squared norm used below.

SciSpace located the papers, but its custom formula extraction returned only abstract-level information. The equations and hypotheses above were checked against primary full texts. Matrix-valued spherical-function papers for `(SU(2) x SU(2), diag)` are not a substitute for checking the diagonal-conjugation Hilbert space used here.

## 2. Complete theta basis with fixed orientation

Let `A,B` be the two length-three outer paths and `C` the shared edge, all oriented between the same two vertices. Put

    H1=A C^-1, H2=C B^-1, Hout=A B^-1=H1 H2.

After tree gauge fixing use `u=H1`, `v=H2^-1`. Haar measure becomes product Haar on `u,v`, with simultaneous conjugation as the residual gauge action. In this section `a,b,c` are half-integer spins and `d_a=2a+1`.

Let `P_c` be the orthogonal projection of `V_a tensor V_b` onto total spin `c`. For every admissible triple define

    tau_abc(u,v)=Tr[P_c (D_a(u) tensor D_b(v))],
    Phi_abc=sqrt(d_a d_b/d_c) tau_abc.

Schur orthogonality gives `||tau_abc||_2^2=d_c/(d_a d_b)`. SU(2) tensor products are multiplicity-free, so admissible triples give a complete orthonormal basis. The special vectors are exactly

    Phi_(1/2,1/2,0)=2 hout=e0,
    Phi_(1/2,1/2,1)=(8/sqrt(3))(h1 h2-hout/4)=e1.

This fixes the phases needed for the low-block regression formulas.

For triples `i=(a,b,c)`, `j=(a',b',c')`, `k=(A,B,C)`, the orthonormal product coefficient is

    <Phi_k, Phi_i Phi_j>
      =sqrt(d_a d_b d_c d_a' d_b' d_c' d_A d_B d_C)
        * {a b c; a' b' c'; A B C}_9j^2.

Consequently this particular two-loop basis has nonnegative multiplication structure constants. This is a consequence of the multiplicity-free `N=2` reduction, not a general no-sign theorem for interacting spin foams.

Since `h1=Phi_(1/2,0,1/2)/2`, the exact sparse rule is

    <Phi_(A,b,C), h1 Phi_(a,b,c)>
      =(1/2) sqrt(d_a d_c d_A d_C)
        * {a c b; C A 1/2}_6j^2,

where `A=a+-1/2`, `C=c+-1/2` and all triangles must be admissible. The `h2` rule exchanges `a,b`. There are at most four transitions for each multiplier. Put `H=h1+h2` as a multiplication operator. Then `M^2=exp(lambda H)` and `||H||=2`.

The attached `scalar/two_plaquette_multiplication_checks.py` checks the squared `9j` to `6j` reduction in 165 admissible low-spin cases using exact arithmetic. It independently reproduces

    <e0,H^2 e0>=1/2,
    <e1,H^2 e1>=5/6,
    <e0,H^2 e1>=1/(2 sqrt(3)),

including the previously derived coefficient `<e0,M^2 e1>=lambda^2/(4 sqrt(3))+O(lambda^4)`.

Entrywise nonnegative matrix coefficients must not be confused with positive semidefinite operators: `H` itself has negative spectrum. A finite Taylor truncation of `exp(lambda H)` therefore needs an operator-norm remainder; an entrywise remainder is not automatically a Loewner remainder.

## 3. Separated invariant harmonics

Write `H_i=x_i+i v_i.sigma`, set `x=x_1`, `y=x_2`, and let `z` be the scalar product of the two unit axes. Away from a Haar-null set, these three coordinates describe the simultaneous-conjugation orbit. The invariant integration measure is

    w0(x) dx w0(y) dy dz/2,
    w0(x)=(2/pi)sqrt(1-x^2),

and `hout=xy-sqrt(1-x^2)sqrt(1-y^2) z`.

Define, for integers `n>=ell>=0`,

    R_nell(x)=N_nell (1-x^2)^(ell/2) C_(n-ell)^(ell+1)(x),
    N_nell=2^ell ell! sqrt[(n-ell)!(n+1)/(n+ell+1)!].

The radial norm is one with respect to `w0`. A complete orthonormal invariant basis is

    Psi_nmell=R_nell(x) R_mell(y) sqrt(2ell+1) P_ell(z),
    n,m>=0, 0<=ell<=min(n,m).

Using `v=H2^-1` instead of `H2` changes the phase by `(-1)^ell`; the squared change-of-basis entries below are unaffected. For fixed `n,m`, the `Phi` and `Psi` bases span the same block. If `k=2c` is the integer shared-edge label,

    U_(k,ell)^2=(k+1)(2ell+1)
       * {n/2 m/2 k/2; m/2 n/2 ell}_6j^2.

All admissible `k=|n-m|,|n-m|+2,...,n+m` are present. The number of `k` values and `ell` values is `min(n,m)+1`.

## 4. Independent audit of the full-space trace / Rayleigh certificate

Use integer representation labels throughout this section:

    d_n=n+1, r_n(beta)=I_(n+1)(beta)/I_1(beta),
    kappa_nmk=r_n(beta)^3 r_m(beta)^3 r_k(beta).

The electric operator is diagonal in the complete theta basis. It is positive and trace class for every finite `beta>0`.

### 4.1 Uniform pointwise bound and crude trace certificate

Because `P_c` has rank `d_c` and the representation matrices are unitary,

    |Phi_nmk|^2 <= d_n d_m d_k.

Equality holds at the identity. For bounded positive `M`, set `T=MKM` and

    D_beta=sum_admissible d_n d_m d_k kappa_nmk.

Then

    Tr(T)<=E[M^2] D_beta.

The constant basis function has electric eigenvalue one, and all other electric eigenvalues are nonnegative. Hence `K>=|1><1|` and

    T>=|M><M|, lambda0(T)>=E[M^2].

It follows that `rho=lambda1/lambda0 <= D_beta-1` whenever this is useful. This bound is valid, but discards the detailed magnetic coupling.

### 4.2 Exact Rayleigh expression for the trial vector M

For `M^2=exp[lambda(x+y)]`, write `Z=Z_4(lambda)=2 I_1(lambda)/lambda`, with its continuous value at zero. Central integration gives

    <Phi_nmk,M^2>
      =Z^2 sqrt(d_n d_m d_k) r_n(lambda) r_m(lambda).

Therefore

    <M,T M>/||M||^2 = Z^2 D_mix,
    D_mix=sum_admissible d_n d_m d_k kappa_nmk
                        r_n(lambda)^2 r_m(lambda)^2.

There is no missing shared-edge magnetic multiplier. Its label enters through `d_k` and `kappa`, whereas the magnetic field depends only on the two holonomies. Every summand in `D_mix` is nonnegative, so a finite sum is a rigorous lower bound once its scalar factors are enclosed.

### 4.3 Exact magnetic trace

Define

    A_nell(lambda)=integral exp(lambda x) R_nell(x)^2 w0(x) dx.

The exact trace is

    Tr(T)=sum_(n,m>=0) r_n(beta)^3 r_m(beta)^3
            sum_(ell=0)^min(n,m)
              [sum_(k admissible) U_(k,ell)^2 r_k(beta)]
              A_nell(lambda) A_mell(lambda).

Reason: `K` preserves `(n,m)`, while multiplication by `M^2` preserves `ell`. In `Tr(KM^2)` these two restrictions leave precisely the displayed diagonal terms. This is the full trace, not a trace of the first shared-edge block. The normalized body `Tr(T)/Z^2` depends on `lambda` and carries the magnetic information omitted by `D_beta`.

### 4.4 Entire outer-spin tail

Let

    B_N=sum_(n<=N) (n+1)^2 r_n(beta)^3,
    B_tail=sum_(n>N) (n+1)^2 r_n(beta)^3.

Retain every `n,m<=N` and **all** admissible `k` up to `n+m`. The omitted trace is bounded by

    Z^2 [2 B_N B_tail+B_tail^2].

This follows from the pointwise bound, `r_k<=1`, and

    sum_(k admissible) (k+1)=(n+1)(m+1).

If one additionally imposes `k<=N`, this expression does not cover the extra omitted shared-edge states. That requires an additional tail payment.

For `t_n=(n+1)^2 r_n(beta)^3`, the positive Bessel series yields

    t_(n+1)/t_n <= beta^3/[8(n+1)^2(n+2)].

Thus, if `q=beta^3/[8(N+2)^2(N+3)]<1`, a convenient rigorous bound is

    B_tail <= (N+2)^2 r_(N+1)(beta)^3/(1-q).

The first omitted index is `N+1`. An upper interval endpoint for `r_(N+1)` can be used directly.

Given `S_upper>=Tr(T)` and `0<L_lower<=<M,TM>/||M||^2`, positivity gives

    rho <= S_upper/L_lower-1.

The common factor `Z^2` may be canceled before interval evaluation to avoid exponential scales. A certified `rho<=1/4` implies, for the previously proved admissible endpoint-source class with normalization denominator at least `1/2`, and both temporal buffers at least two steps,

    TV <= rho^2+2 rho^4 <=9/128<1/8.

This note audits the formulas and normalization only; the rational enclosure code and its final parameter certificates remain separate deliverables.

## 5. What finite-graph positivity already gives

Let `M=exp[lambda(h1+h2)/2]`. Its minimum and maximum are `exp(-lambda)` and `exp(lambda)`. Because `M` and `K` need not commute, do not assert the Loewner comparison `exp(-2lambda)K<=MKM<=exp(2lambda)K` directly.

Instead use the positive operator `A=K^(1/2) M^2 K^(1/2)`, which has the same nonzero spectrum. Then

    exp(-2lambda)K <= A <= exp(2lambda)K.

The largest nonconstant electric eigenvalue of the theta graph is `p^4`, where `p=I_2(beta)/I_1(beta)`: one outer path can be trivial, giving a single square; if both outer labels are nontrivial their contribution is at most `p^6`. Thus

    rho <= min(1,exp(4lambda)p^4).

This typically gives no positive bound on the isotropic large-coupling line `lambda=beta`.

There is an even simpler, always-positive finite-graph bound, independently derived here. The seven-link normalized Wilson kernel obeys

    k_- <= K_raw(X,Y) <= k_+,
    k_-/k_+=exp(-14beta).

Let `psi` be the positive Perron vector, and define the probability measure `eta(dY)` proportional to `M(Y)psi(Y)dmu(Y)`. In the Perron-normalized kernel the left multiplier cancels, so

    P(X,dY)=K_raw(X,Y)M(Y)psi(Y)dmu(Y)
              /integral K_raw(X,Z)M(Z)psi(Z)dmu(Z)
            >= exp(-14beta) eta(dY).

Oscillation contraction gives every nonconstant eigenvalue modulus at most `1-exp(-14beta)`. The nonzero eigenfunctions are continuous on the compact configuration space, so this applies to the compact self-adjoint spectral problem and hence its physical invariant subspace. The dimensionless energy gap is therefore at least `-log(1-exp(-14beta))` for every finite positive beta, independent of lambda.

This bound deteriorates exponentially as beta grows. It demonstrates why the new result should be described as a quantitative, reproducible certification of the non-Abelian shared-edge model, rather than the first proof that a fixed finite graph has a gap.

## 6. Precise scope of “all sources” and unpaid external boundary

The complete source space in this computation is

    H_theta=L2(SU(2)^7,Haar)^(SU(2)^6)
           ~=L2(SU(2)^2,Haar)^Ad SU(2).

After normalizing `||psi||_2=1`, `pi=psi^2 dmu`, multiplication by `psi` is a unitary map from `L2(pi)` to `H_theta`. A proved full spectral ratio bound therefore gives

    ||P^b f||_(L2(pi))<=rho^b ||f||_(L2(pi)),  pi(f)=0,

for every invariant `L2` source in the isolated graph. The source statement includes relative holonomy, arbitrary high-spin combinations, and rare-event functions after completion; it is not limited to the three displayed traces or a finite retained span.

The graph has no external representation legs. Upon gluing it into a larger lattice, globally invariant states can carry nonzero representation charge through a local boundary, canceled by the exterior. These sectors are not identical to functions invariant independently at all six isolated vertices. Exterior plaquettes also change the local magnetic weight, and the global Perron vector changes the stationary measure.

Consequently the certificate does not yet establish uniform control over external boundary representations, exterior configurations, or exterior-induced Perron weights. It also does not control growing spatial volume, lattice refinement, a fixed physical coarse time, or the continuum spectral measure. A correct claim is: **the entire gauge-invariant Hilbert space of this isolated seven-link graph is certified at the stated finite parameters, with its shared-edge non-Abelian coupling and representation tail retained.**


Integration note: the main standard-library certificate is now
`scalar/two_plaquette_certificate.py`; its root-executed results are in
`CERTIFICATES.json`. The source audits in this note remain distinct from
that executable acceptance. The root also opened Jarvis--Rudolph 2024,
Proposition 2.2/Eq. 2.16/Lemma 4.4, and DLMF 34.4.2 directly.
