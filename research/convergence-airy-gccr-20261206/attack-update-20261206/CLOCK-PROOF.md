# Single-link clock: pointwise high-temperature proof and optional static decomposition

2026-12-06. Independent mathematical derivation against input SHA `4b24ff1b1b0a60cd77f7351bb813c4e09370d898` of `saigyujikingyo-png/yang-mills-math-tools`.

This note concerns exactly the no-magnetic pair on S^3, and not a four-dimensional Wilson lattice or the mass gap. No Lean or interval arithmetic proof is claimed.

**Subsequent status update:** the full averaged inequality for every beta>0 and
0<t<=beta is now proved by [E3](../FULL-CLOCK-MAGNETIC.md) and independently
checked in [the detailed review](FULL-CLOCK-INDEPENDENT-REVIEW.md). This earlier
note retains its stronger pointwise bound for beta<=2, its obstruction to a
pointwise extension, and its exact FC decomposition. DIL/INT remain optional
stronger conjectures, not required open inputs to the full no-magnetic clock.

## Definitions

Let X,Y in S^3 have joint probability density proportional to exp(beta X dot Y), beta>0, against two normalized Haar measures. Let S=X+Y, Z_t=t S+sqrt(t)G, G standard Gaussian in R^4, and C_t(z)=Cov(S | Z_t=z). Put M(beta,t)=E tr C_t and N(beta,t)=E tr(C_t^2). The full-clock inequality is t N(beta,t)<=M(beta,t) for 0<t<=beta.

## Result 1: the full clock is proved for 0<beta<=2

For every 0<beta<=2 and 0<t<=beta, the pointwise estimate

    C_t(z) <= I_4/(2-beta+t)

holds for every mark z. Consequently

    t N(beta,t) <= [t/(2-beta+t)] M(beta,t) <= M(beta,t).

For beta<2 this gives the explicit positive margin

    M-tN >= [(2-beta)/(2-beta+t)] M > 0.

This closes an entire parameter regime, rather than only the terminal point. It does not cover beta>2.

### Proof

Write Z_4(h)=integral exp(h dot x) dHaar(x), W=log Z_4, m=grad W, C=Hess W. Rotational symmetry gives, for r=|h|>0, covariance eigenvalues A'(r) and A(r)/r (multiplicity three), where A=I_2/I_1. We first show

    0 <= C(h) <= I_4/4.

Indeed A/r=E_r(1-u^2)/3, where u=x_0. The density of |u| has exponential tilt cosh(r |u|), whose score |u| tanh(r |u|) increases in |u|. Thus E_r u^2 is nondecreasing in r and A/r is nonincreasing from 1/4. Differentiating A/r yields A'<=A/r. Positivity is ordinary covariance positivity. The r=0 statement follows by continuity.

Set alpha=beta-t. The posterior density of (X,Y) at z is proportional to

    exp(z dot (X+Y)+alpha X dot Y).

For alpha>0, Hubbard--Stratonovich gives a latent h with joint density proportional to

    exp(-|h-z|^2/(2alpha)+h dot X+h dot Y).

The omitted factor exp(-alpha) is constant. Integrating X,Y gives latent posterior

    nu_z(dh) proportional to exp(-V_z(h)) dh,
    V_z(h)=|h-z|^2/(2alpha)-2W(h).

Conditional on h, X and Y are independent with means m(h) and covariance C(h). Therefore

    C_t(z)=2 E_nu C(h)+4 Cov_nu(m(h)).

Since alpha<2 when 0<beta<=2 and t>0,

    Hess V_z >= (1/alpha-1/2) I_4 = rho I_4,   rho>0.

The Brascamp--Lieb variance inequality (or the Poincare inequality for a rho-strongly log-concave law) yields, for each v in R^4,

    Var_nu(v dot m(h))
      <= rho^(-1) E_nu |C(h)v|^2
      <= |v|^2/(16 rho).

The law has Gaussian tails, and m and its derivatives are bounded, so the integration and the variance inequality apply. Hence

    C_t(z) <= [1/2+1/(4rho)] I_4
            = I_4/(2-alpha)
            = I_4/(2-beta+t).

If alpha=0 (t=beta), the posterior spins are directly independent and C_t=2C(z)<=I_4/2, which is exactly the same bound. Applying the scalar eigenvalue inequality lambda^2<=(2-beta+t)^(-1)lambda proves the announced expectation bound.

The endpoint beta=2 also gives strict inequality after averaging: for nonzero h the single-sphere covariance bound is strict; when alpha>0 the latent density has full Lebesgue support, and at alpha=0 the Gaussian mark has no atom at h=0. Strictness is not needed for the non-strict full-clock claim.

## Result 2: a universal early-clock interval, with no beta restriction

Because |S|<=2, for every unit v, Var(v dot S | z)<=4. Therefore C_t(z)<=4I_4 and

    t N(beta,t)<=4t M(beta,t).

Thus the full-clock inequality also holds whenever 0<t<=min(beta,1/4), for every beta>0. This is a bounded-support estimate and is too weak to address the central weak-coupling clock.

## Result 3: exact obstruction to a pointwise proof beyond beta=2

At the terminal t=beta and the zero mark z=0, the posterior X,Y are independent uniform S^3 variables. Hence C_beta(0)=I_4/2. For beta>2,

    beta tr(C_beta(0)^2)-tr C_beta(0) = beta-2 >0.

By continuity, the same strict pointwise violation occurs on an open ball of marks, which has positive probability. Thus neither the pointwise covariance ceiling beta C_beta(z)<=I nor the pointwise scalar trace inequality beta tr C_beta(z)^2<=tr C_beta(z) can prove the desired averaged inequality in the weak-coupling regime. This is compatible with the proved averaged endpoint inequality: positive and negative mark regions compensate.

The value 2 is therefore an exact barrier for this particular pointwise argument; it is not a counterexample to the averaged full-clock claim.

## Independent check of the terminal averaged proof

At t=beta write C=Cov(X|z), A(r)=I_2(r)/I_1(r). The endpoint dilation identity is

    2 beta E tr C^2 = E[2 r A A'].

The desired terminal claim follows from q(r)=1-A(r)^2-2rA(r)A'(r)>0. To verify the first-crossing algebra, let a=A(r), b=1-a^2 and suppose q=0. The Riccati identity A'=1-A^2-3A/r then gives

    A'=b/(2ra),    r=1/(2a)+3a/b.

The already established r A'<=A implies b<=2a^2 and hence a^2>=1/3. Differentiating the Riccati identity yields A''=-(3/r+2A)A'+3A/r^2. Substitution gives

    r q' = b(5a^2-1)/(2a^2)>0.

Since q(0)=1, this contradicts a first crossing from positive values. This checks the analytic terminal argument independently; no numerical grid is used.

## What this earlier method did not close

This method left beta>2, 1/4<t<beta untreated. For large beta the positive averaged terminal margin shrinks, and continuity alone does not give a uniform width of a proved near-terminal interval. The subsequent E3 proof supplies the required averaged control by a different positive-defect identity. Neither the latent conditional law's uniform curvature nor a generic I--MMSE identity alone gives that conclusion. The pointwise counterexample above remains valid and is compatible with E3.

No assertion is made that this no-magnetic one-link statement, even if fully proved, supplies the missing fixed-physical-buffer estimate, controls magnetic/Perron weights, or establishes a four-dimensional mass gap.


## Primary reference for the only imported analytic inequality

The variance inequality used above is the classical Brascamp--Lieb inequality

    Var_nu f <= integral <grad f,(Hess V)^(-1) grad f> dnu,

for a C^2 strictly convex potential V and a normalized density exp(-V). Here Hess V>=rho I, hence the simpler rho^(-1) Dirichlet-form bound. See E. A. Carlen, D. Cordero-Erausquin, E. H. Lieb, *Asymmetric covariance estimates of Brascamp--Lieb type and related inequalities for log-concave measures*, Annales de l'Institut Henri Poincare, Probabilites et Statistiques **49** (2013), 1--12; DOI 10.1214/11-AIHP462; [primary article](https://www.numdam.org/articles/10.1214/11-AIHP462/). The original Brascamp--Lieb paper is J. Funct. Anal. **22** (1976), 366--389. Everything else in Result 1 is derived in this note.

## Dimension check

The same argument works for uniform spins on S^(d-1), d>=2. The single-spin covariance cap is I_d/d, so

    Cov(S|z) <= [2/(d-2beta+2t)] I_d

provided beta-t<d/2. It proves the averaged full-clock inequality for all 0<beta<=d/2. This is a calibration lemma for a compact-spin pair, including an Abelian circular analogue; its generality confirms that it cannot distinguish four-dimensional non-Abelian confinement from an Abelian massless shadow.


## New exact reduction: separate a dilation term from the interaction correction

This identity applies to every alpha=beta-t>=0 and every t>0, including beta>2. Define

    H_alpha(z)=integral exp(z dot (x+y)+alpha x dot y) dx dy,
    L_alpha=log H_alpha,    m=grad L_alpha,    C=Hess L_alpha,
    R=tr C=Delta L_alpha,
    J=R+|m|^2/2.

At fixed alpha all of these are smooth radial functions. Write r=|z|, a(r)=L_alpha'(r), R(r)=a'(r)+3a(r)/r. At the clock point t with beta=alpha+t, the mark law is

    p_t(z) proportional to exp(-|z|^2/(2t)) H_alpha(z).

The constants exp(-t), normalizing determinants, and the original pair partition function disappear after normalization. The Euclidean Bochner identity gives

    Delta J = Delta R + tr(C^2) + m dot grad R.

Gaussian integration by parts under p_t, whose logarithmic gradient is m-z/t, then gives

    E Delta J = E tr(C^2) + (1/t) E[z dot grad R].

Consequently the FULL-CLOCK DEFECT is exactly

    M(beta,t)-tN(beta,t)
      = E[ R(r)+r R'(r)-t Delta J(r) ].                  (FC)

All expectations in (FC) use the same genuine mark law. Bounded spins make L and its derivatives sufficiently controlled; Gaussian tails justify integration by parts. The r=0 radial formulas are interpreted by their smooth limits.

Exchange symmetry also identifies the interaction term:

    J(z)=2+2 tr Cov(X,Y | z).

At alpha=0, conditional independence makes J identically 2 and (FC) reduces to the existing endpoint identity. For alpha>0, merely transporting the endpoint proof would omit Delta J; that omission is not permitted.

### Sharper candidate lemmas (OPEN)

The following two static, t-independent inequalities would suffice to prove the full no-magnetic clock for every beta:

    R_alpha(r)+r R_alpha'(r) >= 0,                     (DIL)
    Delta J_alpha(r) <= 0,                           (INT)

for every alpha>=0 and r>=0. In words, r times the posterior total covariance would increase radially, and the connected interspin covariance trace would be superharmonic in the four-dimensional common field.

These are sufficient hypotheses, not established theorems in this note and not an equivalent reformulation requiring both signs. Unlike the invalid pointwise inequality t tr(C^2)<=tr C, they preserve the Gaussian mark integration by parts before imposing local signs. Thus the exact terminal mark obstruction beta>2 does not rule them out.

An exploratory deterministic quadrature script `explore_clock_signs.py` evaluated the two quantities using conditional central moments through order four. On alpha=0,0.1,0.5,1,2,4,8,16,32,64,128 and 80 logarithmically spaced r in [0.01,100], DIL was positive and INT negative for alpha>0. At alpha=0, INT was zero to floating-point cancellation (~8e-13 worst in this run). The smallest DIL at alpha=128,r=100 was about 0.000340497; INT there was about -0.00000241595. The product rule used 220 Gauss--Legendre theta nodes and 220 Gauss--Jacobi direction nodes. This is exploratory evidence only: no truncation interval, no continuum coverage, no proof, and no validation at arbitrary large alpha or r.

A possible analytic approach is the alpha heat equation. Since |S|^2=2+2x dot y,

    partial_alpha H_alpha = (Delta/2-1) H_alpha,
    partial_alpha L_alpha = (R+|m|^2)/2-1.

One derives

    partial_alpha J = Delta J/2 + m dot grad J + tr(C^2)/2,
    J_0=2.

The nonnegative forcing alone does not prove INT; a valid maximum-principle argument would need to control the Laplacian of that forcing and its drift commutators. No such sign preservation is assumed here.


### Reproducible finite check of the exact reduction

`check_clock_reduction.py` independently evaluates conditional central moments through order four and performs the outer Gaussian-mark integral. It uses no finite differences. Two orders (100 and 160 nodes in each of the three one-dimensional integrations) were run at the eight pairs

    (beta,t)=(0.5,0.2),(2,0.5),(2,2),(4,1),(4,2),(4,3),(16,8),(64,32).

Raw outputs are in `CLOCK-REDUCTION-CHECKS.json`. Across these finite cases, the largest defect change between the two orders was 2.23e-16; the largest 160-node discrepancy between the two sides of (FC) was 1.81e-15. For example, at (beta,t)=(64,32),

    M-tN = 0.0012068452461229534,
    E(R+rR') = 0.0010159245274889539,
    -t E Delta J = 0.00019092071863400714.

The quadrature truncates mark radius at 2t+12sqrt(t). No tail interval or rigorous quadrature enclosure is provided. These computations check normalization and derivative factors at finite inputs; the analytic proof of (FC) is the integration-by-parts argument above.

Run locally with Python, NumPy and SciPy:

    python check_clock_reduction.py
    python explore_clock_signs.py

The second command is an exploratory sign search and is not a theorem checker.
