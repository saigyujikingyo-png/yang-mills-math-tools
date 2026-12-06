# Actual finite Wilson full-trace calibration at strong coupling

2026-12-06. This is an infinite-spin, all-electric-sector certificate for
the actual isotropic Wilson transfer on a fixed periodic 2^3 spatial box.
It is a calibration of the new certificate, not a continuum or spatial
ascent result. The proof was independently reviewed internally.

## 1. Geometry and one common magnetic normalization

Use the 24 independent positive links of the periodic 2^3 multigraph.
Opposite positive links at length 2 are independent parallel bonds, not
inverses of one link. Each of the 24 spatial plaquettes contains four
independent link variables, so for any fixed static center signs z_p,

    W=sum_(24 plaquettes) z_p Tr(U_p)/2,
    integral W dHaar=0,    -24<=W<=24.

With the normalized electric kernel K from the isotropic coupling beta,
set

    G=M^2=exp[beta(W-24)],  T=MKM,  0<G<=1.

This common scalar shift does not change spectral ratios or purity.
It is held fixed across magnetic backgrounds.

## 2. A genuine rank-one positive lower approximation

The constant function 1 has Haar norm one and K1=1. Let P0=|1><1|.
Then

    T0=M P0 M=|M><M|,
    E=T-T0=M(K-P0)M>=0.

The one nonzero eigenvalue of T0 is integral G. Jensen gives

    lambda0(T)>=lambda0(T0)=integral G>=exp(-24 beta)=L.

This bound is on the true Perron root. No positive shadow root, truncated
magnetic exponential, or separately normalized background is substituted.

## 3. Complete electric norm and trace budgets

A non-vacuum invariant spin network on this graph has at least two
nonzero links: a single nonzero link cannot have a singlet at either
endpoint. The existing positive Bessel series bound gives

    r_n=I_(n+1)/I_1 <= (beta/2)^n/(n+1)!.

For 0<beta<=1 this is at most beta/4 for every n>=1. Thus

    ||E||<=||K-P0||<=(beta/4)^2=:kappa,
    Tr E<=Tr_phys K-1<=tau.

The Gauss/unicycle/homology polynomial in ELECTRIC-HOMOLOGY-TAIL.md
supplies tau, with its entire infinite representation tail included.
There is no finite j_max approximation of the target operator.

Rank-one min--max and the trace budget imply

    lambda1(T)<=kappa,
    sum_(i>=1)lambda_i(T)<=Tr E<=tau.

Let q=kappa/L. If q<1, then for every integer heat time m>=1,

    S_m=sum_(i>=1)(lambda_i/lambda0)^m
        <=(tau/L) q^(m-1),                            (W.1)
    u_full(m)=(1+S_(2m))/(1+S_m)^2
        >=[1+(tau/L)q^(m-1)]^(-2).                   (W.2)

This is the full physical trace, including rare modes and every center
sector. M is center invariant, so T0 lies in the neutral sector. For
charged sectors T_e=E_e, and their combined electric trace bound tau_ch
also gives

    R_rest(m)<= (tau_ch/L) q^(m-1).                   (W.3)

When q<1 the true Perron eigenvalue is necessarily neutral: every charged
eigenvalue is <=kappa<L<=lambda0.

## 4. Exact rational acceptance and actual results

The program uses a positive exponential series with a geometric remainder
E_plus>=exp(24 beta) and L_lower=1/E_plus. Every acceptance comparison
uses Fraction arithmetic. Displayed lower bounds are rounded down;
displayed upper bounds are rounded up.

The gate

    u_full >= 4097/4098 > exp(-1/4097)

proves psi_full<1/4097. The last inequality follows from exp(x)>1+x.
The project threshold is used only as a finite trace calibration.

| beta | upper lambda1/lambda0 | accepted even m | aspect m/2 | certified full purity lower |
|---:|---:|---:|---:|---:|
| 1/10 | 0.006889485238 | 4 | 2 | 0.99999898678116 |
| 1/5 | 0.303776043797 | 14 | 7 | 0.99996609775174 |
| 1/4 | bound exceeds 1 | none from this bound | -- | no claim |

The first row is an actual finite 2^3 x 4 Wilson example, with beta used
for both electric and magnetic terms. The second uses a longer time and
must not be relabelled as aspect 2. The third honestly rejects this coarse
rank-one estimate; it does not assert that the true model is gapless.

The full normalized excited trace upper bound in the first row is
5.06609801965e-7. At beta=1/5 it is 1.69515551486e-5 at m=14.
All calculations retain arbitrary fixed spatial center signs, since the
common norm and Haar mean used above are independent of those signs.

## 5. Why this is a calibration, not the physical breakthrough

The simple bound q=(beta/4)^2 exp(24 beta) loses usefulness rapidly.
At larger boxes the analogous magnetic factor is exp(beta N_p); neither
that factor nor its relative vacuum cost is uniform in a continuum family.
The heat time and lattice size in the table are fixed lattice quantities.
No running coupling, physical mass scale, or infinite-volume result follows.

What this example verifies is concrete: exact Wilson magnetism, the true
Perron denominator, complete representation tails and all center sectors
can pass the same certificate, with explicit finite data. The remaining
research goal is to replace the crude core/vacuum estimates by useful
ones at the required physical coarse scale and prove their uniformity.
