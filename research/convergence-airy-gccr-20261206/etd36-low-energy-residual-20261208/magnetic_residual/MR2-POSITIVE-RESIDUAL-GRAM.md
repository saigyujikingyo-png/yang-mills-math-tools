# MR2 — A positive relative approximation of the omitted kinetic Gram

Status: **PROVED-DRAFT**. Baseline
59566bd0a01a4edcf7ea95d2c4be81c0e2a95921. The actual isotropic Wilson
magnetic multipliers, Gauss projector, physical powers, static background
and center sectors are retained. This result pays an approximation of
MR1's residual, not an actual uniform mass gap or its numerical evaluation.

## 1. The obstruction after MR1

MR1 uses U=P E P, where E=L-F is a positive middle-cut remainder and
0<=E<=tau I. The identity
U=G^(-1/2) V* L V G^(-1/2)-G is exact, but subtracting two independently
approximated nearly equal moments spends error on the scale of L. A
small residual can disappear inside that error. The inherited absolute
Poisson envelope does not by itself give error relative to E.

The return below approximates the omitted positive series itself. Its
additive norm error is delta_res*tau. It creates a directly positive Gram
for U; it does not assume that the magnetic half blocks are inexpensive.

## 2. Conditional-tail polynomial lemma

For integers J>=0 and R>=1, define

    p_J(z)=sum_(n=0)^J z^n/n!,
    r_J(z)=exp(z)-p_J(z),
    t_(J,R)(z)=sum_(n=J+1)^(J+R) z^n/n!.

For 0<=z<=Z, Z>0, put

    eta_(J,R)(Z)=r_(J+R)(Z)/r_J(Z)
      = P{Pois(Z)>J+R}/P{Pois(Z)>J}.

Then

    0<=r_J(z)-t_(J,R)(z)<=eta_(J,R)(Z)*r_J(z).       (MR2.1)

To prove the only nontrivial assertion, factor z^(J+1) from numerator
and denominator of r_(J+R)(z)/r_J(z). The denominator coefficients are
b_k=1/(J+1+k)!; the numerator coefficients are a_k=0 for k<R and a_k=b_k
for k>=R. The ratio a_k/b_k is nondecreasing. The derivative of A/B has
paired coefficients

    sum_(i>j) (i-j)*(a_i*b_j-a_j*b_i)*z^(i+j-1)>=0.

Absolute convergence on each compact interval justifies pairing. The
ratio is therefore nondecreasing, with the z=0 value given by its zero
limit. This proves (MR2.1), including the zero remainder endpoint.

If J+R+2>Z, the elementary geometric-tail estimate also gives

    eta_(J,R)(Z) <=
      [Z^R*(J+1)!/(J+R+1)!] / [1-Z/(J+R+2)].       (MR2.2)

This optional bound can be capped at1. Positive tail series, not a
subtraction exp(Z)-p_J(Z), should be used for stable numerical evaluation.

## 3. First omitted link, with both kinds of positivity

Write the shifted one-link Wilson factor as h_e=exp(z_e), with
z_e=beta*(1+Re(U_e V_e^-1)) in [0,2beta]. The common scalar exp(-beta)
and normalized convolution scalar are restored identically in every term.
For m spatial kinetic links let

    K=product_e h_e,    K_J=product_e p_J(z_e).

The difference has the exact identity

    R_K=K-K_J
       =sum_(i=1)^m [product_(j<i) p_J(z_j)] r_J(z_i)
                      [product_(j>i) exp(z_j)].     (MR2.3)

Choose S>=0 and replace the middle r_J by t_(J,R), and each suffix
exponential by p_S. Call the resulting finite sum Rhat_K. Put

    delta_S=P{Pois(2beta)>S},
    kappa_res=(1-eta_(J,R)(2beta))*(1-delta_S)^(m-1).

For beta>0,

    kappa_res R_K(x,y)<=Rhat_K(x,y)<=R_K(x,y),       (MR2.4)
    0<=Rhat_K<=R_K                                 (MR2.5)

where (MR2.4) is pointwise kernel order and (MR2.5) is quadratic-form
order. They are distinct claims. For beta=0 the omitted remainder is
zero and needs no ratio. For m=0 it is likewise zero.

For (MR2.4), apply (MR2.1) to the unique first omitted factor of each
term and the standard absolute Poisson lower envelope to its at most
m-1 suffix factors. Every factor is pointwise nonnegative.

For (MR2.5), 1+Re(g)=chi_0(g)+chi_(1/2)(g)/2 is a positive-definite
central function on SU(2). Its nonnegative integer powers have
nonnegative character coefficients by the tensor-product rule. Thus
p_J, t_(J,R), r_J and each exponential are positive-definite central
kernels. Differences in (MR2.3) and in its approximation are sums of
tensor products with nonnegative character coefficients, as a second
telescoping expansion shows. Their convolution operators are positive.
Their two-argument kinetic kernels are invariant under simultaneous Z2
center translation of both endpoint configurations, even though the
one-argument central functions need not be even. Thus the full kinetic
kernels commute with the center action.

Crucial guard: (MR2.4) does **not** assert
kappa_res R_K<=Rhat_K as forms. Such a form lower bound normally fails
because Rhat_K is finite rank and the remainder has infinitely many
positive Peter--Weyl modes.

## 4. Return to the actual magnetic and physical block

For the inherited physical middle-cut construction, write

    E=W R_K W*,       Ehat=W Rhat_K W*,

where W contains the actual magnetic multiplier, Gauss projection and
q physical transfer powers. One may take L=A^(2q+1), with the middle
kinetic cut only. These operators have continuous kernels at fixed finite
geometry. W has a nonnegative kernel (multiplication is understood by
composition); its magnetic weights have not been replaced by a surrogate.
Congruence preserves (MR2.5), and positive integration preserves (MR2.4).
Consequently

    0<=Ehat<=E,
    0<=(E-Ehat)(x,y)<=delta_res E(x,y),
    delta_res=1-kappa_res.                          (MR2.6)

For arbitrary f,g, kernel domination bounds the absolute bilinear form
by delta_res <|f|,E|g|>. Since E is positive and bounded,

    ||E-Ehat||<=delta_res ||E||<=delta_res tau.      (MR2.7)

This argument does not convert pointwise order into form order; positivity
of Ehat and E-Ehat was established separately by the character expansion.

With P=ran(F), the new residual bounds are

    Uhat=P Ehat P <= U=P E P
      <= Uhat+delta_res*tau P=:Uplus.               (MR2.8)

MR1's operator-monotone g_x gives the certified finite majorant

    F_0+g_x(Uplus),   g_x(T)=x*T*((x-tau)P+T)^-1,

for x>tau. Uplus need not be clipped to tau P. Such spectral clipping
would not generally preserve its order relative to a noncommuting U.

If Ehat=V_R V_R* is its finite positive character factorization and
F=V V*, G=V*V after exact null-feature removal, then

    Uhat=G^(-1/2) V* V_R V_R* V G^(-1/2).           (MR2.9)

This is a positive Gram construction. Error in evaluating the actual
magnetic and propagation feature inner products must still be enclosed;
(MR2.7) only pays the omitted kinetic residual. Poor conditioning of G
and a large feature rank remain explicit computational obligations.

Continuous positive-definite kernel restriction gives the corresponding
statement on a legally specified pinned domain if both E and Ehat arise
by that restriction and its own relative norm scale tau is paid. No
unbounded evaluation map on arbitrary Haar L2 vectors is used. A pin
domain that breaks a center symmetry does not retain that sector for free.

## 5. Primary proof read and exact novelty

M. Biernacki and J. Krzyz, *On the monotonity of certain functionals in
the theory of analytic functions*, Annales Universitatis Mariae
Curie-Sklodowska, volume IX, no.8 (1955), pp.135--147. The original
university facsimile's Lemma1 and complete coefficient-pairing proof on
printed p.136 (PDF p.1) were read, including a screenshot to resolve OCR.

https://bc.umcs.pl/Content/30632/PDF/czas4050_9_1955_8.pdf

The imported mechanism is monotonicity of a quotient of positive power
series from its coefficient ratios. The conditional omitted-tail ratio,
first-omitted-link PSD assembly, and actual physical residual Gram budget
above are the new adaptation. The original positive Wilson polynomial
envelope and Peter--Weyl positivity are inherited and not counted again.

## 6. Remaining gate

An actual small U, an affordable finite feature compression, and a
physical-time threshold x/l<1 are not proved here. The theorem makes the
residual precision relative to the residual itself. It does not make the
magnetic dynamics independent, eliminate all spatial cost, or prove
uniform control in the refining Wilson law.
