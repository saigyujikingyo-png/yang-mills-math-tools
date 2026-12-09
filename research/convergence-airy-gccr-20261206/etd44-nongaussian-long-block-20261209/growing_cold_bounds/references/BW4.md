# BW4 — the collective coherence cost survives the actual connected Gauss law

Status: **PROVED-DRAFT**. The model is the inherited original continuous
Wilson cactus: M filled four-edge loops joined at designated roots by a tree
of M-1 original bridge links. All original kinetic, magnetic and Gauss factors
are retained. It is a connected control graph, not a three-dimensional torus.
There are no noncontractible electric winding sectors. This theorem does not
make a comparison to the target four-dimensional theory.

## 1. New obstacle and exact graph contract

BW2 costs `beta sum_x w_x^(-2)` for a simultaneous positive charge band.
BW3 proves a genuine one-switch price. It does not decide whether the number
of switches in BW2 is only a triangle-inequality artifact. Using independent
class-function cells would omit the relative-orientation physical states and
the original bridge law. The new step below compares **every rooted angular
sector**, before using the exactly retained correlated conjugation channel.

Use probability Haar and `p_beta(U)=exp(beta Re U)/F0(beta)`. Let K be its
one-link convolution, `c_n=I_(n+1)(beta)/I_1(beta)`, and
`m(U)=exp[-beta(1-Re U)/2]`. On the complete rooted cell `L2(SU2)` set

`T=m K^4 m`, `G=K^2 m^2 K^2`.

NR3-D proves by original tree integration that, on rooted holonomies before
the final common Gauss projection Pi,

`A_M=T^(tensor M) R_beta Pi`,

`R_beta=integral product_(ij in tree) p_beta(g_i g_j^(-1)) tensor_i C_(g_i) product_(i != root) dg_i`, `g_root=I`.

Here C_g is conjugation of one original rooted holonomy. The tree density has
total mass one by leaf integration, so `||R_beta||<=1`. Its rotations are
correlated; neither they nor the actual physical states are declared
independent. R commutes with all class magnetic multipliers, all central
link convolutions, and Pi. It fixes every product of class functions.

The actual kinetic factor is `D R_beta Pi`, with `D=(K^4)^(tensor M)`. Its
positivity follows from the original positive Wilson kinetic operator. The
convolution D is injective and has dense range. Since D commutes with RPi,
self-adjointness of DRPi gives `D(RPi-(RPi)*)=0`, hence RPi is self-adjoint.
For `y=D^(1/2)x`, one has `<y,RPi y>=<x,DRPi x> >=0`; the range of
`D^(1/2)` is dense, so RPi is positive on the full rooted space (with its
Gauss-null complement retained). Its positive square root also commutes
with D and the class magnetic multiplier. Taking these commuting square
roots in the actual kinetic-Gram definition gives exactly

**`G_M=G^(tensor M) R_beta Pi`.**

This is not a coordinate-space assertion that K^2, a filter, or the final
operator is an independently sampled Wilson measure.

Choose one internal bivalent switch of each square, assigning one incident
original edge to each side of the cut. The doubled partial charge N_i at
that switch is the rooted S3 harmonic degree n_i. This follows either from
the bivalent Gauss intertwiner or by applying the link Casimir before tree
gauge. Every N_i commutes with every C_(g_j) and Pi. It need not commute
with its cell magnetic multiplier.

## 2. Complete angular-sector comparison

Under conjugation, S3 harmonics of degree n decompose into angular momenta
ell=0,...,n. In the fixed ell sector write n=k+ell, k>=0. With
`x=Re U`, its radial orthonormal functions are proportional to

`(1-x^2)^(ell/2) C_k^(ell+1)(x)`.

The angular carrier has dimension 2ell+1; it is retained. The normalized
three-term multiplication matrix for x is a Jacobi matrix J_ell with zero
diagonal and off-diagonal

`a_(k,ell)=(1/2) sqrt[(k+1)(k+2ell+2)/((k+ell+1)(k+ell+2))]`.

For clarity, the recurrence is derived by differentiating the generating
function `(1-2xt+t^2)^(-alpha)=sum C_k^alpha(x)t^k`:

`(k+1)C_(k+1)^alpha=2(k+alpha)x C_k^alpha-(k+2alpha-1)C_(k-1)^alpha`.

The squared Gegenbauer norm for weight `(1-x^2)^(alpha-1/2)` is
`H_k=pi 2^(1-2alpha) Gamma(k+2alpha)/(k!(k+alpha)Gamma(alpha)^2)`.
Normalizing the recurrence with `H_(k+1)/H_k` and alpha=ell+1 gives a above.
The common probability-Haar constant cancels. This is the S3 specialization
of the source normalization, independently checked by finite Euler-beta
integrals; it does not rely on general-dimension typographical conventions.

The exact identity

`(k+ell+1)(k+ell+2)-(k+1)(k+2ell+2)=ell(ell+1)`

proves `0<a_(k,ell)<=1/2=a_(k,0)`. All these bounded self-adjoint matrices
have norm at most one, being multiplication by x. Their nonnegative entries
therefore imply, entry by entry from the norm-convergent exponential series,

`0 <= exp(beta J_ell) <=_entry exp(beta J_0)`.

The full original magnetic multiplication is exactly
`m^2=exp(-beta)exp(beta J_ell)` in this radial basis. Thus

`G_ell(k,k')=c_(k+ell)^2 c_(k'+ell)^2 exp(-beta)[exp(beta J_ell)]_(k,k')`.

The actual c_n decrease in n. For BW2's Jackson phase channel, whose exact
coefficients satisfy `jhat_w(d)>=0`, the filtered block is

`G_(ell,w)(k,k')=jhat_w(k-k') G_ell(k,k')`.

The difference of charge labels is k-k', including at nonzero ell. It
follows that `0<=G_(ell,w)<=_entry G_(0,w)`. For an arbitrary finite-support
complex vector v, taking its componentwise modulus shows

`|<v,G_(ell,w)v>| <= <|v|,G_(0,w)|v|> <= ||G_(0,w)|| ||v||^2`.

Density extends this comparison to all radial vectors. Taking the direct
sum over every ell and its entire carrier proves

**`||J_w(G)||=||G_(0,w)||=:lambda_(beta,w)`.**

This is a full rooted-space norm statement, not a finite-spin check or an
independent class projection. The unfiltered version likewise puts the
rooted Perron vector in ell=0.

## 3. Exact complete-physical many-switch norm

Let `J_(w_i,i)` act at the chosen switch in cell i. Its phase unitaries
commute with R_beta and Pi. Therefore the exact integration of all phase
variables gives

`(product_i J_(w_i,i))(G_M) = (tensor_i J_(w_i)(G)) R_beta Pi`.

The contraction bound gives a norm at most `product_i lambda_(beta,w_i)`.
Conversely choose a top radial class vector of every filtered cell. Their
tensor product is physical, and R_beta and Pi both act as the identity on
it. It attains this upper bound. Since `lambda(G_M)=lambda_beta^M`,

**`||(product_i J_(w_i,i))(G_M)||/lambda(G_M)
 = product_i [lambda_(beta,w_i)/lambda_beta]`.**

The equality is proved on the actual connected graph with the correlated
bridge channel retained. It does not assume a factorized law of all
physical observables. Nonclass relative-orientation states were essential
in the upper comparison and have not been dropped.

## 4. The collective bandwidth threshold in successive limits

Take beta to infinity for each fixed M and fixed scaled widths
`w_i/sqrt(beta)->c_i>0`. BW3 gives the exact limit

`product_i [lambda_0(G_(c_i))/lambda_0(G)]`.

For equal c and then c to infinity,

`log[lambda_0(G_c)/lambda_0(G)]=-C_0/c^2+O(c^-3)`,

where `C_0=0.233880259684625...>0` has the exact expression in BW3.
Consequently, in the subsequent M,c limit,

`log(norm ratio)=-C_0 M/c^2+O(M/c^3)`.

If `c=d sqrt(M)` with fixed d>0, the ratio tends to `exp(-C_0/d^2)`.
If c tends to infinity but `c/sqrt(M)->0`, it tends to zero. If
`c/sqrt(M)->infinity`, it tends to one. A fixed finite c already gives
exponential-in-M loss. The original many-switch sufficient error budget
therefore has a genuine extensive counterpart in this actual graph control:
a fixed tolerance has a minimum bandwidth order `sqrt(beta M)`, up to
constants depending on the tolerance, in the stated successive limits.

No rate uniform in M,beta is supplied. These limits must not be substituted
into the physical path beta proportional to log(1/a) without another theorem.
This is a cost of a particular positive approximation, not a necessary
bandwidth for every independently optimized trial or representation.
The graph's true gap can remain good while this approximation loses its
Perron normalization; an Abelian version also has collective loss.

## 5. Primary return and verification scope

After the BW4 trigger, Meremianin, arXiv:0807.2128v2, complete Section II C
normalization argument and the four-dimensional specialization (44)-(45)
were read. The general argument refers to orthogonal-polynomial norms; the
recurrence is derived directly above. DLMF 18.9 Table 18.9.1 was checked as
a formula reference, not a claimed independent full proof. The new return
is the complete rooted angular comparison and the price after actual
correlated bridge/Gauss retention. NR3-D tree integration, the BW2 channel
and BW3 cold kernel are inherited with zero duplicate event credit.

`check_cactus_band.py` provides exact recurrence/normalization comparisons
and continuous magnetic-integral diagnostics, plus the limiting collective
price. These finite checks are not the proof of the infinite direct sum,
an interval spectrum, or a four-dimensional Gibbs calculation. No external
or Lean audit is claimed.
