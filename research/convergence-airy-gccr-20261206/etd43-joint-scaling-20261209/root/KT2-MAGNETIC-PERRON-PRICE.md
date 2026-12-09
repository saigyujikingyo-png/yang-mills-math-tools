# KT2 — the heat replacement has an extensive actual magnetic Perron price

Status: **PROVED-DRAFT**. Connected original continuous Wilson cactus,
including all its original bridge links and relative angular physical
sectors. This is a countercontrol for a proposed approximation; it is not
the three-dimensional periodic spatial lattice or a mass-gap obstruction.

**Late concurrent scope.** PBSD-BP43-1 at
`8cc63fe8f74c416ea820a79a4489cdd03b5d3a5b` supplies a stronger weighted
all-order Fourier expansion and the same first kinetic symbol used below.
Those shared ingredients add no novelty here. The retained KT2 return
compares *two actual magnetic operators with different kinetics*, including
their relative Perron and normalized excitation ratios. BP43-1 instead
controls finite-order trial vectors for the one unchanged Wilson operator.
See [the full late comparison](../local_nongaussian/LATE-INTAKE-DEDUP.md).

## 1. Two precisely defined operators

On one rooted four-link magnetic square let

`m_beta(U)=exp[-beta(1-Re U)/2]`,

`A_W=m_beta k_beta^4 m_beta`,

`A_H,b=m_beta h_(beta-b)^4 m_beta`,

where k is the normalized original Wilson kinetic convolution and h has
degree-n multiplier `exp[-n(n+2)/(2(beta-b))]`. The magnetic Wilson factor
is **identical** in both operators, and beta>b. The heat version is an
explicit comparator, not asserted to be the original Wilson law.

Both positive compact rooted operators have a unique strictly positive
Perron vector. Conjugation invariance puts that vector in the class-function
space. Their nonzero spectra equal those of the ordered Gram operators
`G_W=k_beta^2 m_beta^2 k_beta^2` and
`G_H,b=h_(beta-b)^2 m_beta^2 h_(beta-b)^2`.

Use the complete character basis chi_n, n>=0, and set

`B_nm=exp(-beta)[I_|n-m|(beta)-I_(n+m+2)(beta)]`,

`G_W(n,m)=c_n^2 B_nm c_m^2`,

`G_H,b(n,m)=exp[-n(n+2)/(beta-b)] B_nm exp[-m(m+2)/(beta-b)]`.

These are continuous Haar matrix elements, not a finite group model.
Let lambda_W,lambda_H,b be the full rooted Perron roots and q_W,q_H,b
the ratios of the second to first eigenvalues in the *complete class*
space. On one physical square the class space is the full Gauss space.

Define

`a0=5/64-3/(4sqrt(2)) < 0`,

`a1=5/16-1/sqrt(2) < 0`.

Then, for every fixed real b,

**`beta log(lambda_W/lambda_H,b) -> a0+3b/(2sqrt(2))`,**

**`beta log(q_W/q_H,b) -> a1+sqrt(2)b`.**

All representation tails are included in these analytic limits.

## 2. A first-order operator comparison, not a formal fixed-spin expansion

Set x=(n+1)/sqrt(beta) and `f(x)=(x^4-6x^2)/24`. On bounded x intervals,
the integer Fourier integral for I_(n+1) and the change t=sqrt(beta)theta
give

`c_n / exp[-n(n+2)/(2beta)] = 1+f(x)/beta+O_R(beta^-2)`.

Here O_R is uniform for 0<=x<=R, with the denominator expansion performed
at degree zero. To obtain it, expand
`exp[beta(cos(t/sqrt(beta))-1)]`
as `exp(-t^2/2)[1+t^4/(24beta)]` in the Fourier integral. Integration of
t^4 gives `(x^4-6x^2+3) exp(-x^2/2)`; division by I_1 cancels the
remaining constant. Restricting first to |t|<=beta^(1/12), Taylor remainder
times the Gaussian is integrable and O(beta^-2); outside that region
`1-cos theta>=2theta^2/pi^2` gives a smaller-than-polynomial remainder.
For bounded x the leading Gaussian is bounded away from zero, so division
is legitimate. No fixed-order Bessel expansion is used at growing n.

Under the isometry from ell2 to piecewise constant functions on cells of
length beta^(-1/2), with the unused orthogonal complement set to zero,
both complete Gram operators converge in Hilbert–Schmidt norm to

`G_0(x,y)=(2pi)^(-1/2) exp[-3(x^2+y^2)/2] [exp(xy)-exp(-xy)]`.

The new strengthened comparison is

**`beta(G_W-G_H,b) -> 2(F_b G_0+G_0 F_b)` in Hilbert–Schmidt norm,**

where `F_b` is multiplication by `f_b(x)=f(x)+b x^2/2`.
The displayed products extend to bounded Hilbert–Schmidt operators despite
the polynomial multiplier.

Here is the required domination. For n<=beta, KT1's scalar bounds give
`beta|c_n^2-exp[-n(n+2)/beta]| <= C(h_n+h_n^2)exp(-h_n)`.
The corresponding estimate with beta-b holds for beta sufficiently large
depending only on fixed b. For n>beta the asinh lower barrier gives
`c_n <= C exp(-c n)`, and hence the factor beta in the difference is
absorbed by a smaller exponential. Explicitly, take beta>=2 and m=floor(beta).
Then `h_m>=beta/8`, `e_m>=beta/16`, and
`asinh((k+1/2)/beta)>=asinh(1)` for k>m. Consequently e_n>=n/16
for n>beta. This supplies a concrete uniform exponential envelope.
These yield a beta-independent polynomial-Gaussian envelope for n<=beta
and an exponential envelope in x for n>beta. Finally
`sqrt(beta)|B_nm|<=C`, directly from its Fourier integral and the same
cosine lower bound. Products of these envelopes are square integrable
in x,y. Dominated convergence proves the full statement. This argument
pays the scaled remainder before any eigenvalue perturbation is used.

## 3. Perron and excitation derivatives

The inherited odd Mehler calculation, or direct Gaussian integration,
gives the simple eigenvalues

`lambda_j(G_0)=rho^(3/2+2j)`, `rho=3-2sqrt(2)`.

The first two half-line eigenfunctions are proportional to

`u_0(x)=x exp(-sqrt(2)x^2)`,

`u_1(x)=x[3/2-2sqrt(2)x^2] exp(-sqrt(2)x^2)`.

They have moments

| State | E x^2 | E x^4 |
|---|---|---|
| u_0 | 3/(4sqrt(2)) | 15/32 |
| u_1 | 7/(4sqrt(2)) | 75/32 |

The full Hilbert–Schmidt comparison is an operator-norm perturbation near
isolated simple eigenvalues. The derivative formula `Dlambda(D)=<u,Du>`
therefore gives

`beta log[lambda_j(G_W)/lambda_j(G_H,b)] -> 4<u_j,F_b u_j>`.

One can apply this along the segment joining the two actual operators:
the relevant normalized eigenvectors converge uniformly along that segment
to u_j, because its endpoints converge to G_0 and its norm length is
O(1/beta). Thus no differentiability of the moving step-function embedding
is assumed. Subtracting the two log-eigenvalue limits proves the formulas
in section1. Kloeckner's implicit-function proof and Proposition4.2 justify
exactly this bounded simple-eigenvalue step; no uniform target4D gap is
assumed.

## 4. Genuine joint growth on the original connected graph

Take M filled original squares joined by M-1 original bridge links in an
arbitrary tree. Integrate its original bivalent vertices and tree gauge as
in inherited NR3-D. For either kinetic law, the complete physical operator
has the form

`A_M=A_cell^(tensor M) R Pi`,

where R is the correlated bridge conjugation average with total mass one,
Pi is the final simultaneous Gauss projection, and R commutes with each
class magnetic multiplier and central convolution. It is a contraction and
fixes products of class functions. The positive product Perron vector is
physical, giving **exactly**, without deleting nonclass sectors,

`lambda_W,M=lambda_W^M`, `lambda_H,b,M=lambda_H,b^M`.

Consequently for b=0,

**`log(lambda_W,M/lambda_H,0,M)=(M/beta)[a0+o(1)]`,**

where the o(1) is independent of M and of the bridge tree. This is a
joint-growth statement: for every sequence beta->infinity with
M/beta->infinity, the displayed Perron ratio tends to zero. In particular
the logarithmic path beta proportional to log M lies in this regime.
No exchange of a fixed-M cold limit and an M-limit is used: the exact
finite-beta factorization precedes the one-cell asymptotic.

There are constants beta0 and c>0, independent of M/tree, such that the
ratio is at most exp(-cM/beta) for beta>=beta0. The asymptotic proof does
not supply a numerical beta0; floating diagnostics do not certify one.
This pays a concrete volume-dependent failure of *relative magnetic*
comparison, even though KT1's complete pure-kinetic comparison is
dimension- and time-uniform.

## 5. A scalar or single-clock repair cannot match all the spectrum

Multiplying by a common scalar can match Perron roots but leaves q unchanged.
The nonzero coefficient a1 therefore survives that repair. Even allow one
fixed heat-clock shift b and choose it to cancel the leading Perron price:

`b_* = 1/2-5sqrt(2)/96`.

The actual excitation still obeys

**`beta log(q_W/q_H,b_*) -> 5/24 != 0`.**

On the connected cactus the product of a single class excitation and all
other cell Perron vectors is a legitimate complete-graph physical state,
and RPi fixes it. Thus this spectral mismatch is present in the actual
connected graph, even though this argument does not identify every other
nonclass excitation. One-clock tuning and scalar normalization are not a
complete dressed comparison. The nonlinear kinetic symbol or a further
paid correction must be retained.

These are consequences of the same KT2 comparison and count as **one**
event together with its joint-volume theorem. They do not imply that a
finite-cell error accumulates into a physical Yang–Mills mass, nor that
the target theory lacks a gap. The original target has magnetic faces
crossing between cells; no cactus factorization is asserted there.

## Sources, scope and executable checks

- Original continuous Fourier/Bessel and character fusion identities are
  reused from ETD41-BCV and ETD42-BW3; their cold spectrum counts zero.
- NIST DLMF10.40 and10.41 were read to distinguish fixed-order and
  joint-order asymptotics. The uniform Fourier proof required here is
  given in section2 rather than inferred from a fixed-order formula.
- B. R. Kloeckner, arXiv:1703.09425v2, introductory implicit-function
  proof and Proposition4.2 including its proof were read:
  https://arxiv.org/pdf/1703.09425 .
- NR3-D's original cactus tree integration and ETD42-BW4's complete
  rooted-sector argument are inherited explicitly; they are not new
  independent-plaquette assumptions.

`check_kinetic.py` independently checks scalar barriers, complete-product
examples, exact polynomial moments and continuous character matrices.
Its numerical eigenvalues and evaluated tails are diagnostics, not
outward-rounded spectral certificates. No4D Gibbs or target4D spectrum
is computed here.
