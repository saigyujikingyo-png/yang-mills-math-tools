# EC2 — Zero one-loop traces do not erase a two-label collision

Date: 2026-12-07. Base: `381d76408692ff6cf1a804bfe19ef8db49d34b57`.
Gate: `P1-ACTUAL-RANDOM-COARSE-CIRCUIT`.
Status: **PROVED-DRAFT**, with exact finite rational examples.

## New trigger and source operation

EC1 retains all transported wires but their individual signs are not
probabilities. A tempting repair is to exploit small or zero individual
loop traces and multiply those gains. The adversarial test is two loops
sharing a single integrated spin. Ueltschi, *Cluster expansions and
correlation functions*, §2, equations (1)–(4) and the connected-component
decomposition in the proof, was read. The imported operation is to keep
the logarithm in connected supports, rather than multiplying separate
loop estimates. No quantum-field conclusion is imported.

Primary source: https://arxiv.org/pdf/math-ph/0304003v3

## EC2.1 — Exact figure-eight connected coefficient

Take two four-edge loops C,D with one common vertex and otherwise
disjoint vertices and edges. Give them ordered SO(4) holonomies H,K.
All couplings have independent names. The coefficient in Z of the
multilinear eight-edge monomial is

```
a_CD = [Tr(H) Tr(K) + Tr(HK) + Tr(HK^T)] / (24 * 4^6).
```

Indeed, integrating the three degree-two vertices on each loop leaves
`4^-6 integral (u^T H u)(u^T K u) du`, and the S^3 fourth moment has
the three displayed contractions. The coefficient in log Z is

```
c_CD = a_CD - [Tr(H)/4^4][Tr(K)/4^4]
     = [2 Tr(HK)+2 Tr(HK^T)-Tr(H)Tr(K)]/(3 * 4^8).
```

For the multilinear monomial, every proper nonempty subset with a
nonzero moment is one of the complete four-edge loops: any other
proper subset has a degree-one vertex. Hence the displayed subtraction
is the entire cumulant subtraction, not a selected diagram.

Choose `H=K=D=diag(1,1,-1,-1)`, realized by quaternion conjugation by i.
Then `Tr H=Tr K=0`, while

`c_CD=a_CD=1/12288`.

Giving C and D independent center holonomies s,t yields a surviving
`s t (prod_e J_e)/12288` term in the fully integrated log weight. If H=D
and K=-D the sign is negative. Thus the effect is a genuine mixed-label
scalar, not an ordinary center-blind SO(3) background. It survives even
though both single-loop leading coefficients vanish. The example fits
two winding cycles in a transverse torus (take periods four); it also
defines an exact finite multivariable coefficient of the full slab when
all other couplings are set to zero. It does not claim those other
couplings vanish in isotropic Wilson theory.

The corresponding expression is zero for H=K=I. This is a useful
control of the connected subtraction, not a statement that all
unfrustrated high-temperature diagrams factorize.

### All-orders version of the same obstruction

For two identical length-four loops with holonomy D, each individual
loop partition function is exactly invariant under a center twist:
D and -D are conjugate in SO(4). Yet their union has a strictly positive
mixed center imbalance at every J>0. Let T_J be the spherical kernel
`exp(J u.v)`, put `x=u^T D u`, and define

`f_s(x)=T_J^4(u,s D u)`, `a=(f_++f_-)/2`, `d=(f_+-f_-)/2`.

The variable x is uniform on [-1,1] under S^3 Haar: the sum of the first
two squared coordinates is uniform on [0,1]. Consequently

`Z(s,t)=A+B s t`, `A=(1/2) integral_-1^1 a(x)^2 dx`,
`B=(1/2) integral_-1^1 d(x)^2 dx`, and `0<B<A` for J>0.

The strict upper inequality follows from
`A-B=(1/2) integral_-1^1 f_+(x) f_-(x) dx>0`.
The strict lower inequality follows, for example, from the nonzero
odd harmonic l=1 of T_J^4. Thus the two-loop log action has the exact
mixed coefficient `atanh(B/A)`, although the entire one-loop center
response, not only its first coefficient, vanishes. This is an actual
finite conditional law, rather than arbitrary chosen binary weights.

For an executable all-spin certificate set
`lambda_l=I_(l+1)(J)/I_1(J)` and use the S^3 zonal convolution identity

`f_s(x)/Z4(J)^4 = sum_(l>=0) (l+1) lambda_l^4 U_l(s x)`.

This identity follows from the addition theorem for spherical harmonics
or directly the SU(2) character expansion; no truncation is made in the
statement. The exact uniform-x Gram matrix is

`G_lm=sum_(k=0)^min(l,m) 1/(l+m-2k+1)` for equal parity,
and zero for opposite parity, from the character product identity.
All its entries within one parity are positive. The checker bounds the
Bessel series and the omitted harmonic tail rationally, giving outward
intervals for B/A. A particular subsequent neutral label projection can
remove a character; this example is the complete two-label law before
that specified projection. It cannot be discarded as an adjoint term.

For completeness, the full-tail certificate uses the positive defining
series (DLMF 10.25.2), with its remainder bounded by the first omitted
term divided by one minus its decreasing term ratio. Independently,

`lambda_l <= (J/2)^l exp(J^2/8)/(l+1)!`.

Hence the omitted uniform kernel tail past l=L is at most

`exp(J^2/2) sum_(l>L) (l+1)^2 (J/2)^(4l)/((l+1)!)^4`.

The summand ratio is `(J/2)^4/[(l+1)^2(l+2)^2]`, so another geometric
tail bounds this sum. Each retained coefficient is rounded outward
to a rational with denominator 10^40 before evaluating the positive
Gram quadratic forms. A uniform tail t changes each quadratic form
by at most `2 M t+t^2`, where M bounds the retained kernel's supremum.
This pays every omitted harmonic, not merely a finite spin comparison.
With L=14 and 37 Bessel-series terms the executable intervals are:

| J | certified B/A interval |
|---|---|
| 1/2 | [0.000000292725, 0.000000292726] |
| 1 | [0.000059086739, 0.000059086740] |
| 2 | [0.006601858118, 0.006601858119] |

These are the actual finite two-loop conditional model, not an
isotropic four-dimensional simulation. The character-product identity
is also the lambda=1 specialization of DLMF 18.18.22.

### A cubical example that survives temporal neutral projection

The same mechanism can be placed in the actual period-two transverse
torus with coordinates `(x0,x1,x3)`. Keep the following two positive-bond
cycles, with the period-two parallel bonds distinct:

```
C: 000 -> 100 -> 000,
D: 000 -> 010 -> 110 -> 111 -> 011 -> 001 -> 000.
```

They have lengths 2 and 6 and share only 000. Their temporal/spatial
winding grades are respectively 10 and 11. Choose the two boundary
holonomies to be `diag(1,1,-1,-1)` and every active edge coupling J;
all other edge couplings are zero. This is an admissible anisotropic
conditional Wilson slab on the 2^3 transverse lattice. It does not
model the full isotropic Gibbs distribution of exterior transports.

For length p replace T_J^4 above by T_J^p and write its even/odd kernels
as a_p,d_p. The joined law is again `Z(s,t)=A+B st`, now with
`A=(1/2) integral a_2 a_6`, `B=(1/2) integral d_2 d_6`.
The uniform-x Gram matrix is positive entrywise within each parity, so
B>0 for J>0. Also
`A-B=(1/4) integral (f_(2,+)f_(6,-)+f_(2,-)f_(6,+))>0`.
With `s=(-1)^k`, `t=(-1)^(k+m)`, the actual temporal neutral sum gives

`sum_k Z(k,m)=2[A+(-1)^m B]`, hence `b_neutral=B/A`.

Each separate loop's exact center response is still zero, while this
neutral spatial imbalance is not. This is precisely a 10+11 collision,
matching the pair witness retained in AC-TYPED. The EC2 coefficient
1/12288 remains unchanged because the total edge count is eight.

The checker uses `(l+1) lambda_l^p` for each length p and the same
positive Gram form. The tail formula becomes
`exp(p J^2/8) sum_(l>L) (l+1)^2 (J/2)^(p l)/((l+1)!)^p`,
with decreasing term ratio `(J/2)^p/[(l+1)^2(l+2)^(p-2)]`.
At L=14 the exact all-spin neutral intervals are:

| J | certified b_neutral for lengths 2+6 |
|---|---|
| 1/2 | [0.000000292700, 0.000000292701] |
| 1 | [0.000059015407, 0.000059015408] |
| 2 | [0.006517581052, 0.006517581053] |

## EC2.2 — Exact support polymers with a legal common scalar

For the same actual slab define

```
Z4(J)= integral_(S^3) exp(J u_0) du,
f_e^h(u_x,u_y)=exp(J_e epsilon_e(h) u_x^T R_e u_y)/Z4(J_e)-1.
```

For every fixed neighbor, `integral f_e^h du_x=0`. Therefore a connected
nonempty edge support gamma has activity

`z_gamma(h;R)=integral prod_(e in gamma) f_e^h prod_(x in V_gamma) du_x`,

and this activity vanishes whenever gamma has a degree-one vertex.
Expansion into edge subsets and their connected components gives the
exact finite identity

```
Z_h(R) = [prod_e Z4(J_e)]
         sum_(families of vertex-disjoint connected supports gamma)
         prod_gamma z_gamma(h;R).
```

The prefactor is independent of R and of *every* center label, so it
really cancels from the relative twist scalar. This is not permission
to drop a general RG-generated scalar. Each nonzero support is a
2-core, meaning minimum degree at least two rather than a single
circuit; all repeated edge traversals of the wire expansion and all
generated mixed interactions are included inside its exact activity.

Let h,h' differ by one flat center cocycle t. If the restriction of t
to gamma is a graph coboundary, a spin center change at its vertices
proves `z_gamma(h)=z_gamma(h')`. A support can respond only if it
contains a cycle with odd t-holonomy. For the direction-3 seam on the
transverse torus this requires at least N3 edges. This statement is
valid with arbitrary true SO(4) transports; no positive trace argument
is used.

The exact support law repairs the collision error. The figure-eight is
a single support polymer and is never replaced by the product of its
two loop traces. An internal source or restriction can destroy the
zero-leaf identity, so it must be carried as an additional source
factor with its own support. An exterior source is harmless at this
conditional stage.

## Verification and next obstacle

`checks.py` evaluates the figure-eight coefficient independently by
exact monomial integration over all component choices, compares it
with the trace formula, and checks the mixed signs and subtraction.
It also exhausts finite graph supports to check the 2-core/coboundary
criterion. These are finite algebraic checks, not production Monte
Carlo or a continuum claim.

The support activity can be signed. The finite expansion alone gives
neither a nonzero logarithm nor a useful relative denominator. EC3 pays
both with an explicit rooted cluster criterion and charges only
winding supports to the twist scalar.
