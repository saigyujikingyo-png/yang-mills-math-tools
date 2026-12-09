# IC4 — actual charged Wilson-face contraction is not uniform in boundary charge

Status: **PROVED-DRAFT**. The rational bounds produced by `checks.py` are **EXACT-FINITE-CERTIFICATE** evaluations of the displayed analytic inequality. They are not interval spectra of a four-dimensional lattice.

## Trigger and scope

The repository already has certified spectra for an isolated two-face theta graph, including an infinite-spin tail. Repeating that calculation would not advance the present gate. The new obstacle is different: a spatial block in the actual gauge theory carries exterior representation charges. A neutral local spectrum does not justify a local contraction uniform in those charges.

We keep an actual square's four kinetic link factors and its actual magnetic Wilson face, and let a boundary charge grow. Even after removing the trivial degeneracy of the external representation indices, its first two eigenvalues approach each other. The construction disproves a boundary-charge-uniform local-gap premise. It does not prove that the actual full Wilson law puts significant mass on these large charges; IC5 addresses their original-law truncation price.

Primary retrieval: Baricz, [Turán type inequalities for modified Bessel functions](https://doi.org/10.1017/S000497271000002X), Theorem 2.1 and its lower-bound proof; DLMF [10.32.15](https://dlmf.nist.gov/10.32.E15), the product integral; and Jarvis–Rudolph, [2407.01066v1](https://arxiv.org/html/2407.01066v1), section 2 and the projector calculation in section 4.2. The precise two-endpoint positive recoupling formula is **inherited** from `THETA-CERTIFICATE.md`, T1, and is not counted again. We give an independent positive-series proof of the only Bessel inequality needed below.

## Actual boundary-charge operator

Let two paths `A,B`, each of length two, run between opposite vertices `s,t` of an original square. Enforce Gauss invariance at the two intermediate vertices. At `s,t` fix an external highest weight `q=2L`, with `L` a positive integer, and contract the same normalized trivalent intertwiner at both ends. This defines the reduced boundary-charge **multiplicity** space; free external matrix indices and their automatic degeneracy are not counted as different eigenvectors.

Equivalently, a spectator representation line of weight `2L` may be used to write the boundary contractions. It is bookkeeping for the prescribed exterior representation, with no added kinetic factor or magnetic face. The physical inner product is the original four-link Haar inner product together with the invariant contraction of the external indices.

An orthonormal basis is indexed by

\[
n\ge0,\quad 0\le m\le2L,\quad p=2L-m,
\qquad a=n+m,\quad b=n+p,
\]

where `a,b` are the highest weights carried by the two internal paths. These are exactly the triangle and parity constraints for `a,b,2L`. The four original kinetic link factors yield

\[
K|n,m\rangle=k_{n,m}|n,m\rangle,
\qquad k_{n,m}=c_{n+m}(\beta)^2c_{n+2L-m}(\beta)^2. \tag{1}
\]

For the untwisted square let

\[
w=\tfrac12\operatorname{Re}\operatorname{Tr}(AB^{-1}),\quad
M=e^{\beta(w-1)/2},\quad T_L=MKM.
\]

The common shift by `-1` is scalar normalization. The complete infinite-label operator is retained. It is positive and compact. Its nonzero eigenvalues agree with those of

\[
H_L=K^{1/2}e^{\beta(R-I)}K^{1/2}, \tag{2}
\]

where `R` is the selfadjoint multiplication matrix of `w`. Order the reduced multiplicity eigenvalues as `lambda_0>=lambda_1>=...`.

The inherited T1 formula uses the unnormalized basis with

\[
D_{n,m,p}=(n+m+1)(n+p+1)(m+p+1).
\]

With `den=2(n+m+1)(n+p+1)`, its four stochastic coefficients are

\[
\begin{array}{c|c}
(n+1,m,p)&(n+1)(n+m+p+2)/\mathrm{den}\\
(n-1,m,p)&n(n+m+p+1)/\mathrm{den}\\
(n,m+1,p-1)&p(m+1)/\mathrm{den}\\
(n,m-1,p+1)&m(p+1)/\mathrm{den}.
\end{array} \tag{3}
\]

They preserve `m+p=2L`, sum to one, and obey detailed balance with weights `D`. The orthonormal matrix entry is the square root of the product of forward and reverse coefficients. Formula (3) comes from paired endpoint intertwiners; it is not an assertion that arbitrary Wilson spin-network matrices are entrywise positive. Since it represents multiplication by `w`, `-I<=R<=I` exactly.

## Theorem IC4.1 — a quantitative slow pair

Choose an integer `w_0>=1` with `L>2w_0`, and put

\[
D=2w_0-1,\qquad
\delta_{L,w_0}=\frac1{L-2w_0+2}+\frac3{2w_0^2+1},
\]

\[
C_{L,w_0,\beta}=\frac{2D^2}{L+2-D}+\frac{\beta^2}{L+2}.
\]

Whenever `beta delta<1`,

\[
\boxed{\frac{\lambda_1(T_L)}{\lambda_0(T_L)}
\ge e^{-C_{L,w_0,\beta}}(1-\beta\delta_{L,w_0}).} \tag{4}
\]

In particular, for each fixed `beta>0`, taking `w_0=floor(L^(1/4))` gives

\[
\lambda_1(T_L)/\lambda_0(T_L)\longrightarrow1
\qquad(L\longrightarrow\infty). \tag{5}
\]

This is a lower bound on the ratio for the complete infinite-representation operator, not a finite truncation with an unpaid tail.

### Step 1: exact location of the kinetic maximum

For positive beta the sequence `c_n` is strictly positive, decreasing and log-concave in `n`. For completeness write `x=beta/2` and expand the Bessel series. For integer `N>=1`, the coefficient of `x^(2N+2k)` in `I_N(2x)^2` is

\[
a_{N,k}=\frac{(2N+2k)!}{k!(2N+k)!(N+k)!^2}.
\]

The coefficient in `I_(N-1)(2x)I_(N+1)(2x)` is

\[
a_{N,k}\frac{N+k}{N+k+1}.
\]

These identities follow by expanding the two positive series and applying the elementary Vandermonde convolution to the factorial coefficients. Thus every coefficient in their difference is `a_(N,k)/(N+k+1)>0`. This proves strict discrete log-concavity. Moreover `c_1=I_2/I_1<1`, since it equals the mean of the fundamental half trace under the positive single-link Wilson density. Decreasing consecutive ratios then give monotonicity for all `n`.

At fixed `n`, log-concavity makes `c_(n+m)c_(n+2L-m)` maximal at `m=L`; monotonicity makes the resulting value decrease with `n`. Therefore

\[
\|K\|=k_{\max}=c_L(\beta)^4. \tag{6}
\]

Because `e^(beta(R-I))<=I`, (2) gives `lambda_0(T_L)<=k_max`.

### Step 2: two magnetic near-maximizers

On `n=0`, consecutive orthonormal matrix entries from (3) are

\[
r_m=\frac12\sqrt{\frac{p(m+1)}{(p+1)(m+2)}},\qquad p=2L-m. \tag{7}
\]

If `|m-L|<=D`, both factors inside the square root are at least `1-1/(L-2w_0+2)` whenever the consecutive pair is used. Hence

\[
r_m\ge\tfrac12\left(1-\frac1{L-2w_0+2}\right). \tag{8}
\]

Place a tent on each of the disjoint intervals

\[
\{L-2w_0+1,\ldots,L-1\},\qquad
\{L+1,\ldots,L+2w_0-1\}.
\]

On a length `2w_0-1` interval its coefficients are

\[
t_j=\min(j,2w_0-j),\qquad j=1,\ldots,2w_0-1.
\]

Their norm and nearest-neighbor overlap are exactly

\[
S=\sum_jt_j^2=\frac{w_0(2w_0^2+1)}3,
\quad \sum_jt_jt_{j+1}=S-w_0.
\]

There are no direct `R` matrix elements between the two intervals. Therefore on the two-dimensional span `F` of their `n=0` vectors, including arbitrary complex linear combinations,

\[
\langle\phi,R\phi\rangle\ge(1-\delta_{L,w_0})\|\phi\|^2. \tag{9}
\]

Matrix elements into `n=1` do not enter this quadratic form; they are not deleted from `R`. Spectral calculus gives `e^(beta(R-I))>=I+beta(R-I)` on the **whole** infinite space. Thus

\[
\langle\phi,e^{\beta(R-I)}\phi\rangle
\ge(1-\beta\delta_{L,w_0})\|\phi\|^2,
\quad \phi\in F. \tag{10}
\]

### Step 3: the kinetic weight stays comparable on the tents

The positive Bessel series can be written

\[
c_n(\beta)=\frac{(\beta/2)^{n+1}}{(n+1)!I_1(\beta)}S_n,
\quad 1\le S_n\le\exp\left(\frac{\beta^2}{4(n+2)}\right). \tag{11}
\]

The upper bound follows by replacing each product `(n+2)...(n+k+1)` by `(n+2)^k` in the positive series. For `0<=d<=D`,

\[
\frac{(L+1)!^2}{(L+d+1)!(L-d+1)!}
=\prod_{t=0}^{d-1}\frac{L+1-t}{L+2+t}
\ge\exp\left(-\frac{d^2}{L+2-d}\right). \tag{12}
\]

Indeed `log(1-z)>=-z/(1-z)` and `sum_(t=0)^(d-1)(2t+1)=d^2`. Equations (11)–(12) imply

\[
\frac{k_{0,L+d}}{k_{\max}}\ge
\exp\left(-\frac{2d^2}{L+2-d}-\frac{\beta^2}{L+2}\right)
\ge e^{-C_{L,w_0,\beta}}, \tag{13}
\]

also for negative `d`, by symmetry.

### Step 4: complete-operator min–max

Use the two-dimensional test subspace `K^(-1/2) F`, which is well defined because these vectors have finite support and all `k_(n,m)>0`. If `f=K^(-1/2) phi`, (10) gives

\[
\frac{\langle f,H_Lf\rangle}{\|f\|^2}
\ge k_{\max}e^{-C}(1-\beta\delta).
\]

The min–max principle lower-bounds `lambda_1` by this number. Divide by the upper bound (6) for `lambda_0` to obtain (4). For `w_0=floor(L^(1/4))`, both `C` and `delta` tend to zero at fixed beta. ∎

## Rational executable certificate and interpretation

For rational beta, if `C<1` and `beta delta<1`, the weaker bound

\[
\lambda_1/\lambda_0\ge(1-C)(1-\beta\delta) \tag{14}
\]

is a rational number, since `e^(-C)>=1-C`. The checker evaluates (14) exactly without any Bessel evaluation or finite-spectrum diagonalization. It also checks the recoupling stochastic identities, detailed balance, Vandermonde coefficients and tent identities independently on finite instances. These are evidence for the derivation, not a replacement for its infinite-label proof.

This four-edge boundary block is **not** a four-dimensional Wilson lattice, a full connected-strip transfer, or an actual exterior conditional law with arbitrary crossing magnetic faces. No faces of the stated square are deleted. Using its spectrum inside a larger lattice still requires the original coupled bulk law and its source weights. The result shows that a proof uniform over all boundary charges cannot infer a local gap solely from neutral isolated-face spectra. It makes no assertion that these charges are typical, no claim of slow full-Wilson dynamics, and no continuum mass-gap claim. The same sort of boundary current allocation can also cause abelian local slow channels; (5) is not advertised as a confinement-specific phenomenon.
