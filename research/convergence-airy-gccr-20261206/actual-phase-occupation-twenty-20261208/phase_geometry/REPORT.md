# PG — Actual conditional rotor geometry and the length of a signed cycle

2026-12-08. Baseline: 10e058e3b34d2b09ab4b1ede226e79eb94182a45.
All mathematical deductions are PROVED-DRAFT under the displayed hypotheses.
The constructed parity is a genuine endpoint-lift parity of an original Wilson
conditional. It is **not identified with the global target magnetic label m**.
The engineered exterior is not asserted typical; its actual price is addressed
in PG5. No physical mass-gap conclusion follows from a conditional example.

## PG1. An exact original four-dimensional conditional, including both caps

Incoming ETD30B H5 gives the isolated Wilson-chain spectrum but leaves its
four-dimensional side-action admission open. We construct one admitted
conditional explicitly. The source mechanism is Luescher--Weisz,
hep-lat/0108014v1, Sections 3.2--3.3, equations (3.6)--(3.9): all action factors
involving an integrated variable belong in its normalized sublattice law.
Their conditional normalization is used; their confinement discussion is not
imported as a theorem.

### Geometry and external assignment

Work on an untwisted four-torus, with N2>=4, N0>=w+3 and N1,N3 multiples of
four. Let Lambda be any set of transverse centers (x1,x3) on the spacing-four
mesh; M=|Lambda|. At x2=0 retain as variables exactly the direction-2 links

    u_(j,t)=U2(t,x1_j,0,x3_j),  t=0,...,w, j in Lambda.

Freeze all other links. All frozen links in directions 0,1,3 are I. Frozen
U2 links not specified below are I. For each retained link the four transverse
staples are precisely the U2 links at transverse offsets +1,-1,+3,-3, since
all transverse transporters are I. Distinct spacing-four center stencils do
not conflict.

At an interior time 1<=t<=w-1 set these four neighbors to I,-I,I,-I. Their
vector sum is zero. At each endpoint time t=0,w set them to

    I, -I, v_plus, v_minus,
    v_plus=(-1/2,1/2,1/2,1/2),
    v_minus=(-1/2,-1/2,-1/2,-1/2).

All six displayed quaternions are exact units, and the four-neighbor sum is
-I. The single outside temporal neighbor at each endpoint is I, so its fifth
external staple cancels this sum. This pays the two caps; omitting that
outside temporal face would produce a different conditional.

Every original face with two retained links is a temporal (0,2) face between
successive t in the same line. Every other affected face contains precisely
one retained link. There are w shared faces and 4w+6 one-variable faces per
line, hence exactly 5w+6 distinct affected faces. No original action factor is
deleted. The complete variable-dependent action is therefore

\[
 S_z(u)=\beta\sum_{j=1}^M\sum_{t=0}^{w-1}
                  u_{j,t}\cdot u_{j,t+1}.                 \tag{PG1.1}
\]

All other original plaquettes contribute a frozen scalar. A source independent
of these retained links is also a frozen scalar. This is an exact conditional
of the original isotropic Wilson action, although the exterior is engineered.

### Exact chain law and global endpoint quotient

Put p_beta(g)=exp(beta Re g)/F0(beta), F0(beta)=2 I1(beta)/beta, and
k_n=p_beta^{*n}. Probability Haar and the changes of variables
u_j=u_(j,0), g_(j,t)=u_(j,t)^(-1)u_(j,t+1) give independent Haar starting
variables and independent increments with density p_beta. The conditional
partition scalar of PG1.1 is exactly F0(beta)^(Mw). The endpoint pair has
Haar marginals on G=SU(2)^M and joint density

\[
 K_w(x,y)=\prod_{j=1}^M k_w(x_j^{-1}y_j).                 \tag{PG1.2}
\]

Project both endpoints by the single **global** center action x~-x on G,
not by independent coordinate signs. Let pi be pushed-forward probability
Haar, choose measurable lifts, and let eta be the product of the two global
lift signs. Simultaneous central invariance makes each global lift unbiased.
The exact projected even and signed pair densities are

\[
 Q_w(x,y)=\tfrac12[K_w(x,y)+K_w(x,-y)],\qquad
 T_w(x,y)=\tfrac12[K_w(x,y)-K_w(x,-y)].                  \tag{PG1.3}
\]

In particular T_w=Q_w E[eta|x,y] is an actual conditional parity channel of
this Wilson conditional, with its actual Haar quotient marginals. No new
independent sign prior is inserted. This local lift parity is not the original
magnetic twist m.

The dimension-n Fourier eigenvalue of one SU(2) step is

\[
 a_n(\beta)=I_n(\beta)/I_1(\beta),\quad a_1=1.
\]

The complete central expansion is k_w(g)=sum_(n>=1) n a_n^w chi_n(g).
The coefficients decrease in n, as follows from the scalar-coordinate Bessel
integral and monotonic reweighting by powers of 1-t^2 (the inherited H5 proof).
Hence on the global center-odd subspace of L2(G),

\[
 \boxed{\|T_w\|^2=a_2(\beta)^{2w},\qquad
 B=T_w^*T_w=T_{2w},\qquad D=Q_w^*Q_w=Q_{2w}.}          \tag{PG1.4}
\]

Every globally odd product representation has at least one even dimension
n>=2 and thus eigenvalue at most a2^w; one fundamental coordinate and all
other trivial coordinates attain it. The product-spectrum fact itself is
inherited from ETD30-WORD-FIBER DS1; the new return is its exact full-action,
cap-cancelled four-dimensional conditional realization.

The next obstacle is whether the actual ASR20 phase-cycle observable can
see this conditional spectral reserve, rather than merely its Fourier norm.

## PG2. A projective loop has positive actual phase occupation

Take M=1. Write k_n(c) for k_n(x^{-1}y), where c=x dot y, and put
b_n(c)=(k_n(c)-k_n(-c))/2 and q_n(c)=(k_n(c)+k_n(-c))/2.

### Signs without a low-spin truncation

Every k_n(c) is strictly increasing for beta>0 and n>=1. Here is a direct
reflection proof that retains the complete kernel. For two target vectors
t,t' with s dot t>s dot t', reflect u across the hyperplane normal to t-t'
and call this reflection R. It swaps t and t'. On H={u dot(t-t')>0}, for
strictly increasing f,g the difference of their spherical convolutions is

\[
 \int_H [f(s\cdot u)-f(s\cdot Ru)]
              [g(t\cdot u)-g(t'\cdot u)]\,du>0.          \tag{PG2.1}
\]

Both brackets are positive except on a null boundary. Probability Haar on
SU(2)=S3 is reflection invariant. Start with exp(beta c)/F0(beta), and apply
the identity inductively. Consequently sign b_n(c)=sign c away from c=0.
For the actual B=T_(2w), this is the projective sign of the shortest lifted
edge; the zero set has Haar measure zero.

### An explicit positive four-cycle event

Fix a lift y0=I. On one great circle select y1,y2,y3 at angles pi/4, pi/2,
3pi/4 from y0. Three consecutive dot products are positive and the closing
one is negative. Choose 0<r<pi/8 and constrain these three projective points
to radius-r balls about the selected points. All four absolute dot products
are at least c_r=cos(pi/4+2r)>0, and the sign product remains negative.
The pi probability of each projective ball is

\[
 v_r=\frac4\pi\int_0^r\sin^2\theta\,d\theta.
\]

The ASR20 four-cycle law is the product of its four D=Q_(2w) edge densities
divided by D^2(y0,y2)=Q_(4w)(y0,y2), relative to pi^3 at fixed y0.
Weighting by the four absolute phase factors |B|/D cancels these edge
densities exactly. Since Q_(4w)<=k_(4w)(1), the full, untruncated actual
conditional law satisfies the rowwise bound

\[
 \boxed{\kappa_4(y_0)\ge
       v_r^3\frac{b_{2w}(c_r)^4}{k_{4w}(1)}>0.}          \tag{PG2.2}
\]

The bound does not replace a cycle density by independent vertex samples;
the bridge denominator has been retained and bounded explicitly. Left
translation of SU(2) makes all root rows equivalent.

### Survival at a mesoscopic Wilson-chain scale

The fixed-order Bessel expansion in DLMF 10.40.1 gives
a_n=1-(n^2-1)/(2 beta)+O_n(beta^-2). The inherited ASR20 CR3 all-spin
Riccati estimate, specialized to staple magnitude beta, is

\[
 a_n(\beta)\le
   \left(\frac{\beta}{\beta+3/2}\right)^{n-1}.          \tag{PG2.3}
\]

For completeness, r_nu=I_(nu+1)/I_nu solves
r_nu'=1-r_nu^2-(2nu+1)r_nu/beta and starts below
u=beta/(beta+nu+1/2). At a first crossing the right side is negative while
u' is positive, which is impossible. Multiply the n-1 ratio bounds.

For beta>=1 and w/beta>=t0>0, a_n^w<=exp[-(3/5)t0(n-1)]. Since
|n chi_n|<=n^2, this is a summable dominating sequence for the entire
Peter--Weyl series. Fixed-order asymptotics followed by this tail bound prove,
uniformly in c and uniformly for w/beta in compact subsets of (0,infinity),

\[
 k_w(c)-H_{w/(2\beta)}(c)\longrightarrow0,\qquad
 H_t(c)=\sum_{n\ge1}n e^{-(n^2-1)t}\chi_n(c).          \tag{PG2.4}
\]

This is the probability-Haar Riemannian S3 heat kernel, not the subelliptic
operator discussed elsewhere in Baudoin--Bonnefont. Their Section 3.2 and
Lemma 3.3 identify precisely this series and its normalization. The radial
derivative argument of Alonso-Oran et al., Section 2, gives its monotonicity
in c. It is real analytic and nonconstant (its n=2 coefficient is nonzero),
so monotonicity is strict: equality at two distinct c would force constancy
on an interval and hence everywhere. Therefore

\[
 b_{2w}(c_r)\to\tfrac12[H_t(c_r)-H_t(-c_r)]>0,
 \quad k_{4w}(1)\to H_{2t}(1),\quad w/\beta\to t>0.
\]

Continuity and compactness give a strictly positive common lower bound in
PG2.2 when t0<=w/beta<=t1 and beta is sufficiently large. This is actual
conditional projective-loop occupation at a chain length proportional to
beta. It does not identify this auxiliary scale with physical Wilson time.

The remaining issue is whether the fixed four-cycle test survives when a
growing transverse slice contains many genuinely continuous retained lines.

## PG3. A fixed phase cycle misses a genuine actual conditional gap

The finite-product distinction mechanism is the affinity multiplication in
Shepp (1965), Section 2, together with the separating-coordinate argument
in Section 3. Only finite products are needed here; no infinite-product
singularity theorem or Gaussian approximation is invoked. The following
proof supplies the precise Wilson constants.

For two probability densities f,g write
H(f,g)=int sqrt(fg) and TV(f,g)=int |f-g|/2. Cauchy--Schwarz applied to
(sqrt(f)-sqrt(g))(sqrt(f)+sqrt(g)) gives

\[
 TV(f,g)\le\sqrt{1-H(f,g)^2},\qquad
 \int\min(f,g)\le H(f,g),\qquad
 H(f^{\otimes M},g^{\otimes M})=H(f,g)^M.              \tag{PG3.1}
\]

The last equality is exactly Fubini for nonnegative functions. For
f=k_(2w) and g(h)=f(-h), the bounded test Re h has respective means
mu=a2^(2w) and -mu. Thus TV(f,g)>=mu and
H(f,g)<=sqrt(1-a2^(4w)). Put F=f^tensor M and F^-(h)=F(-h).
The actual homogeneous row killing of PG1 is

\[
 \boxed{d=1-\int|B|\,d\pi
   =\int\min(F,F^-)\,d\mathrm{Haar}
   \le(1-a_2^{4w})^{M/2}.}                            \tag{PG3.2}
\]

Integration on the quotient equals Haar integration for the invariant
integrands above. The equality uses B=(F-F^-)/2 and the common density
normalization int F=int F^-=1; it contains no rare class denominator.

There is a second distinction effect in the actual cycle. Let A2(y) be
the expected product of its four absolute phase factors under the true
four-cycle bridge law. Direct integration of the signed product gives

\[
 \kappa_4(y)=\tfrac12[A_2(y)-J_2(y)],\qquad
 J_2(y)=\int\frac{B^2(y,z)^2}{D^2(y,z)}\,d\pi(z).
                                                               \tag{PG3.3}
\]

Here B^2 in the integrand denotes the composed kernel, and the following
outer square is its scalar square. The two independently conditioned
bridges each integrate to B^2, while the actual D^2 endpoint denominator
is retained. Since A2<=1,

\[
 \kappa_4\le\tfrac12(1-J_2).
\]

For this exact convolution conditional, B^2=T_(4w), D^2=Q_(4w). If
F2=k_(4w)^tensor M, then

\[
 1-J_2=\int\frac{2F_2F_2^-}{F_2+F_2^-}\,d\mathrm{Haar}
       \le2\int\min(F_2,F_2^-)\,d\mathrm{Haar}.
\]

Applying PG3.1 with the mean a2^(4w) gives

\[
 \boxed{\kappa_4\le(1-a_2^{8w})^{M/2}.}              \tag{PG3.4}
\]

At fixed beta,w both d and kappa4 therefore vanish exponentially with M,
although the exact signed-channel gap is

\[
 \boxed{1-\|T_w\|^2=1-a_2^{2w}>0,}                 \tag{PG3.5}
\]

independently of M. The same separation holds when w/beta stays in a
positive compact interval and beta tends to infinity: a2^(2w) tends to
exp(-3w/beta), bounded away from both zero and one. All root rows are
equivalent, so this is not a concentration failure confined to rare rows.

This is a false negative of a fixed-length sufficient certificate in an
actual, continuous, full-action four-dimensional conditional. It does not
contradict ASR20's sufficient four-cycle theorem. It proves that positive
one-line projective occupation cannot be tensorized at fixed cycle length.
The actual conditional spectrum can be useful while its four-cycle row
loss d+kappa4/8 is exponentially small in transverse size.

## PG4. Logarithmic cycle length repairs the actual occupation certificate

The source mechanisms are the actual endpoint normalization in
Fitzsimmons--Pitman--Yor, Proposition 1, equations (2.6)--(2.8), and the
length-weighted telescoping proof of Sinclair, Theorem 5. The following
signed cycle identity and its Wilson application are derived here. The
continuous-time bridge theorem is not needed as an additional assumption:
our finite collection of discrete bridge variables is defined by a density.

### General bridge-cycle theorem

Let D be a symmetric Markov density relative to pi, let B be a real
symmetric signed kernel with |B|<=D, and put C=|B|, d=1-C1. Assume
I-B has the usual signed energy identity

\[
 \mathcal E_B(f)=\langle f,(I-B)f\rangle
 =\int d|f|^2d\pi+	frac12\iint C(y,z)
        |f(y)-\sigma(y,z)f(z)|^2d\pi(y)d\pi(z),
 \quad \sigma=\operatorname{sign}B.                   \tag{PG4.1}
\]

This identity follows directly by expanding the square; in particular it
applies to the actual B=T* T and D=Q* Q of ASR20. For integer k>=2 define

\[
 d\nu_{2k}=\frac{\prod_{i=0}^{2k-1}D(y_i,y_{i+1})}
                       {D^k(y_0,y_k)}
                   \prod_{i=0}^{2k-1}d\pi(y_i),
 \quad y_{2k}=y_0.                                   \tag{PG4.2}
\]

Zero denominators are assigned zero on their null path support. Draw the
root and opposite endpoint with density D^k, then two independent k-step
bridges conditional on those endpoints. This proves normalization. Upon
integrating either bridge, its factor D^k cancels the denominator, leaving
a stationary k-step D-path on the other half. Therefore every one of the
2k edge marginals is exactly D(y,z)dpi(y)dpi(z).

Put a=C/D, and define the actual phase occupation

\[
 \kappa_{2k}(y_0)=\mathbb E_{\nu_{2k}}\left[
     \prod_i a_i\,\mathbf1_{\prod_i\sigma_i=-1}\mid y_0\right].
                                                               \tag{PG4.3}
\]

On a negative cycle the signed telescoping identity gives

\[
 2f(y_0)=\sum_{i=0}^{2k-1}
     \left(\prod_{j<i}\sigma_j\right)
     [f(y_i)-\sigma_i f(y_{i+1})].
\]

Cauchy--Schwarz contributes 2k/4. Each of the 2k edge marginals after
weighting by the negative-cycle amplitude is bounded by C dpi dpi, since
the cycle amplitude is at most the selected edge's a. Hence

\[
 \int\kappa_{2k}|f|^2d\pi
 \le k^2\iint C(y,z)|f(y)-\sigma(y,z)f(z)|^2d\pi^2.
\]

Combining with PG4.1 proves the complete row-loss inequality

\[
 \boxed{I-B\succeq M_{\ell_{2k}},\qquad
       \ell_{2k}=d+\frac{\kappa_{2k}}{2k^2}.}          \tag{PG4.4}
\]

It recovers ASR20's coefficient 1/8 at k=2. Also
0<=kappa_(2k)<=1-d by the first edge domination, so 0<=ell_(2k)<=1.
Thus the same actual-marginal bounded-source quantile mechanism can use
this row loss. No improvement in the probability of good rows is implicit
in the general inequality.

### What the signed cycle actually measures

Integrating each half of the cycle yields exactly

\[
 \begin{split}
 A_k(y)&=\int\frac{C^k(y,z)^2}{D^k(y,z)}d\pi(z),\\
 J_k(y)&=\int\frac{B^k(y,z)^2}{D^k(y,z)}d\pi(z),\\
 \kappa_{2k}(y)&=\tfrac12[A_k(y)-J_k(y)].
 \end{split}                                        \tag{PG4.5}
\]

Composition powers inside these formulas are kernels; their displayed
outer squares are scalar squares. The signed half-path integrals square
because B is symmetric. Since 1-prod a_i<=sum(1-a_i), the actual edge
marginals imply, with bars denoting pi averages,

\[
 \boxed{\overline\kappa_{2k}
    \ge\tfrac12(1-2k\overline d-\overline J_k).}       \tag{PG4.6}
\]

In general this is only an averaged statement. In the homogeneous actual
rotor conditional of PG1 every quantity is row independent, so it is a
rowwise lower bound. It keeps the signed return B^k, which is absent from
the old absolute-survival argument involving only C^k.

The same harmonic-overlap calculation as PG3 also gives
kappa_(2k)<=(1-a2^(4wk))^(M/2) for each fixed k in PG1. Thus the
dimension-dependent false negative applies to every fixed cycle length,
not just four; allowing k to grow is essential for the following repair.

### A concrete all-spin choice of k for the actual M-line conditional

Let q=beta/(beta+3/2) and define

\[
 k=\max\left(2,\left\lceil
       \frac{\log(64M)}{2w\log(1+3/(2\beta))}
                      \right\rceil\right).            \tag{PG4.7}
\]

Then z=q^(2wk)<=1/(64M). The complete representation sum in PG2.3 gives

\[
 e:=\|k_{2wk}-1\|_\infty
 \le\sum_{n\ge2}n^2z^{n-1}
 =\frac{1+z}{(1-z)^3}-1\le8z\le\frac1{8M}.          \tag{PG4.8}
\]

The inequality 8z holds for 0<=z<=1/8 by writing the middle expression as
z(4-3z+z^2)/(1-z)^3. In particular no high representation is discarded.
The product endpoint density Fk=k_(2wk)^tensor M lies between
(1-e)^M and (1+e)^M. Since B^k=T_(2wk), D^k=Q_(2wk),

\[
 \left|\frac{B^k}{D^k}\right|
 \le\tanh(M\operatorname{artanh}e)
 \le\tanh(8/63).
\]

Here artanh x<=x/(1-x^2) and e<=1/(8M) give the last constant. Since
D^k is Markov,

\[
 J_k\le j_*:=\tanh^2(8/63)<1/12.                     \tag{PG4.9}
\]

Let delta_*=(1-a2^(4w))^(M/2), the proved bound on the actual d. Whenever
the explicit finite-parameter condition 2k delta_*<=1/4 holds, PG4.6 gives

\[
 \boxed{\kappa_{2k}\ge(3/4-j_*)/2>1/3,\qquad
       \ell_{2k}\ge\frac1{6k^2}\quad\hbox{on every row}.}  \tag{PG4.10}
\]

For fixed beta,w this condition holds for all sufficiently large M.
Uniformly when w/beta lies in a fixed positive compact interval and beta
is sufficiently large, k=O(log M), delta_* decays exponentially in M, and
the same conclusion holds. The phase numerator is bounded below while
the certified row loss costs O((log M)^-2). In contrast, PG3 shows that the
fixed four-cycle numerator is exponentially small in M for this same law.

Thus an actual continuous Wilson conditional requires a cycle length that
can grow with transverse resolution for this particular certificate to
detect its gap. The exact norm in PG1 already gives a stronger gap; the
new result resolves the failure and repair of the phase-occupation test
itself, which is the interface intended for nonsolvable actual bands.
It does not prove that typical interacting Wilson exteriors satisfy these
homogeneous conditional identities.

## PG5. Positive-neighborhood admission, actual marginals, and its energy price

Barthe--Klartag (2020), Proposition 5, proves the bounded-oscillation
principle by a variational representation and upper/lower density bounds.
We use that mechanism for signed conditional channels, explicitly allowing
both endpoint marginals to change. Their log-concavity results are not
assumed for Wilson variables.

**Late-intake attribution:** after this stream's baseline, the shared
head 99cebc229306e1f5a07271cb5bf92b742d050fc4 supplied
`etd33-actual-source-regularity-20261208/root_regularities/REPORT.md`, R5.
Its full proof already treats positive relative-error stability of the
actual four-cycle, including both marginals and its bridge denominator.
The k=2 perturbation mechanism is concurrent overlapping work and counts
zero as a separate novelty here. PG5's counted return is the explicit
Omega=O(1/k) stable neighborhood for PG4's **growing** cycle, linked to
the original four-dimensional side/cap/source budget and its actual
positive probability price and rarity obstruction. No exclusive credit
for four-cycle stability is claimed.

### General signed conditional-variance comparison

Let P0 and P be laws of (X,Y,eta), eta in {-1,1}, and let
T_P f=E_P[eta f(Y)|X]. Suppose dP/dP0 is between positive a and b.
Conditional expectation is the L2 minimizer, so

\[
 \|f\|_{P_Y}^2-\|T_Pf\|_{P_X}^2
 =\inf_g E_P|\eta f(Y)-g(X)|^2.                       \tag{PG5.1}
\]

If the corresponding gap under P0 is g0, then the right side is at least
a g0 ||f||_(P0,Y)^2 >=(a/b)g0 ||f||_(P,Y)^2. Thus a full-path change of
weight e^V, with osc V<=Omega, gives after every required marginalization

\[
 \boxed{1-\|T_P\|^2\ge e^{-\Omega}(1-\|T_{P0}\|^2).} \tag{PG5.2}
\]

Marginalization preserves bounds on the Radon--Nikodym derivative. Formula
PG5.2 uses each law's own endpoint Hilbert norms and needs no independent
class prior. It does not by itself imply a four-cycle occupation bound,
as PG3 demonstrates.

### Direct stability of the longer actual phase occupation

For PG1 the reference endpoint marginals are pi0. Write q,t for the
actual unsigned and signed pair densities relative to pi0 times pi0,
and q0,t0 for their reference counterparts. A full-path log oscillation
Omega implies, after normalization and projection,

\[
 e^{-\Omega}q_0\le q\le e^{\Omega}q_0,\qquad
 |t-t_0|\le(e^{\Omega}-1)q_0,\qquad
 e^{-\Omega}\le p_X,p_Y\le e^{\Omega}.                \tag{PG5.3}
\]

Here pX,pY are the new marginal densities relative to pi0. Define
Nq(y,z)=int q(x,y)q(x,z)/pX(x) dpi0(x), and define Nt by replacing
both q's by t's. The true D=Q*Q and B=T*T densities relative to P_Y are
Nq/(pY(y)pY(z)) and Nt/(pY(y)pY(z)). Consequently

\[
 e^{-3\Omega}D_0\le N_q\le e^{3\Omega}D_0,\qquad
 |N_t-B_0|\le(e^{3\Omega}-1)D_0.                      \tag{PG5.4}
\]

For the second bound, put u=e^Omega-1. The product error contributes
e^Omega(2u+u^2), and changing 1/pX contributes u; their sum is
e^(3Omega)-1. It follows, for the phase ratios r=B/D and r0=B0/D0,

\[
 |r-r_0|\le\Delta(\Omega):=
           2e^{3\Omega}(e^{3\Omega}-1).               \tag{PG5.5}
\]

The true D transition density relative to pi0 is Nq(y,z)/pY(y), so it
lies between e^(-4Omega)D0 and e^(4Omega)D0. At a fixed root, construct
nu_(2k) as two forward k-step bridges from that root to their common
opposite endpoint, with that endpoint drawn from the true k-step law.
Comparison of its 2k transition factors and its one k-step denominator
gives the normalized root-conditional density comparison

\[
 e^{-12k\Omega}\le
      d\nu_{2k,P}^{\,y}/d\nu_{2k,0}^{\,y}
      \le e^{12k\Omega}.                             \tag{PG5.6}
\]

This argument uses actual transition probabilities, avoiding an illicit
replacement of P_Y by pi0 in the bridge normalization. The function
W(r1,...,r_(2k))=(prod |ri|-prod ri)/2 is nonnegative and is Lipschitz
with constant one in the sum norm on [-1,1]^(2k). Therefore

\[
 \boxed{\kappa_{2k,P}(y)\ge
       e^{-12k\Omega}\kappa_{2k,0}(y)-2k\Delta(\Omega).} \tag{PG5.7}
\]

In particular, for the finite parameters of PG4.10, if
Omega<=1/(400k), then kappa_(2k,P)>=1/4 on every row, and

\[
 \boxed{\ell_{2k,P}\ge1/(8k^2).}                      \tag{PG5.8}
\]

To check constants, for 0<=Omega<=1/12 use e^(3Omega)<=4/3 and
e^(3Omega)-1<=4Omega, so Delta<=12Omega. Thus PG5.7 is at least
(1-12kOmega)/3-24kOmega >=97/300-3/50=79/300>1/4.
This proves phase occupation itself on an open neighborhood, not merely
continuity of an already known spectral norm.

### All original side and cap perturbations are included

Let R* be the frozen links that occur in any affected face of PG1, and
let L=|R*|. Counting frozen link occurrences, not discarding repeated
occurrences, gives

\[
 L\le M[3(4w+6)+2w]=M(14w+18)=:L_*.
\]

Let E_epsilon require each such link to lie within geodesic epsilon of
its engineered value. Products and inverses in SU(2) are Lipschitz for
the bi-invariant geodesic metric; Re is one-Lipschitz. For arbitrary
values of every retained link, all affected plaquettes therefore satisfy

\[
 |S_z(u)-S_{z0}(u)|\le\beta L_*\epsilon=:\Lambda.
\]

An admitted strictly positive source whose log oscillation over the
retained variables is at most Omega_src adds that amount. Hence the
entire raw conditional, before any interior integration, has

\[
 \Omega\le2\beta L_*\epsilon+\Omega_{\rm src}.        \tag{PG5.9}
\]

For the source-free law choose
epsilon<=1/(800 k beta L*). Equations PG5.7--PG5.9 prove an actual
positive-neighborhood phase certificate with all side faces, both end
caps, and all changed marginals paid. A general source is not free:
its displayed oscillation must fit the same 1/(400k) budget.

### Actual probability is positive, but the cancellation event is rare

First work conditionally in the untwisted sector h=0. A specified set of
L links meets at most 6L original plaquettes. The full conditional action
range when these L links are varied is at most 12 beta L. Thus, even
after conditioning on every other original link, its density relative
to product Haar is at least exp(-12 beta L). A radius-epsilon SU(2) cap
has Haar mass at least epsilon^3/(6pi) for 0<epsilon<=1. Averaging the
remaining variables gives the fully paid finite-energy lower bound

\[
 \boxed{\mu(E_\epsilon\mid h=0)\ge
    e^{-12\beta L}\left(\frac{\epsilon^3}{6\pi}\right)^L>0.}
                                                               \tag{PG5.10}
\]

In a pooled law the corresponding joint lower bound is the displayed
right side times the **actual posterior** mu(h=0), not the original prior
weight. No equality between these two weights is asserted. For finite
volume, finite beta, and positive prior on zero, that posterior is
positive. It can be left in the exact bound rather than silently paid by
a rare-sector normalization.

There is also an invariant obstruction to typicality. Suppose w>=2,
put K=M(w-1), and let S contain the four transverse faces at each
interior retained link. These are 4K distinct original faces. At the
engineered exterior their four staple sum is zero; in E_epsilon it has
norm at most 12epsilon. For every choice of the retained variables,

\[
 \sum_{p\in S}(1-\operatorname{Re}U_p)
       \ge4K(1-3\epsilon).                           \tag{PG5.11}
\]

Thus cancellation forces a genuine original plaquette energy cost. This
statement also holds on the gauge saturation of the event, since the
left side is gauge invariant. It is not a raw-coordinate locking effect.

For the source-free corrected common law, invoke exactly ASR20 AT2.4:
E delta_p<=C*/beta, with its explicit C*=2F_beta(1/2), zero-containing
constant sector prior, translation covariance, and finite-size terms.
On E_epsilon intersect {h=0}, corrected and raw deficits coincide.
Markov's inequality, with no reflection positivity, gives

\[
 \boxed{\mu(E_\epsilon,h=0)
       \le\frac{C_*}{\beta(1-3\epsilon)}.}            \tag{PG5.12}
\]

In the AT2 refinement scope where C*=O(1), this tends to zero. There is
an optional stronger bound in the **restricted** incoming ETD30B R2
scope: dyadic periods at least four, uniform prior on a coordinate
subgroup of twists, and no source. Its newly proved whole-set moment
adapter R2.12, not the old unaudited AT3 constants, is

\[
 E\exp\left(\frac{t_4\beta}{K_4}\sum_{p\in F}\delta_p\right)
 \le\mathfrak M_{\beta,V}^{|F|/K_4},
 \quad t_4=1/32,\quad K_4=1536.
\]

Using F=S and PG5.11 yields

\[
 \boxed{\mu(E_\epsilon,h=0)\le
  \exp\left\{\frac{4K}{1536}
       [\log\mathfrak M_{\beta,V}
                       -\tfrac\beta{32}(1-3\epsilon)]\right\}.}
                                                               \tag{PG5.13}
\]

For epsilon<=1/12 and log mathfrakM<=beta/128 this is at most
exp(-beta K/24576). The latter hypothesis holds eventually on the
restricted refinement paths where mathfrakM is uniformly bounded.
This uses the precise newly supplied R2 coefficient and inherits its
stated proof status; it is not an outside independent audit of R2.

PG5 therefore proves actual phase occupation on an explicitly stable
positive-measure set, and simultaneously proves that this engineered
set is too rare to settle typical phase-row occupation. The local
endpoint parity has still not been matched to the global magnetic class.

### Abelian mechanism control

The global-center quotient, finite-product distinguishability, normalized
bridge-cycle identity, and longer-cycle repair are not intrinsically
non-Abelian mechanisms. They can also be formulated for a continuous U(1)
rotor with its antipodal center action, using its complete Fourier tail.
The probability and bridge proofs do not require noncommutativity. This
is a mechanism-level Abelian control: we have not supplied a second set
of U(1) constants or performed U(1) quadratures in this packet. The
reported continuous numerical checks are SU(2) only. These results
therefore cannot by themselves be evidence of non-Abelian-specific
confinement or distinguish SU(2) Yang--Mills from an Abelian theory.

## Final gate status and next mathematical target

**PROVED-DRAFT:** exact cap-paid continuous Wilson conditionals;
one-line mesoscopic projective-loop occupation; a transverse-dimensional
false negative for every fixed short cycle; logarithmic-cycle repair
with an explicit all-row certificate; stability with recomputed actual
marginals and a finite actual exterior price.

**OPEN:** show that a useful fraction of the *ordinary actual Wilson
exteriors* has a signed endpoint-mixing return Jk small while the
cycle's accumulated amplitude loss stays controlled, with k allowed to
grow with the transverse resolution. Formula PG4.6 alone supplies only
an average outside homogeneous controls; obtaining row occupation is a
separate task. Physical target-class compatibility, source coverage,
complete physical-spectrum matching, and the continuum mass gap remain
open. Five linked research returns are recorded; checks and reviews add
zero to that count.
