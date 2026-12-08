# CD — Signed powers, actual conditional locks, and gauge erasure

Date: 2026-12-08. Base: afbccabc773be13c5164844eda5b67dc888bc015.
Gate: P1-ACTUAL-SIGNED-CYCLE-SOURCE-ADMISSION.
All new analytic statements below are **PROVED-DRAFT**, with their displayed
hypotheses. The physical target remains OPEN.

The chain has five distinct returns. CD1 and CD2 improve the actual signed
bridge certificate. CD3–CD5 audit what that certificate can say about the
ordinary Wilson conditional and the original magnetic label. They do not
identify endpoint lift parity with that label.

## CD1. Compose with signs first, then take an operator root

### Inherited contract and concrete failure

Let T be the actual signed conditional operator between two endpoint
probability spaces. Let Q be its actual positive conditional operator, using
the same endpoint marginals and all original hidden-class masses. Assume
|T(x,y)|<=Q(x,y) as kernels. On the right endpoint space L2(pi), set

\[
 B=T^*T,\qquad D=Q^*Q.
\]

Then 0<=B<=I as operators, D is a selfadjoint Markov kernel, and
|B(y,z)|<=D(y,z). Finite Wilson blocks with positive Haar weights satisfy the
kernel contract. All powers below compose using this same actual pi.

APO20 PG4 supplies
I-B >= M_(d+kappa_(2k)/(2k^2)), with actual 2k-cycle bridge normalization.
Its k^-2 loss becomes expensive when k grows with transverse resolution.
ETD31B RR1 instead dominates |B^k| by |B|^k before bounding survival; that
forgets precisely the cancellation sought here.

For an integer k>=1 define

\[
 c_k(y)=\int |B^k(y,z)|\,d\pi(z),\qquad
 J_k(y)=\int \frac{|B^k(y,z)|^2}{D^k(y,z)}\,d\pi(z).
 \tag{CD1.1}
\]

The power is taken BEFORE the absolute value. A ratio 0/0 is zero:
|B^k|<=D^k ensures no nonzero numerator on a zero-denominator set.
Consequently 0<=c_k,J_k<=1.

### The new complete-source inequality

\[
 \boxed{\quad
 I-T^*T\succeq M_{\,1-c_k^{1/k}}
 \succeq M_{\,1-J_k^{1/(2k)}} .
 \quad}
 \tag{CD1.2}
\]

This is an operator order statement for every L2 source on the actual
endpoint law. It is not limited to bounded markers or a finite frame.

**Proof.** A symmetric kernel H obeys

\[
 \operatorname{Re}\langle f,Hf\rangle
 \le\iint |H(y,z)|\,|f(y)|\,|f(z)|\,d\pi^2
 \le\int\!\left(\int|H(y,z)|d\pi(z)\right)|f(y)|^2d\pi(y).
\]

Apply this to the positive operator H=B^k. Thus 0<=B^k<=M_(c_k).
The Löwner–Heinz inequality, with exponent 1/k, gives
B<=M_(c_k^(1/k)). Its use is legitimate in the actual Hilbert space:
B is positive and bounded, as is the multiplication operator. For k=1
this is just the preceding Schur bound.

For clarity, the needed fractional-power monotonicity follows directly
from

\[
 t^\alpha=\frac{\sin(\pi\alpha)}{\pi}
 \int_0^\infty \frac{t}{t+r}r^{\alpha-1}\,dr,\quad 0<\alpha<1.
\]

If 0<=A<=C, inverse order gives
A(A+rI)^(-1)<=C(C+rI)^(-1). Integrating gives A^alpha<=C^alpha;
zero spectra follow by adding epsilon I and taking the limit.
The primary source read is Moslehian–Najafi, arXiv:1207.2864v1,
Introduction, equations (1.2)–(1.3), and the inverse-order argument;
we do not use their stronger strict inequality.

Finally Cauchy–Schwarz with the probability row D^k(y,z)dpi(z) gives
c_k(y)^2<=J_k(y). Subtract the resulting multiplication bounds from I.
This proves (CD1.2). QED.

### Why this is a substantive improvement, and its limits

One may also first prove B^(2k)<=M_(D^k J_k) by rowwise
Cauchy–Schwarz and then take a root. That was the first attempted return;
it is correct but weaker than (CD1.2), which needs no extra D^k smoothing.
The refinement is part of CD1, not another event.

The signed sum in B^k is essential. Replacing it with |B|^k recovers a
survival certificate that can miss phase cancellation. In a finite
strictly positive pair-law example the checker records c_k strictly
smaller than |B|^k 1. Neither c_k nor J_k has been bounded in the target
physical Wilson geometry by (CD1.2) alone.

A probabilistic lower bound on 1-c_k^(1/k) still needs the previously paid
ETD33 source-concentration/tail interface to cover arbitrary sources.
No average-good-row estimate is silently promoted to an essential infimum.
All reference/operator powers here are replica-composition powers; k is
not asserted to be physical Euclidean time.

## CD2. The actual rotor bridge certificate can be uniform in transverse size

### New obstacle after CD1

Substituting only PG4's J_k<=j_*<1 into (CD1.2) still gives a reserve of
order 1/log M when k=O(log M). The exact rotor spectrum has a positive
gap independent of M. The missing information is the entire signed
numerator's L2 spectrum, not a stronger fixed constant j_*.

We retain the exact PG1 conditional in APO20: M spacing-four direction-2
link lines of length w in the original four-dimensional periodic lattice;
all affected 5w+6 plaquettes per line are retained. Its engineered
transverse staples and endpoint caps cancel exactly. Its complete
conditional action is

\[
 \beta\sum_{j=1}^{M}\sum_{t=0}^{w-1}u_{j,t}\cdot u_{j,t+1}.
\]

Both endpoints are quotiented by one global center action on SU(2)^M.
The actual endpoint-lift parity channel has B=T_(2w), D=Q_(2w),
and hence B^k=T_(2wk), D^k=Q_(2wk). These facts and the original
full-action realization are inherited, not newly counted.

Put

\[
 q=\frac{\beta}{\beta+3/2},\qquad
 k=\max\left\{1,
 \left\lceil\frac{\log(32M)}{2w\log(1/q)}\right\rceil\right\},
 \qquad z=q^{2wk}.
 \tag{CD2.1}
\]

Then the new certificate is

\[
 \boxed{\quad
 I-T_w^*T_w\succeq (1-q^w)I .
 \quad}
 \tag{CD2.2}
\]

The exact norm remains the stronger inherited
1-||T_w||^2=1-[I2(beta)/I1(beta)]^(2w). The new content is that the
same actual long-bridge J_k certificate itself now sees a uniform gap;
it no longer loses a power of log M.

### All representations, exact global parity, actual denominator

Let a_n=I_n(beta)/I_1(beta), with dimension index n>=1.
The inherited Riccati bound a_n<=q^(n-1) retains all spins. It follows
from R_nu'=1-R_nu^2-(2nu+1)R_nu/beta and the comparison
R_nu<beta/(beta+nu+1/2); multiplying nu=1,...,n-1 proves the claim.
DLMF 10.32.2 and 10.40.1 were reopened for the normalization and
fixed-order check; those asymptotics are not used in the infinite tail.

The continuous one-line kernel f=k_(2wk) has

\[
 f(g)=\sum_{n\ge1} n a_n^{2wk}\chi_n(g),\qquad
 e:=\|f-1\|_\infty
 \le\sum_{n\ge2}n^2 z^{n-1}
 =\frac{1+z}{(1-z)^3}-1\le8z .
 \tag{CD2.3}
\]

The last inequality holds for z<=1/8. Here z<=1/(32M), so
Me<=1/4. If F(g)=product_j f(g_j) and F^-(g)=F(-g), then

\[
 D^k=\tfrac12(F+F^-)\ge(1-e)^M\ge1-Me\ge3/4.
 \tag{CD2.4}
\]

This is a lower bound for the ACTUAL D^k bridge denominator.

The Haar character orthogonality is also elementary in this normalization:
chi_n(cos theta)=sin(n theta)/sin theta and the trace Haar weight is
(2/pi)sin^2 theta dtheta, so the scalar product is delta_(nm).
Thus no representation multiplicity can be omitted. Define

\[
 A=\sum_{n\ge1}n^2a_n^{4wk},\qquad
 C=\sum_{n\ge1}(-1)^{n-1}n^2a_n^{4wk},\qquad
 E=\sum_{\substack{n\ge1\\n\ {\rm even}}}n^2a_n^{4wk}.
\]

The single GLOBAL odd parity projection gives exactly

\[
 \int |B^k|^2d{\rm Haar}^{M}
 =\tfrac12(A^M-C^M).
 \tag{CD2.5}
\]

It is not the product of M separately odd projections. Since
A-C=2E, A>=C>0, and both A-1 and E are at most 8z^2,

\[
 \tfrac12(A^M-C^M)
 \le M E A^{M-1}
 \le8M z^2 e^{8Mz^2}.
 \tag{CD2.6}
\]

Our z bound gives 8Mz^2<=1/(128M)<=1/128. Combining (CD2.4) and
(CD2.6), and using the coarser denominator 1/2 for a simple constant,

\[
 \boxed{J_k\le32M q^{4wk}.}
 \tag{CD2.7}
\]

All root rows are equivalent in this homogeneous quotient. Taking the
2k-th root, the choice (CD2.1) gives

\[
 J_k^{1/(2k)}
 \le (32M)^{1/(2k)}q^{2w}\le q^w.
\]

Insert this in CD1. This proves (CD2.2).

For beta=32, w=8, M=1024, k=15. The conservative reserve 1-q^w is
about 0.30682743; the exact conditional gap is about 0.53317498.
The direct numerical value of (CD2.7) is below 9.25e-6.
These are analytic formula evaluations, not Gibbs samples.

Uniformly for w/beta in a fixed positive compact interval,
1-q^w stays positive as beta grows. No typical Wilson exterior claim
or magnetic-label identification follows: the free-side-field geometry
is still the engineered PG1 conditional. This unresolved admission
obstacle triggers CD3.

## CD3. Restore ordinary coherent side staples: long chains can still lock

### Exact original plaquette accounting

Use the same separated line geometry as PG1, but freeze EVERY other
original link to I in the untwisted sector. There are w shared temporal
faces and 4w+6 one-variable faces per line, with no cross-line face.
The exact variable-dependent action is

\[
 S_{\rm flat}
 =\beta\sum_{j,t<w}u_{j,t}\cdot u_{j,t+1}
 +4\beta\sum_{j}\sum_{t=1}^{w-1}\operatorname{Re}u_{j,t}
 +5\beta\sum_j(\operatorname{Re}u_{j,0}
                         +\operatorname{Re}u_{j,w}).
 \tag{CD3.1}
\]

The two endpoint caps are part of the five exterior staples, and are
not dropped. This is an original four-dimensional Wilson conditional,
not a rotor with an added artificial pin potential.

The primary source read, Lüscher–Weisz hep-lat/0108014v1,
Section 3.2, equations (3.6)–(3.9), explains why every factor touching an
integrated link and the sublattice normalization must be retained.
Our action and constants are a direct SU(2) calculation, not a result
imported from that SU(3) simulation paper.

Choose a fixed measurable section of SU(2)^M/{global +/-} by the sign
of Re u_1 (the null zero set is immaterial). Let sigma_X,sigma_Y be
the two lift signs and eta=sigma_X sigma_Y. Define the actual signed
conditional endpoint operator T_eta with its true projected marginals.

For either selected endpoint link, conditional on its neighbor and every
other variable,

\[
 p_H(u)=e^{H\cdot u}/F_0(h),\qquad
 H=\beta(5e_0+v),\quad 4\beta\le h\le6\beta,\quad |H_\perp|\le\beta.
 \tag{CD3.2}
\]

For h>=1, normalized S3 Haar and a geodesic cap of radius h^(-1/2)
give the explicit lower bound

\[
 F_0(h)\ge c_* e^h h^{-3/2},\qquad
 c_*=\frac{8e^{-1/2}}{3\pi^3}.
 \tag{CD3.3}
\]

Indeed sin theta>=2theta/pi and cos theta>=1-theta^2/2 on the cap.
On u_0<=0 the exponent is at most |H_perp|<=beta, and that hemisphere
has Haar mass 1/2. Therefore, for beta>=1,

\[
 P(u_0<0\mid{\rm complement})
 \le p_\beta:=
 \min\left\{1,\frac{(6\beta)^{3/2}}{2c_*}e^{-3\beta}\right\}.
 \tag{CD3.4}
\]

The bound is uniform in the neighbor, width and all other retained
variables. Taking the true conditional expectation and a union bound,

\[
 \boxed{\quad
 \|T_\eta\|\ge E\eta\ge1-4p_\beta,\qquad
 1-\|T_\eta\|^2\le8p_\beta .
 \quad}
 \tag{CD3.5}
\]

The second inequality uses 1-x^2<=2(1-x), 0<=x<=1.
If the first displayed lower bound is negative it is simply uninformative;
the second remains valid. In the variational norm bound both endpoint
constant functions have actual L2 norm one.

Thus a chain as long as desired need not produce the free endpoint lift
mixing of CD2. This does not refute any physical magnetic contraction:
eta is an auxiliary endpoint-lift sign, and this is a specified frozen
exterior. Its probability-zero specification triggers the actual-law
question in CD4.

## CD4. A true Wilson outer-law obstruction for frozen endpoint lift channels

### General conditional geometry and section covariance

Let U_X and U_Y be endpoint arrays with the same single global center
quotient used above. Retain one distinguished raw link e_X in X and
e_Y in Y. Suppose each lies in an original plaquette p_X,p_Y whose
other three links belong to the frozen exterior z. The exterior may
also retain all original twist labels. No independence between z and
the endpoint arrays is assumed.

Write the two corrected plaquette traces as

\[
 W_{p_X}=u_X\cdot v_X(z),\qquad
 W_{p_Y}=u_Y\cdot v_Y(z),\qquad
 \delta_p=1-W_p .
\]

The staple v includes the prescribed central face correction. It is
gauge covariant at the two endpoints of the raw link. For each z choose
the endpoint sections using sign(u_X dot v_X(z)) and
sign(u_Y dot v_Y(z)), respectively; call the product eta_z.

Every such section differs from the original fixed section by a
quotient-measurable +/- function h_X(q_X,z), h_Y(q_Y,z). Hence

\[
 T_{\eta_z,z}
 =M_{h_X(\cdot,z)}\,T_{\eta_{\rm fixed},z}\,
                       M_{h_Y(\cdot,z)}
 \tag{CD4.1}
\]

(up to the immaterial convention for which side receives its adjoint).
The multiplication maps are unitary on the true conditional endpoint
spaces, so their operator norms agree. The adapted section is a legal
variational witness for the FIXED-sign conditional operator; the
observable in that operator has not been silently changed.

Since sign(W_p)=-1 implies delta_p>=1,

\[
 1-\|T_{\eta_{\rm fixed},z}\|
 \le1-E[\eta_z\mid z]
 \le2E[\delta_{p_X}+\delta_{p_Y}\mid z].
 \tag{CD4.2}
\]

Integrating with the actual exterior marginal and using Markov gives

\[
 \boxed{\begin{aligned}
 E_{\rm out}(1-\|T_{\eta_{\rm fixed},z}\|)
 &\le2(E\delta_{p_X}+E\delta_{p_Y}),\\
 P_{\rm out}(\|T_{\eta_{\rm fixed},z}\|\le1-r)
 &\le\frac{2(E\delta_{p_X}+E\delta_{p_Y})}{r},
 \qquad r>0 .
 \end{aligned}}
 \tag{CD4.3}
\]

This conclusion does not use reflection positivity, a joint bad-face
tail, product exterior sampling, or the flat-exterior calculation.

### Explicit actual isotropic specialization

For the source-free isotropic periodic Wilson mixture in ETD30B R1,
with beta>=1, periods>=4, fixed twist prior pi and pi_0>0, define
V=product N_mu, c=8/(3pi^3), and

\[
 \epsilon_{\beta,V}
 =\frac{96+3\log(16/\pi)-6\log c}{\beta}
 +\frac{12\log\beta-3\log(16/\pi)-2\log c
                    -2\log\pi_0}{V\beta}.
 \tag{CD4.4}
\]

That inherited theorem proves E delta_p<=epsilon_(beta,V) for each
orientation and location. Its denominator is V, not the plaquette
count: equality between orientations is not assumed. Translation
within an orientation is paid by the center-link change of variables
between cohomologous translated twist representatives.

Consequently

\[
 \boxed{\quad
 E_{\rm out}(1-\|T_{\eta_{\rm fixed},z}\|)
 \le4\epsilon_{\beta,V},\qquad
 P_{\rm out}(\|T_{\eta_{\rm fixed},z}\|\le1-r)
 \le\frac{4\epsilon_{\beta,V}}r .
 \quad}
 \tag{CD4.5}
\]

On the R1 refinement contract epsilon=O(1/beta). The statement is
uniform in the chain width as long as the two endpoint staple faces
remain in the declared frozen complement. It is an actual typical-law
obstruction to uniform norm contraction of this specific conditional
lift channel.

For a nonnegative source one may still use (CD4.3) with ITS actual
source-weighted plaquette energy. The source-free O(1/beta) estimate
is not automatically source-uniform. Arbitrary prior changes, pins
and anisotropic defect paths also need their own energy budget.

The proof uses the positive common measure and a unitary change of
section, not the absence of non-Abelian curvature. It works for the
analogous U(1) center quotient as well. It gives no inequality on the
original target (-1)^m. CD5 explains why even its large conditional
norm can disappear entirely when the outside gauge coordinates are
properly erased.

## CD5. Erasing the exterior: exact Haar forest and a surviving class scalar

### The apparent contradiction

CD4 shows conditional lift channels almost have norm one on ordinary
Wilson exteriors. It would be incorrect to conclude that the fully
integrated channel has norm near one: the nearly maximizing endpoint
sources in (CD4.1) depend on z. The true endpoint marginals also depend
on z. Taking an average of conditional operator norms does not preserve
their maximizing directions.

Let F be any forest of observed raw original links, with no cycles.
Under the complete finite-lattice, unpinned, gauge-invariant Wilson
measure, including arbitrary fixed central twist mixtures and a
nonnegative integrable gauge-invariant source G,
with 0<E G<infinity,

\[
 \boxed{\quad
 (U_e)_{e\in F}\ {\rm has\ product\ probability\ Haar\ law,
 and is independent of every gauge-invariant observable.}
 \quad}
 \tag{CD5.1}
\]

The target label m counts as gauge invariant.

**Proof.** Fix any full configuration U and average over independent
Haar gauge transformations at the vertices of F, with one root
transformation fixed per forest component. Given a leaf and its parent,
its leaf gauge variable appears in exactly one observed link.
Left/right Haar invariance makes that transformed link Haar; integrate
the leaf and remove it. Iterating gives product Haar on the forest,
independent of U. For a gauge-invariant H(U,m), averaging leaves H,
the Wilson weight, the source and the target prior unchanged. Thus

\[
 E[G H f(U_F)]/E G
 =E[G H]/E G\ \int f\,d{\rm Haar}^{F}.
\]

Bounded f,H first suffice; integrable extensions follow by truncation.
This proves both assertions. The argument is finite and exact, with
no thermodynamic-limit invocation of Elitzur's theorem. The primary
tree-coordinate proof read is Chatterjee arXiv:1602.01222v6,
Section 9, Propositions 9.1–9.2, Lemma 9.3 and Corollary 9.4.
The extension to a weighted invariant law follows by the orbit
averaging just given. QED.

### Two different signed observables give different exact outcomes

Take F to contain both disjoint endpoint arrays, a forest in the
spacing-four geometry, and quotient each array by its single global
center. Fix sections that do not depend on the erased exterior.

1. For the raw endpoint lift product eta_fixed, the two global lift
   signs are independent unbiased signs independent of both quotients.
   The true signed endpoint kernel is identically zero:
   \[
   \boxed{T_{\eta_{\rm fixed}}=0.} \tag{CD5.2}
   \]
   This is compatible with the almost-unit conditional norms in CD4.
   No dynamics or mass generation is needed for this cancellation.

2. For the original magnetic label s=(-1)^m, the raw forest is
   independent of s, but its actual mean is not changed. The true
   endpoint operator is the rank-one map
   \[
   \boxed{(T_s f)(q_X)=b_G\int f\,d\pi_Y,\qquad
          \|T_s\|=|b_G|,\quad
          b_G=E[G(-1)^m]/E G.} \tag{CD5.3}
   \]
   In particular exact Haarization of these gauge coordinates does not
   force b_G=0 or pay its original class normalization.

The bare forest Haar statement is classical gauge averaging; its
five-cycle return here is the exact paired contrast
(CD4.5)/(CD5.2)/(CD5.3), which prevents importing the auxiliary rotor
gap or gauge-erasure cancellation into the physical target.

A loop is not a forest. The checker includes a closed three-edge finite
group control whose loop product is fixed under gauge averaging, so
its observed links do not become product Haar. Likewise a raw pin
can break the gauge averaging hypothesis. These are exclusions, not
technicalities.

## Precise next input

CD1 is immediately available for the ACTUAL target-compatible T_s:
prove a useful bound on c_k or J_k under its same actual endpoint
law, or on the appropriate source-frame concentration of
1-c_k^(1/k). This avoids the k^-2 telescoping loss.

CD2 proves this calculation can detect a true conditional continuous
gap even as the transverse dimension grows. CD3–CD5 prove that one
must keep the original target marker and source admission through
freezing, changing sections, and exterior erasure. The magnetic
scalar in (CD5.3), source-complete signed message contraction,
remaining physical Gauss/electric/neutral sectors, spatial extension,
and continuum matching remain OPEN.

No independent external model, formal proof kernel, interval-certified
integral, or full interacting Wilson Gibbs sampling was run. Internal
same-model review and executable checks have the narrower scope
recorded separately.

