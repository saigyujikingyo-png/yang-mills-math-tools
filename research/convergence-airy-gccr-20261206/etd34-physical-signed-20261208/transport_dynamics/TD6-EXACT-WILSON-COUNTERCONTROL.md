# TD6 — compulsory motion does not imply failed class mixing

Status: **PROVED-DRAFT**, exact two-dimensional SU(2) Wilson control. This
return tests the logical use of TD2–TD5. It is not a four-dimensional
contraction theorem, and the coupling below is an existence construction,
not an implemented sampler.

## 1. Full interacting torus integral, including the class scalar

Take a periodic N by N two-dimensional lattice, N>=4, with A=N² original
plaquettes. The two canonical center cocycles have m=0,1; m=1 puts a minus
sign on one plaquette. Use equal prior weights and normalized Haar on every
original link. Define

\[
 Z_m=\int\prod_p e^{\beta\operatorname{Re}(\eta_{m,p}U_p)}dU,
 \quad F_0(\beta)=2I_1(\beta)/\beta,\quad
 a_n=I_n(\beta)/I_1(\beta),\quad n=1,2,\ldots.
\]

The SU(2) character of dimension n is chi_n(theta)=sin(n theta)/sin theta.
The normalized Haar class density is (2/pi)sin²(theta)dtheta. Therefore

\[
 \int e^{\beta\cos\theta}\chi_n(\theta)dU
 =I_{n-1}(\beta)-I_{n+1}(\beta)
 =\frac{2nI_n(\beta)}\beta,
\]

and the one-face expansion is

\[
 e^{\beta\operatorname{Re}U}
 =F_0(\beta)\sum_{n\ge1}n a_n\chi_n(U).
\]

Integrating one common edge of two disks multiplies their a_n coefficients:

\[
 \int\chi_n(Xg)\chi_j(g^{-1}Y)dg
 =\mathbf 1_{n=j}\chi_n(XY)/n.
\]

A dual spanning tree merges all A faces into a polygon, leaving its two
handle variables P,Q. All tree/gauge Haar factors are one. Its boundary is
the commutator PQP^{-1}Q^{-1}, and Schur orthogonality gives

\[
 \int\chi_n(PQP^{-1}Q^{-1})dP\,dQ=1/n.
\]

For completeness, integrate P first: the matrix conjugation average of
D_n(Q) is chi_n(Q)I/n; after multiplying D_n(Q)^{-1} and taking the trace,
the integrand becomes |chi_n(Q)|²/n, whose integral is 1/n. The one center
twist contributes (-1)^{m(n-1)}. Thus the **full** torus partition is

\[
 \boxed{Z_m=F_0(\beta)^A
          \sum_{n\ge1}(-1)^{m(n-1)}a_n^A.}                 \tag{TD6.1}
\]

The genus-one dimension factor is one. Retaining an extra n or n² would
change the class scalar and is not the torus formula. No original plaquette
interaction has been dropped; the sewing is exact Haar integration.

## 2. Uniform all-character bound

The positive Turan inequality I_n²>I_{n-1}I_{n+1}, for beta>0 and n>=1,
implies that I_{n+1}/I_n decreases with n. With r=I_2/I_1 in (0,1),

\[
 a_n\le r^{n-1}.                                         \tag{TD6.2}
\]

This also proves absolute convergence of every character sum used above
(even with polynomial dimension factors). To get a simple beta-uniform
bound, use the S³ tilted Haar law proportional to exp(beta u_0).
Then E u_0=r and integration of div(exp(beta u_0)grad u_0) gives

\[
 3r=\beta E(1-u_0^2)\le\beta(1-r^2).
\]

Consequently

\[
 r\le\frac{\sqrt{9+4\beta^2}-3}{2\beta}
    =\exp\{-\operatorname{arsinh}(3/(2\beta))\}.             \tag{TD6.3}
\]

The positive common-law bias is therefore

\[
 b=\frac{Z_0-Z_1}{Z_0+Z_1}
  =\frac{\sum_{n\ {\mathrm{even}}}a_n^A}
          {\sum_{n\ {\mathrm{odd}}}a_n^A},
\]

where the denominator includes a_1^A=1, so no rare-class normalization is
used to estimate it. In ordinary notation the numerator sums even n and
the denominator odd n. Hence

\[
 \boxed{0\le b\le\frac{r^A}{1-r^{2A}}
 \le\frac{e^{-A\operatorname{arsinh}(3/(2\beta))}}
          {1-e^{-2A\operatorname{arsinh}(3/(2\beta))}}.}       \tag{TD6.4}
\]

At small A/beta the displayed bound can exceed one and is only an upper
bound; the physical bias still lies in [0,1]. If A/beta tends to infinity,
b tends to zero. This limit has nothing to do with deleting interactions.

## 3. Maximal accepted opposite-class mass

Let mu be the actual equal-prior common Wilson probability, p_m=mu(m),
and mu_m its actual sector conditional. For finite beta these conditionals
exist and all masses are positive. Put p_min=min(p_0,p_1). The finite pair
measure

\[
 \Gamma=p_{\min}\bigl(\mu_0\otimes\mu_1+
                           \mu_1\otimes\mu_0\bigr)           \tag{TD6.5}
\]

is symmetric, reverses the class, and both marginals are dominated by mu.
Its mass is

\[
 a=2p_{\min}=1-|b|.
\]

It is maximal: any opposite-class subcoupling has each of its two directed
masses at most p_min, so total mass is at most 2p_min. Disintegration plus
a holding remainder gives a reversible Markov kernel of stationary law mu.
This construction uses true class weights and full conditional integrals;
it supplies neither an efficient way to sample them nor a small KL cost.

## 4. The same law forces divergent canonical motion

ETD30B R1 applies in d=2 with fixed prior pi_0=1/2. Write c=8/(3pi³).
Its displayed finite bound here is

\[
 \epsilon_{\beta,A}
 =\frac{6\log\beta+(A-1)\log(16/\pi)
        -2(A+1)\log c+16A+2\log2}{\beta A},\qquad\beta\ge1.
                                                               \tag{TD6.6}
\]

Every original corrected face obeys E_mu delta_p<=epsilon. The proof of
TD3 uses only the two coordinates of a rectangle, so it applies in d=2
with M=1, retaining arbitrary independent endpoint site-gauge alignments.
Choose N=ceil(beta), beta>=4. Then A/beta tends to infinity, epsilon=O(1/beta),
and N is much larger than beta^(1/4). Equations TD6.4–5 give a tending to
one, whereas a choice R comparable to beta^(1/4) in TD3 gives

\[
 \boxed{\int\inf_{g,h}\sum_e
 d((gU)_e,(hV)_e)^2\,d\Gamma\ \ge c_0\log\beta}              \tag{TD6.7}
\]

for a constant c_0>0 and sufficiently large beta. The same lower bound
holds for **every** class-reversing subcoupling of mass bounded away from
zero, including the maximal one above. Thus nearly all mass can be paired
across classes while every such pairing has large geometric motion.

This is a complete Wilson countercontrol to the inference
“large compulsory link motion implies poor class mixing”. No such inference
follows without an actual bound on the proposal's motion budget, entropy,
Dirichlet form or rejection. The annular lower bound is still restricted to
fixed canonical lifts, exactly as in TD3; the conclusion does not upgrade
it to the intrinsic SO(3) logarithmic bound withheld in TD5.

## 5. Primary distillation and physical gate

Migdal, *Recursion equations in gauge field theories*, Sov. Phys. JETP 42
(1975), pp. 413–418, equations (9), (19)–(22), supplies exact two-dimensional
character sewing. Its later four-dimensional recursion is an approximation
and is **not imported**. The extra handle integral and class normalization
are given explicitly above. Baricz–Ponnusamy, arXiv:1010.3346v1, equation
(2), supplies only the positive-order Turan inequality used in TD6.2;
none of the paper's later conjectures is needed.

The next physical requirement remains actual four-dimensional signed
transport with preserved complete sources and controlled accepted motion
or entropy at the physical scale. TD2–TD6 constrain candidate moves and
prevent a false deduction; they do not supply that transport.
