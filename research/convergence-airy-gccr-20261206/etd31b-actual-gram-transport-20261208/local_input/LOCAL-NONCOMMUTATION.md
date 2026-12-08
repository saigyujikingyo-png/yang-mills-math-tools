# ETD31B local noncommutation under the actual Wilson law

Date: 2026-12-08. Status: analytic finite-lattice theorem with executable checks;
not a proof of an odd spectral reserve, confinement, or a physical mass gap.

## 1. A local probability input that can actually be paid

Let the four-dimensional periodic lattice have side lengths at least four.
Use normalized SU(2) Haar measure, the Wilson convention
`exp(sum_p beta_p W_p)`, `W_p = z_p Re Tr(U_p)/2`, with
`0 <= beta_p <= beta`. A fixed center-valued plaquette correction, or a mixture
over recorded twist labels, is allowed. A nonnegative integrable source is
allowed if it does not depend on the private links defined below. All statements
are for the normalized actual measure, including that source when permitted.

At the same base point x set `A_x=U_01(x)` and `B_x=U_23(x)`. These are CLOSED
plaquette holonomies based at x. Set

\[
 N_x=1-\tfrac12\operatorname{Tr}[A_x,B_x]
     =2|\operatorname{Im}A_x\times\operatorname{Im}B_x|^2\in[0,2].
\]

This observable is invariant under gauge transformations and independent center
signs of the two holonomies. For an abelian group its commutator is identically
the identity. These are algebraic facts, not confinement criteria.

Choose the private links `e_A=(x+hat1,0)` and `e_B=(x+hat3,2)`.
Each selected loop contains its private link once, inverted. No Wilson plaquette
contains both private links: a plaquette containing directions 0 and 2 cannot
bridge their different offsets in directions 1 and 3. Each private link belongs
to exactly six original plaquettes. After freezing all other links and the twist
label, the two private links are truly independent. Their laws, and hence the
laws of A_x and B_x after the fixed left/right multiplications and inversion,
have the form

\[
 d\nu_H(u)=F_0(h)^{-1}e^{H\cdot u}du,
 \qquad F_0(h)=2I_1(h)/h,\quad h=|H|\le6\beta.
\]

This is conditional independence obtained from the original action; it does not
assert independence of plaquettes in the unconditioned Wilson measure. A source
depending on a private link would spoil this conclusion and is excluded.

Define the continuous function

\[
 a(h)=\frac{I_2(h)}{hI_1(h)},\qquad a(0)=\tfrac14,
 \qquad a_\beta=a(6\beta).
\]

**Theorem 1 (uniform conditional local occupation).** For every admissible
exterior configuration, almost surely under the actual conditional law,

\[
 \mathbb E(N_x\mid\mathrm{ext})\ge12a_\beta^2,
 \quad
 \mathbb E(N_x^2\mid\mathrm{ext})
 \le9\mathbb E(N_x\mid\mathrm{ext})^2,
 \quad
 \mathbb P(N_x\ge6a_\beta^2\mid\mathrm{ext})\ge\frac1{36}.
 \tag{1}
\]

There is no rare-class denominator, small-field assumption, independence of
external staples, or inherited joint bad-plaquette estimate in (1).

## 2. Proof of the uniform fourth-moment bound

For `h>0`, write `n=H/h` and `b(h)=I_3(h)/I_1(h)=1-4a(h)`.
Differentiating the radial partition function gives

\[
 \mathbb E(uu^{\mathsf T})=aI+bnn^{\mathsf T}.
\]

The fourth-moment tensor has coefficients

\[
 c_0=\frac{I_3}{h^2I_1},\qquad
 c_1=\frac{I_4}{hI_1},\qquad
 c_2=\frac{I_5}{I_1}
\]

on the three delta-delta pairings, the six delta-n-n pairings, and `n^4`,
respectively. These formulas follow from
`(h^{-1}d/dh)^k F_0(h)=2 I_{k+1}(h)/h^{k+1}`; see NIST DLMF
10.29.4 and 10.32.2. They are also verified independently by one-dimensional
Haar quadrature in the accompanying checker.

The positive-order Turan inequality `I_j^2 >= I_{j-1} I_{j+1}` implies that
`I_{j+1}/I_j` decreases in j. Consequently

\[
 c_0\le a^2,\qquad c_1\le ab,\qquad c_2\le b^2.
\]

The same inequality gives
`a'(h)=(I_3/I_1-(I_2/I_1)^2)/h <=0`, justifying `a(h)>=a_beta`.
The domain used here is only positive integer orders and real `h>0`;
no claim of concavity of `I_nu` in its argument is used.

For any positive semidefinite real 4 by 4 matrix K, let
`t=tr K`, `u=n^T K n`, and `v=n^T K^2 n`. Contraction of the fourth tensor gives

\[
 \mathbb E(u_H^{\mathsf T}Ku_H)^2
 =c_0[t^2+2\operatorname{tr}K^2]
 +2c_1[tu+2v]+c_2u^2
 \le3(at+bu)^2.
 \tag{2}
\]

Here `tr K^2<=t^2`, `v<=tu`, and all coefficients are nonnegative.
The random unit quaternion in (2) is denoted by `u_H` to distinguish it from
the scalar `u=n^TKn`. The limiting formulas at h=0 give the same result.
This estimate is uniform in the concentration and its direction.

Conditional on A, N is a positive semidefinite quadratic form in B, with
three-dimensional matrix `2(|Im A|^2 I-Im A Im A^T)` and a zero real-coordinate
row and column. Thus

\[
 \mathbb E_B N\ge4a(h_B)|\operatorname{Im}A|^2,
 \qquad \mathbb E_A|\operatorname{Im}A|^2\ge3a(h_A).
\]

Applying (2) first to B, and then to the nonnegative quadratic form
`A -> E_B N`, proves `E N^2 <=9(E N)^2` and the mean lower bound.
Finally, Cauchy-Schwarz applied to `N 1_{N>=theta E N}` gives
`P(N>=theta E N)>=(1-theta)^2 (E N)^2/E N^2`. Set theta=1/2.
This proves (1), including its uniform conditional formulation.

## 3. A macroscopic number of occupied local cells

Select base points on the grid of spacing four in each direction. For general
side lengths `L_j>=4`, take coordinates `0,4,...,4(floor(L_j/4)-1)`;
the wrap-around separation is at least four. Let
`n=product_j floor(L_j/4)`. If all sides are divisible by four, `n=V/256`.
The private links from different selected cells do not share an original
plaquette. Nor does either observed loop at one cell contain a different
cell's private link. Freeze the complement of ALL selected private links.
The actual conditional action then factorizes into 2n single-link factors,
and the n indicators in (1) are conditionally independent with probabilities
at least p=1/36. The exterior itself is still correlated.

**Theorem 2 (actual occupation bound).** Under the same allowed sources,

\[
 \mathbb P\!\left(\#\{x:N_x\ge6a_\beta^2\}<n/72\right)
 \le e^{-n/288}.
 \tag{3}
\]

For completeness, conditional exponential Markov with `t=log 2` gives
`P(sum I_x<pn/2|ext) <= exp[-pn(1-log2)/2] <= exp[-pn/8]`.
Average over the exterior and twist label. This elementary calculation is
the exponential-moment method; no assertion of unconditional independence or
Gibbs sampling is involved. It also gives a simultaneous result for disjoint
selected sets by a union bound, provided the source avoids their private links.

The scale in (3) is essential:
`6a_beta^2 ~ 1/(6 beta^2)`. This is a positive density of weak noncommutation,
not a positive density of a beta-independent curvature or anchor strength.

## 4. An exact adjoint anchor, and its shrinking strength

Let `A=(a0,a)`, `B=(b0,b)` and set

\[
 H_{A,B}=(I-\mathrm{Ad}A)^{\mathsf T}(I-\mathrm{Ad}A)
 +(I-\mathrm{Ad}B)^{\mathsf T}(I-\mathrm{Ad}B),\quad
 L=|a|^2+|b|^2,\quad \kappa=\lambda_{\min}(H_{A,B}).
\]

Direct quaternion algebra gives

\[
 H_{A,B}=4[LI-aa^{\mathsf T}-bb^{\mathsf T}],\qquad
 \kappa=2\{L-\sqrt{L^2-2N}\}
       =\frac{4N}{L+\sqrt{L^2-2N}}
       \ge\frac{2N}{L}\ge N.
 \tag{4}
\]

The fraction at `L=0` is interpreted by continuity. This is a local gauge
covariant anchor on imaginary adjoint vectors. It is not a global connection
Laplacian lower bound; transport between anchors remains an additional problem.

Theorem 2 already gives at least n/72 anchors of strength `6a_beta^2` with the
same exponential probability. A separate energy estimate can improve the scale.
Let `S_all=sum_p(1-W_p)` for the actual corrected plaquettes. Since
`|Im A|^2<=2(1-W_A)` and similarly for B,
`sum_selected L_x<=2 S_all`. For any deterministic `t>0`, (3), (4) and Markov give

\[
 \mathbb P\!\left(\#\{x:\kappa_x\ge12a_\beta^2/t\}<n/144\right)
 \le e^{-n/288}+\frac{288\,\mathbb E S_{\rm all}}{nt}.
 \tag{5}
\]

The threshold may be uninformative for badly chosen t; the displayed bound
retains the full cost. Formula (5) needs only the stated energy expectation,
not translation invariance or independence. For the ISOTROPIC, SOURCE-FREE
pooled law (all beta_p=beta) with positive zero-class prior p0, the inherited
elementary Haar-cap/convexity bound
(ETD29 DETECTOR, itself recording ETD24) is

\[
 \mathbb E S_{\rm all}\le VC_\beta/\beta,
 \quad C_\beta=48+4\log(6\pi)+6\log\beta+V^{-1}\log(1/p_0),\quad\beta\ge1.
\]

Taking `t=2 lambda V C_beta/(beta n)` in (5) gives failure at most
`exp(-n/288)+144/lambda` and strength at least
`6 beta n a_beta^2/(lambda V C_beta)` on n/144 cells. For `lambda=log beta`,
bounded `V/n` and controlled `log(1/p0)/V`, this is order
`1/(beta log^2 beta)`, with failure tending to zero when n and beta diverge.
The cap bound has not been re-proved here; this is explicitly a corollary
conditional on that inherited result. Theorems 1 and 2 do not depend on it.
A source-weighted or anisotropic version of this stronger corollary must pay
its own energy bound; the general formula (5) keeps the actual expectation.
A fixed-strength occupation assertion does not follow.

## 5. A continuous Gaussian ultraviolet control

For both conditional centers at the identity and equal concentration h,
`sqrt(h) Im A` and `sqrt(h) Im B` converge to independent standard Gaussian
vectors Z1,Z2 in R3. To see this, in the upper chart write
`u=(sqrt(1-|z|^2/h), z/sqrt(h))`. The tilted Haar density, after normalization,
converges to `exp(-|z|^2/2)/(2pi)^(3/2)`; the lower chart and the complement of
any fixed small cap are exponentially suppressed. Bessel asymptotics or the
exact moments above give convergence of the needed fourth/eighth moments.
Therefore

\[
 h^2N\Longrightarrow 2|Z_1\times Z_2|^2,
 \quad \lim h^2\mathbb EN=12,
 \quad \lim h^4\mathbb EN^2=480.
 \tag{6}
\]

Indeed, condition on Z1: `|Z1 cross Z2|^2=|Z1|^2 chi_2^2` in distribution,
so the first two moments are 6 and 120 before the factors 2 and 4.
For these radial centers the exact formulas are
`E N=12 a(h)^2`, `E N^2=480 c_0(h)^2`.
The noncommutation occupied in (3) is already visible in a Gaussian tangent
model. This is an explicit warning against interpreting a beta-dependent local
nonabelian statistic as an infrared mass gap. The conditional centers at the
identity can be realized by freezing all other links to the identity in the
untwisted Wilson action; this is a conditional control, not a statement about
the probability of that exterior under the full Wilson law.

## 6. The precise outstanding bridge

N is unchanged by either center sign. An odd thin-band channel measures
relative center parity after integration and normalization. Hence local
occupation alone contains no theorem relating N to the actual row loss
`d(y)=integral D(y,dy') [1-|B(y,y')/D(y,y')|]`. The row-reserve companion gives a
positive-kernel tensor-product counterexample to any deduction using only the
local occupation moments, and an inherited-tail short-band obstruction.

The needed additional assertion is a construction in the SAME Wilson
conditional posterior that transports these local rotations through the band,
changes the odd class, and controls the resulting normalized weight. Dense
weak anchors can also increase relative rigidity; the relative-capacity
companion examines that adverse direction. Neither effect can be selected by
discarding orientation information or changing the external measure.

## Sources used, and limits of their role

- NIST DLMF [10.32.2](https://dlmf.nist.gov/10.32.E2) and
  [10.29.4](https://dlmf.nist.gov/10.29.E4): exact scalar integral and radial
  derivatives. The conditional Wilson geometry and moment consequences are
  derived above, not claimed to be theorems in DLMF.
- Baricz and Ponnusamy, *On Turan type inequalities for modified Bessel
  functions*, [arXiv:1010.3346](https://arxiv.org/abs/1010.3346), equations (1)-(3)
  and the positive-order discussion: the order Turan inequality. The correction
  concerning K-function inequalities on page 3 is irrelevant to the I-function
  statement used here. The quadratic-form inequality (2) is our deduction.
- NIST DLMF [10.40.1](https://dlmf.nist.gov/10.40.E1): fixed-order large-argument
  asymptotics, used only for local h asymptotics, not moving-lattice Laplace
  asymptotics.
- Bandeira, Singer and Spielman, *A Cheeger inequality for the graph connection
  Laplacian*, [arXiv:1204.3873](https://arxiv.org/abs/1204.3873), sections 1.2-1.3:
  connection energy and synchronization context. No graph spectral-gap theorem
  is imported without its hypotheses; equation (4) is direct SU(2) algebra.
- H. Chernoff, *A Measure of Asymptotic Efficiency for Tests of an Hypothesis
  Based on the Sum of Observations*,
  [Stanford report record](https://statistics.stanford.edu/technical-reports/measure-asymptotic-efficiency-tests-hypothesis-based-sum-observations):
  historical exponential-moment method record only. The finite Bernoulli bound
  in section 3 is fully proved here; the record is not represented as a read
  full-text theorem source.

SciSpace was used for discovery and metadata. The primary Bessel text and
DLMF formulas were opened separately. Numerical checks are diagnostics of the
analytic argument, not substitutes for it or samples of the full Wilson Gibbs law.
