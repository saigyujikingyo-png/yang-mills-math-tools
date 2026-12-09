# Scoped cold review of CC1–CC2

Date: 2026-12-09. Reviewer: the parallel `physical_power` agent, same model/team.
Status: **scoped analytic PASS; zero new research events**. This is not an
independent external-model audit, formal verification, numerical replay, or
review of a cube marginal inside the four-dimensional torus.

## Material and scope

Read the complete `closed_cell/REPORT.md` on this ETD43 packet. The theorem is
restricted to the original twelve-edge, six-face isolated cube with probability
Haar and all six Wilson factors. The report explicitly retains that scope.
The review checks the displayed reductions and limiting constants analytically;
it does not add another execution of the author's numerical checker.

## CC1: exact geometry and signed response

The seven stated tree edges form a spanning tree. Direct evaluation of the six
four-edge face words gives `a,b,d,e c^{-1},c,a e b^{-1} d^{-1}` with the
orientations stated in the report. The triangular change
`A=a,B=e c^{-1},C=c,D=b^{-1},E=d^{-1}` preserves product Haar, and its
last word is `ABCDE`. Centrality and inversion symmetry then give both
`Z6=p_beta^{*6}(1)` and the three-variable marginal with factor
`h_beta(ABC)=p_beta^{*3}(ABC)`. No independent resampling of D or E is used.

Quaternion multiplication gives `Re(ABC)=t-chi` and `Re(CBA)=t+chi` with
the report's determinant sign. On a nonsingular Gram fiber, simultaneous
inversion exchanges the two SO(3) orbits and preserves Haar, so the actual
conditional orientation probabilities and the even-measure Radon–Nikodym
factor are correct.

The Haar integration-by-parts sign is correct: with left multiplication,
`L_i Re(A)=-u_i` and `L_i D_n(A)=T_i D_n(A)`, hence
`integral u_i p_beta(A) D_n(A)=c_n T_i/beta`. The generator contraction is

`epsilon_ijk T_i T_j T_k = (1/2) epsilon_ijk [T_i,T_j] T_k`
`=2 sum_k T_k^2=-2 n(n+2) I`.

Taking the trace supplies the second factor `d_n` and yields exactly the
coefficient in (CC1.6). Fixed-beta factorial Bessel tails justify the polynomially
weighted character interchange.

## CC1: cold limit and domination

The limiting precision is `I+11^T/3`; its inverse is
`Sigma=I-11^T/6`, with determinant `1/2`. For three isotropic component
columns this gives `E D^2=6 det(Sigma)=3` and `E|D|=2/sqrt(pi)`.

For sufficiently small fixed endpoint angle, the equal three-way geodesic
split is the unique global action minimizer: increments outside the small
angle interval already have excessive action, and within it convexity plus
the distance triangle inequality gives the claimed minimum. Its constrained
Hessian is nondegenerate near the identity. The leading exponent
`3 beta cos(theta/3)` has derivative with respect to `u=cos(theta)` equal
to `beta sin(theta/3)/sin(theta)`, continuously extending to `beta/3`.
Thus the displayed differentiated Laplace estimate has the required local
scaling. It is a fixed-dimensional, fixed-small-neighborhood assertion.

The report pays the limit exchanges: the character bound
`h_beta(g)<=h_beta(1)`, the bounded ratio `h_beta(1)/Z6`, and the cosine
deficit bound dominate the rescaled actual and even measures by Gaussian
tails. In the small unscaled neighborhood,
`sqrt(beta)|xi_beta|<=C|x||y||z|`; outside it the probability is exponentially
small. These estimates suffice for all the fixed moments used here.

Consequently `sqrt(beta) xi_beta -> -D/3`,
`beta E_even xi_beta^2 -> 1/3`, and
`beta^2 E_actual chi -> -1`. The latter also follows from
`E_actual chi=E_even(chi xi_beta)`. The TV, KL, and affinity constants are
respectively `1/(3 sqrt(pi))`, `1/6`, and `1/24`. For the last two, one may
symmetrize their scalar integrands in xi; their quadratic ratios are bounded
on the entire interval `[-1,1]`, so no singular endpoint entropy issue remains.

## CC2: saddles and physical centered sources

The positive one-dimensional convolution formula has the stated signs. After
using the asymptotic for F0, its common prefactor is `beta^3 exp(-3 beta)`.
For the negative endpoint, the maximum at `a=1/2` has second derivative `-1`
and amplitude `sqrt(3)/2`, giving
`sqrt(3 pi/2) beta^(5/2) exp(-3 beta/2)`.
For the positive endpoint, put `t=1-a`: the amplitude is
`(1/2) sqrt(t)+O(t^(3/2))` and the exponent is
`3-(3/2)t+O(t^2)`. Its endpoint Laplace integral gives
`sqrt(pi/2) (beta/3)^(3/2)`. The ratio is therefore
`9 beta exp(-3 beta/2)`, and the two-point conditional variance is
`4r/(1+r)^2`, with leading coefficient `36 beta`.

The Gram fiber represented by `(i,j,k)` is regular. At fixed beta the
orientation bias there is nonzero: the positive odd character coefficients
give `h_beta(1)>h_beta(-1)`. It remains nonzero on a neighborhood. Two
disjoint smooth bumps in that regular Gram neighborhood can therefore have
their coefficients chosen to cancel the mean against the actual bias. After
normalization the resulting `sigma g(G)` is a centered, gauge-invariant
L2 source. Its support avoids the orientation singular set, so smooth
physical approximations cause no difficulty.

Continuity proves that for every delta>0 its residual ratio can be made no
larger than `4r/(1+r)^2+delta`, and hence proves the claimed upper bound on
the infimum. A tiny wording refinement was sent to the author: “arbitrarily
close from above” should preferably be replaced by this delta formulation;
literal one-sided approximation does not follow from continuity alone unless
one additionally establishes that this fiber minimizes the conditional
variance. No such minimizer assertion is needed for the result.
The author subsequently made this delta-formulation repair; the current
report has no outstanding wording issue on this point.

## Preserved limits

No unweighted occupation estimate is promoted to a kinetic low-energy or
all-source dynamical theorem. The rare centered sources have no paid kinetic
admission. The Abelian comparison and the leading Gaussian comparison both
have zero orientation response, while the actual cubic non-Abelian response
does not supply an infrared lower gap. There is no permission to multiply
independent cube conclusions on a growing interacting lattice. Within those
explicit limits I found no substantive contradiction or missing coefficient.
