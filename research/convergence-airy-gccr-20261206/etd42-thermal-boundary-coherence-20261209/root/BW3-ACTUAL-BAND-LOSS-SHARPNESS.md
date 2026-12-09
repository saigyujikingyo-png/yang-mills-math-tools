# BW3 — the coherence-band price is real in a continuous Wilson model

Status: **PROVED-DRAFT**. Actual continuous SU(2), a filled four-edge spatial cycle, full Gauss class space. The graph has one spatial magnetic face and no torus electric sectors. This is a sharpness/control result for BW2's approximation, not a four-dimensional mass-gap result. Limits below are explicitly successive: beta to infinity at a fixed scaled band width c, then c to infinity. No joint physical-refinement remainder is asserted.

## 1. The obstruction that triggered the return

The first BW2 numerical run found a persistent relative norm error near 0.01767 for w=4 sqrt(beta), even though the approximate operator kept a large Perron fraction. It was therefore necessary to test whether the O(beta/w^2) norm price was just an overly large proof bound. Repeating the already known one-face spectral theorem would not answer this question.

## 2. Exact original spin kernel and its scaled limit

Use the character basis chi_n, n>=0, probability Haar and the common magnetic shift. The original kinetic Gram is

`G_beta(n,m)=c_n(beta)^2 c_m(beta)^2 B_beta(n,m)`,

`B_beta(n,m)=(2/pi) integral_0^pi exp[-beta(1-cos theta)] sin((n+1)theta)sin((m+1)theta) dtheta`.

This is the exact full magnetic integral. The retained face is not replaced by an independent reference. The partial charge across two length-two paths is exactly n.

Let Delta=beta^(-1/2) and identify ell^2(nonnegative integers) isometrically with functions constant on `[n Delta,(n+1)Delta)`, by multiplying a coefficient by Delta^(-1/2). The embedded kernel is Delta^(-1) G_beta(n,m) on each rectangle. If `(n+1)/sqrt(beta)->x` and `(m+1)/sqrt(beta)->y`, Gaussian rescaling of the displayed integral and the integer Bessel integral gives

`c_n(beta)->exp(-x^2/2)`,

`sqrt(beta) B_beta(n,m)->(2pi)^(-1/2)[exp(-(x-y)^2/2)-exp(-(x+y)^2/2)]`.

The limits are dominated, not just formal local Taylor expansions. For every n, the ETD36 derivative inequality integrated from beta to infinity gives

`c_n(beta) <= (1+(n+2)/(2beta))^(-n)`.

For beta>=1 and n<=beta this is at most exp[-n^2/(5 beta)], and for n>beta at most (3/2)^(-n). Also `sqrt(beta)|B_beta(n,m)|<=sqrt(pi/2)`, using `1-cos theta>=2theta^2/pi^2`. On the scaled rectangles these give a uniform integrable squared envelope `C exp[-c(x+y)]`. Dominated convergence proves Hilbert–Schmidt convergence on L2(R_+), with the step-space orthogonal complement set to zero.

The limiting operator has kernel

`g(x,y)=(2pi)^(-1/2) exp[-3(x^2+y^2)/2] (exp(xy)-exp(-xy))`.

Write `r=3-sqrt(8)` and `s=sqrt(8)`. Its positive normalized Perron vector and Perron root are

`f_0(x)=2 s^(3/4) pi^(-1/4) x exp(-s x^2/2)`, `lambda_0=r^(3/2)`.

The eigen-equation follows by extending the odd Gaussian integral to the line. The odd Mehler expansion gives all eigenvalues `lambda_j=lambda_0 r^(2j)`. This known fixed-graph spectrum is credited to the earlier cold-limit work; the new question is how the **charge-coherence channel** changes it.

## 3. Fixed thermal width leaves a nonzero operator error

For `w/sqrt(beta)->c` with 0<c<infinity, the exact Jackson coefficient in BW2 converges, by a Riemann sum of two triangular functions, to `J((x-y)/c)`, where J is even and

`J(u)=1-(3/2)|u|^2+(3/4)|u|^3` for |u|<=1,

`J(u)=(2-|u|)^3/4` for 1<=|u|<=2,

`J(u)=0` otherwise.

The same integrable envelope proves Hilbert–Schmidt convergence of the actual averaged operator to `G_c` with kernel `g_c(x,y)=J((x-y)/c)g(x,y)`. J is positive definite (a normalized triangular autocorrelation), so G_c is positive semidefinite. Its nonnegative kernel is nonzero and compact.

For every finite c,

**`0<lambda_0(G_c)<lambda_0(G)`.**

To choose a nonnegative top eigenvector of G_c, take the modulus of any maximizing eigenvector: the nonnegative kernel cannot decrease its Rayleigh quotient, so the modulus is again maximizing. If equality held, this vector would also maximize the Rayleigh quotient of G, and hence would equal f_0. But `(1-J((x-y)/c))g(x,y)f_0(x)f_0(y)` has strictly positive integral, a contradiction. Consequently a fixed multiple of sqrt(beta) never makes this original operator approximation asymptotically exact, even on a single filled face.

## 4. The leading error and normalized spectral distortion

The global scalar estimate `|J(u)-1+(3/2)u^2|<=2|u|^3` and Gaussian integrability imply, in Hilbert–Schmidt norm,

`G_c=G-(3/(2c^2)) D+O(c^-3)`,

where D has kernel `(x-y)^2 g(x,y)`, equivalently `D=[X,[X,G]]`, with X multiplication by x. The simple isolated eigenvalues of G therefore have the usual first Fréchet derivative. This is applied to the bounded perturbation D, not to an unbounded formal multiplication operator.

Define the actual limiting Perron bridge

`dmu_0(x,y)=f_0(x)g(x,y)f_0(y) dxdy/lambda_0`.

Then

**`1-lambda_0(G_c)/lambda_0(G)=C_0/c^2+O(c^-3)`,**

`C_0=(3/2) E_mu0 (X-Y)^2 >0`.

An elementary quadrant Gaussian integral evaluates it. Put

`E_0[X^2]=3/(2s)`,

`E_mu0[XY]=(2/pi)[3r/sqrt(1-r^2)+(1+2r^2)arcsin(r)/(1-r^2)]`.

Thus `C_0=3(E_0[X^2]-E_mu0[XY])`, numerically about **0.233880259684627**. The displayed decimal is a diagnostic evaluation of an exact expression.

For completeness, the quadrant identity used is

`F(b,alpha)=integral_(R_+^2) exp[-alpha(x^2+y^2)] sinh(bxy) dxdy = arcsin(b/(2alpha))/(2alpha sqrt(1-b^2/(4alpha^2)))`.

It follows by polar coordinates, or by differentiating the elementary Gaussian quadrant integral. Differentiating twice in b inserts x^2 y^2; substituting `alpha=1/(2r), b=1` yields the formula above. All differentiations are dominated for |b|<2alpha.

This is not merely a common scalar loss that disappears on normalization. Let `q(c)=lambda_1(G_c)/lambda_0(G_c)` and `q_0=r^2`. The second normalized odd Hermite vector is

`f_1(x)=[8s^(7/2)/(3sqrt(pi))]^(1/2) x(x^2-3/(2s))exp(-s x^2/2)`.

It has `integral x^2 f_1^2=7/(2s)` and

`|<f_0,X f_1>|^2=2/(3 pi s)`.

Since G is positive, its top spectral term gives

`<X f_1,G X f_1>/lambda_1 >=2/(3 pi s r^2)`.

The first-order derivative therefore gives

`q(c)=q_0+Gamma/c^2+O(c^-3)`,

`Gamma=q_0[3(<X f_1,G X f_1>/lambda_1-7/(2s))+C_0]`,

with the strict lower bound

**`Gamma >=2/(pi s)-21r^2/(2s)+r^2 C_0>0`.**

Positivity follows already from `r^2<3/100`, `pi<22/7`, and C_0>0. Thus the normalized physical nonvacuum ratio itself has a genuine O(c^-2) change in this control. A good trial or a thermal-width band does not automatically pay the microscopic error required for repeated physical-time propagation.

The theorem deliberately does not assert `beta/w(beta)^2` asymptotics for arbitrary simultaneous beta,w growth, nor transfer this fixed graph to the growing three-dimensional spatial torus. Such a claim needs a joint remainder. It proves that BW2's scale is real in the explicit successive limit and refutes a fixed-width-multiple zero-error argument.

## Sources actually read

- The exact prior single-face/SC5 cold spectrum and ETD36 Bessel derivative mechanism are inherited and receive no new event credit.
- B. R. Kloeckner, *Effective perturbation theory for simple isolated eigenvalues of linear operators*, arXiv:1703.09425v2 (2025), complete introductory implicit-function proof and section 4.2 Proposition 4.2 proof, plus the second-derivative calculation in 4.7: https://arxiv.org/pdf/1703.09425 . Its bounded isolated-eigenvalue hypotheses are verified here.
- NIST DLMF 18.18.28, Mehler formula, checked as a formula reference, not misrepresented as a full source-proof audit: https://dlmf.nist.gov/18.18.E28 . The ground-state Gaussian integral is supplied above independently.

The new returned result is the actual charge-filter cold limit and its nonzero Perron **and normalized-spectrum** error, not the earlier Gaussian limit itself. Reproducible continuous-kernel quadrature and finite-beta comparisons are diagnostics, with their stated precision and scope.
