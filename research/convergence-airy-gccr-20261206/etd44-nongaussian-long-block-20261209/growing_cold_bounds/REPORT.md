# ETD43-GC — a finite-coupling obstruction to Gaussian vacuum replacement

**Status: PROVED-DRAFT.** One linked new research event, GC1. Exact symbolic checks and floating continuous-Haar diagnostics accompany the proof. This is an actual connected Wilson cactus control; no claim is made about the full three-dimensional filled box or the four-dimensional continuum gap.

Baseline inspected: 09b434494a4fb1aa8c26fca410f9e54113dd3ead. Gate: P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING. See [source and reading record](SOURCES.md), [deduplicated event ledger](EVENT-LEDGER.json), and [verification record](CHECKS.md).

## 1. What is new, and what is inherited

SK1/SK2 establish complete fixed-graph cold convergence, including exact tree reduction and the residual simultaneous conjugation projection. CBDV-DV2 and ETD42-IR keep the order “fixed geometry first, then cold limit” when constructing actual preparation vectors. ETD40-BDR-R4 already exhibits a fixed cold covariance mismatch amplified over connected cells. ETD42-BW4 already retains all rooted angular sectors and the actual correlated bridge/Gauss channel on a connected cactus. These results are used with zero new-event credit.

The present return is different: even a Gaussian whose local width is optimized at every finite coupling misses a calculable non-Gaussian component of the **actual** one-face Wilson vacuum. The complete local operator has a weighted second-order remainder; its eigenvector has a nonzero fifth odd-Hermite component at order \(1/\beta\). The best Gaussian infidelity is

\[
1-F_\beta^{\rm G}
=\frac{2645}{196608\,\beta^2}+O(\beta^{-3}).
\tag{GC.1}
\]

Because BW4 gives an exact actual connected-graph factorization on products of class functions, the joint threshold is \(M\asymp\beta^2\), with no interchange of limits:

\[
\log F_{\beta,M}^{\rm G}
=-\frac{2645}{196608}\frac{M}{\beta^2}
+O\!\left(\frac{M}{\beta^3}\right).
\tag{GC.2}
\]

In particular, \(\beta=C\log M\) makes this best product-Gaussian overlap tend to zero. The actual complete connected operator can retain a volume-uniform gap throughout. The obstruction concerns replacing its vacuum by a purely Gaussian ansatz.

All constants below are independent of \(M\). The remainder constants and the sufficiently-large-\(\beta\) threshold are proved finite, but not supplied as interval-certified numerical constants. The leading coefficients are exact. No numerical result below is used to prove an asymptotic inequality.

## 2. Actual continuous one-face model and exact unitary

Take one original square with four links, all original Gauss constraints, and normalized Wilson link convolution

\[
p_\beta(U)=\frac{e^{\beta\operatorname{Re}U}}{F_0(\beta)},
\qquad F_0(\beta)=\frac{2I_1(\beta)}{\beta}.
\]

After exact tree reduction the physical Hilbert space consists of class functions on SU(2). With eigenangle \(0<\theta<\pi\), probability Haar has radial density \((2/\pi)\sin^2\theta\). The actual transfer is

\[
A_\beta=M_\beta K_\beta^4M_\beta,\qquad
M_\beta(\theta)=e^{-\beta(1-\cos\theta)/2}.
\tag{GC.3}
\]

The character \(\chi_{k-1}(\theta)=\sin(k\theta)/\sin\theta\) has link multiplier \(I_k(\beta)/I_1(\beta)\), \(k\ge1\). Thus the exact unitary

\[
u(\theta)=\sqrt{2/\pi}\sin\theta\, f(\theta)
\]

sends the class space to \(L^2(0,\pi;d\theta)\), sends characters to the sine basis, and makes the kinetic multipliers

\[
\left(\frac{I_k(\beta)}{I_1(\beta)}\right)^4.
\tag{GC.4}
\]

No representation is truncated in the analytic argument.

Put \(x=\sqrt\beta\,\theta\) and

\[
(\mathcal U_\beta u)(x)=\beta^{-1/4}u(x/\sqrt\beta),
\quad 0<x<\pi\sqrt\beta.
\tag{GC.5}
\]

Extend by zero to \(L^2(\mathbb R_+)\). Let \(\widetilde A_\beta\) denote the resulting actual operator, zero on the orthogonal complement of the chart interval. This map includes the Haar Jacobian exactly. Dividing the half-line radial amplitude by \(x\), with the fixed radial normalization, is the equivalent three-dimensional Haar-log unitary.

## 3. Complete weighted operator expansion

Write \(D=d/dx\), acting through the odd heat kernel on the half-line, and \(m_0(x)=e^{-x^2/4}\). Define

\[
T_0=m_0e^{2D^2}m_0,
\]
\[
T_1=
m_0e^{2D^2}
\left(2+D^2+\frac16D^4\right)m_0
+\frac{x^4T_0+T_0x^4}{48}.
\tag{GC.6}
\]

**Theorem GC-A.** For every fixed nonnegative integer \(j\), there are finite \(C_j,\beta_j\), depending only on \(j\) and this four-link cell, such that

\[
\left\|x^j\left(\widetilde A_\beta-T_0-\beta^{-1}T_1\right)\right\|_{\rm HS}
\le C_j\beta^{-2},
\qquad \beta\ge\beta_j.
\tag{GC.7}
\]

The analogous bound with a fixed polynomial on both kernel arguments also holds.

### 3.1 Circle representation and the normalization term

Use the circle probability density

\[
q_\beta(t)=\frac{e^{\beta\cos t}}{2\pi I_0(\beta)}.
\]

Its Fourier multiplier is \(I_k/I_0\). Consequently (GC.4) is exactly the odd restriction of circle convolution by

\[
\left(\frac{I_0(\beta)}{I_1(\beta)}\right)^4q_\beta^{*4}.
\tag{GC.8}
\]

This circle representation is an exact spectral identity, not an Abelian replacement of the SU(2) model. The factor \(I_0/I_1\) is essential.

Unwrap one copy of the circle to \((-\pi\sqrt\beta,\pi\sqrt\beta)\) and define the zero-extended probability density

\[
\widehat q_\beta(x)
=\beta^{-1/2}q_\beta(x/\sqrt\beta).
\]

With \(\phi(x)=(2\pi)^{-1/2}e^{-x^2/2}\), direct Laplace expansion gives

\[
\widehat q_\beta(x)
=\phi(x)\left[1+\frac{x^4-3}{24\beta}\right]+r_\beta(x),
\]
\[
|r_\beta(x)|
\le C\beta^{-2}(1+|x|^{12})e^{-c x^2}.
\tag{GC.9}
\]

Constants \(C,c>0\) are fixed, independent of \(\beta,x\).

Here is a full remainder argument. On \(|x|\le\delta\sqrt\beta\), fix \(\delta=1/4\), expand cosine through its quartic term and use

\[
\left|\beta(1-\cos(x/\sqrt\beta))-\frac{x^2}{2}
+\frac{x^4}{24\beta}\right|
\le\frac{x^6}{720\beta^2}.
\]

The exponential remainder inequality
\(|e^z-1-z|\le z^2 e^{|z|}/2\) leaves a polynomial times a Gaussian: the quartic term is at most \(\delta^2x^2/24\), and the sixth-order bound is at most \(\delta^4x^2/720\). Integration yields the normalizer
\(\sqrt{2\pi}[1+1/(8\beta)+O(\beta^{-2})]\). On the complement within the chart,
\(1-\cos t\ge2t^2/\pi^2\); split off half this Gaussian exponent to pay any fixed inverse power of \(\beta\). The missing Gaussian outside the chart has the same bound. Division by the uniformly positive normalizer proves (GC.9), including all fixed polynomial-weighted \(L^1\) and \(L^\infty\) versions.

Fourier transformation of the explicit first term in (GC.9) gives

\[
\widehat q_\beta^{\,\mathcal F}(p)
=e^{-p^2/2}\left[1+\frac{p^4-6p^2}{24\beta}\right]
+O(\beta^{-2}).
\tag{GC.10}
\]

Rather than relying on a nonuniform Fourier remainder, convolve the Gaussian-envelope version of (GC.9) four times. Terms with two first-order errors, or one remainder, obey a polynomial-Gaussian \(O(\beta^{-2})\) bound. Four convolutions therefore have first correction
\(e^{2D^2}(D^2+D^4/6)\). The same cosine integral gives

\[
\left(I_0/I_1\right)^4=1+2/\beta+O(\beta^{-2}),
\]

which supplies the \(+2\) in (GC.6).

### 3.2 Periodization, reflection, magnetic multiplier, and Haar

The scaled circle kernel is the periodization of
\(\widehat q_\beta^{*4}\) at period \(2\pi\sqrt\beta\). On
\(0<x,y\le\delta\sqrt\beta\), every nonzero image of \(x-y\) or \(x+y\) has distance at least
\((2\pi-2\delta)\sqrt\beta\), so its polynomial-Gaussian envelope is \(O(e^{-c'\beta})\). On the complementary endpoint region at least one magnetic factor has Gaussian-small mass; uniformly on the whole chart,

\[
M_\beta(x/\sqrt\beta)\le e^{-x^2/\pi^2}.
\tag{GC.11}
\]

The periodized kinetic kernel is bounded uniformly after scaling, by (GC.9) and its Gaussian envelope. Thus the complete weighted Hilbert–Schmidt contribution from the endpoint region is exponentially small. This also pays the possible reflected image near \(x+y=2\pi\sqrt\beta\); dropping that image without the endpoint factors would be invalid.

The half-line kernel is the difference of the direct and reflected kernels. Finally the same cosine estimate gives

\[
M_\beta(x/\sqrt\beta)
=m_0(x)\left[1+\frac{x^4}{48\beta}\right]
+O\!\left(\beta^{-2}(1+x^8)e^{-c x^2}\right).
\tag{GC.12}
\]

Outside the compact chart, the zero extension differs from the displayed Gaussian terms only exponentially. Multiplying (GC.8)–(GC.12), with any fixed polynomial weights, proves (GC.7). There is no unexpanded noncommuting word: the correction from the right magnetic multiplier remains \(T_0x^4/48\), while the left one is \(x^4T_0/48\).

For direct kernel checks, put
\(g_4(z)=(8\pi)^{-1/2}e^{-z^2/8}\). The order-one kinetic correction is

\[
\left(2+D^2+\frac16D^4\right)g_4(z)
=\left(\frac{57}{32}+\frac{3z^2}{64}+\frac{z^4}{1536}\right)g_4(z).
\tag{GC.13}
\]

Subtract its reflected value and then add the two magnetic terms. This is used independently in the numerical kernel diagnostic.

## 4. Actual Perron vector and its unavoidable non-Gaussian component

Let

\[
\omega=1/\sqrt2,\qquad r=3-2\sqrt2,\qquad
u_0(x)=2\omega^{3/4}\pi^{-1/4}x e^{-\omega x^2/2}.
\]

Mehler's formula, or direct Gaussian integration, gives the odd oscillator eigenvalues of \(T_0\):

\[
\lambda_j=r^{\,2j+3/2},\qquad j=0,1,\ldots,
\quad \lambda_*=r^{3/2}.
\tag{GC.14}
\]

Define the orthogonal radial polynomials

\[
p_3(x)=x^2-\frac{3}{2\omega},\qquad
p_5(x)=x^4-\frac{5x^2}{\omega}+\frac{15}{4\omega^2},
\]
\[
a_3=\frac{\sqrt2}{32}+\frac{55}{384},\qquad
a_5=\frac{23\sqrt2}{1536}.
\tag{GC.15}
\]

They are the ratios of odd Hermite functions of degrees \(3,5\) to the degree-one ground function. In the measure \(u_0^2dx\),

\[
E_0p_3=E_0p_5=E_0(p_3p_5)=0,\quad
E_0p_3^2=3,\quad E_0p_5^2=30.
\tag{GC.16}
\]

**Theorem GC-B.** If \(u_\beta\) is the normalized positive Perron vector of the actual rescaled operator, with positive inner product with \(u_0\), then for every fixed \(j\),

\[
\left\|x^j\left[u_\beta-u_0-\beta^{-1}u_0
\bigl(a_3p_3+a_5p_5\bigr)\right]\right\|_2
=O_j(\beta^{-2}),
\tag{GC.17}
\]

Equivalently,

\[
\boxed{u_\beta=u_0\left[1+\frac{a_3p_3+a_5p_5}{\beta}\right]
+O_{L^2_j}(\beta^{-2}).}
\tag{GC.18}
\]

The actual Perron root satisfies

\[
\lambda_\beta=\lambda_*
\left[1+\frac{\ell_1}{\beta}+O(\beta^{-2})\right],
\qquad
\ell_1=\frac{153}{64}-\frac{3\sqrt2}{8}.
\tag{GC.19}
\]

### Proof of the coefficients and the weighted remainder

The eigenvalue in (GC.14) is simple and isolated. The operator-norm consequence of (GC.7), together with the standard reduced-resolvent expansion for a simple isolated eigenvalue, gives the unweighted expansion with \(O(\beta^{-2})\) remainder. This uses the general perturbation mechanism in Kloeckner, Proposition 4.2 and §4; it supplies no Wilson estimate. All Wilson input is in GC-A.

The coefficients can be checked without an abstract perturbation theorem. Write
\(a=(1+\sqrt2)/4\). The exact heat integral is

\[
e^{2D^2}(x e^{-a x^2})
=(1+8a)^{-3/2}x
\exp\!\left[-\frac{a x^2}{1+8a}\right].
\tag{GC.20}
\]

The right \(x^4\) term is obtained by twice differentiating (GC.20) with respect to \(a\); the \(D^2,D^4\) terms are obtained by differentiating in \(x\). Direct simplification gives

\[
\frac{T_1u_0}{\lambda_*u_0}
=\ell_1+(1-r^2)a_3p_3+(1-r^4)a_5p_5.
\tag{GC.21}
\]

The reduced resolvent divides the degree-three and degree-five components by
\(\lambda_*(1-r^2)\) and \(\lambda_*(1-r^4)\), respectively. Orthogonality (GC.16) fixes the normalization. This proves (GC.18) unweighted.

For clarity, an unweighted eigenvector estimate alone would not justify moment asymptotics. Let
\(w_\beta=u_0+\beta^{-1}u_0(a_3p_3+a_5p_5)\) and use the exact eigenvector equation. GC-A gives
\(\|x^j\widetilde A_\beta\|<C_j\) and gives the first-order residual of \(w_\beta\) in weighted norm as \(O_j(\beta^{-2})\). Since
\(\lambda_\beta\ge\lambda_*/2\), writing
\[
\lambda_\beta(u_\beta-w_\beta)
=\widetilde A_\beta(u_\beta-w_\beta)
+(\widetilde A_\beta-\lambda_\beta)w_\beta
\]
and using the already-proved unweighted \(O(\beta^{-2})\) bound yields
\(\|x^j(u_\beta-w_\beta)\|_2=O_j(\beta^{-2})\). This proves the weighted assertion.

## 5. Cumulants in the exact Haar-unitary configuration representation

Let \(\Psi_\beta\) be the radial three-dimensional wavefunction corresponding to \(u_\beta\), normalized in Lebesgue \(L^2(\mathbb R^3)\) after zero extension. Its limit is

\[
g_0(X)=(\omega/\pi)^{3/4}e^{-\omega |X|^2/2}.
\]

All cumulants here concern the actual configuration-space \(A\) Perron vector. They are not asserted for the different kinetic-Gram \(G\) representation without its actual intertwining map.

Thus its actual probability law is \(|\Psi_\beta(X)|^2dX\), rather than an independently imposed reference measure. The expansion is

\[
\Psi_\beta(X)
=g_0(X)\left[1+\frac{a_3p_3(|X|)+a_5p_5(|X|)}{\beta}\right]
+O_{L^2_j}(\beta^{-2}).
\tag{GC.22}
\]

Every fixed moment follows from GC-B by Cauchy–Schwarz with a sufficiently high polynomial weight. Rotational symmetry gives
\(E X_1^2=E|X|^2/3\) and \(EX_1^4=E|X|^4/5\). Therefore

\[
v_\beta:=EX_1^2
=\frac1{\sqrt2}
+\frac{\sqrt2/16+55/192}{\beta}
+O(\beta^{-2}),
\tag{GC.23}
\]
\[
\boxed{\kappa_\beta
: =EX_1^4-3(EX_1^2)^2
=\frac{23\sqrt2}{128\,\beta}+O(\beta^{-2})>0}
\tag{GC.24}
\]

for all sufficiently large \(\beta\). The invariant radial fourth cumulant is

\[
\kappa_\beta^{\rm rad}
: =E|X|^4-\frac53(E|X|^2)^2
=5\kappa_\beta
=\frac{115\sqrt2}{128\,\beta}+O(\beta^{-2}).
\tag{GC.25}
\]

The degree-three component changes the covariance; it cancels from (GC.24). The nonzero cumulant comes precisely from the degree-five component.

### A global coordinate variant that removes chart-support artefacts

This paragraph provides the tail input to the parent's separate correlated-Gaussian argument. It is a corollary, not another event. Replace \(r=\sqrt\beta\theta\) outside the northern hemisphere by the monotone radial coordinate

\[
r(\theta)=
\begin{cases}
\sqrt\beta\,\theta,&0\le\theta\le\pi/2,\\
\dfrac{\pi\sqrt\beta}{2}
\left[1-\log\dfrac{2(\pi-\theta)}{\pi}\right],
&\pi/2<\theta<\pi.
\end{cases}
\tag{GC.26}
\]

It defines an exact radial Haar unitary onto \(L^2(\mathbb R^3)\), disregarding Haar-null endpoints. It agrees with the preceding chart near the identity.

To pay the outer region in the actual state, return to the Haar-normalized eigenfunction \(f_\beta\). The eigenvector equation, Cauchy–Schwarz, and convolution contraction give

\[
|f_\beta(U)|
\le\lambda_\beta^{-1}M_\beta(U)
\|p_\beta^{*4}\|_2
\le C\beta^{3/4}e^{-\beta(1-\operatorname{Re}U)/2},
\tag{GC.27}
\]

because
\(\|p_\beta\|_2^2=F_0(2\beta)/F_0(\beta)^2\le C\beta^{3/2}\).
This scalar Bessel bound also follows from the same one-dimensional Laplace estimate already proved. Since \(1-\cos\theta\ge1\) on the outer hemisphere and its logarithmic radial moments are integrable against \(\sin^2\theta\,d\theta\),

\[
\int_{\theta>\pi/2}r(\theta)^j|f_\beta|^2\,dH
\le C_j\beta^{(j+3)/2}e^{-\beta}.
\tag{GC.28}
\]

In particular the eighth-moment tail is \(O(\beta^{11/2}e^{-\beta})\). All coefficients and weighted moment conclusions (GC.23)–(GC.25) are unchanged in this global coordinate. This avoids silently discarding the probability that at least one of \(M\) chart coordinates lies outside a local ball.

## 6. Best Gaussian width: exact leading loss

Consider normalized radial Gaussian trial amplitudes

\[
u_\alpha(x)=2\alpha^{3/4}\pi^{-1/4}x e^{-\alpha x^2/2},
\quad \alpha>0.
\tag{GC.29}
\]

On the actual compact chart, restrict and normalize this vector; equivalently pull it back using the exact Haar unitary. For \(\alpha\) near \(\omega\), this differs from the full half-line vector by \(O(e^{-c\beta})\). Such vectors are legitimate physical \(L^2\) states. If a smooth cutoff is desired near the chart boundary, it changes all displayed asymptotics only exponentially.

Their tangent is

\[
\left.\partial_\alpha u_\alpha\right|_{\alpha=\omega}
=-\frac12p_3u_0.
\tag{GC.30}
\]

The optimal first-order width is therefore

\[
\alpha_\beta=\omega-\frac{2a_3}{\beta}+O(\beta^{-2}).
\tag{GC.31}
\]

It cancels the degree-three component and cannot cancel \(a_5p_5u_0/\beta\).

For completeness, this is optimization over all widths, not a local stationary-point claim. The cold Gaussian overlap is

\[
|\langle u_\omega,u_\alpha\rangle|^2
=\left(\frac{2\sqrt{\omega\alpha}}{\omega+\alpha}\right)^3.
\tag{GC.32}
\]

It has a unique maximum one at \(\alpha=\omega\) and tends to zero at both endpoints of \((0,\infty)\). The compact restriction does not create an escaping optimizer: if \(L=\pi\sqrt\beta\) and \(\alpha\le1\), its squared unnormalized norm is bounded below by \(c\min(L^3,\alpha^{-3/2})\), while its inner product numerator with \(u_0\) is bounded above by a constant. Thus its overlap is at most \(C\max(\alpha^{3/4},L^{-3/2})\). For \(\alpha\to\infty\), direct Gaussian integration bounds the overlap by \(C\alpha^{-3/4}\). On every compact positive width interval the restriction error is exponentially small. The uniform \(L^2\) convergence from GC-B, and the existence of a trial with loss \(O(\beta^{-2})\), consequently force any optimizing sequence into a fixed neighborhood of \(\omega\). The triangle inequality for normalized amplitudes and the strictly positive local quadratic loss in (GC.32) then force
\(|\alpha-\omega|=O(\beta^{-1})\). Uniform Taylor expansion in that neighborhood is valid. Orthogonality (GC.16) gives

\[
1-F_\beta^{\rm G}
=\frac{30a_5^2}{\beta^2}+O(\beta^{-3}),
\qquad
c_F:=30a_5^2=\frac{2645}{196608}.
\tag{GC.33}
\]

For the actual Rayleigh fraction, define

\[
R_\beta^{\rm G}
=\sup_{\alpha>0}
\frac{\langle u_\alpha,\widetilde A_\beta u_\alpha\rangle}
{\lambda_\beta},
\]

using normalized compact-chart trials. The cold class spectral gap and GC-A again force an optimizing sequence into the neighborhood just treated. The exact positive gap form

\[
1-\langle v,\widetilde A_\beta v\rangle/\lambda_\beta
=\langle v,(I-\widetilde A_\beta/\lambda_\beta)v\rangle
\]

and the degree-five eigenvalue ratio \(r^4\) give

\[
1-R_\beta^{\rm G}
=\frac{c_R}{\beta^2}+O(\beta^{-3}),\qquad
c_R=(1-r^4)c_F>0.
\tag{GC.34}
\]

The width minimizing Rayleigh loss has the same first-order shift as (GC.31); the different positive weights on the orthogonal Hermite components do not mix them.

## 7. Exact transfer to a connected Wilson cactus

Take \(M\) filled four-link squares, connected at designated roots by a tree of \(M-1\) original Wilson bridge links. All original kinetic, magnetic and Gauss factors remain present. This graph can have bounded degree by using a chain of roots; no growing-degree identification is necessary. It has no additional cross-cell magnetic faces and is not a filled planar rectangle or three-dimensional box.

The exact inherited BW4/NR3-D tree integration gives, on complete rooted holonomies,

\[
A_{\beta,M}
=(A_\beta^{\rm raw})^{\otimes M}\mathcal R_\beta\Pi.
\tag{GC.35}
\]

Here \(\mathcal R_\beta\) is the actual correlated bridge conjugation channel and \(\Pi\) is the final common Gauss projection. The positive contraction
\(\mathcal R_\beta\Pi\) commutes with all local class magnetic multipliers and central convolutions. It fixes every product of class functions. This is an exact operator identity. It does not say that all physical rooted degrees of freedom or all physical observables are independent.

BW4's full angular-sector comparison puts the local raw Perron vector in the class sector. The cold full raw three-dimensional Gaussian has second eigenvalue ratio \(r<1/3\). The complete fixed-cell SK1 convergence thus gives a single \(\beta_0\), independent of \(M\), for which

\[
\lambda_1(A_\beta^{\rm raw})/\lambda_\beta<1/3
\quad(\beta\ge\beta_0).
\tag{GC.36}
\]

The product of the local Perron vectors is fixed by the bridge channel and Gauss projection and attains the tensor upper bound. Hence the actual complete connected Perron root and normalized vacuum are

\[
\lambda_{\beta,M}=\lambda_\beta^M,\qquad
\Omega_{\beta,M}=u_\beta^{\otimes M},
\tag{GC.37}
\]

in the exact class-product subspace. All additional rooted angular physical sectors remain in the complementary operator. Since the positive bridge contraction commutes with the tensor transfer, the orthogonal complement of this vacuum has norm at most
\(\lambda_\beta^M/3\) for \(\beta\ge\beta_0\). Thus this actual graph has a volume-uniform complete spectral contraction.

Allow each cell its own Gaussian width. Products of these trial vectors are also fixed by the bridge channel. Consequently both their overlaps and Rayleigh fractions factor **exactly**:

\[
F_{\beta,M}^{\rm G}=(F_\beta^{\rm G})^M,\qquad
R_{\beta,M}^{\rm G}=(R_\beta^{\rm G})^M.
\tag{GC.38}
\]

Substituting (GC.33)–(GC.34), with constants independent of \(M\), gives

\[
\log F_{\beta,M}^{\rm G}
=-c_F\frac{M}{\beta^2}+O(M/\beta^3),
\qquad
\log R_{\beta,M}^{\rm G}
=-c_R\frac{M}{\beta^2}+O(M/\beta^3).
\tag{GC.39}
\]

These are joint estimates, not successive-limit assertions:

| Joint growth | Best product Gaussian fidelity | Best product Gaussian Rayleigh fraction |
|---|---|---|
| \(M/\beta^2\to0\) | \(1\) | \(1\) |
| \(M/\beta^2\to t\in(0,\infty)\) | \(e^{-c_Ft}\) | \(e^{-c_Rt}\) |
| \(M/\beta^2\to\infty\) | \(0\) | \(0\) |

In the last row the error in (GC.39) is smaller than the leading logarithm by \(O(1/\beta)\), even if the unnormalized error \(M/\beta^3\) itself diverges.

This disproves an \(M\)-uniform upgrade of fixed-cell Gaussian vacuum convergence even after width adjustment. For any normalized comparison operator \(S_{\beta,M}\) on the same Hilbert space that fixes such a trial \(v\) with eigenvalue one,

\[
\left\|\frac{A_{\beta,M}}{\lambda_{\beta,M}}-S_{\beta,M}\right\|
\ge1-\frac{\langle v,A_{\beta,M}v\rangle}{\lambda_{\beta,M}}.
\tag{GC.40}
\]

Thus any comparison with one of these Gaussian Perron vectors has norm error tending to at least one along \(\beta=C\log M\). This statement is restricted to the specified comparator and exact common Hilbert space. An arbitrary globally correlated Gaussian requires the parent's separate argument; it is not proved by tensorizing (GC.33).

## 8. A finite-order repair and why it does not close the physical gate

The local non-Gaussian polynomial correction is explicit:

\[
h(x)=a_3p_3(x)+a_5p_5(x).
\]

Explicitly,
\[
h(x)=\frac{23\sqrt2}{1536}x^4+
\left(\frac{\sqrt2}{32}-\frac5{768}\right)x^2
-\frac3{32}-\frac{105\sqrt2}{1024}.
\]
Its quartic and quadratic coefficients are positive, and

\[
\min_{x\ge0}h(x)=h(0)
=-\frac3{32}-\frac{105\sqrt2}{1024}>-1.
\tag{GC.41}
\]

Therefore \(u_0(1+h/\beta)\) is positive for \(\beta\ge1\). Restrict it to the compact chart and normalize. GC-B shows that this repaired local trial has vector error \(O(\beta^{-2})\), hence infidelity and actual Rayleigh loss \(O(\beta^{-4})\). Its exact product on the actual connected cactus has total loss bounded by

\[
1-F_{\beta,M}^{(1)}\le C M\beta^{-4},\qquad
1-R_{\beta,M}^{(1)}\le C'M\beta^{-4}.
\tag{GC.42}
\]

This is an explicit local repair retaining the actual fourth-cumulant information. It moves the sufficient product threshold to \(M=o(\beta^4)\). Its present error bound gives no uniform guarantee on \(\beta\sim\log M\). No statement that every finite-order repair must fail, or that an all-orders summation succeeds, is proved here.

The next useful task on a filled box is to keep its actual local higher-cumulant and signed interaction data, then prove a local-observable or source-relative comparison whose error depends on the relevant support and correlations. A global Gaussian norm comparison on an extensive state is substantially stronger and is already false on the control graph above.

### 8.1 Actual compact U(1) control

The same four-original-link, one-magnetic-face model for U(1) has exact link Fourier coefficients \(I_n/I_0\), \(n\in\mathbb Z\). Its Perron vector is even under \(\theta\mapsto-\theta\). After the exact flat-Haar scaling, the full-line cold operator is the same \(T_0\), but the Perron vector is the degree-zero Hermite function and the first correction has **no \(+2\)**:

\[
T_1^{\rm U(1)}
=m_0e^{2D^2}(D^2+D^4/6)m_0
+(x^4T_0+T_0x^4)/48.
\tag{GC.44}
\]

The proof of GC-A applies directly, now without the sine reflection or \(I_0/I_1\) factor. Put
\[
p_2=x^2-\frac1{2\omega},\qquad
p_4=x^4-\frac{3x^2}{\omega}+\frac3{4\omega^2}.
\]
The actual U(1) Perron correction is
\[
g_0^{\rm U(1)}(x)
\left[1+\frac{b_2p_2+b_4p_4}{\beta}\right]
+O_{L^2_j}(\beta^{-2}),
\quad
b_2=\frac{\sqrt2}{32}+\frac{11}{128},\quad
b_4=\frac{23\sqrt2}{1536}.
\tag{GC.45}
\]
Its relative Perron-root correction is \(5/64-\sqrt2/8\). These coefficients follow by replacing the heat formula (GC.20) with
\((1+8a)^{-1/2}e^{-a x^2/(1+8a)}\), retaining both magnetic terms, and decomposing in the degree-zero, degree-two and degree-four Hermite functions.

Since \(E_0p_2^2=1\), \(E_0p_4^2=6\), and \(E_0p_2p_4=0\), optimizing the Gaussian width leaves
\[
1-F_\beta^{{\rm G},{\rm U(1)}}
=\frac{529}{196608\,\beta^2}+O(\beta^{-3}),
\]
\[
\boxed{EX^4-3(EX^2)^2
=\frac{23\sqrt2}{128\,\beta}+O(\beta^{-2}).}
\tag{GC.46}
\]
The one-coordinate cumulant is the same positive leading coefficient as in the actual SU(2) control. The different fidelity coefficient comes from the radial multiplicity. The checker independently evaluates the original continuous U(1) cosine magnetic matrix and its finite-coupling vacuum.

This explicit Abelian control establishes the limitation of the mechanism. A massive Gaussian has an exact Gaussian vacuum and no such cumulant; both compact Wilson controls have a positive quartic correction. Maxwell's soft modes and the non-Abelian long-distance dynamical input remain separate issues. The present theorem therefore neither proves nor disproves Yang–Mills mass generation.

## 9. Verification and remaining dependencies

The executable check_gc.py derives (GC.21) symbolically, checks the Hermite orthogonality and the Gaussian tangent, and computes the cumulant and loss coefficients independently by exact Gaussian integration. It also uses the actual continuous-Haar sine magnetic matrix, not a finite group surrogate:

\[
(M_\beta^2)_{kl}
=e^{-\beta}\bigl[I_{|k-l|}(\beta)-I_{k+l}(\beta)\bigr].
\tag{GC.43}
\]

The finite spectral diagnostic uses
\[
G_{kl}=
\left(I_k/I_1\right)^2
(M_\beta^2)_{kl}
\left(I_l/I_1\right)^2
\]
and maps its Perron vector back to the actual \(A\)-space by
\(M_\beta K_\beta^2/\sqrt{\lambda_\beta}\). Independent continuous quadratures verify selected magnetic matrix entries. Refinements verify the moment and overlap calculations. The code also evaluates the actual rescaled sine kernel against (GC.6) on a fixed interval, with unweighted and \(x^4\)-weighted Hilbert–Schmidt diagnostics.

For truncation \(k\le R\), since \(0\le M_\beta^2\le I\), the high-high block is bounded by \(c_{R+1}^4\), while the complete compression error is bounded by
\(2c_{R+1}^2+c_{R+1}^4\). These analytic inequalities are evaluated in floating point in the diagnostics; they are not interval certificates.

The full proof uses no spectral truncation, numerical gap assumption, or independent sampling of the actual connected graph. Its inherited dependencies are the exact rooted cactus bridge/Gauss identity and the complete fixed-cell cold convergence, both with their documented scope.

Still open:

- An explicit joint finite-\(\beta\), growing-\(L\) comparison for the actual filled planar rectangle or the three-dimensional filled box.
- An actual interacting low-energy source-relative error estimate that retains multiplicity, phase, electric sectors and signed dynamics.
- The complete fixed-positive-physical-time residual contraction on the target four-dimensional Wilson refinement path.
- Independent external-model audit, a Lean proof, and certified four-dimensional spectra.

One linked event is retained. The operator expansion, coefficients, optimized-width loss, cumulant, exact connected-graph amplification and first-order repair are parts or corollaries of that event, not separate ETD credits.
