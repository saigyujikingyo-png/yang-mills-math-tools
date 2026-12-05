# Exact second-color toron dependence and the limitation of nonwinding elimination

This continues [COL-71 at 51ed5183cc2acc7f291f85063a5f40b7b5586a50](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/51ed5183cc2acc7f291f85063a5f40b7b5586a50/research/frontier-method-distillation-2026-12-03/gccr-weighted-column-elimination-1205/MATH.md). There is an exact second-color integral on the original periodic raw temporal representative whose retained action distinguishes generic commuting torons. It sees an adjoint winding holonomy through an entire spatial strip. That dependence cannot arise from a union of nonwinding interaction components. Center-related torons stay exactly degenerate as retained background values. None of these action comparisons is a ground-subtracted physical spectral comparison.

## 1. An exact criterion for insensitivity to flat holonomy

Take the action in the raw temporal representative, and integrate any specified set of original link-time variables \(A\) against product Haar, holding the retained configuration at a static flat spatial background. Partition the original action terms reading variables in \(A\) into components by joining terms that share an integrated variable. For a component let its frozen spatial support consist of all retained links read in its terms, including any fixed open-time endpoint links that occur in its electric terms.

Suppose the background restricted to each such support has trivial holonomy on every cycle. It then admits vertex frames on that support which set every frozen link there to identity. Choose the frames by transport from a root in each connected component of the frozen support. Path independence follows from the trivial cycle holonomies. Extend those frames arbitrarily to the other vertices of the interaction component. Make the component's own time-independent gauge change on its integrated variables. This preserves Haar, spatial plaquette factors and adjacent-time chord factors, and puts the frozen variables in those factors at identity. Different interaction components use disjoint integrated variables, so their gauge changes may be chosen independently even if they touch the same frozen variable. Terms containing only retained variables are already maximal for static flat backgrounds. Consequently the exact integrated weight at this background equals its weight at the identity. For open time with compatible flat endpoints this compares the unnormalized conditional action, with no assertion about normalization across different exteriors.

In particular the hypothesis holds if each frozen support has no cycle with nonzero winding, since contractible loops have trivial holonomy in a flat connection. This is a statement about each whole component of the union to be integrated, not the range of individual interaction terms. Fubini identifies repeated exact marginalization with the simultaneous integral over the union. A sequence of individually local updates can therefore acquire holonomy dependence once a component connects a complete winding path.

## 2. A second genuine color whose joint deletion wraps a spatial direction

Use a periodic spatial box of periods \(L_1,L_2,L_3\ge4\) with \(L_2,L_3\) even, periodic raw time length \(T_{\rm p}\ge4\), and \(\beta>0\). The periodic raw time representative fixes the temporal-link seam to identity as an auxiliary integral, without integrating a temporal holonomy. Retain the ordinary spatial plaquette half traces and ordinary time-neighbor quaternion dot products. Take direction-one link columns in the sets
\[
 I_1=\{n_2\ \textrm{even},\ n_3\ \textrm{even}\},\qquad
 I_2=\{n_2\ \textrm{odd},\ n_3\ \textrm{even}\}.
\]
Each color is conflict independent for the original spatial plaquettes. Their union is not independent. Hold everything outside their union at static spatially uniform commuting link values \(U_1,U_2,U_3\). Choose a shared unit imaginary axis for these values. Each fixed \((n_1,n_3)\) with even \(n_3\) now supplies an independent integrated strip, with variables \(q_{j,t}\) in the direction-one columns \(j=n_2\in\mathbb Z/L_2\) at time \(t\in\mathbb Z/T_{\rm p}\).

Use \(q_{j,t}=a_{j,t}U_1\) and put \(R=\operatorname{Ad}(U_2)\) acting on real quaternions. A \(12\) plaquette with two active links contributes \(a_{j,t}\cdot R a_{j+1,t}\). The two \(13\) plaquettes incident to each active link, whose other direction-one link has odd \(n_3\), contribute \(2\operatorname{Re}a_{j,t}\). This uses that \(U_1,U_3\) commute and includes both orientations of the active link in the two plaquettes. The time interaction contributes \(a_{j,t}\cdot a_{j,t+1}\). All untouched terms have values independent of the static commuting background. Thus a strip has the exact partition integral
\[
Z_\beta(R)=\int
 \exp\!\left[\beta\sum_{j,t}
  \big(a_{j,t}\cdot R a_{j+1,t}
      +a_{j,t}\cdot a_{j,t+1}
      +2\operatorname{Re}a_{j,t}\big)\right]\,da .              \tag{1}
\]
There are \(L_1L_3/2\) such strips. This is the result of an exact integration over the two original colors. It makes no claim that the second color is independent in the first effective measure.

Put \(a_{j,t}=R^{-j}b_{j,t}\), which moves the spatial twist to a single seam with
\(\Omega=R^{L_2}=\operatorname{Ad}(U_2^{L_2})\). A row \(b\) has \(T_{\rm p}\) time entries. On its product Haar space define
\[
 W(b)=\beta\sum_t b_t\cdot b_{t+1}+2\beta\sum_t\operatorname{Re}b_t,\qquad
 A(b,b')=e^{W(b)/2}\exp\!\left(\beta\sum_t b_t\cdot b'_t\right)e^{W(b')/2}.
\]
Every internal \(j\)-edge gives \(A\) and the seam gives \(A(b_{L_2-1},\Omega b_0)\), with \(\Omega\) applied to the entire row. The first-color integral over the even \(j\)'s now replaces adjacent copies of \(A\) by \(A^2\), leaving a twisted nearest-neighbor ring on the odd \(j\)'s. At the seam this uses \(A(\Omega b,\Omega b')=A(b,b')\). Integrating the second color therefore gives exactly
\[
 Z_\beta(\Omega)=\operatorname{Tr}\big((A^2)^{L_2/2}U_\Omega\big)
                =\operatorname{Tr}\big(A^{L_2}U_\Omega\big),
 \qquad (U_\Omega g)(b)=g(\Omega^{-1}b).                         \tag{2}
\]
The trace-kernel contraction is justified by writing it as the trace of two Hilbert–Schmidt factors. Thus (2) is a nonlocal winding interaction created in the real second marginal. An untwisted replacement of \(A^2\) would lose this effect.

### Strict dependence and center periodicity

The electric row kernel in \(A\) is a positive trace-class operator. Its Taylor expansion is a sum of positive Gram operators of tensor-product coordinate monomials, with summable diagonal integrals. Every degree at every time has strictly positive coefficient for \(\beta>0\). Hence a vector in its kernel has zero inner product with every such monomial. These polynomials are dense by Stone–Weierstrass, so the kernel is zero. Multiplication by \(e^{W/2}\) is boundedly invertible, proving the same for \(A\). The rotation \(U_\Omega\) commutes with \(A\). The path integral (1) is strictly positive and real. Consequently
\[
 Z_\beta(I)-Z_\beta(\Omega)
   =\tfrac12\operatorname{Tr}\!\left(A^{L_2}(I-U_\Omega)^*(I-U_\Omega)\right)
   =\tfrac12\|(I-U_\Omega)A^{L_2/2}\|_{\rm HS}^2 .               \tag{3}
\]
Because \(A^{L_2/2}\) has dense range, this difference is positive exactly when \(\Omega\ne I\). A nontrivial adjoint rotation acts nontrivially already on an imaginary coordinate of one time entry. At \(U_2^{L_2}=\pm\mathbf1\) the two integrals are exactly equal. Thus the induced action penalty relative to the center-valued holonomy is \((L_1L_3/2)\log[Z_\beta(I)/Z_\beta(\Omega)]>0\) for noncentral \(U_2^{L_2}\).

The frozen \(U_2\) links run around the entire second-axis circle in the strip support. Equation (3) is consistent with §1 because that support cannot in general be flattened at fixed retained data by a periodic gauge transformation. Independently of the strip example, every exact periodic raw marginal preserves the spatial center twist acting simultaneously at all times. An open-time marginal is equivariant if the exterior is transformed as well. Plaquettes have even incidence with its sign sheet and the two endpoints of each electric term receive the same sign. Haar integration over any chosen subset commutes with that symmetry. Along uniform commuting backgrounds a shift \(U_2\mapsto e^{i\pi/L_2}U_2\) is a center sheet followed by a periodic site gauge change. Hence no exact deletion of this type selects one of the two center-related flat values at the action level.


For fixed \(\beta,T_{\rm p}\), the strict difference is small for a sufficiently long individual strip. If \(\lambda_0\) is the top eigenvalue of \(A\), its unique positive Perron vector is fixed by \(U_\Omega\). Let \(\rho<1\) be the norm of \(A/\lambda_0\) on that vector's orthogonal complement. From (3) and \(Z_\beta(I)\ge\lambda_0^{L_2}\),
\[
0\le\frac{Z_\beta(I)-Z_\beta(\Omega)}{Z_\beta(I)}
\le 2\,\rho^{L_2-1}\operatorname{Tr}(A/\lambda_0).
\]
This estimates the ratio for one strip. Neither \(\rho\) nor its prefactor is treated as uniform in the time length or the coupling.

## 3. Fixed-strip weak-coupling diagnostic

There is an explicit leading ratio for this exact two-color integral with \(L=L_2\) and \(T=T_{\rm p}\) held fixed. Let \(\varphi\) be the rotation angle of \(\Omega\) about its fixed imaginary axis. In the seam variables the score is at most \(4LT\), with unique maximum \(b_{j,t}=\mathbf1\), since the unary field is positive at every site and each dot product is at most one. In imaginary coordinates near identity, writing \(b=(\sqrt{1-|v|^2},v)\), its deficit to quadratic order is
\[
 \frac12\sum_{\textrm{spatial strip bonds}}|v_j-\Omega_{j,j+1}v_{j+1}|^2
 +\frac12\sum_{\textrm{time bonds}}|v_t-v_{t+1}|^2
 +\sum_{j,t}|v_{j,t}|^2,
\]
where the only nonidentity \(\Omega_{j,j+1}\) is at the seam. The quadratic form is strictly positive due to the last term. The chart Haar factors are smooth and positive at zero. The unary deficit and compactness give a Gaussian integrable bound in the \(\sqrt\beta\,v\) coordinates and exponential suppression of the complement of any fixed chart. The ratio therefore tends to the finite Gaussian determinant ratio of \(2I+\Delta_{\rm time}+\Delta_{\rm space}^\Omega\).

The axial component is unchanged. Treat the two transverse imaginary coordinates as one complex vector. With time frequencies \(\omega_\ell=2\pi\ell/T\), the spatial symbol is \(4+\lambda_\ell-2\cos((2\pi k+\varphi)/L)\), where \(\lambda_\ell=2-2\cos\omega_\ell\). Factoring each term using \(e^{\gamma_\ell}\), \(\cosh\gamma_\ell=2+\lambda_\ell/2\), gives the complex determinant over \(k\) as \(2(\cosh(L\gamma_\ell)-\cos\varphi)\). The real transverse determinant is its square. Cancellation of Gaussian factors between twists yields
\[
 \lim_{\beta\to\infty}\log\frac{Z_\beta(I)}{Z_\beta(\Omega)}
    =\sum_{\ell=0}^{T-1}
       \log\frac{\cosh(L\gamma_\ell)-\cos\varphi}
                    {\cosh(L\gamma_\ell)-1}.                 \tag{4}
\]
This is an actual fixed-strip asymptotic for the periodic auxiliary integral, not for the physical temporal transfer. It displays only a spatial winding dependence, and only in the holonomy carried by the deleted strip. The Laplace remainder here is used at fixed \(L,T\) and supplies no matching uniform over growing space-time boxes.

## 4. What remains for the physical vacuum

The trace in (2) is along the second **spatial** direction in an auxiliary integral. Its Perron data are not the physical time spectrum. The construction fixes other colors at flat values, calculates their retained weight, and does not integrate their dynamical fluctuations or perform a subtraction of the true physical vacuum. It also gives a comparison of two retained densities in one fixed actual open-time Wilson conditional. Fix the nearest exterior slices to have all direction-one links equal to \(U_1\) at both ends and all direction-three links equal to \(U_3\). Fix their direction-two links to a common unit quaternion \(V\) at the earlier end and \(-V\) at the later end. Take \(V\) in the same commuting subgroup; both fixed slices are flat. Compare different static \(U_2\)'s in the retained interior of this same slab. The two fixed exterior interactions for every retained direction-two link cancel, since \(V\cdot U_2+U_2\cdot(-V)=0\). For each active column the two boundary interactions add \(\beta\operatorname{Re}a_{j,1}+\beta\operatorname{Re}a_{j,T}\) to the internal open-time electric terms. Absorb them in \(W\), whose common-conjugation invariance persists. All other retained action factors are independent of \(U_2\). Thus (2)–(3) hold with this open-time row operator and give the same strict difference of marginal log weights in a single normalized actual conditional law. The conditioning is on fixed neighboring slices of the real stationary path; no physical trace identity for the periodic raw integral is required. This still does not give a ground-subtracted physical spectral comparison.

The [original-Wilson winding-source estimate](PROOF.md) gives an independent limitation. For a cubic spatial torus with fixed \(L\), the true dimensionless ground-subtracted physical gap on the complete periodic gauge-invariant space is at most \(O_L(\beta^{-1})\); an actual source in a nontrivial center electric-flux sector witnesses this. This is consistent with (3), which prices noncentral adjoint holonomy and has zero action difference at center-related values. It excludes turning a single-well \(O(\beta^{-1/3})\) oscillator excitation scale into a lower bound on that complete physical space at fixed \(L\). It gives no upper bound on a specified center-neutral excitation and no exclusion of a positive mass on the matched continuum trajectory.

Run **python3 latest_check.py** to reproduce **LATEST-CHECKS.json**. It checks the exact quaternion strip and seam action on a spatial lattice, the finite positive trace identity with a nontrivial charge sector, and the finite determinant formula. These deterministic controls do not calculate the Wilson strip integrals or the physical spectrum.
