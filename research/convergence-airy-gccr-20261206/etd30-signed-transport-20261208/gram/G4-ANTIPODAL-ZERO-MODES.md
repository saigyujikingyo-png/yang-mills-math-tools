# G4 — two collective zero modes in an actual coherent Wilson band

Status: PROVED-DRAFT, deterministic full conditional band. This is an exact family of allowed frozen exteriors, not an assertion about its probability under the actual outer law.

## 1. The single-chart obstruction

G2/G3 use a strongly convex fluctuation measure in one affine chart. Small individual plaquette deficits do not justify that assumption for every relative-center boundary condition. The relevant geometric warning is conjugacy of antipodal points on the sphere; the continuum fact is stated in Christian Bär's [Differential Geometry, July 6, 2023, Section 3.4, Examples 3.4.17 and 3.4.19](https://www.math.uni-potsdam.de/fileadmin/user_upload/Prof-Geometrie/Dokumente/Lehre/Lehrmaterialien/DiffGeo.pdf). The discrete Wilson calculation below is independent and exact.

Use ETD29's original X variables: direction-2 wrap links indexed by `y=(x_0,x_1)` and longitudinal coordinate `t=x_3`. Freeze all surrounding transports to the identity and the applicable static corrected labels to `+1`. Let `Gamma` be the connected transverse graph with `M` vertices; in the actual strip this is the periodic two-dimensional nearest-neighbor torus, with its original edges. No transverse interaction is removed. For `w>=3`, retain all internal `u_(t,y) in S^3`, `t=1,...,w-1`, with endpoints

\[
 u_{0,y}=n,\qquad u_{w,y}=\sigma n,\qquad\sigma\in\{+1,-1\}.
\]

The complete conditional deficit action, after constants independent of the internal variables are removed, is

\[
 V_\sigma(u)=
 \sum_{y}\sum_{t=0}^{w-1}(1-u_{t,y}\cdot u_{t+1,y})
 +\sum_{t=1}^{w-1}\sum_{\{y,y'\}\in E(\Gamma)}
   (1-u_{t,y}\cdot u_{t,y'}).
 \tag{G4.1}
\]

The physical integrand is `exp(-beta V_sigma)` with normalized continuous Haar measure at every internal site. Boundary-only weights coincide at the two constant endpoints and cancel in the ratio. A source supported outside the strip is fixed; an arbitrary new internal source is not inserted.

## 2. Global minimizers, not merely critical points

For `sigma=+1`, the unique minimum is the constant field `u=n`, with value zero. For `sigma=-1`, set `theta=pi/w`. All global minimizers are precisely

\[
 u_{t,y}=\cos(t\theta)n+\sin(t\theta)\omega,
 \qquad \omega\in S^2\subset n^\perp,
 \tag{G4.2}
\]

and

\[
 V_-^{\min}=M w(1-\cos\theta).
 \tag{G4.3}
\]

Proof: each longitudinal column joins antipodes, so its edge angles have sum at least `pi`. Minimizing the sum of `1-cos(alpha_j)` reduces the angle sum to `pi`. For two nonnegative angles with sum at most `pi`, averaging them increases their cosine sum, since

`cos a+cos b=2cos((a+b)/2)cos((a-b)/2)<=2cos((a+b)/2)`.

Repeated averaging shows the minimum is `w(1-cos(pi/w))`. For `w>=3`, equality forces all angles to be `pi/w`; equality in the spherical triangle inequality places the whole column on a minimizing great semicircle. The transverse contribution is nonnegative and vanishes for G4.2. At a global minimum it must vanish, and connectivity of `Gamma` makes every column identical. Thus the entire minimum set is the embedded `S^2` in G4.2. For `w=2` the minimum set is larger, which is why this case is excluded.

## 3. Exact Hessian and spectrum

For one corrected edge `W=u_i dot O u_j`, and independent spherical geodesic variations with tangent vectors `X_i,X_j`, direct differentiation gives

\[
 \left.\frac{d^2}{ds^2}(1-W(s))\right|_0
 =|X_i-OX_j|^2-(1-W)(|X_i|^2+|X_j|^2).
 \tag{G4.4}
\]

The deficit term subtracts curvature from the connection Dirichlet form. It has to be compared with the smallest Dirichlet eigenvalue, which is itself of order `w^-2`; merely saying that each deficit is small is inadequate.

Let `L_D` be the `(w-1)`-dimensional Dirichlet path Laplacian, diagonal `2`, off-diagonal `-1`, and let `L_Gamma` be the transverse graph Laplacian. At G4.2 use one tangent direction along the semicircle and two constant directions orthogonal to its plane. The three Hessian blocks, before multiplying by `beta`, are

\[
 A_\theta=\cos\theta\, L_D\otimes I_M
                 +I_{w-1}\otimes L_\Gamma,
 \qquad
 B_\theta=(L_D-2(1-\cos\theta)I)\otimes I_M
                 +I_{w-1}\otimes L_\Gamma,
 \tag{G4.5}
\]

with `B_theta` repeated twice. If `nu_j` are the eigenvalues of `L_Gamma`, the spectra are

\[
 a_{kj}=2\cos\theta(1-\cos(k\pi/w))+\nu_j,
 \qquad
 b_{kj}=2(\cos\theta-\cos(k\pi/w))+\nu_j.
 \tag{G4.6}
\]

Here `k=1,...,w-1`; `nu_0=0` is simple by connectivity. `A_theta` is positive, and `B_theta` has exactly one zero eigenvector, `sin(pi t/w)` times the transverse constant vector. Hence the full Hessian has **exactly two zero modes**, tangent to the `S^2` minimizer manifold, and is positive on its normal bundle. At the same-center minimum all three blocks equal

\[
 A_0=L_D\otimes I_M+I_{w-1}\otimes L_\Gamma>0.
\]

Every longitudinal face in G4.2 has deficit `1-cos(pi/w)=O(w^-2)`; transverse deficits vanish. Nevertheless the two zero modes persist exactly. This invalidates an inference from uniformly small face deficits to a nondegenerate single Gaussian reference uniformly over the relative-center channel. It does not preclude a collective-coordinate reference, which is constructed in G5.

For `n=I`, the `S^2` family is generated by the residual global conjugations that preserve the coherent exterior and both central endpoints. These are integration zero modes associated with that symmetry; they are **not evidence of physical massless excitations**. Fixing the residual symmetry or passing to its quotient must retain the induced orbit/Jacobian weight. The original continuous integral, and therefore the normalization in G5, already includes it. This distinction is particularly important after ETD27's warning about raw-gauge locking.
