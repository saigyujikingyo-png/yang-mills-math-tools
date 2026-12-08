# G6 — a uniform boundary-angle crossover for the full coherent band

Status: PROVED-DRAFT, uniform on a compact rescaled boundary-angle window for each fixed finite geometry. This is a sixth obstacle/retrieval/reattack return; it addresses a new nonuniform limit left unpaid by G5.

## 1. New obstacle and retrieved mechanism

G5 treats exact opposite-center endpoints. Moving the upper endpoint by any fixed positive angle selects one semicircle and lifts the two zero modes. Its ordinary Gaussian prefactor has a singular limit as the angle approaches the antipode. Thus G5 cannot be extended by simply inserting the nearby angle into a fixed-angle saddle formula.

After this failure, retrieve Temme, [Uniform Asymptotic Methods for Integrals, arXiv:1308.1547v1, Sections 3.3 and 4](https://arxiv.org/pdf/1308.1547): the reusable mechanism is to retain the transition integral rather than expand its separate critical contributions when the secondary parameter changes their separation. The present sphere calculation is derived below, not attributed to one of that paper's one-dimensional canonical forms. The needed normal integration theorem remains [Ludewig, arXiv:1607.05152v3, Appendix A, Theorem A.1](https://arxiv.org/pdf/1607.05152), now with a uniformly bounded smooth family of amplitudes. We spell out why its remainder is uniform in the new parameter.

## 2. Actual endpoint deformation and finite theorem

Retain G4's complete coherent conditional Wilson band on a fixed connected transverse graph `Gamma`, `M` vertices, width `w>=3`. Let `n,e` be orthogonal unit quaternions and write `K(alpha)` for lower endpoint `n` and constant upper endpoint `cos(alpha)n+sin(alpha)e`, using exactly the same continuous Haar variables and transverse interactions. Rotational symmetry makes this depend only on `alpha in [0,pi]`.

Set `theta=pi/w`, `c=M sin(theta)`, and define the entire even transition function

\[
 \Phi(x)=\frac{\sinh x}{x},\qquad\Phi(0)=1.
\]

For every fixed `S<infinity`, uniformly over `0<=s<=S`,

\[
\boxed{
 \frac{K(\pi-s/\beta)}{K(\pi)}
 =\Phi(cs)+O_{\Gamma,w,S}(\beta^{-1}),
 \qquad
 \frac{K(s/\beta)}{K(0)}=1+O_{\Gamma,w,S}(\beta^{-1}).}
 \tag{G6.1}
\]

Consequently the **actual relative-center pair**, whose upper endpoint lifts differ by sign, obeys

\[
\boxed{
 \frac{K(\pi-s/\beta)}{K(s/\beta)}
 =C_{\Gamma,w}\,\beta e^{-\beta Mw(1-\cos\theta)}
   \Phi(cs)\bigl(1+O_{\Gamma,w,S}(\beta^{-1})\bigr).}
 \tag{G6.2}
\]

The positivity `Phi>=1` on the stated interval permits the relative-error form. The lower endpoint and exterior remain the same in both numerator and denominator. This gives a paid full-kernel comparison on a shrinking boundary neighborhood, rather than a hypothesis that its log-ratio is already small.

## 3. Exact tilt identity

Put `epsilon=s/beta` and `b_epsilon=-cos(epsilon)n+sin(epsilon)e`. Only the final longitudinal plaquettes change. Under the exact antipodal Gibbs bridge `mu_(beta,pi)`, define

\[
 U=\sum_y u_{w-1,y}\cdot e,\qquad
 N=\sum_y u_{w-1,y}\cdot n.
\]

Then, with no approximation,

\[
 \frac{K(\pi-\epsilon)}{K(\pi)}
 =\mathbb E_{\mu_{\beta,\pi}}
   \exp\{\beta\sin\epsilon\,U+
             \beta(1-\cos\epsilon)N\}.
 \tag{G6.3}
\]

Because `|U|,|N|<=M`, its amplitude equals `exp(sU)+O_(M,S)(beta^-1)` uniformly on the **entire** compact internal configuration space. This follows from `|beta sin(s/beta)-s|<=S^3/(6beta^2)` and `beta(1-cos(s/beta))<=S^2/(2beta)`. The same conclusion holds in every fixed finite derivative norm needed for normal Laplace integration.

On the antipodal minimizer manifold G4.2,

\[
 U=M\sin\theta\,(\omega\cdot e).
\]

The normal Hessian determinant and induced metric density are constant along that manifold, so its limiting probability law is uniform `S^2` area. The remaining integral is exact:

\[
 \frac1{4\pi}\int_{S^2}e^{cs\,\omega\cdot e}\,d\omega
 =\frac12\int_{-1}^1 e^{csz}\,dz=\Phi(cs).
 \tag{G6.4}
\]

This proves the first G6.1 statement once uniform normal errors are justified below. Near the same-center channel, the exact change of boundary produces an analogous amplitude. Its limiting value at the unique constant minimum is one. Ordinary Laplace expansion therefore proves the second statement. For example, writing the nearby endpoint as `cos(epsilon)n-sin(epsilon)e`, the amplitude is `exp[-beta sin(epsilon)U-beta(1-cos(epsilon))N]`; its value at the limiting minimum tends to one uniformly for bounded `s`.

## 4. Why the error is actually uniform here

The phase used for the antipodal calculation is always the **fixed** function `V_pi-V_pi^min`; the changing boundary has been moved entirely into a bounded smooth amplitude. G4 gives a fixed compact minimum manifold, a strictly positive normal Hessian, and a positive action gap outside a fixed tubular neighborhood. Cover that manifold by finitely many normal-coordinate charts and use a fixed smooth partition of unity. The amplitudes `exp(sU)`, `s in [0,S]`, have uniform bounds on every finite number of derivatives because both their domain and parameter interval are compact.

On each normal fiber, scale normal coordinates by `beta^-1/2`. Taylor expansion of the smooth phase, density and amplitude has a common dominating Gaussian after shrinking the tubular radius. The possible order `beta^-1/2` terms are odd in the normal coordinates and integrate to zero; the next terms are bounded by a common integrable Gaussian times a fixed polynomial, yielding `O_(Gamma,w,S)(beta^-1)`. The complement is uniformly exponentially suppressed because the phase and its gap do not depend on `s`. The elementary amplitude error following G6.3 is also uniform `O(beta^-1)`. Dividing by the positive G5 denominator retains that order.

This is the parameter-uniform version of the local proof of Ludewig's Appendix A, with every relevant compactness and nondegeneracy condition supplied here. It does **not** invoke a uniform estimate as the graph or width changes; their chart radii, gaps and derivative bounds may deteriorate.

## 5. The two limits really do differ

For any fixed `0<=alpha<pi`, the minimizing field is the unique synchronized shortest semicircle segment with increment `alpha/w`. Its three Hessian blocks are `A_(alpha/w)` and `B_(alpha/w)` twice as in G4, but now all are positive. Consequently, for fixed `alpha<pi`,

\[
 \frac{K(\alpha)}{K(0)}
 =D_{\Gamma,w}(\alpha)e^{-\beta Mw(1-\cos(\alpha/w))}
  (1+O_{\Gamma,w,\alpha}(\beta^{-1})),
\]

\[
 D_{\Gamma,w}(\alpha)=
 \frac{\det(A_0)^{3/2}}
      {\sqrt{\det(A_{\alpha/w})}\det(B_{\alpha/w})}.
 \tag{G6.5}
\]

As `epsilon=pi-alpha` tends to zero,

\[
 D_{\Gamma,w}(\pi-\epsilon)
 \sim\frac{C_{\Gamma,w}}{2M\sin\theta\,\epsilon}.
 \tag{G6.6}
\]

Indeed the single small eigenvalue of each `B` block is `2(cos((pi-epsilon)/w)-cos theta)~2 sin(theta) epsilon/w`, and all other eigenvalues converge to their positive antipodal values. This is exactly the prefactor singularity that G6.1 resolves.

More explicitly, let

\[
 R_\beta(\epsilon)=
 \frac{e^{\beta Mw(1-\cos((\pi-\epsilon)/w))}
             K(\pi-\epsilon)}{\beta K(0)}.
\]

For fixed `epsilon>0`, `R_beta(epsilon)->0`, whereas `R_beta(0)->C_(Gamma,w)>0`. Continuity at each finite `beta` gives

\[
 \lim_{\epsilon\downarrow0}\lim_{\beta\to\infty}R_\beta(\epsilon)=0,
 \qquad
 \lim_{\beta\to\infty}\lim_{\epsilon\downarrow0}R_\beta(\epsilon)=C_{\Gamma,w}.
\]

On the proved crossover scale `epsilon=s/beta`,

\[
 R_\beta(s/\beta)\longrightarrow
 C_{\Gamma,w}e^{-cs}\Phi(cs),
\]

uniformly on compact `s` intervals. No matched expansion for unbounded `s=s(beta)` is claimed. This explicit transition is an integration/symmetry effect at fixed coherent geometry, not a physical non-Abelian confinement diagnostic.
