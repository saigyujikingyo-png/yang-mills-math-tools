# One-link clock: a precise information-theory lead, still open

The new Fable handoff asks whether \(t\mu'(t)+\mu(t)\le(1+k)/2\) holds for the actual one-link SU(2) pair with density proportional to \(e^{\beta X\cdot Y}\), \(S=X+Y\), \(Z_t=tS+\sqrt t\,G\), and \(k=I_2(\beta)/I_1(\beta)\). Fable already observes its equivalent monotonicity formulation. The following identifies exactly which classical MMSE tool is relevant, and which hypothesis cannot be imported.

Exchange symmetry gives \(E[X\mid S]=S/2\). Let \(m_\beta(t)=E|S-E[S\mid Z_t]|^2\), and \(C_t=\operatorname{Cov}(S\mid Z_t)\). Then

\[
 \mu(t)=(1+k)/2-m_\beta(t)/4,\qquad
 m_\beta'(t)=-E\operatorname{Tr}C_t^2.
\]

The latter is the Gaussian-channel MMSE derivative identity (bounded inputs justify differentiation; the vector identity follows from the posterior martingale quadratic variation). Thus the requested inequality is exactly

\[
 \frac d{dt}[t m_\beta(t)]
 =E\operatorname{Tr}C_t-tE\operatorname{Tr}C_t^2\ge0,
 \quad0<t\le\beta.
\]

It does not hold for arbitrary bounded input distributions, as the binary channel already shows at large signal-to-noise ratio. The actual radial density of S with respect to four-dimensional Lebesgue measure is proportional to

\[
 e^{\beta |s|^2/2}\frac{\sqrt{4-|s|^2}}{|s|}\,1_{0<|s|<2}.
\]

It is not a log-concave prior. At \(t=\beta,z=0\), the two posterior links are independent Haar variables, so \(C_t=I_4/2\). Consequently the pointwise shortcut \(C_t\preceq I/t\) is false for \(\beta>2\). A valid proof needs the actual observation-weighted inequality; generic Gaussian smoothing does not supply it.

An exact radial integral is available. Put

\[
 \Psi_{\beta,t}(r)=\int_0^2 s^2\sqrt{4-s^2}
 e^{(\beta-t)s^2/2} Z_4(rs)\,ds,
 \quad Z_4(x)=2I_1(x)/x,\quad Z_4(0)=1,
 \quad\psi=\log\Psi.
\]

The radial mark weight is proportional to \(r^3e^{-r^2/(2t)}\Psi_{\beta,t}(r)dr\). The covariance eigenvalues are \(\psi''(r)\) and \(\psi'(r)/r\), the latter threefold. The remaining target is the nonnegativity of the corresponding integral of

\[
 \psi''+3\psi'/r-t\{(\psi'')^2+3(\psi'/r)^2\}.
\]

This explicit reduction is not a sign proof or a new numerical certification. A one-link proof would give the requested circle control, not the interacting four-dimensional result.

Primary literature: [Guo, Wu, Shamai and Verdu, Estimation in Gaussian Noise](https://arxiv.org/abs/1004.3332), for MMSE derivative methods; [Guo, Shamai and Verdu, Mutual Information and Minimum Mean-Square Error in Gaussian Channels](https://arxiv.org/abs/cs/0412108), for the vector Gaussian-channel framework. The one-link Wilson target comes from [Fable Proposition J4 and handoff](../inputs/fable/AUDIT-COL87-98.md).
