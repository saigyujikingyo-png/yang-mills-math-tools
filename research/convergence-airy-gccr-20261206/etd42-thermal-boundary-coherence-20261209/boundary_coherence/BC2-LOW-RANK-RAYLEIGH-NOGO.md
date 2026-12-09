# BC2 — Complete-window rank obstruction to Perron Rayleigh reserve

**PROVED-DRAFT; actual Wilson application CONDITIONAL on CONTRACT (PW).**

## Obstacle and source return

A vacuum-overlap bound does not exclude a low-rank vector with useful
Rayleigh weight in another high spectral direction. The actual variational
certificate needs a statement for **every** vector in \(F_\theta\), and
then a spectral split. We read the complete support-projection proof of
maximal Schmidt overlap in QICLean's `MaximalOverlap.lean`, pinned
`ba01733099b5a18bed5c9bfb62f95f175b4c9b57`, and its attributed transcription
of Wolf (2012), Chapter 3, Lemma 3.1. The original TUM PDF did not load;
this is not a claim of replaying Lean or auditing all imported theorems.
The direct Hilbert-space proof is included in BC1, so the present analytic
claim does not depend on trusting the formal implementation.

## 1. A single-switch improvement using individual irreps

At a single switch, let \(p_m=\|Q_{x,\{m\}}\psi\|^2\),
\(d_m=m+1\), for unit \(\psi\in F_\theta\). The exact reduced state is
\(\rho_L=\bigoplus_m p_m(I_{d_m}/d_m)\otimes\sigma_m\).
Apply (PW) to the SINGLE irrep, whose Peter–Weyl dimension is \(d_m^2\):
\[
p_m\le C_{\rm PW}\theta^{-1}d_m^{4/5}\beta^{-3/5}.
\]
Consequently
\[
\boxed{\|\rho_L\|\le
\min\{1,C_{\rm PW}\theta^{-1}\beta^{-3/5}\}.}
\tag{1}
\]
Indeed each block norm is at most \(p_m/d_m\), hence at most
\(C_{\rm PW}\theta^{-1}\beta^{-3/5}d_m^{-1/5}\).
This uses the complete one-irrep bound, rather than treating all
\(m\le J\) as one large band and paying an avoidable rank loss.

For every normalized rank-\(R\) vector \(v\),
\[
\|F_\theta v\|^2
=\sup_{\psi\in F_\theta,\,\|\psi\|=1}|\langle\psi,v\rangle|^2
\le\min\{1,C_{\rm PW}R/(\theta\beta^{3/5})\}.
\tag{2}
\]
The original physical operator can be extended by zero outside the Gauss
space, so (2) also holds for a raw-cut trial before a final projection.
However a Gauss projection may increase its Schmidt rank; the claimed
rank bound must always be measured **after** any such projection.

By the spectral theorem,
\[
\frac{\langle v,Gv\rangle}{\lambda_0}
\le\theta+(1-\theta)\|F_\theta v\|^2.
\tag{3}
\]
Put \(x=C_{\rm PW}R\beta^{-3/5}\). If \(x\le1\), choose
\(\theta=\sqrt x\). Equations (2)–(3) give
\[
\boxed{\quad
\sup_{\operatorname{SR}(v)\le R,\,\|v\|=1}
\frac{\langle v,Gv\rangle}{\lambda_0}
\le\min\{1,2\sqrt{C_{\rm PW}R}\,\beta^{-3/10}\}.
\quad}
\tag{4}
\]
Thus \(R=o(\beta^{3/5})\) cannot retain a positive Perron fraction,
regardless of which thermal labels or multiplicity directions it uses.
The bound is not claimed sharp.

## 2. An area-dependent obstruction without independent charges

Let \(s\ge1\) switch vertices be chosen. Fix \(0<\alpha<1/2\),
choose \(\alpha<\gamma<1/2\), and choose \(0<\delta<1\) with
\(\gamma(1-\delta)>\alpha\). Define
\[
\nu=\frac65(1/2-\gamma)>0,\qquad t=\beta^\gamma.
\]
BC1 applied to every \(\psi\in F_\theta\) gives, uniformly in the
source vector and spatial volume,
\[
\|F_\theta v\|^2\le
\frac{C_{\rm PW}}{\theta\delta}\beta^{-\nu}
       +R\beta^{-\gamma(1-\delta)s}.
\tag{5}
\]
Taking \(R\le\beta^{\alpha s}\), inserting in (3), and choosing
\(\theta=\sqrt{C_{\rm PW}/\delta}\,\beta^{-\nu/2}\) when this is
at most one gives
\[
\boxed{\quad
\frac{\langle v,Gv\rangle}{\lambda_0}
\le2\sqrt{C_{\rm PW}/\delta}\,\beta^{-\nu/2}
 +\beta^{-[\gamma(1-\delta)-\alpha]s}.
\quad}
\tag{6}
\]
For example, if \(R\le\beta^{(1/2-\varepsilon)s}\),
\(0<\varepsilon<1/2\), choose
\(\gamma=1/2-\varepsilon/2\) and
\(\delta=\varepsilon/(4\gamma)\). Then
\[
\frac{\langle v,Gv\rangle}{\lambda_0}
\le2\sqrt{C_{\rm PW}/\delta}\,\beta^{-3\varepsilon/10}
     +\beta^{-\varepsilon s/4}.
\tag{7}
\]
This tends to zero even when \(s=s(\beta)\) grows. Hence a trial family
whose rank exponent per switch stays strictly below \(\tfrac12\log\beta\)
has no uniform positive Rayleigh reserve in this actual-law regime.
There is no independence assumption and no unspecified boundary trace
normalization.

## Scope

These are quantitative exclusions of a trial class, not lower bounds on
the true first excitation. A symmetry-adapted tensor can retain the
required carrier singlets exactly, so this result is not an obstruction
to every useful tensor-network representation. Even a state with the
correct rank and both exact marginals can fail: BC3 identifies the
remaining phase problem in the original Wilson operator.
