# TC7 — Linear heat-trace cost for actual operator discovery

Status: **PROVED-DRAFT**, conditional on the stated physical heat budget and exact independent complete-configuration sampling. This is a probabilistic operator-norm result and an existence theorem, not a deterministic interval certificate. Trigger: 2026-12-09 00:19:26 UTC, before the primary proof lookup.

## 1. Physical object and the quantitative obstruction

Use TC2–TC3's original, unpinned, Gauss-projected Wilson transfer on a finite spatial torus, with every electric center sector retained. Set

\[
C=\frac{A^N}{\operatorname{Tr}A^N}=\frac{P^N}{Z_t},\qquad
Z_t=\operatorname{Tr}P^N,\qquad t=Na,
\]

where \(N=2m\), \(P=A/\lambda _0\), and \(\lambda _0\) is the actual Perron root. Thus \(\operatorname{Tr}C=1\) and \(\|C\|=1/Z_t\). The feature and Gram normalizations below can be formed from actual unnormalized kernels; their unknown Perron scalar cancels. A certified upper budget for the normalized physical heat trace \(Z_t\) remains a separate assumption.

For the normalized midpoint feature \(\phi_x=A^m(\cdot,x)/\sqrt{A^N(x,x)}\), let

\[
X_x=\frac18\sum_{g\in\mathbb Z_2^3}
 U_g|\phi_x\rangle\langle\phi_x|U_g^*,
\qquad x\sim\nu_t(dx)=\frac{A^N(x,x)}{\operatorname{Tr}A^N}\,dx.
\]

Exactly \(0\le X_x\le I\), \(\operatorname{Tr}X_x=1\), and \(\mathbb E X_x=C\). The unaveraged rank-one feature satisfies the same assertions. The samples are independent **whole spatial configurations under this law**; links within a configuration are not independent.

TC3's elementary Hilbert–Schmidt argument needs order \(Z_t^2\) samples to obtain error of order \(1/Z_t\). This squares an already potentially large physical-volume heat cost. The operator variance contains extra information:

\[
Y_x=X_x-C,\quad \|Y_x\|\le1,\quad
\mathbb E Y_x^2=\mathbb E X_x^2-C^2\le C.
\tag{TC7.1}
\]

## 2. A variance-proxy Bernstein estimate

For independent samples set \(C_n=n^{-1}\sum_{i=1}^nX_i\). For \(0<\eta<1\), provided

\[
\frac{n\eta^2}{Z_t(1+\eta/3)}\ge2,
\]

we prove

\[
\boxed{\Pr\!\left(\|C_n-C\|>\frac{\eta}{Z_t}\right)
\le4Z_t\exp\!\left[-\frac{n\eta^2}{2Z_t(1+\eta/3)}\right].}
\tag{TC7.2}
\]

Here is the proxy argument, including the infinite-dimensional step. Let \(\varphi(u)=e^u-u-1\), \(g(\theta)=e^\theta-\theta-1\), and first compress to a finite-dimensional subspace with projection \(Q_d\). Put \(Y_{i,d}=Q_dY_iQ_d\), \(C_d=Q_dCQ_d\), and \(S_d=\sum_iY_{i,d}\). Since compression cannot increase a squared norm,

\[
V_d=\sum_i\mathbb EY_{i,d}^2\le nC_d,
\quad \|C_d\|\le Z_t^{-1},\quad\operatorname{Tr}C_d\le1.
\]

The logarithmic moment bound and iterated Lieb trace-concavity argument in Minsker's proof give

\[
\mathbb E\operatorname{Tr}\varphi(\theta S_d)
\le\operatorname{Tr}(e^{g(\theta)V_d}-I)
\le\operatorname{Tr}(e^{ng(\theta)C_d}-I)
\le Z_t\big(e^{ng(\theta)/Z_t}-1\big).
\tag{TC7.3}
\]

The middle step is monotonicity of the **trace** of the exponential in finite dimensions; it is not operator monotonicity of the exponential. The last step applies the scalar secant bound for \(e^x-1\) to eigenvalues in \([0,1/Z_t]\), then uses \(\operatorname{Tr}C_d\le1\).

If \(\lambda_{\max}(S_d)>s>0\), then \(\operatorname{Tr}\varphi(\theta S_d)\ge\varphi(\theta s)\), since \(\varphi\ge0\) on the real line and increases on its positive half. No identification of the largest eigenvalue of \(\varphi(S_d)\) with \(\varphi(\lambda_{\max}(S_d))\) is required. For \(\theta s\ge2\), \(\varphi(\theta s)\ge\tfrac12e^{\theta s}\). Also

\[
g(\theta)\le\frac{\theta^2}{2(1-\theta/3)}\quad(0\le\theta<3).
\]

Take \(s=n\eta/Z_t\), \(v=n/Z_t\), and \(\theta=s/(v+s/3)=\eta/(1+\eta/3)\). Markov's inequality in (TC7.3) gives the one-sided bound with prefactor \(2Z_t\) and exponent \(-s^2/[2(v+s/3)]\). Applying the same argument to \(-Y_i\) gives (TC7.2).

Every \(X_i\) has finite rank and \(C\) is trace class. Therefore \(Q_d\sum_iY_iQ_d\to\sum_iY_i\) in operator norm for any increasing complete sequence of finite-rank projections. At the same strict threshold \(s\), norm convergence gives \(1_{\{\|\sum_iY_i\|>s\}}\le\liminf_d1_{\{\|Q_d\sum_iY_iQ_d\|>s\}}\). Fatou and the uniform finite-dimensional bound prove (TC7.2) on the full physical Hilbert space, including the stated equality case of the threshold condition.

**A rejected shortcut:** \(V\le nC\) does not imply \(\operatorname{Tr}V/\|V\|\le\operatorname{Tr}C/\|C\|\). Effective rank is not monotone in the positive-semidefinite order. The proof above inserts the actual proxy \(nC\) into the trace-exponential estimate before taking its scalar effective dimension.

## 3. A usable heat-budget condition and center-complete spectral return

If a certified physical heat budget \(Z_t\le Z_*\) is available, then

\[
\boxed{n\ge\left\lceil3Z_*\eta^{-2}\log\frac{4Z_*}{\delta}\right\rceil}
\tag{TC7.4}
\]

suffices for (TC7.2) with failure probability at most \(\delta\in(0,1)\). Indeed \(Z_*\ge Z_t\ge1\), \(1+\eta/3\le4/3\), and (TC7.4) implies both the threshold condition and the required exponent.

The finite center-resolved Gram matrices are exactly TC3's matrices, with all eight characters. Suppose \(\ell>0\) is a lower bound on the largest neutral empirical eigenvalue, and \(v\ge0\) bounds the second neutral eigenvalue and every nonneutral empirical eigenvalue, including their numerical errors. On the event in (TC7.2),

\[
\ell\le\frac{1+\eta}{Z_t},\qquad
q_{\rm phys}(t)\le Z_t v+\eta
\le\boxed{\frac{(1+\eta)v}{\ell}+\eta}.
\tag{TC7.5}
\]

Here \(q_{\rm phys}(t)\) is the complete nonvacuum norm of \(P^N\), including the neutral excitation and all electric center sectors. A right side strictly below one is a high-probability spectral acceptance result under the stated exact sampling assumptions. It also proves existence of finite points meeting the corresponding operator approximation; it does not supply an efficient Wilson sampler or an efficient kernel evaluator.

## 4. Scope, deterministic acceptance, and deduction accounting

The new cost is linear in \(Z_*\), up to logarithms and the accuracy margin, instead of TC3's elementary quadratic heat cost. This does not establish a uniform interacting heat budget, a physical gap, spatial extension, or a continuum limit. TC5 explicitly shows that a fixed-box heat budget can also hold for a massless radiative theory.

**The linear operator-discovery budget does not imply linear deterministic certification cost.** TC4 evaluates a Hilbert–Schmidt residual. That residual may still require order \(Z_t^2\) points to be small enough, even when the operator error is already of order \(1/Z_t\). TC4 remains a valid deterministic test for any selected points, but a sharper deterministic operator residual or extra actual-kernel structure is needed to transfer the linear budget to deterministic acceptance. No such improvement is claimed here.

This is one ETD return: the prelookup obstruction was the physical heat-budget scaling of actual thermal kernel compression; the primary proof supplies a genuinely sharper all-mode operator bound. It is not a new claim for the direct center-sector algebra, TC4's already proved identity, or the finite numerical checks.

## Primary proof actually read

Stanislav Minsker, *On Some Extensions of Bernstein's Inequality for Self-Adjoint Operators*, arXiv:1112.5448v3 (14 April 2017), https://arxiv.org/pdf/1112.5448. Read Theorem 3.1 and its complete proof, equations (3.2)–(3.9), the compact-operator finite-section extension, and Appendix A's proof of Lemma 3.1. The constant four and the variance-proxy specialization above are derived here, rather than quoted as Minsker's stated theorem. The paper's abstract alone is not used as evidence.
