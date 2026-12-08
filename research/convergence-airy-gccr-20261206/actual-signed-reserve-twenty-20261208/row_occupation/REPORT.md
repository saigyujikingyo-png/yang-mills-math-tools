# Actual phase-cycle occupation: a repair of absolute row loss

2026-12-08. Base `2585ba1ca1a4ca6edbe2f1004f3b335e1f423bc8`.

**Principal return, RO5:** on the genuine conditional Wilson band kernel, a normalized four-cycle of the actual doubled-route chain gives a phase correction to ETD30's row loss:

\[
\boxed{I-T^*T\ \succeq\ M_{\ell},\qquad
\ell(y)=d(y)+\frac{\kappa_4(y)}8.}
\tag{R0}
\]

Here \(d=1-|T^*T|1\) is the old loss, whereas \(\kappa_4\) measures **negative cycles of the signs of the already integrated actual kernel**. It can remain positive when the old mean loss tends to zero. The four-cycle law has exactly the true pair marginal on every edge; the denominator is a conditional bridge normalization, not an omitted trace normalization. The theorem needs no even spectral gap or weak Poincaré inequality. What remains **OPEN** is the size and occupation of \(\ell\) for actual mesoscopic Wilson bands.

Five linked trigger → targeted primary retrieval → reattack returns are recorded in `EVENTS.json`. Source refresh, finite checks, internal review and writing add zero cycles. All mathematical conclusions below are **PROVED-DRAFT**. Their use with unpaid mesoscopic occupation assumptions is **CONDITIONAL**. The rational checks are **EXACT-FINITE-CERTIFICATE for the displayed finite controls**, not interacting Wilson samples or a continuum certificate. No Lean run or outside independent model execution occurred.

## 0. Law and source contract

Inherit ETD28's actual conditional reduction and ETD30's Contract: original isotropic SU(2) Wilson factors, target \(m=t_{23}\) with equal bare target prior, the other label and exterior held at their actual values and finally averaged with their actual weights. The allowed positive source is outside both strips and explicitly independent of \(m\). A private-spin source or an arbitrary nonfactorizing center-even source is not admitted for free.

Fix the actual outer data \(\omega,[A]\). The slice is the **global** projective quotient \(SU(2)^M/(\hbox{simultaneous }\pm1)\), not \(SO(3)^M\). The actual Doob messages and endpoint factors have already entered the normalized pair kernel \(q\) and its true marginals \(\pi_X,\pi_Y\). Define

\[
Qf(x)=\int q(x,y)f(y)d\pi_Y(y),\quad
Tf(x)=\int q(x,y)\xi(x,y)f(y)d\pi_Y(y),
\quad |\xi|\le1,
\]
\[
D=Q^*Q,\qquad B=T^*T,\qquad C(y,z)=|B(y,z)|,
\qquad a=C/D,\quad \sigma=\operatorname{sgn}B,
\quad r=B/D=a\sigma.
\]

Ratios on \(D=0\) can be set to zero. Kernel notation throughout is density relative to \(\pi=\pi_Y\), so \(D(y,z)=D(z,y)\), \(D1=1\), \(0\le C\le D\), and \(B\) is a positive semidefinite contraction. Positivity of \(B\) as an operator does **not** say that its entries are nonnegative. Set

\[
d=1-C1,\quad \delta=\int d\,d\pi,\quad
\mathcal E_B(f)=\langle f,(I-B)f\rangle.
\]

The exact energy identity, valid also for complex \(f\), is

\[
\mathcal E_B(f)=\frac12\iint C(y,z)
|f(y)-\sigma(y,z)f(z)|^2d\pi(y)d\pi(z)
+\int d(y)|f(y)|^2d\pi(y).
\tag{E}
\]

All these objects are computed from the same actual band. No independent-band replacement is made. Repeated powers of a single conditional route kernel below are auxiliary mathematical devices; their iteration count is not physical transfer time.

## RO1. A legal killed-chain certificate, and the composition guard

**Trigger.** ETD30 row quantiles use one-step loss but not access from a low-loss row to a high-loss row. A tempting product of \(C_i=|T_i^*T_i|\) across physical bands is ill-typed: the different \(C_i\) act on different actual slice spaces. Retrieval of discrete Feynman–Kac and spectral representations suggests a legal one-band construction instead.

Let \((Y_j)\) be the stationary Markov chain with the actual kernel \(D\) and initial law \(\pi\). For every \(n\ge1\),

\[
(C^nf)(y)=\mathbb E_y\left[f(Y_n)\prod_{j=0}^{n-1}a(Y_j,Y_{j+1})\right].
\tag{1.1}
\]

This is proved by successive conditional integration; it is an identity, not a comparison. If \(m=\|f\|_2^2>0\), spectral Jensen for the positive operator \(B\), followed by entrywise domination, gives

\[
\boxed{\|Tf\|_2^2
\le m^{1-1/n}\langle |f|,C^n|f|\rangle^{1/n}.}
\tag{1.2}
\]

Indeed the normalized spectral measure of \(f\) has mass one and support in \([0,1]\), so \(\langle f,Bf\rangle^n\le m^{n-1}\langle f,B^nf\rangle\). The inequality \(|B^n|\le C^n\) follows by induction. For \(|f|\le1\), the last quadratic form is at most

\[
S_n=\langle1,C^n1\rangle
=\mathbb E_{\pi,D}\prod_{j=0}^{n-1}a(Y_j,Y_{j+1}).
\tag{1.3}
\]

This construction retains the actual kernel and normalization. It does not establish useful decay of \(S_n\), and the \(n\)-th root in (1.2) cannot be dropped. That root is the next obstruction.

## RO2. All-iteration obstruction for stationary absolute survival

**Trigger.** Could taking many auxiliary route steps amplify a small actual loss \(\delta\)? The tree/path entropy mechanism behind the Blakley–Roy inequality answers this in the negative for the stationary survival certificate.

### Theorem RO2

For every symmetric nonnegative sub-Markov kernel \(C\) on a probability space,

\[
\boxed{S_n\ge S_1^n=(1-\delta)^n\quad(n\ge1).}
\tag{2.1}
\]

**Proof.** Write \(h=C1\), \(s=\int h\,d\pi\). The case \(s=0\) is immediate. On \(\{h>0\}\), define \(P_C(y,dz)=C(y,z)d\pi(z)/h(y)\), whose stationary law is \(d\nu=h\,d\pi/s\). This degree-biased law is used only to prove an inequality; it is not substituted for the Wilson law. Its length-\(n\) path density relative to \(\pi^{n+1}\) is

\[
\frac{\prod_{j=0}^{n-1}C(y_j,y_{j+1})}
{s\prod_{j=1}^{n-1}h(y_j)}.
\]

Consequently \(S_n=s\,\mathbb E_{\nu,P_C}\prod_{j=1}^{n-1}h(Y_j)\). Jensen and stationarity imply

\[
S_n\ge s\exp\{(n-1)\mathbb E_\nu\log h\}
\ge s\exp\{(n-1)\log s\}=s^n,
\]

where the second inequality is convexity of \(u\log u\): \(s^{-1}\int h\log h\,d\pi\ge\log s\). Zero rows have \(\nu\)-mass zero; the argument extends by approximation if needed. QED.

Thus replacing the source endpoints by one in (1.2) yields \(S_n^{1/n}\ge1-\delta\) **for every auxiliary repetition count**, even an exponentially large one. It never improves the direct constant-marker estimate through a smaller root-survival factor. The statement is about this certificate, not a lower bound on the true signed \(\|Tf\|\).

Under the inherited ETD11/ETD29 short-band input, \(\mathbb E_{\rm out}\delta\) is exponentially small in \(M\log\beta\) in its stated short-band regime. Auxiliary stationary absolute survival therefore cannot manufacture a strong per-physical-band reserve there. No extension to the intended \(w\asymp\beta\log M\) is asserted.

## RO3. Escape and killing in one actual weak isoperimetric profile

**Trigger.** Average survival is too coarse. A separate even WPI is also unpaid. The coarea proof of Goel–Montenegro–Tetali, Lemma 2.4, can instead combine actual escape and actual killing in a single quantity.

For a measurable set \(A\), let

\[
p_C(A)=\iint_{A\times A^c}C(y,z)d\pi(y)d\pi(z)+\int_A d\,d\pi,
\quad
h_r=\inf_{\pi(A)>r}\frac{p_C(A)}{\pi(A)},\qquad 0\le r<1.
\]

For \(0\le g\le1\), \(m=\int g^2d\pi\),

\[
\langle g,(I-C)g\rangle
\ge\frac{h_r^2(m-r)_+^2}{2m},
\tag{3.1}
\]

with the right side zero for \(m=0\). To prove this, put \(A_t=\{g^2>t\}\). Layer cake gives

\[
U:=\int_0^1p_C(A_t)dt
=\frac12\iint C|g^2-g'^2|+\int dg^2
\ge h_r(m-r)_+.
\]

Levels with \(\pi(A_t)\le r\) contribute at most \(r\) to \(\int_0^1\pi(A_t)dt=m\). Cauchy–Schwarz on the ordinary edges together with the cemetery edges gives

\[
U^2\le\langle g,(I-C)g\rangle
\left[\frac12\iint C(g+g')^2+\int dg^2\right]
\le2m\langle g,(I-C)g\rangle.
\]

The original signed energy dominates the last energy at \(g=|f|\). This proves a bounded-source criterion without a separate even gap. But \(A\) can be the whole slice, so **\(h_r\le\delta\)**. This criterion still loses phases. The next return addresses that failure, rather than optimizing the constant in (3.1).

## RO4. A signed profile, and a strictly positive countercontrol

**Trigger.** An exact admissible finite pair law can have \(\delta\to0\) while its odd norm remains bounded away from one. Absolute-kernel killing has erased useful phase frustration. The threshold proof in Atay–Liu §4 retains it.

For \(\epsilon:A\to\{\pm1\}\), define the signed killed perimeter

\[
p_\sigma(A,\epsilon)=p_C(A)
+\iint_{A\times A}C(y,z)
\mathbf1_{\epsilon(y)\ne\sigma(y,z)\epsilon(z)}d\pi(y)d\pi(z),
\quad
h_{\sigma,r}=\inf_{\pi(A)>r,\epsilon}\frac{p_\sigma(A,\epsilon)}{\pi(A)}.
\]

For every **real** \(|f|\le1\),

\[
\boxed{\mathcal E_B(f)\ge
\frac{h_{\sigma,r}^2(m-r)_+^2}{2m}.}
\tag{4.1}
\]

**Proof.** Use \(A_t=\{|f|^2>t\}\), with the actual sign of \(f\) on each level. For a signed edge, the threshold integral is \(||f|^2-|f'|^2|\) if the two signs satisfy that edge, and \(|f|^2+|f'|^2\) otherwise. In both cases it is at most
\(|f-\sigma f'|(|f|+|f'|)\). Repeating the coarea/Cauchy–Schwarz argument with energy (E) proves (4.1). No finite-state approximation is required for this measurable integral proof. QED.

In particular, using \((m-r)_+^2/m\ge m-2r\),

\[
\|Tf\|_2^2\le(1-h_{\sigma,r}^2/2)m+h_{\sigma,r}^2r.
\]

The corresponding conditional bounded-marker floor is \(2r\); no assertion about all normalized rare-set sources follows. The stronger RO5 theorem below applies directly to complex as well as real markers and avoids squaring the cycle occupation.

### Finite control: old loss tends to zero, true contraction does not

With uniform three-state marginals, take transition matrices

\[
Q_0=\frac12\begin{pmatrix}1&1&0\\0&1&1\\1&0&1\end{pmatrix},\quad
T_0=\frac12\begin{pmatrix}1&1&0\\0&1&1\\1&0&-1\end{pmatrix}.
\]

They define a valid pair law and signed channel. Then \(D_0=Q_0^*Q_0\) has diagonal \(1/2\) and off-diagonal \(1/4\), while \(B_0=T_0^*T_0\) has exactly one negative off-diagonal pair. Therefore \(|B_0|=D_0\), \(\delta_0=0\), yet \(B_0^2=(3/4)B_0\) and \(\|T_0\|^2=3/4\).

This is not a hard-zero artifact. For \(0<e<1\), let \(Q_e=(1-e)Q_0+eJ/3\), \(T_e=(1-e)T_0\), and \(\xi_e=T_e/Q_e\) entrywise. Every pair weight and both conditional parity masses are strictly positive. Exactly,

\[
\delta_e=2e-e^2\to0,
\qquad \|T_e\|^2=\frac34(1-e)^2\to\frac34.
\tag{4.2}
\]

This establishes insufficiency of an **abstract absolute-row certificate**. It is not claimed as a Wilson realization or a non-Abelian physical example.

## RO5. Actual normalized phase cycles pay the row energy directly

**Trigger.** The signed isoperimetric infimum still asks about every measurable signed cut. Retrieve the length-weighted congestion proof of Sinclair, Theorem 5, and replace paths between two vertices by negative closed paths based at one vertex. This yields a direct positive observable on the actual conditional route law.

### 5.1 The normalized four-cycle and its marginals

Write \(D^2(y_0,y_2)=\int D(y_0,z)D(z,y_2)d\pi(z)\). Define

\[
d\nu_4=
\frac{D_{01}D_{12}D_{23}D_{30}}{D^2_{02}}
\prod_{j=0}^3d\pi(y_j).
\tag{5.1}
\]

This is a probability law. One construction draws \((y_0,y_2)\) with law \(D^2_{02}\,d\pi(y_0)d\pi(y_2)\), then draws \(y_1\) and \(y_3\) independently **conditional on these endpoints**, each from the true two-step \(D\)-bridge. Thus the root marginal is \(\pi\). Integrating \(y_3\) cancels the denominator, leaving \(D_{01}D_{12}d\pi^3\); integrating \(y_2\) leaves \(D_{01}d\pi^2\). The other three edge marginals follow in the same way. Each is exactly the actual stationary \(D\)-pair law.

No physical band or exterior has been declared independent. If each \(D=Q^*Q\) edge is expanded through its true conditional midpoint and original band interiors, this is an eight-leg experiment on the actual conditional Wilson kernels. Every one of those eight legs has the original actual pair marginal. Its use is auxiliary; it is not eight independently sampled Wilson volumes.

Set \(y_4=y_0\) and

\[
W_-(y_0,y_1,y_2,y_3)=
\prod_{j=0}^3a(y_j,y_{j+1})\,
\mathbf1_{\prod_{j=0}^3\sigma(y_j,y_{j+1})=-1},
\]
\[
\boxed{\kappa_4(y_0)=\mathbb E_{\nu_4}[W_-\mid y_0].}
\tag{5.2}
\]

Equivalently, the integrand is
\(\tfrac12(\prod_j|r_j|-\prod_jr_j)\); it is nonnegative. On zero \(B\)-edges the product amplitude is zero and the sign convention is irrelevant.

Each edge marginal of \(W_-d\nu_4\) is dominated by \(C(y,z)d\pi(y)d\pi(z)\), since \(W_-\le a(y,z)\) for that edge. In particular,

\[
0\le\kappa_4(y)\le C1(y)=1-d(y).
\tag{5.3}
\]

### 5.2 Direct quadratic-form theorem

For a negative signed cycle, put \(s_0=1\), \(s_j=\prod_{i<j}\sigma(y_i,y_{i+1})\). Then \(s_4=-1\) and

\[
2f(y_0)=\sum_{j=0}^3s_j
[f(y_j)-\sigma(y_j,y_{j+1})f(y_{j+1})].
\]

Cauchy–Schwarz, also for complex values, gives
\(|f(y_0)|^2\le\sum_{j=0}^3|f(y_j)-\sigma_j f(y_{j+1})|^2\).
Integrate against \(W_-d\nu_4\) and use all four edge marginal dominations:

\[
\int\kappa_4|f|^2d\pi
\le4\iint C(y,z)|f(y)-\sigma(y,z)f(z)|^2d\pi(y)d\pi(z).
\]

Adding the killing term in (E) proves

\[
\boxed{
\mathcal E_B(f)\ge\int\left(d+\frac{\kappa_4}{8}\right)|f|^2d\pi.}
\tag{5.4}
\]

This is (R0), valid for every \(f\in L^2(\pi)\). By (5.3),
\(0\le\ell=d+\kappa_4/8\le d+(1-d)/8\le1\), so it is a valid row loss for the exact ETD30 quantile argument.

The three-state control has \(\kappa_4\equiv1/5\) at \(e=0\); hence the new certified loss is \(1/40\) while the old row loss is identically zero. The true squared-norm loss is \(1/4\), so the new bound is conservative but detects a mechanism absent from the old certificate. At every positive \(e\) all pair/parity weights are positive; the limiting distinction persists.

### 5.3 Bounded-source composition on the actual inhomogeneous bands

If \(\pi(\ell<\alpha)\le r_*\), \(|f|\le1\), and \(m=\|f\|_2^2\), then

\[
\|Tf\|_2^2\le m-\alpha(m-r_*)_+
\le(1-\alpha)m+\alpha r_*.
\tag{5.5}
\]

Use this on each actual band and its compatible actual marginal. Odd conditional expectations preserve the pointwise bound \(|f|\le1\). If selected bands have a common \(r_*<1\) and \(\sum_i\alpha_i\ge A\), then

\[
|b_{\rm cond}|^2\le r_*+(1-r_*)e^{-A}.
\]

If that condition fails only on an **actual exterior** event of mass \(\varepsilon\), the inherited scalar-marker reduction yields

\[
\boxed{|b|\le\varepsilon+(1-\varepsilon)
\sqrt{r_*+(1-r_*)e^{-A}}.}
\tag{5.6}
\]

The stronger quantile version uses the full distribution of \(\ell\) rather than one threshold. If the concurrent sharp weak-reference comparison is invoked, it must use the same actual \(q\), with \(B,C,\sigma,\kappa_4\) all recomputed from that chosen relative channel; then add its one total \(\Delta(\max_i\eta_i)\). Mixed actual/reference losses are not interchangeable.

A normalized indicator of a rare region need not satisfy \(|f|\le1\). Formula (5.6) is not a full physical \(L^2\) spectral gap. The exact finite rare-trap control in `checks.py` retains a mass-\(1/1000\) region with \(\ell=0\) and unit odd eigenvalue; its bounded indicator has squared norm \(1/1000\). The floor cannot be erased.

### 5.4 Why an unnormalized triangle is not a substitute

An unequal comparison of a one-step route with a two-step route has endpoint densities \(D\) and \(D^2\). Their common subprobability law is obtained with

\[
m_{01}=\min(D_{01},D^2_{01}),\qquad
d\nu_3=m_{01}\frac{D_{02}D_{21}}{D^2_{01}}d\pi^3.
\]

Every edge marginal is **dominated** by the actual \(D\)-pair law, and total mass is
\(\int m_{01}d\pi^2=1-\operatorname{TV}(D\pi^2,D^2\pi^2)\). Missing mass is a real cost. Renormalizing this law without paying the inverse total mass destroys the marginal congestion guarantee. The equal-length four-cycle (5.1) avoids this particular cost exactly; it does not supply a lower bound on its negative-phase occupation.

### 5.5 Gauge, sign and physical limits

Changing endpoint lifts replaces \(\sigma(y,z)\) by \(\epsilon(y)\sigma(y,z)\epsilon(z)\). Cycle products, amplitudes and \(\kappa_4\) are unchanged. The construction therefore works on the actual projective slice and does not compare raw gauge coordinates. Original Wilson gauge covariance, all other labels, caps and source weights remain inside \(q\).

Nevertheless, this is a group-independent kernel mechanism. SU(2) physics must enter through the actual distribution of \(\ell\); U(1) is not ruled out merely by writing a signed cycle. In a phase-balanced kernel, \(\kappa_4=0\). Small local Gram deficits do not by themselves imply a useful \(\kappa_4\), and the inherited short-scale obstacles continue to apply to sufficiently short restored paths. The proof establishes no Wilson mesoscopic majority-row event.

## Executed checks and next gate

`python .../row_occupation/checks.py` returned **PASS** with **19,831 exact rational assertions**: 48 strictly positive random finite joint laws; four triangle controls (one boundary case and three strictly positive cases); one rare trap. Checks include all four actual edge marginals and root normalizations, the paid triangle overlap, every principal minor of the finite operator residual in (5.4), moment interpolation, all-iteration survival lower bounds, both coarea profiles, and bounded-source contraction. The complete categories and exact control values are in `checks.log`. The number of assertions is not a count of Wilson configurations or independent proofs.

The sharpened mathematical gate is **P1-ACTUAL-PHASE-CYCLE-ROW-OCCUPATION**:

> At admissible mesoscopic widths, prove under the true conditioned Wilson band marginals that \(d_i+\kappa_{4,i}/8\) exceeds usable thresholds on most row mass, and that their cumulative thresholds are substantial outside a small actual outer event.

The principal improvement is that this gate retains phase frustration after actual continuous integration and can use it even when unsigned row killing is small. It does not solve the occupation estimate. Complete physical source coverage, physical time, volume extension, spectral matching and continuum construction remain OPEN.
