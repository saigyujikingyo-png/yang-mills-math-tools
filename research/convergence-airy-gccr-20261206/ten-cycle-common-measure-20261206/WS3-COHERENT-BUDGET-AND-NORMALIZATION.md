# WS3 — Repeated wires require a representation budget and relative normalization

Baseline: `15292b34e8eb039e0c0a5b41ccbfdfa1ac7eefe9`. Gate: `P1-PHYSICAL-BRIDGE-RATE`. Status: **exact extension obstruction and conditional repair; physical screening remains open**.

## Trigger and targeted return

WS2 used separate degree-one dependence on selected quaternion links. Actual RW1 contains every multiplicity and intersection. Trying to resum repeated traversals raises two linked obstacles: a bounded center-odd source need not have the degree-one conditional attenuation, and the exterior normalization of a wire coefficient differs from the normalization of the sewn wire ensemble.

After recording this obstacle, the targeted primary retrieval was NIST DLMF 10.32.3 (the integer-order $I_n$ integral), 10.29.1 (recurrence), and 10.25.2 (positive power series). They permit an explicit conditional representation multiplier, preserving the actual Wilson staple field from WS2. No global gap or independent-Haar assumption is introduced.

## 1. A finite exact countercontrol to a fundamental-only extension

Under the actual one-link Wilson conditional law

$$
d\mu_h(U)=Z(h)^{-1}e^{h x(U)}dU,
\qquad x(U)=\tfrac12\operatorname{Tr}U,
$$

take the finite source polynomial

$$
F(U)=\frac{3x(U)-x(U)^3}{2}.
$$

It is center odd and $|F|\le1$: its scalar derivative is $3(1-x^2)/2\ge0$, and its endpoint values are $\pm1$. Nevertheless, for every $h>0$,

$$
E_hF-E_hx
=\frac12 E_h[x(1-x^2)]>0.
\tag{WS3.1}
$$

Indeed the numerator of the last expectation is the integral over $x\in(0,1)$ of a strictly positive multiple of
$x(1-x^2)^{3/2}\sinh(hx)$.
Thus center oddness and a pointwise bound by one **do not** justify replacing repeated-link source packets by the fundamental multiplier $I_2(h)/I_1(h)$.

The obstruction also exceeds the explicit WS2 envelope: at $h=3$, exact rational series checks establish $R_4(3)<5/8<2/3<E_3F$. Thus replacing the exact fundamental multiplier by its simpler upper bound does not fix the unsupported extension.

This is a coherent finite source combination. It is not asserted to be one individual positive RW1 wire, nor a counterexample to confinement. It specifically falsifies an extension that discards all source structure except its center parity and supremum norm.

Writing normalized SU(2) characters as $t_j=\chi_j/(2j+1)$,

$$
t_{1/2}=x,\quad t_{3/2}=2x^3-x,\quad
F=\tfrac54t_{1/2}-\tfrac14t_{3/2}.
\tag{WS3.2}
$$

The absolute character budget is (3/2), although $\|F\|_\infty=1$. This is the concrete loss that a signed recoupling cannot silently erase.

## 2. Exact conditional representation filter

Let $d_j=2j+1$, and let $D^j$ be a unitary irreducible representation. For $V\in SU(2)$, define

$$
d\mu_{h,V}(U)=Z(h)^{-1}
 e^{h\,\frac12\operatorname{Tr}(UV^{-1})}dU.
$$

Then

$$
\int D^j(U)d\mu_{h,V}(U)
=r_j(h)D^j(V),\qquad
r_j(h)=\frac{I_{2j+1}(h)}{I_1(h)}.
\tag{WS3.3}
$$

At $h=0$, take (r_0=1), (r_j=0) for (j>0). **Proof:** after (U=GV), the remaining density is a class function, so its representation integral is scalar. Its normalized trace is the character integral. With (x=\cos\theta), the Haar measure for class functions is $2\sin^2\theta\,d\theta/\pi$, and $\chi_j=\sin(d_j\theta)/\sin\theta$. Product-to-sum gives

$$
\int\chi_j(U)e^{h x(U)}dU
=I_{d_j-1}(h)-I_{d_j+1}(h)
=\frac{2d_j}{h}I_{d_j}(h).
$$

The $j=0$ case gives (Z(h)=2I_1(h)/h); division proves (WS3.3). The integral and recurrence used in these equalities are exactly the retrieved DLMF formulas.

For a finite matrix-coefficient expansion

$$
F(U)=\sum_jd_j\operatorname{Tr}(A_jD^j(U)),
$$

the same conditional Wilson expectation therefore obeys

$$
|E_{h,V}F|
\le\sum_jd_jr_j(h)\|A_j\|_1.
\tag{WS3.4}
$$

No claim that the right side is below one is made; the independently known bound $|F|\le1$ may be intersected with (WS3.4). A center-odd source has only half-integer $j$, but its coefficient budget still must be paid.

For a set $S$ of links sharing no plaquette, expand the conditional source as a finite tensor matrix-coefficient polynomial,

$$
F(U_S;\xi)=\sum_{\mathbf j}
\Big(\prod_{e\in S}d_{j_e}\Big)
\operatorname{Tr}\!\left[A_{\mathbf j}(\xi)
   \bigotimes_{e\in S}D^{j_e}(U_e)\right].
$$

Here $\xi$ contains **all original exterior links and twist data not selected**. Conditional independence and (WS3.3) give the exact expectation by multiplying each tensor block by $\prod_er_{j_e}(|h_e(\xi)|)$. Hence, for a source bounded by one,

$$
|E_{\nu_W}F|
\le E_{\xi}\min\!\left\{1,
\sum_{\mathbf j}\Big(\prod_{e\in S}d_{j_e}r_{j_e}(|h_e(\xi)|)\Big)
 \|A_{\mathbf j}(\xi)\|_1\right\}.
\tag{WS3.5}
$$

The expectation (E_\xi) is the exact marginal of the same restored Wilson exterior. Formula (WS3.5) is a legal place to test non-Abelian recoupling improvements. To claim a physical effect one must actually bound this weighted coherent budget, including its correlations with the staple fields. For a non-polynomial source, an explicit remainder estimate is an additional obligation.

## 3. The two normalizations must never be conflated

Even if (WS2.4) or (WS3.5) proves $q_\omega\le a_\omega^{\rm bound}$, it proves a bound on

$$
q_\omega=\frac{\langle f_\omega,Wf_\omega\rangle}
                  {\langle1,W1\rangle}.
$$

For a fixed static background, restrict the neutral wire universe to $\Omega_0=\{\omega:w_0(\omega)=0\}$. The actual sewn wire probability on this universe has a different denominator:

$$
\mathbb P_{\rm sewn}(\omega)
=\frac{c_\omega q_\omega}{\sum_{\eta\in\Omega_0}c_\eta q_\eta}.
\tag{WS3.6}
$$

When static backgrounds $\xi$ are mixed, put $Z_\xi=\langle1,W_\xi1\rangle$ and retain their original positive pre-sewing weights $\pi_\xi$. The joint law is exactly

$$
\mathbb P_{\rm sewn}(\xi,\omega)
=\frac{\pi_\xi Z_\xi c_{\xi,\omega}q_{\xi,\omega}}
       {\sum_\zeta\pi_\zeta Z_\zeta
          \sum_{\eta\in\Omega_0}c_{\zeta,\eta}q_{\zeta,\eta}},
\qquad \omega\in\Omega_0.
$$

Thus a bare $\pi_\xi$-average of $q_{\xi,\omega}$ is not the sewn mixture. The factors $Z_\xi$ must remain, even when the isotropic wire coefficients happen to be independent of $\xi$.

The desired bridge quantity is in turn the odd/even ratio, not the odd probability:

$$
b=\frac{A_-}{A_+},\qquad
A_\pm=\sum_{w_0=0,\,(-1)^{w_3}=\pm1}c_\omega q_\omega.
\tag{WS3.7}
$$

A tiny absolute bound on each nonempty (q_\omega) cannot by itself control (WS3.7). A precise algebraic countercontrol is

$$
c_\emptyset=q_\emptyset=1,
\quad c_{\rm even}=c_{\rm odd}=N,
\quad q_{\rm even}=q_{\rm odd}=\varepsilon.
$$

Every nonempty coefficient is attenuated by $\varepsilon$, yet
$b=N\varepsilon/(1+N\varepsilon)$ tends to one as $N\to\infty$. This positive-sum example is not asserted to realize the full Wilson wire ensemble; it proves that a theorem using only those absolute bounds and the empty wire cannot establish the required relative conclusion. No independence assumption repairs the missing normalization.

## 4. A sufficient relative interface with no hidden normalization loss

An admissible next theorem would construct nonnegative transport weights $J_{\omega\eta}$ from odd wires to even wires, **under the actual common exterior**, with

$$
c_\omega q_\omega\le\sum_{\eta\,\mathrm{even}}J_{\omega\eta},
\qquad
\sum_{\omega\,\mathrm{odd}}J_{\omega\eta}
\le\theta\,c_\eta q_\eta.
\tag{WS3.8}
$$

Summing proves (b\le\theta) directly. No vacuum gap is assumed. The hard unresolved work is to produce (WS3.8) using actual Wilson recoupling or a same-measure conditional substitute, paying all intersection and Fourier budgets. (WS3.8) is an accounting interface, not a new physical estimate.

## Deliverable and evidence boundary

WS1 excludes generic PSD/Haar shortcuts; WS2 proves genuine local same-exterior attenuation; WS3 shows exactly why extending it to signed high-multiplicity wires and the normalized winding ratio needs new input. The missing non-Abelian mechanism has not been proved. The exact standard-library checks certify the finite identities and countercontrols, not an infinite-volume or continuum bound.

Sources: https://dlmf.nist.gov/10.32.E3 ; https://dlmf.nist.gov/10.29.E1 ; https://dlmf.nist.gov/10.25.E2 . Reading scopes and original-vs-distilled claims are recorded in `SOURCE-LEDGER.md`.
