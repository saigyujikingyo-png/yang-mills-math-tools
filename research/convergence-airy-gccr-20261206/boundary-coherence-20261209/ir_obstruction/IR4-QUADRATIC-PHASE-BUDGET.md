# IR4 — Exact collective phase budget in a complete Gaussian transfer

2026-12-09. **PROVED-DRAFT for the explicitly defined Gaussian comparator.**
No Gaussian replacement of the interacting Wilson measure is asserted.

## Obstacle and primary retrieval

The center flip is a large phase error. A correlated boundary ansatz may
instead have a small error in each of many phase directions. Its complete
label density can remain EXACTLY correct while its vacuum reserve deteriorates.
Read Banchi–Braunstein–Pirandola, arXiv:1507.01941v1, §III (pure-state limit
included), and the exact Mehler expansion NIST DLMF18.18.28. The Gaussian
integration mechanism is standard; below we derive the actual finite-time
phase determinant, including a noncommuting phase matrix, and its growing-mode
and source-variance consequences. This is different from the other stream's
real precision/width mismatch and finite-range correlated dressing.

## Complete model and actual normalization

Let `pi=N(0,Sigma)` on `R^d`, with positive covariance `Sigma`. Let `Lambda>0`
be symmetric and commute with `Sigma`. The genuine reversible OU transfer
`P_tau` has

\[
Y=R X+(\Sigma(I-R^2))^{1/2}Z,\qquad
R=e^{-\tau\Lambda},\quad Z\sim N(0,I),\quad X\sim\pi.
\]

This retains all Hermite modes. By Mehler, its centered norm is `||R||`, not
a low-degree truncation. The unitarily equivalent physical transfer has
vacuum `Omega=sqrt(d pi/dx)` and normalized Perron root one. The variables
`x` may equally be called momentum coordinates, so the following phase change
preserves their entire joint momentum probability density.

For a real symmetric matrix `A`, put

\[
f_A(x)=e^{i x^TAx/2},\qquad v_A=\Omega f_A,\qquad
B=\Sigma^{1/2}A\Sigma^{1/2}.
\]

All `v_A` have the same exact modulus and the same joint label density as the
true vacuum. `A` need not commute with `R` or `Sigma`.

## Determinant with all phase correlations retained

Define

\[
C_\pm=\Sigma(I\pm R),\qquad
K_\tau=C_+^{1/2} A C_-^{1/2}
=(I+R)^{1/2}B(I-R)^{1/2}.
\]

The last expression is identical because `Sigma` commutes with `R`.
Then the exact vacuum fidelity and finite-time Rayleigh fraction are

\[
\boxed{
F_A=|\langle\Omega,v_A\rangle|^2
=\det(I+B^2)^{-1/2},\qquad
\mu_\tau(A)=\langle f_A,P_\tau f_A\rangle_\pi
=\det(I+K_\tau K_\tau^*)^{-1/2}.
}                                                        \tag{1}
\]

Proof. The vacuum overlap is the characteristic function of the Gaussian
quadratic form. For the second identity set
`S=(X+Y)/sqrt2`, `T=(Y-X)/sqrt2`. They are independent centered Gaussians with
covariances `C_+,C_-`, respectively, because the actual joint law is reversible.
The phase difference is
`(Y^T A Y-X^T A X)/2=S^T A T`. Integrating T first yields
`E_S exp[-S^T A C_- A S/2]`, the positive determinant in (1). Thus the answer
is real and positive even for noncommuting `A`; no oscillatory absolute-value
estimate or independence between the ORIGINAL modes is used.

If `s_j` are the singular values of `K_tau`,

\[
-\log\mu_\tau={1\over2}\sum_j\log(1+s_j^2).             \tag{2}
\]

Consequently

\[
{\|K_\tau\|_F^2\over2(1+\|K_\tau\|^2)}
\le-\log\mu_\tau\le{\|K_\tau\|_F^2\over2}.             \tag{3}
\]

If `||R||<=q<1`,

\[
(1-q)\|B\|_F^2\le\|K_\tau\|_F^2\le(1+q)\|B\|_F^2,
\qquad\|K_\tau\|^2\le(1+q)\|B\|^2.                   \tag{4}
\]

Thus, when `||B||` is uniformly bounded and the actual comparator has a fixed
gap, a dimension-uniform positive Rayleigh fraction is equivalent to a bounded
TOTAL squared phase budget `||B||_F²`. A small per-mode bound alone is
insufficient. For `R=rI_d`, `B=epsilon I_d`,

\[
F_A=(1+\epsilon^2)^{-d/2},\qquad
\mu_\tau=[1+(1-r^2)\epsilon^2]^{-d/2}.                  \tag{5}
\]

Fixed nonzero epsilon destroys the denominator exponentially with d, although
every momentum-label marginal and their full joint probability law is exact.
To retain a fixed reserve, `epsilon=O(d^(-1/2))` is necessary and sufficient
in this example. This is a phase-accuracy budget, not a representation cutoff.

## Exact centered-source norm and the infrared control

When `A!=0`, let

\[
g_A={f_A-\mathbb E_\pi f_A\over\sqrt{1-F_A}}.
\]

Its full physical-source norm is one, and reversibility/semigroup composition
give

\[
\boxed{
\|P_\tau g_A\|^2={\mu_{2\tau}(A)-F_A\over1-F_A},\qquad
1-\|P_\tau g_A\|^2={1-\mu_{2\tau}(A)\over1-F_A}.
}                                                        \tag{6}
\]

There is no arbitrary degree cutoff or omitted Hermite tail. These are exact
PST20-compatible complete source losses in the comparator's true stationary
law. For a single mode `R=r`, `B=s`,

\[
1-\|P_\tau g_A\|^2
={1-[1+(1-r^4)s^2]^{-1/2}\over1-(1+s^2)^{-1/2}}.
                                                               \tag{7}
\]

At fixed `s!=0`, this tends to zero when the physical mode frequency tends
to zero (`r->1`). For `s->0`, it tends to `1-r^4`, exactly the complete
quadratic-Hermite source loss. Conversely every centered `g_A` is even under
`x->-x`, so its nonzero Hermite degrees are at least two; if `||R||<=q<1`,

\[
1-\|P_\tau g_A\|^2\ge1-q^4.                            \tag{8}
\]

This separates the roles cleanly. Correct charge amplitudes and accurate
coherent phases can repair a variational denominator. A massless Gaussian or
Maxwell soft transverse oscillator still has vanishing source loss at fixed
physical time as its wavelength grows. The additional NON-ABELIAN dynamical
input would have to change that infrared behavior in the interacting law;
none is supplied by (1)–(8). A three-component rotationally invariant phase
has the same calculation with tripled mode multiplicity, so the mere presence
of three color coordinates does not create a mass.

The determinant, Frobenius bounds and centered-source formula form one
substantive return. Their scalar specialization, small-s limit and massive/
massless checks add zero separate events.
