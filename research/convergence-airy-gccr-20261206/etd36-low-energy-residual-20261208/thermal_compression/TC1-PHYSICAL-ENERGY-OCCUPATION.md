# TC1 — Physical-energy magnetic occupation without a source-degree cutoff

Status: PROVED-DRAFT. Baseline 59566bd0a01a4edcf7ea95d2c4be81c0e2a95921.
Trigger is in TRIGGERS.md before the source lookup. This is one event;
the Gram/counting consequences below add zero events.

## Contract

Finite ordinary spatial SU(2) Wilson torus, periods at least four,
untwisted static magnetic background. Probability Haar on spatial links.
Write E_s for link count, P_s for face count (both 3V_s in dimension3).
The physical Hilbert space is the full Gauss-invariant subspace, including
all eight electric-center sectors. Let
\[
 S(U)=\sum_{p\ {\rm spatial}}W_p(U),\quad
 \Delta_s=P_s-S,\quad B=e^{\beta S},\quad M=B^{1/2}.
\]
Remove the single common kinetic scalar F_0(beta)^{E_s}; the normalized
one-link convolution has multipliers c_n=I_{n+1}(beta)/I_1(beta) and norm1.
Let K be its product restricted to the Gauss space. Then 0<K<=I, and the
actual physical transfer is A=M K M. Its Perron eigenvalue is lambda0.
Define the actual nonnegative physical Hamiltonian
\[
 {\cal H}=-a^{-1}\log(A/\lambda_0).
\]
The scalar removal changes neither this Hamiltonian nor any normalized
spectrum. No magnetic weight, Gauss constraint or center sector is removed.

## 1. Operator-log energy inequality

On the physical space A<=B as quadratic forms. For every epsilon>0,
inverse order gives
\[
 (A+\epsilon+t)^{-1}\succeq(B+\epsilon+t)^{-1},\quad t>0.
\]
Integrate the scalar resolvent formula for log. It gives
log(A+epsilon)<=log(B+epsilon). B is bounded above and bounded away from
zero at this finite geometry. For a vector in the quadratic-form domain
of H, spectral monotone convergence as epsilon decreases to0 gives
\[
 \boxed{\ \beta\langle\psi,\Delta_s\psi\rangle
 \le a\langle\psi,{\cal H}\psi\rangle+
 E_{\rm vac}\|\psi\|^2,\qquad
 E_{\rm vac}=\beta P_s-\log\lambda_0\ge0.\ }\tag{TC1.1}
\]
The possibly unbounded negative logarithm of compact A is handled by this
regularization, rather than by treating A^{-1} as bounded.

For Pi_E=1_[0,E](H),
\[
 \boxed{\ \Pi_E M_{\Delta_s}\Pi_E
 \preceq(E_{\rm vac}+aE)\Pi_E/\beta.\ }\tag{TC1.2}
\]
This is an all-coefficient source Gram inequality. It is not a bound only
on sampled eigenfunctions or on translation-invariant sources.

## 2. Pay the actual Perron scalar

The unit vector1 is physical and neutral. Since M is gauge invariant,
the Gauss integration drops from its Rayleigh expression exactly:
\[
 \lambda_0\ge\langle1,A1\rangle
 =\int M(U)\prod_e
 \frac{e^{\beta\Re(U_eV_e^{-1})}}{F_0(\beta)}
 M(V)\,dU\,dV .
\]
For beta>=1 restrict every U_e and V_e to the SU2 geodesic ball of radius
r=1/(2 sqrt(beta)) around I. The probability of this ball obeys
\[
 p_r={2\over\pi}\int_0^r\sin^2t\,dt
 \ge{8r^3\over3\pi^3}
 ={1\over3\pi^3\beta^{3/2}}.
\]
A four-edge spatial plaquette has geodesic distance at most4r, hence
1-W_p<=8r² and M(U)M(V)>=exp(beta P_s-2P_s).
Likewise Re(U_e V_e^{-1})>=1-2r². Since F_0(beta)<=exp(beta), each
normalized kinetic factor is at least exp(-1/2). Thus
\[
 \lambda_0\ge
 e^{\beta P_s-2P_s-E_s/2}
 (3\pi^3)^{-2E_s}\beta^{-3E_s}.
\]
Consequently
\[
 \boxed{\ 0\le E_{\rm vac}\le C_{\beta,V_s}:=
 2P_s+E_s/2+2E_s\log(3\pi^3)+3E_s\log\beta.\ }\tag{TC1.3}
\]
This is a conservative actual-law variational estimate; no optimal
constant or uniform physical spectral gap is inferred.

Combining gives, for the entire physical energy window,
\[
 {1\over P_s}\Pi_E M_{\Delta_s}\Pi_E
 \preceq {C_{\beta,V_s}+aE\over\beta P_s}\Pi_E
 =O(\log\beta/\beta)\Pi_E+
 {aE\over\beta P_s}\Pi_E.\tag{TC1.4}
\]
The O constant is absolute for the stated3D periodic geometry. There is
no fixed-degree restriction and no division by a rare source/class mass.

## 3. Actual spatial Gram geometry

Each spatial link has four spatial staples. For their unit quaternion
vectors v_1,...,v_4, define D_e^sp=sum_{i<j}(1-v_i dot v_j).
For any actual link u,
\[
 D_e^{sp}\le4\sum_i(1-u\cdot v_i).
\]
This follows from D=8-|sum_i v_i|²/2 and |sum_i v_i|>=u dot sum_i v_i:
equivalently 4 sum_i(1-u dot v_i)-D
=|sum_i v_i-4u|²/2>=0.
Every face has four edges, so sum_e D_e^sp<=16 Delta_s. Therefore
\[
 \Pi_E M_{E_s^{-1}\sum_eD_e^{sp}}\Pi_E
 \preceq {16(C_{\beta,V_s}+aE)\over\beta E_s}\Pi_E.\tag{TC1.5}
\]
Also Pi_E 1_{Delta_s>=d} Pi_E <=
min(1,(C+aE)/(beta d)) Pi_E for d>0.

These are spatial four-staple statements, not an unstated bound on all
six spacetime staples. A physical observable F acts on the vacuum through
psi=F Omega/||F Omega||; it is admitted here only if this vector belongs
to the specified energy window (or has the stated finite mean energy).
A polynomial formula for F alone does not establish that condition.
Arbitrary temporal sources, frozen caps and pins require their own law.

## 4. Meaning and next obstruction

This advances the source-admission part of the actual magnetic Schur
gate: the geometry estimate holds on all low-energy physical states,
rather than a fixed-degree algebra which may not cover those states.
It does not imply a nonvacuum gap. Vacuum and arbitrarily slow modes can
all have small action. The estimate also controls an average over the
whole spatial volume, not every local patch, and does not pay an
integrated boundary response.

Next obstacle: degree-free energy admission still does not control
source concentration on a specified rare configuration set or give a
manageable finite representation of the whole low-energy window.
Need the actual thermal diagonal and its trace price, with the true
Perron normalization retained.

## Sources, mechanism and deduplication

Frank Hansen, The fast track to Loewner's theorem, arXiv:1112.0098v3,
https://arxiv.org/pdf/1112.0098 .
Read Theorem5.2 and its complete proof (printed pp18–19), Corollary5.1
and the relevant preceding integral representation. The source discusses
matrices; the compact-operator quadratic-form regularization above is
proved here directly from inverse order and spectral convergence.
No unbounded-log extension is silently attributed to the source.
The logarithm specialization is the elementary resolvent integral.

SciSpace discovery was used; malformed/abbreviated search excerpts were
not treated as statements of theorems. A version-suffixed arXiv open failed;
the unversioned PDF was actually read and identifies v3 on its first page.
Existing physical transfer/Gauss/center contracts, ETD34 source geometry
and generic operator-log theory are inherited. The new return is their
fully priced physical-energy magnetic Gram application above.

