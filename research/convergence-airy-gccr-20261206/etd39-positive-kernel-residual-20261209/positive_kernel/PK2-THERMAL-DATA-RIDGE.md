# PK2 — a thermal-data ridge with a Perron-relative residual and bounded conditioning

**PROVED-DRAFT**, conditional discovery guarantee; deterministic positivity holds for every chosen node list. This is not a deterministic assertion that a sampled list has the required residual. Exact residual-moment verification remains a separate acceptance step.

## 1. Obstruction after PK1

The native Gram inverse can have an arbitrarily small positive eigenvalue even after exact gauge/orbit nulls are removed. Dropping a numerically small eigenvalue without payment can remove a physical slow source. Adding a fixed ridge gives positivity but may spoil the desired relative error when the thermal trace is large. We need a ridge chosen from actual finite data, not from the unknown true Perron eigenvalue.

Let C=L/Z, Z=Tr L, and let D=C_n be TC3's complete center-averaged empirical covariance. Thus Tr C=Tr D=1 and ||C||=1/Z_t, where Z_t=Tr(P^N). Write D=HH*. With complete center orbits, H has columns U_g phi_xi/sqrt(8n). Equivalently its unitary center-character decomposition has n columns Q_chi phi_xi/sqrt n in each sector. The true finite Gram is T=H*H and ||T||=||D||.

Fix 0<eta<1. Suppose the actual discovery event

\[
 \|D-C\|\le\eta\|C\| \tag{PK2.1}
\]

holds. TC7 supplies a conditional probability for this event under independent *complete configurations* from the original thermal diagonal law. Its assumptions, heat-trace price and sampling/oracle limitations are retained.

## 2. Data-defined regularization theorem

Choose a rigorous upper d_+>=||T|| and set

\[
 \delta={\eta\over1-\eta}d_+>0,\quad
 F_\delta=C^{1/2}H(T+\delta I)^{-1}H^*C^{1/2},\quad
 E_\delta=C-F_\delta.\tag{PK2.2}
\]

For *every* node list,

\[
 0\preceq F_\delta\preceq C,\qquad
 E_\delta=\delta C^{1/2}(D+\delta I)^{-1}C^{1/2}\succeq0.\tag{PK2.3}
\]

On (PK2.1),

\[
 0\preceq E_\delta\preceq\delta I,\qquad
 \operatorname{cond}_2(T+\delta I)\le {1\over\eta}.\tag{PK2.4}
\]

If also d_+<=kappa_d||D||, kappa_d>=1, its complete Perron-relative price is

\[
 {\|E_\delta\|\over\|C\|}
 \le\delta Z_t
 \le\kappa_d\,{\eta(1+\eta)\over1-\eta}.\tag{PK2.5}
\]

Proof. The push-through identity

\[
 H(T+\delta I)^{-1}H^*=D(D+\delta I)^{-1}
 =I-\delta(D+\delta I)^{-1}
\]

follows on the finite range from the singular-value decomposition and also holds on its orthogonal complement. It proves (PK2.3). From (PK2.1), ||D||>=(1-eta)||C|| and D>=C-eta||C||I. Hence delta>=eta||C|| and D+delta I>=C. Congruence yields C^{1/2}(D+delta I)^{-1}C^{1/2}<=I: for example the norm of (D+delta I)^{-1/2}C^{1/2} is at most one by the adjoint product inequality. This does not use an inverse of compact C. It proves the residual bound. Finally

\[
 \operatorname{cond}_2(T+\delta I)
 \le1+\|T\|/\delta\le1+(1-\eta)/\eta=1/\eta,
\]

and ||D||<=(1+eta)||C|| proves (PK2.5). No minimum positive Gram eigenvalue enters. This condition-number bound is deterministic and does not require (PK2.1); the relative residual bound does.

The elementary deterministic criterion C<=D+delta I alone suffices for E_delta<=delta I. It is equivalent to a full operator upper bound, so it must not be assumed solely from the finite Gram spectrum. The parent positive residual moments provide a separate deterministic route to acceptance.

## 3. Original Haar data and scale bookkeeping

Set h_i=L(x_i,x_i). In each character sector, the matrices determining the raw-scale approximation F_delta,raw=Z F_delta are

\[
 T_{\chi,ij}={L_\chi(x_i,x_j)\over n\sqrt{h_i h_j}},\quad
 B_{\chi,ij}={L^2_\chi(x_i,x_j)\over n\sqrt{h_i h_j}},\quad
 J_{\chi,ij}={L^3_\chi(x_i,x_j)\over n\sqrt{h_i h_j}},
 \quad L^r_\chi(x,y)={1\over8}\sum_g\chi(g)A^{rN}(x,gy).
\tag{PK2.6}
\]

With V_raw having columns Q_chi L(.,x_i)/sqrt(n h_i),

\[
 F_{\delta,\mathrm{raw}}=V_{\mathrm{raw}}(T+\delta I)^{-1}V_{\mathrm{raw}}^*,
 \quad 0\preceq L-F_{\delta,\mathrm{raw}},\quad
 \tau_{\mathrm{raw}}=\delta Z
\]

on the discovery event. The parameters T,d_+,delta contain no lambda_0 or Z. The exact trace Z is required only when converting an absolute covariance residual to raw transfer units; deterministic raw residual moments can instead be computed directly. All powers and traces retain the full original magnetic and Gauss integrations. The 1/n and 1/8 factors are necessary; replacing T by a separately normalized sector matrix changes the ridge and invalidates this price.

Because T+delta I is nonsingular, gauge-equivalent node duplicates can remain during finite inversion. They are exact nulls of H and V, so they add no physical component. Their contribution is delta in the coefficient matrix, with no inverse singularity. The range basis used by MR1 is still the actual range of V, not the redundant coefficient space; PK3 gives an inertia form that handles these nulls without whitening.

## 4. Limits and controls

The ridge gives a numerical stability/residual tradeoff, not spectral separation. A neutral excitation with eigenvalue arbitrarily close to the vacuum can be fully represented and still prevent the inertia test. A mode entirely missed by the chosen sources remains in the positive residual and must be paid. A rigorous but very loose d_+ keeps the condition bound but enlarges the residual through kappa_d. This is explicit, rather than an assertion that an arbitrary stable inverse is harmless.

## Primary proof read

Trigger: 2026-12-09 01:21:40 UTC, before lookup. Read Francis Bach, *Sharp analysis of low-rank kernel matrix approximations*, COLT2013/PMLR30, original publisher PDF, AppendixB.2, printed pp.15–17: the regularized projection identity(8), complete inverse-order derivation through the bound on K-L_gamma, and the remainder of that proof. https://proceedings.mlr.press/v30/Bach13.pdf . Only the regularized operator identity and inverse-order mechanism are transplanted. Its regression bias/variance comparisons, finite-design probability law and statistical prediction conclusion are not imported.

The return here is the actual thermal-data choice delta, complete source/center normalization, the Perron-relative bound without a Perron oracle, and the uniform 1/eta coefficient condition bound. TC7 concentration and the generic ridge identity are inherited mechanisms, not additional events.
