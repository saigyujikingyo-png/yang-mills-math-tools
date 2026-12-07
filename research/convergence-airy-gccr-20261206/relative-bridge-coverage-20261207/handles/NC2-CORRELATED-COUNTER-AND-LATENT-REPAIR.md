# NC2 — Conditional matrix means do not multiply; a joint latent-noise repair

**Status:** PROVED-DRAFT. The reset law is an exact SU(2) probability counterexample. A positive joint smoothing representation is a CONDITIONAL physical input, not a consequence of known face clocks.

## Trigger, primary reading and operation

After NC1 removed centrality, a tempting extension was to use `||E[D_d(C_i)|past]||≤ρ_i` and multiply the bounds. `NC2-trigger.json` records why the tower-property attempt fails before the lookup. We actually read Thierry Lévy, *Yang–Mills measure on compact surfaces*, arXiv:math/0101239v1, §5.1 Theorem5.1.1 and its proof, Proposition5.1.3, and §5.2's unnormalized gluing formula, printed pp75–79 (PDF pp88–92), <https://arxiv.org/pdf/math/0101239>. The mechanism is conditional independence on a **fixed separating sigma-field**, with its partition weights retained. This is a two-dimensional source result; no four-dimensional gluing theorem is imported.

## NC2.1 — A smooth positive adapted reset counterexample

Let Z_1,…,Z_g be independent SU(2) heat variables at time τ>0. Put P_0=I and recursively

\[
C_i=P_{i-1}^{-1}Z_i,\qquad P_i=C_1\cdots C_i.
\]

Then P_i=Z_i for every i. For `F_{i−1}=σ(C_1,…,C_{i−1})` and every irrep d,

\[
E[D_d(C_i)\mid F_{i-1}]
 =e^{-(d^2-1)\tau/2}D_d(P_{i-1})^*.
\tag{NC2.1}
\]

Thus the conditional operator norm is at most
`ρ=e^{-3τ/2}<1` for **every nontrivial irrep and every past**. Nevertheless

\[
\left\|E D_d(C_1\cdots C_g)\right\|_{op}
 =e^{-(d^2-1)\tau/2},
\tag{NC2.2}
\]

independent of g. Even the unconditional marginals are well spread:
`C_1~H_τ`, and `C_i~H_(2τ)` for i≥2. The positive joint law on G^g is smooth, with Haar density

\[
\prod_{i=1}^gH_\tau(C_1\cdots C_i)>0.
\]

Indeed the triangular map between `(C_i)` and `(Z_i)` preserves product Haar. So positivity, uniform marginal heat smoothing, and chronological conditional matrix contraction do not imply product contraction.

The class core makes the scalar failure explicit:

\[
Z_m=E H_T((-I)^mP_g)=H_{T+\tau}((-I)^m),
\quad b_g=\frac{H_{T+\tau}(I)-H_{T+\tau}(-I)}
                 {H_{T+\tau}(I)+H_{T+\tau}(-I)}.
\tag{NC2.3}
\]

This stays strictly positive at fixed T,τ regardless of g, and tends to1 as T+τ↓0. It cannot be bounded by a constant times `ρ^g` for all g.

Every C∈SU(2) can be represented measurably as a commutator. Write `C=exp(iθ n·σ)`, choose a unit m⊥n, set `A=i m·σ` and `B=exp(−iθ n·σ/2)`; then `ABA^{-1}=B^{-1}` and `[A,B]=C`. This embeds the reset into correlated handle outputs. That lift has singular arm laws, so the reset is not asserted to satisfy NC1's independent heat-arm premise or to be an actual Wilson network. Its purpose is to disprove the proposed *conditional-matrix-means-only* composition rule, including for full SU(2) matrices.

## NC2.2 — A correct joint smoothing condition, allowing arbitrary base correlations

Let Λ be any finite nonzero **positive** measure on G^(2g), including arbitrary correlations among centers `(a_i,b_i)`. Normalize it to probability only for notation. Given all centers, let X_i,Y_i be mutually independent heat variables with specified times s_i,t_i, independent of Λ, and define

\[
A_i=X_i a_i,\quad B_i=Y_i b_i.
\tag{NC2.4}
\]

Equivalently the entire joint arm law is the product-coordinate heat smoothing

\[
\nu=(\bigotimes_i H_{s_i}\otimes H_{t_i})*\Lambda.
\tag{NC2.5}
\]

This is a joint property. It is stronger than separately heat-smoothed marginals and different from (NC2.1).

Allow arbitrary fixed functions of the centers `G_0,…,G_g∈SU(2)` between the handles; the retained word is

\[
W=G_0[A_1,B_1]G_1\cdots[A_g,B_g]G_g.
\]

Conditioning on the complete centers retains those transporters. NC1 and matrix submultiplicativity give

\[
\|E[D_d(W)\mid\Lambda\text{-centers}]\|_{op}
 \le\prod_i\min\{1,(1/d+E(s_i))(1/d+E(t_i))\}.
\tag{NC2.6}
\]

The conjugations/interspersed G_i cost no operator norm because they are unitary, **but they are held fixed by this conditioning**. This does not license conditioning on outputs that depend on the fresh noises or deleting hidden prefixes. Integrating Λ preserves the bound. The NC1 class ratio estimate, including the odd-d denominator deficit, follows with the product on the right. The actual common mass of Λ multiplies both classes and cancels; it is not replaced by an independent-Haar exterior law.

In particular, the thirteen-handle certificate at s_i=t_i=1 remains valid under any latent center correlations and arbitrary retained inter-handle transporters, provided (NC2.5) is the actual common prior and the only displayed class change is the core center sign.

## Conditioning and source contract

For exterior R, let the exact positive conditional class integrals be

\[
K_m(R)=c(R)\int H_T((-I)^mW)\,\nu_R(dA\,dB),
\]

where c(R)>0 is common and ν_R is the **original source-weighted** prior. If ν_R has (NC2.5), the bound applies. If an event G of R has bound ε(R), averaging uses

\[
Q(dR)\propto[K_0(R)+K_1(R)]\,\rho(dR),
\quad |b|\le Q(G^c)+E_Q[1_G\epsilon(R)].
\]

An internal source which depends on the fresh X_i,Y_i cannot be absorbed into Λ without proving a new positive deconvolution. A class-dependent exterior factor remains in K_m and adds the corresponding relative scalar. Labels, global cocycle and endpoint charges are fixed throughout.

## New obstacle

The positive joint representation (NC2.5) now isolates exactly what would suffice, but known short **face** prefixes and actual opposite-handed shared-link roots do not supply this order-one **arm** smoothing. NC3 seeks a verifiable weaker joint coefficient condition and a way to price residual source/side factors without reducing everything to tiny uniform density ratios. The reset law is a mandatory regression control for that next adapter.
