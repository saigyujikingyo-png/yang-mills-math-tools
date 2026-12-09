# IR2 — Collective parity coherence has an actual Rayleigh price

2026-12-09. **PROVED-DRAFT**, conditional on precisely IR1's inherited actual
full-window occupation contract. No actual independence hypothesis.

## New obstacle and source return

IR1 invalidates a particular wrong phase. Could a trial instead retain all
thermal charges, discard relative parity phases, and combine the resulting
sectors incoherently? Read Marvian–Spekkens 1312.0680v2 §II.B equations
(2.23)–(2.25), which express uncertain phase reference as a group average and
Fourier attenuation. Here the finite center average is exact, and its cost is
bounded in the ORIGINAL full Wilson kinetic Gram rather than a surrogate.

## Geometry and exact center Fourier projectors

Choose `b` switching vertices and crossing faces `p_i` such that the partial
center involutions `Z_i` commute and

\[
 Z_iW_{p_j}Z_i=(-1)^{\delta_{ij}}W_{p_j}.                \tag{1}
\]

One actual torus construction is: partition positive-direction links by
whether their base `x_0<L_0/2`; at the interface `x_0=L_0/2`, choose switching
vertices with even `x_1` and any `x_2`, and the `01` face ending there. Each
selected `Z_i` flips the one L normal link at that vertex; no other selected
center flips that face. For even tangential periods,
`b=(L_1/2)L_2` on this one interface. There is no assumption that the associated
faces are statistically independent. The incidence construction is checked in
`checks.py` on two even tori.

For a subset `A` of the `b` labels write `Z_A=prod_{i in A}Z_i`. Every nonempty
`A` flips at least one selected face. IR1 therefore gives

\[
\|F_tZ_AF_t\|\le h_t,
\qquad h_t=\min\{1,2\sqrt{C_*/(t\beta)}\}.
                                                               \tag{2}
\]

For each character `chi` of `Z_2^b`, the exact orthogonal projector is

\[
 Q_\chi=2^{-b}\sum_A\chi(A)Z_A.
\]

Taking the identity term separately yields

\[
\boxed{
\|Q_\chi F_t\|^2=\|F_tQ_\chi F_t\|
\le 2^{-b}+(1-2^{-b})h_t.
}                                                        \tag{3}
\]

No dimension of the spectral window occurs. The RHS may be clipped at one.
In particular the vacuum's joint charge-parity distribution cannot concentrate
in one parity character even though the magnitudes of its charges are large.

## Every parity-incoherent state has a small Rayleigh fraction

Let `rho` be ANY positive trace-one operator on the actual physical space that
commutes with all `Z_i`, equivalently `rho=sum_chi Q_chi rho Q_chi`. It can have
arbitrary thermal charges, arbitrary multiplicities, and correlations inside
each parity block. Spectral splitting and (3) give

\[
\begin{split}
{\operatorname{tr}(G\rho)\over\lambda_0}
&\le t+2^{-b}+2\sqrt{C_*/(t\beta)}.                       \tag{4}
\end{split}
\]

For `beta>=C_*`, take `t=(C_*/beta)^(1/3)`:

\[
\boxed{
\sup_{\rho:\,[\rho,Z_i]=0}
{\operatorname{tr}(G\rho)\over\lambda_0}
\le\min\{1,2^{-b}+3(C_*/\beta)^{1/3}\}.
}                                                        \tag{5}
\]

Thus a boundary with growing `b`, together with `beta->infinity`, loses its
entire useful Perron-relative Rayleigh fraction if all these parity coherences
are discarded. This excludes much more than the independently zero-charge
product state of ETD39: every boundary charge may be retained.

The quantity in (5) is the variational Rayleigh expectation of a density
operator. Pure vectors inside one `Q_chi` are included. A global physical
electric sector is a different label; the `Z_i` commute with it, so all the
arguments can also be restricted to one existing electric sector when the
occupation hypothesis is valid there.

## Dephasing a true low-window state keeps all charge probabilities

For unit `psi in F_theta` define

\[
\Delta(\rho)=2^{-b}\sum_A Z_A\rho Z_A
=\sum_\chi Q_\chi\rho Q_\chi,
\qquad\rho=|\psi\rangle\langle\psi|.
\]

Every joint boundary-charge probability is unchanged. Yet averaging the
identity orbit point and applying IR1 to every other point gives the sharper
state-specific bound, for `beta>=2C_*`,

\[
{\operatorname{tr}(G\Delta(\rho))\over\lambda_0}
\le 2^{-b}+(1-2^{-b})
\left(2\sqrt{2C_*\over\beta}+{2C_*\over\theta\beta}\right).
                                                               \tag{6}
\]

This compares a concrete actual state and its actual phase-erased version,
not independently chosen charge distributions.

Two useful direct consequences are recorded with ZERO additional event credit.
First, Parseval on this exact finite center group gives, with
`p_chi=||Q_chi psi||²`,

\[
 \sum_\chi p_\chi^2
 =2^{-b}\sum_A|\langle\psi,Z_A\psi\rangle|^2
 \le 2^{-b}+(1-2^{-b}){4C_*\over\theta\beta}.             \tag{7}
\]

Second, since `0<=G/lambda0<=I` and `rho-Delta(rho)` has trace zero,
an actual Rayleigh reserve `tr(G rho)/lambda0>=c` requires

\[
\|\rho-\Delta(\rho)\|_1
\ge2\left[c-2^{-b}-3(C_*/\beta)^{1/3}\right]_+ .          \tag{8}
\]

This quantifies the required charge-parity coherence. It does not construct it
or bound the nonvacuum dynamics once it is present. A U(1) partial `pi` phase
has the same center-group calculation; this is not a confinement criterion.
