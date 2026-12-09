# IR1 — Same complete charge law, vanishing actual vacuum Rayleigh fraction

2026-12-09. **PROVED-DRAFT conditional on the stated ETD39 actual-window draft.**
This is an original-model obstruction, not a finite-group replacement, a Gibbs
simulation, or a positive mass-gap estimate.

## Obstacle, primary mechanism, and scope

ETD39 proves that a useful boundary trial must retain charges of order
`sqrt(beta)`. Even the entire joint charge probability law does not fix the
relative phases between those charge sectors. Marvian–Spekkens,
*Modes of asymmetry*, arXiv:1312.0680v2, §II equations (2.1)–(2.6) and
Appendix A distinguish a charge distribution from inter-sector coherence.
We adapt that distinction using an actual partial-center rotation and prove
its spectral cost directly; no quantum-information mixing theorem is imported.

Use exactly the original untwisted, unpinned SU(2) spatial torus and complete
kinetic Gram of ETD39:

\[
G=K^{1/2}M^2K^{1/2},\quad
F_t=1_{[t\lambda_0,\lambda_0]}(G),\quad 0<t\le1.
\]

The full-window result below inherits the dyadic spatial periods at least eight,
`beta>=1`, the original spatial reflection/occupation hypotheses, and the
PROVED-DRAFT status of ETD38-SD5/ETD39-R1. Its one input is, for each specified
original spatial face `p`,

\[
\|F_t(1-W_p)F_t\|\le {C_*\over t\beta}.                 \tag{1}
\]

`C_*` is independent of volume, the face and `t`; all physical electric sectors
and all vectors in the exact spectral window are covered. No new audit of the
inherited occupation theorem is claimed.

Partition ORIGINAL links into `L,R`. At a switching vertex `x` of a crossing
face, let `Z_x=R_{L,x}(-I)` multiply the incident L links by the central element
`-I`, with the ordinary incoming/outgoing convention. It is a Haar-unitary
selfadjoint involution. Centrality ensures it preserves the actual Gauss
physical space; it also commutes with global electric-center sign operators.
It need not commute with `G`, and in fact

\[
 Z_x W_p Z_x=-W_p.                                     \tag{2}
\]

All boundary partial-gauge isotypic projectors commute with `Z_x`. In the
charge `m_x` representation, `Z_x` is the scalar `(-1)^{m_x}`. Thus for every
joint boundary charge event `Q_A` and every state `psi`,

\[
 \|Q_A Z_x\psi\|^2=\|Q_A\psi\|^2.                     \tag{3}
\]

This preserves the ENTIRE joint charge law, not just marginal occupations,
moments or a thermal cutoff. Individual original-link representation labels
are also preserved. These boundary charges are not the global electric flux.

## Actual cross-window orthogonality

For every `eta,theta in (0,1]`,

\[
\boxed{\quad
\|F_\eta Z_xF_\theta\|
\le \min\left\{1,\sqrt{C_*\over\beta}
 (\eta^{-1/2}+\theta^{-1/2})\right\}.
\quad}                                                   \tag{4}
\]

Proof. Let `P=1_{W_p>=0}`. For unit `phi in F_eta`, (1) gives
`||(1-P)phi||² <= C_*/(eta beta)`. Equation (2) gives
`||P Z_x psi||²=||1_{W_p<=0}psi||² <= C_*/(theta beta)` for
unit `psi in F_theta`. The level `W_p=0` causes no problem; the two inequalities
use nonnegative and negative halves as written. Split the inner product through
`P+(1-P)` and apply Cauchy–Schwarz to each term. Taking both suprema proves (4).
No independent draw of two exterior fields has been introduced.

## Actual Rayleigh collapse at an identical charge distribution

Since `0<=G/lambda0<=F_eta+eta(I-F_eta)`, (4) implies, for every unit
`psi in F_theta`,

\[
\begin{split}
{\langle Z_x\psi,GZ_x\psi\rangle\over\lambda_0}
&\le \min\left\{1,\eta+{2C_*\over\beta}
 (\eta^{-1}+\theta^{-1})\right\}.                         \tag{5}
\end{split}
\]

For `beta>=2C_*`, choose `eta=sqrt(2C_*/beta)`:

\[
\boxed{
{\langle Z_x\psi,GZ_x\psi\rangle\over\lambda_0}
\le \min\left\{1,
2\sqrt{2C_*\over\beta}+{2C_*\over\theta\beta}\right\}.
}                                                        \tag{6}
\]

In particular, take the TRUE normalized kinetic-image vacuum `Psi_0`.
`Psi_0` and `Z_x Psi_0` have exactly the same joint charge law, and the same
global electric sector, while their Perron-relative Rayleigh fractions are
respectively one and `O(beta^(-1/2))`. The proof does not construct or presume
an independently neutral vacuum. It changes only a known physical unitary
phase and measures the resulting failure on the original complete operator.

The full Rayleigh conclusion uses (1) for all positive `eta`, not only the
vacuum occupation bound. If only the vacuum-only ETD39 variant is accepted,
one still obtains `|<Psi_0,Z_x Psi_0>|<=2 sqrt(C_vac/beta)`; that alone does not
prove (6). This distinction is retained deliberately.

## Meaning and controls

This is a necessary coherence test for charge-dressed gluing. It does not rule
out correctly phased correlated trials, nor prove a small physical gap. The
same center-sign argument applies to U(1) with a partial phase `pi`, provided
the corresponding actual occupation input is available. Thus this obstruction
does not identify a non-Abelian mass-generating mechanism.

The finite continuous square diagnostic in `checks.py` uses exact character
fusion coefficients and compares the actual vacuum with its center-phase
rotation. It is only a floating finite-graph check, with a separately displayed
analytic tail cap; it is not an interval certificate or a replay of ETD39's
conversation-local program. Generic overlap and spectral-splitting algebra are
also tested without claiming that those finite matrices are Wilson fields.
