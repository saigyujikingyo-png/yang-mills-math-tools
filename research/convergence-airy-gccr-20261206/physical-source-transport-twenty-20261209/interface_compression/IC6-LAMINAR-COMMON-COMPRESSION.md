# IC6 — one positive Wilson compression with simultaneous laminar cut ranks

Status: **PROVED-DRAFT; ZERO NEW EVENT after final concurrent de-duplication.** The prepublication arrival `da43e85e6c456b289f5b06a260bd3ed579876578` contains ETD38 `spatial_compression/SC3-LAMINAR-SIMULTANEOUS-CUTS.md`, whose main theorem materially duplicates this independently derived return, including Gauss complement localization, one common positive approximation, simultaneous cut ranks and joint magnetic error. This proof and its checks are preserved, but its event credit is withdrawn. Parent `/root` proposed the laminar/complement repair during this return; the proof and checks below are a same-team joint derivation, not an independent review or outside-model result. See `FINAL-LATE-INTAKE-ETD38.md` for exact read scope and the final count.

## Trigger and targeted primary return

IC3 makes a common positive approximation from noncommuting feature projections, but its final range need not satisfy the previous cut constraints. Incoming ETD37's fused-charge decomposition also concerns one cut at a time. A collection of separately small interface ranks therefore still does not supply a single operator with all those ranks.

The primary source mechanism is nested angular-momentum coupling: Jarvis–Rudolph, [2407.01066v1](https://arxiv.org/html/2407.01066v1), section 2 equations (2.10)–(2.16), and Appendix A.1, coupled-state construction (A–1), expressly organize partial tensor products by a binary coupling tree. Major, [gr-qc/9905019v2](https://arxiv.org/pdf/gr-qc/9905019), section 5 equations (33)–(34), derives bundle Casimirs on a gauge-invariant vertex and explains commutation for disjoint bundles. We use only finite SU(2) representation algebra, not any quantum-gravity dynamics or continuum geometry claim.

We first derive the precise support obstruction for arbitrary overlapping bundles, then construct one actual full-Wilson approximation for a laminar family of original link sets. A family is **laminar** when any two sets are disjoint or one contains the other.

## 1. Why arbitrary simultaneous charge caps can restore a raw electric cutoff

At an `r>=3` valent Gauss vertex, take the angular momenta `J_i` in the outgoing representation conventions, using the dual representation at an incoming end. They obey ordinary SU(2) commutators and commute on different incident links. Write

\[
C_{ij}=(J_i+J_j)^2,\quad C_i=J_i^2,\quad J_{\rm tot}=\sum_iJ_i.
\]

Expansion gives the exact identity

\[
\sum_{i<j}C_{ij}=(r-2)\sum_iC_i+J_{\rm tot}^2. \tag{1}
\]

On Gauss singlets the last term vanishes. Suppose a vector lies in **every** spectral subspace `q_(ij)<=Q_(ij)` for the pair charges. Since each pair Casimir has eigenvalue `q(q+2)/4`,

\[
(r-2)\sum_i\langle C_i\rangle
\le\frac14\sum_{i<j}Q_{ij}(Q_{ij}+2). \tag{2}
\]

All pair projections commute with each original edge label. Thus the common intersection decomposes over those labels, and a nonzero block must satisfy the stronger support statement

\[
\boxed{(r-2)\sum_i n_i(n_i+2)
\le\sum_{i<j}Q_{ij}(Q_{ij}+2).} \tag{3}
\]

In particular bounded pair caps force bounded raw incident link representations. A single fused charge zero allows arbitrarily high mutually cancelling spins; the simultaneous all-pair zero cap allows only trivial incident representations. For a cubic vertex `r=6` and a common cap `Q`, each surviving link obeys

\[
n_i\le\sqrt{1+15Q(Q+2)/4}-1.
\]

This is a support statement, not an estimate on how much actual Wilson spectral mass is discarded. It must not be promoted to a physical gap obstruction. It shows why arbitrary exact simultaneous cut supports can erase the unrestricted boundary multiplicities that made one-cut compression useful.

Noncommutation is present on the physical intertwiner space, not merely in redundant gauge coordinates: the four-fundamental singlet pairings `(12)(34)` and `(13)(24)` have squared overlap `1/4`, so their rank-one charge-zero projections do not commute. The two unused incident links at a cubic vertex can carry the trivial representation. This exact control is in the checker. Abelian charges commute, although demanding enough bounded linear combinations can still bound their individual values; no confinement conclusion follows from either version.

## 2. Nested and disjoint partial Casimirs commute

Let `E` be the original finite spatial link set and `F` a finite laminar family of proper nonempty subsets `C of E`. No original link is duplicated. For a subset `C` and a vertex `v`, define

\[
J_{C,v}=\sum_{e\in C:e\ni v}J_{e,v},\qquad
\mathcal C_{C,v}=J_{C,v}^2.
\]

At the same vertex, disjoint subsets use different factors. If `C subset D`, write `J_D=J_C+J_(D\C)`; the Casimir `J_C^2` commutes with every component of `J_C` and with every component of the disjoint remainder. Hence

\[
[\mathcal C_{C,v},\mathcal C_{D,v}]=0.
\]

At distinct vertices the relevant endpoint group actions commute, including the left and right actions on the same link. It follows that all these partial Casimirs strongly commute. One direct domain justification is to decompose by the original edge Peter–Weyl labels: on each such finite representation block the preceding finite-matrix commutators vanish, and their orthogonal direct sum yields commuting spectral projections.

Choose for each `C` an arbitrary bounded spectral projection `Q_C` of its tuple of partial charges at the mixed vertices. In particular, use the finite label set

\[
I_C=\{\mathbf q:\mathcal C_{\beta,C}(\mathbf q)\le u_C\}
\]

from IC5's convex cost, or the incoming ETD37 R2 budget. They commute with `K_beta`, `P_G`, all electric center transformations, and with one another. No commutation with the magnetic multiplier `M` is asserted.

## 3. One common positive operator and an error with constant one

Suppose each single-cut loss has been paid in the original norm:

\[
\|M P_GK_\beta(I-Q_C)M\|\le\delta_C\lambda_0(A),
\qquad A=M P_GK_\beta M.
\]

For the IC5 cost, `delta_C=2^(3|S_C|/2-u_C)` is one valid choice. Define

\[
Q=\prod_{C\in F}Q_C,\qquad A_F=M P_GK_\beta Q M.
\]

Because the projections commute, `Q` is their **actual common orthogonal projection**, and

\[
I-Q\le\sum_{C\in F}(I-Q_C).
\]

Sandwiching gives

\[
\boxed{0\le A-A_F,\qquad
\|A-A_F\|/\lambda_0(A)\le\sum_{C\in F}\delta_C.} \tag{4}
\]

All original magnetic factors remain outside this common kinetic center. Equation (4) is valid on every physical source and in every electric sector simultaneously, without an inverse-vacuum or volume factor.

## 4. Complement localization preserves every chosen cut rank

Fix one `C in F`. Every other `D in F` is in one of three relations:

1. `D` is contained in `C`: `Q_D` acts only on `H_C`.
2. `D` is disjoint from `C`: `Q_D` acts only on `H_(C^c)`.
3. `D` contains `C`: replace its partial charges, **on the global Gauss range**, by those of `D^c`, which is contained in `C^c`.

Here the last step is an exact equality of spectral projections on that range. Indeed `(J_(D,v)+J_(D^c,v))psi=0` for any Gauss singlet. The two vector operators commute with each other, so

\[
J_{D,v}^2\psi=J_{D^c,v}^2\psi.
\]

Both Casimirs preserve the Gauss range. Their restrictions there are equal selfadjoint operators, hence have equal functional calculus. Apply the **same** cutoff function and original thresholds to the complementary charges; do not recompute a different cost or reference law. Thus

\[
P_GQ_D=P_G\widehat Q_{D^c}.
\]

Replacing all ancestors of `C` this way makes all factors except `Q_C` local to a side. The new local subsets remain nested/disjoint, so their products are bounded orthogonal projections `L_C^loc` and `R_C^loc`. They commute with the original kinetic and gauge projections. Therefore

\[
\boxed{P_GK_\beta Q
=(L_C^{\rm loc}\otimes R_C^{\rm loc})P_GK_\beta Q_C.} \tag{5}
\]

One-cut singlet decomposition, as in IC5 (7) or ETD37 R1, now implies

\[
\boxed{\operatorname{OSR}_C(P_GK_\beta Q)
\le R_C:=\sum_{\mathbf q\in I_C}\prod_{v\in W_C}(q_v+1)^2.} \tag{6}
\]

The local products in (5) cannot increase operator Schmidt rank. Crucially, (6) holds for **the same** middle operator for every `C in F`. We have not constructed one incompatible approximate transfer per cut. All bulk multiplicity spaces that survive the chosen laminar constraints remain exact and may be infinite dimensional.

## 5. Joint magnetic approximation and the simultaneous full-action theorem

Let `P_cross` be the union of original spatial plaquettes crossing at least one cut in `F`. Apply the inherited positive Poisson polynomial to the magnetic half multiplier of each face in this union **once**, with degree `D_p` and per-face relative error `epsilon_p`. Retain all other original magnetic half factors exactly. Set

\[
M'=D_M M,\quad
0\le D_M\le I,\quad
\|I-D_M\|\le\eta,
\quad \eta=1-\prod_{p\in P_{\rm cross}}(1-\epsilon_p).
\]

Define the one common operator

\[
\widetilde A_F=M'P_GK_\beta Q M'.
\]

It is positive and compact, preserves all gauge/electric symmetries, and obeys

\[
\boxed{\|A-\widetilde A_F\|/\lambda_0(A)
\le\sum_{C\in F}\delta_C+2\eta.} \tag{7}
\]

For every chosen cut at once,

\[
\boxed{\operatorname{OSR}_C(\widetilde A_F)
\le R_C\prod_{p\text{ crosses }C}d_{D_p}^{4},
\qquad d_D=(D+1)(D+2)(2D+3)/6.} \tag{8}
\]

**Proof.** Equation (4) gives `||A_F||<=lambda_0`. The multiplication sandwich `D_M A_F D_M` differs from `A_F` by at most `2 eta lambda_0`, proving (7). For a fixed `C`, every magnetic polynomial face not crossing `C` is wholly local to one side, whether or not it crossed another member of the family. The same is true of every unchanged exact magnetic factor, by the definition of the union. Absorb them into the two local operator factors in (5). The only rank costs at this cut are its own crossing face polynomials, each with half-multiplier rank at most `d_(D_p)^2`, appearing on both sides of the sandwich. This proves (8). ∎

The combined face error is charged over a union; summing a per-cut magnetic error would double count shared faces. Conversely, applying a polynomial only to one cut would leave an exact crossing exponential at another chosen cut and would not establish (8).

## Scope of the improvement

This closes IC3's simultaneous support/rank obligation **for a laminar family of original link partitions**. It supplies one actual all-source relative approximation with all of its chosen spatial cut ranks controlled. It is not a statement for arbitrary overlapping partitions, which retain the obstruction in section 1 and the factor-four error-only construction in IC3.

Finite simultaneous operator Schmidt ranks still do not evaluate the signed row/column residual of IC2, control the retained bulk multiplicity spectrum, or give physical-time contraction. Raising a one-step approximation to `N` requires a paid propagation analysis; inserting it only into the middle of `A^N` keeps the half-time bulk exact but can enlarge the spatial ranks of those full half blocks. No efficient algorithm, source completeness shortcut, or refinement-uniform gap follows merely from (8).

This was an actually executed independent return, but the final incoming SC3 proof makes its **retained event count zero**. Compatible simultaneous compression and its incompatible-cut control remain useful shared results. The Casimir identity, source reopens, six-spin checks, geometry checks, de-duplication and parent suggestion are not replacement events. No further event is opened to fill the resulting shortfall.
