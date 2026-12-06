# ETD11 MR1–MR2: non-tree price and distributed covariant axes

Date: 2026-12-06 (client date). Frozen baseline: `77edb4232bcd94bec19a7022147ae99233cd4fc2`.
Gate: **P1-MARKED-RENORMALIZED-RESPONSE**, OPEN.
Scope: exact finite Wilson boundary action identities, classical obstructions and repairs. These are not estimates of the actual reflected probability law or a continuum mass gap.

## MR1 — the exact non-tree-loop matrix price

### Trigger, retrieval, return

`MR1-TRIGGER.json` was written before retrieval. The attempted repair was to charge the remaining tree-dressed crossing faces only to local plaquette deficits. The obstruction was that non-tree root loops can be noncentral even at zero corrected Wilson action. SciSpace located de Forcrand–Pepe, *Center Vortices and Monopoles without lattice Gribov copies*, hep-lat/0008016. Primary PDF section II, equations (2.1)–(2.5), supplies the covariant adjoint-energy/eigenvector construction. We use that operation, not its numerical confinement conclusions. The return below is an independently derived local Wilson identity and an original-Wilson-background counterexample.

### 1. Exact crossing-face formula

Represent SU(2) by unit quaternions, with `Re` equal to half the fundamental trace. A crossing face has

\[
 P_{\rm phys}=a b c^{-1}d^{-1}.
\]

The marked cut links are `a,c`. The transverse link `d:x→y` and root transports `V_x,V_y` are unchanged. Put

\[
 P=V_xP_{\rm phys}V_x^{-1},\qquad L=V_xdV_y^{-1}.
\]

For `a↦V_x^{-1}gV_xa`, `c↦V_y^{-1}gV_yc`,

\[
 w'_p=\operatorname{Re}(gPLg^{-1}L^{-1}).\tag{MR1.1}
\]

Thus tree faces (`L=1`) are invariant for **all** `P`, without a small-field event. Let `g_±=cosθ±n sinθ`, where `n` is an imaginary unit quaternion, and set `l=Im L`, `a=Im(PL)`. Conjugation rotates the imaginary three-vector by `±2θ`, so

\[
 \operatorname{Re}P-\frac{w'_++w'_-}{2}
 =2\sin^2\theta\,[a\cdot l-(a\cdot n)(l\cdot n)].\tag{MR1.2}
\]

This remains valid for arbitrary plaquette signs. For each crossing face let `η_p∈{±1}`, `λ_p≥0` be its **actual** magnetic coefficient (`β` for a full spatial action, `β/2` for a half action), and

\[
 \delta_p=1-\eta_p\operatorname{Re}P_p,\quad
 D=\sum_p\lambda_p\delta_p,\quad
 M=\sum_p\lambda_p l_pl_p^T,\quad
 E_n=\operatorname{Tr}M-n^TMn.
\]

Because `|Im(PL)−η Im L|≤|P−η|=√(2δ)`, Cauchy–Schwarz in (MR1.2) proves

\[
 \left|\frac{\Delta S_++\Delta S_-}{2}-2\sin^2\theta E_n\right|
 \le 2\sin^2\theta\sqrt{2DE_n}.\tag{MR1.3}
\]

This is an absolute error around a **relative signed action increment**; the local Wilson deficit has not been discarded. It is only the crossing spatial-face contribution. Temporal and other endpoint contributions must still be retained when inserting it into a transfer-kernel comparison.

### 2. An admissible adaptive axis, and the toron error it removes

`M` depends only on unchanged transverse links, so choosing an axis in its maximum eigenspace preserves the triangular Haar change of variables. For eigenvalue degeneracy choose a conditional uniform axis in the maximal eigenspace; this is covariant in law and avoids an unjustified globally oriented eigenvector choice. The optimal leading price is

\[
 E_* =\operatorname{Tr}M-\lambda_{\max}(M).\tag{MR1.4}
\]

If all root loops commute with one nonzero axis, choosing it makes every crossing trace exactly invariant, even when the plaquettes are not flat. By contrast a uniformly random axis charges `(4/3) sin²θ Tr M` on corrected-flat plaquettes. Thus Haar-axis averaging introduces a spurious positive price on a flat commuting toron; adaptive axes remove that price exactly.

### 3. Actual non-Abelian zero-action counterexample to a deficit-only estimate

Take the spatial `0,1,3` slice, sizes `N0,N1,N3≥2`, with static magnetic flux `m01=1`. Put quaternion `i` on direction-0 wrap links, `j` on direction-1 wrap links and `1` elsewhere. Put `η01=−1` on the wrap-corner `01` plaquettes. Every corrected plaquette is exactly `+1`. In particular all crossing `03,13` plaquettes have `P=1`.

Choose a transverse spanning tree avoiding wrap links. Its transports are all `1`. On the direction-3 cut there are `N1` non-tree loops `i`, `N0` non-tree loops `j`, and otherwise trivial loops. For full magnetic coefficient `β`,

\[
 M=\operatorname{diag}(\beta N_1,\beta N_0,0),\qquad
 \inf_n\Delta S(\theta)=2\beta\sin^2\theta\min(N_0,N_1).\tag{MR1.5}
\]

Here `ΔS_+=ΔS_-`; no averaging or probability surrogate is involved. At the center endpoint `θ=π`, the price vanishes. At `θ=π/2` it is positive despite `D=0`. Thus no bound of the form `intermediate common-root price≤C×local corrected deficit` can hold uniformly over the static flux backgrounds used by ETD10.

This does not prove that this background has a positive probability sufficient to force a thermal barrier. It disproves the proposed **pointwise** repair. U(1) has no pair of anticommuting lifts with these flat corrected plaquettes; the obstruction is explicitly non-Abelian, but it is an obstruction, not a mass-gap mechanism.

## MR2 — spreading the axis repairs seam growth, leaving a finite capacitance

### Trigger and primary proof segment

After MR1, `MR2-TRIGGER.json` froze the attempt to spread a covariant local axis over the transverse torus. The new obstruction was the absence of a common parallel axis for the irreducible flat twist. The primary source read was Tok–Langfeld–Reinhardt–von Smekal, *The Gluon Propagator in Lattice Landau Gauge with twisted boundary conditions*, section 2, equations (2.1)–(2.7), especially the exact periodic/antiperiodic color boundary conditions. A second original source, de Divitiis–Frezzotti–Guagnelli–Petronzio, hep-lat/9312085, equations (1)–(7), independently spells out the two-direction twist. The following discrete variational estimate is derived here, not quoted from either paper.

### 4. Exact local-axis Wilson energy, including nonflat error

Let the root-dressed rotations now vary: `g_x(θ)=cosθ+n_x sinθ`, where the unit axes depend only on unchanged links. Then every map is triangular Haar preserving and `g_x(π)=−1` is the desired center mark for every site. For an unchanged edge `d:x→y`, put `m_x=Ad_d n_y`. The crossing trace in a local frame is

\[
 w'_p(\theta)=\operatorname{Re}\{g_x(\theta)P_p(\cos\theta-m_x\sin\theta)\}.
\]

Averaging `θ` and `−θ` and writing `p=Im P` gives

\[
 w_p-\tfrac12(w'_p(\theta)+w'_p(-\theta))
 =\sin^2\theta\{\operatorname{Re}P(1-n_x\cdot m_x)
                  -p\cdot(m_x\times n_x)\}.\tag{MR2.1}
\]

The scalar/vector vector on the right, after subtracting its corrected-flat value, has Euclidean norm `|n_x−m_x|`, since

\[
 (1-n\cdot m)^2+|m\times n|^2=|n-m|^2.
\]

For arbitrary actual `λ_p,η_p`, let

\[
 E=\sum_p\lambda_p|n_x-\operatorname{Ad}_{d_p}n_y|^2,\qquad
 D=\sum_p\lambda_p(1-\eta_p\operatorname{Re}P_p).
\]

Then

\[
 \left|\tfrac12(\Delta S_++\Delta S_-)-\tfrac12\sin^2\theta E\right|
 \le\sin^2\theta\sqrt{2DE}.\tag{MR2.2}
\]

This bound uses all signs and all crossing magnetic weights. It says nothing yet about the conditional distribution of `D,E` under the reflected law.

### 5. Sharp scale of the distributed cost on the flat twisted background

For the MR1 static `m01=1` configuration, unfold the seams. The section satisfies

\[
 n(x+N_0,y)=R_i n(x,y),\quad n(x,y+N_1)=R_j n(x,y),
\]

where `R_i=diag(1,−1,−1)` and `R_j=diag(−1,1,−1)`. Its colors have shifts `(0,1/2)`, `(1/2,0)`, `(1/2,1/2)`. The eigenvalues of the adjoint graph Laplacian are exactly

\[
 4\sin^2\frac{\pi(k_0+\alpha_0)}{N_0}
 +4\sin^2\frac{\pi(k_1+\alpha_1)}{N_1}.
\]

Consequently

\[
 \lambda_{\min}=4\min_{\mu=0,1}\sin^2\frac\pi{2N_\mu},\qquad
 \mathcal E(n):=\sum_{xy}|n_x-\operatorname{Ad}_{d_{xy}}n_y|^2
 \ge\lambda_{\min}N_0N_1.\tag{MR2.3}
\]

Since each `|n_x|=1`, there is no zero-mode or norm loophole. The original Wilson action on the cut satisfies exactly

\[
 \Delta S(\theta)=\frac\beta2\sin^2\theta\mathcal E(n).
\tag{MR2.4}
\]

For a matching upper bound set `u=πx/N0`, `v=πy/N1` and

\[
 v_0(u,v)=(\cos v,\cos u,\sin u\sin v),\qquad n=v_0/|v_0|.
\]

It obeys both twisted boundary conditions, and

\[
 |v_0|^2=1+\cos^2u\cos^2v\ge1,\quad
 |\partial_uv_0|^2\le1,\quad |\partial_vv_0|^2\le1.
\]

Normalization cannot increase either derivative bound, hence each lattice difference is at most `π/Nμ`, including seam edges interpreted by the boundary conditions. Therefore

\[
 \mathcal E(n)\le\pi^2\left(\frac{N_1}{N_0}+\frac{N_0}{N_1}\right).
\tag{MR2.5}
\]

Combining the bounds at `θ=π/2`:

\[
 2\beta N_0N_1\min_\mu\sin^2\frac\pi{2N_\mu}
 \le \inf_n\Delta S
 \le\frac{\beta\pi^2}{2}\left(\frac{N_1}{N_0}+\frac{N_0}{N_1}\right).
\tag{MR2.6}
\]

On square tori the lower coefficient tends to `π²/2` and the upper is `π²`. Distributed axes thus improve `O(βN)` to `Θ(β)`. They do **not** supply a cutoff-uniform positive-path action estimate when the bare coupling diverges. The lower bound concerns this fixed-angle local-axis family on a genuine Wilson background, not all nonlinear surgery maps or free-energy paths.

### 6. What changed at the gate

The tree dressing can now be assessed by a **weighted root-loop covariance matrix**, and locally varying dressing by an **adjoint Dirichlet energy with an exact nonflat error**. No all-tree fine-alignment event is needed. The pointwise classical price cannot be made uniformly small by these two repairs alone. A quantum relative-response cancellation or a genuinely different change of variables remains necessary. The overall gate stays OPEN.

## Sources and scope boundaries

- de Forcrand–Pepe: https://arxiv.org/pdf/hep-lat/0008016, section II, equations (2.1)–(2.5). SciSpace discovery, primary PDF inspected.
- Tok et al.: https://researchers-admin.westernsydney.edu.au/ws/portalfiles/portal/221547690/LAT2005_334.pdf, section 2, equations (2.1)–(2.7). Primary author paper inspected; no propagator simulation conclusion imported.
- de Divitiis et al.: https://arxiv.org/pdf/hep-lat/9312085, section 2, equations (1)–(7). Two-direction transition-function algebra only.

All proofs above are PROVED-DRAFT with exact finite algebra checks attached separately. No external Fable/Neon session or Lean kernel replay is claimed.
