# MC3 — actual source-weighted action and Gram occupation at logarithmic source price

Status: **PROVED-DRAFT**, using the explicitly scoped inherited ETD30B periodic partition theorem and APO20 source norm theorem. Reflection positivity and ETD11 are not inputs.

## Original law, constants and source contract

Use the complete four-dimensional periodic SU(2) Wilson law, every period at least4, with a fixed prior π on closed center twists, sumπ=1 and π_0>0. Set V=number of vertices, P=6V, n=3V+1, m=3V−3, c=8/(3π³), C=sqrt(2/π), and
\[
 \Delta(U,\kappa)=\sum_p\left(1-\tfrac12\operatorname{Tr}(\eta_{\kappa,p}U_p)\right),
 \quad z_\beta=\sum_\kappa\pi_\kappa\int e^{-\beta\Delta}\,dU.
\]
The prior is held fixed while the coupling changes. Define
\[
 A_{\beta,V}=12\log\beta+m\log(16/\pi)-2n\log c+16P-2\log\pi_0.
\tag{MC3.1}
\]
For β≥1, the inherited exact partition bounds imply
\[
 \log E_{\mu_\beta}e^{\beta\Delta/2}
 =\log(z_{\beta/2}/z_\beta)\le A_{\beta,V}/2.\tag{MC3.2}
\]
The upper partition bound holds for every positive coupling and the lower bound is only used at β≥1. No unsupported bound throughout an anisotropic interpolation is being used.

Let F be any common measurable source with finite positive norm and let ν=μ_β^F. If its actual relative entropy H_F=D(ν||μ_β) is finite, then
\[
 \boxed{\beta E_\nu\Delta\le A_{\beta,V}+2H_F.}\tag{MC3.3}
\]
For a gauge-invariant finite polynomial source span obeying APO20 SP5, with source-graph chords C_src and degrees L_e,
\[
 H_F\le\log R_{C_{src}},\quad
 \log R_{C_{src}}=\sum_{e\in C_{src}}\log(d_{L_e}/c_{L_e})
       +2\sum_{e\in C_{src}}L_e\log(1+6\beta).
\tag{MC3.4}
\]
Consequently the source cost in (MC3.3) is **additive logarithmic**, not a factor R_(C_src) multiplying the source-free mean. This holds simultaneously over all coefficients of the source span. A source fixed at the endpoint β may have β-dependent coefficients: freeze those coefficients during the auxiliary comparison. The source remains identical in all twist classes.

## Proof

The inherited periodic-tree theorem gives
\[
 z_t\le C^m t^{-3m/2}\ (t>0),\qquad
 z_\beta\ge\pi_0 c^n\beta^{-3n/2}e^{-8P}\ (\beta\ge1).
\]
Substitution at t=β/2 yields (MC3.2), retaining n−m=4. For any bounded random variable X and any ν≪μ, concavity of log gives the entropy inequality
\[
 E_\nu X-D(\nu\Vert\mu)
 =E_\nu\log\left(e^X\frac{d\mu}{d\nu}\right)
 \le\log E_\mu e^X.
\]
Apply it with X=βΔ/2. All deficits are bounded on the fixed lattice, so no integrability extension is needed. This proves (MC3.3). The normalized source density is at most R_(C_src) by APO20 SP5, so its log has ν-average at most logR_(C_src), proving (MC3.4). The tree/source theorem is used with its complete unpinned, gauge-invariant-law scope; arbitrary caps and raw pins are not included. QED.

## Actual Gram-defect occupation for the whole finite source span

For every original link e, form its six correctly oriented unit staples and
\(D_e=\sum_{i<j}(1-v_i\cdot v_j)\). The exact pointwise bound inherited from ETD30B is
\[
 D_e\le6\sum_{p\ni e}\delta_p.
\]
Every plaquette has four edges. Thus, without any translation invariance of the source,
\[
 \sum_eD_e\le24\Delta,\qquad
 \boxed{E_\nu\left[\frac1{4V}\sum_eD_e\right]
 \le\frac{6(A_{\beta,V}+2\log R_{C_{src}})}{\beta V}.}\tag{MC3.5}
\]
For \(B_\delta=(4V)^{-1}\#\{e:D_e\ge\delta\}\),
\[
 E_\nu B_\delta\le\frac{6(A_{\beta,V}+2\log R_{C_{src}})}{\delta\beta V}.
\tag{MC3.6}
\]
The assertion is a simultaneous positive matrix inequality. For a basis Φ of the whole source span, define actual matrices \(G=E\Phi^*\Phi\) and \(G_{B_\delta}=E[B_\delta\Phi^*\Phi]\). Then
\[
 G_{B_\delta}\preceq
 \min\left(1,\frac{6(A_{\beta,V}+2\log R_{C_{src}})}{\delta\beta V}\right)G.
\]
This preserves every source cross term. It controls the **fraction of geometrically bad stars**, not the event that even one star is bad and not a prescribed local star favored by the source.

When logβ=O(V), −logπ0=O(V), and logR_(C_src)=O(V), the mean bad fraction is O(1/β) uniformly over the source coefficients. In particular a fixed number of gauge source cycles of fixed degree has logR=O(logβ), and its volume-averaged energy cost vanishes with V. For growing degrees the actual c_L factors must be paid; no degree-uniform estimate is silently assumed.

## Tail available from the same paid partition input (zero extra event)

For 0≤θ<1 put
\[
 B_{\beta,V}=6\log\beta+m\log C-n\log c+8P-\log\pi_0.
\]
The exact same partition bounds and pointwise source envelope give
\[
 E_\nu e^{\theta\beta\Delta}
 \le R_{C_{src}}e^{B_{\beta,V}}(1-\theta)^{-3m/2}.
\]
Hence
\[
 \nu(\beta\Delta\ge x)\le
 \min\left(1,\inf_{0<\theta<1}
 e^{\log R+B_{\beta,V}-\theta x-(3m/2)\log(1-\theta)}\right).
\tag{MC3.7}
\]
The coarse constant B is extensive. This is an exponential tail above an extensive threshold, not a sharp local plaquette tail or a replacement for joint RP estimates. It may also bound B_δ through Δ≥δV B_δ/6.

## Remaining dynamics

The true sign-conditioned response, source-dependent Gram messages and class mass remain unchanged. Low geometric defect is compatible with local target-class detection. None of (MC3.3)–(MC3.7) is favorable signed-cycle occupation or a physical transfer contraction. This result pays a source-normalization obstacle in a geometric estimate; it does not pay the nonperturbative signed response.

## Same-round conditional domino adapter (zero additional event)

For a family of original eleven-face dominoes whose selected two-link pairs are pairwise link-disjoint, let `A_i,B_i` be the two five-staple fields used in JR1/JR3. A legal family of size `V/16` exists when all four periods are even: fix distinct directions `mu,nu`, take every basepoint whose four coordinates are even, and use the links `(x,mu),(x+nu,mu)`. Different bases use distinct selected links. The surrounding eleven-face boundaries may overlap; no block independence is needed here. For the first link `u_i`,
\[
 5-|A_i|\leq5-u_i\cdot A_i
 =\sum_{p\in\text{its five nonshared faces}}\delta_p,
\]
and similarly for the second. Thus a block with `|A_i|<4` or `|B_i|<4` contributes at least one unit to the sum of its ten nonshared deficits. Across a family with disjoint selected link pairs each face is counted at most four times. Consequently
\[
 \#\{i:|A_i|<4\text{ or }|B_i|<4\}\leq4\Delta.
\]
For a legal family of size `n=V/16`, Markov's inequality and (MC3.3) give
\[
 \boxed{\mu_\beta^F\!\left(\frac{\#\mathrm{bad}}n>\epsilon\right)
 \leq\min\left(1,\frac{64(A_{\beta,V}+2\log R_{C_{src}})}
 {\epsilon\beta V}\right).}
\tag{MC3.8}
\]
The inequality needs no source translation invariance or independence between blocks. With fixed per-link source degree, JR3 applies to the conditional polynomial section on every good block; sections with zero conditional norm have zero tilted exterior mass. Thus (MC3.8) pays occupation of JR3's **conditional** full-test-function reserve under the indicated global source contract. It still does not bound the fully integrated signed boundary message, and this direct assembly adds zero research events. JR1 and JR3 were read within the same ETD34 round and remain PROVED-DRAFT.

The source support may even occupy the whole lattice. For the entire gauge-invariant polynomial space with degree at most a fixed `L` in every original link, a spanning tree leaves `3V+1` chords, so
\[
 \log R\leq(3V+1)\left[\log(d_L/c_L)+2L\log(1+6\beta)\right].
\]
Under `logβ=O(V)` and `−logπ0=O(V)`, (MC3.6) and (MC3.8) are therefore `O_L(logβ/β)` uniformly over all coefficients in this global source space, and still vanish as β increases. Fixed small source cycle rank gives the sharper `O(1/β)` rate. This extension uses the unpinned gauge-invariant source contract; arbitrary caps, raw pins, or degree growing without paying `c_L` do not inherit it.

## Inspected dependencies and primary mechanism

- ETD30B R1-PERIODIC-TREE-ENERGY.md, commit225e6dd21bf81c0ffccbd47c58b6a7dac0b55e47, complete file read, especially exact elimination order and bounds(R1.1)–(R1.3). Inherited at zero count.
- APO20 SP2,SP3,SP5 at258468b8, complete files read. The source graph/gauge and polynomial coercivity costs are inherited at zero count.
- R. Atar, K. Chowdhary, P. Dupuis, *Robust bounds on risk-sensitive functionals via Rényi divergence*, arXiv:1310.6391v1, https://arxiv.org/pdf/1310.6391, equation(1.1) and Section4 proof of Theorem2.1, especially(4.1)–(4.3), read. Mechanism: preserve the exact Radon–Nikodym factor and normalizer before logarithmic/exponential comparison. The elementary entropy specialization is proved above; no risk-sensitive model is substituted for Wilson.
- S. Chatterjee, *The leading term of the Yang–Mills free energy*, arXiv:1602.01222v6, https://arxiv.org/pdf/1602.01222, original model/results read for scope. Its U(N) free-energy asymptotic is not imported as an SU(2) source theorem and is not counted as a new proof input.
