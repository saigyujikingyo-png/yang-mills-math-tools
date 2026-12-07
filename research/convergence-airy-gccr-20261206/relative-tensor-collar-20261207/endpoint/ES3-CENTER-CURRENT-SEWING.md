# ES3 — Exact sewing under the actual law, with source currents retained

2026-12-07. PROVED-DRAFT. Baseline `cd345b45b030d20de2c8f64762bc9dc0a29a729c`. This is a new core/collar organization of the actual ETD16 Wilson orientation integral. It does not establish a physical good-collar probability or all-source spectral contraction.

## Trigger and primary-source return

ES2 cannot be multiplied across shared roots without retaining their joint law, and an externally globally neutral source need not be even at each root. Triggered retrieval: Chelkak–Cimasoni–Kassel, *Revisiting the combinatorics of the 2D Ising model*, arXiv:1507.08242v3, §1.2 Eq. (1.2), pp. 4–5. Only finite sign averaging into even subgraphs and the source/sign-cut bookkeeping are imported. No planar Pfaffian identity, critical parameter or Ising decay theorem is imported into four-dimensional gauge theory. The following source-current formula is derived directly for the actual quaternion collars.

## 1. Exact positive ring identity

Retain K>=3 collective core roots g_i in SU2 around the original direction-3 ring. Between consecutive roots, integrate disjoint collars including their true Wilson M,D terms. Keep all actual shapes, exterior, other center labels, physical-time extent, and all scalar normalizers in a variable R. Assume:

A core may be a **thick interval**, not just one retained layer. In each such interval choose g_i at one internal layer and write all its original layer orientations as g_z=g_i h_z, h_root=1. Product Haar disintegrates exactly. Put every h_z in R. All internal core bonds, including longitudinal D terms, are then even under g_i -> -g_i and remain in F without being approximated. The two adjacent collars end at g_i h_left and g_i h_right; these exact endpoint translates stay in their kernels. Translation does not alter ES2's representation-norm envelope. No layer is deleted, and no core-relative shape is sampled independently. This is the specific extension beyond charging all internal tensors in each R9 interval by their absolute norm.

1. Each collar gives a positive kernel K_i(g_i,g_{i+1};R). It is invariant under simultaneous endpoint sign change. This follows for the original Wilson orientation chain by changing all internal signs along with both endpoints, since its site tensors are center-even.
2. A central mark inside the collar gives K_i(g_i,-g_{i+1};R). No source depending oddly on an internal variable has been dropped in this relocation.
3. The remaining nonnegative factor F(R,g_1,...,g_K) is invariant under **each** retained root sign separately and is identical in the two sectors. It may be large and nonfactorized. For example it includes all original transverse potentials at retained core layers, exp[-beta<Ad_{g_i},M_i>], arbitrary even source factors, and positive nonlocal functions of the projective orientations. Every common factor is included exactly once.
4. The only mark-dependent factors are the displayed collars. Additional mixed odd coarse interactions or a pure marked scalar cannot be silently absorbed in F.

Define

\[
 E_i(g,h)=\tfrac12[K_i(g,h)+K_i(g,-h)]>0,\quad
 O_i(g,h)=\tfrac12[K_i(g,h)-K_i(g,-h)],\quad r_i=O_i/E_i.
\]

E_i is even in each endpoint, O_i odd in each, and |r_i|<1. Put a single total twist m on the last collar. Then

\[
 Z_m=\int F\prod_{i=1}^K E_i\left[1+(-1)^m\prod_{i=1}^Kr_i\right]dR\prod_i dg_i, \tag{ES3.1}
\]

and therefore

\[
 b:=\frac{Z_0-Z_1}{Z_0+Z_1}=\mathbb E_Q\prod_i r_i,
 \qquad dQ=\frac{F\prod_iE_i\,dR\prod_i dg_i}{\int F\prod_iE_i}. \tag{ES3.2}
\]

**Proof.** Average the original positive integrand over the K independent changes g_i -> sigma_i g_i. A chosen odd collar subset survives precisely when each core has even incident degree. On a simple ring only the empty and full subsets survive. The full subset receives (-1)^m, proving (ES3.1). The sum of the two positive sector masses is twice the displayed denominator, proving (ES3.2). No distribution of g_i was replaced. □

This is the useful structural gain: arbitrarily strong transverse/core tensors stay exactly in Q and incur no nuclear-norm penalty. That does not imply their distribution is innocuous; they bias which collars are good. Their bias is preserved in the correct probability measure Q.

## 2. Full-representation collar estimate and actual residual price

For a normalized invariant reference collar, ES2 gives E_i^ref>=1-E(q_i) and |O_i^ref|<=O(q_i), hence

\[
 |r_i^{ref}|\le R(q_i):=\min\left\{1,\frac{O(q_i)}{1-E(q_i)}\right\} \tag{ES3.3}
\]

when E(q_i)<1; otherwise use 1. There is no representation cutoff. The exact scalar normalizer cancels only in this local ratio and remains in Q.

Suppose both actual signed collar masses obey e^{-C_i}K_i^ref<=K_i^act<=e^{C_i}K_i^ref. Their log-odds differ from reference by at most 2C_i. Thus

\[
 |r_i^{act}|\le \rho_i:=\tanh\{C_i+\operatorname{atanh}R(q_i)\}. \tag{ES3.4}
\]

Use rho_i=1 when the reference estimate is trivial. A sufficient C_i is the original R9 residual sum **inside collar i**, excluding the retained core transverse tensor. Formula (ES3.2) now yields the original-law bound

\[
 |b|\le\mathbb E_Q\prod_i\rho_i. \tag{ES3.5}
\]

This realizes a precise handoff from fixed endpoints to integrated core rotations. It does not claim that the distribution Q is the bare/reference law or that an unweighted tensor mean controls its rare bad collars.

For example, if S_i>=log10 and C_i<=1/20, then

\[
 R(1/10)=202000/440249,
 \quad e^{1/10}\frac{1+R}{1-R}<3,
 \quad \rho_i<1/2.
\]

The exponential inequality is certified rationally in `checks.py`. If at least sixteen such collars occur except on an event of probability delta **under Q**, then

\[
 |b|\le\delta+(1-\delta)2^{-16}<\delta+1/40000. \tag{ES3.6}
\]

This is an explicit conditional target, not a measured or proved physical typical-event statement. With coherent physical cross-section stiffness, ETD16 R8 makes S_i small, so this theorem honestly becomes trivial. Enlarging cores to swallow every difficult term may shorten the collars until the condition fails. This geometric tradeoff is still unpaid.

## 3. General sources: the exact open-current ledger

Separate a nonnegative source W(R,g) from a center-even background F_0. Define its center Fourier components

\[
 W_A(R,g)=2^{-K}\sum_{\sigma\in\{\pm1\}^K}
       \left(\prod_{i\in A}\sigma_i\right)W(R,\sigma_1g_1,...,\sigma_Kg_K).
\]

For a collar subset J let partial J be its odd-degree core set. Exact sign averaging gives

\[
 Z_m[W]=\sum_{J\subseteq E(C_K)}(-1)^{m\mathbf1_{e_*\in J}}
  \int F_0 W_{\partial J}\prod_iE_i\prod_{i\in J}r_i\,dR\prod_i dg_i. \tag{ES3.7}
\]

The same elementary formula holds on an arbitrary finite core graph, with its full even-subgraph collection. On the original ring, nonzero W_A with A nonempty creates paths ending at the source cores. Global neutrality W(-g_1,...,-g_K)=W(g_1,...,g_K) only forces W_A=0 for odd |A|; it does not eliminate two-ended paths. Since W>=0, |W_A|<=W_empty pointwise, but using that bound still leaves those shorter paths and their true source-normalized denominator. There is no automatic full-ring product estimate.

This is also the correct ledger for physical source support: if a source is unchanged by each whole-layer center relocation needed in the chosen slab, its nonempty components vanish. If its Wilson path crosses those layers, its resulting component must be kept. No Euclidean-time support is moved, and no equality of source masses under different mark placements is asserted without this condition. Formula (ES3.7) supplements, rather than contradicts, the existing SB3 warning.

## 4. Full-SU2 Wilson source counterexample, with all tails

The source obstruction is not a two-state surrogate. Use an actual invariant conditional Wilson rotor ring of even length K, normalized bond

\[
 f_r(u)=e^{r\operatorname{Re}u}/Z_4(r),\qquad r>0,
\]

and the strictly positive source W=1+epsilon Re(g_{K-1}^{-1}g_0), 0<epsilon<1, on the marked bond. This is a globally center-neutral local plaquette-trace source in the corresponding frozen Wilson frame; it is odd in the two endpoint roots separately. In R6 it occurs at coherent A=B=1 and coherent relative shapes with r=beta times the transverse width. The counterexample concerns a permitted conditional configuration/source, not its frequency in the Wilson law.

Integrating the other K-1 bonds exactly yields

\[
 Z_m[W]=\int k_{K-1}(u)f_r((-1)^mu)
                  [1+\epsilon\operatorname{Re}u]du,\qquad
 k_{K-1}=f_r^{*(K-1)}. \tag{ES3.8}
\]

The inherited all-mode estimate gives ||k_{K-1}-1||_infty<=U(S), S=(K-1)3/(2r+3). Also

\[
 \int f_r(u)\operatorname{Re}u\,du=A(r)=I_2(r)/I_1(r).
\]

Hence Z_0[W] -> 1+epsilon A(r), Z_1[W] -> 1-epsilon A(r), and

\[
 \lim_{K\to\infty} b[W]=\epsilon A(r)>0. \tag{ES3.9}
\]

In contrast the source-free twist imbalance goes to zero. Quantitatively, put d=(1+epsilon)U(S)<1. From |Z_m-(1+(-1)^m epsilon A)|<=d,

\[
 |b[W]-\epsilon A|\le\frac{d(1+\epsilon A)}{1-d}. \tag{ES3.10}
\]

`checks.py` certifies the full infinite character tail and the Bessel ratio by outward rational sums for r=1, epsilon=1/2, K=32. In particular b[W]>0.1198, despite a very long smoothing chain. No truncated spin model or independent replacement measure is used. Replacing the source by its per-layer center projection would remove this obstruction, but would change the prescribed source; (ES3.7) instead retains it.

## 5. Returned gate and exact limits

At a finite or already justified coarse scale, the returned target is the Q-weighted count of paid collars separating possibly large **center-even cores**, together with the source-current support ledger. This is narrower than paying all core tensors by absolute norms and broader than the free-root R10 formula. It still needs handling of additional mixed odd effective interactions; source support compatible with the required centered physical space; physical-time propagation and volume/continuum gates. A center parity identity is available for U1 as well. The SU2 quaternion tensor and allmode constants do not by themselves separate the phases or prove non-Abelian confinement. All original physical gates remain OPEN.

**Same-round integration restriction from PB1 (zero extra ES cycles).** A sibling cold review connected this certificate to `physical-block-round/PB1-ACTUAL-CERTIFICATE-COLLAPSE.md`. I read that proof. In its exact coordinate-H common law and inherited ETD11 joint-tail scope, moving large transverse tensors into cores does **not** save the full-width bare-physical collar route. On smooth longitudinal layers, either S_i<=log2 (then E(e^-S_i)>=1 makes (ES3.3) trivial), or the longitudinal residual price alone is at least beta w/4, making (ES3.4) approach one. Thus the absolute collar envelope itself tends to one under that refinement, even with zero core price. ES2–ES3 are valid finite/coarse algebraic interfaces, not a solution to actual bare-physical good-collar occupation. The next physical input must retain stiffness in a relative class-sensitive collar comparison or provide a different paid coarse/shape-integration entrance; it cannot simply request the same ruled-out good-collar event again.
