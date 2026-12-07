# ES2 — Two collars restore an even-core Haar comparison

2026-12-07. PROVED-DRAFT / CONDITIONAL-WILSON-INTERFACE. Inherits exact Wilson variables and sources of ES1 and ETD16 R6–R9. No spectrum or continuum gate is closed.

## Trigger and primary-source return

ES1 leaves a first-order boundary response, asymptotically order beta||M|| for stiff endpoints. The next obstacle is to integrate genuine boundary carriers without incorrectly asserting their law is Haar. Retrieved Hnybida, *Spin Foams Without Spins*, arXiv:1508.01416v2, §II Eq. (4), explicitly retaining the complete Wilson character series. The returned operation is to split that **full series** by the central character before taking a uniform norm. Its spin-foam asymptotics and suggested continuum limit are not used. ETD16 R7's proved all-mode Bessel envelope is inherited, not recounted as a new cycle.

## 1. Exact center-parity filter

Let k_L(a,g), k_R(g,b)>0 be normalized convolution collars of the ETD16 R7 reference, with actual fixed exterior endpoints and the actual translated Wilson bonds. Their exact scalar normalizers prod Z4(r_z) are kept outside the following formulas. Define even and odd parts in the internal root:

\[
 e_L(g)=\tfrac12[k_L(a,g)+k_L(a,-g)],\quad
 o_L(g)=\tfrac12[k_L(a,g)-k_L(a,-g)],
\]

and similarly for the right collar. If F(g)>=0 is any integrable even function, then

\[
 \int k_L(a,g)F(g)k_R(g,b)dg
   =\int F(g)\{e_L(g)e_R(g)+o_L(g)o_R(g)\}dg. \tag{ES2.1}
\]

No smallness of F is required. In particular F may contain exp[-beta<Ad_g,M>] with arbitrarily large M, or any retained positive source even under this root's center sign. The two single-odd terms vanish by g -> -g. The product of the two odd terms does **not** vanish.

Let S_i=sum_{z in collar i}3/(2r_z+3), q_i=e^{-S_i}. SU2's dimension-d representation has central character (-1)^{d-1}. ETD16 R7 bounds its full collar Fourier operator by q_i^{d-1}. Therefore, retaining every representation,

\[
 \|e_i-1\|_\infty\le E(q_i)
       :=\sum_{d\ge3,\ d\text{ odd}} d^2 q_i^{d-1}
       =\frac{1+6q_i^2+q_i^4}{(1-q_i^2)^3}-1,
\]
\[
 \|o_i\|_\infty\le O(q_i)
       :=\sum_{d\ge2,\ d\text{ even}} d^2 q_i^{d-1}
       =\frac{4q_i(1+q_i^2)}{(1-q_i^2)^3}. \tag{ES2.2}
\]

Unitary translation matrices do not change the bound. The sums converge absolutely for S_i>0 and require no fixed-spin cutoff. A zero-stiffness bond yields the Haar collar directly and E=O=0.

Define

\[
 \eta=E(q_L)+E(q_R)+E(q_L)E(q_R)+O(q_L)O(q_R).
\]

When eta<1, (ES2.1) gives the **unnormalized** comparison

\[
 (1-\eta)\int Fdg\le\int k_LFk_Rdg\le(1+\eta)\int Fdg. \tag{ES2.3}
\]

This is the returned useful estimate: it does not pay ||M|| and it does not replace the actual endpoint carrier by Haar. It bounds the cost of the replacement explicitly. For two positive even core functions F_0,F_1, possibly with different actual translated collars both obeying eta, the sector log-ratio error after restoring the scalar normalizers is at most

\[
 \log\frac{1+\eta}{1-\eta}=2\operatorname{atanh}\eta. \tag{ES2.4}
\]

Any mark-dependent scalar normalizer or unchanged exterior/source factor must still be included. A normalized bridge has its own denominator int k_Lk_R dg; (ES2.3) applied also to F=1 pays that denominator. It is not legal to identify the bridge measure itself with Haar.

## 2. Strict gain over an unfiltered norm

For equal collars q=1/10,

\[
 E=89801/970299,\quad O=404000/970299,\quad
 \eta=345547860599/941480149401<0.368.
\]

The unfiltered bound is (1+E+O)^2-1>1.276 and gives no positive lower comparison. At q=1/8, eta<0.599 while the unfiltered value exceeds 1.820. At q=1/20, eta<0.087. These are exact rational checks, not measured collar statistics.

As q decreases, the leading cost is quadratic: eta=34q²+O(q⁴), since E=9q²+O(q⁴) and O=4q+O(q³). The linear fundamental representation contaminant has been removed **only after** the two-sided even-core integration. A general source odd under g -> -g reintroduces the missing terms.

## 3. Return to the actual conditional Wilson collars

Let an actual collar be obtained by retaining its original M,D terms. If, for both central signs and fixed exterior/shapes/endpoints, its integrated kernel satisfies

\[
 e^{-C_i}N_i k_i\le K_i^{act}\le e^{C_i}N_i k_i,
\]

then (ES2.3) is multiplied by e^{±(C_L+C_R)} and N_LN_R. One sufficient deterministic price is precisely the ETD16 R9 sum of nuclear norms of transverse tensors **strictly inside that collar**, plus quaternion norms of its longitudinal residuals. Core tensors in F are excluded from C_i, because they have not been discarded. Shared endpoint even factors are assigned once to F or the exterior.

Thus a core with arbitrarily large matrix-Fisher tensor can be surrounded by two paid collars. This is a conditional interface, not a claim that the required collars occur with positive density in the actual physical Wilson law. In particular, a tensor that spills into a collar still costs there; non-pair coarse interactions crossing collars must be retained or separately bounded.

## 4. Adversarial test and next obstacle

Treating a globally center-neutral source as root-even would be false. An insertion odd at this root and another root can connect two collars and leave an open current. Moreover, independently multiplying (ES2.3) for overlapping collars would integrate a shared carrier twice. ES3 responds by integrating the complete ring of center signs exactly in the actual joint law, keeping the source's parity expansion. This obstacle-to-return, not another invocation of a norm inequality, is the next cycle.
