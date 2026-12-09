# GI4 — pay the exceptional set in the actual global adjoint inverse

2026-12-09. **PROVED-DRAFT.** This completes an expected classical response,
not the physical mass gap. The failure trigger is in TRIGGERS.md.

## Source mechanism and deterministic witness

Re-read Diaconis–Saloff-Coste, *Comparison Theorems for Reversible Markov
Chains*, Ann.Appl.Probab.3(1993)696–730, Section2B Theorem2.1 proof. Its
path-telescoping/congestion mechanism is applied directly to actual
orthogonal parallel transport, without a Markov-chain comparison assumption.
GI1's sharp negative-moment input and GI3's dense-anchor event are retained.

Take the four-holonomy patch of GI1 at x and x+4hat1, with Lambda=Lambda4.
Based at x the first two loops have length4 and the second two, transported
along the stem and back, have length12. For any adjoint vertex field f,
telescoping along a length l closed walk gives
`|(I-Ad U_loop) f(x)|² <= l sum_(walk traversals)|d_U f|² <= l² E(f)`.
Repeated traversals are included. Thus the deliberately conservative bound

\[
 \Lambda |f(x)|^2\le C_0 E(f),\qquad C_0=2\cdot4^2+2\cdot12^2=320 
\]

holds on the entire spatial torus. Let V be its number of vertices and
D a bound on shortest path length from x to any vertex, for instance
`D=sum_j floor(N_j/2)`. Path telescoping and Minkowski imply

\[
 \|f\|\le\sqrt V(\sqrt{C_0/\Lambda}+\sqrt D)\sqrt{E(f)},
 \qquad G^{-1}\le2V(C_0\Lambda^{-1}+D).                 \tag{GI4.1}
\]

Consequently the exact conditional four-link integral from GI1 pays

\[
 \mathbb E_{\rm bridge}G^{-2}\le
 M_2:=8V^2(C_0^2 c_2 C_\beta^2+D^2),
 \qquad c_2=3\,4^{2/3}.                              \tag{GI4.2}
\]

The estimate is uniform in every two-step endpoint and every retained
boundary variable. No typical-exterior condition is used.

## Combine the good event and the genuinely integrable tail

GI3 gives `G^-1<=K_r` outside a bridge event of probability delta_r.
Cauchy–Schwarz now has its required finite second moment, so

\[
 \mathbb E_{\rm bridge}G^{-1}\le K_r+\sqrt{M_2\delta_r}.
                                                               \tag{GI4.3}
\]

The global bad event and the four-holonomy witness may be dependent;
Cauchy–Schwarz does not require independence. Apply GI2 to the entire
nonnegative observable G^-1, obtaining the full-source matrix estimate

\[
 \boxed{P_\theta G^{-1}P_\theta
 \preceq\theta^{-2}(K_r+\sqrt{M_2\delta_r})P_\theta.}   \tag{GI4.4}
\]

For example choose `delta=1/[V²(1+D)²]` and
`r=ceil((16 log(V/delta))^(1/3))`, provided it fits. Then the exceptional
contribution is at most a universal constant times C_beta+1, and

\[
 P_\theta G^{-1}P_\theta
 \preceq C\theta^{-2}
 [1+\beta+\log^{2/3}(V(1+D))]P_\theta.                \tag{GI4.5}
\]

On the stipulated balanced fixed-physical-volume logarithmic-beta path,
the bound is O(theta^-2 beta). It is simultaneous over the entire physical
energy window and includes its Perron source.

This return is a new paid expectation, not the invalid step of discarding
an exceptional set. The original single-pair inverse has infinite mean,
so using it in (GI4.2) would fail. The new second moment of the joint patch
is the concrete integrability repair.

## Limitation motivating GI5

Every eigenmode was bounded by the smallest connection eigenvalue. For a
volume-averaged Green trace in spatial dimension3 this can be wasteful.
The trace may have a better beta/volume bound even though neither quantity
is the physical Wilson propagation gap. This prompts a separate heat-trace
attack; it does not authorize changing the target to a classical operator.
