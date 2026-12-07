# CV4 — The exact six-staple scalar and its alignment-sensitive price

Status: **PROVED-DRAFT**; original finite Wilson law, prescribed exterior source. No physical partition-ratio bound is claimed.

## Trigger and primary reading

CV3 left the actual class masses outside the normalized arm channel. The CV4 ticket was written before retrieving M. Lüscher and P. Weisz, *Locality and exponential error reduction in numerical lattice gauge theory*, [hep-lat/0108014v1](https://arxiv.org/pdf/hep-lat/0108014), §3.2–3.3, Eqs. (3.6)–(3.9). The read proof keeps the sublattice normalization and then averages conditional products under the original boundary law. Their SU(3) numerical results and the conditional confinement discussion in §3.4 are not assumptions here. We apply only finite conditional integration, with an explicit SU(2) evaluation.

## CV4.1 — The class-dependent scalar is local and explicit

Use CV1's fresh set \(B\). Put
\[
 K_m(R)=C_m(R)\prod_{e\in B}Z_4(h_{e,m}(R)).
\]
For two external twists,
\[
 \log\frac{K_0}{K_1}
 =\log\frac{C_0}{C_1}
  +\sum_{e\in B}\left[\log Z_4(h_{e,0})-\log Z_4(h_{e,1})\right].
\tag{CV4-scalar}
\]
Every term is part of the original scalar; no normalized matrix bound deletes it. Terms for links with identical signed staples cancel exactly. Thus the remaining bill is supported on fresh links incident to changed plaquettes plus changed exterior-only faces, rather than on all arm lengths.

## CV4.2 — A sharper alignment price than the six-face oscillation

For one fresh link, split its unit staple vectors into the ones whose signs agree and disagree between classes. With their original signs included, write
\[
 S_0=S_++S_-,\qquad S_1=S_+-S_-,\quad h_j=\beta|S_j|.
\]
Let \(\Delta_e=\log Z_4(h_0)-\log Z_4(h_1)\). Then
\[
 \operatorname{sgn}\Delta_e=\operatorname{sgn}\langle S_+,S_-\rangle,
\]
and
\[
 \boxed{|\Delta_e|\le
 \min\left\{\beta\big||S_++S_-|-|S_+-S_-|\big|,
 \frac{\beta^2}{2}|\langle S_+,S_-\rangle|\right\}.}
\tag{CV4-alignment}
\]
In particular the scalar is exactly unchanged when \(S_+\perp S_-\), regardless of their sizes. This is an exact local cancellation mechanism, not a global density assumption.

### Proof

\((\log Z_4)'(h)=I_2(h)/I_1(h)\) is positive and at most one, being the vMF mean of a coordinate in \([-1,1]\). The positive Bessel series also gives \(I_2(h)/I_1(h)\le h/4\) term by term. Therefore \(\log Z_4\) is 1-Lipschitz in \(h\), and 1/8-Lipschitz in \(h^2\), including at zero. Finally \(h_0^2-h_1^2=4\beta^2\langle S_+,S_-\rangle\). These facts prove both bounds and the sign claim.

## CV4.3 — A coherent original-Wilson countercontrol

Place the external 23-twist at \(x_2=x_3=0\). For each selected CV1 cross, exactly one fresh direction-3 link meets one changed plaquette. At the perfectly legitimate retained background \(R=I\), its six untwisted staples all equal \(I\). Hence
\[
 h_0=6\beta,\qquad h_1=4\beta,
 \quad \Delta_e=\log\frac{Z_4(6\beta)}{Z_4(4\beta)}>0.
\]
Lengthening both arms improves CV2 arbitrarily, but does **not** remove this scalar. At large \(\beta\), \(\Delta_e=2\beta-\frac32\log(3/2)+O(\beta^{-1})\); this asymptotic is only explanatory. The finite exact checks use positive Bessel-series intervals instead.

All neighborhoods of this retained background have positive finite-lattice measure. This refutes a uniform claim that normalized long-arm mixing alone makes the local class scalar close to one. It does not refute an average cancellation under the actual common law: that average is still the hard input.

The common normalized exterior law, when appropriate to the prescribed pair of classes, is
\(dQ_F=F(R)(K_0+K_1)dR/(Z_0(F)+Z_1(F))\).
The identity \((Z_0-Z_1)/(Z_0+Z_1)=\mathbb E_{Q_F}\tanh(\frac12\log K_0/K_1)\) therefore retains the displayed alignment bill and \(C_0/C_1\). It is an inherited normalization identity, not an additional counted result.

## Return and next obstacle

The bill is now tied to concrete six-staple alignment on the actual changed-face support. What remains before source applications is not the whole-arm oscillation: a local source or active side factor may touch only a few links, whereas the old NC3 coverage rule discards the entire handle after any touch. CV5 will retain these touched links and salvage all other fresh links, under the exact source-tilted activation posterior.
