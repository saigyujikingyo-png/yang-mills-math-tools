# CV1 — An actual Wilson collar, with a minimum two-link separator

Base: `3a0d90b410aa1aaace9a0d27b4ded1c3bf09dc07`. Gate: `P1-PHYSICAL-HANDLE-CHANNEL`.
Status: **PROVED-DRAFT** (finite-lattice identity); the physical channel gate remains **OPEN**.

## Trigger and primary mechanism

`CV1-trigger.json` was recorded before retrieval. The failed step was to regard two intersecting, complete coordinate Polyakov lines as conditionally independent. Four original 23-plaquettes contain a link from each line. Dropping these faces changes the law.

Primary reading: P. de Forcrand and O. Jahn, *Monte Carlo Overrelaxation for SU(N) Gauge Theories*, arXiv:hep-lat/0503041v1, §1, Eq. (1), PDF page 2, [primary PDF](https://arxiv.org/pdf/hep-lat/0503041). The read passage writes the exact one-link conditional density as an exponential of the staple matrix; it is used only for this local factorization. No simulation claim or continuum inference is imported.

## Frozen law and geometry

Let \(\Lambda=\prod_{\mu=0}^3\mathbb Z/N_\mu\mathbb Z\), with every \(N_\mu\ge3\). Use normalized Haar measure and the original, possibly center-twisted Wilson weight
\[
 w_m(U)=\exp\{\beta\sum_p\epsilon_{p,m}\operatorname{Re}U_p\},
 \qquad\operatorname{Re}V=\tfrac12\operatorname{Tr}V,
 \quad\epsilon_{p,m}\in\{\pm1\}.
\]
The source \(F\ge0\) is prescribed in advance, and for this theorem is measurable with respect to the retained links \(R\). A source depending on fresh links is not discarded; its extension is a later gate.

At spectator site \(s=(x_0,x_1)\), choose the entire direction-2 line at \(x_3=0\) and direction-3 line at \(x_2=0\). Their four crossing faces have bases
\((x_2,x_3)\in\{0,-1\}^2\).
The corresponding incidence graph is \(K_{2,2}\): its vertices are the two 2-links at \(x_2\in\{0,-1\}\), and the two 3-links at \(x_3\in\{0,-1\}\). Thus a minimum vertex cover has size two.

Retain **the two direction-2 corner links**. All other \(N_2-2+N_3\) links of this cross are fresh bulk links \(B_s\). No Wilson plaquette contains two links of \(B_s\). A symmetric four-link collar is valid but unnecessary.

For several crosses, choose spectator sites forming an independent set of the nearest-neighbor graph \(C_{N_0}\square C_{N_1}\). Then no plaquette contains bulk links from different crosses. For even \(N_0,N_1\), one checkerboard has \(N_0N_1/2\) sites. All direction-0/1 transporter links are retained.

The two arms here are ordinary group-valued Polyakov products. They must not be identified with opposite-handed operators \(L_A\) and \(R_B\) acting on the same link: those operators commute exactly, \(L_AR_B=R_BL_A\). The present channel does not alter that inherited junction obstruction.

## CV1.1 — Exact conditional product and its unpaid scalar

Let \(B=\bigcup_sB_s\), and retain every other link as \(R\), as well as all twists and source data. For every fixed \(R,m\), there are real quaternions \(S_{e,m}(R)\), each a signed sum of exactly six unit staples, such that
\[
 w_m(U)=C_m(R)\prod_{e\in B}
  \exp\{\beta\langle U_e,S_{e,m}(R)\rangle_{\mathbb R^4}\},
 \quad |S_{e,m}|\le6.
\]
When \(S_{e,m}\ne0\), put \(h_{e,m}=\beta|S_{e,m}|\), \(V_{e,m}=S_{e,m}/|S_{e,m}|\). At zero staple choose any \(V\). Then the normalized conditional law is exactly
\[
 \mu_m(dU_B\mid R)=\bigotimes_{e\in B}
 \frac{\exp[h_{e,m}\operatorname{Re}(U_eV_{e,m}^{-1})]}{Z_4(h_{e,m})}\,dU_e,
 \qquad Z_4(h)=\frac{2I_1(h)}h,\quad Z_4(0)=1.
\]
The retained-law weight is, equally exactly,
\[
 F(R) C_m(R)\prod_{e\in B}Z_4(h_{e,m}(R))\,dR.
\tag{CV1-scalar}
\]
Neither this scalar nor its class dependence is canceled. If the common law sums over \(m\), that discrete variable is retained first; mixing class-conditional products need not be product.

### Proof

A plaquette in the 23-plane meets two selected links precisely at the four corners described above. A plaquette in a 02,12,03,13 plane meets two selected links only if their spectator sites are neighbors. The collar and independent-set condition exclude these cases. Therefore each action summand contains at most one fresh variable. Cyclicity of the real quaternion trace makes that summand linear in the four real coordinates of that variable. Summing its six incident plaquettes gives \(S_e\). Normalized Haar on \(S^3\) gives
\(Z_4(h)=\frac2\pi\int_0^\pi e^{h\cos\theta}\sin^2\theta\,d\theta=2I_1(h)/h\).
Fubini proves both the conditional product and CV1-scalar. Every original face is assigned once, either to \(C_m\) or its unique fresh link. No action term was omitted.

## Return and next obstruction

This realizes a genuine independent conditional **bulk-link** family in the full four-dimensional Wilson law, with arbitrary noncentral staples and all side faces. It does not yet give the NC3 arm contraction: at high \(\beta\), a single vMF link is sharply concentrated, so its even density is not close to Haar. CV2 must use products of fresh links, not promote a one-link trace bound to a uniform matrix estimate.

Checks: exact incidence enumeration in `checks.py`, CV1 section, includes unequal tori, four crossing faces, minimum separator two, six-face degrees, checkerboard packing, and retained transporters. These certify the finite combinatorics, not the continuum gap.
