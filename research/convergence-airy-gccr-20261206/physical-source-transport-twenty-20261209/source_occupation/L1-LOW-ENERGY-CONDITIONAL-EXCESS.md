# L1 — every low-energy physical source excludes large conditional excess

**Status: PROVED-DRAFT.** Contract: [CONTRACT.md](CONTRACT.md).

## Obstacle and return

SMA20 fixed-degree source estimates do not admit the growing polynomial
degree needed for complete physical spectral coverage. ETD34 MC5 even
constructs degree proportional to beta sources concentrated on a rare
conditional cap. The attempted inference from a fixed-degree theorem to
all low-energy states therefore fails. We instead approximate the actual
spectral range through a selected kinetic link, **before** dividing off
the magnetic multiplier. The norm error is relative to the original
Perron root; outside coefficient functions need no envelope.

The primary concentration proof of Simons--Dahlen--Wieczorek, SIAM Review
48 (2006), Sections4.1--4.2, identifies the largest restricted Gram
eigenvalue with the complete source concentration norm. Its unweighted
spherical spectrum is not imported. The actual thermal bound is inherited
from MC1; its Markov-zero proof was reread against Castillo--Costa--Rafaeli,
Coimbra17--43, Section2 proof(i)--(iv), equations(2.7)--(2.13).

## Theorem L1.1

Fix an original spatial link e, an integer J>=0 and x>0. Define

\[
 d_J=2^{3/2-\Phi_\beta(J+1)},\qquad
 \varepsilon_J=d_J/\theta,\qquad C_J=4J+3,
\]

and

\[
 q_J(x)=\begin{cases}
 1,&x\le C_J,\\
 \exp[-x+C_J+C_J\log(x/C_J)],&x>C_J.
 \end{cases}
\]

Then, with the original Haar Hilbert norm,

\[
 \boxed{\|1_{\{r_e\ge x\}}E_\theta\|^2
 \le \min\{1,[\varepsilon_J+(1+\varepsilon_J)\sqrt{q_J(x)}]^2\}.}
 \tag{L1.1}
\]

The inequality is simultaneous over every complex coefficient vector of
the entire physical spectral window. It is uniform in the spatial volume,
the position of e, the static background and the electric sector.

### Proof

Let `Pi_J` be the full link Peter--Weyl projection on n_e<=J, with all
other edge labels unrestricted. It commutes with K and P_G. Put

\[
 A_J=M P_G K_\beta\Pi_JM,\qquad R_J=A-A_J.
\]

ETD36 gives `R_J>=0` and `||R_J||<=d_J lambda0`. For any normalized
`f=E_theta f`, the inverse `A^-1` on this spectral window is bounded by
`1/(theta lambda0)`. Define

\[
 f_J=A_J A^{-1}f=M g_J,\qquad
 g_J=P_G K_\beta\Pi_J M A^{-1}f.
\]

Then `||f-f_J||<=epsilon_J` and `||f_J||<=1+epsilon_J`.
For almost every retained exterior z, the section `g_J(u_e,z)` is a
quaternion polynomial of degree<=J. Gauss averaging mixes matrix entries
inside each edge representation, and does not increase this degree. No
pointwise control of the exterior-dependent coefficients has been used.

At each fixed z, `|f_J|^2 du_e` is proportional to
`exp(H_e(z) dot u_e)|g_J(u_e,z)|^2 du_e`. Applying MC1 to this **actual**
conditional and optimizing the exponential Markov parameter gives

\[
 \int_{r_e\ge x}|f_J|^2du_e
 \le q_J(x)\int|f_J|^2du_e.
\]

Zero sections cause no normalization problem. Integrate the positive
inequality over the complete exterior. The triangle inequality now gives
`||1_B f||<=epsilon_J+sqrt(q_J)(1+epsilon_J)`. Taking the supremum over
the whole spectral space proves(L1.1). This is a norm approximation of
the true source, not replacement of the full Wilson law. QED.

## A genuine asymptotic exclusion, with all constants priced

For any fixed delta>0, choose a fixed c with `0<c<delta/4`, and
`J=floor(c beta)`. Then

\[
 \liminf_{\beta\to\infty}-{1\over\beta}
 \log\|1_{\{r_e\ge\delta\beta\}}E_\theta\|^2
 \ge \min\left\{
 {2(\log2)c^2\over4+c},
 \delta-4c-4c\log{\delta\over4c}\right\}>0,
 \tag{L1.2}
\]

provided `log(1/theta)=o(beta)`. The two rates come respectively from
the actual kinetic tail and the conditional polynomial concentration;
the cross term is bounded by their slower rate. This is uniform along
arbitrary growing spatial volumes. It does not require degree-uniform
thermal constants: their complete linear J cost is displayed.

For a simpler but weaker cutoff, `J=ceil(beta^alpha)`, `1/2<alpha<1`,
the two errors are respectively `exp[-c beta^(2alpha-1)]` and
`exp[-delta beta+o(beta)]`. A fixed-degree assumption has been removed
by a paid spectral estimate, not by qualitative density of polynomials.

## Limits

`r_e` omits the mismatch `4 beta-h_e`. It can vanish in curved stationary
configurations. This theorem alone therefore gives no small Gram mismatch,
no marked class balance and no physical gap. The actual low-energy
subspace, rather than all normalized L2 sources, is essential.
