# H3 — Four conditional orbital convolutions restore a uniform source bound

Status: **PROVED-DRAFT**. This pays a finite compact-group smoothing and
center comparison. Its conditional input law has not been embedded into the
interacting isotropic Wilson measure.

## Trigger and source operation

H2 refutes both the one-factor L2 shortcut and the two-factor
absolute-continuity shortcut: an unmatched support cap permits terminal bias
one. A third or later convolution must be analyzed with its even mass and
the entire odd representation tail, not only its lowest-spin coefficient.

Retrieved primary operation: Hare–Wilson–Yee, *Pointwise estimates of the size
of characters of compact Lie groups*, J. Austral. Math. Soc. 69 (2000),
61–84, DOI `10.1017/S1446788700001841`, Section 5, especially the orbital
Fourier transform preceding Proposition 5.1 and Remark 5.1. The full primary
PDF section was read. The source derives regularity from normalized-character
decay and Peter–Weyl summability. We apply the SU(2) formula directly and
separate center-even and center-odd tails; our explicit comparison below is
not claimed to be the source's theorem.

## The fixed-anchor theorem

Fix four arbitrary elements Q_j in SU(2), with eigenangles theta_j, and take
four mutually independent probability-Haar P_j. No randomness or independence
is required of the Q_j after they are fixed. Suppose

\[
|\operatorname{Re}Q_j|\le a<1,\qquad
s=\sqrt{1-a^2},\qquad c_*=\frac{\pi^2}{8}-1.
\]

Let C be the ordered product of the four `[P_j,Q_j]`, let
`G=Q_1^-1 Q_2^-1 Q_3^-1 Q_4^-1`, and set

\[
e(a)=1-\frac{c_*}{s^4}.
\]

For any positive integer K define

\[
o_K(a)=\frac{2a^4}{3}K(K+1)(2K+1)+\frac1{4s^4K}.          \tag{H3.1}
\]

If e(a)>0 and `c_K(a)=o_K(a)/e(a)<1`, the law of C has a continuous density
p with respect to probability Haar and

\[
p^+(U)\ge e(a),\qquad |p^-(U)|\le o_K(a),\qquad
\boxed{|p^-(U)|\le c_K(a)p^+(U).}                          \tag{H3.2}
\]

Here `p^+/-=(p(U)+/-p(-U))/2`. Consequently every common nonnegative measurable
terminal weight W, of finite nonzero pooled mass, satisfies

\[
\left|\frac{\int W(U)p(U)dU-\int W(U)p(-U)dU}
{\int W(U)p(U)dU+\int W(U)p(-U)dU}\right|\le c_K(a).        \tag{H3.3}
\]

For a=1/10 and K=5, the explicit envelope is less than 0.096. The constants
are conservative, not asserted sharp. If any one anchor is exactly traceless,
the actual odd density vanishes identically, regardless of the loose envelope.

## Proof, including the full tail

Let sigma_j be the invariant probability measure on the conjugacy class of
Q_j. By centrality under convolution,

\[
\operatorname{Law}(C)=(\sigma_1*\sigma_2*\sigma_3*\sigma_4)*\delta_G.
\]

Set `b_nj=chi_n(Q_j)/n`. The central factor has the Fourier expansion

\[
\phi(V)=\sum_{n\ge1}n\left(\prod_{j=1}^4b_{nj}\right)\chi_n(V),
\qquad p(U)=\phi(UG^{-1}).                                \tag{H3.4}
\]

Since `|b_nj|<=1/(n s)` and `|chi_n|<=n`, its uniform absolute tail after n=N
is at most

\[
\frac1{s^4}\sum_{n>N}\frac1{n^2}\le\frac1{s^4N}.          \tag{H3.5}
\]

Thus it is a continuous density; positivity and normalization follow from
the convolution probability measure identified by these Fourier moments.
Right translation does not alter center parity or any uniform estimate.

Odd-dimensional representations are center-even. Their nontrivial terms are
therefore bounded by

\[
\sum_{\substack{n\ge3\\n\ \mathrm{odd}}}\frac1{s^4n^2}
=\frac{c_*}{s^4},
\]

giving the lower bound for p^+. For every even n, H1 gives the additional
bound `|b_nj|<=a`. Consequently

\[
\|p^-\|_\infty
\le\sum_{k\ge1}(2k)^2\min\left(a^4,\frac1{(2ks)^4}\right)
\le4a^4\sum_{k=1}^Kk^2+\frac1{4s^4}\sum_{k>K}k^{-2}
\le o_K(a).
\]

No finite-spin truncation replaces the theorem. The remainder in H3.5 is
also the explicit budget used by the numerical comparison.

Taking K of order 1/(2as) gives `o_K(a)=O(a)` as a tends to zero, while
`e(a)->2-pi^2/8>0`. This repairs the singular all-source discontinuity of a
single conditional commutator by genuine convolution. Four is a sufficient
count for this simple uniform proof; no minimality claim is made.

## Conditional exterior and actual residual

The Q_j may be arbitrary functions of retained exterior z. If, conditional
on z, the four P_j really have the reference product Haar law, and if all
other factors are a common terminal W_z(C), H3.3 survives any common positive
outer integration. No distributional assumption on the axes of Q_j is used.

If the actual integrated class masses instead have densities
`W_z(U) p_z((-1)^m U) r_m(z,U)` against common `dU dnu(z)`, every prior,
boundary and source dependence must be retained in those factors. The
already-proved ETD28 odds comparison then gives

\[
|b|\le\tanh\!\left(\operatorname{arctanh}c_K(a)+\Delta/2\right)
\quad\text{if } |\log(r_0/r_1)|\le\Delta.
\]

That last implication is reused, not counted as a new result. H4 attacks
the still-unjustified Haar hypothesis by an explicitly non-Haar orbital
process. A claim that arbitrary Wilson boundaries already satisfy it would
skip the remaining dynamical problem.
