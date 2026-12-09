# SM4 — beta-uniform moments for the correlated eleven-face domino

Status: PROVED-DRAFT. Exact conditional law, all affected original faces,
a fixed class and the exterior frozen.

## Trigger and primary mechanism

SM2 fails for adjacent links sharing a plaquette; APO20 BT5 proves that a
near-flat domino retains finite correlation as beta increases.
Read DLMF10.32.2 https://dlmf.nist.gov/10.32 and Luescher–Weisz
https://arxiv.org/pdf/hep-lat/0108014 Sections3.2–3.3 equations3.6–3.9.
Retain the normalized joint block and pay a two-sided comparison with
different radial reference strengths. No product approximation is claimed.

## Simultaneous stationary frame

The actual density after frozen parallel transports is
\[
 p(u,v)\propto\exp\{c\,u\cdot v+a\cdot u+b\cdot v\},\quad
 c=\beta,\quad4\beta\le |a|,|b|\le5\beta.
\]
The simultaneous map (u,v) -> (normalized(a+cv),normalized(b+cu))
is a contraction in maximum Euclidean distance with constant<=1/3.
Integrate the derivative of normalization along a chord inside
a+c(unit ball), where its norm is bounded by1/(|a|-c)<=1/(3beta).
The other coordinate is identical. The unique fixed point is (u*,v*).
Put h1=|a+cv*|, h2=|b+cu*|; both are at least3beta.

With delta1=1-u dot u*, delta2=1-v dot v*, the full action difference is
\[
 S-S_*=-h_1\delta_1-h_2\delta_2+\Delta,\quad
 \Delta=c(u-u_*)\cdot(v-v_*),\quad
 |\Delta|\le c(\delta_1+\delta_2). \tag{SM4.1}
\]
It also proves that the fixed point is the unique global maximum.

## Exact normalizer comparison

Write r(h)=exp(-h)F0(h). SM1's scaled integral shows that h^(3/2)r(h)
increases, while r decreases. Thus for h>c>0,
\[
 \frac{r(h+c)}{r(h)}\ge(h/(h+c))^{3/2},\qquad
 \frac{r(h-c)}{r(h)}\le(h/(h-c))^{3/2}.
\]
Let q_- be the product of exact vMF laws with directions (u*,v*) and
strengths h_i-c, and q_+ the product at h_i+c. Normalizing the ORIGINAL
joint law via(SM4.1) gives pointwise
\[
 C^{-1}q_+\le p\le Cq_-,\quad
 C=\prod_{i=1}^2((h_i+c)/(h_i-c))^{3/2}\le8. \tag{SM4.2}
\]
The lower and upper reference distributions differ. This bounds
finite-block integrals, not a small-total-variation approximation.

## Complete finite-source norm

Let beta>=1 and degrees be L1,L2. Set
\[
 M_L=\frac{\sqrt2}{z_-}\int_0^\infty e^{-x}x^{1/2}W_L(x)\,dx.
\]
For h>=1, m_L||b_h||^2<=E_h|F|^2<=M_L||b_h||^2.
Changing h to h' in [h,Rh] rescales b_(ell,aj) by
(h/h')^(j+ell/2), whose squared magnitude is at least R^(-2L).
Tensoring these FINITE Gram comparisons gives
\[
 E_{q_+}|F|^2\ge\alpha E_{q_-}|F|^2,\quad
 \alpha=2^{-2(L_1+L_2)}\prod_{i=1}^2(m_{L_i}/M_{L_i}). \tag{SM4.3}
\]
Use ratio1 for a zero-degree factor. SM1–SM2 on q_- and the PAID
comparison(SM4.2–3) prove, for any integer p0>=2,
\[
 E_p|F|^{2p_0}\le
 8^{p_0+1}\alpha^{-p_0}\prod_iK_{L_i,p_0}
                         (E_p|F|^2)^{p_0}. \tag{SM4.4}
\]
This constant is beta-independent for fixed degrees. Hilbert-valued and
finite-source event Gram versions follow as in SM1–SM2. All interference
and the eleven-face interaction stay in p. Constants may be large.

The block remains open: it cannot contain a complete nontrivial plaquette
source. SM5 pays the separate four-link non-Abelian loop geometry,
quartic remainder and actual exterior occupation.
