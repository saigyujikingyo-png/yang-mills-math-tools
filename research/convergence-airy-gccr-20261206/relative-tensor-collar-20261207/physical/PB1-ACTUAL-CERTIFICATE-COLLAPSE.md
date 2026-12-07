# PB1 — actual Wilson energy forces the absolute rotor certificate to collapse

2026-12-07. Repository baseline `cd345b45b030d20de2c8f64762bc9dc0a29a729c`.
Evidence: algebraic statements **PROVED-DRAFT**; probability conclusions
**CONDITIONAL ON THE REVIEWED ETD11 R1 JOINT TAIL**, with its exact geometry and
law. No continuum construction, independent external audit, or Monte Carlo claim.

## 1. Frozen target and measure

Use the literal ETD16 R6–R9 Wilson slab, before an effective action is substituted.
Its longitudinal direction is 3. Each transverse layer has
`w = N0 N1` original `(2,3)` plaquettes. Write the exact layer coordinates
`u_(z,x)=g_z v_(z,x)`, `v_(z,x*)=I`. At fixed exterior and actual shapes, the
longitudinal energy at bond z is

\[
\sum_x W_{z,x}
=\epsilon_z\Re(g_z^{-1}g_{z+1}H_z)
+\epsilon_z\sum_{\alpha=1}^3
 \Re(g_z^{-1}i_\alpha g_{z+1}D_{z\alpha}).                 \tag{PB1.1}
\]

Here `W_(z,x)` is the **true twist-corrected** original Wilson half-trace,
including the same original central mark `epsilon_z` as both terms on the right.
It is not the uncorrected trace or an independent reference plaquette. Set

\[
E_z=\sum_x(1-W_{z,x}),\qquad d_z=\sum_\alpha |D_{z\alpha}|,
\]
\[
S_B=\sum_{z\in B}\frac3{2\beta|H_z|+3},\qquad
C_B=\beta\left[\sum_{z\in B^\circ}\|M_z\|_*+\sum_{z\in B}d_z\right].
\]

The R9 bound is `rho_B=1` when `U(S_B)>=1`, and otherwise

\[
\rho_B=\tanh\bigl(C_B+\operatorname{arctanh}U(S_B)\bigr),\qquad
U(s)=\frac{1+e^{-s}}{(1-e^{-s})^3}-1.                   \tag{PB1.2}
\]

The measure is the **unconditioned**, untilted coordinate-H common Wilson law
of ETD11 R1, on its admitted rectangular dyadic/even site-reflection geometry.
`H` is a coordinate twist subgroup and contains all labels being averaged.
After exact block integrations, its retained marginal is precisely

\[
dQ(R)=\mathcal Z^{-1} A(R)
       \prod_B\bigl(Z_{B,0}(R)+Z_{B,1}(R)\bigr)\,dR.   \tag{PB1.3}
\]

Both the outer factor and the true, unnormalized block masses stay here.
There is no assertion for arbitrary fixed exterior/endpoints, a fixed nonzero
static twist, or an arbitrary source-tilted law.

## 2. Energy–stiffness tradeoff is pointwise

By `|Re q|<=|q|`, the exact identity (PB1.1) implies

\[
\boxed{\quad |H_z|\ge w-E_z-d_z.\quad}                \tag{PB1.4}
\]

This statement holds for every full configuration, for either center mark,
and for any allowed exterior-dependent choice of gauge frames. It does not
assert a typical value of a gauge-dependent tensor.

If `E_z<=w/4` for every bond of a block of length n and `C_B<=c` with
`beta w>=4c`, then `d_z<=c/beta<=w/4`; hence

\[
|H_z|\ge w/2,\qquad S_B\le\frac{3n}{\beta w+3}.       \tag{PB1.5}
\]

Consequently, for any fixed target `s>0`, once `3n/(beta w+3)<s`,

\[
\{S_B\ge s,\ C_B\le c\}
\subseteq\bigcup_{z\in B}\{E_z>w/4\}.                \tag{PB1.6}
\]

This upgrades the earlier coherent frozen-background example: a small-price,
large-inverse-stiffness block would require a macroscopically rough layer of
the **original corrected plaquettes**.

## 3. Actual-law probability, using the reviewed ETD11 input

The input is, for every specified face set F and `beta>=1`,

\[
\mu\{1-W_p\ge\delta\text{ for every }p\in F\}
 \le p_\beta(\delta)^{|F|},\qquad
p_\beta(\delta)=\min\{1,e^{-\beta\delta/4+C_\beta}\},
\]
\[
C_\beta=48+4\log(6\pi)+6\log\beta+\log64.             \tag{PB1.7}
\]

This is the coordinate-H averaged corrected-field chessboard bound, not
independence. Its RP/gluing hypotheses are inherited, not extended here.
The primary chessboard proof re-read for this cycle is Biskup, Theorem 5.8
and its proof, printed pp. 44–46 of the Prague notes:
<https://www.math.ucla.edu/~biskup/PDFs/papers/Biskup-Prague-notes.pdf>.

If exactly m among a layer's w faces have deficit at least `1/8`, then

\[
E_z\le\frac{w}{8}+\frac{15m}{8}.
\]

Thus `E_z>w/4` requires `m>w/15`, which in particular requires
`m>=ceil(w/16)`. Choose a witnessing subset of that many faces and use
(PB1.7), with at most `2^w` subsets. Therefore

\[
\boxed{\quad
\mu\{\exists z\in B:E_z>w/4\}\le
\delta_B:=\min\{1,n\,2^w p_\beta(1/8)^{\lceil w/16\rceil}\}.
\quad}                                               \tag{PB1.8}
\]

Events on different blocks need not be independent. For disjoint collections
of their longitudinal faces one may also select all witnesses simultaneously
in (PB1.7); the corresponding product bounds follow directly. Only the
one-block bound and a union bound are needed below.

### Why the actual block sum keeps this law

Expanding the product in (PB1.3) introduces one center-allocation bit per
block. A layerwise center change of the original slab spins moves those
marks to a fixed representative of their total parity, with exactly
`2^(K-1)` allocations per parity. It preserves Haar and the original
**corrected** plaquette values at the same positions. The norms in S and C
are unchanged: a relocated longitudinal sign multiplies H and all D by
the same sign; the relative shapes and transverse terms are unchanged.
Summing the original coordinate-H static-label weights then gives the
ETD11 joint law, not a fixed-label law. Equivalently, one can apply the
pointwise inclusion (PB1.6) before the allocation sum and transport each
corrected-energy witness to the canonical representative. No factor
`2^K` and no replacement of `Q` by Haar appears.

This argument is for a full periodic common law whose block expansion has
that parity contract. For a fixed A,B slab law alone the theorem stops at
(PB1.6); applying (PB1.8) there would require an additional conditional
joint-tail theorem, which is not provided.

## 4. The entire absolute reference bound becomes trivial

Assume

\[
\frac{3n}{\beta w+3}\le\log2.                         \tag{PB1.9}
\]

On the event `E_z<=w/4` at every layer:

* If `C_B<=beta w/4`, then (PB1.5), with this value of c, gives
  `S_B<=log2`. Since `U(log2)=11`, the certificate sets `rho_B=1`.
* If `C_B>beta w/4`, either `rho_B=1` already, or
  `rho_B>=tanh C_B>=1-2 exp(-beta w/2)`.

Thus, without knowing how C is distributed,

\[
1-\rho_B\le
\mathbf1_{\{\exists z:E_z>w/4\}}+2e^{-\beta w/2},
\]
and therefore under the actual retained law,

\[
\boxed{\quad
\mathbb E_Q(1-\rho_B)\le\delta_B+2e^{-\beta w/2}.
\quad}                                               \tag{PB1.10}
\]

For any collection of K blocks, use
`1-prod rho_B<=sum(1-rho_B)` to obtain

\[
\boxed{\quad
\mathbb E_Q\prod_B\rho_B\ge
1-\sum_B\bigl(\delta_B+2e^{-\beta w_B/2}\bigr).
\quad}                                               \tag{PB1.11}
\]

At fixed physical transverse area and longitudinal thickness,
`w~a^-2`, `n~a^-1`, and along `beta(a)~b log(1/a)`, `b>0`,

\[
\log\delta_B\le\log n+w\log2-\frac{\beta w}{512}
                  +O(w\log\beta)\longrightarrow-\infty.
\]

The conclusion survives any polynomial number of blocks. In this scope,
the **displayed R9 absolute-envelope upper bound tends to 1**. This does
not say that the actual bias tends to 1. It says this specific sufficient
certificate cannot furnish a positive physical contraction reserve through
fine-lattice smoothness plus a small absolute residual.

## 5. Source price and useful finite certificate

For an admissible nonnegative retained source W with `0<E_Q W<infty`,
`p>1`, define `Lambda_p=||W||_p/E_Q W`. Hölder gives

\[
\mathbb E_{Q_W}(1-\rho_B)
\le\Lambda_p\,\delta_B^{1-1/p}+2e^{-\beta w/2}.        \tag{PB1.12}
\]

This is a paid source transfer, not source-uniform typicality. A private
source that changes the rotor action must first be handled in the exact
decomposition. Source moments exploding faster than the tail are not covered.

The included Fraction replay certifies a deliberately conservative finite
example at `beta=4096,n=16,w=256`, using only `pi<22/7` and `e>8/3`:

\[
p_\beta(1/8)\le (3/8)^{80}(132/7)^4\,4096^6\,64,
\]

and inserts this rational upper bound in (PB1.8). Its huge beta is explicitly
not a practical simulation window or an estimate of a physical transition.

## 6. Disposition / next obstacle

**New obstruction proved in the inherited actual law:** the full-width
inverse-stiffness-plus-absolute-price route degenerates, even if frames are
chosen adaptively. The repair must retain high stiffness as part of the
reference and compare actual class responses, or integrate transverse shape
and interpatch interactions jointly. PB2 tests the tempting alternative of
splitting the width and perturbatively deleting the newly created interfaces.

