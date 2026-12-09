# IC5 — fusion-charge interface compression in the original Wilson norm

Status: **PROVED-DRAFT**. Gate: `P1-ACTUAL-SPATIAL-CUT-RELATIVE-NORM` remains **OPEN**.

**Late de-duplication: zero counted events.** The complete incoming ETD37 report at `20f6f7c90592b235c4f5a2546bb31408b2fe8d1e`, received through `1bdbe96df246fdcef722991d5b8fe195329328b1`, already proves the central actual fused-charge truncation and singlet/multiplicity decomposition in R1–R2. This independently derived file is retained as a compatible refinement and dependency, with a one-side convex cost and weighted operator-Schmidt count. Those refinements are not used to claim another ETD cycle. IC6 addresses the newly exposed simultaneous-cut support/rank obstacle instead.

## Trigger, novelty, and primary input

IC4 shows that local block dynamics cannot be bounded uniformly over arbitrarily large exterior charges using the neutral block spectrum. ETD36 can suppress large individual link representations at a Perron-relative cost, but its spatial rank counts every retained boundary-link state. The gauge coupling across a cut depends on **fused endpoint charges**, with arbitrary multiplicity and interior states left over. Can these charges be cut directly while retaining the original magnetic bulk?

The primary mechanism is the representation/multiplicity decomposition and boundary singlet in Donnelly, [1109.0036v2](https://arxiv.org/pdf/1109.0036), section II, equations (4)–(14), together with the explicit SU(2) iterated fusion ranges in Jarvis–Rudolph, [2407.01066v1](https://arxiv.org/html/2407.01066v1), section 2. We adapt that decomposition to a raw **link partition**, grouping all incident links on each side of a mixed vertex. No new split links or surrogate action are introduced.

The ETD36 Bessel tilt and positive magnetic polynomial are inherited and counted zero. The independently derived results below are a fusion-cost relative truncation, its finite operator Schmidt expansion with unlimited bulk multiplicities, and an explicit planar interface rank estimate. Their core overlaps ETD37 as stated above; this file's event count is zero.

## 1. Original action and boundary charges

On a finite spatial cubic graph use

\[
A=M P_G K_\beta M,\qquad \lambda_0=\|A\|>0,
\]

with every original spatial magnetic plaquette, all original kinetic links, fixed static central magnetic twist, and all electric sectors. A common scalar shift is allowed. Let the original links be partitioned into `L` and `R`. Let `W` be the set of mixed vertices, incident to both sides. For `v in W` set

\[
d_v=|\{e\in L:e\text{ incident to }v\}|,\quad
S=\bigcup_{v\in W}\{e\in L:e\text{ incident to }v\},\quad s=|S|.
\]

At each mixed vertex the partial gauge transformation acts on only its incident `L` links. Let `q_v` be the highest weight of its total SU(2) representation. At distinct vertices these endpoint actions commute: on a link they are respectively left and right group multiplication. Consequently their Casimir spectral projections commute. They also commute with `K_beta`, all full gauge transformations and electric center transformations. They generally do **not** commute with the magnetic multiplier `M`; we keep them inside the actual feature sandwich.

For fixed original edge labels `n_e`, fusion gives

\[
q_v\le\sum_{e\in L(v)}n_e. \tag{1}
\]

No claim that these inequalities characterize every admissible joint fusion channel is needed.

## 2. The fusion cost and a relative error theorem

Define for real `x>=0`

\[
\Phi_\beta(x)=\frac{x(x+2)}{4\beta+x+2},
\]

and define the finite-dimensional convex cost

\[
\mathcal C_\beta(\mathbf q)=
\min\left\{\sum_{e\in S}\Phi_\beta(x_e):
x_e\ge0,\quad \sum_{e\in L(v)}x_e\ge q_v\quad(v\in W)\right\}. \tag{2}
\]

The minimum exists: the feasible set is closed and nonempty, and the objective tends to infinity with the norm of `x`. Put `Pi_u=1_{C_beta(q)<=u}`, a spectral projection of the commuting partial charges, and

\[
A_u=M P_G K_\beta\Pi_u M.
\]

### Theorem IC5.1 — full-action Perron-relative charge truncation

For `beta>0` and `u>=0`,

\[
\boxed{0\le A-A_u,\qquad
\frac{\|A-A_u\|}{\lambda_0}
\le2^{3s/2-u}.} \tag{3}
\]

This bounds the form on **every** physical source. It is neither an equilibrium charge probability estimate nor a comparison to a separate weak model.

**Proof.** On a simultaneous original-edge/partial-charge representation block, (1) makes `x_e=n_e` feasible in (2), so

\[
\sum_{e\in S}\Phi_\beta(n_e)\ge\mathcal C_\beta(\mathbf q).
\]

Thus the bad charge projector `I-Pi_u` is supported inside the original kinetic label event `sum_S Phi(n_e)>u`. It commutes with `K` and `P_G`. ETD36 proves the original-action tilt inequality

\[
0\le M P_GK_\beta 1_{\sum_S\Phi(n_e)>u}M,
\quad
\|M P_GK_\beta 1_{\sum_S\Phi(n_e)>u}M\|
\le2^{3s/2-u}\lambda_0.
\]

The charge form is dominated by this form. This proves (3). In particular no factor `||M||^2/lambda_0` and no full spatial volume cost have been inserted. All original magnetic plaquettes remain in both sandwiches. ∎

### Computable lower bounds for the convex cost

Put `b=4 beta`, `c=b+2`. Then

\[
\Phi_\beta(x)=x-b+\frac{bc}{x+c},\qquad
\Phi_\beta''(x)=\frac{2bc}{(x+c)^3}>0.
\]

Jensen at each vertex and the fact that an edge is incident to at most two mixed vertices give

\[
\boxed{\mathcal C_\beta(\mathbf q)
\ge\frac12\sum_{v\in W}d_v\Phi_\beta(q_v/d_v).} \tag{4}
\]

This is a rigorous inexpensive lower cost; it may be used in place of `C` to select a possibly larger kept set, with the same error implication. It prevents counting one kinetic edge budget as if it were independent at its two endpoints.

A stronger certified lower cost follows from any nonnegative vertex multipliers `alpha_v`:

\[
\mathcal C_\beta(\mathbf q)\ge
\sum_v\alpha_vq_v-
\sum_{e\in S}\Phi_\beta^*\left(\sum_{v\in\partial e\cap W}\alpha_v\right). \tag{5}
\]

Here direct one-variable optimization gives

\[
\Phi_\beta^*(y)=
\begin{cases}
0,&y\le2/c,\\
b+c(1-y)-2\sqrt{bc(1-y)},&2/c<y\le1,\\
+\infty,&y>1.
\end{cases} \tag{6}
\]

The formula at `y=1` is interpreted by its limit. Equation (5) follows directly by summing Fenchel's inequality and (1); no unproved optimization solver certificate or strong-duality assertion is used. A rational **lower** bound on the radical in (6) gives an **upper** bound on `Phi*`, hence a certified **lower** dual cost in (5). The opposite radical direction would not certify the cost. This direction was corrected during the same-team scoped review and has an exact regression check.

## 3. Finite boundary representation rank with infinite bulk retained

Let the boundary gauge group be `G_W=SU(2)^W`. Compact-group decomposition on either half gives

\[
\mathcal H_L=\bigoplus_{\mathbf q}
\left(\bigotimes_{v\in W}V_{q_v}\right)\otimes\mathcal M_{L,\mathbf q},
\]

and the corresponding decomposition on `R` with dual representations. The multiplicity spaces `M_L,q`, `M_R,q` may be infinite dimensional and are **not truncated**. Internal Gauss projections factor by side. The mixed-vertex gauge average pairs equal charges and on the representation factors is the product singlet projector

\[
P_{G,W}\big|_{\mathbf q}
=|\Omega_{\mathbf q}\rangle\langle\Omega_{\mathbf q}|\otimes I_{\mathcal M_L}\otimes I_{\mathcal M_R},
\quad
D(\mathbf q)=\prod_v(q_v+1).
\]

Different local orientation conventions only change the singlet by unitary maps on one side. Each projector has an expansion in exactly `D(q)^2` pairs of matrix units. `K_L` and `K_R` commute with the boundary group, so they act on the multiplicity spaces and can be absorbed into the side factors. Therefore

\[
\operatorname{OSR}(P_GK_\beta\Pi_u)
\le R_\partial(u),\qquad
R_\partial(u)=\sum_{\mathcal C_\beta(\mathbf q)\le u}\prod_v(q_v+1)^2. \tag{7}
\]

The sum is finite by (4). This is a bound on operator Schmidt rank, not on Hilbert-space rank or on the number of low-energy states. The half-space magnetic bulk can still carry infinite spectral complexity.

### Retaining every crossing magnetic face

Let `c_cross` be the number of original spatial plaquettes with links on both sides. Approximate only their magnetic half multipliers by the inherited positive Poisson polynomial of degree `D_pol`. Here `eta` denotes the **combined** pointwise relative error of their product, not a per-face error: if each factor has relative error at most `epsilon`, take `eta=1-(1-epsilon)^c_cross<=c_cross epsilon`. Keep all internal magnetic multipliers exactly. Write the resulting multiplier as `M'=D_M M`, where `0<=D_M<=I` and `||I-D_M||<=eta`. Let

\[
\widetilde A_u=M'P_GK_\beta\Pi_uM'.
\]

Then `tilde A_u>=0`, all gauge/electric symmetries are retained, and

\[
\boxed{\|A-\widetilde A_u\|/\lambda_0
\le2^{3s/2-u}+2\eta,} \tag{8}
\]

\[
\boxed{\operatorname{OSR}(\widetilde A_u)
\le R_\partial(u)\,d_{D_{\rm pol}}^{4c_{\rm cross}},
\quad d_D=\frac{(D+1)(D+2)(2D+3)}6.} \tag{9}
\]

To see (8), `A_u<=A` implies `||A_u||<=lambda_0`. Since `tilde A_u=D_M A_u D_M`, the two difference terms cost at most `2 eta lambda_0`. For (9), a plaquette polynomial has a representation expansion on its four original links; across a link cut its half-multiplier has operator Schmidt rank at most `d_D^2`. There are `c_cross` factors on each of the two sides of the transfer sandwich, giving `d_D^(4 c_cross)`. This is exactly the inherited ETD36 magnetic rank accounting.

We do not claim `tilde A_u<=A_u`: a multiplication sandwich need not have that order. Nor is the truncated kernel assumed pointwise positive. Its largest eigenvalue need not inherit the known neutral simplicity of the original Wilson Perron eigenvalue. Use (8) and complete-sector min–max, or a certified neutral Rayleigh lower bound, to normalize a computed approximation; IC2 states the corresponding two-sided cost.

## 4. Explicit boundary entropy estimate

For `beta>=1`, put `alpha=log(2)/14` and `r=2^(-1/14)`. Define the fixed explicit constant

\[
C_* =1+\frac{\sqrt\pi}{4\alpha^{3/2}}+\frac2\alpha
+\frac{2\sqrt\pi}{\sqrt\alpha}+\frac{1+r}{(1-r)^3}.
\]

### Theorem IC5.2 — charge rank bound

For `beta>=1`,

\[
\boxed{R_\partial(u)
\le2^u\, C_*^{|W|}\beta^{3|W|/2}\prod_{v\in W}d_v^{3/2}.} \tag{10}
\]

**Proof.** Equation (4) gives

\[
R_\partial(u)\le2^u\prod_v Z_{\beta,d_v},
\quad
Z_{\beta,d}=\sum_{q\ge0}(q+1)^2
2^{-(d/2)\Phi_\beta(q/d)}.
\]

For `0<=x<=beta`, `Phi(x)>=x^2/(7 beta)`; for `x>beta`, `Phi(x)>=x/7`. Hence

\[
Z_{\beta,d}\le
\sum_{q\ge0}(q+1)^2e^{-\alpha q^2/(d\beta)}
+\sum_{q\ge0}(q+1)^2r^q.
\]

For `t>0`, on `x in[q-1,q]`, `(x+2)^2e^(-t x^2)>=(q+1)^2e^(-t q^2)`. Thus the first sum is at most

\[
1+\int_0^\infty(x+2)^2e^{-t x^2}\,dx
=1+\frac{\sqrt\pi}{4t^{3/2}}+\frac2t+\frac{2\sqrt\pi}{\sqrt t}.
\]

The geometric sum is `(1+r)/(1-r)^3`. Set `t=alpha/(d beta)` and use `d beta>=1` to bound every power by `(d beta)^(3/2)`. This proves (10). ∎

This constant is deliberately loose. Improving it is not a new research return.

### Planar torus count

Take coordinates `x_0,x_1,x_2` on a spatial three-torus, with even `N_0>=4` and transverse periods at least four. Assign an oriented link to `L` when its base coordinate satisfies `x_0<N_0/2`. Put `A_cut=N_1 N_2`.

The mixed vertices form the two planes `x_0=0,N_0/2`. The first has `d_v=5`, the second `d_v=1`. Thus

\[
|W|=2A_{\rm cut},\quad s=4A_{\rm cut},\quad c_{\rm cross}=4A_{\rm cut}.
\]

These are counts of original links and plaquettes, checked directly in `checks.py`. Choose `u=3s/2+log_2(1/delta)`. Then

\[
\boxed{R_\partial(u)\le
\delta^{-1}\left(64\,C_*^2\,5^{3/2}\,\beta^3\right)^{A_{\rm cut}}.} \tag{11}
\]

The kinetic interface rank logarithm is bounded by `3 A_cut log beta+O(A_cut)+log(1/delta)`, before the crossing magnetic polynomial factor `d_D^(16 A_cut)` is paid. This counts fused vertex charges rather than every boundary-link representation and magnetic index. No interior link, internal magnetic plaquette or multiplicity space has been discarded.

## 5. Remaining mathematical obligation

Equations (3), (7), and (9) supply a specific actual-law finite interface with an all-source relative error. They do not prove that the retained half-block operator inequalities in IC2 have a contraction constant below one. Different spatial cuts may have noncommuting fusion projectors; IC3 gives one positive common approximation and its error, but does not guarantee all previous ranks survive. Physical time half-blocks remain exact and costly.

IC4 explains why the retained boundary-charge range must be included in any local dynamical estimate. The next positive result must certify the actual signed residual norm on those retained charges and bulk multiplicity spaces, with complete physical source coverage and the original Perron normalization. Neither (11) nor finite operator Schmidt rank alone implies a four-dimensional mass gap, a low-energy density bound, or an efficient contraction algorithm. Those gates remain **OPEN**.
