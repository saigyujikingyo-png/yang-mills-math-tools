# EX3 — Conditional bridge variance and the source variation lost by an amplitude bound

2026-12-09. **PROVED-DRAFT**. The conditional matrix algebra is abstract;
EX1 and EX4 supply actual physical Wilson instances with their original
Perron law. No quantitative Wilson lower bound on the new variance is
claimed. PM1's powered posterior and PM5's one-step CP map are inherited
with **zero** new count. The return here is their exact positive defect
under bridge coarsening, together with an exact source-variance completion
and a gapped control showing where the missing contraction resides.

## Obstacle and primary return

In EX2 the actual replica posterior can become almost deterministic in a
model with a fixed full gap. PM5's CP propagation also squares each
already averaged edge before it integrates a complete longer bridge.
That destroys interference between intermediate transport histories.
Hansen–Pedersen, *Jensen's Operator Inequality*, arXiv:math/0204049v1,
Theorem 2.1 and its full dilation/pinching proof in §4, supplies the positive
conditional-variance mechanism. We prove the required kernel identities
directly; no quantum or Wilson mixing theorem is imported.

## 1. True bridge law and a completely positive ordering

Let `π` be the actual stationary probability, `D` a reversible Markov
kernel, and `B(y,z)=D(y,z)R(y,z)` a selfadjoint kernel on a fixed finite
source fiber, with

\[
\|R(y,z)\|\leq1,\qquad R(z,y)=R(y,z)^*.
\]

The kernel notation means densities relative to `π`. All matrix products
and powers use that same measure. Positivity `B≥0` is needed only when an
eventual estimate is converted to a positive physical spectral root.
Set, on positive matrix fields,

\[
R_m(y,z)=\frac{B^m(y,z)}{D^m(y,z)},\qquad
\mathcal C_m(X)(y)=\int D^m(y,z)R_m(y,z)X(z)R_m(y,z)^*\,\pi(dz).
\tag{1}
\]

On a zero denominator put `R_m=0`. Iterating the true conditional path law
shows `||R_m||≤1`, so this changes no mass. Every `C_m` is completely
positive, subunital, and selfadjoint for the integrated Hilbert–Schmidt
pairing. The last assertion follows by interchanging `y,z` and using the
adjoint reversal of `R_m`.

For `m,n≥1`, condition on the endpoints of a `D` bridge of total length
`m+n`. Its intermediate point has probability density

\[
\omega_{m,n}(u\mid y,z)=
\frac{D^m(y,u)D^n(u,z)}{D^{m+n}(y,z)}.
\]

Write `W=R_m(y,u)R_n(u,z)` and `W̄=E_ω W`. Kernel composition gives the
**exact** equality `W̄=R_(m+n)(y,z)`. Consequently,

\[
\begin{split}
&(\mathcal C_m\mathcal C_n-\mathcal C_{m+n})(X)(y)\\
&=\int D^{m+n}(y,z)
\mathbb E_{\omega_{m,n}}
[(W-\bar W)X(z)(W-\bar W)^*]\,\pi(dz).
\end{split}
\tag{2}
\]

To verify (2), expand its right side; the two mixed terms both equal
`W̄XW̄*` and cancel one copy of the last term. The remaining terms are
the composed Kraus integral and the single blocked Kraus integral. This
also proves complete positivity of their difference, since the same
argument applies to matrix amplifications of the field `X`. Thus

\[
\mathcal C_{m+n}\preceq_{\rm CP}\mathcal C_m\mathcal C_n,
\qquad
\mathcal C_M\preceq_{\rm CP}
\mathcal C_{m_1}\cdots\mathcal C_{m_l}
\preceq_{\rm CP}\mathcal C_1^M,\quad \sum m_i=M.
\tag{3}
\]

The second comparison follows by repeatedly splitting blocks; composition
with CP maps preserves CP order. Singular matrices cause no difficulty.
Unlike a minimum singular value product, (2) retains phase and direction.
It is strict precisely in directions in which the transported path matrix
has conditional variance (with the tested positive field as weight).

## 2. Complete source variance, not only row loss

For any square-integrable fiber-valued physical source `f`, conditional
variance in a single complete blocked row gives

\[
\begin{split}
\mathcal E_m(f)=\frac12\int &\pi(dy)D^m(y,z)D^m(y,w)\,
\|R_m(y,z)f(z)-R_m(y,w)f(w)\|^2\,
\pi(dz)\pi(dw)\geq0.
\end{split}
\tag{4}
\]

Its first diagonal term, integrated in `y`, is
`∫f* C_m(I)f dπ` by reversibility; its cross term is `||B^m f||²`.
Therefore the exact decomposition is

\[
\boxed{\quad
\|f\|^2-\|B^m f\|^2
=\int f^*[I-\mathcal C_m(I)]f\,d\pi+\mathcal E_m(f).
\quad}
\tag{5}
\]

Both terms are nonnegative. Dropping the second term gives PM5's type of
amplitude majorant, sharpened by (3). Keeping it permits contraction even
when amplitude loss vanishes on the source. No artificial independent
endpoint or class prior occurs in (4): `z,w` are conditionally independent
only **given the same original row y** with its actual `D^m` kernel.

For a finite family `f_a`, polarize (4) to a positive semidefinite matrix
`E_ab`. With `G_ab=∫f_a*f_b dπ` and

\[
L_{ab}=\int f_a^*[I-\mathcal C_m(I)]f_b\,d\pi,
\]

the complete propagated source Gram is exactly

\[
\langle B^m f_a,B^m f_b\rangle=G_{ab}-L_{ab}-E_{ab}.
\tag{6}
\]

Thus a generalized matrix lower bound on `L+E`, together with a paid
complete-source remainder, is an admissible route. Equation (6) alone
does not prove such a lower bound. For scalar kernels, `C_m(I)` is the
row second moment `J_m`, whereas PM1's separate Cauchy–Schwarz assignment
gives the transported row `D^m J_m`. They are different valid majorants;
there is no asserted pointwise ordering between them.

## 3. The missing loss in the gapped Gaussian control

Use EX1's two-replica physical transfer for EX2's `d`-dimensional Gaussian
model, with `B=T_ρ`, `D=Q_ρ`, and `m=1` in (5). This is allowed because
`T_ρ` itself is selfadjoint PSD. The normalized physical source

\[
f(x_1,x_2)=\frac{x_{1,1}-x_{2,1}}{\sqrt2}
\]

has `||f||²=1`, `∫|f|⁴dπ₂=3`, and `T_ρf=ρf`. Set
`ℓ_d=∫(1−J_ρ)|f|²dπ₂`. Since `0≤1−J_ρ≤1`, Cauchy–Schwarz and
EX2's exact association affinity give

\[
0\leq\ell_d\leq
\sqrt{3}\,(1-\rho^2)^{d/4}\longrightarrow0.
\tag{7}
\]

But (5) gives

\[
\boxed{\quad
\mathcal E_1(f)=1-\rho^2-\ell_d\longrightarrow1-\rho^2>0.
\quad}
\tag{8}
\]

The physical loss therefore persists entirely in conditional **source
variation**, while the actual posterior amplitude certificate tends to
zero loss. This is not a rare-state artifact and it does not require an
unmatched auxiliary transfer. The Hermite source is an exact full physical
eigenmode of this control. It identifies which positive term must survive
a Wilson source estimate; it does not supply the Wilson estimate itself.

## 4. A blocked phase control and scope

A finite control in the executable file uses a reversible two-state row
kernel with unequal positive masses and an actual three-replica standard
message from EX4. It checks (2), (5), and the admitted source identities
without a guessed fiber. A separate phase control with unitary edge
matrices checks that `C_1(I)=I` can coexist with strict
`C_2(I)<C_1²(I)` because the bridge matrices have different signs or
directions. This latter control is abstract, not a Wilson realization.

In actual Wilson theory EX1/EX4 make (4) a well-defined full continuous
integral at physical time. They remove a representation-admission debt.
Proving a uniform lower bound for its complete admitted source matrix,
or for a suitable block-variance contribution (2), remains the stated
nonperturbative task. No source concentration or interface comparison
from another stream is silently assumed here.
