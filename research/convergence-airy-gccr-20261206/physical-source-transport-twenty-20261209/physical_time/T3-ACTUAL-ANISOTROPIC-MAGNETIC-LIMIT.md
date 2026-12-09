# T3 — actual anisotropic magnetic propagation and Perron normalization

**PROVED-DRAFT.** Quantitative norm convergence on each fixed finite
original spatial lattice. This is not a uniform spatial-refinement
theorem and does not replace the isotropic Wilson model by a Hamiltonian
without a comparison.

## Original-action contract

Let `X=SU(2)^E` for a finite three-dimensional spatial torus with periods
at least four. Work on its full Gauss-invariant Hilbert space. Set

\[
 D=\sum_e(-\Delta_e),\quad
 V(U)=v\sum_{p\in P}\bigl(1-\eta_p\operatorname{Re}U_p\bigr),\quad
 H=\kappa D+V,\qquad \kappa,v>0.
\]

The signs eta form the fixed static magnetic background. No spatial
plaquette is omitted. For h>0, choose actual anisotropic Wilson couplings

\[
 \beta_t=(2\kappa h)^{-1},\qquad\beta_s=hv,
 \quad M_h=e^{-hV/2},\quad A_h=M_hK_{\beta_t}M_h. \tag{T3.1}
\]

`K_beta` means the exact Gauss-restricted electric product. The kinetic
normalization and the displayed magnetic deficit shift are common
scalars; they do not change normalized spectra. Every center sector is
retained. The time is `t=Nh`; it is stipulated by (T3.1), not inferred
from a local conditional variance.

Write

\[
 B=\|V\|_\infty,\quad L=\|\,|\nabla V|\,\|_\infty,\quad
 M=\|DV\|_\infty.
\]

For the displayed original plaquettes one may use

\[
 B\le2v|P|,\qquad L\le4v\sqrt{|E|},\qquad M\le12v|P|. \tag{T3.2}
\]

Each spatial link lies in four plaquettes; each corrected face has
gradient norm at most one in each of its four links and Laplacian
eigenvalue 3 in each link. These bounds count the original interactions.

## Theorem T3.1 — complete propagator norm

For beta_t>=1 and integer N>=1, put delta from T2.3 and

\[
 \epsilon_h(t)=\delta_{\beta_t}(1+tB)e^{tB}
     +t\left[\kappa Mh+
                 \frac73\sqrt{\frac{2\kappa}{e}}L\sqrt h\right].
\]

Then

\[
 \boxed{\|A_h^N-e^{-tH}\|\le\epsilon_h(t).} \tag{T3.3}
\]

For fixed lattice, kappa,v,t this tends to zero. The displayed constants
are deliberately explicit and can grow badly with spatial volume. In
particular the exponential magnetic insertion price is not declared paid
uniformly along the four-dimensional continuum limit.

### Proof A: replace complete kinetic runs

Let `J_h=e^{-kappa hD}` and `S_h=M_hJ_hM_h`. Expand the N-1 internal
slots of

\[
 A_h^N=M_h K_{\beta_t}(I+W_h)K_{\beta_t}\cdots
                  (I+W_h)K_{\beta_t}M_h,\qquad
 W_h=e^{-hV}-I.
\]

For a chosen set of k occupied slots, the term has k+1 uninterrupted
kinetic runs, each of positive integer length. Replacing every run by
the corresponding power of J costs at most
`(k+1) delta_(beta_t) ||W_h||^k` by telescoping *within that term*.
This uses T2.3, not N times the one-step error. Since V>=0,
`||M_h||<=1` and `||W_h||<=hB`. Summing all insertion sets yields

\[
 \|A_h^N-S_h^N\|
 \le\delta_{\beta_t}\sum_{k=0}^{N-1}
        {N-1\choose k}(k+1)(hB)^k
 \le\delta_{\beta_t}(1+tB)e^{tB}. \tag{T3.4}
\]

This is an exact expansion of the full magnetic multiplier. No product
reference law, conditional independence of faces, or coupling deletion
has entered.

### Proof B: the explicit magnetic commutator price

For `J_s=e^{-kappa sD}`, integration of the heat commutator on smooth
functions, followed by bounded extension, gives

\[
 \|[J_s,V]\|\le\kappa sM+2L\sqrt{2\kappa s/e}. \tag{T3.5}
\]

Indeed `[D,V]f=(DV)f-2 grad(V).grad(f)` and
`||grad(e^{-kappa uD})|| <= (2e kappa u)^(-1/2)` by spectral calculus.
The singularity is integrable at zero. Duhamel's identity therefore gives

\[
 \|J_he^{-hV}-e^{-hH}\|
 \le\int_0^h\|[J_s,V]\|ds
 \le\frac12\kappa Mh^2+rac43\sqrt{2\kappa/e}Lh^{3/2}.
\]

All semigroups surrounding the commutator are contractions because
D,V,H are nonnegative. Replacing the Lie split by the symmetric split
costs at most `(h/2)||[J_h,V]||`, using the exponential commutator
integral and the contractivity of `exp(-sV)`. Hence

\[
 \|S_h-e^{-hH}\|
 \le\kappa Mh^2+rac73\sqrt{2\kappa/e}Lh^{3/2}.
\]

Now ordinary N-step telescoping is legitimate: this local error is
o(h). Combine the result with T3.4. Smooth functions form a core for
D on the compact product group, and V is smooth and bounded, so all
displayed Duhamel identities extend to the stated operators. QED.

## Theorem T3.2 — pay the true Perron scalar

Let `lambda_0(h)` be the actual Perron root of A_h and E0 the lowest
eigenvalue of H. Their positive kernels make the ground states simple
and center neutral. Put `Vbar=int V dHaar=v|P|`; the constant trial
function gives `E0<=Vbar`. Then

\[
 \boxed{\left\|\frac{A_h^N}{\lambda_0(h)^N}
             -e^{-t(H-E_0)}\right\|
   \le 2e^{t\bar V}\epsilon_h(t).} \tag{T3.6}
\]

The right side can be clipped at one for positive contractions.
For positive compact operators X,Y, `p=||X||,q=||Y||>0`,

\[
 \|X/p-Y/q\|
 \le\|(X-Y)/q\|+\|X(1/p-1/q)\|
 \le2\|X-Y\|/q.
\]

Apply this with `q=e^{-tE0}`. This proves the operator statement without
assuming identical vacuum vectors or dividing by a separately chosen
background partition function. Min--max gives the same error for every
ordered normalized eigenvalue in every center sector. In particular if
Delta_H is the complete fixed-graph Hamiltonian gap,

\[
 \left|q_h(N)-e^{-t\Delta_H}\right|
 \le2e^{t\bar V}\epsilon_h(t),\qquad
 q_h(N)=\max_{j\ge1}[\lambda_j(h)/\lambda_0(h)]^N. \tag{T3.7}
\]

The finite-graph elliptic operator has compact resolvent and a unique
positive ground state, hence Delta_H>0. This does not provide a uniform
lower bound for Delta_H as the spatial graph grows or its couplings change.

## What the attempted isotropic substitution still costs

Equation T3.1 has beta_t tending to infinity and beta_s tending to zero,
with beta_t beta_s=v/(2kappa). The isotropic target instead has
beta_t=beta_s=beta(a). Applying T3 at each a by choosing h=a would force
`kappa(a)=1/(2a beta(a))` and `v(a)=beta(a)/a`; the constants in T3.2--6
then diverge and the proved error need not vanish. Thus this theorem
cannot identify the isotropic physical clock by relabeling parameters.
The remaining task is an actual uniform anisotropy comparison or a direct
isotropic physical transfer estimate. T4 and T5 give exact interacting
finite-graph calibrations of this distinction.

Primary inspiration: Ichinose--Tamura's arXiv:0905.3458v1, section4,
and their 2001 author note, section2, explicitly distinguish norm
convergence from strong convergence and estimate the complete product
using spectral decay or telescoping. The earlier
Doumeki--Ichinose--Tamura (1998) source was only partly accessible and is
discovery context. No Euclidean product theorem is imported on the gauge
quotient; the needed compact-group argument and constants are proved above.
