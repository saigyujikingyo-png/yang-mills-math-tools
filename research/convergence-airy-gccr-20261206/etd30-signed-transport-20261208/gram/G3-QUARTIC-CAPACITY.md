# G3 — nonperturbative quartic bridge comparison without a volume price

Status: PROVED-DRAFT for the stated continuous constrained integral. No substitution into the Wilson law is made.

## 1. Obstacle and conditional covariance input

A quartic residual has unbounded Hessian, so G2.4's uniform `eta_e` is infinite. Truncating every cell would reintroduce a volume-sized bad-set or normalization error. Instead apply the Brascamp--Lieb inequality on the exact affine bridge space to control the Hessian in expectation. The source is [Carlen--Cordero-Erausquin--Lieb, arXiv:1106.0709, Eq.(1.3) and Section 5](https://arxiv.org/pdf/1106.0709). Orthogonal coordinates identify the affine space with Euclidean space; the needed strong convexity holds intrinsically on that space.

Fix `w>=2`, `d>=1`, `kappa>0`, `epsilon>=0`, and `D in R^d`. Let

\[
 Z_\epsilon(D)=
 \int_{\sum_{j=1}^wY_j=D}
 \exp\!\left[-\frac\kappa2\sum_j|Y_j|^2
             -\epsilon\sum_j|Y_j|^4\right]d\sigma_D(Y),
\]

where `d sigma_D` is induced Euclidean measure, transported identically between the parallel affine hyperplanes. Define

\[
 \ell(D)=-\log Z_\epsilon(D)+\log Z_0(D).
\]

The quadratic boundary energy cancels from this expression after `Y_j=Z_j+D/w`, `sum Z_j=0`.

## 2. The theorem

For every value of `epsilon>=0`, not merely its perturbative regime,

\[
\boxed{
 0\le\ell(D)-\ell(0)
 \le
 \frac{6\epsilon d(1-1/w)}{\kappa w}|D|^2
 +\frac{\epsilon}{w^3}|D|^4 .}
 \tag{G3.1}
\]

Equivalently, the relative log correction to the complete positive band integral lies between the negative of the right side and zero. The leading large-width term decreases as `w^-1` although the absolute logarithmic normalization is extensive in `w`.

## 3. Proof

Work in the zero-sum subspace `H={sum Z_j=0}`. The quadratic form is `kappa I_H`; the quartic residual is convex jointly in `(Z,D)`. G2's Schur-complement argument gives `nabla^2 ell(D)>=0` and

\[
 \nabla^2\ell(D)
 \preceq\mathbb E\left[\frac1{w^2}
 \sum_j\nabla^2(\epsilon|Y_j|^4)\right]
 =\frac1w\mathbb E\nabla^2(\epsilon|Y_1|^4).
 \tag{G3.2}
\]

Permutation symmetry and the exact constraint give `E Y_1=D/w`. Strong convexity on `H`, followed by the variance inequality for a linear coordinate, yields

\[
 \operatorname{Cov}(Y_1)\preceq
 \frac{1-1/w}{\kappa}I_d,
 \qquad
 \mathbb E|Y_1|^2\le\frac{|D|^2}{w^2}
                   +\frac{d(1-1/w)}\kappa.
 \tag{G3.3}
\]

The factor `1-1/w` is the diagonal of the orthogonal projection onto the zero-sum subspace. There is no independence of the increments; the constraint makes them correlated.

Since `nabla^2 |y|^4=4|y|^2 I+8yy^T<=12|y|^2 I`, equations G3.2--G3.3 imply

\[
 0\preceq\nabla^2\ell(D)
 \preceq12\epsilon\left[
 \frac{d(1-1/w)}{\kappa w}+\frac{|D|^2}{w^3}
 \right]I_d.
 \tag{G3.4}
\]

The integral is invariant under `D -> -D`, so its gradient vanishes at zero. Apply G3.4 along the line `tD`, multiply by `|D|^2`, and integrate with weight `1-t`. The two elementary integrals are `1/2` and `1/12`, giving G3.1 exactly.

## 4. First-order cancellation and its limitation

At `epsilon=0`, each increment has mean `D/w` and covariance `sigma^2 I_d`, where `sigma^2=(1-1/w)/kappa`. Wick's Gaussian moment identity gives

\[
 \left.\partial_\epsilon[-\log Z_\epsilon(D)]\right|_0
 =w d(d+2)\sigma^4
  +\frac{2(d+2)\sigma^2}{w}|D|^2
  +\frac{|D|^4}{w^3}.
 \tag{G3.5}
\]

The first, extensive term cancels from the boundary-relative difference. Subtracting the local Wick counterterm

\[
 |Y|^4-2(d+2)\sigma^2|Y|^2+d(d+2)\sigma^4
\]

also cancels the quadratic term **at this first derivative**, leaving `|D|^4/w^3`. This is only a diagnostic for a possible renormalized reference. The counterterm has negative quadratic curvature, so G3.1 does not automatically persist after this modification.

G3.1 is a rigorous positive-integral example showing that absolute-volume summation is avoidable. To transfer it to Wilson one would need a valid joint chart, the true Haar/Jacobian and residual geometry, and actual-law control of nonconvex or collective modes. None is supplied by identifying a formal quartic Taylor term alone.
