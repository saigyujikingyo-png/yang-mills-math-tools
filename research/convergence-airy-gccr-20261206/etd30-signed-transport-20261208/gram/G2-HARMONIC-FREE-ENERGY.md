# G2 — a full-integral relative cost controlled by harmonic capacity

Status: PROVED-DRAFT under explicit Euclidean convexity hypotheses. This theorem is not asserted for the Wilson Gram remainder.

## 1. Why change the attack

G1 localizes a remainder only if a useful boundary influence coefficient is available. The bare strong-coupling slice coefficient is nearly one. A different possibility is to move the entire field by the harmonic extension of its boundary displacement. Bulk fluctuations are then integrated under one common law, and the perturbation is charged to the boundary displacement's Dirichlet energy.

Take a finite weighted graph with fixed Dirichlet boundary and a positive quadratic action `Q`. For boundary displacement `t b`, let `h` be its quadratic harmonic extension. Write the field as `x=z+t h`, where `z` vanishes at the boundary. Then

\[
 Q(z+t h)=\tfrac12 z^TAz+\tfrac12 t^2\operatorname{Cap}(h),
 \qquad A>0.
\]

The cross term vanishes by the harmonic equations. Suppose an additional residual `E(z,t)` is `C^2`, jointly convex in `(z,t)`, and even under `(z,t)->(-z,-t)`. Assume integrable domination of the displayed derivatives. Set

\[
 \ell(t)=-\log\int_{\mathbb R^N}
 e^{-z^TAz/2-E(z,t)}dz.
\]

The Gaussian boundary energy and Lebesgue Jacobian are identical in the perturbed/reference integrals, so

\[
 \log\frac{K_E(t)}{K_0(t)}-
 \log\frac{K_E(0)}{K_0(0)}=-\ell(t)+\ell(0).
 \tag{G2.1}
\]

This is a ratio of complete positive integrals, not a pointwise estimate on their actions.

## 2. Finite theorem and proof

Let `mu_t` be the actual normalized density inside the displayed integral. Exact differentiation yields

\[
 \ell''(t)=\mathbb E_{\mu_t}E_{tt}
            -\operatorname{Var}_{\mu_t}(E_t).
 \tag{G2.2}
\]

The Brascamp--Lieb variance inequality gives

\[
 \operatorname{Var}_{\mu_t}(E_t)
 \le\mathbb E_{\mu_t}
 E_{tz}(A+E_{zz})^{-1}E_{zt}.
\]

The primary statement used is Carlen--Cordero-Erausquin--Lieb, [arXiv:1106.0709, Eq.(1.3)](https://arxiv.org/pdf/1106.0709); its Section 5 explicitly treats differentiation of conditional expectations. It requires a strictly convex potential on the integration space. Here `A>0` and convexity of `E` supply precisely that condition.

The block matrix with entries `(A+E_zz,E_zt;E_tz,E_tt)` is positive semidefinite. Its Schur complement is therefore nonnegative. Combining this observation with G2.2 proves

\[
\boxed{0\le\ell''(t)\le\mathbb E_{\mu_t}E_{tt}.}
\tag{G2.3}
\]

Evenness gives `ell'(0)=0`. Suppose in addition

\[
 E(z,t)=\sum_e r_e((Dz)_e+t(Dh)_e),
 \qquad 0\preceq\nabla^2r_e\preceq\eta_e I.
\]

Then `E_tt<=sum_e eta_e |(Dh)_e|^2`, pointwise. Integrating G2.3 twice on `[0,1]` gives

\[
\boxed{
 0\le\ell(1)-\ell(0)
 \le\frac12\sum_e\eta_e|(Dh)_e|^2.}
 \tag{G2.4}
\]

For a homogeneous chain of `w` edges with endpoints `0,D`, `h_j=jD/w`, hence the cost is at most `eta |D|^2/(2w)`. On a graph it is a weighted capacity of the prescribed boundary change. The number of integrated vertices is absent from the bound.

The same proof applies to a vector boundary parameter using directional second derivatives. It also permits nonuniform edge residuals and any common additional potential satisfying the stated convexity/evenness contract. An arbitrary source need not satisfy this contract.

## 3. Relation to the actual Gram problem

This theorem pays a full-band relative remainder through a concrete sufficient hypothesis; it is stronger than assuming the answer `sup|log K/G-(log K/G) o T|` is small. It demonstrates exact cancellation of an extensive bulk normalization. However, `psi-Q` is not known to be a globally convex Euclidean perturbation, Haar coordinates contribute a Jacobian, and opposite-center boundary data need not admit a single nondegenerate chart. These facts are not altered by the local `O((Q+Q^2)/beta)` action estimate.

The next return removes the bounded-Hessian condition for a genuine unbounded quartic integral. G4 subsequently tests the single-chart assumption in an actual SU(2) band and finds a precise obstruction.
