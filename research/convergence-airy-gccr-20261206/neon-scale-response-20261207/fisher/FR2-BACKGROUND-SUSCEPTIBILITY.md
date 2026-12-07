# FR2: conditional center mixing and the actual background response are separate bills

Date 2026-12-07. Baseline f9e888a. Finite-measure PROVED-DRAFT, with exact finite controls. Conditional physical application; no Hamiltonian or continuum gap is asserted.

## Trigger and primary-source return

FR1 reduced the proposed coarse Fisher threshold to an actual covariance budget. Merely absorbing an arbitrary center-even action into the background measure does not give that budget. The prewritten FR2 trigger asked whether conditional center uniqueness could do so. SciSpace discovery returned Gibbs concentration and Wu's Poincare theorem; the original paper was read at arXiv:math/0611635, Theorem 2.1 and section 2.3 (Proposition 2.5, its semigroup argument and the beginning of the commutator proof). Its finite-product theorem is

  (1-r_sp(C)) Var_mu(f) <= E_mu sum_i Var_mu_i(f),

where C is the Dobrushin matrix of actual single-site conditional laws, with the discrete metric for binary variables. This is a Gibbs sampler inequality, not the Wilson physical transfer gap. The following two-level adaptation is ours.

## FR2.1: a quantitative two-level sufficient certificate

Let p_t(dq,d sigma) be the ACTUAL positive joint coarse law, including the common source and all retained factors. Its background marginal is p_t^Q(dq); it includes the conditional center partition function, not only exp(-S_adj(q))dq. The center variables sigma form a finite product {+1,-1}^n. Let

  F(q,sigma) = sum_{r in S} c_r phi_r(q,sigma),
  p_t proportional to p_base exp[(1-2t) beta F],
  m_t(q)=E_t[F|q].

The original unnormalized score is -2 beta F. Suppose, for each t and almost every q, that the actual conditional-center Dobrushin matrix obeys r_sp(C_t(q))<=d_t(q)<1. If changing only sigma_i changes F by at most 2u_i(q), Wu's inequality and the elementary range-variance bound give

  Var_t(F|q) <= sum_i u_i(q)^2/(1-d_t(q)).

The exact total-variance decomposition therefore yields

  Var_t(F) <= V_c(t)+V_q(t),
  V_c(t)=E_{p_t^Q}[sum_i u_i(q)^2/(1-d_t(q))],
  V_q(t)=Var_{p_t^Q}(m_t(q)).                         (FR2.1)

For every fixed observation Y, including a fixed stochastic coarse map,

  L_Y <= beta integral_0^1 sqrt(V_c(t)+V_q(t)) dt.   (FR2.2)

Indeed conditional expectation contracts centered L2, so observed score variance is no greater than the full variance. If the integral on the right is K, beta K<pi/2 is sufficient for positive normalized endpoint overlap. The partition-function prior remains separately payable as in FR1.

The bound becomes computable from two explicit types of certificates: an actual conditional-center influence matrix, and a background response bound. For instance, if the ACTUAL marginal p_t^Q satisfies a Poincare inequality Var(g)<=C_Q(t) E Gamma_Q(g), then one can replace V_q by C_Q(t) E Gamma_Q(m_t). This is a CONDITIONAL insertion point, not a claim that an arbitrary adjoint background has such a constant. Singular quotient geometry, sources, boundary holonomies and its dependence on t all remain part of that input.

For a finite Walsh action sum_A J_A(q) prod_{i in A} sigma_i, a simple sufficient conditional influence budget is

  C_ij(q) <= tanh(sum_{A containing i,j}|J_A(q)|), i!=j.

To see this, conditional sigma_i has field h_i=sum_{A containing i}J_A prod_{k in A\{i}}sigma_k. A flip at j changes this field by at most 2sum_{A containing i,j}|J_A|. The maximal total-variation change between Bernoulli laws with field separation 2K is tanh K. All multi-center characters are charged; a single coefficient called beta_F does not bound this row sum.

## FR2.2: exact shared-background control defeating a one-level inference

Let q=+1,-1 with equal prior. Conditional on q, let M binary variables be independent with P(sigma_i=s|q)=(1+s q h)/2, 0<h<1. Equivalently the joint unnormalized weight is exp[K q sum_i sigma_i], h=tanh K. This is a positive finite latent-background model, not an assertion that Wilson plaquettes are independent.

For F=sum_i sigma_i, the conditional Dobrushin matrix is exactly zero, yet

  E Var(F|q) = M(1-h^2),
  Var(E[F|q]) = M^2 h^2,
  Var(F) = M(1-h^2)+M^2 h^2.                        (FR2.3)

For observation Y=q, the observed variance is exactly M^2 h^2. Thus arbitrarily good conditional center mixing does not remove the shared-background response. At h=3/5 every probability and moment is rational; the supplied enumeration certifies the identity exactly. The unflipped Kq sigma_i terms are themselves center-sensitive. This countermodel is used only against the claim that conditioning/absorbing the common background by itself pays the actual covariance; it is not a four-dimensional gauge counterexample or a new phase-transition theorem.

## FR2.3: the applicable repository obstruction

CB-Z2.2 already proves, for its actual rank/compatibility law and arbitrary common bit-blind positive q background, the pure-Z2 envelope |b|<=b_Z2^n(beta), and identifies backgrounds concentrating near a flat trivial gauge orbit that approach its positive endpoint. Consequently replacing that arbitrary background by the word 'adjoint' cannot produce a strictly better BACKGROUND-UNIFORM class-balance theorem. The .44068679 discussion there is conditional on Tomar's equal-sided growing-torus result. It is neither an unconditional numerical ceiling for every physical SU2 effective action nor a finite-box Fisher singularity. The attainable physical improvement must use the actual q marginal, reflected here by V_q and/or finer observed covariance.

Strong local adjoint plaquette coupling does not by itself isolate the trivial bundle rather than all projectively flat sectors. The worst-background obstruction and a particular local adjoint action must not be silently identified.

## Returned obstacle

FR2 supplies a sufficient two-level Fisher certificate and an exact reason why its background term cannot be dropped. To turn it into an actual Wilson calculation, the finite coarse law and its score must be known with certified error. An APE sample or an effective single-coupling fit is insufficient. FR3 attacks that computational interface using a positive pointwise envelope and the ORIGINAL Wilson response, rather than differentiating an uncontrolled effective-action fit.
