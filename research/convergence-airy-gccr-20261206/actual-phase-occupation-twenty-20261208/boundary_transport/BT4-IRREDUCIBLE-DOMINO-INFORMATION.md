# BT4 — Irreducible information in an actual eleven-face domino

Status: **PROVED-DRAFT**, exact finite Wilson conditional and rigorous large-beta asymptotic. A flat exterior alone is not a typical-outer-law result; BT5 addresses that separate step.

## New obstacle and retrieved mechanism

BT2–BT3 give many blocks whose nonlinear message correction is bounded, but a constant correction per block may still accumulate. The new question is stronger than ASR20 RT6's test of one erroneous map: does even the optimal independent product approximation become exact at weak lattice coupling? Primary retrieval: Schillings–Sprungk–Wacker, arXiv:1901.03958v4, section 2.2, Assumption 2, Lemma 1's localization decomposition, and Theorem 2 with proof; and Nielsen, arXiv:1401.4788, section 1.4, the centered Gaussian affinity determinant formula. We use normalized local Laplace convergence, keeping its normalizer, and verify the needed centered Gaussian integrals directly.

## Actual control and its unique minimum

Freeze the exterior links to identity and use the zero corrected central labels for the eleven affected faces. The full conditional is

    p_beta(u,v) = exp[beta u·v+5 beta u0+5 beta v0]/Z_beta.

No face is dropped. Its action has the unique maximum (u,v)=(I,I), since its deficit is

    (1-u·v)+5(1-u0)+5(1-v0) >= 0,

and equality forces u=v=I. In tangent coordinates u=(sqrt(1-|x|^2),x), v=(sqrt(1-|y|^2),y),

    11-S/beta = (1/2)[6|x|^2+6|y|^2-2x·y]+O((|x|+|y|)^4).

Thus (sqrt(beta)x,sqrt(beta)y) converges in total variation and Hellinger distance to three independent copies of a centered bivariate Gaussian with precision

    Q=[[6,-1],[-1,6]],  Q^{-1}=(1/35)[[6,1],[1,6]].

Each tangent color has correlation rho=1/6, which does not vanish with beta.

Here is the required compact localization argument. Outside any fixed neighborhood of (I,I), the positive deficit has a positive minimum, so its normalized mass is exponentially small up to a beta^3 factor. Inside a sufficiently small tangent ball, the Hessian is uniformly positive and the deficit dominates a fixed multiple of |x|^2+|y|^2. The probability Haar density is smooth and positive there. Rescaling by sqrt(beta) supplies an integrable Gaussian majorant; Taylor's formula gives pointwise convergence, including the complete normalizer. Dominated convergence then yields L1 convergence of densities, and the inequality (sqrt(p)-sqrt(q))^2<=|p-q| yields Hellinger convergence. Marginalization is a contraction for both distances.

The actual normalizer has the explicit asymptotic

    Z_beta = [2/(pi 35^(3/2))] exp(11 beta) beta^(-3) (1+o(1)).

The factor (2 pi^2)^(-2) from probability Haar is included.

## Even the best product retains a positive KL cost

Let p_beta^u,p_beta^v be the exact marginals. For arbitrary normalized q(u),r(v),

    D(p_beta || q tensor r)
      = I_beta(u;v)+D(p_beta^u||q)+D(p_beta^v||r).

Thus the unique minimizing product consists of the true marginals. Its irreducible cost tends to

    I_beta -> I_star = -(3/2)log(1-rho^2)
                    = (3/2)log(36/35) > 0.

This is not inferred from weak convergence of densities alone. The exact log likelihood ratio is

    beta u·v-phi(beta sqrt(26+10u0))
      -phi(beta sqrt(26+10v0))+log Z_beta.

The localization bound also gives convergence of tangent polynomial moments and exponentially small exterior contributions to this expression. With X=sqrt(beta)x and Y=sqrt(beta)y,

    beta E(u·v)=beta-3/7+o(1),
    E phi(beta sqrt(26+10u0))
      =6 beta-3/14-(3/2)log(6 beta)+(1/2)log(2/pi)+o(1).

Insert the displayed log Z_beta to obtain I_star. This checks the entropy normalizations directly.

## Hellinger composition cost

Use affinity H(P,Q)=integral sqrt(dP dQ), taking values in [0,1]. For the exact product of marginals q_beta=p_beta^u tensor p_beta^v, local Hellinger convergence and contraction give

    H(p_beta,q_beta) -> h_star
       =(1-rho^2)^(3/4)/(1-rho^2/4)^(3/2) < 1.

For a centered Gaussian with covariance Sigma and the product covariance Sigma0, direct Gaussian integration gives

    H = det(Sigma)^(1/4) det(Sigma0)^(1/4)
        / det[(Sigma+Sigma0)/2]^(1/2).

Apply it to the three color blocks; this is the only case of the source's Gaussian formula used.

For n incidence-legal dominoes all at this same fixed exterior, the real conditional is a product of the joint domino laws. Replacing each by its best KL product has affinity H(p_beta,q_beta)^n. Hence a merely bounded local price cannot give a volume-independent global approximation. The test does not refute BT1's exact joint map; it explains why its full joint message is required.

## Relation to existing obstructions

RT6 studied a particular old-neighbor transport and found a larger KL defect. Here the minimum over every independent product is evaluated, even after exact marginals are supplied. G4–G6 studied antipodal bands with collective zero modes; this control has a unique nondegenerate minimum, no antipodal zero modes, and a positive normalized dependence defect. No non-Abelian confinement claim is made from this ultraviolet correlation.

Primary sources: https://arxiv.org/pdf/1901.03958 and https://arxiv.org/pdf/1401.4788.
