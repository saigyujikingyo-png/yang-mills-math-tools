# BT5 — Actual-law obstruction to every conditionally independent star replacement

Status: **PROVED-DRAFT** given the explicit actual mean-energy input (E), already available as ASR20 AT2 in its stated regime. No ETD11 joint-tail or reflection-positivity input is needed for this result. The collective target-boundary transport gate remains OPEN.

## Obstacle and targeted primary retrieval

BT4 only computed a flat-exterior defect. A fixed exterior cannot establish failure under the actual retained marginal, and using the product of true marginals tests only one particular independent approximation. We now prove a stronger actual-law result covering every within-block product, while keeping exactly the actual outer marginal.

The 1948 Kakutani publisher page/PDF did not return readable text and was not counted as read. Instead, van Erven–Harremoës, arXiv:1206.2459v2, Theorem 28 with its product-density proof, Theorem 29 with its proof, and equation (5), were read. Their order-one-half divergence is minus twice log Hellinger affinity. We use only the finite product mechanism and prove the correlated-outer disintegration step here. The infinite-product dichotomy is not applied to a non-product Wilson measure.

## 1. Exact actual disintegration and admissible replacements

Choose n incidence-legal dominoes from BT3, avoiding the support of every extra source or cap factor. An extra factor depending on a selected link changes its block density and is outside the explicit eleven-face theorem below. Retain z, including all unmarked links, original discrete labels, source/cap data, and the full Wilson outer marginal. Write

    P_beta(dz,du,dv)
      = mu_out,beta(dz) product_{i=1}^n p_{i,z}(u_i,v_i) du_i dv_i.

This is the original law, with p_{i,z} the normalized eleven-face density of BT1. In particular, mu_out contains every Z_i and all original class weights. Consider *any* measurable conditional product replacement

    Q_beta(dz,du,dv)
      = mu_out,beta(dz) product_{i=1}^n q_{i,z}(u_i) r_{i,z}(v_i) du_i dv_i,

where q and r are arbitrary normalized nonnegative densities. They may depend on every retained variable and on beta; they need not be heatbath densities or the true marginals. This class covers all independent single-link replacements after the exact outer masses have been supplied. It does not cover a genuine joint domino map, which remains allowed.

## 2. The best possible product affinity has a strict Gaussian gap

For a joint density p(x,y), let K_p:L2(dy)->L2(dx) have kernel sqrt(p(x,y)). For probability densities q,r,

    H(p,q tensor r)=<sqrt(q),K_p sqrt(r)> <= ||K_p||op.

The bound is sharp for the Gaussian below. Also

    ||K_p-K_g||op <= ||sqrt(p)-sqrt(g)||L2.

Thus normalized Hellinger convergence controls the best product affinity, not only the affinity with the true marginal product. This inequality remains true after separate invertible changes of x and y, with the square-root Jacobians included.

For one normalized bivariate Gaussian color with correlation rho=1/6 and unit marginal variance, set t=sqrt(1-rho^2). Its square-root-density kernel is

    K(x,y)=(2 pi)^(-1/2)t^(-1/2)
            * exp[-(x^2+y^2)/(4t^2)+rho x y/(2t^2)].

The positive Gaussian w(x)=exp[-x^2/(4t)] is an eigenfunction, by completing the square, with eigenvalue

    lambda0=sqrt[2t/(1+t)].

To check that it is the largest singular value, use K>=0, symmetry, and Kw=lambda0 w. Weighted Cauchy–Schwarz gives

    |Kf(x)|^2 <= lambda0 w(x) integral K(x,y)|f(y)|^2/w(y) dy.

Integrate in x, use symmetry and the same eigenfunction identity, and obtain ||Kf||2<=lambda0||f||2. Equality is attained at w normalized in L2. No external spectral assumption is hidden in this calculation.

The three tangent colors tensorize, giving the strict optimum

    a_star=[2 sqrt(35/36)/(1+sqrt(35/36))]^(3/2) < 1.

This is the supremum of the affinity over every product density for the limiting six-dimensional Gaussian. It is slightly larger than BT4's affinity h_star with the exact marginal product, as it should be. The largest-product-affinity approximation and the minimum-KL approximation are distinct optimization problems.

## 3. Uniform near-flat compact Laplace lemma

Write A=a/beta and B=b/beta. Define the retained, gauge-invariant parameter event

    G(epsilon) = {there exists n0 in S^3:
                    |A-5n0|+|B-5n0| <= epsilon}.

For every epsilon_beta tending to zero, uniformly over G(epsilon_beta),

    sup_{q,r} H(p_{a,b,beta},q tensor r) <= a_star+o(1).

Proof. Rotate n0 to I; this is only a change of integration coordinates. On a fixed small parameter neighborhood of (A,B)=(5I,5I), the compact action u·v+A·u+B·v has a unique nondegenerate maximum (u_*,v_*). Indeed, the unique maximum at the central parameters has a positive gap outside any prescribed neighborhood. Small parameter perturbations preserve a smaller gap. Inside that neighborhood the negative action, in fixed tangent coordinates, has a uniformly positive Hessian, so it has at most one critical point and hence exactly the global maximum. The implicit-function theorem gives its continuous dependence on A,B.

Use separate smooth tangent charts centered at u_* and v_*. The normalizing integral, the lower quadratic bound, all third derivatives, and the positive Haar chart density are uniform on this compact parameter family. The local rescaling proof in BT4 therefore gives Hellinger convergence to its six-dimensional Gaussian uniformly in parameters, while the complement is exponentially small uniformly. One may justify uniformity by contradiction: every violating parameter sequence has a convergent subsequence to the aligned central parameters, where the same common bounds give dominated convergence.

The covariance matrices converge to Q^{-1} tensor I3 uniformly as epsilon_beta tends to zero. Their square-root Gaussian kernels converge in L2. Applying the operator-norm inequality in section 2 proves the claim. There is no interchange with a growing-dimensional Laplace approximation: every block remains six-dimensional, and the outer occupation estimate handles the growing number of blocks afterward.

## 4. Near-flat parameter occupation under the actual Wilson law

Assume the actual corrected-face expectation bound

    (E)  E_{P_beta} d_p <= C_E(beta)/beta

for each incident face. This is the inherited ASR20 AT2 input with its explicit finite-size and label-prior dependence; its stated refinement regime gives C_E=O(1). The weaker C_E=O(log beta) input also suffices below. The cited ASR20/ETD30B instantiation of (E), and hence the unconditional actual-Wilson separation instance proved from it, is source-free. A retained-source or cap tilt can preserve the exact block disintegration but does not automatically inherit (E); its energy/occupation input must be separately established or paid by a valid change-of-measure bound.

For block i let D_i be the sum of its eleven actual corrected deficits. In BT1's common quaternion frame, let u,v be its actual sampled links. The five external staples obey

    |A-5u| <= sqrt(10 D_a),
    |B-5v| <= sqrt(10 D_b),
    |u-v| <= sqrt(2 d_shared).

For the first two inequalities, square the norm of the sum of five differences and use Cauchy–Schwarz; each squared difference equals twice its corrected face deficit. Consequently

    |A-5u|+|B-5u|
      <= sqrt(10 D_a)+sqrt(10 D_b)+5 sqrt(2 d_shared)
      <= sqrt(70 D_i).

Thus D_i<=delta implies the retained event G_i(sqrt(70 delta)). Although D_i depends on the block links, G_i is a function of the retained parameters only. Therefore

    mu_out(G_i^c) <= P_beta(D_i>delta)
                   <= 11 C_E/(beta delta).

For K=sum_i 1_{G_i^c} and every gamma in (0,1),

    mu_out(K>gamma n) <= 11 C_E/(gamma beta delta).

This uses only actual averaging and Markov's inequality. The retained fields need not be independent or negatively correlated.

## 5. The full actual-law separation theorem

Fix any a_bar strictly between a_star and 1. Choose delta_beta tending to zero with C_E/(beta delta_beta) tending to zero. By the uniform lemma, for sufficiently large beta every G_i(sqrt(70 delta_beta)) has best product affinity at most a_bar. Because P_beta and Q_beta share the exact outer marginal, Fubini gives the exact identity

    H(P_beta,Q_beta)
      = E_{mu_out} product_i H(p_{i,z},q_{i,z} tensor r_{i,z}).

Split according to K>gamma n and use each factor<=1. This proves, simultaneously for *all* the replacements specified in section 1,

    H(P_beta,Q_beta)
      <= 11 C_E/(gamma beta delta_beta)
          + a_bar^((1-gamma)n).                                      (BT5.1)

Since integral min(dP,dQ)<=H(P,Q),

    TV(P_beta,Q_beta) >= 1-11 C_E/(gamma beta delta_beta)
                          -a_bar^((1-gamma)n).                       (BT5.2)

For C_E=O(1), take delta_beta=beta^(-1/2):

    H(P_beta,Q_beta) <= O(beta^(-1/2))+a_bar^((1-gamma)n).

Whenever beta tends to infinity and n tends to infinity in the legal lattice family, the total variation distance tends to one. The same conclusion follows with the older C_E=O(log beta) bound. No relation between n and beta is required beyond these conditions, and no infinite-volume consistency of Q is assumed. This is finite-lattice asymptotic separation, not a claim that a continuum Wilson measure has been constructed.

## 6. Meaning for the collective transport gate

This is an actual-law obstruction beyond RT6: even an optimally chosen independent conditional replacement fails globally, despite retaining the exact exterior law, exact original masses, arbitrary exterior dependence in q and r, and a fraction tending to one of locally admissible strong-staple blocks. The issue is the nonzero continuous dependence of two links coupled by an original plaquette. It survives correct gauge-covariant coordinate changes and is not raw gauge misalignment.

The result does not show that this ultraviolet dependence is a non-Abelian confinement mechanism. The same one-color obstruction occurs for the analogous U(1) control. It also does not say that Q must give a wrong value for every observable: since its retained marginal is exact, every observable of z alone, including the retained target label, is exactly preserved. The obstruction is to a uniform full-joint-law comparison or an independent-star implementation of a collective move.

A valid next construction must retain the joint domino/block conditional or explicitly pay the resulting affinity/information loss. BT1 gives such an exact local joint map; BT2 and BT3 describe its real messages and their occupation. What is still missing is a retained-variable move changing the detecting boundary with a controlled total S0+sum log Z action, together with the required target class/source/phase coverage. This draft supplies no such target flip and no physical mass-gap proof.

Sources: https://arxiv.org/pdf/1206.2459 (Theorems 28–29 and proofs; equation (5)); the compact uniform localization adapts the primary mechanism read for BT4, https://arxiv.org/pdf/1901.03958.
