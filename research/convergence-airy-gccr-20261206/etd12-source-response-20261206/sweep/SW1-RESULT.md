# SW1 — scope audit and the actual Wilson neutral-interface rank

Gate: `P1-REPAIRED-PHYSICAL-CLASS-BALANCE`. Baseline: `474aa90ee9d2a8e119bbfeb50c74b05243977103`.

## Primary-source return

The Family 381 source was resolved to `14ea6cac63e09eabec378c78c21b8c106640cc33`, whose commit timestamp is 2026-12-05T00:56:16Z. Its manuscript directory carries the date December 4. In `build/F-pack.tex`, theorem label `F:width` uses a **fixed compact connected oriented smooth four-manifold with nonempty boundary and a fixed smooth triangulation**. The width is the **total** intersection count of a filling with its triangles. It is not a local spin cutoff.

Writing D_W(n) for the dimension of the image spanned by ordinary width-at-most-n fillings in H^{0,0}K_W(empty), the statement is

    log(1 + D_W(n)) <= C n^2 log(2+n),   n>0,

where C depends on that triangulation. Width zero is vacuum-spanned. The area assertion concerns closed framed surfaces without input labels of bidegree (0,0), for a fixed metric; width <= floor(C' area). It gives no lattice-spacing-uniform C or quantum Gibbs weighting.

This is a manuscript theorem; no independent mathematical validation or Lean replay is asserted here. `lean/docs/381.md` says the formalized argument follows torus fillings and a nonabelian monopole count, differs from companion manuscripts, and does not compute a Yamabe invariant. It does not advertise a formalization of this dimension theorem. The comparator's `sorry` is a challenge-statement stub, not evidence by itself about the complete proof package.

## New return lemma SW1.1 — local spin width does not bound Wilson neutral rank

Let a finite spatial lattice contain M edge-disjoint elementary contractible plaquette loops gamma_i. In normalized product Haar L2, put

    Phi_epsilon(U) = product_i chi_{epsilon_i/2}(U_gamma_i),
    epsilon in {0,1}^M.

These 2^M functions are gauge invariant and invariant under each global electric-center flip. Their loop holonomies are independent Haar SU(2) variables because the loops have disjoint edge sets; character orthogonality therefore makes the functions orthonormal. Their span uses only spins 0 and 1/2 on each occupied link.

The Wilson electric convolution K_beta has strictly positive eigenvalue I_{2j+1}(beta)/I_1(beta) on each spin-j matrix coefficient, beta>0. Tensor products retain strict positivity. For the actual finite Wilson transfer operator T=M K_beta M, its spatial magnetic multiplication M is positive and bounded above and below. Hence

    <f,T f> = <M f, K_beta M f> > 0   for f != 0.

Gauge invariance and center neutrality are preserved, so T is injective on the above subspace and its image has dimension 2^M. This also proves infinite rank by letting any loop spin increase. Under a strictly positive Wilson source density, linear independence survives, even though Haar orthogonality generally does not.

For completeness, the electric normalization follows directly from Haar integration. At conjugacy angle theta, the normalized Haar class measure is (2/pi)sin^2(theta)dtheta and chi_j(theta)=sin((2j+1)theta)/sin(theta). Hence integral exp(beta cos(theta)) chi_j equals I_{2j}(beta)-I_{2j+2}(beta)=2(2j+1)I_{2j+1}(beta)/beta. Divide by the trivial-character integral 2I_1(beta)/beta and by the representation dimension 2j+1 to obtain the stated convolution eigenvalue. Positivity follows termwise from the Bessel power series.

For a planar interface of lattice extents N_1,N_2 one can choose M >= floor(N_1/2) floor(N_2/2) such plaquettes by spacing their bases by two. Thus local j<=1/2 alone permits exponentially many neutral interface directions as the physical interface is refined.

## Adversarial boundary and revision

This does not disprove finite *effective* rank in a source-weighted norm after genuine private integration. It disproves the unpriced transfer from a local spin-width bound to a uniform exact boundary rank. The manuscript's width is global and its constant varies with the triangulation, so it is fully consistent with this obstruction. A usable replacement must pay source-weighted discarded spectral mass and all high-spin tails, or integrate away actual private physical information. This is the next trigger.

Status: elementary finite Wilson lemma `PROVED-DRAFT`; no physical mass-gap gate closes.

## Sources

- https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/preprints/Gluing-sweep-operators-and-skein-width-in-dimension-four-December-4-2026/build/F-pack.tex
- https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/lean/docs/381.md
- https://github.com/openai/math/blob/14ea6cac63e09eabec378c78c21b8c106640cc33/lean/ComparatorChallenges/SmoothPoincare.lean
