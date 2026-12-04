# COL-19: positive rational Haar cubature for the finite positive-polynomial seed

Inspired by the Astra-assisted positive rational quadrature construction (November 25) and our earlier positive polynomial trace plan. This is a different sphere convex-moment construction, not a purported direct transplant of its interval subdivision recursion.

For Haar probability on unit quaternions S³,
  integral q_0^(2r0)...q_3^(2r3) = product_i (2ri-1)!! / [2^R (R+1)!], R=sum ri;
all monomials with an odd exponent vanish. In particular the moments are rational. Rational points on S³ are dense by rational stereographic parametrization. For a fixed degree, map a point into its real finite-dimensional monomial evaluation vector. The Haar moment vector belongs to the relative interior of the convex hull of the compact evaluation set: any supporting affine functional vanishing in Haar mean is a nonnegative continuous polynomial of integral zero, hence vanishes identically on S³ by full support. The convex hull of the dense rational evaluations contains this relative interior (standard finite-dimensional convexity, e.g. enclose the point by a finite polytope of evaluations and perturb its vertices). Thus a finite rational-node feasible moment system exists. Its entries and right hand side are rational, so one can choose nonnegative rational weights by a rational basic feasible solution, deleting zero weights. This proves existence, with support bounded by the affine dimension plus one, without an efficient discovery guarantee.

## Executed construction

cubature.mjs enumerates 764 signed-permutation orbits of rational quaternions from stereographic integer parameters, uses floating simplex ONLY to propose the supports, then reconstructs positive rational orbit masses with exact Gaussian elimination. Exact Haar moment equalities for every even partition through degree D, sign symmetry for all odd exponents, and permutation symmetry certify the entire indicated polynomial space. CUBATURE.json stores all nodes as sorted numerators over a positive integer denominator and the total rational mass of the orbit. Distribute each orbit mass uniformly over distinct signed-permuted points (not over repeated images). Results:

| Total degree | Orbits | Expanded distinct nodes | independent even-partition moment checks |
|---:|---:|---:|---:|
|7|3|120|7|
|13|9|872|27|
|19|18|2488|71|

The finite verification is exact; the floating support finder is not the certificate. No claims of minimal size, nesting, equal weights, or design optimality.

## Actual Wilson interface and hard limitation

For a plaquette half trace B_p in [-1,1], W_m(B_p)=sum_(k=0)^m [beta(1+B_p)]^k/k! is positive, polynomial and has the positive character expansion of the earlier plan. For a finite four-dimensional Wilson lattice with ordinary distinct plaquette edges, every edge occurs in six plaquettes and the integrand has degree <=6m in that edge's quaternion coordinates. Each of the three cubatures therefore computes the exact finite polynomial partition integral for m=1,2,3 respectively, using the product of positive rational quadrature weights and original local polynomial factors. Rational beta gives rational output. The same holds with a fixed center twist (replace B_p by signed B_p). The finite sums can be represented by a positive local tensor factor graph before the signed Pfaffian flux combination. Exact integration preserves the continuous polynomial model's transfer trace identities; the finite nodes are NOT a gauge group and naive discrete gauge averaging over them is invalid.

The true exponential weight still needs a rigorous relative Taylor remainder and the signed trace error budget. For our shifted weight, relative pointwise remainder <= exp(2 beta) 2^(-(m+1)) from the positive series tail; one needs small enough error at all plaquettes (and the previous signed-selector relative loss). The low-degree rules constructed here are demonstrators and may be far too low degree to certify the actual beta and volume. Higher degree may require more nodes and prohibitively expensive four-dimensional contraction. No full partition integral, weak-coupling seed, purity threshold, or complexity bound has been obtained. Do not interpret polynomial exactness as accurate continuum approximation.
