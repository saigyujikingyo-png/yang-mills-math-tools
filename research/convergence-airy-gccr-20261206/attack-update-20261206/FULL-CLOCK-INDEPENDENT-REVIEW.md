# Independent audit of E3: full no-magnetic clock

Date: 2026-12-06. Audited file: `research/convergence-airy-gccr-20261206/FULL-CLOCK-MAGNETIC.md` at exact commit `1c30b19f3ad780dea0f8858028061ccce63177d8` of `saigyujikingyo-png/yang-mills-math-tools`. This is a mathematical review, not Lean verification or a novelty assessment. This record incorporates the independent clock reviewer, a separate complex-analysis/literature reviewer, and root review. The compressed upstream proof is preserved unchanged.

## Verdict

**E3 is sound for its stated no-magnetic two-S^3 model.** No mathematical gap was found in the negative-root flow, semigroup limit, Hadamard factorization, covariance comparison, or radial integration by parts. The strengthened details below make the compressed convergence and boundary arguments directly reusable. The proof does not need the earlier DIL/INT sign conjectures.

The conclusion is a compact rotational-spin calibration theorem. It does not supply a source-uniform interacting Wilson estimate or a four-dimensional mass gap. In fact, its proof extends to uniform spins on every S^(d-1) with integer d>=4, including spheres that are not SU(2).

## 1. Entire function and exact posterior matching

Set b=beta-t>=0 and S=X+Y under independent Haar probability on S^3. Symmetry under S -> -S makes

    f_b(s)=E_0 exp(b|S|^2/2+sqrt(s) S_1)

single-valued and entire in s: its power series contains only even powers of sqrt(s). Since |S|<=2,

    |f_b(s)|<=exp(2b+2sqrt(|s|)).

This is a finite entire-order bound of at most 1/2. The marked posterior of the original beta pair is proportional to

    exp(beta X.Y+z.S-t|S|^2/2)
      = constant * exp(z.S+b|S|^2/2).

Thus Hess_z log f_b(|z|^2) is exactly the covariance of S for the requested model. No replacement of the physical pair is made at this step.

At b=0 the product representation of I_1 gives

    f_0(s)=product_j (1+s/j_(1,j)^2)^2.

Each finite product has positive coefficients. The Bessel identity is a legitimate primary analytic input: https://dlmf.nist.gov/10.21.E15 (the corresponding I_1 identity follows by J_1(i z)=i I_1(z)).

## 2. Negative-root preservation: no hidden collision assumption

For L=2sD^2+4D and P_b=exp(bL)P_0, the leading coefficient is constant because L lowers degree. Every other coefficient is a polynomial in b and remains positive for b>=0.

Initially take distinct roots -y_i, y_i>0. Differentiating P_b(-y_i)=0 and using P''(-y_i)/P'(-y_i)=-2 sum_(j!=i)1/(y_i-y_j) gives

    y_i'=4+4y_i q_i,    q_i=sum_(j!=i)1/(y_i-y_j).

For the Vandermonde magnitude V=product_(i<j)|y_i-y_j|,

    (log V)'=sum_i q_i y_i'
            =4 sum_i y_i q_i^2 >=0,

because sum_i q_i=0. Also sum_i y_i q_i=n(n-1)/2, so

    sum_i y_i(b)=sum_i y_i(0)+2n(n+1)b.

This bounds each positive root before a first failure on every finite b interval. This rules out a first collision: on every bounded b interval the polynomial coefficients are bounded and its leading coefficient fixed, so Cauchy's root bound bounds every root. A vanishing pairwise separation would then force V to zero, contradicting V>=V(0)>0.

A root cannot first reach zero because P_b(0)>0, and a real root cannot become nonreal without a collision. Therefore all roots stay strictly negative for every finite b>=0. Initial multiple roots are handled by perturbing to distinct negative roots and then taking the coefficient-continuous limit of the finite-dimensional linear map exp(bL). Limit roots remain real and nonpositive; P_b(0)>0 excludes zero. The actual squared Bessel partial products are thus covered.

As a direct arithmetic cross-check, for P_0=(s+a)(s+c),

    exp(bL)P_0=s^2+(a+c+12b)s+ac+4b(a+c)+24b^2,

whose discriminant is (a-c)^2+8b(a+c)+48b^2>0 for b>0 and whose sum/product of y-roots are positive. This check is illustrative, not the proof for arbitrary degree.

## 3. Heat-semigroup limit: an explicit compact-uniform estimate

Let P_n be the finite products of f_0. Their coefficients increase to those of f_0. Since

    L(s^k)=2k(k+1)s^(k-1),

L and exp(bL) preserve nonnegative coefficients. Differentiating the bounded-signal integral gives

    partial_b^j f_b at b=0 = L^j f_0,

and its Taylor series in b converges absolutely and locally uniformly: the absolute value of the j-th integral is at most 2^j exp(2sqrt(|s|)). Monotone convergence over coefficients, derivative order, and n therefore gives

    exp(bL)P_n(R) -> f_b(R)     for every R>=0.

Moreover the difference has nonnegative coefficients, so for every R>0,

    sup_(|s|<=R) |f_b(s)-exp(bL)P_n(s)|
       <= f_b(R)-exp(bL)P_n(R) -> 0.

This is the needed local-uniform convergence; formal solution of the PDE alone would not suffice, but the bounded-signal and coefficient arguments supply it here.

Hurwitz on the connected domain C minus the nonpositive real axis excludes any zero elsewhere, because the approximants have only negative real roots and the limit is not identically zero. Since f_b(0)>0, every zero is strictly negative.

Hadamard factorization now applies to an entire function of order at most 1/2<1. Its exponential polynomial factor is constant, no zero occurs at the origin, and the genus is zero. Hence

    f_b(s)=f_b(0) product_j (1+s/lambda_j),
    lambda_j>0,    sum_j 1/lambda_j<infinity.

The product is nonempty: a zero-free entire function of order below one is constant by the same factorization theorem, while f_b has strictly positive first s coefficient. Repeated zeros are simply counted with multiplicity. The reciprocal-root summability justifies log differentiation locally uniformly on s>=0.

## 4. Covariance comparison and special radial positivity

Write u=D_s log f_b. Then

    u=sum_j 1/(s+lambda_j),   u'<=0,
    c_parallel=2u+4su',      c_perp=2u.

The actual covariance interpretation supplies c_parallel>=0; this positivity is not asserted for finite polynomial approximants. Therefore 0<=c_parallel<=c_perp. With h=tr C,

    h=8u+4su'=4 sum_j (s+2lambda_j)/(s+lambda_j)^2,
    2h+r h'=16 sum_j lambda_j^2/(s+lambda_j)^3>0.

Both identities were rederived independently. The second is the useful quantity; it is not the earlier, stronger h+r h' conjecture.

## 5. Radial integration by parts and strictness

The true radial mark density is proportional to

    r^3 exp(-r^2/(2t)) f_b(r^2).

Integrate the derivative of r^2 h exp(-r^2/(2t)) f_b(r^2). Dividing the resulting integrand by the radial density gives

    (2h+r h')/r^2-h/t+c_perp h.

Thus

    E h-t E(c_perp h)=t E[(2h+r h')/r^2].

The boundary term at zero vanishes as r^2; at infinity Gaussian decay dominates exp(2r) and the polynomial factor. Here 0<=h<=4 follows from |S|<=2. Smooth radiality gives h'=O(r) at zero, so the apparent r^(-2) singularity is integrable against the r^3 radial density. Bounded-spin cumulants and Gaussian tails justify the remaining integrals.

Finally

    c_perp h-tr(C^2)=c_parallel(c_perp-c_parallel)>=0.

Combining these expressions produces the exact positive-defect representation

    E tr C-t E tr(C^2)
      =t E[(2h+r h')/r^2+c_parallel(c_perp-c_parallel)]>0.

Strictness holds because the reciprocal-root product is nonempty, every lambda_j>0, t>0, and the mark has an absolutely continuous positive density. This proof is analytic and uses no numerical premise.

## 6. Verified extension to sphere dimension d>=4

For X,Y uniform on S^(d-1), the same prior exp(beta X.Y) and Gaussian observation in R^d, the radial heat operator is

    L_d=2sD^2+dD,

and the root velocity is y_i'=d+4y_i q_i. The Vandermonde calculation is unchanged because sum q_i=0. The initial Bessel order is nu=d/2-1; the same real-negative product, semigroup limit and entire-factorization arguments apply.

Now

    h=2d u+4su',
    h_j=2[(d-2)s+d lambda_j]/(s+lambda_j)^2.

Each root contributes

    (d-2)h_j+r h_j'
      =2[(d-2)(d-4)s^2+2d(d-4)s lambda_j
          +d(d-2)lambda_j^2]/(s+lambda_j)^3.

For d>=4 every coefficient is nonnegative and the constant lambda term is strictly positive. Radial integration by parts uses r^(d-2)h instead of r^2h and gives the identical positive-defect proof. The origin behaves as r^(d-3), which is integrable. This establishes strict t E tr(C^2)<E tr C for all integer d>=4, beta>0, 0<t<=beta.

For d=2 or d=3 this displayed positivity argument does not apply. That fact is not a counterexample or a proof of failure in those dimensions.

## 7. Downstream J4: precise scope checked

The source was read at pinned commit `48393aafdebbae4129d10977f346071c5cd41b6d`, file `research/fable-window-audit-2026-12-05/AUDIT-COL87-98.md`, section 3.5. The stated reduction is valid for the **fundamental trace holonomy** w=tr H on the **no-magnetic independent-link SU(2) circle**, with **synchronous** precision and odd physical lag s=2r+1.

Let k=E X.Y in (0,1). Gaussian innovation gives mu' >=0 and the terminal seam gives mu(beta)=k, so 0<=mu(t)<=k. For r=0,

    V_0=(1+k^N)/2-mu^N,
    -V_0'=N mu^(N-1)mu'.

Insert the now proved strict t mu'+mu<(1+k)/2. The remaining polynomial

    H_N(mu)=(1+k^N)/2+(N-1)mu^N
            -N[(1+k)/2]mu^(N-1)

is nonincreasing on [0,k] and has endpoint

    H_N(k)=(1-k)^2[1+2k+...+(N-1)k^(N-2)]/2>=0

for N>=2. For N=1 it is identically zero, and strictness comes directly from E3. This proves tG_0<1. For r>0, writing a=k^(2Nr),

    V_r=a V_0+(1-a)/2,

and -V_r'=a(-V_0'), which proves tG_r<1 as well. Integrating this rate gives V_r(t)<=beta V_r(beta)/t=beta d_s/(2t).

Nothing in this reduction covers arbitrary SU(2) characters, arbitrary physical sources, magnetic coupling, shared-plaquette recouplings, or a higher-dimensional physical lattice. The d>=4 sphere extension is not a holonomy theorem on those other spheres.

## Recommended repository status

Mark E3 as a proved analytic finite-model theorem with independent mathematical review, while keeping the explicit `not Lean verified` and `no mass-gap conclusion` scope. The earlier beta<=2 theorem remains a valid simpler sufficient argument. Retain DIL/INT as optional stronger conjectures, not as a remaining prerequisite for the full no-magnetic clock. Keep the interacting magnetic/Perron and fixed-physical-scale source-uniform estimates as the real open interfaces.


## 8. Directly applicable primary literature, independently located with SciSpace

Kozitsky and Wolowski, *Laguerre Entire Functions and Related Locally Convex
Spaces*, arXiv:math/9812111, Theorems 1.3 and 1.4(i), prove that
`exp(a Delta_theta)` preserves the Laguerre entire-function class under the
stated growth condition, where `Delta_theta=s D^2+theta D`.

The exact mapping here is `L=2 Delta_2`, `a=2b`, input growth index `eta=0`.
The index eta is not the residual coupling b. The order-1/2 Bessel product is
of exponential type zero, so `a eta=0<1` for every finite residual coupling.
This supplies an independent established theorem for the preservation step.
It does not establish the interacting gauge-field analogue. The elementary
root-flow proof above remains self-contained apart from standard entire
function theory and the initial Bessel product.

- Primary paper: https://arxiv.org/pdf/math/9812111
- SciSpace record: https://scispace.com/papers/laguerre-entire-functions-and-related-locally-convex-spaces-3yr2bqn80m
- Follow-up generalization, Kozitsky, Oleszczuk and Wolowski, *Infinite Order
  Differential Operators in Spaces of Entire Functions*, Theorem 3.4:
  https://arxiv.org/pdf/math/0311213 . Set omega=0 and theta=2.
- Bessel product: https://dlmf.nist.gov/10.21.E15
- Modified/ordinary Bessel connection: https://dlmf.nist.gov/10.27.E6

The original theorem's abstract, precise hypotheses, and theorem statements
were opened and checked by the root as well as the literature reviewer.
No novelty assertion is made for the semigroup method or resulting inequality.

## 9. Executed diagnostic replay

The root replayed `python scalar/clock_proof_checks.py` from upstream commit
`591c53139993b0832a4325d3f6b356c181bc1e96`. Its exact symbolic identities passed;
459 quadrature cases (nine beta values times 51 precision fractions) passed.
The largest printed absolute defect-identity residual was 1.6e-14. Ratios
`t E tr(C^2)/E tr C` ranged below one in every sampled case, with the largest
reported beta=64 value 0.992078674. These finite diagnostics support the
normalization and implementation, not the theorem's universal quantifiers.
The radius cutoff has no interval-certified tail enclosure. The analytic
proof above, not this grid, closes E3.
