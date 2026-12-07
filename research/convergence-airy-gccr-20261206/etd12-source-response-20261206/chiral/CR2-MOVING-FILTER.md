# CR2 — Fixed repair is a base measure; moving repair has a paid boundary term

Evidence: PROVED-DRAFT, with an exact finite surrogate checked separately.
This cycle is the moving-filter problem and its repair. The root's TC1 owns the universal fourth-cumulant constants 26 and 52; they are invoked, not recounted as another discovery.

## Trigger, retrieval, and return

CR2-TRIGGER.json preceded the searches. We read Burchardt, *Algebras with two multiplications and their cumulants*, sections 1.1–1.2, equations (1)–(3), including the conditional log-Laplace formulation. We also fetched the original chiral archive's complete `YM/SU5/FiniteGaugeData/Marked/Journey/Roll.lean`, commit 986dd35e0c0c930b90b0cd5886fb066ff7126be0. `rate` uses an admitted test with a paid envelope and a common actual-to-auxiliary comparison; `paid` explicitly retains the actual partition denominator. These readings suggested freezing the test/selector before interpolation, rather than differentiating a moving definition for free.

## 1. Which dependence is harmless?

Fix a genuine Wilson link/star variable u, all outside variables b, and the finite center labels. At fixed b let H_s(u) >= 0 contain the original endpoint source, remaining Wilson/Perron factors, and a repaired-class selector if desired. It may depend arbitrarily and measurably on u, including through a deterministic minimum repair r(u). Assume 0 < integral H_s exp(V) du < infinity. For bounded fixed marks f_i(u),

    Z_s(lambda) = integral H_s(u) exp[V(u)+sum_i lambda_i f_i(u)] du.

The normalized conditional law includes H_s. No independence from u is needed for TC1's cumulant bound. The requirement is independence from lambda. This is true if the repair/class map is defined once on the original full configuration U and only the weight is interpolated. It can fail if each interpolated model recomputes the decoder from changed links/costs, or changes the accepted source dictionary. Across several stars, dependence of H_s on all private links also prevents an unproved product factorization; the one-star statement does not license one.

## 2. Explicit finite moving-decoder counterexample

Take three states x with weights (1/4,1/2,1/4) and two competing decoder costs

    C_0(x,lambda)=0,
    C_1(x,lambda)=m(x)-sum_i lambda_i,
    m=(-1,5/8,2).

Declare class 0 when C_0 <= C_1, with each lambda_i in {0,1/4}. The Gibbs law and every explicit marked observable f_i remain unchanged (f_i=0). At corners with k active marks, the class-0 mass is 3/4 for k=0,1,2 and 1/4 for k=3,4. Its fourfold log difference is

    sum_{k=0}^4 (-1)^(4-k) binom(4,k) log Z_0(k) = 3 log 3.

For class 1 it is -3 log 3; for the class log-odds it is 6 log 3. A bound proportional only to the four explicit mark amplitudes would give zero, hence fails. Scaling all margins and all parameter increments by the same arbitrarily small positive number preserves this response. This is a finite diagnostic of moving definitions, not evidence that the actual fixed Wilson decoder is discontinuous under an action-only interpolation.

## 3. Exact payment for moving selectors

Let P_lambda be the actual normalized law with the SAME original source and center factors and the interpolated Wilson/marked weight. Let A_0 be the frozen class and A_lambda the recomputed class. Assume p_lambda=P_lambda(A_0)>0. Define

    a_lambda = P_lambda(A_lambda minus A_0)/p_lambda,
    b_lambda = P_lambda(A_0 minus A_lambda)/p_lambda.

Then the normalized class partition ratio is EXACTLY

    Z_moving(lambda)/Z_frozen(lambda)=1+a_lambda-b_lambda.

If b_lambda<1, its log differs from zero by at most

    c_lambda = log(1+a_lambda) - log(1-b_lambda).

The symmetric sufficient version d_lambda=P_lambda(A_lambda triangle A_0)/p_lambda<1 gives c_lambda <= -log(1-d_lambda) as a bound on the absolute log error. Consequently any four-corner alternating difference gains at most the sum of these 16 corner errors; a two-class log-odds gains the corresponding sums for both classes. This is the required missing boundary term.

If lambda is a bounded action-only perturbation, with |sum lambda_i f_i|<=L_lambda, all probabilities in this formula can be related to the lambda=0 actual source law by its density sandwich. In particular

    d_lambda <= exp(2 L_lambda) P_0(A_lambda triangle A_0)/P_0(A_0).

The class mass in the denominator is essential. An absolute low-probability disagreement statement does not suffice for a rare class.

## 4. A computable sufficient condition

Suppose a finite set of decoder cost functions changes by at most epsilon_lambda each, pointwise, while the syndrome and feasible candidate set stay fixed. If the gap between the smallest and second smallest original costs exceeds 2 epsilon_lambda, the minimizer cannot change. Thus

    A_lambda triangle A_0 subset {decoder gap <= 2 epsilon_lambda}.

A paid anti-concentration estimate for this gap under the ACTUAL source law closes the moving-filter budget. If the syndrome itself can change, include the relevant sign-wall crossing event as a separate term; do not conceal it in the cost-gap claim.

For the present pipeline the cheapest valid choice is to keep r(U), the class selector, endpoint source, and retained record fixed during the mark interpolation. No anti-concentration estimate is then required. If a geometric seam map changes U before re-decoding, either pull back the original selector exactly or pay the boundary term above.

## 5. Group control and unresolved input

The moving-filter issue exists equally for U(1) and SU(2); it repairs a comparison, not infrared dynamics. Nothing here proves a lower physical class-affinity reserve. It does preserve legitimate source dependence in the local comparison and makes the previously hidden moving-selector bill explicit.
