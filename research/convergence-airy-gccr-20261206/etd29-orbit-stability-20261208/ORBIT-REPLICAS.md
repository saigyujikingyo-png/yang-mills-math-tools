# ETD29-R6 — conditional orbit replicas and an actual-law moment gate

Date: 2026-12-08. Status: PROVED-DRAFT finite identities and CONDITIONAL Wilson input. Base: ETD27 R4 at 09a6e00cb4e0a00bf80f17fb86662e703b468a88. This is a different replica coupling from ETD27 R5: replicas below share the exact invariant observation and are conditionally independent given it. They are not independent unconditioned Wilson fields.

## Obstacle and source return

The raw minimum-factor swap graph in ETD27 R6 can percolate because replicas use different gauge frames. Simply replacing it by an unidentified "physical graph" does not pay an estimate. Hasenbusch's exchange-cluster paper (arXiv:1512.02491, Section II) motivates integrating a genuine finite exchange symmetry exactly before interpreting its remaining variables; it provides no SU(2) decay theorem. Here the symmetry is the actual, already integrated Z2^r orbit of ETD27 R4. No original links or independently chosen gauge coordinates are swapped.

## 1. Exact conditional product law on an orbit

Keep the original strong retained law mu and the exact even law mu_ev. Let I be the invariant sigma field of all T_i. Choose a measurable representative z_0 for each orbit. The separated-band step flips act freely: their nonempty retained endpoint intervals distinguish their step functions. All formulas can alternatively be expressed on the uniformly group-labeled orbit.

Let epsilon_i=+1 for the unflipped ith band and -1 for its flipped channel. Write xi_i^0=xi_i(z_0), and s_0=s(z_0). The actual density on this finite orbit is exactly

\[
 {\mathbb P}_\mu(\epsilon\mid\mathcal I)
   =\prod_{i=1}^r\frac{1+\epsilon_i\xi_i^0}{2},
 \qquad s(\epsilon)=s_0\prod_i\epsilon_i.
\]

This follows by dividing prod_i K_i(T_epsilon z_0)
=prod_i K_i^+(z_0)(1+epsilon_i xi_i^0) by its full finite sum.
The invariant base/source weight cancels only inside this conditional distribution.
Its actual outer I law remains unchanged.

The conditional independence here is an exact statement about finite orbit labels at fixed I. It is not independence of Wilson bands or exteriors. Changing representatives flips the signs of xi_i^0 and all epsilon_i in that channel together.

## 2. Two and four conditional replicas

Take four independent draws epsilon^(1),...,epsilon^(4) from the above conditional law, with the same I. Define

\[
 N_{12}=\sum_i {\bf1}\{\epsilon_i^{(1)}\ne\epsilon_i^{(2)}\},
 \quad
 N_{34}=\sum_i {\bf1}\{\epsilon_i^{(3)}\ne\epsilon_i^{(4)}\},
 \quad
 \chi_i=1-\xi_i^2,\quad Q=\sum_i\chi_i.
\]

These disagreement indicators are independent of the choice of orbit representative. With gauge-invariant sources, K_i and chi_i are invariant under a common exterior gauge change, and the coupling uses only these integrated channel probabilities. The sigma field I is still the full T-orbit invariant field of the retained SU(2) coordinates; further quotienting by arbitrary gauge changes or dropping retained observables requires a new proof. Independently gauge-transforming paired replicas need not preserve their being in one T orbit. Exact identities are

\[
 \boxed{\mathbb E[2N_{12}\mid\mathcal I]=Q,}
 \qquad
 \boxed{\mathbb E[4N_{12}N_{34}\mid\mathcal I]=Q^2.}
\]

At fixed I, differences in distinct channels are independent Bernoulli variables of parameters chi_i/2, so

\[
 \mathbb E[e^{-tN_{12}}\mid\mathcal I]
 =\prod_i\left[1-\frac{\chi_i}{2}(1-e^{-t})\right].
\]

For target labels s^(1),s^(2), let g=E_mu[s|I]=s prod_i xi_i. Then

\[
 \boxed{\mathbb E[s^{(1)}s^{(2)}\mid\mathcal I]
 =g^2=\prod_i(1-\chi_i).}
\]

Consequently the average conditional target disagreement lies between epsilon_* and 2 epsilon_*, where epsilon_* is the optimal invariant Bayes error:
epsilon_*=(1-E_mu_ev |g|)/2.
These are exact conditional-replica diagnostics, not a bound asserting any of these disagreements is frequent.

## 3. Two actual moments suffice for a finite contraction

The orbit inequality is

\[
 |b|\leq\mathbb E_{\mu_{\rm ev}}e^{-Q/2}.
\]

Because Q is invariant, its entire distribution under mu_ev equals its distribution under the original strong law mu. Suppose actual, cutoff-uniform estimates at the intended fixed physical geometry give

\[
 \mathbb E_\mu Q\geq u>0,\qquad
 \mathbb E_\mu Q^2\leq v<\infty.
\]

Necessarily u^2<=v. For any 0<theta<1,

\[
 \begin{split}
 \mathbb E[Q{\bf1}_{Q\geq\theta u}]&\geq(1-\theta)u,\\
 \mathbb P(Q\geq\theta u)&\geq(1-\theta)^2u^2/v,
 \end{split}
\]

by Cauchy--Schwarz. Therefore

\[
 \boxed{
 |b|\leq
 1-\frac{(1-\theta)^2u^2}{v}
       \left(1-e^{-\theta u/2}\right)<1.
 }
\]

Equivalently the required moments are the original-outer-law conditional replica quantities

\[
 2\mathbb E N_{12}\geq u,\qquad
 4\mathbb E(N_{12}N_{34})\leq v.
\]

No r-dependent reference-error term, fine-link connectivity bound, separate sector normalization, or independent-boundary assumption enters. This is a sufficient finite-bias gate. If a downstream theorem needs a much smaller numerical bias, its threshold must actually be met; an arbitrary bound below one is not automatically enough.

The elementary inequality exp(-x)<=1/(1+x) gives the weaker rational certificate

\[
 |b|\leq 1-\frac{(1-\theta)^2u^2}{v}\frac{\theta u}{2+\theta u}.
\]

For rational u,v,theta the last acceptance test uses exact rational arithmetic once its actual-law moment premises have been proved.

The gate is still OPEN for the four-dimensional isotropic Wilson refinement. Conditional samples must be exact, or their errors and mixing must be bounded. Nothing here supplies a practical rapidly mixing sampler, nor does it permit estimating the moment under a reference law.

## 4. Why a large first moment alone is insufficient

A strictly positive finite orbit model gives a necessary failure control. Let r=n^2, n>=2. Under the common invariant marginal lambda take two environments. Choose a representative with s_0=+1 and positive channel magnitudes alpha_i=xi_i^0:

- with probability 1-1/n, set every alpha_i=1-r^(-3);
- with probability 1/n, set every alpha_i=1/2.

Let K_i(epsilon)=1+epsilon_i alpha_i and s(epsilon)=prod_i epsilon_i. Thus xi_i(epsilon)=epsilon_i alpha_i, while g=s prod_i xi_i=prod_i alpha_i is invariant. The even law is uniform over orbit signs conditional on the environment; the original law has the biased conditional product distribution. All K_i are positive and all ETD27 orbit assumptions hold. Then

\[
 \mathbb E Q
 =(1-1/n)r[1-(1-r^{-3})^2]+(1/n)(3r/4)
 \sim 3n/4\longrightarrow\infty,
\]

whereas

\[
 b=\mathbb E_{\mu_{\rm ev}}[s\prod_i\xi_i]=\mathbb E_\lambda\prod_i\alpha_i
 =(1-1/n)(1-r^{-3})^r+(1/n)2^{-r}
 \longrightarrow1.
\]

The mean overlap is carried by a rare environment, so it supplies no unsigned contraction. Here E Q^2 is of order n^3 and (E Q)^2/E Q^2 tends to zero, exactly exposing the missing occupation information. This is an abstract positive-kernel counterexample to an invalid inference, not an actual Wilson counterexample.

## 5. Signed cancellation remains a separate possibility

Let sigma=sign(g) with an invariant tie convention. Then b=E_mu_ev sigma |g|.
If epsilon_* is small, |b-E sigma|<=2 epsilon_*: the unsigned method cannot contract, but positive and negative invariant orientations can cancel. Conversely, overlap can make |g| small without orientational cancellation. Both mechanisms must be measured under the same actual invariant law.

A one-bit uniform stationary law with a two-state transfer matrix
P_delta=[[1-delta,delta],[delta,1-delta]] has zero mean sign for every delta while its nontrivial eigenvalue is 1-2delta. Thus a balanced target sign alone does not prove an all-source transfer gap. This abstract rare-mode control keeps P2/P3, source coverage, and fixed physical transfer time separate.

## 6. Evidence

The accompanying replica_checks.py directly enumerates conditional orbit probabilities and replica pairs/quadruples with Fraction arithmetic, uses correlated invariant environments, and checks representative relabeling. It also records the rare-environment and slow-transfer controls. Finite enumeration checks the identities; the displayed proofs carry their arbitrary-r scope. No Wilson Gibbs trajectory, formal kernel verification, or physical moment estimate is claimed.

