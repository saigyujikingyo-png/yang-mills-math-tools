# Midpoint observation: a compactness obstruction and a retained-space repair

2026-12-06. These elementary operator statements supplement the concurrent
midpoint construction in `../NEON-FUSION.md` and the source-uniform theorem
in `H4-COARSE-CLOCK.md`. They concern the actual stationary physical transfer.
They do not assert that its missing bounds have been proved for Wilson theory.

## 1. Exact midpoint error operator

Let P be self-adjoint Markov transfer on L2(pi). In the stationary three-time
law, set Y=X_m and observe `Z=sqrt(t) F(Y)+G`, where G is independent standard
Gaussian noise. Reversibility and the Markov property imply that X_0 and
X_(2m), conditional on Y, are iid with kernel P^m(Y,dx).

Define `M f=E[f(Y)|Z]` and `A=(I-M^*M)^(1/2)`. Conditional expectation is a
contraction, so A is well-defined and `0<=A<=I`. For any centered source w,

    E Cov(w(X_0),w(X_(2m))|Z)
       =E Var(P^m w(Y)|Z)
       =<w,P^m(I-M^*M)P^m w>.

Consequently

    C_mid=P^m(I-M^*M)P^m >=0,
    ||C_mid||=||A P^m||^2.                              (M1)

The positivity and middle factor here use a real midpoint observation.
They are not assertions about an arbitrary endpoint-sum observation.

## 2. Finite precision cannot uniformly recover every infinite-dimensional label source

Assume F takes values in R^d, d finite, and is bounded. For any finite t,
write `mu(y)=sqrt(t)F(y)` and choose R with `|mu(y)|<=R`. Let phi be the
standard Gaussian density and

    p(z)=integral phi(z-mu(y)) pi(dy).

Viewed from L2(pi) to L2(p(z)dz), M has kernel
`phi(z-mu(y))/p(z)`. The following elementary estimates hold:

    p(z)>=phi(z) exp(-R|z|-R^2/2),
    phi(z-mu(y))^2<=phi(z)^2 exp(2R|z|).

Therefore

    ||M||_HS^2
      =integral pi(dy) integral phi(z-mu(y))^2/p(z) dz
      <=integral phi(z) exp(3R|z|+R^2/2) dz < infinity.   (M2)

The last integral is finite by Gaussian tails. Thus M is compact. If the
centered source space H0 is infinite-dimensional, take an orthonormal sequence
f_n. Compactness gives `||M f_n||->0`. The conditional-variance identity then
proves exactly

    sup_(f in H0, ||f||=1) E Var(f(Y)|Z)=1.              (M3)

This also applies after restricting to any infinite-dimensional closed
space of centered label functions. A finite-dimensional bounded dictionary
may have a continuous range and hence generate such an infinite-dimensional
L2 space. Finite precision alone cannot give a uniform relative recovery
error epsilon<1 on all those functions.

This is not a disproof of the H4 midpoint strategy: (M1) contains P^m on
both sides. Actual dynamics may suppress precisely the directions which
the observation fails to resolve. The conclusion is that this suppression
must be paid, rather than replaced by universal recovery of all label
functions. Nor does finite dimension of a retained subspace automatically
guarantee its identifiability; the dictionary must still resolve it.

## 3. A retained/omitted budget including the cross term

Let Pi be any orthogonal retained projection on H0 and Q=I-Pi. Suppose

    ||A P^m Pi|| <= delta,
    ||P^m Q|| <= theta.

Then, using A<=I,

    ||A P^m f||
      <=delta ||Pi f||+theta ||Q f||
      <=sqrt(delta^2+theta^2) ||f||,

and therefore

    ||C_mid|| <= delta^2+theta^2.                        (M4)

No commutation of Pi with P is needed. In particular, one cannot replace
`A P^m Pi` by `A Pi` while silently moving P across a noncommuting projection.

Combine (M4) with a source-uniform clock cost I from `H4-COARSE-CLOCK.md`.
If

    delta^2+theta^2 < exp(-I),

then the same physical coarse lag 2m satisfies

    1-<w,P^(2m)w>
      >=2[exp(-I)-delta^2-theta^2]/[1+exp(-I)]

for every centered unit w. This gives a concrete next certificate target:
retained-source observation error, actual omitted-source propagation, and
the same-source clock integral. All three must be obtained without assuming
the desired physical gap.

## Review and scope

The root derived (M1)-(M4); a separate internal review checked the Gaussian
kernel bound, Hilbert--Schmidt argument, normalization and the cross-term
estimate. No external Fable or Gemini service was invoked for that review.
No simulation or formal Lean proof is needed to state these elementary
lemmas, and none is claimed. They remain conditional adapters when applied
to the four-dimensional Wilson family.
