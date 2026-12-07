# CL3 — source-preserving affinity cost of exposing latent clocks

Date: 2026-12-07. Same unit-S3 heat convention. Status: PROVED-DRAFT exact finite-measure identities; independent of the ETD11 chessboard input.

## Trigger and adopted operation

After CL1/CL2, it remains tempting to put every latent clock into the retained skeleton and apply a balanced-reference/Fisher argument conditionally. A common prior is not a common posterior. After recording the trigger, read van Erven--Harremoes, arXiv:1206.2459v2, equations (5), (13) and Theorem 1 with its conditional-Jensen proof (Theorem 9 extends the range). Adopt disintegration of Hellinger affinity; derive the Wilson-specific price below. This is not a new general data-processing theorem.

## CL3.1 — exact one-face price

Use the ETD17 even clock law, `B=B_T(g)`, `m=E B=tanh(beta w)`, `w=|Re g|`. The two actual sign posteriors are

`pi_+=(1+B)/(1+m) nu_ev`, `pi_-=(1-B)/(1-m) nu_ev`.

Their normalized Hellinger affinity is exactly

`a_beta(w)=int sqrt(dpi_+ dpi_-)=E_ev sqrt(1-B^2)/sqrt(1-m^2)`.  (CL3a)

The chord bound `sqrt(1-b^2)>=1-b`, `0<=b<=1`, and concavity give

`exp(-beta w) <= a_beta(w) <= 1`.  (CL3b)

Moreover `f''(b)=-(1-b^2)^(-3/2)<=-1`, so

`a_beta(w) <= 1-Var_ev(B)/(2 sqrt(1-m^2))`.  (CL3c)

Thus a nondegenerate clock bias has a strict affinity cost. Another exact diagnostic is

`TV(pi_+,pi_-)=E_ev |B-m|/(1-m^2)`.

At `w=0`, all biases are zero and the clock cost vanishes.

For the isolated two-sign experiment with prior probabilities `(1+/-m)/2`, observing T does not change its MAP Bayes error: both before and after it is `(1-m)/2`, since `B>=0` and the favored sign stays positive. Nevertheless its mass-weighted balanced affinity drops from `sqrt(1-m^2)` to `E sqrt(1-B^2)`. These are twice the affinities of the two sign subprobability measures; their ratio is the normalized conditional-clock affinity `a_beta(w)` in CL3a. Thus unchanged classification error does not license a zero entropy-reserve price.

If the comparison law must make the sign fair conditional on T, and may optimize its T marginal, direct minimization of reverse KL gives

`min D(Q||P)=-log E_ev sqrt(1-B^2)`.

Indeed write `Q(s,dt)=q(dt)/2`, expand the KL, and minimize over q; its minimizer is proportional to `sqrt(1-B^2)nu_ev`. Without T the corresponding cost is `-log sqrt(1-m^2)`. The extra price is precisely `-log a_beta(w)`, between 0 and `beta w`. This is only an isolated-face entropy identity, not a claim that lattice center bits are independent.

## CL3.2 — arbitrary common sources, all labels, no lost scalar

Consider two label choices h0,h1 on the same finite link space, differing by a deterministic set S of corrected face signs. Keep any fixed common nonnegative clock-independent density W(U), including endpoint factors, for which both partitions are finite and nonzero. Normalize the two original Wilson laws to `p_0(U),p_1(U)`. Their exact augmented laws have the **same original partition constants** because each heat mixture is exact.

Let `A_orig=int sqrt(p_0 p_1) dU`. Conditional clock independence at fixed U gives the exact sewn identity

`A_aug=int sqrt(p_0(U)p_1(U)) prod_{p in S} a_beta(|Re U_p|) dU`.  (CL3d)

Nonflipped faces contribute 1. The same formula holds when common external variables are retained and integrated with their original measure. Consequently

`exp(-beta |S|) A_orig <= A_aug <= A_orig`.  (CL3e)

The stronger lower integral retains `exp[-beta sum_{p in S}|Re U_p|]`. This is an exact all-common-source statement; there is no chessboard or untilted-law restriction here. Label-dependent source functions can also be disintegrated, but their own `sqrt(W_0 W_1)` must remain in the overlap integral and cannot be replaced by W.

CL3e is a finite lattice price range, **not** evidence that the upper end `beta|S|` is attained, and not a proof of divergence of the actual price. For a bare winding sheet `|S|~a^-2`, it offers no uniform free-exposure guarantee. A useful physical-scale affinity proof must either integrate the clocks internally or control the bridge-weighted product in CL3d. The positive augmentation has not itself manufactured class overlap.

## Checks and limits

Exact rational finite-bias checks verify the posterior and total-variation identities. Positive mixtures of three genuine S3 heat kernels verify the affinity and Bayes formulas numerically and exhibit a nonzero price. These mixtures are diagnostic analogues, not samples from the actual Hartman--Watson law. No HW density evaluation, production Wilson Monte Carlo, or physical normalization claim is made.
