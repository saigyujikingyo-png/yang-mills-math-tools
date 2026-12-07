# CL1 — actual-law long heat clocks have a local-stochastic envelope

Date: 2026-12-07. Frozen base: `7de8affd7c2d737a21c5365babd26f9e0e21b5d0`.
Status: PROVED-DRAFT conditional on the inherited ETD11 corrected-face joint-tail theorem and its geometry; no new physical mass-gap claim.

## Frozen law and obstacle

Use the actual untilted coordinate-subspace twist average of ETD11, on the admitted rectangular dyadic/site-reflection four-tori. Corrected plaquette traces are `W_p=(-1)^t(h)_p Re Tr U_p/2`. Keep the actual partition-weighted label law. In the ETD17 exact positive augmentation, given all original links and labels the auxiliary clocks are independent, with posterior

`pi_beta(dt|g)=H_t(g) nu_beta(dt)/f_beta(g)`.

Here `f_beta(g)=exp(beta Re g)/Z4(beta)`, `Z4=2 I1(beta)/beta`; heat time has the **unit S3, Delta/2** convention, multiplier `exp(-(d^2-1)t/2)`. It is not physical time.

Attack: could long clocks alone form a useful bare-scale erased/weak-face network? Obstacle: their prior is not their actual marginal. ETD17 R9 gives conditional moments but no specified-face tail. After the trigger, read Alonso-Oran et al., Theorem 1 and its maximum-principle proof; Dennis--Kitaev--Landahl--Preskill, Sec. V, equations (54)--(56). Transfer only radial ordering and a union over connected supports; do not import an independent-noise threshold.

## CL1.1 — posterior long-clock bound

For a representative `g` with `w=Re g>=0`, put

`B_t(g)=(H_t(g)-H_t(-g))/(H_t(g)+H_t(-g))`,

and let `nu_ev` be the probability proportional to `[H_t(g)+H_t(-g)]nu_beta(dt)`. Radial monotonicity gives `0<=B_t<=1`. The exact Wilson heat mixture gives `m=E_ev B_t=tanh(beta w)`. The actual corrected-positive posterior has density `(1+B_t)/(1+m)` relative to `nu_ev`. Therefore

`E_+ B_t=(m+E_ev B_t^2)/(1+m)>=m`.

Define `R(s)=sup_g |H_s(g)-H_s(-g)|/(H_s(g)+H_s(-g))<1`. Positivity and compactness give strictness for fixed `s>0`. Positivity of convolution proves `R(s+t)<=R(s)` by convolving `|H_s-H_s(-.)|<=R(s)[H_s+H_s(-.)]`. Consequently

`P(T>=s | corrected g) <= (1-tanh(beta w))/(1-R(s))`.

In particular, on `W_p>1-delta`, `0<delta<1`, this is bounded by

`u_beta(delta,s)=min(1, 2 exp[-2 beta(1-delta)]/(1-R(s)))`.

This conditional inequality is unchanged by any clock-independent nonnegative source once the full original configuration is fixed.

## CL1.2 — actual specified-set theorem

The inherited ETD11 theorem, in precisely the law stated above, is

`P(1-W_p>=delta for all p in A)<=p_beta(delta)^|A|`,

`p_beta(delta)=min(1,exp[-beta delta/4+C_beta])`,

`C_beta=48+4 log(6pi)+6 log beta+log64`, `beta>=1`.

For every deterministic face set `S`,

`P(T_p>=s for every p in S) <= min(1,p_beta(delta)+u_beta(delta,s))^|S|`.  (CL1)

Proof: condition on original links/labels. Conditional clock independence bounds the product of long-clock probabilities by `prod_{p in S}(1_bad(p)+u)`. Expand this product and use the specified-set tail for each chosen bad-face subset. The binomial sum is `(p+u)^|S|`. No unconditional clock independence or FKG is used.

At fixed `s>0`, choose `delta=8/9`. An unclipped upper bound is

`q_beta(s) <= [exp(C_beta)+2/(1-R(s))] exp(-2 beta/9)`.

Thus long-clock faces are locally stochastic with a rate tending to zero, even though the actual clocks are correlated.

## CL1.3 — connected-support consequence and scope

Join distinct plaquettes when they share a link. Maximum degree is at most 20: each of four links belongs to at most six plaquettes. There are at most `80^(k-1)` connected `k`-vertex sets containing a specified root, by a deterministic rooted spanning tree, ordered-tree count and neighbor labels. A component of size at least `k` contains a connected set of size exactly `k`. Therefore

`P(max long-clock component size>=k) <= min(1,P_faces 80^(k-1) q_beta^k)`.

On fixed physical periods, `P_faces=O(a^-4)` and the stipulated tuning `beta=(b+o(1))log(1/a)`, `b=11/(3pi^2)`, any fixed integer `k>18/b` suffices; `k=50` is one choice. Hence these components have physical diameter `O(k a)` with probability tending to one.

This is an obstruction to a **long-single-face-clock percolation argument**, not a proof against collective integration, short-clock accumulation after legal integration, confinement, or the mass gap. It gives no practical moderate-beta threshold: `C_beta` is very large. It does not imply that every clock is short with high probability.

For an arbitrary positive source `W`, only the conditional statement is automatic. If `0<E W<infinity` and `W in L^r`, `r>1`, the unconditional transfer is the paid Holder bound

`P_W(A) <= (||W||_r/E W) P(A)^(1-1/r)`.

No uniform source cost is claimed. No boundary-conditioned or fixed nonzero static-label version of ETD11 is silently used.
