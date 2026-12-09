# SM5 — occupied 21-face loops with uniform conditional source moments

Status: PROVED-DRAFT under the displayed original mean-energy hypothesis.
Finite-block source theorem in EACH fixed class; pooling and the
source-biased exterior remain separate, by SM3.

## Trigger and exact block

The open SM4 domino cannot carry a complete plaquette source. Integrate
the four oriented boundary links of ONE original plaquette on periods>=4.
Exactly21 original faces are affected: one central quartic face and20
distinct external faces each containing one selected link. This geometry
was independently checked with the joint_block stream.

Read Luescher–Weisz, hep-lat/0108014v1, Section3.1 equations3.1–3.5
(non-Abelian tensor multiplication) and Sections3.2–3.3 (normalized
boundary-fixed sublattice law). Its Section3.4 expected confinement is
not imported as a theorem. Retain all20 external staple terms:
\[
 S(u)=s\beta\operatorname{Re}(u_1u_2u_3u_4)
       +\sum_{i=1}^4a_i\cdot u_i,\quad s=\pm1,\quad|a_i|\le5\beta.
 \tag{SM5.1}
\]
Fix 0<sigma<1 and assume |a_i|>=(4+sigma)beta for all i.

## Simultaneous frame and quartic remainder

Let c_i(u_-i) be the quaternion gradient of the central face in u_i,
including s beta; its norm is beta. The simultaneous map
u_i -> normalized(a_i+c_i(u_-i)) contracts the maximum Euclidean metric
by3/(3+sigma)<1. Product telescoping bounds changes of c_i by beta times
the sum of the other three distances. The normalization derivative on
a_i+beta(unit ball) is bounded by1/(|a_i|-beta).

At the unique fixed point u*, let
H_i=a_i+c_i(u*_-i)=h_i u_i*, with h_i>=(3+sigma)beta.
Set delta_i=1-u_i dot u_i*. Multiaffine Taylor expansion on the product
of unit balls yields
\[
 S-S_*=-\sum_i h_i\delta_i+\Delta,\qquad
 |\Delta|\le\beta\sum_{i<j}|u_i-u_i^*||u_j-u_j^*|
          \le3\beta\sum_i\delta_i. \tag{SM5.2}
\]
Each off-diagonal second derivative of the central real quaternion
product has norm<=1 on these balls. Taylor's integral remainder includes
all cubic/quartic changes, without assuming commutativity. Thus u* is
also the unique global maximum, with deficit>=sigma beta sum delta_i.

## Paid comparison and complete finite sources

Put R_sigma=(6+sigma)/sigma and C_sigma=R_sigma^6.
Let q_- and q_+ be products of the four exact vMF laws with directions
u_i* and strengths h_i-3beta and h_i+3beta. SM4's exact radial-normalizer
argument gives
\[
 C_\sigma^{-1}q_+\le p_{s,z}\le C_\sigma q_-. \tag{SM5.3}
\]
For beta>=1/sigma the weaker strengths are all>=1. If the coordinate
degrees of F are L_i, define
\[
 \alpha_{\sigma,L}=R_\sigma^{-2\sum_iL_i}\prod_i(m_{L_i}/M_{L_i}),
 \quad
 {\cal K}_{\sigma,L,p}
 =C_\sigma^{p+1}\alpha_{\sigma,L}^{-p}\prod_iK_{L_i,p}.
\]
Zero-degree ratios are1. The exact rescaled coefficient comparison gives
E_(q_+)|F|^2>=alpha E_(q_-)|F|^2, so
\[
 \boxed{E_{s,z}|F|^{2p}\le{\cal K}_{\sigma,L,p}
                            (E_{s,z}|F|^2)^p.} \tag{SM5.4}
\]
The constant is independent of beta, exterior directions and s. It
covers the whole finite polynomial space, the loop trace and all
interference, with four links integrated JOINTLY. It does not equate the
two class source normalizations. The source1-Re(u1u2u3u4) has degree1 in
each coordinate. Matrix/Hilbert extensions follow as in SM1–SM2.

## Actual source-free occupation, no reflection positivity

Assume the original positive common Wilson law has
E delta_p<=C_E/beta for each corrected deficit delta_p=1-Re(z_p U_p),
with the actual prior and finite-size hypotheses of ETD30B's mean-energy
theorem. For each actual selected link,
\[
 |a_i|/\beta\ge u_i\cdot a_i/\beta
              =5-\sum_{p\in{\cal E}_i}\delta_p ,
\]
where E_i is its five external faces. Failure of the strong-field
condition implies sum of the20 external deficits>1-sigma. Therefore
\[
 \boxed{\Pr\{\min_i|a_i|<(4+\sigma)\beta\}
       \le\frac{20C_E}{\beta(1-\sigma)}.} \tag{SM5.5}
\]
The left event depends only on the class-retaining exterior. Its failure
implies the deficit event for EVERY internal completion, so original
expectation proves the marginal bound. No independence, RP or assumed
typical frozen frame enters. For n such blocks, even overlapping,
P(at least gamma n failures)<=20C_E/[gamma beta(1-sigma)] by linearity
and Markov. This is occupation, not independent sampling.

## Source-interface limit

On good exteriors an internal event E has finite-source weighted
probability at most Kcal^(1/p)P(E|s,z)^(1-1/p).
After averaging, retain the actual source matrix G(s,z) and its posterior
class weights as in SM2. The source-free bad-exterior probability in
SM5.5 alone does not control its source Gram mass; SM3 blocks that
inference. Growing degrees/large constants still need payment.

The joint_block stream separately establishes center locking of fully
integrated loops. Uniform source moments do not imply center balance,
physical-message contraction, or a mass gap.
