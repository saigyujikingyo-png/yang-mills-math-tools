# CP3 — original coherent caps can defeat every short signed-power test

Status PROVED-DRAFT. This is a full-action original Wilson conditional,
not a typicality assertion and not the target magnetic-class channel.
The distinction from APO20's cancelling exterior is the retained caps.

Use exactly APO20 PG1's separated direction-2 open lines u_(j,t),
t=0,...,w, w>=2, M transverse centers at spacing4. Take untwisted flat
exterior U=I, rather than its engineered cancelling external staples.
Each internal site has four transverse staples; each endpoint has these
four plus the outside temporal staple. Every original affected face is
present. In quaternion coordinates n=(1,0,0,0), the exact conditional is

\[
 \exp\{\beta\sum_j[\sum_{t=0}^{w-1}u_{jt}\cdot u_{j,t+1}
       +4\sum_{t=1}^{w-1}n\cdot u_{jt}
       +5n\cdot(u_{j0}+u_{jw})]\}.\tag{CP3.1}
\]

Take the simultaneous-center quotient of the M endpoint variables at
each end, with section sign epsilon_t=sign(sum_j Re u_(j,t)). Ties have
measure zero. The actual signed conditional channel carries
eta=epsilon_0 epsilon_w. It uses the true projected joint law and its own
endpoint marginals. Endpoint-lift parity is not magnetic m.

Conditional on every nonendpoint private variable, the M left endpoint
links are independent exact Haar variables with fields
H_j=beta(5n+v_j), |v_j|=1. Every cap factor is retained. The fundamental
single-link integral from Bazavov–Berg–Heller hep-lat/0510108v2 §II,
equations(2)–(4),(9) at beta_adjoint=0, gives

\[
 E[e^{-4\beta n\cdot u_j}\mid\text{others}]
 =\frac{F_0(\beta|n+v_j|)}{F_0(\beta|5n+v_j|)}
 \le R_\beta:=F_0(2\beta)/F_0(4\beta)<1.\tag{CP3.2}
\]

The equality uses the actual normalized continuous Haar integral, not a
sphere discretization. The numerator radius is<=2beta and denominator
radius>=4beta; F0 is increasing. Markov's inequality and conditional
independence give P(epsilon_0=-1)<=R_beta^M, uniformly in all interior
spins and hence after their true integration. The same bound holds at
the right endpoint. Therefore

\[
 E\eta\ge1-4R_\beta^M,
 \quad\|T\|^2\ge(1-4R_\beta^M)_+^2.\tag{CP3.3}
\]

The full norm lower bound tests f=g=1 in the two actual quotient spaces.
There is no division by a rare endpoint or class probability. Since
F0(t)~sqrt(2/pi)e^t t^(-3/2), R_beta~2sqrt2 e^(-2beta).
The chain length w is unrestricted subject to the nonwrapping geometry;
the endpoint obstruction does not weaken merely by lengthening the interior.

## Every power retains this bad average

For B=T*T, mu=<1,B1>=||T1||²>=(Eeta)². Positivity of B and spectral
Jensen imply <1,B^k1>>=mu^k. Thus, writing CP1's h_k=1-|B^k|1,

\[
 \int h_kd\pi\le1-\mu^k
 \le8kR_\beta^M\quad\text{when }4R_\beta^M\le1.\tag{CP3.4}
\]

The second inequality uses mu>=(1-4R^M)² and Bernoulli. For any fixed
threshold theta>0, pi{h_k>=theta}<=8kR_beta^M/theta. Thus logarithmic
auxiliary depth cannot rescue this endpoint-lift diagnostic in a coherent
pinned conditional. The corresponding signed-power row quantile remains
small for bounded sources of substantial mass.

This is a boundary-record obstruction. It does not contradict CP2, whose
original side and cap fields were exactly cancelled. It also does not
say that the global magnetic sign or the physical neutral spectrum locks.
CP4 asks whether a covariant version of this pinning mechanism is present
on a high-probability actual exterior set, rather than only at flat U=I.
