# L2 — actual coupled-block action barriers for all physical low-energy sources

**Status: PROVED-DRAFT.** Contract: [CONTRACT.md](CONTRACT.md).

## Distinct obstacle

The conditional excess of one link can be zero although a simultaneous
change of several links improves the magnetic action. Replacing a coupled
block by independent heatbaths removes its mixed plaquettes. The old TW4
collective-sheet instability already excludes that inference, and is not
counted again. Here every original affected spatial face is retained in
the block conditional. The task is an actual physical-source probability
estimate on that nonlinear conditional, not a new stationary example.

The returned mechanism combines a uniform cap lower bound at an actual
block maximizer with a fully priced growing-degree source coercivity.
The squared-basis evaluation mechanism was reread in Cohen--Migliorati,
*Optimal weighted least-squares methods*, Section2.2, equations(2.6)--(2.7).
We keep the original measure; the paper's designed sampling measure and
random-sample guarantee are not used. The conditional coercivity proof
in APO20 SP2/SP3 is inherited; its large-degree constant is bounded below
explicitly here rather than treated as a constant independent of degree.

## Exact block and uniform conditional barrier

Let S be any set of b>=1 original spatial links, without a private-link
assumption. Count each affected face once and put

\[
 F_S(u;z)=\sum_{p:p\cap S\ne\varnothing}W_p(u,z),\quad
 F_S^*(z)=\max_{v\in SU(2)^S}F_S(v;z),\quad
 B_{S,d}=\{F_S^*(z)-F_S(u;z)\ge d\}.
\]

This event is gauge invariant, since simultaneous gauge transformation
maps each conditional maximization domain bijectively. No link, plaquette,
static sign or exterior factor is deleted. Its reference conditional is
exactly `exp(beta F_S) Haar^S/Z_S(z)`.

For beta>=1, with `c_H=8/(3 pi^3)`, one has for every exterior

\[
 \mu_z(B_{S,d})\le p_{b,d}(\beta):=
 \min\{1,e\,c_H^{-b}(4\beta b)^{3b}e^{-\beta d}\}.
 \tag{L2.1}
\]

Indeed take any maximizer, whose existence follows by compactness. A
normalized trace of a plaquette is 1-Lipschitz in each incident quaternion
geodesic distance. Each spatial link belongs to four faces, so on the
product of balls of radius `rho=1/(4 beta b)`, the exponent loses at most1.
Each Haar ball has mass at least `c_H rho^3`, by
`sin t>=2t/pi` on `[0,pi/2]`. Thus
`Z_S>=exp(beta F_S^*-1)c_H^b(4 beta b)^(-3b)`.
The numerator of the bad event is at most `exp(beta(F_S^*-d))`.
This proves(L2.1), uniformly including frustrated exteriors.

## Explicit degree cost

Write

\[
 d_J^{\rm mon}={(J+1)(J+2)(2J+3)\over6},\qquad
 B_J=\max\{e^2,8e\sqrt{2/\pi}(J+1)^2[6(J+1)]^{2J}\},
\]
\[
 R_{J,\beta}=d_J^{\rm mon} B_J(1+4\beta)^{2J}.
\]

For every polynomial section with degree<=J in each of the b links,
including all interfering coefficients,

\[
 {|g(u)|^2\over E_{\mu_z}|g|^2}\le R_{J,\beta}^{b}.
 \tag{L2.2}
\]

Here is the additional quantitative check of the inherited c_J. For
`C_(n,alpha)[i,j]=1/(i+j+alpha+1)`, `n=J-ell`, `alpha=ell+1/2`,
the Cauchy inverse diagonal is

\[
 (C^{-1})_{ii}=(2i+\alpha+1)
 \prod_{k\ne i}\left({i+k+\alpha+1\over i-k}\right)^2.
\]

Every numerator is at most `3(J+1)` and the nonzero integer denominators
have absolute value at least1. Consequently
`tr(C^-1)<=3(J+1)^2[3(J+1)]^(2J)`.
Also `U_n=sum_(j=0)^n 2^(2j+1)/(2j+1)<= (8/3)4^J`.
The shrinking-cap proof of SP2 therefore gives `c_J>=1/B_J` for all
J>=0 (using a deliberately weaker constant also for J=0,1).
Iterating the original one-link conditional positive forms as in SP3,
and using the Haar reproducing diagonal `d_J^mon`, proves(L2.2).
In particular `log R=O(J log(J+1)+J log(1+beta)+log(J+1))`.
No constant exponential in J squared has been hidden.

## Theorem L2.1: complete physical-source exclusion

Let

\[
 \varepsilon={b\over\theta}\,2^{3/2-\Phi_\beta(J+1)},\qquad
 q=\min\{1,R_{J,\beta}^{b}p_{b,d}(\beta)\}.
\]

Then

\[
 \boxed{\|1_{B_{S,d}}E_\theta\|^2
 \le\min\{1,[\varepsilon+(1+\varepsilon)\sqrt q]^2\}.}
 \tag{L2.3}
\]

Proof: use the full joint kinetic projection with n_e<=J for every e in S.
The positive diagonal union inequality gives
`||A-A_keep||/lambda0<=b 2^(3/2-Phi(J+1))`, without independence.
As in L1, `f_keep=A_keep A^-1 f=M g_keep` is a genuine approximation in
the original physical Haar norm. Condition its squared norm on the entire
exterior; apply(L2.2) and(L2.1) before integrating that same exterior.
This proves `||1_B f_keep||^2<=q||f_keep||^2`. The final triangle bound is
the same norm argument as in L1. All mixed block faces and all source
coefficients remain. QED.

For fixed b,d>0 and `log(1/theta)=o(beta/log^2 beta)`, choose
`J=floor(c beta/(b log(beta+2)))`, `0<c<d/8`. Then the conditional-source
error is `exp[-beta(d-4c+o(1))]`, while the spectral amplitude error is
`exp[-(log2)c^2 beta/(4b^2 log^2 beta)(1+o(1))]` up to fixed factors.
Both vanish. The explicit finite formula, not this fixed-b asymptotic,
must be used for a growing physical block.

## Remaining obstacle

This controls configurations whose **actual conditional action can be
improved by d inside S**. It does not assert that every curved or
topologically nontrivial configuration has such a bounded-size improving
block. Nor does it control a signed boundary message after that block is
integrated. The maximizer can depend on the retained exterior; its action
value is used only as an exact conditional comparison, not as a chosen
vacuum or an approximation to the full law.
