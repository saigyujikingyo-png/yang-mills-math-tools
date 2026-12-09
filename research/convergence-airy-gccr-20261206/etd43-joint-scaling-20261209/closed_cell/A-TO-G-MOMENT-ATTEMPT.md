# Higher curvature moments: inherited A-window input and the remaining G transfer

2026-12-09. **Zero new event** for this audit and unsuccessful extension.
The exact positive kinetic bridge is a separate paid return in
[POSITIVE-KINETIC-BRIDGE.md](POSITIVE-KINETIC-BRIDGE.md).

## A-window moments already paid by SD5

Read the full inherited file
`etd37-physical-compression-20261209/source_dynamics/SD5-LOCAL-JOINT-PHYSICAL-OCCUPATION.md`
and ETD39 R1. In SD5's original untwisted dyadic spatial geometry, with
periods at least8, a shifted ell=4 block contains any given original
plaquette p. Writing D=1-W_p, the block deficit dominates D and SD5 gives

`||E_theta exp(beta D/2) E_theta|| <= theta^-1 exp(64 K0)`.

Consequently for every fixed positive integer k,

`||E_theta D^k E_theta|| <= theta^-1 exp(64 K0) k! (2/beta)^k`.

This follows directly from x^k<=k! exp(x). It is inherited, not an OPEN
A-window input and not a new theorem. Its original reflection-positivity
and closing-tree/free-energy hypotheses remain attached.

## A precise failed finite-band extension of ETD39

Use V=K^(1/2)M, psi=V A^(-1/2)f for a unit f in E_theta, g=A^(-1/2)f and
h=Mg. For B=D^3, both g and Ag are in E_theta, and

`Re <h,B K h> = Re <g,B A g>
 <= 48 exp(64 K0) theta^(-3/2) beta^(-3)`.

This term has the desired scale. The exact correction is

`<psi,B psi> - Re <h,B K h>
 = -sum_(r,s) [cosh((log k_r-log k_s)/2)-1] <psi_r,B psi_s>`,

where k_r is the product of c_(r_e) over the four distinct original
edges of p. The formula holds first on complete finite representation
approximants; the bounds below justify absolute passage to the limit.

Multiplication by D^3 shifts each edge highest weight by at most3, giving
at most7^4 neighbors, and ||D^3||<=8. For X_r=max_e r_e+5, the inherited
Bessel ratio bound gives, for any connected r,s,

`t=|log k_r-log k_s|/2 <= 6 log(1+2 X_r/beta)`

and therefore

`cosh(t)-1 <= 72 (X_r/beta)^2 (1+2 X_r/beta)^6`.

The actual kinetic label tail yields
`E_psi X_r^j <= C_j theta^-1 beta^(j/2)` for fixed j<=8. Summing the
finite neighbors after 2ab<=a^2+b^2 pays the correction only at
`C theta^-1/beta`. This loses two powers of beta for D^3. It is no
improvement over the inherited first moment and the elementary D^3<=4D.
Increasing the finite representation band or repeating the same absolute
block estimate cannot supply the missing curvature cancellation.

## Exact missing estimate

A useful next target is a weighted version of the actual correction for
B=D^k, k=2,3, of the form

`|Correction_k(psi)| <= (C_(k,theta)/beta) <psi,D^(k-1)psi>
                       + C_(k,theta) beta^(-k)`

uniformly on unit vectors of the actual F_theta window, with no volume
cost. Together with the displayed A-window moment it would recurse to
the desired second and third G moments. The formal differential sizes
|grad D^k|<=C_k D^(k-1/2) and |Hess D^k|<=C_k D^(k-1) suggest a route,
but they do not by themselves bound the nonlocal function of the electric
Casimir. The required mixed position/representation estimate is not proved.

KB1 now gives a positive actual Q-coordinate bridge, but its conditional
law includes Omega_G. Jensen under that bridge retains this unknown
source tilt. Positivity alone therefore does not upgrade SD5 to the G
window. No third-moment G theorem or physical source-variance lower bound
is claimed in this continuation.
