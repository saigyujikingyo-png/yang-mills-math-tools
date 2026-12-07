# DS2 — Bounded cross-sector anchor and relative interval

DS1 leaves class masses free in continuous equations. Use the SAME
unnormalized densities w_0,w_1 on the SAME Haar base, including sources.
Let q=w_1/w_0 and

    h_0=q/(1+q),  h_1=1/(1+q),
    H=integral w_0 w_1/(w_0+w_1).

For positive common support, a_0=E_mu0 h_0=H/Z_0 and
a_1=E_mu1 h_1=H/Z_1, so

    Z_1/Z_0=a_0/a_1,
    b=(Z_0-Z_1)/(Z_0+Z_1)=(a_1-a_0)/(a_1+a_0).       (DS2.1)

This is the Bennett/Meng–Wong bridge identity, specialized to the original
class scalar. It is not presented as a newly discovered general identity.
Both observables lie in (0,1); no exponential likelihood is sampled alone.

## Theorem DS2.2 — a precise discrete anchor for DS1

On the augmented (m,U) space define the class jump generator

    (J F)(m,U)=h_m(U)[F(1-m,U)-F(m,U)].

The actual law pi=w_m dU/(Z_0+Z_1) is reversible, since
w_0 h_0=w_1 h_1 pointwise. Within the family pi_theta of DS1,
E_pi_theta J 1_(m=1)=theta a_0-(1-theta)a_1.
Requiring this SINGLE discrete stationarity equation fixes
theta=a_1/(a_0+a_1)=Z_0/(Z_0+Z_1).
Thus continuous score equations plus this genuine cross-sector anchor
remove the previously unconstrained label mass. The averages a_m are
still to be estimated/certified; the equation alone is not a numerical bound.

## Certified acceptance interval

If 0<l_m<=a_m<=u_m, monotonicity gives

    (l_1-u_0)/(l_1+u_0) <= b <= (u_1-l_0)/(u_1+l_0).    (DS2.3)

No independence of samples/variables is needed for this deterministic
implication. If rigorous relative intervals are a_m in c_m[1-d_m,1+d_m],
use those directly. Statistical confidence intervals require separate
mixing and coverage justification, not supplied here.

An auxiliary class jump process can have an order-one spectral gap while
b is arbitrarily close to one (a two-state heat-bath is a control).
DS2 uses its exact flux relation, not an auxiliary spectral-to-bias inference.

## Overlap remains a real cost

Bounded integrands do not bound a_0+a_1 away from zero. For equal-normalizer
Gaussians N(+-D/2,sigma^2),

    H <= (1/2) integral sqrt(p_0 p_1)
      = (1/2) exp[-D^2/(8 sigma^2)].

Here the actual b=0 but both anchor expectations vanish exponentially.
This control does not model Wilson; it proves that the bounded anchor
still needs overlap or a relative-residual certificate. At equal normalized
densities with unequal known scalar w_1=c w_0, h_0=c/(1+c), h_1=1/(1+c)
instead recover the nonzero actual bias exactly.

For a fixed Wilson sheet with common W, log q=-2 beta sum_sheet w_p.
The source cancels POINTWISE only in q, not from the measures mu_m.
Relocation using U->Psi U requires the actual Jacobian and W_1(Psi U);
do not omit these factors.

## Primary reading and next return

Bennett (1976), printed pp246–249, SecIIa Eqs2–4: switching potentials,
bounded acceptance averages, and overlap warning.
https://www2.stat.duke.edu/~scs/Courses/Stat376/Papers/NormConstants/FreeEnergy/BennettJCompPhys1976.pdf

Meng–Wong (1996), Sec2 pp834–835 Eqs2.1–2.3 and proof:
https://people.eecs.berkeley.edu/~jordan/sail/readings/archive/meng-wong.pdf

Evidence PROVED-DRAFT plus finite rational checks. Next: integrate real
private variables before applying the anchor; quantify exactly what
overlap is gained and which class normalization survives.
