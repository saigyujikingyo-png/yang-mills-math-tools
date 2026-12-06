# P0 addendum: antipodal valleys do not remove the collar loss

2026-12-06. Focused answer to Neon's fourth-round antipodal question.
Reviewed NEON-III-CENTER-BALANCE.md section 3c and the existing independent
review in sector-weight-20261206/UPSTREAM-ODD-LOCALIZATION-REVIEW.md section 3.

**Conclusion:** no repair to the stated collar estimate is required.
The proof already uses an exact tilted-Haar law on the whole S^3, uniform
in the tilt direction and projection plane. It does not approximate the
identity cap alone, so the a_1 or a_0 near -1 valleys are included.

## 1. Exact antipodal symmetry

For a unit tilt direction x, let

    d mu_x(y)=exp(beta x.y) dHaar(y)/Z_4(beta).

For any fixed two-plane E, the tube
T_h={|Pi_E y|<=h} is invariant under y->-y. Haar invariance therefore gives

    mu_(-x)(T_h)=mu_x(T_h).

This holds for every direction x, not only x=+/-1. In particular the
probability near the identity tilt and the antipodal tilt is exactly
the same. The magnetic squared cross-products are also invariant under
the independent center change u_1->-u_1 or u_0->-u_0.

## 2. The projection bound has no omitted pole or valley

Split R^4=E plus E-perpendicular, each of dimension two, and write the
field beta x=(a,b). Thus |a|^2+|b|^2=beta^2. Haar projection to E is
uniform on the unit disk, and integrating the complementary circle gives
the exact projected density

    f_x,E(z)=exp(a.z) I_0(|b| sqrt(1-|z|^2))
                         / [pi Z_4(beta)].

The appearance of |b|, rather than one signed component of b, explicitly
includes the two scalar poles. For all beta>=1, the elementary global
bounds are

    Z_4(beta)>=exp(beta-1/2)/[24(1+beta)^(3/2)],
    I_0(s)<=2 exp(s)/sqrt(1+s),  s>=0.

The first bound uses a spherical cap centered on the ACTUAL tilt
direction, with radius (1+beta)^(-1/2). On that cap,
beta cos(theta)>=beta-1/2 and normalized cap mass is at least
(1+beta)^(-3/2)/24. It is invariant under moving the tilt to the antipode.

For |z|<=1/4 there are two cases, covering every direction:

- If |b|>=beta/2, then |b| sqrt(1-|z|^2)>=beta/4 and
  a.z+|b|sqrt(1-|z|^2)<=beta. Hence
  pi f_x,E(z)<=96 exp(1/2)(1+beta)<200(1+beta).
- If |b|<beta/2, the combined exponent is at most 3 beta/4.
  Using I_0(s)<=exp(s) and
  sqrt(1+beta) exp(-beta/4)<=2 gives the still smaller bound
  pi f_x,E(z)<=48 exp(1/2)(1+beta)<200(1+beta).

Integrating the disk of radius h gives the same uniform estimate as in
the existing proof:

    mu_x(|Pi_E y|<=h)<=200(1+beta)h^2,  h<=1/4.

No local Euclidean harmonic-oscillator approximation is used here.

## 3. The same delta follows at either pole

In the collar B={|a_3|<=3/4}, |u_3|>=1/2. Fix x and y_3 and choose
the imaginary two-plane E perpendicular to u_3. Under the product electric
kernel, y_1 is still tilted Haar with an arbitrary unit direction x_1;
the bound above is uniform in both x_1 and this y_3-dependent plane.

Set h=1/[20 sqrt(1+beta)]. The probability outside the tube is at least
1/2. There

    beta |u_1 cross u_3|^2
       >= beta h^2/4
       >=1/3200.

The other magnetic terms are nonnegative and may be discarded in this
upper estimate. Therefore, regardless of the direction or antipodal
concentration of the other link,

    E[M(y) | x,y_3 in B] <=1-delta,
    delta=(1-exp(-1/3200))/2>0.

For the exact A=M K M, M(x)<=1. Integration and the symmetric Schur
row/column estimate consequently give

    ||1_B A 1_B||<=1-delta.

The a_0 near -1 valley cannot undo the loss because this estimate only
needs the u_1 cross u_3 factor; all remaining magnetic factors are <=1.
The a_1 near -1 valley is already covered by the exact uniform projection
bound and antipodal symmetry.

This focused review neither supplies a useful numerical beta_0 nor
changes the scope of the earlier untruncated one-vertex theorem. It
answers the antipodal-uniformity objection without additional tests.
