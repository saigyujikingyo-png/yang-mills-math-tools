# GS5 — A positive polynomial cap needs an oscillation price

Status: **PROVED-DRAFT**. This is a conditional source-admission result.
The countercontrol denominator is not asserted to approximate the actual
Perron vector. Its purpose is to rule out a theorem based solely on degree
and positivity of a cap.

## 1. Exact comparison for complete conditional norms

Let nu and nu' be equivalent probability laws on a two-variable space,
with a<=dnu'/dnu<=b for0<a<=b<infinity. Both conditional operators use
their own marginals. Denote their centered maximal correlations by q_nu
and q_nu'. Then

\[
 \boxed{1-q_{\nu'}\ge(a/b)(1-q_\nu).}                   \tag{1}
\]

Here is a direct proof that pays the changed conditional kernels.
Variance has the variational formula Var_mu h=inf_c E_mu|h-c|²,
so a Var_nu h<=Var_nu' h<=b Var_nu h. Moreover,

\[
 1-q_\mu=\inf_{f,g}
 \frac{\operatorname{Var}_\mu[f(u)-g(v)]}
 {\operatorname{Var}_\mu f(u)+\operatorname{Var}_\mu g(v)}. \tag{2}
\]

The lower inequality in(2) is Cauchy–Schwarz with the definition of
maximal correlation; equality as an infimum follows by choosing
near-optimal correlation tests with equal variances and positive covariance.
Constants in either test are harmless. Apply the variance comparison to
the numerator and denominator separately, then take the infimum.
Equivalent laws have the same admissible L2 classes and nonzero variances,
so this proves(1) on the entire L2 space. For complex functions one may
use the usual phase choice or the equivalent real-operator norm.

Apply(1) to the exact actual Wilson source tilts nu=p^P and
nu'=p^(P/Q), where Q is real positive and0<m<=Q<=M. The respective
source normalizers cancel in a/b. Therefore

\[
 \boxed{1-q(p^{P/Q})\ge(m/M)^2[1-q(p^P)].}              \tag{3}
\]

In particular GS3 gives a complete rational-source reserve
(m/M)² kappa_L/8 for a numerator P of bidegree L at beta>=256(L+1).
A relative cap replacement Q/Omega in[1-delta,1+delta] has the separate
comparison price[(1-delta)/(1+delta)]² between its own observable law
and the true Perron-divided observable law. That relative estimate must
itself be proved; positivity of Q does not supply it.

## 2. Fixed-degree rational observables can already lock

In the coherent actual eleven-face Wilson law p_beta of GS1, put
x=u1, y=v1 and c=1/4. For epsilon>0 define

\[
 Q_\epsilon(x,y)=\epsilon+(x-y)^2+(x^2-c)^2,
 \qquad F_\epsilon=1/Q_\epsilon.                         \tag{4}
\]

The numerator has degree0 and the positive denominator has total degree4,
with epsilon<=Q_epsilon<=epsilon+5 on the whole product sphere.
Nevertheless at every fixed finite beta,

\[
 \boxed{q(p_\beta^{F_\epsilon})\ge1-C_\beta\epsilon
 \longrightarrow1\quad(\epsilon\downarrow0).}           \tag{5}
\]

To prove this on the original continuous law, integrate all the other
coordinates first. The true (x,y) marginal density is continuous and
strictly positive around both interior points(1/2,1/2),(-1/2,-1/2).
The map(x,y)->(x-y,x²-c) has nonzero determinant2x at each point.
In either such coordinate neighborhood the source normalizer is bounded
below by a positive beta-dependent constant times

\[
 \int_{|r|<r_0}\frac{dr_1dr_2}{(\epsilon+|r|^2)^2}
 =\pi\left(\epsilon^{-1}-(\epsilon+r_0^2)^{-1}\right).
\]

On the compact opposite-sign set xy<=0, Q0 has a strictly positive
minimum because its only zeros are the two displayed matching-sign
points. The unnormalized opposite-sign mass is therefore bounded
uniformly in epsilon. Division by the actual normalizer gives
p_beta^F(xy<0)<=C_beta epsilon. Simultaneous sign symmetry makes
the sign tests centered with variance one, proving(5).

Under GS1's toron exterior, replace x,y by the negatives of the two
initial-slice winding half traces. Formula(4) is then a genuine smooth
gauge-invariant source, neutral under every center flip since
Q_epsilon(-x,-y)=Q_epsilon(x,y). No singular source at epsilon=0 is
used, and the exterior is still a prescribed, Haar-null control.

## 3. Why this matters for physical polynomial admission

The actual physical transfer Hilbert space uses Haar wavefunctions psi.
The stationary Doob observable is psi/Omega, where Omega is the true
positive Perron vector. A polynomial approximation to psi therefore
does not by itself give a polynomial observable in the conditional law.
Even if a positive polynomial cap is used for Omega, a rational source
appears. Equations(3)–(5) show the missing admission datum explicitly:
one must pay the denominator's oscillation (or a stronger proven
structure of the true cap), in addition to numerator degree. An actual
Perron cap may have useful structure absent from(4); none is excluded.

## Primary proof inspected

Persi Diaconis and Laurent Saloff-Coste, *Comparison theorems for
reversible Markov chains*, Ann. Appl. Probab.3 (1993),696–730:
https://www2.stat.duke.edu/~scs/Courses/Stat376/Papers/ConvergeRates/ComparisonReversMC_DiaconisSalaffCoste_AAP1993.pdf .
Read section2A's variational eigenvalue comparison and the complete
Theorem2.1 form-comparison proof, including rendered original equations
on printed pp.698–699. The principle is to compare both the quadratic
form and its norm/variance measure. Above the form is the variance of
f(u)-g(v), which avoids pretending the two conditional kernels stay fixed.
The continuous rational-source control and its source-admission boundary
are derived here. No discrete exclusion-process result is transplanted
as a Wilson-law theorem.

Original Holley–Stroock MIT metadata were retrieved, but its PDF access
failed through the browser tool; no claim of reading that proof is made.
