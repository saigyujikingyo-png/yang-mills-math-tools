# HS3 — Odd side fields inject center bias despite filter stability

2026-12-07. Same frozen baseline. Gate P1-POSITIVE-HEAT-NETWORK. **PROVED-DRAFT**, with a separate exact finite all-mode calibration. Physical typicality and the mass gap remain **OPEN**.

## Trigger and primary reading

HS2 retains arbitrary even site potentials, but original transverse Wilson faces in a thin private chain produce odd linear fields. Importing normalized filter stability would hide the center scalar. Before searching we recorded HS3-TRIGGER.json. We then read Le Gland–Oudjane, *Stability and uniform approximation of nonlinear filters using the Hilbert metric and application to particle filters*, Ann. Appl. Probab. 14 (2004), 144–187, DOI 10.1214/aoap/1075828050: §2 equations (2)–(3), §3 definition 3.2, Proposition 3.9 and its proof, and §4 Theorem 4.1. Publisher access returned a service wall; the published primary PDF was read through SciSpace's mirror. The operation extracted is to separate positive likelihood multiplication, transition contraction, and normalization. The paper controls normalized filter dependence on initial data; it does not equate that with a twisted partition ratio.

## 1. An exact odds-injection budget

For a nonzero positive function f on SU2 define its center defect

    p(f)=ess sup_g |f(g)-f(-g)|/[f(g)+f(-g)] in [0,1].

For a positive potential V, let

    eta(V)=ess sup_g |V(g)-V(-g)|/[V(g)+V(-g)].

Let f=e+o and V=A+B be the even/odd decompositions. Pointwise, if t=o/e and s=B/A, then

    (Vf)^odd/(Vf)^even = (t+s)/(1+ts).

The denominator is positive. Monotonicity on the square |t|<=p, |s|<=eta gives

    p(Vf) <= (p(f)+eta(V))/(1+p(f)eta(V)).               (HS3.1)

For a positive simultaneously center-equivariant kernel K, with q=ess sup |K(g,h)-K(g,-h)|/[K(g,h)+K(g,-h)], the HS2 order-interval proof yields p(Kf)<=q p(f). Therefore, in the explicitly ordered chain

    f_i=K_i(V_(i-1) f_(i-1)),
    p_i <= q_i (p_(i-1)+eta_(i-1))/(1+p_(i-1)eta_(i-1)). (HS3.2)

This holds without normalizing f_i. Multiplying by its normalizer would not change p_i, but that scalar must still be carried for any class-mass computation. A weaker transparent bound is

    p_n <= min{1, p_0 product_(i=1..n)q_i
                    +sum_(j=0..n-1) eta_j product_(i=j+1..n)q_i}. (HS3.3)

This localizes the extra bill: even potentials cost zero; odd insertions are attenuated only by the remaining buffer. It is an operator estimate for an explicitly defined propagated profile. It is not automatically a global torus class inequality; the twist must really be an endpoint antipodal change of this profile with a common remaining source.

For an actual Wilson side field V(g)=V_even(g) exp(h·g),

    eta(V)=tanh |h|.

Thus the transverse field enters as an additive log-odds injection |h|, not as an innocuous even background. The exact rational checker tests the nonlinear recurrence, not just its weaker triangle bound.

## 2. Original four-dimensional conditional chain: a strict no-go

Take a direction-3 ring of private direction-2 links g_z=U_2(x_0,x_1,x_2,z) on a four-dimensional periodic lattice with transverse periods at least 3. Freeze every other link to I. Each private link belongs to two 23 plaquettes coupling it to its chain neighbors and four 20/21 plaquettes with one private link. The conditional original Wilson weight is exactly

    product_z exp[beta Re(g_z^-1 g_(z+1))] exp[4 beta Re g_z].

A sign on one 23 plaquette replaces that bond by exp[-beta Re(g_z^-1 g_(z+1))]. If it is part of a complete global twist sheet, the remaining frozen marked plaquettes supply a label-dependent exterior scalar C_m(R). That scalar remains outside this conditional chain and is not dropped. The following statement concerns the private integral that a proposed heat-sewing rule would have to handle. It asserts no frequency of this coherent retained boundary, and no conclusion about the unconditioned physical class law.

Use normalized bond f_r(g)=exp(r Re g)/Z4(r), r=beta, and V(g)=exp(h Re g), h=4 beta. On L2(SU2), let K be convolution by f_r and let C f(g)=f(-g). Define

    T=V^(1/2) K V^(1/2),
    T_tw=V^(1/2) K C V^(1/2).

Both have strictly positive pointwise kernels; T is a positive trace-class self-adjoint operator. All representations are kept: K has eigenvalues c_d(r)=I_d(r)/I_1(r)>0, multiplicity d^2, and C has eigenvalue (-1)^(d-1). Let lambda_0>0 and v>0 be T's simple leading eigenpair, normalized ||v||_2=1. Positivity improving compactness supplies simplicity; the Wilson character series makes trace-class and injectivity explicit.

For a ring of n bonds,

    Z_0(n)=Tr(T^n),  Z_1(n)=Tr(T^(n-1) T_tw),
    Z_1(n)/Z_0(n) -> a(r,h)=<v,T_tw v>/lambda_0.          (HS3.4)

For every r,h>0,

    0<a(r,h)<1,  hence lim b_n=(1-a)/(1+a)>0.             (HS3.5)

Proof of the strict upper bound: set f=V^(1/2)v. Since K commutes with C,

    lambda_0-<v,T_tw v> = <f,K(1-C)f>
                         =2 <f_odd,K f_odd>.

All Wilson Fourier eigenvalues are strictly positive. It remains to prove f_odd is not zero. The eigenvalue equation is lambda_0 f=V Kf. If f were even, Kf would be even and strictly positive, forcing V(g)=V(-g) almost everywhere. This contradicts h>0. Strict positivity of the pointwise T_tw kernel gives a>0. Trace asymptotics follow from the simple leading eigenvalue and trace class. No finite-spin cutoff is involved. □

The same proof gives a useful **relative Gram target**, not merely a counterexample:

    lim_(n->infinity) b_n
      = <f_odd,K f_odd>/<f_even,K f_even>.                (HS3.5a)

Every mode carries its actual Wilson eigenvalue c_d(r), and f=V^(1/2)v contains the true Perron/source carrier. A small odd L2 norm without these weights is not substituted. This exact quotient identifies the extra relative parity input needed after normalized filtering has converged.

This gives a new actual-Wilson conditional obstruction: even with W=1, thin-chain side staples cannot be ignored. A long positive chain forgets boundary initialization while retaining a strictly positive local twisted-mass defect. Normalized filtering theorems do not refute this; their conclusion omits precisely the scalar in (HS3.4). At each finite n the strict inequality is stable on a neighborhood of the frozen exterior. No lower bound on that neighborhood's probability is claimed.

## 3. Exact all-mode finite calibration with two local fields

To certify a numerical margin without pretending to solve the full four-dimensional Perron problem, use a separately labeled **full-SU2 Wilson micromodel**: a marked bond f_r((-1)^m u^-1 v), a complementary n-bond chain whose exact integral is k_n=f_r^(*n), and the same local factors exp[h Re u+h Re v]. A common global flip leaves the action invariant, so replacing these two factors together by cosh[h(Re u+Re v)] gives the identical partition values and a positive globally neutral source. This is not independent-Haar substitution: k_n is retained until its full-tail error is bounded.

As n grows,

    Z_m(infinity) / Z4(h)^2
      =sum_(d>=1) d^2 c_d(h)^2 c_d(r) (-1)^(m(d-1)),

because f_r and the complementary convolution are normalized. Restoring unnormalized Wilson bond factors multiplies both finite-sector masses by the same Z4(r)^(n+1). The bias is

    b_infinity(r,h)=sum_(d even) d^2 c_d(h)^2 c_d(r)
                    /sum_(d odd) d^2 c_d(h)^2 c_d(r)>0.   (HS3.6)

This follows from Peter–Weyl convolution and is an absolutely convergent all-representation identity. For r=h=1 the checker gives a rational interval around 0.05540173496754367, in particular b_infinity>0.0554.

The finite complement error is paid using

    ||k_n-1||_infinity <= delta_n=sum_(d>=2)d^2 c_d(r)^n.

Thus (1-delta_n) Z_m(infinity)<=Z_m(n)<=(1+delta_n)Z_m(infinity) for either sign, **including both positive local fields**. If b_infinity>delta_n,

    (b_infinity-delta_n)/(1-b_infinity delta_n)
       <= b_n <= (b_infinity+delta_n)/(1+b_infinity delta_n). (HS3.7)

The n=32, r=h=1 result is certified by rational Bessel series and an infinite d-tail. Specifically,

    I_d(1)=sum_(k>=0) [2^(-2k-d)/(k!(k+d)!)],
    c_d(1)<=B_d=(8/3) 2^(-d)/d!.

The geometric ratio of successive Bessel summands bounds each omitted k-tail. For the representation tail, consecutive terms d^2 B_d^3 have ratio 1/[8 d^2(d+1)], and consecutive d^2 B_d have ratio (d+1)/(2d^2). These are decreasing; their first omitted ratios bound the two infinite tails. Beyond d=20, B_d<1 also gives c_d^32<=B_d. Thus the retained 20 dimensions are not a spin truncation: every higher term is enclosed. The exact checker certifies delta_32 < 6.0272e-20 and b_32>0.0554. This micromodel is a calibration of the source/sidefield mechanism, not a statistical test of the actual four-dimensional law.

## 4. Repaired next gate

The source-preserving buffer route is now split into two explicit inputs: (i) source/twist covariance and a genuine chain or an alternative shared-link network, and (ii) actual odd-injection budget in (HS3.2), jointly integrated or controlled under its correct even/class measure. Center-even transverse tensors can remain arbitrarily large. Center-odd staples cannot be declared absent after a narrow-patch cut. Any proposed joint integration must include the outside marked scalar C_m(R), and retain the prescribed source family. This pins a smaller missing input than an arbitrary-W circuit bound or an absolute bound on every transverse interaction.

All parity/filter statements have Abelian analogues. They do not supply a non-Abelian phase separation, rare-mode control, reflection positivity, physical-time contraction, or the continuum limit. Physical P1/P2/P3 remain OPEN. This work contains three genuine ETD returns; internal checking and external-source retries add zero cycles. No external Fable/Codex session or Lean replay is claimed.
