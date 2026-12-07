# Actual-law integration: from six-face heat junctions to conditional handle channels

2026-12-07. This is the integration of HJ1–3, HH1–3, HS1–3 and CL1–3,
not an extra ETD cycle. All physical gates remain OPEN. Probability Haar
and the unit-S3 generator Delta/2 are used throughout.

Concurrent ETD18 arrived before publication and was preserved through
346b015. Its P1-HEAT-COLLISION-RELATIVE target is the live leading gate:
estimate the actual source-relative heat-collision cost against its true
class denominator. The handle-channel target below is a proposed
nonabelian adapter to it. The exact R8 intermediate density error and
its posterior-level repair are recorded separately in
[the concurrent join](CONCURRENT-ETD18-INTEGRATION.md).

## 1. Freeze the object before composing the estimates

An eligible class comparison has two unnormalized positive masses

\[
Z_m=\int K_m(R)\,\rho(dR),\qquad m=0,1,
\]

where K_m contains the actual private integrations, all internal sources,
clock laws, boundary values and class marks. The remaining measure rho is
the same positive base measure. A class-dependent exterior factor belongs
inside K_m, not in an implicitly changed probability law.

Define

\[
b(R)=\frac{K_0(R)-K_1(R)}{K_0(R)+K_1(R)},\quad
Q(dR)=\frac{K_0(R)+K_1(R)}{Z_0+Z_1}\rho(dR).
\]

Then b_global=E_Q b(R) exactly. Conditional bounds compose only under this
actual common tilt or another explicitly proved change of measure. A
normalized endpoint or filter law is not a substitute for K_m.

The inherited Hartman–Watson representation preserves the original
Wilson density and arbitrary fixed clock-independent sources. It does
not make adjacent plaquette holonomies independent. A four-dimensional
link has six face incidences; HJ1 integrates all six simultaneously.
Clock time is auxiliary group diffusion time, not physical Euclidean time.

## 2. HJ: the complete local integration and its relative bill

After converting left/right orientations by Haar isometries, a conditional
shared-link integral is

\[
K_\sigma[W;R]=\int_{\mathrm{SU}(2)}W(u,R)
 \prod_{i=1}^{6}H_{t_i}(u^{-1}\sigma_i v_i)\,du.
\]

HJ1 keeps its full invariant-space projector. HJ2 shows why no favorable
relative scalar follows just from positive t_i: for six coherent centers
and k flipped faces, equal time t gives

\[
\frac{K_{6,k}}{K_{6,0}}
\sim\frac{C_k}{t}
\exp\!\left[-\frac{\pi^2 k(6-k)}{12t}\right].
\]

The k=1 exponent is five times the exponent from the false H_(6t)
series replacement. This is a conditional countercontrol, not a bound
on how often coherent endpoints occur in the true exterior law.

HJ3 supplies the proper replacement. For positive w_i,

\[
\delta_w^2
=\min_{O\in O(4)}\sum_iw_i|Ov_i-\sigma_i v_i|^2
=2\sum_iw_i-2\left\|\sum_iw_i\sigma_i v_iv_i^T\right\|_* .
\]

A common orthogonal map is required for all six factors. The exact
zero-defect condition is orthogonality of the spans of the positive and
negative center labels. It is not merely a favorable single face.

With a heat log-gradient bound L_i, one may take

\[
C_O=\sum_iL_i\,d(Ov_i,\sigma_i v_i),\qquad
C_O\le\frac{\pi}{2}\sqrt{(\sum_iL_i)\delta_L^2},
\quad L_i\le\pi/t_i,
\]

and retain the internal-source ratio

\[
\Xi_O(R)=\frac{K_0[W_1\circ O;R]}{K_0[W_0;R]}.
\]

The resulting sandwich is

\[
e^{-C_O}\Xi_O\le\frac{K_\sigma[W_1;R]}{K_0[W_0;R]}
\le e^{C_O}\Xi_O.
\]

Only the specified common exterior or O-invariant source permits
Xi_O=1. For the global comparison the sufficient bound is

\[
|b_{\rm global}|
\le E_Q\tanh\!\left(\frac{C_O+|\log\Xi_O|}{2}\right).
\]

No uniform bound on this actual expectation is proved here. Applying
several local maps also requires a compatible joint change of variables:
one must not multiply conditional estimates whose endpoints or sources
were changed by earlier maps without accounting for those changes.

## 3. HH: a genuinely positive nonabelian relative-scalar mechanism

HH1 gives a genuine closed-surface heat reference:

\[
Z^{\Sigma}_m(T)=
\sum_{d\ge1}(-1)^{m(d-1)}d^{2-2g}e^{-(d^2-1)T/2}.
\]

Its genus entropy is absent in U(1), whose commutators are all one.
For a four-dimensional use, however, the exact decomposition is

\[
K_m^{4D}(R)=Z_m^{\rm ref}(R)M_m(R).
\]

M_m includes **every** remaining face, source, bridge conditional
expectation and exterior support of the global cocycle. A chosen surface
does not automatically realize an independently variable ambient twist,
nor does a product of surface handles follow from the four-dimensional
Haar measure after adding these weights.

HH2 and HH3 relax the free-Haar arm assumption in a carefully specified
reference prior. For independent A and B, A distributed by H_s and B by
a central probability mu, define

\[
q_d=\frac{E_\mu|\chi_d(B)|^2}{d^2},\quad
\Phi_{s,d}(X)=E_A[D_d(A)XD_d(A)^*].
\]

Clebsch–Gordan decomposition gives

\[
0\preceq\Phi_{s,d}-P_0
\preceq e^{-4s}(I-P_0),\quad
q_d\le u_d\le e^{-4s}+(1-e^{-4s})q_d,
\]

where E D_d([A,B])=u_d I_d. Centrality or an explicit scalar-matrix
condition is essential for the last statement and later scalar products.
Complete positivity alone is insufficient; the displayed
Hilbert–Schmidt operator sandwich is an additional property.

For B distributed by H_t,

\[
q_d\le K(t)/d^2,\quad
K(t)=\sum_{\ell\ge0}(2\ell+1)e^{-2\ell(\ell+1)t}.
\]

If K(t)<4, put rho=e^(-4s)+(1-e^(-4s))K(t)/4. For g independent handle
pairs in the **prior**, followed by the closed core heat factor, all
representation coefficients are nonnegative and

\[
0\le b_{\rm ref}\le \rho^g[H_T(I)-1].
\]

The core weight does not leave the handles independent in the final
normalized network law; the character calculation already integrates it.
At s=t=1, T=1/16, g=12, the exact all-tail checker proves

\[
b_{\rm ref}<1.714825\,10^{-5}<1/40000.
\]

This finite network is a valid positive reference in 24 SU(2) variables,
not a Wilson coarse lattice. In the abelian control every commutator is
one and this attenuation mechanism disappears.

## 4. The source-relative comparison needed to use that certificate

Let b_ref(R) be the reference bias and
Delta(R)=log[M_0(R)/M_1(R)]. Positivity gives the exact identity

\[
b_{\rm actual}(R)
=\tanh\!\left(\operatorname{atanh}b_{\rm ref}(R)
                    +\frac{\Delta(R)}2\right).
\]

For an event G under the **actual Q**, suppose
|b_ref|<=epsilon<1 and |Delta|<=d on G, with Q(G^c)<=eta. Then

\[
|b_{\rm global}|
\le\eta+(1-\eta)
\tanh\!\left(\operatorname{atanh}\epsilon+\frac d2\right).
\tag{A}
\]

This is a direct integration of the exact identity, not a new physical
input. It displays the actual price of the finite certificate. If one
uses the current twelve-handle upper bound and demands 1/40000 even with
eta=0, the allowed d is only about 1.57e-5. A rough O(1) side-weight
comparison does not suffice. Increasing the reference network size does
not remove the need to control the actual common-law exceptional mass
and the original side factors.

An alternative to pointwise comparison is to retain the true conditional
handle law and prove its complete representation/Gram estimate directly.
If the conditional pairs are not independent or their commutator matrix
means are not scalar, one must keep the resulting tensor/matrix chain.
A bound on a trace alone cannot be multiplied as if the matrices were
scalar. Root review gives an explicit noncentral d=3 counterexample.

## 5. HS: what source neutrality does and does not buy

HS1 defines a corrected source family before calculation. Its complement
estimate cannot be applied by replacing an already prescribed raw source.
The old raw-source value 11/86 and the corrected-source value 1/96 belong
to different families. Global neutrality alone did not protect the old
closed-current claim.

HS2 proves that a genuine private chain can retain arbitrarily strong
center-even potentials without paying their full oscillation. Internal
center integration leaves only the all-even and all-odd kernel words,
so a legal same-source patch gives a product of local parity contractions
under its exact common outer weight.

Actual frozen transverse Wilson faces also produce center-odd potentials.
If p is the propagated parity defect, eta the potential's parity defect,
and q the next kernel contraction, HS3 gives

\[
p_{\rm next}\le q\,\frac{p+\eta}{1+p\eta}.
\]

For V(g)=V_even(g) exp(h dot g), eta=tanh|h|. In the actual thin
conditional four-dimensional chain with all other links I, the four side
faces produce h=4 beta; that input cannot be omitted as a benign even
background.

With T=sqrt(V) K_beta sqrt(V), v its genuine Perron vector and
f=sqrt(V)v, the long-chain single marked-bond bias obeys

\[
\lim b_n=
\frac{\langle f_{\rm odd},K_\beta f_{\rm odd}\rangle}
     {\langle f_{\rm even},K_\beta f_{\rm even}\rangle}>0.
\tag{B}
\]

This is a new concrete relative Gram target for source-correct
integration. The strict positivity is a conditional obstruction, not a
claim of actual macroscopic occupation. For a full global twist its
remaining exterior scalar must still be multiplied in. A separate
two-local-field full-SU(2) micromodel has a certified finite n=32 bias
greater than .0554 despite a complementary convolution tail below
6.03e-20. Thus normalized mixing and full representation control alone
do not pay (B).

## 6. CL: do not obtain a coarse clock by free exposure

Under the inherited ETD11 untilted coordinate-H, admitted rectangular
dyadic/site-reflection common torus law, CL1 and CL2 prove that large
individual face clocks have a specified-set local-stochastic envelope.
At the stipulated fixed-volume logarithmic tuning, with probability
tending to one,

\[
\frac1{16\beta}\le T_p\le\frac{4\pi^2}{\beta}
\]

outside oversized-clock components of fewer than 64 plaquettes; their
physical diameters are O(a). Constants are loose and the theorem is
asymptotic, not a useful moderate-beta numerical threshold. Conditional
clock independence is used only after all original links and labels are
fixed. No unconditional independence is assumed.

Arbitrary sources need an explicit likelihood/Holder price for the
annealed bound. The original-label joint law is not automatically a bound
inside each class or at arbitrary fixed boundary conditions. Numerous
small exceptional components also cannot be deleted without charging
their relative partition weight.

Even revealing legal auxiliary clocks changes an affinity experiment.
CL3 gives for two actual class laws with a common clock-independent
source and a set S of changed plaquette signs,

\[
\mathcal A_{\rm aug}
=\int\sqrt{p_0p_1}\prod_{p\in S}a_\beta(|w_p|)\,dU,
\quad
e^{-\beta|S|}\mathcal A_{\rm orig}
\le\mathcal A_{\rm aug}\le\mathcal A_{\rm orig}.
\]

The exact conditional factor a_beta is in CL3. The worst-case lower
bound is not asserted to be attained, nor does it prove a divergence.
It says that a common prior clock does not give a common posterior for
free. Integrate clocks privately, or pay their actual bridge-weighted
factor.

The two-arm fundamental coefficient in HH3 makes the scale mismatch
explicit:

\[
1-u_2(s,t)=\frac34(1-e^{-4s})(1-e^{-4t})
         =12st+O(s^2t+st^2).
\]

Two times of order 1/beta therefore give only order beta^(-2)
attenuation in this reference coefficient. Neither the short-prefix
theorem nor CL's window supplies the order-one arm times used by the
finite positive certificate. This does not forbid legal collective
integration that builds a genuine coarse channel.

## 7. Next bounded task and acceptance criteria

The subordinate target **P1-PHYSICAL-HANDLE-CHANNEL** is OPEN:

1. Specify a real four-dimensional private subcomplex, its complete
   exterior variables, source family and ambient cocycle. Write its
   exact conditional positive integral before selecting loop variables.
2. Obtain either a legal conditional product/central channel structure,
   or a full tensor replacement retaining its noncentral correlations.
   Use HJ's six-face projector rather than series reduction.
3. Control the source-weighted channel/collision moments and relative
   side scalar under the actual common law. Formula (A), or an explicitly
   proved alternative, is the acceptance test.
4. If odd side fields persist, estimate the relative Gram quantity (B)
   after collective transverse integration. Do not replace it by
   normalized filter forgetting.
5. Keep U(1) as a structural control: its conjugation is trivial, but
   neither a bare O(4) matching criterion nor the general source algebra
   is by itself a nonabelian exclusion.

This task can produce the next meaningful adapter without presupposing
physical class balance. Even if it succeeds, fixed-physical-thickness
all-source/Perron or heat-trace control, spatial extension and continuum
phase matching remain separate P2/P3 obligations.
