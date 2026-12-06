# NDW: neutral temporal projection retains low-order Wilson cancellation

2026-12-06. New finite-lattice derivation, extending the ordinary-time
Wilson double-winding result at `d4aadd54d167b807e640f33cc89cb8f9bacc9f52`.
The projection is taken **before** the logarithm. All Haar measures are
probability measures. The result concerns exact Taylor coefficients at zero
coupling and finite-volume analytic germs; it is not a weak-coupling RG
estimate, a uniform complex zero-free theorem, or a mass-gap theorem.

## 1. Objects and the obstruction being repaired

Let `Lambda_N` be the cellular four-torus with periods
`(N0,N1,N2,N3)`, each at least two. Distinguish positive-direction parallel
links when a period equals two. Write `w_p=Tr(U_p)/2`. Let `t23` be the
standard spatial magnetic twist cocycle and `t0i`, `i=1,2,3`, the three
standard temporal twist cocycles. Use independent face couplings `g_p`:

\[
 Z_{k,m,N}(g)=\int dU\,
 \exp\!\left[\sum_p g_p(-1)^{m t_{23}(p)+\sum_i k_i t_{0i}(p)}w_p(U)\right].
\]

At theta zero the neutral electric sector is the uniform Fourier component
of the temporal twists:

\[
 \mathcal Z_{m,N}=2^{-3}\sum_{k\in\mathbb F_2^3} Z_{k,m,N},\qquad
 F^n_N=\log\mathcal Z_{0,N}-\log\mathcal Z_{1,N}.
\]

This normalization is the usual finite-volume electric-flux projection;
see de Forcrand--von Smekal, hep-lat/0107018v2, Eq. (5). The logarithms have
the branches `log Z(0)=0`. Define

\[
 V^n_N(g)=2F^n_N(g)-F^n_{2N}(\pi^*g),
 \qquad 2N=(2N_0,N_1,N_2,N_3).
\]

Only the face couplings and spatial magnetic cocycle are pulled back. The
temporal projection on the cover uses its own three **full-period** twist
cocycles. Pulling back a base temporal cocycle would give an even number of
stacks and the wrong temporal cohomology class.

Equivalently, include `k` as three uniform independent bits in the base
probability space and put

\[
 Y_p(U,k)=(-1)^{\sum_i k_i t_{0i}(p)}w_p(U).
\]

Then `mathcal Z_m` is the moment generating function of the `Y_p`, with the
spatial magnetic signs inserted. Its log coefficients are joint cumulants
under the **joint Haar-times-bits law**. Disjoint sets of links can be coupled
by the same `k`; ordinary geometric connectedness cannot simply be assumed.

## 2. Local removal lemma

For a face-occurrence tuple retain its full cellular support `S`, including
all incident edges and vertices. Say `S` is time-good if every loop in `S`
has even winding around the base time circle. Equivalently, the time-double
cover restricted to `S` is a disjoint union of two copies.

**Lemma NDW-1.** On a time-good support, for each fixed `k` there is a binary
edge cochain `eta_k` on `S` such that

\[
 \delta\eta_k=\left.\sum_i k_i t_{0i}\right|_S.
\]

Consequently, the complete conditional joint law of `(Y_p:p in S)` given
`k` is independent of `k` and equals the ordinary Haar plaquette law on `S`.

**Proof.** Let `a_mu` denote the degree-one mod-two cohomology class of the
corresponding torus circle. The class of `t0i` is `a0 cup ai`. By definition
`a0|_S=0`, since its value on every loop of `S` is zero. Naturality of the cup
product gives `[t0i|_S]=0` in `H^2(S;F2)`, hence the displayed coboundary.
For fixed `k`, change each link in `S` by `U_e -> (-1)^{eta_k(e)}U_e`.
This preserves product Haar exactly and removes every temporal face sign
simultaneously. No action, gauge-volume factor, or unrecorded scalar is
discarded. The argument applies to all subtuples and repeated occurrences,
so it identifies the entire joint law, not only one full moment. QED.

This explains why global-bit correlations are harmless **on a time-good
complete support**, while they need not be harmless in general.

## 3. Neutral double-winding theorem

**Theorem NDW-2.** Every monomial of total degree less than

\[
 q=N_2N_3+2N_0
\]

has zero coefficient in `V^n_N`. In particular,

\[
 \boxed{[g^\eta]V^n_N=0\quad (|\eta|<q).}
\]

On the isotropic diagonal this gives `V^n_N(beta)=O(beta^q)` as a formal
series and a finite-volume analytic germ. It is a lower bound on the first
possible degree, not a sharpness assertion for neutral projection.

**Proof.** Cumulant multilinearity and the Haar-preserving flip of any one
link show that a potentially nonzero tuple has even total occurrence parity
at every link, also after averaging `k`. Its parity face chain is therefore
closed. The magnetic difference retains only tuples with odd `t23` pairing,
which need at least `A=N2*N3` occurrences of 23 faces, by projection to the
23 torus.

If the full support has a loop with **any nonzero integer time winding**,
including a nonzero even winding, some temporal face occurs in every base
time slab. Within each slab, temporal-face occurrences form
a multigraph on spatial vertices, with even degrees by the link parity
condition. No spatial self-loops occur because every spatial period is at
least two. Hence every nonempty slab needs at least two temporal-face
occurrences. This costs `2N0`, in face types disjoint from 23, giving degree
at least `A+2N0`. The same reasoning applies to a cover tuple after projecting
its **occurrence multiset** to the base; two lifted link parities add to zero.

Below this degree every possible magnetic contribution thus has
**integrally time-trivial** support: every loop has integer time winding
zero. In particular it is time-good in the mod-two sense of NDW-1, which
removes the temporal bits from its complete joint law.
Its cumulant is now the ordinary Haar cumulant, which vanishes if the
link-dependency graph is disconnected. A connected time-good base tuple has
exactly two consistent cover lifts; they preserve repeated occurrences,
shared links and all moments. Every lifted loop also has integer time
winding zero in the cover, so the cover's own full-period temporal twists
can be removed by NDW-1 there. Conversely, a connected cover tuple
with time-good projected support lies in exactly one of those lifts.
The two contributions therefore cancel against the factor two in `V^n`.
All other tuples have already paid at least `q`. QED.

**Independent-review repair.** Mod-two time-goodness alone does not imply
that a lift is neutral with respect to the cover's own temporal class: a
base loop with time winding two lifts to a loop with cover winding one.
The first draft used the weaker condition at this step. The degree budget
above excludes **every nonzero integer winding**, which supplies the
stronger statement actually needed and preserves the asserted threshold.

The proof never interchanges `log(sum_k Z_k)` and `sum_k log Z_k`. It also
does not claim that a global `k` variable is a local interaction vertex.
For `4^3 x 12` the degrees below 40 vanish; for `6^3 x 18` those below 72
vanish. These examples are Taylor statements, not physical beta-window
certificates.

## 4. Projection removes the old two-torus witness

Take the previous spatial torus `S` and one temporal 02 torus `R`, sharing
one primitive x2 circle, and let `M=prod_(p in S union R) g_p`.
The ordinary-time coefficient in `V_N` was `4^(1-|S|-|R|)`.

Under neutral projection it is exactly **zero**. The nonempty center-closed
subsets are `S`, `R`, and `S union R`. Both subsets containing `R` have odd
02 temporal charge, so their neutral moments vanish. In every moment
partition contributing to the full cumulant, the faces of `R` must belong
to such a block. Thus the base cumulant is zero. On the double cover every
squarefree lift assignment still has an odd link, as in the original
two-torus argument, so its cumulant is also zero.

For the smallest `|S|=|R|=4` example, the ordinary coefficient `1/16384`
therefore becomes zero. This is an explicit regression against treating
neutral projection as an unchanged prefactor.

## 5. A neutral SU(2) witness survives at degree twelve

Here is a separate exact nonzero coefficient. Work in a `(0,2,3)` subtorus
with periods `(2,2,2)` at fixed `x1=0` in the genuine four-torus; `N1>=2`
can be arbitrary, and couplings on all other faces are zero. Let:

- `S` be all four 23 faces at `x0=0`;
- `R0` be all four 02 faces at `x3=0`;
- `R1` be all four 02 faces at `x3=1`.

Use the twelve-face squarefree monomial `M=prod_(S union R0 union R1) g_p`.
The two temporal sheets have the same mod-two temporal charge, so their sum
is neutral. Each shares a separate primitive x2 circle `C0,C1` with `S`.

### Base cumulant

The two circles cut `S` into two cylinders. Conditional Haar integration
outside the circles gives

\[
 E_{\rm off\ C_0,C_1}\prod_{p\in S}w_p
 =4^{-4}\chi(H_0)^2\chi(H_1)^2,
\qquad
 E_{\rm off\ C_j}\prod_{p\in R_j}w_p=4^{-4}\chi(H_j)^2.
\]

The cylinder normalization is `4^(-area) chi(H_left)chi(H_right)`, obtained
by merging fundamental characters with probability Haar. The two holonomies
are independent Haar variables. Since `int chi^2=1` and `int chi^4=2`, the
full neutral moment is `4*4^(-12)`.

The only center-closed subsets of these twelve faces are unions of the
three whole tori. One can see this by propagation across nonintersection
edges: the two spatial cylinders must both be selected or both omitted,
while each temporal cylinder is selected as a whole. The only nonempty
proper **neutral** subsets are `S` and `R0 union R1`. Their product of
moments is `4^(-12)`. Hence

\[
 \kappa_n(w_p:p\in S\cup R_0\cup R_1)=3\,4^{-12}.
\]

### Cover coefficient

Choose one cover preimage for each of the twelve base faces. Center closure
forces each of the four cut cylinders to lift consistently. The two
spatial cylinders must occupy opposite time sheets; each temporal cylinder
can use either half of the doubled time circle. Thus exactly eight lift
assignments are center-closed. They are connected orientable tori of Euler
characteristic zero, with no nonempty proper center-closed face subset.
Four of them have zero full-period electric charge; four have odd 02 charge.
The neutral projection retains exactly the first four.

For an explicit geometric check, each lift is `S1_(x2) x C`, where `C` is
a simple six-edge circle in the `(time,x3)` torus: two spatial edges on
opposite time sheets and two time paths of length two. Choosing the same
time half for the two paths gives integer time winding zero (four lifts);
choosing opposite halves gives winding plus or minus one (four lifts).
The product description proves orientability and genus one without relying
on the enumeration.

Each retained lift has Haar moment and cumulant `4^(-12)`, by the same
fundamental torus contraction. The magnetic pairing is odd. Therefore

\[
 \boxed{
 [M]V^n_N=4\,(3\,4^{-12})-2\,(4\,4^{-12})
 =4^{-11}=\frac1{4194304}>0.
 }
\]

The script verifies all `2^12=4096` lift assignments, their exact edge
parities, temporal charges, orientability, Euler characteristic, and the
absence of proper center-closed subsets. The general Haar values are
proved by the cylinder/torus contractions above, not inferred from floating
quadrature.

For the same specified monomial in Z2, the base neutral cumulant is zero
and each of the four cover cumulants is one, giving coefficient `-8`.
Thus neither the sign nor the coefficient may be transferred from the
Abelian control. Neither result asserts a sign for the full isotropic
coefficient of the SU(2) theory.

## 6. Executed finite controls and remaining input

`neutral_winding_checks.py` imports the pinned previous cellular utility
with its SHA256 checked. It enumerates all 1,024 base and 262,144 cover Z2
closed face sets, retaining respectively 256 and 65,536 neutral sets.
Exact logarithmic series give, for `q=tanh beta`,

\[
 V^n_{Z2}(q)=-80q^{12}-192q^{14}-800q^{16}+O(q^{18}).
\]

This is a three-dimensional finite control embedded as a coupled slice,
not a four-dimensional interacting SU(2) simulation. Its extra vanishing
below degree twelve does not prove a stronger general SU(2) threshold.
The program also checks temporal-twist removal on 4,096 specified small
supports through 8,192 exact augmented-rank comparisons.

The next physical requirement is a neutral connected expansion with
actual source weights, shared normalization, and joint control of neutral
collections of electrically charged components. This note supplies exact
low-order cancellation despite those global correlations; it does not yet
bound the surviving high-order sum at the physical coarse scale. The old
unprojected KP convergence radius cannot be copied to the neutral average
without controlling its logarithm. Spatial extension, the continuum limit,
and the other electric sectors remain separate tasks.

## 7. Why an unprojected zero-free disk cannot be copied automatically

There is an exact anisotropic Wilson countercontrol to such a general
transfer. Keep only the 02 face couplings, all equal to `beta`, on `M`
disjoint parallel 02 tori of a fixed area `B=N0*N2`. Set all other face
couplings to zero. Different planes have disjoint integrated links, but
the temporal twist `k2` is shared. The construction is embedded in the
four-torus by varying `(x1,x3)`; it is not the isotropic physical trajectory.

For a single plane write its two actual SU(2) partition functions as
`z_+=E+O`, `z_-=E-O`, where `E(0)=1`. Center parity and the fundamental
torus integral give

\[
 r(\beta):=O(\beta)/E(\beta)
 =4^{-B}\beta^B+O(\beta^{B+1}).
\]

Neutral projection of `M` planes is **exactly**

\[
 \mathcal Z^n_M(\beta)=\frac{E(\beta)^M}{2}
 \big[(1+r(\beta))^M+(1-r(\beta))^M\big].
\]

The polynomial in brackets has a root

\[
 r=i\tan\frac{\pi}{2M}.
\]

Since `r(beta)` is analytic with a nonzero order-`B` leading term, it has
preimages of these roots approaching zero as `M -> infinity` (by the local
order-`B` analytic mapping, or Rouche's theorem). Their modulus is asymptotic
to `4 [tan(pi/(2M))]^(1/B)`. The individual plane functions are nonzero in a
fixed disk about zero, and so are all products `z_+^M,z_-^M`; their neutral
average has **no disk uniform in M** on this anisotropic family.

In the exact Z2 counterpart, `E=cosh(beta)^B` and `r=tanh(beta)^B`, so the
same mechanism is completely explicit. All real-beta integrands and
partition functions remain positive. This is a complex-analytic obstruction
to indiscriminate inheritance of the previous KP radius, not a real-axis
phase transition or a counterexample to the physical mass gap. The magnetic
ratio in this decoupled control is trivial and its numerator and denominator
can share zeros; no obstruction to a separately proved **relative-ratio**
analytic estimate is asserted. This is why the next estimate should keep
the matched ratio and charged-component normalization together.

## Primary normalization reference

Philippe de Forcrand and Lorenz von Smekal, *'t Hooft Loops, Electric Flux
Sectors and Confinement in SU(2) Yang--Mills Theory*,
[hep-lat/0107018v2](https://arxiv.org/abs/hep-lat/0107018v2), Eq. (5),
Phys. Rev. D **66**, 011504. The paper fixes the electric/temporal-twist
Fourier convention; the new finite coefficient theorem and witnesses above
are independent derivations in this packet.
