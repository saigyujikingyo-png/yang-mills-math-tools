# NT3 — Signed surface removal in the actual conditional law

Date: 2026-12-06 (project clock). Baseline: `c189657eb3f7e2cd2400d4bf42d21093aaf1bb56`.
Evidence: **PROVED-DRAFT** finite identities and conditional estimates; actual Wilson surface-cost tails and non-Abelian class balance remain **OPEN**.

## Trigger → retrieval → substantive return

After NT2, the attempted direct disorder comparison had an extensive cost proportional to sum over the whole repair support. This charges harmless defects far from any logical witness and fails in the continuum. The fresh primary proof read was Friedli–Velenik, *Statistical Mechanics of Lattice Systems*, Chapter 3, Lemma 3.37 and Eqs. (3.35)–(3.38), pp. 112–113. Its useful operation is an injective deletion of a fixed contour followed by comparison inside the same partition-function denominator. We adapt that operation to signed plaquette weights, retaining the sign of every repair defect on the deleted surface. No ferromagnetic correlation inequality is used.

## 1. Freeze the real finite conditional law

Fix q and all actual q-dependent amplitudes Jp≥0. Assume NT1 has supplied eta and zeta with z+eta=δsigma0+zeta. This section uses the **equal-prior sum of all six independent twist bits (all 64 H² classes)** on a closed four-torus K; all other positive q-dependent factors remain in the actual q marginal. It is not a fixed-endpoint cylinder assertion.

After the exact NT1 change of center variables, c=δsigma+tau+zeta ranges over Z²(K;F2). Every c has the same multiplicity |ker δ1|. Thus, conditionally on q, the positive normalized law is exactly

\[
 \mu_{q,\eta}(c)=\frac{1}{\mathcal Z_{q,\eta}}
 \exp\left[-2\sum_pJ_p(\eta_p+c_p\pmod2)\right],
 \qquad c\in Z^2(K;\mathbf F_2).
 \tag{NT3.1}
\]

The q marginal is the actual full-twist marginal, containing the original SO(3) weight and the entire conditional partition function. It is never replaced by a product measure, an independent-noise law, or a uniform geometric-class distribution. The class mismatch event is [c]≠0, equivalently tau≠zeta.

## 2. Exact signed Peierls removal

Identify a closed two-cochain gamma with its closed dual two-dimensional surface. For any fixed nonempty closed gamma define

\[
 a_{q,\eta}(\gamma)=
 \exp\left[-2\sum_{p\in\gamma}J_p(1-2\eta_p)\right].
 \tag{NT3.2}
\]

**Theorem NT3.1.** Under (NT3.1),

\[
 \mu_{q,\eta}(\gamma\subset c)
 =a_{q,\eta}(\gamma)\,
 \mu_{q,\eta}(c\cap\gamma=\varnothing)
 \le\frac{a_{q,\eta}(\gamma)}{1+a_{q,\eta}(\gamma)}
 \le a_{q,\eta}(\gamma).
 \tag{NT3.3}
\]

**Proof.** The involution c↦c+gamma preserves Z². It is a bijection from the event c=1 on gamma to the event c=0 on gamma. On gamma, the error eta+c changes from 1−eta to eta. Hence the ratio of the first weight to its image is exactly (NT3.2); all plaquettes outside gamma and the same denominator cancel. The two events are disjoint, giving the middle bound. ∎

Decompose c into connected dual-face components, using adjacency through a shared dual edge. Each component is closed: every dual edge sees an even number of incident faces, and all faces incident at that edge belong to the same component. If [c]≠0, at least one component has nonzero class. Therefore

\[
 \Pr(\tau\ne\zeta\mid q)
 \le \delta(q):=
 \min\left\{1,
 \sum_{\substack{\gamma\text{ connected, closed}\,[\gamma]\ne0}}
 a_{q,\eta}(\gamma)\right\}.
 \tag{NT3.4}
\]

The sharper summand a/(1+a) is also valid. The price is charged on the intersection of the repair support with a competing witness, rather than on all defects in the volume. NT2's fragmented logical sheet fails this condition honestly: its witness has sum_gamma J(1−2eta)<0 and therefore a>1.

## 3. Explicit area certificate, including unequal periods

Let K have periods N0,N1,N2,N3≥2, V=product Nmu, and

\[
 A_{\min}=\min_{\mu<\nu}\prod_{\rho\notin\{\mu,\nu\}}N_\rho.
\]

Every nonzero two-cohomology class has at least Amin faces: its nonzero pairing with one orientation forces an odd face in each of the disjoint parallel coordinate two-tori of that orientation.

Suppose, **as an additional deterministic certificate on this actual q**, every nontrivial connected closed gamma obeys

\[
 \sum_{p\in\gamma}J_p(1-2\eta_p)\ge s|\gamma|,
 \qquad s>\tfrac12\log(759/100).
 \tag{NT3.5}
\]

Reusing the already proved finite counting lemma CB-Z2.1, Nr(A)≤(6/25)(759/100)^A per root face, and deliberately overcounting by all 6V possible roots, yields

\[
 \delta(q)\le\min\left\{1,
 \frac{36}{25}V\frac{r^{A_{\min}}}{1-r}\right\},
 \qquad r=\frac{759}{100}e^{-2s}<1.
 \tag{NT3.6}
\]

A sufficient but more restrictive condition is Jp≥Jmin>0 and, on every such surface,

\[
 \sum_{p\in\gamma}J_p\eta_p\le
 \alpha\sum_{p\in\gamma}J_p,
 \qquad \alpha<1/2,
 \qquad s=(1-2\alpha)J_{\min}.
\]

The main condition (NT3.5) does not require any per-plaquette lower bound. This matters because actual Wilson amplitudes can approach zero. Neither condition has been proved with high probability under the physical common measure.

Writing Rq=sum_(kappa≠0) Z_J^eta(kappa)/Z_J^eta(0), exact normalization gives

\[
 \Pr(\tau\ne\zeta\mid q)=\frac{R_q}{1+R_q}.
\]

Consequently delta(q)<1 implies Rq≤delta(q)/(1−delta(q)). This is a genuine conditional frustrated-RPGM twist-ratio bound. It needs no imported Tomar threshold and no restriction to equal periods.

## 4. An exact entropy reference preserving the actual common marginal

Let Y contain whatever actual outer data are fixed, including q, the skeleton, static labels and endpoints when those are part of the true conditional representation. First suppose the preceding closed-torus law is the actual conditional law muY and let GY be the recovered-class event [c]=0. Define a reference by keeping the **actual Y marginal** and replacing only each conditional law by muY(.|GY). Then

\[
 D(\widehat\nu\|\nu)
 =\mathbb E_{\nu_Y}\big[-\log\mu_Y(G_Y)\big]
 \le\mathbb E_{\nu_Y}\big[-\log(1-\delta(Y))\big],
 \tag{NT3.7}
\]

where the right side is used only on fibers with delta<1. More safely, pick a certified set A of outer data; on A condition on GY, and on Ac leave the conditional law unchanged. Then

\[
 D(\widehat\nu\|\nu)
 \le\mathbb E_{\nu_Y}
 [\mathbf1_A\{-\log(1-\delta(Y))\}],
\]

while the discarded mismatch budget is bounded by nuY(Ac)+E[1_A delta(Y)]. This construction does not reweight the skeleton or q marginal to a convenient good law. It also does not normalize by a small good-event probability for the whole volume.

**Proof.** On a conditioned fiber the Radon–Nikodym derivative is 1_GY/muY(GY), whose log is constant on its support. The relative-entropy chain rule then gives (NT3.7). The bad-fiber prescription contributes zero entropy there. ∎

This is a reference with a reliable recovered label. It is **not** a reference with fair center parity. If the actual recovered geometric class remains concentrated in one sector, the entropy price of fairing it is still large. The separate non-Abelian class-balance input b_geom→0 has not been obtained.

If a subsequent construction changes the outer law to a balanced class tilt lambdaY, require lambdaY absolutely continuous with respect to nuY and mu_y(G_y)>0 for lambdaY-almost every y. Otherwise a finite conditional KL budget is unavailable (or the conditioned fiber is undefined). With these hypotheses the exact chain rule, permitting infinite integrals, is instead

\[
 D(\lambda_Y(dy)\mu_y(dc\mid G_y)\|\nu_Y(dy)\mu_y(dc))
 =D(\lambda_Y\|\nu_Y)
 +\mathbb E_{\lambda_Y}[-\log\mu_Y(G_Y)].
 \tag{NT3.7b}
\]

The recovery cost is now averaged under lambdaY, not under the original marginal. Neither the change-of-marginal term nor this changed averaging law may be dropped. This is the exact normalization obligation for composing the class-recovery module with any fair-parity reference.

## 5. Endpoint and source residuals: the exact admissibility test

The full six-twist sum in (NT3.1) makes every closed-surface deletion legal. A fixed twist, a restricted subgroup, fixed endpoint data, or an extra source weight may break this. For an actual positive fiber law

\[
 \mu_y(c)\propto r_y(c)
 \exp[-2\sum_pJ_p(\eta_p+c_p)],\qquad c\in\mathcal C_y,
\]

the same proof is valid for a witness gamma only after checking both:

1. c↦c+gamma maps its witness event injectively into the **same** allowed set Cy, preserving all frozen outer data;
2. the actual source ratio is retained through
   \[
   d_y(\gamma)=\sup_{c\in E_\gamma}
   \log\frac{r_y(c)}{r_y(c+\gamma)}.
   \]

It then gives

\[
 \mu_y(E_\gamma)
 \le\exp\left[d_y(\gamma)
 -2\sum_{p\in\gamma}J_p(1-2\eta_p)\right].
 \tag{NT3.8}
\]

A witness family covering the bad-label event yields the corresponding union bound and (NT3.7), under the original outer measure. In the current EB3 gate that outer endpoint law must be the actual thermal-endpoint law pi_therm,m(dA)Q(A,dB); no stationary-pair or reflected-Q² substitution is allowed. We have not proved that the required witness deletion preserves the LF1 cylinder endpoint constraints, nor that the source residual dy is small. These are explicit new obligations, not silently canceled factors.

For the original four-dimensional twist subgroup H=<01,02,03,23>, one can instead use the existing CB-Z2.3 conditioning adapter only after estimating its actual H mass: the class-error epsilon changes the restricted imbalance by at most 2epsilon/max(a,c), with a=P(tau∈H), c=P(zeta∈H). That adapter is reused, not counted as a new theorem.

## 6. Boundary of the result

- NT1's relative support certificate repairs Neon N2's existence and ambiguity claims.
- NT2 disproves the uniform deterministic density/diameter shortcut.
- NT3 supplies a signed, source-relative posterior bound and an exact common-marginal entropy reference.
- The weighted surface-cost condition under actual Wilson q, the fixed-endpoint deletion/source budget, class balance b_geom, thermal K*, heat trace H*, volume growth and continuum gates remain OPEN.
- U(1) can satisfy the repair and decoding statements too. It fails to acquire any automatic geometric-class balance here. No non-Abelian confinement input has been manufactured by a group-independent decoding lemma.

## Primary source and reused repository input

- S. Friedli and Y. Velenik, Chapter 3, Lemma 3.37, proof and Eqs. (3.35)–(3.38): https://www.unige.ch/~velenik/smbook/Ising_Model.pdf . Read after `NT3-TRIGGER.json`; operation transplanted is injective removal in the same denominator, not a physical theorem about gauge theory.
- `CB-Z2-ETD05.md`, CB-Z2.1: the finite connected closed-surface count. No new certification of that old lemma is claimed in this cycle.
