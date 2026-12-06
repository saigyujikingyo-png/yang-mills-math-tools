# WS2 — Conditional multihit attenuation in the same sewn Wilson measure

Baseline: `15292b34e8eb039e0c0a5b41ccbfdfa1ac7eefe9`. Gate: `P1-PHYSICAL-BRIDGE-RATE`. Status: **proved finite Wilson bound; insufficient for physical bridge contraction**.

## Trigger and retrieved mechanism

WS1 excluded inserting unweighted Haar factors into an arbitrary positive sewn exterior. The next attempt therefore uses extra structure that the actual Wilson exterior has: a local plaquette action and a one-link conditional density linear in its quaternion coordinate. Adjacent links cannot be integrated as if conditionally independent.

The primary mechanism retrieved is Lüscher–Weisz, *Locality and exponential error reduction in numerical lattice gauge theory*, hep-lat/0108014, §§3.2–3.3: fix the surrounding links, perform the normalized interior integral, and then average with the original exterior. Its multihit/nested conditioning device preserves the same full measure. Their paper treats SU$3$; the SU(2) bounds below are derived here directly, not imported as a theorem from that paper. The Kennedy–Pendleton publisher PDF was inaccessible; no proof-level claim relies on it.

## 1. Exactly which measure is retained

Fix the static twist background from ETD07-RW2 and a marked kinetic slab. Let

$$
W=M T^{N_2-1}M,\qquad
q_\omega=\frac{\langle f_\omega,Wf_\omega\rangle}
                  {\langle1,W1\rangle}.
$$

Restore all exterior link integrals defining $W$. Dividing by $\langle1,W1\rangle$ gives a positive probability law $\nu_W$ with the actual Wilson plaquettes outside the marked slab, including the magnetic boundary factors. Thus

$$
q_\omega=E_{\nu_W}[F_\omega],\qquad
F_\omega=f_\omega(A)f_\omega(B).
$$

The source is signed, but $q_\omega\ge0$ by the known PSD sewing identity. Also $|F_\omega|\le1$, so $q_\omega\le1$. The normalization and static twists are never discarded. The bounds hold for every fixed twist background and hence after its actual positive mixture. In such a mixture the unnormalized background factor is $\pi_\xi\langle1,W_\xi1\rangle$, followed by the wire coefficient sum; it is not generally the bare prior $\pi_\xi$. WS3 writes this full normalization explicitly.

## 2. Exact conditional Wilson density

Write a link $U=u_0I+i\vec u\cdot\vec\sigma$ as $u\in S^3$, with normalized Haar measure $du$. At period at least two, each plaquette contains any physical positive link variable at most once. Conditional on every other link, each incident plaquette contributes a linear form in $u$. A link occurs in at most six four-dimensional plaquettes, each with Wilson coefficient at most $\beta$. Twist signs only reverse a staple. Therefore

$$
d\nu_W(u_e\mid U_{\ne e})=
  Z(h_e)^{-1}e^{h_e\cdot u_e}du_e,
\qquad |h_e|\le6\beta.
\tag{WS2.1}
$$

Missing marked-slab plaquettes can reduce this bound. They cannot increase it. Positive links pointing in opposite directions on a length-two cycle remain distinct variables.

If a selected set $S$ has no plaquette containing two of its links, the conditional law of all selected links, given the complement, is exactly the product of (WS2.1). This is a conditional factorization under the same exterior, not a product replacement of its marginal.

## 3. An explicit $S^3$ mean bound

For $h\ge0$, let $r_4(h)=E_h x$, where the marginal density of $x=u_0$ is proportional to $e^{hx}\sqrt{1-x^2}$ on $[-1,1]$. Rotational invariance gives

$$
E_h u=r_4(h)\widehat h.
$$

It also gives $r_4(0)=0$ and $r_4'(h)=\operatorname{Var}_h(x)\ge0$. Integration of the derivative of $e^{hx}(1-x^2)^{3/2}$ has zero boundary term and yields

$$
hE_h(1-x^2)=3r_4(h).
$$

Since $E_hx^2\ge r_4(h)^2$, for $h>0$

$$
r_4(h)^2+\frac3h r_4(h)-1\le0.
$$

Consequently

$$
r_4(h)\le R_4(h):=
\frac{2h}{3+\sqrt{9+4h^2}}<1,
\quad R_4(0):=0.
\tag{WS2.2}
$$

For reference, direct Haar integration also gives $r_4(h)=I_2(h)/I_1(h)$. The explicit bound (WS2.2) does not require a special-function inequality.

## 4. Same-measure single-use wire theorem

**Theorem WS2.** Suppose a real source $F$, bounded in modulus by one on the product of all link spheres, is separately homogeneous linear in the quaternion coordinate of every link in a selected set $S$. Suppose no plaquette in the exterior contains two links of $S$. Then

$$
|E_{\nu_W}F|
\le E_{\nu_W}\prod_{e\in S}r_4(|h_e|)
\le R_4(6\beta)^{|S|}.
\tag{WS2.3}
$$

**Proof.** Fix all unselected links. Conditional independence permits integration of the selected variables one at a time. Multilinearity says the result is exactly $F$ evaluated at their conditional means. Factor out the length $r_4(|h_e|)$ of each mean. The remaining evaluation is at unit quaternions and has modulus at most one. If any mean vanishes the result is zero. Average this conditional bound with the unchanged exterior marginal. Monotonicity and (WS2.2) finish the proof. $\square$

For a coherent wire product $F_\omega=f_\omega(A)f_\omega(B)$, an oriented link used exactly once in the complete product enters linearly, including when it occurs inversely. Let $M_1(\omega)$ count these single-use physical boundary link variables. Since $N_2\ge2$, $A$ and $B$ are distinct slices. The two copies of the same transverse edge are distinct physical variables and are counted separately in $M_1$ when each is used once in the complete source $F_\omega$. On the conflict graph, connect two such variables when they occur in one exterior plaquette. In particular, an $A$-copy and a $B$-copy sharing an exterior plaquette cannot both belong to the chosen independent set. Its maximum degree is at most $6\cdot3=18$. A greedy independent-set selection has size at least $\lceil M_1/19\rceil$. Therefore

$$
0\le q_\omega
\le R_4(6\beta)^{\lceil M_1(\omega)/19\rceil}.
\tag{WS2.4}
$$

This is an actual source-weighted attenuation of each eligible sewn coefficient. It uses the same $W$ in numerator and denominator and does not replace $W$ by Haar measure.

## 5. What this does and does not buy

The exact odd/even bridge ratio remains

$$
b=\frac{\sum_{\omega:\,w_0=0,w_3=1}c_\omega q_\omega}
        {\sum_{\omega:\,w_0=0,w_3=0}c_\omega q_\omega},
$$

with background sums if present. (WS2.4) does not control the denominator relative to the numerator and gives no useful power when all winding links have repeated multiplicity. An empty-wire lower bound alone loses the common bulk normalization.

Moreover this is a local bare perimeter bound. On $U$1$\simeq S^1$, the same proof has $3$ replaced by $1$, giving $R_2(h)=2h/(1+\sqrt{1+4h^2})$. Thus the improvement from $S^1$ to $S^3$ is quantitative, while the mechanism itself does **not** distinguish confinement from a Coulomb phase. In particular it cannot by itself be called the missing non-Abelian physical coercivity.

**Next actual obstacle (WS3):** repeated-link coherent packets are not separately linear. Center oddness and a pointwise bound by one might look sufficient to retain the fundamental conditional factor, but this needs to be attacked explicitly before any resummation or physical use.

## Sources and check

- M. Lüscher and P. Weisz, https://arxiv.org/pdf/hep-lat/0108014, §§3.2–3.3 (normalized sublattice conditioning mechanism).
- New derivations (WS2.1)–(WS2.4) above; exact checks are included in `verify_wire_screening.py`.
