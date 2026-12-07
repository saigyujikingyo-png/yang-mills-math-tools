# TW2 — Common-endpoint gluing creates a current in a true twenty-face block

**Gate:** P1-RELATIVE-PHYSICAL-CLASS-SCALAR. **Status:** PROVED-DRAFT plus exact finite geometry/all-spin certificates. Inherits TW1's source-correct separator integration.

## Trigger, primary passage, and transplant limit

`TW2-TRIGGER.json` was saved before the lookup. The attack was to cancel all local fields and multiply the two balanced open-path integrals. Their shared endpoints obstruct this multiplication.

Primary reading: Chertkov–Chernyak, *Loop Calculus in Statistical Physics and Information Science*, arXiv:cond-mat/0601487v2, pp.2–3, equations (2) and (5)–(9), including the no-loose-ends derivation: [primary PDF](https://arxiv.org/pdf/cond-mat/0601487). Their theorem concerns finite discrete models. We use its operation—keep the closed-loop correction after tree elimination—as guidance, and prove the SU(2) Haar formula independently. We do not invoke their discrete finite series as a continuous-spin theorem.

## 1. A four-link conditional Wilson block

Privatize the direction-2 links at
\[
 x_0=(0,0,0,0),\ x_1=(0,1,0,0),\ x_2=(0,1,0,1),\ x_3=(0,0,0,1).
\]
The periods are at least seven. There are four shared plaquettes around the private cycle and four one-private plaquettes at each vertex, totaling twenty. In a fixed prescribed twist class the exact exponent is
\[
 \sum_{i=0}^3a_i\cdot u_i+
 \beta\sum_{i\pmod4}\sigma_i u_i\cdot O_i u_{i+1}.
\tag{TW2.1}
\]
No incident factor is deleted. Integrate vertices 1 and 3, retaining the common separator \((u_0,u_2)\). Put
\[
 h_1=a_1+\beta\sigma_0 O_0^Tu_0+\beta\sigma_1 O_1u_2,\qquad
 h_3=a_3+\beta\sigma_2 O_2^Tu_2+\beta\sigma_3 O_3u_0.
\]
For every original nonnegative source,
\[
 J_m^W(R)=\int du_0du_2\ e^{a_0\cdot u_0+a_2\cdot u_2}
      Z_4(|h_1|)Z_4(|h_3|)
      \mathbb E_{\nu_1^{u_0,u_2}\otimes\nu_3^{u_0,u_2}}W.
\tag{TW2.2}
\]
This is an exact two-variable Bessel message and retains the entire source coupling. The two path masses are conditionally independent only before integrating their **same** endpoints. Replacing (TW2.2) by a product of their separately integrated masses changes the law.

## 2. An actual zero-field exterior and a closed global twist

Set all retained transverse links to \(I\). For each private vertex, leave its two external direction-0 U2 neighbors at \(+I\), and set its two external direction-1/3 U2 neighbors to \(-I\). These external sites are distinct. Each vertex's four external staples sum to zero, while every shared transport \(O_i=I\). Thus the conditional law really is the unpinned SU(2) four-cycle; it has not been substituted for an arbitrary Wilson boundary.

Topology needs care. A standard closed nontrivial spatial \(12\)-sheet at \(x_1=x_2=0\) hits two opposite private edges. To obtain the one-mark diagnostic, add the coboundary of the retained direction-1 link based at \((0,0,0,1)\). This toggles one of those two shared faces and no one-private face. Its other changed faces are retained-only caps/outside faces. The resulting \(\mathbb Z_2\) two-cocycle is closed and still has odd \(12\)-flux. Those compensating outside factors remain in \(C_1(R)\).

`check_tw2.py` verifies all elementary three-cube coboundaries on the \(7^4\) torus, representative two-torus fluxes, and the exact twenty-face action under both classes. It does not identify the local one-mark ratio with the global twist ratio.

## 3. The exact closed current and the failure of pathwise scalar multiplication

Let \(k_\beta(u,v)=e^{\beta u\cdot v}/Z_4(\beta)\). Its two-bond kernel is
\[
 A(u,w)=\int k_\beta(u,v)k_\beta(v,w)\,dv.
\]
Changing one bond sign gives \(A(-u,w)\). Each open path, including both free Haar endpoints, has integral exactly one in either sign: \(\iint A(\pm u,w)\,du,dw=1\).

The closed block instead contains
\[
 \frac{J_m}{Z_4(\beta)^4}=\iint A((-1)^m u,w)A(u,w)\,du\,dw
 =\sum_{d\ge1}d^2c_d(\beta)^4(-1)^{m(d-1)}.
\tag{TW2.3}
\]
The last identity follows by SU(2) Haar orthogonality, or by taking the trace of the fourth power of the normalized convolution kernel with the center insertion. Consequently its odd/even ratio is strictly positive for every \(\beta>0\). The closed current was erased by the invalid multiplication of open-path scalar masses.

Using the rational Bessel and tail majorants from TW1.7, the certified values include
\[
 p_{\rm cycle}(1)\in(0.01331366567200623461,0.01331366567200623463),
 \qquad p_{\rm cycle}(2)>0.1403863604534.
\]
All 10,023 assertions in `TW2-CHECKS.json` are exact rational or finite mod-two checks; no finite spin cutoff is silently accepted. For general endpoints, fields or sources, (TW2.2), not the simplified trace (TW2.3), is the interface.

## 4. Global handoff and next obstacle

The physical class mass remains \(\int C_m(R)J_m^W(R)dR\). This cycle adds a genuine four-dimensional block primitive and a common-separator obstruction; it does not assert that its specially chosen exterior has useful original-law probability. The analogous U(1) Fourier cycle also has closed currents, so zero fields plus a cycle are not a non-Abelian separator.

The remaining obstruction is now sharply different: the zero-field exterior may be atypical at weak coupling. Can an arbitrarily enlarged *jointly integrated* private transverse region relax the coherent marked-face barrier, with every boundary staple kept? TW3 attacks this directly through the exact energy of a general induced private graph, rather than assuming wider integration randomizes the boundary fields.
