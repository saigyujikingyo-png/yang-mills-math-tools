# TW1 — A true three-link separator retains a mediated odd channel

**Base:** `3a0d90b410aa1aaace9a0d27b4ded1c3bf09dc07`. **Gate:** P1-RELATIVE-PHYSICAL-CLASS-SCALAR. **Status:** PROVED-DRAFT; the finite checks below use exact rational arithmetic and certified all-spin tails. This is a conditional Wilson block, not a claimed typical exterior or a physical mass gap.

## Trigger and primary return

The before-search record is `TW1-TRIGGER.json`. The attempted repair was to integrate one more transverse link and set the central direct staple to zero. The obstruction is that two leaf messages share the same remaining spin; their odd parts need not disappear.

Primary passage actually read: Wainwright–Jordan, *A Variational Principle for Graphical Models*, March 2005 author manuscript, §11.2.2.1, printed pp.25–27, equations (11.3)–(11.6): [author PDF](https://people.eecs.berkeley.edu/~jordan/papers/WaiJor_ChapterRef_2005.pdf). The passage explicitly permits integrals in place of sums. The transplanted operation is exact elimination conditional on the separator. We keep each message's normalization instead of using its arbitrary rescaling. No graphical-model approximation is invoked.

## 1. Geometry and source-correct elimination

Use a four-dimensional periodic hypercubic lattice with periods at least seven, normalized SU(2) Haar measure, and Wilson exponent \(\beta\sum_p\epsilon_p w_p\), \(w_p=\frac12\operatorname{Tr}U_p\). At fixed \(x_0=x_2=x_3=0\), privatize the three direction-2 links based at \(x_1=0,1,2\). Freeze **all** other links \(R\). These private links meet exactly sixteen distinct plaquettes: two shared faces and respectively five, four, five one-private-link faces. Thus this operation removes no ambient Wilson factor.

Represent SU(2) by unit quaternions \(u,v,w\in S^3\). In each prescribed global twist class the exact private exponent is
\[
 a\cdot u+b\cdot v+c\cdot w+\sigma\beta u\cdot Ov+\tau\beta v\cdot Pw,
 \qquad O,P\in SO(4),
\tag{TW1.1}
\]
where \(|a|,|c|\le5\beta\), \(|b|\le4\beta\). The coefficients include the actual retained links and the actual twist signs. If changing the global cocycle changes a one-private face, the corresponding coefficient changes with the class; it must not be frozen artificially.

Write \(Z_4(r)=2I_1(r)/r\), continuously extended by \(Z_4(0)=1\). For the leaf integrals define
\[
 L_1(v)=Z_4(|a+\sigma\beta Ov|),\qquad
 L_2(v)=Z_4(|c+\tau\beta P^Tv|).
\]
Let \(\nu_1^v,\nu_2^v\) be the normalized leaf Haar laws whose two normalizers are \(L_1,L_2\). For any nonnegative measurable original source \(W(R,u,v,w)\), the **exact** conditional source mass is
\[
 J_m^W(R)=\int_{S^3} e^{b\cdot v}L_1(v)L_2(v)
    \underbrace{\mathbb E_{\nu_1^v\otimes\nu_2^v}
             W(R,u,v,w)}_{M_m^W(R,v)}\,dv .
\tag{TW1.2}
\]
Tonelli and the probability-Haar exponential integral prove (TW1.2). A source joining the two leaves remains inside \(M_m^W\); it does not factor. This is the reusable tree recursion for a larger private tree as well: messages are functions of the separator and any source-covered variables.

For the full physical class partition mass the untouched factor remains
\[
 \mathcal Z_m^W=\int dR\ C_m(R)J_m^W(R).
\tag{TW1.3}
\]
Here \(C_m\) contains every outside plaquette and any global projection/weight already assigned there. A local marked face has not exchanged the global class or its outside normalizer.

## 2. Exact zero-central-field countercontrol inside the Wilson conditional law

Set all retained links to the identity except the two retained direction-2 links at the center's \(\pm e_3\) neighbors, which are \(-I\). Then the actual one-private-face staple sums are
\[
 a=c=5\beta e_0,\qquad b=0,\qquad O=P=I.
\tag{TW1.4}
\]
These four central staples are \(+I,+I,-I,-I\); the changed retained links are not adjacent to the two private leaves. The exact geometry checker verifies (TW1.4), all sixteen action terms, and both signs with rational SU(2) links.

Choose the usual representative of the spatial \(12\)-twist sheet at \(x_1=x_2=0\). Its restriction to the private set marks only the first shared face. The rest of that global sheet still sits in \(C_m\). Spatial relabelling gives the corresponding \(23\) example.

For the unweighted conditional diagnostic \(W=1\), put \(h=5\beta\) and
\(c_d(t)=I_d(t)/I_1(t)\), where \(d=2j+1\). Haar convolution gives
\[
 \frac{J_m}{Z_4(\beta)^2Z_4(h)^2}
 =\sum_{d\ge1}d^2c_d(\beta)^2c_d(h)^2(-1)^{m(d-1)}.
\tag{TW1.5}
\]
Proof: the normalized bond kernel has scalar Fourier coefficient \(c_d(\beta)\), two consecutive bonds multiply those coefficients, and the two endpoint fields contribute \(c_d(h)^2\); the central element contributes \((-1)^{2j}\). Every coefficient in (TW1.5) is positive. Hence
\[
 p_{\rm branch}:=\frac{J_0-J_1}{J_0+J_1}
 =\frac{\sum_{d\ {\rm even}}d^2c_d(\beta)^2c_d(5\beta)^2}
        {\sum_{d\ {\rm odd}}d^2c_d(\beta)^2c_d(5\beta)^2}>0
\tag{TW1.6}
\]
for every \(\beta>0\), despite \(b=0\).

`check_tw1.py` proves 307 exact assertions. Its full-spin intervals include
\[
 p_{\rm branch}(1)\in(0.1191324426540699458,0.1191324426540699460),
\]
and \(p_{\rm branch}(2)>0.5149744804714\). Truncation at \(d=28\) is certified, not silently discarded: for any extra Fourier factors of modulus at most one, the entire remaining sum is bounded by
\[
 \delta_D(\beta)=
 \frac{e^{\beta^2/[4(D+2)]}(D+1)^2(\beta/2)^D}{(D+1)!}
 \left(1-\frac{\beta(D+2)}{2(D+1)^2}\right)^{-1}.
\tag{TW1.7}
\]
This follows from the positive Bessel series and a geometric majorant; `common.py` bounds the exponential and every Bessel value by rational series with a rational remainder. Decimal strings are outward rounded displays of rational bounds.

## 3. Actual progress and remaining obstacle

A genuine extra transverse integration is now source-correct and explicit. The proposed zero-central-staple shortcut is REFUTED: an odd channel is mediated by the two nonzero leaf fields. This is a conditional counterexample; its probability under the actual outside law is not estimated. Compact U(1) has the same mediated-current phenomenon, so this result supplies no non-Abelian mass mechanism.

**Next obstacle:** canceling all four corner fields of a true transverse cycle may remove this branch mechanism, but the two path messages still share *two* endpoint spins. TW2 must keep their common separator and test whether closing the cycle regenerates a marked channel even when each separately integrated open path has zero bias.
