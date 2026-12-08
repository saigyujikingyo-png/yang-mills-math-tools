# MC4 — local thermal control cannot erase the exterior source-normalization price

Status: **PROVED-DRAFT / REFUTED universal inference**. The counterexample is an exact continuous six-face original Wilson conditional, with a chosen positive two-sector prior. It refutes a bound uniform over all priors and frozen exteriors. It does **not** prove failure for the project's fixed unconditioned physical prior, nor does it estimate typical exterior probability.

## The missing term is exact

Disintegrate any actual law as μ(dz,du)=μ_Z(dz)μ_z(du), where z includes every retained original variable and center label. Set a(z)=E_(μ_z)|F(z,u)|² and a=E_μ|F|². The source tilt has
\[
 \nu_Z(dz)=a(z)\mu_Z(dz)/a,\quad
 \nu_z(du)=|F(z,u)|^2\mu_z(du)/a(z).
\]
The exact entropy chain rule is
\[
 \boxed{D(\nu\Vert\mu)=D(\nu_Z\Vert\mu_Z)
       +\int D(\nu_z\Vert\mu_z)\,d\nu_Z(z).}\tag{MC4.1}
\]
It follows by taking ν expectation of the logarithm of the displayed density factorization. Consequently a field-uniform conditional source estimate leaves D(ν_Z||μ_Z), the entropy cost of the *actual local normalizer*, untouched. Replacing ν_Z by μ_Z would change the original source law.

## A realizable original conditional star

Choose a link e in direction2 at a canonical target t23 seam location that puts exactly one of its six incident faces in the target cocycle. Periods are at least4. Set the side links to I; the opposite direction2 link in each of the six faces is distinct, at x±ν, ν≠2, and occurs in no other incident staple path. Therefore its value (with inverse as dictated by orientation) can set that staple arbitrarily in SU(2). All other original plaquettes remain in the exterior scalar; none is deleted.

Set the target staple to e0 and the other five staples to
\[
 v_j=(\cos(2\pi j/5),\sin(2\pi j/5),0,0),\quad j=0,\ldots,4.
\]
They sum to zero. Thus, for target sign s=±1, the exact link field is H_s=sβe0 and the conditional normalized density is
\[
 p_s(u)=e^{s h u_0}/F_0(h),\qquad h=\beta.
\tag{MC4.2}
\]
Use the non-target face whose staple is v_0=e0 to define the common gauge-invariant source
\[
 F(U)=(1-\operatorname{Re}U_{p_0})^L=(1-u_0)^L,
 \qquad L\ge1.
\]
It has degree L in the unfrozen original link and is independent of the target label. The face's other links are frozen only for this conditional example.

Write a_h=E_+|F|², b_h=E_-|F|² and choose the actual conditional probability of s=−1 to be
\[
 q_h=\frac{a_h}{a_h+b_h}.
\tag{MC4.3}
\]
This is realized by a positive two-sector Wilson prior after including the fixed exterior action scalars: if they are C_+,C_->0, choose prior odds \(\pi_-/\pi_+=[q_h/(1-q_h)]C_+/C_-\). F0(h) is equal in both classes. Every class mass and original exterior term is accounted for. The prior is fixed within each finite-parameter example; the family used to test a prior-uniform claim is allowed to vary it with h. No claim that this is the fixed project prior is made.

Under the source tilt, the two probabilities are exactly1/2, because \((1-q_h)a_h=q_hb_h\). The radial variable x=1−u0 has density proportional to \(e^{-hx}\sqrt{x(2-x)}\) in the plus component. Elementary dominated rescaling gives
\[
 a_h\sim K_Lh^{-2L},\quad K_L=\Gamma(2L+3/2)/\Gamma(3/2),
 \qquad b_h\longrightarrow4^L.
\tag{MC4.4}
\]
Hence \(q_h\sim K_L4^{-L}h^{-2L}\), and the label part of (MC4.1) is
\[
 D(\operatorname{Ber}(1/2)\Vert\operatorname{Ber}(q_h))
 =-\log2-\tfrac12\log[q_h(1-q_h)]
 =L\log h+O_L(1).\tag{MC4.5}
\]
Thus a β-independent global source-entropy constant fails in this allowed conditional family, even though the source degree is fixed and all variables are continuous SU(2).

The conditional entropies themselves stay bounded. In the plus component they converge to
\[
 2L\,\psi(2L+3/2)-\log\frac{\Gamma(2L+3/2)}{\Gamma(3/2)},
\]
the relative entropy of a Gamma(2L+3/2) polynomial tilt of Gamma(3/2). In the minus component they tend to zero. Dominated convergence holds with a polynomial times an exponential envelope; near zero, r^(2L+1/2)|log r| is integrable. Therefore the divergence in (MC4.5) comes from the retained label normalizer, not an uncontrolled local angular tail.

## Consequence for the main gate

MC1/MC2 may be used conditionally with arbitrary outside source coefficients for their specific thermal observable. They cannot remove the actual class/source normalizer, yield global finite-source KL=O_L(1), or give generic bad-set occupation. MC3's explicitly paid logR or an improved actual exterior entropy estimate is still required. A stronger no-go at the project's fixed unconditioned prior and typical exterior is **not established** by this packet.

## Primary source actually read

J.P. Vigneaux, *Entropy under disintegrations*, arXiv:2102.09584v2, https://arxiv.org/pdf/2102.09584, Proposition3 and proof equations(8)–(12), printed pp6–7: normalize every conditional density by its own pushed-forward mass before splitting entropy. Our probability-law specialization is (MC4.1), followed by the new actual-star example.

R.M. Gray, *Entropy and Information Theory*, author-hosted corrected first edition,26June2023, https://ee.stanford.edu/~gray/it.pdf, Section5.3, density factorization and Lemma5.3.1, was additionally read as a general-alphabet check. This refresh is not a separate research event. The six-opposite-link geometry was also checked by a separate same-team topology task; that is internal review, not external verification.
