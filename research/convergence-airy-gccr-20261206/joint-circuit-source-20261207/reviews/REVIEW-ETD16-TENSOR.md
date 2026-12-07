# Scoped cold review: ETD16 R6 / R9 / R10 and the EC / SB joins

Date: 2026-12-07. Reviewer: the EC1–EC3 research agent, separate from the ETD16 author.

**SCOPED PASS. No blocking mathematical error found in the stated finite conditional reductions, under their source, endpoint, and probability-law restrictions. This is 0 new ETD cycles.** No external Fable session, author-ZIP replay, independent numerical reproduction, Lean replay, or physical mass-gap proof is claimed.

Read target: research/convergence-airy-gccr-20261206/ETD16-CORRIDOR-COLLECTIVE-ROTOR.md at repository HEAD 1064ef31bcd721be5f645cee3dfb1bc98b969216. Read-file SHA-256: 6a65967b085876106d73969ae9b0a88500b2f81427b1494340c892034ca6aa14.

This review recomputes the algebra below. R7's reference kernel estimate is an input to the R9 review, not a claim to have audited all of R7/R8. The matrix-Fisher PDF did not return readable text through the retrieval tool here; no new full-text source-verification claim is made.

## 1. R6: exact tensors and norm budgets

Use probability Haar and the quaternion conventions
\[
 \operatorname{Re}[(a+b)(c+d)]=ac-b\cdot d,\qquad
 g^{-1}bg=\operatorname{Ad}_g^Tb.
\]
The selected-root coordinate change \(u_{z,x}=g_zv_{z,x}\), \(v_{z,x_*}=1\), preserves product Haar exactly. It is an ordinary triangular product-group change, with no quotient-volume Jacobian.

Writing \(C_e=v_yA_e^{-1}v_x^{-1}=c_e+d_e\), cyclicity gives the edge term
\[
 \operatorname{Re}(g_z^{-1}B_eg_{z'}C_e).
\]
For \(z'=z\), \(B_e=a_e+b_e\),
\[
 \operatorname{Re}(g_z^{-1}B_eg_zC_e)
 =a_ec_e-b_e^T\operatorname{Ad}_{g_z}d_e.
\]
Thus \(M_z=\sum_eb_ed_e^T\), \(c_z=\sum_ea_ec_e\), and the total is \(c_z-\langle\operatorname{Ad}_{g_z},M_z\rangle_F\). The minus sign and transpose placement are correct.

For longitudinal edges, the manuscript's
\[
 H_z=\sum_ea_eC_e,\qquad D_{z,\alpha}=\sum_e(b_e)_\alpha C_e
\]
give exactly
\[
 \operatorname{Re}(g_z^{-1}g_{z+1}H_z)
 +\sum_\alpha\operatorname{Re}(g_z^{-1}i_\alpha g_{z+1}D_{z,\alpha}).
\]
The mark multiplies both terms. The bounds
\[
 |\langle O,M_z\rangle_F|\le\|M_z\|_*,
 \quad
 \left|\sum_\alpha\operatorname{Re}(g^{-1}i_\alpha hD_{z,\alpha})\right|
 \le\sum_\alpha|D_{z,\alpha}|
\]
are valid; the proper-rotation nuclear-norm bound need not be sharp.

**Keep the actual data:** \(A,B,v\) are fixed real conditional data, not independent Haar replacements. The \(c_z\) and \(Z_4(\beta|H_z|)\) may cancel in a fixed-background conditional ratio, but still affect the outer probability law. A private orientation source is not absorbed freely by the coordinate change.

## 2. R9: block comparison and the precise common measure

At fixed shapes and shared endpoints, the norm budget gives
\[
 W_s=W_s^0e^{R_s},\quad |R_s|\le C_B,\quad
 e^{-C_B}Z_s^0\le Z_s\le e^{C_B}Z_s^0.
\]
Endpoint transverse potentials must be assigned once to the exterior; strictly internal ones are charged once. Therefore
\[
 \left|\log\frac{Z_0/Z_1}{Z_0^0/Z_1^0}\right|\le2C_B,
 \qquad
 |b_B|\le\tanh(C_B+\operatorname{artanh}U)
\]
when the reference imbalance is at most \(U<1\). The factor \(C_B\) inside the last \(\tanh\) is correct.

For the many-block assertion, the exact common measure must be explicit. Let retained data \(R\) include shared endpoint orientations, shapes, and static backgrounds, and write
\[
 W(\mathbf s,R)=w(R)\prod_{j=1}^K Z_{j,s_j}(R),\quad w(R)\ge0.
\]
Then
\[
 b=\mathbb E_{\mathbb Q_{\rm tube}}\prod_j b_j(R),
\]
\[
 d\mathbb Q_{\rm tube}(R)=
 \frac{w(R)\prod_j[Z_{j,0}(R)+Z_{j,1}(R)]\,dR}
 {\int w(R)\prod_j[Z_{j,0}(R)+Z_{j,1}(R)]\,dR}.
\]
This is the allocation-parity ratio. Its identification with the original single total-twist ratio uses the homologous-mark relocation contract after full integration; it does not require or imply equality of all allocation masses at each fixed endpoint.

This is the precise meaning of R9's “actual common shapes/endpoints/static weights.” It is neither an arbitrary endpoint-sector law, an unweighted Haar shape law, nor the reference law. Under this actual measure the stated good-block count implies the product estimate. No probability of that event under Wilson dynamics was supplied or used.

**Sources:** a nonnegative retained-data source enters \(w(R)\), provided it respects relocation. Factorized interior sources can enter the individual \(Z_{j,s}\), but the rotor reference estimate must be re-established or a likelihood cost paid. A general source coupling two block interiors destroys this conditional product even when center invariant.

## 3. R10: the global Haar integral and its scalar weights

For a full ring without fixed \(g\) endpoints, put \(g_z=g_*h_z\), \(h_{z_*}=1\). Cyclicity with
\[
 E_e(h)=h_{z'}C_eh_z^{-1},\qquad
 M_m(h)=\sum_e\eta_e\,b_e\,\operatorname{Im}E_e(h)^T
\]
gives the reference scalar term minus
\[
 \beta\langle\operatorname{Ad}_{g_*},M_m(h)\rangle_F.
\]
The exact correction is therefore
\[
 G_\beta(M)=\int_{SO(3)}e^{-\beta\langle O,M\rangle_F}\,dO.
\]
This uses probability Haar. A nonnegative common-left-invariant source may be retained in the reference relative-orientation law. A fixed endpoint or a noninvariant orientation source changes the \(O\)-measure and invalidates the following zero-mean cancellation unless separately paid.

### Moments and norm estimates

The invariant tensors satisfy
\[
 \mathbb EO_{ij}=0,\quad
 \mathbb EO_{ij}O_{kl}=\delta_{ik}\delta_{jl}/3,\quad
 \mathbb EO_{ij}O_{kl}O_{mn}=\epsilon_{ikm}\epsilon_{jln}/6.
\]
The last constant is fixed by \(\det O=1\). Thus for \(X=\langle O,M\rangle_F\),
\[
 \mathbb EX=0,\quad
 \mathbb EX^2=\|M\|_F^2/3,\quad
 \mathbb EX^3=\det M.
\]
Jensen, Hoeffding for \(|X|\le\|M\|_*\), and the exponential Taylor remainder give exactly the two stated upper bounds:
\[
 1\le G_\beta(M),\quad
 G_\beta(M)-1\le
 \min\left\{e^{\beta^2\|M\|_*^2/2}-1,\,
 \frac{\beta^2}{6}\|M\|_F^2e^{\beta\|M\|_*}\right\}.
\]
No independent cancellation among the local tensors is assumed.

### Reference class priors and outer averaging

At fixed exterior/shapes,
\[
 Z_m=Z_m^0(1+q_m),\quad q_m=\mathbb E_m^0(G_\beta(M_m)-1)\ge0,
\]
\[
 p_m^0=\frac{Z_m^0}{Z_0^0+Z_1^0},\qquad q=\sum_mp_m^0q_m.
\]
Direct mass algebra gives
\[
 |b_{\rm act}|\le\frac{|b_{\rm ref}|+q}{1+q},
\]
and
\[
 \left|\log\frac{Z_0/Z_1}{Z_0^0/Z_1^0}\right|
 \le\max_m\log(1+\mathbb E_m^0Q_\beta).
\]
Both agree with R10. The reference class priors cannot be replaced by equal weights without a further estimate.

With a common outer density \(\nu(R)\), one may average conditional \(b_{\rm act}(R)\) under the actual common marginal proportional to
\[
 \nu(R)[Z_0^0(R)(1+q_0(R))+Z_1^0(R)(1+q_1(R))].
\]
Alternatively apply the same mass identity globally, with the residual \(q\) weighted by \(\nu(R)[Z_0^0(R)+Z_1^0(R)]\). These are two valid but different measures; they cannot be interchanged.

### Proper SVD and coupling

For \(M=L\operatorname{diag}(s_1,s_2,s_3)R^T\), \(L,R\in SO(3)\), retain the determinant sign in the signed triplet. Haar invariance removes both proper rotations. Squared coordinates of a Haar unit quaternion have Dirichlet parameters \((1/2,1/2,1/2,1/2)\); the resulting coefficients are
\[
 \lambda=(s_1+s_2+s_3,\ s_1-s_2-s_3,\
 -s_1+s_2-s_3,\ -s_1-s_2+s_3).
\]
The Dirichlet representation is correct. Unsigned singular values are insufficient because
\[
 G_\beta(M)=1+\frac{\beta^2}{6}\|M\|_F^2
                -\frac{\beta^3}{6}\det M+O(\beta^4).
\]
Comparing diagonal representatives pointwise yields
\[
 |\log G_\beta(M)-\log G_\beta(M')|
 \le\beta\sum_i|s_i-s_i'|.
\]
A coupling of the two normalized reference sector laws with a uniform pointwise budget \(\kappa\) indeed bounds the ratio of their \(G\)-expectations between \(e^{-\kappa}\) and \(e^\kappa\).

## 4. Joins to EC2/EC3 and SB

### J1. R10 cannot be inserted into fixed-endpoint R9 for free

R9 fixes endpoint orientations. R10 integrates a free common orientation of the entire ring. A fixed-endpoint interval generically has no such Haar variable. A legal combination must either retain R9's pointwise tensor price, use R10 for the full ring, or supply a boundary/source likelihood estimate controlling the modified rotation law. The last option is the direct SB entry.

### J2. The Fisher correction produces mixed interactions

Before further relative-orientation integration,
\[
 \log G_\beta\!\left(\sum_e\eta_eB_e\right)
 =\frac{\beta^2}{6}\left\|\sum_e\eta_eB_e\right\|_F^2
 -\frac{\beta^3}{6}\det\!\left(\sum_e\eta_eB_e\right)+O(\beta^4).
\]
Here \(B_e=b_ec_e^T\), \(c_e=\operatorname{Im}E_e\), has rank at most one. The quadratic term contains cross-edge products, and Cauchy–Binet gives
\[
 \det\!\left(\sum_e\eta_eb_ec_e^T\right)
 =\sum_{e<f<g}\eta_e\eta_f\eta_g
   \det[b_e,b_f,b_g]\det[c_e,c_f,c_g].
\]
Thus collective rotation integration does not preserve a pair-only action. EC2's neutral \(2+6\) counterexample remains applicable as a warning: vanishing isolated responses need not imply a vanishing projected mixed response.

These global tensor terms need not be local in the original lattice. An individual term of \(\log G\) cannot automatically receive a winding-length lower bound before the relative orientations and reference action are treated together. EC3's support argument applies to its exact original connected activities, or to a separately proved local coarse representation.

### J3. Keep complete activities and the marked scalar in EC3

If a valid local coarse representation is established, use
\[
 Z_m(R)=e^{C_m(R)}\Xi(z(m;R)).
\]
All connected mixed terms belong in the activity envelope. Marked normalization factors belong in \(C_m\). With EC3's uniform residual \(\delta\), outer averaging still requires
\[
 e^{-\delta}\mathbb E_{\pi_0}e^{\Delta C(R)}
 \le\frac{Z_{1,\rm total}}{Z_{0,\rm total}}
 \le e^\delta\mathbb E_{\pi_0}e^{\Delta C(R)}.
\]
Conditional cancellation of a scalar cannot remove its effect on the outer law. R9/R10 may certify a block or full-ring ratio directly without forcing a pair-only random-circuit description.

### J4. Nonuniform triplet matching needs the \(G\)-tilted coupling

Let \(\Gamma\) couple the normalized reference relative-orientation laws, set
\[
 A_m=\mathbb E_m^0G_m,\qquad
 d=\beta\sum_i|s_i(M_0)-s_i(M_1)|,\qquad
 d\Gamma^{(m)}=(G_m/A_m)d\Gamma.
\]
Then
\[
 \frac{A_0}{A_1}=\mathbb E_{\Gamma^{(1)}}(G_0/G_1),
\]
\[
 -\log\mathbb E_{\Gamma^{(0)}}e^d
 \le\log(A_0/A_1)
 \le\log\mathbb E_{\Gamma^{(1)}}e^d.
\]
Uniform \(d\le\kappa\) recovers R10. A small unweighted mean \(d\), or a high-probability bound without its likelihood weight, does not suffice. Rare events can acquire large \(G\)-weight. This is the exact exponential-work/conditional-bridge interface for SB. Positive sources must be included in the reference laws or in that likelihood ratio; general signed sources are not probability weights.

## 5. Outstanding physical input

R9 needs good-block counts under its actual common measure. R10 needs full-ring correction moments or the correctly weighted signed-triplet coupling. EC3 needs a complete local activity representation including its scalar. The algebra above provides these conditional interfaces, not their fixed-physical Wilson probability estimates. No all-source contraction, continuum gap, or improved coupling threshold follows from this review. The physical mass-gap gate remains **OPEN**.
