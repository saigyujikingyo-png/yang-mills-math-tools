# Independent review of weighted column elimination

Pinned input **51ed5183cc2acc7f291f85063a5f40b7b5586a50**, COL-69–71. The conditional weighted scan, original physical-loss price, mesoscopic fast omission and first-column action comparison pass. The new observation is genuinely randomized relative to a single slice. The deterministic COL-66 contact identity cannot be used for it.

## COL-69–70. Conditional scan and original physical price

For the two-projection lemma, remove the common range and common kernel. On the remaining closed sum write \(f=u+v\) with \(u\in\operatorname{ran}Q_i\ominus C\), \(v\in\operatorname{ran}Q_j\ominus C\). Then \(h_j f=h_j u\), \(h_i h_j f=-h_iQ_j u\), and \(\|h_j u\|^2\ge(1-\rho^2)\|u\|^2\). The common-kernel part is killed by \(Q_j\) and contributes orthogonally to the norm of \(h_jf\). This justifies the relative defect update for arbitrary sources. The truncated weighted graph has norm at most the symmetric envelope norm by taking entrywise absolute values. Its use in the conditional scan correctly prices every later update once.

The original Wilson conditional law at fixed labels and raw exterior has product reference support, whole active columns at full Haar and retained singletons constrained to cells. Mixed plaquette or electric oscillations are bounded by the product of the two affected chord diameters times the bare coefficient. The whole-column/retained-singleton influence is therefore a rectangular matrix with small norm from its row and column sums, even though its column-block row sum alone can be large. The stated \(3/16\), \(3/4\) and \(1/4\) conservative bounds follow. The pinned COL-60 passage was also checked. Its decimated \(R\)-bond kernel projective contraction follows by interpolating log likelihood ratios under the common kernel and applying the conditional row-TV bound at each bond. In the two parity projections the first and last label nodes are **whole boundary strips**, with only internal nodes single anchors. This is needed for the full-column estimate on a finite open interval. The parity-angle proof and the sum-vs-product comparison give the stated column replacement.

The weighted interval/singleton scan has at most 17 commuting layers and weight norm at most 4. Each layer expands the actual raw time support by at most \(2R\); no auxiliary-time/physical-time identification is needed. With degree-six Chebyshev and centered slow spectrum at most \(64/65\), separation \(409R>408R\) gives conditional maximal correlation at most \(1/2\) between the two complete slices. Removing the exterior at fixed endpoint labels uses a relative density bound, not a small probability. The boundary action oscillation is at most \(4\beta N\eta_{\rm boundary}\le1/4\); normalization and mixing over the true exterior retain the factor \(e^{1/4}\). Consequently the physical-source defect really obeys
\[
 I-Q^*Q\preceq \tfrac{16}{3}(I-P^s),\qquad s=409R,
 \qquad Qw=\mathbb E[w(X_R)\mid B_{\rm labels}].
\]
The factor is \(4e^{1/4}\le16/3\), from the conditional two-slice squared difference and the density comparison. If \(E\) projects onto \(\operatorname{ran}Q^*\), then \(Q^*Q\preceq E\). On \(\ker Q\), positivity gives \((P^s)^2\preceq P^s\), hence \(\|P^s(I-E)\|\le\sqrt{13}/4\). The proposed mesoscopic path requires the stated coupling hypothesis \(\beta(a)\le c\log(1/a)+O(1)\), \(c<1/2\), to choose \(2c<\alpha<1\) and \(as\to0\). This comparison does not supply the uniform retained margin, actual matched trajectory, or a practical table size.

## Contact readout and a high-field hybrid

The adjoint is the raw conditional label predictor followed by the actual gauge and vacuum projection. Put \(G=QQ^*\) and \(M_j=Q P^{sj}Q^*\). On the positive support of \(G\), the correct retained isometry is \(J=Q^*G^{-1/2}\), and
\[
 K_j=J^*P^{sj}J=G^{-1/2}M_jG^{-1/2}.
\]
The unwhitened \(M_0\) is \(G\), not identity nor, in a raw label table, the single-window diagonal. Even at \(j=0\), its entries require two independent conditional window draws at the same endpoint, with the one-endpoint Haar projection and vacuum subtraction. At \(j>0\) use independent conditional window draws at genuine stationary \(sj\)-step endpoints and the same projection. Overlapping windows on one raw path generally give a different joint law. A true weighted matrix enclosure and the error from whitening must be retained before using the contact/Krylov certificate.

An exact cutoff avoids the need to recover the raw label near-null rank. For \(0<\tau<1\), retain the \(Q^*Q\) spectral range for eigenvalues at least \(\tau\). On its orthogonal complement the same source defect gives
\[
 \|P^s O_\tau\|^2\le1-(1-\tau)/(16/3).
\]
This is a statement about the true spectral cutoff or an enclosed substitute. Merely clipping empirical eigenvalues supplies neither the subspace estimate nor a valid contact error bar.

To combine the high-field result from the root note with COL-70, write \(B_{\rm hi}\) for the bad magnetic slice event, \(O_B\) for its supported zero-mean projection, \(E_B=I-O_B\), and \(b_0=\mathbf1_{B_{\rm hi}}-\pi(B_{\rm hi})1\). Operators are on the centered physical Hilbert space. The unthresholded finite retained space is
\[
 \mathcal R=\operatorname{span}\{E_B\operatorname{ran}Q^*,b_0\}.
\]
The extra vector explicitly retains the bad mean direction. For thresholding *after* projecting to constant bad profiles, instead retain the spectral range of \(E_BQ^*QE_B\) for eigenvalues at least \(\tau>0\), together with \(b_0\). In both constructions \(\mathcal R\subset\operatorname{ran}E_B\), and
\(\mathcal R^\perp=\operatorname{ran}O_B\oplus(\operatorname{ran}E_B\cap\mathcal R^\perp)\).
The second summand lies in \(\ker Q\) in the unthresholded case. In the thresholded case it has \(\|Qu\|^2\le\tau\|u\|^2\) by the compressed spectral cutoff. Set \(\tau=0\) in the following estimate for the unthresholded construction. Since \(\|P^s O_B\|\le\|P O_B\|\le\kappa\),
\[
 \boxed{\|P^s O_{\mathcal R}\|
       \le \sqrt{\kappa^2+1-(1-\tau)/(16/3)}.}
\]
The proof sums the two image norms and uses Cauchy–Schwarz on the two orthogonal inputs. It does not assume the original \(\ker Q\) and \(\operatorname{ran}O_B\) are orthogonal, nor that the two image terms are orthogonal. The bound gives the same original \(P^s\) Schur pivot when it is below \(\zeta_s\). The full retained contact matrix must still be enclosed. If desired, \(E_BQ^*\) can be read by flattening the raw label predictor on \(B_{\rm hi}\): there, independently draw a new endpoint from the true \(\pi(\cdot\mid B_{\rm hi})\) before making the conditional window draw. Add the original endpoint bad flag as its own feature. This representation may be costly at small bad mass and does not turn the hybrid into deterministic cell contacts.

## COL-71. Exact induced path action and scope

Independence of the released spatial colour, at fixed retained raw path and compatible exterior, gives the stated product of column partitions. Adjacent two-site chain marginals have a single electric bond with separate positive one-endpoint messages, giving the \(\tanh\beta\) maximal correlation. Markov composition gives the Hessian bound with \(\theta^{|t-u|}\). The mixed derivative telescoping then gives the stated finite time-range error on the same retained path law. Normalization pays a factor of two in the log density price and mixing requires the **same actual exterior law**. For the mesoscopic coupling hypothesis and polynomially growing windows it is superpolynomially small; this does not price arbitrary volume growth.

For the separate raw periodic calculation, Schatten Hölder applies to the noncommuting product of positive trace-class factors and only bounds its trace. The uniform one-site aligned expectation gives the coefficient \(\beta/1280\) after summing the constant-field deficits. The commutator comparison is valid per chosen pair; sums of several pair penalties require a separate count. Rotating every active column at the flat commuting toron backgrounds leaves the first integration independent of the retained winding angle, with compatible endpoints in the open version. These are statements about a raw induced log action. They neither identify the physical projected thermal trace with the auxiliary periodic law nor give a ground-subtracted gap. Classical constancy on that submanifold is not a soft spectral source.

## Reproduction

From this packet directory run **python3 -I -B audit/latest_check.py**. The pinned Node suite replays unchanged and byte-for-byte with **15,046** exact assertions. The 30 independent exact checks add rational randomized-contact normalization, noncommuting hybrid and threshold controls, plus separately marked decimal recomputation of the two illustrative window lengths. They do not measure a retained Wilson spectrum or certify simulation feasibility. No input or prior proof file was changed. No production chain or remote write was run.
