# Same-team cold review of BA2, BA3 and R2; late-intake comparison

2026-12-09. Reviewer: the `infrared_gaussian40` workstream. **Zero new ETD events.** This is an analytic same-team cross-review, not independent-model review, human peer review, Lean verification, or a new source-retrieval cycle. The original frozen IG1–IG4 proofs, code, results, event records and checksum manifest are unchanged by this addendum.

## 1. Reading scope and verdict

The following three local proofs were read in full and their displayed deductions checked:

- [BA2 — actual boundary entanglement](../boundary_audit/BA2-ACTUAL-BOUNDARY-ENTANGLEMENT.md).
- [BA3 — actual charge coherence](../boundary_audit/BA3-ACTUAL-CHARGE-COHERENCE.md).
- [R2 — low-curvature orthogonal gluing](../R2-LOW-CURVATURE-ORTHOGONAL-GLUING.md).

**No mathematical blocker was found in these deductions under their explicitly inherited hypotheses.** In particular, the arguments use the original-edge tensor product, the complete partial-gauge representation spaces and their multiplicities, and the actual kinetic-Gram vector. They do not replace the actual charge law by independent boundary charges.

This review does **not** independently reprove BA1, ETD39's transfer of spatial-deficit control into the kinetic-Gram window, the associated all-window reflection-positivity hypotheses, or the vacuum-only AT2/ETD36 inputs. The conclusions remain conditional on the displayed inherited inputs, and their status remains PROVED-DRAFT. No numerical replay or external-primary-proof read is being newly counted here.

Two wording points should be kept explicit when reporting the results:

1. BA2.10 uses **squared overlap**, \( |\langle v,\psi\rangle|^2\ge1-\eta\). If “overlap” instead means the amplitude, its numerator is \((1-\eta)^2-\varepsilon\). The preceding squared formulas and the intended fidelity reading make the displayed bound correct.
2. R2's unchanged “within-charge multiplicity matrices” means the **reduced multiplicity blocks on each side**. The joint purification and coherences between different charge sectors do change. Their change is precisely the mechanism producing orthogonality.

## 2. BA2: complete original-edge Schur reduction

### 2.1 Geometry and representation normalization

For the raw original-link partition
\[
\mathcal H_{\mathrm{raw}}=\mathcal H_L\otimes\mathcal H_R,
\]
the physical Gauss space is an invariant subspace, not a tensor product of separately neutral spaces. At different selected vertices, the partial actions commute: actions at opposite ends of a shared link are left and right translations, which commute. Hence the selected compact product group \(SU(2)^b\) is legitimate even without geometric separation.

For every joint boundary irrep \(\boldsymbol m\), let \(d_{\boldsymbol m}=\prod_x(m_x+1)\). Invariance gives the normalized irrep singlet tensored with an arbitrary vector in the **full** left and right multiplicity spaces. The right trace therefore gives
\[
\rho_L=\bigoplus_{\boldsymbol m}
p_{\boldsymbol m}\frac{I_{V_{\boldsymbol m}}}{d_{\boldsymbol m}}
\otimes\sigma_{\boldsymbol m}.
\]
Cross-sector terms disappear because the right isotypic spaces are orthogonal. Further physical Gauss constraints remain in the multiplicity vectors. Infinite multiplicities cause no problem: \(\rho_L\) is trace class, the sector weights sum to one, and the entropy identity is interpreted as a sum of nonnegative terms, possibly infinite.

The repeated eigenvalues are
\[
p_{\boldsymbol m}\lambda_j(\sigma_{\boldsymbol m})/d_{\boldsymbol m},
\]
each with repetition \(d_{\boldsymbol m}\). This factor is correct; no extra representation dimension has been omitted or inserted.

### 2.2 Entropy and approximation rank

Starting from BA1's stated marginal law
\[
\Pr(Y_x\le t)\le\min\{1,t^2/\Lambda_\theta^2\},
\qquad Y_x=m_x+1,
\]
the lower bound follows from
\[
\mathbb E\log Y_x
\ge \log\Lambda_\theta
-\int_0^\infty\Pr(Y_x<\Lambda_\theta e^{-s})\,ds
\ge\log\Lambda_\theta-\frac12.
\]
The \(t<1\) event is empty. Thus the calculation also holds when \(\Lambda_\theta<1\), in which case its negative lower bound is simply uninformative. Summing over vertices needs no independence.

For the rank claim, let \(N_{\rm small}=\#\{x:Y_x<L\}\) and \(k=b-\lfloor\delta b\rfloor\). Expectation and Markov give
\[
\Pr(N_{\rm small}>\delta b)\le
\frac{B_\theta L^2}{\delta\beta}.
\]
On the complement, \(d_{\boldsymbol m}\ge L^k\). Since each normalized multiplicity density has operator norm at most one,
\[
\operatorname{Tr}\rho_{L,\rm bad}\le
\frac{B_\theta L^2}{\delta\beta},
\qquad
\rho_{L,\rm good}\le L^{-k}I.
\]
The support of the left reduction of any Schmidt-rank-\(R\) trial has dimension at most \(R\), so its squared overlap is bounded by the bad mass plus \(RL^{-k}\). This verifies BA2.8–BA2.10, with the squared-fidelity wording above. It does not assume that the trial itself is physical.

The result concerns the stated original-edge reduction of the kinetic-Gram vector. It does not identify an algebra-independent entanglement measure, a distillable resource, or a physical mass scale. The absence of a \(\log d_{\boldsymbol m}\) term for one-dimensional \(U(1)\) irreps is a representation-theoretic distinction, not confinement.

## 3. BA3: the block norm is a full angular theorem

### 3.1 The coefficient \(1/2\) is not confined to class functions

On \(SU(2)=S^3\), the degree-\(n\) hyperspherical harmonics are
\[
(\sin\chi)^\ell C_{n-\ell}^{\ell+1}(\cos\chi)
Y_{\ell a}(\omega),\qquad 0\le\ell\le n.
\]
Their angular multiplicities sum to \((n+1)^2\), the full Peter–Weyl degree-\(n\) dimension. For \(k=n-\ell\) and \(\lambda=\ell+1\), Gegenbauer recurrence and the norm ratio give the normalized raising coefficient
\[
a_{n\ell}
=\frac12\sqrt{
\frac{(n-\ell+1)(n+\ell+2)}{(n+1)(n+2)}
}
=\frac12\sqrt{1-\frac{\ell(\ell+1)}{(n+1)(n+2)}}.
\]
Thus \(a_{n\ell}\le1/2\) on **every** angular block; the radial block saturates the bound. Multiplication changes only \(n\mapsto n\pm1\).

The Haar lift \(Tf(U,g)=f(R_{L,x}(g)U)\) is an isometry by Haar invariance and intertwines the central partial-charge projections with degree projections in \(g\). For fixed \(U\), a switching plaquette is \(\operatorname{Re}(gH_U)\) or \(\operatorname{Re}(g^{-1}H_U)\). Translation and inversion preserve the harmonic degree spaces, so the full coefficient bound applies uniformly in \(U\) and then integrates by Fubini. This remains valid when the partial action has stabilizers; freeness was not required for the isometry.

Central partial-charge projections commute with the full Gauss action, while \(W_p\) is gauge invariant. Restriction to the actual physical subspace is therefore legitimate. The resulting statement is
\[
Q_jW_pQ_m=0\quad(j\ne m\pm1),\qquad
\|Q_{m+1}W_pQ_m\|\le\frac12.
\]
There is no hidden replacement of the original-link function space by class functions.

### 3.2 Positive form, multiplicity coherence and atom bound

With \(B_m=2Q_{m+1}W_pQ_m\), \(\psi_m=Q_m\psi\), and \(\|\psi\|=1\), the verified exact form is
\[
d_p(\psi)=\frac12\|\psi_0\|^2+
\frac12\sum_{m\ge0}
\left[
\|\psi_{m+1}-B_m\psi_m\|^2+
\|(I-B_m^*B_m)^{1/2}\psi_m\|^2
\right].
\]
Expansion gives \(1-\operatorname{Re}\sum_m
\langle\psi_{m+1},B_m\psi_m\rangle\), exactly \(1-\langle W_p\rangle\).
Contraction of \(B_m\) and square summability justify the infinite sums.

Writing \(u_m=\|\psi_m\|\), the scalar part is
\[
\frac12\left[u_0^2+\sum_{m\ge0}(u_{m+1}-u_m)^2\right].
\]
The remaining terms measure actual vector alignment and loss under \(B_m\); they preserve all within-sector phases and multiplicities. They are not a scalar independent-charge substitute.

After zero extension to negative integers, \(\|\Delta u\|_2^2\le2d_p(\psi)\). Telescoping \(u_j^2\) from both ends, then using
\(\|\operatorname{shift}u+u\|_2\le2\), gives
\[
\sup_m\|Q_m\psi\|^2\le\sqrt{2d_p(\psi)}.
\]
The two-sided telescoping is essential for the constant. Infinite tails vanish because \(u\in\ell^2\).

The finite-label bound and Shannon lower bound follow from this atom estimate. The window-to-Rayleigh optimization
\[
\theta+s\sqrt{\frac{2C_*}{\theta\beta}}
\]
has minimizer \(\theta=(C_*s^2/(2\beta))^{1/3}\) when admissible and value \(3\theta\), clipped at one. It needs the claimed family of full-window estimates; a vacuum-only input does not justify that step.

### 3.3 Phase-gradient inequality

For \(U_\phi=\sum_m e^{i\phi_m}Q_m\), remove the common phases in each direct-sum term of the positive form before using the triangle inequality. Only the \(B_m\psi_m\) part changes. Its additional squared norm is at most
\[
\left(\sup_m|e^{i\phi_{m+1}}-e^{i\phi_m}|\right)^2
\sum_m\|B_m\psi_m\|^2\le s_\phi^2.
\]
The factor \(1/2\) in the form consequently gives
\[
\sqrt{d_p(U_\phi\psi)}
\le\sqrt{d_p(\psi)}+\frac{s_\phi}{\sqrt2}.
\]
This is valid separately for every original plaquette switching at the same vertex. A plaquette with both incident links on the same side is unchanged by that partial gauge action; a plaquette not touching the vertex is also unchanged. The ordinary-period assumption ensures that the original plaquettes have distinct vertices, avoiding degenerate short-period incidences.

## 4. R2: exact countable phase closure and all-face scope

Let \(p_m=\|Q_m\Omega\|^2\), \(\sum p_m=1\), and
\(\delta=\sup p_m\le1/(4\pi)\). The function
\[
f(R)=\sum_m2\arcsin[p_m/(2R)],
\qquad R\in[1/(2\pi),1/\pi],
\]
is continuous by a uniform summable bound proportional to \(p_m\).
At the lower endpoint \(f\ge2\pi\); at the upper endpoint
\[
f\le\pi/\sqrt{1-1/64}<2\pi.
\]
Therefore the required radius exists. No finite-support truncation or approximate phase closure is needed.

For
\[
\alpha_m=2\arcsin[p_m/(2R)],\qquad
\vartheta_m=\sum_{j<m}\alpha_j,\qquad
e^{i\phi_m}=i e^{i(\vartheta_m+\alpha_m/2)},
\]
the exact identity
\[
p_me^{i\phi_m}
=R(e^{i\vartheta_{m+1}}-e^{i\vartheta_m})
\]
telescopes. Absolute convergence follows from \(\sum p_m=1\), and
\(\vartheta_\infty=2\pi\), so \(\sum p_me^{i\phi_m}=0\). Zero-probability labels are harmless with the same definition.

Since \(p_m/(2R)\le1/4\),
\[
\alpha_m\le\frac{8\pi}{\sqrt{15}}p_m<7p_m,\qquad
|\phi_{m+1}-\phi_m|
=\frac{\alpha_m+\alpha_{m+1}}2\le7\delta.
\]
This proves the stated uniform adjacent-phase bound with the actual countably supported vacuum probabilities, in their original charge ordering.

Consequently \(v=U_\phi\Omega\) is normalized, physical, and **exactly orthogonal** to \(\Omega\). Because \(U_\phi\) acts only on the left original-edge factor, the right reduced state is unchanged. Schur invariance of the left reduced state makes it commute with each \(Q_m\), so the left reduced state is also unchanged. All joint boundary-charge projectors commute with \(U_\phi\); their joint law is unchanged. These claims concern reduced states, not an unchanged joint purification.

Choose any one switching face to obtain
\(\delta\le\sqrt{2C_{\rm vac}/\beta}\). For every other switching face at the chosen vertex, its own vacuum deficit and BA3's phase bound give
\[
\sqrt{d_p(v)}
\le\sqrt{C_{\rm vac}/\beta}
+7\sqrt{2C_{\rm vac}/\beta}/\sqrt2
=8\sqrt{C_{\rm vac}/\beta}.
\]
All remaining faces commute with the phase unitary. Thus the bound
\[
\langle v,(1-W_p)v\rangle\le64C_{\rm vac}/\beta
\]
does cover **every original spatial plaquette**, including the other faces crossing the cut at the chosen vertex. No boundary-face average or independence hypothesis is substituted.

Since the true Perron vector lies in \(v^\perp\),
\[
\|P_{v^\perp}G^NP_{v^\perp}\|=\lambda_0(G)^N.
\]
The Rayleigh denominator is at most this value, so the displayed rank-one deflation certificate cannot be below one. This is an exact obstruction to that reference direction.

**No physical low-energy conclusion follows.** The argument does not put \(v\) in \(F_\theta\), bound its expectation of the physical logarithmic Hamiltonian, or estimate its actual-time centered propagation. Small spatial magnetic deficits, unchanged separate-region states and small adjacent charge phases do not supply those missing kinetic and long-time estimates. The proof correctly says this.

## 5. Late incoming work and exact deduplication boundaries

The incoming report and proof paths below were read for comparison. The PKR and BDR main reports were read, together with PKR's positive-kernel README and MN2's full fixed-off-well proof. This is a scope comparison, not an independent audit of all seventeen PKR process cards. The late BCV **IR4, BC3 and BC1 cards were read in full**.

Relevant pinned incoming checkpoints:

- ETD40-PKR: `379d88ab860c9cfe90062f938a9e54e7a975316b`; [main report](../../ETD40-POSITIVE-KERNEL-RELATIVE-FRAME.md).
- ETD40-BDR: incoming integration `d40e0478e61623c76158b1da538c68f610002103`; [main report](../../ETD40-BDR-JOINT-BOUNDARY-RANK-DRESSED-TRIAL.md).
- ETD41-BCV: proof checkpoint `b240c08e5058f83be01b110d23629f8db59e35bf`; later integrated head `aa3c6a9` supplied by the parent. [IR4](../../boundary-coherence-20261209/ir_obstruction/IR4-QUADRATIC-PHASE-BUDGET.md), [BC3](../../boundary-coherence-20261209/root/BC3-ACTUAL-VACUUM-SCHMIDT-COST.md), [BC1](../../boundary-coherence-20261209/root/BC1-ACTUAL-HEAT-DRESSED-VACUUM.md).

### 5.1 BA2 and BDR

BDR-R1 already returns actual thermal-charge Schur pairing, entropy and rank obstruction on the original-edge cut. BA2's local constants and presentation do not justify a second event for that same substantive return. The parent's conservative decision to assign BA2 zero retained novelty is supported.

BDR-R2 further uses joint partial-Haar tree uncertainty on a two-plane cut and obtains a stronger leading rank exponent under its stated growing-cut hypotheses. That incoming theorem is preserved; it is not supplied or re-counted by BA2. This review verifies BA2's algebra without adjudicating the complete proof of BDR-R2.

### 5.2 IG comparison

| Local result | Shared material receiving zero novelty credit | Distinct return not found in the incoming cards read |
| --- | --- | --- |
| IG1 | Gaussian determinant integration; standard pair Schmidt/Mehler formulas; the fact that many fixed local errors can destroy global overlap. BDR-R3/R4 already demonstrate correlated-trial repair and product accumulation in actual fixed cells. BCV-IR4 independently treats full noncommuting **quadratic phases**. | IG1 treats real positive **precision** mismatch, including noncommuting trial precision, relates full Rayleigh and squared fidelity through the **paid complete heat budget**, gives the logarithmic-relative-covariance Hilbert–Schmidt criterion, and constructs full-mode spatial-pair repair with exact retained/omitted pair factors. It does not claim the determinant technology itself as new. |
| IG2 | Mehler diagonalization, true transfer propagation as a preparation, and filtering when a gap and initial overlap are already known. BDR-R4 pays logarithmic depth in the number of separable gapped bouquet cells. PKR native powers also use genuine propagation. | The complete coupled periodic lattice, including its massive zero mode, is integrated through actual Dirichlet/Neumann layers from non-\(L^2\) seeds. Its exact products \(F=\mathcal Z(4\ell)^{-1/2}\), \(R=[\mathcal Z(4\ell+2t)/\mathcal Z(4\ell)]^{1/2}\) give fixed-positive-physical-depth reserve and the shrinking-depth cost \(-\log F\sim\pi^2L^3/(11520\ell^3)\). Neither BCV-IR4 nor BC3 contains this construction or scaling. |
| IG3 | General warnings that local coordinates or an approximate covariance do not determine a full vacuum. | The specified fixed-lattice-range translation-invariant precision obstruction and the fixed-depth centered Gaussian circuit covariance obstruction, with their all-mode cutoff prices and explicit excluded classes, were not found in the incoming cards read. |
| IG4 | The already inherited Maxwell/free-field countercontrol and heat-budget warning. | Complete compact Maxwell torons, all electric and magnetic flux sectors, the full physical gap and the explicit toron prepared-state Rayleigh/fidelity distinction are not supplied by the compared incoming cards. A soft transverse oscillator, as used in BCV-IR4, does not replace those missing sectors. |

Two distinctions deserve emphasis.

First, BCV-IR4 keeps the **entire amplitude law exactly equal to the vacuum's** and changes a complex quadratic phase. Its noncommuting determinant
\[
\mu_\tau(A)=
\det\!\left[I+K_\tau K_\tau^*\right]^{-1/2}
\]
and complete centered-source loss are a separate return from IG1's real Gaussian precision error. Their common use of a global Frobenius-type budget is standard mechanism credit only. Calling either result merely “Gaussian accumulation” would erase the different hypothesis and actual loss being proved.

Second, BCV-BC3 proves an actual **compact \(SU(2)\) four-edge Gram-vacuum** approximation cost: two-path squared Schmidt values
\[
e^{-uC_n}/Z,\quad\text{each repeated }(n+1)^2,
\]
and optimal rank \(\Theta_\varepsilon(\beta^{3/2})\), transferred from BC1's explicit heat trial by full-vector convergence. It correctly confines its entropy asymptotic to the trial. This is a valuable original-group theorem; it is not IG1's spatial Gaussian covariance-pair formula or IG2's many-mode preparation-depth theorem. General Schmidt optimality and representation orthogonality receive no new IG credit.

PKR-MN2 likewise has a different time scope: fixed off-well nodes lose the **single-step**, fixed-graph actual magnetic Perron scale. Its explicit warning that long actual propagation can align such columns is consistent with IG2; it is not a no-go for fixed positive physical-time preparation. PKR's native order, source-energy admission and sharp full-sector inertia are distinct from constructing the specific Gaussian slab states.

Within the stated reading scope, no exact duplicate of the retained IG1–IG4 theorem returns was found. This is a recommendation about specific returns, not a request to maintain a predetermined event total. Final round deduplication remains with the parent, including later arrivals and the separate R1/BA3 comparisons.

## 6. Review disposition

The reviewed BA2/BA3/R2 deductions can be integrated with their displayed inherited hypotheses and the two wording clarifications above. Their strongest conclusion here is a concrete failure of local-curvature and separate-region data to identify the coherent joint vacuum. It is **not** a failure or proof of the physical mass gap.

This review adds **zero events**, does not promote draft results to independent-review status, and does not modify the frozen proof or computation packet. The new file is a review addendum outside the pre-existing frozen checksum manifest.

Read-only preservation check: `sha256sum -c SHA256SUMS` passed for all 12 entries in the original frozen IG manifest. The added review is not inserted into that frozen manifest; the parent may include it in the new round-level manifest.
