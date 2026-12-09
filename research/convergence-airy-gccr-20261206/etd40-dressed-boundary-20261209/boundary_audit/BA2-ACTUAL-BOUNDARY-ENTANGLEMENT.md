# BA2 — actual thermal charges force cross-cut representation pairing

**Status:** PROVED-DRAFT conditional on BA1's actual complete-window curvature input. One separate obstacle/retrieval/return event; the entropy and Schmidt-fidelity bounds are linked conclusions of one exact representation decomposition. This does not prove long-distance contraction.

## 1. Which Hilbert-space split is being measured

Partition the ORIGINAL spatial link coordinates into `L` and `R`, with the Haar tensor product

\[
\mathcal H_{\rm raw}=L^2(SU(2)^{L})\otimes L^2(SU(2)^R).
\]

The actual physical Gauss space embeds isometrically in this tensor product; it is not itself a tensor product of independently gauge-neutral spaces. Fix `b>=1` mixed vertices at which some crossing original plaquette switches from `L` to `R`. No separation between these vertices is needed below; each uses its own one-switch BA1 bound.

Let `psi` be any unit vector in the actual kinetic Gram window `F_theta` of ETD39 and define `rho_L=Tr_R |psi><psi|`. Entropy and Schmidt rank in this note refer to that stated original-edge split of the **kinetic Gram vector**. They are not claims of algebra-independent gauge entanglement, operationally distillable entanglement, or an automatic statement about a different coordinate representative under the polar map.

Set

\[
B_\theta=\frac{3c_H^{2/3}C_*}{\theta},\qquad
\Lambda_\theta=\sqrt{\beta/B_\theta},\qquad
c_H=\frac{4\sqrt2}{3\pi}.
\]

BA1 gives, for every selected mixed vertex and every real `t>=1`,

\[
\Pr_\psi(m_x+1\le t)\le
\min\{1,t^2/\Lambda_\theta^2\}.
\tag{BA2.1}
\]

For `t<1` the event is empty, so the same upper bound remains valid. All charge probabilities are computed in the same true vector `psi`; neither vertex independence nor an external charge law is assumed.

## 2. Exact representation and multiplicity decomposition

The selected boundary group is `B=SU(2)^b`. Its actions on the two link factors are `R_L(g)` and `R_R(g)`. They obey

\[
(R_L(g)\otimes R_R(g))\psi=\psi.
\]

Decompose the two unitary compact-group representations into irreducibles and their full multiplicity spaces:

\[
\mathcal H_L=\bigoplus_{\boldsymbol m}
V_{\boldsymbol m}\otimes\mathcal M_{L,\boldsymbol m},\qquad
\mathcal H_R=\bigoplus_{\boldsymbol m}
V_{\boldsymbol m}^*\otimes\mathcal M_{R,\boldsymbol m},
\]

where `dim V_(bold m)=d_(bold m)=prod_x(m_x+1)`. Multiplicity spaces may be infinite. Any further Gauss constraints are still imposed on `psi`; they are not discarded by writing this decomposition.

Invariance pairs equal boundary irreducibles through their normalized singlet. Thus

\[
\psi=\bigoplus_{\boldsymbol m}
|\mathrm{singlet}_{\boldsymbol m}\rangle\otimes\psi_{\boldsymbol m},
\quad p_{\boldsymbol m}=\|\psi_{\boldsymbol m}\|^2,
\quad\sum p_{\boldsymbol m}=1.
\tag{BA2.2}
\]

Tracing the complete right factor gives the exact state

\[
\boxed{\rho_L=\bigoplus_{\boldsymbol m}
p_{\boldsymbol m}\frac{I_{V_{\boldsymbol m}}}{d_{\boldsymbol m}}
\otimes\sigma_{\boldsymbol m},}
\tag{BA2.3}
\]

where each `sigma` is the actual normalized multiplicity reduction. There is no projection onto a chosen intertwiner, no replacement of the multiplicity density by a scalar, and no deletion of phases inside `psi_(bold m)`. An equivalent proof uses invariance of `rho_L` and Schur's lemma, with the full compact product group.

The eigenvalues in one sector are `p_(bold m) lambda_j(sigma_(bold m))/d_(bold m)`, each repeated `d_(bold m)` times. This normalization matters for both conclusions below.

## 3. A uniform actual representation-entropy lower bound

The nonnegative entropy decomposition, valid in the extended sense if some term is infinite, is

\[
S(\rho_L)=H(p)+\sum_{\boldsymbol m}p_{\boldsymbol m}
\left[\log d_{\boldsymbol m}+S(\sigma_{\boldsymbol m})\right].
\tag{BA2.4}
\]

To lower-bound its representation part, let `Y_x=m_x+1`. By (BA2.1),

\[
\begin{aligned}
\mathbb E_\psi\log Y_x
&\ge\log\Lambda_\theta
-\mathbb E_\psi[\log(\Lambda_\theta/Y_x)]_+\\
&\ge\log\Lambda_\theta
-\int_0^\infty e^{-2s}\,ds
=\log\Lambda_\theta-\frac12.
\end{aligned}
\]

If `Lambda_theta<1`, the right side is negative and the same inequality is still valid. Summing over vertices requires no independence. Therefore

\[
\boxed{S(\rho_L)\ge
\sum_x\mathbb E_\psi\log(m_x+1)
\ge\frac b2\log\beta-
\frac b2\bigl(\log B_\theta+1\bigr).}
\tag{BA2.5}
\]

The trivial nonnegative lower bound can be applied when the displayed right side is negative. The constant is uniform in the spatial volume and in every unit vector of the actual fixed-theta window, subject to the inherited geometry and draft hypotheses. An entropy-only conclusion would not control approximation rank; that issue is paid next.

## 4. Actual finite-Schmidt-rank fidelity obstruction

Let `0<delta<1`, `L>1`, and `k=b-floor(delta b)`. Under the genuine joint charge law, define

\[
N_{\rm small}=\#\{x:m_x+1<L\}.
\]

Expectation and Markov alone give

\[
\Pr_\psi(N_{\rm small}>\delta b)
\le\frac{B_\theta L^2}{\delta\beta}.
\tag{BA2.6}
\]

On its complement, at least `k` factors of `d_(bold m)` are at least `L`, hence `d_(bold m)>=L^k`. Split (BA2.3) into the corresponding good and bad charge blocks. Their reductions obey

\[
\operatorname{Tr}\rho_{L,\rm bad}\le\frac{B_\theta L^2}{\delta\beta},
\qquad 0\le\rho_{L,\rm good}\le L^{-k} I.
\tag{BA2.7}
\]

For any unit trial vector `v` of Schmidt rank at most `R` in the original-edge tensor product, its left support has rank at most `R`. Cauchy–Schwarz on that support, followed by (BA2.7), proves

\[
\boxed{|\langle v,\psi\rangle|^2
\le\min\left\{1,
\frac{B_\theta L^2}{\delta\beta}+R L^{-k}\right\}.}
\tag{BA2.8}
\]

The trial need not itself be gauge invariant. This is a norm/fidelity bound, not merely an entropy comparison. Optimizing in `L` is permitted, but a useful explicit choice is `L=sqrt(epsilon delta beta/B_theta)>1`. Then

\[
\boxed{|\langle v,\psi\rangle|^2\le
\varepsilon+R\left(\frac{B_\theta}{\varepsilon\delta\beta}\right)^{k/2}.}
\tag{BA2.9}
\]

For overlap at least `1-eta`, with `epsilon+eta<1`, it is necessary that

\[
R\ge(1-\eta-\varepsilon)
\left(\frac{\varepsilon\delta\beta}{B_\theta}\right)^{k/2}.
\tag{BA2.10}
\]

This excludes insufficient raw Schmidt capacity even when a trial family is allowed arbitrary charge probabilities and arbitrary bulk vectors. It does not exclude symmetry-adapted constructions that encode the invariant representation pairing exactly and reserve numerical resources for the multiplicity spaces. Such constructions still owe their actual magnetic amplitudes and long-scale contraction.

## 5. Source retrieval, non-Abelian distinction and limits

After the separate BA2 trigger, read the original proof in Soni–Trivedi, *Aspects of entanglement entropy for gauge theories*, JHEP 01 (2016) 136, §2.2, equations (2.17)–(2.30), printed pp.7–9, including rendered p.8. Its partition of original links has exactly the boundary fusion interpretation used here:

https://scoap3-prod-backend.s3.cern.ch/media/files/13597/10.1007/JHEP01(2016)136_a.pdf

Read the comparison proof in Donnelly, *Decomposition of entanglement entropy in lattice gauge theory*, arXiv:1109.0036v2 (26 April 2012), §II, equations (18)–(32). His split-link geometry is different; only the explicit group-representation normalization argument is used as a cross-check:

https://arxiv.org/pdf/1109.0036

The decomposition is inherited mathematical structure, not claimed new. The return is the actual complete-Wilson-window logarithmic-in-beta lower bound and its all-vector Schmidt-fidelity consequence, using BA1 rather than a postulated charge distribution.

For U(1), all irreducible dimensions equal one. The representation contribution in (BA2.4) is zero, so this particular non-Abelian pairing cost has no Abelian analogue. U(1) can still have charge Shannon entropy, multiplicity entropy and massless propagation; the present distinction is kinematical, not proof of confinement. Similarly, ultraviolet boundary entanglement and large raw Schmidt rank coexist with a positive mass gap in massive controls. Neither large entropy nor its divergence proves a small or a large physical gap.

The missing task remains a joint boundary **vector or subspace with the correct coherent magnetic amplitudes**, a paid actual Perron-relative Rayleigh reserve, and complete nonvacuum contraction at fixed physical time. This note supplies a necessary resource constraint, not those missing dynamics.
