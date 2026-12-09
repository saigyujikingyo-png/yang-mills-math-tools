# BC3 — Both exact marginals can conceal a failed Wilson vacuum phase

**PROVED-DRAFT; Rayleigh/full-window conclusions CONDITIONAL on (O).**
The same-marginal identity itself is unconditional. This is a construction
inside the original full interacting Wilson Hilbert space, not an
independent-face substitution.

## Obstacle and source return

Suppose the thermal charge labels, representation carriers, and even both
complete block states have been retained. They still need not determine
the cross-boundary phase. Van Acoleyen et al., arXiv:1511.04369v2,
pages 2–3, equation (1) and its complete preceding proof, show why local
gauge-preserving observations cannot detect coherence between boundary
superselection sectors. We use that mechanism to construct an explicit
wrong phase whose **original Wilson Rayleigh weight** can be bounded.
The source did not prove this Wilson bound.

## 1. A partial center rotation stays in the actual physical space

Choose a mixed vertex \(x\) and an original crossing face \(p\) that
switches from an \(L\)-edge to an \(R\)-edge at \(x\). Put
\[
U_x=R_{L,x}(-I),\qquad U_x^*=U_x,\qquad U_x^2=I.
\tag{1}
\]
On each affected original link it multiplies the SU(2) variable by \(-I\).
Since this element is central, \(U_x\) commutes with every original
vertex gauge action, including at \(x\) and at neighboring endpoints.
Thus it preserves the full Gauss physical space. It commutes with every
other boundary partial action and its isotypic projections. Global
electric center transformations are also products of link signs, so
\(U_x\) commutes with each of them. No electric sector is changed.

On the decomposition of BC1, its action is exactly
\[
U_x\big|_{\mathbf m}=(-1)^{m_x}I.
\tag{2}
\]
This is the doubled-spin convention; confusing \(m\) with ordinary spin
would give the wrong sign. The crossing face has one of its two incident
links at \(x\) in \(L\), so
\[
U_x W_p U_x=-W_p.
\tag{3}
\]
Other crossing faces can also be changed. They remain in \(G\), and are
not removed from the proof or action. Equation (3) is one witness only.

## 2. Exactly identical two-sided data

Let \(\psi\) be any normalized physical vector and let
\(\widetilde\psi=U_x\psi\). In (2) of BC1, this multiplies
\(\zeta_{\mathbf m}\) by \((-1)^{m_x}\). Therefore it preserves:

- every joint probability \(p_{\mathbf m}\) of all boundary charges;
- every conditional multiplicity density
  \(|\zeta_{\mathbf m}\rangle\langle\zeta_{\mathbf m}|\), including
  its left/right correlations;
- the COMPLETE reduced density matrices \(\rho_L\) and \(\rho_R\), not
  merely their spectra or entropies;
- all global electric labels present in \(\psi\).

The equality \(\widetilde\rho_L=\rho_L\) also follows immediately from
\(\widetilde\rho_L=U_{L,x}\rho_LU_{L,x}^*\) and the block form (3) of
BC1. The right marginal is unchanged by any left unitary. Consequently
all products of separate one-side observables have equal expectations
whenever they preserve the boundary charge sectors. Crossing observables,
such as \(W_p\), distinguish the two states.

## 3. The wrong phase leaves the entire actual low window

Let \(E=\mathbf1_{\{W_p>0\}}\) as a multiplication operator on the
original Haar space. The set \(W_p=0\) has Haar measure zero, so it is
irrelevant for all these \(L^2\) statements. Since \(1-W_p\ge1\) on
\(E^c\), (O) implies
\[
\|(I-E)F_\theta\|\le\sqrt{C_{\rm occ}/(\theta\beta)}.
\tag{4}
\]
By (3), \(EU_x=U_x(I-E)\), almost everywhere. For unit
\(\phi\in F_\eta\) and \(\psi\in F_\theta\), splitting their inner
product with \(E,I-E\) gives
\[
\begin{aligned}
|\langle\phi,U_x\psi\rangle|
&\le\|EU_x\psi\|+\|(I-E)\phi\|\\
&\le\sqrt{C_{\rm occ}/(\theta\beta)}
          +\sqrt{C_{\rm occ}/(\eta\beta)}.
\end{aligned}
\]
Hence
\[
\boxed{\|F_\eta U_xF_\theta\|
\le\min\{1,\sqrt{C_{\rm occ}/(\theta\beta)}
                   +\sqrt{C_{\rm occ}/(\eta\beta)}\}.}
\tag{5}
\]
This proves a complete-window statement with every linear combination
retained. No Perron density bound and no independent exterior sampling
enter.

Take the actual kinetic-image vacuum \(\psi_0\), with
\(G\psi_0=\lambda_0\psi_0\), and define
\[
r_x=\lambda_0^{-1}\langle U_x\psi_0,G U_x\psi_0\rangle.
\]
The spectral split of BC2 and (5) give, for every \(0<\theta\le1\),
\[
0\le r_x\le
\min\{1,\theta+2C_{\rm occ}/(\theta\beta)
                      +2C_{\rm occ}/\beta\}.
\tag{6}
\]
For \(\beta\ge2C_{\rm occ}\), take
\(\theta=\sqrt{2C_{\rm occ}/\beta}\). Then
\[
\boxed{r_x\le
2\sqrt{2C_{\rm occ}/\beta}+2C_{\rm occ}/\beta\longrightarrow0.}
\tag{7}
\]
The original state has Rayleigh ratio exactly one; the new state has the
same two marginals and all the same boundary-charge data, but its ratio
vanishes. Thus those data cannot by themselves certify a positive true
Perron reserve. This excludes a specific class of phase-blind trial
construction criteria. It does not exclude correctly coherent charged
trial families.

The simpler overlap bound
\[
b_x=\langle\psi_0,U_x\psi_0\rangle,\qquad
|b_x|\le2\sqrt{C_{\rm occ}/\beta}
\tag{8}
\]
only uses the vacuum occupation input and therefore has the stated
vacuum-only AT2 variant without the full-window reflection-positivity
dependency. In the actual vacuum, the boundary parity probabilities are
\((1\pm b_x)/2\). Keeping only one local parity discards asymptotically
half of the vacuum norm even if every spin within that parity is retained.

## 4. Exact phase-energy curve; a corollary, not another ETD event

Write \(Q_\pm=(I\pm U_x)/2\), \(a=Q_+\psi_0\),
\(b=Q_-\psi_0\), and
\(\psi_t=a+e^{it}b\). These normalized vectors again have the same
two marginals. The vacuum eigenvalue equation implies
\(\langle a,Gb\rangle\in\mathbb R\), and subtraction of the
\(t=0\) and \(t=\pi\) Rayleigh values yields
\[
\boxed{\frac{\langle\psi_t,G\psi_t\rangle}{\lambda_0}
=1-(1-r_x)\sin^2(t/2).}
\tag{9}
\]
For the actual physical Hamiltonian
\(H_a=-a^{-1}\log(G/\lambda_0)\), either membership in its energy window
\([0,E_*]\), or the weaker requirement
\(\langle\psi_t,H_a\psi_t\rangle\le E_*\), necessarily implies
\[
\sin^2(t/2)\le\frac{1-e^{-aE_*}}{1-r_x}=O(a).
\tag{10}
\]
For the mean-energy formulation use Jensen's inequality for the spectral
measure of \(H_a\); if its expectation is infinite the hypothesis simply
does not hold. Equation (10) illustrates the required accuracy of this
one ultraviolet phase direction. It is not a lower bound on the energy
of arbitrary long-wavelength physical states.

For completeness, when \(|b_x|<1\) the compression to
\(\operatorname{span}\{a,b\}\) has exact eigenvalue ratios
\[
1,\qquad \frac{r_x-b_x^2}{1-b_x^2}\ge0.
\tag{11}
\]
The lower inequality follows from
\(G\ge\lambda_0|\psi_0\rangle\langle\psi_0|\).
This two-dimensional calculation contains the unknown exact vacuum, so
it is an oracle control, **not** a constructive trial algorithm or the
complete physical second eigenvalue.

## 5. Mandatory controls

The partial sign and cap-separation argument also works in compact U(1)
with the center element \(-1\), whenever the corresponding actual small
curvature input holds. It must not be labeled an SU(2) confinement
mechanism. It concerns cross-cut coherence and is compatible with both
gapped and gapless systems.

A genuinely massive two-mode Gaussian gives a stronger exact control.
Fix the convention
\(S(r)=\exp[r(a_L^\dagger a_R^\dagger-a_La_R)]\) for the two-mode
squeezing unitary and
\(H_r=S(r)(N_L+N_R)S(r)^*\). Its complete gap is exactly one for every
\(r\), and its vacuum has the expansion
\(\psi_r=\sqrt{1-t}\sum_{n\ge0}t^{n/2}|n,n\rangle\),
\(t=\tanh^2r\). A local parity \((-1)^{N_L}\) produces
\(\widetilde\psi_r=S(-r)|0,0\rangle\), with both thermal marginals
unchanged. Their overlap is \((1-t)/(1+t)\). Relative to the true
vacuum, this new state is \(S(-2r)|0,0\rangle\), so a geometric sum gives
\[
\langle\widetilde\psi_r,e^{-\tau H_r}\widetilde\psi_r\rangle
=\frac{1-T}{1-T e^{-2\tau}},\qquad
T=\tanh^2(2r)=\frac{4t}{(1+t)^2}.
\tag{12}
\]
For every fixed \(\tau>0\), the complete nonvacuum norm is
\(e^{-\tau}<1\), yet the same-marginal wrong-phase Rayleigh value
tends to zero as \(t\uparrow1\). This control uses a quadratic
Hamiltonian unitarily equivalent to two massive oscillators, not a
rank-one projector substituted for Gaussian dynamics. The squeezing
formula is the standard two-mode vacuum expansion, also recorded in
Weedbrook et al., arXiv:1110.3234; (12) is its direct spectral sum.
