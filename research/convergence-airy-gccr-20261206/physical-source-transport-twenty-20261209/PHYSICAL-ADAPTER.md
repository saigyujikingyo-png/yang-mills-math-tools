# Exact source-law adapter and the next quantitative acceptance condition

**PROVED-DRAFT**, direct composition of displayed results. This file is
counted **zero** additional ETD events.

Let \(A=M P_GK_\beta M\) be the actual finite physical Wilson transfer,
\(A\Omega=\lambda_0\Omega\), \(\|\Omega\|_{L^2(dU)}=1\),
\(\pi=\Omega^2dU\), and
\[
P f=\Omega^{-1}(A/\lambda_0)(\Omega f).
\]
The unitary \(\psi\mapsto f=\psi/\Omega\) maps the Haar physical
wavefunction space to the physical subspace of \(L^2(\pi)\).
Centering means \(\psi\perp\Omega\), not zero Haar mean.

## Local source bounds survive the correct change of law

Multiplication by an original configuration event commutes with this
unitary. Therefore L1–L3's bounds
\[
\|1_B E_\theta^{\rm Haar}\|^2\le\eta
\]
are precisely the corresponding \(\pi\)-source bounds on
\(E_\theta^\pi=1_{[\theta,1]}(P)\). No approximation of \(\Omega\),
conditional cap division or rare source denominator is introduced.

For \(r\) copies, the Haar image of EX4's lift \(J_rf\) is
\[
\frac1{\sqrt{r-1}}\sum_{j=1}^r v_j\,
\Omega\otimes\cdots\otimes\psi_j\otimes\cdots\otimes\Omega .
\]
If \(\psi\in\operatorname{Ran}E_\theta^{\rm Haar}\), then this vector
lies in \(\operatorname{Ran}(E_\theta^{\rm Haar})^{\otimes r}\).
The union of bad events in the \(r\) original copies consequently has
squared source norm at most \(r\eta\):
\[
\|1_{\cup_jB_j}(E_\theta^{\rm Haar})^{\otimes r}\|^2\le r\eta .
\]
This uses the product of complete
independent replicas, never independence of interacting regions within
one Wilson copy.

For arbitrary original sources and a true propagation length \(N\),
the spectral split gives
\[
\|1_B P^N\|^2\le\eta+\theta^{2N}.
\]
For example, write the two input spectral pieces as orthogonal vectors
and bound their output norms by \(\sqrt\eta\) and \(\theta^N\);
Cauchy–Schwarz in that two-component input space gives the formula.
The replica union gives \(r(\eta+\theta^{2N})\).
These are additive operator errors, not probabilities after dividing
by an arbitrarily small propagated-source norm.

## A moving observable still has a Perron factor

L5 controls the Haar-wavefunction action
\[
(\mathcal U_\Phi\psi)(U)
=\frac{M(U)}{M(\Phi(U))}\psi(\Phi(U)).
\]
In the stationary observable representation this becomes
\[
\Omega^{-1}\mathcal U_\Phi(\Omega f)
=\frac{M(U)\Omega(\Phi(U))}
       {M(\Phi(U))\Omega(U)}\,f(\Phi(U)).
\]
The displayed factor cannot be dropped. The incoming GS5 rational-cap
obstruction is therefore respected: L5 is not a theorem that a
polynomial or smooth Haar wavefunction gives a uniformly harmless
Perron-divided conditional observable.

## Full-source physical-time acceptance

For fixed \(r\ge2\), let \(\mathcal T_N^{(r)}\) be EX4's exact admitted
replica channel. It is built from the original complete \(N\)-step slab,
with actual positive scalar majorant \(Q_N^{(r)}\), actual matrix
posterior \(R_N^{(r)}\), and source lift \(J_r\).
Use EX3 with \(B=\mathcal T_N^{(r)}\), \(D=Q_N^{(r)}\), \(m=1\).
Write its two nonnegative terms as
\[
\mathcal L_N(F)=\int F^*[I-\mathcal C_N(I)]F\,d\pi^r,\qquad
\mathcal E_N(F)=
\frac12\int \pi^r(dx)Q_N^{(r)}(x,dy)Q_N^{(r)}(x,dz)
\|R_N^{(r)}(x,y)F(y)-R_N^{(r)}(x,z)F(z)\|^2 .
\]
The subscript \(N\) here denotes one complete physical slab; it is not
a separate algorithmic exchange time. Exact matching gives
\[
\mathcal L_N(J_rf)+\mathcal E_N(J_rf)
=\|f\|_\pi^2-\|P^Nf\|_\pi^2. \tag{A1}
\]

Choose a physical energy threshold \(E_*>0\),
\(\theta(a)=e^{-aE_*}\), and \(N(a)a\to\tau>0\).
A sufficient next input is a uniform number \(0<\delta\le1\) such that
\[
\boxed{\quad
\mathcal L_N(J_rf)+\mathcal E_N(J_rf)\ge\delta\|f\|_\pi^2
\quad\text{for all }f\in
\operatorname{Ran}E_{\theta(a)}^\pi\cap1^\perp .
\quad} \tag{A2}
\]
Every neutral and charged direction in that complete range is included.
Spectral calculus then gives
\[
\boxed{\quad
\|P^N|_{1^\perp}\|
\le\max\{\sqrt{1-\delta},e^{-aNE_*}\}<1
\quad} \tag{A3}
\]
uniformly once \(aN\) is bounded below. The high-energy complement is
paid exactly, not assumed negligible from a finite polynomial degree.
If only a finite source family is computed, its missing range must
still be paid by a valid completion bound.

Equation (A2) is **OPEN** for the actual four-dimensional isotropic
Wilson model along refinement. L1–L5 supply several original-source
estimates compatible with it. EX2 proves that keeping only
\(\mathcal L_N\) can miss all the loss in a gapped control.
ETD36-LER's thermal envelope and ETD37's spatial conditional-variance
criterion can be used only with their true trace, outer-law and
projection-angle prices.

Even a future proof of (A3) at the required finite physical box would
still need the stipulated spatial extension, vacuum/source matching
and continuum construction. This packet does not equate a replica
permutation with ETD27's magnetic category.
