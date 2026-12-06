# The reduced commutator oscillator and a center-sector obstruction on the full Wilson block

The commutator oscillator in the GCCR handoff has a positive ground-subtracted gap. In the complete gauge-invariant space of the original ordinary Wilson transfer, winding sources give a different weak-bare-coupling scale. For a fixed cubic spatial torus the actual dimensionless transfer gap is \(O_L(\beta^{-1})\). This rules out directly extending a one-well oscillator lower bound of order \(\beta^{-1/3}\) to the entire finite physical space. The variational sources belong to nontrivial electric-flux sectors.

## 1. Independent verification of the reduced oscillator

Write unit quaternions \(U=a+\mathbf u,\ V=b+\mathbf v\), with imaginary parts in \(\mathbb R^3\). The quaternion product gives \(UV-VU=2\mathbf u\times\mathbf v\). By invariance of the Euclidean norm under unit left and right multiplication,
\[
1-\operatorname{Re}(UVU^{-1}V^{-1})
=\tfrac12|UV-VU|^2=2|\mathbf u\times\mathbf v|^2.
\]
For the form of \(H_{\rm mod}=-\kappa\sum_{j=1}^d\Delta_j
+\nu\sum_{i<j}|x_i\times x_j|^2\) on \(\mathbb R^{3d}\), \(d\ge2\), reserve half the kinetic energy. Each ordered pair \(i\ne j\) uses
\[
-\frac{\kappa}{2(d-1)}\Delta_j+\frac{\nu}{2}|x_i\times x_j|^2 .
\]
With \(x_i\) fixed, split \(x_j\) into one axial and two transverse coordinates. The latter are two identical harmonic oscillators. In one dimension \(-A\partial_x^2+B x^2\) has bottom \(\sqrt{AB}\) by completing the square with \(\sqrt A\,\partial_x+\sqrt B\,x\). Thus the two-dimensional bottom here is \(\sqrt{\kappa\nu/(d-1)}\,|x_i|\), and the axial kinetic term is nonnegative. At \(x_i=0\) the claimed lower bound is zero. Fubini and summation of the form bounds give
\[
H_{\rm mod}\succeq -\frac{\kappa}{2}\sum_j\Delta_j
       +\sqrt{\kappa\nu(d-1)}\sum_i |x_i|.                     \tag{1}
\]
The ordered sum uses precisely half of each kinetic term and all the original potential. The argument is on the compactly supported smooth form core and extends by closure. The right side of (1) makes bounded sets in the form norm tight in \(L^2\), and Rellich gives compactness on bounded regions. This proves compact resolvent for the model. The positive Feynman–Kac kernel on the connected Euclidean configuration space makes the ground state simple and strictly positive. Rotation invariance then puts it in the common adjoint-invariant sector. Discreteness and simplicity give a strictly positive excitation gap also in that sector. The unitary dilation \(x=(\kappa/\nu)^{1/6}y\) multiplies both the kinetic and potential terms by \(\kappa^{2/3}\nu^{1/3}\), preserving the sector and scaling the ground-subtracted gap by this same factor.

The constant-link chart of the spatial Wilson action has the displayed quartic commutator term. Restriction to that Haar-null chart does not give a comparison of the full Wilson excitation form. The following calculation tests a proposed comparison on the entire physical space without using that chart.

## 2. Original Wilson Perron and local moment estimates

Fix a periodic cubic spatial torus of side \(L\ge4\), with \(N=3L^3\) spatial links and \(N\) spatial plaquettes. Put
\[
V(x)=\sum_p(1-\operatorname{Re}U_p(x)),\qquad M(x)=e^{-\beta V(x)/2}.
\]
All measures \(dx\) in this section are product probability Haar in the full original spatial link coordinates. Removing only scalar factors from the ordinary raw Wilson transfer gives
\[
\widetilde T_\beta=M K_\beta M,\qquad
K_\beta(x,y)=\prod_e
 \frac{\exp[-\beta|x_e-y_e|^2/2]}{a_\beta},\qquad
a_\beta=\int_{S^3}\exp[-\beta|q-\mathbf1|^2/2]\,dq.
                                                               \tag{2}
\]
This is the normalized temporal electric kernel, with the ordinary magnetic multiplier on each side. The kernel \(K_\beta\) is symmetric stochastic and positive semidefinite. The latter follows by expanding the positive tensor powers of \(x_e\cdot y_e\) in the electric exponential before scalar normalization. It has operator norm one. Let \(\lambda_\beta\) and \(\psi_\beta\) be the true top eigenvalue and positive unit Haar-\(L^2\) eigenfunction of \(\widetilde T_\beta\). The kernel is strictly positive, so the top eigenfunction is simple and invariant under all symmetries used below. In particular it is gauge invariant. The physical transfer on the invariant space is the restriction of this raw transfer, since the exact temporal gauge projection commutes with it. Multiplication by \(\psi_\beta\) gives the ordinary normalized \(P_\beta\) on \(L^2(\pi_\beta)\), \(\pi_\beta=\psi_\beta^2 dx\). All scalar factors removed in (2) cancel in \(P_\beta\).

We will use the raw representative of the exact Perron pair, with joint density
\[
\lambda_\beta^{-1}(M\psi_\beta)(x)K_\beta(x,y)(M\psi_\beta)(y).
                                                               \tag{3}
\]
Its marginals are \(\pi_\beta\). For gauge-invariant observables in either slice, (3) gives the same expectations as the physical gauge-projected pair. One may insert the temporal gauge average and change variables in \(y\), since \(\psi_\beta\), \(M\), and the tested observables are invariant. In particular this choice of representative does not change any physical Dirichlet forms.

### A true Perron seed

Assume \(\beta\ge1\). The Haar measure of the chordal cap \(|q-\mathbf1|\le\eta\le1\) is at least \(\eta^3/48\). Indeed the imaginary ball of radius \(\eta/2\) lies in this cap on the positive hemisphere, the area Jacobian there is at least one, and the normalized area divisor is \(2\pi^2\). Use \(\eta=\beta^{-1/2}\). The \(q_0\) Haar marginal has density \(2\sqrt{1-q_0^2}/\pi\), hence
\[
a_\beta\le \sqrt{2/\pi}\,\beta^{-3/2}\le\beta^{-3/2},
\qquad a_\beta\ge e^{-1/2}\beta^{-3/2}/48 .
\]
For the former, set \(u=1-q_0\), use \(\sqrt{1-q_0^2}\le\sqrt{2u}\), and extend the resulting Gamma integral to infinity. The latter follows by restricting to the cap.

On the product of caps, a spatial plaquette differs from identity by at most \(4\eta\) by telescoping the four unit products. Thus \(V\le8N/\beta\) there. Two configurations in these caps have \(|x_e-y_e|\le2\eta\), so \(K_\beta(x,y)\ge(e^{-2}/a_\beta)^N\). Use the normalized cap indicator as a test for the raw operator. It need not be gauge invariant because the simple raw top eigenfunction is invariant and its eigenvalue equals the physical top. The resulting Rayleigh estimate is
\[
1\ge\lambda_\beta\ge \exp[-A_0 N],\qquad A_0=10+\log48<14.     \tag{4}
\]

### Magnetic and electric moments with no unknown ground-state constants

The Perron equation and \(\|K_\beta\|=1\), \(\|M\|\le1\) imply for \(v\ge0\)
\[
\pi_\beta(V>v)\le\lambda_\beta^{-2}e^{-\beta v}.
\]
Integrate the minimum of this bound and one to get \(E_{\pi_\beta}V\le
(1+2\log(1/\lambda_\beta))/\beta\). The spatial translations and cubic axis permutations act transitively on spatial plaquettes, preserve the operator, and hence preserve the Perron density. Dividing by \(N\) and using (4) gives, for every individual plaquette,
\[
E_{\pi_\beta}(1-\operatorname{Re}U_p)\ \le\ 29/\beta.          \tag{5}
\]

For the actual pair (3), let \(D=\sum_e|X_e-Y_e|^2\). Multiplying its kernel by \(e^{\beta D/4}\) replaces \(K_\beta\) by \((a_{\beta/2}/a_\beta)^N K_{\beta/2}\). The norm of \(K_{\beta/2}\) is one, and \(\|M\psi_\beta\|\le1\), so Jensen gives
\[
\frac{\beta}{4}E D
 \le\log E e^{\beta D/4}
 \le\log(1/\lambda_\beta)+N\log(a_{\beta/2}/a_\beta).
\]
The bound on \(a_\beta\) applies to the upper bound for \(a_{\beta/2}\) even when \(\beta/2<1\), and gives \(a_{\beta/2}/a_\beta\le48 e^{1/2} 2^{3/2}\) with logarithm less than six. By spatial symmetry of (3) each link has the same chord moment. Thus
\[
 E|X_e-Y_e|^2\ \le\ 80/\beta                                  \tag{6}
\]
for every link of the raw representative. Equations (5)–(6) are actual normalized vacuum estimates. The logarithm and the lattice symmetry remove the exponential-in-\(N\) factor of the seed (4).

## 3. Actual winding probes with low excitation form

Fix a base point and let \(H_1,H_2\) be the holonomies around the two positive straight spatial cycles in the first and second coordinate directions. Both start at that point. Define the gauge-invariant real probes
\[
 f_1(x)=\operatorname{Re}H_1,\qquad f_2(x)=\operatorname{Re}H_2,\qquad
 f_{12}(x)=\operatorname{Re}(H_1H_2).
\]
For each axis \(i\), a spatial center twist multiplies by \(-1\) all links of direction \(i\) crossing a fixed transverse plane. Every plaquette contains an even number of affected links, and the electric factor is unchanged under simultaneous twisting of \(x,y\). By uniqueness the true \(\psi_\beta\) is invariant. A once-winding holonomy changes sign under its twist and not the other one. This places the three probes in the distinct characters \((1,0),(0,1),(1,1)\) of the two center twists. In particular each is centered in \(\pi_\beta\). These are physical gauge-invariant states. The twists are global symmetries, distinct from the periodic site gauges used to define the physical Hilbert space.

### A pointwise lower on the combined squared probes

Write \(H_1=f_1+\mathbf u\), \(H_2=f_2+\mathbf v\). Then \(f_{12}=f_1f_2-\mathbf u\cdot\mathbf v\). Direct substitution using unit norms gives
\[
f_1^2+f_2^2+f_{12}^2-2 f_1 f_2 f_{12}
       =1-|\mathbf u\times\mathbf v|^2 .
\]
Since \(2|f_1 f_2 f_{12}|\le f_1^2+f_2^2\), the sum of the three squares is at least \((1-|\mathbf u\times\mathbf v|^2)/2\). This does not assume that any fixed single winding source is large in the vacuum.

There is a simple noncommutative estimate of the cross product using the actual spatial plaquettes. Lift the coordinate \(1,2\) plane through the base point to an \(L\)-by-\(L\) square. Compare the monotone path that moves first in direction one then two with the path in the opposite order. By periodicity their products are \(H_1H_2\) and \(H_2H_1\). Swapping adjacent steps in the two different directions changes the product by a norm of exactly \(|U_p-\mathbf1|\) for the plaquette being crossed. This follows by multiplying the two competing length-two products by unit inverses. Common prefixes and suffixes are isometries. Bubble-sorting the two sets of steps crosses each of the \(L^2\) plaquettes once. The triangle and Cauchy–Schwarz therefore give
\[
 |\mathbf u\times\mathbf v|^2
   =\tfrac14 |H_1H_2-H_2H_1|^2
   \le\frac{L^2}{2}\sum_{p\ {\rm in\ the\ plane}}(1-\operatorname{Re}U_p).
\]
Combining with (5) in the real Perron equilibrium yields
\[
 \sum_{i\in\{1,2,12\}}\|f_i\|_{L^2(\pi_\beta)}^2
 \ge \frac12-\frac{29L^4}{4\beta}\ \ge\ \frac14
 \quad\text{if }\beta\ge29L^4.                                 \tag{7}
\]

### True ground-subtracted Rayleigh estimates

For an ordinary winding product with \(\ell\) link factors, telescoping unit-quaternion products gives
\[
 |f(X)-f(Y)|^2\le \ell\sum_{e\ {\rm in\ the\ path}}|X_e-Y_e|^2.
\]
The tested paths have lengths \(L,L,2L\), with no repeated links. Since \(f\) is physical the exact normalized transfer form is
\[
 d_\beta(f)=\langle f,(I-P_\beta)f\rangle_{\pi_\beta}
           =\tfrac12 E[(f(X)-f(Y))^2].
\]
The expectation can be taken under (3). By (6), \(d_\beta(f)\le40\ell^2/\beta\), and the sum of the three forms is at most \(240L^2/\beta\). The sum of the variances is bounded below by (7), so one of these genuine centered sources has normalized one-step loss at most \(960 L^2/\beta\). In particular
\[
 \boxed{\ \operatorname{gap}(I-P_\beta)\le960 L^2/\beta
            \quad(\beta\ge29L^4).\ }                          \tag{8}
\]
If \(P_\beta=e^{-a H_{\rm phys}(\beta)}\) in the physical time convention with step \(a\), then for fixed \(L\) and sufficiently large \(\beta\),
\[
 \operatorname{gap}(aH_{\rm phys}(\beta))
 \ \le\ -\log(1-960L^2/\beta)\ \le\ 1920L^2/\beta.             \tag{9}
\]
This is a genuine bound on an excitation relative to the original vacuum. The source is an actual periodic gauge-invariant winding observable, and its variance and Dirichlet form are taken with the genuine normalized Perron transfer.

## 4. The obstruction survives the GCCR orbit-cell representation

At this fixed \(L\), suppose a proposed single-oscillator comparison at \(\kappa_\beta\asymp\beta^{-1}\), \(\nu_\beta\asymp\beta\) implies an all-physical normalized lower of order \(\beta^{-1/3}\) after subtracting the true vacuum. Here comparability constants can depend on \(L\) and stay positive as \(\beta\to\infty\). Equation (9) contradicts that lower bound. In particular the same contradiction applies to an oscillator comparison with error \(o(\beta^{-1/3})\) and a positive fixed-\(L\) oscillator coefficient. These coefficient scalings describe the proposed comparison on a fixed lattice. This argument does not assert that the true effective parameters are given by a local chart.

The witness can be supported only on a shrinking magnetic-energy region. For the largest-variance probe \(f\) used below, set \(v_\beta=(2A_0N+2\log\beta)/\beta\) and \(f_{\rm low}=f\,{\bf1}_{V\le v_\beta}\). The event is center invariant, so \(f_{\rm low}\) has the same nontrivial character and is centered. By the true Perron tail and \(|f|\le1\),
\[
\|f-f_{\rm low}\|_{\pi_\beta}\le\beta^{-1},\qquad
d_\beta(f_{\rm low})^{1/2}\le d_\beta(f)^{1/2}+\beta^{-1}.
\]
Thus at fixed \(L\), the magnetic cutoff can tend to zero while the winding witness keeps its positive norm and \(O_L(\beta^{-1})\) Rayleigh form. A fast omitted part supported above this magnetic cutoff does not remove this obstruction.

There is an explicit signed witness on the orbit cells of COL-66. Choose the largest-variance \(f\) among the three probes, so \(\|f\|_{\pi_\beta}^2\ge1/12\) and \(d_\beta(f)\le160L^2/\beta\). The winding functions are one-Lipschitz in the orbit \(d_1\) metric because their paths have no repeated links. With \(Q\) the actual label conditional expectation, \(J=Q^*\), \(E=JQ\), and orbit cells of diameter \(\delta\le1/\beta\), one has
\[
 \|f-Ef\|_{\pi_\beta}\le\delta,\quad
 \|Ef\|_{\pi_\beta}^2\ge\tfrac1{12}-\delta^2,\quad
 d_\beta(Ef)^{1/2}\le(160L^2/\beta)^{1/2}+\delta.
\]
The last inequality is the triangle inequality for \((I-P_\beta)^{1/2}\), of norm at most one. For any fixed \(\rho>0\), take \(\varepsilon_\beta=\rho\beta^{-1/3}\) and \(\zeta_\beta=1-\varepsilon_\beta\). At sufficiently large \(\beta\) the centered label vector \(Qf\) has strictly negative Rayleigh form already in the retained restriction:
\[
 \langle Ef,(\zeta_\beta I-P_\beta)Ef\rangle
       =d_\beta(Ef)-\varepsilon_\beta\|Ef\|^2<0.
\]
The orbit-cell omitted pivot is strictly positive for these parameters, since \(\theta_\delta\le\tanh(1/2)<\zeta_\beta\). The actual Schur return correction is nonnegative before subtraction, so the same label vector witnesses a negative terminal form at this cutoff. The sign here comes from (5)–(7) on the original Wilson law, not an abstract equivalence of Schur positivity and a gap.

## 5. Scope and checks

The obstruction is in the complete physical space including nontrivial spatial electric flux, at fixed finite \(L\) as bare \(\beta\to\infty\). It also provides (8) for boxes satisfying the explicit relation \(\beta\ge29L^4\). The center-neutral glueball subspace and the matched fixed-physical-size continuum trajectory satisfy different requirements. In particular (8) is not a bound on the center-neutral gap and does not exclude a positive mass along that trajectory. A complete model would need to keep the winding sectors or prove the needed sector-specific comparisons, including their ground-relative shifts. The one-well noncompact oscillator has no torus electric-flux degree of freedom. The small-volume analyses cited in the source note treat the missing sector splitting separately.

Run **python3 check.py** to regenerate **CHECKS.json**. Exact rational tests verify the quaternion and winding identities, the actual plaquette swapping argument and the center action on the cubic lattice. Deterministic radial quadrature checks the one-link normalizer scale. These are finite algebra and quadrature diagnostics. Equations (4)–(9) are proved analytically without Wilson simulation.
