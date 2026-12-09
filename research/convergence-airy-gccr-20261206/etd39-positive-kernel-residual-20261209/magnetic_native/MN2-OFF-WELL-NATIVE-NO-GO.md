# MN2 — Fixed off-well native nodes lose the actual magnetic Perron scale

**PROVED-DRAFT.** This theorem is for the actual continuous Wilson filled cycle of fixed length \(L\geq3\), with all temporal and magnetic couplings \(\beta\geq1\). It includes the filled square \(L=4\) used in MN1. No Gaussian surrogate or representation cutoff occurs in the proof.

## 1. Failure of the naive node choice

MN1's first exploration found that the native rank-one trace certificate at fixed \(\cos\theta=1/2\) failed at \(\beta=16\), even while a node \(\cos\theta=1-1/\beta\) retained a small residual. The subsequent strict interval replay confirms this failure at \(\beta=16,64\). A full operator local chart limit does not, by itself, control a node whose rescaled distance \(\sqrt\beta\,\theta\) escapes to infinity.

We prove more: **any fixed finite set of nodes a positive distance from the magnetic well has a native positive approximation whose entire norm, relative to the actual Perron root, tends to zero.** Increasing the residual-moment order cannot repair this missing physical range.

## 2. Original Wilson off-diagonal action bound

Let \(\theta(U)\in[0,\pi]\) denote the geodesic distance to the identity for the unit quaternion sphere, and normalize the one-link Wilson density by

\[
p_\beta(U)=z_\beta^{-1}e^{-\beta(1-\cos\theta(U))},\qquad
z_\beta=\int e^{-\beta(1-\cos\theta(U))}\,dU.
\]

For \(\beta\geq1\), elementary Haar integration gives

\[
c_0\beta^{-3/2}\leq z_\beta\leq C_0\beta^{-3/2},\qquad
c_0=\frac{8e^{-1/2}}{3\pi^3},\quad C_0=\frac{\pi^{5/2}}{4\sqrt2}.
\tag{MN2.1}
\]

For the lower bound restrict to \(0\leq\theta\leq\beta^{-1/2}\), use \(\sin\theta\geq2\theta/\pi\) and \(1-\cos\theta\leq\theta^2/2\). For the upper bound use \(\sin\theta\leq\theta\), \(1-\cos\theta\geq2\theta^2/\pi^2\), and extend the Gaussian integral to infinity.

For a product of \(L\) group increments \(U_1\cdots U_L=U\), the triangle inequality and Cauchy–Schwarz give

\[
\sum_{j=1}^L(1-\cos\theta(U_j))
\geq \frac{2}{\pi^2}\sum_j\theta(U_j)^2
\geq\frac{2\theta(U)^2}{L\pi^2}.
\]

Integrating the \(L-1\) free increments against probability Haar therefore proves the **finite-\(\beta\)** bound

\[
p_\beta^{*L}(U)\leq z_\beta^{-L}
e^{-2\beta\theta(U)^2/(L\pi^2)}.
\tag{MN2.2}
\]

It is deliberately conservative; its polynomial normalization is explicit. We do not assume a heat-semigroup approximation to the Wilson convolution.

Let \(k_L(\theta,\phi)\) be the kinetic class kernel, obtained by conjugation averaging \(p_\beta^{*L}\). The distance from two conjugacy classes is \(|\theta-\phi|\), so

\[
0<k_L(\theta,\phi)\leq z_\beta^{-L}
e^{-2\beta(\theta-\phi)^2/(L\pi^2)},\qquad
k_L(\theta,\theta)\geq1.
\tag{MN2.3}
\]

The diagonal lower bound follows separately from the exact character expansion \(\sum_n c_n^L\chi_n(\theta)^2\), whose \(n=0\) term is one.

## 3. The true magnetic columns collapse

Let \(v_i(\phi)=M(\phi)k_L(\phi,\theta_i)\), after canceling the endpoint \(M(\theta_i)\) exactly as in MN1. From (MN2.3), \(M^2(\phi)\leq e^{-2\beta\phi^2/\pi^2}\), and minimization of a quadratic,

\[
\begin{aligned}
J_{ii}=\|v_i\|_2^2
&\leq z_\beta^{-2L}
\int \exp\!\left[-\frac{2\beta\phi^2}{\pi^2}
-\frac{4\beta(\theta_i-\phi)^2}{L\pi^2}\right]dU(\phi)\\
&\leq z_\beta^{-2L}
\exp\!\left[-\frac{4\beta\theta_i^2}{(L+2)\pi^2}\right].
\end{aligned}
\tag{MN2.4}
\]

The minimized coefficient is \(ab/(a+b)=4/((L+2)\pi^2)\), with \(a=2/\pi^2\) and \(b=4/(L\pi^2)\). This step balances the true magnetic localization against the true kinetic transport action.

Choose distinct fixed nodes \(\theta_1,\dots,\theta_r\in(0,\pi]\), set \(\theta_*=\min_i\theta_i>0\), and, if \(r>1\), \(\delta=\min_{i\ne j}|\theta_i-\theta_j|>0\). Define \(H_{ij}=k_L(\theta_i,\theta_j)\). Strict positivity of this finite Gram matrix follows from the nonzero coefficients and the Vandermonde independence of \(\chi_0,\ldots,\chi_{r-1}\) on distinct \(\cos\theta_i\). Moreover, for all sufficiently large \(\beta\), Gershgorin and (MN2.3) give

\[
\lambda_{\min}(H)\geq1-(r-1)z_\beta^{-L}
e^{-2\beta\delta^2/(L\pi^2)}\geq\tfrac12.
\tag{MN2.5}
\]

For \(r=1\), simply use \(H\geq1\). The native approximation is \(F=VH^{-1}V^*\), with \(V e_i=v_i\), and \(J=V^*V\). Hence

\[
\boxed{\quad
0\leq\|F\|\leq\operatorname{Tr}F
\leq2r\,c_0^{-2L}\beta^{3L}
\exp\!\left[-\frac{4\beta\theta_*^2}{(L+2)\pi^2}\right]
\longrightarrow0.\quad}
\tag{MN2.6}
\]

For one node the leading factor two can be omitted. Repeated nodes should be merged; they do not create new retained directions.

## 4. The true Perron normalization stays bounded below

To avoid importing even an asymptotic Perron estimate, take the gauge-invariant trial function equal to the normalized indicator of \(D_\beta=\{\theta\leq\beta^{-1/2}\}\). Put \(c_b=8/(3\pi^3)\). Haar volume satisfies

\[
\operatorname{Haar}(D_\beta)\geq c_b\beta^{-3/2}.
\]

For any two group elements in \(D_\beta\), their relative distance is at most \(2\beta^{-1/2}\). In the \(L\)-fold convolution integral restrict each of the first \(L-1\) increments to \(\theta\leq1/(L\sqrt\beta)\). Their Haar volumes are at least \(c_bL^{-3}\beta^{-3/2}\), and the final increment has distance less than \(3\beta^{-1/2}\). Using \(1-\cos\theta\leq\theta^2/2\), the action loss is at most \(9/2+(L-1)/(2L^2)\). Conjugation of a point of \(D_\beta\) remains in \(D_\beta\), so the same lower bound holds for the physical class kernel.

Each magnetic endpoint contributes at least \(e^{-1/4}\). Combining these estimates, (MN2.1), and the trial-function Rayleigh quotient proves

\[
\boxed{\quad
\lambda_0(A)\geq d_L:=(c_b/C_0)^L\,L^{-3(L-1)}
e^{-5-(L-1)/(2L^2)}>0,
\qquad \beta\geq1.\quad}
\tag{MN2.7}
\]

The constant is small but explicit, independent of \(\beta\), and refers to the original magnetic operator. There is no replacement Perron normalization.

Equations (MN2.6)–(MN2.7) imply

\[
\frac{\|F\|}{\lambda_0(A)}\to0,
\qquad
\frac{\|A-F\|}{\lambda_0(A)}\to1.
\tag{MN2.8}
\]

The second assertion uses \(0\leq A-F\leq A\) for the upper bound and \(\|A-F\|\geq\|A\|-\|F\|\) for the lower bound. Consequently a higher Schatten residual moment cannot turn these fixed off-well nodes into a small relative operator residual. The node placement is a physical-scale input to the certificate, even though its acceptance test is deterministic.

## 5. Controls and limits

The theorem excludes the identity node \(\theta=0\), whose actual certificates remain good in MN1. It also excludes moving nodes \(\theta=O(\beta^{-1/2})\), including \(\cos\theta=1-1/\beta\). This is precisely why the latter can succeed.

The theorem concerns the **single-step transfer \(A\)**. It must not be applied to native sections of \(A^N\) when \(N\) grows with refinement. Long propagation can align rare endpoint columns with the Perron direction. Therefore this fixed-graph, one-step failure is not a no-go for the root's fixed positive physical-time construction. MN3 returns to the original spatial torus while retaining that same time-scope limitation.

The obstruction is magnetic localization, not a gauge-coordinate mismatch. The same path-action and magnetic-well argument works for U(1), with one-dimensional Haar volume powers. It therefore cannot identify non-Abelian confinement. Conversely, after deleting the magnetic factor, the minimization in (MN2.4) loses its positive \(\theta_i^2\) cost; that actual model has free modes with ratio \(c_1(\beta)^L\to1\). We do not transfer the no-go from the filled cycle to arbitrary lattice geometries without their actual action and gauge constraints.

## 6. Trigger, primary proof read and event boundary

The MN2 obstacle was recorded at **2026-12-09 01:21:52 UTC**, before its primary-source lookup. Read R. J. Tibshirani, S. Wu Fung, H. Heaton and S. Osher, *Laplace Meets Moreau: Smooth Approximation to Infimal Convolutions Using Laplace's Method*, JMLR26 (2025), original publisher PDF https://jmlr.org/papers/volume26/24-0944/24-0944.pdf . Theorems 1–2 and their complete proofs in Appendices A.1–A.2, printed pp.27–32, were actually read. The extracted mechanism is to compare an exponentially separated phase cost against the explicitly normalized polynomial mass near its minimizer, and to combine costs through infimal convolution. No Euclidean source theorem is asserted to apply directly to the compact Wilson lattice.

The same-gate return above proves original-group path-action, native Gram, magnetic column and true Perron inequalities with explicit finite-\(\beta\) prices. It does not repeat SC5's high-\(\beta\) Gaussian operator limit. The exploration, strict rerun, source discovery and this theorem's internal checks count zero additional events.
