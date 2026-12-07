# TW3 — Any finite transverse enlargement retains the coherent single-face classical barrier

**Gate:** P1-RELATIVE-PHYSICAL-CLASS-SCALAR. **Status:** PROVED-DRAFT. Finite matrix/nonlinear identities have exact checks. The asymptotic statement fixes the private graph before taking \(\beta\to\infty\).

## Trigger and primary mechanism

`TW3-TRIGGER.json` records the attempt to spread a marked plaquette by integrating a wider transverse region. Deleting its boundary staples would change the original conditional law.

Primary passage read: Cserti, *Application of the lattice Green's function for calculating the resistance of infinite networks of resistors*, arXiv:cond-mat/9909120v4, §II equations (9), (12), (17)–(19), and the nearest-neighbor cubic entry of Table I: [primary PDF](https://arxiv.org/pdf/cond-mat/9909120). The extracted mechanism is the Fourier Dirichlet form for a lattice dipole. We prove the finite-grounded comparison directly; the source supplies no Yang–Mills dynamical claim.

## 1. Actual conditional geometry and an exact nonlinear identity

Let \(G\) be any finite induced subgraph of the transverse lattice \(\mathbb Z^3\), with coordinates \((x_0,x_1,x_3)\). Embed it without wraparound in a larger four-torus, and privatize its direction-2 links at one fixed \(x_2\). Freeze all other links to \(I\). Every private vertex \(i\) has \(d_i\) private neighbors and **exactly \(6-d_i\) retained staples**. There are \(6|G|-|E_G|\) distinct incident plaquettes.

Choose the twist representative so that the desired incident signs are negative exactly on a set \(M\) of shared faces and positive on all one-private faces. This restriction is compatible with an ambient closed cocycle: starting from a fixed global sheet, adding the coboundary of selected retained transverse links on the private base slice toggles each chosen incident direction-2 face, while all compensating faces lie outside the private set. The global cohomology class is unchanged; compensating outside factors remain in \(C_m(R)\). No global scalar exchange follows from specifying this restriction.

In units with the factor \(\beta\) outside, the exact conditional exponent is
\[
 F_M(u)=\sum_{ij\in E_G}\sigma_{ij}u_i\cdot u_j
       +\sum_i(6-d_i)u_{i,0},\quad
 \sigma_{ij}=1-2\mathbf1_{ij\in M}.
\tag{TW3.1}
\]
Put \(Q_0=6I-A_G\), let \(B_M\) have columns \(e_i-e_j\) for marked edges, and set
\(Q_M=Q_0-2B_MB_M^T\). For \(q_i=u_i-e_0\) and its four component vectors \(q^{(a)}\),
\[
 \boxed{F_M(I)-F_M(u)=\frac12\sum_{a=0}^3
                  (q^{(a)})^TQ_Mq^{(a)}.}
\tag{TW3.2}
\]
This identity is **nonlinear and exact on all of \((S^3)^G\)**. Indeed,
\(1-u_i\cdot u_j=\frac12|u_i-u_j|^2\) and
\(1-u_{i,0}=\frac12|u_i-e_0|^2\). Changing a shared sign subtracts
\(|q_i-q_j|^2\) from the unmarked loss. No small-field restriction was used.

## 2. A single marked edge is uniformly below the capacity threshold

For \(M=\{ij\}\), write \(b=e_i-e_j\). For every finitely supported scalar vector \(v\), extend it by zero to \(\mathbb Z^3\). With
\(\lambda(k)=2\sum_{a=1}^3(1-\cos k_a)\), Parseval and weighted Cauchy–Schwarz give
\[
 |v_i-v_j|^2\le
 \left[\int_{[-\pi,\pi]^3}\frac{2(1-\cos k_1)}{\lambda(k)}
                       \frac{dk}{(2\pi)^3}\right]
 v^TQ_0v=\frac13v^TQ_0v.
\tag{TW3.3}
\]
The integral is \(1/3\) by permutation symmetry and the identity that the three numerators sum to the denominator. The zero-frequency point has measure zero and the dipole ratio is bounded. Therefore
\[
 bb^T\preceq\frac13Q_0,\qquad Q_{\{ij\}}\succeq\frac13Q_0\succ0,
 \qquad r_G:=b^TQ_0^{-1}b\le\frac13.
\tag{TW3.4}
\]
The positivity of \(Q_0\) is the finite Dirichlet energy with retained boundary grounding. Combining (TW3.2) and (TW3.4), the unique maximizer in **both** classes is \(u_i=I\) at every private site, and
\[
 \max F_0-\max F_{\{ij\}}=2
\tag{TW3.5}
\]
for every finite induced private graph, however large. Jointly integrating extra transverse links does not lower this single-mark **classical** barrier under coherent grounding.

## 3. The finite-graph relative normalizer, with its limit order

For probability Haar and no internal source, let
\(J_M(\beta)=\int e^{\beta F_M(u)}\prod_i du_i\). Local tangent coordinates give three copies of \(Q_M\). Ordinary nondegenerate Laplace expansion and the rank-one determinant identity yield, for each fixed \(G\),
\[
 \frac{J_{\{ij\}}(\beta)}{J_0(\beta)}
 =e^{-2\beta}(1-2r_G)^{-3/2}\,[1+O_G(\beta^{-1})],
 \qquad 1\le(1-2r_G)^{-3/2}\le3^{3/2}.
\tag{TW3.6}
\]
Haar density factors, dimension powers and common source value cancel in this ratio. If the same source is fixed, smooth and strictly positive at the common saddle, (TW3.6) remains valid. A vanishing source, a class-dependent source, or a source depending on \(\beta\) requires its own saddle order/value; arbitrary original sources instead remain exactly in \(\int W e^{\beta F_M}\). No source-uniform saddle estimate is asserted.

The remainder \(O_G\) is **not** uniform as the block grows. In particular (TW3.6) does not permit exchanging \(\beta\to\infty\) with \(|G|\to\infty\), nor removing the actual exterior average \(\int C_m(R)J_m^W(R)dR\).

Exact examples checked in `check_tw3.py` include the pair determinants \(35,15\), the trimer determinants \(204,86\), and induced square, \(2^3\), \(3^3\) graphs. Exact rational quaternion tests verify the full nonlinear identity, separately from any tangent expansion. `TW3-CHECKS.json` records all results.

## 4. Consequence, control, and the next obstruction

This rejects a boundary-uniform claim that enlarging a private nonwrapping region must erase a single marked-face bias. Continuity also supplies neighborhoods of the coherent boundary with a similar finite-block obstruction, but their probabilities under the original Wilson exterior/source law have not been bounded. A local conditional normalizer still does not equal the global twist scalar.

The same energy proof works for unit vectors in any dimension, including U(1)'s \(S^1\); only the Gaussian exponent changes from \(3/2\) to \(1/2\). It is a capacity obstruction, not a non-Abelian mass-generation mechanism.

**Next obstacle:** the physical sheet marks many faces simultaneously. The individual bounds \(r_e\le1/3\) do not control cross terms in \(B_M^TQ_0^{-1}B_M\). TW4 must determine whether collective geometry can exceed the capacity threshold even though every isolated face lies below it, retaining all boundary grounding and the compensating outside cocycle.
