# PS1 — actual sparse bare sources escape every bounded physical energy window

Status: **PROVED-DRAFT**. This is an original-Wilson finite-spatial-lattice
statement. It is a restriction on a source family, not a mass-gap theorem.
The inherited ETD31/32 conditional Haarization and static correlation lemma
are credited and are not new ETD events. The return here pays the vacuum
limit, the physical Hilbert space, and the spectral source implication.

## 1. Physical and geometric contract

Fix a finite periodic spatial SU(2) lattice with even periods at least four,
isotropic Wilson coupling beta>0, and any fixed static spatial central
twist k. Do not mix different k Perron normalizations. Take an untwisted
periodic Euclidean time circle of length N>=4, then let N tend to infinity
**at this fixed spatial lattice and beta**. No continuum limit is taken first.

Let A be the physical, gauge-projected positive transfer of ETD33-GAUSS,
Omega its L2(Haar)-normalized positive vacuum, lambda0 its Perron eigenvalue,
and

\[
 \pi(dU)=\Omega(U)^2dU,\qquad
 P f=\Omega^{-1}(A/\lambda_0)(\Omega f),\qquad
 H=-a^{-1}\log P .                                            \tag{PS1.1}
\]

P is a positive self-adjoint Markov contraction on the physical Gauss
subspace of L2(pi), and constants are its unique vacuum. Global electric
center sectors are retained; they are not local Gauss charges. All statements
below use the true pi and the true centering, not Haar centering.

Choose in one spatial slice a graph Gamma that is a subgraph of an inherited
rectangular Cartesian coarse mesh: in each active spatial direction,
consecutive coarse coordinate levels have separations ell_j>=4, and the
coarse edges are the straight fine-lattice paths between adjacent coarse
vertices. Distinct coarse paths have disjoint fine edges and can meet only
at coarse endpoints, never at a path-interior crossing. Merely edge-disjoint
arbitrary straight paths would not suffice. Inactive directions are not
observed as graph edges.
From each long path select interior fine edges, excluding its first and last,
whose lower spatial vertex has even coordinate sum. Then each path has
L_j>=floor((ell_j-2)/2)>=(ell_j-3)/2 selected edges. Every original spatial
plaquette contains at most one selected edge, by the ETD32 parity and
coarse-vertex argument. Each original temporal plaquette also contains at
most one selected edge: selections occur in this time slice only.

Let G_j be the ordered holonomy of each path, M the number of observed
paths, and R every original link outside the selected set. In particular R
contains **the entire spatial field in the next time slice**. All frozen
twists and every unnormalized exterior scalar remain in the actual R law.

## 2. A bound uniform in the temporal size

Put

\[
 \epsilon_j=32\exp\{-L_j/[2(1+6\beta)]\}<1,
 \quad\Lambda_\Gamma=\sum_{j=1}^M-\log(1-\epsilon_j),
 \quad\delta_\Gamma=\min\{1,e^{2\Lambda_\Gamma}-1\}.       \tag{PS1.2}
\]

The exact original single-link conditionals on the selected set are
independent **given R**, with fields at most 6 beta. The full Peter--Weyl
bound of ETD31/32 therefore gives

\[
 e^{-\Lambda_\Gamma}\le f_N(G\mid R)\le e^{\Lambda_\Gamma}
                                                              \tag{PS1.3}
\]

relative to product probability Haar on the M graph edges. This counts only
the paths on one slice, not N times as many paths; Lambda_Gamma is independent
of N. Integrating R gives the same bounds for f_N(G). Hence the joint density
of (G,R) relative to its **own two actual marginals** is in
exp(plus/minus 2 Lambda_Gamma). For centered square-integrable f(G),g(R),

\[
 |E_N[\overline f g]|
 \le\delta_\Gamma\,\|f\|_{L^2(\pi_{N,G})}
                         \|g\|_{L^2(\pi_{N,R})}.           \tag{PS1.4}
\]

Indeed subtract the product density, use its sup bound e^(2 Lambda)-1,
and use Cauchy--Schwarz under the product law. The contraction bound one
supplies the clipping. This step is the inherited static mechanism, now
applied with a time-volume-independent geometry.

## 3. Passage to the actual physical transfer

For bounded gauge-invariant slice observables f,g the original path integral
equals

\[
 E_N[\overline{f(U_0)}g(U_1)]
 =\frac{\operatorname{Tr}(M_{\bar f} A M_g A^{N-1})}
        {\operatorname{Tr}(A^N)}.                          \tag{PS1.5}
\]

At fixed finite geometry A is compact positive trace class, and its positive
kernel is positivity improving. Perron simplicity and the spectral theorem
give convergence of (PS1.5) to <f,Pg>_pi, and of slice norms to their pi
norms. Apply (PS1.4) with actual finite-N centered observables, then pass to
the limit. Bounded gauge-invariant graph functions are dense in their
L2(pi) closure, and the operators are bounded. Thus no unbounded trace
insertion or exchange of continuum and vacuum limits is needed.

Write V_Gamma for the closed centered subspace of physical gauge-invariant
functions of G, and Pi_Gamma its orthogonal projection in L2(pi). Every
gauge-invariant next-slice function is R-measurable, so duality yields

\[
 \boxed{\|P\Pi_\Gamma\|\le\delta_\Gamma.}             \tag{PS1.6}
\]

This is a complete source-space bound: arbitrary nonlinear functions,
arbitrary representation degrees and all finite source interferences on
this specified graph are covered. It is not a bound on P over the entire
physical Hilbert space.

## 4. Low-energy overlap and energy price

Let E_[0,E] be the spectral projector of H on [0,E], acting in the centered
physical space. Since P=e^(-aH), (PS1.6) implies

\[
 \boxed{\|E_{[0,E]}\Pi_\Gamma\|
       =\|\Pi_\Gamma E_{[0,E]}\|
       \le\min\{1,e^{aE}\delta_\Gamma\}.}                \tag{PS1.7}
\]

For every unit vector psi in that physical low-energy subspace,

\[
 \operatorname{dist}(\psi,V_\Gamma)^2
 \ge 1-\min\{1,e^{2aE}\delta_\Gamma^2\}.                 \tag{PS1.8}
\]

For every unit f in V_Gamma with finite mean Hamiltonian energy, Jensen's
inequality for its actual spectral measure gives

\[
 e^{-2a\langle f,Hf\rangle}
 \le\langle f,e^{-2aH}f\rangle=\|Pf\|^2\le\delta_\Gamma^2,
 \qquad
 \boxed{\langle f,Hf\rangle\ge a^{-1}\log(1/\delta_\Gamma).}
                                                               \tag{PS1.9}
\]

The infinite-energy case satisfies the extended inequality. If delta=1 the
bound is only zero. Strict positivity/injectivity of P prevents delta=0 for
a nonzero source space at finite beta; the limiting beta=0 case is separate.

For example, if

\[
 \ell_{\min}\ge3+4(1+6\beta)[\log(128M)+u],\qquad u\ge0,
                                                               \tag{PS1.10}
\]

then epsilon_j<=e^(-u)/(4M), Lambda_Gamma<=e^(-u)/2 and
delta_Gamma<=min(1,(e-1)e^(-u)). At fixed spatial physical size, a mesh with
ell=O(log^2(1/a)) and beta=O(log(1/a)) can make delta smaller than any
prescribed power of a, by increasing the constant in ell. A fixed number of
macroscopic paths of length proportional to a^-1 gives a stronger
exp[-c/(a beta)] scale (up to the graph-count prefactor), and a corresponding
mean source energy of order at least 1/(a^2 beta).

This does not rule out low-energy physical states. It says that this bare
graph source family cannot approximate them with bounded physical energy.
An exact all-L2 estimate on this family therefore does not establish dense
local-vacuum matching. Smearing in the actual physical time, or changing the
source dependence to include fine fields, has a different source contract.
U(1) has the same argument with its Fourier envelope; no non-Abelian mass-gap
conclusion is imported.

## Primary-source mechanism and reading scope

M. Luescher, *Construction of a selfadjoint, strictly positive transfer matrix
for euclidean lattice gauge theories*, CMP54 (1977), 283--292; inspected the
DESY76/54 full preprint, Sec.II B Proposition1, character positivity, and
Sec.II C eqs.(25)--(30), Proposition2 and vacuum reconstruction:
https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf .
The source includes fermions; only its pure-gauge transfer/reconstruction
mechanism is reused here. The explicit physical A, Perron normalization,
finite-N trace formula and limits above are supplied directly and agree with
the repository ETD33-GAUSS contract. Simon--Yaffe's perimeter-law abstract
was discovered; its full proof was inaccessible and is not assumed.
SciSpace discovery also returned unverified mass-gap manuscripts; none was
used as a theorem or evidence for the physical gap.
