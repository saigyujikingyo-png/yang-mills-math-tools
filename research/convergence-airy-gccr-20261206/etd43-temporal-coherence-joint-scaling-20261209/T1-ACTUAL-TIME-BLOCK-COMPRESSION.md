# T1 — compressing the complete actual time block without a microscopic clock loss

Status: **PROVED-DRAFT**, conditional only on the displayed, inherited actual
ETD36 kinetic-tilt estimate as proved in ETD42-BW2. This upper estimate uses no
SD5 reflection-positivity or low-curvature assumption. It does not establish a
gap. The moment propagation is an elementary functional-calculus deduction;
it is not counted as a separate new theorem source or as multiple ETD cycles.

## 1. Exact object and the inherited bound

Fix the original finite unpinned spatial Wilson lattice admitted by BW2,
ordinary periods at least four, beta>=1, and its complete Gauss physical space,
including all electric center sectors. Set

\[
G=K^{1/2}M^2K^{1/2},\qquad \lambda=\|G\|>0,\qquad T=G/\lambda.
\]

No gauge-fixed independent surrogate is used. Let C_x=sum m Q_(x,m) be the
partial-left doubled-spin label at one original cut vertex. It is not the
physical Hamiltonian. All multiplicities stay in Q_(x,m). BW2 proves bounded
extensions on the full physical space of

\[
\|C_x^kT^{1/2}\|^2\le M_{2k}\beta^k,\qquad k=1,2. \tag{1}
\]

Constants M_2,M_4 are the explicit volume-independent constants of BW2
section 1. The proof uses the same actual magnetic multiplier and kinetic
tilt, not an assumed charge probability distribution.

The prior one-step comparison has error epsilon=C_J beta sum_x w_x^-2.
Replacing every factor before forming N=ceil(t/a) powers incurs the standard
upper bound 2N epsilon after individual Perron normalizations. That estimate
does not justify fixed physical-time approximation at fixed epsilon.

## 2. All later blocks inherit the same charge moments

For every real s>=1 define H_s=T^s. Functional calculus gives
0<=H_s<=T<=I and ||H_s||=1. More directly,

\[
C_x^kH_s^{1/2}=(C_x^kT^{1/2})T^{(s-1)/2}. \tag{2}
\]

The right side is a bounded operator. Because T^(1/2) maps the entire Hilbert
space into Dom C_x^k, this formula justifies the domain of the left side; no
unbounded product is asserted merely formally. The last factor is a
contraction. Thus

\[
\boxed{\|C_x^kH_s^{1/2}\|^2\le M_{2k}\beta^k\quad(s\ge1).} \tag{3}
\]

There is no factor s. On the finite-charge core and then by bounded extension,

\[
\|[C_x,[C_x,H_s]]\|
\le 2(\sqrt{M_4}+M_2)\beta. \tag{4}
\]

For example ||C_x^2 H_s||<=sqrt(M_4) beta follows by factoring through
H_s^(1/2); ||C_x H_s C_x||<=M_2 beta. These are all-source operator estimates.
The restriction s>=1 is essential for the inherited smoothing argument:
at s=0 the identity need not have any finite unbounded-charge moment.

## 3. A positive band for the complete time block

Reuse the normalized positive Jackson kernel of BW2,

\[
j_w(t)=\frac{|\sum_{l=0}^{w-1}e^{ilt}|^4}{(2w^3+w)/3},\qquad
\mathcal J_{w,x}(B)=\int_{-\pi}^{\pi}j_w(t)e^{itC_x}Be^{-itC_x}
\frac{dt}{2\pi}. \tag{5}
\]

Its evenness, Fourier support |k|<=2w-2 and second moment <=2pi²/w² were
already proved in BW2. The bounded first and second commutators in (3)-(4)
give norm continuity of the conjugation orbit and justify the norm integral.
Applying the symmetric second-difference proof gives

\[
\boxed{\|H_s-\mathcal J_{w,x}(H_s)\|
\le C_J\frac\beta{w^2},\qquad s\ge1,} \tag{6}
\]

where C_J=2pi²(sqrt(M_4)+M_2), exactly as in BW2. For the commuting partial
charge projectors at a chosen set X of switches, put

\[
\widetilde H_s=\prod_{x\in X}\mathcal J_{w_x,x}(H_s),\qquad
\varepsilon=C_J\beta\sum_{x\in X}w_x^{-2}.
\]

Each channel is contractive; telescoping between channels yields

\[
\boxed{\|H_s-\widetilde H_s\|\le\varepsilon,\quad
0\le\widetilde H_s,\quad
1-\varepsilon\le\|\widetilde H_s\|\le1.} \tag{7}
\]

The band identity holds at each selected vertex:
Q_(x,m) tilde H_s Q_(x,n)=0 for |m-n|>2w_x-2. All original labels inside and
outside this band and all their internal multiplicities remain. In particular,
this is not a finite-rank boundary approximation or an efficient tensor
contraction algorithm. Positive means positive semidefinite on the Hilbert
space, not positivity of a coordinate integral kernel or a new Wilson measure.

For integer N, (7) says explicitly

\[
\frac{\|G^N-\prod_x\mathcal J_{w_x,x}(G^N)\|}{\lambda^N}
\le C_J\beta\sum_x w_x^{-2}. \tag{8}
\]

It is the *complete actual block* G^N that is first formed/integrated. Formula
(8) does not replace it by [product J(G)]^N and does not calculate its unknown
dynamics. No N-step complexity improvement follows just from this norm bound.
At fixed number of switches, w=O(sqrt(beta/epsilon)) suffices for any physical
time N=ceil(t/a); with b switches the displayed sufficient cost is
O(sqrt(beta b/epsilon)). Independence of different switches is never used.

## 4. Perron normalization and the complete spectrum

Suppose epsilon<1. With h_s=||tilde H_s||,

\[
\left\|H_s-\frac{\widetilde H_s}{h_s}\right\|\le2\varepsilon. \tag{9}
\]

On the finite lattice these operators are compact: the original kinetic
operator is compact, and the norm integral is a limit of compact operators.
Let q_s=lambda_1(H_s), with eigenvalues counted with multiplicity on the
*entire* physical Hilbert space, and let qtilde_s=lambda_1(tilde H_s)/h_s.
Min-max and (7) imply

\[
q_s\le h_s\,\widetilde q_s+\varepsilon\le\widetilde q_s+\varepsilon,
\qquad
\widetilde q_s\le\frac{q_s+\varepsilon}{1-\varepsilon}. \tag{10}
\]

Thus a separately proved complete-band spectral margin can be transferred
with a fixed physical-time error budget. **No such margin is proved here.**
An interval certificate must still pay its infinite labels, multiplicities,
all center sectors and any evaluation error. A single trial Rayleigh value
does not supply qtilde_s. No presumed vacuum is used in (10).

## 5. The thermal lower scale is not cooled away by taking powers

Under the *additional* conditional CBDV-BA3 / ETD39 full-window assumptions,
the inherited positive band bound gives, for bandwidth parameter w,

\[
\|\Phi_w(T)\|\le
\min\{1,9(C_*w^2/(2\beta))^{1/3}\}.
\]

Because H_s<=T and Phi_w is a positive map, the same upper bound holds for
||Phi_w(H_s)||, uniformly s>=1. Since ||H_s||=1,

\[
w=o(\sqrt\beta)\quad\Longrightarrow\quad
\|H_s-\Phi_w(H_s)\|\longrightarrow1 \tag{11}
\]

uniformly for arbitrary choices s=s(beta)>=1. The upper comparison (8) did
not use these extra curvature hypotheses. This lower deduction says that
longer time blocking does not make the vacuum's necessary charge coherence
subthermal. It is inherited structure, not a new non-Abelian mass mechanism.

## 6. Reading scope and credit

- ETD42-BW1/BW2, full proofs, pinned b02dfc7ac8a0ae99b9ff5d5ce20f56005fc92bda:
  actual moment constants, domains, Jackson coefficients and one-step bounds.
- A. Shadrin, Cambridge Part III Approximation Theory, Lecture 9 (2005),
  https://www.damtp.cam.ac.uk/user/na/PartIIIat/b09.pdf : complete Lemmas 9.4,
  9.6, Definition 9.5 and the displayed symmetric second-difference proof.
- R. G. Douglas, On Majorization, Factorization, and Range Inclusion of
  Operators on Hilbert Space (1966), complete Theorem 1 and its proof, plus
  Theorem 2 domain caveats, pp.413–415,
  https://home.agh.edu.pl/~rudol/Operat/DouglasFactorizationLemma.pdf .
  General domination/domain perspective only; (2) supplies a simpler explicit
  factorization and no unbounded Douglas extension is imported.

These standard operator facts and the inherited BW2 mechanism are credited,
not presented as new general mathematics. The new useful application is the
full-time-block placement and its explicit absence of a microscopic clock
factor. It is recorded conservatively as one reused-card return, not a collection
of separate ETD events. The same argument works in Abelian controls and cannot
distinguish confinement from a Maxwell phase.
