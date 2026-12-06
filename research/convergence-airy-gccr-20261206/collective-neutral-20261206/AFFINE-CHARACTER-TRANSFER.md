# Affine character transfer: phase-sensitive control after strong relations

2026-12-06. Baseline: `d4aadd54d167b807e640f33cc89cb8f9bacc9f52`, especially CB4.1/CB4.2 in `CB4-AFFINE-BLOCK-PAIR.md` and the exact strong-pivot adapter in `RG-STAR-PIVOT.md`.

This packet proves finite-dimensional lemmas and exact counterexamples. It does not assert that an actual weak-coupling Wilson block satisfies the added balance or reflection hypotheses. No logarithm of a sector sum is replaced by a sum of logarithms.

## 1. Concrete target and results

CB4.1 bounds the sum of absolute nontrivial Fourier coefficients by `E(2^rank−1)`. That bound can be enormous even when affine phases cancel every channel carrying the target center charge.

The replacement developed here is a finite **character-transfer Gram matrix** for a positive affine mixture. Under a precise two-sided projection condition, each affine relation acts as a signed partial permutation of Walsh characters. Its mixture has an exact signed collision matrix, and that matrix controls every odd linear combination, not merely one selected character.

Three useful outputs are proved:

1. An exact decomposition of contraction into lost character channels and disagreement between affine phases/maps. Relation rank need not be small.
2. A quantitative closed-trace bound after a matched reflected sewing `H=S* S`, with the actual common skeleton weight and all scalar normalization factors retained.
3. Strictly positive finite counterexamples showing why local target projections, separately averaged skeleton phases, single-character tests, and unreflected operator contraction are insufficient on their own.

The last counterexample is particularly restrictive: an affine mixture can be bistochastic, center-equivariant, and have odd operator norm tending to zero, while its one-cycle twist imbalance tends to one. The even trace denominator is then tending to zero. The reflected sewing hypothesis prevents this failure.

## 2. A two-sided affine relation is a signed partial character map

Let `G=F_2^d`, equipped with normalized counting measure. Let

\[
A=a+V\subset G\times G
\]

be a nonempty affine relation. Its relation space is `L=V^\perp`, of dimension `r`. Assume both coordinate projections of `A` are all of `G`. Equivalently,

\[
L\cap(G^*\times\{0\})=\{0\},
\qquad
L\cap(\{0\}\times G^*)=\{0\}. \tag{AC1}
\]

Define the normalized affine density and its operator by

\[
h_A(u,v)=2^r\mathbf1_{(u,v)\in A},
\qquad
(U_Af)(u)=\mathbb E_{v\in G}h_A(u,v)f(v). \tag{AC2}
\]

### Lemma AC-1

`U_A` is a bistochastic positive operator. There are subspaces `V_R,V_L⊂G^*` and an isomorphism `φ_A:V_R→V_L` such that

\[
U_A\chi_\gamma=
\begin{cases}
s_A(\gamma)\chi_{\phi_A(\gamma)},&\gamma\in V_R,\\
0,&\gamma\notin V_R,
\end{cases} \tag{AC3}
\]

where `s_A(γ)∈{−1,+1}` and `χ_γ(v)=(-1)^{γ·v}`. Thus `U_A` is a partial isometry in the uniform `L²(G)` space, with initial projection onto `span{χ_γ:γ∈V_R}`.

**Proof.** Surjectivity of the two projections gives constant fibers of size `2^{d−r}`, so every row and column of the normalized kernel has mean one. The Fourier coefficient of the affine density is

\[
\mathbb E_{u,v}h_A(u,v)\chi_\alpha(u)\chi_\gamma(v)
=\mathbf1_{(\alpha,\gamma)\in L}(-1)^{(\alpha,\gamma)\cdot a}. \tag{AC4}
\]

The two projections of `L` are injective by (AC1). Hence `L` is the graph of an isomorphism between its projected subspaces. Each input character has either one signed output character or none. This proves the assertions. ∎

The condition (AC1) is not automatic for a CB4 affine component. One-sided constraints violate it. They cannot simply be divided away with no change of boundary measure; §8 gives the safe common-support compression rule.

## 3. The actual positive mixture and its signed Gram certificate

At a fixed retained continuous skeleton `q` and any passive discrete labels, suppose the exact block kernel has a representation

\[
K_q(u,v)=\int\lambda_q(dA)\,\mathbf1_{(u,v)\in A}, \tag{AC5}
\]

with every participating affine relation satisfying (AC1). Let

\[
c(q)=\mathbb E_{u,v}K_q(u,v)
=\int2^{-r(A)}\lambda_q(dA)>0,
\qquad
\pi_q(dA)=\frac{2^{-r(A)}\lambda_q(dA)}{c(q)}. \tag{AC6}
\]

The normalized operator is

\[
T_q=\int\pi_q(dA)\,U_A. \tag{AC7}
\]

These are the weights from the exact kernel. In the CB4 expansion, they include the factors `W·2^{-rank D_B−rank L_B}` and any private SO(3) integration. They are not unweighted counts of relation states. The scalar `c(q)` must be retained when blocks are glued.

Write the Walsh matrix as

\[
C_q(\alpha,\gamma)
=\mathbb E_{A\sim\pi_q}
\left[s_A(\gamma)\mathbf1_{\{\gamma\in V_R(A),\ \phi_A(\gamma)=\alpha\}}\right]. \tag{AC8}
\]

### Lemma AC-2: signed collisions and the variance identity

For two independent copies `A,B` from the **same conditional** law `π_q`,

\[
\begin{aligned}
G_q(\gamma,\eta)
&=(C_q^*C_q)(\gamma,\eta)\\
&=\mathbb E_{A,B}\left[
s_A(\gamma)s_B(\eta)
\mathbf1_{\{\gamma\in V_R(A),\eta\in V_R(B),\phi_A(\gamma)=\phi_B(\eta)\}}
\right].
\end{aligned} \tag{AC9}
\]

For every `f∈L²(G)`,

\[
\boxed{
\|f\|_2^2-\|T_qf\|_2^2
=\mathbb E_A\|(I-P_{V_R(A)})f\|_2^2
+\frac12\mathbb E_{A,B}\|U_Af-U_Bf\|_2^2.
} \tag{AC10}
\]

**Proof.** Expand the product of the signed coefficients in (AC8) and sum over the common output character to get (AC9). For (AC10), use the Hilbert-space variance identity

`E||U_A f||²−||E U_A f||²=(1/2)E||U_A f−U_B f||²`

and the partial-isometry identity `||U_A f||²=||P_{V_R(A)}f||²`. ∎

The two copies in (AC9) are a way of computing a square of a conditional expectation. They do not assume that two physical blocks have independent skeletons.

The first term in (AC10) measures channels not transmitted by a relation. The second measures the loss caused by different phases or different output characters. Even when every relation has maximal rank `d` and the first term is zero, the second can give full cancellation.

### Full odd-space control, rather than separate character tests

Fix a nonzero center shift `v∈G`, and let

\[
(C_vf)(u)=f(u+v),\qquad P_\pm=(I\pm C_v)/2.
\]

Assume the **actual normalized block** commutes with `C_v`. It is sufficient, though stronger, that every relation be invariant under simultaneous `(u,v')→(u+v,v'+v)`.

The odd-space squared norm is exactly

\[
\rho_q^2=\|T_qP_-\|_{2\to2}^2
=\lambda_{\max}(P_-G_qP_-). \tag{AC11}
\]

A rational matrix certificate can avoid numerical eigenvalues: if positive numbers `h_γ` satisfy

\[
\sum_{\eta:\eta\cdot v=1}|G_q(\gamma,\eta)|h_\eta
\le r^2 h_\gamma
\quad(\gamma\cdot v=1), \tag{AC12}
\]

then `ρ_q²≤r²`. Indeed, take an eigenvector of the positive-semidefinite odd Gram matrix and an index maximizing `|f_γ|/h_γ`; its eigenvalue is bounded by the corresponding weighted absolute row sum. Bistochastic positivity also gives `ρ_q≤1` by Jensen.

The diagonal entry `G_q(γ,γ)=||T_qχ_γ||²` controls only that character. It is not enough for (AC11), as §7.3 demonstrates.

### A phase-pairing corollary with no relation-rank cost

Suppose the relation-state space has an involution `J` that translates the input/right boundary by the target shift: `J(A)=A+(0,v)`. With the operator convention in (AC2), the exact identity is `U_{J(A)}=U_A C_v`. Thus

\[
U_{J(A)}P_-=-U_AP_-.
\]

Consequently

\[
\boxed{\quad\rho_q\le\operatorname{TV}(\pi_q,J_*\pi_q).\quad} \tag{AC13}
\]

To prove this, average (AC7) with its reindexed expression and use `||U_AP_-||≤1`:

`T_qP_-=(1/2)∫U_AP_- [π_q−J_*π_q](dA)`.

The total variation here includes unmatched mass if the two supports differ. If the actual paired densities obey `|log(dπ_q/dJ_*π_q)|≤ε`, then pairing each state with its partner gives `TV≤tanh(ε/2)`. This is a relative phase-weight condition, not smallness of all strong coefficients. The conditional distribution `π_q`, including its normalization factors, remains essential.

## 4. Positive sewing and the correct closed-trace normalization

Let several blocks share a retained skeleton `q`. Suppose they have exact scalar/operator factorizations `(c_j(q),T_j(q))` as above, with the same finite boundary space and center shift. At fixed q define

\[
S_q=T_n(q)\cdots T_1(q).
\]

Every intermediate binary variable is summed with its original normalized counting measure. Open composition is then ordinary operator composition, multiplied by the actual scalar factors. No independent skeleton average is inserted between adjacent blocks.

### Matched reflected sewing hypothesis

For the following theorem, require that the actual closed comparison has the form

\[
Z_m=\int\nu(dq)\,c_\mathrm{sew}(q)
\operatorname{Tr}\left(S_q^*S_q\,C_v^m\right),
\qquad m=0,1, \tag{AC14}
\]

with a common positive measure and a common positive scalar `c_sew(q)`. Assume `0<∫ν(dq)c_sew(q)h_+(q)<∞`, with `h_+` defined below, so the actual common law and partition ratios exist. For a literal chain followed by its transpose-reflected copy, `c_sew=∏_j c_j(q)^2`, including any additional common skeleton factor in `ν`.

This is a hypothesis about the **actual gluing and twist insertion**. An arbitrary positive coarse kernel does not automatically give (AC14). If a twist remains in a block scalar or in a different boundary condition, it must be kept explicitly. Nor may independently chosen reflected backgrounds be declared to be the same q.

### Theorem AC-3: reflected trace bound with the actual common law

Let

\[
h_\pm(q)=\operatorname{Tr}(P_\pm S_q^*S_q)
=\|S_qP_\pm\|_{\mathrm{HS}}^2.
\]

`Tr` is the ordinary operator trace on the Hilbert space with normalized counting measure; it is not divided by the number of boundary states.

Then `h_+(q)≥1`, since the constant function has norm one, is center-even, and is preserved by each bistochastic block. Also `h_-(q)≥0`. With

\[
Q(dq)=\frac{\nu(dq)c_\mathrm{sew}(q)h_+(q)}
{\int\nu(dq)c_\mathrm{sew}(q)h_+(q)}, \tag{AC15}
\]

the exact magnetic ratio is

\[
\boxed{
b=\frac{Z_0-Z_1}{Z_0+Z_1}
=\mathbb E_Q\frac{h_-(q)}{h_+(q)}.
} \tag{AC16}
\]

The kernel entries of `S_q^*S_q` are nonnegative, so `Tr(S_q^*S_q C_v)≥0`; hence `0≤h_-≤h_+` and the displayed ratio lies in `[0,1]`.

Let `D_-=2^{d−1}`, `ρ_j(q)=||T_j(q)P_-||`, and `η_j(q)=||T_j(q)P_-||_HS²=Tr(P_-G_jP_-)`. Then

\[
h_-(q)\le
\min\left\{
D_-\prod_j\rho_j(q)^2,
\min_j\left[\eta_j(q)\prod_{\ell\ne j}\rho_\ell(q)^2\right]
\right\}. \tag{AC17}
\]

Thus the right side divided by `h_+(q)` and capped by one can be averaged under the **same Q** to bound b. The looser bound

\[
b\le D_-\mathbb E_Q\prod_j\rho_j(q)^2 \tag{AC18}
\]

is valid, but the dimension factor must not be omitted.

**Proof.** Center equivariance gives invariant even/odd subspaces. The trace identities follow from `Z_0±Z_1=2∫ν c_sew h_±`. On the odd subspace, operator norms multiply. Bounding the Hilbert–Schmidt norm by dimension times the operator norm gives the first term of (AC17). For any chosen block j, the ideal property `||AT_jB||_HS≤||A||||T_j||_HS||B||` gives the second. ∎

This is a finite affine-phase certificate for a genuinely positive reflected gluing. It is not a declaration that local character contraction alone solves the periodic or infinite-volume problem. In particular, the odd dimension factor, common skeleton correlations, and the matched reflection assumption are visible in the statement.

## 5. A family where the absolute rank budget fails but the phase certificate is exact

Take translation relations

\[
A_a=\{(u,v'):v'=u+a\},\qquad a\in G.
\]

Every one has relation rank `d`. Choose their actual normalized weights to be

\[
\pi=(1-\epsilon)\left[\frac{1+\delta}{2}\delta_0+
\frac{1-\delta}{2}\delta_v\right]
+\epsilon\,\mathrm{Uniform}(G),
\quad 0<\epsilon<1,\quad |\delta|<1.
\]

The kernel is strictly positive. The operator is convolution by π and is diagonal in the Walsh basis. On every odd character its eigenvalue is `(1−ε)δ`. Therefore

\[
\rho=(1-\epsilon)|\delta|,
\qquad E(2^{\operatorname{rank}L}-1)=2^d-1. \tag{AC19}
\]

The rank budget diverges with d while the odd contraction is independent of d and vanishes at `δ=0`. Strong affine relations are retained; their phase balance creates the contraction.

For a reflected sequence of n identical such blocks,

\[
h_-=D_-[(1-\epsilon)\delta]^{2n},
\qquad
h_+=1+(D_--1)(1-\epsilon)^{2n}. \tag{AC20}
\]

The exact ratio is `h_-/h_+`, with no logarithmic expansion. This is an explicit finite family proving that the new certificate can succeed where the unsigned rank estimate cannot even enter its smallness regime.

The executed skeleton example also uses two q states with different block scalars. Its actual weights are proportional to `ν(q)c_sew(q)h_+(q)`, not ν alone. The direct partition ratio agrees exactly with (AC16), and differs from the erroneous prior-weight average; see the accompanying JSON.

## 6. Local target balance need not survive gluing

For `x,m∈F_2`, let

\[
K_1(x,m)=1+t(-1)^x,
\qquad
K_2(x,m)=1+t(-1)^{x+m},\qquad 0<t<1.
\]

Both are strictly positive and have individually balanced target marginals:

\[
\mathbb E_xK_1(x,m)=\mathbb E_xK_2(x,m)=1.
\]

But retaining the common x during gluing gives

\[
\mathbb E_xK_1(x,m)K_2(x,m)=1+t^2(-1)^m,
\qquad b=t^2\longrightarrow1. \tag{AC21}
\]

Each kernel is a positive mixture of an unconstrained affine component and one rank-one affine constraint. The missing information in its target marginal is the boundary character that can close against the other block. This shows why one local Fourier coefficient cannot replace the relation/transfer state when blocks are glued.

For completeness, if normalized densities have Fourier coefficients `r_1(γ),r_2(γ)` on their full shared binary space, the exact glued target ratio is

\[
\frac{\sum_\gamma r_1(\gamma)r_2(\tau+\gamma)}
{\sum_\gamma r_1(\gamma)r_2(\gamma)}. \tag{AC22}
\]

Both the target-producing convolution and the denominator must be kept. Setting only the individual `r_j(τ)` to zero leaves the numerator's other pairs untouched.

## 7. Three further obstructions that the certificate avoids

### 7.1 A shared random phase cannot be averaged separately in each block

On `G=F_2`, let `J` be uniform reset, `C` the nontrivial translation, and let one shared skeleton bit q be uniform. Define

\[
T_q=(1-\epsilon)C^q+\epsilon J.
\]

Each kernel is strictly positive and bistochastic. Separately averaging q gives `E_qT_q=J`, whose odd channel vanishes. But the true two-block gluing has the same q in both factors:

\[
E_q(T_q^*T_q)=J+(1-\epsilon)^2P_-.
\]

Its twist bias is `(1−ε)^2`, arbitrarily close to one. Multiplying separately averaged kernels would instead give zero. This remains a counterexample even with a reflected positive sewing. Hence (AC8)–(AC13) must be applied conditionally on the retained shared skeleton; final averaging is (AC15), not an independent resampling of q per block.

### 7.2 Small odd operator norm is insufficient without the closed denominator

Take `G=F_2²`, target shift `v=(1,0)`, and another nonzero `a` independent of v. For `0<ε<1/2`, choose a strictly positive translation distribution

\[
\pi(0)=\epsilon,\qquad \pi(v)=\epsilon^2,
\qquad\pi(a)=\pi(a+v)=\frac{1-\epsilon-\epsilon^2}{2}.
\]

Let T be convolution by π. It is bistochastic and center-equivariant. Both odd Fourier eigenvalues are `ε−ε²`, so

\[
\|TP_-\|=\epsilon-\epsilon^2\longrightarrow0.
\]

However, for the unreflected one-cycle quantities `Z_m=Tr(TC_v^m)`,

\[
Z_0=4\epsilon,\quad Z_1=4\epsilon^2,
\quad b=\frac{1-\epsilon}{1+\epsilon}\longrightarrow1. \tag{AC23}
\]

The even trace is `2ε(1+ε)→0`. The constant eigenvalue one is canceled in that trace by another even eigenvalue tending to minus one. Entrywise positivity does not imply positive semidefiniteness.

For the reflected object `T* T`, the even trace is instead

\[
1+[2\epsilon(1+\epsilon)-1]^2\ge1,
\]

and the odd trace is `2(ε−ε²)^2`. This is precisely the denominator protection used in AC-3. It cannot be omitted from an application to periodic traces.

### 7.3 Small individual character norms can hide a rare collective odd mode

Write `u=(u_0,u')∈F_2×F_2^{d−1}` and take the target shift in `u_0`. Average the invertible affine maps

\[
M_a(u_0,u')=(u_0+a\cdot u',u'),
\qquad a\in F_2^{d−1}.
\]

All graph relations have maximal rank and preserve the target center symmetry. Their average maps each odd character to the same uniform average of all `D_-=2^{d−1}` odd characters. Its odd matrix is the rank-one projection with every entry `1/D_-`.

Add a reset weight `0<ε<1` to make the kernel strictly positive. Then every individual odd character has output norm squared `(1−ε)^2/D_-`, tending to zero with d, while the odd operator norm is `1−ε`. The surviving unit eigenfunction, in normalized counting measure, is

\[
\sqrt{D_-}\,(-1)^{u_0}\mathbf1_{\{u'=0\}}.
\]

Its support has probability `1/D_-`. It is a rare collective mode. The complete Gram matrix in (AC9) detects it through its off-diagonal entries; a diagonal-only certificate does not.

## 8. When a common strong affine support may be compressed

Suppose every component of a block has the same left and right affine projection supports `U_0,V_0`, and the actual target symmetry preserves the supports. One may restrict the boundary state spaces to these supports with their induced uniform measures. Each relation then has full projections relative to the restricted spaces, so the proof of AC-1 applies in the corresponding normalized Hilbert spaces, allowing different left and right dimensions. The closed-trace statement in §4 still requires compatible intermediate spaces and a common closing boundary space.

The counting normalization must be carried through every gluing. For a shared support `W_0⊂G`,

\[
\mathbb E_{z\in G}K_1(u,z)K_2(z,v)
=\frac{|W_0|}{|G|}\,
\mathbb E_{z\in W_0}K_1(u,z)K_2(z,v). \tag{AC24}
\]

The factor `|W_0|/|G|` is retained in the actual scalar ledger, possibly depending on q. If two branches have different projection supports, they cannot be merged into a single restricted uniform state space without preserving the branch weights and their overlap factors.

The twist must also preserve the retained support. For a kernel supported on `W_0×W_0`, a seam shift taking `W_0` to a disjoint coset can give `Z_1=0` while `Z_0>0`. Treating that shifted sector as the same compressed support would erase a genuine imbalance. The finite control in the script has `|W_0|/|G|=1/2`: a support-preserving target has bias zero, while an outside shift has bias one.

## 9. Executed checks and what is still missing physically

Run

```bash
python -I -B affine_channel_checks.py
```

All arithmetic is exact `Fraction`/GF(2); only the Python standard library is used. Assertions cannot be disabled.

Executed controls:

- 144 balanced affine relations and 36 strictly positive mixtures, checking bistochasticity and the signed partial-permutation formula;
- 1,008 exact signed-collision Gram entries, including their direct Walsh-matrix evaluation;
- the full-rank phase-cancellation family and a nonconstant actual skeleton normalization example;
- all four strict-positive counterexamples in §§6–7;
- exact common-support compression with its counting factor and support-preserving versus support-changing twists.

The finite theorem needs an actual Wilson construction to provide: a useful boundary split with the two-sided projection property (or a justified common-support compression), the correctly normalized conditional affine-state weights, a center-equivariant channel, and a matched reflected sewing or another lower bound on the even trace. The phase-pairing or Gram estimates must then be proved under those actual weights. None of these inputs is supplied merely by a small relation rank or a local target marginal.

This packet provides an alternative finite certificate where strong relation rank is harmless and phase cancellation is retained, together with counterexamples locating the extra data needed for gluing. It does not identify the affine block operator with the full Yang–Mills physical transfer, and does not close the neutral-purity, seven-sector, continuum, or infinite-volume gaps.
