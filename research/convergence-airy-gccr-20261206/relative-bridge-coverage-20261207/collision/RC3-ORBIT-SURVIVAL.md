# RC3 — center-orbit bridge cancellation and its paid survival law

Status: exact algebra **PROVED-DRAFT**; actual bridge-occupation hypothesis **CONDITIONAL / OPEN**. No effective Wilson coupling or physical scale is inferred.

## Trigger, retrieved operation, and new return

`RC3-TRIGGER.md` records the failed multiplication of marginal good-event probabilities. After that trigger we read Del Moral–Doucet–Singh, [A backward particle interpretation of Feynman–Kac formulae](https://www.stats.ox.ac.uk/~doucet/delmoral_doucet_singh_backwardfeynmankac.pdf), ESAIM M2AN 44 (2010), printed pp947–949, equation (1.1) and its explicit unnormalized version; and Del Moral–Miclo, [Annealed Feynman–Kac Models](https://perso.math.univ-toulouse.fr/miclo/files/2012/04/annealed.pdf), CMP235 (2003), printed pp193–194, equations (1)–(3), including the absorbing-state interpretation. The transplanted operation is to keep the loss-weighted path normalization. No particle convergence, annealing, or physical theorem from these papers is imported.

## RC3.1 quotient the exact bridge, retaining every stack face

Use the source-compatible selective-stack setup of ETD18 R10. Its selected target space is `X=SU(2)^S`, with K disjoint stacks `S_j`, and the free action `Z2^K` flips every target coordinate in one stack at once. All old relocation/source hypotheses remain required. Choose strictly positive middle times s_p and legal endpoint times with u_p+v_p+s_p=t_p for every selected face; no heat time is created. Let f,g and f_-,g_- be RC2's true smeared positive/signed endpoint factors. f,g are invariant under every stack flip; the signed factors transform by the character `chi(sigma)=(-1)^(sum sigma_j)`.

Choose any measurable section of the finite quotient `X/Z2^K`, with quotient Haar measure. For representatives x,y define

\[
A_j(x,y)=\prod_{p\in S_j}H_{s_p}(x_py_p^{-1}),\quad
B_j(x,y)=\prod_{p\in S_j}H_{s_p}(-x_py_p^{-1}),
\]
\[
E_j=(A_j+B_j)/2>0,\qquad O_j=(A_j-B_j)/2,\qquad
r_j=O_j/E_j=\tanh\ell_j,
\]
\[
\ell_j=\tfrac12\sum_{p\in S_j}
\log\frac{H_{s_p}(x_py_p^{-1})}{H_{s_p}(-x_py_p^{-1})}.
\tag{RC3.1}
\]

The orbit-averaged positive and character kernels are exactly `prod_j E_j` and `prod_j O_j`. With the **same** denominator D as RC2,

\[
d\mathbb Q(\bar x,\bar y)
=D^{-1}f(\bar x)g(\bar y)\prod_jE_j(x,y)
\,d\bar x\,d\bar y,
\]
\[
b^G=E_{\mathbb Q}\left[a(\bar X)b(\bar Y)\prod_jr_j\right],
\qquad
|b^G|\le E_{\mathbb Q}\prod_j|r_j|.
\tag{RC3.2}
\]

Here a=f_-/f, b=g_-/g in the chosen sections. Changing a section changes their signs and the corresponding r_j together, leaving the integrand invariant. In particular `|r_j|`, the positive bridge law and the upper bound are well-defined on the quotient.

**Proof.** Integrate the two independent center labels at the endpoints. Their relative label runs uniformly over Z2^K. A product heat kernel factorizes across disjoint stacks. Averaging with the trivial or total-parity character therefore gives the displayed E or O products. Divide only by their original positive integral D. Neither f nor g factorizes across stacks in this proof.

This removes common local endpoint-volume factors by exact algebra. It also keeps collective cancellations *inside a stack*: the contrast is the hyperbolic tangent of a **sum of signed log likelihoods**, not a product of absolute single-face contrasts. For two equal-time faces with relative targets h and -h, A_j=B_j and r_j=0 exactly. Such endpoint occupation has not been established for the actual Wilson bridge; the algebra alone is also valid in U(1).

## RC3.2 exact source-relative survival bookkeeping

Write `w_j=|r_j|<=1`, `Z_j=E_Q prod_{i<=j} w_i`, `Z_0=1`. If `Z_{j-1}>0`, define the actual survival-weighted law

\[
d\mathbb Q^{(j-1)}=Z_{j-1}^{-1}\prod_{i<j}w_i\,d\mathbb Q,
\quad
\alpha_j=E_{\mathbb Q^{(j-1)}}(1-w_j).
\]

Then the exact telescoping identity is

\[
Z_K=\prod_{j=1}^K(1-\alpha_j),\qquad |b^G|\le Z_K.
\tag{RC3.3}
\]

If one `Z_j=0`, all later Z's vanish and the bound already closes. Equation (RC3.3) does **not** use independently normalized backgrounds or a normalized-filter forgetting coefficient: it retains precisely the normalization lost at every survival stage.

For `G_j={|ell_j|<=L_j}` and `q_j=tanh L_j`, an actual estimate

\[
\mathbb Q^{(j-1)}(G_j)\ge p_j
\tag{RC3.4}
\]

implies `alpha_j>=p_j(1-q_j)` and hence

\[
|b^G|\le\prod_j[1-p_j(1-q_j)].
\tag{RC3.5}
\]

A sufficient, stronger way to verify (RC3.4) is
`Q(G_j | sigma(w_1,...,w_{j-1}))>=p_j` almost surely. Multiplying by the past product and integrating proves it. This is a conditional bridge-occupation requirement, not an independence assumption and not a claim about the unweighted Wilson marginal.

For an exceptional bridge event B^c, if `Q(B^c)<=epsilon` and the hypotheses are proved under Q conditioned on B, then
`|b^G|<=epsilon+(1-epsilon)prod_j[1-p_j(1-q_j)]`. Conditioning on B can change every later occupation estimate and must be paid explicitly.

## Exact calibration and the missing physical input

If K=38 and the **actual survival laws** give probability at least 1/2 to the collective event `1/3 <= A_j/B_j <= 3` at every stage, then `p_j>=1/2`, `q_j<=1/2` and

\[
|b^G|\le(3/4)^{38},\qquad
(3/4)^{38}+1/200000<1/40000.
\tag{RC3.6}
\]

The second term is an allowed exact upper budget for the inherited original-Wilson heat-prefix slack `.5[-P'log(1-delta_beta)]`; it is not asserted to hold at an unspecified finite lattice. Both rational inequalities are checked exactly. Thus (RC3.4) supplies a concrete acceptance target with original denominator and prefix error retained. It does **not** show that the actual Wilson bridge has these probabilities.

Marginals alone fail sharply. Let a single latent Bernoulli variable make all w_j equal q with probability p and all equal one otherwise. Every stack has good-event probability p, but

\[
E\prod_jw_j=(1-p)+p q^K,
\]

not `[1-p(1-q)]^K`. Under the survival law the good mass becomes
`p q^(j-1)/[(1-p)+p q^(j-1)]` and collapses. The checker verifies these identities with rational arithmetic. This is a regression control for the proposed estimate, not a Wilson model.

## Handoff to the actual gate

RC1 excludes spending further effort solely optimizing the old absolute collision split in the small-prefix regime. RC2 provides the correct endpoint-tilted channel and shows why even sources do not inherit Haar rates. RC3 turns that channel's common center-orbit structure into an exact positive bridge survival budget. The remaining nonabelian input is **a proved lower bound on the actual survival-weighted collective stack communication (RC3.4), or a direct estimate of the signed expectation in (RC3.2)**, with sources, all side faces and hidden transports retained. An ordinary marginal equator frequency, auxiliary heat gap, small positive finite handle reference, or zero classical twist action does not supply that input. All physical spectrum, volume-extension and continuum gates stay OPEN.
