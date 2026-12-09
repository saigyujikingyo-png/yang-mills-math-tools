# OP6 — Exact centering changes the neutral source reserve exponent

2026-12-09. **PROVED-DRAFT**, linked to OP2/OP3 of `REPORT.md`.

## 1. The new obstacle and the precise law

OP2 includes the constant source in the even-degree space. Its leading
Hermite source is therefore not centered under the actual common source
Gram. Vacuum subtraction must be paid before the result is used as a
centered-source obstruction.

The law here is exactly the coherent collective-root conditional of the
original four-dimensional periodic SU(2) Wilson model described in
`REPORT.md`, with time direction 2, target twist `t23`, and the spatial
direction-3 winding source `x=Re Q`. All original faces remain. The
common Gram D_t and minority Gram N_t are those of OP2; in particular
the centering measure is D_t, not Haar, the plus class, or its limiting
arcsine law. This still does not identify conditional centering with
orthogonality against the full physical Perron vector.

For an even integer L>=2 define

    V^0_(L,t)={f: degree(f)<=L, f(-x)=f(x), D_t(f,1)=0},
    rho^0_L(t)=inf_(0!=f in V^0_(L,t)) 2N_t(f)/D_t(f).

All complex linear combinations and all source interference are retained.
The signed posterior is nonnegative, so its compressed norm on this
centered neutral source space is exactly `1-rho^0_L(t)`.

The trigger was recorded before the dedicated literature retrieval.
SciSpace located Berriochoa, Cachafeiro and Marcellan (1999), *A study of
the generalized Christoffel functions with applications*, DOI
`10.4310/MAA.1999.v6.n3.a4`. The complete proofs of Theorems 5–7,
including the representer decomposition and the restricted Gram inverse,
were read from the original institutional PDF (PDF pp.5–9). The source
studies polynomial linear constraints in a general finite Hilbert space.
We use that finite-dimensional mechanism, and derive the Wilson
asymptotic and all constants below independently.

## 2. Exact centering and the leading constant

Let `g_(j,t)` be the monic Hermite polynomial from OP2 and put

    gamma_j=G_t(g_(j,t))=sqrt(pi) j!/[(4t)^j sqrt(2t)],
    delta_j(t)=D_t(g_(j,t),1),
    mu_j=(1/pi) int x^j d sigma(x).

For even j, `mu_j=binom(j,j/2)/2^j`. In particular
`mu_(L-2)/mu_L=L/(L-1)`.
For all sufficiently large t, `delta_L>0`. The polynomials

    u_(j,t)=g_(j,t)-[delta_j(t)/delta_L(t)]g_(L,t),
              j=0,2,...,L-2,                              (OP6.1)

are an exact basis of `V^0_(L,t)`. Their constraint is zero at every t;
no asymptotic centering error is silently discarded.

**Theorem OP6.** For every fixed even L>=2, with `J=L-2`,

    rho^0_L(t) ~ [4(L-1)^3/(3L-4)] c_J t^(-J-1/2),
    c_J=sqrt(2)(J!)^3/[sqrt(pi)(2J)!].                  (OP6.2)

The same equivalence holds uniformly for every sequence of even integers
`L=o(t^(1/5))`. An asymptotically minimizing source is `u_(L-2,t)`
from (OP6.1).

Thus exact neutral centering costs two degrees in the exponent. It does
not produce a positive degree-independent worst-exterior reserve.
For L=2 the constant is `2 sqrt(2/pi)` and the exponent is `-1/2`.
For L=4 the constant is `9/sqrt(2pi)` and the exponent is `-5/2`.
Odd polynomials were already centered by the x->-x symmetry; OP2 does
not incur this two-degree change in the odd electric sector.

## 3. Proof for the whole centered span

In the basis `u_(j,t)/sqrt(gamma_j)`, the G_t Gram is

    I+v v*,    v_j=[delta_j/delta_L]sqrt(gamma_L/gamma_j).   (OP6.3)

This is the paid rank-one correction caused by exact centering. It is
positive and approaches the identity for fixed L. It cannot be replaced
by deleting the constant row and column from the uncentered Gram.

At fixed L, the polynomial limit of the final basis vector is

    H_L(x)=x^(L-2)[1-L x^2/(L-1)].

Writing `M_j=D_0(x^j)=pi binom(2j,j)/4^j`, its exact squared norm is

    D_0(H_L)=F_L M_(L-2),
    F_L=(3L-4)/[4(L-1)^3].                             (OP6.4)

Indeed expand the square, use
`M_(j+1)/M_j=(2j+1)/(2j+2)`, and simplify. The Gaussian norm of this
last basis vector is asymptotic to `gamma_(L-2)`; the additional
degree-L component contributes only the ratio
`gamma_L/gamma_(L-2)=L(L-1)/(16t^2)`.

In the basis (OP6.3), all earlier D_0 diagonal entries have strictly
smaller powers of t. The largest generalized eigenvalue of D_0 relative
to G_t is bounded below by the Rayleigh quotient of the last vector
and above by the trace, because the G_t matrix is at least I. Hence

    lambda_max(D_0 relative to G_t on V^0_(L,t))
       ~ F_L a_(L-2)(t),

where a_j is OP3's exact leading diagonal. OP3's N_t/G_t and D_t/D_0
quadratic-form comparisons apply to every polynomial in this moving
subspace. They give (OP6.2), including all t-dependent coefficients.

## 4. Explicit uniform bounds paying the moving constraint

Use OP3's `d=d_L`, `e=e_L`, `n_-`, `n_+` and `a_j(t)`. Define

    kappa=sqrt(2L+1)[d+e(1+d)],
    R=(1+kappa)/(1-kappa),       zeta=R-1,
    b0=L/(L-1),                 B=R sqrt(2L+1),
    tau=[d(1+b0 R)+b0 zeta]/sqrt(F_L),
    K=(1+d)^2(1+B)^2,
    h=[L/(2t)]^2,               q=L(L-1)/(16t^2).

Assume the conditions of OP3, `kappa<1` and `tau<1`. Then

    [2/(F_L a_J)] n_-
      /{(1+e)[(1+tau)^2+(K/F_L)h/(1-h)]}
       <= rho^0_L(t)
       <= [2/(F_L a_J)] n_+(1+B^2 q)
                    /[(1-e)(1-tau)^2].                (OP6.5)

These are conservative finite inequalities. They are not asserted to
have sharp admissibility thresholds in L and t.

**Constraint control.** The bilinear consequence of OP3.2 and the
Hermite comparison imply, for even j<=L,

    |delta_j-pi mu_j|
       <= pi sqrt(mu_(2j)) [d+e(1+d)]
       <= kappa pi mu_j.                              (OP6.6)

Here `mu_j>=1/sqrt(2j+1)` for even j. This follows by induction from
the central-binomial recurrence: the squared induction comparison
reduces to `1>=0`. Thus delta_L>0, every `b_j=delta_j/delta_L`
satisfies `0<b_j<=B`, and

    |b_J-b0|<=b0 zeta,        b_J<=b0 R.

Consequently

    ||u_(J,t)-H_L||_(D0)
       <=[d(1+b0 R)+b0 zeta]sqrt(M_J)
       =tau ||H_L||_(D0).                             (OP6.7)

The final D_0 diagonal therefore lies between
`(1-tau)^2 F_L a_J` and `(1+tau)^2 F_L a_J`.
Every earlier diagonal is at most `K a_j`, and OP3's ratio bound gives

    sum_(even j<J) a_j <= a_J h/(1-h).

The G_t Gram is at least I. The Gaussian squared norm of its final
basis vector is at most `1+B^2q`. These two facts give the lower and
upper bounds on the largest generalized eigenvalue used in (OP6.5).
Finally apply `n_-G_t<=N_t<=n_+G_t` and
`(1-e)D_0<=D_t<=(1+e)D_0`.

For `L=o(t^(1/5))`,

    d=O(L^(5/2)/t),       e=O(L/sqrt(t)),
    kappa=O(L^3/t+L^(3/2)/sqrt(t)),
    tau=O(L^4/t+L^(5/2)/sqrt(t))=o(1),
    (K/F_L)h=O(L^5/t^2)=o(1),    B^2q=O(L^3/t^2)=o(1).

The OP3 errors also vanish in this smaller regime. This proves the
uniform assertion. In particular it still includes logarithmic source
degree along the stated `t=beta N0N1` physical-size refinement path;
that degree comparison alone does not certify physical-energy admission.

## 5. What this repairs and what it leaves open

The retained neutral source now has zero expectation under the exact
common root conditional, not merely under a limiting measure. Its
reserve still vanishes, including at growing degree, but with a different
sharp exponent and constant. The derivation rules out using an
uncentered conditional Gram as a centered neutral one for free.

This does not compare the coherent exterior with the actual outer law,
nor identify D_t with the physical Perron/source pair law. It therefore
does not bound the physical centered propagation norm, establish a
physical gap, or contradict such a gap. No extra event is counted for
the exact basis formula alone; the returned content is the constrained
whole-Gram asymptotic, the changed exponent and the paid growing-degree
comparison after the new vacuum-removal obstacle.
