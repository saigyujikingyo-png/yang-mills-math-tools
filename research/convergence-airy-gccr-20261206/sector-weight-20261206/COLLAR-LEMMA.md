# A finite-range collar controls the true magnetic exponential

This analytic lemma repairs a specific truncation error: replacing the true
compression of an exponential by the exponential of a compressed generator.
It does not yet bound the electric high-spin trace tail or supply a physical
volume-uniform mass gap. Those are separate inputs.

## 1. Exact moment agreement

Let W be a bounded self-adjoint operator on the complete spin-network basis,
and let P_n <= P_N be the inner and outer all-edge representation cutoffs.
Suppose every nonzero W step changes each doubled edge label by at most r.
Put

    d = floor((N-n)/r)+1,     W_N=P_N W P_N on ran P_N.

A path beginning and ending in P_n which leaves P_N must increase at least
one label from <=n to >N and subsequently return that label to <=n. This
requires at least d outward and d return steps. Thus, including all invariant
intertwiner channels and with no approximation to their coefficients,

    P_n W^k P_n = P_n W_N^k P_n,       0 <= k < 2d.       (C.1)

Finite branching makes each matrix-element path sum finite. Equivalently,
the argument can be made with algebraic propagation supports and extended
by boundedness. The same equality holds for every polynomial of degree <2d.

For the complete K4 triangular Wilson-face multiplication,
W=sum_f Tr(U_f)/2, there are four faces, r=1, and ||W||<=4. For the new
three-loop commutator model there are three signed faces, r=2, and ||W||<=3.
The latter remains true in all four signed backgrounds. Neither bound is
automatically a bound for the entrywise-absolute/Metzler shadow.

## 2. Taylor and Chebyshev bounds

Let ||W||<=c and beta>=0, t=beta c. Both full and outer shifted exponentials
exp[beta(W-cI)] and exp[beta(W_N-cI)] are positive contractions. Their inner
compressions differ by at most one in operator norm. Taylor expansion and
(C.1) also give

    error <= 2 exp(-t) sum_(k>=2d) t^k/k!
           = 2 Pr[Poisson(t)>=2d].                       (C.2)

A substantially better self-adjoint estimate uses

    exp[beta(W-cI)]
       =exp(-t)[I_0(t) I+2 sum_(k>=1) I_k(t) T_k(W/c)].

The Chebyshev series converges absolutely in norm and ||T_k(W/c)||<=1;
the same bound holds for W_N/c. The polynomial terms below 2d cancel, so

    error <= 4 exp(-t) sum_(k>=2d) I_k(t)
           = 2 Pr[|S_t|>=2d],                           (C.3)

where S_t=X-Y for independent Poisson(t/2) variables. One may take the
minimum of 1, (C.2) and (C.3). This is a bound on the true compressed
exponential, not a statement that the two exponentials are equal.

For any q>1 the moment generating function of S_t gives the explicit
analytic majorant

    error <= 4 q^(-2d) exp[t(q+q^-1-2)/2].              (C.4)

Optimizing with log q=asinh(2d/t) gives

    error <= 4 exp[sqrt(t^2+(2d)^2)-t
                    -2d asinh(2d/t)].                  (C.5)

These bounds expose the scale of the collar. For fixed accuracy and large
t, the Chebyshev/Skellam estimate has a diffusive sqrt(t) degree scale,
with the logarithmic accuracy factor retained. The optimized expressions
can be evaluated using intervals. Alternatively, rational beta,c,q and
a rational Taylor remainder bound for exp yield an entirely rational,
possibly less sharp certificate without a numerical Bessel evaluation.

## 3. Use with the electric kernel

If K is diagonal and positive in the spin-network basis, it commutes with
P_n,P_N. Consequently

    ||P_n K^(1/2)(exp[beta(W-cI)]-exp[beta(W_N-cI)])
                         K^(1/2)P_n||
       <= ||K P_n|| error.                             (C.6)

In a fixed center sector the factor can be its actual largest retained
electric eigenvalue. Undoing the common magnetic shift multiplies the
absolute error by exp(beta c); one must propagate that factor consistently
with the same Perron normalization. Do not cancel it against an unrelated
shadow or background normalization.

This estimate can be combined with the positive electric truncation
T_N=M P_N K P_N M <= T=M K M: the finite nonzero spectrum of T_N is
that of P_N K^(1/2) M^2 K^(1/2) P_N. Equation (C.6) controls the magnetic
matrix needed there using a larger outer collar. The electric omitted
trace and a genuine denominator lower bound remain necessary.

## 4. Interior commutators in the three-loop model

The full face multiplication operators commute. If an inner Q has a full
one-step collar, A Q and B Q lie in P. In that case the stronger one-sided
identity holds:

    [PAP,PBP] Q = P[A,B]Q = 0.                          (C.7)

Thus j<=jmax-1 is sufficient for the stated one-sided interior check when
each commutator face changes j by at most one. The global compressed
commutator is generally nonzero at the boundary. Without the one-step
support premise, a generic compressed commutator need not obey (C.7).

## 5. Executed control

`collar_check.py` uses exact rational path-adjacency matrices. Inner radius
1 and outer radius 4 give d=4; powers 0 through 7 agree exactly, and power
8 has a nonzero return contribution. It also supplies an exact rational
Chernoff upper bound and a labelled floating exponential/Bessel diagnostic.
This is an index and algebra control, separate from the general proof above.
