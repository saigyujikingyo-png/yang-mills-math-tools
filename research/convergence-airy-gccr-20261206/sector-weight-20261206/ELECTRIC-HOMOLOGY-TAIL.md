# Gauss-law and homology bounds for the complete electric trace

2026-12-06. A computable SU(2) representation-multiplicity upper bound,
followed by a positive Z2 cycle polynomial. This pays an electric heat-trace
tail in the sector certificate; it is not a non-Abelian confinement estimate.

## 1. A spanning unicycle removes redundant dimension factors

For a finite connected graph, a physical spin-network label j has
multiplicity d_phys(j)=product_v m_v, where m_v is the singlet multiplicity
of the incident representations. This is the Peter-Weyl/intertwiner basis
described in Burgio et al., https://arxiv.org/abs/hep-lat/9906036 .

Write d_e=2j_e+1. Select one incident representation e_v at vertex v.
Since m_v copies of V_(j_e_v) fit inside the tensor product of the other
incident representations,

    m_v d_(e_v) <= product_(other incidences) d_e,
    m_v <= product_(all incidences) d_e / d_(e_v)^2.    (E.1)

Choose a spanning connected unicyclic subgraph H. Orient its unique cycle
cyclically and orient every attached tree toward the cycle. Every vertex
then has one outgoing H edge and every H edge is selected exactly once.
Multiplication of (E.1) gives

    d_phys(j) <= product_(e not in H) d_e^2.           (E.2)

This is stronger than the unconstrained link Hilbert-space multiplicity
product_e d_e^2. Length-two cycles made of independent parallel edges are
allowed. For graphs with self loops, count the two incidences separately
in (E.1); the present implementation uses the loop-free periodic 2^3 graph.
The result is an upper bound, not an equality or a complete solution of
the non-Abelian intertwiner constraints.

## 2. Gauss parity and electric characters

Set n_e=2j_e and x_e=n_e mod 2. The center part of Gauss law implies

    boundary(x)=0 in Z2^V.

On the three-torus, let h_i(x) be the parity of x on the noncontractible
coordinate cut i. The electric sector is h(x)=e in Z2^3.

For K^s, s>=1 integer, the representation eigenvalue is
product_edges r_(n_e)^s, with r_n=I_(n+1)(beta)/I_1(beta). Define

    gamma_e=0 for e in H, gamma_e=2 otherwise,
    g_(e,p)=sum_(n>=0, n mod2=p) (n+1)^gamma_e r_n^s.

Then the exact positive polynomial

    Z_e(g)=sum_(boundary x=0, h(x)=e) product_edges g_(edge,x_edge)

satisfies

    Tr_(physical sector e) K^s <= Z_e(g).             (E.3)

For a common doubled-spin cutoff J, split each g into retained a and tail b.
Every omitted label has at least one n_edge>J, so

    Tr[Q_J K^s Q_e] <= Z_e(a+b)-Z_e(a).               (E.4)

The difference has a polynomial expansion with NONNEGATIVE coefficients
in a and b. Thus one may replace both a,b by upper bounds and evaluate
the difference exactly. This avoids subtracting a large independently
bounded upper and lower full trace, and avoids a numerical cancellation
error. Additional non-Abelian fusion constraints can only improve it.

## 3. Fully rational Bessel and tail bounds

For rational beta, use the positive series

    I_nu(beta)=(beta/2)^nu sum_(k>=0)
                (beta^2/4)^k/[k!(nu+k)!].

A finite partial sum is a lower bound. Its first omitted term times the
geometric remainder from the next term ratio gives a rational upper bound.
Dividing an upper numerator by the positive lower I_1 gives a rigorous
upper bound for r_n; r_0=1 is exact.

Termwise comparison of the same series gives

    I_(n+3)/I_(n+1) <= beta^2/[4(n+2)(n+3)].

Consequently same-parity weighted terms have ratio at most

    [(n+3)/(n+1)]^gamma
        [beta^2/(4(n+2)(n+3))]^s,                     (E.5)

which decreases with n for gamma=0 or 2, s>=1. Sum finitely until this
ratio is below 1/2, then bound the remaining infinite tail geometrically.
This works for any finite beta; the number of terms and constants depend
on beta. No floating Bessel evaluation is used by the acceptance gates.

## 4. Exact periodic 2^3 implementation

There are 8 vertices, 24 independent positive links, cycle-space rank 17,
and 3 independent homology characters. The code enumerates all 131,072
closed binary cycles using a fundamental-cycle Gray code. Each homology
class has exactly 16,384 cycles. It accumulates the positive coefficients
of Z_e according to the number of occupied H and complementary edges.

The local inequality (E.1) is also checked for all 4,096 six-valent label
tuples with doubled spins 0 through 3. On every binary cycle the exact
physical multiplicity (products of 1,1,2,5 for degrees 0,2,4,6) is compared
with (E.2), not merely with an averaged bound.

All displayed upper numbers in ELECTRIC-HOMOLOGY-TAIL.json are Decimal
values rounded toward +infinity from Fraction results. For example the
new all-sector electric-tail upper bound is smaller than the unconstrained
24-link bound by about 2.43e4 at beta=1,J=2,s=1, and by about 1.01e10 at
beta=8,J=8,s=1. These are ratios of two conservative bounds, not measured
physical suppression factors. At beta=8 both absolute bounds remain large;
this improvement alone does not pay an interacting relative trace budget.

The script also computes an exact finite j=0,1/2 physical electric trace
at r_1=1/4 as a separate integer/Fraction control. That artificial r_1
control is not labelled as an interacting Wilson result.

## 5. Scope

At fixed beta and graph, the electric tails tend to zero factorially with
the cutoff. Evaluating Z_e grows with cycle rank; the 2^3 enumeration is
not a scalable algorithm for arbitrary volume. Tensor contraction or
additional estimates would be needed there. In particular no bound here
is declared uniform as a->0 or L->infinity.

Root derived and implemented this lemma. An independent internal reviewer
checked the unicyclic dimension argument and its use in the finite Wilson
calibration. The original heat-transfer certificate reuses earlier positive
electric truncation; this note supplies a sharper, sector-resolved tail.
