# Independent review: ordinary conjugation rigidity and polar rank

2026-12-06. Reviewed
`five-cycle-rank-work/CONJUGATION-RANK-RIGIDITY.md`, CR1–CR12, its exact
certificate output and the implementation `conjugation_rank_checks.py`.
Baseline `52a56fa0f82c8cab32da432da231fa4862b282c2`. This was a separate
direct mathematical and code inspection. The author's exact program output
was inspected; it was not rerun by this reviewer. No random sampling,
upstream theorem replay or external model session is claimed.

## Verdict

**The stated deterministic finite results pass.** No missing transpose,
conductance, dimension, volume or normalization factor was found. CR7
pays invertibility through a precise total-energy hypothesis, while CR9
and the complete-graph counterexample correctly prevent replacing it by
an unqualified small Rayleigh quotient. The actual period-two slab
example satisfies the stated transport and marking constraints.

The physical hypotheses remain open: a useful joint law for gamma,
E_tau/c and any bad-edge inventory under the actual common Wilson
boundary distribution. The note correctly does not infer them from one
constructed Pauli background or a generic irreducibility assertion.

## 1. Ordinary symmetric gap and the Gram identity

For a zero-energy symmetric field, edge transport fixes all values from
one root. Closing a path forces its root value to commute with that
path's holonomy. Conversely a symmetric root matrix commuting with all
based holonomies transports consistently to a zero-energy field. Thus
the full-kernel characterization in CR2 is correct, including the need
for contractible loops when the connection is nonflat.

For A=X_x R_e and B=tau_e R_e X_y,

    A^T A-B^T B=R_e^T X_x^T X_x R_e-X_y^T X_y
                 =A^T(A-B)+(A-B)^T B.

Multiplying by R_e identifies its Frobenius norm with the ordinary
symmetric edge residual. The operator norms of A and B are those of
X_x and X_y, respectively, so CR3 follows with their sum and then with
2M. The center sign disappears by tau_e^2=1, without an independence
or averaging assumption. The projection constant in CR2 is precisely
c when applied to S=X^T X. Therefore CR4 has the correct factor four.

## 2. Pointwise rank, the threshold and the polar bound

CR4 gives each Frobenius deviation at most 2M r. At a vertex with
largest matrix norm, the largest eigenvalue of S is M^2, so

    M^2<=c+2M r,       M<=r+sqrt(c+r^2).

At any other vertex the smallest eigenvalue is at least c-2M r.
Substitution proves CR6. With t=r/sqrt(c), the function
`2t^2+2t sqrt(1+t^2)` is increasing on t>=0 and equals one precisely
when t^2=1/8; squaring at that equality introduces no spurious positive
root because 1-2t^2 is then positive. Thus CR7 is exactly the positivity
condition for this displayed rank lower bound.

The SF3 polar inequality divides each edge residual by the sum of its
two minimum singular values. Under CR7 the sum is at least
`2 sqrt(mu(c,r))`. Weighted Cauchy–Schwarz with w_e consequently gives
the factor `sqrt(sum J_e^2/w_e) sqrt(E_tau/mu)` in CR8. The scalar
volume factor in CR9 is also exact because the total matrix norm is
dn c. Rescaling conductances changes E_tau and gamma together and
cancels in CR8 as stated. The optional vertex-mass version correctly
pays the smallest vertex mass for a pointwise conclusion.

## 3. Paid bad vertices, CR10–CR11

A bad vertex has one eigenvalue of S-cI below -theta c; its squared
Frobenius deviation is therefore greater than theta^2 c^2. Summing
this and applying the ordinary Poincare bound proves CR10.

At each good vertex the polar exists with minimum singular value at
least sqrt((1-theta)c). The good-good edge costs obey the same weighted
Cauchy–Schwarz bound. Every remaining edge compares two orthogonal
matrices and has operator defect at most two, yielding the exact
incident-bad-edge term in CR11. Choosing I at a bad vertex preserves
any external field; good polar factors preserve fields under the
explicit SF3 hypotheses. The actual SF1 slab has none.

Loops count once in the cost. Replacing the incident-edge sum by the
maximum incident strength times the number of bad vertices can only
overcount edges and is safe. No independent bad-site model is used.

## 4. Actual transport example and rational gap certificate

For imaginary unit quaternions a,b, L_a and R_b are skew orthogonal
and commute, so L_a R_b is symmetric. The trace formula gives zero
trace, and the nine products are Frobenius orthogonal with squared
norm four. Together with I this is the full ten-dimensional symmetric
matrix space. The common norm factor four appears in both energy and
field norm, hence does not rescale the component Laplacian eigenvalues.

Each specified Pauli transport conjugates these basis matrices by a
sign, so the ordinary operator really splits into the ten scalar
8-by-8 signed graph blocks implemented in the script. The unmarked
scalar block on the period-two three-torus has the eight independent
characters with eigenvalues 4 times their Hamming weights, hence
`0,4,4,4,8,8,8,12`. The other blocks' displayed pivots are positive.
The inspected Fraction LDL routine reconstructs the shifted matrix
exactly, not merely its diagonal pivots. Thus its acceptance certifies
each traceless block strictly above 3/5; combined with the scalar
block this gives the full CR2 gap at least 3/5.

The actual SF1 realization is valid: L_a uses B=a,A=1, while R_b
uses B=1,A=-b. The two retained boundary layers are distinct for
N2>=2, so every listed positive transverse edge can receive the stated
pair of actual link values. Arbitrary other frozen links then complete
a legitimate finite Wilson configuration; no inconsistent prescribed
plaquette values are being imposed independently.

The proposed Q=L_i R_i is exactly diag(-1,-1,1,1). It commutes with
L_i,R_i and anticommutes with L_j,R_j. The listed transports put the
latter precisely on all four direction-3 wrap edges. Hence
`Q R_e=tau_e R_e Q` on every edge and the complete marked signed
energy is zero with full rank. Its Gram is I, so there is no conflict
with a positive ordinary symmetric gap.

The rational square-root routine is an upper enclosure by integer
square root of a rounded-up scaled numerator. The lower bound mu
is decreasing with its r argument; replacing both square roots by
those upper bounds is conservative. The special exact zero-energy
case and the strict positive-definite perturbed cases are separated
correctly in the executable.

## 5. Countercontrols and evidence limits

The old rank-two signed null mode supplies a nonzero traceless ordinary
parallel Gram deviation, so CR2 fails there exactly as claimed. The
embedded U(1) left/right subgroup preserves two real planes, giving
the specified nontrivial symmetric invariant in the four-dimensional
quaternion representation. The manuscript properly limits that claim
to this representation.

For the complete-graph volume control, weight 1/n gives scalar graph
gap one. The identical Pauli-loop operator at every vertex has
traceless gap eight. The combined ordinary gap is therefore one.
Only the n-1 edges touching the zero matrix contribute to signed
energy: each has squared defect four and weight 1/n. This yields
E_tau=4(n-1)/n, c=(n-1)/n and lambda_tau=1/n, while the bad vertex
remains singular. The ratio E_tau/(gamma c)=4 correctly prevents
CR7 from firing. This is explicitly an abstract multigraph control,
not an actual Wilson distributional result.

The note provides a deterministic certificate at a frozen boundary,
including a genuine original-slab example. It does not supply the
probabilities of its hypotheses or their physical-volume scaling.
