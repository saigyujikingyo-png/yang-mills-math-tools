# Coordinate-even projections: a stronger finite Wilson bridge

2026-12-06. The concurrent research branch added `../NEON-DC01-DC02.md`
at `0ceaf690e7ee59db4f92aeab4e5673ad281f459b` and
`scalar/neon_dc01_controls.py` at
`8cf679728bd31876bb729901c3f55a09fbf61bbe`. Both were read and preserved by
fast-forward before this packet was published. This note records the useful
additional projected comparison and its scope. It does not infer it from
the unprojected comparison alone.

## 1. Two different projections must not be conflated

The projection in `DC01-PROJECTION-REPAIR.md` is

    Pi_123,+ = (I+C_1 C_2 C_3)/2.

It contains four electric characters. The new concurrent result instead
uses, for a subset S of the three spatial coordinate directions,

    Pi_S = product_(i in S) (I+C_i)/2.

For S={1,2,3}, this is the full neutral electric projection Pi_n, onto
e=000. For S empty it is the identity. The two projections above are not
interchangeable; in particular the generic counterexample to inferring
C123-even ordering remains relevant.

## 2. Finite Wilson comparison and its proof

Use ordinary finite SU(2) Wilson theory at theta=0, even nondegenerate
rectangular periods, normalized Haar measure, one common action
normalization, and center-twist plaquette stacks. Let k denote the three
original temporal twists and m the three original spatial twists. Then

    Z_(S,m) = 2^(-|S|) sum_(supp k subset S) Z(k,m)
             = Tr(Pi_S T_m^T).

The coordinate-even comparison is

    Z_(S,m) <= Z_(S,0).                                 (N.1)

To remove the magnetic components involving spatial direction i, quantize
along i. At fixed remaining k_hat, let A be the transfer with all twists
not involving i retained as static background. It is positive: signed
spatial plaquettes enter a strictly positive magnetic multiplier; the
electric Wilson convolution and physical gauge projection retain the
usual positive-transfer construction. Let D be the product of transverse
center cuts corresponding to the magnetic components to be removed.
These involutions commute with A and with each other. Every local
plaquette, including a plaquette with a fixed twist sign, is invariant
under a noncontractible center cut.

If i belongs to S, pair the terms k_i=0,1. Their average is

    Tr[A^(N_i) (I+C_tilde_0)/2 D].

Here the original time coordinate 0 is now a spatial coordinate. Put
P=(I+C_tilde_0)/2. Since A^(N_i) P is positive and commutes with D,

    Tr[A^(N_i) P D] <= Tr[A^(N_i) P].                    (N.2)

This follows directly from positivity of A^(N_i) P (I-D); it does not
require D itself to be positive. If i does not belong to S, k_i is always
zero and the same argument uses P=I. Sum with the remaining positive
averaging coefficients. Repeat for the other magnetic components; for
m=(1,1,1), removing direction 1 and then direction 2 is sufficient.
The geometry, remaining backgrounds, and normalization are unchanged
at each comparison. This proves (N.1) within the specified finite Wilson
transfer construction.

Root and an independent internal H3 reviewer checked this construction.
In direction 1, for example, the static twists are (n02,n03,n23)=(k2,k3,m23)
and the closing insertion is C_tilde_0^k1 C_tilde_2^m12 C_tilde_3^m13.
Dividing each background by its own Perron root would change (N.1);
such factors must be restored before using the partition-function ordering.

There is no corresponding pairing of k_i alone in the two-term set
{000,111}. Thus this proof does not establish (N.1) for Pi_123,+. It also
does not establish magnetic ordering for nontrivial electric characters,
whose Fourier averages contain negative coefficients.

## 3. The projected purity bridge now has a paid sign

Define F_(S,m)=log[Z_(S,0)/Z_(S,m)] and
psi_(S,m)=2 log Z_(S,m)(T)-log Z_(S,m)(2T). Then (N.1) gives

    F_(S,m) >= 0,
    psi_(S,0) = psi_(S,m)+2F_(S,m)(T)-F_(S,m)(2T)
               <= psi_(S,m)+2F_(S,m)(T).                (N.3)

This is a finite, coordinate-even version of the desired 3A inequality.
It strengthens the available B interface. Its special Wilson geometry is
exactly the extra input absent from an arbitrary positive-matrix argument.
It proves neither smallness of F_(S,m) nor a uniform physical gap.

Only the exact difference 2F(T)-F(2T) cancels a linear-in-T vacuum-energy
term. Dropping -F(2T) for the displayed upper bound retains that cost in
2F(T). The two statements must not be conflated.

At each removal step the concurrent draft further resolves the ratio as
1-2p_i^S, where p_i^S is the odd-cut weight aggregated over the actual
remaining backgrounds and the possible P constraint. The two-step
free energy is -sum_i log(1-2p_i^S). Those weights belong to the reoriented
transfer constructions, not the original temporal doublet.

## 4. Full neutral is still not the full physical trace

Let p_n(T)=Z_(n,0)(T)/Z_0(T). Exact restoration gives

    psi_0 = psi_(n,0)-2 log p_n(T)+log p_n(2T).          (N.4)

Combining (N.3) and p_n(2T)<=1 yields a second valid sufficient interface:

    psi_0 <= psi_(n,m)+2F_(n,m)(T)-2 log p_n(T).         (N.5)

For example psi_(n,m)<=epsilon_n, F_(n,m)<=f_n, and
p_n(T)>=1-delta imply

    psi_0 <= epsilon_n+2f_n-2 log(1-delta).              (N.6)

The last term is the cost of the seven omitted electric sectors. It is
not paid by the projected comparison. A separate local-vacuum
reconstruction may legitimately use a neutral field family, but matching
that family and its limits is a different claim from the user's full
finite-volume H_0 contraction target.

Similarly, replacing the original C123-even free oscillator benchmark by
the neutral trace requires checking which oscillator states the latter
retains. There is no automatic equality of these two projected traces.

## 5. Actual replay and limits

The preserved `scalar/neon_dc01_controls.py` was executed with
`python -I -B`. Its stdout and source hash are recorded in
`UPSTREAM-DC01-CHECKS.txt` and `UPSTREAM-DC01-REPLAY.json`.

It passed 2,048 Fraction paired-trace checks, exact full/projected ordering
and nonmonotone parity controls, and labelled floating calculations of
doublet thresholds, Casimir partial sums through maxnorm 256, and the
one-loop scale ratio. These diagonal controls check the operator algebra;
they are not a numerical proof of the reoriented Wilson seam construction.
The latter is the analytic argument in section 2.

The new additive contribution is preserved with its original authorship.
No outside Fable, Gemini, or Codex model was invoked or sent this packet.
