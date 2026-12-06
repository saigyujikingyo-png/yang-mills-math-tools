# Independent review of the upstream multiplicity-space CP extension

2026-12-06. Reviewed `THETA-CERTIFICATE.md`, section T4, at upstream commit
`f4574d4`, against this branch's `CORE-GAP-HANDOFF.md` and `LITERATURE.md`.
This is an analytic review of T4; it does not independently rerun T3's
spectral certificates.

**Conclusion:** T4's coefficient map, Haar norm, complete positivity, and
finite-trace preservation are correct in its stated two-terminal,
parallel-path setting. The four-spin-half projector calculation is also
correct. The Racah sign example in the handoff is compatible with this
result and must not be presented as an obstruction to complete positivity.

## 1. Exact convention and dimension weights

For a path-label family `alpha`, let

    H_alpha = tensor_e V_(j_e),
    D_alpha = product_e (2j_e+1),
    I_alpha = Inv(H_alpha).

Choose an isometric inclusion `i_alpha: I_alpha -> H_alpha` and identical
orthonormal intertwiner bases at the paired end vertices. The coefficient
convention is

    F_C(g) = sum_alpha Tr_Ialpha[
        C_alpha i_alpha^* U_alpha(g) i_alpha ].

Here `C_alpha` is an arbitrary matrix on `I_alpha`; it is not already
rescaled to an orthonormal function basis. Peter-Weyl orthogonality gives

    ||F_C||_Haar^2 = sum_alpha ||C_alpha||_HS^2 / D_alpha.

Tensoring with the unit two-slot fundamental singlet is an isometry.
Decomposing the affected edge representations by consistent unitary
Clebsch-Gordan maps gives maps

    V_(beta,alpha): I_alpha -> I_beta,
    sum_beta V_(beta,alpha)^* V_(beta,alpha) = I_Ialpha.

Block diagonality of the decomposed product representation then gives the
exact multiplication rule

    C'_beta = sum_alpha V_(beta,alpha) C_alpha V_(beta,alpha)^*.

**There is no additional dimension factor in this convention.** The
dimension weights belong to the Haar Hilbert norm, not to this formula.
One elementary consistency check is `F_C(identity)=sum_alpha Tr(C_alpha)`:
the normalized fundamental loop equals one at the identity.

If instead `C_hat_alpha=C_alpha/sqrt(D_alpha)` denotes coefficients in an
orthonormal matrix-coefficient basis, the same rule becomes

    C_hat'_beta = sum_alpha sqrt(D_alpha/D_beta)
                      V_(beta,alpha) C_hat_alpha V_(beta,alpha)^*.

It remains completely positive, but its preserved trace functional is
`sum_alpha sqrt(D_alpha) Tr(C_hat_alpha)`, not the unweighted sum of traces
of `C_hat`. These conventions must not be mixed.

## 2. Complete positivity and the precise trace domain

The displayed rule is a Kraus formula between direct sums of matrix
blocks. Replacing every `V` by `I_d tensor V` proves positivity at each
matrix amplification, so it is completely positive. For finite-support
families, cyclicity of trace and the isometry identity imply

    sum_beta Tr(C'_beta) = sum_alpha Tr(C_alpha).

The channel extends as a completely positive trace-preserving map on the
direct-sum trace-class space

    sum_alpha ||C_alpha||_1 < infinity.

For positive families this condition is simply
`sum_alpha Tr(C_alpha)<infinity`.

Separately, multiplication by a normalized loop is bounded on Haar `L2`
because its absolute value is at most one. Finite-support positive
families are dense in the blockwise positive cone for the weighted
Hilbert norm, and that cone is closed. Thus cone preservation extends to
the weighted `L2` completion, and likewise at each finite matrix level.

**Trace preservation should only be stated where the total trace is
summable.** The unweighted total trace is not a bounded functional on the
weighted Haar Hilbert space; arbitrary `L2` coefficient families need not
have a defined finite trace. T4's distinction between its finite-support
trace statement and its `L2` positivity extension is therefore essential.

For nonnegative face weights, normalized magnetic exponentiation is a
positive Poisson mixture of compositions of these channels and is again
trace preserving. Unnormalized exponentiation preserves the cone but
multiplies the trace by its scalar exponential normalization. The electric
map `C_alpha -> kappa_alpha C_alpha` is completely positive; when
`0<=kappa_alpha<=1` it is trace nonincreasing, generally not trace preserving.

## 3. The Racah signs do not obstruct CP

The four-spin-half invariant space has dimension two. With suitable
pairing conventions its Racah change of basis is

    F = (1/2) [[1,sqrt(3)],[sqrt(3),-1]],  F^*=F,  F^2=I.

No row and column sign choices make all four entries nonnegative: otherwise
the two nonzero rows could not be orthogonal. This remains a valid warning
against automatically replacing multiplicity-space formulas by a scalar
nonnegative transition matrix.

Nevertheless `C -> F C F^*` is itself completely positive and trace
preserving. For example it sends `diag(0,1)` to

    [[3/4,-sqrt(3)/4],[-sqrt(3)/4,1/4]],

which has negative off-diagonal coordinates and is a positive rank-one
matrix. Coordinate signs and positivity of the matrix are different
questions. Products of distinct left/right recoupling entries can therefore
be handled by a Kraus map without being scalar squares.

The coefficient PSD cone is also different from pointwise positivity of
the original gauge function. A positive Fourier/intertwiner block may
define a function with negative values. Conversely, a nonnegative
pointwise function need not have PSD Fourier blocks. Complete positivity
in this coefficient cone does not by itself mean that multiplication by
one loop is a positive semidefinite operator on Haar `L2`.

## 4. Four-spin-half projector calculation

Let `p` and `q` be the normalized double-singlet states for pairings
`(12)(34)` and `(13)(24)`, with `|<p,q>|=1/2`. In a basis where
`p=(1,0)` and `q=(1/2,sqrt(3)/2)`, their projections are

    Q12 = [[1,0],[0,0]],
    Q13 = [[1/4,sqrt(3)/4],[sqrt(3)/4,3/4]].

Consequently

    ||[Q12,Q13]|| = sqrt(3)/4,
    spectrum(Q12+Q13) = {1/2,3/2}.

Thus T4's bound `Q12+Q13 >= (1/2) I` is exact. Its interpretation as
noncommuting multiplicity-space mixing is sound. It supplies no transfer
rate until the actual Wilson channel weights and the remaining directions
are included; even unitary conjugation is a trace-preserving CP map and
can have no strict contraction.

## 5. Updated boundary conclusion and remaining task

The minimal external-fundamental example remains valid. Three internal
spin-half paths have no isolated trivalent invariant; an additional
fundamental leg makes each endpoint intertwiner space two-dimensional.
T4 now supplies a matrix-positive treatment when these endpoint spaces
are paired in its two-terminal manner, including a fourth parallel path
or a corresponding fixed external-representation coefficient channel.
The multiplicity itself is therefore not an obstruction to a positive
matrix cone.

What does not follow automatically is that an arbitrary exterior of a
genuine multi-vertex Wilson block induces precisely this paired PSD
coefficient family or preserves its cone after the required source and
Perron operations. Freezing or contracting external legs changes the
pairing and norm; the product-Haar norm for all parallel paths cannot
silently be retained. A general physical source need not lie in the PSD
coefficient cone, and centering or projecting it need not preserve that
cone either.

The remaining problem is to identify the actual exterior contraction and
global Perron normalization, retain all boundary representations and
intertwiner multiplicities, and derive a quantitative estimate for the
same physical source. In particular, the following source-relative Schur
requirements have not been obtained from T4:

    Q A Q >= kappa Q,
    Pi A Pi - Pi A Q (Q A Q)^(-1) Q A Pi >= delta Pi,
    A=I-P^m,

with the required control of source norms, cross terms, charged-sector
cost relative to the vacuum, and constants uniform on the specified
physical buffer, lattice-spacing, and volume limits.

### Suggested replacement for the handoff's first open question

> T4 already constructs a completely positive, trace-preserving coefficient
> channel for paired two-terminal parallel-path multiplicity spaces.
> Determine whether the actual exterior and Perron pairing of a genuine
> Wilson block admits a compatible matrix-positive representation, and
> whether the resulting weighted channels provide a quantitative
> source-relative retained Schur margin. Keep all boundary representations
> and intertwiner indices; establish the norm and pairing explicitly.

The handoff's Racah example should be retained as a limitation of the
**scalar entrywise-positive reduction**, accompanied by the explicit
statement that it does not obstruct T4's CP extension. The broader
physical-scale and exterior-uniform gap claims remain open.
