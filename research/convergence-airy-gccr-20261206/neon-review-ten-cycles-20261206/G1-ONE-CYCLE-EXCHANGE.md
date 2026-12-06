# G1: a priced one-cycle equatorial exchange, and its simultaneous-holonomy limit

Status PROVED-DRAFT; all statements below are finite algebra/conditional
comparison statements. Source mechanism freshly read: Mebius,
arXiv:math/0501249v1, §§4.1–4.2, explicit left/right quaternion matrices
and commuting factorization. Prior three-lab cards are reused only as
workflow/actual-law discipline, not as sources of the new statements.

Identify R^4 with quaternions. Let H(v)=b v a^{-1}, |a|=|b|=1,
a_0=Re(a), b_0=Re(b). The explicit matrix trace is tr H=4a_0b_0.

## G1.1 Exact one-cycle criterion
There exists Q in O(4) with Q^T H Q=-H iff tr H=0.
In fact Q may be chosen in SO(4).

Necessity follows from trace invariance. If b_0=0, choose a unit pure
quaternion n perpendicular to Im(b), and put Q=L_n. Then
n^{-1}bn=-b, while all left and right multiplications commute.
If a_0=0 the analogous right multiplication works. Left/right unit
multiplications have determinant +1. Thus no orientation gap remains
in the full-rank statement. A rank-two intertwiner on a rotational
pi/2 plane, however, is a reflection on that plane; this orientation
fact must not be silently replaced by an SO(2) intertwiner.

The criterion is a union of two codimension-one walls in the pair
quaternion parameter space, with a codimension-two intersection.
It is only a one-holonomy criterion.

## G1.2 Quantitative near-wall identity
For arbitrary b=b_0+v, choose unit pure n perpendicular to v
(arbitrary when v=0). With Q=L_n,

  Q^T H Q+H = 2 b_0 R_(a^{-1}).

Therefore the operator norm of this explicit defect is exactly 2|b_0|.
The right construction gives 2|a_0|. In particular

  2|a_0b_0| <= inf_(Q in O4) ||Q^T H Q+H||op
             <= 2 min(|a_0|,|b_0|).

The lower bound is trace divided by dimension. No equality with the
displayed upper bound is claimed.

For a single cycle, tree-gauge all transports to identity except H on
one closing bond of strength J. Apply the same Q to all S3 spin
variables. This preserves product Haar measure and all identity bonds.
The even/odd closing-bond action difference has absolute value at most

  C=2 J min(|a_0|,|b_0|).

Consequently |log Z_0/Z_1|<=C, |b_cycle|<=tanh(C/2), and the exact
balanced-reference entropy price is at most log cosh(C/2).
This supplies a priced conditional ingredient for a layer entropy
argument; it does not estimate the probability of these holonomies
under the actual common skeleton or thermal-row law.

## G1.3 Separate wall hits do not give a simultaneous exchange
Take three based odd holonomies H1=L_i, H2=L_j, H3=L_k.
Each has trace zero and its own full-rank exchange. If one matrix X
anticommutes with H1 and H2, it commutes with H1 H2=H3. Requiring it
also to anticommute with H3 forces X=0. Thus no common nonzero
intertwiner exists.

These transports are allowed SF1 frozen Wilson boundary data:
take A links identity and assign B wrap links i,j,k on three
parallel direction-3 cycles, with identity connecting tree paths.
All unmarked contractible loops must also be respected. This is not
an assertion that the constructed boundary has positive probability
uniformly in physical scaling.

The next obstruction is therefore the *joint* holonomy algebra and
the energetics induced by transverse couplings, not one-cycle rank.
Neon's rank-two condensation argument must be tested on that full
conditional graph before it can be a no-go for the original slab.
