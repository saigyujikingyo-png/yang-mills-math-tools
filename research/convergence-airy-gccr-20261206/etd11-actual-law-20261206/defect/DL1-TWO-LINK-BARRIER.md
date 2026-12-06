# DL1 — Sharp two-link conditional energy barrier and surface-probe void collapse

Date 2026-12-06. Base 77edb4232bcd94bec19a7022147ae99233cd4fc2.
Status PROVED-DRAFT. This is an actual original-Wilson conditional estimate,
not a classical-defect-to-Poisson extrapolation. Physical class balance and
mass gap remain OPEN.

## Trigger and inspected source

ETD10 R11's coefficient 6 controls O(a^-4) cube probes, but at
beta~11/(3 pi²) log(1/a) it does not control O(a^-2) probes. Retaining the
shared plaquette in the joint conditional energy suggests a lower barrier;
initially this still lacked a uniform positive-measure conversion.
DL1-TRIGGER.json was recorded before new retrieval. SciSpace searched
conditional finite-energy insertion with arbitrary boundary conditions.
The relevant primary proof mechanism read was García-Zelada,
arXiv:1703.02680v3, §3.1 Lemma 3.1, Remark 3.6 pp.8–9, and §4.1:
retain normalization and realize a low-energy configuration by an open
set of positive reference mass. The point-process theorem is not applied.
Below the required parameter-uniform conversion is proved directly by a
finite-cover argument; no source theorem supplies our Wilson constants.

## 1. Exact original conditional Hamiltonian

Take an internal elementary three-cube c in an ordinary four-dimensional
Wilson lattice, all periods at least 3. Choose opposite parallel edges
e,f on one cube face. They share exactly one plaquette in the full lattice.
Each edge belongs to six plaquettes, so eleven plaquettes contain at least
one selected edge. Every other link and all twist labels are conditioned.
Both e and f must be free variables.

The shared corrected half-trace has the form ReTr(U_e A U_f^-1 B)/2,
possibly times a center sign. Fixed quaternion left/right translations
and a center multiplication preserve product Haar and turn it into u·v,
u,v in S³. Each remaining plaquette containing only one selected edge is
a unit linear form in that edge. Thus the EXACT conditional density is

  exp(beta H(u,v)) du dv / Z,
  H(u,v)=h·u+k·v+u·v,     |h|,|k|<=5.                 (DL1.1)

All signs of background faces remain inside h,k. A cube has three varying
faces: the shared face and one further face per selected edge. For some
unit vectors b,c and sigma in {+1,-1}, its raw sign charge is

  M_c=1 iff sigma (u·v)(b·u)(c·v)<0.                  (DL1.2)

The other three face signs are in sigma. Zero half-traces are null events
in the positive finite Wilson law; fixed external zeros may alternatively
be assigned a convention and absorbed in sigma. No bound below depends
on that convention. We may enlarge parameters to the compact space

  P=closed_ball(5)^2 × S³ × S³ × {+1,-1}.

This enlargement is safe for a uniform lower bound, although not every
point need be realized by a Wilson exterior.

## 2. Stationary path to the shared zero face

Let (u0,v0) maximize H. Write alpha=arccos(u0·v0) in [0,pi]. Choose an
orthonormal two-frame e0,e1 with

  u0=cos(alpha/2)e0+sin(alpha/2)e1,
  v0=cos(alpha/2)e0−sin(alpha/2)e1.

At alpha=0 or pi choose the unused perpendicular direction arbitrarily.
Let u(t),v(t) replace alpha/2 by alpha/2+t. Then

  H(u(t),v(t))=L cos t+D sin t+cos(alpha+2t),
  L=h·u0+k·v0<=10.

Since (u0,v0) is a maximum on the compact boundaryless product sphere,
the derivative at t=0 vanishes, so D=2 sin alpha. At

  t*=(pi/2−alpha)/2 in [−pi/4,pi/4]

we have u(t*)·v(t*)=0. Put M=max H. The loss is exactly

  M−H(u(t*),v(t*))
   =L(1−cos t*)+2 sin t*(cos t*−cos(2t*)).

For t*<=0 the second term is nonpositive; for t*>=0 it is at most
2 sin t* cos t*=sin(2t*)<=1. Therefore

  M−H(u(t*),v(t*)) <= C*=11−5 sqrt(2)<4.             (DL1.3)

The crucial improvement over R11 is the cancellation forced by stationarity
of the JOINT conditional energy, not optimizing two independent heatbath
bounds.

## 3. Reach a strict charged open set

On the smooth compact manifold S={(u,v):u·v=0}, the conditions b·u=0 and
c·v=0 have empty interior. An elementary argument: perturb u slightly to
avoid b-perpendicularity and c-parallelity, then perturb v within the
sphere perpendicular to u to avoid c-perpendicularity. Thus every point
of S is a limit of points with both unary factors nonzero. Near such a
point, varying v transversally to S changes only the sign of u·v while
preserving the unary signs. Both cube parities occur arbitrarily close.
Consequently, for every epsilon>0 and every parameter p in P, there is
a strict charged point x_p with

  H_p(x_p)>M(p)−C*−epsilon/4.

The maximum M(p) is continuous because H is jointly continuous on compact
P×(S³)². The strict sign condition and energy inequality therefore persist
on a product neighborhood O_p×B_p, with B_p open and positive product-Haar
mass, after relaxing the loss to C*+epsilon. Finitely many O_p cover P.
Let c_epsilon be the minimum of their positive Haar masses. Then

  c_epsilon>0, independent of beta, volume, exterior and twist labels,

and the actual normalized conditional measure obeys

  P(M_c=1 | outside {e,f}, labels)
    >= c_epsilon exp[−beta(C*+epsilon)].             (DL1.4)

Proof: on the chosen B_p, H>=M−C*−epsilon, while Z<=exp(beta M).
This pays the open-set volume and the true conditional denominator.
The constant is existence-certified but not numerically optimized.
Marginalizing additional free links or positive mixtures of labels
preserves the bound. It does not apply to an arbitrary effective action
or a hard-conditioned good-field law.

## 4. The exponential barrier is sharp for two free links

Freeze every other link to I with trivial twists. Then h=k=5 e0 and the
cube charge is negative iff (u·v)u0v0<0. The unconstrained maximum is 11.
On the closure of the charged event:

* If u0v0>=0 and u·v<=0, then u0+v0<=||u+v||<=sqrt(2), so H<=5sqrt(2).
* If u0v0<=0 and u·v>=0, then u0+v0<=1 and H<=6<5sqrt(2).

The value 5sqrt(2) is approached by
u=(cos t,sin t,0,0), v=(cos t,−sin t,0,0), t down to pi/4 from above.
Compact Laplace upper/lower bounds hence give

  lim_(beta->infty) −beta^-1 log P_flat(M_c=1)=C*.

No universal two-link conditional exponent strictly smaller than C*
can hold. This is a statement about the stated two-link conditional
family, not about an optimal many-link defect insertion.

## 5. Dimension-dependent actual void and count bounds

For M selected cubes whose full link supports are pairwise disjoint,
previously revealed cube charges are measurable outside the next pair.
Successive conditioning with p_beta=c_epsilon exp[−(C*+epsilon)beta] gives

  P(no selected charge)<=exp(−M p_beta),
  E exp(−lambda N)<= [1−p_beta(1−exp(−lambda))]^M,
  P(N<=M p_beta/2)<=exp[−(1−log 2)M p_beta/2].        (DL1.5)

No independence or FKG is used. Cubes placed in a fixed physical d-dimensional
probe region with bounded-spacing separation can give M>=c a^-d. If
limsup beta(a)/log(1/a)=B<d/C*, choose epsilon>0 with B(C*+epsilon)<d.
Then M p_beta tends to infinity. For the stipulated leading SU(2) tuning
B=11/(3pi²), this applies to d=2,3,4. For example epsilon=1/4, C*<4 and
pi>3 give B(C*+epsilon)<187/108<2, an elementary strict certificate.

Thus even a fixed two-dimensional family of microscopic internal cube
probes cannot be required to be entirely raw-sign-monopole-free along
this tuning. The result concerns raw microscopic charges in a thin probe
neighborhood. It proves neither a percolating defect surface nor a
macroscopic physical monopole density, nor failure of supported weighted
repairs. Its energy construction also lives in an Abelian plane, so it
cannot serve as the missing non-Abelian confinement mechanism.

## Next obstacle

The sharpened lower bound controls unavoidable microscopic defects, not
an upper tail for connected defects or their source-relative repair cost.
Uniform upper conditional sparsity cannot be assumed from the observed
small thermal marginal. DL2 tests precisely that missing step.
