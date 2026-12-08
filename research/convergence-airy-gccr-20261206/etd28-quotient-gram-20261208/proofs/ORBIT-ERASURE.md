# ETD28 independent orbit audit: erased-band winding and opposite signed flat controls

Status: PROVED-DRAFT finite geometric statements below. Their probabilistic application to the actual growing-volume Wilson law remains OPEN. This note audits ETD27's proposed residual detector gate; it does not count the already-present orbit conditional-expectation identity as a new result.

Base: ETD27 at `09a6e00cb4e0a00bf80f17fb86662e703b468a88`, together with ETD25B and ETD26. Geometry: periodic four-dimensional SU(2), all periods at least four; `X(y,z)=U_2(y,N2-1,z)`, `Y(y,x)=U_3(y,x,N3-1)`, target `m=t23` at the double crossing, other twist bits zero for the explicit controls. A band consists of `w` longitudinal bonds, endpoints `z=a,a+w`, and all internal X spins at `a<z<a+w` are integrated. It is strictly away from the double crossing. `M=N0*N1`. Several separated X or Y bands are allowed.

Source contract: the displayed band-kernel controls use unit source, or a
source supported entirely on retained exterior variables and kept outside
the kernel. An internal source is permitted for a stated symmetry identity
only if it is invariant under that identity's conjugation or common left
rotation. Center-flip invariance alone does not imply this stronger property.
The source-localization argument in D starts from the unweighted positive
Wilson outer marginal.

## A. Erasure allows an exact near-flat winding pair

Let configuration C0 have every link equal to I and m=0. Let C1 have every non-X link equal to I and

\[
 X(y,z)=\exp(i\theta_z\sigma_3),\qquad
 \theta_z=\begin{cases}0&z\le a,\\ \pi(z-a)/w&a\le z\le a+w,\\ \pi&z\ge a+w,\end{cases}
 \qquad m=1.
\]

All transverse X-face plaquettes equal I because X is constant in y. All longitudinal X-face plaquettes away from the band and the double crossing equal I. Each of the `Mw` longitudinal band faces has corrected half trace `cos(pi/w)`. At the double crossing, the bare face equals -I and its target correction is -1, hence its corrected face is I. Every other original face is unchanged and corrected-flat.

After deleting the internal band spins, C1's retained variables equal `T_i` applied to C0's retained variables: upper-tail X spins acquire a center minus sign and m is flipped. Consequently the complete retained orbit invariant observation is identical, and in particular every retained projective SO(3) link is identical.

Yet the target classes differ. Thus for

\[
 \delta\ge 1-\cos(\pi/w),
\]

there is no deterministic classifier of m from the retained orbit observation that is correct on every configuration satisfying `max_p (1-W_p)<=delta`. As w grows, both configurations can be arbitrarily close to flat in every corrected microscopic plaquette. This defeats an attempt to infer a detector solely from microscopic admissibility or an ETD11-style bad-face syndrome. It does not disprove a high-probability Wilson-law classifier: C1 can have much smaller conditional Gibbs weight than C0.

The construction remains valid if additional disjoint bands are integrated: use this winding in one chosen band and retain constant spins elsewhere. It also works within a U(1) subgroup, so the erasure ambiguity itself is not a non-Abelian confinement signature.

### A2. Sharp deterministic admissibility threshold and exact fair band

There is also a matching scale for a deterministic decoder. For a band of w bonds, its arbitrary retained longitudinal orthogonal maps can be removed column by column through a chain of sphere isometries. The two endpoint distances for upper maps B and -B are then theta and pi-theta. The same angle-averaging proof as in B, now for total angle theta<=pi, gives minimal longitudinal deficits

\[
 w[1-\cos(\theta/w)]\quad\hbox{and}\quad
 w[1-\cos((\pi-\theta)/w)].
\]

Since both arguments are in `[0,pi/2]` when w>=2, their sum is at least `2w[1-cos(pi/(2w))]`. Summing over transverse columns proves that ANY two such completions have summed longitudinal deficit at least

\[
 2Mw[1-\cos(\pi/(2w))].
\]

Consequently, for several bands, an invariant orbit can contain at most one target class among all completions with

\[
 \max_p(1-W_p)<\delta_*:=\min_i[1-\cos(\pi/(2w_i))].
\]

An odd product of the T_i's changes the target and flips the relative endpoint sign of at least one band; that band gives the contradiction. Finite-lattice compactness makes the corresponding feasibility classifier measurable (use compact closed good sets with any fixed delta<delta_*). Thus sufficiently strong microscopic admissibility really would provide a detector even after full integration.

The threshold is attained by a full-lattice continuous control when `N3>=2w`. On the z-cycle, let `t=(z-a) mod N3` and define

\[
 \theta_0(t)=\begin{cases}\pi t/(2w)&0\le t\le w,\\
 \pi(N3-t)/(2(N3-w))&w\le t<N3.
 \end{cases}
\]

Put X=`exp(i theta_0 sigma_3)`, Y=I, all nonseam links I, m=0. For m=1 keep the same lower exterior, use angle `-pi(z-a)/(2w)` inside the band, and use `theta_0-pi` on its upper retained tail. The target correction compensates the center jump at the original double crossing. The two retained data sets differ exactly by T_i. In BOTH configurations every band longitudinal deficit is `1-cos(pi/(2w))`, every complement longitudinal deficit is `1-cos(pi/(2(N3-w)))`, every transverse deficit is zero, and the total Wilson action is identical. Thus the above uniform-deficit threshold is sharp in this geometry.

For this retained band the endpoint maps are I and `B=i sigma_3`, with all transports I. Conjugate every integrated spin by `A=i sigma_1`. This fixes the lower endpoint I, takes B to -B, and preserves Haar and every band dot product. Therefore

\[
 K_i=K_i\circ T_i,\qquad \xi_i=0
\]

EXACTLY at every finite beta and at every transverse coupling lambda, including the weak reference. With additional separated bands, this one zero factor forces W=0 on the corresponding orbit. This is genuine conditional erasure in an actual continuously integrated Wilson band, not a discrete surrogate.

At ETD27 width `w~beta log M`, the detector threshold is `delta_*=Theta(w^-2)`, whereas `beta*delta_*->0`. The inherited ETD11 tail `exp[-beta delta/4+O(log beta)]` is then vacuous. Thus ETD11 alone neither extends its old decoder to this geometry nor establishes that typical orbits resemble this exactly fair control. Typical posterior locking versus erasure is a real free-energy/distribution question. Both the A2 erasure and the B stiff coherent control must be retained as regressions.

## B. Exact coherent-band energy and a nonuniform Laplace bound

For coherent exterior transports equal to I, endpoint maps all I or all -I, and isotropic band couplings beta, write the dimensionless deficit energy

\[
 E=\sum_{\text{longitudinal faces}}(1-u\cdot v)
   +\sum_{\text{internal transverse faces}}(1-u\cdot v).
\]

There are `P=M(3w-2)` faces and `n=M(w-1)` integrated SU(2) spins. The endpoint transverse factors are outside this kernel. Then

\[
 E_{\min}^{++}=0,\qquad
 E_{\min}^{+-}=M w[1-\cos(\pi/w)] =:\Delta E_{M,w}.
\]

**Proof.** Along each transverse column let theta_j be the S3 geodesic distance between successive spins. Antipodal endpoints imply `sum theta_j>=pi`. Since `1-cos theta` is increasing on `[0,pi]`, decrease some angles until their sum is pi. On this simplex, averaging any two angles does not decrease their cosine sum:

\[
 \cos a+\cos b
 =2\cos((a+b)/2)\cos((a-b)/2)
 \le 2\cos((a+b)/2),\quad a+b\le\pi.
\]

Repeated maximum/minimum averaging converges to equal angles pi/w. Hence each column costs at least `w(1-cos(pi/w))`. Transverse costs are nonnegative. The uniform great-circle interpolation from part A attains the bound in every column and has zero transverse cost. This proof avoids the false use of global convexity of `1-cos` on `[0,pi]`.

Let K++ and K+- be the full continuous Haar band kernels. For fixed finite M,w, compactness and positive Haar mass in any neighborhood of a minimizer give

\[
 \lim_{\beta\to\infty}-{1\over\beta}\log{K^{+-}\over K^{++}}
 =\Delta E_{M,w}.
\]

An elementary explicit bound explains why this limit cannot be silently applied to growing bands. For beta>=1 put `c=8/(3*pi^3)` and

\[
 C_{M,w}(\beta)=2P+n[3\log\beta-\log c].
\]

Then

\[
 \left|-\log{K^{+-}\over K^{++}}-\beta\Delta E_{M,w}\right|
 \le C_{M,w}(\beta).
\]

To see this, a chordal ball of radius r<=1 on S3 has normalized Haar mass at least `c*r^3`, using `(2/pi) int_0^r sin^2(t) dt` and `sin t>=2t/pi` on `[0,1]`. Requiring every integrated spin to lie within r=1/beta of a minimizer raises each face deficit by at most 2r. Thus the normalized deficit integral lies between `exp[-beta E_min-2P]*(c beta^-3)^n` and `exp[-beta E_min]`. The two logarithmic errors lie in the same interval of length C; their difference is at most C.

Along ETD27 scaling `M~a^-2`, `w~beta log M`, `beta~log(1/a)`, the ground-state action cost is

\[
 \beta\Delta E_{M,w}\sim {\pi^2\beta M\over2w}
 =\Theta\!\left({a^{-2}\over\log(1/a)}\right),
\]

but the available entropy error is `O(Mw log beta)`, much larger than this action scale. This is not evidence that the true free-energy gap has the larger error; it is the precise failure of this crude estimate. Neither near-flat support overlap nor the divergent classical action determines actual conditional odds on the refinement path. A uniform renormalized stiffness/free-energy comparison is still required.

## C. Actual SU(2) flat controls with identical band kernels and opposite posterior sign

Consider two full configurations with all nonseam links I:

- F0: all X=I, all Y=I, m=0.
- F1: all X=A, all Y=B, m=1, with `A=i sigma_1`, `B=i sigma_2`.

Since `ABA^-1B^-1=-I`, the target correction makes every double-crossing face of F1 equal to I. Every other face in both configurations is also corrected-flat. F1 is the standard noncommuting twist-eater type of background; its existence is genuinely non-Abelian (commuting U(1) holonomies cannot have commutator -I).

For any chosen band away from the junction, all retained internal transports and transverse couplings are coherent, and the endpoint map is constant: I in F0, A (or B for a Y-band) in F1. The common left multiplication `u->A^-1 u` on every internal spin preserves Haar measure and every inner product. Therefore, for arbitrary finite beta, widths and transverse couplings,

\[
 K_i^{F1}=K_i^{F0},\quad
 (K_i\circ T_i)^{F1}=(K_i\circ T_i)^{F0}.
\]

The same holds for weak kernels Q_i. Consequently every xi_i and d_i agrees between the two representatives, whereas s changes sign. For the ETD27 invariant posterior

\[
 W=s\prod_i\xi_i=E_{\mu}[s\mid\mathcal I],
\]

we have `W(F1)=-W(F0)`. At the original flat representatives, all corrected local staple Gram matrices in the private bands are also identical and have zero mismatch.

This is a pointwise original-lattice control, not a proof of equal probability of neighborhoods of F0 and F1. Their exterior corrected actions and the displayed band kernels agree at the two points, but they are Haar-null points; fluctuation neighborhoods and full outer marginal weights need not match. No measure-preserving global transformation of the Wilson ensemble has been supplied. The signed cancellation problem therefore retains global holonomy-sector weighting even when local band stiffness/Gram data agrees perfectly. Strong local rigidity by itself neither proves nor disproves small global b.

## D. Information diagnostic, recalled identity and new quantitative separation

ETD27 already established `W=E_mu[s|I]` and equality of mu and mu_ev on I. Set

\[
 C=E_{\mu_{\rm ev}}\prod_i|\xi_i|=E_\mu|W|,
 \qquad e_*=(1-C)/2.
\]

Here e_* is the optimal invariant Bayes classification error, using the actual sector priors. In natural units,

\[
 (1-C)\log2\le H(s\mid\mathcal I)\le h_2((1-C)/2),
\]

because conditional binary entropy is `h_2((1-|W|)/2)`, concavity gives the upper bound, and the chord lower bound `h_2(e)>=2e log2` gives the lower bound. Thus unsigned product contraction is a claim about erasing almost one bit of actual conditional class information, substantially stronger than a small signed mean `b=EW`.

If C>0, define the actual amplitude-weighted quotient probability `dmu_amp=|W| dmu_ev/C`. Then exactly

\[
 b=C\,E_{\mu_{\rm amp}}\operatorname{sign}W.
\]

When a detector is reliable (C close to one), the surviving route is balance of the positive and negative invariant posterior regions under this actual weighted law. Part C shows both signs occur with identical local coherent band data; it does not establish their weight balance. A computational diagnostic should therefore estimate both C and b, never infer one from the other.

For source bookkeeping there is a further exact consequence. If the permitted source family includes every nonnegative integrable invariant exterior function f, then

\[
 b_f={E_{\mu_{\rm ev}}fW\over E_{\mu_{\rm ev}}f},\qquad
 \sup_f b_f=\mathop{\rm ess\,sup}W,\qquad
 \inf_f b_f=\mathop{\rm ess\,inf}W.
\]

This follows by localizing f on superlevel/sublevel sets. It uses the actual reweighted law and does not drop a normalization. At fixed finite geometry, B and C give coherent points with W approaching +1 and -1 as beta grows. Continuity of positive finite Haar kernels gives neighborhoods of positive Haar measure with the same strict inequalities. Thus an all-invariant-exterior-source, all-beta uniform strict contraction cannot follow from the unweighted signed cancellation. This is a source-quantifier check, not a claim about the smaller physically required local source family or a proof of failure on the moving refinement path.

## Public-source retrieval and scope

- De Forcrand–Jahn, *Comparison of SO(3) and SU(2) lattice gauge theory*, hep-lat/0211004v3, `https://arxiv.org/pdf/hep-lat/0211004`, equations (18)–(19), pp. 6–9, and Appendix A. The flat twist-eater background is known; the new application here is equality of all separated band kernels together with opposite orbit-posterior signs. Pages 8–9 explicitly distinguish a zero-classical-action twist eater from the background favored by the effective action. The displayed F0/F1 construction is independently checked algebraically rather than importing a probabilistic theorem.
- Mack–Meyer, *A disorder parameter that tests for confinement in gauge theories with quark fields*, Nuclear Physics B200 (1982) 249–265, DOI `10.1016/0550-3213(82)90086-4`, author preprint `https://www-library.desy.de/preparch/desy/postpr/1981/desy81-050.pdf`, section 1 and equations (2.2)–(2.6). Distilled mechanism: the observable is a ratio of integrated twisted/untwisted boundary partition functions, so a classical action construction is not a free-energy comparison.
- Vettorazzo–de Forcrand, *Electromagnetic fluxes, monopoles, and the order of the 4d compact U(1) phase transition*, hep-lat/0311006, flux spreading/helicity-response context. Only the idea of distributing a twist is reused. No Abelian phase theorem is imported into the SU(2) Wilson band.
- De Forcrand–von Smekal, *'t Hooft loops, electric flux sectors, and confinement in SU(2) Yang-Mills theory*, hep-lat/0107018v2, abstract accessed: finite-volume electric flux free energies and numerical evidence, not a rigorous uniform mass-gap proof.

These are linked geometric/probabilistic reattacks, not twenty independent ETD loops. The explicit new claims are A/A2, B, and C; D extends an already-existing interface as an information diagnostic. No Gibbs sampling, interval certificate, Lean check or cross-model review is claimed.
