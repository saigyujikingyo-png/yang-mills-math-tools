# GI1 — sharp inverse-moment range for an actual joint adjoint patch

2026-12-09. **PROVED-DRAFT.** This is an original continuous SU(2) Wilson
conditional estimate. Its matrix acts on adjoint vertex vectors; it is not
the physical transfer Hamiltonian. Baseline `fec2cdf7`.

## Obstacle and source return

ETD35 TG4 retains two independent pair minima and obtains moments only below
order two for a four-holonomy patch. A quadratic error estimate needs the
second inverse moment. The missing information is the relative orientation
of the two weak axes. After reading the random-subspace distance mechanism
in Rudelson–Vershynin, arXiv:0802.3956v4, Section4 (especially the discussion
before Theorem4.1), we condition on one actual random axis instead of
replacing all four holonomies by two scalar minima. Their i.i.d. random-matrix
theorem is NOT applied to Wilson. DLMF10.32.1–2 and the complete TG3 proof
provide the exact two-plane marginal, reused at zero novelty credit.

## Actual geometry and law

In a spatial time-2 slice use directions0,1,3. At each seed
`x+4j hat1`, take plaquettes01 and03, with private direction0 links at
`x+4j hat1+hat1` and `x+4j hat1+hat3`. Join the seeds to x by direction1
stems. Period1 at least4r permits r such seeds (r=2 needs8); other periods
at least4. Every stem is frozen. No original spatial or temporal plaquette
contains two of these private links. Every loop contains precisely its own
private link. Condition on the exact remaining original links and labels.

After fixed left/right multiplication, inversion and stem conjugation, the
q=2r holonomies `U_i=(u_i0,a_i)` are genuinely independent conditional vMF
variables on S3, each with field magnitude at most6 beta. This uses all six
original plaquettes at each link and deletes no interactions. More generally
the theorem holds for any q>=2 with precisely this geometric conditional law.

Let

\[
 H_q=\sum_{i=1}^q(I-\operatorname{Ad}U_i)^T(I-\operatorname{Ad}U_i)
     =4\sum_i(|a_i|^2I-a_i a_i^T),\quad
 \Lambda_q=\lambda_{\min}(H_q),\quad C_\beta=32(1+6\beta).
\]

For every exterior and t>=0,

\[
 \Pr(\Lambda_q\le t\mid z)
 \le\min\{1,q(C_\beta t)^{q-1}\}.                 \tag{GI1.1}
\]

Consequently for0<p<q-1,

\[
 \mathbb E[\Lambda_q^{-p}\mid z]
 \le q^{p/(q-1)} C_\beta^p\frac{q-1}{q-1-p}.       \tag{GI1.2}
\]

For q=4, the newly admitted endpoint is

\[
 \mathbb E[\Lambda_4^{-2}\mid z]
 \le3\,4^{2/3}C_\beta^2.                         \tag{GI1.3}
\]

The sharper previous TG4 mean-inverse constant remains available; GI1 does
not replace it by a worse constant. The new content is the sharp exponent
and the finite second moment of the full four-holonomy matrix.

## Proof, including the varying weak direction

The inherited exact vMF two-plane calculation gives, for every fixed unit
axis n in R3 and every u>=0,

\[
 \Pr(|a_i\times n|^2\le u\mid z)\le\min(1,C_\beta u). \tag{GI1.4}
\]

For u<=1/4 this follows from the density
`exp(A.x) I0(|B| sqrt(1-|x|²))/(pi F0(h)) <=8(1+h)`
on the radius1/2 disk, whose area is pi u; for larger u the bound is trivial.
No coordinates of a single quaternion are declared independent.

On Lambda_q<=t choose a unit minimizing direction n and an index j attaining
max_i|a_i|. Zero imaginary vectors have conditional Haar measure zero. Set
n_j=a_j/|a_j|, with its sign chosen so the angle to n is at mostpi/2.
For orthogonal projections onto perpendicular planes,
`||P_(n_j perpendicular)-P_(n perpendicular)||=sin(angle(n,n_j))`.
Since sum_i|a_i cross n|²<=t/4,

\[
 |a_i\times n_j|
 \le |a_i\times n|+|a_i|\frac{|a_j\times n|}{|a_j|}
 \le\sqrt{t}/2+\sqrt{t}/2=\sqrt t .
\]

Thus the event is contained in the union over j of
`intersection_(i != j) {|a_i cross n_j|²<=t}`.
The condition that j is largest is now DROPPED, not retained inside an
independence claim. Conditional on U_j and the original exterior, all other
variables are independent and (GI1.4) applies uniformly to this fixed axis.
A union bound proves (GI1.1). Integrate
`E Lambda^-p=p integral_0^infinity t^(-p-1) Pr(Lambda<t) dt`
at `t0=q^(-1/(q-1))/C_beta` to obtain (GI1.2).

## Sharpness at every finite beta

Condition on U_1 with a_1!=0 and use n=a_1/|a_1| in the Rayleigh quotient.
Each remaining holonomy has density at least exp(-12 beta) relative to
probability Haar. Haar's projection to any real two-plane is uniform on the
unit disk. Therefore for0<=t<=4(q-1),

\[
 \Pr(\Lambda_q\le t\mid z)
 \ge\left(\frac{e^{-12\beta}t}{4(q-1)}\right)^{q-1}. \tag{GI1.5}
\]

Indeed impose each of the q-1 perpendicular squared lengths<=t/[4(q-1)].
Their sum times4 bounds the tested Rayleigh quotient. Hence

\[
 \mathbb E[\Lambda_q^{-p}\mid z]=\infty\quad(p\ge q-1). \tag{GI1.6}
\]

Both upper and lower estimates integrate over the correlated actual
exterior. A source avoiding the private links is permitted directly. General
physical sources need GI2; conditional independence must not be assumed
after inserting their squared modulus. The lower-tail sharpness continues
under the strictly positive finite-volume physical vacuum density, with a
possibly volume- and beta-dependent positive constant, because that density
is continuous and bounded below on the compact configuration space.

## Controls and next obstruction

For U(1), adjoint action is identity and H_q=0, so these positive bounds are
specifically non-Abelian. They remain center blind: U_i and -U_i give the
same matrix. A small local inverse is not a center-parity cancellation or a
physical neutral gap. The immediate next problem is the source depending
on every integrated link, including the actual unknown Perron vacuum.
