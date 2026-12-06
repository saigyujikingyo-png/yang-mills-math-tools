# Independent scoped review of NT1–NT3

Reviewer: parity-entropy subagent, separate from the topology derivation.
Date: 2026-12-06.
Reviewed drafts in neon10-topology-work:
NT1-SUPPORTED-REPAIR.md, NT2-FRAGMENTED-SHEET.md,
NT3-SIGNED-SURFACE-POSTERIOR.md.
Also checked the statement and proof scope of the inherited surface count
CB-Z2.1 in CB-Z2-ETD05.md.

**Decision: CONDITIONAL PASS after the two explicit scope clarifications
below are incorporated.** The root agent has accepted both repairs for
integration. No substantive counterexample to the claimed scoped
mathematical statements was found. No final
topology checker was available for this review, so this is a proof-text
review, not a claim of script replay. It is not a new ETD cycle.
No outside Fable review, Lean check, fresh source audit, or new physical
Wilson input is claimed.

## Required scope clarifications accepted for integration

1. Replace “all six twist classes” in NT3 by **“all six independent twist
   bits, i.e. all \(2^6=64\) cohomology classes.”** The derivation actually
   requires the latter. A sum over six individual generators would not
   make \(c\) range over all \(Z^2(K;\mathbb F_2)\).
2. In NT3.7b make finite-budget admissibility explicit:
   \(\lambda_Y\ll\nu_Y\) and \(\mu_y(G_y)>0\) for
   \(\lambda_Y\)-almost every \(y\). If these conditions fail, there is
   no finite relative-entropy certificate. In the intended positive
   finite fibers the second condition is automatic, but the first still
   has to be checked for any proposed class-balancing outer tilt.

These are clarity repairs to hypotheses already respected by the main
argument, not a change to its finite conclusions.

## NT1: supported existence and class ambiguity — PASS

The explicit assumption that zero extension
\(i:C^*(U,B)\to C^*(K)\) is a cochain map is necessary. Merely putting a
syndrome in an informal box would not suffice. Under that assumption:

- A supported repair exists precisely when the relative 3-cocycle
  \(j_U\) represents zero in \(H^3(U,B)\).
- Differences between solutions are relative 2-cocycles. Their global
  class differences are precisely the image of \(H^2(U,B)\) in
  \(H^2(K)\).
- Thus \(H^3=0\) controls existence, whereas vanishing of the
  \(H^2\)-to-global image controls independence of the selected global
  class. The actual cochain repair need not be unique.

The disjoint four-ball example has both relevant groups zero. The solid
torus \(S^1\times D^3\) has nonzero relative \(H^3\), giving a genuine
supported-filling obstruction even when the extension is globally
exact. A wrapping \(T^2\times D^2\) has a nonzero relative \(H^2\) image
via its Thom class, giving a separate class-ambiguity obstruction.
Checking a union rather than each overlapping member separately is
correct and essential.

The lift-invariant solver condition is also sound: a lift change adds
\(\delta a\) to \(z\), preserving \(\delta z\). A solver determined by
that syndrome returns the same repair; the repaired cohomology class
then stays unchanged.

Finally,
\[
Z_q(\tau)=Z_J^\eta(\tau+\zeta)
\]
follows by the bijection \(\sigma\mapsto\sigma+\sigma_0\) on the full
center-variable space. The text correctly refuses to apply it at fixed
endpoints or a restricted affine center space without verifying that
this bijection preserves the permitted space. The same \(q,J\) and
all exterior factors must remain fixed.

## NT2: both minimum weights and the quantifiers — PASS

Let \(t\) be the specified 23 cocycle and let
\(\eta\subset t\) contain \(\alpha A\) faces, \(A=L^2\).
For each transverse \((x_0,x_1)\), the associated coordinate 23 torus
is a closed 2-cycle; exact 2-cochains pair with it trivially.
The witness tori have disjoint 23-face sets.

Therefore every representative of \(\eta+\mathrm{im}\,\delta\)
must contain at least one face in each of the \(\alpha A\) odd witness
tori, and \(\eta\) attains that lower bound. Similarly, the complementary
\((1-\alpha)A\) witnesses prove the other minimum:
\[
\min|\eta+\delta\sigma|=\alpha A,\qquad
\min|\eta+t+\delta\sigma|=(1-\alpha)A.
\]
This does not require \(\eta\) itself to be closed. Its syndrome is fixed
throughout each coset.

The rank calculation is correct:
\[
\operatorname{rank}\delta_1
=4V-(\operatorname{rank}\delta_0+b_1)
=4V-(V-1+4)=3V-3.
\]
Gauge multiplicities cancel between the two partition functions.
Bounding the numerator below by one minimal representative and the
denominator above by all \(2^{3V-3}\) representatives at its minimal
energy gives
\[
\frac{Z_J^\eta(t)}{Z_J^\eta(0)}
\ge2^{-(3V-3)}e^{2J(2\alpha-1)A}.
\]
The sign of the energy advantage is correct.

The crucial quantifier is explicitly and correctly limited:
for each fixed \(L\) and \(\alpha>1/2\), the ratio diverges as
\(J\to\infty\). The displayed entropy bound alone needs \(J\) of order
larger than a suitable constant times \(L^2\) to imply reversal in a
joint family. It does not establish reversal at fixed \(J\) as
\(L\to\infty\), nor at \(J=O(\log L)\).

The \(D=8,g=3\) patch construction has
\(\alpha=64/121>1/2\), bounded support and syndrome components, and
ambient fraction \(\alpha/(6L^2)\to0\). The wider gaps permit disjoint
contractible support boxes with a proper collar. For divisible
\(L\ge44\), the relevant diameters are below \(L/2\).
Thus the example refutes a uniform-in-\(J\) deterministic inference from
ambient density, bounded component diameter and local support boxes.
It does not refute a probabilistic bound on the actual Wilson repair
law or a properly specified surface-wise local density condition.

Changing the repair by an allowed local exact cochain would not remove
this coset obstruction: the partition cosets themselves are invariant
under such a center-variable substitution.

## NT3.1–3.3: common denominator and signed surface removal — PASS

With all 64 twist classes equally included, each closed \(c\) occurs
with the same multiplicity. The law on \(Z^2(K;\mathbb F_2)\) is therefore
correctly normalized by one common partition function. The actual
\(q\) marginal retains that entire normalization.

For a fixed nonempty closed \(\gamma\), adding \(\gamma\) bijects
\[
E_\gamma=\{c:\gamma\subset c\}
\quad\text{onto}\quad
F_\gamma=\{c:c\cap\gamma=\varnothing\}.
\]
The two events are disjoint. On \(\gamma\), the error changes from
\(1-\eta_p\) to \(\eta_p\), so
\[
\frac{w(c)}{w(c+\gamma)}
=a(\gamma)
=e^{-2\sum_{\gamma}J_p(1-2\eta_p)}.
\]
Keeping the identical denominator gives exactly
\(\mu(E_\gamma)=a\mu(F_\gamma)\), not just an unnormalized numerator
comparison. Since \(\mu(E_\gamma)+\mu(F_\gamma)\le1\),
\[
\mu(E_\gamma)\le\frac{a}{1+a}\le a.
\]
The nonempty qualification matters: for empty \(\gamma\), the disjoint
event argument would be false.

Each shared-edge-connected component of a closed dual face support
is itself closed. At each dual edge, all incident active faces belong
to one component and their number is even. Hence a nonzero total
cohomology class has at least one nonzero component. This justifies the
union over connected, closed, nontrivial witnesses.

The inherited CB-Z2.1 proof counts exactly edge-connected closed mod-2
face supports, including self-intersection, and applies on the dual
cubical torus with periods at least two. Its scope therefore matches
these witnesses; no extension to arbitrary polymers is needed.
Multiplying its per-root factor \(6/25\) by all \(6V\) root faces gives
\(36V/25\), as in NT3.

The anisotropic minimum area is correct. A nonzero pairing with one
coordinate orientation forces an odd face on each of its disjoint
parallel coordinate tori, giving at least the product of the two
complementary periods. Taking the minimum over orientations gives
\(A_{\min}\).

Consequently the area certificate with
\(r=(759/100)e^{-2s}<1\) is valid. Its high-probability occurrence under
actual \(q\) is not supplied. The fragmented logical sheet has a
negative weighted witness cost and is correctly rejected by this
criterion instead of being hidden in a global perturbation budget.

The exact ratio relation
\[
\Pr(\tau\ne\zeta\mid q)=R_q/(1+R_q)
\]
uses the same full normalization. For \(\delta<1\), the rearrangement
\(R_q\le\delta/(1-\delta)\) is valid.

## NT3 entropy and altered outer marginal — PASS with explicit scope

At each actual outer datum \(y\), replacing \(\mu_y\) by
\(\mu_y(\cdot\mid G_y)\) costs exactly
\(-\log\mu_y(G_y)\). Keeping the original outer marginal gives
\[
D(\widehat\nu\Vert\nu)
=\mathbb E_{\nu_Y}[-\log\mu_y(G_y)].
\]
Conditioning only on a certified subset of outer fibers, and leaving
the others untouched, adds no entropy on those untouched fibers.
The written mismatch allowance is a conservative actual-law bound;
it is not a claim that every reference fiber has been recovered.

If the outer marginal changes to \(\lambda_Y\), the correct formula is
\[
D(\lambda_Y\mu_y(\cdot\mid G_y)\Vert\nu_Y\mu_y)
=D(\lambda_Y\Vert\nu_Y)
+\mathbb E_{\lambda_Y}[-\log\mu_y(G_y)].
\]
The draft now has the correct changed expectation. This is a substantive
requirement, not notation: a tilt concentrating on fibers with small
\(\mu_y(G_y)\) can increase the recovery cost by an arbitrarily large
factor. An old average under \(\nu_Y\) cannot pay that new average.

The reference certifies recovery of a possibly very biased class. It
does not give fair center parity. The separate cost of class balancing
and its non-Abelian origin remain unpaid.

## Fixed endpoints, H and source factors — weakest interface, correctly OPEN

The weakest application step is not the finite deletion inequality;
it is whether the actual target fiber admits that deletion.

A restriction to a fixed twist or to \(H=\langle01,02,03,23\rangle\)
removes some \(\gamma\)-translations. Fixed cylinder endpoints and
restricted center variables can do the same. Even a single allowed
configuration \(c=\gamma\) would give \(\mu(E_\gamma)=1\), contradicting
\(a/(1+a)<1\) if one illegally deleted \(\gamma\) out of that fiber.
Thus the allowed-set test cannot be inferred from the full-torus proof.

The text explicitly requires preservation of the actual fiber and
outer data, and retains the source ratio
\[
d_y(\gamma)=\sup_{c\in E_\gamma}
\log\frac{r_y(c)}{r_y(c+\gamma)}.
\]
The inequality with exponent
\(d_y(\gamma)-2\sum_\gamma J_p(1-2\eta_p)\) is then valid by injection
into the same partition denominator. No small bound on \(d_y\) has
been established.

The reused H-conditioning adapter has the correct
\(2\epsilon/\max(a,c)\) form, provided both \(a\) and \(c\) are positive.
It must retain their actual joint-law masses; a uniform-sector prior
or a per-sector independently normalized law cannot replace them.
If \(c=0\), the proposed recovered-class conditional imbalance is
undefined and the adapter cannot be used.

For the EB3 application the external endpoint law remains
\(\pi_{\mathrm{therm},m}(dA)Q(A,dB)\).
The draft correctly rejects stationary-pair and reflected-Q^2
substitution. It does not prove the target fixed-endpoint deletion
hypotheses, weighted Wilson surface tails, geometric class balance,
or thermal entropy/trace bounds.

## Review outcome

NT1 supplies a valid support-sensitive cohomological adapter.
NT2 supplies a genuine, carefully quantified deterministic obstruction.
NT3 supplies a signed conditional posterior certificate and an exact
relative-entropy bookkeeping identity.

These are useful new finite statements, with the physical common-law
input still missing. Their formal validity does not close a four-
dimensional SU(2) spectral or continuum gate. The two accepted
hypothesis/terminology clarifications are conditions of this review's PASS.
