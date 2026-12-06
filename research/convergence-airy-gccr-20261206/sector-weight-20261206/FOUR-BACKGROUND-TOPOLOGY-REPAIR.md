# Four-background odd projection: topology belongs to each twist term

2026-12-06. Audit of Section II.3 of the user-supplied Neon third-round
reply. The projected heat-trace formula is useful; the assertion that its
numerator lies entirely in a half-integer topological-charge sector is
incorrect. The separate assertion that every background must be good also
needs a lower bound on that background's weight.

## 1. Fix the four background labels and expand both projectors

In the original four-dimensional notation, take only m23=s, s=0 or 1,
and let b=(k1,k3). After quantizing along direction 2, hold the static
background b fixed and denote its transfer by A_b. Put

    Z_h^(s)(b) = Z(k1,k2=h,k3; m23=s), h=0,1,
    P0+=(I+C_tilde_0)/2,
    P3-=(I-C_tilde_3)/2,
    D_b=Tr(A_b^L2 P0+),
    N_b=Tr(A_b^L2 P0+ P3-).

The same static A_b occurs in all four terms. Direct expansion gives

    D_b = (1/2) sum_h Z_h^(0)(b),                       (B.1)
    N_b = (1/4) sum_h [Z_h^(0)(b)-Z_h^(1)(b)],           (B.2)
    p_b=N_b/D_b
       =(1/2)[1 - sum_h Z_h^(1)(b)/sum_h Z_h^(0)(b)].   (B.3)

The numerator is nonnegative because it is the trace of the positive
transfer against two commuting orthogonal projectors. Its Euclidean
expression (B.2) is a *difference of twist partition functions*, not one
positive path integral in a single topological bundle.

## 2. What the fractional topological charge formula actually labels

For a continuum twisted SU(2) bundle, the fractional part is

    Q = - (k1 m23 + k2 m31 + k3 m12)/2 mod 1.

With only m23=s, this reduces to Q=-k1 s/2 mod 1. Thus, for k1=1,
the terms Z_h^(0) in (B.2) carry integer fractional part, while the
terms Z_h^(1) carry half-integer fractional part. Both occur with opposite
signs in the numerator. The odd electric projector is not a projector
onto Q=Z+1/2.

Consequently, a small p_b means that the two *sums over h* in (B.3) are
close in the specified normalization. It does not mean the half-integer
partition function is small: if sum Z^(1) were much smaller than sum Z^(0),
p_b would instead approach 1/2. It also does not by itself identify a
single fractional-instanton amplitude or its determinant/prefactor.

At finite lattice spacing, a precise geometric topological charge needs
its interpolation/admissibility convention. A raw Wilson plaquette action
does not itself specify that construction. The exact transfer identities
(B.1)-(B.3) are valid independently of whether such a charge is introduced;
therefore the correction does not rely on a choice of lattice Q.

## 3. The aggregate target is weighted, not a worst-background requirement

Let D=sum_b D_b, w_b=D_b/D. Then

    p=sum_b w_b p_b,   w_b>0, sum_b w_b=1, 0<=p_b<1/2. (B.4)

If p<=epsilon, then only

    p_b <= epsilon/w_b                                 (B.5)

follows. To demand p_b<=epsilon/eta uniformly from this inference, one
must prove w_b>=eta. A rare background may have p_b close to 1/2 while
contributing negligibly to p. For a selected set of controlled backgrounds G,
the valid sufficient budget is

    p <= sum_(b in G) w_b epsilon_b
             +(1/2)sum_(b notin G) w_b.                (B.6)

The same principle permits adaptive certification: prove good conditional
odd weights where they are cheap and certify small aggregate weight for
the remaining backgrounds. No sign cancellation is being used; every
term of (B.4) is nonnegative.

Example: one background has weight 10^-6 and p_b=0.49; the other three
share the remaining weight and each have p_b=10^-8. Then p is about
5.0e-7, below 2e-5, even though the rare conditional probability is large.
This is a probability/positive-trace control, not an asserted Wilson
parameter point. The actual D_b weights must come from the common Wilson
normalization and must not be rescaled independently in a proof.

## 4. Connection to the time amplification certificate

At a fixed static background b, restrict A_b to P0+. Let Z_b,+ and Z_b,-
be its C_tilde_3 even/odd traces, r_b=Z_b,-/Z_b,+ and u_b,+ its even purity.
The power-moment proof of SECTOR-TIME-AMPLIFICATION applies directly:

    r_b(n L2) <= r_b(L2)^n / u_b,+(L2)^(n-1).          (B.7)

But the aggregate weights change when L2 changes. One must recompute or
bound D_b(n L2), or apply a positive direct-sum transfer B=directsum_b
(A_b restricted to P0+) with its aggregate C_tilde_3 projectors. The latter
has exactly the aggregate plus/minus traces and can use the same lemma,
provided its aggregate even-sector purity is actually controlled.

That aggregate even purity includes classical mixing across the four
background summands; it cannot be replaced by the four individual even
purities. An uncontrolled near-degeneracy of background Perron roots can
reintroduce an order-one purity cost. This is the same full-trace lesson
as for the original center doublet, now applied to the direct sum of static
backgrounds.

For P1, changing L2 is changing an original *spatial* length. Formula (B.7)
is a fixed-slice transfer statement; it does not simultaneously enlarge
the transverse dimensions or validate the original proposed three-axis
spatial ascent.

## Primary-source verification

- A. Gonzalez-Arroyo, *Constructing SU(N) fractional instantons*,
  JHEP 02 (2020) 137, Eq. (2.6), states Q=-k.m/N+integer:
  https://arxiv.org/abs/1910.12565
  https://scoap3-prod-backend.s3.cern.ch/media/files/52948/10.1007/JHEP02(2020)137_a.pdf
- M. Abe, O. Morikawa, S. Onoda, *Note on lattice description of generalized
  symmetries in SU(N)/Z_N gauge theories*, arXiv:2304.11813v2,
  Section 3.2 and Eq. (3.13)/(3.17), explicitly discuss the geometric
  interpolation and admissibility needed for this lattice construction:
  https://arxiv.org/pdf/2304.11813

These source facts support the topological interpretation only. The
projector expansion, weight bounds, and direct-sum observation above are
proved here from the specified transfer algebra.
