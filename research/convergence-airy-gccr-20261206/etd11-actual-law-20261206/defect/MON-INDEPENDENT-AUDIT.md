# Independent audit of ETD10 R11 MON

Audit date: 2026-12-06. Auditor: separate child research agent
`actual_defect_locality`, independently reading baseline
77edb4232bcd94bec19a7022147ae99233cd4fc2. This is separate-agent review
inside the current collaboration; it is not external Fable/Neon review
or Lean verification. This audit is NOT counted as an ETD11 cycle.

Target: ETD10-MARKED-UV-RESPONSE.md R11, including its dependence on R10's
spherical cap bound. Verdict: PASS WITH THE STATED SCOPE; no correction
to its constant or conditional-disintegration argument was found.

## Independently checked chain

1. In four dimensions an ordinary internal link is incident to six
   plaquettes. For periods at least 3, opposite parallel edges of a cube
   face share exactly one full-lattice plaquette. The chosen edge e is
   in two cube faces and f affects exactly one of those two. Direct
   periodic incidence enumeration in the new checker confirms this for
   periods 3, 4, 5, and gives eleven affected plaquettes for their union.

2. Fixing every other link, a plaquette half-trace is a unit linear form
   on quaternion S^3. As f varies, the shared-face normal a(f) is an
   orthogonal image of f; the other normal b is fixed. Each one-link
   conditional has density proportional to exp(h·u), with |h|<=6 beta.
   The checker independently verifies exact rational quaternion linear
   forms and the stronger joint two-link representation used in DL1.

3. R10's first cap argument is valid for 0<r<=1/4. A cap center can be
   chosen at distance >=2r from ±b and <=2r from the field direction.
   Its radius-r/2 cap stays >=3r/2 from the two poles and <=5r/2 from
   the field direction. The normalized Haar mass is at least
   r^3/(48 pi), using sin theta>=theta/2. Since |h|<=6 beta,
   the score cost is at most 6 beta*(25r^2/8)=75 beta r^2/4.
   This establishes eta1 for every conditional value of e. Integrating
   e preserves the same lower bound because the separation event depends
   only on f. No independence is used at this step.

4. On the separation event angle(a,b) in [r,pi-r], the vector
   v=(a+s b)/|a+s b| gives the desired sign product s and absolute
   projections at least sin(r/2). Passing to -v if necessary preserves
   the product and makes its field-direction projection nonnegative.
   A radius-r/4 cap preserves both signs and has field projection at
   least -sin(r/4)>=-r/4. Its Haar mass is at least r^3/(384 pi).
   Dividing by the ACTUAL conditional normalizer Z<=exp(|h|) gives
   eta2 >= r^3/(384 pi) exp[-6 beta(1+r/4)].

5. Conditional disintegration multiplies eta1 and eta2 and yields

     p_beta >= r^6/(18432 pi^2)
          exp[-beta(6+3r/2+75r^2/4)].

   At r=1/(10 beta), beta>=1, the correction is
   3/20+75/(400 beta)<=27/80. Thus the exact prefactor reported in R11,
   exp(-27/80)/(18432 pi^2 10^6), is consistent. The new checker verifies
   that rational simplification exactly.

6. For cubes with pairwise disjoint full link supports, all previously
   exposed charge indicators are measurable outside the next selected
   pair. Iterated conditional expectations yield the void bound and
   E 2^{-N}<=(1-p_beta/2)^M. Markov at N<=M p_beta/2 gives the factor
   (1-log 2)/2. This is a tower-of-conditionals proof, not an assumption
   of independent Bernoulli charges or a Wilson FKG assertion. An exact
   dependent finite-tree acceptance case is included in the checker.

7. With M of order a^{-4} and beta=(11/(3pi^2)+o(1))log(1/a), the exponent
   4-22/pi^2 is positive. Polynomial beta factors become logarithmic
   corrections. The conclusion is a raw-sign-charge void collapse under
   the stipulated tuning, not a derivation of that tuning from a fully
   constructed continuum theory.

## Scope conditions that must remain visible

* Both chosen links are free internal Wilson links; all six incident
  plaquettes per link must be present. Conditioning them to a hard good
  set or replacing their action by an uncontrolled coarse action invalidates
  the proof. Positive mixtures and further marginalization do not.
* Raw plaquette zero traces have probability zero under finite positive
  Wilson laws. A convention on null fixed exterior faces can be assigned
  without affecting the probability statement. Cube charge is unchanged
  by center-lift coboundaries and by closed background twist cochains.
* A lower insertion probability gives no upper cluster-tail estimate.
  It neither proves defect percolation nor contradicts a vanishing
  single-cube marginal defect density.
* The result supplies no continuum physical monopole density, fair
  topological class balance, source-relative renormalized response,
  confinement, or mass gap.

## Strengthening and remaining gap

The independent audit found that coefficient 6 is sufficient for four-
dimensional probe arrays but not two-dimensional ones at the stipulated
SU(2) coefficient. DL1 is a genuinely new attack on this gap: retain the
shared plaquette and use stationarity of the JOINT conditional energy to
obtain the sharp two-link exponential barrier 11-5sqrt(2). That derivation
is separate from this audit and carries its own proof, source trigger,
finite checks, and independent root review.
