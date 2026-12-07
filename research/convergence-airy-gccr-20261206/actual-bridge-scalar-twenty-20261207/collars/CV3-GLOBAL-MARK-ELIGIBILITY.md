# CV3 — The normalized arm channel does not change the global cocycle

Status: **PROVED-DRAFT / scoped no-go**. CV2 remains valid. The invalid promotion of CV2 to a physical twist-ratio estimate is rejected.

## Trigger and primary reading

The prelookup ticket records a concrete scale alarm: actual bare arm smoothing becomes stronger with \(N/\beta\), but no identity has connected the smoothed commutator to the class likelihood. We read P. de Forcrand and O. Jahn, *Comparison of SO(3) and SU(2) Lattice Gauge Theory*, [hep-lat/0211004v3](https://arxiv.org/pdf/hep-lat/0211004), §2, Eqs. (3)–(7), on transition-function consistency and the lattice twist stack. We also read T. Kovács and E. Tomboulis, [hep-lat/0002004v2](https://arxiv.org/pdf/hep-lat/0002004), PDF pp. 2–4, Eqs. (1)–(2), and the change-of-variables argument that moves a stack without removing its winding. No numerical claim in those papers is imported as a proof.

## CV3.1 — A precise cochain obstruction for center-lift surgery

Write the external plaquette twist as \(t\in Z^2(\Lambda;\mathbb F_2)\). Multiplying periodic links by center signs \((-1)^{\sigma_e}\) changes its representative by
\[
 t\longmapsto t+\delta\sigma.
\]
For a coordinate 23-torus \(\Sigma_{23}\),
\[
 \langle\delta\sigma,\Sigma_{23}\rangle
 =\langle\sigma,\partial\Sigma_{23}\rangle=0.
\]
But a single 23-twist stack has \(\langle t_{23},\Sigma_{23}\rangle=1\). Consequently **no collection of periodic center changes of the fresh CV1 links, even all links, changes the magnetic cohomology class**. They can move the stack only inside its cohomology class.

This statement is specifically about center-lift surgery. It is not a claim that every noncentral, rough lattice deformation preserves an inferred SO(3) geometric flux. That stronger assertion would require admissibility and is not made.

## CV3.2 — A commutator word is not a pointwise class mark

At fixed external twist \(m\), the finite Wilson density is strictly positive on all periodic link configurations. In the same CV1 cross, set retained links to the identity. Setting all fresh links to the identity gives \(A=B=I\) and \([A,B]=I\). Setting one fresh A-link to \(i\sigma_1\) and one fresh B-link to \(i\sigma_2\) gives \([A,B]=-I\). Both configurations have neighborhoods of positive Wilson probability in **either** fixed class. Thus a bare commutator cannot be identified almost surely with the prescribed global sign \((-1)^m\).

The familiar flat-connection relation between twisted holonomies and a central commutator is therefore an additional constraint, not an identity on the full Wilson integration domain. A projection to that locus would change the law.

## CV3.3 — The actual scalar that remains

For the prescribed exterior source, CV1 gives
\[
 Z_m(F)=\int F(R)C_m(R)\prod_{e\in B}Z_4(h_{e,m}(R))\,dR.
\tag{CV3-Z}
\]
CV2 bounds normalized expectations **inside each integrand**. Those expectations all have unit normalization; CV3-Z is the remaining class mass. A product of contracted commutators is useful only after one proves an exact original-law factorization in which the relevant class dependence is a specified function of that word, with the corresponding denominator and exterior factors retained. Such a factorization has not been established here.

The phrase “bare perimeter smoothing” in this packet means precisely the estimate \(q_\beta^{N}\) from CV2; no claim about a renormalized physical Wilson loop is being inferred. The U(1) commutator control separates this observable algebraically, but cannot pay CV3-Z.

## Return and next gate

The actual conditional arm channel has passed source and side-face checks, but failed global-mark eligibility as a stand-alone replacement for the physical handle channel. This is a useful scoped no-go, not a no-go for noncentral surgery or the whole handle program.

Next: integrate the fresh links exactly, expose the six-staple scalar difference in CV3-Z, and seek a support-local price instead of a global bounded-density bill. `checks.py` verifies the cochain obstruction for every link column on small unequal tori and exact rational quaternion commutators \(\pm I\).
