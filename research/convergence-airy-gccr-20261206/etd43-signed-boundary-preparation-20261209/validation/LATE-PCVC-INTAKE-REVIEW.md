# Late PCVC intake — zero-count same-team mathematical review

2026-12-09. Reviewer: signed_loss43, same model/team as the root.
Review completed by2026-12-09 16:58UTC. **No external independent audit.**
This is a publication-intake review only; it adds0 events and performs no
new research or numerical execution. The frozen signed_loss packet was
not modified.

## 1. Material actually read and provenance

Incoming live HEAD identified by root:
66aee05806622036bd6eec2b56ee8e5b82d9145d.

Incoming document:
ETD43-PHYSICAL-CONDITIONAL-VARIANCE-AND-COLLECTIVE-OBSTRUCTION.md.

The reviewer read the complete21664-byte local copy supplied by root at
etd43-intake. SHA256 of the actual read Markdown bytes:

d2a9624c7ea503794883961e5063728652ddade9543c29cc70b625a92095fab6.

The detailed mathematical review below focuses on R2 and R3, their common
law and source quantifiers, and their relation to SL2/SL3. The complete
document was read, but its inherited SD5 probability theorem, primary
Liu–Wong–Kong paper, author-local code, archive and logs were not
independently reread or replayed in this intake.

**Finding:** no substantive algebraic defect was found in the reviewed
R2/R3 arguments. Their local conclusions do not close a collective
physical dynamical lower bound.

## 2. R2: one-sided likelihood, overlap and mixture-mean cost

The raw temporal-gauge A0=MKM has the same positive gauge-invariant
Perron vector as its physical restriction, by uniqueness and gauge
commutation. Thus its true Doob pair may be used for invariant sources.
This does not admit raw nonphysical sources as physical states. The
incoming contract states that distinction correctly.

With R=Y_(S^c) fixed, the common conditional base is the actual v=M Omega.
The dependence of nu_x on the incoming endpoint is exactly

\[
 \exp\{\beta\sum_{e\in S}x_e\cdot y_e\}.
\]

Normalization subtracts a constant from the log likelihood ratio, so

\[
 \operatorname{osc}\log(d\nu_x/d\nu_{x'})
 \le2\beta\sum_{e\in S}\|x_e-x'_e\|.
\]

Every original spatial interaction and the actual Perron factor remain
in the common base; no product condition is needed here.

The bounded-likelihood overlap calculation was independently checked.
The optimal total variation bound tanh(D/4) gives a common mass

\[
 \kappa\ge\frac2{1+e^{\beta d_S(x,x')}}.
\]

For two measures containing the same submeasure kappa rho, variance
decomposition indeed yields

\[
 \operatorname{Var}_p F\ge
 \frac{\kappa}{1-\kappa}|m_p-m_\rho|^2
\]

and therefore

\[
 |m_p-m_q|^2\le
 \frac{2(1-\kappa)}{\kappa}
 (\operatorname{Var}_pF+\operatorname{Var}_qF).
\]

The important constant is

\[
 \frac{2(1-\kappa)}{\kappa}
 \le e^{\beta d_S}-1.
\]

When the pairwise variance-of-means identity contributes its factor1/2,
the two symmetric within-component terms combine exactly. Adding the
within-component variance leaves

\[
 \operatorname{Var}_{\pi_R}F
 \le\int C_S(x,R)\operatorname{Var}_{\nu_x}F\,w_R(dx),
 \qquad
 C_S(x,R)=\int e^{\beta d_S(x,x')}w_R(dx').
\]

There is no missing factor2. The kappa=1 case is handled by equal
measures/equal means, not by dividing by zero. The calculation extends
to complex sources through the Hilbert norm squared.

The remaining steps are legitimate:

\[
 d_S\le2|S|,\qquad
 \mathbb E\operatorname{Var}(F(Y)\mid X,R)
 \le\mathbb E\operatorname{Var}(F(Y)\mid X)
 =\|F\|^2-\|PF\|^2.
\]

They prove the stated true-law form inequality

\[
 I-P^2\ge e^{-2\beta|S|}(I-E_S).
\]

The outside-coordinate sigma-field is stable under gauge and electric
center actions. Since pi is invariant, its conditional expectation
commutes with those actions, so the physical restriction is valid.

### R2 conclusion and its limits

On the stipulated beta(a)~c log(1/a) path with c<1/2, the single-link
bound excludes bounded physical energy for sources whose single-link
conditional variance stays bounded below. This is a genuine local
soft-source exclusion. It does not exclude a normalized collective
source whose conditional variance at every link tends to zero.

The weighted C_S is an exponential moment under the true law X'|R.
Replacing it by an exponential of the average distance, by a typical
distance, or by an independent endpoint law is not justified.
For growing S its uncontrolled cost remains a main open input.

## 3. R3: the common cap and the actual mixture variance

The noncofacial geometry is necessary in R3 because it supplies the
actual conditional product law of the private middle links given
(X,Z,R). The reviewer checked the field

\[
 H=B+T,\quad |B|\ge s\beta,\quad |T|\le2\beta,\quad 2<s<4.
\]

The identity

\[
 2|B|\,[|H|-|B|-T\cdot n]
 =|T|^2-(|H|-|B|)^2
\]

gives the stated loss |H|-H·n<=2beta/s. On a geodesic cap of radius
1/beta, H·u>=H·n-6 is valid because |H|<=6beta.
The continuous S3 Haar estimates give

\[
 F_0(h)\le\sqrt{2/\pi}\,e^h h^{-3/2},
 \qquad
 \operatorname{Haar}(\mathrm{cap})\ge(6\pi\beta^3)^{-1}.
\]

Combining these with h>=(s-2)beta yields exactly the displayed k_s(beta).
It is a common cap given R, independent of the actual incoming and
outgoing endpoint values. The root direction may depend on R, which is
already conditioned on; this is not an illicit fixed reference direction.

For b private links, the common product submeasure has mass k_s^b.
If all component laws dominate the same k rho, the mixture variance
bound Var_mixture<=k^(-1) average Var_component follows from the same
variance decomposition as R2. Independence of latent endpoints is not
needed. Thus the good-row bound is correctly paid by k_s^(-b), rather
than by a volume-independent local constant.

### R3 conditional bad rows and scaling

The bad-row step is separately **CONDITIONAL on inherited SD5**.
If |B_e|<s beta, every completion of that exterior has the four-face
deficit sum>4-s. The entire four-face star can fit strictly inside a
translated side4 cube. A union over b stars gives the stated b factor;
their overlapping events need not be independent.

The incoming restriction to untwisted, unpinned, dyadic periods at
least8 must be retained for this SD5 application. Neither the review
nor the new common-cap argument independently establishes SD5 or
extends it to arbitrary static backgrounds or geometric periods.

The scaling condition2bc<s<4 was checked. With
c=11/(3pi^2), b=5 and s=3.9 satisfy it, while b=6 does not.
This is a limitation of that sufficient estimate, not a universal
geometric patch limit. The actual finite-beta constants are very large.

## 4. Relation to SL2/SL3, source coverage and novelty

The incoming R2/R3 and the frozen SL2/SL3 do not duplicate one another.

| Aspect | Incoming PCVC R2/R3 | Frozen SL2/SL3 |
|---|---|---|
| Object controlled | Static-vacuum conditional variance under refreshing original links or a fixed patch | Relative adjoint-frame occupation in the same actual soft-source weighted law |
| Dynamics connection | Upper bound on local conditional variance from the complete physical spectral loss | Counterexample to inferring complete signed loss from good local or extensive spatial frame |
| Actual geometry | Original spatial3-torus; R3 bad rows has additional SD5 restrictions | Fully filled planar Wilson graphs with all their original faces |
| Scale | R2 stipulated logarithmic coupling refinement; fixed patches | Fixed-L cold limit first, then growth; finite-beta diagonal choices with no beta~log L rate |
| Critical remaining cost | Mixture-mean covariance, growing-block C_S or collective source estimate | Actual collective temporal/action/source comparison beyond frame nondegeneracy |

SL2's local-frame good event does not imply a lower bound on a single
original-link conditional variance. SL3's all-face relative-frame
concentration also does not imply that lower bound. Their source can
remain delocalized. In addition, their ordered-cold beta_L choices are
not the stipulated refinement path of R2. Consequently the reviewed
local exclusions and the actual planar soft-source controls are
compatible.

The incoming R5 Gaussian and two-component latent-mixture examples
explain a related collective obstruction. The bounded-field latent
mixture is explicitly a control of the allowed conditional family,
not a claimed actual Wilson latent law. It must not be promoted to an
actual target-Wilson counterexample. SL2/SL3 instead pay an actual
Wilson soft eigenbranch, true source weighting and the full original
planar covariance; those actual source/geometry results retain their
separate novelty.

Incoming R4 also correctly limits the non-Abelian commutator noise
claim: positive conditional bracket variance does not show that every
physical nonvacuum source couples to it with a uniform coefficient.
No global signed-loss lower bound follows from these local noise or
response facts.

## 5. Execution evidence and accounting guard

The incoming Markdown lists author-local checks, an archive and
several hashes. Those are **author-reported evidence** in this intake.
This reviewer did not obtain the archive or the listed checks.py,
checks.log or results.json, did not run unzip or their hash checks,
and did not execute the incoming program. The local Markdown hash
above pins what was read; it does not verify the separate archive.

Accordingly:

- Do not include those author counts in this round's independently
  executed replay or numerical-validation totals.
- Do not label their floating continuous diagnostics an interval target
  spectrum or a full4D Gibbs computation.
- Preserve the incoming author's own label: one grouped targeted
  augmentation/conditional-variance literature return, not five events
  merely because sections are called R1–R5.
- Keep this root round's7 retained events unchanged. Record the incoming
  grouped event separately; do not borrow it to fill the user's quota.
- This review itself counts0, and the physical mass-gap and collective
  signed-loss gates remainOPEN.

No revision to the frozen signed_loss packet was made or requested.

