# Root's independent directed review of G1–G3

Reviewer: root, separately from the geometry author agent.
Date 2026-12-06. Scope: the three stated finite constructions and their
conditional entropy adapter; no review of Neon's missing MC source code
and no upstream Lean replay. This review is not an ETD cycle.

## G1 — PASS, scoped to the displayed graph

I independently checked tr(L_b R_a^-1)=4 Re(a) Re(b). If Re(b)=0,
conjugation by a perpendicular pure unit quaternion changes b to −b
and commutes with the right factor. For general b the leftover term is
exactly 2 Re(b) R_a^-1, so the claimed operator norm and one-cycle
action oscillation bound hold. The same matrix acts at every vertex after
tree gauging, preserving all identity bonds and Haar measure.

The simultaneous-holonomy counterexample is valid: anticommutation with
L_i and L_j forces commutation with their product L_k, inconsistent with
anticommutation with L_k for an invertible product unless the candidate
matrix is zero. Three based loops may carry these prescribed transports;
their equality as matrices does not identify their parity labels as words
in the graph. No typical-law assertion follows.

## G2 — PASS, including the transverse energy counterexample

I checked the quaternion lifts: conjugation by i is diag(I2,−I2);
left and right multiplication by exp(i*pi/4) gives diag(J,I2).
The two boundary slice connections may be independently chosen in that
same Abelian subgroup. The full conditional interaction graph nevertheless
acts differently on E and F and retains all isotropic bonds.

For a two-vertex periodic cycle the two oriented physical bonds are
distinct. Holonomy −I gives L=2I; holonomy ±J gives bottom 2−sqrt(2).
The transverse E directions have zero modes, while each F direction
contributes 2. Thus the stated E and F bottoms are correct.
The unit helices (angles 0 and ±pi/4) achieve the E bottom, so the
unconstrained matrix calculation really supplies the constrained spin
ground state. The gap inequality follows by orthogonal E/F decomposition
and the fixed total squared spin norm n.

The S3 cap lower bound and bondwise 2/beta variation give the displayed
finite-temperature concentration estimate. This disproves the claimed
universal extension of isolated-cycle complement condensation to every
full frozen slab. It does not show this boundary is common under the
actual skeleton, and beta-weighted PF1 costs remain unpaid.

## G3 — PASS with its displayed hypotheses

The Lott primary was independently reopened at (3.9)–(3.11). Under a
homogeneous compact isometric action the basic horizontal transport
preserves the invariant fiber measure up to scale, removing the fiber
variance. The orbital Hessian belongs with the full quotient Ricci;
subtracting it again from the right-hand O'Neill excess is incorrect.

For the GL⁺(3)/SO(3) control at I and H=diag(1,−1,0), I checked:
J=2I, J'=−2H, J''=4I−2H²; half the determinant second derivative is 1.
In the symmetric basis sum ||[H,K]/2||²=3/2, and the vertical shape
norm is 1/2. Hence Ric_Q=9/2 and Ric_Q−Hess log v=7/2, with the
stated r^-2 scaling. This is an exact regular quotient counterexample
to the inference, not a Wilson weak-coupling curvature theorem.

For a smooth invariant F the upstairs Hessian splits into horizontal,
mixed A and vertical T pieces. Combining with the complete weighted
identity yields the basic Gamma_2 inequality. Compact-upstairs integration
avoids an assumed boundary integral on a singular quotient. Positivity
of the actual tilted kappa_t remains an assumption, as does smooth
invariance of the observable.

The log-partition variance identity and its 1−t weight have the correct
KL direction. The GQ6 sign residual includes the scalar mean anchor.
The two sector weights 1 and 9 give exactly exp(KL)=5/3, while the
within-sector gradient is zero. Thus curvature alone cannot bound the
center ratio. A genuine comparison-sector transport and all its density
factors are required before applying the adapter.

## Verification boundary

Root read the full script; the integration replay in REPLAY.json runs
it from the final packet and records its exact output and SHA-256.
It checks finite identities, not the complete continuum theorem.
Normal-mode checks pass; its -O guard prevents skipped assert-based
acceptance. The results above are internally REVIEWED within these
scopes. All physical probability, entropy and heat-trace inputs stay OPEN.
