# RC1 trigger — optimizing the collision split can still be vacuous

Base: 46e71df7fa4911b84a6ff346eccd738662285e98. Gate: P1-HEAT-COLLISION-RELATIVE.

Attempt before retrieval: remove the ETD18 R10 countercontrol's loss by optimizing u,v,s rather than using u=v=s=t/3. For its positive even-central carrier, the exact candidate budget per target coordinate is

`exp(-3s/2) sqrt(h_e(2u) h_e(2v)) / h_e(t)`, `u+v+s=t`.

Obstruction: h_e(t) has a positive all-spin spectral expansion, so log-convexity appears to force u=v. The remaining derivative is the even-sector mean Casimir minus 3/2; at small t that mean is O(1/t), so every positive spectral time s may cost more in evaluation than it gains. Need a complete all-time optimizer and a rigorous nonzero interval on which the best budget is exactly one, including anisotropic clocks. The preceding group only analyzed the equal-third split and does not settle this optimized no-go.

Next operation: retrieve primary heat-semigroup/spectral log-convexity mechanism, then prove the exact optimizer from the actual positive spectral series. This is a synthetic positive-carrier obstruction, not a counterexample to the Wilson law or its physical gap.
