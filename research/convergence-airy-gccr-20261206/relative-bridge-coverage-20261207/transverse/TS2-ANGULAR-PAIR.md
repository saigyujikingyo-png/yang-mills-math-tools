# TS2 — The eleven-face mass has an exact staple-angle response

Base 46e71df7fa4911b84a6ff346eccd738662285e98. PROVED-DRAFT; full-tail rational finite tests separate from asymptotic diagnostics.

## Trigger, primary retrieval and return

TS1 obtained an almost maximally odd surviving potential, but that is a supremum and does not evaluate the two-link class mass. The remaining obstacle was loss of the relative staple angle. TS2-TRIGGER.json predates retrieval. We read Oeckl–Pfeiffer, hep-th/0008095v2, §§2.2–2.4 (Peter–Weyl/character decomposition, Haar invariant projector and its proof) and §3.1's organization of all faces incident on a link; DLMF 18.5.2 for the SU(2) character polynomial and 10.25.2 for the positive Bessel series. The returned formula below is derived directly with probability Haar conventions, not copied from a potentially differently normalized expansion.

## TS2.1 Full pair identity

Keep TS1's genuine eleven-face conditional law. Define its two shared-face signs

    Z_m(a,b,O;kappa)=int exp[a·u+b·v+(-1)^m kappa u·Ov] du dv.

Let h1=|a|, h2=|b| and c=a·Ob/(h1 h2) when both magnitudes are nonzero. Write c_d(r)=I_d(r)/I_1(r), c_1(0)=1 and c_d(0)=0 for d>=2. Let U_n be the Chebyshev polynomial of the second kind, so U_(d-1)(cos theta)=sin(d theta)/sin theta and |U_(d-1)(c)|<=d. Then exactly

    Z_m/[Z4(kappa)Z4(h1)Z4(h2)]
      = sum_(d>=1) d c_d(kappa)c_d(h1)c_d(h2)
                     (-1)^(m(d-1)) U_(d-1)(c).          (1)

Proof: change v to Ov, an S3 Haar isometry. For normalized f_r(g)=exp(r Re g)/Z4(r), its Fourier multiplier in the d-dimensional irrep is c_d(r)I. The integral is the three-fold convolution f_h1*f_kappa*f_h2 evaluated at the relative unit quaternions with real part c. Haar Schur orthogonality multiplies the three multipliers and leaves the Fourier inversion factor d. Center multiplication supplies (-1)^(d-1). Absolute convergence follows either from positive Bessel series with factorial d-tail or smoothness plus the displayed bound. No spin cutoff is imposed. □

Define E(c) as the d-odd part of the sum and O(c) as its d-even part. Then E>0, |O|<E and the signed local bias is O/E. Notice that E need not be >=1 pointwise: nontrivial integer-spin characters can be negative. Replacing E by the d=1 term without proof is forbidden.

The exact cancellation geometry is

    a·Ob=0 => Z_0=Z_1.                                  (2)

It includes either a=0 or b=0. For nonzero orthogonal fields every d-even character vanishes. The masses also satisfy Z_1(c)=Z_0(-c). This uses the actual transported staple angle, not a dimension count or independent-Haar substitution. It holds in an O(2)/U(1) analogue as well; it is not by itself a nonabelian discriminator.

## TS2.2 Original coherent exterior: marked mass remains suppressed

For all retained links I, a=b=5 beta e0, O=I and kappa=beta. Both pair signs have a unique nondegenerate maximizer u=v=I. Their maximal log actions are 11 beta and 9 beta. In local coordinates u=(sqrt(1-|x|²),x), v=(sqrt(1-|y|²),y), the negative Hessians divided by beta are three copies of

    Q_0=[[6,-1],[-1,6]], det Q_0=35,
    Q_1=[[4, 1],[ 1,4]], det Q_1=15.

Uniqueness for m=1 follows by first maximizing over u: sqrt(26-10 v0)+5 v0 is strictly increasing for -1<=v0<=1. For m=0 each upper bound is saturated only at I,I. Compact nondegenerate Laplace expansion gives

    Z_1/Z_0=(7/3)^(3/2) exp(-2 beta)[1+O(beta^-1)],
    b_pair=1-2(7/3)^(3/2)exp(-2 beta)[1+O(beta^-1)].      (3)

Thus actual joint integration of this adjacent pair does not erase the coherent exterior's local mark cost. This does not assert its frequency. For a global sheet the other marked plaquettes' scalar is still present and generally adds to the local cost.

## TS2.3 Infinite-tail certification usable at varying staple angles

For x>0 the positive Bessel series implies

    c_d(x)<= (x/2)^(d-1)/d! * exp[x²/(4(d+1))],
    0<c_d(x)<=1.

The second inequality follows because c_d I is the Fourier transform of a probability density. Therefore, after retaining d<=D, the absolute remainder of either full marked series is at most

    delta_D(kappa)= exp[kappa²/(4(D+2))]
       * (D+1)²(kappa/2)^D/(D+1)!
       /[1-kappa(D+2)/(2(D+1)²)],                       (4)

provided the denominator is positive. This tail is uniform in h1,h2,c, so it applies to all five-staple fields allowed by the original background. The ratio of consecutive dominating terms decreases beyond D+1. Exact rational bounds for exp and I_d yield a rigorous interval for each E and O, then O/E only when the retained lower bound for E minus delta_D is positive. A vanishing dipole moment of c under the outer law still need not cancel all d-even characters; TS3 attacks that remaining integration issue with the true class scalar kept.
