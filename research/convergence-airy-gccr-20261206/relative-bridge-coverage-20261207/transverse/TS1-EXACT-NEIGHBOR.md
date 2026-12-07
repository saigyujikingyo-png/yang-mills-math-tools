# TS1 — A genuine transverse neighbour integrates to an odd Bessel potential

Base 46e71df7fa4911b84a6ff346eccd738662285e98. Status PROVED-DRAFT. No four-dimensional continuum conclusion.

## Trigger and reading

TS1-TRIGGER.json was written before the search. The attempted repair to HS3 was to erase one more direction-2 link next to the original private line, hoping the odd side field would disappear. The eleven incident faces invalidate independent-Haar replacement. After recording that obstacle, we read Stephenson, *Breaking of the adjoint string in 2+1 dimensions*, hep-lat/9902002v3, section 2, the paragraph and Eq. (12) on exact SU(2) multihit integration; crucially only links sharing no plaquette can be averaged independently. We also read DLMF 10.32.2 and 10.40.1. We transplant exact conditional integration, not the paper's 2+1-dimensional simulation conclusions.

## Original finite geometry and source scope

On a four-dimensional periodic hypercubic lattice with each period at least 3, make exactly two parallel direction-2 links private: u=U2(x), v=U2(x+e1). Their incident face union has eleven distinct faces: one shared 12 face, five other faces at u, five at v. Every other link R and all untouched labels are retained. Quaternion coordinates identify SU(2) with unit S3 and probability Haar.

For fixed R the original Wilson action on these eleven faces is exactly

    a(R)·u + b(R)·v + kappa u·O(R)v,

where kappa=beta, O is a left/right quaternion SO(4) map, and a,b are the sums of the other five beta-weighted staples. Thus |a|,|b|<=5 beta, without assuming their distribution. Constants from every other face are retained. This is an actual conditional subintegral; the eleven faces are not an independent plaquette model. Common sources measurable in R factor outside. An internal source W_R(u,v) must remain inside the integral; the formulas below apply to W=1, not automatically to arbitrary W.

The shared face can be marked separately as a local diagnostic, or chosen as one member of a complete global 12 twist sheet. In the latter case all remaining marked faces carry a retained label-dependent exterior factor C_m(R). A single-face flip alone is NOT the global magnetic twist. Coordinate rotation can identify another magnetic plane, but the prescribed source must be rotated too.

## TS1.1 Exact neighbour integration

Put Z4(r)=2 I1(r)/r for r>0 and Z4(0)=1. Probability Haar gives integral_S3 exp(h·v)dv=Z4(|h|). Therefore

    F(u;R)=int exp[a·u+b·v+kappa u·Ov]dv
          =exp(a·u) Z4(|b+kappa O^T u|).                 (1)

This is an exact noncentral positive side potential; its scalar is not divided out. The source-sensitive version is

    F_W(u)=F(u) E_{von-Mises-Fisher(b+kappa O^T u)} W_R(u,v).

The last factor is part of the original source law and cannot be discarded.

Let h=|b|. For G(u)=Z4(|b+kappa O^T u|), its exact antipodal defect is

    eta(G)=[Z4(kappa+h)-Z4(|kappa-h|)]
           /[Z4(kappa+h)+Z4(|kappa-h|)].                (2)

Proof: write c=(Ob/h)·u. The log likelihood ratio is log Z4(s_+(c))-log Z4(s_-(c)), with s_±²=kappa²+h²±2 kappa h c. Its derivative is kappa h[L(s_+)/s_+ + L(s_-)/s_-]>0 for kappa h>0, where L=Z4'/Z4>0. The expression extends continuously at zero. Thus its maximum is at c=1. Positivity of L follows directly by pairing opposite points in the Haar integral. Formula (2) follows.

Multiplication by exp(a·u) costs its actual odds. In particular

    artanh eta(F)<=|a| + 1/2 log[Z4(kappa+h)/Z4(|kappa-h|)]. (3)

It is equality if a is nonnegative parallel to Ob. This improves the crude 5 beta+beta norm bound while exposing, rather than removing, the field.

## TS1.2 Coherent actual Wilson exterior

Set every retained link to I and no other twists. Then O=I,a=b=5 beta e0. Hence

    artanh eta(F)=5 beta+1/2 log[Z4(6 beta)/Z4(4 beta)]
                =6 beta-(3/4)log(3/2)+O(beta^-1).

In particular eta(F)->1. Adding one genuine private neighbour does not make the surviving site center-even, even for W=1. This is a conditional boundary obstruction and makes NO claim that this coherent exterior is typical under the true common measure. The shared-face marked pair mass, rather than the pointwise survivor odds, must next be evaluated: this is the next TS2 attack.

The same decimation operation exists for U(1), with Z2(r)=I0(r); it is not a nonabelian phase discriminator. All representation modes are retained by the Haar formula. Exact finite rational checks of Z4 and the aligned odds are separate from high-beta asymptotic diagnostics.
