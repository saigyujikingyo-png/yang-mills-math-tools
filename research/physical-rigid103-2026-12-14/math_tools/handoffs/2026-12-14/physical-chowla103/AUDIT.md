# Audit of the scalar argument

The three earlier scalar notes survive the checks below. The argument in [chowla.tex](chowla.tex) uses the triangle from [MEAN](../physical-mean103/MEAN.md) and the odd polynomial from [SHARP](../physical-mean103/SHARP.md). It does not depend on [OPTIMAL](../physical-mean103/OPTIMAL.md). The earlier [CUBE](../physical-idemaudit103/CUBE.md) proceeds by a truncated convolution field and a projection error. No invariance of a truncated field is needed here.

## 1. Triangle sign and scale normalization

Use \(dx/(2\pi)\) on the circle and Lebesgue measure for the kernels on the line. The line kernel \(p_s(y)=e^{-|y|/s}/(2s)\) is applied to periodic lifts. If one uses circle convolution instead, its kernel is \(2\pi\) times the periodization of \(p_s\).

With \(K=-\min F\), \(g=K+F\), \(D=K(K-1)\), \(U=Q_sg\), \(W=Q_s^2g\) and \(B=sW'\), the unit-coefficient identity \(U*U=W+D\) follows by comparing the zero mode separately. For any bounded real odd \(\phi\), the cross term in the weighted triangle is
\[
 \iint (U\phi)(x)(U\phi)(y)U(-x-y)
   =-\langle U\phi,U*(U\phi)\rangle .
\]
The minus sign is due to reflecting one odd factor. The three square terms and six ordered cross terms therefore give the factor two. The same computation works whenever the integrals are finite, including all the tests used in the notes. It is enough to require \(\phi\in L^2\) at fixed scale.

The Cauchy–Schwarz argument uses the Fourier support of \(B\) only. Even in a small exact example the test \(U\phi\) has components outside \(E\). For \(r=s|m|\) the two energies in MEAN are \(1/6,1/12\) per mode, with scale measure \(ds/s\). Their sum \(1/4\) is the integral of \(r^2/(1+r^2)^3\). Forgetting the inverse multiplier on the tested Fourier coefficients changes this factor.

In the notation of MEAN, \(X_s=I_s-P_s-J_s/3\). The sign follows from
\(\int s(B^3)'/R=\int B^4/R^2\) when \(R=W+D\).
Since \(J_s\le I_s-P_s-X_s/2\), one gets \(X_s\ge4(I_s-P_s)/5\).
After integration \(X\le3I/4\) forces \(P\ge I/16\). The cutoff \(1/64\) then gives \(384\log2-63<204\). The scale inequality uses \(s\partial_s U=2(W-U)\), not a spatial derivative in place of the scale derivative.

## 2. Polynomial correction

With \(a=|B/R|\) and \(d=D/R\), SHARP requires
\[
 2(1-a)(1-2a)^2+(3+16a)d\ge\min(8d,1+4d).
\]
The difference is affine on each side of \(d=1/4\). For the middle endpoint its polynomial is \(12(a-1/4)^2+4a^2(1-2a)\), nonnegative on \(0\le a\le1/2\). For \(a\ge1/2\) the linear term \((3+16a)/4\) alone exceeds two. At \(d=1\) the difference is \(a(6+16a-8a^2)\ge0\). At zero only the first nonnegative term remains. This proves the inequality on the whole square. It yields the displayed earlier coefficient \((832\log2-201)/7<54\).

The alternative in the paper uses \(b=B/W\) and carries the full square \(\tau^2=(W/R)^2\) through integration by parts. For constant \(L=D\), the term from differentiating \(\tau^2\) has a favorable sign since \(B\Psi(b)\ge0\). This gives \(v(d)=(7d+d^2)/9\) without a piecewise polynomial comparison. The scale identity for the kernel of \(sQ_s^2\) improves the final threshold factor from \(1/2\) to \(2/5\).

Two details matter for variable coefficients. The derivative of \(L_+\) is \(\mathbf1_{\{L>0\}}\partial L\) almost everywhere. In the product integrated over all scales it is the derivative of the **unclipped** \(L\) that is orthogonal to \(B\) after rescaling the coefficients. The indicator remains inside the bounded scalar \(\kappa\). The cutoff identity uses \(W<tL\) with \(L\) signed, because \(W>0\).

## 3. What the optimum measures

For a nonnegative nonconstant \(g\in L^2(\mathbb T)\), the quantity in OPTIMAL is
\[
 \frac{\int (U/W) B^2}{\int B^2}
       =1-\frac13\frac{\int B^4/W^2}{\int B^2}.
\]
At a fixed scale, the periodized positive kernels are continuous, \(W\) has positive minimum and \(B\) is continuous. Thus \(|B|/W\) is uniformly less than one, and the endpoint regularity of the auxiliary function at \(1\) is immaterial.

For \(A(t)=t/(1+t)\), \(w(t)=(1+t)^2e^{-2t}\), let
\(C=\int w A^4/\int w A^2\), where both integrals run over \(t\ge0\). The tail defining \(\Psi(A(t))\) is nonnegative by the single sign change of \(A^4-CA^2\) and zero total integral. The differential equation
\[
 2a\Psi-(1-a)^2\Psi'=a^4-Ca^2
\]
implies \(\Psi'\ge0\) for \(a^2\le C\). For \(a^2>C\), the probability measure \((-w'(v))\,dv/w(t)\) on \(v\ge t\) averages the increasing function \(A(v)(A(v)^2-C)/2\). Its average is \(\Psi(a)\), at least \(a(a^2-C)/2\), proving the same sign. The equation gives \(\Psi'(0)=0\), so the odd extension is \(C^1\). Substitution into the spatial derivative proves the asserted lower bound.

To test sharpness, first approximate a point mass with probability-normalized Fejér kernels at **fixed** \(s\). Uniform convergence of the three convolved fields follows from continuity of the periodized kernels. Then send \(s\) to zero. After rescaling to \(|t|\le\pi/s\), the absolute contribution of the other periodic images is bounded by a constant times \((1+\pi/s)e^{-\pi/s}\), by summing a geometric series and its first moment. Even after multiplying by \(\sqrt{2\pi/s}\) this vanishes. Thus the squared tails of \(B\) are controlled, and \(B^4/W^2\le B^2\) controls the other integral. Their ratio tends to \(C\).

Writing \(I=\int_0^\infty e^{-2t}/(1+t)\,dt\) gives
\(\int_0^\infty e^{-2t}/(1+t)^2\,dt=1-2I\) and \(1-C/3=8I-2\).
The polynomial bracket in [check.py](check.py) uses exact long division and moments \(j!/2^{j+1}\). It gives
\(0.89062893510<1-C/3<0.89062893513\).
This is optimal over the stated nonnegative inputs and scales. The sharpness example has non-idempotent Fourier coefficients. It gives no extremal example for the cosine-depth constant.

## 4. Falsification tests

* **Positive input alone.** The order-\(M\) Fejér kernel \(M^{-1}|\sum_{j=0}^{M-1}e^{ijx}|^2\) has mean one and minimum zero. Subtract one. Then \(K=1\) and the nonzero Fourier energy is positive. Allowing arbitrary coefficients would make the proposed right side zero, and \(U*U=W+D\) fails.
* **Changing the ambient group.** On a cyclic group of order \(q\), \(g=q\mathbf1_{\{0\}}\) satisfies \(g*g=g\) in probability normalization. Its nonzero coefficients are all one, yet for \(F=g-1\) one has \(K=1\) and \(n=q-1\). A continuous circle is essential to the scale estimates.
* **Counting frequencies.** Positive integers give two exponential frequencies per cosine, and the grouped exponential sum is twice the cosine sum. Simultaneous occurrences of \(a\) and \(-a\) in a cosine list merge into one frequency of coefficient two. A zero frequency changes the mean. The theorem assumes distinct positive representatives.

## Audited source versions

These are the hashes at inspection. The self-contained calculations do not read those files at runtime.

| Input | SHA-256 |
|---|---|
| [MEAN](../physical-mean103/MEAN.md) | cc71adc32c7d4040ab6c22d87ce38a3e958b3e1d8fc8e82b563c4c9316ba7a69 |
| [SHARP](../physical-mean103/SHARP.md) | 157fb5949370a3d119af942891ff6256f85f22fefca2707aa04102d189dbfd24 |
| [OPTIMAL](../physical-mean103/OPTIMAL.md) | 8a74b56c5cca91442dfad479e6b10532c2a806042d2791b243746777bd8d2a7b |
| [CUBE](../physical-idemaudit103/CUBE.md) | 82c727511f7f27758f3f67b1f085f5c3cd8de9210506bd6967bbb839c39ba689 |
| [SOURCES](../physical-idemaudit103/SOURCES.md) | 8b3dca210c5216ca8259b97df47ee474630c0e4fed6cff7de09c2689520257b6 |
