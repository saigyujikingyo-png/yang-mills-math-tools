# 任意非负近似

沿用 [平滑三角式](MEAN.md) 的 \(F,n\)。对任意非负 \(u\in L^2(\mathbb T)\)，置
\(\mu=\int u,\ \sigma^2=\|u-F\|_2^2\)。则
\[
                 n\le(180625+360\mu)\sigma^2 .                              \tag{12}
\]
取 \(u=F_+\)，可在 [原负部矩界](../physical-cosineaudit103/PROOF.md) 代入
\(\mu=\|F_-\|_1,\ \sigma^2=\|F_-\|_2^2\)。
要求显式的纯三次界时用 [式 (6)](SHARP.md)。

## 1　把正半定部分留给原投影

反射平均不增加误差且保均值，故可设 \(u\) 偶。记
\(P f=F*f,\ b=u-F,\ S=\|u-\mu\|_2^2\)。
在 [角度变分母](HEAT.md) 的无底空间版本中作如下替换
\[
 G=u,\quad H_1=\big|(2P-I)b+2P(|b|)\big|,\quad J=3\sigma^2,\quad H=H_1+J.
\]
其中 \(H_1\) 表示把 \((2P-I)b+2P(|b|)\) 整体取绝对值。
有 \(\delta:=\|H_1\|_2\le3\sigma\)，因为 \(P\) 是正交投影，\(2P-I\) 等距。
写 \(U=Qu,\ W=Q^2u,\ L=Q^2H,\ R=W+L,\ Z=s\partial_x W,\ \phi=Z/R,\ A=U\phi\)。
取 \(u\not\equiv0\) 时 \(W>0\)，零输入的 (12) 直接成立。

这里 \(U\) 的 Fourier 系数可能有负号。三角展开仍给
\(2\langle A,U*A\rangle\le\int U\phi^2(U*U)\)。
以 \(|Qb|\le Q|b|\) 和 \(2|\phi(x)\phi(y)|\le \phi(x)^2+\phi(y)^2\) 得
\[
 2\langle A,(QF)*A\rangle
 \le \int U\phi^2[U*U+2U*(Q|b|)]\le\int U\phi^2 R=X_s .
\]
末步逐点先比较原输入
\[
 u*u+2u*|b|-u
  =(2P-I)b+2P(|b|)+b*b+2b*|b|\le H ,
\]
各二次余项用 Cauchy 再作用保正的 \(Q^2\)。
这一步把 \(U\) 留在正三角权中，供配方的正半定算子则为 \(QP\)。

## 2　误差与常数

取 \(T=P Q^{-1}Z,\ E=QP T-Z=(P-I)Z\)，于是 \(\langle T,E\rangle=0\)，
\(\iint E^2\le\sigma^2/6\)，因 \((I-P)u=(I-P)b\)。
沿用 [式 (8)](HEAT.md) 的 \(2A-T\) 配方得
\[
 2\int X_s\,ds/s\le\tfrac32 I_0+\tfrac86\sqrt S\,\sigma,\qquad I_0=S/6 .
\]
同页的 (9)、(10) 只要求两个非负输入与 \(J\) 为常数，用
\(\delta\le3\sigma,\ p=\mu J=3\mu\sigma^2\)。
先证非负三角多项式情形，再对 \(u\) 作 Fejér 逼近，由 \(L^2\) 收敛取限。
代入得
\[
   \frac S{54}\le\frac{38}5\sqrt S\,\sigma+
                     (104+\tfrac{10}3\mu)\sigma^2 .
\]
用 \(\sqrt n\le\sqrt S+\sigma\) 及配方，
\[
 \sqrt n\le \left[\frac{1031}5+
       \sqrt{(1026/5)^2+5616+180\mu}\right]\sigma .
\]
方括号在 \(\mu=0\) 小于 \(425\)，其平方对 \(\mu\) 的导数至多 \(360\)，因为
\(1031/5<\sqrt{(1026/5)^2+5616}\)。故 (12) 成立。
