# 从同一张片的读数到热态数

## 1　一张真实概率表

取已除首根的正转移 \(P\)，一步格距 \(a>0\)。在 Gauss 空间上记
\(H=-a^{-1}\log P,\ K(s)=\operatorname{Tr}e^{-sH}\)。
本节允许 \(P\) 为几份这种转移的张量积，此时 \(K\) 也应取积。
在紧群有限盒上使用概率 Haar 空间和逐点非负对称核。
量子态在 Gauss 空间内，乘法所用的函数均为实值且规范不变。
若有零特征值，在正谱处取对数，零方向在截断时一起去掉。

选任何非负单位向量 \(\Omega\)，记 \(\pi(dx)=\Omega(x)^2dx\)。
下列三种读法分别有用。

* \(\Omega\) 取有限盒的基态。
* 在双份空间，\(\Omega(x,y)=e^{-R H_1/2}(x,y)/\sqrt{K_1(R)}\)
  是原 \(R\) 圆的对径片表的逐项根，使用 \(P_1\otimes P_1\)。
* 在更多份空间，给定一个非负振幅，直接支付它的格上能量。
  这不要求某一份基态在扩盒后代表所有相。

给定同一张片表上的有限个读数 \(f_i\)，把 \(x\) 映入环境单位向量 \(v(x)\)。
在系统与环境的张量积取纯向量 \(\Phi(x)=\Omega(x)v(x)\)。记
\[
  \rho=\int |v(x)\rangle\langle v(x)|\,\pi(dx),\qquad
  \sigma(x,y)=\Omega(x)\Omega(y)\langle v(y),v(x)\rangle .
\]
它们的非零本征值相同。由两边的奇异值分解，熵
\(S=-\operatorname{Tr}\rho\log\rho=-\operatorname{Tr}\sigma\log\sigma\)。

对任意正数表 \(u_i\)，以下两类均满足
\[
 1-\operatorname{Re}\langle v(y),v(x)\rangle
       \le\frac12\sum_i u_i(f_i(x)-f_i(y))^2 .                    \tag{1}
\]

1. **两态。** \(v=\bigotimes_i(\cos(\sqrt{u_i} f_i),\sin(\sqrt{u_i} f_i))\)。
   用 \(1-\prod c_i\le\sum(1-c_i)\) 对 \(-1\le c_i\le1\)，以及余弦的二次界。
2. **相干态。** 每模振幅 \(z_i=\sqrt{u_i}f_i\)，取
   \(v(z)=e^{-|z|^2/2}(z^{\mathbf n}/\sqrt{\mathbf n!})_{\mathbf n\ge0}\)。
   内积是 \(\exp[-|z-z'|^2/2]\)。

设 \(\mathcal E_0=\langle\Omega,(1-P)\Omega\rangle/a\)，
\[
 D_i=\frac1{2a}\iint\Omega(x)P(x,y)\Omega(y)(f_i(x)-f_i(y))^2\,dxdy.
\]
由逐点非负性及 (1)，
\[
   \operatorname{Tr}\sigma(1-P)/a
                \le C=\mathcal E_0+\sum u_iD_i .                  \tag{2}
\]
各块可共用同一真场。这里没有假设读数独立，也没有把 \(H\) 当成最近邻矩阵。
基态时 \(D_i=\langle f_i\Omega,(1-P)f_i\Omega\rangle/a\)。
双份对径片取法中 \(\mathcal E_0\le 2\operatorname{Tr}(H_1 e^{-RH_1})/K_1(R)\)，
一般 \(D_i\) 中仍有一笔
\(-\langle f_i^2\Omega,(1-P)\Omega\rangle/a\)，不可在真空外漏掉。

## 2　按格上低能部分回传

取 \(0<\varepsilon<1\)，在 \(P\ge1-\varepsilon\) 上投影，丢失 \(\sigma\) 质量 \(p\)。
有 \(p\le aC/\varepsilon\)。令 \(M\) 为读数个数，
\(N=\sum_i u_i E_\pi f_i^2\)，记 \(h\) 为二元熵，
\(\mathfrak g(x)=(1+x)\log(1+x)-x\log x\)。若 \(p<1\) 则
\[
 (1-p)\log K(s)\ \ge\ S-h(p)-L(p)
                -s\frac{-\log(1-\varepsilon)}{\varepsilon}C,\qquad
 L(p)=
 \begin{cases}
    pM\log2 &\text{两态},\\
    pM\mathfrak g(N/(pM)) &\text{相干态}.
 \end{cases}                                                       \tag{3}
\]
\(p=0\) 时取连续值。确实，两块去相干只增大熵，保留块按态归一后用 Gibbs 变分，
其中 \(-\log P\le[-\log(1-\varepsilon)]\,(1-P)/\varepsilon\)。
丢弃块仍是纯化向量的一部分，其环境边缘未归一时被 \(\rho\) 支配。
相干态总数算子的原期望是 \(N\)，归一后至多 \(N/p\)。
与同均值的几何分布乘积比较即得熵费。这里的 \(K(s)\) 包括全部能级和重数。

因此每次在固定物理盒、固定 \(M,s\) 上，若 \(C,N\) 一致有界，
取 \(\varepsilon=\sqrt a\)（先固定物理单位）便有
\[
               \log K(s)\ \ge\ S-s C-o(1).                        \tag{4}
\]
这一步先细化再扩盒。若在一列格上直接使用 (3)，可按各自的实际 \(M,N,C,p\) 付费。
只用 \(1-P\le aH\) 会给错误的变分方向。

下页分别用[联合指数矩](FOCK.md)和[逐位置剩余方差](INNOVATION.md)下控同一个 \(S\)。
