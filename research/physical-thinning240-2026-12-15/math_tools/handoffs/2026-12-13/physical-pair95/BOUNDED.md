# 只用普通两栏的一个有界判据

取 \(\ell=C\log R+O(1),\ \delta=1\)。只读普通圆两栏，
中心是 \(0,\ell\) 或 \(0,\ell+1\)，相对坐标不含位置标签。
一栏可取原真片，或 [COARSE3 §2](../physical-poweraudit94/COARSE3.md)
的第 \(m\) 层完整报告。还可以按 [MASK §1](MASK.md) 隐去两栏各自独立的中心翻转。
所有读数取同一种约定，均来自同一原方体及相应真实层核。
记两种两栏律为 \(P,Q\)，共同的单栏边缘为 \(\rho\)，
\(S=\rho\otimes\rho\) 仅把两栏独立配对。设
\[
 v=\operatorname{TV}(P,Q),\quad \theta=v/\log R,\qquad
   \mathcal B_R=v+1-\int P^{1-\theta}S^\theta .                     \tag{B1}
\]
积分按任意共同底测度取密度，\(v=0\) 时积分规定为一。
对 \(R\ge e^2\)，\(0\le\mathcal B_R\le2\)。判据只依赖两张两栏概率表。

**结论。** 在 [LOCAL](../physical-poweraudit94/LOCAL.md) 的原相、空间二矩与
正窗前提下，若读粗带则还用上面引用的粗化输入，有
\[
 \boxed{\qquad
      \liminf_{R\to\infty}\liminf_{N\to\infty}\mathcal B_R=0
           \quad\Longrightarrow\quad
             \Delta_\xi\ge3/(2C)\quad\text{对每个指定支撑相} .
        \qquad}                                                   \tag{B2}
\]
同样可把 (B1) 换成
\[
 \mathcal C_R=\inf_{a\ge0}
    \left[(1+a)v+\int(P-R^a S)_+\right].                            \tag{B3}
\]
零处的选项保证整体至多二。任意单个 \(a\) 都给上端，
不必完成一遍全局优化。
例如若 \(v\to0\)，且在 \(P\) 下
\((\log(dP/dS))_+/\log R\) 紧，则充分。更一般地，允许信息密度的主尺度
比 \(\log R\) 大，只要求乘 \(v/\log R\) 后在 \(P\) 概率下趋零。
不需要任何真转移核比、热迹比或全互信息的有限样本下界。

## 1　粗报告与真片间的方向

把选择的真片版本记为 \(P_X,Q_X,S_X\)，不管是否隐去中心翻转。
原片直接取 \(P_X=P,\ Q_X=Q\)。若读的是粗带，则存在同一个逐栏随机核 \(D\)，使
\[
 \begin{split}
 S_X&=(D\otimes D)S,\\
 \operatorname{TV}\big(P_X,(D\otimes D)P\big),\
 \operatorname{TV}\big(Q_X,(D\otimes D)Q\big)
 &\le \varepsilon_R=2\sum_{j>m}\sqrt{\eta_j/2}
                       =o(R^{-b})\quad(\text{每个固定 }b>0).
 \end{split}                                                       \tag{B4}
\]
\(D\) 只作为证明工具。对一栏，把 \(G=B_{j-1}\) 反向随机还原为
\(F=B_j\)，使用该栏单独的真实条件律。另一栏记为 \(Z\)。
真实 \((F,G,Z)\) 与 \(P(F\mid G)P(G,Z)\) 的相对熵是
\(I(F;Z\mid G)\le\eta_j\)，投影后总变差至多 \(\sqrt{\eta_j/2}\)。
两栏依次换，每层只与真实中间布局作比较。随机核收缩已有误差，
故可把单栏还原从 \(m\) 一直复合到 \(N\)。
单独的边缘每步精确，两个距离使用相同的条件核。
隐去翻转时按 [MASK §1](MASK.md) 先增给两栏掩码，使用原 (B9)。
误差速率来自 [TAIL §6](TAIL.md)。
这并未要求全体单栏历史组成 Markov 链。

设 \(A_h(U,V)=\int(U-e^h V)_+\)。由同核数据处理及第二参数的精确还原，
\[
 v_X\le v+2\varepsilon_R,\qquad
 A_h(P_X,S_X)\le A_h(P,S)+\varepsilon_R,\qquad
 A_h(Q_X,S_X)\le A_h(P,S)+v+\varepsilon_R .                        \tag{B5}
\]
因为独立配对项没有近似误差，这里没有 \(e^h\varepsilon_R\)。

## 2　只用一栏的边缘作试核

反设有更低正窗。没有隐去中心时令 \(k=d_0=1\)。
沿用 [MASK §2](MASK.md)，\(\bar F\) 为普通远票，
\(F^0\) 为投影远票，\(L^0=\log(F^0/(F^0)^\top)=w^0(z,y)-w^0(z,x)\)。
在普通远票下，两边的两片律是 \(P_X,Q_X\)。由 (M3)–(M5)，
有固定 \(\sigma,c>0\)，使充分大且充分细时
\[
 \bar F(L^0>h)\ge c,\quad h=\sigma\log R,\qquad
 E_{\bar F}(-L^0)_+\le1+\log k,\qquad
                        v\ge c'\log R/R .                         \tag{B6}
\]
末项使用 [NEAR §3](../physical-orderaudit94/NEAR.md) 的热迹界；
若在 (B3) 只取 \(0\le a\le R\)，证明该版本无需末项。

取 \(s=\ell/R,\ u=(\ell+1)/R\)。
写 \(\rho_X\) 为真片边缘密度，取
\(H(z,x)=\sqrt{\rho_X(z)\rho_X(x)}\)，故 \(S_X=H\odot H\)，
且 \(H\) 在每个 Schatten 指数下范数均为一。
令 \(U_s^0=K_\ell^0/Z_0(R)^s\)，置 \(Y_s=\log(U_s^0/H)\)，
\(u\) 同理。半圆比较 \(P_X\le k(U_s^0\odot U_{1-s}^0)\) 与 Hölder 给
\[
 E_{P_X}e^{-Y_s}\le k,\qquad
 E_{P_X}\frac{U_s^0\odot H}{P_X}\le1 .
\]
所以对 \(a\ge0\) 及 \(R\ge2\)，
\[
 \begin{split}
 P_X\{Y_s<-\log R\}&\le k/R,\\
 P_X\{Y_s>(a+2)\log R\}
 &\le 1/R+P_X\{\log(P_X/S_X)>(a+1)\log R\}\\
 &\le 1/R+\frac{A_{a\log R}(P_X,S_X)}{1-1/R}.
 \end{split}                                                       \tag{B7}
\]
第二行把 \(U_s^0/H\) 写成
\(((U_s^0\odot H)/P_X)(P_X/S_X)\)。对 \(Y_u,Q_X\) 同理。
令 \(c_0=(u-s)\log Z_0(R)\)，则 \(w^0-c_0=Y_u-Y_s\)。
将第二个坏事件由 \(Q_X\) 换回 \(P_X\) 只付 \(v_X\)。由 (B5) 得
\[
 P_X\{|w^0-c_0|>M\}\le
   C_k[R^{-1}+\varepsilon_R+v+A_{a\log R}(P,S)],\qquad
 M=2(a+2)\log R .                                                   \tag{B8}
\]
把 \(w^0\) 截在 \([c_0-M,c_0+M+h]\)，在普通远票下算两端之差。
若 \(L^0>h\) 且短臂读数不在坏事件内，差至少为 \(h\)。
负部由 (B6) 控制，故
\[
 h\,\bar F(L^0>h)\le
      (2M+h)v_X+h P_X\{|w^0-c_0|>M\}+1+\log k .
\]
结合 (B6)–(B8)，对每个 \(a\ge0\) 有统一下端
\[
  c_1\le (1+a)(v+2\varepsilon_R)+A_{a\log R}(P,S)
                             +O_k(1/\log R) .                     \tag{B9}
\]
因低窗下 \(v\ge c'\log R/R\)，误差 \(\varepsilon_R=o(v)\)。
所以 (B3) 有严格正下端。原格和粗带共同适用。

## 3　两个有界读数的关系

令 \(D=\log(P/S)\) 只在 \(P\) 下读取。置
\[
             W=E_P\min(1,\theta D_+) .
\]
对 \(D\ge0\) 使用
\((1-e^{-1})\min(1,x)\le1-e^{-x}\le\min(1,x)\)。
对 \(D<0\) 用 \(e^{-\theta D}-1\le\theta(e^{-D}-1)\) 和
\(E_P e^{-D}\le1\)。于是
\[
 (1-e^{-1})W-\theta\le 1-\int P^{1-\theta}S^\theta\le W .
\]
故 (B1) 趋零等价于 \(v+W\to0\)。
当 \(v>0,\ 0<W<1\)，在 (B3) 选 \(a=\sqrt W/v\)，得到
\(\mathcal C_R\le v+2\sqrt W\)。
因为 \(A_{a\log R}\le P(D>a\log R)\le\sqrt W\)。
若 \(W=0\) 则取 \(a=0\)，若 \(v=0\) 则由 \(P\ll S\) 送 \(a\to\infty\)。
反向对任意 \(a\) 有
\[
 W\le (a+1)v+P(D>(a+1)\log R)
       \le(a+1)v+\frac{A_{a\log R}(P,S)}{1-1/R}.
\]
这样 (B1)、(B3) 的趋零条件等价。极限时只需对实现原二重下极限的格列使用，
不把不同提取上的两个小量拼在一起。

## 4　怎样做有限样本的一侧上证

在真实粗带上，若能独立抽取顶层真根及末层之前的随机输入，
并能计算给定这些输入后的两栏末层噪声密度，就可估算 (B3) 的上端。
对 \(P,Q\) 分别取两种位置；对 \(S\) 把两栏取自两份独立真根。
记三种随机概率密度为 \(f,g,s_0\)，则 \(E f=P,\ E g=Q,\ E s_0=S\)。
在每种取样中，各栏隐藏的翻转也可以并入随机输入。
取 \(n\) 份独立同分布的三元组，记三个密度的样本均值为
\(P_n,Q_n,S_n\)。对任意事先固定的 \(a\ge0\) 定义
\[
 C_{n,a}=(1+a)\operatorname{TV}(P_n,Q_n)+
                   \int(P_n-R^a S_n)_+ .
\]
由联合凸性及随机删一根，
\[
 \mathcal C_R\le (1+a)v+A_{a\log R}(P,S)
             \le E C_{n,a},\qquad
 E C_{n,a}\downarrow (1+a)v+A_{a\log R}(P,S) .                     \tag{B10}
\]
收敛先固定盒、格与 \(a\)，用逐点大数律、概率密度的 \(L^1\) 收敛和有界性。
不能把 \(a\) 在同一批样本上直接取最小后再用 Jensen。

具体取一份随机样本组，再从 \(P_n\) 抽一份显示值 \(x\)，只算
\[
       (1+a)(1-Q_n(x)/P_n(x))_+
                +(1-R^a S_n(x)/P_n(x))_+ .
\]
这是 \([0,2+a]\) 内的随机数，均值为 \(E C_{n,a}\)。
若重复 \(m\) 组**独立**试验，以概率至少 \(1-\varepsilon\)，样本均值加
\((2+a)\sqrt{\log(1/\varepsilon)/(2m)}\) 上控 \(E C_{n,a}\)。
多个预选 \(a\) 可分配失败概率后同时用，或者独立选参再检验。
需要覆盖整族极限时，单盒上证还必须有相应的统一性证明。
这些步骤只给出费用方向和可实施条件，没有取得独立真根、
可靠的统一收敛速率或四维原族的实际小量。

## 5　有限位报告也能给上端

在 [SLAB](../physical-order95/SLAB.md) 及 [NOISE (23)](../physical-order95/NOISE.md)
的附加输入下，可先隐藏每栏的时间方向，按该页补完整带并采用其中的离散报告。
各栏的顶层空间中心标号也可按 [MASK](MASK.md) 独立隐藏。
时间方向在真片上无作用，(B4) 的每一项只须像对待中心翻转一样
先给定该栏反射位。补全带后可先投影回原栏。
未截断码按单栏的同一独立核可再生整个报告律。
设每栏超过预算的概率为 \(q\)，超长时只发送专用符号。
在证明中遇专用符号，按该栏**单独给定超长**的真实条件分布再生。
单栏边缘仍精确，两栏律至多改变 \(2q\) 的总变差。
所以 (B4) 只多收 \(2q\)，仍无须付 \(e^h q\)。
在 \(q\le C e^{-cr}\) 的版本，\(r\) 为该页弦数，(B2) 与 (B3)
对每栏 \(R^{3+o(1)}\) 位的有限字母报告直接成立。
证明用的超长条件分布无需交给检验。仅有 \(q=o(1)\) 时，
在 (B9) 中须保留 \((1+a)q\) 费用。

对这种报告，不依赖末层连续密度。可将第 4 节 \(f,g,s_0\) 换成
相应独立真实样本上的点质量，(B10) 仍成立。若两栏的联合字母表大小至多 \(D\)，
另由各格频数的二项方差与 Cauchy，
\(E\,\operatorname{TV}(P_n,P)\le\tfrac12\sqrt{D/n}\)，另外两表同理。
阈值这一项可以只付其平方根，
\[
 0\le E C_{n,a}-(1+a)v-A_{a\log R}(P,S)
       \le \tfrac12[\,2(1+a)+1+R^{a/2}\,]\sqrt{D/n}.
\]
确实先把 \(P_n\) 换回 \(P\)，付 \(E\operatorname{TV}(P_n,P)\)。
在每个字母上记 \(p=P_i,\ s=S_i,\ t=R^a,\ X=t\,{\rm Bin}(n,s)/n\)。
若 \(ts\le p\)，正部的期望偏差是 \(E(X-p)_+\)，随 \(s\) 递增；
若 \(ts\ge p\)，偏差是 \(E(p-X)_+\)，随 \(s\) 递减。
最大值在 \(s=p/t\)，至多 \(E|X-p|/2\le\sqrt{tp/n}/2\)。
逐项求和即得。此界只说明在有限表上确有可复核的抽样方向。
\(D\) 可随位数指数增长，独立根的生成和误差仍需另证。
