# 单位平方范数的版本及两项回代

把 [PAIR](PAIR.md) 的奇核乘 \(\sqrt2\)，写 \(Lg=(\sqrt2 V_s)_{s>0}\)。对非负 \(g\) 有
\[
 \|Lg\|_2^2=\mathcal V(g),\qquad
 \int\min(g^2,|Lg|^2)\ge c\mathcal V(g),\qquad
 |\{|Lg|>u\}|\le W\bar g/u,\qquad
 c=1/35500,\quad W=57/10.                                         \tag{W5}
\]
前两式由 (W1) 得到。具体用支撑集系数 \(17500\)，取 \(G=\{|Lg|\le g\}\) 后，重叠系数的倒数可取 \((\sqrt{35000}+1)^2<35500\)。也可把第一个根号和外面的 1 提前按两个正交部分分别计费。

## 1　弱型和一个统一截断

只须处理 \(u>\bar g\)。在周期提升上令 \(F(x)=\int_0^x(g-u)\)，\(M(x)=\sup_{y\ge x}F(y)\)。\(F\) 每周期下降固定的正数，所以最大值可在前方一周期内取得。\(M\) 连续、非增，与 \(F\) 有相同周期增量。开集 \(\{F<M\}\) 是不交弧 \(I\) 之并，因为每段内 \(M\) 局部常数，不能覆盖全圆。各段两端 \(F=M\)，段内 \(g\) 的均值恰为 \(u\)。其外 \(g\le u\) 几乎处处，因为 \(F'(x)>0\) 的点必在开集内。

在各弧以 \(u\) 替换 \(g\) 得到 \(g_0\)，所以
\(\|g_0\|_2^2\le u\bar g\)。坏部 \(b_I=(g-u)1_I\)。实线向量核 \(k_s=\sqrt2\,\operatorname{sgn}\,q_s\) 在 \(x\ne0\) 处有
\[
 \|k'(x)\|_{L^2(ds/s)}=\frac{\sqrt3}{4|x|^2}.
\]
设 \(I=(-\ell/2,\ell/2)\)，长度用实角度。在 \(|x|\ge\ell\) 对 \(k(x-y)-k(x-z)\) 沿线段积分，再对 \(x\) 积分，得到上界
\[
 \frac{\sqrt3}4\,|D(y)-D(z)|,\qquad
 D(y)=\log\frac{\ell+y}{\ell-y}\quad (y,z\in I).
\]
把 \(y\) 按 \(g(y)\,dy\) 积分，\(z\) 按 \(I\) 上均匀概率平均，即给 \(b_I\) 作用。因 \(D(z)\) 对称，取值在 \([-\log3,\log3]\)，固定 \(y\) 时绝对差的均值至多 \(\log3\)，可对凸函数在两端检验。圆上用差核按周期像求和，概率归一后得到
\[
 \int_{\mathbb T\setminus 2I}|Lb_I|
       \le\frac{\sqrt3}{4}\log3\int_I g .
\]
若 \(2I\) 覆盖全圆，左侧为零。无穷多弧先取有限和，再用平方范数收敛。二倍弧并总概率至多 \(2\bar g/u\)，好部用阈值 \(2u/3\) 的二阶估计，坏部在其外用阈值 \(u/3\) 的一阶估计，总系数为
\(2+9/4+(3\sqrt3/4)\log3<57/10\)。证明只要求非负输入。

给 \(v=\mathcal V(g)>0,\ \mu=\bar g\)，对参数 \(D\ge1\) 令
\[
 A_0=Lg,\quad \tau=\frac{cv}{882 WD^2\mu},\quad
 A=A_0\,1_{\{|A_0|>\tau\}},\qquad
 b(D)=W\left[2+\log\frac{441D^2}{2c}\right].
\]
当 \(v=0\) 用零核。由层析，
\[
 \|A-A_0\|_2^2\le 2W\mu\tau=\frac{cv}{441D^2},\quad
 H:=\int\min(g^2,|A|^2)\ge\frac{440}{441}cv,\quad
 \int |A|\le b(D)\mu .                                             \tag{W6}
\]
末式取 \(a=v/(4W\mu)>\tau\)。阈值以下的矩形项 \(\tau|\{|A_0|>\tau\}|\) 至多 \(W\mu\)，中段积分至多 \(W\mu\log(a/\tau)\)，尾段用 \((x-a)_+\le x^2/(4a)\)，至多 \(W\mu\)。特别 \(b(1)<18W\)。

## 2　对称 Fourier 幂等式

采用 [CUBE (2)](../physical-idemaudit103/CUBE.md) 的三角不等式。设 \(E=-E\subset\mathbb Z\setminus\{0\}\) 有限非空，\(n=|E|\)，\(F=\sum_{m\in E} e^{imx}\)，\(K=-\min F\)，\(g=K+F\)。此时 \(v=n,\mu=K\ge1\)。卷积核 \(R=g\) 满足 \(R^2-R=K(K-1)\)，在均值零空间是正交投影。取 (W6) 中 \(D=1\)。\(A,A_0\) 均为奇卷积，\(RA_0=A_0\)，故 \(\|(I-R)A\|_2\le\|A-A_0\|_2\)。由三角不等式
\[
 H\le2\sqrt H\,\sqrt{cn}/21+2 b(1)K^2(K-1).
\]
左移根号项，其余至少为 \(9cn/10\)，因为 \(h\mapsto h-2\sqrt h/21\) 在 \(h\ge440/441\) 上递增，且 \(440/441-2/21>9/10\)。因此
\[
 \boxed{\quad n\le 8\,094\,000\,K^2(K-1).\quad}                       \tag{W7}
\]
对任意 \(N\) 个互异正整数 \(m_j\) 取正、负两组，\(n=2N\)，故
\[
 -\min_x\sum_{j=1}^N\cos(m_j x)>\frac{N^{1/3}}{320}.
\]
仍为三次界。没有对一般权重、多重集或有限循环群断言 (W7)。

## 3　非零整数平移动量

采用 [WILSON §1、§3](../physical-idemaudit103/WILSON.md) 原样的有限群辅助圆、谱假设及两层原极限。记 \(K(t)\) 为普通归一热迹，\(M(t)\) 为至少一个真整动量非零的子迹，\(\lambda_j=\eta e^{-tw_j/2}\)，\(t,\eta>0\)。有
\[
 \boxed{\quad M(t)\le 5\,100\,000\,000
          \sum_j e^{-tw_j}(1-\lambda_j)^2 .\quad}                    \tag{W8}
\]
取 \(\eta=K(3t/2)/K(2t)\) 则求和等于 \(K(t)-K(3t/2)^2/K(2t)\)。此外任取 \(B\ge2\)，有
\[
 \boxed{\quad
 M(t)\le\frac5{c^2}\sum_{\lambda_j\le B} e^{-tw_j}(1-\lambda_j)^2
     +\frac{40b(B-1)}{9c}\sum_{\lambda_j>B}
        \frac{(\lambda_j-1)(\eta+\lambda_j)}{\eta}.
 \quad}                                                            \tag{W9}
\]
这两式均保留全部真空重数，对三轴合起来只付一次常数。

具体地，在辅助圆上记 \(R\) 为非负对称的增广核，\(S\) 为所有非零角频率块的 Hilbert–Schmidt 范数平方和，\(\delta=\|R^2-R\|_2\)。用 (W5) 施于各角截面，不截断时有 \(\|A_0\|_2^2=S,\ \|(I-R)A_0\|_2\le\delta,\ H\ge cS\)。三角给 \(H\le2(\sqrt H+\sqrt S)\delta\)，于是
\(S\le4(c^{-1}+c^{-1/2})^2\delta^2\)，系数小于 (W8) 所列值。

为证 (W9)，在各角截面作 (W6)，取 \(D=B-1\)。令 \(\delta_L^2=\sum_{\lambda\le B}\lambda^2(1-\lambda)^2\) 取辅助圆上的低谱和，\(P_L\) 为其投影。由 \(R\ge0\) 的算子谱及 \(B\ge2\)，有 \(\|P_L(I-R)\|_{\rm op}\le D\)，故
\[
 \|P_L(I-R)A\|_2\le\delta_L+\sqrt{cS}/21 .
\]
又 \(\overline{|A|}\le b(D)\overline R\)，上横线只取角平均。照 [原高谱逐根估计](../physical-idemaudit103/WILSON.md)，用 (2) 中 \(X=RZ\) 逐点满足 \(|X|\le R\)，以及 \(0\le Y=2A\cdot Z-R|Z|^2\le2|A|\)。对高谱实单位本征函数 \(h\) 有
\(\|P_h X\|_2\le\eta,\ \|P_h A\|_2\le b(D)\eta,\ |\langle P_h,Y\rangle|\le2b(D)\eta\)，因为绝对值核各角块的模由零角块控制。于是带符号三角给
\[
 H\le 2\sqrt H\,\sqrt{cS}/21+2(\sqrt H+\sqrt S)\delta_L
        +2b(D)\eta\sum_{\lambda>B}(\lambda-1)(\eta+\lambda).
\]
若 \(S>0\)，右边除以 \(H\) 后各项均随 \(H\) 非增，故可以直接用 \(H\ge(440/441)cS\) 替换，再乘回该下端。得到
\[
 \tfrac9{10} cS
 \le 2(1+\sqrt c)\sqrt S\,\delta_L
      +2b(D)\eta\sum_{\lambda>B}(\lambda-1)(\eta+\lambda).
\]
用 \(2(1+\sqrt c)\sqrt S\,\delta_L\le(9/20)cS+20(1+\sqrt c)^2\delta_L^2/(9c)\)，并用 \(400(1+\sqrt c)^2/81<5\)，即得 (W9) 的辅助圆版本。\(S=0\) 无需除法。

固定方向和 Fejér 阶数、有限群阶数后按原两层取极限，再送有限群阶数、Fejér 阶数以及方向 \(d=(1,k,k^2)\) 中的正整数 \(k\) 依次趋于无穷。截止值先避开极限谱再从上方逼近，最后除以 \(\eta^2\)。这是原稿同一极限论证，未把离散平移直接延拓成连续群。(W8)、(W9) 均是同一空间的条件上端，不能单独推出跨空间初值或真实质量隙。
