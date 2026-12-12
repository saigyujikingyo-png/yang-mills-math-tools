# 八份来源的使用边界与独立核对

固定稿专文的 Git 对象编号见 [upstream.json](upstream.json)。对八份工作共 37 个 Markdown 文件，以 GitHub 固定提交的 Git blob SHA-1 与同一工作区正文逐份对照。独立包不重复分发八库。哈希一致只说明读到相同文本。下表注明沿用部分和本轮新核的部分。

| 固定来源 | 本轮用途 |
|---|---|
| [entropy-innovation](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12/math_tools/handoffs/2026-12-12/entropy-innovation) | 沿用弱标记的条件方差和时间端点预算。没有从逐边球面谱界导出整群闭合。 |
| [entropy-posteriors](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/642680d13d0bc729c83a87b7f053ac72b79fdbed/research/entropy-posteriors-2026-12-12/math_tools/handoffs/2026-12-12/entropy-posteriors) | 先读的标签进入条件。零附近导数不能替代有限噪声区间。 |
| [temporal-tilt](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/ed01b0baa4f0f59ee65014c831713ccef650ee56/research/temporal-tilt-2026-12-12/math_tools/handoffs/2026-12-12/temporal-tilt) | 核和原路径费用的基准。多位置联合读数须保留原圆和按端片归一的分母。 |
| [entropy-forces](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/f006d4cbb377687b24a34f70720548eb6d775ec7/research/entropy-forces-2026-12-12/math_tools/handoffs/2026-12-12/entropy-forces) | 核对生成树前缀、四张片的相对熵方向、热核末端费用。 |
| [diagonal-entropy](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/78a024579fa3b490e34614b43f10fb0a7a569e7f/research/diagonal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/diagonal-entropy) | 整行的斜切几何。斜截面采用真实链接，普通迹分母保留。 |
| [row-momentum](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/d72a5580ae3df872cf0bd5697596c55e3fa62c4c/research/row-momentum-2026-12-12/math_tools/handoffs/2026-12-12/row-momentum) | 复核 MOMENTUM (4)–(7) 的方向次数、Nyquist 端点和插回。 |
| [stopped-tilt](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/040e7bc43ccec8fab89b14dc3cb10e3587952372/research/stopped-tilt-2026-12-12/math_tools/handoffs/2026-12-12/stopped-tilt) | 核对单端停用、双侧价格、真实路径的截断及预测分母。 |
| [gaussian-currents](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/d2de7b459e17442f17cd71121e577960bd600c3c/research/gaussian-currents-2026-12-12/math_tools/handoffs/2026-12-12/gaussian-currents) | 核对单切口平移、核范数、反射分母与时间真空单射。[FOLD](FOLD.md) 另证有限热圆双切口的单射及协方差余项。 |

## 1　前缀及两对短圆

一张空间片有 \(3L^3\) 条边。读 \(L^3-1\) 条树边可由本片站点规范作用把任意给定树值变为另一个，保持别片。它们的联合条件密度为积 Haar，余下 \(2L^3+1\) 条边在同一个已读树值下继续。不能一边固定树，一边把余边仍按边缘律独立重抽。

把四张片按 \(0,1,2,3\) 排列，以真实半弧核 \(K\) 组成
\(p\propto K_{01}^2K_{23}^2,\ q\propto K_{12}^2K_{30}^2\) 和
\(\rho\propto K_{01}K_{12}K_{23}K_{30}\)。前两者的归一为 \(Z(t)^2\)，后者为 \(Z(2t)\)。轮转交换 \(p,q\)，故
\[
 D(\rho\Vert p)=D(\rho\Vert q)=-\log\int\sqrt{pq}=S_2(t).
\]
逐根按链式法则拆 \(D(\rho\Vert p)\)，每次前缀按 \(\rho\) 加权。同一前缀下对两条件律的当前根右乘热核，用同一左导数作分部积分，生成元 \(\Delta\) 给负导数等于**一倍**条件力差平方。两边都需按各自完整条件律平均。时间 \(S\) 处热核有共同 \(\epsilon_G\) 份 Haar，剩余相对熵至多为原值的 \(1-\epsilon_G\)。于是
\(\epsilon_G S_2(t)\le J_n^{(4)}\le S_2(t)\)。
这里 \(J_n^{(4)}\) 是截断的条件力积分。[CIRCLE](CIRCLE.md) 的三圆 \(J_R\) 是另一种量。
[posterior.py](posterior.py) 枚举 48 张四片前缀次序和一个公共重置通道，只核相对熵及末端比较，没有模拟原群热核。

## 2　整行与本稿的差异

上游 MOMENTUM 取 \(z\) 为片内平移，在 \(s=R/2,z=0\) 附近的两方向 \((1,0),(1,1)\) 上分别作 Cauchy。只在这些方向各自的一段取同一个延拓。按上游真实斜切的几何上端 \(e^H\) 得 \(e^H n!(256/R)^n\)。以 \(Y,Z\) 分别移这两个坐标的基本轴，\(D_V=(V-I)/2\)，
\((D_{YZ}-D_Y)^{2n}=Y^{2n}D_Z^{2n}\)。
二项展开至少有 \(n\) 个同方向差分。剩下的有归一绝对行和一，因而总乘数至多 \(4^n\)。令 \(a\lceil1/(aP)\rceil=b,\ n=\lfloor RP/2^{17}\rfloor\)。在 \(P\le|p|\le2P,\ |p|\le\pi/a\) 中有 \(|\sin(bp/2)|\ge1/3\)，Nyquist 只计一次。取 \(n\ge1\) 得 \(4608nb/R\le18432/2^{17}<1/4\)。二进带合计给 \(8e^{H-RP/2^{17}}\)。插回 \(2d\) 取 \(\theta=d/(R/2-d)\)，给尾 \(8e^{4dH/R-dP/2^{16}}\)。从零对 \(e^{d|p|/2^{17}}\) 分层积分，连同总量一，得 \(9e^{4dH/R}\)。本稿 [MIRROR](MIRROR.md) 只需有限矩，先在半圈用另外两条轴的格点解析性抑制形状费。两种做法都没有直接把 \(\Gamma\) 用裸 \(J_R\) 付清。

## 3　依场停用

把 \(u=s/4,\ b=2\operatorname{artanh}|u|\)。用同一个延拓计算所有多阶偏导和带阶乘的极化 \(\Gamma(X,Y)\)，含同边重复。活跃端价格
\(c_0(d)=\frac12\log(1+2u^2d/(1-|u|)^2)\)，
超过 \(2b\) 后停用并在该半核付 \(b\)。阈值由
\((1+|u|)^4-(1-|u|)^4=8|u|(1+u^2)\) 给出。异侧交叉的导数项一正一负精确相消。只停一端时同侧可能多 \(e^b\)，所以不能免掉停用归一。每步两端真实收取 \(\min(c_0,2b)\)，相邻步的同一片有两份。闭圆同侧核逐点受普通核控制，Schatten 配对合法。整段的非线性指数只在两个末端转回线性，误差至多 \(\lambda s^2/45\)，不乘格步数。

再把全路径费用 \(D_\lambda\) 改成 \(\min(D_\lambda,1)\)，超预算事件的指数至多一，右边加其概率，故信息变分至多多付 \(\log2\)。给定两张新切片的进展要在初始反射平方下计原波逼近误差，不能把每个分量的路径范数另作分母。预测条件 (5) 的两项必须同时支付。[currents.py](currents.py) 检查 8400 组双端，包括同时停用、单独停用、符号不等与零。

## 4　高斯整表

对单切口读第一份高斯时，把第二份的 \(z\) 分别平移 \(\pm h(g)\)。同侧内积恰回原电核，异侧指数为 \(\sqrt{(1-\theta)\beta}(X-Y)\cdot h-\|h\|^2/2\)。每缝的 \(h\) 只读本缝，故能用整圈 Schatten。若矩阵控制满足 \(\sum_j H_j^*H_j\preceq I\) 逐输入成立，条件到原路径后仍有整表次高斯矩。只在平均上成立只给二次方差。

令 \(a_j=E\|C_j\|_*\)，用 \(H_j\) 为 \(C_j\) 的极因子乘 \(a_j/\|a\|_2\)。逐点范数至多这一系数，故对所有固定行同时合法。极分解给上游 NUCLEAR (13)，反射 Cauchy 给 (14)。COUNT (9) 用的是 \(Q_d-e^{-gd}Q_0\) 的**绝对**正阈值和固定宽度。违反逐坐标上端的个数至多 \(R^{\delta+Cg+o(1)}\)，按 \(M=R^{b-o(1)}\) 除后，可在 \(Cg<b-\delta\) 时忽略。源 \(Q_0\le1\) 在同一个真实反射上使用。计数中从 \(Q_d\) 推 \(Q_0\ge\epsilon^2\) 要用路径方差上端和 Cauchy，不能以为移动对径两片总使平方减小。

单切口的时间真空独立端点分解只适用于同盒时间真空。对真实有限圆，若额外读取第二个对跖切口，则 [FOLD (23)–(29)](FOLD.md) 证实相应的联合零空间和非线性费用，并给单读会漏掉一个方向的整数原例。该新试词时间直径随 \(R\) 增长，必须保留此项限制。

## 5　方法来源

主控第 59 至 61 轮使用的固定链接分别见 [STRIP](STRIP.md)、[PAIR](PAIR.md) 与 [CIRCLE](CIRCLE.md)。上次的 [replica-shift](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/787772e158853e8844ff168459b9160ea890a83b/research/replica-shift-2026-12-12) 给出形状费在抽象正核表上的障碍。高斯部分对照 Guo、Shamai、Verdú 的 [Gaussian 通道互信息导数](https://arxiv.org/abs/cs/0412108)。该文的导数是互信息，(28) 独立计算的是条件预测平方，两者系数和被积函数各自确定。本稿没有采用外部质量假设。
