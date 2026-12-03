# 场刷新在条件阶数两端的限制

## 1. 同一投影态和分母

沿用[原 Wilson 整墙估计](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/aee356b939485cf36a1d60bc237af47492b94274/research/propagated-inner-arms-2026-12-03/scalar/shear_wall_screening.md)。在有限周期空间、无限时间、各向同性 SU(2) Wilson 真空中，\(P\) 是自伴正收缩，\(f=P^dz,\ h=4da,\ d\ge1,\ N=\|z\|^2>0\)。例如可取 \(T=P^{4d}\)、\(w=(I-T)v\)、\(z=(I-\Pi_w)T^jv\)。不需要对 \(j\) 或 \(N^{-1}\) 给上界。整墙 \(\mathcal W\) 固定所有时间链接和未选空间列，每个空间面至多有一条选中边。

给定墙，各列彼此独立，各自为随时间变化的一维马尔可夫链。将 \(f(X_t)\) 按这一时刻的条件乘积律分解为 \(f_{t,I}\)，\(I\) 是各坐标中中心化的那一组列。记
\[
 B_{\ge K}=E\sum_{|I|\ge K}\|f_{0,I}\|_{\mathcal W}^2,\quad B=B_{\ge1}.
\]
对整组列共用方向 \(\sigma=\pm1\)，按[中间磁场的两步交比](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a7a1d9a86a3611207297e8a62792cb82b496a189/research/propagated-inner-arms-2026-12-03/scalar/shear_column_field.md)取
\(\alpha_e=1-q(\beta|H^{sp}_{e,\sigma}|)\)，\(a_*=1-q(4\beta)\)，
\(w_I=1-\prod_{e\in I}(1-\alpha_e)\)。记
\[
 D_{\ge K}=E\sum_{|I|\ge K}w_I\|f_{0,I}\|_{\mathcal W}^2,\quad D=D_{\ge1},\qquad
 [F]=2d F/N .
\]
括号内 \(F\) 为未归一的方差或分量和。特别 \(0\le[D]\le 2/e\)，因为 \(D(f)\le\langle f,(I-P^2)f\rangle\)，而 \(2d x^d(1-x)\) 在 \(0\le x\le1\) 上最大为 \(2(d/(d+1))^{d+1}\)。此处的 \(D\) 不包括时间余项。

## 2. 交替时间权给出的上端

**命题 A。** 取 \(r=\tanh\beta\)。对任意有限相容体积、任意 \(\beta>0\)、任意平方可积的同一截面态 \(f\)，
\[
 \boxed{\quad
 E\sum_{I\ne\emptyset}\frac{1-r^{|I|}}{1+r^{|I|}}\|f_{0,I}\|_{\mathcal W}^2
 \ \le\ \langle f,(I-P)(I+P)^{-1}f\rangle .\quad}                 \tag{A}
\]
该式不使用热纯度、坏段概率或格族渐近假设。

**一步通道。** 给定整墙后，相邻两点的联合核除两端权外为
\(\exp(\beta x\cdot U y)\)，其中 \(U\) 为正交输运。四点对数交比至多 \(4\beta\)。由[正核的交比收缩](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/71e6c195e5b9b69e5241a0983438ddfb4f1ddecd/research/propagated-inner-arms-2026-12-03/scalar/shear_two_arm_retention.md)，两向条件期望的振幅系数至多 \(r\)。两向复合在中心化空间的 \(L^2\) 范数至多 \(r^2\)。具体地，对中心化有界 \(g\)，将正自伴复合 \(K^*K\) 迭代 \(m\) 次后的振幅至多 \(r^{2m}\operatorname{osc} g\)，均值仍为零。由谱定理再用有界函数稠密性即可。不同时间片的条件分布可不同。

**时间 Gram 下界。** 固定墙和 \(I\)，在 \(n\) 个时刻的条件分量空间直和上，用 \(R\) 表示严格上移一格的分块矩阵。上邻块为从下一片到当前片的条件期望限制在 \(I\) 上。独立列张量化给 \(\|R\|\le t=r^{|I|}\)。条件马尔可夫性给跨时刻的块恰是这些通道的有序乘积。不同 \(I\) 之间的跨时刻配对为零，因为总有一根列仅在一侧中心化。因此同一 \(I\) 的整组 Gram 算子满足
\[
 G=I+\sum_{j=1}^{n-1}\big(R^j+(R^*)^j\big),\qquad
 (I-R^*)G(I-R)=I-R^*R .
\]
令 \(h=(I-R)v\)。则
\[
 \langle h,Gh\rangle=\|v\|^2-\|Rv\|^2\ge
 (1-t^2)\|v\|^2\ge\frac{1-t}{1+t}\|h\|^2.
\]
这个推导无需各通道可交换，亦无需假设给定墙后的链平稳。

**回到真空。** 取 \(h_j=(-1)^j f_{j,I}\)，对所有非空集求和。墙均值分量留下非负平方。除以 \(n\) 并对墙平均，原真空的平稳性使左侧被下控于 (A) 左端。对偶数 \(n\)，原真空下交替时间和的平方均值除以 \(n\) 对应谱乘子
\[
 \frac1n\sum_{i,j=0}^{n-1}(-1)^{i+j}\lambda^{|i-j|}
 =\frac{1-\lambda}{1+\lambda}
  +\frac{2\lambda(1-\lambda^n)}{n(1+\lambda)^2}.
\]
第二项在 \([0,1]\) 上介于零和 \(1/(2n)\) 之间。先对每个固定格子取 \(n\to\infty\) 得 (A)。这一步包含真空原子。若只给有限热圆，不能直接套用此真空极限。

在只给一步相关上界的抽象类内，独立的平稳二态符号列、一步相关恰为 \(r\)，取 \(k\) 列的乘积作为 \(f\)，则 \(\lambda=r^k\)，(A) 取等。此例只核对通道常数。

**上尾推论。** 以 \(f=P^dz\) 代入，得
\[
 [D_{\ge K}]\le [B_{\ge K}]\le
 C_d\frac{1+r^K}{1-r^K},\qquad
 C_d=\max_{0\le x\le1}2d\,x^{2d}\frac{1-x}{1+x}\le\frac1{2e}.
 \tag{B}
\]
令 \(x=e^{-u}\)，用 \(\tanh(u/2)\le u/2\) 即得。\(d=1\) 的最大点为 \((\sqrt5-1)/2\)，\(C_1=5\sqrt5-11\)。当 \(K=\lceil e^{2\beta}\rceil\)，
\(r^K=\exp(-2K\,\operatorname{arctanh}(e^{-2\beta}))\le e^{-2}\)。于是
\[
 \boxed{\quad [D_{\ge\lceil e^{2\beta}\rceil}]
   \le \frac{\coth 1}{2e}<.241519343534<\frac14 .\quad}           \tag{C}
\]
允许空上尾。两档的更早排除点见下表。第一整数仅指相应显示公式首次低于四分之一。

| \(\beta\) | \(d=1\) 首个 \(K\) | 上端 | 使用 \(1/(2e)\) 的全 \(d\) 首个 \(K\) | 上端 |
|---|---:|---:|---:|---:|
| 2.299188 | 91 | .249049959801 | 94 | .249184347600 |
| 2.510363 | 138 | .249949699102 | 143 | .249595206366 |

数值使用有理指数级数余项及平方根外包，逐一核对前一整数。原 \(4^3\) 单方向奇偶色只有 32 列，\(6^3\) 有 108 列。第一档 \(d=1\) 在大盒约束第 91 至第 108 阶的**合计**。不把此上端移作全部 \(D\) 的上端。

## 3. 对固定物理格族消去低阶估计中的对数

本节限于[整墙估计第三、四节](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/aee356b939485cf36a1d60bc237af47492b94274/research/propagated-inner-arms-2026-12-03/scalar/shear_wall_screening.md)的格族。空间周期为偶数且至少四，列数 \(V_c=O(a^{-A})\)，\(\beta/\log(1/a)\to c>0\)，固定 \(h=4da>0\)。常数可依赖格族。原估计已给
\([B]=O_h(1+\log\beta)\)。下文只对高阶分量把这个上端改成常数量级。

**固定窗口。** 沿用原证明的好窗和帽，\(\xi=10^{-3}, s_0=\xi^2/2\)，窗口改取 \(b=16\) 个时间键。好窗的内层四钉相对所选单位钉 \(n_i\) 有 \(|h_i-4n_i|\le6\xi\)，相邻轴距至多 \(3\xi\)。其受限桥用[凸域 Neumann 方差不等式](https://arxiv.org/pdf/1310.2526)控制单邻点影响 \(10/21\)，首内点距离至多 \(\pi(3/4)^{b-1}\)。这里沿用到对数交比的这一步，毋须把交比降到常数。帽外代价
\(\epsilon_b=(b-1)v_{.02}^{-1} e^{-\beta/100}\) 最终至多 \(1/8\)，\(v_t=(t-\sin(2t)/2)/\pi\)。故
\[
 \Delta_b\le \pi^2\beta(3/4)^{15}-2\log(1-\epsilon_b)
 \le \pi^2\beta(3/4)^{15}+2/7 \le\beta/4
\]
对充分大的 \(\beta\) 成立。一步窗段相关至多 \(q=\tanh(\beta/16)\)，有 \(1-q\ge e^{-\beta/8}\)。

取固定整数 \(M>8(A+2)/(s_0 c)\)，\(s=16M\)。坏事件 \(E\) 是至少一条所选列在这 \(M\) 个窗内没有一个好窗。引用同一原棋盘估计和反射平铺的算子界
\[
 \|K_E\|\le p_E\le \min(1,V_c(8b p_\beta)^M),\qquad
 p_\beta=\min(1,v_{\sqrt{s_0/384}}^{-4}e^{-s_0\beta/8}).
\]
因此 \(p_E=o(a^2)\)。原棋盘论证只要求按不交时间键区间指定坏胞元，窗口长度可固定。这里不假设不同窗独立。常数非常大，不能将渐近结果作为生产点上的数值上端。

**分量耦合。** 好段中每列至少经过一个好窗，位置允许不同。其余时间段的条件期望为收缩。跨整段时，第 \(I\) 项的相关至多 \(q^{|I|}\)。取 \(K_0=\lceil e^{\beta/4}\rceil\)，则 \(\rho=q^{K_0}\le\exp(-e^{\beta/8})\)。在好段，对两端条件差平方的一半，只保留 \(|I|\ge K_0\) 的分量，得到两端该部分方差平均的 \(1-\rho\) 倍。坏段保留两端原平方，它们覆盖这部分方差，**只扣原函数的交叉**，由 \(\|K_E\|\) 上控。平稳性给
\[
 (1-\rho)B_{\ge K_0}\le\langle f,(I-P^s)f\rangle+p_E\|f\|^2,
 \qquad
 [B_{\ge K_0}]\le C_H:=\frac{s/e+2d p_E}{1-\rho}=O(1).       \tag{D}
\]
没有用小概率直接乘集中态的端点平方。此处 \(s/e\) 来自 \(2d e^{-2du}(1-e^{-su})\le s/e\)。

**场率。** 由[原交比的单调性](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/a7a1d9a86a3611207297e8a62792cb82b496a189/research/propagated-inner-arms-2026-12-03/scalar/shear_column_field.md)，最强刷新率出现于外场 \(4\beta\)。在其一维极值中令 \(t=\sqrt{20-16p}\)。指数差 \(t-(4-2p)=1/2-(t-4)^2/8\)。两侧参数均远离零，用[修正 Bessel 渐近](https://dlmf.nist.gov/10.40)的均匀首项，极大点趋于 \(p=1/4\)。在该点取值给下界，极大点前因子趋于同一值且指数差至多 \(1/2\)，给出
\[
 a_*=1-q(4\beta)\sim 2(8/7)^{3/2}e^{-\beta/2}.
\]

由 \(w_I\le |I|a_*\)，先在 \(K_0\) 截开，得对任何整数 \(J\ge1\)
\[
 [D_{\le J}]\le a_* K_0[B]+a_* J [B_{\ge K_0}]
 \le O_h\!\left((1+\log\beta)e^{-\beta/4}+J e^{-\beta/2}\right).
 \tag{E}
\]
故 \(J=o(e^{\beta/2})\) 时这部分消失。式 (E) 对所有同一格族的传播阶和非零投影余项一致，改进了原式 (7) 的可排除范围。

## 4. 必须保留的中间范围

在上述格族上，若某序列满足 \(\liminf[D]\ge1/4\)，对任意 \(J=o(e^{\beta/2})\)，
\[
 \liminf\left[D_{J<|I|<\lceil e^{2\beta}\rceil}\right]\ge
 \frac14-\frac{\coth1}{2e}>.008480656466 .
\]
也可取 \(J=\lfloor\epsilon e^{\beta/2}\rfloor\)，右边另扣 \(2(8/7)^{3/2}\epsilon\limsup C_H\)。这项必要条件针对场刷新**单独**承担四分之一。加入时间余项后，目标中分配给 \(D\) 的门槛须先相应下降。对固定正目标低于 .241519343534 的情形，不能直接声称该中间范围有正下端。

两端估计都使用实际 \(P^dz\) 与原 \(N\)。它们既不证明这一中间范围有足够质量，也不排除它。
