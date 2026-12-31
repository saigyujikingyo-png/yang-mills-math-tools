# 第 103 轮独立复核　长轴半移与严格初值

沿用 [第 100 轮 BRIDGE](../physical-roofaudit100/BRIDGE.md) 的原运行、相容提取、普通热谱、压力、半平移及支撑相前提，另用 [第 102 轮四轴证书](../physical-affine102/PROOF.md)。下文是条件定理，未测量实际 Wilson 读数。对所核 [PURITY (8)–(13)](../physical-rigid103/PURITY.md) 的两行换轴、纯度比较和整数门槛均未发现错误。这里增加三种删去独立 \(J_n\) 条件的读法。

固定 \(u_n=2^nu_0,\ u_0>0\)，空间 \(u_n(4,8,32)\)，时间 \(tu_n\)。保留全部 Gauss 根、重数和中心扇区。在同一张第二层表记
\[
 \begin{gathered}
 Z_n(t)=e^{ta_n}K_n(t),\qquad K_n(t)=\sum_i e^{-tw_{ni}},\quad
 0=w_{n1}\le w_{n2}\le\cdots,\\
 L_n(t)=K_n(t)^2/K_n(2t),\qquad
 r_n(t)= Z_n^{\rm long}(t)/ Z_n(t)=1-2\Pr_t\{m_3\ {\rm odd}\}\in[0,1],\\
 X_n=L_n(1),\qquad Y_n=L_n(16),\qquad y_n=\log X_n,\qquad
 S_n=X_{n+1}-Y_n,\qquad P_n=r_{n+1}(1)^2 r_n(32).
 \end{gathered}                                                     \tag{1}
\]
\(Z\) 只减同一裸作用的全无限体积项。上标指时间闭合时沿长度为 \(32u_n\) 的第三轴平移一半。以下任一条均给 [BRIDGE §3](../physical-roofaudit100/BRIDGE.md) 的严格初值、所有指定支撑相的共同正隙及原盒次立方热上端。

* **主判据只读短圆一份对径两片。** 沿第三轴半移其中一片，\(\rho_n=r_n(1)\) 是原律和移动后联合律的亲和度。任选一个固定起点 \(n_0\)，令 \(W_N=\prod_{n_0\le i<N}\rho_i\)。加用同轮 [TRIANGLE (T10)](../physical-flataudit103/TRIANGLE.md) 的保正和整数动量输入，则
  \[
    \boxed{\quad \sum_{N\ge n_0}\frac{W_N^{14/15}}{1+\log(1/W_N)}=\infty
             \quad\Longrightarrow\quad \inf_\xi\Delta_\xi>0 .\quad}
  \]
  其中零乘积项取零。特别地，存在 \(c>0\) 使最终 \(W_N\ge cN^{-15/14}\) 即足够，也可将 \(W_N\) 换成共同公平位的两倍最优误判率。允许稀疏的大亏量，不另读热秩、长圆或两圆间的 \(J_n\)。证明见 [ONE (22)–(28)](ONE.md) 和 [LOCAL (29)–(31)](LOCAL.md)。
* **两圆，只读长轴半移。** 从任一固定起点 \(n_0\) 计，\(R_N=\prod_{n_0\le i<N}P_i\)。充分条件为
  \[
      \boxed{\quad \sum_{N\ge n_0}\frac{R_N}{1+\log(1/R_N)}=\infty .\quad}       \tag{2}
  \]
  零乘积对应项取零。特别地，若最终 \(R_N\ge c/N\) 且 \(c>0\)，则足够。不用读出热秩或 \(J_n\)。见 [SERIES](SERIES.md)。这条独立推导不依赖 TRIANGLE。
* **一只短圆，不作累加。** 下列条件各自足够
  \[
   \boxed{\quad
   \limsup_n X_n(1-r_n(1))<2^{-194},
   \qquad\text{或}\qquad
   \limsup_n S_n<2^{-192}.
   \quad}                                                            \tag{3}
  \]
  也可用 \(\limsup_n X_{n+1}(1-P_n)<2^{-192}\)。常数只是有理估计的保守下端。真正用到的是尺度间绝对精度，未预设任何热秩上端。见 [SMALL](SMALL.md) 和 [GRID](GRID.md)。尚未把无 \(J_n\) 的常数提高至 PURITY 的 \(0.917\)。

## 1　原两片如何读数

使用 [第 102 轮 §2](../physical-affine102/README.md) 的短圆完整对径两片逐点根核 \(A\)，长圆相应的根核 \(D=A^{32}/\sqrt{\operatorname{Tr}A^{64}}\)。有限格上用同一偶底长和共同原转移。记 \(U\) 为沿第三轴半移的保测作用，\(\operatorname{Tr}A^2=\operatorname{Tr}D^2=1\)。有
\[
 \begin{split}
 X&=(\operatorname{Tr}A^4)^{-1},\qquad
 Y=(\operatorname{Tr} A^{32})^2/\operatorname{Tr}A^{64},\\
 r(1)&=\operatorname{Tr}(UA^2),\qquad
 r(32)=\operatorname{Tr}(UD^2)=\operatorname{Tr}(UA^{64})/\operatorname{Tr}A^{64}.
 \end{split}                                                       \tag{4}
\]
各 \(r\) 即对应两片联合律和只平移其中一片后的联合律的亲和度，因为根核为非负对称核。故 (2) 可用每尺度两圆分别与自身半移比较。(3) 第一项只用原短圆根核的二、四次读数。先在有限格完成计算，固定任意有限前缀后按原两层限序取极限，最后才令尺度或前缀增长。不可先粗化两片再照搬亲和度上端。

## 2　两步换轴的独立核对

按 [原格半缝](../../2026-12-13/physical-shear86/SEAM.md)，在有向对 \((T;X)\) 上置缝的周期基是 \((T,X/2),(0,X)\)。用第一列和第二列的整数线性组合 \((1,0),(2,-1)\) 得 \((T,X/2),(2T,0)\)，行列式为 \(-1\)。交换坐标后相当于 \((X/2;2T)\) 的半缝。只对无缝的普通盒作额外置换。单位为 \(u_n\)，保持最后两轴不变，
\[
\begin{array}{c|c|c|c}
 \text{左边带缝读数}&(T;X\mid Y,Z)&(X/2;2T\mid Y,Z)&\text{右边去缝上端}\\ \hline
 Z_{n+1}(1) r_{n+1}(1)&(2;64\mid8,16)&(32;4\mid8,16)&Z_n(16)\\
 Z_n(32) r_n(32)&(32;32\mid4,8)&(16;64\mid4,8)&Z_{n+1}(2)
\end{array}
\]
在第一行把右端时间 32 与空间 16 交换，在第二行把右端时间 16 与空间 4 交换。两式分别对齐体积。第一式平方，再用第二式，给出
\[
             X_{n+1}P_n\le Y_n,\qquad
             S_n\le X_{n+1}(1-P_n).                                 \tag{5}
\]
不曾将各自首指数从单行不等式中逐盒删去。零缝比也适用。

## 3　只用短圆去掉长圆

写 \(H_n=X_n(1-r_n(1))\)。对固定尺度省略下标，令 \(W(t)\) 为第三轴奇标记的首根归一热权和，\(c=K(1)/K(2)\ge1\)。有 \(H=2cW(1)\)。实谱的非零整数标记与其相反标记等能成对，故
\(W(32)\le W(1)^{32}/2^{31}\)。
由 \(\log K\) 凸，\(K(1)/K(32)\le c^{31}\)。两式合给
\[
   X(1-r(32))=H\,\frac{W(32)}{W(1)}\frac{K(1)}{K(32)}
       \le H(H/4)^{31}=:g(H).                                      \tag{6}
\]
若 \(W(1)=0\)，两端均为零。于是 \(g(H_n)<1\) 时，利用 \(1\le Y_n\le X_n\) 和 (5)，有
\[
 \begin{split}
 S_n&\le X_{n+1}(1-r_{n+1}(1)^2)
      +X_{n+1}r_{n+1}(1)^2(1-r_n(32))\\
    &\le 2H_{n+1}+g(H_n)/(1-g(H_n)).
 \end{split}                                                       \tag{7}
\]
这就把 (3) 第一条化为第二条。若不使用整数共轭对，改成 \(g(H)=H(H/2)^{31}\) 仍对 (3) 足够。

配合 [PURITY](../physical-rigid103/PURITY.md) 原来的整数门槛还得到一个较宽的单短圆条件
\[
 \boxed{\quad
     \limsup H_n<229/500,\qquad
     \liminf_N N^{-1}\sum_{n<N}(1-r_n(1))=0 .
 \quad}                                                            \tag{8}
\]
确实 (7) 使 \(\limsup S_n<0.917\)，按原整数段 \(X_n\) 有界。此后 \(H_n\le C(1-r_n(1))\)，(7) 给出同一列前缀的 \(S_n\) 平均上端趋零。又
\(\sum_{n<N}(X_n-Y_n)=\sum_{n<N} S_n+X_0-X_N\)，故
\(\sum_{n<N}\log(X_n/Y_n)=o(N)\)。由 [SERIES (9)–(10)](SERIES.md) 即得严格初值。无需测量长圆。

## 4　适用边界和复算

[TRIANGLE (T1)、(T11)](../physical-flataudit103/TRIANGLE.md) 可由单截面热曲率上控真正的动量热概率。反向只在 (5) 和共同四轴表下得到下文的累计控制。同一无缝数谱若全部标记人为设零，则半移比恒为一，通常与 (5) 不相容。[复算脚本](check.py) 给出两根的正核反向检验。单个尺度的实测估计、只给相对 \(o(1)\) 的大秩迹、仅一份无移动量的标记表，都不足以代替 (2)、(3)、(8) 或 (22)。

从项目根运行

~~~sh
python3 -B math_tools/handoffs/2026-12-14/physical-turnaudit103/check.py
~~~

另可用 `sha256sum -c math_tools/handoffs/2026-12-14/physical-turnaudit103/INPUTS.sha256` 比对上游版本。脚本仅用 Python 标准库，读相邻的 [第 102 轮证书代码](../physical-affine102/check.py)，不改文件。核对两行整格面积与重读、根核幂次、共轭对费用、四项曲率恒等式、有限网格闭包、整数和收缩常数、单短圆系数、29 次多项式和有限区间的指标。没有复算 Wilson 生产格、形式化上游连续极限或独立验证原相提取。
