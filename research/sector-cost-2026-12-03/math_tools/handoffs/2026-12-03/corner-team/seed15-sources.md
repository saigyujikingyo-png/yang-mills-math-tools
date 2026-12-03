# 对角反射排除横差源的有限频谱

[近端两词](../near-pair/README.md)的源为
\(F=(p_{yz}-\tau_y^2 p_{yz})/2,\ f=(I-U^r)F/\sqrt2\)，\(U\) 为 x 向一格平移，固定整数 \(r\ge1\)。在时间真空中用归一正转移 \(0\le S\le I\)，与 U 对易。下文的 F 也表示 \(F\Omega\)，不使用热迹代替真空矩。

**结论。** 若指定大体积真空的 F 二点满足 t、x 换轴及对角反射正性，则 f 在 \((0,1)\) 有无限多个转移谱支撑点。故任意固定有限个互异近端时距的真空 Hankel 表严格正定。两时间时有只需几个邻近格值的定量下界。未假定存在孤立粒子或动量解析带。只取得时间柱真空时，换轴和对角反射还需验证，第 3 节给无需假定二者的有限检验。

## 1. 三个位置的对角 Gram

在间隔 r 的子格写
\(C(i,j)=\langle F,S^{r|i|}U^{rj}F\rangle\)，实偶。令 \(V=S^r,\ W=U^r\)。
先假设 \(C(i,j)=C(j,i)\)，且对所有 \(t_i+x_i\ge0\) 的有限表有
\[
             [C(t_i+x_j,x_i+t_j)]_{ij}\succeq0 .                   \tag{1}
\]
反射为 \((t,x)\mapsto(-x,-t)\)，F 只用 yz 面，在镜面上的点也可用。记
\(a=C(0,0), b=C(1,0), c=C(2,0), h=C(1,1), g=C(2,1)\)，
\(d=a-b,\ e=b-c,\ H=h-c\)。
在 (1) 取 \((1,0),(0,1)\) 两项之差，与 \((1,-1)\) 配对。第一项平方为 \(2H\)，第二项平方为 a，交叉为 \(b-g\)。故
\[
                2aH\ge(b-g)^2\ge e^2,                              \tag{2}
\]
因为 \(g\le c\) 由 \(V^2\) 正性和酉平移给出。非平凡时间衰减 \(e>0\) 迫使对角差严格正。

### 有限频率会令这个差消失

反设 f 在 V 下只见有限个不同值 \(z_i\)，允许 0、1。在其余谱上 \((I-W)F\) 投影为零，故该部分的 F 在 W 下不动。对 \(t,x\ge0\) 有
\[
 C(t,x)=C(t,0)+\sum_i z_i^t b_i(x).
\]
记 \(\varphi(t)=C(t,0)\)，\(E=\operatorname{span}\{z_i^t\}\)。取任意有限支撑、同时灭 \(E+\mathbb R1\) 的系数 \(p_j\)，在第一坐标位置 \((j,0)\) 组成向量。其 (1) 平方为
\((\sum p_j\varphi(j))(\sum p_j)=0\)。对 \((0,0)\) 配对也必须为零，故 \(\sum p_j\varphi(j)=0\)。由有限维线性代数，统一有
\(\varphi\in E+\mathbb R1\)。因此换轴给
\[
                   C(t,x)=\sum_{ij}M_{ij} z_i^t z_j^x
\]
其中补入 1，\(M=M^\top\)，约定 \(0^0=1\)。取两个变量各用 Lagrange 多项式，在有限网格中指定任意实数组 \(A_{ij}\)。用多项式的系数在 \((t,x)\) 作 (1) 的线性组合，其平方为
\[
                       \sum_{ij}M_{ij}A_{ij}A_{ji}.
\]
只保留 \(A_{ij}=1,A_{ji}=\pm1\) 即知所有非对角 \(M_{ij}=0\)。这迫使 \(h=c\)，矛盾。

任意有限个互异非负整数 \(l_i\)，任何固定 \(k\ge0\)，
\([\,\langle f,S^{k+l_i+l_j}f\rangle\,]\) 因而正定，因为非零多项式在无限正谱支撑上不可能恒为零。若一族大盒所有真空聚点都满足 (1)、换轴和统一 \(e>0\)，由有界二点的逐坐标紧性，任何**固定表**的最小特征值有统一正下端。既未给增长表共同常数，也未证明每条孤立色散曲线都非常数。

## 2. 两时间表的显式下端

写 \(\lambda=\langle f,Vf\rangle/d,\ \sigma^2=\|(V-\lambda)f\|^2\)，其中 \(d=\|f\|^2\)。有
\[
 \begin{split}
 h&=b-\lambda d,\quad c-g=\lambda^2d+\sigma^2,\\
 (1-\lambda)H+\sigma^2
   &=\langle (V-\lambda)f,(W+W^*)f\rangle
     \le2\sqrt d\,\sigma .
 \end{split}                                                        \tag{3}
\]
第二行对 \((I+W)f=(I-W^2)F/\sqrt2\) 展开，左边等于 \(b-g-\lambda(a-c)\)。由 (2)
\[
 d\sigma^2\ge D_*=(1-\lambda)^2e^4/(16a^2)>0 .
                                                                    \tag{4}
\]
这里 \(H=e-\lambda d\)，故 \(\lambda<1\)，也可由 \(e/d\le b/a\) 得 \(1-\lambda\ge d/a\)。

令 \(\mu\) 为 f 对 S 的真空谱，\(M\ge\int x^{-1}d\mu\)。置
\(\epsilon=\min(1/2,D_* /(2dM))\)。由
\(d\sigma^2=\tfrac12\iint(x^r-y^r)^2d\mu(x)d\mu(y)\)，删去任一变量小于 \(\epsilon\) 的部分损失至多 \(dM\epsilon\)。其余点上 \(|x^n-y^n|\ge\epsilon^{n-1}|x-y|\ge\epsilon^{n-1}|x^r-y^r|/r\)，从而对 \(v_j=\langle f,S^{jn}f\rangle\)
\[
        \boxed{\quad v_1v_3-v_2^2\ge
                     D_*\,\epsilon^{4n-2}/(2r^2).\quad}               \tag{5}
\]
真实近端矩阵最小特征值至少为此下端除以 \(2d\)。

**原场常数。** 固定 \(\beta\ge2\)，取 \(B=25/(8\beta^2),\,\gamma=1/(72\beta^2)\)。
[私有边和径向逆界](../angular-pairs/BARE.md)给 \(M=B+319/(8\beta^2)\)，对 F 同一估计也成立，因其两个系数的平方和为 \(1/2\)。在两相邻片按相同奇偶交替法只选 F 的四把私有边，得 \(a-\langle F,SF\rangle\ge\gamma\)。这些有限热圆估计先在固定空间盒送时间长度趋无穷取真空，再取空间极限。逆矩可只保留非负的真空出发项，极限用下半连续性。取 F 的 S 谱 \(\nu\)，则
\[
  d\ge\gamma,\quad e=\int x^r(1-x^r)d\nu
     \ge\int x^r(1-x)d\nu\ge\gamma^{r+1}/M^r .
\]
末步对 \((1-x)d\nu\) 归一后用 \(s\mapsto s^{-r}\) 的 Jensen。给 F 使用 \(a\le B\) 可消掉 (4) 中的未知量。所有常数均随时距或横移变坏。

## 3. 指定真空的检验和失效边界

在实际时间柱真空中，先直接测
\[
 b=C(1,0),\quad c=C(2,0),\quad b'=C(0,1),\quad c'=C(0,2),
 \quad g=C(2,1),\quad g'=C(1,2).
\]
无须断言换轴，取 \(d=a-b'\)，\(H=h-c\)，\(\lambda=(b-h)/d\)。
同一展开给
\[
 \langle(V-\lambda)f,(W+W^*)f\rangle
 =(1-\lambda)H+\sigma^2+g-g'-\lambda[(b'-c')-(b-c)].
\]
因此只要
\[
 R=(1-\lambda)H-|g-g'|-\lambda |(b'-c')-(b-c)|>0,
\]
就能把 (4) 的 \(D_*\) 换成 \(R^2/4\) 接入 (5)。这条有限证书不要求对角反射正性。若用测量，需同一真空与联合误差。热圆中的 \(C\) 不能直接作为这些数代入。

**何时有 (1)。** 沿 t、x 同时对称的自由边界方盒取极限可由逐面切分得到。对角镜面两端点在同一中层的跨面权为 \(w(uv^{-1})\)，用 SU(2) 非负角色系数分解成两侧路径的 Gram，余面整侧归属或均分。详见[斜轴逐面构造](seed4-proof.md)附录 A。若已知该极限与指定时间柱真空在 F 的这些矩上一致，例如相应 Gibbs 态唯一，则可转用。有限空间的无限时间柱不能直接换轴。普通正方周期在对角轴上带半圈酉扭转，未经控制也不能假定具有这一全局反射正性。此处保留真空匹配作为待证输入。

**反向对照。** \(C(t,x)=q^{|t|+|x|},\ 0<q<1\) 是两套一维正协方差的乘积，具有轴交换、坐标反射正性及单频时间谱。它有 \(H=0\)，第 1 节两向量的对角 Gram 行列式是 \(-(q-q^3)^2<0\)。故坐标轴反射和交换本身不足以排除平带。

## 4. 原文与离线复算

* [Lüscher，命题 1、2](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf#page=7)给出物理转移的严格正性和相关表示。严格正性本身不保证某个固定局域向量有多个本征值。
* [Kazakov–Zheng，图 5](https://arxiv.org/pdf/2203.11360#page=3)在大 N Yang–Mills 自举中分别使用站点、链接和对角反射。上文在 SU(2) 上只需要相应二点 Gram，没有移植大 N 数值。
* [Bachmann、Dybalski、Naaijkens，定义 4.1](https://arxiv.org/pdf/1412.2970#page=13)以孤立性及色散 Hessian 条件定义适用的晶格粒子壳，正则壳要求行列式几乎处处非零。该处把色散条件列为假设，不能据此断定 Wilson 真空没有平带。
* [OpenAI 原稿的正转移构造及全迹，第 12–50 行](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Sharp-mass-bounds-for-the-two-dimensional-O4-model-September-23-2026/build/sections/finite-volume.tex#L12-L50)提示分清全迹和指定向量谱。第 1 节翻转块的取反对称方向是[Claude 发现和写作、Alpöge 与 Furman 核验的引理 3.1](https://arxiv.org/pdf/2608.13637v2#page=5)的具体拉回检验。每个非零非对角元都会拉出一个负方向。公开候选沿用同日缓存。

[同名程序](seed15-sources.py)用 Python 和 NumPy，离线运行无写入。精确分数检验 112 个翻转块及三个平带反例。另在时间无限、空间 256 和 512 的一维近邻自由格场上，以
\(\cosh E=1+(m^2+2-2\cos p)/2\)，权 \(1/(2\sinh E)\) 作真空 Fourier 求和。两尺寸输出最大差小于 \(2\cdot10^{-15}\)，换轴在此为大盒数值核查。\(m=.4,r=n=1\) 时 \(H=.031210638,\ d\sigma^2=.00054324836\)，(4) 给 \(.000012861793\)。真实近端行列式为 \(.000050591731\)，(5) 只给 \(4.36\cdot10^{-15}\)。证明主要保证严格正号。未用生产热圆代替指定真空检验。
