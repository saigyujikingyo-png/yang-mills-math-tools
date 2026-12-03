# 第十七轮的三个复核点

核对[主稿固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/91102da50b74060d5e30e3ce87d996a32f7b4658/research/casimir-plane-2026-12-03/math_tools/handoffs/2026-12-03/casimir-plane/README.md)与[合表固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/48a1dc2d41f83fe503d495a580c5d380107ce7f8/research/face-tower-2026-12-03/math_tools/handoffs/2026-12-03/face-tower/README.md)。原包散列依次为

~~~text
dcba4215660d757c180a7b3a5a106c940fb44ef848c6ab584a912dc48efbef88
28754dd770e378dc7a8bd3fbc6e74fa9ad88a49df4761817b574e69dd722e0c0
~~~

分别核过解包的 229、21 个文件，复跑两包完整入口、三个附录和 21+7 条 Lean 标量。有 800 项独立复矩阵对照。265 阶段旧表的比值仍为 20.911742，不并入本轮。下述核查没有发现需要变更这两版主要公式的符号。它只覆盖所列环节，首段谱紧性等前提仍按所引研究稿使用。

## 一　两条指定原边

按[主稿](../casimir-plane/UNIFORM.md)和[补篇](../face-tower/README.md)的同起点左乘约定。令 \(u h v^{-1}=p+\mathbf x\)，虚四元数基取三个单位向量。直接对左右乘微分得
\[
 D_{u,k}p=-x_k,\qquad D_{v,k}p=x_k,\qquad D_{u,k}D_{v,k}p=p.
\]
所以 \(-\sum D_uD_v\,f(p)=(1-p^2)f''-3pf'=\Delta f\)。这里必须在起点取正向 y,z 两条边，换成另一端导数时要连同基架作平移。密度是 \(e^S\)，两次 Haar 分部积分的总符号为正，作用在常数上的负号来自算子。只有该面同时读两边。对 \(G_1\) 的响应是 \(8Ep^2-2+9Ep/\beta\)。由 \(EG_1\le0\) 得 \(Ep^2\ge1-3Ep/\beta\)，在 \(Ep\le2/3\) 和其余两段分别给下端 1 和大于 1。得分只读两边的 38 项邻域上限。缺任一指定边的列在配对中消失。

令 \(\lambda_j=j(j+2)\)。作用于 \((1-p)^r\) 的 \(\prod_{l=0}^{j-1}(\Delta+\lambda_l)\) 在 \(r<j\) 恒零。在 \(r=j\) 时，最高幂的符号和乘子符号相消，得到 \(2^{-j}\chi_j\prod_{l<j}(\lambda_j-\lambda_l)\)。代 \(p=1\) 得 \((2j+1)!/2^j\)。这也说明 G 的响应只在大 β 主部上三角，不能对真实 G 表删去下三角误差。[有理检查](algebra.py)以系数逐项核了 152 个组合。

紧段上改用 \(e^{-S_i}\chi_{2j}\) 和 \(e^{-S_i}\chi_j\)。\(S_i\) 包括读指定两边至少之一的全部至多 11 个面。给定外部后，权与试词恰相消，双 Haar 留下同一 \(1/Z_i\)，其中 \(Z_i\) 是**条件**配分。读至多一边的列给零，未归一角色的极端系数给 \((-\beta/4)^jE[1/Z_i]\) 和 \((-\beta/2)^jE[1/Z_i]\)。球面 Haar 偶矩 \(E_H p^{2k}=\binom{2k}k/(4^k(k+1))\) 独立核了 390 项。紧段在此不能用删面的普通真空重新归一。

## 二　双端反热和第二逆步

[SECOND](../casimir-plane/SECOND.md) 和[逐阶稿](../corner-team/seed17-proof.md)的 Q 是两端多项式。对任意指定平直延拓，用标准高斯基测度写
\[
 S(g,X)=m(X)e^{\sqrt\beta g\cdot X-\beta |X|^2/2},\quad
 R(g,Y)=S(g,Y)\big[e^{-\Delta_{\mathrm{flat},1}/(2\beta)}Q\big]
                         (g/\sqrt\beta-Y,Y).
\]
固定 X,Y 后，两个 S 给出的高斯均值是 \(\sqrt\beta(X+Y)\)。所以 \(S^*R\) 中第一变量的均值是 X，协方差 \(I/\beta\)，恰抵消反热多项式。压缩时对完整插入投影。令 \(S=U T^{1/2}\) 为物理空间极分解，\(E_eT=S^*R=T^{1/2}U^*R\)，由物理空间上 T 单射得到 \(T^{-1/2}E_eT=U^*R\)。这里只需证明复合列落在逆半步的定义域。

同一高斯在两个 R 中的均值分别变为 Y、X。对指数生成函数，消去两个自缩并后只余 \(e^{a\cdot b/\beta}\)。相应乘子是
\[
 \sum_{k\ge0}\frac{\langle\nabla_1^k Q(Y,X),\nabla_1^k Q(X,Y)\rangle}
                     {k!\,\beta^k}.
\]
两次都作用于第一变量，互换端点不换微分坐标。剩下 \(T^{L-1}\) 是真正正整数弧，先在这条路径上合并再取 Cauchy。306 个精确多项式配对通过，交换微分坐标的六例全部失败。单能比 x 上 \(s=x+x^{-1}-2\) 给 \(C^*_{-2}-C^*_2=(s+2)(C^*_{-1}-C^*_1)\)，120 项已核。矩阵式须在积分内乘 \(s+2\)。第二交换子在光滑核心上按边作 Peter–Weyl 共轭，表示只作有限跳转，逆 Bessel 比的多项式增长保证定义域。邻域最多 \(1+12+12\cdot11=145\)，非负总矩的对角和稀疏行和一起控制整平面。光滑核心的连续性常数无需对周期一致。

## 三　紧段和允许增加次数

[POWERS](../face-tower/POWERS.md) 的紧段插值成立，先把残乘子的总质量压小，再固定插值次数送测度截断到无穷。只证明每个固定 l 的点态逼近不够。我们另给[精确基分母与增长次数估计](CUTOFF.md)，用 3024 条有理重建检验。误差在同一空间时间系数表上统一，但插值表的逆矩常数未必统一。对扩大预测器的限制改用[间隙反射](UNBOUNDED.md)，不需要对所有高次试词推第二逆步。

## 方法出处和边界

12 月 3 日复查工程中的 GitHub、arXiv 及 INSPIRE 两日汇总，快照 SHA256 为 2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd。参考[公开构建与方法对照](../corner-team/seed17-sources.md)。[Lüscher 的格上正转移](https://bib-pubdb1.desy.de/record/396349?ln=en)提供谱展开背景。[NIST 的 Bessel 导数与递推](https://dlmf.nist.gov/10.29)用于核对乘子。[Hackett 与 Wagman 第 II 节](https://arxiv.org/pdf/2412.04444v3#page=4)只提供多列残差 Gram 的处理办法。[Berdysheva 与 Révész](https://arxiv.org/abs/1904.03614)及[有限群打包比较](https://arxiv.org/abs/math/0312218)启发了[窄带上端](SLAB.md)，本文在有限圆上自行证明所需形式。以上未提供四维 Wilson 的共同物理谱隙。
