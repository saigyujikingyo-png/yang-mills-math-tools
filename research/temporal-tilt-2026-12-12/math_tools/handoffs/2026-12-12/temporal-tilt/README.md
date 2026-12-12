# 原电核直接控制同时三维测量

## 可以使用的两项上端

固定普通各向同性 Wilson 作用和同一个时间圆。对一张不共边的原空间多项式表，真实的标记后验可用一个显式逐词成本直接上控。任意紧矩阵群、任意体积，\(\beta>0\)，\(F_i\) 规范不变且 \(|F_i|\le1\)，
\[
 V_i=(F_i(X_0)-F_i(X_k))/2,\qquad
 \Pr(B_i=\pm1\mid\Omega)=(1\pm\sqrt r V_i)/2.
\]
给定原路径后独立发标记。用 \(M\) 个位置的完整预测，
\[
 Q=M^{-1}\sum_i E|E[V_i\mid B]|^2\le
 \max\!\left(1,{4\over9}\min(k,N-k)\max_i D_{F_i}+{2\over45}\right)
                                                 {r\over1-r}.
\]
其中 \(D_{F_i}\) 是给定多项式在一整个电层上的带阶乘导数平方和上确界。**这个上端控制全部非线性标记预测，热圆保持原归一**。[KERNEL (1)–(7)](KERNEL.md) 给出半核、Gauss 投影、整圆及真实场费用。[PREDICTION (8)–(16)](PREDICTION.md) 用同一估计控制任意观测，起始片改为对跖后只需反射平方的逼近误差。[TABLE (31)–(33)](TABLE.md) 处理相消的完整时间表。

第二个上端针对任意紧连通规范群。设每条裸路径有 \(s\) 条只被本路径读一次、其余路径和旧信息均未读取的边，路径条数为 \(m\)。若 \(s/\beta\to\infty,\ \log(1+m)=o(s/\beta)\)，\(\beta\ge1\)，则在任意可读外部条件下，整组有序群积的密度趋于乘积 Haar，误差一致。这允许路径彼此共面、共用其余部分。联合非线性预测仍需扣旧。[PRIVATE (17)–(23)](PRIVATE.md) 给出真实六钉、全表示、所有中心扇区与所用分母。

## 可反驳分支

* [LOOPS (24)–(29)](LOOPS.md) 计算任意不重复边的单环。实迹取固定表示。单条环就算调整径向延拓，也有逐点的指数代价。此处说的是上端的费用，不能反推真实指数矩很大。
* [PATHS (30)](PATHS.md) 在三维内随机拼出闭路。两条独立路径的交数指数矩给原导数费用 \(\Theta(1/(\beta m))\)，此处 \(m\) 是臂的长度参数。取 \(m\asymp1/a\) 可以保持物理宽度。原时间差平方也随 \(\beta\to\infty\) 消失。一个光滑背景上的非零面积响应并不能保住实际源的反射分母。
* 另有独立的裸环反射排除 (23)。这些排除均未覆盖增长的非线性支架或真正的混合粗化场。

## 与质量命题的接口

承接[两片熵估计](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/af18cdde175647541ebc8c4ebacf5e808d2e5ec9/research/entropy-innovation-2026-12-12/math_tools/handoffs/2026-12-12/entropy-innovation/PROOF.md)和[弱标记检验](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/642680d13d0bc729c83a87b7f053ac72b79fdbed/research/entropy-posteriors-2026-12-12/math_tools/handoffs/2026-12-12/entropy-posteriors/SIGNS.md)。需要的下一步是，固定原有界低窗证人，按原配对给出 (15) 中的反射误差上端及共同费用幂 \(\rho\)。另需同一提取在 \(t\sim C\log R\) 的短圆热熵幂上端 \(\delta<3-\rho\)。这些输入才能给逐相 \(\Delta\ge(3-\delta-\rho)/C\)。没有把标记后验上端等同于短圆热熵上端。这里没有取得指定连续格族的共同质量数值。

## 复算入口

从压缩包解压根目录执行，前两个脚本只需 Python 标准库。第三个用 NumPy 和[固定的 16 份原场](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/2b672016df9d3f885dc0aa5091b8de0029455426/research/two-cut-gap-2026-12-12/scalar/mixed_paired_cover_probe_data)，下载至内存，核验合并字节流。已有原件时用第四行替换第三行。

```sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/temporal-tilt/check.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/temporal-tilt/paths.py
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/temporal-tilt/fields.py --published
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/temporal-tilt/fields.py --fields scalar/mixed_paired_cover_probe_data
```

[有理记录](RESULTS.txt)包括 378 个重复导数收缩、两个有限群保留 Gauss 的 270 个精确比值、128 个两端布局及 380 张有符号时间表。有限群对照在单顶点的两环上，电核用 \(2^{j X\cdot Y}\) 与同一共轭平均，磁权取交换子的实部指数。用 \(\beta=j\log2\ge 2j/3\) 支付上端。[路径记录](GEOMETRY.txt) 枚举 4,194,304 个有权路径对及第三档 110,592 条闭路。这些都是有限检查，分析证明未整体形式化。

[原场记录](FIELDS.txt) 用 \(12^3\times6,\ \beta=2.299188\)，\(y,z\) 各自固定一个奇偶类，\(x\) 全取，得到 432 个不共边 \(yz\) 面。\(u_i=1/32\) 或 \((-1)^{x_i}/32\)。两个整体符号、四个平移布局和六个时间原点都在每个场上先平均指数。八条链、每链两场，先求链均值再求总体经验均值及其对数。所列标准误是按链单位作一阶误差传播。第一种布局 \(k=1\) 的回溯值约 \(0.196\pm0.020\)，(2) 的解析上端约 \(12.264\)。这些旧场只用于读数与尺度诊断，不作覆盖率或新生产确认。

## 外部方法

[Davies 方法的一个应用](https://arxiv.org/pdf/1412.4338#page=8)启发用相反指数调节两个时间端点。这里的有理乘子、同号附加分量和投影后整圆比较由 (3)–(6) 直接证明。紧群求和依据、低预测性路径及原研究的几何限制分别在 [PRIVATE](PRIVATE.md) 和 [PATHS](PATHS.md) 就近给出。沿用[同日研究来源卡](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/SOURCES.md)对原存在性、外部模型公开材料与热压文献的边界说明。
