# 第 80 轮　每一个联合中心扭转都有正的跃迁率

令 \(G\) 为固定紧连通群，李代数非阿贝尔简单。在三维周期空间上用固定忠实酉表示的实 Wilson 作用，保留 Gauss 投影。写 \(h=\beta^{-1/2}\to0\)，\(4\le L_i\le L=h^{-o(1)}\)，即 \(\log L=o(\log(1/h))\)。格能按一步转移给出。\(O_*\) 只允许乘 \(L,1+|\log h|\) 的固定多项式。

**主结论。** 整个中心 \({\cal Z}=Z(G)^3\) 的首谱具有一个有限状态可逆连续时间跳跃表示。每个非单位联合标号 \(\eta\) 对应的跳跃率都严格为正，并且
\[
 \boxed{\quad d_\chi=-\log(\lambda_\chi/\lambda_0)
       =\sum_{\eta\ne1}(1-\operatorname{Re}\chi(\eta))\,r_\eta,\qquad
       -h\log r_\eta=S_L(\eta)+O_*(h^{1/10}).\quad}
\]
这里 \(\lambda_\chi\) 为该中心特征扇区的最大本征值。作用量 \(S_L\) 在同一份极大环面的三个分量上取最短路，势为全部伴随横向频率之和相对于平坦中心的上升值。对任意两非单位标号有 \(S_L(x)+S_L(y)>S_L(xy)\)，即使两个标号的非单位轴不交也成立。无中心时这些非平凡标号结论为空。

立方 \(SU(2)\) 基本表示给一个能分辨三轴效应的具体读法。若 \(d_j\) 为有 \(j\) 根负轴的特征格能，则很小 \(h\) 时
\[
             2d_1-d_2>0,\qquad 3d_2-3d_1-d_3<0.
\]
两差各自取模再取负 \(h\) 倍对数，在上述慢增立方盒上分别趋于 \(9.86256447318\ldots\) 与 \(12.82489984532\ldots\)。单轴本身为 \(6.23186227742\ldots\)。[立方证书](math_tools/handoffs/2026-12-12/spatial-joint80/CUBE.md) 同时给出各自的 \(L^{-2}\) 修正。要读到这两份很小的差，需要逐个联合标号的相对控制。只取首阶特征格能比例 \(1:2:3\) 会让两个差都等于零。

## 核验路线

1. [近平坦几何](math_tools/handoffs/2026-12-12/small-shape80/README.md) 给共同共轭、奇异轨道的内部路径、非环面支与环面支分离以及实空间边至真平坦场的估计。[JOINT](math_tools/handoffs/2026-12-12/spatial-joint80/JOINT.md) 把联合最短路的斜率延回整张空间片。[AGMON](math_tools/handoffs/2026-12-12/spatial-joint80/AGMON.md) 按相对标号分开上控首返。
2. [真实最短路及其定时](math_tools/handoffs/2026-12-12/small-bridge80/GEODESIC.md) 在任意长宽比给出零能定时。[严格三角](math_tools/handoffs/2026-12-12/small-bridge80/STRICT.md) 用同一个 Weyl 元改动三个方向，量化混合后节约的作用。[LOWER](math_tools/handoffs/2026-12-12/small-bridge80/LOWER.md) 用实际 Wilson 核构造逐缝正桥。[DIAGONAL](math_tools/handoffs/2026-12-12/small-bridge80/DIAGONAL.md) 和 [REARRANGE](math_tools/handoffs/2026-12-12/small-bridge80/REARRANGE.md) 给出标量化及等号条件。[不等长有理证书](math_tools/handoffs/2026-12-12/small-bridge80/CERTIFICATE.md) 在 \(4\times7\times8\) 的基本 \(SU(2)\) 上给出三轴作用 \(18.268<S<18.349\)，强制相同角时严格超过 \(18.482\)。
3. [JUMPS](math_tools/handoffs/2026-12-12/spatial-joint80/JUMPS.md) 在复参数下逐跳求出对数的 Fourier 系数，再用真桥排除零或负率。取 \(n_*\) 为 \(h^{-47/30}\) 乘充分大的固定多项式，所有 \(t\ge n_*\) 的真实扭转迹归一后与同时间跳跃律逐项相对误差 \(O(e^{-c h^{-9/10}})\)。一般正核的对数不具备所需符号，复算含四态反例。
4. [COMPARE](math_tools/handoffs/2026-12-12/spatial-joint80/COMPARE.md) 在同一缝内先后作两种窗口的条件比较。两份作用在单位元处配平二阶项后，按全部提升相加的每份联合率和所有 \(t\ge n_*\) 的正扭转概率均有 \(O_*(h^{13/30})\) 的相对误差。原路径律的全变差结论限 \(n_*\) 的固定倍数。仅用单轴的场合保留 [第 79 轮](math_tools/handoffs/2026-12-12/small-bridge79/LIFT.md) 更精细的结论。
5. [SHAPE](math_tools/handoffs/2026-12-12/spatial-joint80/SHAPE.md) 给全体混合标号的连续形状和格修正，证明求和后的首个格修正为正。[CUBE](math_tools/handoffs/2026-12-12/spatial-joint80/CUBE.md) 独立重得旧单轴系数并计算两轴和三轴数据。
6. [较短的中心实验](math_tools/handoffs/2026-12-12/small-coulomb80/README.md) 在 \(SU(N)\) 对非负权 \(1-\operatorname{Re}\chi\) 证明，只要 \(nh\ge(1+h^\tau)T_*\)，其中 \(0<\tau<1/30\)，在多项式长度带内已能读出 \(n d_\chi\)。这个较短时间针对按该权求和的特征读法。在固定 \(16\times4\times4\) 的 \(Sp(2)\) 长轴上，即使 \(nh\to5T/4\) 仍会有指数级偏差。此例使用真实格核，没有改变边界作用。

## 与目标的关系和范围

原问题要求在指定相的真空空间、所有稠密局域场和共同物理步长上有统一正指数。这里得到的是小盒全中心表的分裂，不能用带中心荷的绕圈代替中性局域场。若裸参数按格距的对数增长，本页的盒长乘格距趋于零。短圆上的低能简并与同盒中性间隔也必须区分。第 265 阶段所需的真实空间亲和度还须对其指定格族另行支付。

文献背景可参阅 [van Baal 关于环面电通量的第 2、4 节](https://www.lorentz.leidenuniv.nl/research/vanbaal/DECEASED/HOME/JOUR/NPB264_548.pdf) 及 [van Baal 与 Koller 的小体积隧穿计算](https://www.ilorentz.org/research/vanbaal/DECEASED/HOME/JOUR/APNY174_299.pdf)。两篇用于约定和小体积极限的比对。本稿逐扭转标号的符号、格修正以及跨群门槛用上列原作用论证。[共享 PR](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707) 在本轮复读时最后可见条目为 ETD44-NVLB，未把其中的条件预算当作本轮前提。

## 复算

在归档根运行以下命令。首项为主表，第二项依次运行本轮四份独立入口。

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-12/spatial-joint80/check.py
    OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py

[主表](math_tools/handoffs/2026-12-12/spatial-joint80/check.py) 复核两种尺度的指数、中心 Fourier 系数与投影、对数负率反例，以及立方三个定积分的向外包围。原动量和、有限矩阵指数使用浮点交叉，立方常数使用有理取整。计算不等同于对分析证明的形式化核验。本轮没有新增随机链。
