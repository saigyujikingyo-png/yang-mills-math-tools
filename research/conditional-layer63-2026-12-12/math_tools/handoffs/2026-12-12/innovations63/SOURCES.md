# 原件和离线核验

## 十月构造的使用范围

2026-12-12 在本地核对了以下七份文件的 SHA-256，均与[指定提交的清单](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/SOURCES.sha256) 一致。此轮没有重新编译原 Lean 项目。各新估计为纸面证明。

* [PublicWilson.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L19-L90) 和 [Law.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87) 给每个有序方向对的面、实迹价、积 Haar 和归一密度。时间键的相对乘积也按 Haar 积分。
* [MatrixGroup.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L104-L141) 的 chord_price 指定归一实 Hilbert–Schmidt 内积下的平方弦距与两倍面价的关系。电面核的两份、四份实高斯指数都按此归一。
* [Scale.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L100) 和 [RawAxis.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L44) 给周期、格距与裸参数。物理单位时间是整数个格步。二维测试中的 \(\beta_0/a^2\) 没有用于四维结论。
* [Continuum.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L25-L43) 和 [KernelLocal.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/KernelLocal.lean#L119-L166) 固定同一族及回拉后的局部支撑。后者对乘积另要不交条件。参见[固定粗层](../uv53/README.md)、[实际层数与收据](../bulk-two62/CALENDAR.md) 和[有界低窗带](../arc-pressure62/BAND.md)。本轮只对真实 \(R\) 圆引用该低窗，无单片低窗的先验。

## 与前轮的关系

* [ARC (1)–(6)](../arc-pressure62/ARC.md) 给真实三片的核包络、倾斜斜率、好集及 Hellinger 和。这里在 [SEAM (3)](SEAM.md) 留下好集的对数积分，在 [QUANTUM (24)–(27)](QUANTUM.md) 保留每一行并检验稀有片的一致可积性。
* [PRODUCT (5)](../strip-tilt59/PRODUCT.md) 给两个高斯半核，[ADAPTIVE](../strip-tilt59/ADAPTIVE.md) 说明同一时间框架的读数。此处在固定远片及两臂的几何均值中使用，跨步由三片交换付费。
* [后验的真根复算](../entropy-posteriors/REPLAY.md) 提醒了条件重抽须保持真实根。本轮的 \(P\) 是单个空间块原边缘加环境高斯后的后验算子，与逐个弱符号标记不同。[PRIVATE (17)–(23)](../temporal-tilt/PRIVATE.md) 排除了把任意裸长路当作已经匹配的四维低能方向。
* [第 62 轮两带检验](../innovations62/DOUBLE.md) 以厚带空间和的方差为额外接口。[第 61 轮斜向延拓](../relative-pressure61/SLIT.md) 提供该方差的一种充分条件。本轮从相同的 \(J_R\) 推出另外几类局部上端，未把它们当作任意厚带方差的证明。

## 复算

从项目根运行

    python3 -B math_tools/handoffs/2026-12-12/innovations63/check.py

只用 Python 3.10 或更新版本的标准库，不联网、不写文件、不依赖外部样本。脚本 SHA-256 为 14b4211a7d6b778607e9c5d6c4181e29ba79486f26a1961c9069075933347b5d。

1. 取两位置、含磁耦合的四态真实闭链，\(N=18,l=6,\beta=0.83\)。枚举全部三片、两份与四份电核，核对条件角度、非线性高斯符号检验、多项式检验、偏迹和 (29)–(32)，再对取环境高斯符号的有限观测核验证 (10)。该组平均平方 Hellinger 距离约为 0.002832943724，(29) 左右端之比最大约 0.3912014406。有限模型只检验代数。
2. 二维 \(SU(2)\) 用 Weyl 角积分，\(L=\beta_0=1,\ 1/a=512\) 时第一能量约 1.500002861，(34) 右侧除以 \(a\) 约 4.015635。两态例 \(E=0.7,\ R=16,\ u=3,\ 1/a=16384\)，反复后验系数对数约为 \(-516.319\)，两份和四份的单块平方和分别约 0.00281473 和 0.0000129496。
3. 四边张量用 \(n=3,\ z=1/2\) 将每顶点权乘二，整数枚举两种商图的全部 \(3^8\) 个赋色，得到 3681 与 6969，并与转移迹比较。另用 \(\alpha=1/8,\ n=2^{80}\) 的显式谱，在 \(u=1/2\) 得三圆弯曲约 \(9.1392\cdot10^{-27}\)，斜环费用约 27.7259。算弯曲前先逐谱扣掉仿射项。
4. [远带增厚反检](BARRIER.md) 在 \(k=7,\ m=0.05,\ l=3.5\) 用均匀化展开和逐次平方生成有限链热核，\(a=2^{-20}\) 时 \(H_l^{(w)2}/a\) 约为 0.004625847612，(41) 为 0.004625849026。另一组对 \(k=128,\ldots,32768\) 的 (39) 极限直接计算相异两端的贡献，末组乘 \(k^2\) 后约 31.42555。
5. 浮点恒等式的容差为 \(4\cdot10^{-11}\) 乘以一及两边绝对值的最大值。数值积分仅作有限分辨率核验，渐近结论使用 [TEST](TEST.md) 内的推导。
