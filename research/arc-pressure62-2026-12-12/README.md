# 第 62 轮　用一张原 Wilson 热圆的能量方差检验逐相质量

**最短路线。** 取同一裸格、原耦合及完整 Gauss 投影。四条边长为 \(R\)，只把时间周期当自变量，记未扣真空的对数配分为 \(F\)。正时间导数由同一正转移的谱幂定义。若原构造某个支撑相在 \((0,g)\) 有谱，则有 \(g_1<g\) 及 \(c>0\)，在原提取上每个充分大的 \(R\)、各盒充分细的原格都有
\[
 \begin{split}
 F''(R)&=\operatorname{Var}_{\nu_R}E\ \ge c\,e^{-g_1 R},\\
 \frac{F(R-2a)+F(R)-2F(R-a)}{4a^2}&\ge c\,e^{-g_1R}.
 \end{split}
\]
所以任一左端若在同一提取上有上界 \(\exp[-\eta R+o(R)]\)，\(\eta>0\)，则**每个支撑相的质量间隙至少为 \(\eta\)**。每个群可以分别取常数。这里对每个开窗各选有响应的局域词，由热正跃迁读出同一个标量。没有用单一剪切源代替整个物理空间。

这是一项**必要下界和条件式定隙判据**。目前两项原场上端均未取得。后面的短时间压力估计尚不能交换细化、体积和长时间极限。本文以[指定十月构造](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)为输入，使用其支撑相、稠密性和原格匹配。各项为研究稿及有限核验，未将本轮分析证明形式化。

## 可独立复核的四条路线

1. [热跃迁和两端 Schatten 不等式 (15)–(23)](math_tools/handoffs/2026-12-12/arc-pressure62/BAND.md)只需要两个固定短时距选源。两张对径空间片的完整联合律与能级热权有相同的 Hellinger 距离。可用任意阶中心绝对矩或窄区间外质量检验。谱和空间片上的量均消去共同能量原点。
2. [原作用的一层删除 (24)–(31)](math_tools/handoffs/2026-12-12/arc-pressure62/LAYER.md)将第二个判据写成两个核的相对方差、两枚有界开关的协方差或一条仅改基本面耦合的路径。一次删除必须积分中片全部空间边，时间键按真路径相乘。开关失衡时需保留分母。[有限验证和盲向](math_tools/handoffs/2026-12-12/arc-pressure62/CHECKS.md)有整数证书。
3. [三片交换 (1)–(6)](math_tools/handoffs/2026-12-12/arc-pressure62/ARC.md)与[两段移位 (7)–(14)](math_tools/handoffs/2026-12-12/arc-pressure62/WINDOW.md)用[共同分母的差分](math_tools/handoffs/2026-12-12/innovations62/README.md)扣除长圆的线性斜率。令 \(J_R(t)=F(t)+F(2R-t)-2F(R)\)，在 \(0<t\le R/2\) 上，若再有同一提取的斜环费用满足 \(\log(1+\Gamma)=o(R/\log R)\)，则 \(J_R(t)\ge c_g R^3 e^{-gt}\)。不使用此形状条件时，单簇 \(J_R(t)\ge c e^{-g_1 t}\) 仍成立，另有[第 61 轮](math_tools/handoffs/2026-12-12/relative-pressure61/PRESSURE.md)保留 \(S_2(R)/R\) 的三维下界。两种选择不能重复计数。
4. [紫外压力](math_tools/handoffs/2026-12-12/variance62/README.md)和[十月轨迹的实际多步推送](math_tools/handoffs/2026-12-12/bulk-two62/README.md)各自核对可达到的尺度。前者在指定盒条件下，以 \(V\) 表空间格点数、\(g_G\) 表群维数，给出 \(n\to\infty,\ n\le\beta^{1/2-\delta}\) 时 \(n^3 S(n)/V\to g_G\pi^2/45\)，其中 \(S(n)\) 是按首值归一的格步热迹对数。后者对多次推送后的最终轨道给出互信息上下端。其中每最终格点的原输入贡献在总倍率至 \(\beta^{1/4}\log(2+\beta)^{-4}\) 的范围内与 \((\log K)^3/K^2\) 同阶，\(K\) 是最后卷积次数。这两处的物理长度均趋零。[附加顶点状态的检验](math_tools/handoffs/2026-12-12/variance62/HORIZON.md)说明只用短距压力余项和轴交换会漏掉物理尺度上的额外热曲率。

## 离线复算

解压发行包，在包根执行

    OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py

依赖 Python 3、NumPy 和 SciPy，无须联网、原始生产链或 Lean 环境。四个入口均按归档内相对路径执行。另可给[来源核查脚本](math_tools/handoffs/2026-12-12/bulk-two62/verify.py)传十月原仓根路径，核对 26 个固定 Git 文件对象。来源与可迁移步骤见[比对记录](math_tools/handoffs/2026-12-12/arc-pressure62/SOURCES.md)。本轮不改变先前样本的统计风险，不新开生产链。

优先追查 [LAYER (28)–(31)](math_tools/handoffs/2026-12-12/arc-pressure62/LAYER.md) 的同一张完整端片和总时间导数。需要能在固定物理长度、指定提取中保住格距平方的上端，并继续证明随 \(R\) 指数衰减。只在一个格点盒上观测到分子很小，不能完成这两步。
