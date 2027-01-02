# ETD45-SB · 从固定物理时间嫁接到无限体积与长时间

2027-01-01，基于 [539aeb5](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/539aeb5cf4480bf82a47393fb4cbb0ee3328f478)。对接 `P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING` 与 [ETD44 的四项缺口](../etd44-nongaussian-long-block-20261209/OPEN-INPUTS.md)。本包为并行补充。解析推导 **PROVED-DRAFT**，实际四维结论 **CONDITIONAL / OPEN**。未改变发布证书、历史检查点或现有门的状态。

**现场 Codex 先看 [R3–4](WALL.md) 和 [W4–6](LOCAL.md)。** 前者给 12 月 22 日薄层路线一个可否定分支的有界读数；后者把固定物理时长上的低能质量转为一组有限字残差。若已能取得完整原始矩的算子误差，可走更强的 [AS3–4](ym_spectral.md)。三者的输入不可互换。

## 六篇稿件各自改变了哪一步

下列链接固定在同一批源文件。详细证明位置、所用假设、移植失败处及反例见各行末篇章。本轮按问题精读证明选段，不对整套预印本或形式化覆盖范围作背书。所有新估计在本包重证，不以六文结论成立为前提。

|原稿|具体操作|在本题中的落点|
|---|---|---|
|[Navier–Stokes IV，12 月 28 日](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Robust-blowup-in-unforced-3D-Navier-Stokes-IV-Stability-of-a-self-sustaining-cascade-December-28-2026/build/main.tex)|对任意联合输入验可观测性，固定延迟后检查反馈返回|[PDE-A/B/C](ym_pde.md)。单层均好仍可整体失败，改验联合窗和斜带。|
|[真空引力坍缩 I，12 月 30 日](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-I-Failure-of-weak-and-strong-cosmic-censorship-in-vacuum-December-30-2026/build/main.tex)|统一起点，分离支持后只在端点支付长段误差|[L2–3](ym_limits.md)。没有传播分离，用耗散能量和与 Abel 分部求和避免普遍乘 N。|
|[真空引力坍缩 IV，12 月 30 日](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Vacuum-gravitational-collapse-IV-Stabilization-by-focused-gravitational-waves-December-30-2026/build/main.tex)|区分校准与实际演化，分带停止后结算一次损失|[PDE-DE](ym_pde.md)。在正谱上反解一步能量，剩余双交换子不能省。|
|[Newtonian explosions，12 月 29 日](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex)|在固定区域检验逃逸和回流，最后穷尽观测区域|[L1、L5](ym_limits.md) 和 [W6](LOCAL.md)。先留谱带缓冲再取极限，计入试探空间之外的返回。|
|[Arithmetic tensor curve II，12 月 30 日](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/II/paper.tex)|由平滑读数提取单原子的重数，核对纯点谱条件|[AS1](ym_spectral.md) 和 [W1–2](LOCAL.md)。无限体积须处理整段连续谱。|
|[Arithmetic tensor curve VII，12 月 30 日](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/VII/paper.tex)|追踪完整重数、例外子空间与连续成分|[AS1–4](ym_spectral.md)。由两次严格正惯性计数夹住头两根，共用原始尺度。|

## 连接逻辑与待证输入

1. **全谱路线。** [LC1](../etd44-nongaussian-long-block-20261209/long_block_compression/LC1-ACTUAL-LONG-BLOCK-RETURN-COMPRESSION.md) 给真实高荷返回的时间压缩。AS 在 $N\ge16,\ 0<g\le1$、高荷压缩比 $\le1/4$ 时只问阈值。当 $m=\lceil\log_2(192N/g)\rceil$，若取得完整 $PG^jP$ 的相对算子误差 $\le g/(14400Nm)$ 且双阈值通过，则去真空 $N$ 步范数 $\le(1+g/4)^{-1}$。同一 $g$ 若跨细化扩盒有效，匹配后物理能量下界为 $\log(1+g/4)/\tau$。未计算实际矩，也未判定实际惯性。L3 是仍需近似整块传播时的备选。
2. **固定局域源路线。** $Na\to\tau>0$，低能代理 $H=N(I-G/\lambda_0)$。对真空中心化的稠密匹配源，每个固定源、同一个 $g_*>0$ 和所有有理 $0<g<g_*$，排除 $[0,g]$ 质量。先固定物理盒细化，再扩盒，最后增加谱窗数。W6 在固定矩匹配下给出与目标相去真空能量 $\ge g_*/\tau$ 的等价关系。W4–5 的实际充分检验保留提升后的源与内积，能量尾为 $O(N\rho_m^2)$，其余项另付。最长残差字 $4m+2$ 步，不含源制备。若未知真空，[T2–5](THERMAL.md) 另付热迹、列混入和体积费用。一个拟合成功的源或随源退化的阈值不够。
3. **真实条件律路线。** [BR1–3](TUBE.md) 给定两端和补集，把原 Wilson 长管按互不共面元的颜色分开，时间系数为 $1-\tanh^{2N}\beta$。BR3 中对条件均值仍然隐藏的集体方差须独立下界。真空管和有盖板的周期薄层不是同一条件律。
4. **薄层分支。** [R1–4](WALL.md) 从整片交换读出热迹代价。对有盖板的两道真实墙，把第 k 个奇异值变成条件扫描的幂迹，并对典型起点另推截断密度检验。R3 无需更强的 Rényi 斜率分离。若其指定次序下能构造固定正质量的合格子测度，则可排掉相应的无开窗信号支路。其余分支及共同物理极限仍须处理。

**不混用符号。** AS 的首根 $\lambda_1$ 是 W 的 $\lambda_0$。W 的 $g$ 是无量纲低能阈值，AS 的 $g$ 是检测分辨率。PDE 的 $P$ 是可逆 Markov 算子，AS/W 的 $P$ 是联合荷截断。R 的 $A$ 是有冻结边缘的重抽核。真空归一化须保留完整 Gauss 物理空间、全部要求的电扇区、背景及相位。以 $G=VV^*$ 与 $V^*V$ 的非零谱互认前必须同时输送源，不可逐扇区重设零点。任何额外的正核、截断或全窗假设都要逐背景重新核对。没有从有符号扭转推出概率律。

**并行稿。** 另外核对了 [WS508–524](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/c148fd90d9caeb531abfbe4e5f63d25ee82de49f/research/wilson-feedback-2026-12-21/README.md) 和 [WS525–556](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3f99bf5d18cd011ed239f9643f24301bf3adfd70/research/wilson-sector-2026-12-21/README.md) 的入口。保留其同一后验、同一预测源的要求及先插值后群平均的次序。本文没有证明 WS556 的商 Fisher 上界，没有把固定几何的中心隧穿率沿扩盒搬运。R 另接交换稿 W2 与薄层稿 K2、K5–7、K22–24，所需输入逐项列明。没有合并其他并行分支。

## 现场 Codex 的下一次提交

- **先做 R3。** 固定同一 $B,i$ 的真实二墙联合律，给定 $d,T$ 和格距，取 $\ell=1,2,4$。先做独立墙、复制墙与有偏边缘对照。提交 $J_{\ell,s}$、$D_\ell$ 的起点分位数与 R4 合格质量。冻结先算后平均，禁止先混合边缘。优先攻含未冻缓冲带的真子测度下界。若只有分箱，明确列出损失和未付方向。分箱通过不足以给真核下界。
- **并行做 W5。** 固定同一局域源及一个慢模对照，闭窗数 1、2、4。分别用幂尾与 Chebyshev 尾，交回完整残差平方、提升范数、未保留源、归一化区间及最贵字。用 L5 复查压缩前的二阶返回。若得不到真实积分，先交缺失字及所需容差。不能用同批拟合的残差当向外误差界。
- **有整块数据再做 AS。** 提交 $a,L,N$、扇区、截断、共同根约定、末矩区间、两阈值及惯性裕量。加入带电慢模、近简并、稀有权重和无质量对照。仅一个扇区或单盒失败均保留见证，禁止宣称连续结论。
- **验收。** 每条路线附输入来源、可执行命令、误差账、共同历史、先后极限、失败见证和可复核提交。样本估计只记诊断。不能从辅助扫描或数值拟合宣布物理间隙。数学工具组本轮未派发任何后台任务。

## 复现

在本目录，使用标准 Python 3，保留断言。执行

~~~sh
set -eu
for f in local_window.py thermal.py tube.py wall.py wall_scan.py ym_limits.py ym_pde.py ym_spectral.py
do
    python3 -B "$f"
done
printf '%s\n' '[[9,1,2],[2,6,1]]' | python3 -B wall_scan.py /dev/stdin 2 1
~~~

[wall_scan.py](wall_scan.py) 读非负有理联合权重矩阵，行内墙，列外墙，参数为步数和截断倍率 $e^s$。样例输出 $J=3335/3564$，末次截断下界 $5/7$。小矩阵按原表精确计算，不能将条件链的分箱幂当作原链幂的分箱。[local_window.py](local_window.py) 的 `w5` 接收四个平方范数的向外上界。其他程序按对应正文核验有限代数与反例。

[账本及复核边界](EVENT-LEDGER.md) · [两次隔离重放及哈希](REPLAY.json)。未运行 Lean，未做外部独立审计，尚无真实四维 Wilson 全积分或全谱证书。
