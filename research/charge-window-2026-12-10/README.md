# 第 51 轮 · Wilson 总荷截断与完整空间谱

**全格的截断误差可以先付清。** 对原 SU(2) 转移用同一总荷窗，覆盖全部 $b=3L^3$ 条空间边，保留 Gauss 投影和所有中心扇区。对任何时间耦合 $\beta>0$、$b\ge192$，完整转移 $T$ 与经两端映回的截断转移 $\widehat T$ 各自除以最大本征值后有
\[
 \|T^N-\widehat T^N\|\le N e^{-b/1200}.
\]
固定物理盒先细化时，任意固定物理时距所需的 $N$ 只按格距倒数增长。这样可以直接研究一张等时空间矩阵。余下的困难是它的**第二本征值与顶值的相对分离**，以及从普通周期到指定真空的匹配。这里没有得到四维连续理论的正质量间隙。

## 推导与反向检验

1. [窗口、动能与端点](math_tools/handoffs/2026-12-10/charge-window/WINDOW.md) 给两条可择优的界。总荷代价是各边表示标签 $n=2j$ 的 $L_n(9\beta/8)$ 之和，上限 $3b/2+7$。保留归一化常数后，在 $6^3$ 上两档耦合 2.299188、2.510363 的一步误差分别小于 $2.65\times10^{-10}$、$3.50\times10^{-9}$。百万步只作误差测试。对所有正耦合的指数界另用低荷倾斜与极高荷的稀疏子集计数。
2. [空间判据 (5)](math_tools/handoffs/2026-12-10/charge-window/SPATIAL.md) 只用原空间面权和逐边逆动能。若首方向给下端 $a_*$，超过 $(1-3/(8N))a_*$ 的严格正方向至多一个，且两笔误差各不超过 $1/(64N)$，则完整次谱比的 $N$ 次方小于 $3/4$。在同一物理族和指定相满足文中匹配时，极限下界为 $\log(4/3)/h$。这是待验的充分条件。
3. [逐因子相对误差与空间维数](math_tools/handoffs/2026-12-10/charge-window/COST.md) 用 $1-(wk)^b$ **替换**粗预算 $3b\xi$。上例逐因子正级数阶数可从 44 减到 25、26。即使如此，六格盒保留的物理空间也超过 $10^{281}$ 维。下一步需要直接证明型不等式，例如给出一个线性泛函 $l$ 使 $\widetilde H\le(1-3/(8N))a_*\widetilde D+|l|^2$。该目标与第二条的正方向数条件等价，可由正部的谱分解验证。
4. [同圆热迹和反射平方](math_tools/handoffs/2026-12-10/charge-window/CIRCLE.md) 证明截断后的普通热迹保留率至少为 $(1-\varepsilon)^n$，这里必须用窗口证明给出的显式误差。式 (8)–(9) 单独列出时间真空和热激发总权的费用。
5. [空间截断的反例与条件数](math_tools/handoffs/2026-12-10/compact51/README.md) 证明固定逐边上限在扩盒时丢失真空，即使允许次线性次越界。未移位 Gram 的病态也无法仅靠时间换基消除。
6. [两个小格的连续群全谱检验](math_tools/handoffs/2026-12-10/electric51/README.md) 在有磁作用的两个二维空间图上把谱尾和严格惯性一起核验。周期图的第一激发严格二重，遗漏中心扇区会低估该谱值。未把小图当成三个空间维度的证据。
7. [第 265 阶段与四点标签](math_tools/handoffs/2026-12-10/audit51/README.md) 对照 24 根、72 份压缩库的散列与旧表，逐弦工作上端仍为目标的 20.91 倍。另在六格盒发现，沿用短圆标签概率预测长圆对径相关，代入值与实测相差约 0.331。两项都是既有档案的回溯诊断，未增加样本，也未更改统计口径。

## 来源与复算

Chat 的 [PR #1，ETD44-NVLB 回件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/pull/1#issuecomment-7559888707) 给出长块返回框架。[ETD36 的原始动能倾斜](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/4dc48c48f0556432196d27803807d191a3f3b745/research/convergence-airy-gccr-20261206/ETD36-KINETIC-TILT-SPATIAL-CUT.md) 与[上轮比较](math_tools/handoffs/2026-12-10/least-response/KINETIC.md)是本轮起点。[Lüscher 的转移矩阵论文](https://bib-pubdb1.desy.de/record/396349?ln=en)用于核对正转移背景。外部原文及反例沿用[同日筛选记录](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/05f7570367b88c1f223c6f92cf195797f9e9fa14/research/least-response-2026-12-10/math_tools/handoffs/2026-12-10/survey50)。

在发行包根目录运行以下命令。使用 Python 3、NumPy、SciPy、SymPy。四个入口依次复算标量与矩阵、两个小空间图、截断障碍、旧档最小数据。原库存在时审计入口还会核对源表和归档散列。解析推导见各稿，复算程序没有形式化这些证明。

    OPENBLAS_NUM_THREADS=1 python3 -B replay-all.py
