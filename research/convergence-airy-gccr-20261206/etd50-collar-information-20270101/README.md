# ETD50 · 接缝边界层和有限信噪比的交换费用

2027-01-01 · [接 ETD49](../etd49-seam-response-20270101/README.md) · [障碍与来源](EVENT-LEDGER.md) · [冻结复算](REPLAY.json) · [四维小格](WILSON-RUN.md)

**主门仍 OPEN。** 令 $a=1/n$，空间点数 $V\asymp n^3$，时间半周 b 满足 $ba$ 固定且为正。以下恒等式在普通 SU(2) Wilson 有限格逐格证明。弱耦合量级取 $\beta\asymp\log n$，不把它当作已经构造的物理标尺。目标为 [CR1](../etd48-fixed-buffer-20270101/CROSS.md) 的 $D_b=\tfrac12\int C$。对费用有用的条件弱于对 $|C|$ 的一致可积性。

## 先读这一条

令 P 为一条 $4b$ 真圆，在相距 b 的四个普通时间步各读一次端点键之和，Q 为将相同编号接为 $(12)(34)$ 后的两条独立 $2b$ 圆。每一步每条键都用同一规范坐标，保留时间键，取未经单位化的端点和 Y。加标准 Brownian 噪声，$O_u=uY+B_u$，$M_P,M_Q$ 以各自的先验预测 Y，都代入 P 生成的同一个观测。则

$$
 \boxed{D_b=D_{\rm KL}(P_{\rm obs}\Vert Q_{\rm obs})
 =\tfrac12\int_0^\beta \mathbb E_P \|M_P-M_Q\|^2\,du.}
$$

P、Q 比较的是**终端记录**，不是整套场。见 [J1–2](JOINT.md)。该式不需要真空波函数、似然比倾斜或任何无穷尾。与原 [TH](../etd49-seam-response-20270101/THERM.md) 的单位片预测不是同一个信号。

把每条键分 $\lceil\beta\rceil$ 次读，一共 $N=12V\lceil\beta\rceil$ 次，随机取其中一次。先按 P 生成此前的历史，在相同历史上用 P、Q 各自的条件场预测下一次读数。再以等概率从两种预测中选一种产生该读数，令 B 是给定历史和新读数后，正负标签后验均值的平方平均。[P1–4](PREFIX.md) 给出
$$
 NB\le D_b\le74NB .
$$
**在指定时长，剩下的是 $B=O(1/N)$。** 这是必要且充分的量级，不是已经得到的衰减率。局部预测输出只有四个实数，但历史及两个后验仍是全场的。在实际物理序列上还须证明这个平均上界，或拿到足够小的上端用于长盒斜率。若要求精确的数值系数，优先用 P2 的 $N\mathbb EA$ 或 J4a 同时区间。

## 两条线各推进了多少

|原问题|本轮能控制的量|缺口|
|---|---|---|
|实际参数 $h=L a$ 整条边带|[WP1–5](PROJECTED.md) 积分掉两副本错配的顶点 Haar。局部二阶替代的带符号费用误差 $O(n^{-1}\log^4 n)$，四阶替代在整条边带上响应的 $L^1$ 误差 $O(n^{-1/2}\log^7 n)$。对数阶可扩到 $1/(48\beta)$。|二阶中必须保留 $z^2\sum_eD_{1e}D_{2e}/4$ 及匹配时间耦合的改变。估计替换误差不能排除剩余峰。|
|真实角质量|[A1–2](PRESSURE.md) 以普通圆的方向压力曲率控制高度和角区绝对质量。对固定区间时间耦合比平均，角点高度为 $O(n^2)$，角质量为 $O(Vh^2)$。|$h=La$ 时后者仍为 $O(n)$。平均界也不能直接用于指定各向同性点。|
|不展开原缝|[J3–4](JOINT.md) 删四条边对 D 的影响恰为 $K_{01}-K_{h,1-h}+K_{hh}$，三个量都用有限预测窗。切向预测给角区绝对质量充分条件。|奇 b 需保留错开两步的参照几何，$K_{hh}$ 一般非零。切向预算未证。|
|坚持旧的单片信号|[L](LOOPS.md) 低端 $O(Vt^4/\beta^2)$ 加绕回尾。[WH](HIGH.md) 高端直接舍弃只需 $R\gg m\beta$，或把上界交给两段至 $4\beta$ 的条件预测。|第二段需要相邻片信息。不能从有界性等价推出原单片 $[\beta,\infty)$ 可丢。|
|实现|[四维实验记录](WILSON-RUN.md) 检查两种闭合、全部后验权与局部更新。零点逐顶点 Haar 平均消掉直接平方的假信号。|中间节点仍由链间差主导，不能报出 D 或物理缩放。|

## 现场 Codex 先做什么

1. 用下方脚本复算。冷查 J1 奇偶切口、P1 历史分布、WP4 两样本换律与 A2 的双边压力差。实验先保留零点和对照拓扑，再延长链并换种子，记录交叉估计、独立链差、热化与有效样本。中间节点不能截零。
2. **主测 P1。** 在真实目标两种方向、每个加细格按相同物理标尺布置。为每个历史存读数次序、切口、键、已读次数和累计源。该键的后验把时间面耦合减去已读次数乘 $\delta$，源加 $\sqrt\delta\sum Z_i$，不能把当前待测读数也加入历史。按轮次和位置分层报告 B 以及 NB。用 P3 做采样或 P4 做条件矩。现场需要补齐这些后验与历史误差。闭合上游时按 [LX1](../etd48-fixed-buffer-20270101/LENGTH.md) 用 $(4,T_0,8,32)$ 时间方向和 $(8,T_0,8,32)$ 第二轴的费用上端相加再除 $T_0$，与预定斜率比较。
3. **单独测边带。** 同时取 $h=0,L/n,2L/n$，按 J3 的三项给有符号差及同时区间。另用 WP 的有效作用测绝对质量，保留四阶和 (6) 的预算，不能以有符号差小替代。若两者冲突，先查端点变换、周长、错开步数与网格遗漏。

```python
from fractions import Fraction as Q
from probe import cost, degree, steps

def slope_upper(time_data, axial_data, length):
    # Each tuple is (V, beta, low_B, high_B) with simultaneous coverage.
    if type(length) not in (str, int, Q) or Q(length) <= 0:
        raise ValueError("positive physical length required")
    return sum(cost(*row)[1] for row in (time_data, axial_data)) / Q(length)
```

```sh
for f in high.py joint.py loops.py probe.py projected.py
do
  python3 -I -B "$f" || exit 1
done
g++ -O3 -Wall -Wextra -std=c++17 wilson.cpp -o /tmp/etd50-wilson
/tmp/etd50-wilson
```

理论状态为 PROVED-DRAFT 或 CONDITIONAL。数值为诊断。未做外部独立审稿、Lean 或四维生产认证。`P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING` 保持 OPEN。
