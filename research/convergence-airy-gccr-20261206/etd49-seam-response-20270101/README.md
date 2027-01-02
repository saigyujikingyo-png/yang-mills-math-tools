# ETD49 · 双接缝的集中、弱耦合角窗和费用控制

2027-01-01 · [接 ETD48](../etd48-fixed-buffer-20270101/README.md) · [研究记录](EVENT-LEDGER.md) · [隔离复算](REPLAY.json)

**目标轨道仍 OPEN。** 固定物理盒，$n=1/a$，时间格数 $2b$，$ba$ 固定。普通四维 SU(2) Wilson 真圆保留所有 Gauss 平均，原参数响应为 $C_a(s,t)=\partial_{st}\log Z_a(s,t)$，对径换片费为 $D_a=\tfrac12\int C_a$。原插值按 [CR1](../etd48-fixed-buffer-20270101/CROSS.md) 线性改变两道缝的对数权。必须分别检验 $D_a$ 有界、$\int |C_a|$ 有界和原参数的一致可积性。**要接到 [LX](../etd48-fixed-buffer-20270101/LENGTH.md)，只需要第一项的定量上端。**

## 已经能判的部分

|范围|结论与证据|
|---|---|
|普通 Wilson 任意有限格|[WE](EDGE.md) 原插值在两个同向角严格为正，在两个交叉角严格为负。边积分等于两种热圆的时间面元差乘已知因子。|
|固定强耦合 $\beta<\sqrt{12}/14$|[UI3](UI.md) 原插值的响应在全域一致趋零。|
|$\beta\asymp\log n$ 的弱耦合序列|[WC1–5](CORNER.md) 每个角边长 $c/n^3$ 的正方形中绝对质量为 $o(1)$。删掉全部相同宽度的边带，对带符号费用只造成 $o(1)$ 误差。对宽度 $1/n$ 的峰和其余区域尚无全域结论。|
|只要求 $\beta\to\infty$|[W](WIL.md)、[WT](TWIST.md)、[SP](SPREAD.md) 给同一原 Wilson 律的发散反例。固定形状 $\beta/n^{19/2}\to\infty$ 已足够。该轨道未固定重整化标尺。|
|正质量高斯对照|[GC](GAUSS.md) 原参数上有严格端点集中，费用仍收敛。四块换元后可一致求积。单模 n=4096，1024 点原网格得 0.00012835，换元后为 0.27226145，解析值 0.27234147。|
|保持物理费用而改变插值|[PC](POSITIVE.md) 每道缝用一个全局标签混合整核。该路径的响应非负，最大值恰为 $e^{2D_a}-1$。只有对这条新路径，控费用就等价于控一致可积性。|
|绕开插值直接控费|[TH](THERM.md) 一份普通真圆上，两种对径片预测的平方差积分 J 有固定正比例落在有界区间，当且仅当费用一致有界。强、弱观测尾已估计，增长中的中间窗未闭合。|

**文献核正。** [Bhattacharjee 等 v3，2026-11-26，第 20.1 节](https://www.preprints.org/frontend/manuscript/5d32494805c6a439438e12fb9593307a/download_pub#page=194) 的引理 20.1、命题 20.2 已给四角及连通响应积分。与 CR 共享端点的 Haar 实现须区分，具体见 TH0。未把公式当成首创，也没有从该文的有限耦合结论推出本项目的弱耦合目标。

## 现场 Codex 优先顺序

**先验证求积会不会漏峰。** 固定实际标尺及共同 $\beta(a)$，在目标时间圆和转轴后的第二个盒上分别做。先按 WE 核对符号及时间面元方向。用相同预算比较原网格、GC3 的四块网格、再多一层加密。报告四角、边带、内部的带符号和绝对质量。除非有单元余项，网格间接近仍是诊断。先用自由场回放检验节点和 Jacobian。WC 的渐近式没有给出可直接在中等裸参数套用的常数。

**要判原插值。** [response.py](response.py) 的 `tail` 输入同时覆盖的 $\log Z$ 区间，给出 UI1 的单元尾质量下端。固定参数阈值 M，逐格细分，再看随 n 增大的最坏结果，最后增大 M。若能从对角获得积分上界和分段半弧长上界，再用 UI2 的内点短桥求归一 Gram 下端，`gram` 同时返回亲和下界和全域二范数上界。返回 None 表示输入不足。不能把原作用的四角公式挪到独立重抽的中间律。

**要判长盒斜率。** 直接用 [therm.py](therm.py) 做 TH5 条件重抽，优先验证嵌套的两种预测风险。节点输入依次为观测时间、未给 X 时的风险上下端、给 X 时的风险上下端。两类风险分别非增，差的积分给 D 的上界。计入观测窗两端尾量和全部置信余量。若分位数优于均值，再做 TH2–4，同一路径的噪声按增量累加。此处的 t 是观测信噪比，与两道缝的位置及物理时间无关。沿 [LX1](../etd48-fixed-buffer-20270101/LENGTH.md) 两个方向分别交回上端，和除以 $T_0$ 后对比上游预先给出的斜率。

```python
from fractions import Fraction as Q
from therm import mean_bounds

def rate_ceiling(time_rows, time_tail, axial_rows, axial_tail, T0):
    # One common refinement, real inputs with simultaneous coverage.
    if type(T0) not in (int, str, Q) or Q(T0) <= 0:
        raise ValueError("positive physical length required")
    _, D = mean_bounds(time_rows, time_tail)
    _, E = mean_bounds(axial_rows, axial_tail)
    return (D + E) / Q(T0)
```

以上计算分别使用 $(4,T_0,8,32)$ 的时间对径和 $(8,T_0,8,32)$ 的第二轴对径。输入单位按物理长度。`mean_bounds` 只整合已给出的同时区间，不会从一条链自动生成置信区间。时间网格必须与各自提供的尾上端对应。

## 核验边界

六个脚本仅用 Python 标准库。`response.py` 及 `therm.py` 的区间预算支持精确有理输入，模拟及浮点诊断另计。解析结果均为 PROVED-DRAFT 或 CONDITIONAL。未做四维生产采样、外部同行审稿或 Lean。重点冷读 WC2 块下界、SP1 全圈投影、SP3 最后一层、TH3 弱观测的局域规范消去。主门 `P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING` 保持 OPEN。

```sh
for f in corner.py gauss.py response.py spread.py therm.py wil.py
do
  python3 -B "$f" || exit 1
done
```
