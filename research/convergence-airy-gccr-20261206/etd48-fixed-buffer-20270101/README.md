# ETD48 · 固定物理缓冲层的交换费用与长盒斜率

2027-01-01 · [接 ETD47](../etd47-swap-projection-20270101/README.md) · [AX 主线](../etd46-fixed-rectangle-20270101/RECTANGLE.md) · [复算](REPLAY.json) · [研究记录](EVENT-LEDGER.md)

**现场优先测三盒的面元差，同时用双周长圆区分对径费用和额外的近层费用。** 这里有两个量词。第一，固定物理盒和正物理距离，加细时费用是否有界，能否收敛。第二，完成这一极限后，单位长度费用能否低于待排分支的斜率。前一个问题的肯定回答本身不能解决后一个。

## 固定物理距离

普通 SU(2) Wilson 周期场，两份独立平衡样本。时间共 $2L$ 步，交换 0 片全部空间键。保留 $\pm k$ 及外部，内侧时间键和其他内片积分。记亲和 A、费用 $F_{k,L}=-\log A$，$Z_j$ 是首根归一的时间热迹。$a$ 为格距，$ka\to d>0$。在同一空间盒上

$$
 \log Z_{2L}\le F_{k,L}\le2\log Z_{2L}+4\log Z_{2k}
 \le 6F_{k,k}.
$$

|结论|证明和未付输入|
|---|---|
|固定层数 k 失败|[FL](FLOCK.md) 与 [FX](EXTRA.md) 给出证明草稿。三空间格数都趋于无穷，裸参数在正紧集内，时间周期可变，则整片交换亲和趋零。没有速度。|
|固定物理厚度，普通 Wilson 原律|[TR](TRACE.md) 在有限格给上述界。固定裸强耦合 $\beta<\sqrt{12}/14$ 时费用趋零。目标弱耦合轨道的短圆热迹一致界仍待证。|
|逐层到底拿回多少|[TW](TOWER.md) 在一条 $4L$ 真圆上分解超额费用，给正反路径可测的双向界。无需逐格累加误差。|
|从有界到全序列收敛|[CE](CELLS.md) 用对径同类交换控制有限表近似、取整及端点合并。[NX](TESTS.md) 给出同谱不同费用等三个反例。|
|自由场可解基准|[GF](FREE.md) 在固定正 d 得到有限极限，整齐网格误差 $O(a^2)$。若 $d\downarrow0,k\to\infty$，每个实极化的单位体积费用渐近 $\pi^2/(768d^3)$。无质量去零模和正质量在固定盒均可稳定。|

## 固定盒接到任意长度

[LX](LENGTH.md) 在原作用上证明，令 D 为 $(4,T_0,8,32)$ 时间对径交换费用，E 为 $(8,T_0,8,32)$ **第二轴**对径交换费用，单位均为物理长度。两者均按对径边缘律定义。若 $K_T$ 为 AX0 的时间归一热迹，则

$$
 \forall T\ge T_0,\qquad
 \frac{\log K_T}T\le\frac{D+E}{T_0}.
$$

不需要把长盒拟合成直线。若亲和下界 $h_t,h_x$ 满足 $-\log(h_t h_x)<\gamma T_0$ 并在规定限序下有余量，则直接排除对应线性分支。也可用 LX2 加倍几次物理时间改进。这里的 $\gamma$ 来自上游分支，不能由本次样本反选。即便排除此分支，完整物理质量间隙仍 **OPEN**。

## 现场 Codex 的最小复算

1. 先定共同物理标尺、$\beta(a)$、$T_0$、加细序列及上游斜率。建议先以 $T_0=8$ 检查方向。令 $n=1/a$。三盒按时间在前分别为 $(4,8,8,32)n$、$(8,8,8,32)n$、$(8,16,8,32)n$。这是计算菜单，不代表已有这些样本。既有 $4^3\times288$ 和 $6^3\times288$ 的单个裸参数不能代替这条序列。
2. 同一 u 节点取三盒全向面元均值与同时覆盖区间，按 [LX3](LENGTH.md) 积分。网格过粗先报告区间宽度。只要每个有限格有可靠界，便可直接用到该格上的所有更长盒。加细的一致余项另证。
   若体积抵消使区间过宽，可用 [CR](CROSS.md) 将每个对径费用写成两处接缝之间的连通响应积分。先测对角线的非负协方差，角长若能压到直角以内即可给下端。需要另采插值场，不能复用未改作用的单组态。
3. 若有独立真场对，在前两盒用 [PA1](../etd47-swap-projection-20270101/PATH.md) 交叉验证 D 与 E。第二盒换轴时同时换键方向。得到严格正的两亲和下界才能调用 `one_box`。如仅有路径平均分数，先校正初始化、相关性与统计误差。
4. 第二盒正好也是 TW 的单份双周长圆。对同一平衡起点跑 $k=n,\,2n$ 以及可用的中间厚度。比较不同层数与全扫预算，返回 R、S 的期望区间。$k=2n$ 是恒等校验。要求 $S$ 的上端离开 1，或 R 有正下端。此时控制的是 $F_{k,2n}-F_{2n,2n}$，必须再加 D。扩大路径后的后验不能当成原始各层的共同逆鞅。
5. 若需证明极限唯一，另在 $2b$ 圆给出固定物理标签联合表、类质量和同类交换下端。先看 CE2 的误差是否能随分辨率消失。若不能，交回占误差最大的类或区间，保持 UNKNOWN。

```python
from length import three_boxes, one_box
from tower_path import observe

def handoff(n, beta, rows, read, seed, ht=None, hx=None):
    # T0=8. Supply exact decimals as strings or Fractions.
    # rows: u, low1, high1, low2, high2, low3, high3, starting at u=0.
    # read((t,x,y,z),mu): unit quaternion of one field on the SECOND box.
    shape = (4*n, 8*n, 8*n, 32*n)
    slope = three_boxes(shape, 8, rows)
    if ht is not None and hx is not None:
        slope = min(slope, one_box(8, ht, hx))
    shape2 = (8*n, *shape[1:])
    path = {k: observe(shape2, beta, read, k, 2, 1, seed+k)
            for k in sorted({n, 3*n//2, 2*n})}
    return slope, path
```

`rows` 末节点应为 beta，配合相同的物理线和空间盒。函数将上界和单场诊断分开返回，不会由一条路径构造置信区间。`tower_path.py` 为标准库浮点参考，非大体积生产内核。所有脚本在同一目录执行。

```sh
for f in checks.py length.py cross.py flock.py free.py tower.py tower_path.py
do
  python3 -B "$f" || exit 1
done
```

**状态。** 解析结论 PROVED-DRAFT，物理应用 CONDITIONAL。未读取生产轨迹，未完成目标四维弱耦合一致界、独立同行外审或 Lean 形式化。主门 `P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING` 保持 OPEN。
