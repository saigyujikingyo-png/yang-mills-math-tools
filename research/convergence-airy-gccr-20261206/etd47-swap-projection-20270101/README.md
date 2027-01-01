# ETD47 · 交换损失的分离与固定盒回攻

2027-01-01 · 接 [ETD46 AX4](../etd46-fixed-rectangle-20270101/RECTANGLE.md) · [来源、障碍与计数](EVENT-LEDGER.md) · [复算记录](REPLAY.json)

**现场先做同一对场的消元前后比较，再做正反配对的完整扫描。** 这轮在目标参数得到一个直接可检验的结论。真实 SU(2) Wilson 两份独立周期场，交换一个时刻的全部空间键，保留时间键和其他片。空间各周期均偶、所有周期至少 4。记 $V_s$ 为空间格点数，当 $\beta\ge2.299188$，
$$
 W_{\rm raw}\le \mathcal A_{\rm raw}
 \le e^{-0.011629 V_s}\mathcal A_{-J}
 \le e^{-0.011629 V_s}.
$$
$W$ 是期望接受率，$\mathcal A$ 是亲和度。J 只含前后邻层中特定的空间键，未删掉待换片本身。第一次消元已能去掉至少 $0.011629V_s$ 的亲和负对数。该损失不应计入物理长程衰减。证明见 [SE1–5](SEAM.md)。

|空间截面|裸换接受率上界|消去 J 后亲和度至少放大|
|---|---:|---:|
|$4^3$|0.476|2.10 倍|
|$6^3$|0.082|12.3 倍|
|$(Tn)(8n)(32n)$|$\exp(-2.977024Tn^3)$|$\exp(2.977024Tn^3)$ 倍|

这些是解析界，不能作为实测值。上界不约束已积分有效核的接受率。两小盒若为 $L^3\times288$，表中 V 是一个时间片，样本是两份独立同律的完整场；不能把同一条轨迹的相邻帧当作独立副本。此轮没有读取或重跑生产轨迹。

## 从有限格到无穷远要检验什么

普通四维各向同性正作用。沿用 [AX 第 0 节](../etd46-fixed-rectangle-20270101/RECTANGLE.md) 的物理尺寸、时钟、实际 Gauss 平均、冻结 B、时间对径片 $U,V$ 及同一历史。固定物理菜单和 T，先加细、扩外盒、取层限，最后令 $T\to\infty$。目标仅为排除 $\log K_T\ge\gamma T$ 的指定薄层分支。以下按已经拿到的输入选一条即可，不要循环支付。

|可提供的输入|数学接口|仍欠的关键条件|
|---|---|---|
|短圆一臂可作少数类，类内单向交比受控|[SG2–3](SWAP.md) 免去秩与四臂尾费|长盒 A0，或 [QA2](POSTERIOR.md) 的后验谱质量及余量|
|短圆一臂对数拟合费 D、短圆亲和 A、长盒后验亲和 a|[AR1–3](ARM.md) 改用单臂边缘和可核验的上下界，免 A0|两个亲和各有正下界，D 有界或合格下尾，秩代价可付|
|可在同一记录 B 下独立重抽两份场|[QA3](POSTERIOR.md) 以两组双份的联合最小值 W 给 $K_TW\le1$|真实保留坐标与有用的交换，不得分别归一|
|能拿到两份真全场，能在改变后的作用下更新隐藏键|[PA1](PATH.md) 直接以有界路径读数的均值 b 给 $K_T b\le1$，或分开测 AR 的两个亲和|投影记录必须正确，起点和反向核必须满足合同，读数须有定量下界|

若直接检验 $K_T b\le1$，足够条件为 $-\log b=o(T)$，或其增长率严格小于待排下端。路径转移的效率可以另外用 [DC1–2](DISCRETE.md) 的有限方向相关量核对。此处的 Markov 更新作用于估计过程，物理谱始终定义在原传递上。

## 现场最小实验

1. 按 `read(replica,(t,x,y,z),mu)` 读取未固定规范的正向键。时间方向为 0，单位四元数实部在前，$ij=k$。先核对现场 SU(2) 矩阵映射、面方向及 Wilson 半实迹。原格张量若按空间在前存储，需要显式转轴。用两个副本，绝不复制同一构型当第二份。
2. 在同一对样本上做 SE 对照。`raw` 与 `marginal` 返回对数比、Metropolis 和双曲正割读数的区间。保留原始逐对值。单对没有单调性要求。只有总体均值受 SE 的亲和比约束。
3. 做 PA1。以下例子在两个副本中保留时间 0 和时间对径片的所有空间键，交换后者。另做短圆方向置换得到 $A_x$，或在长盒改成只保留 B 和 V 得到 a。若记录选错，不能改标签后复用。
4. 同一独立配对比较不同中间层数与更新预算，报告路径得分分布、样本误差、初始律误差及每次成本。预先固定统计方案。优先使用 `sweep=True` 的正反全扫对照。[SC1–2](SCAN.md) 证明在指定条件下独立有放回的单键扫描即使总提议数达到固定倍体积，也可能因未触及的邻域而必然失败。完整扫描只解决覆盖。
5. 若长盒后验亲和能保住，再在短圆 $(4,4,8,32)$ 做 [AR3](ARM.md) 的单臂缩放。先取 $w=2,d=a_{\rm width}=1$。交回 $n,\beta,T,R,D$ 或下尾、两亲和方向界、$\Delta$ 和首要误差项。若条件无法认证，明确写 UNKNOWN。不得把熵对偶下界当作上界。

```python
from itertools import product
from seam import from_numeric
from wilson_path import bridge

def compare(shape, read, levels, sweeps, seed):
    nt = shape[0]
    if nt % 2:
        raise ValueError("need opposite time slices")
    v = nt // 2
    exact_inputs = from_numeric(shape, v, "2.299188", read)
    hidden = [(z, i) for z in product(*(range(k) for k in shape))
              for i in range(4) if i == 0 or z[0] not in (0, v)]
    path = bridge(shape, v, 2.299188, read, hidden, levels, sweeps, seed, sweep=True)
    return exact_inputs, path
```

[seam.py](seam.py) 名称中的数值输入指储存后按方向归一的浮点坐标，误差范围见 SE5。[wilson_path.py](wilson_path.py) 是浮点参考实现，便于和现场 C++ 或 GPU 重写逐步核对。上面的全表和参考程序不适合直接铺满大盒。`sweep=True` 时每个中间温度执行指定轮数，随机选顺序或逆序。`sweep=False` 时每层参数是提议总数。

## 控制组和证据范围

[WG](axis47.md) 从实际开带保留末端 Haar 平均，在 $\beta=0.24,n=128,T=64$ 的强耦合控制给 $K_T-1<10^{-95}$。借外部预印本的单键锐常数可到 $\beta=0.28$。目标参数下逐伙伴最坏行和至少 8.047158，不继续用这条收缩作外推。可选 [WG5](axis47.md) 的按行交比与介入式端点响应。

本组所有数学推导为 **PROVED-DRAFT**，外借加强和限序应用为 **CONDITIONAL**。现场输入及 `P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING` 仍 **OPEN**。没有证明弱耦合的有效亲和度不消失，没有构造连续理论，没有得到四维质量隙。未经 Lean 与外部独立评审。未改历史证书。

在本目录用 Python 标准库复验

```sh
for f in arm.py axis47.py direction.py paths.py posterior.py scan.py seam.py swap_check.py wilson_path.py
do
  python3 -B "$f" || exit 1
done
```
