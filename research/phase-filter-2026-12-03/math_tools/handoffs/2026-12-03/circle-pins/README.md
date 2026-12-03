# 同一普通长圆上的三圆亲和度与平移亏量

2026 年 12 月 3 日，资料侧集中回件。主控 [thermal-return](../thermal-return/README.md) 的 GRAM (4)、CHORD (10) 及 AFFINITY (18) 经[独立核查](AUDIT.md)，未发现系数或位置错误。四词实际放在 $0,u,z,z+u$，两个差向量独立。相同能级内不计重数，原分离矩与相传递仍需保留。

**两项亏量现在可以共用同一普通长圆作为外层。** 设 $P$ 为 $N$ 圆对片律，$Q$ 为同一裸参数、同一空间的 $t$ 圆对片律，$P_z$ 移动长圆第二片。$D=1-H(P,Q)^2$，$\delta=1-H(P,P_z)$。每片去树后 $M=2N^3+1$ 根弦。按真实前缀均匀选一弦，令 $\bar Y_D,\bar Y_z$ 为[两条件样本组的交乘](ROW.md)的总体平均。则

$$
 D\le1-\exp[-2M\bar Y_D],\qquad \delta\le M\bar Y_z/4.
$$

| 部分 | 进展 | 仍须核查 |
|---|---|---|
| [逐块正平方](PINS.md) | 用普通 $(N+t)/2$ 圆的两条不等长弧可精确读 $-\log(1-D)$。只用长圆作外层时得上界 | 同一前缀、同一附加球面场、所有未读量先积分。原长圆的两片始终相对 |
| [有限单弦行](ROW.md) | 每次读数绝对值 $\le48\beta$。长圆固定物理平移无需真的改变接缝 | 仍须抽到另一个条件律，单次有界未消除 $M$ |
| [稀有前缀](CAP.md) | 单侧累计条件亏量在 1 截断，与整组亏量按绝对常数双向可比 | 每个小投影都相同仍有正损失的平移正核 |
| [强耦合](AUDIT.md) | $\beta\le.60$ 时长圆 $\delta\le2e^{-.03017N}$，$D$ 有对数短圆上端 | 仅固定格距 |
| [五圆扣项](BOX.md) | $6^3,\ \beta=2.510363$，新 80 条链、7680 帧，五种时间圆。旧曲率有两项显式非负扣除 | 真实试词的单向证据和曲率代入数分开。没有联合上端 |

**缺口。** 若在真实细化与扩盒的原次序取得 $\bar Y_D=o(N^{-3})$ 且 $\bar Y_z=O(N^{-3}Q_{\rm box}^{-2})$，便可接主控的 $3/C$。本轮没有取得这两个估计，亦未证明跨周期裸端点 $o(1)$ 接近。

## 独立复算

从项目或 ZIP 根运行。Python 3，NumPy，SciPy，mpmath，Lean 工具链在 `math_tools/lean/lean-toolchain`。C++ 重放使用 GCC 13.3、libstdc++，`-O3 -ffp-contract=off`。其他工具链逐字节一致性未验证。复算只在临时目录编译。

~~~sh
D=math_tools/handoffs/2026-12-03/circle-pins
OPENBLAS_NUM_THREADS=1 python3 -B "$D/check.py" --full --lean
OPENBLAS_NUM_THREADS=1 python3 -B "$D/check.py" --replay --jobs 5
python3 -B "$D/pins.py" chord 6 1/100000 1/100000
python3 -B "$D/pins.py" subtract 2 1/1000 1/200
~~~

后两条是有理演示。`chord` 取空间边长和两项逐弦总体上端，$D$ 采用 $1-e^{-x}\le x$ 的线性放宽。`subtract` 取 $X$ 上端和两个剩余亏量下端。`pins.one_row` 只算一行，调用方须提供正确的条件样本。默认复算包含 64 个前缀树、506 个低阶投影、360 组五圆恒等式、4024 个几何、36 个浮点转移核、512 组有界交乘和 6 组独立球面求积。求积为数值对照，未将浮点误差作严格区间。新 20 条、上游 14 条与 12 条 Lean 标量分别核准。

[预定方案](PLAN.md) · [原始读数](frames.csv) · [统计报告](measure.json) · [球面积分](radial.json) · [外部来源](SOURCES.md) · [分块卡](card.json) · [五圆卡](small-card.json)
