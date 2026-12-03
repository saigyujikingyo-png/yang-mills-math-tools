# 原 Wilson 超阶损失、倍圆旋转与第三项热权

2026 年 12 月 3 日。这里的推导覆盖不同条件信息和不同格族。没有证明各向同性连续谱隙。优先结论如下。

| 任务 | 本轮结果 | 验收边界 |
|---|---|---|
| [真实匹配的高阶损失](ORDER.md) · [角度与总量](ANGLES.md) | 同一 \(P^dz\) 上，单边和 \(L\)、两边混合差成本 \(F\) 给 \(J_r\le F/(2r-1)\) 和物理损失下端 \(4d(cL-F/r)/((r+1)\|z\|^2)\) | 仍需同一波的下、上端。真实后验与整墙正交展开不得互换 |
| [集中性反例](CONCENTRATION.md) | 原 SU(2) 真空中，零动量剪切波可使所有合格掩码失明，整墙方差仍趋一。平滑像可任意逼近 | 反例允许换源，平滑保留率会衰失。固定低能态仍待证 |
| [球帽余量](CAPS.md) · [外侧多一根电键](EXTRA.md) | 折叠倒数似然比，四步两档下端升级为 \(.436408514B+.245956122T\)、\(.346271926B+.226367679T\)。开放列相邻路径的指数从 \(3/2\) 降到 \(11/8\) | 球帽用真实边缘，外电键用开放列，两个下端不相加 |
| [零中心旋转](ROTATION.md) · [真实切换](SWITCH.md) | 先倍圆，必要时加短圆区间。局部标签更新在 1,536 帧中冻结。用降缝强度的副本梯实现零端刷新后返回物理端 | 20 个新种子仅诊断，未取得可用于联合排除的旋转标签置信下端 |
| [第三个遗漏热权](WILSON.md) | 保留零动量词时，第三项外部下限在两格分别大于 \(2.05565\,10^{-15},3.21578\,10^{-29}\)。零动量剪切内部亦有独立四维下限构造 | 量小。原字典、外部谱和改变后的字典分别结算 |
| [无纯度局部物理桥](BRIDGE.md) · [真实前缀响应](LOCAL.md) | 一个传播桥行或有泄漏上端时的九行充分条件。共同起点独立内扫的有界响应可乘 \(3/4\) | 需覆盖遗漏方向，不能移植原波及传播波的门槛 |
| [真前缀](PREFIX.md) · [同圆修正](CIRCLE.md) · [三矩读法](MOMENTS.md) | 给公共混合噪声的交叉核、分母尾界、带符号同圆修正，以及无旧支撑上端时的七次正行 | 旧原五次行有负对照，热圆的核比仍待实测 |

## 复算

从仓库工作区或独立包根运行。快速版需 Python 3 标准库，`--lean` 使用 Lean 4.32.0，`--numeric` 和中性原梯重放另需 NumPy、SciPy。所有命令只读研究输入。重新编译只写系统临时目录。

~~~sh
p=math_tools/handoffs/2026-12-03/shear-third-floor
python3 -B "$p/check.py"
OPENBLAS_NUM_THREADS=1 python3 -B "$p/check.py" --lean --numeric
python3 -B "$p/rotation.py" --purity 3/25 --double-label-low 106/175
python3 -B "$p/rotation.py" --purity 1/4 --double-label-low 9/34 --short-label-high 1/6
python3 -B "$p/match.py" --c 1 --single-lower 1/16 --pair-upper 0 --norm-upper 1 --m 4 --d 2
python3 -B "$p/pilot.py"
python3 -B "$p/pilot.py" --rebuild --jobs 4
python3 -B "$p/upstream.py" --fetch
~~~

`rotation.py` 的例子均为判据演示。标签概率按三个旋转等先验输入，不能传入 \(R_i\) 本身。`match.py` 的参数例是代数对照，非生产测量。生产点 `--c` 用已证的 .027316896864 或 .016103383463。`--single-lower`、`--pair-upper`、`--norm-upper` 分别为同一匹配下 \(L,F,N\) 的联合端点。两侧的时间臂按 [原场合同](ORDER.md) 取样。`--m` 是匹配边数。默认取使二阶行最大的整数尺规，并与 \(cL/m\) 取大。所有 `Nplus` 是按输入的 \(N_+\) 计。`certified` 只指给定输入推出目标，数据来源及共同事件须另查。若 `compatible_with_smoothing` 为假，应回查输入。\(d>512\) 时用 \((1+1/d)^d\) 的前 13 项给保守的光滑上端。

如本机已有 [slow-bridge-transfer 的 57 项固定包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/slow-bridge-transfer-2026-12-03)，可另加 `--archive /path/to/slow-bridge-transfer-2026-12-03.zip` 重放 32 梯。SHA256 应为 `ec2650070d556afcd8cc632beb84afd46fe1f245040ea60e26707344077436d1`，仅从该包取数据。完整工作区可改用 `--replay`。既有拟合的平衡假设不由散列复核证明。

[复核范围及来源](AUDIT.md) · [数学工具卡](card.json) · [15 份上游固定索引](index.json) · [36 项 Lean 标量](Third.lean) · [匹配及谱端报告](more.json) · [球帽报告](caps.json) · [旋转对照](rotation.json) · [原始切换记录](switch.json.gz)。
