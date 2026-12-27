# 输入、复核顺序与否证边界

本卷复用本地项目内的历史与纸面证明。固定十月原件入口见 [R91 来源与版本](../../2026-12-13/physical-renorm91/SOURCES.md) 及 [R105 同群多段来源](../physical-segments105/SOURCES.md)。本卷未新增外部文献依赖。引用的原稿均从当前目录按相对路径读取，[INPUTS.sha256](INPUTS.sha256) 记录直接引用的前轮文件版本。下列推导均未重新形式化十月工程。

## 1　红外条件链

| 位置 | 实际输入 | 本卷新增步骤 | 仍需付的量 |
|---|---|---|---|
| [TABLE](TABLE.md) | [R86 真扭曲](../../2026-12-13/physical-confinement86/FLUX.md)、[横轴正谱](../../2026-12-13/physical-confinement86/LIMIT.md)、[R85 根比较](../../2026-12-12/physical-thermal85/ROOTS.md)、[R103 倍乘](../physical-rigid103/POWER.md) | 平移和电荷一起计重数，分母被群指数整除时中性投影保留 | 一般直接换时轴留下磁背景 |
| [ONCE](ONCE.md) | [TABLE](TABLE.md)、[R85 压强](../../2026-12-12/physical-thermal85/PRESSURE.md)、[R104 单次检验](../physical-ladder104/README.md) 的短轴伸长思路 | 中性短轴换向不付 \(\log\nu\)，一次中性纯度给显式普通初值 | 未找到满足门槛的实际尺度 |
| [BAND](BAND.md)、[CUBE](CUBE.md) | [R103 FLAT](../physical-affinex103/FLAT.md)、[R85 压强](../../2026-12-12/physical-thermal85/PRESSURE.md) | 不同轴用不同长度单位，正指数四阶差分恢复绝对误差 | 仅得固定正门槛，需真实中性短圆上端 |
| [GENERAL](GENERAL.md)、[SHIFTS](SHIFTS.md) | [R88 含磁背景的斜切](../../2026-12-13/physical-twist88/MSEAM.md)、[PRESSURE](PRESSURE.md)、[PREFIX](PREFIX.md) | 两个中性位移、保留时间方向的端点证书和曲率分段 | 未得原格两缝的累计上端 |
| [SHORT](SHORT.md)、[PAIR](PAIR.md) | [R104 INTEGER](../physical-integer104/README.md)、[R103 TRIANGLE](../physical-flataudit103/TRIANGLE.md) | 中性快时标支付带电动量，双副本总动量零的平方迹控制 | 单副本零动量不足作同一步 |
| [LOCAL](LOCAL.md)、[ANCHOR](ANCHOR.md) | [R102 原片核](../physical-tilt102/FOREST.md)、[原面集中](../physical-tilt102/MAGNET.md)、[两弧公式](../physical-tilt102/AFFINE.md) | 两种磁面和远端缝响应，或双标记的强端无中心费用 | 局部响应保留完整格点因子，须先比后取限 |
| 回传 | [R100 BRIDGE](../physical-roofaudit100/BRIDGE.md)、[R88 CUBIC](../../2026-12-13/physical-scale88/CUBIC.md) | 只交回普通谱严格有限初值，继续沿原提取取各指定支撑相 | 没有把中性第二根直接认作原相隙 |

## 2　小物理空间的另一条链

* [JOINT](JOINT.md) 从 [BANDS](../physical-segments105/BANDS.md) 的真实粗带、[多段联合律](../physical-segments105/TRANSFER.md)、[固定角值和有界动量窗](../physical-momaudit105/SHARP.md) 出发。在 [R89 中心作用](../../2026-12-13/physical-real89/HOLONOMY.md) 和 [R104 同格换算](../physical-curvature104/README.md) 中同时保留平移与中心元。先固定各个有限分母，按整数恢复排混叠。
* [DETERMINANT](DETERMINANT.md)、[PRIMITIVE](PRIMITIVE.md) 在 [SEGMENTS](../physical-segments105/SEGMENTS.md) 的同一真实正核上换末端酉闭合。中心二周期在有限维角度图中的计算可与 [R104 ATLAS §14](../physical-atlas104/README.md) 交叉核对。本卷未调用它以辅助群构造六周期的过程。实际短圆的粗作用只来自同群普通带核。公共标量由 [SCALAR](SCALAR.md) 使用 [TREE](../physical-momaudit105/TREE.md)，或直接用真实矩阵稿的 [精确每步数](../physical-matrixwell105/README.md) 和 [TRANSFER (23)](../physical-segments105/TRANSFER.md)。在后一路线仍须计频率格和误差。
* [SPLITTING](SPLITTING.md) 对比分角色的真实热权，给零动量和全动量排序的临界值反侧。首个中性严格导数另用 [R104 同群 RETURN](../physical-bend104/RETURN.md)。纯磁判读使用 [R89 静态磁谱](../../2026-12-13/physical-real89/HOLONOMY.md)。
* [WINDOW](WINDOW.md) 的真实标签矩使用 [R105 PRODUCTS](../physical-gapaudit105/PRODUCTS.md)、[RECTANGLE](../physical-gapaudit105/RECTANGLE.md)。[MOVING](MOVING.md) 另用 [全部空间圈图](../physical-momaudit105/ATLAS.md)、[跨空弧衰减](../physical-momaudit105/WINDING.md)。只有对 \(O(\log H)\) 段的比较使用绝对任意负幂误差，在 \(O(\sqrt H)\) 段使用真实算子乘积。
* [CONTROLS](CONTROLS.md) 的反向检验分别使用 [R99 紧圆群](../physical-bridge99/ABEL.md)、[R100 光子整数表](../physical-ir100/BLOCKS.md)、[R105 FORK](../physical-irfork105/FORK.md)。这些对照保留的条件彼此不同。最后一个通过所有非零中心二周期的首项检验，仍含辅助直和块。

## 3　建议独立复核

1. 对 (N26) 核实斜切时两个保留磁值与一个电平均，尤其重读时的沿 \(T\) 补偿。对 (N41) 各自用三阶和五阶循环中心核对分母 \(p,8p\)。
2. 对 (N56) 直接按四元数背景重数和空间零波数的时间乘积复算 \(4/2\) 及 \(1/4\)。若遗漏有限稳定子或误删时空无谐模图中的空间零波数，绝对首系数会变。
3. 对 (N67) 先分别计算全未标记词的第一次幂和两类相遇的平方估计，再取奇异值。对 (N72) 检查快变量插入数，若 \(j\) 个标记都作快窗口，原空弧论证不能给声称的动量指数。
4. 检查原时间 \(u_n\) 与 \(u_n S_p\) 同时放大时，[LOCAL (N47)](LOCAL.md) 的两组条件概率之比是否有满足 (N41) 的原格估计。上述小空间、有限矩阵和反向试验均未提供该估计。

复算命令和输出见 [README](README.md)、[CHECKS.txt](CHECKS.txt)。从本目录可用 `sha256sum -c INPUTS.sha256` 核对直接前置稿。
