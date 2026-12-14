# 本轮用到的输入与可证伪处

数学结果按本项目的纸面历史、完整 Gauss 迹及其联合极限叙述。本目录未校改或独立形式化上游工程。

## 本地推导的依赖

| 本轮项目 | 采用的输入 | 复核时容易混淆的地方 |
|---|---|---|
| [COUNT](COUNT.md) 的所有截面零能根 | [R86 SPARSE](../../2026-12-13/physical-confinement86/SPARSE.md)、[FINITE](../../2026-12-13/physical-confinement86/FINITE.md)、[COMPONENTS](../../2026-12-13/physical-confinement86/COMPONENTS.md) | 只在严格平坦的辅助 \(C\) 场上取势。真实坏边整体作规变。必须数全部修补，按投影后的三元组作轨道商 |
| [GAP](GAP.md)、[ALL](ALL.md) 的割与近首根 | [R91 SUFFIX](../../2026-12-13/physical-renorm91/SUFFIX.md)、[SLICE](../../2026-12-13/physical-renorm91/SLICE.md)、[GAUSS](../../2026-12-13/physical-renorm91/GAUSS.md)、[BANDS](../../2026-12-13/physical-renorm91/BANDS.md) | 对所有图的两侧比较，必须先补回截断球内的逆换元。零测的图交点靠周围的参数球作小流量判断 |
| [TWIST](TWIST.md)、[OPEN](OPEN.md) 的近真空定位 | [R91 DET](../../2026-12-13/physical-renorm91/DET.md)、[TORUS](../../2026-12-13/physical-renorm91/TORUS.md)、[SHAPE](../../2026-12-13/physical-renorm91/SHAPE.md)、[SMALL](../../2026-12-13/physical-renorm91/SMALL.md)、[MOMENTS](../../2026-12-13/physical-renorm91/MOMENTS.md) | 长辅助格保留至少一条真实空间角。近真空试函数用开链比较，避免 \(\sqrt B\) 放大路径误差 |
| [COLD](COLD.md) 的固定有理空间倍率 | [FOLD](../physical-bend104/FOLD.md)、[RETURN](../physical-bend104/RETURN.md)、[R91 RECTANGULAR](../../2026-12-13/physical-renorm91/RECTANGULAR.md)、[THERMODYNAMICS](../../2026-12-13/physical-renorm91/THERMODYNAMICS.md) | 只用 FOLD 单步互换和 RETURN 的实截断估计。这里不需要解析束宽度。给定整个末层后的独立性不能直接替代局部单带条件核 |
| [SECTOR](SECTOR.md) 的分支短迹 | [R89 COMPONENTS](../../2026-12-13/physical-real89/COMPONENTS.md)、[R91 COLLISION](../../2026-12-13/physical-renorm91/COLLISION.md)、[UNIFORM](../../2026-12-13/physical-renorm91/UNIFORM.md) | 要能由同一条原片的特征坐标读回分支。镜像弧用同一个 Gram 核，先在远端放标记 |
| [SHARP](SHARP.md) 的小区域上下端 | [R91 CLOCK](../../2026-12-13/physical-renorm91/CLOCK.md)、[SCALING](../../2026-12-13/physical-renorm91/SCALING.md)、[R83 CELLS](../../2026-12-12/physical-rg83/CELLS.md)、[SWAP](../../2026-12-12/physical-rg83/SWAP.md)、[R90 SPARSITY](../../2026-12-13/physical-infra90/SPARSITY.md) | 同裸值直接比较不同盒的原边，不借裸参数连续性搬运可测事件。比值 \(K\) 只允许到指定的缓慢增长上限 |
| [SEED](SEED.md) 的一次条件 | [R83 SPECTRUM](../../2026-12-12/physical-shape83/SPECTRUM.md)、[AXES](../../2026-12-12/physical-shape83/AXES.md)、[R85 RECTANGLES](../../2026-12-12/physical-thermal85/RECTANGLES.md)、[R86 FORMS](../../2026-12-13/physical-confinement86/FORMS.md) | 普通原谱按真实整数重数作极值。减去固定零能下端以后，仍用原表上无限体积和指定相的接口 |
| [FORK](FORK.md) 的反向对照 | [紧光子](../physical-ir100/BLOCKS.md)、[R104 曲率](../physical-curvature104/README.md)、[同群导数](../physical-bend104/RETURN.md) | 高阶物理导数依赖同一组实形状及窄、宽解析估计所允许的阶数。固定比例四维放大与固定空间单独冷却各自取限 |

## 外部核对

读取 2026 年 12 月 13–14 日项目共用的 48 小时公开源缓存，包含 GitHub、INSPIRE、arXiv 两栏及 OpenAI、Anthropic、DeepMind 所列数学仓。未从这些代码或报告引入新的数学前提。另定向核对以下两份原文。

* [Mariia Anosova、Christof Gattringer、Tin Sulejmanpasic，Self-dual U(1) lattice field theory with a θ-term，arXiv:2201.09468v1，§2 式 (6)–(10)](https://arxiv.org/pdf/2201.09468v1#page=4)。[期刊版 DOI](https://doi.org/10.1007/JHEP04%282022%29120)。采用闭整数二形式、单位立方约束及相应的 Fourier 积分。以 \(A^e=2\pi\theta,\ \beta_\gamma=1/(2\pi)\) 代入无拓扑角部分，得到 [LOCAL (11)](LOCAL.md)。本轮单独计算原格余体积、同时有占用和空立方的正核、两块相对归一。该模型有附加变量，不能用作原非阿贝尔单面 Wilson 价的冷端结论。最小测试见 check.py 的 photon_and_twist。
* [Ning Bao，Confinement as Decoding: Higher Form Codes and Lattice Yang–Mills Theory，arXiv:2608.02452v1，§14.1–15，特别是定义 15.1 和定理 15.2](https://arxiv.org/pdf/2608.02452v1#page=34)。取其对有限缺陷源和谱完备性的区分作反向检查。若只控制某类缺陷相关，仍要核实非真空的每个开谱窗都有正重叠，且统一指数在相应格距和体积下保留。本卷没有从该文引进任何未证重叠。最小反例是把读数限制在 [FORK](FORK.md) 的 \(Y\) 块，它在另一整块谱上恒零。故 [ALL](ALL.md) 直接用前 \(m+1\) 根的整个实空间构造试函数。

## 独立复核时优先攻击的三步

1. 保留 (66) 的同端粗、细标记重新作一次 FOLD (50) 的条件散度展开。若第一参考因子仍读取另一条带，(67) 与 COLD §1 的局部回传需要改写。
2. 对任意两个底中心化子维数不同的图，在同一个真实平坦背景上核对非谐精度的有限秩差。对时间元不在单位分支的空间中心点，另按 GAUSS (G9) 核对零空间频率上的删模数。两种换图的证明不互相代替。
3. 在 [SHARP §1](SHARP.md) 用独立随机数重新产生镜像格胞。只有第一方向的完整读锥可以直接保留在实际推前层。若把其他方向也强行认作同一高斯会多用反射协变性，因此正文保留了 16 类。
