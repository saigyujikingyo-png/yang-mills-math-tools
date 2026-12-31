# 来源与依赖界线

固定 [OpenAI-YM-20261028 的 3456e5e7 提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。行号均相对该提交的 `YM/`。本目录 [sources.sha256](sources.sha256) 留 38 份 Lean 文件的指纹，已与随上游提供的 `SOURCES.sha256` 对应项复核。此为原件定位和完整性核对，不表示重编译了上游，也不表示本页以外的新推导在 Lean 中形式化。

## 原件入口

|源码|本轮所用输入|
|---|---|
|[Independent/ConstructionRun 14–31](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L14-L31)|原见证的选择|
|[R2I/Campaign/Accepted 60–73](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean#L60-L73)|同一见证所给的 Poetry|
|[FullVolume/Cross 30–53](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L30-L53)|相同族与路径|
|[Source/Construction 38–74](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L38-L74)|Selected、原插入与平移|
|[Gauge/Lie 178–182](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Lie.lean#L178-L182)|Simple 的原量词|
|[Gauge/Curvature 62–75](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Curvature.lean#L62-L75)|原面损失的归一化|
|[Wilson/Law 29–87](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L29-L87)|概率 Haar 与真 Wilson 密度|
|[Lattice/Scale 28–128](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L128)|周期、奇尺度嵌套、物理格距|
|[OPE/Therm/Request 12–34](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Therm/Request.lean#L12-L34)|同一路径的日程量级|
|[RG/History 45–158](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L45-L158)|Calendar、BlockControl 及核协变|
|[RG/History 204–250](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L204-L250)|逐层 Transfer 和原顶层|
|[RG/Block 30–205](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Block.lean#L30-L205)|标签馈入及各边独立噪声|
|[RG/Patch 83–188](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Patch.lean#L83-L188)|frame 及局部范围|
|[RG/Push 33–43](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Push.lean#L33-L43)|真实推前定义|
|[MergeProof/South/Dine 25–81](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/South/Dine.lean#L25-L81)|复标签棋盘误差与系数|
|[MergeProof/South/Lens 21–51](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/South/Lens.lean#L21-L51)|固定层局部字典|
|[Push/GRID_APPROXIMATION/KernelLocal 141–160](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/KernelLocal.lean#L141-L160)|分离读锥上的乘法|
|[Push/GRID_APPROXIMATION/Iterate 92–126](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/Iterate.lean#L92-L126)|对偶和平移反射|
|[FullVolume/Cohort 14–70](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cohort.lean#L14-L70)|棋盘组合|
|[FullVolume/Profiles 25–36](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Profiles.lean#L25-L36)|固定周期点极限|
|[FullVolume/Discrete 48–52](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)|分离点差分|
|[FullVolume/Literal 58–62](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Literal.lean#L58-L62)|同一原族的实际标签|
|[OS/Slabs 101–139](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OS/Slabs.lean#L101-L139)|正宽度室、空带、拼接与伴随|
|[Phase/Mixture 35–95](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L35-L95)|压缩代数与字符满支撑、receives|
|[Phase/Mixture 122–148](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L122-L148)|同一相族的证书、逐相对称与真空|
|[EveryPhase/Projection 17–103](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean#L17-L103)|到物理空间的满射和热谱识别|
|[EveryPhase/Vacuum 80–166](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Vacuum.lean#L80-L166)|逐相零能|
|[EveryPhase/Pack 108–132](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Pack.lean#L108-L132)|逐相有序解析见证|
|[Work/C20 145–155](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/C20.lean#L145-L155)|有序 Wick 管|
|[Next/BOUNDARY/Derivative 88–101](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/BOUNDARY/Derivative.lean#L88-L101)|边界全纯读数|
|[Shift/Sol 116–124](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Shift/Sol.lean#L116-L124)|联合全纯性|
|[Euclid/Lift 64–74](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Lift.lean#L64-L74)|分离词中的标签代表|
|[Hilbert/Kolmogorov 33–38](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Hilbert/Kolmogorov.lean#L33-L38)|核空间的稠密张成|
|[OS/Schwinger 78–83](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OS/Schwinger.lean#L78-L83)|反射 Gram 空间|

## 同项目纸面输入

1. [第 83 轮 INPUT](../../2026-12-12/physical-rg83/INPUT.md) 的固定历史、(P7)、(P8)、[CELLS](../../2026-12-12/physical-rg83/CELLS.md) 的 (P15)–(P17)。它们没有授权把下层律改成 Wilson 最近邻律。
2. [第 84 轮 THEOREM](../../2026-12-12/physical-codim84/THEOREM.md)、[REPAIR](../../2026-12-12/physical-codim84/REPAIR.md)、[PAIR](../../2026-12-12/physical-codim84/PAIR.md)。本轮按 (B7) 的先后极限把原有局部双副本交换传至支撑分量。气体带符号时的逐场分母处理沿用这些证明。
3. [第 85 轮 COOL](../../2026-12-12/physical-cooling85/COOL.md) 的正时热形状及大环面宏观时间迹、[ORIGINAL](../../2026-12-12/physical-tail85/ORIGINAL.md) 的整弧和原片极限、[LOCAL](../../2026-12-12/physical-tail85/LOCAL.md)、[TILTS](../../2026-12-12/physical-tail85/TILTS.md)、[PHASES](../../2026-12-12/physical-tail85/PHASES.md) 的有限盒熵上端、改律和 (T40)、[GIBBS](../../2026-12-12/physical-tail85/GIBBS.md) 的 (T35) 变分法。
4. [第 61 轮 MIRROR](../../2026-12-12/relative-pressure61/MIRROR.md) 及 [第 84 轮 WINDOW](../../2026-12-12/physical-audit84/WINDOW.md) 的横向高阶差分原上端、热跃迁分解和固定正能见证、[DROP](../../2026-12-12/physical-audit84/DROP.md) 的有限圆 \(h_l\)、[ALL](../../2026-12-12/physical-audit84/ALL.md) 的正时迹、[第 62 轮 FISHER](../../2026-12-12/innovations62/FISHER.md) 的格点平方根法。
5. [第 52 轮增补](../../2026-12-12/uv53/README.md) 的有限层代理、原棋盘根及小盒稠密性。主判据 (B34) 只用正时全词稠密。缩小到单胞读数的 (B75) 另用小盒版本。上述各份纸面输入的依赖性属于本轮的适用范围。

## 外部数学线索

* [Dobrushin 与 Shlosman 的有限区域唯一性准则](https://doi.org/10.1007/978-1-4899-6653-7_20) 是块条件耦合方向的先例。[TEST](TEST.md) 在同一支撑分量的有限边缘上做带允许误差的联合优化，先固定迭代步数再取细层极限，不援引任意边界条件的唯一性为本轮结论。
* [Lemm 与 Xiang，有限尺度加权](https://arxiv.org/abs/2112.07756)，[Lemm 与 Lucia，临界平方尺度](https://arxiv.org/abs/2409.09685)，[局部投影的收缩方法](https://arxiv.org/abs/1602.01210) 与 [Gosset、Huang，隙和相关长度](https://arxiv.org/abs/1509.06360) 提供方向。[PATCH](PATCH.md) 对实际四维条件投影重新证明所需估计，故不借用有限单点维数、边界模型或条件谱的未经核验假设。
* [ISING](ISING.md) 已逐式链接 Ding–Song–Sun 的边界影响及条件相关不等式、van Engelenburg 等的四维正边界一臂上端、Duminil-Copin 与 Panis 的两点上下端。热迹对角路径、单列条件信息及离散斜向差分为本轮推导。[FREE](FREE.md) 的热压直接按高斯振子核计算，紧坐标编码和厚壳条件能量在本包内证明。
