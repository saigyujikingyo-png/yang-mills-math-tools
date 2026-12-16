# 来源、使用范围和原件核对

本轮采用 [OpenAI-YM-20261028 的固定提交 3456e5e7](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。下方行号均相对该提交的 YM 目录。[sources.sha256](sources.sha256) 列 49 份原件的指纹。[复算记录](TESTED.txt) 已在本地固定原件目录逐件重算并和上游 SOURCES.sha256 逐条核对。部分行号入口沿用[第 86 轮的来源表](../physical-block86/SOURCES.md)。这一步未重新编译 Lean。文中的新数学命题为纸面推导。

## 裸参数及母体

取给定忠实酉表示，群是闭矩阵群，单性指非阿贝尔实单李代数。因此允许有限分支及中心商，且李维数严格为正。若矩阵维数为 \(r\)，则
\[
  s(U)=1-\Re\operatorname{Tr}U/r,\quad
  q(U)=\|U-I\|_{\rm Frob}/\sqrt r,\quad q^2=2s .
\]
原选择在顶层为裸作用，运行增益常数为 \(11 C_A/(24\pi^2)>0\)。由原来的格距时钟和 running，对充分高的原层，有
\(c_1\log d_N\le\beta(N,p,N)\le c_2\log d_N\)，\(d_N\) 为一个物理单位的格步数。原边长 \(R=\mathrm{period}(p)\) 取四的倍数，原格物理长度 \(1/d_N\)。文中从不把不同 \(p\) 绑定为同一裸值。为比较取幂、辅助扭曲和检查最坏边框而另作的矩形，使用固定下来的一份裸值，未改变指定的物理提取。

## 原件索引

|原件和行号|使用的内容|
|---|---|
|[Bid/Loan 130–137](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Bid/Loan.lean#L130-L137)|gainChart 指数|
|[Cells/Cut 109–117](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Cells/Cut.lean#L109-L117)|Interior 规变不变、有界和局部性|
|[Euclid/Lift 64–74](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Lift.lean#L64-L74)|分离词中的标签代表|
|[EveryPhase/Pack 108–132](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Pack.lean#L108-L132)|逐相有序解析见证|
|[EveryPhase/Projection 17–103](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean#L17-L103)|到物理空间的满射和热谱识别|
|[EveryPhase/Vacuum 80–163](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Vacuum.lean#L80-L163)|逐相零能|
|[Extraction/Center 20–43](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Center.lean#L20-L43)|逐周期的居中棋盘界与固定室内支架|
|[Extraction/LatticeFamily 26–99](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/LatticeFamily.lean#L26-L99)|实际点场、可积性、平移反射和点态共轭|
|[Fields/System 92–135](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Fields/System.lean#L92-L135)|Poincaré 等距作用、乘法律、平移及谱|
|[FullVolume/Cohort 14–70](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cohort.lean#L14-L70)|棋盘组合|
|[FullVolume/Cross 30–53](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L30-L53)|相同族与路径|
|[FullVolume/Discrete 48–52](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52)|分离点差分|
|[FullVolume/Hits 29–75](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Hits.lean#L29-L75)|逐标签局部模板|
|[FullVolume/Literal 58–62](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Literal.lean#L58-L62)|同一原族的实际标签|
|[FullVolume/Profiles 25–36](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Profiles.lean#L25-L36)|固定周期点极限|
|[FullVolume/Sluggish 127–153](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Sluggish.lean#L127-L153)|固定标签的模板见证|
|[Gauge/Casimir 170–176](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Casimir.lean#L170-L176)|李单性下的增益常数正号|
|[Gauge/Colors 179–184](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L179-L184)|伴随 Casimir 和增益常数定义|
|[Gauge/Curvature 62–75](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Curvature.lean#L62-L75)|原面损失的归一化|
|[Gauge/Lie 178–182](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Lie.lean#L178-L182)|Simple 的原量词|
|[Gauge/MatrixGroup 17–27](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L17-L27)|固定酉嵌入和闭子群|
|[Hilbert/Kolmogorov 33–38](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Hilbert/Kolmogorov.lean#L33-L38)|核空间的稠密张成|
|[Independent/ConstructionRun 14–31](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L14-L31)|原见证的选择|
|[Lattice/Scale 28–128](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L128)|周期、奇尺度嵌套、物理格距|
|[MergeProof/South/Dine 25–81](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/South/Dine.lean#L25-L81)|复标签棋盘误差与系数|
|[MergeProof/South/Lens 21–51](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/South/Lens.lean#L21-L51)|固定层局部字典|
|[Mink/Boost 26–103](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Mink/Boost.lean#L26-L103)|任意方向的 Lorentz 变换及时间坐标|
|[Mink/Poincare 32–95](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Mink/Poincare.lean#L32-L95)|仿射群的坐标作用和平移嵌入|
|[Next/BOUNDARY/Core 34–46](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/BOUNDARY/Core.lean#L34-L46)|FieldCore 保留前锥和酉平移谱|
|[Next/BOUNDARY/Derivative 88–101](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/BOUNDARY/Derivative.lean#L88-L101)|边界全纯读数|
|[Nonperturbative/HeadlineSpec 52–80](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L52-L80)|重构约束对全部字符成立|
|[OPE/Therm/Request 12–34](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Therm/Request.lean#L12-L34)|同一路径的日程量级|
|[OS/Schwinger 78–83](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OS/Schwinger.lean#L78-L83)|反射 Gram 空间|
|[OS/Slabs 101–139](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OS/Slabs.lean#L101-L139)|正宽度室、空带、拼接与伴随|
|[Phase/Mixture 35–95](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L35-L95)|压缩代数与字符满支撑、receives|
|[Phase/Mixture 122–148](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L122-L148)|同一相族的证书、逐相对称与真空|
|[Push/GRID_APPROXIMATION/Iterate 92–126](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/Iterate.lean#L92-L126)|对偶和平移反射|
|[Push/GRID_APPROXIMATION/KernelLocal 141–160](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/KernelLocal.lean#L141-L160)|分离读锥上的乘法|
|[R2I/Campaign/Accepted 60–73](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean#L60-L73)|同一见证所给的 Poetry|
|[RG/Block 30–205](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Block.lean#L30-L205)|标签馈入及各边独立噪声|
|[RG/History 45–158](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L45-L158)|Calendar、BlockControl 及核协变|
|[RG/History 204–250](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L204-L250)|逐层 Transfer 和原顶层|
|[RG/Patch 83–187](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Patch.lean#L83-L187)|frame 及局部范围|
|[RG/Push 33–43](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Push.lean#L33-L43)|真实推前定义|
|[Shift/Sol 116–124](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Shift/Sol.lean#L116-L124)|联合全纯性|
|[Source/Construction 38–74](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L38-L74)|Selected、原插入与平移|
|[Spectral/Frequencies 62–69](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Spectral/Frequencies.lean#L62-L69)|平移的联合谱和特征函数约定|
|[Wilson/Law 29–87](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L29-L87)|概率 Haar 与真 Wilson 密度|
|[Wilson/Symmetry 93–105](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Symmetry.lean#L93-L105)|原概率的规变、时间反射和平移不变性|
|[Work/C20 145–155](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/C20.lean#L145-L155)|有序 Wick 管|
|[Work/D01 34–43](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/D01.lean#L34-L43)|各层对数损失的小量上端|

## 同项目的纸面输入

* [第 83 轮的原参数](../../2026-12-12/physical-rg83/INPUT.md)、[换带](../../2026-12-12/physical-rg83/SWAP.md) 和[原结论](../../2026-12-12/physical-rg83/THEOREM.md) 用于同一历史上的局部读锥、输出噪声及反向条件通道。加强观察集的论证写在 [COARSE §2](COARSE.md)。
* [第 84 轮原片 (C1)–(C8)](../../2026-12-12/physical-codim84/THEOREM.md) 给空带信息及单步增量。[同裸值的短周期 (A1)](../../2026-12-12/physical-axis84/README.md) 给任意固定正时的热迹上端，另参见[全群扩展](../../2026-12-12/physical-audit84/ALL.md)。其物理时间必须固定正，文中未让短时下限随格距缩到零。
* [点场有界代理](../../2026-12-12/uv53/README.md)、[支撑相正窗](../../2026-12-12/physical-audit84/WINDOW.md)、[联合塔](../physical-block86/TOWER.md)、[字符满射](../physical-block86/VACUA.md)、[空间衰减](../physical-block86/INFRARED.md)、[小盒稠密](../physical-block86/SPARSE.md) 给反射谱和量词接口。[PHYSICAL](PHYSICAL.md) 直接使用点场词及规变不变缓冲角落。[BRIDGE](BRIDGE.md) 用固定层的有界代理。
* [删面](../../2026-12-12/variance64/TWIST.md)、[原单钉](../physical-block86/PIN.md) 和[有限物理盒检验](../physical-block86/PATCH.md) 给本轮反向检验的对象和比较方向。[时间段版本](PATCH.md) 改用真实两端的平均和整空间片，仍保留原轨迹。
* [热压](../../2026-12-12/physical-cooling85/COOL.md)、[副本](../../2026-12-12/physical-cooling85/REPLICAS.md)、[平台入口](../../2026-12-12/physical-angle85/START.md) 区分了固定物理盒内的热谱与指定真空相的无限体积谱。仅有有限盒重数或某一稀疏序列的热权尾小，不能独立给出真空相正隙。

## 外部原件和对照

1. S. Tikhonov 与 P. Yuditskii 的 [Sharp Remez inequality，定理 1.1](https://arxiv.org/pdf/1809.09726#page=2) 在 [REMEZ](REMEZ.md) 用于实频率上的三角多项式。已核公开原稿 v2。连通分量长期冻结的反例和整片检验都不用该定理。
2. Adrien Malacan 的 [Slow and rapid mixing in Z₂ hyperlattice gauge theory，定理 1.6](https://arxiv.org/pdf/2611.19051#page=8) 研究离散群环面低温动力学，条件包括块序列大小限制。已核公开原稿。它为 [PRODUCT](PRODUCT.md) 的离散模提供对照，未把它推广当作连通矩阵群或固定物理尺度的输入。
3. [Bhattacharjee 等的第七版，第 25 页定义 42](https://hexagonmath.org/pdf/2610.00341v7#page=25) 按二周期活动边类收集外钉影响。这里的 [HELIX](HELIX.md) 使用第 86 轮逐站点版本。本项目另有[固定森林的逐活动边讨论](../physical-shift87/FOREST.md)，四份同步更新的可加性论证属于该稿。已核对定义中按类求和和严格阈值的方向，未用该稿推导物理正隙。

复算中的 \(2\times1\times1\) 阿贝尔格及固定连续分量的 \(SU(2)\times S_3\) 单空间点格均为有限核验。没有用这些例子对连续分量的全量积分作近似替换。
