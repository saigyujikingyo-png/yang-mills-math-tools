# 源码、前置证明及外部符号风险

本页的查核日期为 2026-12-13。原构造只使用 [yang-mills-group/OpenAI-YM-20261028 的固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)，提交号为 **3456e5e75cf8d4cd558955a5c7638fba2d68f464**。下面各行链接直接指向所读的 Lean 文件，最后一列为返回的文件对象 SHA。核对的是定义、量词与所用条件。这里没有重新编译 Lean，也未把本轮推导列作已形式化结果。

|所读源码|本轮实际使用|文件 SHA|
|---|---|---|
|[Gauge/MatrixGroup](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L18-L26)，[面价](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L99-L148)，[Haar](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L181-L214)|原闭矩阵群与固定忠实表示，沿用原维数归一的实迹、概率 Haar|9db6c958d7502f354bb0562cec862ac6b7fd2364|
|[Gauge/Lie](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Lie.lean#L178-L182)|Simple 的对象是实李代数，含非阿贝尔条款。不能自行加群连通、无中心或表示不可约的前提|22b2afcf1ca7f32abf85e383ea3708f8deaafe7e|
|[Wilson/Law](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L29-L87)|每面价和、概率先验、实裸权、配分归一及规变|89ac2a90f9b29bb36145a84001277dd579af7993|
|[Lattice/Scale](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L79)|原物理周期为四之倍数，分母由奇数块长累乘，各级整除|4efad799c5afc57f59cda001d6708a6f88de80df|
|[RG/History](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L214-L244)|Selected 的起始裸层、强度区间、运行与分配函数一致性|33365810cb4e12dac569e2e3b8d5436268614c0f|
|[Source/Construction](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L38-L48)|原始强度用 \(\beta(N,p,N)\)，原矩按同一源的裸层取|a038ae8fbb47685de7f2dad12bbfda61c5c7e056|
|[Independent/ConstructionRun](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L14-L31)|构造在选择提取次序与观测量之前选定有预算的运行|5a4bb340449f93c8f7b2c86a73e234b7379900ce|
|[R2I/Campaign/Accepted](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean#L60-L73)|Funded 中 stoves 给 Poetry|f8094118127c1a68d1ef0cace3ec0d029315ede7|
|[OPE/Therm/Request](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Therm/Request.lean#L12-L34)|Offstage.track 对时钟的块长上端，供 [SHIFT (82)](SHIFT.md) 选择一个足够细的整除步|7f5cecd9fc7580d54ab69cd4267f7092624af790|

## 用于衔接的本地证明

* [实际时钟与裸层](../../2026-12-12/physical-rg83/INPUT.md)、[端点与同列极限](../../2026-12-12/physical-audit84/SCALES.md) 给每个固定 \(t>0\) 下 \(\beta\asymp_G\log n\) 及真实热压极限。[WEAK](../physical-dimension86/WEAK.md) 和 [PLAQUETTE](../physical-dimension86/PLAQUETTE.md) 用来恢复有符号六面差和自由常数，前者也用于 [SIGN (24)](SIGN.md)。另设的长方形格及辅助作用均在有限格积分中出现，所有物理输出只用同一强度及原限序。
* [正谱紧性](../../2026-12-12/physical-thermal85/PRESSURE.md)、[形状比较](../../2026-12-12/physical-angle85/ENERGY.md)、[低温测试](../../2026-12-12/physical-cooling85/COOL.md)、[低窗传递](../../2026-12-12/physical-cone83/CONE.md) 为从热量到相谱的输入。[GREEN](GREEN.md) 和 [LOWRANK](LOWRANK.md) 的数值门槛各自还需其中所链接的第 85 至 86 轮有限形状定理。
* [镜对](../../2026-12-12/relative-pressure61/MIRROR.md)、[局域源输入](../../2026-12-12/relative-pressure61/INPUT.md)、[有界代理](../../2026-12-12/uv53/README.md) 与相邻 [第 87 轮原两片](../physical-shift87/TWO.md) 至 [固定一步判据](../physical-shift87/FIXED.md) 是 [AUDIT](AUDIT.md)、[POSITIONS](POSITIONS.md) 及 [SHIFT](SHIFT.md) 所需的另外一支输入。有限格信息不等式 [INFORMATION](INFORMATION.md) 独立于这些极限输入。

## 非阿贝尔符号的定向查核

本轮没有使用外部相关不等式作证明前提。以下为选取核验问题的依据，各篇版本以链接固定。

* Lluis Eriksson 的 [AIRR 2026-12-09，v1](https://airr.science/papers/ARR-2026-1F8QB3DZFZ8HEVF9/versions/v1/) 主张在三、四维的 \(SU(2),Sp(N)\) 简单格点闭路上存在非定向面造成的 Griffiths 反号。页面注明经过模型筛查，未经同行评审。本页只据此排查符号风险，没有把文中的最小面积唯一性当作输入。单个闭路与某个面的负协方差本身不足以决定两只不同周长盒的六面差。后者见 [SIGN](SIGN.md) 的独立反例。
* 同作者 [AIRR 2026-12-01，v1](https://airr.science/papers/ARR-2026-354P670VFE93WSCW/versions/v1/) §2 的各向异性 Hessian 为同一盒内的总面量协方差。可复核的最小步骤是先任取两种方向的总量 \(X,Y\)，对任意 \(u,v\) 计算 \( {\rm Var}(uX+vY)\ge0\)。在正方盒同强度处另有轴交换对称性。两点都没有提供跨周长的导数次序。[ANISOTROPY](ANISOTROPY.md) 因此保留了两只盒的真实有符号差。
* Chevyrev 与 Garban 的 [Villain action in lattice gauge theory，v2](https://arxiv.org/abs/2404.09928v2) 将扩大图上的作用极限用于非阿贝尔群，文中指出的 Ginibre 推广限于阿贝尔情形。这里始终留原 Wilson 作用。
* Abdesselam 的 [Non-Abelian correlation inequalities and stable determinantal polynomials，v2](https://arxiv.org/abs/2207.07603v2) 处理特定稳定行列式多项式的逆半整数幂。直接套用前仍须给出原 Wilson 积分的此类表示和所需观测量的对应，本轮无此输入。

### 不依赖外文主张的最短核验

在至少三格的周期盒，裸强度零时单个基本面 \(U\) 在 \(SU(2)\) 上服从 Haar。写 \(\ell(U)=\cos\theta\)，角密度为 \(2\sin^2\theta/\pi\)，即单位三球上的第一坐标。于是
\[
 E\ell(U^2)=-1/2,\qquad
 {\rm Cov}(\ell(U^3),\ell(U))=
 \tfrac12 E(\cos4\theta+\cos2\theta)=-1/4.
\]
这两个负号在每个固定有限盒充分小的正强度上由连续性保持。这里用了重复绕面的闭路，直接排除“任意实迹词都正相关”。简单不重复闭路的结论不能从这两式推出。真正用于正平方的是把**同一**插入放在同一正算子的不同幂之间，见 [ELECTRIC (3)](ELECTRIC.md)。断开这一结构的反向核验见 [ENTROPY §4](ENTROPY.md) 和 [SIGN](SIGN.md)。
