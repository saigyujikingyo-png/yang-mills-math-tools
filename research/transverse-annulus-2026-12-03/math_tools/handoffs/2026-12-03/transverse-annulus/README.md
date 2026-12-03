# 横向动量环带、同一能量截断与五距离检验

2026 年 12 月 3 日。独立复核 [3cc8a1a4 的角点双臂公开包](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3cc8a1a4d8f1608262be18f55e41201cfadceaf9/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/corner-arms/README.md)。保留原格、同一源、时间投影和冻结统计事件。**没有获得各向同性 Wilson 真空的无界物理时距正号。**

|对象|本轮结果|使用限制|
|---|---|---|
|[原盒 32 条旧链](CIRCLE.md)|$6^3\times8$，两格步 $\lambda=2,\ldots,7$ 的环带绝对权大于 .0001426018456，相对权大于 .04624163095。$Q(2,2)/H<.049969735$|原八项整链联合工作事件。四格步仍未判号。反向跃迁可单独扣，激发起点未扣|
|[共同的时间截断](CUTOFF.md)|以第三轴作空间转移，抑制一项电面在高频的污染。两种局部输入下，$n=2$ 严格超额分别大于 $3.6374\times10^{-54}$、$1.6384\times10^{-53}$|上游原作用假设，所有相容偶盒，指定裸源。随格步时间指数下降|
|[真正的物理环带](ANNULUS.md)|横向动量平方乘 $ht$ 的有限时间精确混合律。用 $Y(Y-2)(7-Y)e^{-Y/4}$ 作有符号乘子，无界阶非负则 $h\Delta>.25408501$|固定同相、同源、同一物理 $h$，需完整平移匹配和 Ward 比较|
|[五个非零距离](ANNULUS.md#4五个非零距离无需同点分母)|$20C_1-32C_2-16C_4+24C_5+4C_9\ge0$ 沿无界子列，即给 $h\Delta>.2590712$|只读 24 个固定平移，无同点项。无质量点应力在第 2、3、4 阶也会通过|

## 正反检查

* [六格证书](finite.py)正向合并三向和零、反射正性及原工作事件。怀疑侧应检查同动量和同时间行，单个分量的 $(1,4,4)$ 就能推翻随意逐项套用的加强式。每个单独样本也没有半正定保证。
* [物理证书](physical.py)用 31 阶 Bernstein 计算和 36 个数值积分核对。原格频率折返会改变窗口，横向晶格符号的 2、6 两端换成真实连续乘子后，极限不再有严格正例。应检查共同归一、非零投影、依序提取和无界量词。
* 工具侧下一步可按每个固定 $j$ 输出五组同帧交叉乘积，组内先取对称平均，再在整链上形成一条有符号行。保留原始五组用于协方差核对。旧 14 列只保存 $H,D,G$ 等组合，无法据此复原这五组。未开新链。

## 复算

解压根目录使用 Python 3、NumPy、SciPy、C++17。核验 Lean 时按 `math_tools/lean/lean-toolchain` 使用原版本。

~~~sh
sha256sum --quiet -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/transverse-annulus/check.py --lean
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/transverse-annulus/check.py --lean --replay --jobs 6
~~~

读入[固定散列的 39 个上游文件](inputs.sha256)，原包 SHA256 为 `43a032c169f15e47110918936eb90f523bfdfbdbda2b1a917206ae5edcea8475`。第二条命令复算[六格及微观报告](finite.json)、[物理窗口报告](physical.json)、[原几何、链端点和读数](../corner-arms/check.py)，并检查 14 条新增和 9 条原有 Lean 算术。第三条额外重建 32 条原链，当前 GCC 13.3.0 环境的 6144 帧与原件逐字节相同。二进制和编译中间产物只在临时目录。Lean 覆盖标量恒等式，全场估计和匹配须阅读证明。

## 本轮外部筛选

* [DLMF 10.32.10](https://dlmf.nist.gov/10.32.E10) 的积分表示用于把时间谱变成横向 Gamma 混合。有限时间硬环公式、矩比与有符号窗口在本包中推导。
* [Lüscher 与 Weisz](https://arxiv.org/abs/hep-lat/0108014) 的分层估计用于理解条件臂。仍按原整链作为统计单位。GitHub [QEX 的方环模板交叉测试，c00444de](https://github.com/jcosborn/qex/blob/c00444de030155475933101da908ed42b8707f79/src/experimental/graph/tests/tgplaqstencil.nim) 提供逐路径参考与模板实现对照的例子。这里只借鉴测试分离，没有采用其数值。
* [Mihajlovic 的 SU(2) 谱估计预印本](https://arxiv.org/abs/2611.11534)提醒应区分固定空间截止下的传播与去截止的集体遗漏项。这里保留共同能量投影和单独的热污染账。没有引入其未付的体积一致性。
* 12 月 1 日 [Misumi 的带磁通紧化模型](https://arxiv.org/abs/2612.00849)可用作有隙及两粒子阈值的对照候选。其紧方向站点数固定，磁通去掉了伴随零模，不能当作本项目普通热圆的输入。这两篇仅筛选了适用范围，没有据其摘要接受新的 Wilson 定理。
* [十月工作原库](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)及[项目内的非对角源匹配](../odd-curl/WILSON.md)给出物理输入的核查路径。本轮没有重编整套存在性证明。
