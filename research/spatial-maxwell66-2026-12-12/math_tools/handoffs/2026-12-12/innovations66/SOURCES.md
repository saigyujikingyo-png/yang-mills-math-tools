# 证据、依赖和离线复算

## 十月原件

使用 [OpenAI-YM-20261028 固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)。本轮在本地逐项按 [SOURCES.sha256](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/SOURCES.sha256) 核对以下十一份文件，均通过。没有重编译 Lean。新增定理是使用原格定义及前轮纸面结果的数学推导。

* [PublicWilson.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L19-L90)、[Law.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87)、[MatrixGroup.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L104-L141) 确定正边 Haar、原面 Wilson 价和酉表示。整个原律在局部顶点转动及允许的格点等距下不变。所有实验在归一的原联合律上再加独立的辅助噪声。
* [Scale.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L124)、[History.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L79-L233)、[Construction.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L38)、[RawAxis.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L44)、[Colors.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L36-L184)、[WilsonBridge.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/WilsonBridge.lean#L20) 用于共同原尺度、简单群裸耦合和历史轴。精度 \(t\) 与原裸参数 \(\beta\) 是两种量。取实际末端 \(\beta_{N,p}(N)\)，沿原尺度先取固定 \(R\) 的细格极限。正交 Lie 坐标按给定实归一迹选取。
* [Continuum.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L25-L43)、[KernelLocal.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/KernelLocal.lean#L119-L166) 确定推送和支撑。实际历史回拉按其允许的支撑膨胀处理，跨层乘积分解还需相应支撑锥不交。本轮的局部轨道、Gaussian 条件律、试验统计量全在同一原格上构造，不将任意有限盒响应认作十月历史核、不将任意未分离的回拉当作乘法同态。

## 前轮输入和本轮增量

1. [单面矩](../coherent-tube/TUBES.md)、[整路矩形 (9)](../strip-tilt59/PRODUCT.md)、[自由盒反射 (159)](../bulk-box60/PROJECTION.md)、[原盒小规 (205)](../bulk-loop61/LOG.md) 和[固定外框架切片 (258)–(264)](../bulk-loop61/DIRICHLET.md) 是 [SCORE](SCORE.md) 的前置输入。原来的[短环 (209)–(214)](../bulk-loop61/LOOP.md) 已有闭流高斯矩和周长首项。[第 64 轮原边 (476)–(480)](../bulk-four64/GREEN.md) 已在固定小规内用过两次分部，本轮使用紧支的无散度方向、逐层得分估计和同时给全部报告的条件交叉式。
2. [FIBER](FIBER.md) 和 [POSTERIOR](POSTERIOR.md) 直接对应第 64 轮的 [NOISE (H9)–(H13)](../innovations64/NOISE.md)。只有布局判号引用 [WINDOW](../innovations64/WINDOW.md) 的共同窗。对整带 \(I(O;Y)\) 的低端上界还用第 65 轮 [SMALL (D1)–(D9)](../innovations65/SMALL.md) 的轨道共分支展开，实际单键极大点见 [LOWER (E2)](../innovations65/LOWER.md)。
3. [CURVE](CURVE.md) 的全格投影和 [COARSE](COARSE.md) 的粗盒自由、固定壁投影都在各自原有的格单位下由 Fourier 乘子、有限支闭流和 Gaussian 积分推导。没有加入无限体积谱的旋转不变假设。临界试验和连续群的质量率仍属不同量词。

## 参考工作

* Guo、Shamai、Verdú 的[向量 Gaussian 信道 I-MMSE 恒等式，定理 2](https://arxiv.org/pdf/cs/0412108#page=3)适用于每个固定原格的有界向量。对给额外原信息及不给它的两份均方误差相减，得 (27)，条件形式也见[第 65 轮 (C1)](../innovations65/INFORMATION.md)。
* Chafaï 的[广义熵和 Gaussian 不等式 (30)](https://arxiv.org/pdf/math/0211103#page=9)在 \(\Phi(x)=x\log x\) 时给标准 Gaussian 的相对熵至多为相对 Fisher 信息的一半。[FIBER §5](FIBER.md)中给出这里所用半群证明。该不等式只对参考高斯应用，原条件密度另行计算得分与换元。
* Chatterjee 的[杨–米尔斯自由能首项](https://arxiv.org/pdf/1602.01222#page=1)给出 \(U(N)\) 格规理论的自由能渐近，并区分三维格距极限和四维弱耦合极限。本轮不从总自由能首项推出局部轨道信息、后验充分性或质量率。此文只作研究范围对照。

## 复核

从项目根运行

    python3 -B math_tools/handoffs/2026-12-12/innovations66/check.py

脚本只用 Python 标准库，给定种子，不读样本、不联网、不写文件。脚本 SHA-256 是
f1c228a310602dfcc02827ea1127c8afec8525933f8d633cd3d51973673140a4。

* 周长 10 的四维周期上直接按四个一维余弦和反演离散标量 Green 核，核对单面 \(P_{pp}=(1-10^{-4})/2\)、紧支方向的散度及 (38) 的两个极限乘子。有限周期 \(G(0)\) 约 \(0.15354404205\)，不是无限格常数。
* 自由单胞 32 根边、24 张面，闭流维数 17。用 Hodge 逆及 Gram–Schmidt 独立核对白化、最小填面、协方差和 \(\Gamma\)。再加一根真实盒外边的线性核，对 (55) 的有限高斯版本，后验 KL 约 \(8.08177\,10^{-5}\)，小于联合 KL 的 \(8.18843\,10^{-5}\)。
* 粗盒两种边界的中心投影用可分离正弦和余弦计算。\(K=0,3,6\) 得 \((0.53125,1)\)、\((0.749735434,0.750221424)\)、\((0.749974734,0.750014821)\)，夹住粗格无限体积对角 \(3/4\)。
* 80 组固定四元数 Lie 方向的三次作用 Hessian 同色消失，混色最大值约 \(2.896276\)。另核高斯坐标对数换元的一次消项、(50) 的四元数二阶误差、(34) 的两变量正交投影、(35) 的二元布局不等式。
* 对 24 个正交立方体旋转的所有 \(24^2\) 对，分别按联合 Gaussian 密度的精度矩阵和相对旋转行列式核对 (46) 的二阶乘积。另用 \(SU(2)\) 连续 Haar 角积分，在 \(\kappa=0.002\) 将 \(E\Lambda_\kappa^2-1\) 除以 \(\kappa^2\) 得 \(0.5003338337\)。有限旋转表和有限积分只核对相应公式，不代替原群的极限证明。
