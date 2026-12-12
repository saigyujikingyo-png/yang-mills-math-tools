# 原件、参考和复算

## 1　实际输入

本轮在本地将下面十一份源码的 SHA-256 与[十月固定提交清单](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/SOURCES.sha256)逐项比较，全部相同。没有重编译该 Lean 项目，新估计均为纸面推导。

* [PublicWilson.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L19-L90)、[Law.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L22-L87)、[MatrixGroup.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L104-L141)。几何面逐个计费，实归一迹，乘积概率 Haar，\(s_p=|U_p-I|^2/2\)。时间键及空间键相同对待。正文的实环境空间及 (N1)、(P1) 的 Gaussian 均在这个归一内积下取标准坐标。
* [Scale.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L124)、[History.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L79-L233)、[Construction.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L38)、[RawAxis.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Pert/Asymptotics/RawAxis.lean#L13-L44)、[WilsonBridge.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/WilsonBridge.lean#L20)。有限格的真正裸参数取路径对角端点 \(\beta(N,p,N)\)。固定 \(R\) 后的格距与格步整数关系、四整除及斜率按同一原构造使用。
* [Colors.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L36-L184) 取 Lie 基满足 \(-\operatorname{tr}(T_iT_j)=q\delta_{ij}\)，\(q\) 是表示维数，斜率 \(11C_A/(24\pi^2)\)。二维基本表示取 \(i\sigma_i\)，每个 \(\operatorname{tr}(\operatorname{ad}_{T_i}^2)=-8\)，故 \(C_A=8\)，\(\beta/\log(1/a)\to11/(3\pi^2)\)。另见[原电列换算](../../../../scalar/column_elimination.md)。这个数只用于 (B5) 的幂和该表示的数值解读。
* [Continuum.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L25-L43)、[KernelLocal.lean](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/KernelLocal.lean#L119-L166) 固定原律和回拉局部性。乘积要求支撑条件。原低窗引用[提取和逐相量词](../relative-pressure61/INPUT.md)、[实际层数](../bulk-two62/CALENDAR.md)、[有界带正窗 (15)](../arc-pressure62/BAND.md)。这里只把 (N2) 用于原场上已经取得并分离的词。没有把报告的粗格等同于十月构造本身的某个尺度，也没有给这些词额外的单片假设。

## 2　方法来源与本轮新增部分

* J. Kent, [The Infinite Divisibility of the Von Mises-Fisher Distribution for All Values of the Parameter in all Dimensions](https://doi.org/10.1112/plms/s3-35.2.359)，1977。只据可查的出版信息说明先前的球面无限可分性工作。这里独立用径向对数导数给出 (A1)–(A5)，包括本轮需要的跳率及降级核。Bessel 方程与原点级数按 [DLMF 10.25](https://dlmf.nist.gov/10.25)，大参数展开及系数按 [10.40.1](https://dlmf.nist.gov/10.40#E1) 和 [10.17.1](https://dlmf.nist.gov/10.17#E1)。
* [单面指数矩](../coherent-tube/TUBES.md)、[单层删电面](../variance63/CENTRAL.md) 用于 (E4)、(F3)。本轮 (H3) 用各层正算子的 Schatten 估计处理不同时刻的任意删面。有限中心报告受[逐片中心提升](../variance64/LABELS.md)启发；(J1) 的真实输入改为直粗边和可选噪声，用同报告下的两个副本证明。
* [正增量的格内分解](../bulk-three63/REPORT.md)、[格内回复](../one-way-cut/DECODE.md) 用于比较 (G2) 的思路。本轮另对带内积分后的正交比作有空间截断的逐边分配。动态检验 (D3) 沿用[两色多项式](../sources52/README.md)，改用积分掉公平号的双臂条件奇子空间。
* [同圆三片](../conditional-layer63/LAYOUT.md)、[真短圆起点](../conditional-layer63/PURITY.md)、[公平比较](../spatial-record64/PREFIX.md) 和[同裸耦合轴递推](../spatial-record64/UNIFORM.md) 给本轮对接条件。实测 (K1) 或 (P5) 均未由档案核定。
* [原电缝两半核](../strip-tilt59/PRODUCT.md)及[真实单片观测](../innovations63/POSTERIOR.md) 是 Gaussian 比较的背景。本轮 (M2)、(N3) 给同一原局部词的连续多层望远镜和全阶导数，(P2)–(P6) 用原电面上的 Euclidean Brownian 桥。它们的条件核与单片独立加噪的后验核不同。

## 3　复算

从项目根运行

    python3 -B math_tools/handoffs/2026-12-12/innovations64/check.py

只需 Python 标准库。脚本不联网，不读样本，不写文件。SHA-256 为 28510111377dfe7bd6879b5b297dfee0a4e979f03e06ff99d444db87a7ef04f8。以下均为有限模型、几何或代数核验。没有用浮点实验代替渐近估计。

1. 有理数核对负对数 Bessel 系数、有限跳链 (B3)、长度 \(6,8\) 两态桥的 (D3)。第一至第三矩首项系数为 \(1/2,1/12,3/40\)。有理后验的导数为 \(11644967/25200\)。两色多项式次数零至二的矩相同，三次已不同。两布局亲和度见 [LIMITS](LIMITS.md)。
2. 在四维各向两个不等长胞的开放盒上生成四元数，逐边重构 3962 条胞内边、959 条穿界边，共 1454 条树边、32 根锚。胞内单面最高复用 48 次。四种方向的双胞盒逐频检验 (F2) 的模和，最大逆能量约 5.53393382。
3. (G2) 与 (G4) 作 3456 个有理增量检查。(H3) 取两个空间变量、有磁耦合的正核，逐层不同删边，检查 1344 种乘积，含不交换对。(H7) 用六层二态链，给每层位置依赖的成败权，取两份副本共用的最左连续好区，逐一检查交换后的选择及比值。四种位置均出现，端点总变差约 0.023486，例外约 0.314425，无例外处交换的总变差贡献约 0.017864。
4. 在 \(7\times8\times7\) 空间周期、五层开时间格上，按 (J3) 构造 32 组 \(\mathbb F_2\) 上链，检查闭分支、局部原始一链和三个周期值。另以有理数核对 (K1)。
5. 检查 (N1) 一张面的 16 个顶点子集、40 个四元数带换框实例。另取独立于上述桥的两态平稳链，\(T_{xy}=(1+xy\tanh\beta)/2,\ \beta=0.81,\ x,y=\pm1\)。其第 \(j+\tau\) 个电桥后验为 \((\tanh\beta)^j \tanh(\beta y/\tau)\)。用标准正态积分区间 \([-10,10]\)、步长 \(1/160\) 核对 (M5) 八阶、(N4) 六层及 (P2) 五个时刻的解析导数。六层噪声方差和约 0.2382578394。15 组递减数据核对 (P4)–(P6) 的加权代数和 (P3) 的时间键积分系数。浮点比较容差为 \(4\cdot10^{-11}\) 乘以一和两数绝对值的最大值，四元数路径另取 \(3\cdot10^{-14}\)。
