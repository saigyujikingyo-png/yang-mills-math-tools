# 全部基本面读数、六边矩形和两个传播时距

**原 Wilson 条件方差。** 在一片上放开 \(2\times3\) 排列的六根平行边，把整片全部基本磁面半迹和块外全部时空链接交给预测器。仍有一条六边矩形 R 满足 \(E\,\mathrm{Var}(R\mid\mathrm{旧信息})>0\)。底层是 \(SU(2)^6\) 上 17 个独立旧微分，矩形补足第 18 个。证书只用原作用的有限边条件密度，体积任意。两生产耦合的保守下端分别为 \(10^{-458},10^{-494}\)，用于排除恰为零。[推导和两臂式](math_tools/handoffs/2026-12-03/face-fibre/FIBRE.md) · [有理行列式](math_tools/handoffs/2026-12-03/face-fibre/fibre.json)

**两步时间损失。** 原普通 \(4^3\times224\)、\(\beta=2.299188\)，\(v=(U_x-U_x^{-1})B_{yz}\)，\(W=(Pv,P^2v-13Pv/256)\)。将原两把折角得分与一把能精确分拆的旧面得分合用，保留每个异词交叉。对全部 \(c\ne0\) 的 \(\langle Wc,(I-P^2)Wc\rangle/\|Wc\|^2\)，40 条和另 64 条旧链的回溯工作下端分别为 .00005778780 与 .00012404667。三把得分的旧、新子空间相关系数均小于 .030。只看其中两把净折角时第一批仍含零。[三片验证和主控式号](math_tools/handoffs/2026-12-03/face-fibre/SPLIT.md) · [原数据与区间](math_tools/handoffs/2026-12-03/face-fibre/DATA.md)

**全空间旧线性表。** 在同一盒上同时消去三个取向、全部位置基本面的线性预测。对第一列 \(Pv\)，余量占波范数平方至少 18.4795% / 19.5364%。把面平方、矩形和折角环也作为实测预测器，三者扣净旧线性表后分别取回总波平方至少 2.6272% / 3.4216%。这些空间下端与前面的时间损失各自计。单个面的平方亦有正的线性净收益，但它的全基本面条件方差恒为零。上述三种短词对两时距的共同空间下端仍容许零。[六个 Fourier 分组](math_tools/handoffs/2026-12-03/face-fibre/DATA.md)

**传播态的全基本面试验。** 裸 R 的严格结论只给出一个可独立检查的方向。真正针对 \(Pv,P^2v\) 的全条件得分另读原时间钉正负差，考察无权和有界分母加权两种试词。两组配置保留同帧未分层与 80 次内扫后的读数。详见[传播实测](math_tools/handoffs/2026-12-03/face-fibre/RESPONSES.md)、[初始读法](math_tools/handoffs/2026-12-03/face-fibre/FIBRE_RUN.md)和[分层复核](math_tools/handoffs/2026-12-03/face-fibre/INNER.md)。

主表设计用已公开的第 29 轮档，24 条诊断、另 40 与 64 条独立编号分批回溯，共 7168 帧。额外每批采用的 216 个 Fourier 条目与八个三片成本和旧响应全部收费，连同前档七个端点及旧纯度，两表合读的名义并集风险小于 .038724。平衡、纯度梯和整链误差沿用原工作模型。六边补测另报整链标准误。当前所缺的是这类试词对指定真空、固定物理时距、增长表中最弱的传播组合仍有统一响应，并支付相同分母下的成本。本轮没有新开生产链。

## 独立复算

从解压根目录运行。所需 Python 3.10 以上、NumPy、SciPy。复矩阵与种子检查另需 C++17，标量证明用目录中的 Lean 版本。默认仅重算报告和输入散列。

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/face-fibre/check.py --lean --fixture
    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/face-fibre/check.py --lean --upstream
    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/face-fibre/check.py --spot
    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/face-fibre/check.py --replay --jobs 12

365 个公开上游输入随包。第 30 轮 2079 组绕回、27 组投影及 12540 组两弧测试，第 31 轮四面校正、补充的 2430 组两行投影等由各自原入口复跑。新增 16 条 Lean 有理和整数恒等式只覆盖局部算术。完整矩形与真实动力学的区别可用上述面平方反例复核。[第 30 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/182bdc6fcdacda208b65608b40f23ba2487bc767/research/momentum-rank-2026-12-03/math_tools/handoffs/2026-12-03/momentum-rank/README.md) · [第 31 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d5c3abb9694ed6080d3b28c8140d97f113e6cb86/research/edge-residual-2026-12-03/math_tools/handoffs/2026-12-03/edge-residual/README.md) · [时间分拆补充](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5156cd9dba734e6ebd8ea4c1db1391cd66033fac/research/edge-dual-2026-12-03/math_tools/handoffs/2026-12-03/edge-dual/README.md)

分层配置参考 Lüscher–Weisz 的局部条件积分，零均值列对照 Schwinger–Dyson 控制变量，切向量由守恒量的外积构造。可移植的部分分别是两臂何时可独立相乘、什么切场对旧信息条件均值为零、如何检验真实空间自由度。输入仍需原 Wilson 几何。项目同日来源筛选沿用第 31 轮的已核四十八小时窗口，有限证书和极限余项分别定价，未引入外部质量假设。[Lüscher–Weisz](https://arxiv.org/abs/hep-lat/0108014) · [Bhattacharya、Lawrence、Yoo](https://arxiv.org/abs/2307.14950) · [Nambu](https://doi.org/10.1103/PhysRevD.7.2405) · [方法来源复查](math_tools/handoffs/2026-12-03/face-fibre/../corner-team/seed31-sources.md)
