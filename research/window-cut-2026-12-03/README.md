# 双窗投影上界与八阶源的平移半盒

第 23、24 轮工具侧合订。卡 window-cut。本文给出数学推导、必要条件和观测方法。没有新增原 Wilson 采样，也没有取得共同物理质量下端。

## 两个结论

1. [双窗](math_tools/handoffs/2026-12-03/window-cut/WINDOW.md) 的两方向成本保留全部交叉，真实分母为 $D=\Lambda^*\operatorname{diag}(d)\Lambda$。冻结全部时间键、释放任意多不共面空间列，所有对同一外部零条件均值的试词，联合投影 Gram 至多为
\[
 \frac{(2x-1)L}{l^2(1-\psi_L)}\operatorname{diag}(T_1,T_2),\quad
 x=e^{2\beta},\quad \psi_L=2(\tanh\beta)^L/[1+(\tanh\beta)^{2L}] .
\]
$l\ge2L$，$T_i$ 是各自窗首到窗末的实际预测损失。[最坏背景证明](math_tools/handoffs/2026-12-03/window-cut/LAG.md) 不付列数，在原物理细化的斜率下系数为 $o(a^{1/4})$。[交换证明](math_tools/handoffs/2026-12-03/window-cut/SWAP.md) 在固定大小、有保留三边的组上把系数降至 $O(a^2\log^2(1/a))$，另付任意预定幂的绝对尾。消去分母前先验 $D$。空间放宽到一整色仍受限。[改用其余列](math_tools/handoffs/2026-12-03/window-cut/PREDICT.md) 后用原外弧分布下的两份独立长臂，分别测响应、校正和真实分母。
2. [八阶横向导数](math_tools/handoffs/2026-12-03/window-cut/EVEN.md) 只读旧两墙负半侧时，利用快度偶性与 $\cosh^9 u$ 加权，将旧侧预测上端由 .749 降至 **.6998**。这是同一固定应力分量和每个有限时间表的极限矩阵结论，沿用上游光滑分离矩与正谱假设。[平移半盒检验](math_tools/handoffs/2026-12-03/window-cut/HALF.md) 给一个只读移动半盒的有限扫试词和一条有符号差行。保留真实反射两臂。若在 $s\sqrt T$ 平移下沿无界时距取回 .90，按上游逐相和 Ward 条件，便给 $\Delta_\xi s^2>.03368626$。这个条件尚未取得。

上述两项使用不同的条件信息。第一项改变时间截面并固定某些列，第二项在两张原时间墙上平移空间半盒。上界、下界和两种 D 不交叉相加。

## 怀疑与反向对照

* 窗末才失重的符号例，差方向的绝对损失趋零而相对份额不降。投影消元对奇异代价须保留值域。不同掩码若近乎共线，联合响应可能远超各自的和。
* 三个完整有限转移圆把不等长的端点权与错误的等长平方对照。只固定两片后复制真实长臂，原短臂权必须留在外层。
* 半盒补全允许从固定填充起步。若偷看未给的原场作为共同起点，在无目标信息的模型也可伪造 1/2。无质量标量上八阶平移的差份额至多 $18s^2/T$。有质量标量同一类截断试词趋于 $\Phi(2s\sqrt m)$。这两项都不提供 Wilson 读数。

## 复算

从本包根运行，Python 标准库即可复算本卡六份报告和三个接口。Lean 按固定版本核对 26 个标量命题，没有形式化 Wilson 条件律、Fourier 移线或物理极限。加上游时需其依赖和运行环境。两套输入一共 167 个不同文件，第 23 轮的 135 项全部包含在内。

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/window-cut/check.py --lean
    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/window-cut/check.py --lean --upstream

|读数|复算与结果|
|---|---|
|4760 组真实形状的代数损失表、1600 个滞后覆盖|[window.py](math_tools/handoffs/2026-12-03/window-cut/window.py) · [记录](math_tools/handoffs/2026-12-03/window-cut/window.json)|
|三种完整端片权，共 43008 个外弧配置|[circle.py](math_tools/handoffs/2026-12-03/window-cut/circle.py) · [记录](math_tools/handoffs/2026-12-03/window-cut/circle.json)|
|100 个交换配对、44 个双段交比和 77 个单层替换|[swap.py](math_tools/handoffs/2026-12-03/window-cut/swap.py) · [记录](math_tools/handoffs/2026-12-03/window-cut/swap.json)|
|旧信息修正、近退化方向与拒绝非法矩阵|[predict.py](math_tools/handoffs/2026-12-03/window-cut/predict.py) · [记录](math_tools/handoffs/2026-12-03/window-cut/predict.json)|
|65536 个外舍入有理区间、角度与对数下端|[even.py](math_tools/handoffs/2026-12-03/window-cut/even.py) · [记录](math_tools/handoffs/2026-12-03/window-cut/even.json)|
|30 个双臂和条件补全模型、两种自由场|[half.py](math_tools/handoffs/2026-12-03/window-cut/half.py) · [记录](math_tools/handoffs/2026-12-03/window-cut/half.json)|
|矩阵与标量|[rational.py](math_tools/handoffs/2026-12-03/window-cut/rational.py) · [WindowCut.lean](math_tools/handoffs/2026-12-03/window-cut/WindowCut.lean)|

在卡目录运行下列有理示例。实对称 Gram 只接受同一真值或已联合验证的可行输入，复表先实化。原统计须另作同时风险与矩阵误差。输入 d 从第 1 步开始，x 是 $e^{2b\beta}$ 的指定上舍，lag 是比较间距。若提供 Bsum，另核 (2) 的迹上端。predict 接 [修正行 (12)](math_tools/handoffs/2026-12-03/window-cut/PREDICT.md)，half 的 U 是两源平移交叉，J 两列是同一试词表对原源和位移源的交叉。旧侧一致性检查只是必要检查。示例均为代数数据。

    echo '{"d":[1,1,1,1,1,1,1,1],"length":4,"lag":1,"x":"3/2"}' | python3 -B window.py row
    echo '{"D":[[2,1],[1,1]],"C0":[[1,2],[2,4]],"Ch":[[1,2],[2,4]],"J":[[1,0],[2,0]],"X":[["1/2",0],[0,0]]}' | python3 -B predict.py row
    echo '{"D":10,"U":7,"C":[[9,9],[9,9]],"J":[[9,6],[9,6]],"a":[1,0]}' | python3 -B half.py row

## 原件与外部对照

* 上游 [moving-cut](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/5b1429218fa537c0fdd69fa49bdeb550c87471d7/research/moving-cut-2026-12-03/math_tools/handoffs/2026-12-03/moving-cut/README.md) 的 [135 个原件散列](math_tools/handoffs/2026-12-03/window-cut/inputs.json) 和 [quarter-plane](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/7f15b9f0f299df3a0e2f3cafd689f363e4071ddc/research/quarter-plane-2026-12-03/math_tools/handoffs/2026-12-03/quarter-plane/README.md) 的 [167 个原件散列](math_tools/handoffs/2026-12-03/window-cut/inputs24.json)。原 ZIP 的 SHA256 分别为 9bf2e9d4a601c5a7e5342b3b06b3b8b3bdd386a6ed7730b88da12cc4305336c9、520ef18253471a02e80483955ae36f64b5cb6c0d515f5391caafac74338bbadc。两包独立解压及原入口完整复算通过，另有 15 和 16 个上游 Lean 标量。
* [Lemmens 与 Nussbaum，定理 2.9](https://arxiv.org/pdf/1304.7921#page=9) 用于正核的射影收缩。两条跨时段、转到平方范数和按独立组张量化在本卡另证。分段正核由 [swap.py](math_tools/handoffs/2026-12-03/window-cut/swap.py) 测试。没有借用 Wilson 谱隙。
* [DLMF 10.25](https://dlmf.nist.gov/10.25)、[10.29](https://dlmf.nist.gov/10.29)、[10.32](https://dlmf.nist.gov/10.32) 用于修正 Bessel 方程、递推和角色积分。[5.12](https://dlmf.nist.gov/5.12) 用于 Euler 积分。单电层比较和角权仍须按原模型证明。
* 12 月 3 日沿用 48 小时公开源缓存，SHA256 为 2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd。核验仓 319ecd52，OpenAI 3344da59，Anthropic 487d5598、6e837e75，DeepMind 9b620a92、0647711a。只记录版本，未引入新的模型结论。

建议独立复核两个易错点。第一是两对端点的交比因子二与交换时每组两个号的线性分解。第二是第八阶源只取一种分量，正负频率共同的归一及训练程序禁止读取未给的原场。
