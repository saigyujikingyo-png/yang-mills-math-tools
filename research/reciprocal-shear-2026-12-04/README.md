# 同一磁剪切的反序七矩与立方体条件方差

按第 43 轮固定版 aa8eab7a 复核原条件域、热圆反向项及分母。普通 Wilson 立方体同端点、同旧前缀的接触份额可提高到 \(41/2752704\)。另用原三时距母源 M 的七个相关，给同圆的两格分母提供逐尺度上下界。以下确定性结论和两盒实测各有独立适用范围。[上游原稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/aa8eab7acaa2d9b85268c60f5b92c165edb5b62a/research/shear-susceptibility-2026-12-04)

|输入|本卡交付|仍需的动力学信息|
|---|---|---|
|端点、旧前缀、两条中央私有边|立方体 g 的新带份额 ≥ \(41/2752704\)。同盒真空 \(g-P^k g/256\) 对任意 \(k\ge1\) 的份额 \(>3.6\times10^{-6}\)。|正物理缓冲的原三时间磁剪切在同端点上的实际弱组合响应。[证明](math_tools/handoffs/2026-12-04/reciprocal-shear/CONTACT.md)|
|同一 M、N 层热圆、\(N\ge10d\)|系数 \((1,-11/64,1/256)\) 的同圆七项在 \([(213/256)^2,1](math_tools/handoffs/2026-12-04/reciprocal-shear/W_{2d}-W_{4d})\) 内。对原 \(c_\star\) 另给显式补弧误差。|原各向同性时间真空中的倍距和是否有跨盒、跨格距的共同上界。[证明及系数](math_tools/handoffs/2026-12-04/reciprocal-shear/CIRCLE.md)|
|同圆的 \(W_0-W_2\) 和若干偶分离矩上端|有限圆上 \(W_2\) 的最大允许值可用一维有理二分求出，同一二态自旋达界。|给出时间真空的占比预算或自身分离读数，再接物理原源。[有限圆优化](math_tools/handoffs/2026-12-04/reciprocal-shear/RATE.md)|

### 两盒读数

在 \(\beta=2.299188\) 的 \(4^3\times48\)、\(6^3\times48\)，各取原公开首批的八条完整外链，每链 24 帧。旧列逐位一致；本次补齐时距 2 到 24，按同帧保留全部符号交叉。三档 \(d=1,2,4\) 的 \(\beta^2\sum S_d(c_{\rm rev})\) 双侧工作区间，四格为 \([0.00017247,0.00402721]\)，六格为 \([-0.00032604,0.00285663]\)，按展示数向外取整。每盒三条单档和两个理论端点余量的区间均包含零。两盒共十二行使用名义 .05，整链 t 模型、原平衡及浮点垫参与解释。全体来自旧种子，属于回溯测量。[预定读法与事件](math_tools/handoffs/2026-12-04/reciprocal-shear/DESIGN.md) · [全表](math_tools/handoffs/2026-12-04/reciprocal-shear/report.json)

六格首列 .0384061 与本次两格分母是两个观测。原六格空间弱方向的响应区间仍跨零。有限热圆和固定空间的时间真空分别记账。沿指定物理相的无界时间损失和稠密源覆盖仍开放。

### 复算

在解包根目录运行，依赖 Python、NumPy、SciPy 和 SymPy。Lean 4.32.0 验 15 条标量算术；C++17 和 GCC 用于可选的原链重放。常规验算只读工具文件。

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/reciprocal-shear/verify.py --lean --upstream
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-04/reciprocal-shear/verify.py --seeds --jobs 6
python3 -B math_tools/handoffs/2026-12-04/reciprocal-shear/cap.py 12 1 6=5971968/6926689
~~~

最后一行依次给圆长、接触费用上限以及“原偶时距=同事件上限”。输出是最佳允许上界本身的向外十进制包围。例如两格上界为 \(10381968/6926689\)，显示约 1.49883559。可以追加多个分离时距，用同一个谱点求共同优化。另有 378 个正反谱核、400 个有理三点折叠谱行列式及达界例。第 43 轮原 61 项包随附，SHA256 为 0dee690078d155e565017fc2f972aba7dbaad05f3fb750ced4b29097409ca32d。

### 外部方法对照

本轮复查项目的近期公开源清单。新推导用到的外部数学输入为 Wilson 作用的正转移、Bessel 导数和原场分层的条件独立性。检验分别使用真实热反向谱、定向条件方差和共享时间端片的奇偶时距。没有借用外部质量隙假设。[Lüscher 原文](https://doi.org/10.1007/BF01614090) · [NIST 导数递推](https://dlmf.nist.gov/10.29) · [Lüscher–Weisz 分层方法](https://arxiv.org/abs/hep-lat/0108014)
