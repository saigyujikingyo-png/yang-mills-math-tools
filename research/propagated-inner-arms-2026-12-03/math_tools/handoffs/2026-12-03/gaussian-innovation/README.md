# 倍圆旋转和原场三片试验

- [只测倍圆的排除线](../../../../scalar/shear_rotation_pair.md) 从同事件的纯度下端和倍圆旋转标签下端排除标准双重态。阈值 4/5 时，纯度超过 207/1849 且倍圆非恒等标签合率至少 106/175 足够。这个例子没有对应的新实测。任意非零中心、未投影的定向矩形和旧中心标签都不能直接代入。
- [原 Wilson 的高斯观测](../../../../scalar/shear_gaussian_innovation.md) 在有限强度区间把传播损失化成单链接条件协方差的平方积分。试词两侧和成本只需原三片，传播仍要用同一外臂。确认档上有 M、R 原得分的转用，Pz₂ 的旧配对仍容许零。注意 Pf 与 f 的一步差。
- [压力测试](report.json) 有覆盖率趋一的阈值试词和覆盖率趋零的低次多项式。两点先验不能替代 Wilson 作用。[接缝自检](seams.json) 采用合成 SU(2) 链接及精确小谱。[生产档转用](archive.json) 沿用 8e742267 的原工作事件。

复算使用 Python、NumPy、SciPy 和 Lean 4.32.0。可省去 --archive 或 --lean。Lean 只验十条标量等式，概率和场论推导见正文。520 项谱不等式及接缝排除采用有理数，正态积分和规范变换测试用浮点。6144 帧回读不重新生成链。

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/gaussian-innovation/check.py --archive --lean

最小新实验是固定真空、耦合和同一方向，在两片间做时间输运。取预先确定的一组空间剪切梯度和阈值，按式 (3) 读真实的左右邻片和协方差成本。先用 M 与 R 检查，之后固定物理 h 测平滑传播词。训练和留出分开。旋转热圆则另立联合风险，先看倍圆标签切换。两者不可合并事件。

## 12 月 3 日的资料核对

按 48 小时缓存复查 GitHub、arXiv 和 INSPIRE，含 OpenAI 数学稿、Anthropic formal-math、DeepMind 公共成果与独立核验仓。采用公开方法包里的分开训练、保留反例、冻结命题和独立有理复算。没有从模型陈述或数值结果引入四维 Wilson 假设。[Montanari §A.1](https://arxiv.org/html/2305.10690v2) 提供高斯观测过程的原型。式 (1) 利用 Wilson 时间键的等长和对称。 [2612.00046](https://arxiv.org/abs/2612.00046) 讨论问题表述，未提供所需的统一下界。秩容量[上游版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/rank-floor-2026-12-03) 本地全核 32 梯、98304 行、18144 与 121164 份列表，19+27 条 Lean 标量。独立包附其原命题，复核旧梯须用上游包。
