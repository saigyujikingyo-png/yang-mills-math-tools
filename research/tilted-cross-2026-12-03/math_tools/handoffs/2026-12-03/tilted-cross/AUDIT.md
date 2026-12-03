# 第十八轮复核记录与来源

## 数据边界

本轮读[上游固定目录](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/46aea603187b0430ede0b40428b01c5db8a96037/research/tilted-spectrum-2026-12-03/math_tools/handoffs/2026-12-03/tilted-spectrum/README.md)及[独立包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/46aea603187b0430ede0b40428b01c5db8a96037/research/tilted-spectrum-2026-12-03/wilson-tilted-spectrum-2026-12-03.zip)，ZIP SHA256 为 `9e6c5399606796cda1be7f1ee106d84881d5505288d5a9501f6ac178e73bb6ca`。逐项核 70 个输入，完整列表在 [inputs.sha256](inputs.sha256)。两盒 β=2.299188。首批每盒 24 条链，编号 38000 至 38023，另每盒 40 条链，编号 42000 至 42039。每条 56 帧，原种子全部重跑，四个数组逐元素相等。共 7168 帧，未另开生产链、未重跑两份旧缝合梯或第 265 阶段的 72 库。

沿用 [GAIN-PLAN](../tilted-spectrum/GAIN-PLAN.md) 的每模 15 尾，共 105 个单侧端点。每尾风险 .02/105，整链为单位，Student 39 自由度。原两组旧纯度输入各 .015。每项计入原热项和舍入留量。按空间偏移重新求和，用扩展精度和两端对称平均，取传播次数**之和**。重新算出的端点与原档绝对包络及对角端点相差至多两个 \(10^{-14}\) 单位。保留原来的绝对上端，另将重算的两端外放两单位。原始端点含统计和数值工作假设，之后在固定整数端点内使用有理判号。

[校正行](SIGNED.md)和[扣墙行](MIRROR.md)只用同一份验收事件，名义联合 .95，依赖平衡、整链独立和 Student 模型。首批 14 张 2×2 档另计 .95，若同时引用两批可按原共同热端点及两组抽样误差作并集界 .93。回溯 Schur 方向、单壳积分和七对可逆链均不计入这个事件。第 265 阶段旧上端仍约为变长门槛的 17.82 倍，不把它作新增长率输入。

## 解析传递的复核

[ANNULUS](../tilted-spectrum/ANNULUS.md) 式 (3) 的半高圆由 \(W=(1+\zeta)^2/\zeta,\ B=2+2\cosh b\) 给出。交换 \([0,4]\) 和 \([B,\infty]\) 的反演 \(4B/\overline W\) 固定 \(|W|=2\sqrt B\)。两实频测试各给一个 Fourier 衰减，需取两上端的较小者。其联合管域是两虚高绝对值之和小于全高。折叠把 \(t+x\) 偶子格的谱分成原支和同移 π 支，前系数为二。先用偶时间正矩去掉零能，再从割口两边反演。π 支在负乘子附近正则须用原轴非负转移。在反向合并时 \(\cos(k/2)\ge0\) 使加号支较大。故在上游正谱与带宽前提下，普通轴输出 \(\cosh E+\cos p\ge2\cosh(b/2)\) 与反向半角的因子一致。

[三动量式](../tilted-spectrum/WILSON.md) 的 \(\Phi'(s)=(1+s/4)^{-1/2}\) 在非负轴至多为一。故把较大的非负动量损失放在外层较强，需要共同可用的轴与横向测试；不能将三个独立下端相加。小耦合范围 \(0<\beta\le.60\)、格点单位和普通柱的先后极限保持原状。比较选出的切向词状态仍需核对指定相的压力或带符号迹。未把有限周期首试的 \(A=6-2\cos k\) 视作这些结论的必然推论。

## 本轮资料筛选

12 月 3 日从项目根运行 `python3 -B math_tools/tool.py feeds`，11 组公开源使用本轮次允许的 48 小时缓存。输出 SHA256 为 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`。OpenAI 与 Anthropic 公开仓、GitHub、INSPIRE、arXiv 的本次跟踪没有提供能替代 THICK 式 (3) 的动力学估计。以下仅列实际使用处。

* [Qiu 附录 A](https://arxiv.org/html/2611.35889v1#A1) 用于对照扰动选态的输入。其自旋模型的选择不能自动保证普通 Wilson 指定相。[Kazakov–Zheng 第 3 节](https://arxiv.org/pdf/2404.16925#page=20) 用于比对反射正性，不提供这里的带源增益。
* [NIST 的球面积分式](https://dlmf.nist.gov/10.32#E2) 可核对电卷积的 Bessel 阶次。[Hackett–Wagman](https://arxiv.org/abs/2412.04444) 提供多算子时间谱比较背景。留出事件的带符号上界及镜像新词成本在此另算。
* [Karateev 的二点谱分解](https://arxiv.org/abs/2012.08538) 用于守恒应力的谱结构。正谱的壳分解、阈值覆盖和指定相热极限是不同命题。THICK 将 \(\Delta\le m_*\le2\Delta\) 单独列为项目附加假设，本包无需先有该式即可检验源谱底。
* [旧无界检验](../tilted-spectrum/ROUTE.md) 的薄层障碍以原路径成本为准。[厚带](THICK.md) 只用分离配对时明确切换为上端。不能从分离布局有正值，倒推未扣接触费用的实际预测收益。
