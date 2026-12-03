# 复核、来源与衔接

2026 年 12 月 3 日。主控[固定版 31ca3d10](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/31ca3d103d8a97232888e97b64dfeac0018cfe71/research/face-polynomial-2026-12-03/math_tools/handoffs/2026-12-03/face-polynomial/README.md) 的 [134 项离线包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/31ca3d103d8a97232888e97b64dfeac0018cfe71/research/face-polynomial-2026-12-03/wilson-face-polynomial-2026-12-03.zip) SHA256 6c177ca9f95520e411c175e83357f0c01c02563381ad8819becd2f7efb078788。匿名读回后在独立目录运行完整检查和三份附录，18 条 Lean 有理命题通过。包内只含上游旧场摘要，未宣称重建那 16 份原场。[输入表](inputs.json) 的其余来源为[上一轮 cf42dd7a](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/event-area-2026-12-03) 的匿名下载解包。固定输入共 19 份。

## 直接复核

* 多边的符号、两端空步、四次矩与压缩算子范围见 [SANDWICH](SANDWICH.md)。[有理检查](project.py) 按归一 Haar 的一坐标 Catalan 矩、第二类 Chebyshev 递推和直接展开计算 243 个带两坐标的有符号配对，135 个负值。还核对 169 个幂与最高权比较，以及 4160 个奇次递推值。有限表只检查局部代数。指数上端用缩放、Taylor 正尾和逐次进位重建。
* 移缝的两个迹和第三个逆向因子见 [SEAMS](SEAMS.md)。[独立检查](seams.py) 1122 个位置，1068 项能识别把联合右侧逆移误换为正移。187 个自伴例的两缝插入均相等。弦长式 (6)–(7) 与本轮同时整理的资料侧 face-shift/SEAM.md 结论一致，复核时稿件 SHA256 5857de57ec176e7d6216193aa6aeed64b10dd458539a39f3da78bfb637b69361。只记一次。这里 (8) 另在一倍与三倍缝上使用相同的 Lipschitz 函数。资料侧的同一缝内多位置差分有不同的采样成本。
* [双重失明](BLIND.md) 的真实有限格步骤依赖前轮有界插入的稠密值域与等变正交化。[反向复算](blind.py) 只检验五次单位根的字符代数和 768 个单片损失例。没有用有限矩阵模拟代替指定物理源。
* [多项式递推](POLYNOMIAL.md) 与 [数据](DATA.md) 的检验分开。外链首批冻结了三项。加长预热的第二批单列八项。试验按同帧实际乘积计费，逐链整合。更新代码用原 SU(2) Wilson 热浴，原场未取自上游读数。
* [Lean](SeamPair.lean) 的 26 项含导数界、符号恒等式和任意多步有理放大保收缩。未形式化 Haar 解析、OS 极限、支撑相覆盖或统计平衡。离线复算检查所列声明没有 sorryAx。

## 文献与公开来源

[Giusti 与 Meyer，第 4 节](https://arxiv.org/pdf/1211.6669#page=8) 的移动边界可表示热动量。这里两种插入均须乘回缝比并使用同一原分母。最小检查为反转第二个联合位移并重算实核迹。未引入已有热力学数值。[Lüscher 与 Weisz，附录 A](https://arxiv.org/pdf/hep-lat/0108014#page=13) 的分层结构用于固定截面和两臂条件积分，本文另核时间边活动及整条链的误差。[Lüscher 的转移正性](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf#page=7) 用于核查有限格物理空间。反例用每边非零表示系数论证稠密值域，无统一有界逆的假设。

项目公开源索引本次复读 SHA256 b71e20bdfda07edd564dabe5806dc7616fb2344bcc40a232b0d765f577ab7413。GitHub、arXiv、INSPIRE、OpenAI、Anthropic 及 DeepMind 入口沿用同一 48 小时快照。没有从模型叙述导入额外数学前提。
