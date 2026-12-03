# 2026 年 12 月 3 日第十六轮核查与外部来源

## 原件与执行范围

* [line-transfer 固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/02e66f4aab1845c6cc8a652315e453259ebc6f57/research/line-transfer-2026-12-03/math_tools/handoffs/2026-12-03/line-transfer/README.md)与[原包](https://raw.githubusercontent.com/saigyujikingyo-png/yang-mills-math-tools/02e66f4aab1845c6cc8a652315e453259ebc6f57/research/line-transfer-2026-12-03/wilson-line-transfer-2026-12-03.zip)。SHA256 `61a03de81acd147ac64ccc8a6ae67b3c8faf5cb5a215618916788afc1c5fdba5`。按总散列核准下载件后，将其中 209 个对象与本机逐件核对。另保留[上一轮单行证明](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6c9f5799c31f4c61459756747d343c04a7f36c21/research/band-loss-2026-12-03/math_tools/handoffs/2026-12-03/band-loss/BAND.md)和系数程序。共 211 项，见[输入清单](inputs.sha256)。
* 在独立解包目录复跑上游三份附录、21 条 Lean 标量、两盒短流复矩阵及 8 条外链，首尾冷热各一对，共 448 帧逐位一致。全 7168 帧用于模式复算和另列的空间带读数，没有新开独立链或复跑两份旧梯。第 265 阶段旧几何的工作上端仍为原预算 20.911742 倍。
* 新的[26 条 Lean 算术](LineWindow.lean)只核代数恒等式、清分母的比较和整数常数。条件律、算子域、谱表示、极值及物理极限为纸面分析。新程序分别复算[热权](orbit.json)、[生产点接触与宽度](contact_width.json)、[新增预测](innovation.json)、[稀疏性与反例](tails.json)。

## 对主稿的三项检查

**频率接触。** 在[电面稿第 2–4 节](../corner-team/seed16-explore.md)中，以 y 作传递方向，原 t 成为片内坐标。核乘子在不同电边独立，顶点投影与中心卷积对易。沿同一 y 步的两次插入，只有完全相同的电边才会令真实乘积与 \(T E_e E_f\) 不同。原时间 t 不同即消去接触。光滑本征向量上的 \(C^*_{-1},C^*_1\) 分别对应 \(E^*E,EE^*\)，由加权 Hilbert–Schmidt 控制定义域。对 \(0<x<1\) 的正反谱对，非零频乘子分子 \((x^{-1}-x)(1-x^L)\) 正好给总质量。总质量稀疏只用于控制对角型，再用谱集合上的正性取变差。若把总质量为零误读为跨谱变差为零，带两个原子的 \(\delta_1-\delta_2\) 即会误报。它能嵌入取向量 \((1,1),(1,-1)\) 的两块正矩阵测度。

**首段估计。** [PLANE](../line-transfer/PLANE.md)在非零 y 频率上先消去面差，再对同组分式求和，最后恢复 \(\sin^2\theta\)。未把晚时间的整张表放在零片试词内。原接触滤子在非负漏项类中达到 \(1/S^2\)，[式 (7)](FILTER.md)给解除符号限制后的最优值。对全时间的平方和先固定有限张表，在同空间取时间真空，再增大表。首段为零时，从 \(P f_j\) 移回 \(f_j\) 确实要付逆半步。[式 (10)](TAIL.md)列出各层递推的宽度和下端。不能先随格距移动首层再当作时间零。

**真实新增信息。** 先让每份原反射矩沿相同盒的时间圆收敛，再用 x 镜像上控旧预测。两道 x 墙须有包括时间链接在内的四维全部切向边。此前[镜像公式](../mirror-prefix/MIRROR.md)的未解释平方保留。空间带工作事件用实际 \(D=C_{2n}(0)\)，新上端只在同一归一中传递。对线性证书的衰失、精确旧信息残差化及放开全部非线性带信息，分别给出了不同范围，没有删去旧信息后宣称完整增量。

## 公开材料筛选

本轮运行 `python3 -B math_tools/tool.py feeds`，48 小时缓存输出 SHA256 `2ae20b349b1bd4c8c0f7f8e4a836d9c0d113ab916c050684265a2a155b05ebbd`。GitHub、arXiv、INSPIRE 及模型公司的既有跟踪项在该缓存内无新增。另查本轮用到的原文与方法。

1. [Segura 的 Bessel 比 Riccati 比较](https://arxiv.org/abs/2105.02524)提供从相邻比的微分方程构造可核查屏障的思路。[NIST 递推](https://dlmf.nist.gov/10.29)、[积分表示](https://dlmf.nist.gov/10.32)和[正级数](https://dlmf.nist.gov/10.25)用于对照阶数和归一。[本轮式 (4)](CONTACT.md)的具体屏障逐式推导，并对两档有理指数核算。
2. [给定极点的有理函数 Bernstein 估计](https://doi.org/10.1112/jlms/51.3.523)及[有理空间中的 Chebyshev 问题](https://doi.org/10.1112/jlms/50.3.501)作为方法线索。本文所用的是正半轴、指定简单负极点及无穷处首项 1/s 的约束，另给直接交替证明，不以书目中的一般结果代替。最小检验是单节点与双节点，另以有理正切合角直接构造小表。
3. [Lüscher 的正转移构造](https://bib-pubdb1.desy.de/record/396349?ln=en)支持换轴与不变子空间读法。在原热迹使用立方轨道时，须保留空间周期和规范投影。[固定磁通量的紧方向研究](https://arxiv.org/abs/2612.00849)使用另一种零模处理，未将其阈值搬给普通立方盒。
4. 跟踪 [OpenAI 公开数学材料](https://github.com/openai/math)和 [Anthropic 形式化仓](https://github.com/anthropics/formal-math)。本轮采用的可复核组织方法是先给有限精确对照，再把可执行的标量部分与完整算子证明分开。核验项包括主稿 28 端点原样重算、独立 14 尾工作事件与两个反例。没有从公开署名猜测未披露的推理过程。未找到能直接保证原各向同性物理族晚时间正余量的外部定理。
