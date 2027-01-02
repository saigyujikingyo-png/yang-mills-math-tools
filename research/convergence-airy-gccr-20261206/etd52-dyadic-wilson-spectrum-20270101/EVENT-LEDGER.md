# ETD52 · 失效处、来源与可复核范围

2027-01-01 · [ETD51 基点](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/63bae19cf0e34a55bf622077b47b5c254f39422a) · [本轮入口](README.md) · [复算](REPLAY.json)

目标 P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING。原窗口外逐档取同一比例的余量会累积，正谱与短迹还允许 [IR2](../etd51-cycle-distinguishability-20270101/LIMIT.md) 的隐藏重根。各项在同一个目标上使用，不能将几条条件界相乘后宣布闭合。

## 公开材料的实际使用

复查 [OpenAI 数学目录](https://github.com/openai/math)、[Anthropic 项目入口](https://www.anthropic.com/research/claude-black-hole-physics)、[DeepMind 命题目录](https://github.com/google-deepmind/formal-conjectures)。目录仅用于筛查。另读以下局部推导，未要求这些来源证明 Wilson 弱耦合结论。

* [OpenAI 七稿，矩阵单位提取重数](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/The-arithmetic-tensor-curve-December-30-2026/VII/paper.tex#L1206-L1265)，读取固定提交的原文。原论证需要轨道上的分离与矩阵代数，不能直接推定物理可观测量满足该条件。这里只保留分别计副本、用投影核验重数的要求，ST 用有限群的字符投影，FT 用 Gram 矩阵。
* [Anthropic 合作论文，正谱项的线性表示](https://hexagonmath.org/pdf/2611.00174v1#page=8) 与 [Mukhametzhanov–Zhiboedov 式 1.8](https://arxiv.org/pdf/1904.06359v1#page=8)，读取正指数和、累计密度与模对偶所用假设。MC 直接用正权、两个时间倾斜和有限窗口，放弃这里没有证明的共形模不变性及其系数。
* [Aletheia 子式展开](https://arxiv.org/pdf/2602.21201#page=26)，读取形式变量下的行列式展开与独立性要求。FT 中球面关系会破坏朴素的单项式独立性，先在真实球面商上消元，再检验 Haar Gram 惯性。没有从形式秩推出 Wilson 秩。

## 按障碍合并的返回

|编号|原估计失效|所取机制、适配与结果|下一处缺口|
|---|---|---|---|
|SH/DY|CU4 中逐向输运的最大奇异值费用，短圆等价式本身也不能求和|[Chatterjee §9](https://arxiv.org/pdf/1602.01222#page=20) 的有序树及 Haar 结构与 [CU1–3](../etd51-cycle-distinguishability-20270101/CUBIC.md) 的奇异计数。保留全时间圈，用有界方向的非线性换元、扭转行列式亏损、网格内外分区得到 [DY1](DYAD.md)|压力误差乘周长四次方，超过新窗口仍会增长|
|MC|用单一短圆剪尾，物理末端的无量纲能窗随体积发散|上述正指数和与累计谱计数。先恢复首根，再对移动能窗作双倾斜。用上一档支付高能尾，得 [MC4](COUNT.md) 的稀疏阈值检验|还缺统一的评分上限与正变差|
|SL/LS|[Birkhoff–Hopf](https://ow3.math.rutgers.edu/~nussbaum/Pubs/nusseveson1995.pdf) 的直接最坏情形收缩在大裸参数时需极长记录，坏场加性概率会淹没亲和度|[条件方差](https://arxiv.org/pdf/1106.0709#page=2)、[凸域版本](https://www.math.u-bordeaux.fr/~mibonnef/Poincare__Toulouse.pdf#page=20) 与 [单面序](../etd50-collar-information-20270101/LOOPS.md)。单键管用球帽收缩、Schatten Hölder 及标记数指数矩，[LS1](LOCAL.md) 只付对数格宽|积分掉一色后剩余场的条件律改变|
|ST|总热权不分扇区时可能多付整个空间体积的重数，直接固定动量又可能漏态|[Giusti–Meyer 式 4–5](https://arxiv.org/pdf/1011.2727#page=2) 将平移插入变为已移位的周期。用字符正性、整数斜格换轴及增长横截面上的近交换路径，另由单点三符号分解得 [ST8](SECTOR.md)|零动量中心偶内部和成对平移差仍待估计|
|FT|任意小的逐根绝对误差乘上未知维数后不能控制热迹|矩阵单位与子式检验启发保留全部副本。以球面 Gram 幂同时给出核逐点序、动能算子序和圆配分上下端，[FT3](FINITE.md) 同一个有限传递控制各档|矩阵仍指数大，低能重数未算完|

按五个不同失效机制保守记录五组技术返回。若沿用前序 20 项目标，尚差 15，不把程序、来源目录、分支检查、对照例或同一组内的改进再计一次。材料阅读与推导在同一轮中交错进行，未断言这些技术为文献首创或每个段落均由某篇论文导出。

## 审核边界

本轮交叉阅读了 SH 的有条件带矩、低奇异方向的映射与对数行列式符号、LS 的端点作用和坏段幂矩、MC 的首根归一与双倾斜。保留 DY4 的较弱回退。数值回归覆盖扭转模、有限投影、正根重数、单点球帽常数、亲和度、含自环重切和近交换投影。没有对全体维数作计算机穷举。ST8 的四个整数上端可由 count.py 单独复核，脚本不证明从 Wilson 积分到该算式的解析步骤。没有生成新生产链、没有外部独立审稿、Lean 或已付清的红外主门。
