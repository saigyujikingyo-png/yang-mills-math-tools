# ETD55 · 来源、失效点与回攻

2027-01-02 · [入口](README.md) · [障碍票](TICKETS.md) · [前轮基点](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/31c464d0669e7a2ae2104d2902c50c723cc41700) · [重放](REPLAY.json)

主门 P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING，状态 OPEN。沿用 [前轮跨年物理读记与行号](../etd54-cross-period-vacuum-20270102/PHYSICS.md)。[OpenAI 原目录](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/history.md) 的引力 390 III、IV、VI 提供有范围的级数、端点、带权误差区分，388 V 提供缓冲区，391 V 提醒窗口与极限次序。此次实质细读集中于下面的真空步骤。没有把同一批论文重新计次。

### 依赖与证据范围

[11 月 Yang–Mills 原稿](https://github.com/yang-mills-group/OpenAI-informal-20261115/blob/6ca21d98b4022263fd7f2a3de5b5913b8495ee02/continuum-yang-mills-theory.pdf) 据 [档案说明](https://github.com/yang-mills-group/OpenAI-informal-20261115) 于 11 月 15 日收件。使用的 PDF SHA-256 重验为 1b010c933d7fa42ac693b6f3fba27ff1a7b9e32564d811ba5f66e10c814fac24。按印刷页从原文核查。另复查 [社区提交索引](https://github.com/yang-mills-group/YM) 和 [11 月形式化范围](https://github.com/yang-mills-group/OpenAI-YM-20261104)。其比较器没有给出本仓库需要的间隙与唯一性，形式化范围不自动覆盖我们的跨周期规则。

* [Fernández–Procacci，Cluster expansion for abstract polymer models，math-ph/0605041](https://arxiv.org/pdf/math-ph/0605041#page=9) 的生成树组织与原稿 §12.2 的命中记账一起用于 Re 和 NR。只准在整数位置的相容关系和有权绝对和成立后使用。
* [Lüscher，Selected Topics in Lattice Field Theory，§2.1，(2.9)–(2.13)](https://luscher.web.cern.ch/luscher/lectures/LesHouches88.pdf#page=8) 从相邻切片、时间键及半权空间面恢复正传递与迹。对照 [Giusti–Meyer，1011.2727，pp.1–2](https://arxiv.org/pdf/1011.2727#page=2) 的动量热权读数。EN 用同一全迹的时间幂变分，未调用无限体积 Ward 恒等式。
* 复查 [Anthropic 合作稿 The spinless modular bootstrap at large central charge，§2 p.8](https://hexagonmath.org/pdf/2611.00174v1#page=8) 的正系数指数和及真空例外。IR 只用真实热权的非负性，单独去一份真空，不使用二维模不变性。
* 复查 [DeepMind Aletheia，2602.21201，p.26](https://arxiv.org/pdf/2602.21201#page=26) 形式行数与实际重复行消元的反例组织。这里只作审计提醒，记录相同读数不能代替重数匹配。新测试保留重复位置、共用标签和交换次序错误。未将形式多项式结论迁给 Wilson 概率。

### 去重后的研究记录

|组|障碍与回读|新的回攻及边界|
|---|---|---|
|R|共享标签在独立积分后失真，未固定根的表大小不同。原稿 pp.37–38、110–148、153–160|[Re](RECORD.md) 逐根恢复联合读数、硬查询、边缘协方差和失败分支。在固定处方下到排斥恢复，不能延伸到任意独立编号|
|J|长标签可能通过短数组写回。原稿 pp.161–189、§8 外代数提升|[JT](JETS.md) 分离实际消元与网格估计，定位合并动能系数。全域函数与导数必须匹配|
|D|强制归一化放大和一次标记消耗未计。原稿 pp.148、157–160、185–197、212–217 及树估计|[NR](NORM.md) 两档指数、带旗标树和单读数放大。仅有末态范数不能推出这些输入|
|A|真实启动、历史残差和补零不相容。原稿 pp.190–194、206–207、211；前轮 388 V|[SP](SPLICE.md) 整个移植边内递归编号、真实旗标组件及试探步比较。依赖 U1–2 单盒估计在所选处方有效|
|V/P|固定期归一收敛没有常数，重新射击改变裸作用。原稿 pp.197–217 及前轮 390 IV、VI|[UV](LIMIT.md) 改用细端唯一性和固定平坦点的核，再延拓到全部实边。U3 只在这组需要|
|B|测总配分时四边一起变，热熵却要单轴导数。Lüscher 与 Giusti–Meyer 的未投影迹|[EN](ENTROPY.md) 从纯轴二阶矩控制混合差分，给出有限误差区间及连续熵公式。数值常数较宽|
|IR|少数能级和大量副本可有相同指数开销。正权指数和及真实传递半群|[IR](RATE.md) 不同子列的上包络率相等，全谱反向界需 L。保留拥挤谱、软模及无质量/有质量对照。红外正率待证|
|TA|加倍差涉及未知首根和末档。[Umeda 等固定尺度温度积分 (2)–(3)](https://arxiv.org/pdf/0809.2842#page=1) 与 VA2|[TA](THERMAL.md) 同一冷盒消去首根，直接改为三个时间周长的原始 Wilson 面亏损积分。仍需真实整链上界|

按独立障碍合并为 8 组，沿用 20 项目标还缺 12，不以复核、程序或不同余项凑数。相同来源仅在所回攻的机制不同处复用。没有宣称文献首创。

组内交叉复核 SP、UV、EN 与 IR。已修正移植灰带的编号，补了平坦核的固定下界、目标全工作带假设与上极限的取序。八个程序在新临时目录分别运行两次，标准输出一致。除群恒等式和代数对照外包含浮点自由场检查。未新增四维 Wilson 抽样，未运行 Lean 或独立外部模型验算，未验证生产谱或极限态。
