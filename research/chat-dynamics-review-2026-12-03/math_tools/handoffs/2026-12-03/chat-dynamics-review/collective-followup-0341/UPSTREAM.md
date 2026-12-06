# 上游更新与资料接口

## 冻结范围

本轮开始时评审分支头为 cbce755870741202810346065bad93207ac4e287，主分支为 930c434a1ea313c1067c5296d7ee076a83f9df9b。能力卡线程在 PR #1 的 03:35 回件明确读取前者；这只能确认前轮内容已被该线程引用，不宣称本轮尚未发布的包已被接收。

|输入|固定提交|本轮读取与用途|
|---|---|---|
|odd-physical，02:43|ee65e86232d8e5a03a5726591d99e18437626d87|实际单双环支撑、完整偶母 Gram、指定相条件及连续裸环局限|
|trace-shift-cost，02:53|97f938555fad0b548b5bb05ca557bf6c295eea36|实际同源平移成本、连续 KL 通道与时间差分|
|rest-shear-events，02:56|fadb228e52f1b7b175a636a3c6364e399e62de2e|零动量两列表、独立新批及共同事件|
|third-shear-gate，03:40|ff9443786f0309aa00754264dd4137344aff6eeb|冻结第三时间弱方向、完整成本与反向弧非零分母|
|same-bridge，03:46|1b1687ba1865c6ad342e87192634b3ed10502d40|同源物理桥/热圆比较、第三列 Schur 与严格盲例|
|能力卡，03:35|3c85acf919d9da3eb99f232b8b5387fcf49ab72c|单臂、Fisher、集体旋转、周长衰失和 Bernstein|
|能力卡，03:58|eb998a04c979c0b4f5338809d4b64bad5815cfa3|时间列、相对边界遗忘、正多项式积分、同桥扫描|

这是一轮有明示范围的定向审阅。源码、数据摘要、有限检查各自记录；没有执行全部仓库历史检查。固定文件 URL、缓存内容哈希及各子审阅的实际全文/节选范围见 [sources.json](sources.json) 与各子目录 SOURCES.json。

## 1. 两列表与第三列不要混成一个结论

[rest-shear-events](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/fadb228e52f1b7b175a636a3c6364e399e62de2e/research/rest-shear-events-2026-12-04/math_tools/handoffs/2026-12-04/rest-shear-events/README.md) 新批在 \(4^3\) 两列表上给下端 \(2.85934\cdot10^{-5}\)。\(6^3\) 用预置 \(r=.016\) 的全表辅助价格给 \(2.79546\cdot10^{-5}\)。两者各按标注的名义失败预算 .031507，仍依赖共用旧输入和整链统计假设。另有合并/网格优化数字，不能隐去选择与事件成本。

[third-shear-gate](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/ff9443786f0309aa00754264dd4137344aff6eeb/research/third-shear-gate-2026-12-04/math_tools/handoffs/2026-12-04/third-shear-gate/README.md) 的相消方向是 \((13,-842,4096)/4096\) 与 \((17,-659,4096)/4096\)。两种第三读者的响应区间均跨零。反向热圆弧给的 \(2.39\cdot10^{-209}\)、\(6.02\cdot10^{-259}\) 分母下端，只排除固定热圆上的零向量；它们不是晚态真空的一致归一预算。

[same-bridge](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1b1687ba1865c6ad342e87192634b3ed10502d40/research/same-bridge-2026-12-04/math_tools/handoffs/2026-12-04/same-bridge/README.md) 已把两列原零动量源留在真实三片桥几何中。真空下端 .8697286/.9999999999999，原热圆 .6654663/.99799998，半桥64格，名义联合失败 .045264。它使用旧短圆纯度及源 Gram 事件，而非本轮额外生产所得的无条件严格数值。

其 [SCHUR](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/1b1687ba1865c6ad342e87192634b3ed10502d40/research/same-bridge-2026-12-04/math_tools/handoffs/2026-12-04/same-bridge/SCHUR.md) 在同批全交叉上验证新增 \(PM,PB_*\) 第三读者，保守领先块及末阶仍未转正。严格正转移例能满足给出的时间区间而让这组有限读者真有盲线。这是观测能力限制，不是 Wilson 质量判定。

## 2. 时间列是真动力学比较，但端域必须对齐

[COLOR-TUBE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/eb998a04c979c0b4f5338809d4b64bad5815cfa3/research/frontier-method-distillation-2026-12-03/column-dynamics-1204/COLOR-TUBE.md) 条件于其余颜色路径时，同色时间列真实独立。任意正消息的一步最大相关界经张量化给
\[
I-P^{2s}\succeq(1-\tanh^{2s}\beta)\,T_{I,R}.
\]
该 Loewner 比较不按活动链接数付费，对任意 \(L^2\) 源而非只有加性源成立。跨颜色的集体冗余仍在 \(T_{I,R}\) 中。

[SAME-BRIDGE-SCAN](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/eb998a04c979c0b4f5338809d4b64bad5815cfa3/research/frontier-method-distillation-2026-12-03/column-dynamics-1204/SAME-BRIDGE-SCAN.md) 的扫描及逐步相对误差代数在各自原始端域中有效。直接拿物理桥下端作其极限值时，缺少原始端片与规范轨道的识别。本轮给出了差额公式和反例，并用端点局部规范刷新修补有限普通真空接口。[修补正文](ENDPOINT_ALIGNMENT.md)

## 3. 正多项式积分能付什么

[COLUMN-INTEGRATION](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/eb998a04c979c0b4f5338809d4b64bad5815cfa3/research/frontier-method-distillation-2026-12-03/column-dynamics-1204/COLUMN-INTEGRATION.md) 用正的指数多项式截断和精确 Haar 矩保持条件密度的相对误差。输入是真实外部场和真实管端，整个更新窗口的密度比可逐步相乘，适合晚态小分母。列消息的代数次数只随误差逆、列数等的对数增加；整体复杂度及目标的真实条件未来仍另付。

任意端点替换后的单列中央对数密度误差是 \(8\beta\tanh^{r-1}\beta\)。\(M\) 列的联合误差含 \(M\) 倍，即使物理比较常数没有 \(M\) 也不能省掉它。当前 \(\beta=2.299188,M=64,\epsilon=.01\) 的保守半径为593格。常数起始消息能改善常数，仍不能在288层圆内支付这项任意端点替换。[独立冷审与事件反例](sol_fisher/COLUMN_AUDIT.md)

[PAIR-POLYNOMIAL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/eb998a04c979c0b4f5338809d4b64bad5815cfa3/research/frontier-method-distillation-2026-12-03/column-dynamics-1204/PAIR-POLYNOMIAL.md) 在只放开相邻两片的特殊条件律上给多项式耦合价格；不能移用到任意长管消息。当前 \(\beta\) 下其保守常数约 .0001375，小于通用 \(\operatorname{sech}^2\beta\approx .0394738\)。其大 \(\beta\) 渐近价值需要对应的短管实际创新。

## 4. 裸大环与保域有限化

[DYN-01](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3c85acf919d9da3eb99f232b8b5387fcf49ab72c/research/frontier-method-distillation-2026-12-03/dynamics-perimeter-bernstein-1204/PERIMETER-DYNAMICS.md) 和 [COMMON-TRUNK](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/3c85acf919d9da3eb99f232b8b5387fcf49ab72c/research/frontier-method-distillation-2026-12-03/dynamics-perimeter-bernstein-1204/COMMON-TRUNK.md) 说明一类逐边仅一次的裸长环及共享干线表，其低物理能带可见度可随细化消失。实际 odd-physical 的固定布局双环可在边并集对称差满足条件时并入此障碍。不能推广为所有非线性字典都失效。

本轮的正时缓冲/实际读域表示尾提供一个不同接口：控制真实源在实际域最佳预测与有限字表之间的相对误差。它避免假定单个裸大环本身能保留低能份额，但还没有找到经济的子字典或原域非零创新。

## 5. 文献的可用部件

- [Lüscher，正转移构造](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf)：用于区分时间规范代表、规范投影与物理空间。原文关于两者的结构是本轮端域检查的重要背景。本轮有限纯规范 Perron 与投影关系另直接推导。
- [Lüscher–Weisz，分层积分](https://arxiv.org/pdf/hep-lat/0108014)：固定真实边界做条件积分、重用子格积分的明确数学组织。root读取了相关章节，子审阅范围另列。其 SU(3) 数值误差改进不自动成为本项目的统一动力学估计。
- [Bhattacharya–Lawrence–Yoo，控制变量](https://arxiv.org/abs/2307.14950)：Schwinger–Dyson 恒等式构造零均值控制，原公开演示为二维标量。本轮只把“保持目标、优化完整代价”作为方法对照；根读取的是摘要，规范场具体 Ward 公式在本包直接证明。
- [Witsenhausen，独立对最大相关](https://doi.org/10.1137/0128010)：本轮读取出版方摘要；COL-04 所需张量化在正交常数/中心化扇区上直接证明，不借未读全文提供额外结论。
- [Simon–Yaffe，周长上界](https://doi.org/10.1016/0370-2693(82)90815-2)：根核对出版索引，UV 子审阅读取三页原文，范围见其 SOURCES。经典环期望界与本项目的一步转移/低带表界是不同对象。
- [Ferone–Nitsch–Trombetti，加权凸域 Poincaré](https://arxiv.org/pdf/1207.0680)：Fisher 子审阅核读定理1.1，用于核查特殊两片盘模型。未将它宣称为四维 Wilson 全局 Poincaré。

本轮没有获得模型非公开推理日志。吸收的是公开论文、固定源码、能力卡所披露的方法及本轮实际构造，不以厂商名替代假设核对。
