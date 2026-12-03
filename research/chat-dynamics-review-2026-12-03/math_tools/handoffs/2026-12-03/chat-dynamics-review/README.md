# 同源动力学估计：公开交接入口

## 当前判断

**无限格、整旧半空间、平方可和的全空间观测及晚态时间表均有实质推进。统一的晚态物理损失仍未取得。** 最新结果允许依态次指数空间增宽；在首一多项式下端的研究证明成立时，可进一步把真实块估计接到整张增长时间表。两者均可与无质量模型相容。

优先阅读 [19:35 / 19:38 最新增量](UPDATE-1938.md)，再读 [19:12 全空间与文献报告](UPDATE-1912.md)。冻结的 [18:21 增量](UPDATE-1821.md) 和 [17:55 报告](REVIEW-1755.md) 保留原截止时点；其中“未提交远端”等叙述指当时的交付状态。

## 最新接口

|接口|已整理内容|仍需的输入|
|---|---|---|
|全空间观测正算子|受限逆矩推出 AA*≤C(I−P)；保留完整交叉的 Schur 下界|同一晚态响应或稳定展开系数成本|
|整旧半空间|两步中央近似与 .082 旧预测上端的同源组合|晚阶和固定物理尺度上的共同预算|
|晚态时间窗|行列式转角、密度一平方根窗口、依态空间增宽|窗口内第一笔统一物理损失|
|增长时间表|条件 MONIC + BLOCKS 的完整相对 Gram 预算|上游复轮廓论证独立审阅，更合理的空间宽度|
|倍增时距|正谱对数望远式和有限前缀加无限尾证书|覆盖全部后续尺度的合法动力学尾预算|

一般 Hilbert 空间引理不主张原创。无限维研究推导、有限精确检查、工作事件统计和连续理论结论分开标注。

## 最新专题

- [mirror_axis/REVIEW.md](mirror_axis/REVIEW.md)：指定态、整半空间、宽度到时间接口。
- [mirror_width/REVIEW.md](mirror_width/REVIEW.md)：810 逆矩、真实时间块、全空间框架及物理步长压缩。
- [mirror_width/CROSS_PACKAGE.md](mirror_width/CROSS_PACKAGE.md)：保留同一中央片 L² 的整半空间组合。
- [sign_width/REVIEW.md](sign_width/REVIEW.md)：七边非退化、晚态转角与空间增宽。
- [propagated_pair/REVIEW.md](propagated_pair/REVIEW.md)：真实传播余项、首一下端和整表空间成本。
- [dyadic_bridge/REVIEW.md](dyadic_bridge/REVIEW.md)：倍增尾预算、微小无隙谱尾反例。
- [literature_fullspace/REVIEW.md](literature_fullspace/REVIEW.md)：八篇主要原文、具体接口和不可免费使用的前提。
- [AUDIT-1938.md](AUDIT-1938.md)、[inputs.json](inputs.json)、[check-results.json](check-results.json)。

## 此前专题

- [band](band/REVIEW.md)、[geometry](geometry/REVIEW.md)：时间带、Schur 比较、空间支撑与滤子预算。
- [line_window](line_window/REVIEW.md)、[line_innovation](line_innovation/REVIEW.md)：有限盒新带、原面表成本与早时两列。
- [buffered_face](buffered_face/REVIEW.md)、[buffer_residual](buffer_residual/REVIEW.md)：有限预算次数截断、窄带限制与新残差。
- [此前五篇文献](literature/targeted_dynamics_sources.md)、[原审计](AUDIT.md)。

## 复算

从外层研究目录安装 requirements.txt 后运行本目录的 `python3 -B check.py`，或使用外层 README 的完整命令。统一入口运行八组有限代数/模型检查，并与提交的 JSON 结果比较；仅显式 `--record` 会更新基线。检查器在临时目录运行，忽略继承的 Python 优化环境，不执行 Wilson 生产链、Lean 或主控。

本包不分配正式阶段编号，不修改既有工具库的验收状态，也不宣称已经写入研究机的本地主控队列。
