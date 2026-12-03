# 同源动力学估计：公开交接入口

## 当前结论

最新两包将下一步收紧为：**在同一正物理缓冲、同一旧残差与原始成本预算下，构造能取得净增益的空间词，并证明这一增益在扩盒、细化及晚时保留。** 只增加非线性次数，不能代替空间覆盖和时间匹配。

优先阅读 [UPDATE-1821.md](UPDATE-1821.md)，再看冻结的 [17:55报告](REVIEW-1755.md)。后者记录上一轮推导与建议，18:21增量明确补充其适用范围。历史报告中的“未提交远端”等状态，指该轮完成且尚未获得本次写入授权的时点。

## 四项交接

|项目|本包内容|后续需要|
|---|---|---|
|正向衔接|真实损失的加权块 Schur 判据；源加权副本连接；新增信息的局部覆盖余项；同源滤子校准；有限预算截断夹逼|原 Wilson 上的新块下端、交叉尾、源加权连接及归一预算|
|怀疑派核查|区分普通 Gram 成本、同源响应、无界物理稳定性；保持源、相、分母、空间可测性、缓冲和统计事件|不把有限盒正号迭代；不把单面加性词扩大为跨面联合函数|
|反向对照|统一 Toeplitz 下端与无隙共存；稀有事件可承担全部源方差；正缓冲可以改变闭空间逼近；无质量滤子校准|新候选应排除明确反例，或明确不适用的假设|
|复算入口|`python3 -B check.py`，固定输入和输出摘要，外层 SHA256SUMS|复算覆盖有限模型代数，不覆盖 Wilson 测度、平衡偏差或连续极限|

## 文件导航

- [band/REVIEW.md](band/REVIEW.md)：固定时间带、线性过去能力上限、块 Schur 与有限核心证书。
- [geometry/REVIEW.md](geometry/REVIEW.md)：三朝向残差、空间支撑、滤子预算及独立的谱集中条件。
- [line_window/REVIEW.md](line_window/REVIEW.md)：同一有限盒的谱窗与新空间带。
- [line_innovation/REVIEW.md](line_innovation/REVIEW.md)：原面表成本、双墙、早时两列与正谱反例。
- [buffered_face/REVIEW.md](buffered_face/REVIEW.md)：同缓冲下的有限预算次数截断与二次线残差。
- [buffer_residual/REVIEW.md](buffer_residual/REVIEW.md)：任意次数单层范围、窄带限制和新残差数据。
- [literature/targeted_dynamics_sources.md](literature/targeted_dynamics_sources.md)：五篇论文的可移植机制及未付前提。
- [AUDIT.md](AUDIT.md)、[inputs.json](inputs.json)、[check-results.json](check-results.json)。

## 建议分析侧接收的三个问题

1. 固定物理时距，以 `P^(2n)p` 为目标、`P^n p` 为旧列、`P^n g` 为新列，在同一六项反射表中认证 Schur 残差增益；不要把微步 n=1 的常数直接沿用。
2. 对单面加性词先记录原始范数预算，再由四边积分选截断次数；超出这一类的跨面乘积或完整带函数另立输入。
3. 分别控制旧边界记忆和新增带未覆盖误差。副本交换、稳定分解、块比较矩阵可以分工，但各自仍须取得同源、同尺度常数。

本包不分配正式阶段编号，不修改既有工具库的验收状态，也不宣称已经写入研究机的本地主控队列。
