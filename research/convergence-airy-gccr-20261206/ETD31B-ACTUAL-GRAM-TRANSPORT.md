# ETD31B｜真实 Gram 占有、伴随联络覆盖与有符号交换

2026-12-08。从 ETD30 `2585ba1c` 继续，保留研究期间收到的 ETD31
`0329d83a`、ETD30-WORD-FIBER `907ed433` 与 ETD32 `b8080e9f`。
本组完成经去重的 **20 个实际障碍—来源蒸馏—回攻事件**：LI5、RR5、RC5、
QT4，以及一个新的全局伴随联络覆盖回攻 GA1。旧 QT3 已归还 ETD28B，计零。

**主要结果：在真实 Wilson 测度中，局部 Gram 响应达到热涨落尺度的占有率
已得到统一正下界；局部非交换占有进一步给出全四维伴随联络的高概率能量
下界；目标类别偏差则被接到真实运输流和完整双接缝有符号拒绝矩阵。后两者
所需的中心奇动力学估计仍然开放。**

## 三个可直接使用的量化接口

1. 在各向同性端点，令
   \(m_\beta=\frac32\frac{I_2(6\beta)}{I_1(6\beta)}
   [1-(I_2(6\beta)/I_1(6\beta))^2]\sim3/(4\beta)\)。
   对合规分离的 n 个星，在明确的私有链接和源条件下，
   \[
   \mathbb P(R_e\ge m_\beta/2\mid\mathrm{ext})\ge1/16,\qquad
   \mathbb P(\#\{e:R_e\ge m_\beta/2\}<n/32)\le e^{-n/128}.
   \]

2. 对全四维原始伴随连接二次型，实际局部弱 anchor 加上每个粗盒的覆盖
   给出高概率的显式有限体积下界。在所列几何与对数耦合尺度条件下，
   \[
   \mathbb P\!\left(\lambda_{\min}(L_U^{\rm ad})
       \ge\frac{c}{\beta^2\log(V/\delta)}\right)\ge1-\delta.
   \]
   精确常数、一般矩形及源条件见 GA1。这不是横向切片谱隙或物理转移
   Hamiltonian 的谱隙；新的概率论证不依赖 ETD11 联合坏面尾界。

3. 完整双接缝的规范协变增广 Haar 对合，保留全部实际作用变化 Delta。
   取 \(A_{\rm acc}=\min(1,e^\Delta)\)，则
   \[
   b=\mathbb E[s(1-A_{\rm acc})].
   \]
   对不随对合改变的源振幅，进一步精确有
   \(A_{ij}=\mathbb E[s(1-A_{\rm acc})\overline{\phi_i}\phi_j]\)。
   因而下一步可直接估计实际有符号拒绝矩阵，以接入共同源条件
   \(-qB\preceq A\preceq qB\)。构造本身不证明接受率或抵消足够大。

## 完整交付

- [完整中文说明、全部主公式与适用范围](etd31b-actual-gram-transport-20261208/README.md)
- [实际局部 Gram 响应证明](etd31b-actual-gram-transport-20261208/local_input/ACTUAL-GRAM-LOWER.md)
- [全局伴随联络覆盖证明](etd31b-actual-gram-transport-20261208/global_adjoint/GLOBAL-ADJOINT-COVERAGE.md)
- [真实行损失与运输流证明](etd31b-actual-gram-transport-20261208/row_reserve/README.md)
- [移动完整双接缝与 word-map 障碍](etd31b-actual-gram-transport-20261208/quotient_transport/README.md)
- [精确下一步输入与失败估计](etd31b-actual-gram-transport-20261208/OPEN-INPUTS.md)
- [二十项去重事件账本](etd31b-actual-gram-transport-20261208/EVENT-LEDGER.json)
- [六程序复现记录](etd31b-actual-gram-transport-20261208/REPLAY.json)
- [内部审阅、修正与归属](etd31b-actual-gram-transport-20261208/REVIEW.md)
- [并发成果的精确接合](etd31b-actual-gram-transport-20261208/CONCURRENT-INTEGRATION.md)

这些是 **PROVED-DRAFT** 的有限数学结论及有范围的内部检查。解析证明、
精确有限算例和浮点连续求积分开记录。未进行外部独立模型审稿、Lean
内核验证、完整相互作用 Wilson Gibbs 抽样或继承 ETD11 的独立审计。
完整物理源覆盖、空间延伸、谱匹配、连续极限及质量间隙保持 **OPEN**。
