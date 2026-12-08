# 有符号幂、真实端点锁定与规范解冻

本流接在 APO20 的增长环接口上，完成五个相互衔接的解析返回，
全部为明确范围的 **PROVED-DRAFT**；证明在 [REPORT.md](REPORT.md)。

首先，对原共同测度的 B=T* T 与 D=Q* Q，令
c_k(y)=∫|B^k(y,z)|dπ(z)，保留“先有符号复合，再取绝对值”，得到

\[
 I-T^*T\succeq M_{1-c_k^{1/k}}
 \succeq M_{1-J_k^{1/(2k)}}.
\]

这是完整 L2 源的算子序估计。它不需对每条长环逐边伸缩，因而避开
原先 k^-2 的证明代价。实际 c_k 或 J_k 的物理尺度界仍须支付。

在 APO20 全部原始面元已保留的工程 rotor 条件中，完整表示 Parseval
和真实 D^k 下界给出 J_k≤32M q^(4wk)，q=β/(β+3/2)。
取 k=max(1,ceil(log(32M)/(2w log(1/q))))，可证明收缩余量≥1−q^w，
与横向线数 M 无关。β32、w8、M1024 时 k15，保守证书约0.30682743；
真实条件谱隙约0.53317498。这改善的是该桥证书，未将人工外部条件
称作典型 Wilson 构型。

随后完整恢复平坦侧面作用，发现五个端点外部 staple 会使同一
辅助 lift-parity 通道的范数在任意链宽上趋近1。进一步用真实
Wilson 平均能量和端点截面的酉等价，得到实际外部平均
E(1−||T_(eta,z)||)≤4ε_(β,V)=O(β^-1)，无需 RP。

这一条件范数锁定本身也不能解释为物理禁闭或物理慢模：
解除冻结时，只要原始端点链接构成森林，完整规范轨道积分使它们
严格联合 Haar。固定原始 lift parity 的未条件化算子于是恰为零；
若保留原目标 (-1)^m，其算子却是 b_G 倍常数投影，真实类别标量
仍完整留下。近乎最优条件源依赖被冻结的规范框架，不能在合并时
当作同一个固定物理源。

[检查程序](checks.py)已运行通过，记录在 [CHECKS.json](CHECKS.json)。
包含36个精确有理正核例、600个精确主子式检查、1200个实际边缘
浮点幂检查、72组80位公式计算、12组连续 Haar 径向求积、
26112个四维原面元关联、126组连续半球积分及34848个有限 Q8
规范框架枚举。各范围在 [SOURCES.md](SOURCES.md) 和事件账本中分开。
没有外部独立模型、Lean、区间积分或完整 Wilson Gibbs 抽样。


## Coordinator final integration count

All five local research processes were executed. After late concurrent
repository deduplication, this stream contributes 3 new counted events;
parallel reconstructions excluded: CD2 and CD3. The authoritative final count
is16 for the complete packet; see [aggregate ledger](../EVENT-LEDGER.json)
and [late intake](../LATE-INTAKE.md). No external review is implied.
