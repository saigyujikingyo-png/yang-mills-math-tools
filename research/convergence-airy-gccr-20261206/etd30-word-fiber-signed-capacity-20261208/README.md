# ETD30-WORD-FIBER — 实际全接缝积分与有符号源容量

2026-12-08。完整结果标识：**ETD30-ACTUAL-WORD-FIBER-SIGNED-CAPACITY**。
初始现场基线 `e3581554d0722292821d91de3c0fea03be494dde`；实际发布父提交见
[PROVENANCE.json](PROVENANCE.json)。轮号与同时发布的 ETD30-RELATIVE-REFLECTION
并行使用，以完整文件名区分。研究草稿，非工具包验证发行版。

**本轮完成 20 项真实研究回攻：四条相互关联的链，各五项。**
主要推进是：构造覆盖整个目标类别的原始四维 Wilson 正积分核；计算共享生成元
交换子词的精确有符号抵消；用实际共同源矩阵和完整漏出预算表达后续的非微扰任务。
有限代数、分析推导和具体连续群模型标为 **PROVED-DRAFT**。
实际 Wilson 定量准入、完整物理源覆盖、谱匹配及连续质量间隙仍为 **OPEN**。

## 首先阅读

- [中文完整主报告](../ETD30-ACTUAL-WORD-FIBER-SIGNED-CAPACITY.md)：自洽数学主线、主要公式与适用范围。
- [20 项事件索引](EVENT-LEDGER.json)：每项失败估计、来源机制、回攻结果与未付代价；详细来源在各链账本。
- [检查记录](CHECK-RECORD.md)、[实际重跑元数据](CHECKS.json) 和 [校验清单](SHA256SUMS)。
- [并行结果整合与内部审查](CONCURRENT-INTEGRATION.md)：区分本轮、并行 ETD29/30/31 和仅作只读输入的其他分支。

## 四条研究链与证据

| 链及事件 | 完整证明 | 事件与来源 | 执行程序 |
|---|---|---|---|
| W1–W3：共享词、非 Haar 权重、中央化子纤维 | [WEIGHTED-WORD-CHANNEL.md](WEIGHTED-WORD-CHANNEL.md) | [WORD-LEDGER.md](WORD-LEDGER.md) | [weighted_word_checks.py](weighted_word_checks.py) |
| W4–W5：共同源矩阵、渐浓源量词 | [WORD-CONTINUATION.md](WORD-CONTINUATION.md) | [WORD-CONTINUATION-LEDGER.md](WORD-CONTINUATION-LEDGER.md) | [word_continuation_checks.py](word_continuation_checks.py) |
| A1–A3：角反射、三元耦合、保留方向源 | [ANGLE-PAIRING.md](ANGLE-PAIRING.md) | [ROOT-LEDGER.md](ROOT-LEDGER.md) | [angle_pairing_checks.py](angle_pairing_checks.py) |
| A4–A5：大角容量、真实相对 Gram 耦合 | [ANGLE-OCCUPATION-GRAM.md](ANGLE-OCCUPATION-GRAM.md) | [ROOT-LEDGER.md](ROOT-LEDGER.md) | [angle_occupation_checks.py](angle_occupation_checks.py) |
| WG1–WG3：目标荷、原始侧面元、辅助 handle 的补偿 | [WILSON-WORD-GEOMETRY.md](WILSON-WORD-GEOMETRY.md) | [GEOMETRY-LEDGER.md](GEOMETRY-LEDGER.md) | [word_geometry_checks.py](word_geometry_checks.py) |
| WG4–WG5：全接缝实际核、积分纤维、正 overlap 价格 | [GEOMETRY-CONTINUATION.md](GEOMETRY-CONTINUATION.md) | [GEOMETRY-LEDGER.md](GEOMETRY-LEDGER.md) | [seam_kernel_checks.py](seam_kernel_checks.py) |
| DS1–DS3：真实 cap、慢谱质量、三矩最优包络 | [DIRECT-SIGNED.md](DIRECT-SIGNED.md) | [DIRECT-LEDGER.md](DIRECT-LEDGER.md) | [direct_signed_checks.py](direct_signed_checks.py) |
| DS4–DS5：有符号矩阵后缀、完整漏出、不可见慢模 | [DIRECT-CONTINUATION.md](DIRECT-CONTINUATION.md) | [DIRECT-LEDGER.md](DIRECT-LEDGER.md) | [direct_continuation_checks.py](direct_continuation_checks.py) |

## 已得到的正面数学输入

对独立 Haar 的三个 SU(2) 变量，词 \(W=[P,Q][P,R]\) 的完整输出测度中心偶。
更一般的中心输入 \(a(x),x=\operatorname{Re}(P^2)\)，在 \(a(x)=a(-x)\)
时仍有精确抵消；反射对数比至多 \(\Lambda\) 时，所有共同 terminal 的容量至多
\(\tanh(\Lambda/2)\)。这里及正文所有 terminal 都要求有限非零的两类别合并质量。

给定共轭像的条件独立均匀性，固定大角 \(-1<x<0\) 的容量恰为 \(1/3\)；
端点 \(x=-1,0\) 为零。支持于该闭角区间的中心混合也满足 \(1/3\) 界。
真实正子核若占实际带源合并质量的 \(\alpha\)，便给出 \(|b|\le1-2\alpha/3\)。
实际 \(\alpha\) 的物理尺度下界未证。

完整三接缝私有区覆盖全部目标 twist stack，且保留每个原始面元。
精确 Haar 换元和其余私有变量积分给出 \(K_{h,m}(P,Q,R;z)\)。
这完成了一个真实四维核的实现；其输入不是独立 Haar 法则。已经证明在指定有限几何、
相干外部条件下，这个积分核也不能仅写成共享词 \(W\) 的可测函数。

对任何合法的实际共同正测度，
\(B=\mathbb E[\overline\phi\phi^{\mathsf T}]\)、
\(A=\mathbb E[s\overline\phi\phi^{\mathsf T}]\)
满足的 \(-qB\preceq A\preceq qB\)，精确等价于整组平方振幅源的类别偏差界。
在显式非 Haar 连续词模型中，完整常数加 fundamental 源空间的容量为
\(3|\epsilon|/(4\sqrt{10})<1/4\)。这个数值还不是实际四维 Wilson 矩阵的估计。

多带实际奇算子可以用整个有限矩阵乘积传播，并以
\(\sum_i\rho_i\|\widehat A_{i+1}\cdots\widehat A_r\|\)
支付完整投影缺陷，保留逐步取绝对值会丢失的有符号抵消。

## 已明确排除的推断

1. 两两 Haar 边缘不能决定三元词；全部中心奇角色矩为零也不能代替与保留方向源的联合平衡。
2. 大角占有率与各自条件 Haar 边缘不足以消除两共轭轴的规范不变 Gram 耦合。
3. 完整内部积分不保证剩余核只依赖目标群字；正共同子核和类别变换都可能有实际代价。
4. 每个有限源空间严格收缩不提供共同的无限源常数；有限源矩、包括完整图像 Gram，仍可能漏掉慢模。
5. 固定有限格子的低温极限不等于固定物理体积的对数耦合细化极限。本文显式保留小球熵和体积代价。

这些控制来自明确法则和几何；它们不构成四维 Yang–Mills 质量间隙的反例。

## 复现

在仓库根目录执行：

```bash
python research/convergence-airy-gccr-20261206/etd30-word-fiber-signed-capacity-20261208/run_checks.py
```

依赖 Python、NumPy、SciPy。实际验证环境、每个输入脚本 SHA-256、退出码和原始输出
见 [CHECKS.json](CHECKS.json)。八个脚本于 2026-12-08 21:39 UTC 重跑，全部退出 0，
stderr 为空，执行期间脚本哈希不变。新重跑会更新 CHECKS.json、replay/ 和两个程序的
伴随 JSON；这是预期行为，历史 SHA256SUMS 记录的是本次发布时的确切字节。

查看本次发布的静态校验清单：

```bash
cd research/convergence-airy-gccr-20261206/etd30-word-fiber-signed-capacity-20261208
sha256sum -c SHA256SUMS
```

有限精确整数/有理数检验与浮点连续求积、独立 Haar 参考抽样分别报告。没有运行
完整相互作用 Wilson Gibbs、Lean、外部独立模型审稿或对 ETD11 概率尾界的独立证明。
内部交叉审查来自协调者和三个同模型任务；文献阅读不等于调用相应研究团队的模型。

## 当前主门

**P1-ACTUAL-WORD-FIBER-SIGNED-CAPACITY — OPEN**：在足够大的固定物理几何上，
对实际全目标积分核或合法的实际多带分解，证明源相容的有符号矩阵收缩，并支付
实际外部依赖、完整漏出、源尾和原类别归一化。或者在实际带源质量下证明足够大的
共轭像正子核。格距一致性、空间延伸、完整物理源与谱匹配均需单独闭合。

并行 ETD29 的整个参考替换误差 \(\Delta(\max_i\eta_i)\) 已保留；并行 ETD31
的长回路 Haar 化没有消去原类别归一化。其单面 detour 也不能直接套用到本轮全部
周期接缝的擦除。精确整合范围见 [CONCURRENT-INTEGRATION.md](CONCURRENT-INTEGRATION.md)。
