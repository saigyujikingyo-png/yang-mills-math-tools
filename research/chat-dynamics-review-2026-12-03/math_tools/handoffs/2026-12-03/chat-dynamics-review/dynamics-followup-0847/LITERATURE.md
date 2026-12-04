# 本轮定向原文检索：能接入哪里，尚需什么

检索日期 2026-12-04。以下是针对“少数坏区域可能吸收全部创新”“辅助扫描过慢”“物理边界能量”的原文筛选，不是全网穷尽检索。另一个线程的模型能力卡以固定提交 COL-08–11 接入；本轮不推测 OpenAI 或 Anthropic 未公开的内部推理过程。

## 1. 噪声敏感性与条件方差谱

Benjamini–Kalai–Schramm，*Noise Sensitivity of Boolean Functions and Applications to Percolation*，IHÉS 90 (1999)，[arXiv:math/9811157v2](https://arxiv.org/abs/math/9811157v2)。核对原文摘要及出版元数据。文中用随机小扰动刻画事件可预测性的丧失；并不是说任意函数都敏感，权重多数类也有稳定对照。

**本项目用法。** 采用条件正交方差分解，保留每个扇区的累计重抽价格 `1−∏(1−c_e)`。本轮异质噪声平方差是可测的生成函数。**待付输入。** Wilson 的全场并非乘积；只有固定真实双片外域后的合法颜色才可直接用乘积谱。晚态方差落在哪些扇区，不能由 BKS 的渗流结论替代。

## 2. 稀疏重构：少量信息能记住多少目标

Galicza–Pete，*Sparse reconstruction in spin systems II: Ising and other factor of IID measures*，[arXiv:2406.09232v2](https://arxiv.org/html/2406.09232v2)。具体核读 Definition 1.1、Theorems 1.1–1.2、1.10–1.11，以及产品正交分解的接口。其 `L²-clue` 正是 `Var(E[f|已知信息])/Var(f)`。产品准传递情形有稀疏读取界；Ising 和相关场需要额外空间混合、编码或簇表示条件。

**本项目用法。** 把“旧域记忆”和“新增创新”写成相对量，不以旧域的几何占比代替预测份额。本轮反例进一步提醒：稀有外域可以在源的条件创新里获得巨大权重。**待付输入。** 该文读取集合的独立性、有限自旋或空间混合假设不能直接用于依外场选出的 Wilson 坏柱；否则会把所求红外性质放回前提。

## 3. 高斯多重网格：修采样器与证明物理隙应分开计费

Kazashi–Müller–Scheichl，*Multigrid Monte Carlo Revisited: Theory and Bayesian Inference*，[arXiv:2407.12149v2](https://arxiv.org/html/2407.12149v2)。核读摘要、sampler/solver 对应、Definition 4.2 与 Proposition 4.5 的 smoothing/approximation 条件。其网格无关结论是在线性高斯精度算子及跨层逼近条件下建立的。

**本项目用法。** 能力卡 COL-08 的反例应当用来校准辅助扫描，而不是判断物理质量。若继续发明集体更新，应检查其原作用成本与 coarse approximation，而不只报告快混合。**待付输入。** 非阿贝尔 Wilson 的原律保持、粗变量和物理逆价格。多重网格不会自动制造这个价格。

可读实现：[作者仓库 eikehmueller/MultigridMC](https://github.com/eikehmueller/MultigridMC)。本轮只确认公开项目定位，未克隆运行；不得把其数值性能报告为本项目性能。

## 4. 四维规范场集体更新的既有障碍

Grabenstein–Pinn，*Multigrid Monte Carlo Algorithms for SU(2) Lattice Gauge Theory: Two versus Four Dimensions*，Phys. Rev. D 50 (1994)，[arXiv:hep-lat/9406013](https://arxiv.org/abs/hep-lat/9406013)。根核对原文摘要；子审阅引用 §5.2–5.3。作者比较二维和四维时间片分块，指出四维局部无序带来的运动学障碍。

**本项目用法。** 说明“为何整块更新难”已有研究，不应把当前发现包装成学界从未关注。我们的新接口选择绕开全路径快混合，以原物理晚态的一次创新直接计费。共享路径相对环、厚化曲率等只列为候选，尚没有受控非阿贝尔构造。

## 5. 边界能量与迹 Dirichlet 形式

Liping Li，*Generalizing Dirichlet-to-Neumann operators*，[arXiv:2202.10914v1](https://arxiv.org/html/2202.10914v1)。核对原文摘要、框架和 trace Dirichlet form 对应：在相应不可约 Dirichlet 形式条件下，边界算子可由时间改变后的边界过程解释。

**本项目用法（推断，尚非本轮定理）。** 对未来集体更新，可尝试先对内部路径作合法调和消元，把动力学预算写在真实边界上；内部算法弛豫慢不必等于边界物理能量小。**待付输入。** Wilson 的正形式定义域、实际条件边界、归一化和同源比较常数；不能直接把任意 Schur 补认作 Hamiltonian 的谱隙下界。

## 6. 谱独立性与方差分解

Chen–Feng–Yin–Zhang，*Rapid mixing of Glauber dynamics via spectral independence for all degrees*，[arXiv:2105.15005v3](https://arxiv.org/abs/2105.15005v3)，[SIAM DOI](https://doi.org/10.1137/22M1474734)。根核读原文摘要及出版社条目。该工作使用加强的谱独立性和 field dynamics，在相应唯一性区域比较采样谱隙。

**本项目用法。** 借鉴“同时控制全部条件化”的矩阵组织方式和引入另一辅助动力学再比较的思路。**待付输入。** 原条件影响与边际假设，不把抽象谱独立性当已知的 Wilson 输入。若所需条件已经包含全空间快速混合，它对本轮缺口可能只是等价改写。

## 筛选结论

最直接进入本轮可复算包的是产品噪声谱与稀疏重构的观测组织：它们把“方差到底住在哪儿”写成可辨别的条件矩阵。多重网格及边界形式留作构造辅助核的候选。没有一篇列出的原文已经证明各向同性四维 Wilson 晚态的统一 `A_N≥κaG_N`。
