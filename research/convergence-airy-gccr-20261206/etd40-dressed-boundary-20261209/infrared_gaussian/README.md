# IG — 连续 Gaussian 联合真空、真实积分厚度与完整 Maxwell 对照

日期：2026-12-09。基线 `e1a424c19cc205fcf4473c560eec08178b52f046`。
主攻门：`P1-ACTUAL-THERMAL-BOUNDARY-DRESSED-GLUING`。

本链有 **4 项实际触发、原始证明读取和实质回攻**，没有凑足原定至多5项；相对于5项缺1。全轮继承20项配额由主协调报告汇总，最终去重以其为准。所有解析结论为 **PROVED-DRAFT**，执行结果为 **NUMERICAL-DIAGNOSTIC**。本链没有得到原始四维 SU(2) 的质量间隙，也没有建立 Gaussian 与 Wilson 测度比较。

## 主要结果

| 文件 | 数学返回 | 范围 |
| --- | --- | --- |
| [IG1](IG1-COHERENT-FULL-MODE-VACUUM.md) | 全模态、非对易 Gaussian 试探的精确 fidelity/真实物理时间 Rayleigh；空间切口的完整相干 Schmidt 对修复 | 有限连续振子，全部模态，真实 Perron 归一化 |
| [IG2](IG2-INTEGRATED-SLAB-DEPTH.md) | 真正积分原始 Gaussian 层得到联合真空；固定物理厚度有正储备，固定晶格层数或物理厚度趋零则失败 | 最近邻空间和时间的完整有质量场；保留零动量 |
| [IG3](IG3-LOCALITY-PRICE.md) | 固定晶格范围的平移不变试探 precision 全局失效；固定深度局部 Gaussian unitary 的真实 Rayleigh 至多 \(O(a^{1/4})\) | 后一命题不要求平移不变，但要求中心 Gaussian 输入和严格有限传播范围 |
| [IG4](IG4-COMPLETE-MAXWELL-SECTORS.md) | 补齐 toron、全部电磁通量及横向光子；完整物理谱隙仍为 \(O(L^{-1})\) | 紧 U(1) 自由连续 Maxwell，明确不是紧 U(1) Wilson 格点 |

最有建设性的结果是 IG2。令真正最近邻时间转移的模态能量为 \(E_a\)、真空宽度为 \(\Gamma_a\)，则积分 \(N\) 层后的两种合法准备分别有

\[
 B_N^D=\Gamma_a\coth(NaE_a),\qquad
 B_N^N=\Gamma_a\tanh(NaE_a).
\]

记 \(\mathcal F\) 为**平方 fidelity**，完整振子积为 \(\mathcal Z_a(s)=\prod_k(1-e^{-sE_a(k)})^{-1}\)，则

\[
 \mathcal F_{a,\ell}=\mathcal Z_a(4\ell)^{-1/2},\qquad
 \mathcal R_{a,\ell}(t)=
 \left[\frac{\mathcal Z_a(4\ell+2t)}{\mathcal Z_a(4\ell)}\right]^{1/2},
 \quad\ell=Na,\ t=Ma.
\]

这两个式子来自实际耦合 Gaussian 积分，没有丢掉低频、零动量或共同归一化。固定 \(L,m,\ell,t>0\) 时都有正的格距一致储备；若 \(\ell\to0\)、\(a/\ell\to0\)，三维一个实标量的代价为

\[
 -\log\mathcal F\sim-\log\mathcal R_t
 \sim\frac{\pi^2L^3}{11520\ell^3}.
\]

在 \(L=4,m=1,t=1,n=64\) 的262144模态真实 Gaussian 格点中，一层积分给出 `log Rayleigh = -304.431793`，8层、固定物理厚度0.5给出 `Rayleigh = 0.8077898`，完整已知谱给出的真空消元上界为0.6130588。其真实物理谱隙为0.9998373。故全局试探失败不能被解释为该模型无质量；有质量也不能免除联合真空准备的代价。

IG4 的完整 Maxwell 谱为

\[
 E(n,b,N)=\frac{e^2}{2L}|n|^2+\frac{2\pi^2}{e^2L}|b|^2+
 \sum_{k\ne0,\lambda=1,2}\frac{2\pi|k|}{L}N_{k,\lambda}.
\]

因此，即使联合真空可以精确写出，完整非真空收缩仍趋近1。真正缺少的非阿贝尔输入是：在原始 Wilson 测度和完整物理源上，将跨界相干动力学转化成对格距及空间延伸一致的正质量尺度。热尺度荷准入和局部 Ward/Gram 控制没有独自完成这一步。

## 运行和证据

```bash
OPENBLAS_NUM_THREADS=1 python research/convergence-airy-gccr-20261206/etd40-dressed-boundary-20261209/infrared_gaussian/checks.py
```

- [执行代码](checks.py)、[执行日志](checks.log)、[完整结果](results.json)
- [触发原始记录](TRIGGERS.json)、[完成事件账本](EVENT-LEDGER.json)
- [来源与读取范围](SOURCES.md)、[检查与审查记录](CHECK-RECORD.md)
- [校验值](SHA256SUMS)

没有外部模型/人工同行审查、Lean、目标四维区间谱或完整相互作用 Wilson Gibbs 抽样。父代理的冷读是同团队、同模型审查；不能据此标为外部独立认证。已有 TC5、root R3、ETD39、PST20、Gram/Ward 与固定图冷极限均计零。相同局部边缘的相位反例由父链负责，也不在此重复计数。
