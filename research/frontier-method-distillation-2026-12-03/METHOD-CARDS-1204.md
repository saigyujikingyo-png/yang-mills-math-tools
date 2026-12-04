# 2026-12-04 · 第二轮方法卡（M10–M17）

Evidence: public artifacts only. 区分论文证明结构、发现者公开回忆、行为推断和我们自己的新提议。非模型神经注意力的直接测量。

## M10 · 机制的高维替代与迭代增强（GRH）
来源 alpo.ge/remark.pdf 第1,3,4页；Rubinstein rh-outline.pdf v1.5.7 §§5–10。
Stepanov 的 multiplicity 在函数域自然，在整数问题中缺失。研究寻找 CM 函数导数的惯性素数整除性，用 Gaussian 范数及 Chowla–Selberg 周期处理尺度，再借迭代 theta lifts 把单层整除增益重复。seesaw identity 将不定群的自守积分转为可比较的定格有限矩阵。每层成本不能免费忽略，深度 m~sqrt(x)；简单把原数取 m 次幂只会同时放大误差。关键创新是改变数学对象并产生可独立计费的重复增益。
YM 迁移：以原 Wilson 正路径/反射 Hilbert 空间的合法增广为对象，搜索每次提升增加独立响应、控制交叉和归一的操作；优先否证“增益与成本同比放大”的伪放大。不得直接套数论结论。

## M11 · 共同基准消元与 A/B/C 三任务（GRH）
来源 rh-outline.pdf §§8–10，尤其 (9.11)–(9.16) 与 (M)。选择性阅读导读和页面，未重证 A/B/C。
A: 短向量的长度与 index；B: 平移族覆盖几乎所有 D 维目标空间；C: 使用整性、twists、Hecke L-values、Euler systems 的独立整体 covolume 下界。Hadamard 提供 n 个短向量上界。若 c≤n(H−mR+E), D(H−3E)≤c+2δ, 0<n≤D, H≥0，则 nmR≤(n−D)H+(3D+n)E+2δ。巨大 H 的非正剩余可丢，不必计算。n≥D/2 时 mR≤7E+4δ/D。关键 C 的适用要求近全维，不能将 B 或 Hadamard 当 C。
YM：原热迹与缺陷、Gram 及 Schur 比较已经有 A/B 型工作，明确寻找独立 C 型控制。归一化和主项符号先固定；用全谱覆盖或最弱方向的局部条件行列式，而不是平均好看的 det。T06–T08 给独立数学工具，但没有 Wilson C 型下界。

## M12 · 逐层可达性 + 可分裂性 + 预算的选择顺序（ISP）
来源 https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/isp-hilbert-spaces/paper.tex §§2–5，DEVIATIONS.md、Statement.lean。
构造 finite cyclic nilpotent blocks；下一层由 D 份正交旧空间及小扰动构成。Lemma 3.1 用截断二项式与因子分解满足乘子乘积同余；Lemma 3.2 的 Reach 在限定端槽向量对上取得 μ>0，Split 将两个旧块中的多项式算子近似放入新块；同一多项式代数的算子范数受控。先定旧层 μ_n 和系数灵敏度 L_n，再选下一层 τ，确保未来尾误差 <μ_n/4；用纤维平方均值/好纤维比例及递归 Split，最后把有限见证传给极限算子并反证不变子空间。
形式化偏差：论文 norm-limit 的延拓同态，Lean zero-extended finite operators strong limit，需各自证明。不要将一般非自伴反例用于正自伴 Wilson transfer 本身；谱定理保证后者有谱子空间。可迁移的是相对既有余量选择未来误差、双槽独立响应、纤维平均+分裂+极限这套架构。
重要范围：每对向量的某个正见证、依赖有限起层 n 的 μ_n，远弱于 uniform gap 所需的共同下界。这是局部到全空间的量词警报。
YM：对固定物理源的稠密前缀，保存同源归一和已获最小缺陷余量；先预算下一次扩表的扰动及系数放大，再接新方向；不能从每个前缀都有 μ_n>0 推断 inf μ_n>0。参见 T09。

## M13 · 跨模型可重推的核心提示（ETH）
来源 https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/eth/README.md “The key idea, in condensed form interpretable by AI models”。
原作者给出 tensor network contraction 指数的递推 e(9K^16) ≤ 0.9e(K)+O(1/K)，利用网格行列 regroup、交换算子分解及秩积上界；报告 Opus 5.5 high 可由短提示重推对任意固定 δ>0 的 3SAT O(2^{δn}) 决定算法，但不能重推完整尖锐计数复杂度。把“读过资料”替换为冷启动模型独立推导的迁移实验；原报告不能证明我们本地已重推。
YM：每张方法卡新增 capsule（关键结构、关键不等式、显式假设、问题），blind test（不提供最终证明），score（同结论、较弱结论、失败、假设偷换），然后提供完整证明依赖。目标不是让模型复述已知答案，而是从少量结构再生成合法证明。

## M14 · 兼容不变量比多个局部观测指标更重要（OpenAI 379）
来源 https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex 及 lean/docs/379.md。
Strassen spectral points: local restriction monotonicity、tensor product multiplicativity、direct sum additivity；log price 对独立 wires 可加。欧氏 flat 上共享标签的价格由凸包 mean width 控制。单独跨切口 rank 的平均虽对 wire 可给距离，但不能保留 direct sum 加法（两个切口 (2,1),(1,2) 的例子），故不能天真平均。通过代数 restriction、凸性、四边形不等式、CAT(0) 与 spectral flats 把图几何和复杂性共同控制。
YM：研究跨墙/多观测预算是否满足明确组合律，而不是只验证每个切口；特别区分共享变量 vs 独立副本，保持同一归一的条件交叉。不能将张量价格当物理能量或直接推 gap；原论文无限维扩展也未全形式化。

## M15 · 同时寻找全局算法和局部路径障碍（OpenAI 380）
来源 https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/lean/docs/380.md 和两个 README。LP 主张高效全局原对偶/不可行证书；Hirsch 反例主张局部沿边或低维面跨步仍可能超多项式长。未读全部算法正文，不声称已提取具体新算法。
YM：局部扫数或短桥失败并不排除存在全局证书。独立设置“构造正下界”与“构造不充分条件反例”的工作轨，使用原对偶证书式审计；不要从 Monte Carlo 混合推出 Hamiltonian gap。

## M16 · 证据面和数学实现解耦
来源 Anthropic formal-math README、3sum-apsp/README.md、ISP DEVIATIONS、lsernau compact/readable、MIT shortgrh。
把目标陈述放在最小可信接口（Mathlib-only statement），证明代码依赖、比较工具和内核独立。声明 formalization scope 中每个弱化。压缩版不通过简单删注释得到；两版与原版以相同目标定理、标准公理、独立检查来保持正确性。归纳建议：将 YM 条件定理和原动力学输入分开，保持 statement frozen 后允许替换证明。用单独 counterexample 审核量词和定义，不只检查数值。
RH 同单位压缩约 204x 非注释代码行、154x 总行；不能当做模型推理长度压缩比例。

## M17 · 按逻辑可能性分配研究注意力（OpenAI / Anthropic）
OpenAI Navier–Stokes 公告报告其评测组分别覆盖存在性正向 A/B 与反例 C/D，按工具环境隔离，约万级 agent 并行；Anthropic FLT 先前公开案例和 ISP 的定理/差异面给出不同协作范式。不能由最终成果推断内部 attention weights。
YM 队列：证明 uniform loss、寻找低能反例/必要条件、独立 C 型下界、跨尺度保持、全谱覆盖与证明审计各自独立；停止按有限证书数量排序。每个节点都要给可证伪的完成标准；报告失败不等于丢弃路径。

## 迁移卡最低标准
Problem representation; exact statement; hypotheses; invariant; proof operators; quantitative gain/cost; failure trigger; counterexample; cold-start capsule; independent replay score; provenance. 目前只是第二轮材料级/方法级蒸馏，未完成所有盲测。
