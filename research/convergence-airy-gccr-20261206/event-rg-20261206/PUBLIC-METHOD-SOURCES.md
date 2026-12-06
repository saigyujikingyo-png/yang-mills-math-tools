# 公开模型成果的事件触发能力蒸馏：RG 局部失败、相对归一化与完整绕行记录

日期：2026-12-06。任务基线：本仓库 `HARMONIC-RG-DISTILLATION.md`。本报告只读核验公开原始源码/论文并提出迁移接口；源审查阶段未修改项目仓库；没有重放 Lean 内核，没有把本文建议当作原 Wilson 理论中已经成立的估计。

## 1. 核验结论

当前最直接可迁移的公开成果是 OpenAI O(4) 原稿的 **局部强制覆盖 + 联合积分价格 + 保留完整绕行记录**。它给出绕开 global good event 的具体构造方法。Yang–Mills 公开源码补上了 **同一物理计数坐标、完整行列式归一化、局部改动按 support hit 计价** 的接口。两者都没有替我们证明四维 Wilson 粗有效作用已进入 CB-3A 所需的小活跃度窗口。

一个新查出的适用范围限制：O(4) 最后得到的相对误差含 `C_H V exp(-c_H beta)`，然后使用其终端 `V = poly(beta)` 吸收；这不是任意体积的同样误差。因此应该提取其逐项配对、局部失败和绕行价格机制，另证我们的拓扑标记相对界。

## 2. 固定版本与读取记录

### S1：OpenAI O(4) 调节器比较原稿

- 仓库固定版本：`openai/math@231fff3d84657fd4e36282e32c099d048bbe6b68`。
- 原稿：*Exact mass asymptotics for the two-dimensional O(4) lattice model*，目录日期 2026-10-05。
- [05-rg.tex](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/build/sections/05-rg.tex)，blob `819fe3df6b26778646ec7daa3d083e653274b0fa`；审查缓存名 `o4-05-rg.tex`。
- [06-comparison.tex](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026/build/sections/06-comparison.tex)；审查缓存名 `o4-06-comparison.tex`。该文件先包含 initialization，再包含 comparison，并非全文件都属于终端比较。
- [正式公布的 Lean 范围](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/215.md)，blob `3ced0c5a2d64b6d104d0de14aaa55757c62327c8`；审查缓存名 `o4-215-scope.md`。
- 范围文件明确：其形式化结果覆盖二维 O(n)、n≥3 的有限自由边界自旋关联指数衰减；没有包括独立的 O(4) 谱隙主张或无限体积极限。当前是原稿方法核验，不能用 family 215 的标题替代该范围。
- 访问记录：固定版本的 TeX 通过授权 GitHub connector 逐文件取得；搜索工具对这些 TeX blob 返回不可读取，不能把失败的网页 ref 当成正文证据。Lean 范围页面另经网页读取成功（公开网页已核验）。

### S2：公开 Yang–Mills 原始提交的局部相对估计模块

固定版本：`yang-mills-group/OpenAI-YM-20261028@3456e5e75cf8d4cd558955a5c7638fba2d68f464`。下列文件均通过 GitHub connector 实际读取，原文在审查缓存中读取，未在本包重复发布：

| 模块 | 精确原始路径 | 本地文件 | 已核验的入口 |
|---|---|---|---|
| 相对 log-det 核 | `YM/AnalyticBridge/RELATIVE_LOGDET_TRACE/Resolvent.lean` | `ym-Resolvent.lean` | `log_scalar`, `spectralLog`, `log_trace` |
| 支持命中价格 | `YM/AnalyticBridge/RELATIVE_LOGDET_TRACE/PatchCost.lean` | `ym-PatchCost.lean` | `load_lump`, `Load.absolute`, `Priced.contributions` |
| 同一切割背景配对 | `YM/AnalyticBridge/RELATIVE_LOGDET_TRACE/Sector.lean` | `ym-Sector.lean` | `normal`, `account`, `receipt` |
| 实际局部窗口 | `YM/AnalyticNext/CONNECTED_ACTIVITY_BOUNDS/AddressGap.lean` | `ym-AddressGap.lean` | `chart_gap`, `expense` |
| 完整高斯归一化 | `YM/AnalyticNext/CONNECTED_ACTIVITY_BOUNDS/CenteredMarginal.lean` | `ym-CenteredMarginal.lean` | `Gaussian_bill`, `probability`, `pays_L1` |
| 精度逆与窗口差的 jets | `YM/AnalyticBridge/SECTOR_COVARIANCE_JETS/Twist.lean` | `ym-Twist.lean` | `inverseCost`, `areaCost`, `editCosts` |
| 源标记混合导数 | `YM/AnalyticBridge/SECTOR_MARKED_IDENTITY/Mixed.lean` | `ym-MarkedMixed.lean` | `mixed_lift`, `names`, `integral_read` |

精确源码 URL 的公共前缀为：

`https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/`

注意 `CONNECTED_ACTIVITY_BOUNDS` 在 `AnalyticNext` 下；若按 `AnalyticBridge` 寻址，会得到 404。

[该版本 README](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/README.md) 明确把正质量间隙置于公开 challenge 范围之外。本文只检查上述小模块的定义、假设和证明文本，未验证整个依赖闭包。

### S3：Anthropic 公开可见的研究组织方法

- 官方 [Learning more about Claude's mathematical capabilities](https://www.anthropic.com/research/riemann-zeta)，2026-08-10（公开网页已核验），重点 §Claude's methodology。
- 公开模型重写的 [How the two-thirds argument was found](https://assets.claude.com/d7f3ecf1d01392d887f8bc974ca187e2a121b1ed.pdf)，95 页（公开网页已核验）。实际阅读前言及 pp. 4–9 的组织、失败记录、独立审查和方向改写。
- 原始过程摘录 [Transcripts of Claude sub-agents E2 and E2-pairs](https://assets.claude.com/8a0d1add3c637b858a9a181e98c40e9548c3f44f.pdf)（公开网页已核验），本轮只确认其公开可读取，没有逐页审查。
- [Formalizing Fermat's Last Theorem](https://www.anthropic.com/research/formalizing-fermats-last-theorem)，2026-09-04（公开网页已核验），重点正文关于 Prove2Me 的 theorem DAG、陈述与证明分离和按自然语言描述复用模块。

这组材料支持可见工作流的蒸馏。它们不能支持未公布的推理过程、内部注意力机制或对 Yang–Mills 特定引理的结论。过程说明 PDF 自己明确区分了未独立核验的运行中主张与配套最终论文。

### 附：Bałaban 范围核验，未提升为本轮新可调用引理

出版社原始记录确认：1988 年 [Convergent renormalization expansions](https://link.springer.com/article/10.1007/BF01217741) 的摘要表述的是包含大场域的完整密度归纳，并把收敛完成限定在超可重整模型；1989 年 [Large field renormalization II](https://link.springer.com/article/10.1007/BF01238433) 的摘要把四维 UV 稳定性指向其 Theorem 1。出版社网页已核验。本轮没有取得并通读这些论文的正式全文，故不据摘要声称其支付了我们所需的四扇区共同归一化、拓扑相对误差或中耦合 RG 入口。

## 3. 能力卡与触发事件

### C1：全局好区域失效时，改为局部强制覆盖和联合失败价格

**触发**：证明出现 `P(any bad block)`、`1-P(all blocks good)`，或用 union bound 后误差随总体积增长。

**S1 精确定位**：`05-rg.tex` 的 `def:rg-retained-class`、`lem:rg-reserve`、`lem:rg-joint`、小节 “Connected sums and the finite Taylor map”。短引文（本报告从该原稿唯一直接引文，共 14 词）：

> not an optional polymer gas and need not be positive term by term

**公开方法**：把全部坏边按不相交 inventory 强制覆盖；冻结相连失败核，Gaussian Taylor 只处理其余变量；完整 read support 包括窗口、路径、失败状态及其否定查询。联合估计需要任意有限组失败测试的共同尾界，而不需要一个全局好事件。

**本项目迁移动作**：为每个粗相互作用提供 `support / inventory / load / ordinary_majorant / failure_majorant`，证明对实际共同参考法则的有限集合乘积界，再交给 CB-3A 树计数。可见坏块仍被积分，不整盒删掉。

**不可迁移的假设**：S1 的局部储备、窗口协方差和同时失败估计来自其二维 O(4)+实提升构造；四维 Wilson 上必须重新证明。单块尾概率小，不能推出联合尾界；独立 Bernoulli 替代也不能自动成立。

**本轮建议的 lemma 证书目标**：`LOCAL-JOINT-PRICE`，输出每个有限标签集的真实积分乘积 majorant，而不是 `P(G^c)≤ε`。其输入清单须包含重叠度、归一化、局部窗口与失败核储备。该方向与团队正在证明的 local bad-block marker theorem 对接。

### C2：出现消失因子或带符号局部覆盖时，先做精确覆盖恒等式再取绝对值

**触发**：需要比较两个粗作用，却出现 `δk/k`、除以 restricted partition sum，或假定删去部分聚合物后的参考和仍非负。

**S1 精确定位**：`06-comparison.tex` 的 `lem:comparison-flat-edits`、`prop:comparison-flat-integrated`（原文约 1184、1398 行），及其 forest 证明。

**公开方法**：在同一标签集上缺项补零，差分只标记一个原始因子；保持原始 region inventories 不重新聚类；通过填充逐次消耗区域，最后才把每项送到完整正参考密度。局部 restricted sums 可带符号，整个处理不靠它们的正性。

**本项目迁移动作**：两扇区、两个时间长度都使用同一标签表和 complete supports；先建立精确 telescope/connected-log 恒等式，再给标记项绝对价格。允许原因子等于零。独立的时间和空间标记应各有名字，不能通过重复同一形式标记伪造混合响应。

**不可迁移的假设**：S1 的有控制填充核、保持 winding、最后完整参考正性都要在 Wilson 上单独建立。其终端比较目前仍含体积因子；不能把该 Proposition 直接宣称为无限体积相对界。

### C3：Gaussian 双绕行推广卡——保留完整读取记录和共同标量，先证明消去哪些项

**触发**：自由 Gaussian 例子已显示双绕行消去，但实际 connected terms 的窗口、边界、局部 gauge 或 cutoffs 不再逐项相同。

**S1 精确定位**：`05-rg.tex` 约 330–347 行 complete lifted records，1497–1512 行非绕行 bulk 配对与绕行项保留；`prop:rg-comparison` 要求同一 regulator 的 bulk scalar 同时用于两个 seams 和 T、2T。

**S2 精确定位**：`Resolvent.spectralLog/log_trace`、`PatchCost.load_lump`、`Sector.receipt`。对正精度矩阵，减法在 resolvent 积分内进行；按同一真实坐标集重排，不活跃坐标以 identity 补齐。局部更改按命中支持求和，其代价不应自动升级为整盒体积。

**本项目迁移动作**：为四种组合 `(space twist, time identification)` 建立同一个 connected-label 宇宙，记录 lifted paths、局部窗口、全部状态判断、归一化和各自 topology marker。先证明某类完整记录对一个标记无感，因此 mixed difference 为零，再对剩余类使用指数支持价格。不得只依据画出的短 support；一个常数项也可能携带长 winding record。

**不可迁移的假设**：实际 magnetic twist、辅助 fast-field antiperiodicity、物理 temporal center projector 是三个不同对象。共同 lifted precision、相同归一化和 sector sums 必须证实；free Gaussian 的周期差恒等式不自动给 interacting factorization。`Twist.lean` 是精度逆和窗口 jets，不是已证的 't Hooft 扭转定理。

**本轮建议的 lemma 证书目标**：`MATCHED-RECORD-MIXED-CANCELLATION`，把实际 Wilson cumulant/聚合物项的匹配与拓扑最小 load 分开证明。它先给精确为零的有限阶项和剩余带标记项的清单，再由独立的 joint absolute bound 证明收敛与可交换求和。不能提前认定 Gaussian 的 `N0+Ns` 成本就是 Wilson 2-form 磁标记的成本；团队当前候选 `A+2N0` 也须独立拓扑证明。

### C4：名字相似但对象不同，自动触发 statement gate

**触发**：从 `Twist`、`Gap`、`Marked`、`mass`、`215` 等文件名或 family 标题推断已解决当前对象。

**S2 实际校准**：

- `AddressGap.expense` 在每个实际 active bond 的局部 gauge/window 中比较，不要求全局平坦；也没有声称物理谱隙。
- `CenteredMarginal.Gaussian_bill` 处理有限维 SPD 精度与完整 determinant 归一化；把其 gap 作为假设不等于给物理场加入质量。
- `Twist.inverseCost/editCosts` 需要已支付的精度 jets、gap 和 locality，输出逆与窗口误差的 jets。
- `Marked.Mixed.names` 对指定多仿射源密度的独立 amplitude 名字取系数；它不是 beta/V 导数，hard indicators 不参与微分。

**工具组合**：固定 commit → 读定义/假设 → 最小参数化陈述 → 原模型对象匹配 → 独立否证样例 → 再调用。依赖 source-scope gate 的节点不得标为已完成的物理输入。

### C5：负结果到新靶心的事件工作流

**触发**：一条路线被反例击穿，或多数返件只是等价重写、有限计算、已知结论。

**S3 可见证据**：公开过程说明把旧方案分类，记录明确失败机制；从已量化障碍重写下一任务，并把新主张分派给相互独立的反向审稿者。官方 FLT 说明展示了用 theorem DAG 保存状态、分离陈述/证明和检索复用模块的工具设计。

**本项目迁移动作**：把失败写成可运行的 `event → violated hypothesis → smallest surviving statement → next check`。例如 global-G 失败只否定全局删坏域的预算，下一节点是局部联合价格；Gaussian 比较失配则把缺口拆为 `common labels`、`mixed cancellation`、`joint summability` 三个可分别否证的节点。

**范围**：这是公开可见研究组织方法的蒸馏，没有把数论中的秩迹不等式移植为 Yang–Mills 物理输入，也没有由公开叙事推断模型内部注意力机制。流程表现与数学引理的正确性分别评估。

## 4. 一张立即可用的事件模板

```yaml
event:
  id: RG-GLOBAL-GOOD-COLLAPSE
  observed_failure: global exceptional-set error grows with volume
  exact_object: actual common coarse Wilson reference law
  imported_capability: mandatory local inventories and joint product prices
  source_pin: openai/math@231fff3d84657fd4e36282e32c099d048bbe6b68
  source_entry: 05-rg.tex / lem:rg-joint
  required_inputs:
    - complete read sets, including negative status queries
    - one joint conditional law with its determinant normalization
    - simultaneous failure bound for every selected finite family
    - unspent local energy reserve after derivative and entropy costs
  proposed_output: annealed joint activity majorant usable by weighted trees
  kill_test:
    - perfectly correlated rare bad blocks
    - a factor that vanishes, so relative division is illegal
    - hidden window or status dependence omitted from the support
  status_gate: conditional lemma until actual Wilson inputs are paid
```

另一个事件 `RG-GAUSSIAN-TO-LINKED` 复用模板，但 required inputs 改为共同四扇区标签/标量、局部相同公式的证明、拓扑最小 load、带标记绝对可和性；kill-test 使用只有单绕行而无 mixed response 的项和具有短数值支持但长读取记录的项。


## 5. 本轮落地

本报告的迁移建议已对接 [局部坏块定理](LOCAL-BAD-PATCH.md)、[原 Wilson 双绕行展开](WILSON-DOUBLE-WINDING.md) 与 [联合矩证书](RG-JOINT-MOMENT-CERTIFICATE.md)。各文件独立注明证明范围、执行检查与尚缺的实际 Wilson RG 输入。源文件的固定 URL 和 blob SHA 见 [SOURCE-MANIFEST.json](SOURCE-MANIFEST.json)，本包不重复分发原稿全文。
