# 本轮 ETD 来源、实际阅读范围和复用边界

本组十二轮的新增证明都可追溯到具体障碍和原始数学操作。三家公开模型与社区目录在本轮刷新，但刷新本身不计循环；没有把新发布标题、模型生成声明或 Lean 范围文件等同于独立复核，更没有访问非公开模型。

## 三家与社区的复用

完整成功抓取记录在 [SOURCE-REFRESH.json](SOURCE-REFRESH.json)。

| 来源 | 本轮实际读取/复用 | 明确未导入的内容 |
|---|---|---|
| [OpenAI Family 119 范围文件](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/lean/docs/119.md) | 独立噪声立方上的二元信息收缩范围；作为实际相关律不能被独立参考取代的守卫 | 不从立方定理推出 Wilson 相关共同律收缩；未重新跑 Lean |
| [Anthropic formal-math 固定版本 README](https://github.com/anthropics/formal-math/blob/6bb031d7ecd6f25331359cd20e5d4333f389da9b/README.md) | 项目、证明声明、comparator/CI 条件的区分；复用先前能力卡的依赖与反例审查纪律 | 不把目录声称的数论或复杂度结果用于规范动力学；未独立重建外部工程 |
| [DeepMind Aletheia 原始公开目录](https://github.com/google-deepmind/superhuman/blob/cec5818b73529a492d37c2cdc09e45d21dd368a0/aletheia/README.md) | Generator–Verifier–Reviser、明确失败、原始输出署名范围；注意其中两个样例不是 Aletheia 输出 | 没有声称另一个外部模型在本轮实际运行或审查 |
| [社区校订目录](https://github.com/mathcommunity/oai-math-revised/blob/a6ec047dee309f5e1348a0815e3249617edf8870/README.md) | 精简、补引文与勘误入口；跟踪版本而非复制宣传结论 | 社区收录不是人类专家批准，也不是数学真确性的自动证书 |

没有找到足以免费支付物理 RG 输入的新外部定理，就继续回到原始数学推导。新的移植均注明是“操作”还是“定理依赖”。

## 十二轮的原始数学阅读

| 返回 | 实际原始阅读与证明位置 | 移植到本门控的操作 |
|---|---|---|
| JD1 | Kitagawa–Rowley [arXiv:2202.05192v2](https://arxiv.org/pdf/2202.05192v2) §2 Prop2.1、Appendix B；[DLMF 10.32](https://dlmf.nist.gov/10.32) | 先对径向归一化求矩，再保留实际 Gram 方向；区分原始矩与协方差 |
| JD2 | Cho–Saul [NeurIPS 2009 原文](https://papers.nips.cc/paper_files/paper/2009/file/5751ec3e9a4feab575962e78e006250d-Paper.pdf) §2、Appendix A | Gaussian 角积分去径向化到 S3，构造严格非负角损失 |
| JD3 | Georgii–Häggström–Maes [math/9905031](https://arxiv.org/pdf/math/9905031) §4.2 Thm4.8 证明及 §5.2 开头 | 条件控制逐次积分；没有导入本系统不具备的 Holley/FKG 假设 |
| EC1 | Benassi–Ueltschi [Loop Correlations in Random Wire Models](https://doi.org/10.1007/s00220-019-03474-9) §6 Prop6.1 证明 | 球面矩配对，颜色数替换为真实有序 SO4 传输迹 |
| EC2 | Ueltschi [math-ph/0304003v3](https://arxiv.org/pdf/math-ph/0304003v3) §2 连接分解；DLMF 10.25.2 与18.18.22 | 保留连接碰撞、完整字符及尾项，而非乘孤立环路响应 |
| EC3 | Fernández–Procacci [原始论文](https://webspace.science.uu.nl/~ferna107/papers/ferpro07.pdf) Thm1、§4 Penrose/tree 证明 | 带符号完整活动量上的根导数界；只对改变扭转的绕行根收费 |
| PS1 | Lüscher [1006.4518v3](https://arxiv.org/pdf/1006.4518v3) Eq1.4、§4.1 | 共同有限流的精确变量替换、Jacobian 与源推回 |
| PS2 | Lüscher–Weisz [1101.0963v2](https://arxiv.org/pdf/1101.0963v2) §3.2；Eller–Moore [1802.04562v1](https://arxiv.org/pdf/1802.04562v1) §2 | 精确自由传播子加直接反射二次型测试；OS 1973 E2 仅读到索引页，未声称读取受阻全文 |
| PS3 | Sakai–Sasaki [2211.15176v2](https://arxiv.org/pdf/2211.15176v2) §II A–B | 空间/时间涂抹分离；自行推导中性二光子谱密度，不移植数值胶球质量 |
| SB1 | Caselle et al. [1604.05544v2](https://arxiv.org/pdf/1604.05544v2) §2 Eqs2–12 | 有限步工作因子与保持测度核按正确顺序积分 |
| SB2 | Bennett [1976 原始论文](https://www2.stat.duke.edu/~scs/Courses/Stat376/Papers/NormConstants/FreeEnergy/BennettJCompPhys1976.pdf) §II a–b | 保留未知归一化的双侧有界 acceptance ratio |
| SB3 | Agapiou et al. [1511.06196v3](https://arxiv.org/pdf/1511.06196v3) §§2.1–2.3、§6.3.2；Chelkak–Cimasoni–Kassel [原文](https://www.numdam.org/item/10.4171/aihpd/42.pdf) §1.2 | 原始源矩、分母价格以及多副本重边计数 |

SciSpace 用于相关原文发现；其返回的无关质量间隙声明没有进入证明依赖。每条完整能力卡的假设、代价、反例和证据见 `angular/JD-SOURCES.md`、`coarse/SOURCE-LEDGER.md`、`physical/SOURCES.json`、`scalar/SOURCES.json`。

这里没有把模型厂商身份当作数学权威。实际新结果的依据是随包提供的推导、原律范围和可执行证书；外部论文提供所注明的成熟数学操作。

## Concurrent ETD16 reading (zero new cycles)

The live proof `ETD16-CORRIDOR-COLLECTIVE-ROTOR.md` at `5adb9fb25e9f6d3a3fb3bfc8f443e54ca209e328` was read after the initial twelve-return work was complete. Three task-specific reviews record their own direct source reopens and access limits. They do not retrospectively add readings to the original twelve cycle tickets and do not claim the author archive was rerun. Birkhoff, full-order Bessel and the tensor/normalizer algebra were checked within the stated conditional scopes; historical ETD11 RP/tail inputs remain inherited.
