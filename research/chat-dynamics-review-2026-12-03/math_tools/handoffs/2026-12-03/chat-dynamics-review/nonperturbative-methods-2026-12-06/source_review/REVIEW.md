# 2026-12-06 原文核查与动力学接口

项目分支 `research/chat-erasure-curvature-2026-12-04` 在 `2cf0bc228cd628e93e958390f31fe7f0933288a5` 增加 COL-96–98 与 M142–151。M142–149 来自六份早前公开的 OpenAI 数学稿，M150 来自 Yang–Mills group 的十月构造核查，M151 来自 Misumi 12 月 1 日预印本。OpenAI Math 公开主分支核得 `231fff3d84657fd4e36282e32c099d048bbe6b68`。该批 family 381 六稿以 12 月 4 日记录，合并发生在 12 月 5 日 01:03:54 UTC，项目 M90–95 已处理。公开过程目录在该 pin 有十份 PDF 和一份配套 TeX，未列 family 381。Anthropic formal-math 主分支核得 `6bb031d7ecd6f25331359cd20e5d4333f389da9b`。本轮以下述公开原文窗口作方法复核，并独立证明和检查有限命题。 [项目方法卡](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/2cf0bc228cd628e93e958390f31fe7f0933288a5/research/frontier-method-distillation-2026-12-03/nonperturbative-stability-distillation-1206/METHOD-CARDS-M142-M151.md) · [OpenAI 公开更新](https://github.com/openai/math/commit/231fff3d84657fd4e36282e32c099d048bbe6b68) · [OpenAI 公开过程目录](https://github.com/openai/math/tree/231fff3d84657fd4e36282e32c099d048bbe6b68/reasoning_traces) · [Anthropic 公开更新](https://github.com/anthropics/formal-math/commit/6bb031d7ecd6f25331359cd20e5d4333f389da9b)

## 已可执行的输入

1. **付 COL-97 高场坏区。** 以原 Wilson 核已有的算子估计 \(\|{\bf1}_{B_u}P^b\|\le\kappa\) 控制端点 \(f(X_{-m})f(X_m)\) 加权后的内片概率。两侧各留至少一格时，\(K\) 个已列明坏切片的并集在原路径下至多 \(K\kappa^2\)，在 \(c\ge1/2\) 的端点倾斜路径下至多 \(2K\kappa^2\)。两状态正核精确例表明，普通概率趋零的例外仍可占倾斜律几乎全部质量。 [PROOF §2](PROOF.md)
2. **使用实际 retained density 的相对界。** 若两律在同一 \(G\) 的外部质量至多 \(\delta\)，原密度 log-ratio 在 \(G\) 的振幅至多 \(2\varepsilon\)，则总变差至多 \(\delta+(1-\delta)\tanh(\varepsilon/2)\)。例如 \(\delta\le1/32,\varepsilon\le1/8\) 给 \({\rm TV}\le3/32\)，足以通过 COL-97 的 \(1/8\) 门槛。适用于实际内窗，或该内窗限制到 \(G\) 后的真实标签推前。现在高总磁作用例外可付，低场密度振幅仍待估计。 [PROOF §3](PROOF.md)
3. **按几何分开 \(N^{-2}\) 与 \(N^{-4}\)。** 新的确定性护栏用每个格点起始的两个闭合环量矩阵的共同伴随固定方向检测非阿贝尔性。若所有格点的 \(\gamma_y\ge\gamma>0\)，两纤维错配代价为 \(M\)，则 \(\sum_y|\log(\eta U_e(y))|^2\le\pi^2N^2(2S_e+M)/\gamma\)。只需在比例 \(\theta>0\) 的格点上有下界时，仍有显式 \(N^2\) 估计。它适用于真实 Wilson 链接，基准扭曲平坦场给 \(\gamma=4\)。普通 Wilson 要另外支付护栏失败在两种端点律下的概率、同一规范下的 \(M\) 以及保留下来的中心变量。 [PROOF §1](PROOF.md)
4. **Family 381 复用结果。** F 稿把有限块下界与在同一数据上反复作用的收缩对照。项目可检验正交压缩与全空间幂之间的往返泄漏，而不能跨过这个误差直接对照。D 稿的有限差分来自拓扑荷与重数预算。在正自伴物理 transfer 上，\(r\) 阶时间差分是 \((I-P)^r\) 的矩，只有 \(r\) 次根精度能控制一步损失。E 稿提供具体退化恢复序列，用于识别点态严格与量词一致下界之间的缺口。 [原文窗口](EXOTIC_NOTES.md) · [压缩迭代证明与反例](F381-sweep-leakage-PROOF.md)

有限精确算术工具 `check.py` 运行通过 9,374 项检查，覆盖真实单位四元数链接之间的恒等式、Cartan 扭曲角度、两状态端点桥和 TV 最优例。Family 381 配套脚本另通过 25,785 项有理检查。检查范围为固定几何和有限矩阵，实证数据不含 Wilson 热平衡样本。 [检查清单](CHECKS.json)

## OpenAI 证明与公开研究过程的可移植条件

| 原文窗口 | 可用于当前证明的公式或设计 | 当前普通 Wilson 仍缺的输入 |
|---|---|---|
| Sharp O(4) `comparison.tex` 31–177，`assembly.tex` 12–120 | 强制覆盖 \(\Xi(q)=\sum_{\Gamma\ {\rm compatible},\,\bigsqcup J_\lambda=D(q)}\prod k_\lambda(q)\)。包括缺旗检查的一切读取在 support 中，符号权重与绝对活动核分别管理。固定 \(H\) 后，原文在双边坏区概率受控的一致好集比较完整密度。\(D_r(M)=4\log \mathcal Z_r(M)-\log\mathcal Z_r(2M)\) 精确扣除独立于尺寸的单位面积 bulk scalar。 | 原 Wilson 精确 blocking 与同一终点耦合、完整 signed cover、两律共同支持上的真正有限能和活动界。O(4) C1–C4 还包含反射正性、平移对称、低能帽以及尺度和底部参数选择。任意端点 \(f\) 倾斜使对称要求成为额外工作；已付的总磁作用尾部只处理坏区的一部分。 |
| Sharp O(4) `physical.tex` 35–92 | 若全谱下界 \(m_j/a_j\ge m_*-o(1)\)，在稠密中心化物理源上匹配矩阵元，用正谱测度传递；可先在正时间 \(s>0\) 正则化，再从 \(C_j(s+r)\) 与 \(C_j(s)\) 得到指数压缩，无需控制裸源在零时间的范数。 | 以同一 Wilson 家族、相位、尺度得到稠密源的正时间二点配对；固定有限 Wilson 环的极限不足以覆盖该物理域。 |
| Exact O(4) `07-matching.tex` 20–85 | 两个方向都从各自的 \(-\partial_\zeta^2\log Z|_0\) 匹配，主项、Gaussian 二阶校正、绕行误差、固定尺度小量各有各的界。先取裸耦合极限，再观察深度，再盒尺度。 | 对 Wilson 的同参数终端有效作用和真正的响应导数余项另行估计。小的分区比误差可伴随大的二阶导数。 |
| SK `stability.tex` 10–84，`residuals.tex` 30–70，`entropy.tex` 16–56，`consequences.tex` 14–84 | 在 \(F(y)=y-h+(j(1-q)I-J)\tanh y\) 的固定残差球内要求所有近根的对称化导数有统一下界。坏根集合先于观测路径选定。有限步 \(R_l\) 由 \(\|R_l\|^2/n=b_l-b_{l-1}-2S_l/\sqrt n\) 控制，在 \(f^2\mu/\|f\|^2\) 下以 \(C_\rho n^{-1/2}(1+\mathcal D(f)/\|f\|^2)\) 付失选。严格标量熵余量用于辨识极限。 | 相应的 Wilson 稳定矩阵、近根族、残差测试和平方源权下的弱恒等式都需从真实核导出。SK 的高温参数、GOE 条件和 Onsager 校正无法据模型类比移植。现阶段可用的 Wilson 非循环代价是 PROOF §2 的原作用高场界。 |
| Laughlin `08-stability.tex` 13–54、115–151 | 已知终端零空间及能量下降时，沿真实下降流积分 \(\left|d\,{\rm Tr}\rho_t A/dt\right|\le C({\rm Tr}\rho_t H)^{1/2}(K\,{\rm Tr}\rho_t G)^{1/2}\)，由最佳常数 \(K\le C+C\sqrt K\) 收尾。 | 需先得到终端核、下降流与局部交换子估计。原稿的初始 gap 本身正是稳定性前提。 |
| XY `trajectory.tex` 58–78 | 临界轨迹的温度导数除以层数后趋于正倍的指定相关方向 \(q_u=(1,-1/2)\)，平面与单独初始化的圆环余项另付。 | Wilson 的轨迹、相关变量、余项和物理钟均需直接识别；源中 BKT 方向属于 XY/height 模型。 |
| Mézard–Parisi `decorrelation.tex` 45–84，公开过程 TeX 153–201 | 有限树恒等式误差先在固定 \(L\) 和形状内统一，再令 \(N\to\infty\)，最后 \(L\to\infty\)。公开过程记录为何把目标分枝层移一格、给新分枝各付一次小因子、再用有界鞅平方增量做深度平均。额外插入固定在同一背景测度上，才能用解析界取系数。 | 先在实际 Wilson 路径和给定端点律证明分枝条件恒等式与误差阶，再讨论平均去相关。对一个固定局部测试的弱收敛无法替代统一平方源权控制。 |

OpenAI 《How the Ideas Came Together》是公开编写的研究过程回顾。所读非 sofic 章节显示，匹配分量依靠同一环境内的相对质量与多数交集，之后要单独修补加性 Cheeger 误差。若得到的估计形如 \(\partial X\ge\gamma|X|-a_n|P_n|\)，小集合仍能躲过下界；只有真实小集合移除或速率估计才给一致扩张。这与 COL-97 的高场切除结构相容，但移除集合内的源范数成本必须由 Wilson 原核另行证明。 [公开回顾，PDF 页 17–19](https://cdn.openai.com/pdf/reasoning-walkthroughs.pdf#page=17) · [公开 Mézard–Parisi 过程](https://github.com/openai/math/blob/231fff3d84657fd4e36282e32c099d048bbe6b68/reasoning_traces/mezard-parisi-formula.tex#L156-L201)

## Misumi 固定 \(N\) 大场法的使用边界

§IV/A 和附录 A 的路径估计给 \(|q_x|^2\le cN^3 S_x\) 和 \(|q_e|^2\le c(N^3 S_e+N^4(S_x+S_{x'}))\)，其中系数 \(c\) 独立于 \(N\)。角坐标来自紧致纤维树、根环量定架和一个公共中心符号。式 (32)–(34) 将每个 \(S_x\) 以 \(1/8\) 配额发到相邻基边，再提取 \(\lambda_0=c_*N^{-4}\)，留下非负局部势。附录 A 的 Cartan 例在扭曲无符号有效混合项中 \(S_e=0\)，紧致能量仅 \(O(N^{-2})\) 而 \(Q_e\) 为 \(O(N^2)\)。它排除以同一无权全局坐标把系数提升到 \(N^{-2}\)。原文 Fourier 底 \(\omega_0=2\operatorname{asinh}(\sin(\pi/(2N)))\) 来自孤立的扭曲平坦场，物理单位为 \(\omega_0/a\sim\pi/L\)，其中 \(L=aN\)。 [原文 §IV 与附录 A](https://arxiv.org/pdf/2612.00849v1#page=17)

§IV/B 在开边界二维基底用相同原像计数把中心符号和变为 \(\prod_p\cosh(\beta h_p)\)，且仅给定连续坐标时有独立性。闭基底、扭曲移除和普通 Wilson 留下中心扇区及拓扑约束。§V 的选区和森林积分依赖 \(\dim q_i=3N^2\)、补偿后的逆协方差下界、各块 cutoff 尾部和带权协方差行和。附录 D 给出 \(c_0=\lambda_0^2/(4\lambda_1)\)，\(\delta<c_0/16\) 时尾因子 \(e^{-\delta r_\beta^2}\)。因此按原稿这一充分性估计，若要该因子小于固定 \(\beta^{-p}\)，需 \(r_\beta^2\gtrsim \lambda_1 N^8\log\beta\)，同时小场 Taylor 要求 \(r_\beta/\sqrt\beta\) 小。由于 \(\lambda_1\ge\lambda_0\asymp N^{-4}\)，甚至这个保守所需半径也难在 \(\beta\asymp\log N\) 的联合极限用原常数闭合。此诊断只针对该 majorant 与 order of choices。原文归结在固定 \(N\) 的带电最低 torelon、中心中性两体阈值及其相互作用结合，剥离其扭曲动能底或取 \(L\to\infty\) 要单独证明。 [原文 §III/C、§V、附录 D](https://arxiv.org/pdf/2612.00849v1#page=13)

## 公共构造的匹配条件

Yang–Mills group 的共同见证先固定一个 Wilson 家族 \(C\)，对给定抽取次序取 refinement、混合表 \(S\) 与同一 `Spec.Final`。`LatticeAndScale` 校核记号转换 \(\beta_{\rm lgt}=\beta_{\rm submission}/d_{\rm rep}\) 和 \(a_N\,\mathrm{side}_{N,p}=L_p\)。先在固定盒作完整 UV 序列，再在所抽的盒序列作 IR 极限。密 word domain 对应注册域，独立 OS 接口在指定应力迹标量上。正固定 probe 和共同耦合校准有明确作用域。普通 Wilson gap 要传到已构造的系统时，仍要匹配原作用、Perron 与有限时矩阵元的同一极限、目标相位的中心化扣除，以及正时间配对覆盖稠密域。公开 `OctoberChain.lean` 的格点矩收敛右侧是混合表 \(S\)，重建端选定相位。这一差异可用混合 connected 二点中的相位均值方差项直接检测。 [共同见证](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/checks/AcceptanceSpec.lean) · [格点与相位的链条](https://github.com/yang-mills-group/YM/blob/319ecd5274241200b27bb5b143a59133fd670ea6/submissions/openai-20261028/docs/examples/OctoberChain.lean)

精确来源窗口及 blob 见 [SOURCES.json](SOURCES.json)。原文复核限于所列过程和证明窗口，未重放 Lean/Comparator，也未调用这些公开成果背后的未公开内部模型。
