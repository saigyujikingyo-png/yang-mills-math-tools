# 四维 Wilson 杨–米尔斯研究文献交接

检索截至 2026 年 12 月 2 日（伦敦时间）。本轮优先查 2025–2026 年的原论文、arXiv 版本、作者代码和公开评审，再补足直接使用的先行定理。正文区分原文已证的对象、作者提出的条件以及本项目可试的移植步骤。原始论文及外部软件以链接供复核。

## 请先核对的三项输入

| 优先级 | 进入本项目的位置 | 可交付的检查 |
| --- | --- | --- |
| 1 | Liu–Yang 的间接环方程与项目的静止应力倍距目标 | 固定一个真实方环字典、裸耦合和周期。构造消去外部环的左零空间行。将目标每个外部环的系数确切抵消，导出有理对偶上端，保留原周期反射和绕行标记。 |
| 2 | Shen 的二维面块和项目的加权边界收缩 | 给出相同 SU(2) 作用归一、边界和作用面匹配。首先复算 4D 的 12/34 强面加四种弱跨面。再从真实粗化作用中写出全部额外项及其物理距离预算。 |
| 3 | Abbott–Jay–Oare 的矩阵谱矩与项目的带符号谱窗 | 从同一读者和真空极限取有联合误差保证的相关矩阵。在原矩可行集合上求低谱窗上端。附入同样有限矩精度的微弱无隙尾作为负对照。 |

## A. 与当前 Wilson 目标直接对接

1. **Hao Shen，Anisotropic lattice Yang–Mills: mass gap at semi-strong couplings，2026-11-28，v1。** 读定理 1.2、二维面块部分及备注。在四维允许 \(\beta_{12},\beta_{34}\) 任意有限，其余四个方向满足作者归一中的 \(N^2\beta_r\le b_*(4)\)。在给定模型中，基本面协方差有对体积及强面耦合一致的格距指数 \(m=\frac12\log 2\)。作者说明局域有界观测的推广，并讨论热力学唯一性。**项目接口**是用整张平面重抽替换单边热浴，先复现块影响传递。要用于实际各向同性轨迹，需证明实际作用经分块后确实满足相应小跨面条件，并控制附加作用和重整化读者。几何、归一和物理尺度都须在转接证书上逐项列出。 [arXiv 原文](https://arxiv.org/html/2611.39042v1)

2. **Xizhe Liu、Gang Yang，Direct and Indirect Loop Equations in Lattice Yang–Mills Theory，2026-04-14 期刊版。** 读 §5、表 7 和附录 B。选定 4D 测试里，219 条直接约束增至 231 条。按顶点结构筛选将扩展字典从 277,456 个环降到 24,101 个，得到相同的 231 条。**项目接口**是把静止源的 Wilson 目标作为初始字典，先生成切面与切环等式，随后消去超出截断的环。检查小周期上的回绕和隐含迹关系，逐条保存原等式的有理系数。论文的 4D 数字只属于表中所选字典。期刊声明未随文提供代码，再实现宜从附录的短环等式验收。 [JHEP 正式版](https://doi.org/10.1007/JHEP04(2026)107) · [arXiv v2，§5](https://arxiv.org/html/2601.04316v2#S5)

3. **Vladimir Kazakov、Zechuan Zheng，Bootstrap for finite N lattice Yang–Mills theory，2025-03-13 期刊版。** SU(2) 的 Schwinger–Dyson 环方程可闭合到线性单迹变量，另以 Hermitian 及反射正性作半正定约束，文章包含长度最高 24 的环与基本面估计。**项目接口**是使用已有单迹读者，把真实对角源的三时刻目标换成这些变量的线性函数。对小盒给任意精度求解结果后，再用有理数重建对偶向量、验证矩阵正性及剩余环项。连续及无界时距需要各自的预算。 [JHEP 正式版](https://doi.org/10.1007/JHEP03(2025)099) · [arXiv](https://arxiv.org/abs/2404.16925)

4. **Aleksandar Mihajlovic，SU(2) Yang–Mills: Spectral Bounds, Vacuum Concentration, and Criteria for the Continuum Limit，2026-11-08，v1。** 优先看 §§17–18、定理 18.1。三链接有限条件积分给 \(\beta_W\le0.354\) 的认证阈值。文中转移隙推论另用假设 17.1 的单边传输及 17.2 的森林规范、跨盒比较与重构。**项目接口**是用其有限三球面泛函对照内部块热浴，另核对布局、初边界和作用。固定空间截断的结论可以校准算法。该预印本有关舍去表示的 Schur 补估计可用于给有限转移计算记账。 [arXiv v1，§§17–18](https://arxiv.org/html/2611.11534v1#S17)

5. **Hassan Tino Rajabu，Landing, transfer and the interface，2026-11-22，Preprint 3。** 阅读作者稿 §5 及附录 B。给出近强耦合有效作用下的复解析活动范数到协方差预算的条件接口。形式化片段覆盖部分解析常数和有限表，着陆定理作为输入，跨越中间耦合与识别原场空间是附加条件。**项目接口**是给真实分块作用输出一个有定义的加权范数证书。待核对原始归档及相关假设，再决定是否引用定量阈值。DOI 的服务在本次检索未能直接打开。 [作者公开稿](https://www.academia.edu/181611384/Landing_transfer_and_the_interface_the_strong_coupling_end_of_four_dimensional_SU_2_lattice_Yang_Mills_theory_Preprint_3_) · [作者归档 DOI](https://doi.org/10.5281/zenodo.24436257)

6. **Hao Shen、Rongchan Zhu、Xiangchan Zhu，A stochastic analysis approach to lattice Yang–Mills at strong coupling。** 小裸耦合的 Langevin 耦合与导数传播给有限/无限体积 Poincaré、对数 Sobolev 和空间关联指数。**项目接口**是用这组已知强耦合界校准新块的条件影响和相关量。辅助 Langevin 的混合率与 OS 物理时间转移属于不同算子，连接二者应引用实际协方差论证。 [arXiv 原文](https://arxiv.org/abs/2204.12737)

7. **Sky Cao、Ron Nissim、Scott Sheffield，Expanded regimes of area law for lattice Yang–Mills theories 与 Dynamical approach to area law for lattice Yang–Mills，v3/v2。** 从 loop dynamics 比较面积律及周期边界下的有限尺寸项。**项目接口**是给同一个 4D 有限盒验证环方程归一和面积观测，再查看有无直接控制两个分离的应力读者的连通量。若只有单个外部电荷环的面积律，先保留为约束或独立对照。 [Expanded regimes v3](https://arxiv.org/abs/2505.16585v3) · [Dynamical approach v2](https://arxiv.org/abs/2509.04688v2)

## B. 读谱、张量和误差

8. **Ryan Abbott、William I. Jay、Patrick R. Oare，Moment problems and bounds for matrix-valued smeared spectral functions，2025-08-02，v1。** 读定理 2、§VII。Kovalishina 的矩阵 Weyl ball 对可行矩给 Stieltjes 变换的严格包络，有限精度可能破坏 Hankel 正性。**项目接口**是给 Ward 多源相关的联合区间加 Hausdorff 支撑。用固定平滑窗的正上下界校对原反射平方。若进行了矩阵谱截断或 PSD 修复，须将修复的误差纳入原输入可行集合，才能返回严格上端。 [arXiv v1](https://arxiv.org/html/2508.01377v1)

9. **Michael L. Wagman，Lanczos, the transfer matrix, and the signal-to-noise problem，2025-05-07 v4。Daniel C. Hackett 与 Wagman 的 block Lanczos 系列，含 2026-01-29 的谱误差审计。** 残差给已检出 Ritz 模态附近的谱存在性。把结果解释为最低谱下界时要另查覆盖目标态的假设。**项目接口**先用同一组反射正矩生成纯数据残差，并在包含微弱低能额外谱线的反例上对照有限阶矩算法。 [Wagman v4](https://arxiv.org/abs/2406.20009v4) · [矩阵与多态算法](https://arxiv.org/abs/2412.04444) · [2026 力量与限度分析](https://arxiv.org/abs/2601.22273)

10. **Denis Karateev，Two-point functions and bootstrap applications in quantum field theories。** 固定 Lorentz 壳的守恒应力张量分解适合独立核查静止 \(T_{11}\) 的 \(d\rho_\Theta/9+4d\sigma/3\) 权和纯剪切导数读者的角平均。**项目接口**须顺带核查纵向零锥在零空间动量的权，以及本项目 Ward 楔区域传递的全谱覆盖。 [arXiv 原文](https://arxiv.org/abs/2012.08538)

11. **Yuanhong Guo、Zeyu Li、Gang Yang、Guorui Zhu，Bootstrapping SU(3) Lattice Yang-Mills Theory，2025-12 v2。** 多迹变量的环方程、Hermitian 与反射正性可对 SU(3) 小环作矩界。文中新增 twist-reflection 的严格论证在二维给出。**项目接口**是为后续其他群的静止读者设计同样的有限字典和证书检查器。四维拓扑扭曲需自己的反射定理。 [arXiv v2](https://arxiv.org/abs/2502.14421v2) · [JHEP](https://doi.org/10.1007/JHEP12(2025)033)

12. **Arpan Chatterjee、Marco Frasca、Anish Ghoshal、Stefan Groote，Exact Lattice Identities and Continuum-Limit Dyson–Schwinger Equations for Yang-Mills Theory，2026-08-05。** 格上 Haar 平移导数的恒等式可以复核 Wilson 方程的符号和系数。规范固定及连续方程闭合用额外步骤。**项目接口**只导入有明确原格测度的精确行，对连续闭合另建假设表。 [arXiv 原文](https://arxiv.org/abs/2608.05415)

13. **Adrien Malacan，Slow and rapid mixing in \(\mathbb Z_2\) hyperlattice gauge theory，2026-11-14。** 高低温对应热浴快速混合及拓扑瓶颈的有限群模型。**项目接口**是单独的拓扑和混合诊断负对照，可用于核对中心扇区经更新的驻留时间。其更新过程的慢混合本身无法判定四维 SU(2) 的物理质量。 [arXiv 原文](https://arxiv.org/abs/2611.19051)

## C. 上游版本、代码与校准

14. **Yang–Mills 工作组，10 月构造及 11 月评审。** 截至本轮，评估意见给出四维 Wilson 极限的 Wightman 构造，真空选择及无限体积唯一性须读具体定理，Clay 的质量隙目标仍列为开放。11 月 25 日另公开后续材料并注明评审范围。**项目接口**是固定 10 月提交，按独立的文件、定义及量词核对 \(J_{44}-J_{11}\)、原截面、分离点导数与相提取。 [评审索引](https://github.com/yang-mills-group/YM) · [11 月 25 日声明](https://www.kitp.ucsb.edu/sites/default/files/4th-Statement-About-Quantum-YangMills-Theory_Nov-25.pdf) · [固定 Lean 树](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) · [Clay 题目现状](https://www.claymath.org/millennium/yang-mills-the-maths-gap/)

15. **Alexander Ross Cohen，SU(2) 单链接总变差 Dobrushin 精确门槛，2026-11-24，aiXiv。** 该稿给四维普通 Wilson 规范下约 \(0.13103077\) 的单边 TV 阈值，并提供机器辅助证书。作者说明整条定理链仍有单独的纸面推导。**项目接口**是将修正 Struve 与 Bessel 比和本地 \(9\beta\) 估计作同归一比较。不同站点编号独立，aiXiv:2611.02636 在 arXiv 上对应另一篇无关文献。代码固定至 12 月 1 日的树，仍需从归档对应到论文的具体证书。 [aiXiv 作者稿](https://aixiv.online/abs/2611.02636) · [证书仓固定提交](https://github.com/OtherMindset/congress-lean/tree/7c875f2175fad5575abe9cb745e9a857592df8dd) · [同号 arXiv 对照](https://arxiv.org/abs/2611.02636)

16. **SDPB 与 PySpec 的 GitHub 快照。** SDPB 提供高精度半正定优化，可搜 Wilson 目标对偶。最终证书可保存稀疏等式组合及有理或区间矩阵分解。PySpec 提供周期和非周期 HLT 核，可比较热圆的核重构偏差，误差统计与严格谱上界仍按输入定理处理。这些仓库用于接口对照，各自保留原许可。 [SDPB 固定提交](https://github.com/davidsd/sdpb/tree/d1877a06874373056cc4b71ebc3f61b5ce45e6a6) · [PySpec 固定提交](https://github.com/laudid46/pyspec/tree/1a63daa60123b0b09ce8ddd8df501f557519a6eb)

17. **On the Leading Order Term of the Lattice Yang-Mills Free Energy，2026-06-09 v2。** 可检查弱耦合下有限块自由能的渐近及适用群。把它用作大场权重的归一基准时须另找含局域源或边界的误差，因此目前排在剪切和环方程之后。 [arXiv v2](https://arxiv.org/abs/2511.07297v2) · [JSP 正式版](https://doi.org/10.1007/s10955-026-03649-4)

18. **Mir Faizal、Arshid Shabir，Reflection-Positive Construction …，2026 年预印本。** 作者主张强耦合到连续及弱耦合匹配。本轮未查到接纳该质量隙主张的独立评估。给分析侧的具体复核点是 §3.3 的强耦合输入、后续阻塞缺陷的可和性、以及作者第 10 节两条轨迹等同的依赖。应逐条追溯到同一作用与体积次序，再判断能否采用任何估计。 [arXiv 预印本](https://arxiv.org/abs/2606.19362) · [Clay 题目现状](https://www.claymath.org/millennium/yang-mills-the-maths-gap/)

## 交回时需要的证据

每项用四行说明拟采用的原文命题、项目中精确匹配的对象与极限次序、仍需证明的差异、最小可复算检查。对同一静止源优先回填 \(C(t_0),C(t_0+s),C(t_0+2s),C(t_0+4s)\) 的联合区间，附周期、转移归一和轴置换。若做无界尺度外推，给每层共同的误差方向和依赖常数。有限格距通过、条件概率混合及谱窗空缺各用其本来证据强度。
