# 首批可迁移方法卡 / First-pass method cards

状态：初读与局部数学机制核对，不是完整独立证明审查。所有 OpenAI 路径固定在 commit 3344da59991ed94f9ba711217b29c1d760badfa6。研究稿中声称的结果，不因列入本库而获得认证。公开流程记录并不等于原始完整内部思维链。

## M01 — 把失败的谱检验反转成必要条件
来源：[Anthropic ζ 研究](https://www.anthropic.com/research/riemann-zeta)，[95 页过程回顾](https://assets.claude.com/d7f3ecf1d01392d887f8bc974ca187e2a121b1ed.pdf)，[116 页工作记录](https://assets.claude.com/8a0d1add3c637b858a9a181e98c40e9548c3f44f.pdf)。初读公开回顾的协调、E2 与 E2-pairs 段落。
数学组合：Weil 二次型、压缩算子、惯性指数、正谱与秩迹矩。原负谱路线不能按预期直接解决 RH，改变证明方向后，正谱信息成为关于临界线零点的部分结果。不要把部分结果称为 RH 证明。
可迁移：将“某观察族不能直接推出 gap”改写为“低能态必须使何种归一化响应消失，或付出何种逆成本”。对应 YM-TRANSFER 的 T01。秩/迹只能提供覆盖诊断，不能以平均值冒充全谱最小值。
验收：对有隙、无隙、混合相与小权重慢谱反例同时成立；待复核原始全部工作记录及正式论文。

## M02 — 证明依赖图与分布式形式化
来源：[Anthropic FLT](https://www.anthropic.com/research/formalizing-fermats-last-theorem) 及 [Fable 5.2](https://www.anthropic.com/claude-fable-and-mythos-5-2)。初读发布与工程方法说明。
数学组织：复用库、明确 theorem statement，按依赖关系划分证明子任务；共享验证器、统一接口、冲突检测与独立审阅。不能把证明现成定理的形式化等同于自主发现新定理。
可迁移：将主仓库中每个条件定理和物理输入写成具有 scope、quantifier、normalization、phase、source、cutoff、dependency、status 的节点；探索代理不得直接修改已核验节点。未解节点允许多个方案，合并时检查同一物理源及假设。
验收：从最终定理逆向遍历无孤立假设、无循环依赖、无未声明 axioms；独立数学审查和 Lean 检查分别登记。

## M03 — 研究对象与数学表示同时改变
来源：[OpenAI 079](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Local-smoothing-for-the-Euclidean-wave-equation-October-25-2026)，build/sections/introduction.tex 的 annular estimate、conserved current and two circles。已读介绍及策略，未重证各节。
工具组合：复方向位移产生 Gaussian 角度滤波；正半定无散流张量；辅助变量与四元数 Hermitian Hessian 的行列式方程；Aubin–Mabuchi 型能量修正；标量微分不等式与两次环域比较。关键不是增强原 Fourier bound，而是提升对象后找守恒律，且证明能量对原波的检测和回传。
可迁移：构造保留同源 Wilson 正性的增广变量/条件过程，寻找可回传的能量或守恒/缺陷恒等式；复权必须单独证明合法比较。不得由辅助对象有隙推出原理论有隙。
验收：原可观测量与辅助能量的双向界、误差、边界条件和物理单位在所有尺度可追踪。

## M04 — 重整化、参考尺度、体积代价与同源场
来源：[OpenAI 215, O(3)](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-canonical-massive-continuum-limit-of-the-two-dimensional-O3-model-October-4-2026)，build/sections/introduction.tex 的 proof strategy 及 method-history.tex。原稿声称 canonical massive continuum limit，非 Wick、唯一真空与完整真空正交补谱隙；初读，未独立认证。
工具组合：精确分块（保留原源的生成函数）、耦合漂移校准、对称性抵消低阶项、聚合物展开、混合长度、正密度填充比较、固定物理盒的衰减判据、OS 重构。最有价值的是明确竞争两个尺度：参考深度 K 的物理混合长度指数 1−η/(2π)，而密度误差为 C M² L^{−(2−υ)K}；严格指数余量使参考盒可同时足够大、比较误差足够小。固定成功的物理盒并传到任意更细 cutoff。另有源归一与累计漂移的可和灵敏度估计。
可迁移：YM-TRANSFER T03 的一般尺度窗口；研究原 Wilson 密度比较的真实体积指数和粗盒衰减长度，不直接套二维自旋、Ginibre/FKG 或反射结论。原场的多点源、正能态及同一长度单位必须保存。

## M05 — 观测扇区覆盖 + 辅助可解模型 + 极小误差比较
来源：[OpenAI 215, O(4)](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Exact-mass-asymptotics-for-the-two-dimensional-O4-lattice-model-October-5-2026)，build/sections/01-introduction.tex。
稿件声称原 lattice gap 的精确渐近，依赖另篇 sharp-order estimates。用奇偶自旋单项式的相关支配、谱测度正性和多项式稠密性覆盖全谱；Brownian regulator 的粒子数奇偶扇区与 Bethe 计算；加圆场的 Wilson 密度比较；时间加倍的奇偶迹比；固定盒 helicity response 单独确定有限耦合位移。增长盒的配分函数绝对误差必须小于指数微小的奇迹，不能对配分函数误差直接求导。
可迁移：把“特定源有隙”扩展为覆盖全规范不变局域词的衰减支配；另行比较同一态及真实规范轨道。研究可解参考系不应跳过对原极慢谱的误差。与 Wilson 的中心通量、热迹、反射扇区工具对齐；O(n) 自旋扇区不能直接替代 gauge-invariant sector。

## M06 — 双轴纯度反馈：有限证书如何走向任意长度
来源：[OpenAI 268 Haldane](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/The-periodic-spin-one-Haldane-gap-September-24-2026)，build/introduction.tex 的 How the proof works 和 build/bootstrap.tex（后者待全审）。
稿件构造同一配分函数的物理热谱与空间转移矩表示；物理权重平方对应逆温加倍，空间权重平方对应长度加倍，耦合纯度缺陷，经精确取消形成双重平方反馈。有限热迹用有理区间和截断误差，而非浮点本征值作前提；矩阵乘积试态参与初始化；中间偶长度由空间矩估计覆盖。
可迁移：YM 已有热迹纯度和时间圆；新的研究问题是是否能在真实 4D Wilson 同一物理归一的双方向分解中建立纯度缺陷耦合递推，同时处理横截面积增长、非平凡中心扇区、反射正性与全物理态。只检查几个温度或盒长不是无限尺度证明。
验收：先列出两个精确配分函数表达式、纯度关系、递推闭合常数与中间尺度补全，再投入数值证书。

## M07 — 用相对能量预算绕开零模和退化 Gram
来源：[OpenAI 269 Laughlin](https://github.com/openai/math/tree/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/A-Fock-space-inequality-and-the-Laughlin-spectral-gap-September-24-2026)，build/sections/01-introduction.tex 的 proof strategy。
工具组合：正规序平方的 2/3/4 体项；七个辅助湮灭算子的 Haar 旋转平均正平方；角动量分块；固定轨道对角变量代换、有限有理比较、全等价自旋副本的 Bessel 估计。核心为有限曲面到极限的误差受 o(1)H_Q 控制，而不是绝对误差或 Gram 逆；保留核与所有粒子数。最终形式 H_Q²≥K_Q+(γ−o(1))H_Q，K_Q≥0。
可迁移：在 Wilson 物理转移缺陷 D=I−P^b 上探索正平方/相对 D 的比较预算。仅有体积无关绝对范数小误差不能排除极低能；若依赖 D^{-1} 必须证明定义域和核条件。有限局域近似不得截断掉完整物理动力学。
验收：相对误差对核消失，对病态 Gram 方向仍成立，且常数对物理尺度统一。

## M08 — 通过重排层级使误差与归一成本同步
来源：[OpenAI 221 reasoning summary](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/reasoning_traces/mezard-parisi-formula.tex)；已读公开摘要，不能恢复未发布原始思维。
工具组合：标记分枝、深度平移、规范化条件概率、正平方差、平均化、极限次序。避免以绝对小误差除以任意小概率。
可迁移：MONIC/BLOCKS 中应针对最弱归一时间方向设计平移/重排而非追加未归一的试词；物理尺度粗化的相对成本要与同一 Gram 支撑一起检验。

## M09 — 数值规律 → 谱曲线 → 严格最优性与异源交叉检查
来源：[Anthropic black hole research](https://www.anthropic.com/research/claude-black-hole-physics)、[modular bootstrap preprint](https://hexagonmath.org/2611.00174v1)、[Hawking–Page preprint](https://hexagonmath.org/2611.00175v1)。初读发布、预印本摘要。
工具组合：数值探索识别规律；借助其他数学领域的变换和谱结构建立解析描述；寻找可证上下界；多个研究分支独立计算并核查相同结论。注意具体证明的假设和参数范围。
可迁移：从晚态归一响应和极慢谱反例中提炼可测、可证伪的渐近规律，转写为精确算子模型；不允许数值拟合替代严格的跨尺度下界。重视反例种子和最弱方向。

## 共同范式（行为归纳，不是神经机制）
1. 把大问题改写成可验证的核心命题，分离必要条件/充分条件。
2. 跨数学表示寻找守恒、正性、对偶、精确取消、可解参考模型。
3. 将有限初始化和全尺度递推作为独立责任；跟踪相对误差与真正物理归一。
4. 失败实验进入障碍账本；同一失败对象可反向提供必要条件或局部结论。
5. 模型、原稿、形式化、代码与外部认证是不同证据层级；保留被撤回版本。
