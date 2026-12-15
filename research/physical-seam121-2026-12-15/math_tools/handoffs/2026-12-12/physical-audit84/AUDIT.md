# 第 83 轮 (P1)、(P4) 和三圆 (7) 的独立复核

审计结论为**在指定十月输入和原提取上，未发现足以推翻三项结论的反例或断裂**。证明中的几处量词和边界要明确。以下按可能失效的先后顺序给出核查和可直接替换的推导。新增论证均属纸面数学。[check.py](check.py) 核验源文件指纹和若干有限恒等式，不验证无限维、不等距极限或整个 Lean 项目。

## 1　同一条历史

核对对象为 [OpenAI-YM-20261028 的固定版本](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464)，本地解包源文件相对路径见 [sources.sha256](sources.sha256)。[Yang–Mills group 的独立评估第 1 页](https://alexisdpc.github.io/yang-mills/references/assessment-1-2026-11-10.pdf#page=1) 也把无限体积子列、相分解和质量隙区分开。下面只引用十月源中的既有输入，未将后续热力学命题算作原形式化结果。

1. 从 [Independent/ConstructionRun.lean 14–31](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L14-L31) 的同一存在量取 `choose_spec`。其 `Funded.stoves` 在 `R2I/Campaign/Accepted.lean` 72 是这条 `family.path.levels` 的 `Poetry`。`FullVolume/Cross.lean` 30–53 与 `Source/Construction.lean` 45 给 `R.makes.wilson` 即该路径的 `Selected`。`Nonperturbative/Continuum.lean` 29–42 仍取此 `fundedRun`，并给同一表的全细化序和体积提取。若分开选两次存在量，就不能按这条链传递。
2. `RG/History.lean` 165–250 的 `Transfer` 是函数等式。真顶层 `starts` 和每层正核推出逐场正性。`Rep.eval` 是正指数乘气体，故有符号气体本身在每个指定场严格正。只知道几乎处处正会使修补后的确定场无法作分母。预算来自 `Conv.good`，标量 \(\exp(v_j n_j^4)\) 只作同层消去。跨盒未假定同样的 \(v_j\) 或裸耦合。
3. `OPE/Therm/Request.lean` 12–27 的 `track, strip, strain, pedestal, jobs` 给块长、逆宽度、逆剪切斜率、\(J\) 和各系数的对数上端。由 `Fits.sameFactor, monotoneL, mono, logCost, deep` 得块长单调并最终超过每个固定常数，见 [SHORT (A17)](SHORT.md)。只从 \(L_j\ge3\) 无法得到该加强。
4. 原群的 `Simple` 在 `Gauge/Lie.lean` 178–182 约束实李代数。要求连通或单连通会缩窄原命题。完整球形盒皮的处理见第 3 节。对任意形状的大支另须 [ALL](ALL.md) 的相容数据，不能挪用完整球壳结论。

## 2　局部读取与气体分母

* `RG/Patch.lean` 102–188 的最小者选择看似可依赖覆盖场的全部信息，但在使用它的条件下 `Branches.frame_unique,predictor_unique` 给唯一性。条件开关自身由有限块目标及其最小值决定。轴规退回只读局部路积。`RG/Block.lean` 32–80 的 `SitesChoice` 由起点和终点共享，`BondChoice` 在既定站点标签下才独立。逐标签协变和胞树 Haar 变换在 [PINNING §1](PINNING.md) 复核。棋盘反射只提升给定顶层的条件期望，使用 `BlockControl.symmetric` 的整个核协变，未把推前层独自当成反射正的场。
* `RG/Activities.lean` 44–121 的 `inventory_ne, inventory_sup, reads, reads_test, permit, admissible` 依次给出非空清单、含于支集、读数和额外条件的局部性、非零项的精确资格和相容覆盖。`RG/Masks.lean` 的 `UsesFinal` 所需额外旗判定只添邻面。`Lattice/Support.lean` 43–76 要求覆盖球的**并**在距离一步图中连通。若球心在半径 \(2B+1\) 图中不连通，两组球的并不可能连通。因此最小覆盖给遍历长度 \(2(2B+1)m\)，足以按间隔计被触及组数。
* [GAS (P11)](../physical-rg83/GAS.md) 的气体对数比先用 (P8) 比较真层密度。改变一根边在上一核里改变的是一根输出，与域内诸标签的选择无关。余下作用差按行槽、有限阶原子、掩膜及正则锚点收费。固定长度 \(l\) 时每根边只能遇到 \(O((1+l)^4)\) 个平移起点，绝对和的指数预算吸收此幂。正则锚点用 \(m(P)\) 控直径，锚点分层求和为 \(O(\delta(1+B)^4)\)。所以每边 \(2b^3\) 足够。这里无需逐根边移动过程中保持低场。
* 对小分支 \(i\)，先把**除它之外的所有分支**修去，得 \(U^{(i)}\)，再用同批修补得 \(U^{(0)}\)。两场只差该分支 \(<x^{16}\) 根边，无旗场气体为一，故 \(\mathcal G(U^{(i)})\ge e^{-x^{21}}\)。保留短标签得到的和 \(g_i\) 在原场和 \(U^{(i)}\) 一致。长标签至少花 \(s_0 x^{35}/(2B+1)\) 的支集指数，绝对余项不足该下端的一半。此处没有从单个标签的绝对预算直接推出带符号和的下界。
* 回到全体分支，固定长标签集合。长标签 \(\alpha\) 至多影响 \(1+C(B+1)m_\alpha/x^{60}\) 个短组，因为每组可选一个距其覆盖球心 \(2R_g+B\) 的旗点，所选球心不同且两两相隔至少 \(D/3\)。所有未受影响组仍作带符号整体提出，受影响组每个至多付 \(3x^{21}\) 对数。总损失由各长标签的半份支集指数支付，即使强制清单只覆盖某组的一部分也一样。由 \(n^4\le e^{Cx}\) 得 (P10)。这个最后的不等式不可在 \(x=b\)、任意大体积时直接采用。[AXIS (U2)](../physical-codim84/AXIS.md) 和 [AREA (V2)](../physical-axis84/AREA.md) 给两种按全体积计的对数替换。

## 3　原来的四盒能否真填

[FILL §3](../physical-rg83/FILL.md) 的「最大距离不超过 2」按
\(\min_{v\in B_1,w\in B_2}\|v-w\|_\infty\le2\)
读。若读成任意两点距离的上确界，直接改为前式。两个盒近接时逐坐标区间并的跨度至多两边长之和加 2，可再扩成整数立方盒。每分支的所有末盒边长之和仍至多 \(Q(20(k+L)+2)\)。在一个周期提升图中合并到没有碰撞，每盒外皮于是与所有坏点隔有原留白，别支的盒距由 \(D\gg x^3\) 保证。

对非连通群，\(G/G^\circ\) 有限，小面的分支积为一。在 \(S^3\) 盒皮内沿路径传播分支规变，所有皮边进入 \(G^\circ\)。再按 [LIFT](../physical-cone83/LIFT.md)，小面在单连通覆盖群上有唯一小提升。任取边提升后与各面小提升比较所得的中心二上链，在每个三胞为闭。把六面搬到同一基点按五面盘和其余面依次消去，剩余中心元距一 \(O(r)\)，离散核迫使其为一。\(H^2(S^3;A)=0\) 方能同时修正边提升。逐胞取规至多延拓到三胞，需 \(\pi_2(\widetilde G)=0\)，见 [H. Kachi，p.109](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/AB1E90FC1A93EDB0A135C9CD57F9CE2F/S0027763000026611a.pdf/homotopy_groups_of_compact_lie_groups_e6_e7_and_e8.pdf#page=1)。固定 Lipschitz 球的一致常数由紧性加短测地线领圈给出。没有在整个四环面上选全局边提升，也无须 \(\pi_3=0\)。

径向投影只在厚 \(k\) 的壳。相邻投影点用皮路相连，短圈可在碰到的端面上逐轴收缩，横向扫过的小面始终在皮上。由此投影积 \(U_e^0\) 距一 \(O(1/k)\)，投影面 \(O(k^{-2})\)。用 \((1-\max(\delta(v),\delta(w))/k)_+\) 衰减时，邻边系数差 \(O(1/k)\) 乘边对数仍为 \(O(k^{-2})\)。这一步是保真填充的核心。单独把所有内边设一只给 \(O(1/k)\)，未达真实阈值 \(t\)。

## 4　从自由 Hessian 到 (P4) 和 (P1)

1. 棋盘反射通过顶层站点，间距 \(2u\)。原带物理单位中 \(u\) 是 \(d_j\) 的一个因子，取此前块长的逐项积直到首次超过读锥直径，\(u\le C(1+J_j)\log b_j\)。不同锥的全部种子、噪声互异。全矩 (P14) 的体积费用按占用率分摊，\(b\lambda r_0^2\gg\operatorname{polylog}(b) M^{11/10}\)。见证的重复数也是固定对数幂。两份给定 \(C\) 的副本各自的**无条件**边缘是真联合律，因此可按至少一半坏胞落在同一份作并集估计。没有逐 \(C\) 一致的小量。
2. 在好盒中取规时固定微分基点的规变，实际微分不再改变这次规变。frame 的 score 在全一处给中心钉零变分 \(m^{-2}\sum_{x,y}|h_x-h_y|^2\)，下界 \(2m^{-2}\sum|h|^2\)。由中心至各点的一项代价和局部最小性知所有极小者都在 \(O(\operatorname{polylog}(b)r)\) 邻域。隐式导数至二阶只付对数幂。预测器的带权目标用总质量一和三角不等式，故零权连接器不引入逆权。跨胞梯度变分在平坦点由真实预测器的根端规变等变读出。去掉梯度后由局部面旋度控制，近一处的余项按有限重叠吸收。这给 [PIN (P20)](../physical-rg83/PIN.md)。
3. 原直接面和惩罚合出 \(b/\operatorname{polylog}(b)\) 的强制性。负曲率项至多 \(b\,\operatorname{polylog}(b)r\)、\(\Lambda\operatorname{polylog}(b)\) 和 \(C\delta t^{-2}(B+1)^8\)。正则导数的 \(t^{-2}\) 来自两次左导数测试的缩放。由行槽指数预算所得行和与截断尺度相互独立。盒上的余弦逼近是 \(H^2\) 逼近，每个梯度分量在各面满足零值或零法导之一，二次分部积分只用 \(L_0u_k\to f-Ef\) 于 \(L^2\)。指数权损失为 \(b^3(\cosh(10R_a/x^{11})-1)=o(1)\)。故 (P22)–(P23) 对整组孔一次成立。固定附加的完整胞时用主子阵，见 [PINNING](PINNING.md)。
4. 在坏胞并集所定的分割上，交换先积分掉自由变量，再换近孔的外层数据。条件分母不变，孔内标签质量的零因子在交换两侧同时为零。由 (P10)、(P12)、(P23) 得平均全变差界。对真正互异的原两层边坐标才使用 \(\|\log(p/q)\|_\infty\le C b n^4\)，两向 KL 和 \(\int(p-q)\log(p/q)\) 吸收平均误差，得 (P4)。给定一批输出后可读任一侧函数，但不能随意把条件换成其粗化函数。
5. 取含 Gauss 的 \(T\)。原传递核在每一正整格步严格正，自伴非负。对 \(U=T^{n/2}/\sqrt{\operatorname{Tr}T^n}\)，两片联合密度是 \(U(x,y)^2\)。边缘平方根试函数和 Jensen 给 \(\|U\|\ge e^{-I/2}\)，故 \(-\log\operatorname{Tr}U^4\le-4\log\|U\|\le2I\)。逐层条件链式分解无乘子，带的增加厚度和为 \(O(x_m^{66}/d_m)\)。剩余带的输出单边条件密度上端由独立噪声混合得，裸层用极小值附近半径 \(b_N^{-1/2}\) 的 Haar 球。选 \(b_m\ge(\log(2R))^{1/K}\)，\(K>1\)，于是 \(d_m=R^{o(1)}\)，即 (P1)。

在 [RECT](RECT.md) 替换 \(x_j=b_j+Y\)、\(Y\ge\log(2R)\) 时，仍有 \(n^4\le e^{C x_j}\)。要求 \(\log x_j\le M_j^{1/2}\)，则 \(\log x_j=o(M_j)\) 给 (P18) 的连通计数，\(\log x_j=o(b_j)\) 给带宽和所有整数截断在细格内有余量。固定幂的 \(x_j\) 从未进入隐式最小者微分常数。这足以继续使用上面全部比较。在固定 \(R\) 上即使 \(Y\) 很大也只影响停止层。
