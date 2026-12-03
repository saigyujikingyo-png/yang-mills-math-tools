# 已构造的真空、混合剪切谱与全谱隙的独立核查

十月提交提供从 Wilson 格得到的连续真空理论和真正实施平移的应力张量。工作组接受了这一存在性结论，并将质量隙及无限体积极限的唯一性列为开放问题。本项目的 \(m_2/2\le\Delta\le m_2\) 是用这些输入再推得的逐相命题。其证明使用剪切谱的阈值作待测量，从头到尾只要求全平移谱位于闭前向锥。对原作用最有用的简化是，**同一连续提取的未选混合应力谱若在一个正质量开区间为零，此区间在每个相也为零，包括原稿指定却可能只有零测度的相。** [作者原定理](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ChallengeSpec.lean#L177-L188) · [独立评估，第 1、3、13 页](https://raw.githubusercontent.com/yang-mills-group/YM/319ecd5274241200b27bb5b143a59133fd670ea6/docs/assessment-1.pdf#page=1) · [项目的逐相比较证明](shear_gap_transfer.md)

## 作者证明与工作组验证各自到达哪一步

| 项目 | 能用于本项目的具体事实 |
| --- | --- |
| 作者公开的形式化目标 | 对具有非阿贝尔单实李代数的指定闭矩阵群，先选一族 Wilson 格。对每个严格递增的体积序列，再选一个子序列和该子序列上的连续层级。有限物理体积先取全格距极限。标签、相空间和重构属于同一见证。基本表示 \(SU(2)\) 有独立的显式特化。[量词与原格收敛](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ChallengeSpec.lean#L177-L188) · [SU(2) 特化](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ConcreteSU2.lean#L7-L18) |
| 作者内部定理 | 所选字符及所有字符各有满足 Wightman 条款的重构。每个表示有闭前向谱和唯一的平移不变真空方向。未选层级是相分布的平均。实际存在性定理从同一 Wilson 构造返回这些对象。[重构条款](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L45-L76) · [实际返回的见证](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Headlines.lean#L17-L35) |
| 外部验证 | 工作组 11 月 10 日评估接受在其存在性标准下的结论。第 8 页定理 6.1 针对每个字符，第 9–10 页给出归一应力和式 (13) 的平移 Ward 恒等式，第 13 页将统一质量隙单列为开放问题。第 14–15 页区分了作者最初的公开目标与保留原生格场、极限、相及场的加强验收目标。两者均有 Comparator 记录。这是工作组的判断。报告说明其审查使用了 Astra 辅助，且与 Clay 研究所没有当前隶属关系。[工作组报告第 8 页](https://raw.githubusercontent.com/yang-mills-group/YM/319ecd5274241200b27bb5b143a59133fd670ea6/docs/assessment-1.pdf#page=8) · [加强验收和复核范围，第 14 页](https://raw.githubusercontent.com/yang-mills-group/YM/319ecd5274241200b27bb5b143a59133fd670ea6/docs/assessment-1.pdf#page=14) |
| 后续外审与 Clay 量词 | 11 月 25 日评估还确认第二份提交在每个有限阶匹配指定的微扰参考。该参考与通常杨–米尔斯微扰论的全阶对应仍受审查，两份提交均留下质量隙和无限体积极限的唯一性。Clay 原题第 6 页要求对每个紧单群存在一个非平凡、有正隙的理论。只证 \(SU(2)\) 只覆盖一个规范群。指定某相或证明所有相统一有隙是另外明确的量词。[11 月评估，第 1 页](https://raw.githubusercontent.com/yang-mills-group/submissions/923ac56b962c3981c9068f0b47ef47eb6ae3e9d7/docs/assessments/november-4-assessment.pdf#page=1) · [Clay 原题，第 6 页](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf#page=6) |

作者公开说明将纯 Yang–Mills 存在性列作其工作的一部分。工作组 11 月 25 日的第四次声明又区分了已检查的十月提交和随后发布的其他材料。这里对存在性的引用落实在固定的十月源码和针对它的加强验收上。[作者说明](https://openai.com/index/building-scientific-understanding-with-academic-communities/) · [工作组第四次声明，第 1 页](https://www.kitp.ucsb.edu/sites/default/files/4th-Statement-About-Quantum-YangMills-Theory_Nov-25.pdf#page=1)

## 为什么剪切到全谱的方向没有预设全谱隙

固定一个字符 \(\chi\)。写 \(\Delta_\chi=\inf\operatorname{spec}(H_\chi|_{\Omega_\chi^\perp})\)，\(m_{2,\chi}=\inf\{\sqrt{s}:s\in\operatorname{supp}\sigma_\chi\}\)，其中 \(\sigma_\chi\) 是正质量静止系 \(T_{12}\) 的自谱。上界 \(\Delta_\chi\le m_{2,\chi}\) 由场向量的谱包含和 Lorentz 协变得到。反向推理中各项前提可逐个检查。

1. **真实的 Noether 荷。** 原定理的 \(T_{\mu\nu}\) 对称、实、守恒，且在共同稠密域上，它对任意紧支撑有限场词的交换子给出平移导数。时间测试可任选实、紧支撑、积分为一的函数。空间截断只须覆盖与该词支撑的因果接触范围。四阶、对称、守恒的裸算子仍须匹配这个归一。[词的导子公式与每相应力](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Implement.lean#L56-L95) · [允许的测试及截断](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Charge.lean#L11-L49)
2. **投影发生在应力作用于真空的向量上。** 令 \(B_{\mu\nu}=T_{\mu\nu}-\eta_{\mu\nu}\Theta/3\)。在类时标量壳，\(B_{\mu\nu}\) 正比于 \(p_\mu p_\nu\)。在非零零质量壳，正性与无质量小群的零旋转只允许同一张量方向。旋度 \(\partial_2B_{10}-\partial_1B_{20}\) 消去两项，锥顶常数也被导数消去。乘以 \(x_2\) 作局部荷后，分部积分只多出与场词类空分离的截断导数。故这个荷仍实施第一轴平移，而其真空向量的能谱在 \(E\ge m_{2,\chi}\)。此步骤只用类时壳的正谱分解和对光锥的单独核查。以已有质量隙及散射态作前提的两粒子形式因子公式并非这里的输入。[类时谱分解，式 (3.49)–(3.52)](https://arxiv.org/pdf/2012.08538#page=22) · [零质量壳检验](ward_audit.md) · [旋度荷的原推导](stress_rest_channels.md)
3. **从一个荷到任意场词。** 暂设 \(0<M\le m_{2,\chi}\)。时间滤子 \(F_L(z)=\cos(L\sqrt{z^2-M^2})/\cosh(LM)\) 满足 \(F_L(0)=1\)，与固定短平滑测试卷积后，时间半宽增加 \(L\)。它把荷作用于真空的范数压到 \(O((1+L)^4e^{-ML})\)。空间荷的支架半径另需 \(L+O(1)\)，取两词空间距离 \(x>2L+O(1)\)，Ward 恒等式与局域性给空间相关的一阶导数上界 \(O((1+x)^4e^{-Mx/2})\)。荷的真空谱阈、Ward 对任意局域词的实施、以及正能量这三处各有独立用途。[滤子、局部荷及导数界](shear_gap_transfer.md#有限时间的局域空间平移荷)
4. **恢复全谱。** Bisognano–Wichmann 的场多项式定理 1(d)、式 (45d) 在右楔给 \(V(i\pi)A\Omega=JA^*\Omega\)，且 \(J\) 是几何反射。其假设允许任意多个场，每个场的 Lorentz 分量有限。源构造在每个有限等级给连续有限维 Lorentz 作用和共同的伴随结构。以 \(u=V(i\pi/2)A\Omega\)，一对镜像楔场词的空间相关化为 \(\langle u,e^{-xH_\chi}u\rangle\)。其负导数是正谱测度乘 \(E\) 的 Laplace 变换。第 3 步即排除 \(u\) 在 \((0,M/2)\) 的谱。此类 \(u\) 的线性张成稠密，由右楔的局域循环性、所有实 boost 保持右楔以及 \(e^{-\pi K/2}\) 在 \(K\) 的任意紧谱区间上可逆得到。因此 \(\Delta_\chi\ge M/2\)。这一推导使用的是场多项式域上的定理。原论文另在第 V 节讨论建立局部 von Neumann 代数对偶所需的条件。[Bisognano–Wichmann，印刷页 306–307、310，定理 1(d)](https://denebola.if.usp.br/~jbarata/leituras-recomendadas/BisognanoWichmann-02-DualityConditionQuantumFields_303_1_online.pdf#page=9) · [原有限等级作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Fields/Star.lean#L22-L35) · [四分之一 boost 的定义域和稠密性](shear_gap_transfer.md#将空间导数变为非负能量-laplace-配对)

**一个能隔离 Ward 假设的严格反例。** 在四维取两个独立实自由标量场的张量积，一场质量 \(m>0\)，另一场无质量。全场代数满足 Wightman 公理，乘积真空是唯一平移不变方向，而 \(\Delta=0\)。只读重场的正规序应力 \(T^{(m)}_{\mu\nu}\otimes1\)。它局域、对称、守恒，且其静止剪切产生两粒子，相反三动量 \(\pm{\bf q}\) 的振幅正比 \(q_1q_2\)，故剪切阈值为 \(2m\)。这个应力与轻场对易，不能实施轻场的平移。两场总应力恢复全体 Ward 恒等式，其轻场剪切阈值也成为零。若只取有质量自由场的完整场代数，\(\Delta=m,\ m_2=2m\)，正好饱和比较系数。真正归一的全体平移荷由此成为一项可以单独否证的条件。

## 一个连续混合的正谱开区间为空，可传到每一个字符

固定一次原构造的提取及其相空间 \(X\)、概率 \(\mu\) 和指定字符 \(\chi_*\)。原稿对任意固定的联合 Schwartz 测试 \(g\) 证明 Wightman 分布 \(W_\chi(g)\) 随字符连续，并证明 \(\bar W(g)=\int_X W_\chi(g)\,d\mu(\chi)\)。每个非空开集有正 \(\mu\) 测度。相内的所有应力使用同一标签。于是任何固定正场范数 \(G(\chi)\ge0\) 若混合积分为零，便恒为零。若在某字符取正值，则在它的一个开邻域有严格正下端，违背积分为零。该字符自身可以只有零测度。[相测度与全支撑](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L78-L90) · [连续性和混合恒等式的证明](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Barycenter.lean#L48-L76) · [每个字符的完整原命题](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L54-L80)

对静止剪切，可避开对无界空间平均的相连续性作额外假设。令 \(s=p^2\)，使用由共同局域应力及其导数组成的场
\[
 S_{\mu\nu}=sT_{\mu\nu}-(s\eta_{\mu\nu}-p_\mu p_\nu)\Theta/3 .
\]
在 \(s>0\) 它是 \(s\) 倍的自旋二部分。给定正质量平方开区间 \(I\)，取实 \(g\in C_c^\infty(I)\)，空间动量函数 \(h\in C_c^\infty(\mathbb R^3)\) 在零附近取正，令 \(\widehat f(p)=g(p^2)h(\mathbf p)\xi(p^0)\)。选实光滑紧支撑 \(\xi\)，在这些正能壳取 1 并去掉负能支。逆 Fourier 变换 \(f\) 属于 Schwartz 空间。对全部张量分量求和，得到
\[
 G_g(\chi)=\sum_{\mu,\nu}\|S_{\mu\nu}(f)\Omega_\chi\|^2
       =\int |g(s)|^2 A_h(s)\,d\sigma_\chi(s),\qquad A_h(s)>0
       \quad(s\in\operatorname{supp}g).
\]
系数相同，因为每壳的 boost 张量及不变壳测度是共同的。有限值来自紧动量支撑。严格正性可在静止附近直接从 \(S_{12}=sT_{12}\) 的非零极化得到。一般非零空间动量处的原 \(T_{11}-T_{22}\) 还可含类时标量分量，此处局域投影已将它消去。左边是有限个固定 Wightman 二点测试的和。先对这些量使用原混合恒等式，再用一族覆盖 \(I\) 的平滑测试，便有
\[
 \bar\sigma(I)=0\quad\Longleftrightarrow\quad
          \sigma_\chi(I)=0\text{ 对每个 }\chi\in X,\qquad
 m_{2,\mathrm{mix}}=\inf_{\chi\in X}m_{2,\chi}.
\]
这里 \(\bar\sigma\) 由未选层级的应力二点在**正质量**类时壳上定义，\(m_{2,\mathrm{mix}}\) 是这份剪切测度的阈值。证明先处理远离锥顶的紧子区间，再穷尽 \(I=(0,M^2)\)。时间差和正时缓冲在每个正质量的因子严格正，同一静止读者保留原支撑。[局域张量的类时投影](stress_rest_channels.md) · [静止剪切读者](rest_buffered_shear.md)

一个有限格的时间真空或一个周期圆，需先在原规定的格距、体积提取次序中证实与这个未选层级的对应。若已得到 \(\bar\sigma((0,M^2))=0\)，指定相的选择无需另取极限，可直接用上式。对每个固定物理时距、有限空间涂抹先建立原极限，再作静止投影，最后使用一条无界时间子序列。不同提取得到的 \(X,\mu,T\) 应分别核对。一个极限的空窗不能自动辨别其他极限。[固定层级的实际格族](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/README.md#the-public-challenge) · [双周期和固定物理窗](thermal_fast_window_gap.md)

## 稠密词的合成与更少前提的全谱替代

对同一有限场词 \(A\)，相内正测度为 \(\nu_{\chi,A}(dE)=\langle v_{\chi,A},P_\chi(dE)v_{\chi,A}\rangle\)。先用共同时间差 \(1-e^{-bH_\chi}\) 去除真空。等价地在能窗测试中避开零。对连续紧支撑的正能测试 \(\psi(E)\)，用 \(e^{-hE}\) 的多项式一致逼近，得到 \(\int\psi\,d\nu_{\chi,A}\) 随相连续，积分等于混合量。这里各相的词范数有共同上界，且每个正时距的热二次型和等时范数都随相连续。混合热二次型的分解亦可由实时间平移的混合 Wightman 两点（对词为有限多个场的配对）及 Fourier 变换唯一性得到。[词范数的连续性和共同上端](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Light.lean#L179-L205) · [热半群的相连续性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Decay.lean#L113-L124)

若 \(A_k\Omega_\chi\) 的线性张成在每个相稠密，选择固定 \(a_k>0\) 满足 \(a_k(1+\sup_\chi\|A_k\Omega_\chi\|^2)\le2^{-k}\)。证实单个正测度 \(\sum_k a_k\int_X \nu_{\chi,A_k}\,d\mu\) 在 \((0,M)\) 为零，则每个未归一词的混合窗为零。再由连续性、全支撑传到每个字符。正交谱投影在稠密集为零，遂有 \(\Delta_\chi\ge M\)。这个替代只用正谱、共同稠密词和真实混合极限。它直接输出全谱下界，且不用剪切到全谱的因子二。为单个词证实空窗，一个充分输入是去真空后其混合关联在无界子序列 \(s\) 上满足 \(C_A(s)\le e^{-Ms+o(s)}\)。若 \([a,b]\subset(0,M)\) 有正质量，则 \(C_A(s)\ge e^{-bs}\bar\nu_A([a,b])\)，矛盾。各词可用不同的子序列，但最后的 \(M\) 须相同。[原欧氏词稠密及其相对应](phase_words.md)

合成的量应保留真实权重。例如 \(\bar C(t_0+s)/\bar C(t_0)\) 是各相归一读数 \(c_\chi(s)\) 依 \(C_\chi(t_0)\,d\mu/\bar C(t_0)\) 的平均，零锚点相在这项中权重为零。倍距比 \(c_\chi(s)^2/c_\chi(2s)\) 本身不满足未归一读数的线性混合公式。有符号行须先在混合正谱中证明目标开窗严格为零，随后才适用上面的逐相传递。

本轮 \(4^3\) 各向同性数据可作具体区分。直接 \(24\to48\) 的独立工作下端为 \(u_{24}\ge0.8417469488\)。另由预选短圆推出 \(u_{24}\ge0.8716718799\)，再与 12 圆中点和 \(24,48\) 圆剪切读数合用，固定空间时间真空在 \(v=1\)、以 \(t(1-t)^2\) 加权的 \(t<5/9\) 份额下端为 \(0.9340999526\)，在 \(v=2\) 时同一阈值下端为零。探索性合并的工作失败预算为 \(0.050\)，含事后绝对 \(W_6\) 上端。上述数值的空间盒和格距固定，所用时间真空与上文的无限体积连续混合、指定字符都须按原极限对接。[固定盒真空的联合推导](midpoint_purity_closure.md#各向同性原盒的读数和同源合并) · [逐链回放与精确窗权](midpoint_purity_joint.py)

**反向检验。** 两个有隙自由理论组成的非平凡直和中，取等权混合向量 \(\Omega=(\Omega_1,\Omega_2)/\sqrt2\)，则正交向量 \((\Omega_1,-\Omega_2)/\sqrt2\) 也有零能。各相可有共同正隙，混合表示的 \(\inf\operatorname{spec}(H|_{\Omega^\perp})\) 仍为零。再若在 \(X=[0,1]\) 取 Lebesgue 测度，令正连续读数 \(g_j(x)=(1-e^{2s_j}x)_+\)，则 \(\int g_j=e^{-2s_j}/2\) 而 \(g_j(0)=1\)。这检验了从**依 \(j\) 变化的一项有限平均误差**直接读出指定点误差的做法。若已知被测函数在半径 \(r\) 的模连续上端 \(\vartheta(r)\)，且 \(\mu(B_r(\chi_*))\ge v(r)>0\)，才有可计算的有限误差上端 \(g(\chi_*)\le\vartheta(r)+\int g\,d\mu/v(r)\)。另一个失效例是在 \([0,1]\) 的每个非零点取有质量自由标量而在零点取无质量自由标量。它保留参考测度全支撑与每个相的真实 Ward 恒等式，其相相关在零点不连续。混合剪切看不到这个例外相。

以上重新核读了作者固定源码、两份工作组 PDF 和 Bisognano–Wichmann 定理。项目的逐相比较是解析推导，作者和工作组的 Lean 验收范围均未包含本项目的 \(m_2/2\) 比较或声称它给出 \(m_2>0\)。项目的独立快速核验可从根目录运行以下命令。符号壳分解和快度积分各有数值对照，证明所需的量词见上文。

~~~sh
python3 -B -m scalar.ward_audit
python3 -B -m scalar.stress_rest_channels
python3 -B -m scalar.midpoint_purity_joint
~~~
