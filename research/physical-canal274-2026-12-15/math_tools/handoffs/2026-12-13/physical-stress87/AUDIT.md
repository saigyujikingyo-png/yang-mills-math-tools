# 第 86 轮剪切接口核查与本轮的来源

## 1　原三份判据

[LOCAL (46)–(48)](../physical-shear86/LOCAL.md) 的真空零点可保留。联合平移谱在前锥，乘子 \(2(1-\cos x)e^{-\sqrt{x^2+r^2}}\) 对 \(x\) 的正半轴可先折回 \([0,\pi]\)。驻点方程 \(\cot(x/2)=x/\sqrt{x^2+r^2}\) 只有一解，\(r=0\) 给 \(2e^{-\pi/2}\)。用 \(x=\pi/2\) 得到 (47) 的数值界。有谱隙的正断言依赖全部归一方向的一致余量。小盒中一个相内词有响应后，非负连续函数探针的逐相积分也有响应，所需连续性只用同一词的平移配对。平移乘子全纯域 \(\Re s>|\Im\mathbf x|\) 的实开集是全维实片，可逐变量唯一延拓，故小盒内平移张成该单词联合谱的整个 \(L^2\)。这避免了将不同相的有符号量先平均再作错误的逐相推断。

[READER (49)–(51)](../physical-shear86/READER.md) 的 \(m_D\) 是点剪切的**能量**底，允许混入类时标量和非零光锥。静止 \(T_{12}\) 的 \(m_2\) 是另一读数。[LIFT (5)](LIFT.md) 核对了两个通道的系数。能量密度的非降性应当在角平均前由壳因子与 \(u=(E^2-s)/s\) 的非负多项式乘积读取。单独的 \(h_2(s/E^2)\) 不满足这种全区间单调性。沿 03 平面的 boost 保留两横向标签，故投影后的 \((E,p_3)\) 支撑确有相应轨道闭包。轴线本身不必有正测度。正时间缓冲乘子处处正，不改变支撑。

[原格截面](../../../../scalar/ward_diagonal_stencil.md) 开头和单迹展开指基本表示 \(SU(2)\)。本轮用到的无迹对角本征方向对原 \(G.\mathrm{Simple}\) 有更宽的依据。[labelStress_onto 与 stress_bijective](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/STRESS_FLUX/FreeTests.lean#L219-L231) 用 \(G.\mathrm{Simple}\)，[tensorProjection_onto](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/STRESS_FLUX/Lift.lean#L88-L93) 给物理商的等变截面。因此对共同无迹对角子空间只需同一个非零校准倍数。这里不把 \(SU(2)\) 的单迹乘积消去式推广到别的群，亦不把存在性选定的局部多项式替换成裸基本面。每个固定物理行先匹配，再取节点阶数或长距极限。

[MUNTZ (52)–(58)](../physical-shear86/MUNTZ.md) 可逐阶验证，不要求节点嵌套。[Borwein、Erdélyi、Zhang 的作者稿](https://people.tamu.edu/~terdelyi/papers-online/BEZmuntz.pdf)与[出版记录](https://doi.org/10.1090/S0002-9947-1994-1227091-4)提供正交化背景。这里实际用的是文中给出的有理函数留数证明。取 \(t_i=1+i/n\)，末行留数为
\[
       r_{in}=(-1)^{n-i}\frac{(3n+i-1)!}
                    {(2n+i)!(i-1)!(n-i)!}.
\]
正交关系、端点评价和 \(f_n(-x)\) 的正系数都由[脚本](check.py)直接复算。根号阶公式的下界只需阈值任意右邻域的固定正概率，上界只需半轴评价范数及负轴的生成函数。逆 Gram 上界另用 (50) 的密度下界。两种证明所需输入不同。有关误差的限制应保留在合并后的有符号行或冻结方向上。有限矩阵逐点小误差不保证近奇异逆矩阵的正确性。[GRAM](GRAM.md) 另给多项式尺度、任意节点的精确常数和可和性检验。

## 2　全场传递

[剪切阈传递](../../../../scalar/shear_gap_transfer.md) 的 \(\frac12\) 来自两个支撑半宽。第一个用来实现原 Ward，第二个保证远词与荷类空分离。时间测试的整函数滤子在实轴上模不超过 1，阈上受 \(2e^{-RM}\) 控制。对任意固定的涂抹场词，空间平移导数只作用在平移的词上，荷随间距选择后逐次使用，不能把滤子或平台一同微分。

[Bisognano–Wichmann 原文第 310 页定理 1(d) 式 (45d)、引理 7](https://denebola.if.usp.br/~jbarata/leituras-recomendadas/BisognanoWichmann-02-DualityConditionQuantumFields_303_1_online.pdf#page=9) 给右楔场多项式 \(V(i\pi)X\Omega=JX^\dagger\Omega\)，以及左楔反号版本。原文对一般场使用分级扭转，本项目为玻色场。应用时只在一个固定有限等级、闭于伴随和 Lorentz 作用的场族所生成的循环子空间内使用。可将应力一并纳入这个族。所需的 [分级伴随与 Lorentz 作用](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Fields/Star.lean#L22-L36)、[场的协变性和公共域](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Fields/System.lean#L110-L117)及[逐相 Wightman、唯一真空和原 Ward](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L50-L74) 都属同一构造。实 boost 群限制在该子空间上仍为酉群，复变量仅按其生成元谱演算使用。沿复快度带的正向平移由谱锥保证为收缩。对全部实快度作 Fourier 唯一性后只需在 \(K\) 的紧谱窗内除掉 \(e^{-\pi K/2}\)，没有全局有界逆的要求。

[CHARGE](CHARGE.md) 的 \(m_2\le2m_D\) 还可直接由横向或能量密度的单壳类空配对独立获得。这条独立路径只能把应力各通道互相比较。向所有场词传递时，[ALLWORDS](ALLWORDS.md) 明确使用原楔区定理，并在低能带上分别从左右两楔拼接，未假定任意未平移场词本身属于 \(V(i\pi/2)\) 的定义域。

本次核查未找到上述四份证明中足以推翻所用结论的步骤。核查是对公开源码接口和纸面推导的复核，未把扩展证明声称为已获 Lean 核验。

## 3　同相 OPE 和外部筛选的边界

[WilsonExistence 固定提交](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L142-L157) 交付同一 \(F,L,Q\) 的 [Independent.Core](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/Core.lean#L18-L23)。[STRONG (41)](STRONG.md) 的双簇同缩确实需要该项的 Services 和 [all_rate](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OPE/Orbits/Separated.lean#L13-L28)。只引用固定分离旁观者的截断会少掉镜像侧趋近的代价。[TRACE](TRACE.md) 用平移及旋转壳，未给全局伸缩变换指定额外 Ward 对称性。

2026-12-13 的定向外查仅记录与这一支线直接相关的前提。完整轮次来源登记由主控集中处理。

* [Hartman、Mathys 关于 \(a\) 定理的光线求和](https://arxiv.org/abs/2309.14409) 所用流的端点和指定光线算子，不能直接给出 (18) 内球修正后的符号。最小核查是分离其外态、光线方向及接触项，再检查能否在当前相的相同三个标签上保持该正号。当前未使用这一步。
* [同作者关于四维 \(c\) 的求和](https://arxiv.org/abs/2405.10137) 没有给一般 \(c\) 差固定符号。这里用自由标量的 \(B/C=-1\) 核对内球，防止把原迹三点的插入直接当作非负量。
* [Dybalski、Stottmeister、Tanimoto 的预印本 v1，第 3 节](https://arxiv.org/html/2612.00046v1#S3) 中单胶球势的正质量输入不能替代本项目所求的正下端。最小核查是查看传递中是否已先选定 \(m_G>0\) 的孤立壳。
* [DLMF 10.43.19](https://dlmf.nist.gov/10.43#E19) 与 [10.29](https://dlmf.nist.gov/10.29) 分别复核质量矩和径向导数。第 (35)、(36) 式的正卷积恒等式另由幂级数和 Beta 积分给出。[脚本](check.py) 以另一种数值积分比较单壳读数。

## 4　旋转壳、转轴及矩形归一

[RECTANGLE](RECTANGLE.md) 和 [SQUARE](SQUARE.md) 只用下列十月原接口和本文给出的复变、谱积分证明。

* [欧氏旋转作用、Tensorial 和 shellSpin](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Stress.lean#L27-L96) 与 [正交矩阵的一参数群](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Space/Orthogonal.lean#L140-L154) 固定标签导数为 \(JL-LJ\)。[同一组相标签与通量](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L136-L146) 允许先在各相作同一计算。外侧槽及中间旋转流的单槽都无迹，真空项逐相消掉。
* [原轮廓及正时间根](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Boundary/Contour.lean#L54-L121)、[实时间重构与混合](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L50-L82)、[原热核识别](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean#L89-L103) 用于 (133)、(138) 的相邻谱锥估计。先转实轴、后作单复变量延拓。未经论证的复旋转协变没有用作前提。第 (137) 式的右端完全由 (131)–(140) 得到。
* [四参数多项式张量](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/STRESS_FLUX/Polynomial.lean#L174-L186)、[实际校准和带符号轴等变性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Insertion.lean#L73-L114) 与 [标签缩放](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Labels/Reference.lean#L66-L111) 结合本页第 1 节的满射，给无迹对角与非对角各自的共同倍数。把 (128) 直接套在未分别校准的原行上无法消除二者的相对比例。用 (141) 的两项后只需每一项内在同一截止和周期的固定读数上取比。两个分母极限均正。

