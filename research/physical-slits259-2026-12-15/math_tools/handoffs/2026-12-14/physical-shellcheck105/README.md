# 第 105 轮原格分支与电通量审计

**审计结论。** 在下列原格和矩阵积分的纸面输入下，[physical-shell105](../physical-shell105/README.md) 的最低簇上界及两个固定能窗的近根精度成立。关键小量在原格转移上产生。矩阵热迹极限只用于固定时间的归一、能量辨认及重数。这里没有重建十月 Lean 工程，也没有核定无限空间质量隙或最优隧穿常数。

令 \(G\) 是项目允许的紧矩阵群，李代数实单且非阿贝尔，可不连通。固定任一正有理空间倍率 \(\mathbf a\)，取空间 \(u\mathbf a\)、单位时长 \(u\)，\(H=\log(1/u)\)。先取 \(H\) 充分大，再在各自充分大的 \(N\) 尾部证明原格估计，固定 \(H\) 取有序谱的物理极限。所有能量按普通真空首根归零。记
\[
 P=G/G^\circ,\qquad F=\ker\operatorname{Ad},\qquad
 \mathcal C=\{f\in F^3:[f_i,f_j]=1\}/G,\quad
 \mathcal D=\operatorname{im}(\mathcal C\to P^3/P),
 \qquad \nu=|\mathcal C|,\quad m=|\mathcal D|.
\]

| 对象 | 本次确认的范围 |
|---|---|
| 最低簇 | 由 [RATE (24)–(25)、§3](RATE.md) 得 \(uH^{1/3}E_\nu\le e^{-c\sqrt H}\)。加上 [COUNT](../physical-irfork105/COUNT.md) 与 [GAP (11) 的矩形版](../physical-gapaudit105/RECTANGLE.md)，前 \(m\) 根严格为零，\(m<j\le\nu\) 有 \(e^{-C\sqrt H}\le uE_j\le e^{-c\sqrt H}\)。中间区间可为空。 |
| 固定 \(uE\) 窗 | 对**充分小的固定** \(b>0\)，\(uE\le b\) 可覆盖为完整近根组，组内 \(uE\) 直径 \(\le e^{-c'\sqrt H}\)，可在窗端以同精度补齐一组。见 [PATH (11)、(17)](PATH.md)。未覆盖任意预设的 \(b\)。 |
| 固定矩阵窗 | 对任一固定 \(A>0\) 避开矩阵极限谱，在 \(u(c_GH)^{1/3}E\le A\) 内逐个极限能量辨认组数，组内该单位直径 \(\le e^{-c_A\sqrt H}\)。组中心到极限能量只断言趋零。见 [WINDOW](WINDOW.md) 与 [另一条闭迹证明](SHORT.md)。 |
| 整列热权 | 在矩阵时间 \(T\asymp H^{1/3}\) 比较同一组公共热权列，整列一范数误差 \(\le e^{-c H^{1/3}}\)。在 \(t_0\sqrt H\le T\le e^{\gamma\sqrt H}\) 时，\(\gamma>0\) 充分小，可取 \(e^{-c'\sqrt H}\)。见 [TABLE (34)–(35)](TABLE.md)。 |

### 新增的逐电型分组

取 \(\mathcal Z=Z(G)^3,\ P_0=\pi(F),\ \Gamma=P/P_0\)。对 \(f\in\mathcal C\) 选代表。\(P_f\) 是保持代表的分支，\(S_f\le\mathcal Z\) 是保持轨道的中心切口，\(\Gamma_f\) 是 \(P_f\) 的商像。若 \(z\in S_f\)，选 \(a_z\cdot f=z^{-1}f\)。以 \(U_z\phi(x)=\phi(Z_z^{-1}x)\) 约定真实电型方向。矩阵表示 \(\alpha\) 的每份近根组，在真实电型 \(\chi\) 中有
\[
 c_{\chi,\alpha}=
 \sum_{[f]\in\mathcal C/\mathcal Z}
 \dim\{v\in V_\alpha^{\Gamma_f}:
   \alpha(\bar a_z)v=\chi(z)v\ (z\in S_f)\}
\]
个副本。也可仅枚举有限集合，用 [PATH (18a)](PATH.md) 的不动点公式。群作用中只有 \(\mathcal Z\) 的投影用作原谱守恒荷，\(\alpha\) 标明共同辅助根的表示。对 \(\chi\) 求和恢复原 WINDOW 的 \(c_\alpha\)，取 \(\alpha=\mathbf1\) 恢复原 ELECTRIC 的最低簇 \(\nu_\chi\)。零根数仍用 \(\mathcal D\) 的置换重数 \(m_\chi\)。

对 [\(SU(4)\rtimes C_2\) 的复共轭作用](WINDOW.md)，平凡矩阵表示的每组有 36 份，平凡电型 8 份，其余七个电型各 4 份。符号表示每组有 28 份，平凡电型 0 份，其余各 4 份。故即使形状没有置换三轴的对称，七个非平凡电型仍可用同一列比较。

### 原稿逐页的攻击点与补证

| 原稿 | 核查与处理 |
|---|---|
| [SHELL](../physical-shell105/SHELL.md) | 逐核非负与正半定各有用途。同标失误由一次相邻对核延长，见 [RATE §2](RATE.md)。单圈阈值叠加会损失指数。 |
| [LIFT](../physical-shell105/LIFT.md) | 竖边化一时若要指定最粗根 \(f',a\)，补上一次公共左移使该根规变为一。顶层取一的选择只自动保持最粗根的共轭类。[LIFT §§3–5](LIFT.md) 逐式核对竖边唯一延拓、跨层球并和同时换元。 |
| [RATE](../physical-shell105/RATE.md) | [RATE §1](RATE.md) 对中等增量给两段、四段稿的另一种直接估计。长圆下界取偶次幂，上界取非负核的群和。无需提高固定时间矩阵极限的精度。 |
| [PATH](../physical-shell105/PATH.md) | [PATH (13)–(16)](PATH.md) 写出真正两步核，用共同竖直截线比较非正规受限谱。控制来自四段真圆上的坏质量。单步通常没有相对于整段参考测度的函数核。 |
| [WINDOW](../physical-shell105/WINDOW.md) | [WINDOW §§2–4](WINDOW.md) 在指定带值前后分别核查失败尾，额外固定中心根的有根运输。只有时间全圈的共轭类不足以取代它。 |
| [ELECTRIC](../physical-shell105/ELECTRIC.md) | [WINDOW §5](WINDOW.md) 重验严格零根与最低簇的电型重数。[LIFT (2)](LIFT.md) 把实际电缝转为分支稳定子陪集，给所有近根组的加强。 |

**输入边界。** 本稿接受第 86 轮的 [单片和板修补](../../2026-12-13/physical-confinement86/COMPONENTS.md)、第 89–91 轮的 [原电缝极限](../../2026-12-13/physical-real89/HOLONOMY.md)、[移位原运行](../../2026-12-13/physical-renorm91/SUFFIX.md)、[固定形状热表](../../2026-12-13/physical-renorm91/THERMODYNAMICS.md) 和 [局部见证移送](../../2026-12-13/physical-renorm91/MULTI.md)。固定短圆使用 [BANDS](../physical-segments105/BANDS.md)、[SEGMENTS](../physical-segments105/SEGMENTS.md)、[TRANSFER](../physical-segments105/TRANSFER.md) 的原格输入。对矩阵积分使用 [逐格归一及逐图极限](../physical-matrixwell105/README.md)，直接面和原行数据均按原稿保留。各页列明所需的更细引用。未将辅助中间格本身当作具有原转移正谱的模型。

### 复算和反例

从项目根运行

    python3 -B math_tools/handoffs/2026-12-14/physical-shellcheck105/check.py
    python3 -B math_tools/handoffs/2026-12-14/physical-shellcheck105/check.py --links

[脚本](check.py) 使用 Python 3 标准库和整数、有理数，默认独立运行。加选项时检查本目录文稿的相对链接。两个命令均无网络、不写文件。

* \(D_8\times D_{16}\) 中下标为群阶，正规子群 \(C_4\times1\) 代替单位分支。320 项投影检验中，仅按分支像判断会错 88 项。两内点的 1024 种水平修补都有唯一竖边延拓，若固定旧竖边会丢 1023 份。
* 三层空间时间格共 3996 个水平与混合环，含 34 个分支缺陷。在五个时间副本上逐环验证带缝点规变。无条件右删改错一个共轭类，忽略时间变化改错五个有根值。另以三阶中心检验方向，正确计数 3，误取逆得 0。
* 逐项复算非对称相邻限制下的 4、6、8 步投影闭迹、群平均上下界、含负根和非自由轨道的 (32)、\(SU(4)\) 的组数、近重根和跨层半径。三次幂换位矩阵否证去掉偶性的下界，反对称投影否证去掉逐核非负性的上界。
* 同级原稿 [check.py](../physical-shell105/check.py) 也已复算。以上为有限代数及计数对照，概率尾和谱极限仍由纸面证明承担。
