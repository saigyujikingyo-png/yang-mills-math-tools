# 第 284 轮　看完下端再选整层操作

2026-12-29。 [斜切与记录](math_tools/handoffs/2026-12-15/physical-hinge284/Cut.md) · [单层 FA1–9](math_tools/handoffs/2026-12-15/physical-hinge284/Fixed.md) · [联合层 FJ1–9](math_tools/handoffs/2026-12-15/physical-hinge284/Batch.md) · [带误差的选表 HC1–10](math_tools/handoffs/2026-12-15/physical-hinge284/Selector.md) · [边界和复算](math_tools/handoffs/2026-12-15/physical-hinge284/INPUT.md) · [程序](math_tools/handoffs/2026-12-15/physical-hinge284/check.py) · [Lean 标量](math_tools/handoffs/2026-12-15/physical-hinge284/Audit.lean)

在 [第 261 轮 SKT §1–3](math_tools/handoffs/2026-12-15/physical-socket261/README.md) 和 [第 263 轮 BRC](math_tools/handoffs/2026-12-15/physical-brace263/README.md) 的普通有界支中，**单层下端可任意选轴**。允许先看整张下端切片，再为整层时间键选择一个保函数非负的 Haar 二范收缩。即使轴随下端点规协变，或者事后只保留某些配对，在两只固定正热窗之间仍只需两只短横窗原场词，其中一只另乘中心翻转。无需独立上端重合率趋一的假设。[第 283 轮 Q1–2](math_tools/handoffs/2026-12-15/physical-orbit283/Choice.md) 的单面后选反查依然成立。

## 1　原几何和结论

同一四维各向同性基本表示 \(SU(2)\) Wilson 史，正键概率 Haar，反向取逆，正面各一次，面权 \(e^{-\beta(1-\Re P)}\)，实部是基本表示的实半迹。保留时间键、点规、Gauss 普通全迹、全部动量通量和整数重数、原支撑相与共同四体积扣除。每单位 \(u_j=2^ju_0\) 有 \(k\) 格。标准空间 \((4,8,32)\) 上单位热长的全表概率 \(p_i\) 满足普通全尾 S1 有界支
\[
 X_{\rm th}=(\textstyle\sum p_i^2)^{-1}=O(1),\qquad
 X_{\rm th}\textstyle\sum p_i(X_{\rm th}p_i-1)^2=O(1).
\]
用 [NS4](math_tools/handoffs/2026-12-15/physical-polar218/README.md) 的原裸斜率 \(11/(3\pi^2)\)，或所需的
\(\liminf \beta/\log k>1/3,\ \beta=O(\log k)\)。[FJ §5](math_tools/handoffs/2026-12-15/physical-hinge284/Batch.md) 另给 \(165/503\) 余量。固定有限正物理菜单、形状、热窗、严格带宽余量和相容整步，在共同充分晚外盒和各自充分细格取原限，随后升物理层，记作 \(*\)。各记录的固定正辅助形状也在同一菜单中。辅助横长、热截秩和外部门槛另在后。没有令短圆与细格同步缩小。

形状 \((t,x,y,z)=(s,2T,8,32)\)。沿 \(x\) 作测谱方向，\(\Pi_1,\Pi_2\) 是沿 SKT2 归一的单位传递 \(X_s\) 的固定正热窗，诸如 \(\mathbf1_{[\lambda,\infty)}(X_s)\)，\(\lambda>0\)。在 \(x=0\) 这堵墙上改动一层或预定固定多层的全体 \(+t\) 时键 \(a_i\)，多层沿 \(t\) 两两留固定正物理距离。\(V_e,W_e\) 分别是各层下、上端的 \(y,z\) 键。控制 \(c_0\) 可以合读全部 \(V\)，也可读离所有改层均有正物理距离的未动墙键。只要空间允许，还可在带内用任意私币。用 \(\omega\) 记余墙键，\(q=(c_0,a,\omega)\)。

给 \(c_0\) 的收缩 \(K\) 按 SKT6 有正配对测度 \(\pi_{c_0}(da,da')\)，对任意 \(0\le f(c_0,a,a')\le1\) 的掩膜可先乘 \(f\)。同时对两端的上端点规作 Haar 平均，在 Gauss 两头精确化为只读 \(c_0\) 的联合左乘表 \(\Lambda_{c_0}\)，它是 \(g=a'a^{-1}\) 的整对推前，质量至多一。记
\[
 S_g q=(c_0,ga,\omega),\qquad
 E(g)=2\sum_{\ell}\sum_{e=ij\ {\rm in}\ \ell}
                |g_i^{-1}V_e g_j-V_e|^2 .                        \tag{HG1}
\]
四元数用欧氏模，故系数 2 把平方换为 BRC 的 Frobenius 平方。只涉及正边各一次。附加的 \(\beta E\) 掩膜也不被上端点规改变。

**有界正热窗。** 对任意两窗内的单位列 \(u,v\)，不仅有大位移的删除界，还有
\[
 \boxed{\displaystyle
   \int |u(q)v(S_gq)|\, e^{\eta\beta E(g)}\,dq\,d\Lambda_{c_0}(g)
       \le C,\qquad
   \|\Pi_1K_{\{\beta E\ge R\}}\Pi_2\|\le C e^{-\eta R}.}         \tag{HG2}
\]
\(C,\eta>0\) 与选表、掩膜、格距、\(R>0\) 无关，可依赖固定菜单与余量。\(dq\) 为整墙概率 Haar。取模后的热列仍点规不变，故左式也可在原配对测度上直接读。此结论无须短带条件，原周长可奇可偶。

**返回原列。** 现另要求改动及控制都在一条宽度严格小于 \(s\) 且有固定余量的时间带中，按 SKT 计相接边界。令 \(\sigma\) 按 SKT7 给各层选最小距离的共同中心号，负号数取奇偶，平局预定。用 [BRC45](math_tools/handoffs/2026-12-15/physical-brace263/README.md) 的门槛 \(\beta E\le c_p\beta^{2/3}\)，其 \(2\lceil\beta^{1/3}\rceil+8\) 格分离条件在这里成立。门槛外由 HG2 删除。也可用 [RMP16](math_tools/handoffs/2026-12-15/physical-ramp262/README.md) 的 \(\beta^{1/3}\) 门槛，见 FJ §5。于是同一裸格有一对非负原场词 \(G_\pm\)，\(G_++G_-\le1\)，占用 \(o(k)\) 格横宽，满足
\[
      \|\Pi_1 (K-V_{G_+}-V_{G_-}\tau)\Pi_2\|=o_*(1),              \tag{HG3}
\]
其中 \(V_G\) 是 SKT2 的实际开核，\(\tau\) 翻转整层中心。原词在同一正窗上仍是原词。

在 \(s=4\) 沿 [LFD1–3](math_tools/handoffs/2026-12-15/physical-latticefold257/README.md)、[ROT1](math_tools/handoffs/2026-12-15/physical-rotor260/README.md) 的非负近首列及**完整**原列组 \(C\) 上，要求 [SKT §1、§7](math_tools/handoffs/2026-12-15/physical-socket261/README.md) 的带内原记录 TV 等同和原列传递。取共同子列后有
\[
       R_C(K)=A_C I+B_C\tau,\qquad A_C,B_C\ge0,\quad A_C+B_C\le1.
                                                                    \tag{HG4}
\]
原配对上按 \(\sigma\) 分开再取正负差区域，得到 SKT28 的整对测度结论。证明在同一批掩膜上一致，允许依格变动。没有设 \(A_C+B_C=1\)。特别，HG4 并未排除同一组内有多条不相接的中心轨道。

## 2　为何能允许协变轴

1. [U2–5、SC1–2](math_tools/handoffs/2026-12-15/physical-hinge284/Cut.md) 在普通正方截面沿两条对角线切开。第一刀保留远口半移，直到 Cauchy 取范数。第二刀在去缝后的斜圆作。所得四向使用完全相同的下端和私币，同时转四根离面键保留 \(xt\) 面。故下端任意后选的四面定向虚部和有指数尾。
2. [FA3–4](math_tools/handoffs/2026-12-15/physical-hinge284/Fixed.md) 在一条选中边周围读八个下端点和一根上端键的平稳性。若实部不大于 \(1/200\)，四向各自的 28 张面需付 \(>3/2\)，共 112 张无重。只有这一支需枚举 \(O(k^2)\) 个位置。[DX6](math_tools/handoffs/2026-12-15/physical-defect159/README.md) 只沿无缝的 \(y,z\) 轴减权。按 [FJ4–5](math_tools/handoffs/2026-12-15/physical-hinge284/Batch.md) 从位移权重抽出彼此互隔的一批即可得整份指数尾。
3. 上一步后，转动前后的两个加权实部都足够大。在比较的**两个密度下反向旋转上端**，导数之差只剩 \(+t\) 那一层，二阶导保留同面交叉。见 [FA6–9](math_tools/handoffs/2026-12-15/physical-hinge284/Fixed.md)。这一对转动不需要下端的轴相互独立。
4. [FJ6–9](math_tools/handoffs/2026-12-15/physical-hinge284/Batch.md) 把每个配对的费用盖到源、目标至少一端。两端分别换元，分别由普通热圆支配。多层用 [SC5](math_tools/handoffs/2026-12-15/physical-hinge284/Cut.md) 的整段平方密度，先在乘积参考律上给全批下端，再逐段支付。不能把物理上相接的记录当作独立。

## 3　额外允许近处信息

控制 \(c\) 还可有近处未动键，须满足 SKT6 上端点规条件。相对 \(c_0\)，若实际表值 \(g\) 能伴随一个近似 \(h\)，使
\[
             I(h;c\mid c_0)+\beta E_{\mathbb P}Q(g,h)
                         =o_*(\beta^{2/3}),                      \tag{HG5}
\]
则 HG3–4 不变。信息是在**原普通圆**按补足后的实际表计算，\(Q\) 是 [HC1](math_tools/handoffs/2026-12-15/physical-hinge284/Selector.md) 的逐边差。例子有只依赖近处 \(o(\beta^{2/3})\) 个二进制读数的表，同时允许任意下端和远段。也可放宽到 HC8 或 HC9 的概率条件。此时 HG2 的裸指数界换成 [HC7a 或 HC10](math_tools/handoffs/2026-12-15/physical-hinge284/Selector.md) 的带费用指数界。没有把任意额外控制免费加入 HG2。

**本轮削去的分支。** 在这些控制下，任何异轨道正元都不可能由层转动的大位移部分造成，小位移部分由原词排除。仍须寻找能连接异轨道的实际正操作，或直接用原作用定量排除这些轨道。本文没有证明无界 S1 支失效，没有导出 \(Y e_*\ge32\) 或指定相正隙。
