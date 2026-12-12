# 大热窗可取 η 小于二

采用 [WILSON](../grid-innovation/WILSON.md) 的原四维各向同性 Wilson 律，周期 \(L\) 偶，\(\beta\asymp\log L\)，先固定物理周期。群为固定紧连通矩阵群，定义作用的酉表示忠实，度量、\(g=\dim G\) 与 [SHELL](../bulk-soft59/SHELL.md) 相同。用 [PRODUCT (9)](../strip-tilt59/PRODUCT.md) 的真实长矩形矩界。以下 \(R\) 为格步半径，\(a\) 专指局部边距阈值，不是物理格距。

## 1　结论

对每个固定 \(0<\alpha<1/2\)，\(R=\lfloor\beta^\alpha\rfloor\)。给定任意固定 \(\epsilon>0\)，在任一固定倍 \(R\) 的立方盒中，以 \(1-O_P(\beta^{-P})\) 的概率，存在顶点框架使变换后的**全部**盒内边距离单位元不超过 \(\beta^{-1/2+\epsilon}\)。这里 \(P>0\) 任意固定，常数可依 \(P\)。不在所有平移盒同时要求该事件。

对原面 \(p\)，记 \(F_p^{\rm raw}=\Pi(U_p-I)\)。以 \(\mathcal E_p\) 表示盒半宽 \(\lceil\sqrt\beta\rceil\) 外的信息，即所有非两端都在此盒的原边。对任意固定 \(1\le m<\infty,\ \epsilon>0\)，有
\[
 \boxed{\ 
  \left\|E[\beta F_p^{\rm raw}\otimes F_p^{\rm raw}\mid\mathcal E_p]
                                             -\tfrac12 I_g\right\|_m
   +\left\|E[\beta s(U_p)\mid\mathcal E_p]-g/4\right\|_m
                   \le C_{m,G,\epsilon}\beta^{-1+\epsilon}.
       \ }                                                         \tag{183}
\]
若群半单，对每个固定有限组表示，
\[
  \left\|E[\chi_\pi(U_p)\mid\mathcal E_p]-E\chi_\pi(U_p)\right\|_m
                      \le C_{m,G,\pi,\epsilon}\beta^{-2+\epsilon}.  \tag{184}
\]
于是对所选原边子图，顶点数 \(N\ge L^{\epsilon_0}\)（固定 \(\epsilon_0>0\)），每条所选原边另加独立时间 \(t\) 的群热核，生成元 \(\Delta/2\)。记 \(c\) 为第一正 Casimir。对任意固定 \(0\le\eta<2\)，
\[
  \boxed{\quad N e^{-4ct}\le\beta^{2+\eta}\quad\Longrightarrow\quad
        \sup_{\substack{EF=0,\ |F|\le1\\F\ {\rm 规范不变}}}
                         E|E[F\mid Y_t]|^2=o(1).\quad}              \tag{185}
\]
作用上端与局部框架结论在无单性假设下成立。(184) 使用半单性以消去特征标的一阶项。所有结论均为原律下绝对值或矩估计，不要求任意给定的外壳一致典型。

## 2　尺度归纳的初始框架

记 \(u\lesssim_{\rm sub} v\) 表对任意 \(\delta>0\) 均有 \(u\le C_\delta\beta^\delta v\)，允许常数依其他已固定参数。称一个事件有高概率当其补集对每个固定 \(P>0\) 都为 \(O_P(\beta^{-P})\)。在高概率事件之外，乘任意固定幂的确定上界仍可在每个固定矩阶吸收。所有盒边长至多 \(\beta\) 固定幂，在充分大的周期内均无重叠绕圈。

以第 1 节的框架存在性为命题 \(\mathcal P(\alpha)\)，包括任意所需固定盒倍数和任意给定 \(\epsilon>0\)。\(\mathcal P(0)\) 对固定边长的盒由坐标轴树及矩形矩界直接得到。事实上，任一根树规变换后边对应至多三个带宽一的矩形，采用单条任意高阶矩即可。

若已知 \(\mathcal P(\gamma)\)，取
\[
  0\le\gamma<\alpha<1/2,\qquad
        \alpha-\gamma<s,\qquad \alpha+2s<1/2,\qquad
        r=\max(2,\lfloor\beta^\gamma\rfloor),\quad
        a=\beta^{-1/2+s}.                                         \tag{186}
\]
要证 \(\mathcal P(\alpha)\)。任一目标 \(\alpha<1/2\) 可用有限个这样的步长到达，例如把区间 \([0,\alpha]\) 切成小于 \((1/2-\alpha)/4\) 的等长段，并取 \(s=(1/2-\alpha)/3\)。取固定 \(J\) 足够大使 \(R(aR)^J\le1\)，因 \(aR\) 为固定负幂。把目标盒扩大到半宽 \(C_J R\) 得 \(D\)，使每条目标边都可在 \(D\) 内用 [CUTOFF](CUTOFF.md) 的积分方向及其全部邻面。扩大的倍数可另依目标盒的固定倍数。

对任意小的固定 \(0<\delta<s-\alpha+\gamma\)，用 [GAUGE §3](GAUGE.md) 的覆盖。该有限族小盒总数至多为 \(\beta\) 的固定幂，用 \(\mathcal P(\gamma)\) 逐盒取高概率事件并求交，故所有小盒均有 \(a_r=\beta^{-1/2+\delta}\) 的初值。对整个 \(D\) 的坐标轴树，从任一正轴段起点沿该段至终点的变换后路径积，可通过把该段移过至多三个后续坐标段化为至多三个共轭矩形的乘积。负轴段可反读。由 [PRODUCT (9)](../strip-tilt59/PRODUCT.md)，对每个固定 \(l\)，其距一的 \(l\) 范数至多 \(C_l R/\sqrt\beta\)。确定轴段的总数为 \(O_J(R^5)\)，用任意固定高阶矩和并集上界，(168) 对
\[
                         \sigma_0=C_J R\beta^{-1/2+\delta}
\]
有高概率成立。这里不要求轴段或小盒之间独立。

由 (169) 得 \(a_0\le C_J\beta^{-1/2+\delta}R/r\)，因 (186) 有 \(C a_0\log(2R)<a/2\)，且 \(R^2a^2=o(\sigma_0)\)。由 (163)、(167)、(170)，在这一高概率事件上 \(U|_D\in\Omega_a\)，\(\tau=1\)，对任一锚点的 Coulomb 框架，所有轴段有
\[
                \left|\sum_{\gamma'} A_e\right|
                       \le C_J\log(2R)\, R\beta^{-1/2+\delta}.       \tag{187}
\]
不同锚点仅整体共轭，故该好事件不依赖所求的目标边。未将 \(a_0\) 的尺度损失带入 (187)。

## 3　原力分部积分恢复目标精度

固定目标边和颜色，按其起点 \(z\) 锚定 \(W_z=I\)。取 [CUTOFF (171)](CUTOFF.md) 的 \(t=2\) 方向（这里的 2 是势核的幂）。用 \(\tau\) 延零，记 \(Z=\tau Y,\ X_0=\tau X\)。由 (176)–(177)、(187) 得每个固定 \(m\) 有
\[
    \|X_0-ZS\|_m\lesssim_{\rm sub}\beta^{-1/2},
       \qquad \|\operatorname{div}Z\|_m\le C_m\sqrt\beta,\qquad
                   \|ZX_0\|_m\le C_m .                            \tag{188}
\]
第一式在好事件上费用至多
\(C_J\log(2R)(a^2 R+\beta^{-1/2+\delta})\)，其中 \(a^2R\le\beta^{-1/2}\) 由 (186)；\(\delta\) 可任意缩小，\(X_0,Z\) 由内在选择给出，均不依赖此 \(\delta\)。另两式用 (179) 的 \(a R^2\le\sqrt\beta\) 和 \(YX\) 上端。截断导数只在坏事件上，至多为 \(\beta\) 的固定幂，由 (167) 吸收。其余量同理，只用盒内和接触面数，不付原周期体积。

对偶数 \(m\ge2\)，在原 Wilson 律对 \(X_0^{m-1}\) 用方向 \(Z\) 分部积分，得到
\[
 \begin{split}
   \beta E X_0^m
    &= \beta E[(X_0-ZS)X_0^{m-1}]
             +E[(\operatorname{div} Z) X_0^{m-1}]
             +(m-1)E[(ZX_0)X_0^{m-2}].
 \end{split}
\]
Hölder 和 (188) 给
\[
                            \|X_0\|_m\lesssim_{\rm sub}\beta^{-1/2}. \tag{189}
\]
若 \(\|X_0\|_m\ne0\)，直接除以 \(\beta\|X_0\|_m^{m-2}\) 解二次不等式即可。用更高偶数阶也涵盖任意固定 \(m\ge1\)。

在 \(\tau=1\) 的事件，\(|V_e-I|\le C|\Pi(V_e-I)|\) 由单位元处坐标的局部可逆性成立。各边为求矩选了不同锚点，\(|V_e-I|\) 与 Lie 投影的模均不随锚点改变。对每边在有限颜色基上使用 (189) 并对目标盒 \(O(R^4)\) 条边用任意高阶矩及并集上界，得到对任意固定 \(\epsilon>0\)，以高概率同一框架全部目标边满足 \(\max |V_e-I|\le\beta^{-1/2+\epsilon}\)。这就闭合了 \(\mathcal P(\alpha)\)。

## 4　中心面的真条件平方

取固定 \(1/4<\alpha<1/2\) 和 \(0<s<(1/2-\alpha)/2\)，仍置 \(R=\lfloor\beta^\alpha\rfloor,\ a=\beta^{-1/2+s}\)。取 \(R(aR)^J\le1\) 所需的固定 \(J\)。对以原面 \(p\) 为中心的扩大盒 \(D\)，\(\mathcal P(\alpha)\) 在 \(\epsilon=s/2\) 下给高概率初值。用 (163) 得高概率 \(U|_D\in\Omega_a,\ \tau=1\)。此处不再需要初值的路径对齐。

在 [CUTOFF (171)](CUTOFF.md) 取 \(t=3\) 方向，锚在 \(p\) 的起点，写 \(F=\langle T,F_p^{\rm raw}\rangle\)。取 \(Z=\tau Y\)，且 \(J_Z=ZS-\beta^{-1}\operatorname{div}Z\)。这一方向及全部接触面严格在 \(D\) 内。固定倍 \(R\) 最终小于 \(\sqrt\beta\)，故 \(Z\) 只改变 \(\mathcal E_p\) 未固定的边。对每一固定矩阶，由 (178)–(179)、(182)、[PROJECTION (161)](PROJECTION.md) 得
\[
 \begin{split}
   \|\sqrt\beta(F-J_Z)\|_m
       &\le C_m\left(\sqrt\beta\,a/R+\sqrt\beta\,a^2\ell
                                         +aR/\sqrt\beta\right)+O(\beta^{-3}),\\
   \|2ZF-\mathcal H_Z-\tfrac12\|_m
       &\le C_m(R^{-4}+a^2\ell+aR^{-3})+O(\beta^{-3}),\\
   \|\mathcal T_Z\|_m&\le C_m\ell .
 \end{split}                                                       \tag{190}
\]
在好集外，导数多付的固定幂按高概率吸收，\(O(\beta^{-3})\) 只是任取的示例精度。式 (160) 相对原盒外信息成立。由条件 Jensen 和 (190)，
\[
       \|E[\beta F^2\mid\mathcal E_p]-1/2\|_m
          \le C_m\left(R^{-4}+a^2\ell+aR^{-3}+\ell/\beta
               +\beta a^2/R^2+\beta a^4\ell^2+a^2R^2/\beta\right).
                                                                    \tag{191}
\]
让固定 \(\alpha\) 充分靠近 \(1/2\)，再令固定 \(s>0\) 充分小，右侧可至多为 \(C_{m,\epsilon}\beta^{-1+\epsilon}\)。例如对 \(0<\epsilon<1/2\)，可取 \(\alpha=1/2-\epsilon/8,\ s=\epsilon/32\)。不需让一套常数对 \(\epsilon\downarrow0\) 一致。极化给 (183) 的矩阵项；\(s(U_p)=\tfrac12|F_p^{\rm raw}|^2+O(|I-U_p|^4)\) 以及单面矩给其标量项。

## 5　特征标与大热窗

对 \(\mathcal E_p\)，内部原顶点 \(p\) 的独立规范旋转保持全部外部边、条件原律及 Haar 权。故 \(E[F_p^{\rm raw}\mid\mathcal E_p]\) 是 Lie 代数的伴随不变向量，半单情形精确为零。三阶对称张量可能有不变量，需另作估计。取 \(X=\sqrt\beta F\)，\(D_1=\sqrt\beta(F-J_Z)\)，原条件分部积分给
\[
    E[X^3\mid\mathcal E_p]=E[X^2 D_1+2X(ZF)\mid\mathcal E_p].
\]
[RECTANGLE (130)](../bulk-soft59/RECTANGLE.md) 的逐面证明和 (174) 的修正项给
\(\|ZF-\langle e_pT,dH^0\rangle\|_m\le C_m a+O(\beta^{-3})\)，因额外修正方向在主面各边至多 \(C a\)。单面所有固定矩、(190) 及上面的精确零均值给
\[
          \left\|E[(\sqrt\beta F_p^{\rm raw})^{\otimes3}
                               \mid\mathcal E_p]\right\|_m
                          \lesssim_{\rm sub}\beta^{-1/2}.          \tag{192}
\]
这里按所求精度选择 \(\alpha,s\)，再极化三阶全同颜色方向。

以 \(\Pi(U-I)\) 在单位元附近为坐标，特征标的一阶微分在半单群为零。到三阶的 Taylor 展开在全群有 \(C_\pi|U-I|^4\) 的余项上端。二阶项由 (183) 中心化，三阶项用 (192)，四阶余项用单面矩，得 (184)。实际只需一组固定有限个标签。再在 [WILSON §2–3](../grid-innovation/WILSON.md) 中取 \(\eta<\xi<2\)，(184) 使远壳向量保留事件的补集概率趋零。盒着色数至多 \(C(1+\beta)^2\)，混合项的指数费用至多 \(C e^{-8ct}N(1+\beta)^2=o(1)\) 由 \(N\ge L^{\epsilon_0}\) 得出。按同页真观测分母和总变差比较即得 (185)。

式 (185) 讨论外加热噪声，尚未建立杨–米尔斯的物理时间质量隙。第 2–3 节的局部框架结论只保证格步半径为 \(\beta\) 的小于 \(1/2\) 次固定幂，不能按原周期的全部平移作指数体积的并集估计。
