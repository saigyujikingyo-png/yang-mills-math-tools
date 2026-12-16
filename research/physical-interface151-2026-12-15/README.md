# 第 151 轮　体积一致的延拓、细层消元与同一个粗场上的低谱检验

2026-12-16，式号 IN。先定历史和一组增长的物理盒。引 [DC17–29](math_tools/handoffs/2026-12-15/physical-decimation150/README.md) 的局部解码，给出层数、半径和每边精度。目标是让格室宽在**原物理单位**下趋零，仍能在同一粗场上保存增长中的慢空间。采用基本 \(SU(2)\) 的单连通修补。本稿为待独立审查的纸面推导。

## 1　限定与结论

沿 [原层输入](math_tools/handoffs/2026-12-12/physical-rg83/INPUT.md)、[真实层局部比较](math_tools/handoffs/2026-12-12/physical-axis84/LOCAL.md)、[四轴矩形](math_tools/handoffs/2026-12-12/physical-axis84/RECTANGLE.md)、[A24](math_tools/handoffs/2026-12-15/physical-action117/README.md) 和 [MS §4–7](math_tools/handoffs/2026-12-15/physical-multiscale149/README.md) 的同一普通历史。完整 Gauss 热表，共同四体积减法，原指定相条件。层 \(N\) 的原格距 \(1/d_N\)，原参考方体边长 \(R\)，\(R\) 的取值仍按历史。用原裸参数，在 \(16u\) 四维方形普通圆上工作，\(u=u_n=2^nu_0\)，\(u_0\) 取 \(4/d_v\) 的正整倍数。固定有限个 \(n\) 的几何，先取原格细化、扩原参考盒及共同提取，最后送 \(n\) 增长。后面所有候选整数层、颜色、位数在每个固定 \(n\) 暂先选定，估计对充分晚外盒、再充分细原格成立。\(X\) 为 [普通 S1](math_tools/handoffs/2026-12-15/physical-spectra116/RECORDS.md) 标准几何的 \(K_n(1)^2/K_n(2)\)。沿 S1 的无界子列，\(X\to\infty,\ X=O(1+\log u)\)。必要的宏观假设在第 2 节单列。只用真实整数转移步的核。

记 \(b_j=\bar\beta+c_G\log d_j\) 为 RG 的预定时钟，\(L_j=d_{j+1}/d_j\)。\(b_j\) 不再是立方压力或裸格的步数，\(b=b_j\) 时指这一层的参数。 [原尺度](math_tools/handoffs/2026-12-12/physical-rg83/THEOREM.md) 和[递推](math_tools/handoffs/2026-12-12/physical-axis84/RECURSION.md) 给出
\[
 L_j\ge3,\quad L_j\to\infty,\quad L_j\le \log b_j
 \ \text{在充分晚时成立},\qquad b_j\le C(1+j)^2.
                                                               \tag{IN1}
\]
为避免小量的迭代对数，令 \(t=\log(2+u), y=\log(2+t)\)。先取以下显式层号
\[
 b_*=\exp\{\exp(2\sqrt{\log(2+y)})\},\qquad
             m=\min\{j:b_j\ge b_*\}.                             \tag{IN2}
\]
\(b_m\sim b_*,\ y^A=o(b_*)\) 对每个固定 \(A\) 成立，同时 \(b_* =t^{o(1)}\)。使用如此大的起始常数是为了以一个估计覆盖多种错误。记
\[
 \lambda_j=d_{\lfloor j/2\rfloor}^{-1},\quad
 r_j=\begin{cases}\lambda_j/20& j\ {\rm 偶},\\
                   \lambda_j/20000& j\ {\rm 奇},\end{cases}
 \qquad \rho_j=r_j/100 .                                         \tag{IN3}
\]
取 \(0<\theta<1\)，物理网长可用任意
\[
    \lambda_m^{(1-\theta)/7}\le D\le u/C,\qquad
                 16u/D,\ Dd_N\in\mathbb N .                      \tag{IN4}
\]
例如 \(\ell=\lfloor (1-\theta)\log_2(1/\lambda_m)/7\rfloor\)，将一个固定可对齐长度按 \(2^\ell\) 等分后可取相容的近邻网格。下文说明不依赖裸格含 \(2^\ell\) 的因子。MS36 中的好号记 \(i\)。

**结论。** 只给第 \(m\) 层距物理墙网至多 \(\rho_m\) 的粗边，逐边分箱为 \(T\)，有
\[
 \boxed{\quad \log |\mathcal T|\le
       C\frac{u^4}{D}\exp[C b_m],\qquad
   E\,{\rm Var}(A_i\mid T)\le C X^{-2}(D/u)^2+
                         O\big(\lambda_m^{1-o(1)}/D\big).\quad}    \tag{IN5}
\]
第一式为位长量级（换底仅常数），第二式还要配合联合读数估计。这里有个问题需要**保留**。即使 \(\lambda_m\) 比任意负幂的 \(\log u\) 小，仍大于 \(u^{-\epsilon}\) 对任意固定 \(\epsilon>0\)。故第二项不能吸入第一项，也不能把第 150 轮的 DC27 写成在 IN4 的整个范围成立。下文用同一批种子的解码比较，在好表内避开第二项。

**保留小尺度谱窗的办法。** 可以对 \(T\) 只撤去一个小事件，所有颜色共享这一个事件。记 \(p\) 为底表真律。每次指定一批分离的格室，精确按 \(p\) 给余下表的条件律更新该批。各批按给定固定费率叠加，费率和为常数，整色更新是主要例子。存在 \(\Omega\) 使
\[
 \boxed{\begin{split}
 p(\Omega^c)&\le C\lambda_m^{1-o(1)}/D,\\
 {\rm rank}\,{\bf1}_{[0,\,C(D/u)^2/X]}(H^\Omega)&\ge cX .
 \end{split}}                                                     \tag{IN6}
\]
这里 \(H^\Omega\) 用前述原热浴，每一次提议若出界便原地停留，平衡律取 \(p\) 在 \(\Omega\) 上的归一限制。整色的各批中，室半径是 \(O(D)\)，分离度取 DC23 所需的固定倍数。证明会给一份完全不作删除的**有限时间**后果。第 4 节还允许在剩余纤维中重新归一取样，须直接控制两个端点的边缘。切去一条很窄的过渡带可以改变谱隙，故 IN6 本身不能用作无删表结论。

## 2　四轴延拓的费用，保留带真空的抵消

先独立给出 S1 下改进的 A24。此节不涉及表的精度。取各边为 \(u\) 的固定正倍数，均按第 1 节对齐。令 \(P_N(\mathbf t)\) 为原格上对数配分除物理四体积，再减去原格四轴热力学密度。无穷端是同参单调极限。以 \(S(t;\mathbf Y)\) 记真空归零的对数迹，\(\mathbf Y\) 为横三轴。采用 [P1–P2](math_tools/handoffs/2026-12-12/physical-thermal85/PRESSURE.md) 及 [第 107 轮 (3)](math_tools/handoffs/2026-12-14/physical-mark107/README.md)。对固定的倍数有
\[
 \begin{split}
  &P_N(\infty,u\mathbf y)\le C u^{-4},\\
  &S(ut;u\mathbf y)-S(2ut;u\mathbf y)\le C,\qquad
  S(ut/2;u\mathbf y)-S(ut;u\mathbf y)\le C.                         \tag{IN7}
 \end{split}
\]
这些是在所述先后限序下，对每个固定 \(n\) 和相同的有限组形状传回的上端，允许加一单位常数。第一行用 \(a_n(\mathbf y)=O(1)\)，后两项用共同 \(Z_n=h_n+O(1)\)、\(a_n=O(1)\) 及真热迹至少一，\(X\) 有界时也成立。还可让**已有一根横轴为 \(R\)**，此时
\[
            {S(t';\mathbf Y)\over t'\prod Y_i}
                    \le P_N(t',\mathbf Y)\le C u^{-4}
             \quad(t'\ge c u,\quad \min_i Y_i\ge c u)              \tag{IN8}
\]
在原外盒充分大时成立。先用压强单调把除那根 \(R\) 之外的三轴减到固定的较短对齐倍数 \(c'u\)。再用该长轴的
\(P_N(R,c'u,c'u,c'u)-P_N(\infty,c'u,c'u,c'u)\le C/R\)，这是 Q1 的热熵积分（或 \(S\le H\)）且 \(C\) 与该裸格无关。对固定 \(u\)，\(R\) 可先要求大于 \(C u^4\)。不需要第 107 轮的常数对无界长宽比一致。

第一轴用 [B1](math_tools/handoffs/2026-12-12/physical-axis84/BRIDGE.md) 的中间式。第一轴长记作 \(s\)，保持 \(R\ge s\)，凸性给
\[
 H_s-S(s)=-s S'(s)\le 2[S(s/2)-S(s)],\quad
 D(\nu_1\Vert P_R)\le S(R)-S(s)+(R/s-1)[H_s-S(s)] .
                                                                    \tag{IN9}
\]
此处 \(P_R\) 是第一轴换成 \(R\) 后的原概率律，导数按同一原格的**标量正谱**实幂取，不把实幂当作有正核的额外传播。第一项非正。由 IN7，除以当前四体积得到 \(O(u^{-4})\)。其余三轴用 [Q3](math_tools/handoffs/2026-12-12/physical-axis84/RECTANGLE.md)，每次按 IN8 给新增密度 \(O(u^{-4})\)，旧密度至多乘二。保留每步尚未延拓轴的平移反射平均。故在原 \(R^4\) 上能同时实现各个边长 \(\lambda_j\) 对齐四维小块的目标边缘，且
\[
                 D_\nu/R^4\le C/u^4.                              \tag{IN10}
\]
适用于每个 \(j>m\) 并容许延拓律随 \(j\) 变。\(s/\lambda_j\) 是四的倍数，\(R/\lambda_j\) 亦然。第一步 B1 还可以直接用 Q3 证明中取差的三项，必须保留同空间的负项。若只用 [A24](math_tools/handoffs/2026-12-15/physical-action117/README.md) 原上端，以下 IN5–6 仍成立，因为多付的 \(S_{n-5}=O(\log(2+n))\) 可吸入 \(\lambda_m^{-o(1)}\)。

## 3　将起始层下移

### 3.1　两个不同的尺度参数

以下用 \(x=b+t\)，\(b=b_j\)，\(j>m\)。\(x\) 只进入**辅助**截断和计数，不改真实层上的耦合、原旗阈值、预测器、噪声和粗化核。原外盒 \(R\) 可远大于 \(e^x\)，下文的 \(n_j=R d_j\) 不能以 \(e^{Cx}\) 代替。需要这一点是因为单独把 [LOCAL](math_tools/handoffs/2026-12-12/physical-axis84/LOCAL.md) 的 \(x=b+\log(2R)\) 改成 \(b+t\) 后，其原有的全盒绝对误差证明不适用。

按 IN1–3 有以下一致关系，\(a\) 为任意预先固定的实常数，\(M_b=\exp[(\log\log b)^2]\)。
\[
  \log x=o(M_b),\quad
  \log x=o(\log d_{\lfloor j/2\rfloor}),\quad
  x^a/d_{j-1}=o(r_j),\qquad
  \sum_{j>m}(1+C)^{j-m} x^a\lambda_j
                  \le\lambda_m^{1-o(1)} .                          \tag{IN11}
\]
第一式用 \(\log x\le \log 2+\log b+y\)，\(M_b\ge(2+y)^4\)。其余各式用 \(m\ge c\sqrt{b_*}\gg y^a\)、\(\log b_j\le C\log(2+j)\)、\(\log d_{\lfloor j/2\rfloor}\ge c j\) 及从 \(j/2\) 起的每步倍率趋于无穷。最后一和可每两项合并，用尾段最小倍率大于 \(2(1+C)^2\) 的几何级数乘多项式，损失至多 \(C_a(1+m+t)^{C_a}\)，对数为 \(o(\log(1/\lambda_m))\)。这不用假设后半程和前半程的总倍率只差固定因子。

### 3.2　保留有符号密度时的局部比较

下面细核用 IN11 代替 [INPUT](math_tools/handoffs/2026-12-12/physical-rg83/INPUT.md) 中特定粗细比例的地方。只用单连通 \(SU(2)\) 支路。其余真层输入不改。令 \(\nu_*\) 为 IN10 的延拓律经真实核送到第 \(j\) 步的联合律。需要在每个 \(R\) 上得到
\[
       \sum_i I_{\nu_*}(B_i:Y_i\mid C_i)
               \le C x^a D_\nu+C R^4 e^{-c x^2}.                 \tag{IN12}
\]
这里 \(B_i\) 为分离的中心组，\(C_i\) 为 DC17 的钉值，\(Y_i\) 为 Q8 的外壳。同一中心周围只取本地钉值，米字角或不连续的同层已读集合均允许。这里只要求 Q8 的几何。\(a,c\) 为固定常数。证明中大整数取上整。

* **稀疏。** [P14–17](math_tools/handoffs/2026-12-12/physical-rg83/CELLS.md) 的指定 \(l\) 个坏胞同时出现上端 \(e^{-M_b l}\) 与 \(x\) 无关。按 LOCAL 的定义取坏胞图半径 \(D_0=x^{120}\)，最小大支点数 \(Q=x^2\)。\(M_{\rm all}\) 是不交的连通点集族的最大总大小，各集有至少 \(Q\) 点并至少半数坏。用 [AREA §2](math_tools/handoffs/2026-12-12/physical-axis84/AREA.md) 先对不交族求和，再放宽到全部集合的乘积。生成树往返对大小 \(l\) 仅给 \(\exp(O(l\log x))\)，由 IN11 压住。故
\[
 \log E_{\rm 原}\exp M_{\rm all}
      \le C n_j^4\sum_{l\ge Q}\exp(-M_b l/4)
      \le C R^4 e^{-c x^2},\qquad
 E_{\nu_*}M_{\rm all}\le D_\nu+C R^4e^{-c x^2}.                    \tag{IN13}
\]
对任意区域 \(J\) 可把极大值限制在 \(J\) 内，区域间不交时这些极大值之和不超原总量。

* **修补。** 用 [SPARSE §1–2](math_tools/handoffs/2026-12-12/physical-axis84/SPARSE.md) 的任意形状边界修补。令 \(r=b^{-1/2}M_b^{7/10},\ k=\lceil r^{-1/2}\rceil\)，实际旗阈 \(b^{-1/2}M_b\)。超 \(C_0 r\) 面起点的连接半径 \(D_1=x^{60}\)，微分支点数 \(<Q_1=x^3\)，短标签直径 \(\le R_g=x^{35}\)。\(k\) 及局部平坦化费用只用 \(b\)，故 \(Ck\ll D_1\)，且 \(Cr\) 严格小于原旗阈。把全部大支修掉，所改边数至多 \(Ck^4(L_{j-1}+1)^4\sum Z_z\)，\(Z_z\) 为大小至少 \(Q\) 的坏胞分支指示，因为 \(Q_1/[C(L_{j-1}+1)^4]>Q\)。修补不动小支所涉局部读数。按 [P11](math_tools/handoffs/2026-12-12/physical-rg83/GAS.md) 每改一条边对数代价 \(\le C b^3\)。对单个小支用同法，只比保留它和全修掉的两场，支持点数 \(<Q_1\)，故本支气体下端 \(e^{-x^{10}}\)。无其它旗后所有非零强制标签均须命中本支真实库存。用 P9 去掉其中含长标签的项，其总绝对值至多
\(\exp(w C Q_1)w C Q_1\exp[-s_0 R_g/(2B+1)]\)，其中 \(B=\lceil(\log b)^2\rceil,\ w\le1,\ s_0>0\)。这严格小于前述下端一半。所以小支真实短和 \(g_i\ge e^{-x^{10}}/2\)。没有给每个带符号项本身加正性条件。

* **费用可按站点相加。** 用 AREA §1 的聚合物证明，把 \(b^{35}, b^{60}, b^{65}\) 分别改作 \(x^{35},x^{60},x^{65}\)。具体说，长标签 \(\alpha\) 的支集由 \(m_\alpha\) 个 \(B\) 球连通覆盖，只触及至多 \(1+C(B+1)m_\alpha/D_1\) 个微支的 \(2R_g\) 邻域。每个被触及支的短和比绝对值上界可取 \(e^{3x^{10}}\)，总对数可从 \(s_0m_\alpha/4\) 支付。令 \(v_\alpha=k_\alpha\exp(3s_0m_\alpha/4)\)，\(k_\alpha\) 为原绝对预算。相邻的长标签有相交支集或共同触及支，故其支集触及对方的 \(C x^{65}\) 邻域。按 P9 剩余的覆盖指数能给
\[
   \sum_{\alpha'\sim\alpha}v_{\alpha'}\le e^{-x^6}m_\alpha,\qquad
   \sum_\alpha v_\alpha\le n_j^4 e^{-x^6}.                          \tag{IN14}
\]
这里仅丢 \(x^a\) 因子，已被 \(R_g/(2B+1)\) 吸收。于是 AREA 的树归纳和逐聚合物移除适用，取真实总和的对数误差 \(\le C n_j^4e^{-x^5}\)。所有相邻支集跨越周期的距离用圆距。小支直径 \(O(x^{63})\) 在粗胞尺度和裸周期内均满足所需余量。

* **本地密度。** 原作用的路径和正则项截断到 \(R_a=x^5\)。由 P12 的第一项误差 \(\le C n_j^4 b^3\exp[-c x^5/(1+\sigma_j^{-1}+B)]\)，吸入 \(C R^4e^{-c x^2}\)。用上述 \(g_i\) 的乘积及 \(\exp(-x^{a_0}\sum Z_z)\) 构造 LOCAL 的未归一正密度 \(q\)，使
\[
 -\varepsilon\le \log(dP_*/dq)\le
       \varepsilon+2x^{a_0}\sum Z_z,\qquad \varepsilon=C R^4e^{-c x^2}.
                                                                    \tag{IN15}
\]
\(P_*\) 是原参考方体的第 \(j\) 步联合律，含起点种子。每个强制组的非平凡项仅在坏胞 \(O(x^{70})\) 邻域内。给定各中心组外 \(H=x^{280}\) 个粗胞单位以外并钉全 \(X_{j-1}\)，\(q\) 的各内部为条件乘积；每个内部记录邻域还扩大 \(x^{135}\) 即可，彼此不交。按 LOCAL L3，各内部条件散度之和至多
\[
       C x^{a}D_\nu+C R^4 e^{-c x^2}.                             \tag{IN16}
\]
只取一次 IN15 的全盒误差。给定旧胞时将它从内部积分域中剔除，保留共同值。别的块中的已读胞如与本块无关，仍包含在本块外部。

* **条件交换。** [L4](math_tools/handoffs/2026-12-12/physical-axis84/LOCAL.md) 先保两端冻结数据，把自由胞积分后再换内侧冻结数据。半径取 \(x^{90}\) 的坏胞邻域，近远两组均距自由胞以外未控制点足够远。两副本坏胞并集的小支直径 \(\le QD_0\ll H\)，大支的总点数至多两份 \(M_J\) 之和。跨两端且触及近对的局部项按起点支付，总代价 \(\le Cx^a(M_J+M'_J)\)。在远对，真正读自由变量的项由 [P20–23](math_tools/handoffs/2026-12-12/physical-rg83/PIN.md) 控制。截断后的 Hessian 下端一、行和 \(b^3\) 用真实层参数证明，绝对求和沿全部路径，界不随截断长增大。截断损失更小，距离范围至多 \(10R_a\)。给定若干旧胞后取主子阵亦然。指数权的误差 \(b^3(\cosh(10R_a/x^{11})-1)\le1/2\) 在 \(x\ge b\) 下成立。故该处交叉对数价至多 \(C b^6 l_i e^{-D_0/(5x^{11})}\)，\(l_i\) 计各邻域上的变量数。用 \(\sum l_i\le C n_j^4\) 后为 \(O(R^4e^{-c x^2})\)。最后按 LOCAL §4 用两外部的实际条件律取平均，IN13、16 即给 IN12。即使给稀有的旧胞也只在真实平均后使用此结论。

此证明对 \(x\) 只要求上述多项式几何余量和 IN11。特别没有使用 \(\log R\le b^K\)。采用 [SPARSE §1](math_tools/handoffs/2026-12-12/physical-axis84/SPARSE.md) 绕开了非单连通情形所需的跨层拓扑输送，不能据此扩大群假设。

### 3.2　面积和体积同时结算

对 [Q8](math_tools/handoffs/2026-12-12/physical-axis84/RECTANGLE.md) 的壳第一层用 IN12。平移 \(\lambda_j\) 沿每轴重复，共 \((R/\lambda_j)^4\) 份，输入锥和整组钉值均读自相应闭块，加上彼此分离的局部种子。每一份的边缘等于目标，故可除以份数。其余层仍用 Q9–10，先给全上一层再去掉较粗种子，旧胞不删。记 \(\eta_j\) 为 DC17 处同一几何所需上确界，\(z_j=\eta_j/r_j^3\)。按 Q11 的逆序递推，
\[
 \begin{split}
 z_j&\le C\lambda_j\{x^a/u^4+e^{-c x^2}\}
                     + C\sum_{l>j}z_l,\\
              u^4\sum_{j>m} z_j
    &\le C\sum_{j>m}(1+C)^{j-m}\lambda_j x^a
                          \le\lambda_m^{1-o(1)} .                   \tag{IN17}
 \end{split}
\]
在最后一行用 \(u^4 e^{-cx^2}\le1\) 对所有 \(j>m\) 同时成立。不能对每个小盒另收一次全盒的相对熵，也不能把左边的 \(\eta_j\) 换成给定异常钉值后的上确界。

令 \(\zeta=u^{-5}\) 为三球箱的弦径上限。用 DC19–22 的独立种子解码器，\(\mathcal A\le C u^4/D\)。以 \(P\) 记真联合 \((T,U)\) 的律，\(\widehat P\) 记先按真边缘 \(p\) 取 \(T\)，再以独立种子 \(S\sim\sigma\) 经有限范围解码 \(G(T,S)\) 所得的联合律。则
\[
 \begin{split}
 {\rm KL}(P\Vert\widehat P)&\le \mathcal D,\qquad
 \mathcal D=C\left\{ {u^4\over D}\sum_{j>m}z_j+
 {u^4\over D}\rho_m d_m^4(1+b_{m+1})\zeta^2\right\}
                \le {\lambda_m^{1-o(1)}\over D}.                  \tag{IN18}
 \end{split}
\]
因为 \(d_m=\exp[O(b_m)]=u^{o(1)}\)，第二项在任意 IN4 下都更小。代入 DC22 的位数和 DC23–26 的条件方差即为 IN5。每个固定的 \(D\) 与 \(u\) 只用了有限级的输出。若要求恰好整除，可在 \(h\ge v\) 取最大的 \(h\) 使 \(D=4/d_h\ge\lambda_m^{(1-\theta)/7}\)，使 \(D\le\lambda_m^{(1-\theta)/7-o(1)}\)，并满足 IN4。若不用整除，只需把 \(16u\) 每轴分成 \(\lfloor 16u/D\rfloor\) 个相近裸格步的区间，各长在 \([D/2,2D]\)，DC19 和 DC26 的计数与分离均只改常数。

## 4　沿真实条件核的共同删表

### 4.1　同一个事件，全部试量，全部整色更新

本节只需 MS36、IN18 和 DC26 中的有限传播。用 \(X\) 表示高秩参数，\(a=(A_i)_i\)，\(B=(B_i)_i\) 为 MS36 确定的同批原场函数。\(a\) 的值域逐分量为 \([0,1]\)。仍以 \(p\) 记 \(T\) 的真边缘。设独立解码种子分成 \(c\) 种颜色，同色的各个格室可以同时重抽，且影响只在彼此分离的 \(O(D)\) 盒内。按 DC26，\(c\) 与盒长、层数无关。设
\[
 \begin{split}
  \mathcal G&=\{(t,s): (dP_{\rm ac}/d\widehat P)(t,G(t,s))\ge1/4\},\\
  \kappa&=1/[16(c+2)],\qquad
  \Omega=\{t:\sigma(\mathcal G_t)\ge1-\kappa\}.
 \end{split}                                                       \tag{IN19}
\]
下标 ac 指对 \(\widehat P\) 的绝对连续部分，IN18 确保它就是 \(P\)。由 Hellinger 平方 \(\le\mathcal D\)，
\[
    (p\otimes\sigma)(\mathcal G^c)\le4\mathcal D,\qquad
    p(\Omega^c)\le4\mathcal D/\kappa,\qquad
    {\bf1}_{\mathcal G}\,d(p\otimes\sigma)
              \ \xrightarrow{(t,G)}\ \text{一份被 }4P\text{ 支配的测度}.
                                                                    \tag{IN20}
\]
选择试量 \(a_i^\circ(t)\) 为随机数 \(A_i(G(t,S))\) 在**全部** \(S\) 上的下中位数。令 \(f_i(t)=E_P[A_i\mid T=t]\)。在 \(\Omega\) 上，中位数所在一侧至少有 \(1/2-\kappa\) 的好种子离 \(f_i\) 不更近。故
\[
 \begin{split}
 \int_\Omega|a_i^\circ-f_i|^2\,dp
 &\le {4\over 1/2-\kappa} E_P|A_i-f_i|^2,\\
 \sum_i E_{P|\Omega}|a_i^\circ-B_i|^2
 &\le C\{X^{-1}+X\mathcal D\}=O(X^{-1}).                          \tag{IN21}
 \end{split}
\]
最后一步由 IN4、IN11、\(X=O(\log(2+u))\) 得 \(X^A\mathcal D=o(1)\) 对每个固定 \(A\) 成立。这里第一行没有按异常种子付逐分量的额外常数。

任意耦合 \(T,T'\) 的两个边缘均为 \(p_\Omega=p(\cdot\mid\Omega)\)，且只容许预先指定的一批相隔充分远的盒内的表值不同，半径为 \(R_\nu\in[D,u/C]\)。在给两表之后取独立 \(S,S'\)。先在 \(T\) 处依次替换 \(c\) 个颜色，末步将 \((T,S')\) 改成 \((T',S')\)。对每个分量，两端值一低于等于较小中位数、一高于等于较大中位数（按端点指定方向）的概率至少 \(1/4\)。沿途 \(c+2\) 个点中有坏种子的概率至多 \((c+2)\kappa\)。在剩下的交集上用路径的 Cauchy，随后每一段**只留它两端的好事件**。各个点未筛前的种子在给定两表后都服从 \(\sigma\)。一段中两个原输出在对应放大盒外完全一致，所以同时减去原场给这些盒外的条件均值，按 IN20 及真单面条件乘积得
\[
 \boxed{\quad E|a_i^\circ(T)-a_i^\circ(T')|^2
 \le {C\over X^2}\left[(D/u)^2+\sum_\nu(R_\nu/u)^6\right].\quad} \tag{IN22}
\]
不同分量可以用不同的中位数事件，右边逐分量证明后相加。种子换色的总代价是 \(O((D/u)^2)\)，只换一格时也要保留。所有方向的公式使用同一 \(\Omega\)，同一组试量。

取 \(H^\Omega=\sum_j w_j(I-K_j)\)，\(w_j\ge0\)，各 \(K_j\) 是满足上述支持条件并保持 \(p_\Omega\) 的可逆转移。包括在提议出界时拒绝的原条件重抽、直接在剩余纤维中重新归一的条件重抽，也包括它们的惰性版本。最后两种不需要把小纤维分母拿到期望外。令 \(B_j=\sum_\nu(R_{\nu,j}/u)^6\)，这里下标 \(j\) 标记更新。则
\[
    {\rm rank}\,{\bf1}_{[0,\ C X^{-1}\sum_j w_j((D/u)^2+B_j)]}
           (H^\Omega)\ge c_1 X.                                   \tag{IN23}
\]
证明是将 \(a_i^\circ\) 在真联合条件空间内投到这个窗，窗外平方和由 IN22 除以窗宽，取 \(C\) 够大后小于固定正数。由 IN21，可换成 \(B_i\)。\(\sum E B_i^2\ge c_2>0\)，每点重数有固定上端，故删表损失至多 \(O(\mathcal D)\)，且 \(B_i\) 的综合算子范数平方仍至多 \(C'/X\)。此时窗内的维数至少 \(c_1 X\)。总费为零时所有试量都在核上。整色批给 IN6。

### 4.2　单格也付六次幂

更换量词即可避免每步的整色代价。预先固定一张更新**区域**表与费率 \(w_j\)，允许任意有限项，费率和不必为一。定义
\[
          W=\sum_j w_j B_j .
\]
存在另一个公共事件 \(\Omega_0\)，仍有 \(p(\Omega_0^c)\le C\mathcal D\)，使对该表支持的任意可逆核（可以看过 \(\Omega_0\) 再选）都有
\[
 \boxed{\qquad {\rm rank}\,{\bf1}_{[0,C W/X]}(H^{\Omega_0})\ge c_1 X .
                                                                    \qquad} \tag{IN24}
\]
例如每次从全部格室均匀地挑一间重抽，窗宽为 \(C(D/u)^6/X\)，对应 \(O((u/D)^4)\) 步一轮时的 \(C(D/u)^2/X\)。

**证明。** 令 \(\Omega_s=\{t:(t,s)\in\mathcal G\}\)，试量取 \(A_i(G(t,s))\)。对每个预定的区域组 \(j\)，放大各盒以容纳输出变化。设 \(m_{ij}(U_{\rm out})\) 为 \(A_i\) 给定放大盒外的原条件均值，\(m_j=(m_{ij})_i\)。选一个对全部输入定义的版本。由 IN20，有
\[
 \int d\sigma(s)\int_{\Omega_s}\!
 \sum_jw_j\,|a(G(t,s))-m_j(G(t,s)_{\rm out})|^2\,dp(t)
   \le 4\sum_{i,j}w_j E\,{\rm Var}(A_i\mid U_{{\rm out},j})
   \le C W/X .                                                     \tag{IN25}
\]
另有 \(\int p(\Omega_s^c)\,d\sigma\le4\mathcal D\)。在 IN21 的第一行换成固定种子的试量并先对 \(s\) 积分，右端系数只需四。三项分别取平均值的四倍，用并集界同时取到一个 \(s\)，零平均项直接为零。此时在 \(\Omega_s\) 内任一允许的首末表解码后变化均局限于放大盒中，可**先在两端减相同的** \(m_j\)。由两端边缘均为 \(p_{\Omega_s}\)，得到总试量能量界 \(C' W/X\)。IN23 的投影论证给 IN24。此论证不需有限多个更新核同时抽中好种子，整个区域表只选一次种子。

### 4.3　真表不删时的损失

在真边缘 \(p\) 上，直接用 \(A_i(G(\cdot,s)){\bf1}_{\Omega_s}\) 会在跨越删集时多付误差。可以先将 \(a\) 投影到半径 \(\sqrt{D_{\rm sym}}\) 的欧氏闭球（\(D_{\rm sym}\) 为 \(B\) 的重数界），记 \(\widetilde a\)。这是一步全表 1-Lipschitz 变换，保留 \(B\)。由 MS36 与独立条件补全给出的**总**条件方差上界仍成立，距 \(B\) 的总平方误差不增。现直接取 \(E_P(\widetilde a\mid T)\)。对连续实 Hilbert 值使用 DC23 的证明，IN18 的误差只乘球半径平方。故原表上有
\[
 {\rm rank}\,{\bf1}_{[0,\ C(W/X+\mathcal D\sum_j w_j)]}(H)
                     \ge c_3 X.                                   \tag{IN26}
\]
可逆核不限热浴，因为比较时只用共同种子和两端边缘。这个额外项可能主导预期谱窗。

还有有限时间结论。对预定的一串原表正自伴保平衡转移 \(K_j\)，每步只在指定组内改变。给任意时刻 \(T_j\) 附原条件根 \(U_j\)，不限制不同时刻的附根耦合。令 \(Q\) 为总步数。用每步 IN26 证明的试量能量界和 [MS33](math_tools/handoffs/2026-12-15/physical-multiscale149/README.md) 得
\[
 \Pr\{ B(U_0)\ne B(U_Q)\}
      \le C \{ X^{-1}+X^{-1}\textstyle\sum_{j=1}^Q B_j+
                                            (Q+1)\mathcal D\}.     \tag{IN27}
\]
这里只用首末的解码误差，中间不重付 \(X^{-1}\)。若沿途转移仅可逆，谱下端 \(\ge-\xi>-1\)，乘上 \(1/(1-\xi)\) 即可。若首末近独立，左端有固定正下界，因为真 \(B\) 非空概率下端固定，独立非空匹配率 \(O(1/X)\)。因此用整色更新必须至少 \(c\min(X(u/D)^2,1/\mathcal D)\) 步。删表时相应第二项可以免除，但必须在被删域之外重新定义整个过程。

### 4.4　无删除的平衡尺度和一个边界例

可以用较稀疏的表直接作 IN26 的无删表检验。取
\[
 D\asymp u^{2/3}\lambda_m^{(1-\theta)/3},\qquad
 \log|\mathcal T|\le u^{10/3+o(1)} .                              \tag{IN28}
\]
此时 \(X u^2\mathcal D/D^2=o(1)\)，因为 \(X\lambda_m^{\theta-o(1)}=o(1)\)。在全表每轮按固定颜色重抽、费率和为一且覆盖整网的设置，IN26 给宽 \(C u^{-2/3}\lambda_m^{2(1-\theta)/3}/X\) 及秩 \(\gtrsim X\)。网距在物理单位下变大，所以这与 IN6 是两种条件。若坚持 \(D\) 固定，IN27 仍排除在任一固定 \((\log u)^A\) 时间内忘掉所有这些标签。

例子说明为何在一般的端点比较中不能删去 \(\mathcal D\)。令两个公平位不相等的概率为 \(e\in(0,1/2)\)，在两种相等状态、两种不等状态上各均分质量。每步以相同概率选一个位按真条件律重抽。谱为 \(1,1-e,e,0\)，前两个非平凡本征函数是两符号的和与差。取 \(\Omega\) 为相等状态，无论对出界拒绝或直接按 \(\Omega\) 归一，核均为恒等。原过程在 \(\lceil1/e\rceil\) 步后原两符号和的相关系数已经至多 \(e^{-1}\)（此处指 \(\exp(-1)\)）。该例只说明删集质量在谱比较中的角色，不是解码器必须取到 IN18 上端的例子。

## 5　哪些分支受到限制

1. 沿 S1 高秩假设，IN24 排除了在上述物理网距上，删除任一允许小事件后仍只有 \(o(X)\) 个分离格室慢方向的分支。IN26–28 另给真表检验。全部只是必要条件。底表仍来自真实 RG 作用，未得到它的快速忘却上端。IN19 的好种子依赖 Radon–Nikodym 导数，存在性证明未给有限代价的生产采样器。
2. [ME](math_tools/handoffs/2026-12-15/physical-mesh151/README.md) 给裸场上的另一做法。沿对数裸斜率，可把网墙的探测厚度取成固定裸格数。第三室的七种中心号在选择触发项之前支付，之后每条伴随带只需给一个号。[SP](math_tools/handoffs/2026-12-15/physical-split151/README.md) 的开桥筛选保留非零标记的谱权，把它集中在普通圆罕见的端片对上。[TW](math_tools/handoffs/2026-12-15/physical-twist151/README.md) 在同一普通圆上恢复中心号并构造带平方因子的有限矩检验，接既有单尺度 32 的条件接口。三种样本均有各自的分母，未与 IN 中的粗表换律。
3. **物理对照。** \(U(1)\) 和三色 Maxwell 的方盒 \(x=Y\) 自由纵模有 \(YE=2\pi\)，固定 \(Y\) 令 \(x\to\infty\) 后为零。本轮没有从方盒推纵向正下界。能量和秩的比较本身不排除阿贝尔模型，单连通修补和中心几何分别需要群输入。Banks–Zaks 及热边界的 \(\mathcal N=4\) 共形对照没有被一般的解码和判别不等式排除，仍须在真 Wilson 表上证明相反方向的估计。对三维 Ising 型解禁闭临界 \(Z_c\) 没有要求跨临界点统一快速混合。还没有排除全部零动量积累，也没有证明原历史低温费用、有限纵长门槛或指定相正隙。
4. **复算。** 运行本目录的 `python3 -B check.py`。覆盖逆序递推、有限热谱凸性、两颜色中位数路径、同一种子与删表例。分别在 ME、SP、TW 目录运行同名入口。检查不模拟生产原场，不把有限矩阵结果外推为连续极限。本轮只采用仓库内既有输入及以上新推导。来源命令 `python3 -B math_tools/tool.py feeds` 的输出 SHA256 为 `4eb6c7035244d43949e5a116965c37c4b4b77d0cb13c0f7bb8463bbd0f07d366`，未增加外部证明前提。原声明冻结。
