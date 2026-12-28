# 第 266 轮　单片开窗信号消失时，有限秩检验必漏掉整批横向热根

2026-12-28，式号 GLR。[普通时间 SEC](math_tools/handoffs/2026-12-15/physical-sectors238/README.md) · [缺口秩 NCH](math_tools/handoffs/2026-12-15/physical-charge239/README.md) · [相接 PVT](math_tools/handoffs/2026-12-15/physical-pivot263/README.md) · [换轴 RFL](math_tools/handoffs/2026-12-15/physical-glide264/README.md) · [序理想 LZG](math_tools/handoffs/2026-12-15/physical-lozenge265/README.md) · [补部代价 KLD](math_tools/handoffs/2026-12-15/physical-kaleido266/README.md) · [复算口径](math_tools/handoffs/2026-12-15/physical-gallery266/INPUT.md)

**结论。** 在 SEC 的正峰及每个横向首分量都满足单片开窗信号消失的分支，上一轮的首部投影 \(\mathcal R_4\) 必须把横向最高根的**所有分量及各自携带的全部正热激发**消去。即使第一条激发已足够高，这个结论仍适用于同一分量内更高的所有激发。首簇内没有幸存的一行，也不能靠把多行并成一行来保住一点权重。

还可直接在原热圆检验这个必要条件。给一张时间片上不超过半周的横弧，选一口，在余弧局部原键给定后取任意固定有限秩正收缩。先取原星限，再对所有有限秩取上确界，其热质量至多为横谱中上述整批分量以外的普通热权。见 GLR15–18。证明把同一只检验接上自己的镜像。沿时间看两个检验的乘积受单次控制，沿空间看得到完整输出范数的平方。整个过程留在普通同参 Wilson 圆。

## 1　两条轴分别归首

四维各向同性基本表示 \(SU(2)\) 原 Wilson 作用，正边概率 Haar，正面实半迹一次，反向边取逆，时间键全积，保留 Gauss 投影、全部重数、整数动量和通量。沿用原指定支撑相、裸史和共同四体积扣除。以 \(2^j u_0\) 量长，\((t,x,y,z)=(4,T,8,32)\)。假设 [LZG1](math_tools/handoffs/2026-12-15/physical-lozenge265/README.md) 普通全尾 S1 有界支、[DAP10](math_tools/handoffs/2026-12-15/physical-aperture199/README.md) 正峰共同提取，以及 [BU28](math_tools/handoffs/2026-12-15/physical-bulk201/README.md) 对周长四的每个横首分量成立。最后一条是额外条件，不能从谱重数推出。

先定正长有限菜单、分母、正余量及相容整步，每个共同晚外盒内取充分细格，读原二重限，随后升物理层。记为星限，必要时用同一保尾超滤。固定一段横长 \(b>0\) 和一套只取决于本段及同一裸参数的检验后，才增加辅助横周 \(T\)，这一步只用充分大的固定整数。最后的测试盒可以另取任一固定正长，实际步列相容。所有无限和只在普通正热空间上取。

设 \(S_d^4,T_s^T\) 为 [RFL2](math_tools/handoffs/2026-12-15/physical-glide264/README.md) 的两方向热步。横向单位首根为 \(e^\alpha\)，记
\[
 B_d=e^{-\alpha d}S_d^4,\qquad
 B_d\phi_j=e^{-dw_j}\phi_j,\qquad
 Z_T^x=\operatorname{Tr}B_T,\qquad
 0=w_1=\cdots=w_r<w_{r+1}\le\cdots.                               \tag{GLR1}
\]
允许没有下一根。正时间 \(Z_d^x<\infty\)。逐格用实际横首根扣除。沿普通时间另外归首，写 \(e^{-sH_T}\)，\(K_T=\operatorname{Tr}e^{-4H_T}\)。两种归首在各自的**比**中相消。共同扣除下 \(\mathcal Z(4,T)=e^{\alpha T}Z_T^x\)，不得把 \(K_T\) 换成 \(Z_T^x\)。

按 [EA2–7](math_tools/handoffs/2026-12-15/physical-arms204/README.md) 取横首根不交非负基 \(\xi_1,\ldots,\xi_r\)。令 \(\Pi\) 为各自生成的闭序理想之和的投影，限于横向正热空间 \(\mathcal H_4\)。在同一空间
\[
 [\Pi,B_d]=0,\qquad
 \epsilon_T=1-\sum_{\nu=1}^r p_\nu
   =\frac{\operatorname{Tr}((I-\Pi)B_T)}{Z_T^x},\qquad
 p_\nu=\frac{\operatorname{Tr}(\Pi_\nu B_T)}{Z_T^x}.                \tag{GLR2}
\]
这里投影到**整个理想**，保留了每个首分量上可能存在的非首热根。记
\[
 d_\perp=\inf\operatorname{spec}( -\log B_1|_{\ker\Pi}),\qquad
 \gamma_*=\liminf_{T\to\infty,\ T\in\mathbb N}T^{-1}\log K_T,
 \qquad \sigma=\min(d_\perp,\gamma_*).                            \tag{GLR3}
\]
空集取 \(+\infty\)。[SEC3](math_tools/handoffs/2026-12-15/physical-sectors238/README.md) 给 \(0<\gamma_*\le C\)。非空时 \(d_\perp>0\) 且 \(Z_T^x\epsilon_T\le Z_1^x e^{-d_\perp(T-1)}\) 对 \(T\ge1\) 成立。若 \(d_\perp<\infty\)，后文对全部首理想的消去已经覆盖了 \(w_j<d_\perp\)。先写 \(\sigma\) 为了显示仅由两个指数能得到什么。

## 2　单次检验和逐口计费

在时间片 \(t=0\) 的横弧 \([0,b]\) 内，开固定正宽口 \(I\)，端点留正余量。\(g\) 含口内原键及跨口键，\(a\) 为余片。允许多一个小的缓冲区算入 \(g\)。在 \(L^2(dg)\) 上放可测正收缩 \(F(a)\)，给定 \(a\) 后秩至多 \(N<\infty\)。它只看弧内的余片和端线，在弧外取恒等。\(F\) 可逐格变化，\(N\) 固定。除特别声明外，正收缩指算子序，未要求积分核逐点非负。令
\[
  m_T(F)=\lim_*
   \frac{\operatorname{Tr}F T_4^T}{\mathcal Z(4,T)}.
                                                                    \tag{GLR4}
\]
记普通时间中共同开窗值的类数为 \(r_T\le r\)。有
\[
       \sqrt{m_T(F)}\ \le\ \sqrt{\epsilon_T}+
                               \sqrt{r_TN/K_T}.                    \tag{GLR5}
\]
这是 [NCH14–18](math_tools/handoffs/2026-12-15/physical-charge239/README.md) 不分动量和中心号的口径。为避免两次收取同一误差，直接给出证明。

在普通时间热空间压缩 \(F\) 为 \(0\preceq W\preceq I\)。[SEC11、17](math_tools/handoffs/2026-12-15/physical-sectors238/README.md) 给正交空间 \(\mathcal V_c\)、其内受限热步 \(D_c\)，以及
\[
 \|e^{-2H_T}-\textstyle\sum_c D_c\|_2^2\le\epsilon_T K_T,\qquad
 0\preceq D_c\preceq P_{\mathcal V_c}.
                                                                    \tag{GLR6}
\]
下标 2 对算子为 Hilbert–Schmidt 范数。对 \(\mathcal V_c\) 内固定有限正交单位列 \(v_1,\ldots,v_l\)，取实格逼近，以 \(V(a)\) 为在口内的列阵。给余片的 Gram 满足
\[
 \lim_*\int\|V(a)^*V(a)-q_{c,k}(a)I_l\|_1\,da=0 .                   \tag{GLR7}
\]
上式先在每个矩阵元用 SEC11，因所有有界余片乘子均可逐格选择，能取误差的相位。可用其中一列的余片边缘作 \(q_{c,k}\)。允许的口须足够大，使全部余片原键仍漏去一个固定正宽的内口。把 \(V(a)=J(a)|V(a)|\) 极分解，与 \(J^*FJ\) 配对，后者迹至多 \(N\)。遂有
\[
  \sum_{i\le l}\langle v_i,W v_i\rangle\le N,\qquad
  \|W^{1/2}\textstyle\sum_c D_c\|_2^2\le r_TN.
                                                                    \tag{GLR8}
\]
用正时热尾读 GLR4，即 \(K_T m_T=\|W^{1/2}e^{-2H_T}\|_2^2\)。三角不等式给 GLR5。这一节允许控制取整张余片，以下复用同一臂时才要求控制在本弧。

## 3　镜像紧接，保留完整输出

把同一只检验在 \(x\) 方向读成开核 \(D_b(F)\)，含共同四体积扣除和横向因子 \(e^{-\alpha b}\)。以下简记 \(D\)。无插入时为 \(B_b\)。按 [LFD6](math_tools/handoffs/2026-12-15/physical-latticefold257/README.md) 读开核，端面各一半，交角各四分之一，交线只积一次。因 \(g\) 缩在内部，端线仅作控制。每个星限前的核作用于**完整横墙**，未压缩到物理热列。逐格镜像共轭后是 \(D^*\)。这可先对简单纤维核逐项换元，再对纤维正交基作有限逼近。共同端线上的恒等一直按直积分处理。

在同一时间片将镜像弧与原弧相接。相接处仅有两边都不改变的控制线，余下部分留长 \(T-2b>0\) 的正横段。两只投影或正收缩对易，故
\[
                0\preceq\check F F\preceq F .                      \tag{GLR9}
\]
两段次序都可用。按 [PVT13](math_tools/handoffs/2026-12-15/physical-pivot263/README.md) 的几何逐格拼接，沿时间先用 GLR9，沿横向按同一根归首，得
\[
 \begin{split}
   \lim_*\operatorname{Tr}D^*D B_{T-2b},\quad
   \lim_*\operatorname{Tr}DD^* B_{T-2b}
       &\le Z_T^x m_T(F)\\
       &\le Z_T^x(\sqrt{\epsilon_T}+\sqrt{rN/K_T})^2 .
 \end{split}                                                       \tag{GLR10}
\]
不需给两孔的联合秩计费。在横长正好 \(2b\) 的盒上，无余段，另有
\[
 \lim_*\|D\|_2^2\le \lim_*\langle D,B_b\rangle_2
              = Z_{2b}^x m_{2b}(F)\le Z_{2b}^x .                  \tag{GLR11}
\]
等号只是未改另一半的收缩。这里不对零时转移取迹。两弧的两对控制端线都对齐，镜像与原件共同控制时 GLR9 仍逐纤维成立。

固定 \(j\)，GLR10 左边可下取
\(e^{-(T-2b)w_j}\lim_*\|D\phi_j\|^2\)
或相应伴随式。左右所用 \(D,\phi_j\) 与 \(T\) 无关。先完成各固定 \(T\) 的星限，再送整数 \(T\to\infty\)，得到
\[
       w_j<\sigma\quad\Longrightarrow\quad
       \lim_*(\|D\phi_j\|+\|D^*\phi_j\|)=0 .                       \tag{GLR12}
\]
相接是关键。若在两只插入中间始终留一段正隙，只能直接读到热列压缩，可能漏去输出落到热空间之外的范数。

### 3.1　从最低能列到全部首理想

固定秩正收缩可用单个非负方向支配。对 \(F(a)\) 的像取可测正交基 \(z_i(a,\cdot)\)，秩 \(n(a)\) 非零时置
\[
  h_a(g)=\left(n(a)^{-1}\sum_{i=1}^{n(a)}|z_i(a,g)|^2\right)^{1/2},
      \qquad F^+(a)=h_a\otimes h_a .                              \tag{GLR13}
\]
零秩处置零。逐纤维 Cauchy 得
\(|F(a;g,g')|\le N h_a(g)h_a(g')\)。
\(F^+\) 保持本弧控制。因原核全为非负，在未压缩的完整横墙上
\[
   |Dv|\le N D_b(F^+)|v|,\qquad
   |D^*v|\le N D_b(F^+)^*|v|.
\]
同一支配适用于一般秩 \(N\) 收缩，若左右基不同可合并两基，将 \(N\) 改为 \(2N\)。对 \(F^+\) 用 GLR12 于各 \(\xi_i\)，取 [LZG3](math_tools/handoffs/2026-12-15/physical-lozenge265/README.md) 的序理想闭包，凭 GLR11 对有界乘子的二范逼近取极限。横首列用不交非负代表，正谱列以外的余量亦由 GLR11 控制。于是
\[
       \boxed{\quad
       \lim_*\big(\|Dv\|+\|D^*v\|\big)=0
                   \qquad(v\in\Pi\mathcal H_4).\quad}             \tag{GLR14}
\]
一般收缩的二范一致有界也可从支配核得。GLR14 对每只事先固定的 \(N\) 成立，不含任何增长秩断言。

### 3.2　在原测试盒中去掉秩常数

回到正收缩。记 \(m=Z_{2b}^x m_{2b}(F)\)。取 GLR11 中 \(B_b\) 的有限正热截断，再用热尾和 GLR14，得
\[
 m=\lim_*\langle D,(I-\Pi)B_b\rangle_2
    \le \sqrt m\sqrt{Z_{2b}^x\epsilon_{2b}} .
                                                                    \tag{GLR15}
\]
投影表达式按上述列逼近理解。若 \(m=0\) 已足够。故
\[
 \boxed{\quad \sup_{N<\infty}\ \sup_{F:\,{\rm rank}_g F\le N}
           m_{2b}(F)\ \le\ \epsilon_{2b}.\quad}                    \tag{GLR16}
\]
两层上确界均在星限外。弧长不足半周时，在左右补无插入段。检验可以看弧内的全部补口原键，其控制不能延伸到另一半周。与 GLR5 相比，这里即使 \(\epsilon_{2b}\) 极小、秩远远大于 \(K_{2b}\)，上端仍然有效。若横首理想占尽正热列，右边精确为零。

在时间片取以弧内给定记录 \(a'\) 控制的口内约化密度 \(R_{a'}\)，把全部未报变量迹掉，并按其真实边缘概率取平均。按降序列出条件特征值 \(\mu_j(a')\)。给定秩最优投影由可测谱截断得到，或用可数稠密试表逼近。故
\[
 \lim_{N\to\infty}\lim_*
     E_{a'}\sum_{j\le N}\mu_j(a')\ \le\ \epsilon_{2b}.             \tag{GLR17}
\]
只有弧内控制在此处被保留。在任何逐格近优选择中都可把同一局部规则复制到长盒，规则的设计允许预知短盒的参数。下确界、换轴均未假定条件密度当场可算。

这也给出逐门槛的普通样本形式。按真实 \(a'\) 再以 \(\mu_j(a')\) 抽一根，记所抽权为 \(W\)。任何固定 \(q>0\) 下，权至少 \(q\) 的根不超过 \(1/q\) 条，故
\[
          \limsup_*\Pr(W\ge q)\le\epsilon_{2b},
          \qquad \limsup_* E W\le\epsilon_{2b}.                  \tag{GLR18}
\]
后一式先把 \(W<q\) 的部分按 \(q\) 收，再令 \(q\downarrow0\)。这是弧内给定后的算子谱检验，抽根依赖完整条件积分。

## 4　首部在横周四上缺掉的整批列

写 \(R_L=\mathcal R_L\)。我们证明
\[
 \boxed{\qquad R_4\Pi=\Pi R_4=0,\qquad
 \frac{\operatorname{Tr}(R_T T_4^T)}{\mathcal Z(4,T)}
   =\frac{\operatorname{Tr}(R_4 B_T)}{Z_T^x}
   \le\epsilon_T \qquad(T>0).\qquad}                              \tag{GLR19}
\]
对 \(R_T\) 用 [PVT45](math_tools/handoffs/2026-12-15/physical-pivot263/README.md) 及 RFL1。在 \(T=2b\) 的一张片上，取两只正距、正宽的给定窗，全部放入同一半弧内部。两窗之间的短私段为 \(g\)，其余为长私段。在每个给定记录下，\(R_T\) 的像可由跨这两段的统一有限分离秩逼近。先取像内有限批正交单位热列 \(v_j\)。选任意小的 \(\delta>0\)，将各近似式的左因子按记录合并，作可测正交化。于是存在 GLR16 所许的**一只**投影 \(F\)，只读两窗来控制，秩 \(N\) 依批次与精度，满足
\[
       \lim_*\|(I-F)v_j\|^2<\delta
                     \qquad(\text{本批全部 }j).                    \tag{GLR20}
\]
私段包含跨口键，端线留在给定记录，依据 [GRT29](math_tools/handoffs/2026-12-15/physical-grating262/README.md) 的同一切分。若需把端点从相邻原边移开，在两个控制窗内留格步余量。\(R_T\) 约化普通热步，故用这一批在 \(m_T(F)\) 中取下界，先去 \(\delta\)，再增热窗。用 [RFL18](math_tools/handoffs/2026-12-15/physical-glide264/README.md) 换轴得到 GLR19 的比例式及上端。此处的 \(T\) 是任意固定测试盒，长盒已经在 GLR12 中用完。

最后沿整数 \(T\to\infty\)。由 GLR2，\(\epsilon_T\to0\)。GLR19 中横向分子的首簇项正好是
\[
                 \sum_{\nu=1}^r\|R_4\xi_\nu\|^2=0 .               \tag{GLR21}
\]
取 [LZG3–5](math_tools/handoffs/2026-12-15/physical-lozenge265/README.md) 的保持非负性和序理想闭包，得 GLR19 的投影等式。在 \(R_4\) 上如仍有正热根，其相对全表首根的能量至少为 \(d_\perp\)。在 \(\Pi\) 上每个能级的每个动量及相应中心重数全进补部，中心作用在首列间的置换也全部保留。若横首理想占尽热空间，则 \(R_4=0\)，按 RFL18 全部正尺寸上 \(R_L=0\)。目前允许这种情况。

### 4.1　直接核限序的第二证

取 [PVT43、59–61](math_tools/handoffs/2026-12-15/physical-pivot263/README.md) 实现 \(f_b\)。为避免变秩套用 GLR5，固定 \(b\)，在 \(2b\) 圆上依次选固定两窗、固定有限热批和短私段的固定秩正交投影 \(F_N\)。可以使
\[
 \lim_*\|(F_N-f_b)(T_2^{2b})\|_2^2\le\delta^2                      \tag{GLR22}
\]
（此处用共同四体积扣除）。详细说，先使给定窗分组投影在本批上接近 \(R_{2b}\)，再逼近它在本批各向量上的值。每个固定秩投影的像在条件分离秩闭包内，所以垂直部分不被重新带入。最后以固定正热尾和收缩性付批外误差。精度决定一件 \(F_N\)，不要求一列投影嵌套。

令 \(G=F_N-f_b\)。镜回的另一臂与本臂对易，两端控制相同且不动，故 \(\pm G\check G\preceq (G^2+\check G^2)/2\)。按 LFD6 及 RFL3，
\[
 \limsup_*\|D_b(F_N)-R_4 B_b\|_2 \le e^{-\alpha b}\delta .
                                                                    \tag{GLR23}
\]
这里 \(D_b\) 已沿横向归首。取 GLR14 作用于每个 \(\xi_\nu\)，再去 \(\delta\)，得 GLR21。也可对 \(T\ge 2b\) 与 \(B_{T-b}\) 配对，误差除以 \(Z_T^x\) 后至多
\[
          e^{-\alpha b}\delta\sqrt{Z^x_{2b}}/r ,                  \tag{GLR24}
\]
同一只检验可先定精度再读任意长盒。即使只知道某列 \(T\to\infty\) 上 \(\epsilon_T\to0\) 和 \(K_T\to\infty\)，也够消去全部横首列。指数输入只在判断衰减速率时需要。

## 5　普通半圆内三条线，在每个固定正宽上检验

还能把 GLR16 改为普通原场的信息密度。该步只用 \(t=0,2\) 两片和其中一只半圆，称上下两片为 \(X,Y\)。图中各线均绕满 \(y,z\)。固定宽 \(b>0\)，内部取一条中央线 \(Z\)，读 \(0\le t\le2\) 的全部切向键及完整时间键。两侧边线 \(Q_-,Q_+\) 取同样读法，合记 \(Q\)。上下两条横记录 \(W\) 读 \(X,Y\) 上该宽度内的全部原键，四角及中央交线已计入 \(W\)，在竖线中不重计。三线之间各有固定正距，可以偏心。令
\[
     j=\log\frac{dP(Z\mid W,Q)}{d\pi(Z\mid W)} .                    \tag{GLR25}
\]
分子是这只矩形的真实 Wilson 条件积分。分母可取普通圆的 \(P(Z\mid W)\)，也可在给定上下边时预先选择任意支配参考分布。允许逐格改变参考，须只读 \(W\)。则在每个固定 \(T>b\) 上，对每个固定有限门槛 \(M\)，
\[
 \boxed{\quad
       \limsup_*\Pr_{4,T}\{j\le M\}\le\epsilon_T,\qquad
       \liminf_*\Pr_{4,T}\{j>M\}\ge
                 \frac{\operatorname{Tr}(\Pi B_T)}{Z_T^x}.
       \quad}                                                     \tag{GLR26}
\]
门槛和参考可依 \(b,T\)。特别地，取真分母时，条件信息 \(I(Z:Q\mid W)\) 在星限必须无界，并且趋于无穷。确实 \(E e^{-j}\le1\)，负部期望至多 \(1/e\)，而 GLR26 右侧至少 \(r/Z_T^x>0\)。这个必要条件只测普通 \(4,T\) 圆中的一块。

### 5.1　给两道竖线后的秩一分解

先在辅助长盒 \(T'\) 放两份这种框，第二份取第一份在横向的镜像，两框隔正距，且总跨度小于 \(T'/2\)。全在同一半圆。暂时令 \(Z'\) 表两条中央线合读。给底片两窗 \(W_X\) 和整张顶片 \(Y\)，余下两段底片为 \(A,B\)。其中 \(A\) 是两框之间的短段，含接入两窗的法向键。在每一格记
\[
 K(X,Y)=T_2^{T'}(X,Y)/\sqrt{\mathcal Z(4,T')},\quad
 c=(W_X,Y),\quad \pi'=\pi_1\otimes\pi_2,\quad
 R_z=\frac{dP(Z'=z\mid X,Y)}{d\pi'(z\mid c)} .
\]
有
\[
 P(X,Y)=K^2,\qquad L_z=K R_z=a_z(c,A)b_z(c,B)\ge0,\qquad
                     \int L_z\,d\pi'=K.                          \tag{GLR27}
\]
确实给定上下两片后两个半圆条件独立。只在其中一只打开，给两道中央线后左右两矩形的内部积分完全分开，底边每个余段只在其中一边。端面半权、角面四分和参考密度由记录分配。留整张 \(Y\) 只用于这一证明。若参考有奇异余部，可在其上置 \(L_z=0\)。

令 \(C_n\) 为 \(K\) 逐 \(c\) 按 \(A:B\) 取前 \(n\) 条奇异值的平方和，再按 \(dc\) 积分。则
\[
                  \lim_{n\to\infty}\lim_*C_n\le\epsilon_{T'}.      \tag{GLR28}
\]
这里尤其需要检查额外给 \(Y\) 的影响。设 \(P_0\) 为给 \(W_X\) 的底片分离秩闭包投影，\(P_1\) 为给 \(c\) 的相同投影。对积向量有
\(P_1(v(X)u(Y))=(P_0 v)(X)u(Y)\)。
包含关系由逐项乘 \(u\) 直接成立。若 \(v\perp\operatorname{ran}P_0\)，与底片单位固定秩向量的最大配对趋零。给 \(Y\) 的固定秩试词逐 \(Y\) 归一后仍受同一上端控制，再按 \(Y\) Cauchy；故垂直部分也成立。按热展开在二范取极限，\(P_1 K\) 的平方范数等于底片 \(P_0\) 按全普通热谱的加权质量。对任意有限批底片热列的 \(P_0\) 输出同时作 GLR20 的合并逼近，控制只需 \(W_X\)，口为 \(A\)。对任意这样的 \(F\)，其捕获量由 GLR16 控制。先去逼近误差再去热尾，即证。原有限格不能直接假定 \(F\) 能读 \(Y\)。

### 5.2　任意正表上的有限不等式

对任一 \(C>0,n\ge1\)，在同一张实格表上有
\[
       \Pr(R_{Z'}\le C)\le C_n+2(C^4/n)^{1/5}.                    \tag{GLR29}
\]
以下推导与体积无关。写 \(p(c)=\int K^2\,dA\,dB\)，
\(B_0=\sqrt{p(c)p(A\mid c)p(B\mid c)}\)，令
\(G=P(R_{Z'}\le C\mid X,Y)\)。逐 \(c\) 的核
\[
 M_0=\iint\sqrt{L_zL_{z'}}\,d\pi'(z)d\pi'(z')
       =K\left(\int\sqrt{R_z}\,d\pi'(z)\right)^2
\]
满足 \(K G^2\le C M_0\)。对 \(H>0\)，逐 \(c\) 看 \(A:B\) 的算子，
\[
 \|\mathbf1_{\{K>HB_0\}}K\|_{\rm op}
       \le \|K^2/B_0\|_{\rm op}/H=\sqrt{p(c)}/H .
\]
右端用两个条件边缘归一后的条件期望收缩。每份 \(\sqrt{L_zL_{z'}}\) 秩一，其二范平方对 \(z,z'\) 的平均为 \(p(c)\)。逐项配对，再以 Cauchy 积分，即
\[
       \|\mathbf1_{\{K>HB_0\}}KG\|_2^2\le C/H .                   \tag{GLR30}
\]
取 \(\Lambda=CH\)，令
\[
 D=B_0\int r_\Lambda(L_z/B_0)d\pi'(z),\qquad
 r_\Lambda(t)=\min(t,\Lambda^2/t),\quad r_\Lambda(0)=0 .
\]
有 \(0\le D\le K\) 逐点，且 \(K\le HB_0\) 处 \(D\ge KG\)。故
\(\Pr(R_{Z'}\le C)\le\langle K,D\rangle+\sqrt{C/H}\)。
对 \(t>0\) 用
\[
 r_\Lambda(t)=\Lambda\int
   \exp(\mathrm i\theta\log(t/\Lambda))\,
        \frac{d\theta}{\pi(1+\theta^2)} .                         \tag{GLR31}
\]
零输入置零。按 \(c\) 分别抽 \(z,\theta\)，乘 \(B_0\) 后每一项为复秩一，整体二范至多 \(\Lambda\)。可用同一组均匀种子按 \(c\) 取样。平均 \(n\) 项后对 \(K\) 的期望平方误差至多
\(\|K-D\|_2^2+\Lambda^2/n\le1-\langle K,D\rangle+\Lambda^2/n\)。
对实目标，复最佳秩与实最佳秩有同一误差。故
\(\langle K,D\rangle\le C_n+\Lambda^2/n\)。取
\(\Lambda=(Cn)^{2/5}\) 即得 GLR29。允许 \(L_z\) 无统一二阶矩。

### 5.3　从两框回到单框，再回到原周长

为测试目标 \(T\) 设计的 \(\pi\) 在辅助长盒上原样复用。两道框的边线合为 \(Q'\)。给齐各自四边，框内场与其余场条件独立，因此
\[
 j_1+j_2=\log R_{Z'}+i(Z':Q'\mid X,Y).                             \tag{GLR32}
\]
差项是信息密度，负尾在 \(-v\) 以下至多 \(e^{-v}\)。令 \(p_{T'}\) 为一只框的 \(j\le M\) 概率。关于两道完整镜墙切开，给定镜墙后两框所在两半独立同律，检测也取镜射。因此
\[
 p_{T'}^2\le P(j_1,j_2\le M)
    \le C_n+2\left(e^{8M+4v}/n\right)^{1/5}+e^{-v}.                \tag{GLR33}
\]
只需在充分大的偶整周 \(T'\) 上把第一框放在一条镜墙的一边，距该墙固定正距，在另一边作镜像，两框都在同一半周长度内。先星限，再 \(n\to\infty\)，最后 \(v\to\infty\)，得
\(\limsup_*p_{T'}\le\sqrt{\epsilon_{T'}}\)。

最后，单框低分事件是宽 \(b\) 的有界原场插入 \(V\)，**在不同横周上使用同一分子、同一参考**。分子仅由四边条件律给出。横读时逐核 \(0\le V\le B_b\)，不要求它自伴。故
\[
  Z_{T'}^x\lim_* p_{T'}=\lim_*\operatorname{Tr}(V B_{T'-b})
           \ \longrightarrow\ \sum_{\nu=1}^r
                   \langle \xi_\nu,V\xi_\nu\rangle=0.              \tag{GLR34}
\]
按星限热列压缩读矩阵元。余谱用 \(\|V\|_{\rm op}\le1\) 和固定正热迹，先星限再送 \(T'\to\infty\)。各项非负，故逐项为零。对 \(|v|\le c\xi_\nu\) 有
\(|\langle v,Vv\rangle|\le c^2\langle\xi_\nu,V\xi_\nu\rangle\)。
取理想闭包，整个 \(\Pi\) 上逐分量的对角全零。回到目标 \(T>b\)，在 \(\ker\Pi\) 用 \(0\le V\le B_b\) 的**核序**得
\[
 \lim_*\operatorname{Tr}(V B_{T-b})\le
           \operatorname{Tr}((I-\Pi)B_T).                        \tag{GLR35}
\]
具体地，取 [EA4–5](math_tools/handoffs/2026-12-15/physical-arms204/README.md) 未标记的端墙乘子 \(H_0\)，先在逐格
\(\operatorname{Tr}H_0 V B_{T-b}\le\operatorname{Tr}H_0 B_T\)
中读极限，再让标记精度趋零。EA5 于每个固定正热列强实现 \(I-\Pi\)，正余段给热尾。这里没有把逐核序误用成每个变号向量上的二次型序。除以 \(Z_T^x\) 即得 GLR26。

特别地，任取固定 \(T>b\) 与 \(M\)。若存在局部参考使普通原圆
\[
       \liminf_*\Pr_{4,T}(j\le M)>1-r/Z_T^x,                      \tag{GLR36}
\]
则排除本轮共同输入。只要一次。若已知更多横首理想的正热权，门槛可以按 GLR26 降低。这里仍缺真实不等式的反向，不能将对每个原格有限的信息量当作统一上界。

## 6　反查与范围

* 若用固定尺寸上随细化增长的全秩恒等投影，\(m_T=1\)。GLR16 的次序不能倒过来。若控制可读弧外两根墙，长盒中 \(D\) 已经变化，GLR12 的逐根下取也不能复用。
* 按 [LZG4](math_tools/handoffs/2026-12-15/physical-lozenge265/README.md) 一个非零合并组会给 GLR21 左边加整整一。单只宽窗有正质量若未超过 \(\epsilon_{2b}\)，不够。
* [KLD](math_tools/handoffs/2026-12-15/physical-kaleido266/README.md) 另计补部最高根有非零动量时的热尾。GLR21 使周长四处补部最高根恰为全表首簇，平移不动，故不能直接在此处套用其非零动量前提。
* 本文没有给出 \(R_4\) 非空的长程动力学输入，也没有给定秩检测的物理下端。正热迹、换轴和秩比较本身不能区分紧致 \(U(1)\)、三色 Maxwell、四维共形候选或有限温临界盒。这里固定旁轴 \(8,32\)，先固定每个 \(T\) 后再送辅助横长，与方盒同比增长分开。未推出各向同性原 Wilson 的正质量隙。

[离线程序](math_tools/handoffs/2026-12-15/physical-gallery266/check.py) 复核切口秩、正核支配、接触和留隙、变秩与理想余谱，[秩一及框检验](math_tools/handoffs/2026-12-15/physical-gallery266/frames.py) 复算有限正表。[Lean](math_tools/handoffs/2026-12-15/physical-gallery266/Audit.lean) 只核有限引理。程序中的小矩阵不承载原四维提取。
