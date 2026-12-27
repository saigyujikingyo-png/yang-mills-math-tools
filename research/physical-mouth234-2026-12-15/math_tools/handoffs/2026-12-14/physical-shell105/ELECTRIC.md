# 非连通群的零根和最低簇在各真实电通量中怎样计数

沿用 [RATE](RATE.md) 的形状及原群。记
\[
 \begin{split}
    &F=\ker\operatorname{Ad},\quad P=G/G^\circ,\quad
              \mathcal Z=Z(G)^3,\\
    &\mathcal C=\{\text{\(F\) 内交换的有序三元组}\}/G,\qquad
      \mathcal D=\operatorname{im}(\mathcal C\to P^3/P),\\
    &\nu=|\mathcal C|,\qquad m=|\mathcal D|.
 \end{split}
\]
\(\mathcal Z\) 在 \(\mathcal C\) 上逐坐标乘，在 \(\mathcal D\) 上按分支像乘。对任意 \(\chi\in\widehat{\mathcal Z}\)，令 \(\nu_\chi,m_\chi\) 为这两个置换表示中 \(\chi\) 的重数。即对 \(\mathcal A=\mathcal C,\mathcal D\)，相应整数由
\[
        n_\chi(\mathcal A)
            =\sum_{[a]\in\mathcal A/\mathcal Z}
                       1_{\{\chi|_{\operatorname{Stab}(a)}=1\}}
            =|\mathcal Z|^{-1}\sum_{z\in\mathcal Z}
                   \overline{\chi(z)}\,|\operatorname{Fix}_{\mathcal A}(z)|
                                                                    \tag{Z1}
\]
给出。沿等变满射拉回函数，得 \(m_\chi\le\nu_\chi\)。

记 \(E_{\chi,j}\) 为真实中心电通量 \(\chi\) 的物理能级，从一编号，按普通基态归零，缺位补无穷。联合 [分支零根 COUNT](../physical-irfork105/COUNT.md)、[所有允许群的谱下端](../physical-gapaudit105/RECTANGLE.md)、[矩阵极限 (24)](../physical-segments105/TRANSFER.md)，得对充分小 \(u\) 有
\[
 \boxed{\begin{array}{ll}
       E_{\chi,j}=0, & 1\le j\le m_\chi,\\[2mm]
       e^{-C\sqrt H}\le uE_{\chi,j}\le e^{-c\sqrt H},
                            &m_\chi<j\le\nu_\chi,\\[2mm]
       u H^{1/3}E_{\chi,j}\ge c_0>0,& j>\nu_\chi .
 \end{array}}                                                       \tag{Z2}
\]
空区间不作断言。只看首根时有更简明的判定。每个 \(\chi\) 都有 \(\nu_\chi\ge1\)，因为平凡三元组在 \(\mathcal C\) 的轨道是正则轨道。令 \(\mathcal L=(Z(G)\cap G^\circ)^3\)，则
\[
              m_\chi>0\ \Longleftrightarrow\ \chi|_{\mathcal L}=1 .
\]
确实 \(\mathcal D\) 的每个稳定子都包含 \(\mathcal L\)，平凡像的稳定子恰为 \(\mathcal L\)。

## 1　真实零根

在原有限格上，中心切口给与 \(Q\) 交换的酉作用 \(U_z\)。约定代表方向使标签左乘 \(z\)，反向则相应角色取逆，(Z1) 不变。电型的物理极限按 [R89 HOLONOMY §§1、6](../../2026-12-13/physical-real89/HOLONOMY.md) 用真实全群中心和有限 Fourier 反演取得。该页允许原群非连通。形状换算按 [SPLIT §3](../physical-segments105/SPLIT.md)，只需同步平坦中心边变换。

对 \(\alpha\in\mathcal D\)，令 \(P_\alpha\) 为顶层单片修补出的分支轨道指示，见 [R86 COMPONENTS §1](../../2026-12-13/physical-confinement86/COMPONENTS.md)。有
\[
         U_z P_\alpha U_z^{-1}=P_{\pi(z)\alpha}.
\]
因为中心切口不改任一分支坏面，乘上平坦的分支切口将补法集合双射到变换后集合，是否唯一给出一个轨道也保持。投影支集互不相交。

由 [分支审计 (48)](../physical-gapaudit105/COMPONENTS.md)，在固定 \(H\) 时
\(\|P_\alpha QP_\alpha\|\to1\)。该处的估计只需每个 \(\alpha\) 在 [COUNT (72)](../physical-irfork105/COUNT.md) 的正常数下端，不用纤维上传递的假设。具体而言对每个固定整数 \(l\)，\(\mathrm{Tr}(P_\alpha QP_\alpha)^{2l}\) 的下极限有不依赖 \(l\) 的正常数下端，而其上端为 \(\|P_\alpha QP_\alpha\|^{2l-2}K_N(2)\)。先固定 \(l\) 取 \(N\) 的下极限，再让 \(l\) 增长即得。

在每个 \(\mathcal Z\) 轨道的一个代表上取 \(P_\alpha QP_\alpha\) 的非负单位首向量，按其稳定子平均再归一，仍为首向量。传到该轨道的其余标号。所得 \(m\) 个向量正交，张成的子空间恰承载 \(\mathcal D\) 的置换表示。\(I-Q\succeq0\)，在该空间的压缩范数至多为各向量的缺额和，趋零。故 \(\chi\) 中至少 \(m_\chi\) 个物理零根。总数由普通下端 [GAP (11)](../physical-gapaudit105/GAP.md) 及矩形扩展至多为 \(m\)，所以逐字符恰好相等。

## 2　真实最低簇

同样有 \(U_z R_f U_z^{-1}=R_{zf}\)，由 [SHELL §1](SHELL.md) 的根圈标记及局部中心协变。用 [RATE §2](RATE.md) 的 \(-\log\|R_f\|\le C\ell e^{-b\sqrt H}\)，或者 [PATH (P1)、(P7)](PATH.md) 的共同首根。取该稿的偶数 \(k_*\asymp\sqrt H\)。每个自伴非负核 \(R_f\) 在直和中给一个非负首向量，按稳定子平均和同轨搬运后，所选向量张成 \(\mathcal C\) 的置换表示。故
\(\bigoplus_f R_f^{k_*}\) 的每个 \(\chi\) 中至少 \(\nu_\chi\) 根大于 \(1-e^{-c\sqrt H}\)。

在直和上作用为 \((zv)_f=U_zv_{z^{-1}f}\)。[SPLIT (31)](../physical-segments105/SPLIT.md) 的块行与这两个群作用交织，不需要全体标号为正则轨道。将两项 Hilbert–Schmidt 误差分别投到各个 \(\chi\)，两个块积在该字符中的非零谱相同。由 [RATE (C3)](RATE.md) 及极小极大原理，\(Q^{k_*}\) 在每个 \(\chi\) 中也至少有 \(\nu_\chi\) 个这样接近一的根，允许缩小 \(c\)。物理极限取负对数后给第二行的上端。按普通谱的 (24)，\(\nu\) 根后有固定正的矩阵单位间隔。因 \(\sum_\chi \nu_\chi=\nu\)，各字符的第三行同时成立。再用普通下端于不为零的各根，得 (Z2)。

## 3　两个对照

* \(G=SU(3)\rtimes C_2\)，非平凡元作复共轭。全群中心平凡，\(F=C_3\subset G^\circ\)，三元组同时取逆。故 \(m=1,\ \nu=(27+1)/2=14\)。全群只有平凡电型，它有一根零能和十三根满足 (Z2) 第二行的正能。这里 \(\mathcal L\) 不在同一像的十四个标号上传递。
* \(G=(SU(2)\times Q_8)/\langle(-1,-1)\rangle\)。按 [COUNT §4](../physical-irfork105/COUNT.md)，\(F\simeq Q_8,\ P=C_2^2,\ Z(G)=C_2\)。\(\mathcal D\) 的 22 个点在 \(\mathcal Z=C_2^3\) 下都固定。全平凡分支像的八个标号给一个正则轨道。其余每个分支像对应一种非零 \(P\) 元及其在三根轴上出现的非零指示 \(v\in\mathbb F_2^3\)。同时共轭可翻转这些非零位置的全部符号，各纤维为稳定子 \(\langle v\rangle\) 的四元轨道。因此平凡电型 \((m_1,\nu_1)=(22,22)\)，每个非平凡电型均为 \((0,1+3\cdot3)=(0,10)\)。七十个正根在七个非平凡电型各十个，合计 \(22+70=92\)。
