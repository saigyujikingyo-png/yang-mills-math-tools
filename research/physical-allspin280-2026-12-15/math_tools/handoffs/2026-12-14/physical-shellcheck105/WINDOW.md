# 固定矩阵能窗、真实电型及两种精度

本页复核 [原 WINDOW](../physical-shell105/WINDOW.md) 的辨认步骤和 [原 ELECTRIC](../physical-shell105/ELECTRIC.md) 的计重。结合 [本稿 (18)](PATH.md)，还可在每个近根组内指定各真实中心电型的份数。

## 1　固定窗口的陈述

记 \(m_0\) 为不小于 \((c_GH)^{1/3}\) 的首个偶数。以 \(u(c_GH)^{1/3}E\) 为单位，取固定窗 \([0,A]\)，\(A>0\) 不在下述直和减 \(\lambda_0\) 的谱中。按 [ENERGIES](../physical-segaudit105/ENERGIES.md) 和 [TRANSFER (20)](../physical-segments105/TRANSFER.md)，
\[
 \begin{split}
 \mathscr H_\circ&=L^2(\mathfrak g^3)^{G^\circ},\qquad
 \mathcal H=-\Delta/(2V_s)+(V_s/2)\sum_{i<j}|[X_i,X_j]|^2,\\
 \mathcal H|_{\mathscr H_\circ}
             &=\bigoplus_{\alpha\in\widehat\Gamma}
                      1_{V_\alpha}\otimes H_\alpha,\qquad
 \mathbf H=\bigoplus_{\alpha\in\widehat\Gamma}H_\alpha^{\oplus c_\alpha}.
 \end{split}
\]
这里 \(\lambda_0\) 为基能，\(P_0=\pi(F)\)，\(\Gamma=P/P_0\)。对每个 \(c_\alpha>0\) 的表示，\(H_\alpha-\lambda_0\) 在窗内的每个本征值，按重数每份在原物理谱中给一组能级。全组有 \(c_\alpha\) 个，其中电型 \(\chi\) 有 (18) 的 \(c_{\chi,\alpha}\) 个。组内直径 \(\le e^{-c_A\sqrt H}\)，整组趋于相应矩阵能量，所有这些组用尽窗口。允许不同表示的组同时趋于同一个矩阵能量。这个结论对中心电型使用真实投影，对 \(\alpha\) 只给出存在性分组。

[本稿 PATH (17)](PATH.md) 已给指数精度，以下只需辨认 \(Y_\alpha=B_\alpha^{m_0/2}\) 的固定正整数矩。\(B_\alpha\) 是 \(\widehat R^2\) 在 \(\alpha\) 重数空间上的算子。目标是
\[
                 \operatorname{Tr}Y_\alpha^j
                  \longrightarrow\operatorname{Tr} e^{-j(H_\alpha-\lambda_0)},
                           \qquad j=1,2,\ldots .                   \tag{26}
\]
只看原普通带的 [TRANSFER (19)](../physical-segments105/TRANSFER.md) 没有直接给出空段里的时间分支，故需重新核对短圆。

## 2　两根之间的运输不能只知共轭类

在 [R86 单片修补](../../2026-12-13/physical-confinement86/COMPONENTS.md) 选择平凡空间代表的规变时，令空间根的规变值为一。可同时左乘一个常值实现，选择规则对同一片固定。每个通过的板两端都如此做，板上的唯一时间元 \(\theta\) 正好是在根的修补后时间边。时间反向取逆。若更换原有代表规变，片上的常值变化只对应在群坐标上依片作酉置换，并与左正则作用交换。

在原塔（竖边为一）的 \(L=2,4\) 上，除 \(\mathcal G_1\) 外，在每个中心根、每个后段层 \(i\)，再要求半径 \(x_i^{20}/n_i\) 内无任何缺陷。记这些附加条件为 \(D\)。每层至多 \(C x_i^{80}\) 个候选。由 [本稿 LIFT §2](LIFT.md) 的单面及混合面见证，连一次固定形状的移送，每层上端为
\[
 C x_i^{80}\exp\!\left(C\ell^C-
       c\sqrt{x_i}M_i/(1+\log x_i)^C\right).
\]
对每个固定 \(D_*>0\)，在 \(H\) 足够大后，负指数可留 \(2D_*\sqrt{x_i}\) 以上的任意固定倍数。由 \(x_i\gtrsim H\) 和 \(x_{i+1}-x_i\ge c_G\log3\)，求和后仍为 \(\mathfrak e\)。这里只在固定根排除单个缺陷，全体格点并集在后段一般没有这种估计。

在 \(\mathcal G_1\cap D\)，各层修补竖边在中心根链上都为一。事实上 [LIFT §3](LIFT.md) 的大盒从锚点到盒内只需 \(O(x_i^5)\) 粗步，换到相邻层远小于 \(x_i^{20}\)。最细层的板粘合场和水平修补的比较规变可以支在距缺陷 \(O(M_{\rm top}^3)=O(x_N^{12})\) 的盒中，也避开中心根。若全部中心标记为平凡类，最粗空间分支平凡，顶层全部板通过。把相邻中心根之间的时间直路从顶层经混合面逐层滑到最粗层，端点没有附加共轭。因此
\[
       \Theta_{i,+}\Theta_{i+1,-}
          =\pi\big(X_m(\text{第 \(i\) 根至下一根的时间直路})\big).
                                                                    \tag{27}
\]
\(\Theta_-,\Theta_+\) 是一段前、后半段的 \(\theta\) 顺序积。若只知时间全圈共轭类，可以检验普通 (B1)，却不能在固定每个中心群坐标时使用 (27)。

## 3　逐指定带值的检验

给中心群标号 \(\sigma\in P\)，在通过的弧上加入
\(s\Theta_-=\sigma,\ \sigma\Theta_+=t\)，并保留 \(E_{\mathbf1}\) 和真实带密度，得到 [原 WINDOW (W3)](../physical-shell105/WINDOW.md) 的 \(\widehat C_{y,\sigma}\)。群坐标均用计数。相加、积分后恰得 \(\widehat R\)。反射给伴随，左乘 \(b\in P\) 同步将 \(\sigma\) 变为 \(b\sigma\)。每个群矩阵元至多是 \(C_y\)。所以 [SEGMENTS (1)](../physical-segments105/SEGMENTS.md) 的积分范数及丢弃部分上端由 [BANDS (10)、(11)](../physical-segments105/BANDS.md) 乘固定群阶因子即可。保留域为 \((Y_{\rm band}\cap E_{\mathbf1})\times P\)。

在两段和四段圆上，固定全部保留带值 \(y_i\) 及 \(\sigma_i\)。以下核查 (27) 用于密度的合法性。

* 在 [BANDS (13)](../physical-segments105/BANDS.md) 的受限积分中，[FOLD (44)](../physical-bend104/FOLD.md) 的前段全部好胞给没有前段缺陷，最粗面阈值 \(H^{-1/2}\ell^{P_1}<d_0/n^2\)。未保留项沿用 (13) 的逐点绝对余量。群指示只会减小每条非负积分，求和至多损失固定群阶幂。
* 后段稀疏球和 \(D\) 都在抽取最末一步噪声前可判定。因为 \(d_{m+1}\le H^{1000}\)，后段混合面也不读该噪声。故指定全部带值后的失败密度上端是未条件失败概率乘 \(\exp(C L n^4\ell)\)，由 [BANDS (9)](../physical-segments105/BANDS.md)。这仍为 \(\mathfrak e\)。对最粗面直接用这个论断会有条件化漏洞，故上一项先保留 (13)。
* 在余集，固定中心标号时，段端点群坐标由半段积唯一给出，相邻相容条件恰是 (27) 的值等于 \(\sigma_i^{-1}\sigma_{i+1}\)。因此可以在原受限积分内用这一最粗层条件替换全部群指示，再补回后段球及 \(D\) 的失败部分，仍只有上述密度余量。

令 \(G_a(y,y')\) 为 [BANDS (15)](../physical-segments105/BANDS.md) 的空段积分加相应时间分支限制。路的两端部分由两带已知。由上三项及 [FOLD (45)](../physical-bend104/FOLD.md) 对完整最粗场的逐点比较，(15) 在这里把 \(G\) 换为
\[
    G^\sharp((y,\sigma),(y',\sigma'))=G_{\sigma^{-1}\sigma'}(y,y').
\]
没有额外的 \(|P|\) 乘子。时间反射把 \(a\) 变为 \(a^{-1}\)。在对角 \(y,\theta y\) 配相同的 \(\sigma\)，两带内的时间半路彼此逆向，把空段时间边都取在单位元小球、空间边取端片值的小球，就严格属于 \(a=1\) 的部分。所以 (17) 的同一对角下端成立，可支付 (15) 的绝对余量。

由此取得 SEGMENTS (2)，包括 \(y'=\theta y\) 的情形。某些群矩阵元可能为零，但 (2) 使首奇异值平方至少为总平方和的 \(1-O_\infty\)，且总和严格正。于是首奇异值简单。非负核使得相应首向量可取非负，从常数向量迭代归一就能选出，反射及左正则协变保留。该证明不要求全部矩阵元严格正。

## 4　从固定矩辨认组数

用 SEGMENTS (3) 在 \(\widehat R\) 取闭合左乘 \(b\)。从第一中心群坐标 \(s\) 出发，全圈必须回到 \(bs\)，故最粗场的权多乘 \(\#\{s:s^{-1}bs=a_m\}\)。对 \(L=jm_0\) 由有限群字符正交得到
\[
 \begin{split}
 \operatorname{Tr}Y_\alpha^j
 &=|P|^{-1}\sum_b \overline{\chi_\alpha(b)}
                        \operatorname{Tr}(\widehat R^{jm_0}U_b)\\
 &= e_0^{jm_0}\int\chi_{\rm cut}\,e^{-\mathcal A_{jm_0}}
       \prod_i1_{E_{\mathbf1}}(y_i)\,
          \overline{\chi_\alpha(a_m)}\,dX_m+O_\infty .
 \end{split}                                                       \tag{28}
\]
\(\chi_\alpha\) 是 \(\alpha\) 的字符，从 \(\Gamma\) 拉回 \(P\)。第一行求重数空间上的迹，因而没有表示维数前因子。第二行中分支固定时 \(s\) 的每个选择唯一给出 \(b\)，共轭不改字符。

对固定 \(j\) 进入 [矩阵稿 SLICE](../physical-matrixwell105/SLICE.md) 和 [LIMIT §3](../physical-matrixwell105/LIMIT.md) 的单位图。利用 [FAR](../physical-matrixwell105/FAR.md) 排除图外和过大变化，中心全部平凡选出该图。\(a_m\) 是时间常值积 \(k\) 的分支，允许根处共同共轭，因为小指数都在 \(G^\circ\)。可先乘每个分支共轭类指示，分别对非负积分取相同的上下界后再加权，不能直接对带复字符的积分套单向上界。由 [ENERGIES (E4)](../physical-segaudit105/ENERGIES.md) 及 [TRANSFER (23)](../physical-segments105/TRANSFER.md)，(28) 趋于
\[
   \int_G\overline{\chi_\alpha(\pi(k))}
                 \operatorname{Tr}(e^{-j(\mathcal H-\lambda_0)}U_k)\,dk .
\]
先按 \(G^\circ\) 平均即投到 \(\mathscr H_\circ\)，在其上 \(F\) 作用平凡，余下按 \(\Gamma\) 作有限字符平均便得 (26)。时间取逆的约定不影响结果，因实对称热核给 \(k,k^{-1}\) 的相同迹。

以每个 \(Y_\alpha\) 正根本身为质量置于 \([0,1]\)。由 \(j=1\) 上端和所有整数矩，得到弱收敛。离零处除去根值权即可数重数。在窗口端点的谱隙内留固定余量，\(Y_\alpha\) 的根因此按矩阵极限计数。缩放系数为 \((c_GH)^{1/3}/m_0\to1\)。这些根对应的 \(-\tfrac12\log\lambda(B_\alpha)=O(H^{-1/3})\)，都落入 [PATH §6](PATH.md) 的 \(b\) 窗内。故 (17) 给组直径 \(e^{-c_A\sqrt H}\)，额外固定幂 \(H^{1/3}\) 可吸收到指数常数中。固定 \(H\) 后在 \(N\) 上对有限种分组取常值子列，有限电型可同时取。极限矩仅承担 \(o(1)\) 的计数工作。

**不使用路径谱的普通窗复核。** 原 WINDOW §2 的滤波也成立。对 \(X=Q^{m_0}\) 和 \(Y=\bigoplus_f\widehat R^{m_0}\Pi_{P_f}\)，总迹有常数上端。由 [本稿 (24)、(25)](RATE.md) 和 (B1)，在 \(2k_*\le m_0j\le H\) 的矩误差 \(\le e^{-c\sqrt H}\)。给定 \(\delta>0\)，两列合计 \(\ge\delta/2\) 的根数 \(<J\) 固定。取 \(q=\lceil t\sqrt H\rceil\)，\(t|\log\delta|<c/4\)，则 \(q,\dots,q+J\) 都在可用范围内。将 \([a,2a]\) 等分 \(J\) 份，总有一份 \([a_0,a_1]\) 使排序后正间隙没有一个严格介于 \(e^{-a_1\sqrt H},e^{-a_0\sqrt H}\)。间隙不大于前者的根并为同组。组 \(D\) 含 \(z_0\ge\delta\) 时，用
\[
              p_D(z)=z^q\prod_{w\notin D,\ w\ge\delta/2}(z-w).
\]
乘积按重数取，系数绝对和 \(\le2^J\)。同组上 \(p_D(z)/p_D(z_0)=1+o(1)\)，因为组径 \(\le Je^{-a_1\sqrt H}\)，外组距离 \(\ge e^{-a_0\sqrt H}\)。\(|p_D(z_0)|\ge\delta^q e^{-2Ja\sqrt H}\)。选 \(2Ja<\min(c/4,t\log2/4)\)，两列小根贡献 \(O((\delta/2)^{q-1})\) 与矩误差都为该下端的 \(o(1)\) 倍。因而两列同组根数的整数差趋零，只能相等。这个替代法用固定的 \(J\)，不能直接把 \(\delta\) 换成随 \(H\) 缩小的热权阈值。

## 5　零根、最低簇和一个能区分电型的例子

[原 ELECTRIC (Z1)](../physical-shell105/ELECTRIC.md) 的 \(m_\chi,\nu_\chi\) 分别是 \(\mathcal D,\mathcal C\) 上的置换重数。对每个 \(\alpha\in\mathcal D\)，[COMPONENTS (48)](../physical-gapaudit105/COMPONENTS.md) 给原片互斥分支指示 \(P_\alpha\) 的压缩首根趋一。此处顶层单片用该页指定的无电缝修补。实中心切口保持坏面位置，给修补集合之间的双射，故 \(P_\alpha\) 按分支像置换。对每个轨道的一份非负首向量按其稳定子平均再归一。平均非零且仍是首向量，沿轨道搬运得到正交的 \(m=|\mathcal D|\) 份，所张空间承载该置换表示。\(I-Q\succeq0\) 的压缩范数至多这 \(m\) 份的缺额之和，故每个 \(\chi\) 至少有 \(m_\chi\) 个物理零根。总数由 [GAP (11) 矩形版](../physical-gapaudit105/RECTANGLE.md) 至多为 \(m\)，逐字符即等号。

矩阵基态简单且属于平凡表示，[PATH (18)](PATH.md) 给最低簇的电型数 \(\nu_\chi\)。结合普通谱的下端与 [TRANSFER (24)](../physical-segments105/TRANSFER.md) 的下一根，得到原 (Z2)。若只需最低簇，不辨认所有激发态，可在 [RATE §3](RATE.md) 给出的每个 \(R_f\) 非负首向量上重复稳定子平均，再用逐字符块行。这时无需 (27)–(28)。

取 \(G=SU(4)\rtimes C_2\)，非平凡元作复共轭。李代数简单，作用可由 \(SU(4)\) 标准空间的实化再复化实现为酉矩阵群。复共轭对 \(SU(4)\) 的中心非平凡，故为外作用。于是
\[
 F=C_4,\quad P=\Gamma=C_2,\quad Z(G)=C_2,\quad
 m=1,\quad \nu=(4^3+2^3)/2=36 .
\]
三元组用 \((\mathbb Z/4)^3\) 表示，按同时取负作商。中心电群 \(\mathcal Z=C_2^3\) 加 \(2z\)，其轨道按奇偶向量 \(v\in\mathbb F_2^3\) 分类。\(v=0\) 给一个正则轨道，\(\Gamma_f=\Gamma\)。当 \(v\ne0\)，\(\Gamma_f=1\)，且 \(S_f=\langle v\rangle\)，\(a_v\) 是同时取负的元。故每份矩阵本征值的组内电型数为

| 矩阵表示 | 平凡电型 | 每个非平凡电型 | 合计 |
|---|---:|---:|---:|
| 平凡 \(+\) | 8 | 4 | 36 |
| 符号 \(-\) | 0 | 4 | 28 |

例如在 \(+\) 中，非平凡电型有一份来自 \(v=0\)，另有三份来自其核内的非零 \(v\)。在 \(-\) 中要数 \(\chi(v)=-1\) 的四个向量。符号子空间确实非零，可取 \(e^{-\|X\|^2}\operatorname{Im}\operatorname{Tr}X_1^3\)。最低簇中平凡电型的一份能量为零，其余七份和七个非平凡电型各四份落在两个平方根指数界内。这个例子检验了 \(S_f\) 不能与 \(P_f\) 混用，也检验了 (18) 的非平凡陪集。
