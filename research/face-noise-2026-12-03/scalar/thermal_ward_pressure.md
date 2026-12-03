# 原 Wilson 立方体中，固定正能差窗至少携带多少个独立传播方向

设原四维周期 \(SU(2)\) Wilson 立方体的物理边长为 \(P\)，格距为 \(a\)，\(L=1+P/\ell\)，其中 \(\ell>0\) 是固定参考长度。所有体积结论先取十月构造在固定 \(P\) 的格距极限，随后沿选定体积子列增大 \(P\)。在原构造支撑的任一纯相 \(i\)，记 \(\Delta_i=\inf\operatorname{spec}(H_i|_{\Omega_i^\perp})\)。以下推导给原等边盒的热能级差一个可用三次测量检验的结论，也给出只数固定物理能窗的质量隙充分条件。[原来的极限](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L23-L39)

**结论。** 给定 \(k=2^j\) 和物理能量 \(E>k\Delta_i\)，可以选一个固定局域词、若干固定物理时距及 \(0<d<E\)。在原等边热圆中以位置平均制备 \(k\) 簇，将其传播向量投影到 \(d<E_{\rm in}-E_{\rm out}<E\)。这部分权重有严格正的下界，其归一化密度矩阵 \(\rho\) 在 Hilbert–Schmidt 空间满足
\[
             -\log\|\rho\|_{\rm op}
               =3k\log L+O(1),\qquad
             -\log\operatorname{Tr}\rho^2
               =3k\log L+O(1).                                          \tag{1}
\]
这里的密度矩阵由实际场词产生，端点热权仍是原 Wilson 热权。因而任何秩 \(o(L^{3k})\) 的子空间至多接收 \(o(1)\) 的归一化权。在任何哈密顿量本征基中，这也控制任意挑选的 \(o(L^{3k})\) 个跃迁矩阵元。能差和两个端点的共同绝对能量在这里有不同的含义，原结论允许两端同处高能。对只采用已识别的应力迹 \(\Theta\) 的版本，可把 \(\Delta_i\) 换成它在指定相的连通谱边 \(m_{\Theta,i}\)。原构造的非零短距迹两点保证这个数有限。[真实迹场及其非平凡性](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/TraceBridge.lean#L24-L40) · [正能谱上的局域场词](phase_ir_transfer.md)

## 将原圆的零能差与固定正能差分开

在规范物理 Hilbert 空间记一步正转移为 \(T\)，\(N=P/a\)，\(Z_N=\operatorname{Tr}T^N\)。记 \(Y=\prod_{\alpha=1}^3(1-\tau_{b_a e_\alpha})^{6k+2}F\)，其中 \(ab_a\to h_0>0\)，\(F\) 是小正时间盒中严格分离的场词或其有限线性组合。选取前一阶段的 \(k\) 个宏观空间盒，沿第一空间轴的间距至少为 \(c_k P\)，其中 \(c_k>0\)。每盒有 \(M\asymp_k L^3\) 个固定物理网距的位置。配置 \(\boldsymbol x\) 各选一个位置，\(B_{\boldsymbol x}\) 是相应的 \(k\) 个 \(Y\) 或反射 \(Y\) 在一个原时间带中的乘积。所有带宽相同，可在两端预留固定正空隙。写 \(w\) 为以细格步计的带宽，\(s=ah\) 为两个带间的物理空弧，
\[
 V_{\boldsymbol x}(s)=Z_N^{-1/2}T^{h/2}B_{\boldsymbol x}T^{(N-2w-h)/2},
 \qquad C_{\boldsymbol x}(s)=\|V_{\boldsymbol x}(s)\|_{\rm HS}^2 .
\]
在能量本征基，\((j,l)\) 矩阵元的平方作为参考时距的正权，改变 \(s\) 时乘以 \(\exp[-(s'-s)\omega]\)，其中 \(\omega=E_j-E_l\)。允许 \(B_{\boldsymbol x}\) 为复带核。各次测量取同一有限格的实际整数空弧，所有固定物理时距均可依次逼近。[真实 Wilson 转移](https://doi.org/10.1007/BF01614090) · [规范理论热应力谱的原始研究](https://arxiv.org/abs/1002.3343)

记 \(G_{Y,\xi}(s)=\langle [Y]_\xi,e^{-sH_\xi}[Y]_\xi\rangle\)，\(\bar G_Y=\int G_{Y,\xi}\,d\alpha(\xi)\)。以 \(\mathcal A_{a,P}(s)=M^{-k}\sum_{\boldsymbol x}C_{\boldsymbol x}(s)\) 表示全体平均。递归空间反射给 \(\liminf_P\liminf_a\mathcal A_{a,P}(s)\ge\bar G_Y(s)^k\)。另一个方向有下列上界，对每个固定 \(s\ge s_0>0\) 成立，
\[
 \limsup_P\limsup_a\ \sup_{\boldsymbol x} C_{\boldsymbol x}(s)
       \ \le\ K_{k,F,s_0}\left(\int |G_{Y,\xi}(s)|^2 d\alpha(\xi)\right)^{1/2}.
                                                                         \tag{2}
\]
常数可以用于所有这些 \(s\)。对 \(k=1\) 直接用 \(\bar G_Y\) 和 Cauchy–Schwarz。对 \(k\ge2\)，用第一空间轴作转移方向，把最左盒中的 \(A_s=(\Theta_tY)\tau_sY\) 与其余盒切成两带。可取最左盒是原始 \(Y\) 的未反射副本。该盒中的共同横向位移也从它的反射自配对中消去。两带间的内空弧为宏观长度，整个构型沿该轴的跨度小于 \(P/4\)。

具体地，以 \(w_A,w_D\) 为两带的细格宽度，\(u,v\) 为内外空弧，\(N=u+v+w_A+w_D\)。置 \(c_A=N-2w_A,\ c_D=N-2w_D\)。在轴向转移的本征展开对两带矩阵元用 Cauchy–Schwarz，将 \(2u\) 分给两份正配对，各取 \(u_A,u_D\)，其中 \(u_A\) 是 \(2u c_A/(c_A+c_D)\) 的最近整数，\(u_D=2u-u_A\)。剩下的 \(c_A-u_A,c_D-u_D\) 之和为 \(2v\)。四段长度均超过任意先固定的物理间隔 \(r\) 所对应的格步，只需随后令体积充分大。两带自己的正配对在空弧长上分别对数凸，可各自取固定间隔 \(r\) 的两个端点上界。

余下多盒带的端点配对由分离矩一致控制。两份空间镜像之间隔至少 \(r\)，同一原时间侧的不同宏盒沿第一轴隔开，原时间两侧之间至少相隔 \(s_0\)。对 \(r\ge r_0>0\) 这些界可取同一常数。孤带的两个端点则是原单个 \(A_s\) 与其空间反射的四词矩，切口方向可互换。固定 \(r,s\) 后其原两次极限存在。在连续混合表令 \(r\to\infty\)，每相沿该空间轴的正半群趋向其唯一真空投影，两个端点都趋于 \(\int|\omega_\xi(A_s)|^2\,d\alpha=\int |G_{Y,\xi}(s)|^2d\alpha\)。端点的规范反射同时作用于标签和配置。可由固定缓冲的反射范数与 Cauchy–Schwarz 得可积控制。由此得到 (2)。每相空间平移差均使 \(\omega_\xi(Y)=0\)。再送 \(s\to\infty\)，右边因谱定理和控制收敛趋零。这里依次完成固定 \(r,s\) 的原格极限、空间聚类、长时间极限。[实际全位置分离矩](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Literal.lean#L58-L62) · [逐配置的空间反射](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L14-L17) · [原格上的递归反射、几何及 Gram 行和](thermal_multicluster_rank.md)

选 \(\epsilon<E/k\)，使某个 \(Y\) 在指定相的 \((0,\epsilon)\) 有正谱权。这由固定小盒词的稠密性、空间差乘子对非真空谱零核得出。取该开窗中一个非负连续紧支撑能量测试，字符读数连续及相测度满支撑使混合读数也为正。于是 \(\bar G_Y(s)\ge c_0e^{-\epsilon s}\)。对指定的非平凡迹亦可用正时间连通迹两点 \(G_\Theta\) 取得一个可测阈值。固定 \(0<t_1<t_2\)，有 \(m_{\Theta,i}\le \log[G_\Theta(t_1)/G_\Theta(t_2)]/(t_2-t_1)\)。保留有限阶空间差不改变其正能谱边，因为对应的空间动量零集是可数张平面。[逐相支撑的正谱测试](phase_support.md) · [滤波后的谱稠密性](phase_ir_transfer.md)

在 \(s_1\) 记全体宏盒正能差测度为 \(\mu_{s_1}\)，此处“正”指权重，\(\omega\) 可正可负。任意 \(s_0<s_1<s_2\) 都有有限格界
\[
 \mu_{s_1}((d,E))\ \ge\
 \mathcal A(s_1)-e^{-(s_1-s_0)E}\mathcal A(s_0)
                 -e^{(s_2-s_1)d}\mathcal A(s_2).                         \tag{3}
\]
高于或等于 \(E\) 的部分用早时值，低于或等于 \(d\) 的部分用晚时值。先选充分大的固定 \(s_1\)，使 Jensen 给的 \(c_0^k e^{-k\epsilon s_1}\) 压过第一项损失，差额为 \(c_1>0\)。再用 (2) 选充分大的固定 \(s_2\)，使晚时上界小于 \(c_1/(4e)\)。取 \(0<d<\min\{E,1/(s_2-s_1)\}\)。这时 (3) 的迭代下极限严格为正，包含整个热反向弧、相同能级和趋零劈裂。证明只使用一个原热圆上三种固定的物理分离。

实际测量还可用更紧的三时距界。写 \(u=s_1-s_0,\ v=s_2-s_1\)，取 \(A,B>0\) 解 \(Ae^{ux}+Be^{-vx}=1\) 在 \(x=d,E\) 的两个方程。令 \(h(x)=1-Ae^{ux}-Be^{-vx}\)，\(h_*=\max_x h(x)>0\)。严格凹性给 \(h(x)/h_*\le{\bf1}_{(d,E)}(x)\)，因此可用 \([\mathcal A(s_1)-A\mathcal A(s_0)-B\mathcal A(s_2)]_+/h_*\) 下界窗权。若三时距等距 \(u=v\)，则 \(h(x)=1-\cosh(u(x-(E+d)/2))/\cosh(u(E-d)/2)\)。该检验只需正谱权和真实时间步，不要求能量关于零对称。

## 传播方向的计数和原圆的微正则条件

保留各盒在其余两轴也互隔 \(\delta P\) 的配置，记集合为 \(\mathcal G_\delta\)。坏配置的比例为 \(O_k(\delta)+O_k(P^{-1})\)，它们的时距 \(s_1\) 对角矩一致有界。选一个充分小的固定 \(\delta\)，则 (3) 的正下界在好配置中仍有固定正的一部分。令 \(\Pi_{d,E}\) 为 Hilbert–Schmidt 空间中 \(X\mapsto HX-XH\) 在 \((d,E)\) 的谱投影，并定义
\[
 S=M^{-k}\sum_{\boldsymbol x\in\mathcal G_\delta}
             |V_{\boldsymbol x}(s_1)\rangle\langle V_{\boldsymbol x}(s_1)|,\quad
 A_I=\Pi_{d,E} S\Pi_{d,E},\qquad \rho=A_I/\operatorname{Tr}A_I .
\]
正下界给 \(\operatorname{Tr}A_I\ge c>0\)，体积充分大后在各自充分细的原格上成立。各几何组的 Gram 绝对行和一致有界，好组的数目只依赖 \(\delta,k\)，故 \(\|S\|_{\rm op}\le K_{\delta,k,F} M^{-k}\)。另一方面，\(\operatorname{rank}A_I\le M^k\)。对所有归一化正矩阵，\((\operatorname{rank}\rho)^{-1}\le\operatorname{Tr}\rho^2\le\|\rho\|_{\rm op}\)。这给出 (1) 及 \(\operatorname{Tr}(Q\rho)\le K (\operatorname{rank}Q)L^{-3k}\)。秩界可用于任意正交投影 \(Q\)，允许酉混合不同的跃迁元。各常数针对固定 \(k,E,F,s_1\)。真正的 Gibbs Rényi 熵由无源热迹给出，两种熵考察不同的状态。[原圆多簇 Gram 的体积一致界](thermal_multicluster_rank.md)

在给定的有限格也能检验窗口纯度。只对好配置作相同的 \(M^{-k}\) 加权，三次测量给 \(\operatorname{Tr}A_I\) 的下界 \(c_{\rm obs}>0\)。正交压缩在 Hilbert–Schmidt 范数上收缩，故
\[
 \operatorname{Tr}\rho^2
 \le \frac{M^{-2k}}{c_{\rm obs}^2}
       \sum_{\boldsymbol x,\boldsymbol y\in\mathcal G_\delta}
            |\langle V_{\boldsymbol x}(s_1),V_{\boldsymbol y}(s_1)\rangle|^2 .
\]
右边每个交叉 Gram 都是同一等边 Wilson 盒上的分离场矩，其绝对值平方可用两份独立样本估计。这个有限格公式同时给出窗内有效秩的下界。

该结论还给一项只涉及原正方体的能级检验。以 \(\gamma_{a,P}=e^{-PH}/\operatorname{Tr}e^{-PH}\) 表示它的 Gibbs 态。在任何能量本征基选一个指标集合 \(J_{a,P}\)，要求 \(\gamma_{a,P}(J^c)\) 在原先后极限趋零。记
\[
 n_J(E)=\#\{(l,j):l\in J,\quad 0<E_j-E_l<E\}.
\]
固定 \(E>k\Delta_i\)，必有 \(\liminf_P\liminf_a n_J(E)/L^{3k}>0\)。实际上，对外端 \(J^c\) 投影，同一原圆、每个带两端留正缓冲的四词 Cauchy–Schwarz 界给总权至多 \(K_{k,F,s_1}\sqrt{\gamma_{a,P}(J^c)}\)。四个多簇词仍是固定的 \(4k\) 个局部词，所有插入保持物理分离。限制到 \(J\) 后的差能窗因此仍携带固定正权，可应用 (1) 的任意子空间秩界。这一结论也允许 \(J\) 在每个阈值上重新选取。[同一原盒中谱投影的四词估计](thermal_purity_transfer.md#只用同一物理立方体的分离场)

例如取 \(E_j^{\rm cut}=2^j g\)，其中 \(g>0\) 固定。若对一列无界的 \(j\)，各自存在上述 \(J\)，使 \(n_J(E_j^{\rm cut})/L^{3\cdot2^j}\) 的原先后下极限为零，则 \(\Delta_i\ge g\) 对每个支撑相成立。事实上其中**任何一个**成功的 \(j\) 已足够，考察序列便于用能量计数的渐近斜率。若原圆热端可以以概率 \(1-o(1)\) 限在 \([0,\eta_{a,P}]\)，且 \(\eta_{a,P}\to0\)，一个更便于上估的数量是 \(N(\eta_{a,P})N(E_j^{\rm cut}+\eta_{a,P})\)，其中 \(N(x)\) 是全部物理通量扇区的 \([0,x]\) 秩。还可对任意热能带 \(J\) 使用它与高出至多 \(E_j^{\rm cut}\) 能带的秩之积。共同的能量平移在 \(n_J\) 中精确消去。这里的待证输入是原圆的热分位数与选定有限窗的态数。在这些数据缺乏时，(1) 依然约束有正固定能差的原圆传播。

**如何由压力给热端定宽。** 原构造中的 \(N\) 可被 4 整除。用同一空间、同一裸耦合及同一每步归一，在三个长圆上量取
\[
 \Xi_P=\frac{Z_{N/2}Z_{3N/2}}{Z_N^2}
       =\mathbb E_{\gamma_P^{\otimes2}}
                   \exp\!\left[\tfrac P2(H_1-H_2)\right]\ge1 .
\]
取原热能分布的任一中位数 \(m_P\)。在 \(H_1>m_P+r\) 事件上让独立的 \(H_2\le m_P\)，后者概率至少 \(1/2\)。交换两份作同样估计，得到
\[
       \gamma_P(|H-m_P|>r)\ \le\ 4\Xi_P\,e^{-Pr/2}.                     \tag{4}
\]
所以只要 \(\log\Xi_P=o(P/\ell)\)，就可取 \(r=(2/P)[\log(4\Xi_P)+\sqrt{P/\ell}]\to0\)，用 \(J=[m_P-r,m_P+r]\) 实现上段所需的热概率。此时两个要数的区间为 \([m_P-r,m_P+r]\) 与 \((m_P-r,m_P+r+E]\)，允许热能中位数随截止变化。若以谱函数将正转移连续插值，精确有
\[
 \log\Xi_P=\int_{-P/2}^{P/2}(P/2-|u|)
                      \operatorname{Var}_{\gamma_{P+u}}(H)\,du .
\]
这是对数配分函数的二阶差，公共真空能和整体热重数均消去。和微正则计数联用时，它只要求三个物理长度与原立方边长成比例的无源配分函数。把连续真空的应力生成元进一步换成有限周期裸 \(T_{44}\) 关联需要相应的有限温 Ward 归一；式 (4) 可直接从三个 Wilson 积分使用。[有限温总动量与应力 Ward 关系的原始研究](https://arxiv.org/abs/1011.2727) · [原周期格子的整除性质](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L67-L76)

作为条件范围的检验，取周期三维盒中的一个质量 \(m>0\) 的自由标量，在每个有限空间盒另张量一个真空和 \(D_P=\lceil e^{P^{3/2}}\rceil\) 个能量为 \(P\) 的态，采用固定单位。附加一步转移可取 \(\Pi+e^{-aP}(I-\Pi)\)，\(\Pi\) 是 \(D_P+1\) 个点均匀常向量的投影，矩阵严格正。原 \(P\) 热圆上附加因子的真空外概率至多 \(D_Pe^{-P^2}\)，标量真空外概率也趋零。选择联合真空为 \(J\)，对固定 \(E\) 及 \(P>E\)，有 \(n_J(E)\le C_E P^{3\lfloor E/m\rfloor}\)。在严格能窗 \(E=km\) 中至多 \(k-1\) 个粒子，故 \(n_J(km)=O_k(P^{3(k-1)})\)，临界判据恰给 \(m\)。但在任意固定 \(C\) 的对数时间圆上，附加因子本身的对数热迹至少 \(P^{3/2}-CP\log L\)。这个正转移例子展示两种充分条件的逻辑范围。附加态是人为设置的自由度。

附带脚本在复带核的有限热谱上得到三时距插值下界 \(0.056108247\)，精确窗权为 \(0.308006086\)。在 \(64^4\) 的有质量自由高斯格用四维周期传播核直接计算，固定原时间间隔为 4 时，空间反射四点除以时间两点的平方，在横向间隔 \(3,8,20\) 时依次为 \(18.812534,\ 1.00049562,\ 1.00000000071\)。两个分离盒各两个位置的可解有限热模型对严格正窗给纯度 \(1/4\)。实际 Wilson 条件中的微正则上界仍需该理论自己的动力学证明。[确定性复算](thermal_ward_pressure.py)

## 研究交接　用同扇区热纯度检验真空正能窗

在同一个固定扇区取有限热迹 \(Z(T)=\operatorname{Tr}e^{-TH}\)、单重真空 \(\Omega\) 和该扇区内的局域自伴探针 \(\|O\|\le1\)。令 \(C_T(s)=Z(T)^{-1}\operatorname{Tr}(e^{-(T-s)H}Oe^{-sH}O)\)。若使用连通相关，减去的常数在组合中抵消。取 \(m,h>0\)、\(0\le t<t+2h<T\)，置
\[
 q=e^{-mh},\qquad K=(1-q)^2/4,\qquad
 B_T=(1+q)C_T(t+h)-qC_T(t)-C_T(t+2h).
\]
给定同扇区纯度下界 \(0<u\le Z(2T)/Z(T)^2\)，由真空出发的开窗谱权满足
\[
 w=\big\|\mathbf1_{(0,m)}(H-E_0)\,O\Omega\big\|^2
 \ \ge\ \max\!\left\{0,\frac{B_T/K-(1-u)}{u}\right\}.
\]
因此检出条件是 \(B_T>K(1-u)\)。过线即说明该探针在真空之上、能量严格小于 \(m\) 处有谱权。纯度下界太低时，这一检验可能失去分辨力。[同扇区纯度的格点研究](mixed_paired_center_temper.md)

在有限热圆上，先用 `thermal-geometry` 检查前向读数能否为正。将自伴探针的正反跃迁配对，得到必要条件 \(T/h>2t/h+1+2/(1-q)\)。取 \(T=6h,t=h,q=1/2\)，任意此类探针的总体 \(B_T\) 都非正。此时 \(h,2h,3h\) 恰为 \(T/2-2h,T/2-h,T/2\)，可对同三个关联使用 `spectral-window --midpoint`。中点核在 \(0<|\omega|<m\) 内为正，从热跃迁推到真空窗权仍须同扇区纯度校正。六格二能级对照给出真空窗权下界约 \(0.0951\)。原 \(12^3\times6\) Wilson 档案的八链十六份构型经中点检验仍未检出。单盒、单探针的这一负读数允许窗内有谱权。若进一步比较纯相，`phase-coverage` 使用逐相空间聚类得到的同相二阶矩，各阈值须沿用同一相测度。[热圆几何、档案复算与四维两点函数反例](thermal_local_spectral_window.md) · [固定工具版本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/commit/2a329e2ec13493f326446c6a7910b5469bce3b4e)

对从 \(i\) 到 \(j\) 的跃迁，令 \(\omega=E_j-E_i\)。三时距核为 \(k(\omega)=e^{-t\omega}(1-e^{-h\omega})(e^{-h\omega}-q)\)，只在 \(0<\omega<m\) 为正，其上界为 \(K\)。每行的总探针权重为 \(\sum_j|O_{ji}|^2\le1\)。真空行遂有 \(B_\Omega\le Kw\)，激发行各自至多为 \(K\)。热概率 \(p_i=e^{-TE_i}/Z(T)\) 满足 \(p_0\ge\sum_i p_i^2\ge u\)，故 \(B_T\le p_0B_\Omega+(1-p_0)K\le uB_\Omega+(1-u)K\)，得到上述界。

侧会话报告，原三时距谱窗函数复得上节的 \(0.056108247\) 与 \(0.308006086\)。在 3600 个有理有限谱对照中，145 例出现 \(B_T>0\) 且 \(w=0\)，加上纯度校正后未出现误报。侧会话另用 Lean 4.32.0 从标准输入导入 YMTools，核验了核上界、窗外符号、热误差预算及有限谱纯度分子四项算术，未使用 sorryAx。三维空间自由标量格上，取中心探针 \(\sin(\phi(x+e)-\phi(x))\)、\(a=1,L=128,t=28,h=4,m=1/4\)。无质量场的 \(B_\Omega\) 在全周期和全 Dirichlet 空间边界下分别为 \(3.7513\times10^{-9}\)、\(3.7442\times10^{-9}\)，本征质量 \(1/2\) 时两者均为负。纯电 \(SU(2)\) 方环的 \(C_p(t)=e^{-6t/\tau}/4\) 在两种边界下亦给出同一阈值。[纯电方环对照](flux_semigroup.md)

应用到各向同性四维 Wilson 理论时，应对 \(B_T\) 与纯度使用联合有效的单侧误差控制。在固定物理 \(t,h,m\) 与同一探针下，先取格距极限，再按原构造提取大体积极限。若校正后的真空三时距组合保留严格正余量，且三项真空相关均匹配到指定相，则能在该相排除候选下界 \(m\)。目前交接中的正例均来自对照模型，真实四维 Wilson 低能窗仍待检验。
