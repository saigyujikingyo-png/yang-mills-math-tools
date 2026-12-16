# 用有限组正时词把固定秩上界送回原相

这是第 85 轮 [RANK (73)](../../2026-12-12/physical-cooling85/RANK.md) 在本题所需范围内的另一证明。它只给无界增长，省去空间幂次与斜镜面可和估计。这里的庞加莱作用只在十月原运行给出的无限体积相中使用。

**断言。** 固定同一运行及其提取。设沿该提取的一列原始四维周期 \(R\to\infty\)，在每个所取 \(R\) 上有任意细的原格满足
\[
 S_R(R/2)=\log\sum_a \exp[-(R/2)E_a]\le b_R,\qquad b_R=o(R).
\]
能量为原 \(R^3\) 空间截面的普通转移能量，最低能减为零，保留正转移本征值的全重数。若任一指定支撑相有 \(\mathbf1_{(0,g)}(H_\xi)\ne0\)，则在这些格上 \(N_R(g)=\#\{a:E_a<g\}\) 无界。更精确地，对任意预先固定的 \(n\)，在充分大 \(R\) 和相应充分细的上述格上有 \(N_R(g)^2\ge n\)。

## 1　正能窗有无限秩

挑 \(0<e<f<g_0<g_1<g\)，使 \(\mathbf1_{[e,f]}(H_\xi)\ne0\)。若此投影的像有限维，所有时空平移在其上是彼此交换的酉矩阵，因而存在共同单位特征向量 \(v\)。其平移特征是 \(\exp(i(Et+p\cdot x))\)，\(E\in[e,f]\)。这是十月原件的欧氏坐标配对约定，空间号改变不影响下文。

选空间单位向量 \(d\perp p\) 和沿 \(d\) 快度 \(r\) 的洛伦兹变换 \(\Lambda_r\)。向量 \(U(\Lambda_r)v\) 的平移特征用原特征预合成 \(\Lambda_{-r}\) 得到。在 \(x=d,t=0\) 所在直线上，其频率从零变成 \(-E\sinh r\)，每个 \(r\ne0\) 均与原特征不同。取一个能区分二者的平移，由酉性得两向量正交。这与 \(r\to0\) 时强连续矛盾。这里无须洛伦兹变换保持所选能窗。

可逐项查十月原件（文件哈希见 [清单](sources.sha256)）。

- YM/EveryPhase/Extension.lean 51–80 的 isTheory 涵盖每个角色。YM/EveryPhase/Pack.lean 117–128 把这些角色放在同一分解上。
- YM/Fields/System.lean 92–135 给作用的乘法、等距、强连续和谱条件。YM/Spectral/Frequencies.lean 65–68 用同一个四动量投影测度给出平移特征函数。极化即得平移算子的谱积分，故它们与时间坐标的谱投影交换。
- YM/Mink/Poincare.lean 32–58、73–95 是半直积和拓扑。YM/Mink/Boost.lean 41–46、92–112 直接给出连续的双曲旋转、逆和时空两分量。
- YM/EveryPhase/Projection.lean 20–25、91–103 的满射等距附着及热二次型把 \(H_\xi=p_{\rm time}\) 与整个反射空间的热算子对应，双线性式用极化即得。

## 2　只须两个固定时距

取 \(0\le\varphi\le1\) 连续紧支于 \((0,g_0)\)，在 \([e,f]\) 上恒为一。由上节及 YM/Hilbert/Kolmogorov.lean 34–38、YM/OS/Schwinger.lean 79–82 的稠密性，给任意 \(n\)，有 \(n\) 个有限正时词 \(W_i\)，使
\[
 G^\xi_{ij}=\langle W_i,\varphi(H_\xi)W_j\rangle_\xi
\]
正定。事实上若所有这类像的张成维数小于 \(n\)，取闭包也如此，抵触 \(\varphi(H_\xi)^{1/2}\) 的无限秩。因分离点核连续，可作足够小的时间扰动和嵌套格逼近，让每个词内部的各点严格有序并同在一个固定粗格。每个词的所有点都严格落在某个公共 \((0,w)\) 内，\(w\) 可取正整数。

对其他相 \(\zeta\) 使用相同的词。每个
\(\langle W_i,e^{-aH_\zeta}W_j\rangle_\zeta\)（\(a\ge0\)）都是一个分离反射词读数。YM/Phase/Mixture.lean 78–116 的 weak、receives、support、barycenter 给连续性、满支撑和精确重心。紧性在 \(a=0\) 给出各词范数的一致上界。将 \(\varphi(E)\) 写成 \(z=e^{-E}\) 的连续函数，补上 \(z=0\)，再作一致多项式逼近，得 \(G^\zeta\) 连续。故在 \(\xi\) 的某个正测度邻域有 \(G^\zeta\ge c_0 I_n\)，别处也半正定。于是混合热矩阵满足
\[
 Q(a)_{ij}=\int\langle W_i,e^{-aH_\zeta}W_j\rangle_\zeta\,d\mu(\zeta),
 \qquad Q(a)\ge c e^{-g_0a} I_n,\qquad c>0.
\]
未对不同相的 Hilbert 空间作公共坐标选择。

固定正整数 \(u=2\)，写 \(C=\operatorname{Tr}Q(u)\)。选正整数 \(t\) 大到
\[
 (C+1)e^{-g_1t}<\tfrac14 c e^{-g_0(u+t)}.
\]
此后 \(n,W_i,w,u,t\) 都不随原盒增长。记 \(b=c e^{-g_0(u+t)}\)。只需在 \(a=u,u+t\) 两处用**同一组**带内有界格函数 \(V_i\) 逼近各项，误差小于 \(\min(1,b)/(4n)\)。这样
\[
 \operatorname{Tr}Q_R(u)\le C+1,\qquad Q_R(u+t)\ge(3b/4) I_n.       \tag{1}
\]

## 3　为何可用同一组有界带函数

这里细化 [第 84 轮 WINDOW §1](../../2026-12-12/physical-audit84/WINDOW.md) 的多词版本。要求是固定有限张表的近似，格函数的上界允许依赖每个预先选定的量。

1. 原词按 YM/Euclid/Lift.lean 61–72 选实际标签代表。网格上的负半边取真正的共轭反射，YM/Extraction/Pairs.lean 17–19 的 reflectedK 给出标签与格配置反射的逐点恒等式。对足够大原周期，所有槽均离外缝一段正距离。只检查两个不同半带的乘积，不需同位置的二矩。
2. YM/Nonperturbative/Continuum.lean 28–47 给同一族的 Ordered 与 PositionsUV。YM/FullVolume/Profiles.lean 25–36 包含无碰点位置的固定周期极限。YM/FullVolume/Discrete.lean 48–52、YM/FullVolume/Literal.lean 的 genuine 在所有周期上给分离槽的一阶格差分上界。取各张有限表中的最小分离距离 \(r>0\)。在每一组位置附近取足够小的光滑单位质量涂抹，位置沿坐标链移动时保持 \(r/2\) 分离。差分界给点值与离散涂抹之差 \(O(\text{邻域直径})+o_N(1)\)，零阶界吸收涂抹质量误差。先选邻域直径，再用有序极限识别，再用目标核连续性。由此原点值对任给误差，均在充分大周期和按该周期充分细的格上达到。该论证容许反射前后某些坐标相等。
3. YM/FullVolume/Cross.lean 63–77 的 Run.again 在同一运行上给 Ties.control、tabs、scrim。这里只取前一份 Ties，不使用该引理另带的提取存在性。设一张表内的最大槽数为 \(l\)。先定一层棋盘边 \(a_j<r/4\)，再取公共 \(J\ge j\) 使 \(6l a_J<a_j\)，并让第 \(J\) 层小室完全留在正带或负带内，\(J\) 覆盖所有选定的标签层。YM/Extraction/Center.lean 38–42 的 Wcmain 与 YM/Overlay/Supplier.lean 66–85 的 clear_interior 给原槽根上界 \(B\) 和内支撑，对此固定 \(J\) 及全部充分细的 \(N\) 可同时用在各周期。
4. 对任意小的根误差 \(\epsilon>0\)，先用原运行的 tabs 选可打开的中间层 \(m_0\ge J\)。YM/MergeProof/South/Dine.lean 的 dine 和 FinalG.lean 55–72 **取实部前**给每个固定原槽一个复有界内支撑近似。具体地在该证明中固定 \(J,m_0\)，取 \(k\ge m_0\) 足够大，误差上界是常数乘
\[
 \exp[-(\log d_k)/8+2\,{\rm columnLogs}(k)] .
\]
这里用 YM/Bid/Loan.lean 130 的 gainChart、YM/Work/D01.lean 21–36 的列费用和 \(\log{\rm columns}(k)\le{\rm columnLogs}(k)\)。达到目标后固定这个 \(k\)，取 \(N>k\)。有限个槽可各选 \(k\) 再取阈值最大值。各近似的点态上界可以极大，仍与 \(R,N\) 无关。对每个原格、每个槽原型只选一次，其他出现一律用它的实际平移或共轭反射。
5. 逐张表照 YM/FullVolume/Cohort.lean 17–66 的 staff、cohort 证明平移大棋盘，使每个槽距离室边至少 \(3a_J\)。因为 \(6la_J<a_j\) 可同时躲开各方向的禁区，分离条件使各槽进不同室。staff 用逆定向、共轭和原根上界把指定的槽送进该室。望远镜展开置换误差，在一项里一个因子根至多 \(\epsilon\)，其余的根由三角不等式至多 \(B+\epsilon\)。planted 的乘积界给每张表总误差至多 \(l\epsilon\max(1,B+\epsilon)^{l-1}\)。此处直接用固定 \(J\) 的布置，免去把只在某一层选好的近似误当作对每一层均已选好。不同表可以用不同棋盘平移去估计，所估计的带函数始终相同。

把正带内各近似相乘，得 \(\|V_i\|_\infty\le M\)，\(M\) 与 \(R,N\) 无关。把逼近误差在原点值极限和置换误差之间分配即可得 (1)。全部这些估计只要求相应有限表，故共用充分大原周期及其相应网格阈值。

## 4　正负跃迁都保留

带宽 \(w\) 的插入算子记为 \(C_i\)，已减去普通真空能。Wilson 实转移核逐点非负，插入后核的模不超过 \(M\) 倍未插入核，故 \(\|C_i\|\le M\)。两端正空隙将其压到正谱，Gauss 投影也不增范数。正确的有限圈展式是
\[
 Q_R(a)=\frac1{\mathscr Z_R(R)}
       \sum_{p,q} e^{-(R-2w-a)E_p-aE_q}\, z_{pq}z_{pq}^*,
 \qquad
 \mathscr Z_R(v)=\sum_p e^{-vE_p}.
\]
按 Gram 矩阵的复共轭约定 可取 \(z_{pq,i}=\overline{\langle q,C_i p\rangle}\)，故 \(\sum_q\|z_{pq}\|^2\le nM^2\)。两个时距都严格为正，另一空隙最终也为正。直接在 \(Q_R(u+t)\) 分类。

- 若 \(\omega=E_q-E_p\ge g_1\)，这些项的迹至多 \(e^{-g_1t}\operatorname{Tr}Q_R(u)<b/4\)。
- 对 \(E_p\ge g-g_1\) 的项，不论 \(\omega\) 符号，迹至多
  \[
   nM^2\exp\left[b_R-(R/2-2w-u-t)(g-g_1)\right]=o(1).
  \]
  这里 \(\mathscr Z_R(R)\ge1\)，舍去了 \(e^{-(u+t)E_q}\le1\)。
- 剩下的 \(E_p<g-g_1\) 和 \(\omega<g_1\) 给 \(E_q<g\)。由 (1) 及上面两次扣除，这个正和仍有最小本征值至少 \(b/4\)。它最多是 \(N_R(g)^2\) 个秩一矩阵的和。故 \(N_R(g)^2\ge n\)。

这证明断言。特别地，在 [INPUT](INPUT.md) 的固定 \(k\) 上界下只须一次选择 \(n=k^2+1\)。各相的见证、时间、带宽和格阈值都可随相而变，排除的谱窗 \(g\) 对所有相相同。无需先把单个相判为正测度，也未把混合热迹等同于原格热迹。
