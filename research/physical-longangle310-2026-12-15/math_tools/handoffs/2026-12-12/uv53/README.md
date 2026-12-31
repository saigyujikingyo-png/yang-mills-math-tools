# 第 52 轮增补　有界局域插入怎样把原热圆的指数率传给每个相

**可证明的归约。** 取 October 构造选定的同一条 Wilson 轨迹，物理周期为 $P=P_p$，物理格距为 $a_N$。固定一个有内点的小盒。若盒内一组有界局域探针的时间差在原热圆对面的反射自配对以共同的物理率 $g>0$ 衰减，则所有支撑相在 $0<E<g$ 都无谱，包含指定相。只需先对每个固定 $P$ 取 $N\to\infty$ 上极限，允许每个固定探针有自己的有限前因子。对基本表示 $SU(2)$，探针还可缩为**每个固定粗层上的单条闭走线**，允许自交、回走和重复。每层使用原 Wilson 律的精确 RG 推送。

下文给出有界代理、棋盘误差和极限次序的证明。指数衰减仍是待证的红外输入。本文是对[固定源码][oct]的纸面推导，新增的蕴涵未在 Lean 中形式化。

## 1　可直接使用的长时距条件

采用 $a_0=1$ 的单位，时间写在最后一维。固定
\[
 O=(-1/8,1/8)^3\times(3/8,5/8),\qquad
 O'=(-1/4,1/4)^3\times(1/4,3/4).
\]
取 $O$ 中时刻严格递增的任意有限点词 $F$，使用任意阶的固定复标签。证明全谱结论时，只需每一级的一组基以及点集 $\bigcup_b a_b\mathbb Z^4$。将每个位置用趋向它的细格点代表，嵌套格上的位置在对齐后取原点位。各槽用同一 $R$ 的[真实平移][literal]，所得细格乘积记为 $F_{N,p}$，$\tau_s$ 为真实时间平移，$\Theta$ 为通过时刻零的站点镜面反射并复共轭。以 $\omega_{N,p}$ 记原 Wilson 律，定义
\[
 Y(B)=(1-\tau_1)B,\qquad
 Q_{N,p}(B,s)=\omega_{N,p}\big[(\Theta Y(B))\,\tau_sY(B)\big],
 \qquad D_P=P/2-2 .
 \tag{1}
\]
$Y(B)$ 的热均值为零。$P$ 为四的倍数，$a_N^{-1}$ 为整数，所以 $D_P/(2a_N)$ 在所有层都是整数。$B$ 支撑在 $O'$ 时，$Y(B)$ 可由中心在 $1$、半宽 $3/4$ 的带读取。将两份各向外移 $D_P/2$ 后，中心恰在 $\pm P/4$，两条空弧长度各至少 $P/2-3/2$。此处 $P$ 足够大。[原周期和细化约定][scale]

对每个这样的 $F$ 和任意 $0<\epsilon<1$，第 2 至 3 节构造一族可随 $N,p$ 变化的原格有界规范不变函数 $B^\epsilon_{N,p}$，支撑在 $O'$，$\|B^\epsilon_{N,p}\|_\infty\le M_{F,\epsilon}<\infty$。对于所有充分细的格距和大盒，同时有
\[
 |Q_{N,p}(B^\epsilon_{N,p},s)-Q_{N,p}(F_{N,p},s)|\le\epsilon
 \quad(0\le s\le D_P,\ s/a_N\in\mathbb N).
 \tag{2}
\]
**所需长时距条件**仅为沿原体积抽取的大盒，在上述每个固定精度的代理族上
\[
 \limsup_{N\to\infty}Q_{N,p}(B^\epsilon_{N,p},D_P)
 \le C_{F,\epsilon} e^{-gP/2}.
 \tag{3}
\]
$C_{F,\epsilon}$ 与 $N,p$ 无关，可依赖所选代理。只需任意小精度列和每组探针对应的无界体积子列。允许右端先有固定 $P$ 时趋于零的附加误差。第 4 节证明 (3) 足以得到全相隙。第 5 节给出固定粗格单条闭走线的条件。第 6 节再给出只用局部极限的条件，其中 (18) 只比较两个固定时距的反射矩阵，(20) 对每份固定词和时移表只需固定维数，允许任何正幂的格距误差。第 7 节的 (21) 给出逐词充要条件，(23) 用一列有限矩阵读出共同隙阈值。

若对相对两带的有界中心化函数已有真正物理距离的最大相关界，(3) 立即成立。条件期望在 $L^2$ 收缩，每份 $Y$ 的普通范数至多 $2M_{F,\epsilon}$。若另有固定盒下概率趋零的坏集，只要实际协方差余项在固定 $P$ 时趋零，(3) 仍可使用。仅有某个辅助测度下的坏集概率并不能自动保证这一点。

## 2　源自同一轨迹的复标签代理

[公开见证][headline]选择 [`Independent.fundedRun`][run]，其 [`continuum_with_position_tests`][contin] 给出同一家族的全格距点核及原体积抽取。对**这个** $R$ 使用 [`Run.again`][again]。所得 `Ties.control` 是 `Wcmain`，`Ties.tabs` 和 `Ties.scrim` 正是下述 `dine` 的两个额外输入。这里使用简群假设。没有另选一条满足方便估计的轨迹。

以 $T_J$ 表示以原点为中心、边长 $a_J$ 的细格棋盘，$J\le N$。实际每边有 $a_J/a_N$ 个细格点，为奇数。各方向格点距中心至多 $(a_J/a_N-1)/2$。写
\[
 r_J(Z)=
 \left|\omega_{N,p}\left(\prod_{v\in T_J}\operatorname{copy}_v Z\right)\right|^{1/\#T_J},
 \qquad \#T_J=(P/a_J)^4.
\]
`copy` 含各向格反射及奇次反射的复共轭。`Interior` 要求规范不变、Borel 可测、只读室内链接和单盒有界。[棋盘几何][center]、[复制与根][root]、[支架约定][interior]、[半范数与反射正性][seam]均针对同一有限格律。

固定标签 $(d,L)$，取 $J\ge\mathrm{ref}(d)$。[`Wcmain`][wc] 给常数 $A_{d,L}$，对各自充分大的 $N$ 和**全部** $p$ 有
\[
 r_J(O_{N,p}(d,L,0))\le A_{d,L}\,a_J^{-d-1}.
 \tag{4}
\]
以下略写 $O_{N,p}$ 为该原点插入。固定 $\eta>0$。由 [`Tabs.opened`][tabs]，先选 $m\ge J$ 使 $\mathrm{coverSize}(m)^2\le a_J/a_m$。再选 $k\ge m$，最终要求 $N>k$。记 $\lambda_i=\log(1/a_i)$，$c_i$ 为 `columns`，$L_k^*=\sum_{i=1}^k\log c_i$，$\zeta_d(m)>0$ 为 `Scrim.grows` 给出的量。取
\[
 K_k=2e^{L_k^*}\|L\|_1,\qquad
 G_{km}=e^{(\lambda_k-\lambda_m)/8},\qquad
 w_k=\frac{\zeta_d(m)}{2a_m^{-d}\,4(1+c_k)/G_{km}}.
\]
[`Accent.dine`][dine] 直接对复标签给局域函数 $B$，满足
\[
 \|B\|_\infty\le K_k A_{k,d},\qquad
 r_J(B-O_{N,p})\le
 K_k\,\mathrm{stakes}(J,m)/w_k .
 \tag{5}
\]
其中 $A_{k,d}$ 由固定粗层上一组基向量的 [`lens_supply`][dine] 给出，$\mathrm{stakes}(J,m)$ 是[固定层常数][stakes]。原插入在室内的条件由 [`clear_interior`][clear] 一次对所有 $p$ 和所有标签满足。[`columnLogs_le`][logs] 给 $L_k^*=o(\lambda_k)$，且 $1\le c_k\le e^{L_k^*}$。因此 (5) 的误差为 $O_{J,m,d,L}(\exp[-\lambda_k/8+2L_k^*])$，可在选 $N,p$ 前压到 $\eta$ 以下。所用 [`gainChart`][gain] 指数为 $1/8$。这正是 [`inTime`][intime] 后半段取实部**以前**的选择。最终的 `Org.Grill` 接口限定实标签及通用位置，这里只调用更早的复标签结论。

具体地，按 [`dials` 和 `dine` 的见证][dine] 可取
\[
 B=\sum_i v_i(N,p)\,K_{N\to k}^{*}\ell_{k,d,i},
 \qquad \sum_i|v_i(N,p)|\le K_k.
 \tag{6}
\]
$K^*$ 是给定原细配置后按原 RG 核求粗格函数的期望，即 [`backTo`][back]。它保有每一步实际历史上的 $\beta_{N,p}(j+1)$，为常数保持的正收缩。按 [`scopes`][lens] 和 [`candidate`][candidate]，$\ell_{k,d,i}$ 是 $a_k^{-d}$ 乘以基标签的常数项，加上同一局部截面在该标签核心部分的[阈值缩放插入][initial]，后者带[局部面阈值掩码][mask]。掩码也计入读取范围。对固定 $k,d$，这些函数在不绕卷的小图上完全固定。$N,p$ 的依赖留在系数、推送律和回拉算子中。

用 $r_d=\mathrm{stencilRadius}(d)+4$，$\mathcal J(k)$ 表示时钟的 `J k`，实际回拉支架的物理半径至多
\[
 R_k(r_d)=a_k r_d+30a_k(\mathcal J(k)+5).
\]
[`scales_budget` 和 `plenty`][room] 保证 $R_k(r_d)\to0$，可同时令 $2R_k(r_d)<a_J$。固定有限组标签时，各自的 (5) 在 $k$ 的整个尾部成立，故可共用一个 $k$。这一步既给盒内支架，又给与体积和细截断无关的振幅。没有除以带强制项的真空活动和。

## 3　从原点误差到任意分离位置的词

对两两周期 $\ell^\infty$ 距离至少 $\rho>0$ 的 $q$ 个锚点，先选 $a_l<\rho$，再固定 $J\ge l,\ J\ge\max_j\mathrm{ref}(d_j)$，使 $6q a_J<a_l$。若原点函数 $Z_j$ 都在各自的 $T_J$ 原点室内，$r_J(Z_j)\le b_j$，则其任意平移，还可附加各坐标镜像、复共轭，满足
\[
 \left|\omega_{N,p}\left[\prod_{j=1}^q Z_j^{(x_j)}\right]\right|
 \le\prod_{j=1}^q b_j .
 \tag{7}
\]
这里 $Z_j$ 可有随截断增长的格步支架。应用的是 [`staff` 与 `cohort`][cohort] 的逐有限格论证，不能把代理直接当成 `Affords` 所要求的固定细格支架。

具体地，对边长 $a_l/a_N$ 的大棋盘逐轴平移底点。每个锚点在每轴排除至多 $6a_J/a_N$ 个剩余类，故能同时给所有点留出 $3a_J/a_N$ 的边距。两点若同室则周期距离至多 $a_l$，从而各点分处不同大室。[`fits_together` 与 `extent`][fits] 实现这一步。按复制奇偶逆向反射和共轭，将各函数送回大棋盘的原点室。小棋盘根对这些操作不变，且 $a_J/a_N$ 整除 $a_l/a_N$。[`center_price`][orientation] 和 [`offset`][offset] 给大棋盘根仍至多 $b_j$，无须各点共用某张小格的格心。最后用 [`planted`][planted] 即得 (7)。

给每个原槽取 $b_j\ge1$ 满足 (4)，把 (5) 误差取成同一个 $\eta\le1$。由根的三角不等式，代理槽的根至多 $b_j+\eta$。依次替换 $q$ 槽并用 (7)，每个乘积的期望误差至多
\[
 \eta\sum_{j=1}^q\prod_{i\ne j}(b_i+1).
 \tag{8}
\]
式 (1) 展开只有四个反射乘积，每一项的每一侧仅出现一份词。词内分离固定，跨反射两侧的正时余量固定，另一侧绕圆间隔在 $s\le D_P$ 时也有固定下界。取 $q=2|F|$ 和共同 $\rho$，使 $a_J/2$ 小于外盒余量。先固定 $J,b_j$，再缩小 $\eta$ 使四倍 (8) 至多 $\epsilon$，最后选 $k$ 和所有足够大的 $N$。原槽按 [`reflectedK`][reflect] 作真实链接、标签的镜面共轭。代理直接作配置镜面共轭。由此得到 (2)。式 (8) 同样可用于任意固定分离词的有限线性组合，或紧支撑分离涂抹，后者还用格权绝对和有界。整个估计只触及分离矩，不要求同点普通二矩逼近。

## 4　先固定精度作反射插值，再送回指定相

### 端点为零也允许

对同一有限盒的同一个代理，写 $a=a_N$，$m=D_P/(2a)$，$Q_j=Q_{N,p}(B,2ja)$，$0\le j\le m$。用真实站点镜面的反射半内积。每一个 $\tau_{ja}Y(B)$ 的完整支架都在 $0<t<P/2$ 内。平移不变性、$\Theta\tau_u=\tau_{-u}\Theta$ 及 [`Seam.positive`][seam] 给
\[
 Q_j=\|\tau_{ja}Y(B)\|_{\mathrm{OS}}^2,\qquad
 Q_j=\langle\tau_{(j-1)a}Y(B),\tau_{(j+1)a}Y(B)\rangle_{\mathrm{OS}}\quad(0<j<m).
\]
因此 $Q_j^2\le Q_{j-1}Q_{j+1}$，且
\[
 Q_j\le Q_0^{1-j/m}Q_m^{j/m}\quad(0<j<m).
 \tag{9}
\]
若有正的内项，由相邻不等式整列都正，对数凸即可。否则内项全零。两带可以含有时间链接，也可取复值。此论证在原细格进行，不用粗格自身的反射正性。

### 真实词的两个极限

固定 $s\ge0$，取 $s_N=2a_N\lfloor s/(2a_N)\rfloor$。有
\[
 q_P(s)=\lim_{N\to\infty} Q_{N,p}(F_{N,p},s_N),
 \qquad q(s)=\lim_{P\to\infty}q_P(s).
 \tag{10}
\]
第二个极限沿原体积抽取。固定大盒时每项为模周期无碰点的场矩，使用 [`PositionsUV`][uv] 的空差分列表与[趋近格点][cluster]。反射点与原点可有相同空间坐标，不能直接套用每个轴坐标皆异的 `generic` 结论。

为核对第二个极限，在每个目标构型旁取仍保持分离的紧邻域。所有充分大的周期在此有共同周期距离下界。由 [`FixedBounds`][fixed] 和同一 [`FullVolume.genuine`][genuine] 对每个一阶差分作界，邻域内相邻细格值相差至多 $Ca_N$。沿短坐标折线相加，先取各自固定 $P$ 的极限，得共同局部 Lipschitz 上界。这里的统一性直接来自 `FixedBounds` 中先固定距离、后取全部 $p$ 的量词。[`localLip`][lip] 给折线论证。半径 $\delta$ 的光滑单位质量测试与中心点相差 $O(\delta)$，常数与大盒无关。[有序涂抹][contin] 识别原体积子列极限，再令 $\delta\downarrow0$，利用混合表的分离点连续性即得 (10)。没有估计达到中心值精度所需的 $N(P)$。

### 上极限的正确次序

将 (2) 用在 $s_N$ 和零，(3) 仅用在远端。对 (9) 先固定足够大的 $P$ 和 $\epsilon$，令 $N\to\infty$，取 $j=s_N/(2a_N)$。在 $0<s<D_P$ 有
\[
 q_P(s)\le\epsilon+
  (q_P(0)+\epsilon)^{1-s/D_P}
  \left(C_{F,\epsilon}e^{-gP/2}\right)^{s/D_P}.
 \tag{11}
\]
可把常数增至至少一。任意固定 $P$ 下为 $o_N(1)$ 的附加误差已经消去。代理无须有极限。固定 $\epsilon$ 送 $P\to\infty$，由于 $P/(2D_P)\to1$，常数的 $s/D_P$ 次幂趋一。再令 $\epsilon\downarrow0$，
\[
 \boxed{\quad 0\le q(s)\le e^{-gs}q(0).\quad} \tag{12}
\]
同法允许在原圆内任意发散且可反射的偶步时距 $D$，只要 (3) 右端相应改为 $C_{F,\epsilon}e^{-gD+o(D)}$。在粗格单环版本中远端平移还须与该固定粗格相容。

写 $v_{\xi,F}$ 为相 $\xi$ 的正时词向量。由原构造[逐相表的重心与满支撑][phase]及[真实能量热核][heat]和[指数的单位][boltz]，
\[
 q(s)=\int d\alpha(\xi)\int_{[0,\infty)}
 e^{-sE}(1-e^{-E})^2\,d\langle v_{\xi,F},\Pi_\xi(E)v_{\xi,F}\rangle .
\]
任取 $0<r<g$，(12) 使混合差分谱在 $[0,r]$ 的质量至多 $q(0)e^{-(g-r)s}$，故为零。逐相热矩在 $s=0,1,2,\dots$ 均是有限个分离词读数的线性组合，按 `Resolution.Out.weak` 与 `receives` [对字符连续][char]。紧性给零时刻总质量一致有界。用多项式一致逼近 $z\mapsto(z-e^{-g})_+$，$z=e^{-E}$，可得该非负连续谱测试逐相连续、平均为零。满支撑使其对**每个**字符为零，差分权在 $E>0$ 严格正，故 $\Pi_\xi((0,g))v_{\xi,F}=0$。

最后，所取小盒中时间严格递增的点词和空词逐相张成稠密子空间。这里可直接用[同相解析见证][packs]、[有序点的 Wick 管][wick]、[原标签的商映射][project]及[欧氏读数与全纯值的识别][roots]证明。连接盒内一点词到同标签任意全空间正时严格有序词的仿射路径 $x(u)$，令 $v(u)=v_{\xi,F(x(u))}$。在略宽于 $[0,1]$ 的实区间上，反射 Gram 核 $\langle v(u),v(w)\rangle$ 在每个对角点附近是两个实参数的联合解析函数。两半时间严格分开，[联合全纯性][analytic]使 Wick 管中这两个参数可各自复化。把核在 $(u_0,u_0)$ 的展开系数记为 $c_{jl}$。$v$ 的 $j$ 阶归一差商在 Hilbert 范数下 Cauchy，因为任意两个趋零步长的差商内积都趋于 $c_{jj}$。各极限 $v_j$ 满足 $\langle v_j,v_l\rangle=c_{jl}$，Cauchy 估计给 $\|v_j\|\le C r^{-j}$。展开差的范数平方验证 $\sum_j v_j(u-u_0)^j=v(u)$。故若某向量正交于小盒全部测试词，由分离点[范数连续性][smooth]及多线性，亦正交于 $v(u)$ 在起点的某邻域，进而实解析延拓到终点。此处 $\bigcup_b a_b\mathbb Z^4$ 是稠密集，所选基包含全部等级。对同时不重合的点用小时间扰动，再用[词的置换对称][words]，得到全部正时词。它们张成的[反射核空间][gram]按[构造稠密][kol]，且[逐相物理识别满射][onto]。谱投影有界，故每相 $\Pi_\xi((0,g))=0$。由[正能锥与真空唯一性][vacuum]，该界是物理真空正交补上的共同下界。结合 (12) 所作推导从未对相测度中单个指定点的原子质量作要求。

## 5　固定层的单条闭走线已足够

取 $O''=(-3/16,3/16)^3\times(5/16,11/16)$，使 $\overline O\subset O''$ 且 $\overline{O''}\subset O'$。这里把物理标签位置限制在上述稠密嵌套格集。粗层 $k$ 先于 $N,p$ 固定。写
\[
 \mu_{N,p,k}=K_{N\to k}\omega_{N,p},\qquad
 \mu_{p,k}=\lim_{N\to\infty}\mu_{N,p,k}.
\]
下文证明第二式在每个固定 $p,k$ 以全变差成立。下标 $k$ 的平移和反射在该层的实际链接上作，在时间边跨镜面时取反向链接。

**单条闭走线条件。** 对 $SU(2)$ 取定义表示的归一化迹 $\chi=\operatorname{Tr}/2$。只需对无界一列 $k$，对每个在 $O''$ 内的固定有限闭走线 $\Gamma$，令 $W_\Gamma(V)=\chi(\operatorname{hol}_\Gamma V)$，在原体积抽取的全部充分大 $P$ 上有
\[
 0\le \int (\Theta_k Y_k(W_\Gamma))\,\tau_{D_P,k}Y_k(W_\Gamma)\,d\mu_{p,k}
 \le C_{k,\Gamma} e^{-gP/2},
 \qquad Y_k=1-\tau_{1,k}.
 \tag{13}
\]
只要求 $g$ 共用，$C_{k,\Gamma}$ 可任意依赖固定 $k,\Gamma$。也可在左边直接取 $\limsup_N$ 的 $\mu_{N,p,k}$ 读数。允许每个 $k$ 另取无界体积子列，固定有限组走线要有同一条可用子列。闭走线可含反向边、重复、自交以及连通不同环所用的往返段。本条件仅针对**原轨迹精确推送后的**局域闭走线。

### 固定图、镜面和乘法

给定 $F,\epsilon$，先选 $h$ 使各点都在 $a_h\mathbb Z^4$，将 $k$ 取到第 2 节要求以后，同时使 $2R_k(\max_i r_{d_i})<a_h$，并使全部局部读取范围落在 $O''$。由 [`backTo_cells`][cells]，(6) 的各槽乘积恰为粗格乘积的回拉。也就是说
\[
 B^\epsilon_{N,p}=K_{N\to k}^* U_{N,p},\qquad
 U_{N,p}=\sum_{\alpha=1}^b c_\alpha(N,p)U_\alpha,\qquad
 \sum_\alpha|c_\alpha(N,p)|\le L_{F,k}.
 \tag{14}
\]
$U_\alpha$ 是固定各槽 `lens` 基函数的平移乘积，$L_{F,k}$ 可取各槽 $K_k$ 的乘积。这些规范不变 Borel 函数均可在同一个有限连通图 $\mathcal E$ 上读取，取含全部读取边及端点的粗格矩形子图即可，始终在 $O''$ 内。掩码读取按 [`visible`][lens] 的整段支架计入。固定 $k$ 时图、字典和函数值都独立于 $N,p$。要点是字典有限，单有全族同一个上界不足以保证有限字典逼近。

更一般地，给定图上任意有界规范不变 Borel 函数 $W$。用最靠近 $(0,0,0,1/2)$ 的 $k$ 格点作中心，包含全图的格点窗可取物理半径 $3/16+2a_k$。按 [`backTo_local` 和 `backTo_orient`][orient] 以及 [`scales_budget`][room]，若
\[
 3/16+3a_k+30a_k(\mathcal J(k)+5)<1/4,
\]
则任意中间层的回拉都在 $O'$。时间镜面通过格点零，$1,D_P,D_P/2$ 在粗格和细格都是整格步，故回拉与这些平移、镜面和复共轭兼容。展开两份 $Y$，对面两份的读取**格点集**在每个中间层互不相交。由 [`back_factors`][factors] 逐层起作用，继以 [`pushTo_dual`][dual]，
\[
 Q_{N,p}(K_{N\to k}^*W,D_P)
 =\int(\Theta_kY_k(W))\,\tau_{D_P,k}Y_k(W)\,d\mu_{N,p,k}.
 \tag{15}
\]
等式只要求两带之间的分解，未把同一图上接触的各条边当作独立。左侧是真实细格的非负反射平方，故对右侧的有限组合可用半范数三角不等式。尤其不需假设 $\mu_{p,k}$ 对所有支架都有反射正性。

### 固定图上 Haar 控制及固定体积极限

最后一步 $k+1\to k$ 中，先给定输入配置及全部站点、键标签。由[真实一步核][block]，输出链接条件律为独立归一化噪声平移，单键密度与 $\exp[-\beta_{N,p}(k+1)b\,\mathrm{price}(VQ^{-1})]$ 成正比，其中 $b>0$ 为构造的固定惩罚系数。由[真实历史带宽和推送等式][history]及[幺正矩阵的价格][price]，
\[
 0\le\beta_{N,p}(k+1)\le2\widehat\beta_{k+1},
 \qquad 0\le\mathrm{price}\le2.
\]
用最大最小比控制单键概率密度，只对图中每条无向边取一个方向，其余边积分恰为一。再平均标签、输入配置就有
\[
 \frac{d(\mu_{N,p,k}|_{\mathcal E})}{dH_{\mathcal E}}
 \le A_{k,\mathcal E}:=\exp(4b\widehat\beta_{k+1}|\mathcal E|),
 \qquad N>k ,
 \tag{16}
\]
其中 $H_{\mathcal E}$ 为图的乘积概率 Haar 律。该界没有随体积增加的因子，也不主张随 $k$ 一致。

为说明 $\mu_{p,k}$ 的存在，用 [`constructionRun` 选择见证][run] 及 [`Funded.jewel`][jewel] 取得同一 $R$ 的 `Pillars` 和 [`Winter`][winter]。对固定 $p$，照 [`Campaign.sees` 中的 `HH`][rising] 由 `W.yields`、`H.alignment` 及 `helmed` 构造 `Rising R.kit (fun _ => R.T.history) id p 0`。这段构造不使用任何场词。按 [`Rising.flooded`][flood] 在每个 $k\ge0$ 得 `Flux`，按 [`Flux.fanned`][fanned] 得 [`Confluence`][conflu]。其中辅助 [`Census`][census] 可用空指标集及唯一空选择。其确切结论是
\[
 d_N(U)=\exp[-R_{N,p,k}.\mathrm{scalar}] R_{N,p,k}.\mathrm{eval}(U)
\]
在整个固定配置空间一致 Cauchy，$R_{N,p,k}$ 为原历史该层的 `Rep`。原 Wilson 密度推送即此非负函数再归一化。按 [`taps`、`lingers` 与 `tills`][till]，其概率 Haar 积分对 $N\ge k$ 有下界 $\mathrm{till}(k,p)>0$。故归一化密度一致收敛，特别得到全变差收敛。这个分母下界可依赖 $p$，不参与 (16) 的局部估计。

### 从单条闭走线到整族代理

在图上固定一棵生成树，以根点为基点把树边规范为单位元。其余边给出一组四元数 $q_i=(u_i,v_i)$，余下的规范自由是同时共轭。由 $\chi(q_i)=u_i$，$\chi(q_iq_j)=u_i u_j-v_i\cdot v_j$，以及
\[
 \chi(q_iq_jq_l)=u_i u_j u_l-u_l\,v_i\cdot v_j-u_j\,v_i\cdot v_l
 -u_i\,v_j\cdot v_l-(v_i\times v_j)\cdot v_l
\]
得到全部标量、Gram 矩阵和定向三重积。相同数据给向量组同一个正交变换，满秩时三重积固定正取向，低秩时可在正交补调取向。因此变换来自 $SO(3)$，可由单位四元数共轭实现。闭走线迹分离紧轨道。每条环可用树路共轭到基点，且
\[
 \chi(A)\chi(B)=\tfrac12\big(\chi(AB)+\chi(AB^{-1})\big).
\]
于是单条闭走线迹的复线性张成是含常数的自伴代数，在紧轨道空间上由 Stone–Weierstrass 一致稠密。连续函数在 $L^2(H_{\mathcal E})$ 稠密，作顶点规范群平均后仍可逼近不变函数，故任意不变 Borel 有界函数也可由有限组合在此范数下逼近。

给 $\theta>0$。对 (14) 中每个固定 $U_\alpha$ 选有限走线组合 $\widehat U_\alpha$，Haar 二范数误差至多 $\theta/[(1+L_{F,k})\sqrt{A_{k,\mathcal E}}]$。以同一 $c_\alpha(N,p)$ 组装 $\widehat U_{N,p}$，令 $\widehat B_{N,p}=K^*_{N\to k}\widehat U_{N,p}$。由 (16) 和条件期望的 Jensen 不等式，
\[
 \|B^\epsilon_{N,p}-\widehat B_{N,p}\|_{L^2(\omega_{N,p})}\le\theta .
\]
$\widehat B$ 本身由有限和及系数界得统一振幅。平移、镜面和普通 Cauchy–Schwarz 给所有 $s$ 上
\[
 |Q_{N,p}(B^\epsilon_{N,p},s)-Q_{N,p}(\widehat B_{N,p},s)|
 \le4\theta(2M_{F,\epsilon}+\theta).
\]
先选 $\theta$ 使其至多 $\epsilon$。短时距 (2) 对 $\widehat B$ 的误差至多 $2\epsilon$。若 $\widehat U_{N,p}=\sum_\Gamma d_\Gamma(N,p)W_\Gamma$，则有限多个系数分别有上界 $d_\Gamma^*$。远端直接用 (13)、(15) 和原细格反射半范数得
\[
 \limsup_N Q_{N,p}(\widehat B_{N,p},D_P)
 \le\left(\sum_\Gamma d_\Gamma^*\sqrt{C_{k,\Gamma}}\right)^2 e^{-gP/2}.
\]
**对 $\widehat B$ 自身作 (9) 插值**。这就得到 (12)，全程无需牺牲指数率。若对一般紧规范群工作，可直接保留 (14) 的有限字典检验，或用固定图上规范平均后的矩阵元代数替代单条迹的约化。

## 6　两个只涉及固定局部极限的判据

对每个所取的 $k$，把 $\mu_{p,k}$ 向无限格周期延拓，沿原体积抽取再取任一个弱收敛子列，记极限为 $\mu_{\infty,k}$。可数个紧可度量群的乘积仍紧可度量，故存在这样的子列。不同 $k$ 可选不同子列。对走线有限组合 $W$ 写
\[
 R_{k,n}(W)=\int(\Theta_kY_k(W))\,\tau_{2n,k}Y_k(W)\,d\mu_{\infty,k},
 \qquad n=0,1,2,\dots .
\]
对任何固定 $n$，在足够大 $P$，(15) 同样适用于 $2n$。因为所有反射带在 $t=0$ 附近至少各留出 $1/4$，且不从周期另一侧靠拢。走线组合连续，故可先令 $N\to\infty$ 再令 $P\to\infty$ 得 $R_{k,n}$。原细格反射半正定性和 (9) 的相邻对数凸性保留到这些极限。在格步为一个物理单位时，反射范数取 $\tau_nY$ 即可。

### 单条走线，任意发散时距子列

足够条件为在每个所取的 $k$ 上，各条走线分别满足
\[
 \liminf_{n\to\infty}R_{k,n}(W_\Gamma)^{1/(2n)}\le e^{-g}.
 \tag{17}
\]
$k$ 只需无界，$g>0$ 共用。每条走线可各取不同的大时距子列。由非负对数凸性，对固定 $n$ 套用 (9) 让右端点沿该走线的子列趋于无穷，得
\[
 R_{k,n}(W_\Gamma)\le e^{-2gn}R_{k,0}(W_\Gamma)
\]
且允许零值。取任何固定 $F,\epsilon$ 对应的第 5 节有限走线字典。即使组合系数随 $N,p$ 变化，反射半范数的三角不等式也给
\[
 \limsup_{P\to\infty}\limsup_{N\to\infty}
 Q_{N,p}(\widehat B_{N,p},2n)
 \le e^{-2gn}\left(\sum_\Gamma d_\Gamma^*\sqrt{R_{k,0}(W_\Gamma)}\right)^2,
\]
这里 $P$ 沿该 $k$ 的子列。对固定 $0<s<2n$，在原细格以 $2n$ 为右端点作 (9)。依次取 $N\to\infty$、$P\to\infty$，再取 $n\to\infty$，最后令 $\epsilon\downarrow0$。与 (11) 相同得到 (12)。条件 (13) 通过原细格对数凸性也能推出 (17)。从 (17) 推全相隙无须把极限律的指数率反推至有限体积。

### 两个固定时距，须检验矩阵

另一个充分条件在无界一列 $k$ 上只涉及 $n=0,1$。设 $0<c<1$ 共用。要求
\[
 R_{k,1}(W)\le c R_{k,0}(W)
 \quad\text{对所有局域走线的有限复线性组合 } W .
 \tag{18}
\]
这等价于任意有限走线组的两个反射 Gram 矩阵满足 $G_{k,1}\preceq cG_{k,0}$。只看对角元不足以推出矩阵序。结论为物理隙至少 $g=-\tfrac12\log c$。这里的证明不假设一个粗层小盒张成整个粗格的物理空间。

固定点词 $F$，取 $\delta>0$ 使 $0\le u<\delta$ 的所有 $\tau_u F$ 仍在 $O$。取有限个 $u_j\in [0,\delta)\cap\bigcup_h a_h\mathbb Z$，令 $F'=\sum_j b_j \tau_{u_j}F$。对这个固定组合用 (2) 的替换估计，分别在 $s=0,2$ 使用第 5 节。每个反射交叉项仅有两份分离词，误差界乘以 $(\sum_j|b_j|)^2$ 即可。任意小精度下，选一个足够大的可用 $k$ 和固定走线字典，使这两个短时距的误差均至多 $2\epsilon$。系数随 $N,p$ 变化仍有界，有限字典的 Gram 矩阵逐项按先 $N$ 后 $P$ 的次序收敛，故 (18) 保证
\[
 q_{F'}(2)\le c q_{F'}(0)+2(1+c)\epsilon.
\]
放掉精度。记 $\sigma_F$ 为 $v_{\xi,F}$ 在 $z=e^{-E}$ 上的混合谱测度。等价地，它是由多项式热矩及一致逼近确定的 $[0,1]$ 上有限正测度。于是
\[
 \int_{[0,1]} (z^2-c)(1-z)^2\left|\sum_j b_j z^{u_j}\right|^2\,d\sigma_F(z)\le0 .
 \tag{19}
\]
这些微小时移幂在 $L^2(\sigma_F)$ 张成稠密空间。若 $h$ 与它们正交，函数 $\int_{(0,1]}z^w\overline{h(z)}\,d\sigma_F(z)$ 在 $\Re w>0$ 全纯，在该半平面有聚点的所测时集上为零，故所有正整数矩为零。再用 $u=0$ 的常数函数及多项式稠密性，得 $h=0$。因 (19) 的权有界，取 $\mathbf1_{(\sqrt c,1)}$ 的逼近，推出 $\sigma_F((\sqrt c,1))=0$。随后按第 4 节满支撑和局域词稠密性得每个相的同一隙。

(18) 也可直接在原细格对上述 $F'$ 的有界代理检验，只要求 $\limsup_P\limsup_N [Q(B,2)-cQ(B,0)]\le0$，无需单独估计两个矩。细格可变系数不产生交叉误差，因两个矩用的是同一个代理。同一单词的一小段时移组合已足够，不能把这段稠密时集替换成一个固定粗层上的有限时集来做 (19) 的解析延拓。


### 可带幂次误差的固定维数检验

对指定轨迹，(18) 的全图要求可以大幅缩减。以下版本对原构造的任意简群都适用。对每个固定 $F$ 及有限时移表 $\mathbf u=(u_j)_{j=1}^r$，取 (14) 的各个基函数乘积 $U_{\alpha,k}$，定义
\[
 V_{j,\alpha,k}=\tau_{u_j,k}U_{\alpha,k},\qquad
 d_{F,\mathbf u}=r\prod_{i=1}^{|F|}\dim(\mathrm{label}_{d_i}).
\]
这是长度 $d_{F,\mathbf u}$ 的字典，长度与 $k,N,p$ 无关。只需 $k$ 足够大，使有限时移在该格对齐。对 $n=0,1$ 在这个字典上取 $R_{k,n}$ 的 Gram 矩阵 $H_{k,n}$，即
\[
 (H_{k,n})_{(j,\alpha),(j',\alpha')}
 =\mu_{\infty,k}\!\left[
  \Theta_k Y_k(V_{j,\alpha,k})\,
  \tau_{2n,k}Y_k(V_{j',\alpha',k})
 \right].
\]
基函数可以有不连续掩码。对每个固定 $k$，两带所读边的并集仍为有限图，(16) 在该图上一致成立，并在弱极限保持。用连续函数在图上作 Haar 一范数逼近，便得到任意固定有界 Borel 函数的积分收敛，因而包括上述全部矩阵元。

只需有共同 $0<c<1$，对每份固定表存在无界 $k$ 子列满足
\[
 H_{k,1}-cH_{k,0}
 \preceq \delta_{F,\mathbf u,k}\, I,\qquad
 \delta_{F,\mathbf u,k}\ge0,\qquad
 e^{2|F|L_k^*}\delta_{F,\mathbf u,k}\longrightarrow0 .
 \tag{20}
\]
特别地可容许 $\delta_{F,\mathbf u,k}=C_{F,\mathbf u}a_k^\gamma$，任意 $\gamma=\gamma_{F,\mathbf u}>0$ 都行。每个 $k$ 只需一个沿原体积抽取取得的局部极限。

证明时固定 $F'=\sum_j b_j\tau_{u_j}F$。先固定第 3 节的大、小棋盘及各个 $m$。随 $k\to\infty$，(5)、(8) 直接给两个反射矩的 $o_k(1)$ 逼近，已对各自充分大的 $N$ 和所有大 $P$ 一致。对这些 $k$，原细格代理是 $\sum_{j,\alpha}b_j c_\alpha(N,p)V_{j,\alpha,k}$ 的精确回拉。先固定 $k$ 作两次极限，由 (6) 有
\[
 \|(b_j c_\alpha(N,p))_{j,\alpha}\|_2
 \le\|b\|_1\,2^{|F|}e^{|F|L_k^*}\prod_i\|L_i\|_1 .
\]
在固定有限维矩阵上，系数无需收敛。矩阵元的逐次误差乘以固定 $k$ 的系数界后仍趋于零。故
\[
 q_{F'}(2)-c q_{F'}(0)
 \le o_k(1)+
 \delta_{F,\mathbf u,k}
 \big(\|b\|_1\,2^{|F|}e^{|F|L_k^*}\prod_i\|L_i\|_1\big)^2 .
\]
沿 (20) 的子列送 $k\to\infty$ 得 (19)。这里只把系数的次幂增长用于吸收矩阵误差，未假设未缩放的粗场振幅次幂增长。也可把 (20) 限制到形如 $b\otimes v_1\otimes\cdots\otimes v_{|F|}$ 的向量上，因为各时移可共用每个槽的同一套系数。


## 7　固定微小时移初段与一列有限矩阵

### 每张矩阵只测同一个词

在稠密词的选取中，将 $O$ 的时间区间缩为 $(3/8,1/2)$，仍有内点。由原日程固定
\[
 u_j=a_2-a_{2+j},\qquad j=0,1,\ldots .
\]
有 $u_0=0$，$u_j\uparrow a_2\le 1/9<1/8$。所有这些平移都留在 $O$。当 $N\ge 2+j$，$u_j/a_N$ 为两个奇整数之差，故为偶数。只使用这张表的初段，不需扫描任意时移组。第 6 节的全纯论证只要求有正的聚点，故 (20) 也只需对这些初段检验。

枚举这个缩小盒中的可数稠密非空词 $F_i$，$i=1,2,\dots$，使用嵌套格点和每级基标签。令 $q_i$ 为 (10) 的迭代极限。对每个 $i$ 单独定义
\[
 G^{(i)}_{n,r}=\big(q_i(2n+u_j+u_l)\big)_{0\le j,l<r},\qquad n=0,1.
\]
于是对 $0<c<1$，
\[
 \boxed{\quad
 \text{每个支撑相在 }(0,-\tfrac12\log c)\text{ 无谱}
 \ \Longleftrightarrow\
 \forall i,r\ge1,\quad G^{(i)}_{1,r}\preceq cG^{(i)}_{0,r} .
 \quad} \tag{21}
\]
正向由时间差谱表示立即得到。逆向就是 (19)，取 $w=u_j$ 的零点聚于 $a_2>0$，再按第 4 节逐相传递。两个方向都不必测 $\Theta F_i$ 与 $F_{i'}$、$i\ne i'$ 的交叉项。若把各 $i$ 的检验并行化，不要求不同词共用一张矩阵或一个辅助粗层极限。共同的是 $c$ 及各自读出同一原轨迹的极限表。

### 可选压缩，只把各自的反射矩加权相加

取
\[
 d_i=1+q_i(0)+q_i(4),\qquad
 G_{n,r}=\sum_{i\ge1} 2^{-i}G^{(i)}_{n,r}/d_i .
 \tag{22}
\]
对每个初段只需两张 $r\times r$ 矩阵。仍然只用各词的自配对。若 $\sigma_i$ 是第 6 节的未差分混合谱，在 $[0,1]$ 上定义
\[
 \nu=\sum_{i\ge1}\frac{2^{-i}}{d_i}(1-z)^2\,\sigma_i .
\]
各和项非负且质量至多 $2^{-i}$。$G_{n,r}$ 是 $z^{u_j}$ 在 $z^{2n}d\nu$ 下的 Gram 矩阵。由同一稠密性证明，$G_{1,r}\preceq cG_{0,r}$ 对每个 $r$ 成立等价于 $\nu((\sqrt c,1])=0$。正权保证每个单词都在该区间无差分谱，因此这与 (21) 等价。只在某个有限初段发现严格违反可以否证所提的**共同**隙，不能单凭它断定哪一个相含有低能谱。

还可直接读出共同隙阈值。定义
\[
 \Lambda_r=\sup_{b\in\mathbb C^r\setminus\{0\}}
 \frac{b^*G_{1,r}b}{b^*(G_{0,r}+r^{-1}I)b}.
 \tag{23}
\]
添上零系数并减小正则项，得 $0\le\Lambda_r\uparrow\Lambda_*\le1$。对任意固定有限组合在后续初段消去正则项，再用稠密性，即得 $\Lambda_*=\operatorname{ess\,sup}_{\nu} z^2$，零测度时约定为零。因此每个相共同适用的最大正能空窗上端为 $-\tfrac12\log\Lambda_*$，约定 $-\log0=+\infty$。只在固定 $i$ 上用同一式也可，随后对 $i$ 取上确界得到相同的 $\Lambda_*$。

### 在同一张原圆上如何截取

对固定 $r$，先只取前 $M$ 个词。原圆用 $Q_{N,p}(F_{i,N,p},s)$ 替代 (22) 分子和分母中的 $q_i(s)$。各词的标签、位置和分离条件各有细截断阈值。可在同一圆上只保留已经可读的词，未达阈值的项补零，保持每个固定 $i$ 最终可读。具体可在 $P\ge12$、$N\ge r+1$ 后，要求该词全部锚点已对齐、标签已达参考层、读取边及端点均在 $O'$。这些要求逐词最终满足。由于 $2n+u_j+u_l\in[0,4]$ 均为偶格步，(9) 在端点 $0,4$ 给
\[
 0\le \frac{Q_{N,p}(F_{i,N,p},2n+u_j+u_l)}
 {1+Q_{N,p}(F_{i,N,p},0)+Q_{N,p}(F_{i,N,p},4)}
 \le 1 .
\]
故每个矩阵元的尾和至多 $2^{-M}$，一致于全部可用的 $N,p$。任意固定 $r$ 可沿 $M=M(N,p)$ 截取，只需在每个固定大 $p$ 下 $N\to\infty$ 时每个固定词最终被纳入。先对任意固定前段用 (10)，再按绝对支配去掉尾项，得到按先 $N$ 后 $P$ 的 (22)。没有把所有词的可用阈值换成一个共同阈值。

若每次都只想测有限多词，可固定 $M(r)=\lceil4\log_2(r+1)\rceil$，对该有限表先取 (10) 的两个极限，再取 $r\to\infty$。(22) 与前 $M$ 项的矩阵算子范数之差至多 $r2^{-M}$。对单位系数向量，截断后的正则分母至少 $1/r$，完整商不超过一，故 (23) 截断误差至多 $2r^2 2^{-M}$，在此选择下趋于零。这个上界只控制词表尾项。没有由此推出有限 $N,p$ 与其迭代极限之间的误差率。

## 8　量词、反例与核验

**慢对角不能从逐盒收敛推出。** 令 $\lambda_N=\log(1/a_N)$，$u_{N,P}=\min(1,\exp(\lambda_N-P\log 3))$，并取 $m>0$。以下是真实两能级的正热谱相关
\[
 u_{N,P}\big(e^{-ms}+e^{-m(P-s)}\big).
\]
取 Hamiltonian 为 $\operatorname{diag}(0,m)$，非对角观测的两个对称矩阵元取 $\sqrt{(1+e^{-mP})u_{N,P}}$ 即可。每个固定 $P$，$u_{N,P}\to1$，且 $0\le s\le P$ 上任意固定阶导数有一致界。但若 $\lambda_{N(P)}=o(P)$，则 $u_{N(P),P}\to0$，不能逼近原迭代极限。这个逻辑反例没有断言原历史一定不存在慢对角。第 2 至 7 节使这一问题不再是传隙的必要步骤。

**长端绝对误差的风险。** 取 $0<m<g$，在一个速率 $g$ 的热自配对上加入任意固定小的 $\epsilon$ 倍速率 $m$ 的热自配对。两者在所有时距上的绝对差至多 $2\epsilon$，但大圆远端的衰减率变为 $m$。这解释了 (11) 和 (15) 中先对有界代理本身插值、最后才放掉精度的顺序。

**有限热圆的反射矩未必递减。** 核验中取 $T=\left(\begin{smallmatrix}3&1\\1&3\end{smallmatrix}\right)$，带插入矩阵 $A=\left(\begin{smallmatrix}3&4\\-2&9\end{smallmatrix}\right)$。有 $A(1,1)^t=7(1,1)^t$，而 $(1,1)A(1,-1)^t\ne0$，故 $Y=AT^3-T^3A$ 只留下绕圆项，$Q_{j+1}=4Q_j$。这与 (9) 相容。

**单时距仅有逐条界也不够。** 在二维 Hilbert 空间中取两个能量 $0<m<g<M$。若两条测试向量为 $(\eta,1)$ 和 $(-\eta,1)$，则 $\eta>0$ 足够小时两者都满足单次热矩比 $\langle v,e^{-2H}v\rangle/\|v\|^2<e^{-2g}$，但差向量完全在低能量 $m$ 上。这里可把测试向量理解为已作时间差的结果，因为两个能量上 $1-e^{-H}$ 都可逆。

**剩余输入。** 第 1、5、6 节给出充分条件，第 7 节给出等价检验。指定轨迹上仍须证明某一个共同的 $g>0$ 或 $c<1$。推导不含对相间混合、真空唯一选择、加粗裸量子场普通二矩或任意新作用量的断言。

### 离线复算

在项目根执行 `python3 -B math_tools/handoffs/2026-12-12/uv53/check.py`，或在本目录执行 `python3 -B check.py`。此命令用标准库有理数与整数核验一个非对称带插入模型的反射 Gram、零端点对数凸性、格点偏移、条件噪声的局部支配与因子分解、双带回拉、固定维数误差吸收、四元数迹恒等式、微小时移的有限谱分离、正权叠加的尾项控制和以上反例。它只做有限实例核验。

若已有 [October 固定提交][oct] 的完整源码，另执行 `python3 -B check.py --source-root /path/to/OpenAI-YM-20261028`。`sources.json` 记录逐项引用的文件、行段和整个文件的 SHA-256，额外核验源码字节和正文链接。此命令不会下载或编译 Lean 源码。

[oct]: https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464
[scale]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L26-L117
[headline]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Headlines.lean#L19-L30
[run]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Independent/ConstructionRun.lean#L13-L31
[contin]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/Continuum.lean#L25-L46
[again]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cross.lean#L62-L75
[center]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Cells/Packing.lean#L31-L50
[root]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Cells/Tiling.lean#L221-L227
[interior]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Cells/Cut.lean#L106-L117
[seam]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Cells/Certificate.lean#L13-L24
[wc]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Center.lean#L20-L40
[tabs]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Overlay/Prior.lean#L23-L62
[dine]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/South/Dine.lean#L25-L81
[stakes]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/Strudel.lean#L20-L23
[clear]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Overlay/Supplier.lean#L66-L82
[logs]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/D01.lean#L22-L64
[gain]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Bid/Loan.lean#L130-L130
[intime]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/South/FinalG.lean#L47-L83
[back]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/Iterate.lean#L24-L71
[lens]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/MergeProof/South/Lens.lean#L21-L51
[candidate]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/Candidates.lean#L25-L46
[room]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/Geometry.lean#L97-L161
[cohort]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Cohort.lean#L14-L70
[fits]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Cells/Proximity.lean#L53-L81
[orientation]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/RELAY_DIFFERENCE/Placement.lean#L132-L160
[offset]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/RELAY_DIFFERENCE/Placement.lean#L228-L267
[planted]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Cells/Embedded.lean#L25-L39
[reflect]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Extraction/Pairs.lean#L16-L20
[uv]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Profiles.lean#L25-L36
[cluster]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Strings.lean#L51-L58
[fixed]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Discrete.lean#L48-L52
[genuine]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Literal.lean#L58-L62
[lip]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Region.lean#L32-L54
[phase]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L65-L142
[heat]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean#L90-L103
[packs]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Pack.lean#L108-L132
[wick]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/C20.lean#L145-L155
[roots]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/BOUNDARY/Derivative.lean#L88-L101
[smooth]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Table.lean#L86-L92
[words]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Words.lean#L103-L124
[gram]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OS/Schwinger.lean#L78-L83
[kol]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Hilbert/Kolmogorov.lean#L33-L38
[onto]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean#L17-L25
[vacuum]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Nonperturbative/HeadlineSpec.lean#L49-L81
[cells]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/Many.lean#L43-L55
[orient]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/Iterate.lean#L105-L126
[factors]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/KernelLocal.lean#L141-L160
[dual]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Push/GRID_APPROXIMATION/Iterate.lean#L92-L102
[block]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Block.lean#L49-L150
[history]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/History.lean#L213-L243
[price]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/MatrixGroup.lean#L109-L119
[jewel]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/R2I/Campaign/Accepted.lean#L86-L91
[winter]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Finale/Program.lean#L133-L148
[rising]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Fields/Filled.lean#L30-L34
[flood]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Fields/Capital.lean#L19-L35
[fanned]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Fields/Cement.lean#L14-L57
[conflu]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Fields/Basin.lean#L10-L13
[census]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Marker/Console.lean#L22-L26
[till]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/FullVolume/Fields/Till.lean#L9-L52
[initial]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Insertion.lean#L77-L87
[mask]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/RG/Masks.lean#L29-L42
[analytic]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Shift/Sol.lean#L116-L124
[char]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Pages.lean#L152-L170
[literal]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Source/Construction.lean#L71-L74
[boltz]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Projection.lean#L35-L45
[project]: https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Lift.lean#L64-L74
