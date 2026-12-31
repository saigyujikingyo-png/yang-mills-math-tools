# 第 201 轮　从薄缝往里两段固定距离的配对与磁力

2026-12-21。诺特，式号 NFA。接 [PA1–4](../physical-pairing199/README.md)、[EX93–106](../physical-slit200/README.md)、[NTR5–11、123–135](../physical-trace200/README.md)。沿 PA2 的附加可辨子列。本文的几个检测量可完全不用密度值。

**只查两份原场。** 给同一只薄室的余墙，取两根真场。保留两份被遮住的边界值，抹去各自属于哪根的记号。只留下两根离遮口有固定空隙的内部。按真实条件律把整个外圈连配对一起重抽。在可辨支，换错的概率趋零。即使从中穿插 \(O(L^2)\) 轮逐色原条件热浴，甚至在每轮间任意多次重抽这整个外圈，结论不变。NFA18–23 用的只是有序面、实得边和抽样，最后报一位。可选上下四道水平薄缝，也可选两端短截面。两端版的换配只动纯磁面。

**为何要抹掉一段。** 不抹去外圈，直接看第一层交换会报出紫外假信号。第八节在真正的四维 \(SU(2)\) 上证明，即使在固定强耦合的可分离区，第一层也能把原配对锁到指数长的辅助时间。抹掉一段后，同一信号在那片参数区随加细消失。这也解释了只把交换律写成一个局部作用、随后看它动得慢，为什么不能用来判别远距。

**磁力传过第二段。** 把外圈积分掉，边界只剩原两侧横跨截口的磁面。取它们的力与隐藏配对符号的条件协方差。其支撑离原缝固定正远。再向内隔固定距离取一批格层。在原边单位系数、\(\beta^{-1}\) 归一的辅助扩散中，前述磁力的积分响应必须到达这一批层，范数除以 \(L\) 仍发散。只在趋零的辅助谱窗内就足够。相反，截止任意预定的 \(T L^2\)，这个比值趋零。这些收敛按真实墙律取概率。见第五、六节。关键在第四节的正算子。它把对外部的预测变成仅依赖带内原边的光滑函数，严格保留对远端的投影，梯度平方只由两处预测之间的方差损失支付。估计没有裸截面维数的因子。

**保留律。** 不删样本的结论先做。另有一版只按两根的中央读数共同保留，真质量趋一，保留后重算整套概率。这样可把慢时间下端提高到 \(L^2 e^{cU^2}\)。第七节有单室、指数多方向的共同估计。以上均为必要条件。还缺在原弱耦合史上足以反向的上端。

**可以先读的四处结论**

| 想查什么 | 观察量与结论 |
| --- | --- |
| 只抽真场，看配对扰动能走多远 | NFA83–89、118 的统计量只读三个符号。起点副抽外圈，末点只给深截面再补整根。每个固定 \(T L^2\) 前的总响应趋零，但在预定有限步内总响应趋一。 |
| 只取一根、只给余墙 | NFA66–70 只给 \(Z\)。把真实磁力从 \(\mathcal D\) 传向 \(\mathcal L\)，去掉指数多个最佳方向后仍有平方和下端。 |
| 需要实际 \(SU(2)\) 原权的上端 | NFA91–102 对任意正耦合，\(p\) 次奇异值和每面按 \((1+\beta)^{3/2}\) 计，固定 \(0<p\le1\)。把一个无穷谱检验截到已知有限序号。NFA119–121 另给按面积指数的扩散上端。均仍不够闭合弱耦合反向。 |
| 公开上底，或沿 PA44 全部共墙 | NFA103–108 给单方向保留率至少 \(\frac12-o(1)\)，保留币也只用实际条件抽样。NFA109–115 分开处理单条整对删减和四条联合，后者用四份真条件磁力差。 |

## 一　固定哪一种原场

采用[普通 S1](../physical-stride168/INPUT.md)的同一提取、同一裸史、指定相和共同四体积减法。基本表示，正边概率 Haar，反边取逆，正基本面各一次，\(\Re\) 为半迹。用 \(u_n=2^nu_0\)，空间 \(u_n(4,8,32)\) 首根归零的完整 Gauss 正热迹 \(K_n\)，保留全部整数重数、真实动量和通量。工作方圆 \(La_{\rm lat}=16u_n\)，一周计一。
\[
 dP\propto \exp\{\beta\sum_p\Re U_p\}\prod_e dU_e,\qquad
 0<\beta=O(\log L),\qquad X=\frac{K_n(1)^2}{K_n(2)}\longrightarrow\infty,
 \qquad X\left(\frac{K_n(1)K_n(3)}{K_n(2)^2}-1\right)=O(1).
 \tag{NFA1}
\]
按 PA2 用两片原号 \(I=F_t(Z_0,Z_{1/8})\)，\(P_i=P(\cdot\mid I=i)\)。平坦空间中心 \(h\) 的真实一次权 \(a_i=a_{hi}\ge0\)，固定号取零，\(\sum a_i^2\le C\)。先按前稿去小先验、常数个例外号和伙伴。双厚室 \(Y\) 的 \(t,x\) 各在严格小于 \(1/16\) 的宽内，时间在两外片之间留余量，其余两周可绕满。TV 取事件上确界。附加子列为
\[
 \begin{aligned}
 S_\delta &=\{i:\mathrm{TV}(P_i^Y,P_{hi}^Y)\ge\delta\},\qquad
 W=\sum_{i\in S_\delta}a_i\to\infty,\quad U=\log W,\quad\delta>0,\\
 \pi_i&=a_i{\bf1}_{S_\delta}/W,\qquad\Sigma=\sum_i\pi_i P_i,\qquad
 d=c_0 U^2,\qquad r=a/10 .
 \end{aligned}\tag{NFA2}
\]
\(a,c_0\) 固定充分小。每个有限物理前缀先定所需有限组实布局、真整步、公倍数及取整余量，在原史充分晚外盒上取充分细的相容偶格，再增长物理层。\(W\le C\sqrt X\) 允许预备所用菜单。下文固定距离指工作方圆内固定正比例的距离。室的横距不随 \(U\) 缩小。格指标和辅助时间不充当物理热长。

### 1.1　两个实验

用 [ESL84–86](../physical-slices199/README.md) 在 \([-r,r]\times[0,b]\) 取时间规，另乘 \(y,z\) 两整周。沿正时间列 \(h_0=1,\ h_{j+1}=h_jD_j\)，每条空间边变到 \(h_j(e^-)U_{e,j}h_j(e^+)^{-1}\)，顶片也变。令 \(n_b=bL+O(1)\)。在新坐标给两底 \(w\) 及两端 \(x_-,x_+\)，两端只留内部时刻的 \(y,z\) 边。中央同类截面为 \(u\)。其余条内空间边统记为 \(\xi\)，含 \(u\)。给边界后 \(\xi\) 按下式归一积分，
\[
 \beta S=\beta\sum_{j=0}^{n_b-1}\sum_e {\bf u}_{e,j}\cdot{\bf u}_{e,j+1}
       +\beta\sum_{j=0}^{n_b}\sum_{p\ {\rm 空间}}\Re U_{p,j},
 \qquad k(u)=p(u\mid w,x_-,x_+).
 \tag{NFA3}
\]
点为实四元数内积，权为 \(e^{\beta S}\)。每层有序面保留，固定边上的纯常数可移出。本式在给整段时间键后逐边换元精确成立，核只读新边界，故放开时间键后仍成立。EX19 的列积近均匀只在上游取得信息时使用。各私有整列有 \(n_b\gg(1+\beta)\log L\) 步，未给整列其余中间空间边时才使用。未把任意给定空间片后剩余的时间键当成独立 Haar。

以下用 \(B\) 表要隐藏配对的边界，\(Z\) 是公共条件，合起来是 NFA3 的完整边界。两版本分别使用。
* 端面版取 \(Z=w,\ B=(x_-,x_+)\)。
* 缝版在两底的 \(x=\pm r/2\) 处各留宽 \(g=H_4 U^{-1/3}\) 的开口。收至少一端落入相应开口的全部底面空间边，四处合成 \(B\)。其余水平边和两端完整读数合为 \(Z\)。不只在其中一缝补一个值。两份实得 \(B\) 内部的四缝始终联合。

取 \(H_0,B_0,H_4\) 充分大，增加 \(H_4\) 可以在下述第一档的最小高度使 \(g\ge4b\)。对每档的预定布局，两版都有
\[
 \begin{gathered}
 R_B(u)=\frac{k_B(u)}{p(u\mid Z)},\qquad k_B(u)=p(u\mid Z,B)=k(u),
 \qquad {\mathbb P}_\Sigma\{\log R_B(u)<d\}\le\varepsilon,\\
 \begin{array}{ll}
 H_0U^{-1/3}\le b\le a  &: \varepsilon=C e^{-cU},\\
 b=B_0U^{-2/3} &: \varepsilon=CU^{-5/8}.
 \end{array}
 \end{gathered}\tag{NFA4}
\]
第一档包括固定的 \(b\) 和趋零的 \(g\)。第二档直接用 [EX94、99](../physical-slit200/README.md)，把相同的混合预测代入逐号结论后平均。EX95 的三片费用为 \(C(b^{-3}+U)\)，可由减小 \(c_0\) 后增大 \(B_0\) 支付。没有对这档最短时间用独立静态片替代。

### 1.2　固定高和薄缺口可以同时取

核查第一档。端面版用 ESL75、86。其证明对这一整档适用。具体说，先取 [CL4–5](../physical-collar198/README.md) 的高 \(a\) 双侧室，取 \(v=a\)，用相同中央墙与目标把正负两边都缩到 \(b\)。按 ESL5 换分子只付一次 \(U\)。ESL10 用 [NT7](../physical-transfer188/README.md)，三张整片之间最短距至少常数乘 \(b\)，换律代价 \(Ce^{C/b^3}/W\)。ESL11 只交叉另一根的顶片。四条用 ESL67–73 的相同空间错位，空间隙固定、时间宽至多 \(a\)，故四次方和 TV 费用仍适用。时间规按 ESL84–86。于是对 \(t_*=\delta\lfloor\kappa U\rfloor U/5120\)，\(\kappa>0\) 固定充分小，任意预定归一预测都满足
\[
 {\mathbb P}_\Sigma\{\log[k/q(u\mid w,H)]<t_*/5\}\le C e^{-c_*U}.
 \tag{NFA5}
\]
\(H\) 可为另抽的一份同号小开窗内任意资料。这一点在下面用到。CL4 允许另抽的开窗，时间宽严格小于 \(1/8\)，空间至少缺固定正宽一段。

缝版把 \(Z=(C',E)\) 分成两底的中段 \(C'\) 和两外段连同两端 \(E\)。支持 \((u,C')\) 与支持 \(E\) 的两条空间弧有两道宽 \(g-O(L^{-1})\) 的空隙。时间规只用到相应边两端的直列。对 \(b\) 固定时，不能直接用 ESL92 的薄窗 TV 误差。用 [ESP13–17](../physical-spine195/README.md) 的上尾，取 \(0<\eta<\min(c_*/2,1/8)\)，有
\[
 \sum_i\pi_i P_i\{\imath_i(u,C':E)>\eta U\}\le Ce^{-cU}.
 \tag{NFA6}
\]
这里 \(\imath_i\) 为给号实际联合对边缘积的对数。可在 ESP13 令 \(v=g/8\)，再增大 \(H_4\) 使 \(Ce^{C/v^3}\le e^{\eta U/16}\)。ESP16 的号数和截断取 \(\lfloor e^{\eta U/4}\rfloor,e^{\eta U/8}\)。时间支持只须在同一小开窗内。

给 \(i,u,C'\) 独立复制其余记录一次。在同一 \(u,C'\) 处两份 \(k<e^{d}q(u\mid C',E)\) 若均成立，交叉把第一份的 \(k\) 与第二份的 \(q\) 比较或反过来，至少一次也成立。因此
\[
 \begin{aligned}
 \Pr\{k<e^d q(u\mid C',E)\}^2
 &\le 2\Pr\{k<e^d q(u\mid C',E')\}\\
 &\le 2 e^{\eta U}Ce^{-c_*U}+Ce^{-cU}.
 \end{aligned}\tag{NFA7}
\]
末步只把 \(E'\) 换成给号后独立的开窗边缘。改前对改后密度比为 \(e^{\imath_i(u,C':E')}\)，大比值用 NFA6，改后用 NFA5 忽略其余水平边，\(d\le t_*/5\)。没有改动第一根内的 \(B,E\) 或 \(k\)。原边缘零集上若未定义预测，事先填为归一 Haar 密度。这证明 NFA4。若要给真号预选任意规则，不沿用这里的指数率。下文固定混合真边缘已够。

## 二　给同一余墙，隐去一位

只在共同的 \(Z\) 下独立抽两次 \(B_1,B_2\)，用 NFA4 的 \(\Sigma\) 后验，各自重新抽号。记 \(\mathcal B=(Z,B_1,B_2)\)。给 \(\mathcal B\) 抽均匀符号 \(\sigma=\pm1\)。正号按所列次序把边界交给两室，负号交换。室内按 NFA3 独立补全，写 \(\zeta=(\xi_1,\xi_2)\)、\(u_*=(u_1,u_2)\)。等价地先在同一余墙上独立抽两根真场，再以独立币决定是否交换两包内部。这里只换遮住的那份边界所属，所有序乘法仍在各自的共同框架中。

### 2.1　条件律、共同分母和一步读数

把条内所有会依赖 \(\xi\) 的作用写成 \(S_0(\xi)+\langle B,V(\xi)\rangle\)，纯边界常数整个移出。相同 \(Z\) 用同一份 \(S_0\)。
* 缝版 \(V_e\) 是相应底边往室内一步的同向空间边，顶缝用 \(n_b-1\)，不另取逆。只有这一步的链项触及内部。
* 端面版 \(B_e\) 是一条 \(y,z\) 切向边，\(V_e\) 从它的起点向内一步，经内侧同向横边，沿另一条跨口边回到终点。两端分别取各自的向内方向。等式 \(\Re P=B_e\cdot V_e\) 用的是有序三边路径。每条端边只在一张通向内部的空间面上。

令 \(b_+^1=B_1,b_+^2=B_2,b_-^1=B_2,b_-^2=B_1\)，置
\[
 \begin{aligned}
 W_s(\zeta)&=\exp\bigg\{\beta\sum_{\ell=1}^2
     \big[S_0(\xi_\ell)+\langle b_s^\ell,V(\xi_\ell)\rangle\big]\bigg\},\\
 Z_j&=\int e^{\beta[S_0(\xi)+\langle B_j,V(\xi)\rangle]}\,d\xi,\qquad
 \Pr\{\sigma=s,d\zeta\mid\mathcal B\}
          =\frac{W_s(\zeta)}{2Z_1 Z_2}\,d\zeta .
 \end{aligned}\tag{NFA8}
\]
两份分母之积在交换中完全不变。相同的结论也可在原时间键坐标用全部原面，本文的纯磁读法采用时间规。由 NFA8
\[
 \Delta=\beta\langle B_1-B_2,V(\xi_1)-V(\xi_2)\rangle,\qquad
 M=E(\sigma\mid\zeta,\mathcal B)=\tanh(\Delta/2).
 \tag{NFA9}
\]
这只用当前两根和边界值。特别地，在同一根上先按实得 \(B\) 抽真场，再用独立 Haar 填另一边界，并不产生 NFA8。

### 2.2　只给中央横边也能定号

下文除有下标说明外，固定 \(\mathcal B\) 取 NFA8 的期望。记
\[
 T=E(\sigma\mid u_*,\mathcal B)=E(M\mid u_*,\mathcal B),\qquad
 e(\mathcal B)=E(1-T^2)=E(\sigma-T)^2.
 \tag{NFA10}
\]
\(T\) 可按给 \(u_*\) 后的两室原后验取 NFA9 均值，所用两项仍只有一个共同分母。把 \(k_B\) 写到证明中，正号下的实得对数优势为
\[
 D=\log\frac{k_{B_1}(u_1)k_{B_2}(u_2)}{k_{B_1}(u_2)k_{B_2}(u_1)},
 \quad T=\tanh(D/2),\qquad
 \Pr\{\sigma D<d\}\le 2\varepsilon+2e^{-d/2}.
 \tag{NFA11}
\]
概率还对 \(\mathcal B\) 平均。确实两个实配各用 NFA4，两个错配的 \(R_B\) 在共同的 \(Z\) 下均值各为一。换号时交换两份内部。由 \(1-\tanh^2(D/2)\le4e^{-|D|}\) 得
\[
                    E_{\mathcal B}e(\mathcal B)\le C\varepsilon .
 \tag{NFA12}
\]
独立抽取的两份实得 \(B\) 可很不同，或在部分点很相近。门槛没有对一切 \(B_1,B_2\) 取一致。

### 2.3　另选的共同保留，不给标签偷换分母

可完全不删，记 \(w_0=1\)。另有一个平滑的共同保留率，只读中央的一对值与已给的 \(\mathcal B\)，
\[
 h=e^{-d/2},\qquad w_0(u_*)=\frac{h}{h+1-T^2},\qquad
 \tau=Ew_0,\qquad
 E_{\mathcal B}(1-\tau)\le C\varepsilon .
 \tag{NFA13}
\]
在 \(|D|\ge d\) 处 \(1-w_0\le4h\)，其余用 NFA11。对任一版本，给每个 \(\mathcal B\) 以 \(w_0\) 保留，再按该墙自己的 \(\tau\) 归一。可以在同一给定边界上重复原抽直到接受。未让总样本自动改成偏向大 \(\tau\) 的墙。下文 \(E_0\) 表此律，观察分母为
\[
 dP_0(\sigma=s,\zeta\mid\mathcal B)
     =\frac{w_0(u_*)W_s(\zeta)}{2\tau Z_1Z_2}\,d\zeta,
 \qquad
 \eta=E_0(1-T^2)
 =\begin{cases}
 e(\mathcal B)&(w_0=1),\\
 \le h/\tau&(\text{用 NFA13}).
 \end{cases}
 \tag{NFA14}
\]
交换两室使 \(T\) 反号，\(w_0\) 不变，故两号仍等权，\(M,T\) 都不变。两室在固定号下通常已经相关。对保留前的 \(\mathcal B\)，\(\tau<1/2\) 的概率至多 \(C\varepsilon\)。允许别的正平滑对称公共权，只要另算 \(\tau,\eta\)。按不同号使用不同权、按一室单独归一或固定在删前的边缘积分均不在 NFA14 中。

### 2.4　两个相隔固定距离的读区

取内室 \(\mathcal C\) 为 \(|x|\le R\) 的两根场，\(R=r/3\)。包括两道外沿的切向空间边，横跨外沿通向室外的 \(x\) 边不在其中。顶底已给。取 \(\mathcal D\) 为外沿两张切向截面合在两根上的数值，均去已给水平边。取测试区 \(\mathcal L\) 为两根的 \(r/6\le |x|\le r/4\) 内所有内部时刻的空间边。各界取相容整步并可略朝内取整。充分晚层有
\[
 \mathrm{dist}(B,\mathcal D)\ge r/9,\qquad
 \mathrm{dist}(\mathcal D,\mathcal L)\ge r/16,\qquad
 \mathrm{dist}(\mathcal L,u_*)\ge r/8 .
 \tag{NFA15}
\]
这是原格上按边支撑算的距离除以 \(L\)。边界在缺口上方一格的作用也有固定余量。

径向由外向内，每次合读 \(\pm x\) 的两侧和两个副本。每道截面 \(S\) 留全部私有 \(y,z\) 边，时间只有 \(1,\ldots,n_b-1\)。取 \(\mathcal L\) 中 \(m\asymp rL\) 道，外到内编号 \(S_1,\ldots,S_m\)，相邻留三格，避开两沿一格，\(S_{m+1}=u_*\)。每道都把内外隔开。公共权 \(w_0\) 只在最里面。条件于 \(\mathcal B\) 的保留律有链
\[
 \sigma\longrightarrow \mathcal D\longrightarrow S_1
       \longrightarrow\cdots\longrightarrow S_m\longrightarrow u_*,
 \qquad M_R=E_0(\sigma\mid\mathcal C)=E_0(\sigma\mid\mathcal D).
 \tag{NFA16}
\]
这是按 NFA3 每一个面直接分隔。外圈允许左右耦合和跨副本耦合。给 \(\mathcal D\) 后，外圈和号的条件律与删前相同，但 \(\mathcal C,\mathcal D\) 自身的分布用保留律。特别
\[
 E_0 M_R=0,\qquad 1\ge E_0 M_R^2\ge E_0T^2=1-\eta,
 \qquad E_0(\sigma-M_R)^2\le\eta .
 \tag{NFA17}
\]
只给远处内室，整圈重抽以后，错配概率已至多 \(\eta/2\)。若只想查静态量，两根真边界各自给 \(Z\) 抽取，再从两个开室取样，最后固定远处截面，按 NFA8 一起重抽外圈和号即可。这个后验也可只输出 NFA9 的均值。下一节允许中间改变内室本身。

## 三　不求密度，直接用原条件热浴

以 \(L^2(P_0)\) 为底，固定 \(\mathcal B\)。给任何已知资料后重抽其余全部场的条件期望是正交投影。取
\[
 f_j=E_0(\sigma\mid S_j),\quad v_j=E_0 f_j^2,\quad
 F=m^{-1}\sum_{j=1}^m f_j,\qquad
 E_0(f_j-f_{j+1})^2=v_j-v_{j+1}.
 \tag{NFA18}
\]
末式用 NFA16 的 \(E_0(f_j\mid S_{j+1})=f_{j+1}\)。于是
\[
       E_0(\sigma-F)^2\le\eta,\qquad
       \sum_{j=1}^m E_0(f_j-f_{j+1})^2\le\eta .
 \tag{NFA19}
\]
\(F\) 只为证明使用。实际热浴不需要算 \(f_j\)。

将自由空间边按方向及起点坐标奇偶向量分色，三方向至多 48 色，取足够细的相容偶格。时间规下按同一时间奇偶一起分，故同时刻的面和逐时边链各自至多有一条同色边。两个副本可同时更新。以下三种投影可按任何预定次序出现。
* 保留全部 \(S_j,\ j\le m\) 的任意条件重抽。允许一次保留 \(\mathcal C\)，把整个外圈和号一起重抽。也可只重抽号，权用 NFA9。此类不计次数。
* 固定号，用一种颜色的任意预定子集作同时真条件热浴。一整色一次只收费一次。\(w_0=1\) 时，各条边给其它边的密度正比于 \(\exp\{\beta\langle s_e,U_e\rangle\}\)，\(s_e\) 由两个时间邻边和四个空间磁钉求和，固定边照实使用。未删版可用整色。保留版若碰 \(u_*\)，要按 \(w_0\) 对该处另作联合条件热浴。也可把中央读数与近邻区域作为上一类另做。
* 补抽一层或一组分开的层。要求每次对各个被动的测试截面，固定其下一个 \(S_{j+1}\)，且涉及不同测试截面的重抽块在给余部后条件独立。可取单层，任意多格边都只收一次。公共权不分解时不得分开抽。

任一第一类 \(P\) 满足 \(PF=F\)。其它每次都有
\[
                       \|(1-P)F\|_2^2\le\eta/m^2 .
 \tag{NFA20}
\]
例如整色，把待抽边按所在测试截面分组，未用边另分。给未抽边和号后，前 \(m\) 组的条件律是积，和未用组也分开。每组 \(f_j\) 的条件方差期望等于再固定所有其它组后的值，这时可以拿未动的 \(f_{j+1}\) 来预测。每组至多付 \(v_j-v_{j+1}\)。各组方差相加后除以 \(m^2\) 得 NFA20。特别，不能把一整色的费用又按边数相加。第三种重抽直接用同样证明。若每个测试截面只被动一次，各次确定的费用甚至可合并后才用 NFA19。

令 \(P_1,\ldots,P_l\) 为以上正交投影，\(G_0=F,\ G_i=P_iG_{i-1},\ D_*=\|F\|^2-\langle F,G_l\rangle\)。按算子作用的逆序在场上运行相应的 Markov 核。预定次序反过来同样允许。有
\[
 \begin{aligned}
 D_*&=\sum_i\langle(1-P_i)F,(1-P_i)G_{i-1}\rangle,\\
 D_*^2&\le \sum_i\|(1-P_i)F\|^2\,(\|F\|^2-\|G_l\|^2),
 \qquad \|F\|^2-\|G_l\|^2\le2D_* .
 \end{aligned}\tag{NFA21}
\]
第二式用了正交的平方损耗逐次相消。以 \(n_*\) 记收费次数。平稳路径的 \(F\) 首末差平方均值为 \(2D_*\)，故
\[
 E_0(F_{\rm end}-F_{\rm start})^2\le 4 n_*\,\eta/m^2,\qquad
 \Pr_0\{\sigma_{\rm end}\ne\sigma_{\rm start}\}
                   \le 3\eta(1+n_*/m^2).
 \tag{NFA22}
\]
末式用 NFA19 和三段平方和，符号差平方为四倍错误。完全不需要投影按某种对称次序排列。可预先独立随机选择次序，可给 \(\mathcal B\) 后选。读到当前私有场再按其值选投影通常不保平稳，本式没有涵盖。

更方便的实际次序是首末都重抽整个外圈连号，中间若干轮上述颜色更新，每轮都可再次重抽整个外圈。若两副本同等对待，交换两室使初始和末了的符号同时反号，故给初始正号的错率等于平稳错率。无对称时仍至多翻倍。无删减取原两根实际次序即可。保留时先按给正号的真实保留律启动。以 \(\mathfrak p\) 表最后换错的概率，按原 \(\mathcal B\) 平均有
\[
 \boxed{\quad
 \mathfrak p\le
 \begin{cases}
 C\varepsilon(1+n_*/L^2), & w_0=1,\\
 C\varepsilon+C e^{-d/2}(1+n_*/L^2),& w_0\ {\rm 用\ NFA13}.
 \end{cases}\quad}
 \tag{NFA23}
\]
常数可依固定 \(r\)。第二行用 \(\tau\ge1/2\)，其余墙只按概率一。第一次、最后一次**完整**抹去外圈，都阻止只从邻边认号。两根同墙协议用原场正积分即可，未声称高维重抽能在给定的计算预算内完成。

## 四　原边上的光滑函数，按物理横距的平方计费

本节给一条与 NFA4 无关的有限格引理。任何两根或任意有限根 NFA3 区间可以一起用，外部与内部可各有任意正权，分别作用在测试区的两边。它们可在各自一侧跨不同根、左右两端耦合。仍只要求给测试区各分界后的原作用分隔。所有概率可事先按这样的外权重算。

令 \(\varphi\) 为测试区外侧资料的平方可积实函数。可以是 \(\sigma\)，也可带其它外部随机标记。\(Y\) 是比整个测试区更靠里的报告。存在正、保一、保积分的线性映射 \(\mathsf F\)，其值只看 \(\mathcal L\) 内原空间边，满足
\[
 \boxed{\begin{aligned}
 E(\mathsf F\varphi\mid Y)&=E(\varphi\mid Y),\\
 \|\mathsf F\varphi\|^2+
       \frac{m^2}{784\beta}E|D\mathsf F\varphi|^2
                       &\le E\varphi^2 .
 \end{aligned}}\tag{NFA24}
\]
这里 \(m\) 为按下文留出间距的一批格间截口数，仍可取 \(m\asymp rL\)。\(D\) 是单位三球乘积的原边梯度。映射可用带外的外侧权构造，改变内侧权无需改变映射。所有积分和范数必须一起换底。这条性质也适用于事后再固定 \(Y\) 的情形。每个截口只用宽一格的原磁面。NFA24 在同一映射、同一张真实表上同时给一切系数，和逐方向另选光滑近似有别。

### 4.1　每口用一个分隔读数，再多读外侧一臂

在 \(\mathcal L\) 内由外而内取 \(m\) 口。每口同时跨左右两侧的一个 \(x\) 格，含所有副本及内部时刻的 \(xy,xz\) 面。相邻开口隔至少三格。每面记靠内的横边为 \(P\)，从同一起点经向外的 \(x\) 边、外横边、对应返回边组成的三边为 \(Q\)。以下 \(P,Q\) 表全口向量。把全部跨口 \(x\) 边划到外部。由有序字和时间规逐边链，在外、内两块的边底上，唯一的混合因子为
\[
                  \exp\{\beta P\cdot Q\}.
 \tag{NFA25}
\]
已给的两底不参与读数。所有向量按有向边的同一四元数框架内积，不把三段交换次序。

仅为构造函数，引入两个独立标准实高斯 \(N,N'\)，\(0\le t\le1\)，令
\[
 X=\sqrt\beta(P+Q)+N,\qquad
 Y_t=t\sqrt\beta Q+\sqrt t N',\qquad H_t=E(\varphi\mid X,Y_t).
 \tag{NFA26}
\]
\(X\) 的记号只在本节代指高斯读数。给 \(X=x\)，其似然乘 NFA25 的指数含
\[
 \beta P\cdot Q+\sqrt\beta x\cdot(P+Q)-\frac\beta2|P+Q|^2
       =\sqrt\beta x\cdot(P+Q)-\frac\beta2(|P|^2+|Q|^2).
 \tag{NFA27}
\]
两块完全分开。给 \(Y_t\) 只再乘外侧因子。故 \(H_t\) 对内侧权无依赖，给两读数后 \(\varphi\) 与全部内侧独立。特别是 \(P\) 不进入以下协方差。对 \(x,y\) 求导，取 \(t>0\)，
\[
 B_t=\sqrt\beta\,\mathrm{Cov}(\varphi,Q\mid X,Y_t),\qquad
 \nabla_x H_t=B_t=\nabla_y H_t,\qquad
 \frac{d}{dt}E H_t^2=E|B_t|^2 .
 \tag{NFA28}
\]
这里后验始终从当前整根真实底出发。第二份噪声只加在 \(Q\) 上，故无须把任何面改到负耦合。

末式可不用路径证明。给 \(X=x\) 后，令 \(p_t(y),a_t(y)\) 为乘
\(\exp\{y\cdot\sqrt\beta Q-t\beta|Q|^2/2\}\) 的条件均值及再插入 \(\varphi\) 的条件均值。二者均被 \(\partial_t+\Delta_y/2\) 消去。对商直接微分，
\[
 \left(\partial_t+\tfrac12\Delta_y\right)(a_t^2/p_t)
               =p_t|\nabla_y(a_t/p_t)|^2.
 \tag{NFA29}
\]
以方差 \(t\) 高斯密度积分，用其正向热方程分部即得。固定格、\(\varphi\) 有界时信号有界，高斯尾控制求导和分部，\(t\downarrow0\) 用 \(Y_t\to0\) 和有界收敛。平方可积版由下述收缩延拓。没有把观测强度 \(t\) 加到物理时间或辅助扩散中。

### 4.2　去掉两份高斯

记该口外横截面为 \(A_k\)，内截面为 \(P_k\)，\(k\) 由外向内编号。外横截面指 \(Q\) 用到的所有外横边。给 \(A_k\) 后，跨口的 \(x\) 边连同更内侧全部与 \(\varphi\) 分开。取
\[
 \begin{aligned}
 v_k&=\|E(\varphi\mid A_k)\|^2,\qquad
 G_{kt}(\xi)=E_{N,N'}[H_t(X,Y_t)\mid \xi],\\
 G_k&=\int_0^1 2t\,G_{kt}\,dt,\qquad
                  v_{k+1}\le\|G_k\|^2\le v_k ,
 \end{aligned}\tag{NFA30}
\]
\(\xi\) 此处为所有原场，\(v_{m+1}=\|E(\varphi\mid Y)\|^2\)。事实上对 \(P_k\) 或它内侧任一报告 \(Y'\)，NFA27 给
\[
 E(G_{kt}\mid Y')=E(H_t\mid Y')=E(\varphi\mid Y'),
 \qquad b(t):=E H_t^2\le v_k .
 \tag{NFA31}
\]
第一步只积分附加高斯，第二步是给 \(X,Y_t\) 后的独立。末式用给 \(A_k\) 后的分隔与条件期望收缩。取 \(Y'=A_{k+1}\) 给出 NFA30 的下端。这一步保留远端的**原投影**。

把 \(X,Y_t\) 按 NFA26 从原边生成，再对原边求导。给 \(\xi\) 对高斯平均，有
\[
 D G_{kt}=\sqrt\beta\, E_{N,N'}\big[
             (DP)^* B_t+(1+t)(DQ)^* B_t\mid \xi\big],
 \quad
 \beta^{-1}E|DG_{kt}|^2\le 49\,E|B_t|^2 .
 \tag{NFA32}
\]
\(DP,DQ\) 作用于不相交的边。\(DP\) 的算子范数至多一。\(Q\) 每行三个单位等距块或其切空间限制，同一外横边只用一次，每条跨口 \(x\) 边至多四次，故 \(\|DQ\|^2\le 3\cdot4\)。常数为 \(1+4\cdot12\)，不依赖副本数。左乘约定下反边微分为 \((e^{sv}U)^{-1}=U^{-1}e^{-sv}\)。NFA32 没有用交换群差分替代有序路径的导数。

在 \(t\) 上用 Cauchy，再分部，得到
\[
 \begin{aligned}
 \beta^{-1}E|DG_k|^2
 &\le196\int_0^1 t^2 b'(t)\,dt
   =196\left[b(1)-\int_0^1 2t b(t)\,dt\right]\\
 &\le196(v_k-\|G_k\|^2).
 \end{aligned}\tag{NFA33}
\]
积分权取 \(2t\) 的作用是连最后一口的梯度也能由该口自己的平方损失支付。直接只在强度一求导没有本式。给定一个实际 \(P,Q\)，构造函数时只用这两列和两份噪声的平均。

### 4.3　沿原横距分配权重

取
\[
 a_k=\frac{2(m+1-k)}{m(m+1)},\quad
 A_k^*=\sum_{l=k}^m a_l,\quad
 a_k^2\le \frac4{m^2}A_k^*,\qquad
 \mathsf F\varphi=\sum_{k=1}^m a_k G_k .
 \tag{NFA34}
\]
权和一，\(A_k^*=(m+1-k)(m+2-k)/(m(m+1))\)。不相交的原边梯度逐口正交。NFA30 给
\[
 \begin{aligned}
 \frac{m^2}{784\beta} E|D\mathsf F\varphi|^2
 &\le\sum_{l=1}^m a_l \sum_{k\le l}(v_k-\|G_k\|^2)\\
 &\le\sum_l a_l(v_1-\|G_l\|^2)\le E\varphi^2-\|\mathsf F\varphi\|^2 .
 \end{aligned}\tag{NFA35}
\]
NFA31 逐口给投影。所有步骤保正、保一，先给有界函数再用 \(L^2\) 完备性和梯度闭性延拓，得 NFA24。

另一个用法是完全不取标签。令 \(K\) 为任意外侧报告到内侧报告 \(Y\) 的真实条件期望，\(P_Y\) 为整个内室到 \(Y\) 的条件期望，\(\mathcal G=\beta^{-1}D^*D\) 用内室真实边缘取伴随。测试区包含在内室内，\(Y\) 也在内室。由 NFA24
\[
 K=P_Y\mathsf F,\qquad
 KK^*\preceq P_Y(1+m^2\mathcal G/784)^{-1}P_Y^* .
 \tag{NFA36}
\]
这是按当前底的算子序，先对 \((1+m^2\mathcal G/784)^{1/2}\mathsf F\) 用收缩即证。只靠右侧未必有可和的迹，不以它直接上控信息密度。

特别在 NFA16 取 \(\varphi=\sigma,\ Y=u_*\)，令 \(f=\mathsf F\sigma\)。正性给 \(|f|\le1\)。由于 \(E_0(f\mid u_*)=T\)，有
\[
 \boxed{\quad
 E_0 f=0,\quad 1\ge\|f\|^2\ge1-\eta,\quad
 \|f-T\|^2\le\eta,\quad \|M_R-f\|^2\le4\eta,\quad
 \beta^{-1} E_0|Df|^2\le784\eta/m^2 .
 \quad}\tag{NFA37}
\]
这里 \(M_R,T\) 在同一内室的保留边缘上比较，\(\|M_R-T\|^2\le\eta\)。\(f\) 只读内室深处的一批磁面，不用 \(\mathcal D,u_*\) 的实值。即使能由第一层单独判定原配对，也不能由这一事实推出 NFA37。

## 五　把作用的来源严格限到远处的磁力

### 5.1　外圈的真实条件协方差

记 \(\nu\) 为给 \(\mathcal B\) 后 \(\mathcal C\) 的保留边缘，\(\xi_c\) 为其变量。写 \(S_c\) 为两只内室的原作用和，公共面只分一次。将涉及内室和外圈的混合面全归外圈。置
\[
 L_s(\mathcal D)=\int e^{\beta S_{\rm out}(s;\mathcal D,\xi_o)}
                                    \,d\xi_o,\qquad
 d\nu=\frac{e^{\beta S_c} w_0(u_*)[L_+(\mathcal D)+L_-(\mathcal D)]}
                      {2\tau Z_1 Z_2}\,d\xi_c.
 \tag{NFA38}
\]
这里 \(e^{\beta S_c}e^{\beta S_{\rm out}}=W_s\)，\(S_{\rm out}\) 不再含已在 NFA8 移出的纯边界常数。外圈两种赋号用同一个底积分，号在求条件均值时仍须按 \(L_s\) 给权。以 \(\mathcal J\) 表外圈所有横跨 \(\mathcal D\) 的 \(xy,xz\) 面半迹之和对 \(\mathcal D\) 的左乘梯度，未乘 \(\beta\)。两侧和两根都读，未触及的槽置零。于是
\[
 \begin{aligned}
 M_R&=\frac{L_+-L_-}{L_++L_-}=E_0(M\mid\mathcal D),\\
 D\log\nu&=\beta D S_c+D\log w_0+\beta E_0(\mathcal J\mid\mathcal D),\\
 \boxed{\quad B_{\rm mag}:=\beta^{-1/2}D M_R
  =\sqrt{\beta}\,\mathrm{Cov}_0(\sigma,\mathcal J\mid\mathcal D)
  =\sqrt{\beta}\,\mathrm{Cov}_0(M,\mathcal J\mid\mathcal D).\quad}
 \end{aligned}\tag{NFA39}
\]
对 \(L_s\) 求导直接得到。\(M\) 的作用区是 NFA9 的一步，\(\mathcal J\) 在远处，二者相隔至少 \(r/9\) 减两格。\(M\) 在给定两根场后就是符号的条件平均，\(\mathcal J\) 在给场后确定。最后一式是两份真实外圈原场量的条件协方差。对缝版，NTR123 的一步在这里被搬到了固定正距离。没有插值端值、弱化面或略去未知外权。所读协方差包括所有共同框架的交叉项。

NFA13 还可用原场均值求导。令 \(J_u\) 为给中央截面后条内所有碰该截面的左右空间跨口面半迹之和的梯度。中央自身的时间链及 \(yz\) 面在条件协方差中消失，\(M\) 不直接读 \(u_*\)。故
\[
 D T=\beta\,\mathrm{Cov}(M,J_u\mid u_*),\qquad
 D\log w_0=\frac{2T\,D T}{h+1-T^2}\qquad(\text{NFA13}).
 \tag{NFA40}
\]
此处已固定 \(\mathcal B\)，第二式外的条件平均可以用未删律。给 \(u_*\) 后权为常数。NFA39、40 让下面的漂移和输入力全部由原面与真实重抽计算，理论上不需要任何配分函数的值。用有限次经验均值代替条件期望若要作严格估计仍须另控误差。

### 5.2　真实内室的单位系数扩散

定义 \(d_0=\beta^{-1/2}D\)，\(G=d_0^*d_0\)，伴随按 \(\nu\) 取。这里的 \(d_0\) 表示微分，NFA2 的 \(d\) 单独表示门槛。紧致积球上 \(\nu\) 光滑严格正，\(G\) 离散，常数为唯一零根。用 \(P_s=e^{-sG}\)，平稳的辅助时间为 \(s\)。真实物理时间高 \(b\) 仍固定。由 NFA37 的同一个 \(f\) 得
\[
 \lambda_2(G)\le\frac{784\eta}{(1-\eta)m^2},\qquad
 \left\|{\bf1}_{[\lambda,\infty)}(G)M_R\right\|
       \le 2\sqrt\eta+\frac{28\sqrt\eta}{m\sqrt\lambda}\quad(\lambda>0).
 \tag{NFA41}
\]
第一式在 \(\eta<1\) 使用。第二式对差用收缩，对 \(f\) 用能量。若已知在同一实验的正比例 \(\mathcal B\) 上 \(L^2\lambda_2(G)\) 有固定正下界，即可排除 NFA2。这里的 \(G\) 取外圈已积掉的边缘，单独固定两份配对时的内部生成元不能替代它。

还有一个实际的一位检验。从 NFA14 启动，留下内室，在 NFA39 的漂移下按 \(P_s\) 运行，末了按给内室的原后验独立重抽号。固定 \(\mathcal B\) 后有
\[
 \begin{aligned}
 E_0(\sigma_{\rm start}\sigma_{\rm end})&=\langle M_R,P_s M_R\rangle,\\
 0\le\langle M_R,(1-P_s)M_R\rangle
 &\le \big(2\sqrt\eta+28\sqrt{s\eta}/m\big)^2,\\
 \Pr_0\{\sigma_{\rm start}\ne\sigma_{\rm end}\}
 &\le \tfrac12\big[\eta+(2\sqrt\eta+28\sqrt{s\eta}/m)^2\big] .
 \end{aligned}\tag{NFA42}
\]
第一式先给初末内室。第二式把 \((1-P_s)^{1/2}\) 分别作用在 \(M_R-f,f\)，其范数至多一且 \(1-e^{-s\lambda}\le s\lambda\)。交换两根是 \(\nu\) 的保测等距，故真正从正号原配对启动也有同一错率。NFA23 的两行在这里可用 \(s\) 代 \(n_*\)。这提供了三种检验，分别为整圈重抽、逐色热浴和连续原边扩散。后两者计时不同。

## 六　从磁力到第二段固定距离的有向响应

把 \(d_0\) 按同一归一延拓到微分形式。令 \(G_1=d_0d_0^*+d_0^*d_0\) 为一形式上的加权 Hodge 算子。只需其在恰当一形式上的限制。对每个有限格，光滑函数上 \(G_1d_0=d_0G\)，由 \(d_0^2=0\)。每个正根的正交单位基通过 \(d_0/\sqrt\lambda\) 等距变成梯度子空间的正交基，以下逆只在正根取。用 \(\Pi_{\mathcal L}\) 保留原边槽在 \(\mathcal L\) 中的部分。核对 NFA39 中的力，定义
\[
 \begin{aligned}
 H_s&=e^{-sG_1}B_{\rm mag}=d_0P_s M_R,\qquad
 V_S=\Pi_{\mathcal L}\int_0^S H_s\,ds,\\
 V_\infty&=\Pi_{\mathcal L}G_1^{-1} B_{\rm mag},\qquad
 2\int_0^S\|H_s\|^2\,ds
       =\langle M_R,(1-P_{2S})M_R\rangle .
 \end{aligned}\tag{NFA43}
\]
每一项从 NFA39 的实际磁力出发。标量求逆也能直接给 \(V_\infty=\Pi_{\mathcal L}d_0G^{-1}M_R\)。这里的 \(G_1\) 包含边缘的全部 Hessian。若要在原边上构造之，NFA38 的附加 Hessian 只在 \(\mathcal D\) 和 \(u_*\) 各自的槽内，外圈贡献为
\[
 D^{\rm LC}D\log(L_++L_-)
   =\beta E_0(D^{\rm LC}\mathcal J\mid\mathcal D)
                  +\beta^2\mathrm{Cov}_0(\mathcal J,\mathcal J\mid\mathcal D).
 \tag{NFA44}
\]
\(D^{\rm LC}\) 是球乘积 Levi-Civita 导数。纯内室项仍用有序 Wilson 作用的完整 Hessian。不能只留逐点面迹、把色括号换成交换差分或删去上式第二项。无需先假设 Hessian 点态为正。

### 6.1　固定辅助时长的反向小量

取任意固定 \(T_0>0\)。NFA42、43 及 Cauchy 给
\[
 \boxed{\quad
 2\int_0^{T_0m^2}\|H_s\|^2\,ds
   \le(2+28\sqrt{2T_0})^2\eta,\qquad
 \sup_{S\le T_0m^2}\frac{\|V_S\|}{m}
   \le \sqrt{T_0/2}\,(2+28\sqrt{2T_0})\sqrt\eta .
 \quad}\tag{NFA45}
\]
相反，总平方积分的两倍至少为 \(1-\eta\)。对每个 \(\mathcal B\) 在有限格它都有限。这些陈述以 \(E_0\) 的范数计，不要求 \(H_0\) 有一致裸格上端。只要能证明固定 \(T_0\) 的第一笔在正比例的墙上有固定正下界，或能在同类墙上证明总平方费用的一定正比例已在该时限前释放，就与 NFA2 矛盾。正比例的墙上 \(M_R\) 本身若已不足，也可直接用 NFA17。

### 6.2　只靠低正谱仍须越过固定距离

由 \(d_0 f\) 只在 \(\mathcal L\) 有槽、\(M_R\) 均值零，得
\[
 \begin{aligned}
 \langle d_0 f,V_\infty\rangle
     &=\langle f,M_R\rangle\ge1-\eta-2\sqrt\eta,\\
 V_{\le\lambda}&=\Pi_{\mathcal L}
       {\bf1}_{(0,\lambda]}(G_1)G_1^{-1}B_{\rm mag},\\
 \langle d_0 f,V_{\le\lambda}\rangle
     &=\langle f,{\bf1}_{(0,\lambda]}(G)M_R\rangle
       \ge 1-\eta-2\sqrt\eta-\frac{28\sqrt\eta}{m\sqrt\lambda}.
 \end{aligned}\tag{NFA46}
\]
最后只对 \(f\) 的高谱用能量。若 \(0<\eta\le \eta_*\le1/256\)，取 \(\lambda=112^2\eta_*/m^2\)，NFA37 给
\[
 \boxed{\quad
 \min\{\|V_\infty\|,\|V_{\le\lambda}\|\}\ \ge\
           \frac{m}{56\sqrt{\eta_*}} .
 \quad}\tag{NFA47}
\]
真正的源和所投到的边相隔至少 \(r/16\)。这里不曾把谱投影后的源说成仍有原来的局部支撑。两个逆响应各自用 NFA46，未由一个向量加上别的谱段后模长必增作推理。常数可放宽。未删时可取 \(\eta_*=\sqrt{\varepsilon}\)，坏墙率 \(O(\sqrt{\varepsilon})\)。NFA13 时取 \(\eta_*=2e^{-d/2}\)，坏墙率 \(C\varepsilon\)。\(m\asymp L\) 给出了严格物理距离上的发散下端。若在原墙底正比例上 \(\|V_\infty\|/L\) 有界就已排除 NFA2。

也能作有限积分。若 \(\eta\le1/256\)，由谱给唯一的 \(S_*>0\) 使 \(\langle M_R,P_{S_*}M_R\rangle=1/2\)，则
\[
 \begin{aligned}
 S_*&\ge c m^2/\eta,\qquad
 \langle d_0 f,V_{S_*}\rangle
 =\langle f,(1-P_{S_*})M_R\rangle
 \ge \tfrac12-\eta-2\sqrt\eta,\qquad
 \|V_{S_*}\|\ge \frac{m}{112\sqrt\eta}.
 \end{aligned}\tag{NFA48}
\]
首式由 NFA42，末式由 NFA37。\(S_*\) 是本辅助实验的响应时间。它与谱隙倒数可不同。

### 6.3　逐层响应，允许保留全部方向的符号

还可不用把第二段内的各口相加后才作反查。对每一口单取 NFA30 的函数，记作 \(g_k^{\rm cut}\)，\(\varphi=\sigma\)，误差仍有 \(\|g_k^{\rm cut}-M_R\|\le 2\sqrt\eta\)。记 \(\Pi_k\) 只留这一口的磁面所读边槽。按 NFA33 逐口 Cauchy 后求和得
\[
 \boxed{\quad
 (1-\eta-2\sqrt\eta)^2
        \sum_{k=1}^m
          \big\|\Pi_kG_1^{-1}B_{\rm mag}\big\|^{-2}
       \le 196\eta\qquad(\eta\le1/256).
 \quad}\tag{NFA49}
\]
确实内积等于 \(\langle g_k^{\rm cut},M_R\rangle\)，而 \(\sum_k(v_k-\|g_k^{\rm cut}\|^2)\le\eta\)。这个式子约束固定宽区间内调和平均的响应。没有把 \(G_1\) 拆成独立裸格随机游走。若想用物理上端检验，只须在正比例的墙及正比例的这些口上将相应范数平方控制成 \(O(L)\)，即可矛盾。

## 七　一根真室上的指数多方向，仍在一张共同的表上

这一节不加第二根室。另抽的只是一列实得边界。先说明一根室的底怎样从原样本取得，再给共同的磁力检验。这里 \(\mathcal C,\mathcal D,\mathcal L\) 都只取一个副本。

### 7.1　一次抽列，列中只藏一个真号位

令 \(N=\lfloor e^{d/8}\rfloor\)。条件于 \(Z\)，按 NFA4 的 \(B\) 边缘独立抽 \(B_1,\ldots,B_N\)，公开整列 \(\mathcal A=(Z,B_1,\ldots,B_N)\)。用独立均匀位置 \(J\)，给 \(B_J,Z\) 抽一个条内 \(\xi\)。这与直接从 \(\Sigma\) 抽一根、把其 \(B\) 放到均匀随机位置、其它位置给同一 \(Z\) 独立补齐完全相同。因而**只有一根实际场**。未给列时场的边缘没变。给了列的底一般不等于未给列的底。

记 \(q=p(u\mid Z),\ k_i=k_{B_i}\)，同样用 \(k_i\) 表概率。定义
\[
 \begin{aligned}
 E_i&=\{u:k_i(u)\ge e^d q(u)\},\quad
 D_i=E_i\setminus\bigcup_{j\ne i}E_j,\quad a_i'=k_i(E_i^c),\\
 b_*&=\sum_{i\ne j}k_i(E_j),\qquad
 E\left[\tfrac1N\sum a_i'\right]\le\varepsilon,\quad
 E b_*\le N^2e^{-d}\le e^{-3d/4}.
 \end{aligned}\tag{NFA50}
\]
末式因给 \(Z,B_j\) 后 \(E_i^{\rm av} k_i(E_j)=q(E_j)\le e^{-d}\)，其中 \(E_i^{\rm av}\) 表只积第 \(i\) 个边界。除 \(\sqrt\varepsilon+e^{-d/4}\) 的列外，同时有均值至多 \(\sqrt\varepsilon\)、\(b_*\le b_0=e^{-d/2}\)。留 \(\mathcal I=\{i:a_i'\le\varepsilon^{1/4}\}\)，\(n=|\mathcal I|\)，则
\[
 n\ge (1-\varepsilon^{1/4})N,\qquad
 k_i(D_i)\ge1-\varepsilon^{1/4}-b_0\quad(i\in\mathcal I).
 \tag{NFA51}
\]
这些判断按整列预做，不用本次实际 \(u\)。保留 \(J\in\mathcal I\) 后给该列的先验才是 \(1/n\)。

可再加一项共同的末端保留 \(A=\bigcup_{i\in\mathcal I}D_i\)，或用 \(A\) 为整空间。以 \(w_i=k_i(A)\)、\(Z_i\) 为 NFA8 相应的分母。保留后每个位置和场的共同质量以及位置的概率分别为
\[
 \begin{aligned}
 d\Lambda(i,\xi)&=
  \frac{{\bf1}_{\mathcal I}(i){\bf1}_A(u)}
        {\sum_{j\in\mathcal I}w_j}\,
       \frac{e^{\beta[S_0(\xi)+\langle B_i,V(\xi)\rangle]}}{Z_i}\,d\xi,
 &\Lambda\{J=i\}&=\frac{w_i}{\sum_{j\in\mathcal I}w_j}\quad(i\in\mathcal I).
 \end{aligned}\tag{NFA52}
\]
这一根室没有两根交换的配分消去。给列后按此律，或在原抽样上同时做几道筛选。后一情形整列的分布还要按 \({\bf1}_{\rm 好列}\sum_{j\in\mathcal I}w_j/N\) 重权再归一，保留总率至少 \(1-C\varepsilon^{1/4}-Ce^{-d/4}\)。两种读法的以下结论都在每张好列上成立。

对任意实系数 \(c=(c_i:i\in\mathcal I)\)，取 \(\varphi=c_J,\ Y_c=\sum_{i\in\mathcal I}c_i{\bf1}_{D_i}(u)\)。以 \(\Lambda\) 为底，
\[
 \begin{aligned}
 \|\varphi-E(\varphi\mid u)\|^2
 &\le\|\varphi-Y_c\|^2\le \alpha\|\varphi\|^2,\qquad
 \alpha=
 \begin{cases}
 \varepsilon^{1/4}+5 b_0,& A\text{ 为整空间},\\
 4 b_0/(1-\varepsilon^{1/4}-b_0),& A=\bigcup_{i\in\mathcal I}D_i.
 \end{cases}
 \end{aligned}\tag{NFA53}
\]
确实漏掉全部 \(D_i\) 的行费用至多 \((a_i'+b_0)c_i^2\)，只在第一种情形有。误认 \(j\) 付 \(2(c_i^2+c_j^2)\)。总交叉和 \(b_*\) 同时控每行、每列，不需要再乘 \(n\)。最后除以 \(\sum w_i c_i^2\) 作相对比较。这一步是**所有方向同时**的。

### 7.2　只用相隔正距的两道带

取 \(\mathcal R\) 为 \(r/10\le |x|\le R\) 的左右两段，收带内全部内部时刻空间边和内外沿切向边。把 \(u\) 一侧整个积分。此处即使 \(A\) 不光滑，带边缘仍光滑严格正。因为 NFA52 的指示只读带外的 \(u\)，固定列和有限格后，保留区有正 Haar 质量，所有空间导数都可落在紧致原作用上。中央那一侧给到带内沿的是一个与 \(J\) 无关的公共正因子。另一侧仍是 \(L_i(\mathcal D)/Z_i\) 的和，\(L_i\) 按 NFA38 定义到一根室。

以该带边缘定义 \(G_{\mathcal R},(G_{\mathcal R})_1\)，归一与第五节相同。对每个 \(c\) 同时令
\[
 \begin{aligned}
 f_c&=\mathsf F\varphi,\qquad M_c=E(\varphi\mid\mathcal R)
                             =E(\varphi\mid\mathcal D),\\
 d_0 M_c&=\sqrt\beta\,\mathrm{Cov}(c_J,\mathcal J\mid\mathcal D),\\
 \|f_c\|^2&\ge(1-\alpha)\|\varphi\|^2,\quad
 \|M_c-f_c\|\le2\sqrt\alpha\|\varphi\|,\quad
 \|d_0 f_c\|^2\le(784\alpha/m^2)\|\varphi\|^2 .
 \end{aligned}\tag{NFA54}
\]
前两式由分隔与 NFA52 求导，预测 \(J=i\) 时 \(L_i/Z_i\) 一项都不能漏。末行由 NFA24 投影到 \(u\) 以及 NFA53，\(M_c\) 对 \(u\) 的投影也一样。这里给 \(u\) 后的条件平均在整根带与 \(u\) 的共同律上取。实际 \(f_c\) 是只在 \(\mathcal L\) 上的函数。按含重数自小计，常数占第一根，由极小极大
\[
 \boxed{\qquad
 \lambda_n(G_{\mathcal R})\le
       \frac{784\alpha}{(1-\alpha)m^2},\qquad
 \operatorname{Tr}\exp(-sG_{\mathcal R})
       \ge n\exp\!\left(-\frac{784s\alpha}{(1-\alpha)m^2}\right).
 \qquad}\tag{NFA55}
\]
这里 \(\log n\ge d/8-O(1)\)。同一批函数在整内室上也有相同的原边费用。保留 \(A\) 强化了慢时间下端，未给中间带另加势。

令 \(\lambda=112^2\alpha/m^2,\ \alpha\le1/256\)。以 \(c\) 在 NFA52 的位置边缘下均值零为准，NFA46、47 原样给
\[
 \boxed{\quad
 \left\|\Pi_{\mathcal L}{\bf1}_{(0,\lambda]}((G_{\mathcal R})_1)
       ((G_{\mathcal R})_1)^{-1}
       \sqrt\beta\,\mathrm{Cov}(c_J,\mathcal J\mid\mathcal D)\right\|
      \ge \frac{m}{56\sqrt\alpha}\,\|c_J\| .
 \quad}\tag{NFA56}
\]
因此从位置到远带的这张线性表有 \(n-1\) 个方向的共同下端，平方和下端还要乘 \(n-1\)。可去掉正谱低窗，但仍只在正根取逆。NFA55、56 的增益是在同一根室和同一组位置条件下。没有把这组额外条件从生成元的底中抹去。

### 7.3　也可不筛任何位置，不在末端删

在 NFA50 的全部 \(N\) 个位置上令 \(Kc=E(c_J\mid u)\)。统一使用 \(1/N\) 的位置先验。单取第 \(i\) 个坐标预测 \({\bf1}_{\{J=i\}}\) 用 \({\bf1}_{D_i}\)，求和得
\[
 \operatorname{tr}(1-K^*K)\le\sum_i a_i'+2 b_* .
 \tag{NFA57}
\]
因为错认别的位置时两个指标都错，全部未认时只有一个指标错。用 \(\sqrt N\) 归一坐标。故在相同的好列上，至少 \(N(1-2\varepsilon^{1/4})\) 维子空间有 NFA53 的关于最优投影的误差界，取 \(\alpha=\varepsilon^{1/4}\) 且只比较最优投影。常数在其中。在这个子空间用 NFA54–56 即可。删项版本的好处是可以不先求特征方向，或使 \(\alpha\) 到 \(O(e^{-d/2})\)。

## 八　反查第一层假信号，仍用紧致四维 Wilson 作用

下面两条有限格上端与 NFA4 无关。只需隐藏边与原号所用的两片分开。可取无条件 Wilson 底，也可在远处乘任何非负、可积、归一后非零的权，包括原号混合。以下不删，使用 NFA8 的两根实验。记 \(N_\partial\) 为隐藏边数。缝版 \(N_\partial\asymp g L^3\)，端面版 \(N_\partial\asymp b L^3\)。

### 8.1　原序第一层的确会锁死

在这两种几何，充分多格时有普适常数 \(c,C>0\)，
\[
 \boxed{\qquad
 E_{\mathcal B} E(1-M^2)
  \ \le C \exp\{-c N_\partial\beta^2/(1+\beta)^3\}.
 \qquad}\tag{NFA58}
\]
这里 \(M\) 是 NFA9 的一步值，尚未抹去任何外圈。在固定任意正 \(\beta\) 或 \(1\lesssim\beta\lesssim\log L\) 时，薄缝或整短端只要相应方向有若干格，指数就已很大。

给出证明。令 \(z(s)=\int_{S^3} e^{s\cdot v}dv\)，归一球测度，\(s\in\mathbb R^4\)。有
\[
 z(s)\asymp e^{|s|}(1+|s|)^{-3/2},\qquad
 \nabla^2\log z(s)\succeq c(1+|s|)^{-2}I_4 .
 \tag{NFA59}
\]
沿 \(s\) 用极角 \(\theta\)，底为 \(2\sin^2\theta\,d\theta/\pi\)。上端用 \(1-\cos\theta\ge 2\theta^2/\pi^2\)，下端在 \(l=(1+|s|)^{-1/2}\) 倍的 \([1/4,1/2]\)、\([1,5/4]\) 两段各自已够。因此倾斜律下两段各有固定正质量，余弦相隔至少 \(c l^2\)，沿轴方差至少 \(c l^4\)。横向三个方向方差各为 \(E\sin^2\theta/3\ge c l^2\)，交叉为零。Hessian 就是这个协方差。由中点强凸性，任意 \(|s|,|t|\le6\beta\) 有
\[
 \int\sqrt{\frac{e^{s\cdot v}}{z(s)}\frac{e^{t\cdot v}}{z(t)}}\,dv
  =\frac{z((s+t)/2)}{\sqrt{z(s)z(t)}}
  \le \exp\{-c |s-t|^2/(1+\beta)^2\}.
 \tag{NFA60}
\]

在全部隐藏边中，选出 \(\mathcal E\)，大小至少 \(c N_\partial\)。缝版每条取往内一步的对应空间边 \(v_e\)，端面版取 NFA9 三段路径中间的同向横边 \(v_e\)。选定方向和奇偶类，即可使 \(v_e\) 彼此不同且任两条不在同一基本面或时间链的相邻位置。可只取一缝或一端的同向 \(y\) 边。每条 \(v_e\) 的局部场只在一项中会随隐藏边界改变，端面版是与外横边相对的面，缝版是一步的链项。

以 \(p_1,p_2\) 记两种 \(B_1,B_2\) 的单室条件密度。给同一份未选的条内变量 \(\xi'\)，两种律各自的 \(v_e\) 是独立的 NFA60 左端两种球律。对应局部场相差 \(\beta O_e(B_{1e}-B_{2e})\)，其中 \(O_e\) 是由已给的跨口边的左右乘决定的实正交矩阵，缝版取恒等。对 \(\xi'\) 的两个边缘最后再用 Cauchy，即使它们很不同也有
\[
 \int\sqrt{p_1 p_2}\le
 \exp\left\{-\frac{c\beta^2}{(1+\beta)^2}
                      \sum_{e\in\mathcal E}|B_{1e}-B_{2e}|^2\right\}.
 \tag{NFA61}
\]
两室正负号下的密度记为 \(p_+,p_-\)，它们的亲和系数为 NFA61 左边的平方。平稳混合下 \(E(1-M^2)=\int 2p_+p_-/(p_++p_-)\le\int\sqrt{p_+p_-}\)。

还必须积实得的 \(B_1,B_2\)，此处没有给它们平坦先验。给同一根其它一切原边，包括时间键，所选任一 \(B_{1e}\) 只是原空间边的左右旋转。原号与公共 \(Z\) 都不读该原边。它在给其它边后是参数模至多 \(6\beta\) 的球律，故按 NFA59，其 Haar 密度至多 \(C(1+\beta)^{3/2}\)。放开其它资料只混合这些律，给 \(Z\) 的第二份独立 \(B_2\) 也可全部给出。由三球帽体积，固定足够小的 \(c_1\)，
\[
 \Pr\{|B_{1e}-B_{2e}|^2\ge c_1/(1+\beta)
             \mid Z,B_2,(B_{1e'})_{e'\ne e}\}\ge\tfrac12 .
 \tag{NFA62}
\]
因而对 NFA61 的积逐条取条件平均，每条至多乘
\((1+e^{-c\beta^2/(1+\beta)^3})/2\le e^{-c'\beta^2/(1+\beta)^3}\)。这给 NFA58，不要求不同边界值之间独立。

若只做固定号的真条件热浴和给全部室内的换号热浴，平稳时每次换号的错率就是 \(E(1-M^2)/2\)，作并即可得到指数多次的假慢。把号先在全部室内积分掉，取两根全 \(\zeta\) 上相同归一的扩散 \(G_{\rm all}\)，也有
\[
 \begin{aligned}
 \beta^{-1}|D M|^2&\le C\beta N_\partial(1-M^2)^2,\\
 E_{\mathcal B}[1-\langle M,e^{-sG_{\rm all}}M\rangle]
   &\le C(1+s\beta N_\partial)
                            e^{-c N_\partial\beta^2/(1+\beta)^3}.
 \end{aligned}\tag{NFA63}
\]
首式由 NFA9 对有序路径求导，每条边被有限次使用。次式用 \(1-e^{-s\lambda}\le s\lambda\)。这是未抹外圈的假小量。它甚至允许真正更新全部连续场，号每次都用当前后验。只有原边热浴、没有外圈重抽时，长时间不换号本身几乎没有远距判别力。

### 8.2　同一作用上真正抹掉一段，强耦合给反向

现在令 \(q_*=18\tanh\beta<1\)，按固定 \(\beta>0\) 反查。只用原条内作用，对任意两组实得或指定 \(B_1,B_2\)，其它 \(Z\) 相同，有
\[
 \boxed{\quad
 {\rm TV}(p_1^{\mathcal C},p_2^{\mathcal C})
      \le C L^4 q_*^{c rL},\qquad
 E M_R^2\le 2 C L^4 q_*^{c r L}.
 \quad}\tag{NFA64}
\]
第一式的 \(\mathcal C\) 指一根内室。每条私有边有至多两个时间邻边及四个空间面的十二个同面邻边。改变一条邻边时局部场变动模至多 \(2\beta\)，对数似然的振幅至多 \(4\beta\)。归一纠偏后 TV 至多 \(\tanh\beta\)。具体地，若似然在 \([a,b]\) 内、均值一，割线给 TV 至多 \((1-a)(b-1)/(b-a)\)，在 \(b/a\le e^{4\beta}\) 下最大值为 \(\tanh\beta\)。充分细格无重合，按关联次数计用十八为松上端。

两室单边随机扫描，更新同一位置，条件律用最大耦合。初始各用自己的平稳边缘。记各处不一致概率为向量，固定边界处按最坏一，私有处更新后按邻边不一致概率乘上述系数求和。将扫描的时均取收敛子列，更新前后相减的平均趋零，所得私有处每一项不超过这同一邻边和。自 \(\mathcal C\) 任一点迭代到首次能接触不同边界之前，至少能走 \(c r L\) 步，行和至多 \(q_*\)。所有内室边作并得第一式。第二式由于给内室的正负号密度是两边缘交换次序的积，故 \(E M_R^2\le E|M_R|={\rm TV}(p_+^{\mathcal C},p_-^{\mathcal C})\) 再用两次第一式。

在 NFA22 的真实协议若首末各有一次完整外圈重抽，中间插任意预定保平稳核的积 \(P\)，则
\[
       |E(\sigma_{\rm start}\sigma_{\rm end})|
       =|\langle M_R,P M_R\rangle|\le E M_R^2 .
       \tag{NFA65}
\]
从真实正号开始也可用副本对称的协议。此时换错率趋 \(1/2\)，与 NFA58 在同一作用、同一两根底上同时成立。若加 NFA13，重算内室边缘有 \(E_0 M_R^2\le E M_R^2/\tau\)，也不能既有高保留又有强远信号。强耦合的条件不覆盖要排除的弱耦合史。NFA64 是校准及一段真正的原作用上端，并非已经在目标子列完成反向。

## 九　只给 \(Z\) 的一根真室，固定底上消去任意多方向

前两根的检验不需要逐一算谱，第七节给单室却有额外一列条件。本节**完全去掉这列，甚至不公开一个实得 \(B\)**。代价是末了读平方和，单个方向未必大。全节都在同一给定 \(Z\) 的未删 \(\Sigma\) 上。

### 9.1　由中央向外作光滑预测，磁力由外向内

以 \(\mu\) 为一根 \(\mathcal C\) 给 \(Z\) 的真实边缘，以 \(\pi\) 为 \(B\) 给 \(Z\) 的真实边缘。以 \(\mu\) 取第五、六节的 \(G,G_1,d_0\)，原 \(\mathcal D,\mathcal L\) 都只用这一根。所有标量空间先去常数。对 \(v\in L^2_0(\pi)\) 置
\[
 \begin{aligned}
 Av&=E(v(B)\mid\mathcal C,Z)=E(v(B)\mid\mathcal D,Z),\\
 Kv&=E(v(B)\mid u,Z),\\
 Jv&=d_0 A v=\sqrt\beta\,\mathrm{Cov}(v(B),\mathcal J\mid\mathcal D,Z).
 \end{aligned}\tag{NFA66}
\]
\(\mathcal J\) 仍只读横跨 \(\mathcal D\) 的空间磁面。与 NFA39 同一求导，外圈对各 \(B\) 应乘 \(\pi(dB)/Z_B\)，\(Z_B\) 是 NFA8 的单室归一，或直接使用给 \(\mathcal D,Z\) 的真重抽。外圈给 \(B,Z\) 时的条内密度随 \(B\) 两两比至多 \(e^{4\beta N_\partial}\)，由 NFA8 比分子和分母各一次即知。因此在每个有限格 \(A,K,J\) 都是 Hilbert–Schmidt 算子，最后一项还用磁面梯度有界。没有把这个粗上端当成物理距离上的上端。

现将 NFA24 的方向倒过来。在 \(\mathcal L\) 内取 \(m\asymp L\) 口，源为中央的 \(u\)，目标取 \(\mathcal D\)。每口的跨格边现在随靠中央的那一方，\(Q\) 从另一边向中央走。仍是 NFA25 的有序恒等式。所得映射记为 \(F\)，从中央函数到整内室，值只读 \(\mathcal L\)。令 \(D_F=d_0 F\)。有
\[
 \begin{aligned}
 K&=F^* A,\qquad
      F^*F+(m^2/784)D_F^*D_F\preceq1,\\
 T_s&=\Pi_{\mathcal L}\int_0^s e^{-tG_1}J\,dt
                =\Pi_{\mathcal L}d_0 G^{-1}(1-P_s)A,\\
 \boxed{\quad K= F^* P_s A+D_F^* T_s,\qquad 0\le s\le\infty .\quad}
 \end{aligned}\tag{NFA67}
\]
首式因 \(F\) 对 \(\mathcal D\) 保留原投影，\(Av\) 是 \(\mathcal D\) 函数。末式是分部，\(D_F\) 支撑仅在测试带。逆在正谱上，\(P_\infty=0\) 在去常数空间。这样每个 \(v\) 的输入都是固定正距之外的原场磁力。\(J\) 与 \(T_s\) 用条件均值定义，完全不用 \(R_B\)。\(A\) 及 \(K\) 也能用原场条件均值算。

### 9.2　去掉前 \(e^{cU^2}\) 项仍须有大响应

记 \(s_j(H)\) 为映射 \(H\) 的奇异值，\(\mathcal Q_l(H)=\sum_{j>l}s_j(H)^2\)。对给 \(Z\) 后的 \(R_B\)，除至多 \(\sqrt\varepsilon\) 的 \(Z\) 外，
\[
       1+\|K\|_{\rm HS}^2=
       \iint R_B(u)^2\,\pi(dB)q(du)
           \ge e^d(1-\sqrt\varepsilon),\qquad q=p(du\mid Z).
       \tag{NFA68}
\]
因为真联合下 \(R_B\ge e^d\) 的概率已够。常数在完整算子上占一。给同一好 \(Z\)，一切 \(s\) 及非负整数 \(l_0,l_1\) 同时有
\[
 \boxed{\quad
 e^d(1-\sqrt\varepsilon)-1-l_0-l_1
   \ \le\ \mathcal Q_{l_0}(P_s A)+\frac{784}{m^2}\mathcal Q_{l_1}(T_s).
 \quad}\tag{NFA69}
\]
证明把 NFA67 的行算子 \((F^*,mD_F^*/28)\) 作用到列 \((P_s A,28T_s/m)\)。行是收缩。分别取列两项的最优 \(l_0,l_1\) 秩截断，相加后的秩至多 \(l_0+l_1\)，剩余平方和受右边控制。另一方面 \(K\) 为收缩，删去任何 \(l_0+l_1\) 个奇异方向至多损失这个数。即证。特别地
\[
 \begin{aligned}
 \mathcal Q_l(T_\infty)&\ge \frac{m^2}{784}
                    \big[e^d(1-\sqrt\varepsilon)-1-l\big],\\
 \mathcal Q_{l_0}(P_s A)&\le
        \sum_{j>l_0}e^{-2s\lambda_j^+(G)}
                        \quad(s>0).
 \end{aligned}\tag{NFA70}
\]
\(\lambda_j^+\) 只数正根。固定 \(s=T_0L^2>0\)，若这个原边缘的热迹尾已经小，则不必把响应积到任意长，NFA69 直接给截到 \(s\) 的响应尾。第六节里固定时长的小量只针对两根赋号的一个单位输入和不同的底，两者没有相反的断言。NFA69 即使在一个很大的有限维子空间内完全不管响应，余项仍有下端。

若只查正性和平方和，可给 \(B\) 用有限分割的指标，经过去均值和正交归一后按 NFA66 逐个输入求和。递增分割生成 Borel 资料，有限格下 Hilbert–Schmidt 尾给收敛。也可不求奇异方向，NFA69 中用任意规定秩的近似残差平方和作更宽的右端。给 \(\mathcal D,Z\) 下的同一外圈独立重抽两次，\(Jv\) 等于两次 \(v\) 差和磁力差之积的条件均值乘 \(\sqrt\beta/2\)。这说明未删的这一版在量的定义上也不需要估计似然值。没有给出高效采样或有限分割复杂度。

### 9.3　只用一个真边缘的谱，重用固定宽带内不同的小段

还可将 NFA36 连乘。仍以给 \(Z\) 的 \(\mu\) 取唯一的 \(G\)，各段共用这个底。取原测试带内等间距 \(M\asymp L\) 口，间距至少五格，分成 \(1\le p\le M\) 个连续小段，各有至少 \(\lfloor M/p\rfloor\) 口。段与段之间放径向成对切向截面。这些截面与 \(B,u\) 依次分隔，给每段取由外到内的条件期望 \(K_i\)。NFA24 对每个 \(K_i\) 都可把 \(\mathsf F\) 的范数和梯度留在整个 \(\mu\) 上。故对所有 \(j\ge1\)
\[
  s_j(K_i)\le
       \left(1+\frac{\lfloor M/p\rfloor^2}{784}\lambda_j^+(G)\right)^{-1/2}.
  \tag{NFA71}
\]
对中间一层的函数只需在 \(\mu\) 上作等距嵌入。对 \(K\) 的 \(j\) 次外幂用算子范数次乘性。首尾额外条件期望都是收缩，且 \(\|\wedge^j K\|=\prod_{a=1}^j s_a(K)\) 由奇异分解即得。定义
\[
 \begin{aligned}
 D_j&=\min_{1\le p\le M}
  \exp\!\left[
       -\frac p j\sum_{a=1}^j\log\!\left(
           1+\frac{\lfloor M/p\rfloor^2}{784}\lambda_a^+(G)\right)
       \right],\\
 s_j(K)^2&\le D_j
   \le\min_{1\le p\le M}
       \left(1+\frac{\lfloor M/p\rfloor^2}{784}
                         \lambda_{\lceil j/2\rceil}^+(G)\right)^{-p/2}.
 \end{aligned}\tag{NFA72}
\]
方向越多，可以取越多小段。仅在 \(\lambda=\lambda_{\lceil j/2\rceil}^+\le1\) 时，若 \(M\sqrt\lambda\ge2\)，取 \(p=\lfloor M\sqrt\lambda\rfloor\) 已给 \(D_j\le e^{-cM\sqrt\lambda}\)。未把这类衰减不经求和就当作谱表有界。

一种有限截断的用法是把外面的 \(A\) 一并保留。记 \(H\) 为给 \(\mathcal D\) 到 \(u\) 的条件期望，\(K=H A\)，此处把 \(A\) 的值域限制在 \(\mathcal D\) 上。NFA72 也给 \(s_j(H)^2\le D_j\)。将 \(H\) 截成前 \(n\) 项，余项算子范数平方至多 \(D_{n+1}\)，乘 \(A\) 后剩余 Hilbert–Schmidt 平方至多 \(D_{n+1}\|A\|_{\rm HS}^2\)。故对所有 \(n\)
\[
 \boxed{\quad
 e^d(1-\sqrt\varepsilon)-1
     \le \sum_{j=1}^{n}D_j+D_{n+1}\|A\|_{\rm HS}^2
     \le \sum_{j=1}^{n}D_j+D_{n+1}e^{4\beta N_\partial}.
 \quad}\tag{NFA73}
\]
首项用 \(K\) 的前 \(n\) 项，最后的尾用上述近似。NFA73 是一个充分的反向检验，最后一项往往很粗。NFA69 更偏向局部，NFA73 则只需一张原边缘的谱。两者都没有声称弱耦合下能将右端压到所需量级。

## 十　三个方向的反查

### 10.1　从原紧致强耦合的 TV 升到逐点和有向平方和

NFA64 的 TV 本身不足以上控 NFA69。再把内室沿 \(\mathcal D\) 固定，在两种 \(B\) 下只对外圈运行 NFA64 的耦合。此时 \(\mathcal D\) 相同，外圈靠它一侧每条边到不同边界仍有 \(c r L\) 格。每一槽的磁力只看至多三条外圈边，模至多一。故各槽条件均值之差至多 \(C q_*^{c r L}\)。记 \(N_D\) 为一根 \(\mathcal D\) 的边数。用 NFA39 的对数求导，在每条边上走至多 \(\pi\) 的测地线。对任意固定 \(B,B'\) 的两内室边缘 \(p_B^c,p_{B'}^c\)，
\[
 \begin{aligned}
 \sup_{\xi_c}\left|\log\frac{p_B^c(\xi_c)}{p_{B'}^c(\xi_c)}\right|
       &\le \delta_*:=C\beta N_D q_*^{c rL},\\
 \|K\|_{\rm HS}^2\le \|A\|_{\rm HS}^2
       &\le (e^{\delta_*}-1)^2 .
 \end{aligned}\tag{NFA74}
\]
先得振幅，再用归一把零放进上下界之间。第一式也适用于将分母或两者分别按任意概率混合，故第二式由 NFA66 的去常数核给出。此上端对分母采用哪一种真外权完全一致，只要求条内给完整边界后是 NFA3。

还可控制全时。有固定 \(B,Z\) 时，在全部私有边上取归一 \(G_{\rm op}\)。沿任一乘积测地线，速度为 \((X_e)\)，一个有序面半迹的二阶导模至多 \((\sum_{e\in p}|X_e|)^2\)，由逐段乘法与逆边求导即得。逐时链用两项。每条私有空间边至多入四个空间面、两项逐时链。由三球 Ricci 为二，
\[
 \|{\rm Hess}\,S\|\le 4\cdot4+2\cdot2=20,\qquad
 \lambda_1^+(G_{\rm op})\ge 2/\beta-20,\qquad
 \lambda_1^+(G)\ge e^{-2\delta_*}(2/\beta-20)>0 .
 \tag{NFA75}
\]
第二式的证明是对正特征函数作带权分部。未归一算子 \(H=\beta G_{\rm op}\) 满足
\(\|Hf\|^2=E|{\rm Hess}\,f|^2+E({\rm Ric}-\beta\,{\rm Hess}\, S)(Df,Df)\)，由交换梯度和迹二阶导并在紧球上分部。右端至少为 \((2-20\beta)\langle f,Hf\rangle\)。这里“正特征”指根为正。取只读内室的函数仍得同一 Poincaré 界。再按 NFA74 与固定一份 \(B\) 的边缘比较，方差用减最优常数，方差和梯度各损至多 \(e^{\delta_*}\)。\(q_*<1\) 已使 \(2-20\beta>0\)。未删两根只需用固定配对积律作比较，损失改成 \(e^{4\delta_*}\)。

由 NFA67 对全部 \(s\) 有
\[
  \|T_s\|_{\rm HS}^2\le
      \min\big\{s,1/\lambda_1^+(G)\big\}\ \|A\|_{\rm HS}^2 ,
                      \qquad 0\le s\le\infty .
 \tag{NFA76}
\]
因为每个根的平方乘子为 \((1-e^{-s\lambda})^2/\lambda\)，最后还作正交投影。故固定强耦合时，**整张表**在固定正距上连全时平方和也指数小，虽然第一层原号交换同样指数慢。NFA75 的粗 Hessian 下端随 \(\beta\) 增大就失效，不可只保留球曲率。

### 10.2　同一空间几何的非紧高斯

用 [ESL81–82、95](../physical-slices199/README.md) 及 [NTR62–66](../physical-trace200/README.md) 的时间规实二次对照。在固定 \(Z\) 后，外区可有半正定附加高斯作用，不能绕进所选中间段。零模先按那些对照取商。取两对径向横截面，在 \(R\) 与 \(r/2-g/2\) 之间，间距 \(m_x\ge c rL\)，两底在这段上已给。\(B\)、外一对、内一对、内室依次成链。按时间零端正弦 \(j=1,\ldots,n_b-1\) 和两周期频率 \(k\) 取
\[
 \begin{aligned}
 m_t&=2\sin(\pi j/(2n_b)),\quad
 \kappa^2=4\sum_{i=1}^2\sin^2(\pi k_i/L),\quad
 \lambda=m_t^2+\kappa^2,\quad
 \gamma=2\,\operatorname{arsinh}(\sqrt\lambda/2),\\
 |v-\kappa h|^2+m_t^2|h|^2
     &=\lambda |h-\kappa v/\lambda|^2+(m_t^2/\lambda)|v|^2,\\
 P_{\rm end}
     &=\beta c'\sinh\gamma\coth(m_x\gamma)
       \begin{pmatrix}1&-\theta\\-\theta&1\end{pmatrix},\quad
 \theta=\operatorname{sech}(m_x\gamma),\quad c'\in\{1,m_t^2/\lambda\}.
 \end{aligned}\tag{NFA77}
\]
末行用节点半质量分配解格间递推。纵向小系数保留。积掉余场后精度两个对角块各加半正定阵，交叉标准化两侧因子为收缩。内室与 \(B\) 的典型相关 \(\rho_j\) 逐个不超过排序后的 \(\theta_j\)，因为链上的标准化协方差相乘。对每个二元正态，联合相对边缘积的密度比平方积分为 \((1-\rho^2)^{-1}\)，直接配方可得。于是取全部实重数和左右两侧，
\[
 \begin{aligned}
 \log(1+\|A\|_{\rm HS}^2)
    &=2 I(B:\mathcal C\mid Z)
      =\sum_j-\log(1-\rho_j^2)\le C_r e^{-c r/b},\\
 E_{\mathcal B\mid Z}E M_R^2
    &\le 2\|A\|_{\rm HS},\qquad
  \sup_s\|T_s\|_{\rm HS}^2/m^2
    \le C_r b^2(e^{C_r e^{-c r/b}}-1).
 \end{aligned}\tag{NFA78}
\]
此处 \(I\) 在每个给定的 \(Z\) 上计算。末列几何和用 \(m_x\gamma\ge c r(j/b+|k_1|_L+|k_2|_L)\)，取 \(r/b\) 足够大。第二行第一式其实一般成立。交换积律的 TV 先用两倍单室 TV，再经单室混合边缘作三角不等式，按 \(B\) 平均后用 Cauchy。末式用 NFA76。内室每条空间边的时间两端已钉住，二次型扣去内室自己的逐时链后仍半正定，外场取 Schur 补保留这一下端。因此 \(G\) 的首正根至少 \(4\sin^2(\pi/(2n_b))\)，也可直接旋转坐标按一维 Hermite 展开。三独立色使第一行乘三。两种趋零 \(b\) 都反向，固定 \(b\) 也可预定足够小使配对信号远低于一。未用这张高斯表替代紧致场。

### 10.3　原物理门槛

* **紧致 \(U(1)\)。** 沿 [G §9](../physical-group120/README.md)、[PE §12](../physical-pressure137/README.md) 逐固定形状先加细，\(\beta=B_*\log(1/a_{\rm lat})\)，\(B_*>8\)，保留紧平坦角和磁通。以 \(v_j=\coth(\pi j/32)\) 计，一色及三独立色有
\[
 \limsup\frac{K(2)}{\sqrt{K(1)K(3)}}
        \le [4v_1v_3/(v_1+v_3)^2]^q<1,\qquad q=1,3 .
 \tag{NFA79}
\]
  故有效热秩发散时已过不了 NFA1 第二个条件。这个检验没有用 NFA77 的非紧方差取代通量和。
* **三色 Maxwell。** 热长 \(j\rho x\)、空间 \((x,Y,Z_c')\)，保留整数电磁通量。固定 \(Z_c'\)、同增 \(x=Y\) 时通量因子渐近 \([x/(j\rho Z_c')]^3\)，三时比 \(K(1)K(3)/K(2)^2\) 的这一因子趋 \(64/27\)。固定两横长再拉长 \(x\) 则热秩有界。去谐和后的一个最低纵动量横光子，\(n_x=x/a_{\rm lat},\,n_y=Y/a_{\rm lat}\)，
\[
 Y E_\gamma=2 n_y\,\operatorname{arsinh}\sin(\pi/n_x)
  \longrightarrow
   \begin{cases}2\pi,& n_x=n_y\longrightarrow\infty,\\
                  0,&n_x/n_y\longrightarrow\infty .
   \end{cases}\tag{NFA80}
\]
  等长时反动量对 \(4\pi<32\)，不能把固定 \(Y\) 的长盒倒过来使用。
* **共形与固定临界宽。** 等比形状上如果完整首根归零热迹各有正有限极限，\(X\) 有界。正权两族 \(u,v\) 重数 \(p,q\) 给
\[
 (pu+qv)(pu^3+qv^3)-(pu^2+qv^2)^2=pquv(u-v)^2 .
 \tag{NFA81}
\]
  伴随两味形式两圈的 \(2-40z=0\) 不证明共形，热超杨–米尔斯另有模空间和费米自旋边界，超迹不能代替正迹。固定三维 Ising 解禁闭临界宽 \(Z_c=1/T_c\) 给 \(Z_c/u_n\to0\)，固定裸 \(N_\tau\) 又给 \(N_\tau a_{\rm lat}\to0\)，都不符合 NFA1 的等比前缀。
* **紫外。** NFA58、63 已在原作用上给出假慢。另有
\[
 \beta\,4\sin^2(\pi/L)\to0,\quad
 \sin^2(kx)+\cos^2(kx)=1,\quad
 8\sin^2(\pi/4)=4,\quad
 gg''-(g')^2=ab(v-w)^2 e^{-(v+w)t},\quad g=ae^{-vt}+be^{-wt}.
 \tag{NFA82}
\]
  恢复物理平方单位要乘 \(a_{\rm lat}^{-2}\)。实场同点模方不分辨低频与 \(\pi/2\)。NFA26、28 只是逐口的概率恒等式，NFA42、67 的辅助时间不等于物理转移时间。[原输入](../physical-stride168/INPUT.md) (29)、(54)–(60) 中的同色逐边保和、共同系数与 Gram、正窗、\(d\chi\)、有序色括号、混合项仍需核对。没有把 NFA32 的逐面等距当成共变导数的谱隙证明。

## 十一　把外圈的一次换配传到更深处，只读三个真符号

这一节给另一种固定距离的方向性检验。起点在 \(\mathcal D\) 外，终点至少再远 \(r/16\)。没有配分、没有力的微分、没有辅助高斯，也不需要算 NFA24 的光滑函数。**只读三次符号**。未删版本的每一步都是原条件抽样。先给出读法，因为要避免把平稳下两个符号本来就相同的高概率误作传播。

### 11.1　一次扰动及两个不同的末端

这一节重新以 \(P\) 记离散转移，以 \(P_i\) 记单次条件投影。固定 \(\mathcal B\)，用 NFA14 平稳底。在当前场上保留 \(\mathcal C\) 重抽整个外圈和号的投影记为 \(P_0\)。另取固定号下的 NFA20 各整色投影 \(P_i\)，覆盖全部私有空间边，保留版的中心按实际联合条件抽。每步独立选择一项，令
\[
       P=p_0P_0+\sum_{i=1}^h p_i P_i,\qquad
       p_i>0,\quad\sum_{i=0}^h p_i=1,\qquad
       (1-P)\sigma=p_0(\sigma-M_R).
       \tag{NFA83}
\]
例如 \(p_0=1/2\)，其它均分。\(h\) 在本节是颜色数。\(P\) 是正半定自伴收缩。有限格固定 \(\mathcal B\) 时，对去常数空间有 \(\|P\|<1\)。确实选定一个先做 \(P_0\)、再遍历所有色的顺序，其发生率正。各次的归一条件密度相对被抽变量的 Haar 积及均匀符号有正下界，由有限格的严格正性和紧致性。按此顺序逐步换成均匀更新，可在末端抽出固定正比例的整底独立刷新，再与平稳底比较。这里不要求下界对格细一致。

1. 从真实平稳配对启动，号为 \(\sigma_0\)。只拿初始内室，独立补一份整个外圈和号，记副抽的号为 \(\sigma'_0\)。副抽的场**不带进**下一步。
2. 从原来的整根对运行 \(P\) 共 \(k\) 步，当前号为 \(\sigma_k\)。
3. 另选预定截面 \(S\)，可以是 \(\mathcal L\) 的任何测试截面，或中央 \(u_*\)。只给末态的 \(S\) 和始终固定的 \(\mathcal B\)，按真条件律补全其它一切并重抽号 \(\widehat\sigma_k\)。这次补全包括 \(\mathcal D\)，不能继续给出它。

每次检验在两种末端中择一。定义
\[
 \begin{aligned}
 C_k&=E_0(\sigma_0\sigma_k),\\
 g_k&=p_0 E_0[(\sigma_0-\sigma'_0)\sigma_k],\\
 r_k&=p_0 E_0[(\sigma_0-\sigma'_0)\widehat\sigma_k],\qquad
 R_k=\max\{0,r_k\}.
 \end{aligned}\tag{NFA84}
\]
最后的正部在求均值**以后**取。每项只需报告三位，或分别做两次二位配对。这是统计量的读数数目。生成平稳样本、按 NFA105 决定保留和执行整块重抽时，内部随机数和补抽次数不含在这三位内。副抽和正式路径给初始状态后独立。若只保留两次起始符号不同时的样本，则要再乘 \(2p_0\Pr_0(\sigma_0\ne\sigma'_0)\)，按原 \(\sigma_0\) 与末端符号的乘积取均值。不能把这个很小的换号率消掉。两个副本同等对待，故每项也可从真正的正号启动。NFA13 版本需先按给正号的真实保留律启动。

### 11.2　确实隔着一段，且总响应趋一

记 \(f=E_0(\sigma\mid S)\)，\(v=E_0f^2\)，\(1-\eta\le v\le1\)。取 \(L_k=(1-P)P^k\)，则
\[
 \begin{aligned}
 g_k&=C_k-C_{k+1}=\langle\sigma,L_k\sigma\rangle,\qquad
 r_k=\langle\sigma,L_k f\rangle,\\
 L_k&\succeq0,\qquad \sum_{k\ge0}L_k=1
                 \quad\text{在去常数空间},\\
 r_k&=0\qquad(0\le k\le\lfloor rL/32\rfloor).
 \end{aligned}\tag{NFA85}
\]
前两行由 NFA83 及独立副抽直接得到。末行用有限格的严格支撑。未到 \(\mathcal D\) 时，\(P_0\) 对该函数不动。任一固定号整色更新只把所读边增加到同面的邻边或逐时的邻边。被更新的同色边各自分开，碰 \(w_0\) 时最多还读整张中央对 \(u_*\) 及其同面邻边。其它未用的抽样整组积分为一。故一次最多向外增加一个 \(x\) 格加端点余量，按两格算已够。还未读到依赖号的那条边界。这样 \(P^k f\) 依旧只读 \(\mathcal C\)，与 \(\sigma-M_R\) 正交。特别 \(r_0=0\)，这里的下端不能由静态的高识别率本身在时刻零实现。

每个 \(L_k\) 上分别用 Cauchy，有
\[
 \boxed{\begin{aligned}
 &g_k\ge0,\qquad \sum_{k\ge0} g_k=1,\qquad
      \sum_{k\ge0}r_k=v,\\
 &\sum_{k\ge0}\frac{(r_k-g_k)^2}{g_k}\le 1-v,\qquad
       v^2\le\sum_{k\ge0}\frac{r_k^2}{g_k}\le v,\\
 &\sum_{k\ge0}|r_k-g_k|\le\sqrt{1-v},\qquad
       \sum_{k\ge0}\max(0,-r_k)\le (1-v)/4,\qquad
       v\le\sum_{k\ge0}R_k\le1 .
 \end{aligned}}\tag{NFA86}
\]
零分母对应的 \(r_k\) 也为零，该项记零。第二行先配 \(f-\sigma\)，再配 \(f\)，平方费用各为 \(\|f-\sigma\|^2=1-v,\|f\|^2=v\)。下端用第一行和 Cauchy。负部用 \((r_k-g_k)^2\ge -4r_k g_k\)。因此即使不用任何比值，\(R_k\) 仍是总量至多一、至少 \(1-\eta\) 的非负响应，负部总损失只需 \(O(\eta)\)。还可按预定不相交的时段先合并 \(r_k,g_k\)，再取正部或平方比，相同的不等式依旧成立。

### 11.3　所有预定扩散时长的反向小量

令 \(a_N=\sum_{k<N}g_k\)。对 \(P\) 的预定随机顺序逐个用 NFA22，有
\[
 \begin{aligned}
 a_N&=2\Pr_0(\sigma_N\ne\sigma_0)\le6\eta(1+N/m^2),\\
 \sum_{k<N} R_k
     &\le \sum_{k<N}|r_k|
       \le a_N+\sqrt{(1-v)a_N}\le 9\eta(1+N/m^2),\\
 \sum_{k<N}\frac{r_k^2}{g_k}
     &\le (\sqrt{a_N}+\sqrt{1-v})^2
                    \le12\eta(1+N/m^2).
 \end{aligned}\tag{NFA87}
\]
还可以只看某一滞后。因为 \(L_k-L_{k+1}=(1-P)^2 P^k\succeq0\)，有 \((k+1)g_k\le a_{k+1}\)，同样 \((k+1)\langle f-\sigma,L_k(f-\sigma)\rangle\le1-v\)。再用一次 Cauchy，
\[
       (k+1)|r_k|\le
            a_{k+1}+\sqrt{(1-v)a_{k+1}}
                 \le 9\eta(1+(k+1)/m^2).
       \tag{NFA88}
\]
因而在两种 \(\varepsilon\) 下，对固定任意 \(T_0>0\)，未删版按原 \(\mathcal B\) 平均有
\[
 \boxed{\quad
 E_{\mathcal B}\sum_{k\ge0}R_k \ge 1-C\varepsilon,\qquad
 E_{\mathcal B}\left(\sum_{k<T_0L^2}R_k+
      \sup_{k<T_0L^2}(k+1)|r_k|\right)
       \le C_{T_0}\varepsilon .
 \quad}\tag{NFA89}
\]
NFA13 版在 \(\tau\ge1/2\) 上逐墙用 \(2e^{-d/2}\) 代 \(\eta\)，其余墙直接用 NFA86 和 NFA88 中间项的常数界。甚至对 \(N=o(m^2 e^{d/2})\)，保留版的前段总量仍趋零。若只求某一预定的分段响应，\(r_k\) 可先在这些墙上求平均再按段作和，最后取正部。第一行的总量下端和前段的上端仍成立。

对固定强耦合未删的同一实验，由 NFA64，\(v\le E M_R^2\) 指数小。NFA86 的 \(\sum r_k^2/g_k\le v\) 给 \(\sum R_k\le\sqrt v\)，连全时正响应也消失。相反 \(g_k\) 的总和永远为一。这一区别正是第三步另重抽整个内外、只给远端 \(S\) 的理由。以上没有把带符号的 \(r_k\) 本身称为概率，也没有把所有 \(k\) 的积分当成在某个固定 \(k\) 已发生的信号。

## 十二　任意正耦合的原作用上端，去掉未控的高序号尾

这里给 NFA73 一个有限的闭合截断。用到 \(SU(2)\) 的**三维**球面和有序混合面。界对 \(\beta\) 没有小耦合条件，对每个固定 \(Z\) 成立，也不用边缘高斯近似。关键是任意外权下，横过 \(n\) 个混合面的条件期望，其奇异值 \(p\) 次和对 \(\beta\) 只需每面 \((1+\beta)^{3/2}\)，即使 \(0<p<1\) 也成立。单面幂在独立球的检验上是最优的。用在原条上，取短缺口与中间磁面两者较小的截断。

### 12.1　一般的两边条件期望

令一对变量 \(z,w\) 的联合相对两份有限正底正比于
\[
 e^{\beta\langle P(z),Q(w)\rangle},\qquad
 P,Q\in(S^3)^n,\quad n\ge1 .
 \tag{NFA90}
\]
任意单边权可并入各底，不要求各边界分量独立。记真实边缘为 \(\lambda,\nu\)，联合对 \(\lambda\otimes\nu\) 的密度为 \(K_0(z,w)=a(z)b(w)e^{\beta\langle P,Q\rangle}\)。它给出从 \(L^2(\nu)\) 到 \(L^2(\lambda)\) 的条件期望 \(H\)，含常数。以下 \(C\) 是普适常数。要证
\[
 \boxed{\qquad
 \sum_j s_j(H)^p\le
       \Gamma_p(n):=\big[C\,p^{-11/2}(1+\beta)^{3/2}\big]^n
          \qquad (0<p\le1).
 \qquad}\tag{NFA91}
\]
所有单边密度与 \(n\) 可变。上端只要求每个 \(Q_e\) 模不超过一。截到去常数空间、先取某一侧报告、再给另一侧报告作条件平均，均只会减小各奇异值。

先备一个可直接使用的秩一展开估计。若 \(H\) 是绝对可和的秩一算子之和，各项算子范数为 \(c_i\)，则
\[
 \sum_j s_j(H)^p\le\sum_i c_i^p,\qquad
 x^p=p(1-p)\int_0^\infty \min(x,t)t^{p-2}dt\quad (0<p<1).
 \tag{NFA92}
\]
确实固定 \(t>0\)，取所有 \(c_i>t\) 的项共 \(l\) 个，其和秩至多 \(l\)。余项的核范数至多 \(\sum_{c_i\le t}c_i\)，并控制 \(\sum_{j>l}s_j(H)\)。后者也可由奇异值的极小极大对输入再加 \(l\) 个正交条件直接得到。故对 \(\min(\,\cdot\,,t)\) 先得首式的对应不等式，积分即证。\(p=1\) 直接用核范数。以下按整张表的展开求和，不需把互有重叠的分块当正交块。

### 12.2　单块的有序展开

先设 \(\beta\ge1\)，\(h=\beta^{-1/2}\)。每个 \(P_e\) 取绝对值最大的一个坐标和其符号，平手按固定次序。八种图之一写成
\(P_e=P(y_e)=(y_e,\pm\sqrt{1-|y_e|^2})\)，坐标作相应排列。余下 \(y_e\in\mathbb R^3,\ |y_e|\le\sqrt3/2\)。整个闭球上 \(\|DP\|\le2,\ \|D^2P\|\le8\)。以下先在一个固定的图组合上做，最后乘至多 \(8^n\)。

将 \(y=(y_e)\) 按边长 \(h\) 的立方格分箱，箱号 \(a_0=\lfloor y/h\rfloor\in\mathbb Z^{3n}\)。在非空箱取一份代表 \(\bar y\)。给定该箱，再按
\(b_0=\lfloor DP(\bar y)^*Q/h\rfloor\) 分另一边。对固定 \(a_0,b_0\) 得到一个直积块，记对应的受限算子为 \(H_{a_0,b_0}\)，范数为 \(t_{a_0,b_0}\le1\)。移去单边项后剩余指数是
\[
 \begin{aligned}
 E&=\beta\,\langle y-\bar y,DP(\bar y)^*Q-hb_0\rangle\\
  &\quad+\beta\,\langle P(y)-P(\bar y)-DP(\bar y)(y-\bar y),Q\rangle
          =\sum_{\ell=1}^{4n}f_\ell(z)g_\ell(w),\\
 &\hspace{40pt}\|f_\ell\|_\infty\|g_\ell\|_\infty\le 12 .
 \end{aligned}\tag{NFA93}
\]
首行每个坐标的积至多一。次行每面只有一个图坐标有二阶余项，至多 \(4\beta |y_e-\bar y_e|^2\le12\)。各图的排列和符号从头到尾固定。

因而块核可写为 \(u(z)v(w)\exp E\)，两个单边因子非负，已含整个真实归一和分块指示。按正性以 \(u,v\) 各自的归一化作试向量，有
\(\|u\|_2\|v\|_2\le e^{48n} t_{a_0,b_0}\)。对每个 \(\exp(f_\ell g_\ell)\) 逐项展开，各多重指标给秩一项。其系数按 NFA92 意义求和，
\[
 \sum_{\text{本块}} c_i^p
 \le e^{48np} t_{a_0,b_0}^{\,p}
       \left(\sum_{k\ge0}(12^k/k!)^p\right)^{4n}
 \le (C p^{-4})^n\, t_{a_0,b_0}^{\,p}.
 \tag{NFA94}
\]
最后把 \(k\) 大于某个固定数时的 \(12^k/k!\) 以 \(2^{-k}\) 控制。零块取零。同理在 \(0<\beta<1\) 时用原来的 \(4n\) 个球坐标直接作一次展开即可得 NFA91。

### 12.3　不能支付两侧箱数的乘积

对一份实际的 \(y,Q\) 置
\[
  W=DP(y)^*Q,\qquad Z_*=9y+W,\qquad
  c_*=9a_0+b_0,\qquad |Z_*-h c_*|\le18\sqrt{3n}\,h .
  \tag{NFA95}
\]
这里 \(W,Z_*\) 只在本段表示实向量。每坐标的 \(c_*\) 只有 \(C/h\) 种。把同一个 \(c_*\) 下的直积块合计。两块上任取一点和一点，差记为 \(\Delta\)。在两个相应的图点各作一次有界二阶余项展开，可得
\[
 \begin{aligned}
 \langle\Delta P,\Delta Q\rangle
   &\le \langle\Delta y,\Delta W\rangle+8|\Delta y|^2\\
   &=\langle\Delta y,\Delta Z_*\rangle-|\Delta y|^2
      \le (|\Delta Z_*|^2-|\Delta y|^2)/2,\\
 \beta\langle\Delta P,\Delta Q\rangle
   &\le C n-\tfrac14|a_0-a'_0|^2 .
 \end{aligned}\tag{NFA96}
\]
首行对 \(Q_e\) 用 \(y_e\) 处的线性项，对 \(Q'_e\) 用 \(y'_e\) 处的线性项，各余项至多 \(4|\Delta y_e|^2\)。末式用 \(|\Delta y|^2\ge h^2|a_0-a'_0|^2/2-3nh^2\)。这一步正是只需三个坐标、且不重复乘两边箱数的原因。

对真实的核有
\[
 \begin{aligned}
 K_0(z,w)K_0(z',w')
 &=e^{\beta\langle\Delta P,\Delta Q\rangle}K_0(z,w')K_0(z',w),\\
 t_{a_0,b_0}t_{a'_0,b'_0}
 &\le \exp(C n-|a_0-a'_0|^2/4)
                      \qquad(c_*=c'_*).
 \end{aligned}\tag{NFA97}
\]
第二式在两个直积块上各取非负的单位左右试向量，乘入第一式积分。右侧两个交叉积分各至多一，由**整张真实条件期望**为收缩。再取上确界。交叉点无需落在原块。允许 \(b_0\) 的分箱依 \(a_0\) 而改变，交换后仍用整表收缩。

选同一 \(c_*\) 下范数最大的块，其第一侧箱号 \(a_*\)。由较小范数的平方不超过两者之积，并且给 \(a_0,c_*\) 后至多一个 \(b_0\)，
\[
 \sum_{9a_0+b_0=c_*} t_{a_0,b_0}^{\,p}
   \le e^{C n}\sum_{a\in\mathbb Z^{3n}} e^{-p|a|^2/8}
   \le (C p^{-3/2})^n .
 \tag{NFA98}
\]
已将 \(a_*\) 平移到零。一维高斯和用一加积分。把 NFA94 与 NFA98 相乘，对图和 \(c_*\) 的至多 \(8^n(C/h)^{3n}\) 项相加即证 NFA91。为使截断可直接指定，NFA91 例如可取很宽的 \(C=e^{1200}\)。NFA94 括号内的和用 \(12^k/k!\le e^{24}2^{-k}\) 控为 \(2e^{24}/p\)。NFA96 中 \(C=1946\) 已够。NFA98 给 \(e^{973n}(7/\sqrt p)^{3n}\)。图组合与 \(c_*\) 的总数至多 \(8^n(43/h)^{3n}\)，相乘即够。

单面幂的核对可取两侧各自独立 Haar 为原底，\(P,Q\) 各为本边本身。由 NFA59，此例有
\[
              \|H\|_{\rm HS}^2
        =\left(\frac{z(2\beta)}{z(\beta)^2}\right)^n
        \asymp_n (1+\beta)^{3n/2}.
 \tag{NFA99}
\]
记号 \(z(\beta)\) 取模为 \(\beta\) 的向量。因为奇异值不超过一，NFA99 也是任一 \(0<p\le1\) 下的量级下端。此对照只校准一个口，沿固定距离仍能有很大额外衰减。

### 12.4　在真正的单室上截尾

NFA8 的单室实际联合底给 \(B\) 的因子为 \(\pi(dB)/Z_B\)，私有一边用 \(e^{\beta S_0}d\xi\)。这恰是 NFA90，\(n=N_\partial\)。只读内室或中央是再作收缩。每个 NFA25 的口也是 NFA90，取 \(n=N_f=4(n_b-1)L^2\)，左右两侧、两个横方向，一根。跨口的 \(x\) 边都在同一边，\(Q\) 是原三段路径，允许不同面共享格边。取 NFA71 的 \(M\) 个小段，每段一口。各段端截面之间的真实条件期望由本口整表前后加收缩得到。按 NFA72 的外幂论证，每个段的前 \(j\) 个奇异值的积再用算术几何平均。故在任意 \(\beta>0\)
\[
 \boxed{\begin{aligned}
 &1+\|A\|_{\rm HS}^2\le \Gamma_1(N_\partial),\\
 &s_j(K)^2\le \min\left\{D_j,\
      (\Gamma_p(N_\partial)/j)^{2/p},\
      (\Gamma_1(N_f)/j)^{2M}\right\}\qquad (0<p\le1).
 \end{aligned}}\tag{NFA100}
\]
这里第二行仍只数去常数空间。特别对 \(J\ge1\)，用积分上控单调尾，
\[
 \begin{aligned}
 \sum_{j>J}s_j(K)^2
   &\le \min\left\{\frac{J}{2/p-1}
               \left(\frac{\Gamma_p(N_\partial)}{J}\right)^{2/p},
      \frac J{2M-1}\left(\frac{\Gamma_1(N_f)}J\right)^{2M}\right\},\\
 p_*&=1/\log(e+\beta),\\
 J_*&=\left\lceil\min\left\{\Gamma_{p_*}(N_\partial)^{2/(2-p_*)},
                   \Gamma_1(N_f)^{2M/(2M-1)}\right\}\right\rceil .
 \end{aligned}\tag{NFA101}
\]
在 \(J_*\) 处尾至多一。NFA68 因此给出不再带未知尾项的同底反向检验，
\[
 \boxed{\qquad
       e^d(1-\sqrt\varepsilon)-2
        \le \sum_{j=1}^{J_*}D_j
       \quad\text{除至多 }\sqrt\varepsilon\text{ 的 }Z .
 \qquad}\tag{NFA102}
\]
第一种截断的对数除以 \(N_\partial\) 至多
\(\frac32\log(1+\beta)+\frac{11}{2}\log\log(e+\beta)+C\)，因为 \(p_*\log(e+\beta)=1\)。第二种除以 \(N_f\) 至多
\((1+1/(2M-1))(\frac32\log(1+\beta)+C)\)。常数可从证明逐项放宽，不要求按边缘另定。沿 \(\beta=O(\log L)\)，每面只需 \(O(\log\log L)\) 的截断对数。它对固定高、短缝更偏向第一种，对最薄时间档可取第二种。这个原作用上端消除了高序号尾，**没有**估好 NFA102 内部的正根。若要排除 NFA2，仍需要在正比例的 \(Z\) 上使有限和低于左端，或改用前面任一方向性试验。

## 十三　给全上底、仅两处下缝的真桥版本

这一节专门接 [EX101–106](../physical-slit200/README.md)，用原时间键，给两张常距公共片。它有两点区别。可以只动预定的一个方向，输出要收三段。可以在真桥上直接用局部规不变子空间，不固定时间规。此时跨口力含时间面。

### 13.1　两张公共片，全部条件平均只用其间的普通作用

取最薄档 \(b=B_0U^{-2/3}\)，预定两张相距固定小正数的整时间片 \(D_-,D_+\)，关于短条中点对称，位置如 EX101。给两张片及短条两底的四处缝以外的水平边，记为 \(\omega_h\)。用 \(J_\pm\) 记上下两对缺口。输出 \(Y=(x_-,u,x_+)\) 是原左、中、右三段，读原横边和时间键，角边按 EX101。下述 \(B,Z\) 各取一行。以 \(\alpha(Z)\) 表给 \(Z\) 后实际 \(\log[p(Y\mid Z,B)/p(Y\mid Z)]\ge d_1\) 的概率，\(d_1=d/3\)。
\[
 \begin{array}{c|c|c|c}
 & Z & B & E_Z\alpha(Z)\\ \hline
 \text{两底}&\omega_h&(J_+,J_-) &\ge1-CU^{-5/8}\\
 \text{固定上底}&(\omega_h,J_+)&J_-&\ge\frac12-CU^{-5/8}
 \end{array}\tag{NFA103}
\]
第一行用 EX103，第二行用 EX102，反向同样。取 \(Z\) 的分布仍是 \(\Sigma\) 的真边缘。一旦给 \(D_-,D_+\)，其间真场就是完整空间三环上的原条件桥。给其余公参、抽 \(B\)、再补其它原边，只需这个桥的正积分，不需再用隐藏号。短条本身没有固定两端。那些端点已在 \(Y\) 里，不能把它们先给定并将 EX102 用在余下的 \(u\) 上。

给 \(Z\) 后取两份 \(B_1,B_2\)，按 NFA8 换配两份整桥内其余的场。此时 NFA8、9 完全成立，只要把 \(V_e\) 换成原水平缺口边在前后两个时间面上的**两条**有序三段路径之和。碰该处的水平面皆全在给定水平边上，能整体移去。两个时间面分别往两张公共片方向，不能只取朝 \(Y\) 那面。\(bL\gg1\) 保证两处不直接相接。第十二节可直接按 \(2\beta\) 及半个路径和使用。

用 \(T=E(\sigma\mid Y_1,Y_2,\mathcal B)\) 及 NFA11 的对数优势 \(D\)，按原抽样有
\[
 \begin{aligned}
 \Pr(\sigma D\ge d_1/4)&\ge E_Z[1-(1-\alpha(Z))^2]-4 e^{-d_1/4}\\
 &\ge E_Z\alpha(Z)-4 e^{-d_1/4}.
 \end{aligned}\tag{NFA104}
\]
两实配只要一个达到门槛，另一个不低于 \(-d_1/4\)，两错配各不超过 \(d_1/4\)。实配至少一个成功的概率如首式。为避免“另一个”的选择问题，另付两实配中任一个低于 \(-d_1/4\) 的事件，其并界是 \(2e^{-d_1/4}\)。两次错配各再付相同的单次代价。

### 13.2　无须算密度的共同保留

对第二行的真条件样本，仍取 NFA13，改用 \(h_1=e^{-d_1/8}\) 代 \(h\)。以下方法也给前文任一 \(h\) 的**精确保留币**。给已经看见的两份 \(Y\) 和 \(\mathcal B\)，每轮独立进行下列抽取。

1. 以 \(h_1/(h_1+2)\) 的概率直接接受。
2. 其余时重新按给两份 \(Y\) 的原条件律独立补两次，得到两个新的符号。若不同便拒绝，相同则回到第一步。

每次补全需要连号一起补，且按未删版本。两号不同的概率为 \((1-T^2)/2\)。故最终接受率、按墙接受率及原墙总率为
\[
 w_0=\frac{h_1}{h_1+1-T^2},\qquad
 \tau(\mathcal B)=E(w_0\mid\mathcal B),\qquad
 \bar\tau=E_{\mathcal B}\tau
       \ge\tfrac12-CU^{-5/8}.
 \tag{NFA105}
\]
使用 NFA104 及好事件上 \(1-w_0\le4h_1\)。每轮停止率至少 \(h_1/(h_1+2)\)，期望次数可能很大。当前样本的实得号从未用于接受决定。碰终端 \(Y\) 的条件更新也可按未删的真条件提出，用同一枚保留币筛选，不接受则重新提出。

若只在给定 \(\mathcal B\) 上重试，使用 NFA14 的分母。若每次连墙也重新抽，墙律成为 \(\tau(\mathcal B)\,dP(\mathcal B)/\bar\tau\)。于是
\[
 \begin{aligned}
 \Pr_{\mathcal B}\{\tau\ge1/4\}
   &\ge\tfrac13-CU^{-5/8},\qquad
   \eta\le 4h_1 \quad(\tau\ge1/4),\\
 E_{\text{连墙保留}}\eta
   &\le h_1/\bar\tau .
 \end{aligned}\tag{NFA106}
\]
前者按未删的原墙计。第二行是另一种保留法，故连不先判定 \(\tau\) 都可以使用。NFA103 的两底版无需保留，直接有 NFA12。固定上底版的原先验质量下端仍只取近一半。

实际抽取的依赖可以具体写清。一旦取得 \(\Sigma\) 的实得公共片和其余已给资料，给 \(Z\) 后的 \(B\) 可从全桥自由边的独立 Haar 候选按原作用拒绝抽样，再只留下 \(B\)。之后任一次未删的两根条件重抽，给定全部应保留的边，在其余边用独立 Haar，若连号重抽再用均匀币。对两根共计 \(N_P\) 个保留在指数中的面，用 \(\exp\{\beta(\sum_p\Re U_p-N_P)\}\) 接受。纯边界项须对两个赋号一致地计入或移去。因 NFA8 的共同分母，所得恰为所需条件律，接受率至少 \(e^{-2\beta N_P}\)。保留版再作上述保留币。这说明即使在连续边值上也有不用求密度值的精确抽法，计算量可能极大。最初的实得公共片仍须按规定的 \(\Sigma\) 来源取得。

### 13.3　第二段距离和局部规不变读数

在 \(D_-,D_+\) 间的全部时刻，以 \(-r,0,r\) 为三个中心，取到最近中心的空间横距 \(z\)。以内室 \(z\le r/4\)，测试带 \(r/10\le z\le r/6\)。每次把三只室的六道横截面当作一组，给全部私有切向边 \(t,y,z_{\rm axis}\)，水平已定处跳过。真实条件分隔 NFA16 仍成立。横向上，隐藏边、内室外沿、测试带和 \(Y\) 各相邻两处相隔至少 \(r/16\)。不必知道是三段输出中的哪一段起主要作用。

在任一跨口 \(x\) 格，时间面 \(xt\) 和 \(xy,xz\) 同样写作 NFA25，跨口 \(x\) 边都分到三段路径那一侧。已固定的一部分边在路径内照实乘，若整个面只读一侧私有边则归单侧权。次序保持不变。同一跨口边至多入六条路径，故
\[
 \|DQ\|^2\le18,\qquad 1+4\cdot18=73,\qquad
 \|F\varphi\|^2+\frac{m^2}{1168\beta}E|D F\varphi|^2
                          \le E\varphi^2 .
 \tag{NFA107}
\]
第三式用 \(16\cdot73=1168\)，与 NFA24 同一构造。原边分色用四方向、四坐标奇偶至多六十四色。整色、重抽、第三节和第十一节的三符号结论全部适用。时间规版的纯磁力在此变为三种原跨口面之力，NFA39 的条件协方差不变形。NFA41–49 只需把 \(28\) 换为 \(\sqrt{1168}\)、\(196\) 换为 \(292\)，其余取这两个数相应的平方或固定倍数。

例如固定上底，按连墙保留抽一次，随后在该墙的真实保留底上运行，取任一测试截面或全部 \(Y\) 作第三个符号的条件。用 NFA86、87 可得
\[
 E_{\text{连墙保留}}\sum_{k\ge0}R_k\ge 1-C h_1,\qquad
 E_{\text{连墙保留}}\sum_{k<N}R_k\le C h_1(1+N/L^2).
 \tag{NFA108}
\]
这是一个只给上底全值、下底两处始终联合的预定方向读法。初次总保留率至少 \(\frac12-o(1)\)，之后的估计不丢这一半的概率。用未删一根真场做第九节的另一种读法也可行。对原 \(Z\) 至少 \(\tfrac13-CU^{-5/8}\) 的质量有 \(\alpha(Z)\ge1/4\)，故在 NFA68–70 以 \(e^{d_1}/4\) 代 \(e^d(1-\sqrt\varepsilon)\)，按 NFA107 换常数。十二节的 \(N_f\) 改为六道原桥截面上的私有混合面数上端。

最后核对局部规变换。在所有不碰固定边的私有顶点作独立 \(SU(2)\) 旋转，固定 \(Z,B_1,B_2\) 或单根给 \(Z\) 时也固定隐藏边的端点。原桥积分不变，\(T\) 和保留权不变。任一标量号的预测在该群下不变。可将 NFA107 的预测函数按群平均，保留对远端的投影，梯度费用由等距性和 Jensen 不增，函数仍只读同一带。单根版 NFA71 的相邻截面彼此隔格，作用于其中一面的这些顶点旋转不动另一面，故条件期望只用不变子空间，输出也在其内。\(G\) 与群作用交换，可以全程只取这个子空间上的正根。所取群只涉及未碰固定边的顶点。这里说的规不变辅助谱与 NFA1 的物理 Gauss 热迹仍须分别计算。

## 十四　严格沿用 PA49 的端对与四条共墙

前面 NFA4 和 NFA103 有自己的实际信息下端。在 [NTR130–135](../physical-trace200/README.md) 原来的几何，不能先假定给单条 \(w\) 后两端之间的信息大。以下给两种读法，第一种保持单条的两端联合，第二种保持 [PA44](../physical-pairing199/README.md) 的整组共墙。两者均可把检测移到离两端固定正远之处。

### 14.1　保持每一对的左右端一起走

原 \(w\) 含上下底和两端时间键。记 \(z=(l,r')\) 为同一条实得的两端私有边，\(M_w(z)\) 是原开条，\(D_1\) 取 PA44 的门槛。用条内任一能将开积分正分开的读数 \(S\)，支撑在中间固定窄带中。允许用独立额外随机量，但读数只能由这片中间带和该随机量产生。写
\[
 M_w(l,r')=\int L_l(s)R_{r'}(s)\,d\rho(s),\qquad
 b_z(s)=\frac{L_l(s)R_{r'}(s)}{M_w(l,r')}.
 \tag{NFA109}
\]
要求 \(b_z\) 正是给 \(w,z\) 时该读数的归一条件律。可选实际中截面。也可只读一格所有跨口面的 NFA26 中的 \(X\)，无须 \(Y_t\)。用含时间面的原口，NFA27 使它严格分隔。给全体私有时间键时也可只读纯磁口，见下一小节。令 \(\Delta\) 为 NTR130 的 \(\Delta_{\log M_w}\)，用 \(\psi_z=\sqrt{b_z}\)。有
\[
 \langle\psi_z,\psi_{z'}\rangle
  = e^{-\Delta(z,z')/2}
      \langle\psi_{(l,\widetilde r)},\psi_{(\widetilde l,r')}\rangle
  \le e^{-\Delta(z,z')/2},\quad z'=(\widetilde l,\widetilde r).
 \tag{NFA110}
\]
只因开积分交换后的四个单边因子相同。此式不把 \(\Delta\) 假定为非负。

给真实 \(w\) 的端对联合 \(\lambda_0\)，令 \(q_0=\int b_z\,d\lambda_0(z)\)。在 [NRX119–122](../physical-response199/README.md) 中取
\(f_z=\psi_z\otimes\psi_z\)，单位试向量取 \(\sqrt{q_0}\otimes\sqrt{q_0}\)。NFA110 保证内积非负且不超过 \(e^{-\Delta}\)。故
\[
 \Pr_\Sigma\left\{-4\log\int\sqrt{b_z q_0}\,d\rho
                         <D_1/4-3U/2\right\}\le C e^{-cU}.
 \tag{NFA111}
\]
核查转移。仍给 \(\Omega\)，按 PA44 四条的 \(f_z\) 取张量积，对实际联合的两次抽样应用 NRX118 和 NRX120。先用标准单条定义 \(q_0\)，在四处按原坐标平移同一规则，不在各位置分别拟合。每个 \(q_0\) 只由本条 \(w\) 决定，在给 \(\Omega\) 后固定。四条费用和低于 \(D_1-6U\) 的概率指数小，再撤去 \(\Omega\)，用 ESL73 的四次方。没有将真实端对换成单端边缘的积。

先按 \(w\) 在 NFA111 上作一次 Markov。除 \(C e^{-c_1 U}\) 的 \(w\)，下面对所有 \(0\le a(z)\le1\) 且 \(\tau_z=\int a\,d\lambda_0\ge e^{-c_1U}\) 同时成立。给该 \(w\) 取
\(\lambda=a\lambda_0/\tau_z,\ q_\lambda=\int b_z\,d\lambda\)。因 \(q_\lambda\le q_0/\tau_z\)，
\[
 \Pr_{\lambda(dz)b_z(s)d\rho(s)}
      \left\{\log\frac{b_z(s)}{q_\lambda(s)}<D_1/16\right\}
 \le \frac{C e^{-2c_1 U}}{\tau_z}
       +\tau_z^{-1/2}\exp(-D_1/32+3U/8).
 \tag{NFA112}
\]
好端对上直接积分 \(b_z\le e^{D_1/32}\sqrt{b_zq_\lambda}\) 在所列事件的部分即可。故整对端值的任意这类删减，都可以按**删后的真正端对分布**独立取 \(z_1,z_2\)，以 \(B=z\)、\(Z=w\)、\(S\) 为终端应用 NFA8–23 和 NFA83–89。两个分母仍是 \(M_w(z_1)M_w(z_2)\)，每个 \(l\) 始终与本来的 \(r'\) 在一起。若读数使用附加噪声，就把噪声计入状态，在中间带按其真实条件律联合补抽。未删时可以只在读出时另抽。只交换两份室内所属，再从中间带补全两侧。若保留依赖室内，NFA112 的条件律一般已改变，不能照搬。NTR130 的换右端只在 NFA110 的证明中，所运行的符号试验不把这两个分母写成换右端后的分母。

### 14.2　给整组公共条件后，四条都用实得时间键

在 PA44 记两组端为 \(X_0,X_1\)，每条朝向按原几何。给已有的 \(\Omega\) 后再公开四条的全部私有时间键，合记 \(T\)，公参成为 \(\Omega^\#\)。必须先不读任何条内空间截面。对每条用 [PA34–35](../physical-pairing199/README.md) 的整列证明。固定边界，将内空间边先积分，所得函数在每一内部时间列的中间顶点规变换下不变，因而只看该列的乘积。每列乘积给其它列及边界时的密度在 \(1\pm C(1+\beta)^{3/2}e^{-c(n_b-2)/(1+\beta)}\) 内，逐列积起。这给任意预先指定的 \(D_0>0\)，充分细时以 \(\gamma=L^{-D_0}\)，
\[
 \begin{aligned}
 e^{-4\gamma}&\le \frac{dP(T\mid\Omega,X_0,X_1)}
                           {d{\rm Haar}(T)}\le e^{4\gamma},\\
 \left|\imath(X_0:X_1\mid\Omega^\#)
            -\imath(X_0:X_1\mid\Omega)\right|&\le16\gamma .
 \end{aligned}\tag{NFA113}
\]
首行先由每条的列积密度界转回时间键密度，因为独立 Haar 列积仍是独立 Haar。PA44 给端后的四个内部原开条独立。第二行写成 \(T\) 分别给两端、不给端、只给一端的四个条件密度的对数和差，边缘积分仍保留同一界。这里没有把 \(T\) 置成单位元，也没有在给条内磁边以后再用整列估计。

按 NFA3 对各条及实际端点、顶片同步变坐标。公参含所有变换，Haar 不变。仍记端读数为 \(X_0,X_1\)，其真底为
\[
 c_{\Omega^\#}\,
 L_{\Omega^\#}(X_0)\,
       \prod_{\iota=1}^4 M_{\iota}^{\,\#}(l_\iota,r_\iota)\,
 R_{\Omega^\#}(X_1),\qquad
 \Pr_\Sigma\{\imath(X_0:X_1\mid\Omega^\#)<D_1-5U-16\gamma\}
                  \le C e^{-cU}.
 \tag{NFA114}
\]
\(M_{\iota}^{\,\#}\) 用变换后的顶底作精确空间开条。\(L,R\) 各自仍可耦合所有四条。取 \(B=X_0,\ Y=X_1,\ Z=\Omega^\#\)，必须将四条整组重抽、整组交换。NFA8 的每个 \(Z_j\) 现在是给定 \(X_0\) 后将四条及其 \(X_1\) 连同 \(R_{\Omega^\#}\) 一起积分的值，绝非四个不带外权的自由端积分之积。交换时仍只剩同一个分母。给符号的 NFA9 则只看四个近端的纯空间面。

举例把每条从 \(X_0\) 到 \(X_1\) 的长度记为 \(2r\)，于距 \(X_0\) 为 \(r/3\) 处截开四条，截面记为 \(\mathcal D\)。取靠 \(X_1\) 的一侧为内室，测试带在距 \(X_0\) 为 \(2r/3\) 到 \(r\) 之间。端 \(X_1\) 的全部外权保留。也可把 \(X_1\) 一侧在距它 \(r/3\) 处先积分掉，取中间带边缘作 \(G\) 的底。这样即使外权只可积，带边缘仍光滑严格正。给两根的 \(\mathcal D\) 后，靠 \(X_0\) 的每一段都是普通开条。令 \(H_\iota(x,y)\) 为这 \(r/3\) 段的开积分。固定 \(X_0\) 两组实际值 \(x_1,x_2\)，以 \(y_1,y_2\) 记两组 \(\mathcal D\)，则
\[
 \begin{aligned}
 M_R&=\tanh\left(\frac12\sum_{\iota=1}^4
   \log\frac{H_\iota(x_{1\iota},y_{1\iota})H_\iota(x_{2\iota},y_{2\iota})}
             {H_\iota(x_{2\iota},y_{1\iota})H_\iota(x_{1\iota},y_{2\iota})}
            \right),\\
 \beta^{-1/2}D_{y_{1\iota}}M_R
   &=\frac{\sqrt\beta}{2}(1-M_R^2)
        \big[E_{x_{1\iota},y_{1\iota}}\mathcal J_\iota
              -E_{x_{2\iota},y_{1\iota}}\mathcal J_\iota\big].
 \end{aligned}\tag{NFA115}
\]
每个均值用该段的**真原磁面**，两次只变这一段的 \(X_0\) 端。可按 NFA39 直接从联抽算同一个力，不需知道 \(H_\iota\)。共同外权与端归一在这一步确实消去，因最远端 \(X_1\) 和全部内室在两个方案下相同。它们在初始取样和内室边缘上仍不可删。故 NFA45–49 的固定距离响应可以由这四组实际磁力差驱动。NFA83–89 也可直接用，近 \(X_1\) 的外权若使整色不分离，就把 \(X_1\) 合成一个不收费的联合条件更新。这个更新不读 \(\mathcal D\) 外的场，有限步支撑的理由仍成立。若把外权只视作可积函数，NFA83 的整底比较改以归一的 \(R_{\Omega^\#}\) 作 \(X_1\) 这一块的参考，Wilson 剩余因子仍有正上下界。不能把四条共墙的结论分摊成每一条只看两个端就各有大信息。

## 十五　全时的三符号成本也能在预定有限步内结算

以下是第二个没有 \(\beta\) 小量假设的原作用上端。前面的 \(R_k\) 总和没有指定在哪段时间中出现。可以用按格层的条件抽样，把尾端截在显式的有限步数，代价的对数只按一个截面的面数计。这个上端远大于 \(O(L^2)\)。

### 15.1　把所有未知外权留在第一块或最后一块

回到 NFA14。令 \(x_0\) 为外圈和符号，\(\mathcal C\) 的第一道切向截面在 \(x_1\) 内。从这一道起，每一格半径作一块 \(x_i\)，两侧、两根同放，收切向私有边和由本层向内一格的跨层边，末块 \(x_N\) 收中央读数。\(N\asymp L\)。整根的底有形式
\[
 d\mu=Z_*^{-1}\prod_{i=0}^N d\rho_i(x_i)
                    \prod_{i=1}^N e^{V_i(x_{i-1},x_i)},\qquad
 |V_i|\le J,\quad J=8\beta(n_b-1)L^2 .
 \tag{NFA116}
\]
每个接口至多两根、两侧、两横方向的私有磁面。单块任意非零有限正权并入 \(\rho_i\)，故 \(w_0\) 的最小值不出现在 \(J\) 中。PA44 共墙的四条按相同距离合块，末端的 \(R_{\Omega^\#}\) 及保留仍全在末块，接口数只换固定倍数。原时间面版则要收全部原切向方向及实际桥高。

在 NFA83 取 \(p_0=1/3\)，另两项分取所有 \(i>0\) 的奇数块、偶数块，各 \(1/3\)。同组给余部后独立。测试截面可相隔三格，最后一个取距末层为奇数的格步。故 NFA20 仍适用。同组重抽能读的最远资料仍只到相邻一格，NFA85 的严格零仍成立。只须把一个色改读为半数径向块的条件抽样。

### 15.2　两份平稳根沿一个截面交叉

给 \(x,y\) 两份独立真样本。记 \(z^i=(y_0,\ldots,y_{i-1},x_i,\ldots,x_N)\)，\(z^0=x,\ z^{N+1}=y\)，另一个拼合向量取互补部分。两向量联合对 \(\mu\otimes\mu\) 的密度比至多 \(e^{4J}\)，只有第 \(i\) 个接口的两项变动，首尾情况比值为一。令 \(Q_i\) 是只重抽 \(x_i\) 的投影。给不同外部值的 \(x_i\) 条件密度两两比至多 \(e^{8J}\)，因分子只涉及两个接口，归一再算一次。故边缘对任一条件律也有相同上端。对任意 \(F\in L^2(\mu)\)
\[
 \begin{aligned}
 E|F(z^i)-F(z^{i+1})|^2&\le 2e^{12J}\|(1-Q_i)F\|^2,\\
 {\rm Var}_\mu F
   &\le (N+1)e^{12J}\sum_{i=0}^N\|(1-Q_i)F\|^2\\
   &\le 3(N+1)^2 e^{12J}\langle F,(1-P)F\rangle .
 \end{aligned}\tag{NFA117}
\]
第一行先把 \(z^i\) 和互补向量用两份独立真根主控。此时改变的第 \(i\) 块来自独立根的边缘，再按上述界换成给 \(z^i\) 余部的条件律。两次条件独立之差平方给两倍投影损失。第二行用 \(N+1\) 步的 Cauchy。末行因每个单块的损耗不超过所在整组的损耗。这个证明不把同一块中的大量原边当独立。

设 \(\delta_N=e^{-12J}/(3(N+1)^2)\)。对 NFA85 的正算子从 \(k=n\) 起求和，在去常数空间得到 \(P^n\)。先逐项 Cauchy，再对各项的和作 Cauchy。由 NFA117
\[
 \begin{aligned}
 \sum_{k\ge n}|r_k|
 &\le \sqrt{\langle\sigma,P^n\sigma\rangle
                     \langle f,P^n f\rangle}\le e^{-n\delta_N},\\
 n_*&=\left\lceil 3(N+1)^2 e^{12J} U\right\rceil,\\
 \sum_{n\le k<n_*} R_k
    &\ge 1-\eta-9\eta(1+n/m^2)-e^{-U}
                 \qquad(0\le n\le n_*).
 \end{aligned}\tag{NFA118}
\]
因而按原墙平均时，未删版可以从任意预定 \(n=\lceil T_0 L^2\rceil\) 开始，保留版还可用更长的前段。NFA89 的积分响应在这段**事先给定的有限区间**中已有趋一的下端。另一个读法是不取逐项正部，在 NFA118 的区间上直接求有符号的和，也有同一下端。在该区间均匀选一个整数滞后，再将三符号读数的均值乘区间长度即可。长度很大，未声称这种抽样的方差有用。这个截断只给出原场的有限步上端，距离所需的扩散尺度反向仍远。

### 15.3　同一面积还给真实边扩散的有限上端

单根不删时取第九节的整个 \(\mathcal C\)。两根不删时也可取整个 \(\mathcal C\)。若有中央保留，则取第七节的带 \(\mathcal R\)，把中央侧整个积分。包括两根配对的 NFA37–49 也可以在这一带的实际边缘上重做，\(M_R\)、\(f\) 都仍在带内，给 \(u_*\) 的投影在原扩充底上照常成立。此时 \(G\) 必须按带边缘重建。漂移另有一份来自中央侧、只在内沿上的条件平均力。这里允许中央侧任意非负可积、保留率非零的共同权。第七节的一根列和 NFA52 的真实位置权也包括在内。若在两根试验上使用非对称的共同权，NFA119 的谱比较仍成立，涉及平衡符号的各式则仍需副本对称。

把这一边缘按径向分成 \(K_{\rm lay}\asymp L\) 个相邻块，记根数为 \(q=1,2\)，令 \(J=4q\beta(n_b-1)L^2\)。这里的块只收带内或内室的原边，不再含隐藏号。外沿边缘因子由外侧积分给出，它对任一两份外沿值之比至多 \(e^{2J}\)，中央侧若已积掉，也在内沿给一个相同比值上端。因为给足两沿后，换其中一沿只改横跨该沿的至多 \(J/\beta\) 个面，纯沿的面记入所在块。**保留率在这次比较中消去。**

每块内部的逐时链和 \(yz\) 面计数至多 \(q[6n_b+2(n_b-1)]L^2\le4J/\beta\)。加左右两个接口，含已积成边缘因子的情形，给其它块后每块的条件密度 \(p_i\) 对概率 Haar 有
\[
 \frac{\sup p_i}{\inf p_i}\le e^{12J},\qquad
 \|(1-Q_i)F\|^2\le\frac{e^{12J}}3 E|D_i F|^2 .
 \tag{NFA119}
\]
第二式用单位三球上 Laplace 正根 \(l(l+2),\,l=1,2,\ldots\)，乘积的 Poincaré 常数 \(1/3\)。给定其它块，在该块 Haar 底下减均值，方差用上密度、梯度用下密度，最后对其它块积分。现在 NFA117 **第二行**直接给
\[
 \boxed{\quad
 \lambda_1^+(G)\ge \lambda_{\rm area}:=
         \frac{3}{\beta K_{\rm lay}}\,e^{-24J},\qquad
 \|V_\infty\|^2\le\frac{1}{\lambda_{\rm area}},\qquad
 \|T_\infty\|_{\rm HS}^2\le
               \frac{\Gamma_1(N_\partial)-1}{\lambda_{\rm area}} .
 \quad}\tag{NFA120}
\]
中式用于两根的底，末式用于只给 \(Z\) 的单根，分别用梯度谱等距及 NFA76、100。未把两个底的谱直接相消。若在两根带上重建第六节的响应，则 NFA47–48 另有
\[
 S_*\le \frac{\log 2}{\lambda_{\rm area}},\qquad
 \frac{(1-\eta)m^2}{784}\lambda_{\rm area}\le\eta .
 \tag{NFA121}
\]
前者在 \(S_*\) 存在时用，后者直接由 NFA37。NFA119–121 不需强耦合，不损失四维体积的指数，也不依赖保留权的最小值。面积指数对于先加细的限序仍过大，不能据此宣告可辨支已矛盾。


## 十六　复算与尚缺的物理判断

在本目录执行

```bash
python3 -IB check.py --lean
```

只读现存的 Lean 4.32.0 与 Mathlib 缓存。`Audit.lean` 中 156 个定理限于实标量、有限和与所列推论，逐项输出公理依赖。不包含 Wilson 条件律、几何分隔、谱定理或物理限序的形式证明。`check.py` 是离线独立复算。所用小表和高斯链是恒等式的检验，未生成生产样本。

* 逐项计数两类时间规口和原四维桥，检查四元数有序路径、反向微分、两侧时间面、规变换、颜色及每条边的最大使用次数。
* 分数算术检查两根的共同归一、终端保留、两符号接受币。完整枚举 32768 态的非交换投影次序。另在 512 态表直接计算三符号响应、严格为零的早期、正谱分段、整组投影与两个拼合根的密度比。
* 在两值非高斯信号上做高斯积分和时间积分。另由向量高斯链的完整精度逐口消元，核对所有一阶线性输入的投影、导数、矩阵差、两种谱积分和 250 组截秩不等式。二值链另验慢根、低窗、逐口逆响应与半高时间。
* 独立复算位置表的同时误差、球帽极向 Hessian、强耦合单边 TV 界、72 个 Maxwell 消元及物理门槛算术。对带任意单边权的有限球面表检查图分箱、交叉收缩和小幂截断。四条共墙另用耦合端权，核对实际归一、端对重叠、列资料变化及条件力导数。

**优先可反查的两处。** 一是 NFA89，在一批正质量的真实余墙上，使预定 \(T_0L^2\) 以前的三符号响应有固定正下端，或使其总正量与一相隔固定正量。二是 NFA69，在只给 \(Z\) 的那张真边缘表上，使某一辅助时长的标量项和相隔正距的磁力平方和一起低于所列门槛。前者根本不用读谱，后者允许直接删去许多最难控制的方向。NFA74–76 已在固定强耦合校准了这两处。NFA102、118、120 是任意正耦合的有限格上端，但面积或谱序号仍随加细增长。没有据此排除 PA2，未处理不辨号分支或全零动量堆积，也没有推出单尺度 \(32\) 或指定相的正质量间隙。

