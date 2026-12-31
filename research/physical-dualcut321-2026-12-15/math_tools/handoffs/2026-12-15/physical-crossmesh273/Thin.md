# 单行局部化与稠密窗的差异只能落在零对数容量集上

式号 XTH。[有限核验](thin_check.py) · [单墙实现](../physical-latticearc272/README.md) · [型域与两向加密](Axes.md)

本文在 \(RP_4^0\ne0\) 的活动部分比较一条弧上的两种检验。第一种在同一张行上把弧分成有限段，每段单独检验，再取所有细分的上确界。第二种用垂直于弧的正宽小段沿弧加密，最后缩宽。第一种通过时第二种也通过。若两者有差，宽度从正数缩到零的热迹误差至少有逆对数量级。证明会跟踪一张行上位置随机的失败点。

## 1　范围和结论

沿 [LAC §1](../physical-latticearc272/README.md) 的四维各向同性基本 \(SU(2)\) Wilson 普通圆，正键概率 Haar，每张正面一次，真时间键积分，普通 Gauss 全迹。固定同一原史、指定相、全尾 S1 有界支、正峰 DAP10、横首 BU28 和横零能参考 \(i\)。单位 \(2^ju_0\)，方盒 \((t,x,y,z)=(4,4,8,32)\)，前两轴用同一实际步列。先定每批有限菜单、正距和相容整步，在共同晚外盒各取充分细格，再升物理层取共同保尾星限。增密、缩宽、撤隙和提高 Fourier 阶数都在其后。

同向换轴识别两份 \(\mathcal H_4\)。写 \(B_s=e^{-sH},\ K=\operatorname{Tr}B_4,\ Q=\operatorname{Dom}\sqrt H\)，\(X_s\) 为墙内沿圆的真平移。记 \(R\) 为首部，\(A=\sum_{j:R\xi_j\ne0}\Pi_j\) 为活动理想之和。沿 [LNR6–8](../physical-lantern271/README.md)、[LNC1–8](../physical-lantern271/Capacity.md) 记 \(P=P_4^0\)，\(J=L_{\rm circ}\)。**全文假设 \(RP\ne0\)**。这正是 LAC9。此时 \(AE_D\le AL_D\) 且 \(A\Lambda_i=AP\)。\(E_D\) 查真开弧 \(D\) 内全部严格内置单行词，目标为 \(q_i\)。\(L_D\) 用对应的闭窗。中心 \(x\)、全宽 \(\delta\) 的 \(E\) 记为 \(E_\delta(x)\)。

对正长弧 \(U\)（允许整圈），每次分割 \(\pi\) 用内部互不重叠、首尾相接的真弧。对同一条弧，\(E\) 取开内部，\(L\) 取闭窗。限制热步 \(S_Y(s)\) 在型闭域 \(Y\) 的二范闭包外置零。置
\[
\begin{split}
 E_U^{\rm loc}&=\bigvee_\pi\prod_{D\in\pi} E_D,\qquad
 \varphi_R(M)=K^{-1}\operatorname{Tr}(R M B_4),\\
 V_\delta&=Q\cap\operatorname{ran}E_\delta(0),\qquad
 V=\overline{\bigcup_{\delta>0} V_\delta}^{\,Q},\\
 S_\delta(b)&=S_{V_\delta}(b),\qquad S(b)=S_V(b),\\
 r_b(\delta)&=K^{-1}\operatorname{Tr}\big(R[S(b)-S_\delta(b)]B_{4-b}\big),
 \qquad 0<b,\delta<4 .
\end{split} \tag{XTH1}
\]
中心改为任一固定点时迹相同。核序单调和型域上升给 \(r_b(\delta)\downarrow0\) 当 \(\delta\downarrow0\)。这里 \(b\) 是热时，\(\delta\) 是约束的全宽。

有如下判据。
\[
\boxed{\begin{gathered}
 A E_U^{\rm loc}\le A L_U ,\\
 \exists U\ \ A(L_U-E_U^{\rm loc})\ne0
 \quad\Longrightarrow\quad
 \liminf_{\delta\downarrow0}\log(1/\delta)\,r_b(\delta)>0
 \quad\text{对每个充分小的固定 } b>0 .
\end{gathered}} \tag{XTH2}
\]
因此有如下充分条件。
\[
 \left[\exists\, b_j\downarrow0,\quad
 \forall j\quad\liminf_{\delta\downarrow0}\log(1/\delta)\,r_{b_j}(\delta)=0\right]
 \quad\Longrightarrow\quad
 \forall U\quad A E_U^{\rm loc}=A L_U .
 \tag{XTH3}
\]
宽度子列可依 \(j\) 改变。另有两个结论。在 \(L_U\) 通过的行上，局部检验失效集与 \(U\) 内每个紧子弧之交几乎处处为零对数容量集，故 Hausdorff 维数至多零。若有正质量同时通过 \(L_U\) 且在 \(U\) 内出现失效点的聚点，XTH2 的下极限为 \(+\infty\)。两条都针对活动理想。本文没有从原史推出 XTH3 的速率。

## 2　先固定切口

所有 \(E,L\) 都是乘法表示中的支集投影，保持每只理想且与 \(R\) 对易。用 \(\varphi_R\) 限在这些乘子上作有限测度。它在 \(R\) 上忠实，因为 \(B_4\) 单射。对与 \(R\) 对易的支集投影 \(D\)，\(RD=0\) 等价于 \(AD=0\)。确实在每只活动理想中，按 [LZG4](../physical-lozenge265/README.md) 有
\(\Pi_jD R\xi_j=w_j D\xi_j,\ w_j>0\)，而 \(\xi_j\) 在该理想内严格正。故本页的零测结论也对每只活动理想的首列平方律成立。

分割加细使投影积单增，LAC11 和 LNC8 给 XTH2 第一行。在 \(\mathbb S=\mathbb R/4\mathbb Z\) 上取有理端点真开弧的可数表，置
\[
 \mathcal K_E=\mathbb S\setminus\!\bigcup_{D:\ E_D=1}D,\qquad
 E_U^{\rm loc}=1_{\{\mathcal K_E\cap\bar U=\varnothing\}}
 \quad(\varphi_R\text{ 几乎处处}).
 \tag{XTH4}
\]
第一式在表内取并。避开固定紧集可用有限覆盖判定，给出随机闭集的可测性。表外任一固定开弧若通过，内部所有有理小弧均通过。在 \(P\) 上，每个固定点落在 \(\mathcal K_E\) 中的质量为零，因为以它为中心缩宽时 \(E_\delta\uparrow\Lambda_i\)，且 \(A\Lambda_i=AP\)。在 \(P\) 外所有表内弧均失败。固定分割通过时，\(\mathcal K_E\) 在 \(\bar U\) 内至多命中有限个固定切口及外端点，质量为零。上确界可沿可数共细化列达到，先逼近投影积的质量上确界，再与任一其他分割共细化，使用忠实性。反向若避开 \(\bar U\)，取有限有理好弧覆盖，再将 \(\bar U\) 分成各自落入一只好弧的小段。每种有限覆盖预定一份分割即够。这证明第二式。它也说明每个固定切口几乎必有一条跨点的好弧，前提是通过 \(P\)。此处没有得出相接两段的 \(E_DE_{D'}=E_{D\cup D'}\)。[LPT17](../physical-lantern271/Point.md) 的联合律检验保留两道正隙。

## 3　在同一份原积分中比较两向事件

下文 \(x\) 沿水平，\(t\) 沿竖直，另两轴完整。\(y,z\) 在下文只作 \(t,x\) 的位置参数。先把 \(U\) 限为一条真弧，\(h=|U|\)。两向支架各自留一道共同正宽空处。按 [SH4](../physical-canopy268/Column.md) 在两道空处的交部放同一只非负首部实现。它在两种读向分别给 \(R\)，积分用原分母。所有行事件仅在未动的原键上取值。

在水平行 \(t=y\) 记 \(E^h_D(y),L^h_D(y)\)，在竖直行 \(x=z\) 记 \(E^v_C(z),L^v_C(z)\)。每个符号都取 [LAC8](../physical-latticearc272/README.md) 的真实零一事件，支架只在对应单墙上，向弧的两端略放宽且避开共同空处。可对可数表逐项选定，在同一共同星限中取每个有限表的联合分布，得到一致的正次概率 \(\nu_R\)。具体地，有限个零一坐标的每个原子由原积分给非负极限，边缘化是有限求和，总质量为 \(\varphi_R(1)\)。除以总质量作可数乘积空间的概率扩张后再乘回即可。若另添一个固定位置及其可数张表，保留原来的实现和星限，则旧表的边缘不变。

只看同一方向，沿循环顺序读互异墙，间距为 \(d_j>0\)，第 \(j\) 墙的有界柱函数在热空间的乘子记作 \(M_j\)。有
\[
 \nu_R\!\left(\prod_j M_j\right)
       =K^{-1}\operatorname{Tr}\left(R\prod_j(M_j B_{d_j})\right).
 \tag{XTH5}
\]
左边用实际事件。正隙允许截热尾，**共墙**有限布尔运算用 LAC8 的强实现。首部像包含于活动理想和，每个乘子及热步都保留首部像，所以只需在活动部分强实现。可数表的有界可测函数由有同一幅度上界的有限柱函数按单墙二范逼近。它们在 \(R\) 内强收敛，因每个热基向量在 \(\varphi_R\) 中有正热权。于是 XTH5 也给这些函数的同向矩。对两向混合事件只用原格联合分布与非负比较。

令 \(C_b=[-b/2,b/2]\)，在 \(\bar U\) 内取含端点、含二进网的可数稠密表 \(Z\)。设
\[
 \mathcal A_b=\bigcap_{z\in Z}\{E^v_{C_b}(z)=1\},\qquad
 \boxed{\quad\{L_U^h(0)=1\}=\bigcup_{b\downarrow0}\mathcal A_b
         \quad(\nu_R\text{ 几乎处处}).\quad} \tag{XTH6}
\]
右边沿任意预定的可数减宽列。先用 XTH5 和 [LNR7](../physical-lantern271/README.md) 得
\(\nu_R(\mathcal A_b)=K^{-1}\operatorname{Tr}(R S_b(h)B_{4-h})\)。
二进网足够，因为同一弧事件随墙位在二范连续。两份相距 \(d\) 的墙事件的二次矩由 XTH5 给出，送 \(d\to0\) 后由投影性回到一次矩。新增稠密表的任一固定点都不改变交事件。宽度收零后的质量由 LNC5 的首部版本等于左边。

**包含要另证。** 固定 \(b\)，取 \(0<s<b/4,\ 0<c<s/3\)。先取一份有限二进网 \(S\subset Z\)。在竖向弧 \(C_c+s\) 内，以 \(x=z+d,\ z\in S\) 为中心各作 [LPT9、12](../physical-lantern271/Point.md) 的一簇行滤子 \(W_z\)，乘积为 \(W\)。\(d>0\) 小于最短网距的四分之一，单点时只需足够小。每簇沿 \(x\) 挤至其中心时先保留与 \(x=z\) 的正距。每批先过原格星限，再按 LPT9 缩簇、增样、收紧帐篷、扩大菜单。沿 \(x\) 读一簇，沿 \(t\) 读全部簇，分别得到
\[
\begin{split}
 \nu_R(E^v_{C_b}(z)(1-W_z))
 &\ \longrightarrow\
     K^{-1}\operatorname{Tr}\big(R E_b(0) B_d
                       (1-E_c(s))B_{4-d}\big)
              \ \xrightarrow[d\downarrow0]{}\ 0,\\
 \nu_R\big(L_U^h(0)(1-W)+(1-L_U^h(0))W\big)
 &\ \longrightarrow\ K^{-1}
 \operatorname{Tr}R\Big[L_U B_4+
  (1-2L_U)B_{s-c/2}D_c[S+d]B_{4-s-c/2}\Big].
\end{split} \tag{XTH7}
\]
这里左侧含 \(W\) 时始终先在原积分计算。第一行末步用 \(C_c+s\) 严格内置于 \(C_b\)，故 \(E_b(0)E_c(s)=E_b(0)\)。第二行的 \(D_c[S+d]\) 是同一批行簇旋转后所见的开核，不把它换成单墙乘子。它沿墙坐标平移 \(d\)，即 \(X_dD_c[S]X_d^*\)，因整个有限网和各自支架同时平移，传递端的两道余量仍为 \(s-c/2,4-s-c/2\)。LPT12 的唯一性允许加入所需的辅助圆。真平移强连续，故第二行也可先送 \(d\downarrow0\)。

有限网处 \(\mathcal A_b\) 只用其有限上界 \(\prod_{z\in S}E^v_{C_b}(z)\)。这个积乘 \(1-L_U^h(0)\) 的原积分，至多是 XTH7 第一行对 \(z\) 求和再加第二行，因 \(1-W\le\sum_z(1-W_z)\)。先依上段次序取极限。再加密 \(S\)，按 LNC1 第一极限得 \(D_c[\bar U]\)，再 \(c\downarrow0\) 得 \(L_U\)。第二行最后随 \(s\downarrow0\) 趋于 \(K^{-1}\operatorname{Tr}R(2L_U-2L_U^2)B_4=0\)。这就证明了 \(\mathcal A_b\subset\{L_U^h(0)=1\}\)。结合质量得到 XTH6。整个比较没有把两只交叉墙上的弱压缩相乘。

## 4　所有表内水平行共用一个闭集

在 \(C_b\) 取含端点、含二进网的可数稠密表 \(Y\)，预先加入下文时间平均所用的网点，例如所有以零为中心、正有理长度小于 \(b\) 的区间的二进网。取水平紧弧 \(I'\Subset I''\Subset U\)。令 \(\mathcal K_y\) 是水平行 \(t=y\) 的 \(\mathcal K_E\) 在 \(I''\) 上的限制。计算它只需 \(U\) 内有理好弧，因为好弧的严格内子弧仍好。这样 XTH5 的共同空处一直有正宽。置
\[
 C_*=\overline{\bigcup_{y\in Y}\mathcal K_y},\qquad
 C_*^{+\delta}=\{x:\operatorname{dist}(x,C_*)<\delta\}.
\]
在 \(I'\) 上有
\[
 \boxed{\quad
 \int 1_{\mathcal A_b}|C_*^{+\delta}\cap I'|\,d\nu_R
      \ \le\ |I'|\,r_b(4\delta).
 \quad} \tag{XTH8}
\]
取 \(\delta\) 足够小，弧的全部余量留在 \(U\) 内。对每个固定 \(x\in I'\)，用 XTH5 的墙位连续性补入该列，\(\mathcal A_b\) 使 \(E^v_{C_b}(x)=1\)，进而由 LAC11 有 \(L^v_{C_b}(x)=1\)。若 \(x\in C_*^{+\delta}\)，则某一 \(y\in Y\) 有失效点到 \(x\) 的距离小于 \(\delta\)。因此全宽 \(4\delta\) 的 \(E^h_{4\delta}(x;y)\) 失败，此处 \(x\) 是弧中心，\(y\) 是行号。换轴应用 XTH6 的包含，\(\bigcap_{y\in Y}\{E^h_{4\delta}(x;y)=1\}\) 包含于 \(\{L^v_{C_b}(x)=1\}\)。二者质量之差为 \(r_b(4\delta)\)，由 XTH5、LNR7 和 LNC5 算得。

左端命中事件只用原可数表，给每个 \(x\) 新增的测试不改它的概率。距离是可数族随机闭集距离的下确界，故点与样本联合可测。现在对 \(x\) 积分即得 XTH8。再送 \(\delta\downarrow0\)，得到在 \(\mathcal A_b\) 上 \(C_*\cap I'\) 几乎处处长度为零。只检查稠密表上的点本身不足以得到此结论。

## 5　一只局部测度的时间平均

固定很短的闭弧 \(D\Subset I'\)，它和稍大的余量总长小于 [LSP15–17](../physical-latticearc272/Spectrum.md) 所用的 \(h_0=1/1024\)。在单墙上对 \(C=\mathcal K_E\cap D\) 作任一可测选择，得到支在 \(C\) 上、质量至多一的非负测度 \(\mu(C)\)，空集时取零。采用圆长四，\(\omega_n=\pi n/2\)，记
\[
 f_n=\widehat\mu(n)=\int e^{-i\omega_n x}d\mu(x),\qquad
 v_n=\varphi_R(|f_n|^2)\le1.
\]
这是 \(D\) 的小邻域内的局部乘子。取 \(R\mathcal H_4\) 中的共同正交单位热基 \(\phi_j\)，能量 \(e_j\)，\(X_s\phi_j=e^{i\omega_{p_j}s}\phi_j\)。有不依 \(n\) 和选择法的常数 \(c,C_0>0\)，使
\[
 K^{-1}\!\sum_{|p_j-p_k|\ge N}e^{-2(e_j+e_k)}
               |\langle\phi_j,f_n\phi_k\rangle|^2
             \le C_0 e^{-cN}\qquad(N\ge0). \tag{XTH9}
\]
核对 LSP15 的适用性。只须取严格在同一小邻域中的有理弧来计算 \(C\)。用有限表条件平均逼近 \(f_n\)，保持幅度上界。有限表的 \(E\) 依 LAC8 各选一只单墙事件，所有扩大的支架都留在该小邻域。布尔函数仍是单墙实格函数，实、虚部各按正负分解，所得 \([0,1]\) 读数关于法向反射不变。按 LSP16–17 的**小框证明**用法宽零、切向宽小于 \(h_0\)，两只原读数相距半周，分别配正热余量二，即得全表的指数估计。也可先取趋零的法向余量再去掉。选同时对角化 \(R\) 的热基，只保留两端均在 \(R\) 内的项。两端矩阵元由强实现给出，有限批取极限再扩表即得 XTH9。此处未把 LSP15 只列出的 \(L_h,S(h)\) 当作任意乘子，也无需在小框里作 \(R\) 插入。

### 同时平移选择法与支架

固定非负光滑 \(\eta\)，\(\int_{\mathbb S}\eta(s)\,ds=1\)，支在零点很小的邻域，保证全部 \(D+s\) 在 \(I'\) 内并留正距。记 \(\tau_s(x)=x+s\)。对每个样本取
\[
\begin{split}
 \mu_\eta&=\int\eta(s)\,
        (\tau_s)_*\mu\big((\mathcal K_E-s)\cap D\big)\,ds,\\
 M_n=\widehat\mu_\eta(n)
   &=\int\eta(s)e^{-i\omega_n s}X_sf_nX_s^*\,ds,\qquad
 (M_n)_{jk}=\widehat\eta(n-p_j+p_k)(f_n)_{jk}.
\end{split} \tag{XTH10}
\]
第一行是测度的弱积分，支在 \(\mathcal K_E\cap I'\)。先把闭集平移回 \(D\) 再选点，之后把点送回原位。对每个固定 \(s\)，\(X_s E_D X_s^*=E_{D+s}\) 使随机闭集换成 \(\mathcal K_E-s\)。平移后的可数弧表与原表给出相同的好弧并集，因为每个好弧的内部可由另一表的严格内子弧覆盖。对每个固定 \(s\) 只用可数次删零集。第一行由闭集的平移、相交和可测选择给出联合可测函数，第二行按强算子积分读，单墙二范下用 Fubini 即可认同。XTH10 最后的相位来自点送回原位，不能把固定弧内选点直接当成平移本征乘子。

在 \(C_b\) 内取以零为中心的短区间 \(B'\)，长度 \(\ell>0\)。以 \(Y\) 中等分网点作 \(\mu_\eta\) 的时间算术平均，记极限为 \(\bar\mu\)。具体地，先对每个 Fourier 系数在 \(L^2(\nu_R)\) 取极限。由 XTH5，两份读数在有向时间差 \(u\in[0,4]\) 的关联为
\[
 a_n(u)=K^{-1}\operatorname{Tr}(R M_n B_u M_n^* B_{4-u})
       =K^{-1}\sum_{j,k}|(M_n)_{jk}|^2
                  e^{-(4-u)e_j-u e_k}\ge0 . \tag{XTH11}
\]
两端均为 \(\varphi_R(|M_n|^2)\)，级数由两端权之和控制，故系数随时间二范连续，任意两份网均值的内积趋于同一二重积分。这就给出二范极限。选共同子列使全部整数系数几乎处处收敛，圆的紧性、质量上界与三角多项式稠密性给测度弱收敛。于是 \(\bar\mu\) 支在固定的 \(C_*\cap I'\) 内。XTH11 还给
\[
 \int|\widehat{\bar\mu}(n)|^2\,d\nu_R
 \le \ell^{-1}\int_0^4 a_n(u)\,du
 \le C_{\ell,\eta}\left(
       \frac{v_n}{1+|n|}+e^{-c'|n|}+(1+|n|)^{-4}\right) .
 \tag{XTH12}
\]
第一步对时间差模四积分，用 \(a_n\ge0\)。第二步分两批。在 \(|p_j-p_k|<|n|/2\) 时，XTH10 的 \(\widehat\eta\) 平方至多 \(C_\eta(1+|n|)^{-4}\)，在两个端点用 \(v_n\) 上控未乘系数的和。余项之和 \(a_n^+(u)\) 在两端至多 \(v_n\)，在二处由 XTH9 至多 \(C_0 e^{-c|n|/2}\)。若 \(v_n\le C_0e^{-c|n|/4}\)，全段用两端上界。否则由正指数和的 Hölder 插值，在前半段有
\(a_n^+(u)\le v_n e^{-c|n|u/8}\)，后半段将 \(u\) 换成 \(4-u\)。积分即得 XTH12，零频率直接用一。

### 保留一份严格正的质量

若在 \(\mathcal A_b\) 上单墙 \(f_0=\mu(\mathbb S)\) 有正积分，则可先将 \(\eta\) 的支架选得足够小，再取 \(\ell>0\) 足够小，使
\[
 m=\int 1_{\mathcal A_b}\bar\mu(\mathbb S)\,d\nu_R>0 .
 \tag{XTH13}
\]
确实 \(X_s f_0 X_s^*\to f_0\) 在单墙二范成立，故 \(M_0\) 可任意接近 \(f_0\)。时间平均再由 XTH11 的连续性接近 \(M_0\)。与 \(\mathcal A_b\) 的配对只用 Cauchy，无需它独立于任何一行。若改变选法但保持同一 \(f_0\)，则 \(\eta,\ell,m\) 均可不变。

## 6　逆对数的下端

设 XTH2 左侧出现严格差。由 XTH4 在 \(L_U\) 通过时，\(\mathcal K_E\) 以正质量命中 \(U\) 的内部。若原来是整圈，先用有限条真弧的内部覆盖，\(J\) 小于等于每只真弧的 \(L\)，故可改取真弧。用可数短闭弧覆盖内部，可取如上 \(D\) 使 \(\{L_U=1,\ \mathcal K_E\cap D\ne\varnothing\}\) 有正质量。由 XTH6，对所有充分小的固定 \(b>0\)，
\(\mathcal A_b\cap\{\mathcal K_0\cap D\ne\varnothing\}\) 均有正质量。先在减宽列上取到一只，再用同心弧嵌套补入任何更小的固定宽度。取最左命中点放单位质量，按 \(D\) 的定向坐标读，空时为零。此选法可测，XTH13 适用。

取质量一、支在 \((-\delta,\delta)\) 的光滑非负卷积核 \(\psi_\delta\)，由固定光滑紧支核伸缩后周期化得到。写 \(N=\lfloor1/\delta\rfloor\)。由 XTH12 及 Parseval，
\[
\begin{gathered}
\begin{aligned}
 \int\|\psi_\delta*\bar\mu\|_{L^2(dx)}^2\,d\nu_R
 &=\tfrac14\sum_{n\in\mathbb Z}
        |\widehat\psi_\delta(n)|^2\int|\widehat{\bar\mu}(n)|^2\,d\nu_R\\
 &\le C_1\left(1+\sum_{n=1}^N\frac{v_n}{n}\right),
\end{aligned}\\
 \boxed{\quad m^2\le C_1|I'|\,r_b(4\delta)
               \left(1+\sum_{n=1}^N\frac{v_n}{n}\right).\quad}
\end{gathered} \tag{XTH14}
\]
大于 \(N\) 的尾部用 \(|\widehat\psi_\delta(n)|\le C/(1+\delta|n|)\) 及 \(v_n\le1\) 付固定常数。卷积支架包含在 \(C_*^{+\delta}\cap I'\)，因为 XTH10 中全体平移弧距 \(I'\) 外部仍有正距。对 \(\nu_R\otimes dx\) 用 Cauchy 和 XTH8 即得末式。最左点选择给 \(v_n\le1\)，故取 \(\delta\downarrow0\) 并换元 \(4\delta\) 得 XTH2。

**有聚点时。** 若在 \(L_U\) 通过时有正质量在 \(U\) 内出现聚点，可取上述短闭弧 \(D\)，在相应 \(\mathcal A_b\) 上 \(C=\mathcal K_0\cap D\) 以正质量含无穷多点。每个 \(k\ge1\) 都在事件 \(\{\#C=\infty\}\) 上选 \(k\) 个不同点各放质量 \(1/k\)，其余样本置零。可枚举彼此正距的 \(k\) 个有理闭小弧，取第一组各自命中 \(C\) 的小弧，在各弧内取最左命中点。是否有无穷多点可由所有 \(k\) 的存在性判定。这些选择共用 \(f_0,\eta,\ell,m,C_1\)。对第 \(k\) 份选择，
\[
 \lim_{N\to\infty}\frac{1}{\log N}
       \sum_{n=1}^N \frac{v_n^{(k)}}n
           =\frac{\varphi_R(1_{\{\#C=\infty\}})}{k}. \tag{XTH15}
\]
固定样本，平方展开的相同点项给 \(1/k\)。不同点的相位 \(z\ne1\)，\(\sum_{n=1}^N z^n/n\) 由几何和及分部求和一致有界，界可依样本改变。整个归一化的和由调和和除以 \(\log N\) 上控，可用支配收敛。先对固定 \(k\) 取 XTH14 的下极限，再放开 \(k\)，即得 XTH2 的下极限无穷。这个结论没有排除孤立点，XTH3 的零下极限才会同时排除它们。

## 7　不要求速率的对数容量结论

在周长四的圆上使用弦长 \(|e^{i\omega_1 x}-e^{i\omega_1 y}|\)。对概率测度 \(\sigma\)，对数能量加一写为
\[
 \mathcal E(\sigma)=
 \iint\big(1-\log|1-e^{i\omega_1(x-y)}|\big)\,d\sigma(x)d\sigma(y)
 =1+\sum_{n=1}^\infty\frac{|\widehat\sigma(n)|^2}{n}.
 \tag{XTH16}
\]
把指数前乘 \(0<q<1\)，用 \(-\log(1-z)=\sum_{n\ge1}z^n/n\) 的实部先得到带 \(q^n\) 的式子。核非负，且
\(|1-qe^{i\theta}|^2=(1-q)^2+q|1-e^{i\theta}|^2\)。
若左端有限，由此式在 \(q\ge1/2\) 取可积上界。若无穷，用 Fatou。两种情形均得 XTH16。非空紧集的对数容量按 \(\exp(1-\inf\mathcal E)\) 定义，下确界取支在该集上的所有概率，空集容量置零。因此正容量恰是承载有限能量概率。弦长与圆距在短弧上相差有界倍数，不影响零容量判定。

假设 \(L_U\) 通过时，失效集在某紧内段以正质量具有正对数容量。可缩到上述短弧 \(D\)，因为有限覆盖中总有一块对有限能量概率有正质量，限制后归一仍有有限能量。对 \(C=\mathcal K_E\cap D\)，取 \(\mathcal E\) 的最小值不超过固定 \(M\) 时的极小概率，否则取零。此选择可测。确实在 \(D\) 上的概率空间用弱拓扑，紧集用 Hausdorff 距离并将空集单列。支架包含于 \(C\) 是闭条件，XTH16 给下半连续性，极小值因紧性取到且随 \(C\) 下半连续。有限值处极小概率唯一，因为 Fourier 系数的加权平方和严格凸，三角多项式决定概率。将概率另限在任意闭子集，比较两个极小值是否相等，就给出有限值处极小概率落入该闭子集的 Borel 判据。随机闭集与固定闭弧相交也是可测的，可对固定紧集作命中检验。

取足够大但固定的 \(M\)，再由 XTH6 取 \(b\)，使 XTH13 有 \(m>0\)。此时 XTH16 及非负求和给
\(\sum_{n\ge1}v_n/n\le M\varphi_R(1)\)。XTH14 的右边随 \(\delta\downarrow0\) 趋零，矛盾。故
\[
 \boxed{\quad
 L_U=1\quad\Longrightarrow\quad
 \operatorname{cap}_{\log}(\mathcal K_E\cap D)=0
 \quad\text{对每个紧内弧 }D\Subset U,\quad\varphi_R\text{ 几乎处处}.
 \quad} \tag{XTH17}
\]
先取可数紧内弧穷竭即可同时涵盖所有紧子集。整圈用有限真弧覆盖，外端点按 XTH4 处理。由 §2 的忠实性，同样的结论在每只活动理想上成立。

**由对数容量到维数。** 给出短弧上的直接证明。若紧集 \(C\) 的 Hausdorff 维数正，取 \(0<\alpha<\dim_H C\)。用包含 \(C\) 的短闭弧为根作二等分。以 \(\sum |D|^\alpha\) 计的二进弧覆盖费用有正下端，否则总费用趋零时最大弧长也趋零，会使 \(\alpha\) 维 Hausdorff 测度为零。截到深度 \(m\)，叶弧命中 \(C\) 时给容量 \(|D|^\alpha\)，未命中给零。向上逐级取本弧容量上限 \(|D|^\alpha\) 与两子弧所得之和的较小者。每次选择给出一份覆盖，所以根所得至少为同一个正数 \(c\)。将根的质量向下分，每个子弧不超过其所得，叶上任选命中点放置所分质量，再归一。对固定小半径 \(\rho\)，用弧长在 \([\rho,2\rho)\) 的一层，开球至多碰到四只弧，故充分大 \(m\) 时其质量至多 \(4(2\rho)^\alpha/c\)。取弱聚点，开球仍满足同一上界。所得概率支在 \(C\) 上，且
\(\int_0^\infty \sigma(B(x,e^{-s}))\,ds\)
一致有界。由圆距与弦长比较及非负层积分，XTH16 有限，矛盾。这证明维数至多零。

## 8　限制及复算

XTH17 容许单点。XTH3 只给局部化的等式，未把每只正宽 \(E_U\) 等同于 \(L_U\)。若 \(RP=0\) 且 \(R\Lambda_i\ne0\)，则 \(RL_U=0\) 而充分短弧上 \(R E_U^{\rm loc}\ge R E_U\ne0\)。所以本页的 \(RP\ne0\) 不能径直删去。所有条件秩只在 LAC8 的固定正宽控制窗中使用，没有对收窄中的窗口取统一秩。

本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -IB thin_check.py`。程序检验有限表上的布尔包含、正隙到零隙的矩阵极限估计、平移相位与时间积分、卷积支架和平方和、有限点调和和及二进覆盖递推。它不模拟四维 Wilson 提取，也不检验 XTH3 的真实收敛速度。
