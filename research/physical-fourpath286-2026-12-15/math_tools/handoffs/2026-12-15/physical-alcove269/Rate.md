# 最优支配常数的长段指数和两次开行检验

沿[主稿 ALV1–10](README.md) 的同一原史、提取与限序。沿横向传播，所读各行的时刻在周长四的普通时间圆上。固定 [EA3](../physical-arms204/README.md) 的第 \(i\) 份积律，简写 \(Q_b=Q_{i,b}\)。每次先定有限张行、正间隔和相容格步，读数可逐格选择。下文的长段、增行、缩时差、增秩都在各自固定菜单的星限之后。核序一律指保持函数非负的序。

**结论。** [CNY17](../physical-canopy268/README.md) 的所有倾斜检验恰好给最优支配常数的一个指数上限。指数为零当且仅当整只横理想在所有开行读数上满足 EA3。判断零指数只需同一行词在相邻两个时刻的二阶矩。另由首部投影得到一个直接测 \(q_i\) 的排除法，见第 5 节。尚未排尽真实 Wilson 谱上的候选。

## 1　局部核和严格正性

固定 [LZG3](../physical-lozenge265/README.md) 中任一横理想 \(H_j\)，首列 \(\xi_j\)，首能 \(a_j\)。按 \(\xi_j\) 换底，在相应概率空间 \(L^2(\pi_j)\) 中首列为常数一。记
\[
 S_d=e^{a_jd}B_d|_{H_j},\quad M_b=e^{a_j b}D_b|_{H_j},\quad
 u_b=\|M_b\|,\qquad
 c_j(b)=\inf_{\substack{0\le G\le1\\Q_b(G)>0}}
             \frac{\mu_{j,b}(G)}{Q_b(G)}
        =\langle 1,M_b1\rangle .                                  \tag{JRT1}
\]
\(D_b\) 是主稿对 \(i\) 给出的最大下界核。\(S_d\) 对称保常数。横段反读保持 \(Q_b\)，因为单行律来自同一首列在两端封口的对称转移。最大性给 \(D_b^*=D_b\)。有 \(0\le M_b\le S_b\)，故 \(0\le c_j(b)\le u_b\le1\)，\(M_b\) 有非负的二范可积核。这里没有要求 \(M_b\) 的二次型非负。由短段嵌入，
\[
 M_{s+g+t}\le M_s S_g M_t,\qquad
 M_{b+2g}\le S_g M_b S_g,\qquad
 c_j(b+2g)\le c_j(b)\quad(s,t,b,g>0).                            \tag{JRT2}
\]
例如第二式可将主稿中宽 \(b\) 的逼近词置于中段，左右留 \(g\)，用大段的下界再取弱极限。\(c_j(b)=0\) 等价于 \(M_b=0\)。

后文两次用到 [LCT23–24](../physical-contiguity242/README.md) 的严格正性。对每个 \(g>0\)，\(S_g\) 的核在 \(\pi_j^2\) 下几乎处处严格正。确实对 \(f\ge0\)，若 \(S_g f\) 在 \(f>0\) 的正测子集消失，将 \(f\) 限在那里得到非零 \(f_0\)，则 \(0\le\langle f_0,S_g f_0\rangle\le\langle f_0,S_g f\rangle=0\)，违背热步正谱单射。故正时支撑随时长扩大。两个非零非负向量的配对若在一个正时为零，则在此前所有正时为零。由正时谱展开的解析性及长时趋常数投影，矛盾。二范核的半长分解再将这一结论用于几乎每一行即得。该论证只在各自理想内使用。

因此对任何固定 \(T=b+g\) 的普通真圆，记 \(\nu(G)=\operatorname{Tr}(V_G B_g)/Z_T^x\)，有如下统一的小概率比较
\[
     0\le G_n\le1,\quad \nu(G_n)\to0
              \quad\Longrightarrow\quad \mu_{j,b}(G_n)\to0.       \tag{JRT3}
\]
每个 \(G_n\) 可有自己的有限菜单。取 \(V_{G_n}\) 的任一弱聚点 \(V\)，由 \(0\le V\le B_b\) 保持各理想。迹范热尾给 \(\operatorname{Tr}(V B_g)=0\)。逐理想用两只二范核配对，均非负，后一只核严格正，故 \(V=0\)。没有假定两律的密度比有界。

## 2　从核范数到同一列的精确指数

约定 \(-\log0=+\infty\)。在扩展实数中有
\[
 \boxed{\displaystyle
 \delta_j:=\sup_{b>0}\frac{-\log u_b}{b}
      =\lim_{b\to\infty}\frac{-\log u_b}{b}
      =\lim_{b\to\infty}\frac{-\log c_j(b)}{b}.}                   \tag{JRT4}
\]
每个长度可以单独取相容整步。重复固定宽 \(b\) 的短段 \(n\) 次，每两次之间留 \(g>0\)，两端用空程。对大长 \(L\) 可取 \(n=\lfloor L/(b+g)\rfloor\)，由 JRT2 得 \(u_L\le u_b^n\)。先增 \(L\) 再缩 \(g\)，即得第一处极限。若某个 \(u_b=0\)，更长段全为零。即使每个 \(u_b>0\)，上确界也可先按 \(+\infty\) 处理，此时 \(c_j(L)\le u_L\) 已给第二处极限。无穷指数意为对每个有限 \(A>0\)，在所有充分大的 \(L\) 上 \(c_j(L)\le e^{-AL}\)。

设 \(\delta_j<\infty\)。对任意 \(0<\epsilon<1\)，有与 \(b\) 无关的 \(C_\epsilon<\infty\) 满足
\[
     u_{b+2}\le\|S_1 M_b S_1\|\le C_\epsilon c_j(b)+\epsilon u_b .
                                                                     \tag{JRT5}
\]
将紧算子 \(S_1\) 在算子范数中近似成自伴有限秩 \(L\)，使 \((1+\|L\|)\|L-S_1\|\le\epsilon\)。其像可取由有界函数张成，先截谱再截幅即可。于是 \(|Lf|\le\sqrt{C_\epsilon}\,1\) 对每个单位向量成立，\(L M_b L\) 的范数按核序受 \(C_\epsilon c_j(b)\) 控制。由单调性和迭代，
\[
       e^{-\delta_j(b+2m)}\le u_{b+2m}
           \le \frac{C_\epsilon}{1-\epsilon}c_j(b)+\epsilon^m .
                                                                     \tag{JRT6}
\]
取 \(\eta>0,\ m=\lceil\eta b\rceil\)，预取 \(-\eta\log\epsilon>(1+2\eta)\delta_j\)。末项对左端之比趋零。于是 \(c_j\) 的指数上极限至多为 \((1+2\eta)\delta_j\)，再送 \(\eta\downarrow0\) 得 JRT4。这里只需固定的正长平滑。没有用到首列在原格上的逐点下界。

## 3　倾斜检验的充要条件

固定有限 \(\Gamma\)。对固定 \(j\)，下列两项等价
\[
\begin{split}
 & \log\operatorname{spr}\big((V_{\exp(tG)} B_g)|_{H_j}\big)
    \ge t Q_b(G)-\Gamma(b+g)
       \quad\text{对全部 }b,g>0,\ t\in\mathbb R,\ 0\le G\le1,\\
 & \hspace{40mm}a_j+\delta_j\le\Gamma .
\end{split}                                                       \tag{JRT7}
\]
故对活动 \(j\)，CNY17 的整套条件等价于第二项。它已蕴含每个固定宽度的 \(c_j(b)>0\)。第一项中只取有限联合事件和 \(t>0\) 也够。若原只取事件，对 \(0\le G\le1\) 的筛选词可改用阈值事件，或在下证中直接用趋一的事件列。

**必要性。** 用 [ALV8](README.md) 的事件 \(F_n\)，有 \(Q_b(F_n)\to1,\ V_{F_n}\to D_b\) 弱收敛。对 \(t>0\) 用 JRT7 第一项，指数核乘 \(e^{-t}\) 后恰为 \(e^{-t} B_b+(1-e^{-t})V_{F_n}\)。把后接的 \(B_g\) 拆开，左右各夹 \(B_{g/2}\)，非零谱不变。夹后因紧性在算子范数下收敛。谱半径在范数下上半连续，先送 \(n\to\infty\)，再送 \(t\to\infty\)，得
\[
   e^{-\Gamma(b+g)}\le
   \operatorname{spr}\big((B_{g/2}D_b B_{g/2})|_{H_j}\big)
          \le e^{-a_j(b+g)}u_b.                                  \tag{JRT8}
\]
缩 \(g\) 然后对 \(b\) 取上确界即证。

**充分性。** 对任意 \(t\)，将 \(\exp(tG)\) 除常数放进最大下界，再用 Jensen 和 JRT2，
\[
  B_{g/2}V_{\exp(tG)} B_{g/2}
       \ \ge\ e^{tQ_b(G)} B_{g/2} D_b B_{g/2}
       \ \ge\ e^{tQ_b(G)} D_{b+g}.                               \tag{JRT9}
\]
按核序取正整数幂，范数单调，故谱半径也单调。右端自伴，其在 \(H_j\) 上的谱半径至少为 \(e^{tQ_b(G)-(a_j+\delta_j)(b+g)}\)。还原右乘 \(B_g\) 得第一项。

若 \(a_j+\delta_j>\Gamma\)，可先选 \(b\) 使 \(u_b<e^{-(\Gamma-a_j)b}\)，再取充分小的 \(g>0\)。由 JRT8 的严格反向，有一个有限 \(t>0\) 和一张固定有限菜单使第一项严格失败。这一存在结论不提供随裸格的行数上端。

**有限热矩阵的严格失败判据。** 固定 \(b,g,t,G\)，在该理想上置
\[
 K=B_{g/2}V_{\exp(tG)} B_{g/2},\quad
 X=e^{tQ_b(G)-\Gamma(b+g)},\quad C=e^{\max(0,t)-a_j(b+g)} .
\]
取 \(P_L\) 为本理想能量不超过 \(a_j+L\) 的谱投影，\(K_L=P_L K P_L\)。两端热步及 \(|V_{\exp(tG)}v|\le e^{\max(0,t)}B_b|v|\) 给
\(\|K\|,\|K_L\|\le C,\ \|K-K_L\|\le2Ce^{-gL/2}\)。因此
\[
 \boxed{\quad \operatorname{spr}(K)<X\
 \Longleftrightarrow\
 \exists\,m\in\mathbb N_{\ge1},\ L>0:\quad
        \|K_L^m\|+2m C^m e^{-gL/2}<X^m .\quad}                   \tag{JRT10}
\]
向左用幂差望远镜，向右先依谱半径公式选 \(m\)，再增 \(L\)。\(P_L\) 有限秩，式中无需 \(K\) 正规。此处的数据是星限中一张有限热矩阵及其明确尾界。若从实格近似这些数据，还须另付误差。

## 4　零指数可由同一行的两次读数判定

对任一固定 \(b\) 及 \(0\le f\le1\) 的单行词，取 \(q=Q_b(f)\)，令 \(f_h\) 读普通时间平移 \(h\) 后的同一词。则存在极限
\[
  d_{j,b}(f)=\lim_{h\downarrow0}
     \mu_{j,b}\big[(f_0-q)(f_h-q)\big],
   \qquad 0\le d_{j,b}(f)\le 1-c_j(b).                            \tag{JRT11}
\]
这个量是按 \(q\) 中心化的二阶矩，含可能的均值偏差。且
\[
 \boxed{\quad
 c_j(b)=1
 \ \Longleftrightarrow\
 d_{j,b}(f)=0\ \text{对本段每只单行词}
 \ \Longleftrightarrow\
 V_G|_{H_j}=Q_b(G)\,B_b|_{H_j}\ \text{对本段全部联合词}.\quad}       \tag{JRT12}
\]
因此 \(\delta_j=0\) 当且仅当 JRT12 对每个 \(b>0\) 成立。

**先证明右极限存在。** 写 \(Y_h=f_h-q\)。在辅助普通圆 \(T=b+g\) 上，两次读数的矩
\[
 r(h)=\nu(Y_0Y_h)
   =K_T^{-1}\operatorname{Tr}\big((M_f-qI)T_h^T
                             (M_f-qI)T_{4-h}^T\big),\quad 0<h<4
\]
在 \(h=0+\) 有极限 \(r_+\)，因为一段热步强收敛，另一段迹范收敛。这里 \(M_f\) 是普通时间单片压缩，\(T_h^T\) 单独归首。\(r_+\) 可不同于 \(\nu(Y_0^2)\)。在 \((0,\eta)\) 内取两张各自无重复时刻的表，每表至少 \(N\) 行，允许两表相交。记各自的 \(Y\) 均值为 \(L_1,L_2\)。用时间平移不变和两表间的碰撞比例至多 \(1/N\)，有
\[
 \nu\big[(L_1-L_2)^2\big]
    \le 4\sup_{0<h<\eta}|r(h)-r_+|+8/N.                            \tag{JRT13}
\]
确实每一项均值乘积中非碰撞项用右极限，碰撞项只用模至多一。由 JRT3，右侧趋零时 \(\mu_{j,b}\) 下的均方差也趋零。故 \(\mu_{j,b}(Y_0 L_1)\) 随 \(\eta\downarrow0,N\to\infty\) 有与表无关的极限。若单个正时差的配对没有这个极限，可在趋零的时差中取任意多互异点，全部同向偏离固定量，矛盾。再按 \(\mu_{j,b}\) 下的时间平移不变性，把同一个极限代入 \(\mu_{j,b}(L_1^2)\)，即得它非负。上端由 \(\mu_{j,b}-c_j(b)Q_b\) 在每张表上是质量 \(1-c_j(b)\) 的正测度、\(Q_b(Y_0Y_h)=0\) 得到。

**由两次矩回到全部行。** 若所有 \(d_{j,b}(f)=0\)，每个固定有限菜单中的单行词在任一宏观时刻附近取上述均值，都依 \(\mu_{j,b}\) 集中于相应 \(q\)。可对每个有限菜单先定连续帐篷和采样位置数，再在 [SEC8–13](../physical-sectors238/README.md) 的限序中取充分大的行数、充分小的正间隔。有限并界使这些帐篷的乘积在该列均值任意接近一。对每份菜单和等分网先实现所需精度，最后增菜单和加密等分网。因此主稿以普通圆构造的 \(W_n\) 可兼取 \(\mu_{j,b}(W_n)\to1\)。若需单独核对弱极限，任一此类聚点 \(V\) 满足 \(V\ge D_b\)，且 \(\operatorname{Tr}((V-D_b) B_g)=0\)，按第 1 节严格正性必相等。故 \(c_j(b)=1\)。

若 \(c_j(b)=1\)，非负核 \(S_b-M_b\) 积分为零，故 \(D_b=B_b\) 在此理想上。用最大下界分别配 \(G,1-G\) 得联合词等式。该等式也直接给 \(d_{j,b}(f)=0\)。以下给出从 \(u_b\) 到 \(c_j(b)\) 的定量界，特别 \(u_b=1\) 就有 \(c_j(b)=1\)，完成关于 \(\delta_j=0\) 的结论。

**一张表即可付出的指数。** 令 \(\Delta_j\) 为本理想内首能以上的谱隙，空余谱取 \(+\infty\)，\(p=M_b1,\ z=1-e^{-b\Delta_j}\)。则
\[
 u_b\le1-\frac{z}{1+z}\left(1-\sqrt{c_j(b)}\right).
                                                                     \tag{JRT14}
\]
确实可用非负实单位 \(v\) 取自伴核的范数上确界，因为 \(|\langle v,M_bv\rangle|\le\langle|v|,M_b|v|\rangle\)。对非负 \(v\) 有
\[
 \langle v,M_bv\rangle\le\int p v^2\,d\pi_j,\qquad
 \langle v,M_bv\rangle\le 1-z+z\langle v,Pv\rangle ,
\]
前式用核对称和 \(2xy\le x^2+y^2\)，后式用 \(S_b\) 和常数投影 \(P\)。设 \(L_p\) 是乘 \(p\) 的算子。对 \(v\mapsto(Pv,\sqrt{L_p}v)\) 作两种 Gram 乘积，得
\(\|P+L_p\|\le1+\|P\sqrt{L_p}\|=1+\sqrt{c_j(b)}\)，因为 \(0\le p\le1\)。第一式乘 \(z\) 加第二式即证。JRT14 右侧可将 \(c_j(b)\) 换成任一上界，如单个正分母联合词的比值截到一，或 \(1-d_{j,b}(f)\)。因此只要某张表给出严格差，就迫使 \(\delta_j>0\)。若 \(a_j=\Gamma\)，任一严格差都排除该候选。若 \(a_j<\Gamma\)，须将差额同 JRT7 的余量比较。

## 5　活动列对单行开段边缘的要求

只需一条活动列 \(j\) 在宽 \(b\) 上有 \(c_j(b)>0\)。选一条宽 \(b'<b\) 的严格内段。在这条内段给定两条正宽窗 \(W\)，二者与内段端点各有正距。中间的私段记 \(A\)，剩余私部合记 \(B\)，端线和接入边依 [GRT29](../physical-grating262/README.md) 及 [PVT45](../physical-pivot263/README.md) 划分。写 \(q_k=q_{i,b',k}\) 为真实单行边缘密度。则
\[
 \boxed{\begin{gathered}
 \lim_{N\to\infty}\lim_*\inf_{\operatorname{rank}_{A:B\mid W}Y\le N}
              \|\sqrt{q_k}-Y\|_2=0,\\
 \lim_{l\to\infty}\lim_*\Pr_{q_k}
  \left\{\log\frac{q_k(A,B\mid W)}{q_k(A\mid W)q_k(B\mid W)}>l\right\}=0 .
 \end{gathered}}                                                   \tag{JRT15}
\]
还可按 \(A,W\) 作至多固定有限个值的报告，给报告和 \(W\) 重生 \(B\)，使联合律的变差误差任意小。报告数依精度和布局，允许逐格改变报告规则。

**从首部取一列。** 由 [LZG4](../physical-lozenge265/README.md) 及 \(D_b\) 保持各理想，
\[
 \langle\xi_j,R_4D_b\xi_j\rangle
       = w_j e^{-a_j b} c_j(b)>0,\qquad
                    \operatorname{Tr}(R_4D_b B_g)>0\quad(g>0).
                                                                     \tag{JRT16}
\]
对后一式，将 \(R_4D_b\) 逐理想取对角块。每块是保非负的二范核，第 \(j\) 块非零，按第 1 节与 \(B_g\) 配对即得。这里允许 \(R_4\) 合并各列，未将其当成理想投影。[ALV3](README.md) 使任意 \(T=b+g\) 的 \(R_T E_I\) 内有实单位向量 \(v\)。\(E_I\) 只要求横弧 \(I\) 内的单片压缩取 \(q_i\) 指定值。对 \(v\) 取实格代表 \(v_k\)，宽 \(b'\) 的内段以外变量记 \(C\)，则
\[
       \lim_*\left\|\int|v_k|^2\,dC-q_k\right\|_1=0,             \tag{JRT17}
\]
因为内段的全部键都能读，可逐格选有界最佳试词。由 [BU8](../physical-bulk201/README.md) 的首列延拓，宽 \(b\) 内读这段与直接取宽 \(b'\) 的边缘，变差误差趋零。

**撤去弧外变量。** 将 \(C\) 与 \(B\) 同组。PVT45 给 \(v_k\) 的 \(A:(B,C)\mid W\) 条件有限秩逼近 \(Y=\sum_{\ell\le N}a_\ell(A,W)b_\ell(B,C,W)\)。逐 \(W\) 可令右因子正交归一，零方向补零系数，取实向量即可。将 \(a/|a|\) 换成单位球面上一只有限 \(\eta\) 网的最近方向 \(e\)，保持模长，零向量任填，所得 \(Y'\) 满足 \(\|Y'-Y\|_2\le\eta\|Y\|_2\)。于是
\[
 \left(\int |Y'|^2 dC\right)^{1/2}
 =\sum_e 1_{\{\mathrm{方向}=e\}}|a|
          \left(\int\left|\sum_\ell e_\ell b_\ell\right|^2dC\right)^{1/2}.
                                                                     \tag{JRT18}
\]
按 \(C\) 取二范是收缩，JRT17 的一范误差开根后控制二范误差。JRT18 的条件秩不超过网点数，故得 JRT15 首式。其平方的各项在 \(A,W\) 上支撑互斥，右因子平方逐 \(W\) 积分为一。以真实 \(q_k(A,W)\) 替换 \(|a|^2\)，只需再付一次已有的密度一范误差，得所述报告。该证明亦允许在 \(A\) 一组放入多个由给定窗隔开的内部私段，所有弧外变量仍归另一组。

**真分数紧性。** 写 \(X=\sqrt{q_k}\)，\(H\) 为 JRT15 的过线事件，\(Y\) 为条件秩至多 \(N\) 的近似。逐 \(W\)，\(1_H X\) 的 \(A:B\) 核算子范数至多 \(e^{-l/2}\sqrt{q_k(W)}\)，因为去掉这个系数后受
\(q_k(A,B\mid W)/\sqrt{q_k(A\mid W)q_k(B\mid W)}\) 控制，后者是换底的条件期望收缩。用迹范对偶及 Cauchy，
\[
  \Pr_{q_k}(H)=\|1_H X\|_2^2
  \le \|1_H X\|_2\|X-Y\|_2+
                        e^{-l/2}\sqrt N\,\|Y\|_2 .                 \tag{JRT19}
\]
先固定秩取星限，再增门槛，最后去逼近误差。负尾由真分母控制。此处未证明期望信息有界。

只要宽 \(b'\) 的任一开行布局违反 JRT15，所有活动候选在每个 \(b>b'\) 上均失败。该检验只给开行本身的窗，不能代入另给竖墙、上下两盖的 [RCT1](../physical-rowcut243/README.md)。对照取有限循环群的积均匀底，闭行的常数一和 \(\sqrt n\,1_{\{\sum x=0\bmod n\}}\) 的平方在缺一键后完全相同。后一向量给窗后只要两臂各留至少一键，便有 \(n\) 个相等的奇异值 \(1/\sqrt n\)。故单凭开行紧性仍不能恢复闭墙条件秩，也没有从 JRT7 排除正余量分支。

## 6　有限复算

在本目录运行 `OPENBLAS_NUM_THREADS=1 python3 -IB rate_check.py`。只需 NumPy，不写文件。[复算程序](rate_check.py) 对 80 份非均匀首列的正热表检查核序、有限秩平滑、谱隙界和非对称倾斜核的截尾。除未改热步外，另查加有界非负势、限制到坐标子空间、乘 \(e^{-b^2}\)、在 \(b=1\) 后全杀四类。后两类只验证 JRT2、4 的代数边界。固定段用两种 Bernoulli 行律共 640 个三行联合格，512 次取样的频率事件在 61 份表上给选定预算的严格失败。再核 40 份带号方向的条件秩表和 16 份闭行。共 7,288 次比较，实测最大等式残差或单向超额约 \(6.52\cdot10^{-14}\)。这些表只检验有限步骤。各宽度的行发射规则未拼成一个多方向场，未模拟 Wilson 合取或证明星限。
