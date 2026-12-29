# 第 199 轮　单臂的真实配分、两端混合响应和三份共边半矩形

2026-12-20，诺特，式号 NRX。接[本轮输入](../physical-pairing199/INPUT.md)、[CL1–9、14–16、33–41](../physical-collar198/README.md)、[LK1–6](../physical-link197/README.md)、[NPU5–9、91–107](../physical-pulse198/README.md)。全篇的下端以 CL2 的额外可辨子列为条件。上端只用有限格上的分隔和指定边缘，另标时才需反射比较。

**一对实际端点就能计费。** NRX108–117 补强 [PA38–49](../physical-pairing199/README.md)。对同根两端坐标之和计费，允许联合截幅。原信息密度超过该费的余量有指数矩。NRX118–123 甚至只要求在候选保留集的两对样本上界定原换配的正方向，不需分离展开。二者都能用于一条纯空间积分和底墙只剩两截的中间层。

**只给中间层两段底墙。** [PA25–26](../physical-pairing199/README.md) 的中间层可留在原位。NRX96–104 同时利用内、外反射正性，把内外余墙都积分掉。给中间层正侧的两条切向截面 \(x,y\)，只共用本层的底墙 \(R_0\)，真单臂信息仍至少 \(D/2-5U\)，同条件两次配对的对数比至少 \(D-10U\)，失率均为 \(Ce^{-cU}\)。NRX105–107 给同一局部的谱及共边三份条件。NRX86 给已揭全部段的谱缺额和。NRX89–95 说明强制两边缘精确调平会丢分，增加一个非负秩一项则可保分。

**只读一根的一侧。** 在小矩形里只钉两截中央残墙 \(R\)，其余外边界自由。就在这只开盒里算给正向三条边 \(z\) 后中央缺段 \(g\) 的密度与不给时的密度之比。把真实根的一侧和缺段代入，所得对数至少 \(D/2-O(U)\)，失率 \(Ce^{-cU}\)。不需要输入外号、另一面或另一真根。NRX16–22 把这项变成真实 Wilson 面价的混合响应和逐边协方差。两端试探均可放在相距正比例物理长度处。

**谱上端。** 甚至不需两臂都测。拿一只正半矩形的 \(\log V_R\)，按给 \(R\) 后 \(g,z\) 的两张真实边缘**独立**取底，投掉分别只依一端的函数，取奇异值 \(s_j\)。典型的 \(R\) 必须满足
\[
 \boxed{\qquad
       \sum_j\min\{2s_j,\tfrac12\log(1+8s_j)\}\ \ge\
                     D-O(1) .\qquad}                               \tag{NRX1}
\]
这里 \(D\asymp U^2,\ U=\log W\)。NRX24–38 给平均上端、删减、任意参考底与可计算的余项。两端物理流的协方差在各自边缘的梯度范数下给出同一张谱，见 NRX40–43。这一估计也适用于无反射的有限正表，此时两臂的平均边缘可直接作底。一个奇异值可以支付整个对数，首项的大根系数 \(1/2\) 渐近不能再降。

**另两条检验。** NRX44–49 把 \(g\) 全部积分掉，只需一份 \(z\)。NRX50–61 把三份正半矩形内部独立填充，共用 \(R,g,z\)，另准在各端分别改权。可将每端边缘限制在真实边缘三倍以内，仍有 \(D/4-O(U)\) 的高概率信息。给整数 \(p\ge3\) 份时系数为 \((p-2)/(2p-2)\)。在正半定外核的有限表中这条系数最优，一、两份均不保证平方对数量级。反例不声称有四维 Wilson 实现。

**物理对照。** 在同样几何的自由非紧 Maxwell 上，保留切向一形式和全部法向联络，算出一份不随细格发散的混合谱上端。取周期横向高频和低频一起，取明示的横向高斯边缘作底，NRX65–77 给 \(C a^{-3}\)，在 \(a\gtrsim U^{-1/3}\) 时至多 \(CU\)。这是比较模型的上端。还缺相应的非交换 Wilson 估计。

## 一　同史、原几何和两根配对的独核

用[原史](../physical-stride168/INPUT.md)普通 S1 全尾、指定相、同一裸历史、共同四体积扣除、全部 Gauss 热迹，保留整数重数、真实动量与通量。正向边用概率 Haar，反边取逆，正基本面各一次，\(\Re\) 取基本表示半迹。\(u_n=2^n u_0\)，空间 \(u_n(4,8,32)\) 的首根归零全迹记为 \(K_n\)。工作方圆四周 \(L a_{\rm lat}=16u_n\)，周长计一。沿用
\[
 \begin{gathered}
 dP=Z^{-1}\exp(\beta\sum_p\Re U_p)\prod_e dU_e,\qquad
 0<\beta=O(\log L),\\
 X=K_n(1)^2/K_n(2)\to\infty,\qquad
 X\big[K_n(1)K_n(3)/K_n(2)^2-1\big]=O(1).
 \end{gathered}                                                     \tag{NRX2}
\]
先给每个有限物理前缀预选精度、余量、整数和布局菜单，再在足够晚的外盒、充分细的相容偶格上取真步，先加细扩盒，最后增长物理层。可要求 \(L\ge X^4\)。下文人工噪声只用于证明积分不等式。未取真转移的任意实数幂作逐元正核。

保留两原号片的 \(I=F_t(Z_0,Z_{1/8})\)，\(P_i=P(\cdot\mid I=i)\)。同 LK2 先去小先验号及其伙伴、常数个异常号及其伙伴。用同一平坦中心 \(g_c\) 的真实一次权 \(a_i=a_{g_ci}\ge0\)，固定号处为零，\(\sum_i a_i^2\le C\)。\(Y\) 在两片之间留正隙，时间和 \(x\) 宽严格小于 \(1/16\)，绕满另两周。TV 用事件上确界。固定 \(\delta>0\)，
\[
 \begin{gathered}
 S=\{i:\operatorname{TV}(P_i^Y,P_{g_ci}^Y)\ge\delta\},\quad
 W=\sum_{i\in S}a_i\to\infty,\quad U=\log W,\quad
 \pi_i=a_i{\bf1}_S/W,\quad \Sigma=\sum_i\pi_iP_i,\\
 r=\lfloor\kappa U\rfloor,\quad D=t_*=\delta rU/5120,\quad
 H_*U^{-1/3}\le v\le a\le a_0,\quad s\in[a,2a].
 \end{gathered}                                                     \tag{NRX3}
\]
\(\kappa,a_0\) 充分小，\(H_*\) 充分大。沿时间、\(x\) 把段心平移到原点，取中央时间片 \(x\in[-5v,5v]\) 上所有至少一端在段内的片内边为 \(G\)。向四边扩 \(s\) 成矩形。\(R\) 是中央片上段外至左右侧壁的两截，含与侧壁共用的 \(y,z_{\rm ax}\) 边。正向三条边界上未给的切向原边为 \(Z\)，负向反射回来记 \(Z'\)，反向时间键取逆。各处绕满两横周。小写 \(g,z,z'\) 表示值。\(g,z\) 最短距离为 \(s\) 减取整。可按 CL14–16 合用 \(j\) 处，\(D=jt_*\)，各份内核作积，公共条件 \(\omega=(R,H)\) 允许 CL15 的额外同号资料。以下公式先按单段给出。固定 \(\omega\) 时省去条件，下标 \(R\) 只指入内核的原残墙。

### 1.1　上游输入的核算

* LK5 先给 \(I,H,D_c,V\) 后取两次余框。两项原配对失败相加，至少一项交叉失败。只将第二份外弧换成同号独立记录，换律比是该外弧对 \(D_c,V\) 的密度比。取 \(u=\eta U,\ \eta<\min(c_0/2,1/8)\)，在 [ESP13、16](../physical-spine195/README.md) 用 \(\lfloor e^{u/4}\rfloor,e^{u/8}\)，\(e^{C/v^3}\le e^{u/16}\)，四费同 NPU4，均为指数小。若先给足长墙，两道隙就丢失。
* 四个删段分开后，给圈、余框和原中截面，段的条件密度按原单面作用分成四项。CL6 的 Bayes 比改分子、分母各一次，各付 \(U,e^{-U}\)。先比较整块无钉的边缘，按 [NT7](../physical-transfer188/README.md)、[NCX15](../physical-central195/README.md) 分行分列。这里时间宽除空间隙有界。保留同一号和同一份辅助资料，低事件的四次方在给二者后取。\(4D<5D-2U\) 在充分晚层成立。合并多处时各段预测先按真顺序归一再作积比较，未用 TV 控熵。
* 反射比较用 CL39 的两端 \(f_i\) 各一次。令 \(b_0=3a\)，限制核差和向量差的平方和至多 \(C e^{C/a^3}\)。这一项来自 NT7 与 [SP2](../physical-split182/AVOID.md)。按一次权的二范数 \(C/W\) 乘平方和开根，行数与重复次数只有多项式损失。面分隔时含 \(G\) 的纯中央面至多另读 \(R\)，正、负内侧除钉边和 \(G\) 外不共享边。角上共边只计一次。外核是在给中央外段和号后，把同一外积分在两侧相乘再混合而得。同一个外核不读 \(g\)，逐点正、对称且半正定。只给通常的号事件或先独立指定两端再补归一桥均不直接给该 Gram。

因此以 \(p\) 表 \(\Sigma\) 上的真律，以 \(\widehat p\) 表反射比较律，\(B=(Z,Z')\)。令 \(l_R(g)\) 收纯中央面，\(V_R(g,z)\) 收正半矩形内配分，面在每个完整矩形中合计一次。两律给 \(\omega,B\) 后的 \(G\) 条件核相同。对任一预先指定的共同预测 \(q(g\mid\omega)\)，
\[
 \begin{gathered}
 K_z(g)=\sqrt{l_R(g)}\,V_R(g,z),\quad
 Z_R(z,z')=\int K_z(g)K_{z'}(g)\,dg,\quad
 k(g\mid z,z')=\frac{K_z(g)K_{z'}(g)}{Z_R(z,z')},\\
 p\{\log(k/q)<D\}\le\epsilon,\qquad
 \operatorname{TV}(p,\widehat p)\le\epsilon,\qquad \epsilon=Ce^{-cU},\\
 d\widehat p(g,z,z'\mid\omega)
     =K_z(g)K_{z'}(g)J(z,z')\,dg\,dz\,dz' .
 \end{gathered}                                                     \tag{NRX4}
\]
最后一式把公共归一数收入 \(J\)。\(dz,dg\) 为相应的积 Haar。给 \(\omega\) 时 \(p\) 的外权无需对称。除另标以外，概率含公共条件的真抽样。单处 \(H\) 可空。

### 1.2　主控配对式

给比较律的公共条件，令 \(\rho(g)=\int K_z(g)J(z,z')K_{z'}(g)\,dz\,dz'\)，\(v_g(z)=K_z(g)/\sqrt{\rho(g)}\)，\(m\) 为 \(Z\) 边缘。按 CL34–38 解 \(b\,Jb=m\)（点乘）。存在性只用每个有限紧格上严格正连续的 \(J,m\)。归一迭代映射的不动点给正解，两个解之差与其 \(J\) 像的内积既非负又等于 \(-\int m(b-b')^2/(bb')\)，故唯一。固定公共参数作下列界，其结论均不含 \(b\)。写
\[
 \begin{gathered}
 T_g(z)=v_g(z)/b(z),\qquad
 P_0(z,dz')=b(z)J(z,z')b(z')\,dz'/m(z),\\
 M_g(z)=\frac{d\widehat p(Z\mid g,\omega)}{m(z)dz}
       =T_g(z)(P_0 T_g)(z),\qquad
 \langle T_g,P_0 T_g\rangle_m=1 .
 \end{gathered}                                                     \tag{NRX5}
\]
\(P_0\) 是 \(L^2(m)\) 上的自伴半正定 Markov 收缩。因此
\[
 E_m T_g\le1,\qquad
 E_m(P_0T_g)^2\le1,\qquad
 E_{\widehat p(\cdot\mid g,\omega)}\,\frac{M_g(Z)}{T_g(Z)^2}\le1 .
                                                                    \tag{NRX6}
\]
首式对常数一用半正定 Cauchy，次式用 \(P_0^2\preceq P_0\)。第三式是次式代入比较行，后文三份共边要用。

NRX4 取 \(q=\rho\)，双臂混合与 \(bJb\) 的密度比用一次负尾，得 \(\log T_G(Z)+\log T_G(Z')\ge D-U\) 除 \(2\epsilon+e^{-U}\)。给定 \(g,\omega\) 的两臂核为半正定，两臂同落某集合的概率至少为单臂概率平方。积分用 Jensen，有
\[
 \widehat p\{\log T_G(Z)<D/2-U\}
      \le\sqrt{2\epsilon+e^{-U}} .                                 \tag{NRX7}
\]
第二份真配对的抽法是先按公共条件边缘抽一次，再按同一公共条件独立抽两次 \((G,Z),(\widetilde G,\widetilde Z)\)。两根之间不再约束各自的号。给条件不同抽法的 TV 转换费至多 \(5\epsilon\)，因为公共底差至多 \(\epsilon\)，同底下条件 TV 的平均至多 \(2\epsilon\)，条件积至多两倍。按 NRX6 给两只交叉 \(T\) 各付上尾 \(U,e^{-U}\)，按 NRX7 给两只原配对，再返回真律，
\[
 \boxed{\quad
 \log\frac{V_R(G,Z)V_R(\widetilde G,\widetilde Z)}
           {V_R(G,\widetilde Z)V_R(\widetilde G,Z)}
                   \ge D-4U\quad\text{除 }Ce^{-cU}.
 \quad}                                                            \tag{NRX8}
\]
分子、分母里的 \(\sqrt{l_R},\sqrt\rho,b\) 全消去。固定 \(H\) 时两根也须共用这份 \(H\)。不能任意令它们共用一份隐藏号。

## 二　改成一只开盒内的单臂预测

### 2.1　消去配对和调边缘

任取预先指定的非负单位向量 \(u=u_\omega\in L^2(dg)\)。给 \(z\) 后令
\[
 A_z=\langle u,K_z\rangle,\qquad
 Q_z(g)=u(g)K_z(g)/A_z,\qquad
 Y_u(g,z)=\frac{K_z(g)}{u(g) A_z}.
                                                                    \tag{NRX9}
\]
\(Y_u\) 在 \(u=0\) 处取正无穷。在 \(u>0\) 处是 \(Q_z/u^2\)。与 \(T\) 不同，这张表不必知道 \(J\)、真边缘或 \(b\)。恰有
\[
 \frac{k(g\mid z,z')}{u(g)^2}
   =Y_u(g,z)Y_u(g,z')\,\frac{A_z A_{z'}}{Z_R(z,z')},\qquad
 E_{\widehat p\mid\omega}\frac{A_Z A_{Z'}}{Z_R(Z,Z')}\le1 .
                                                                    \tag{NRX10}
\]
上端的积分为 \(\int A_z J(z,z') A_{z'}\,dz\,dz'\)。用 \(J\) 的 Gram 分解 \(J=\int a_e\otimes a_e\,de\)，它是
\(\int |\langle u,\int a_e(z)K_z\,dz\rangle|^2 de\)，至多为去掉投影后的迹一。任一正半定 \(J\) 也可用其正平方根。对 NRX4 取 \(q=u^2\)，用 NRX10 和 NRX7 的平方论证再换律，即得
\[
 \boxed{\quad
 p\{\log Y_u(G,Z)<D/2-U\}
 \ \le\epsilon+\sqrt{2\epsilon+e^{-U}} .
 \quad}                                                            \tag{NRX11}
\]
这个证明未把 \(Q_z\) 当作真条件行。若预选 \(u_j\) 至多 \(N\) 份，取 \(u^2=N^{-1}\sum u_j^2\)。因 \(u_j\le\sqrt N u,\ A_{z,j}\le\sqrt N A_z\)，全部 \(\log Y_{u_j}\) 同时只再扣 \(\log N\)。也可用正包络 \(\int\sup_j u_j^2\,dg\) 代替 \(N\)，要求包络可测。这容许看到 \(z\) 后再选一份预定参考，未向预测透露真号。

令 \(*\) 表把该臂边界按 Haar 积掉，仍用原内面作用。纯边界面在每一臂各计一次。定义
\[
 V_*(g)=\int V_R(g,z)\,dz,\qquad
 K_*=\sqrt{l_R}\,V_*,\qquad
 u_*=\frac{K_*}{\sqrt{Z_R(*,*)}} .
                                                                    \tag{NRX12}
\]
于是 \(u_*^2\) 就是只给残墙、四周边界自由的整只小矩形中 \(G\) 的边缘，\(Q_z\) 是在同一小矩形再给 \(Z=z\) 后的边缘。以 \(\mathsf P_R\) 表该自由边界原作用，
\[
 \boxed{\quad
 \log \frac{\mathsf P_R(g\mid z)}{\mathsf P_R(g)}
 =\log\frac{V_R(g,z) Z_R(*,*)}{V_*(g)Z_R(z,*)}
 \ \ge\ D/2-U
 \quad\text{在一份真 }(R,G,Z)\text{ 上除 }Ce^{-cU}.
 \quad}                                                            \tag{NRX13}
\]
上式不用在自由边界律上重新抽真根。只要实际留下一处 \(v=a=s>0\) 固定即可检验。若将 \(*\) 换成任一预定的正臂源，或者在该源处把触外边界的耦合关掉，NRX9–11 仍成立，NRX13 左端的自由边界解释须相应改动。特别可选由每个 \(z_0(R)\) 真钉住的参考臂 \(K_{z_0}\)。

### 2.2　两个分离曲面的连通响应

取正半矩形上含一根 \(G\) 且不在中央片的面作 \(\mathcal A\)。取含一根 \(Z\) 且不全在外切向边界与 \(R\) 的面作 \(\mathcal B\)。纯中央面、纯边界面仍按原归属保留。可把只依 \(Z,R\) 的面加入 \(\mathcal B\)，只须在以下四个积分中一致。两集合相隔至少 \(s-O(1/L)\)，不共享边。令
\[
 A=\beta\sum_{p\in\mathcal A}\Re U_p,\qquad
 B_0=\beta\sum_{p\in\mathcal B}\Re U_p .
                                                                    \tag{NRX14}
\]
对 \(\lambda,\eta\in[0,1]\)，正侧这两项在指数中取 \(\lambda A+\eta B_0\)，其余含整个负侧不变。用 \(F_{ab}\) 表整只自由矩形里把 \(G,Z\) 各按 \(a\in\{g,*\},b\in\{z,*\}\) 固定或积掉的对数配分。\(R\) 在四份中都钉住。则
\[
 \begin{aligned}
 h_{\lambda,\eta}(g,z)&=F_{gz}-F_{g*}-F_{*z}+F_{**},\\
 \partial_\lambda\partial_\eta F_{ab}
       &=\operatorname{Cov}_{ab;\lambda,\eta}(A,B_0),\qquad
 h_{0,\eta}=h_{\lambda,0}=0 .
 \end{aligned}                                                      \tag{NRX15}
\]
关掉 \(\lambda\) 时只有中央和负臂还读 \(g\)，整个正侧与之分开。关掉 \(\eta\) 时 \(z\) 仅余纯边界作用。有限格在紧群上可对正积分直接求导。写 \(C_{ab}=\operatorname{Cov}_{ab;\lambda,\eta}(A,B_0)\)，得到一只原根就能用的物理上端
\[
 \boxed{\quad
 \log Y_{u_*}(g,z)
 =\int_0^1\!\int_0^1(C_{gz}-C_{g*}-C_{*z}+C_{**})\,d\lambda d\eta
 \ \le\ \int_0^1\!\int_0^1(C_{gz}-C_{g*}-C_{*z}+C_{**})_+\,d\lambda d\eta .
 \quad}                                                            \tag{NRX16}
\]
每个 \(C\) 都在原单面权上取，只改标明的两组面系数。若以一组面求和再逐项取模，可能失掉通向有限物理尺度的抵消。NRX16 已无任何同地点接触项。没有假设任一混合导数为正。相同推导在 \(K_{z_0}\) 参考下，对应把负侧固定为 \(z_0\)，把正侧的 \(*\) 换成 \(z_0\)。

还可只积到正半矩形。用 \(C^+_{g,z}\) 记在给定 \(R,g,z\) 后正侧的 NRX14 协方差，用 \(C^+_{g,*}\) 记仅正侧的外边界自由时的协方差。定义
\[
 \begin{gathered}
 H_z(g)=\int_0^1\!\int_0^1(C^+_{g,z}-C^+_{g,*})\,d\lambda d\eta,
 \qquad q(g)=u_*^2(g),\\
 \log Y_{u_*}(g,z)=H_z(g)-\log\int e^{H_z(h)}q(h)\,dh
                  \le H_z(g)-\int H_z(h)q(h)\,dh .
 \end{gathered}                                                     \tag{NRX17}
\]
差分在 \(\lambda=0\) 或 \(\eta=0\) 时各只差一个与 \(g\) 无关的数，故 \(H_z(g)=\log[V_R(g,z)/V_*(g)]\) 加一个行外常数。这里的 \(q\) 是两只自由臂的平方归一。见到真实 \(R\) 后按 \(q\) 独立抽 \(g_0\)，用 \(E_qY_{u_*}(\cdot,z)=1\) 给一份负担为 \(U\) 的上尾，就有
\[
 \log\frac{V_R(G,Z)V_*(g_0)}{V_R(g_0,Z)V_*(G)}
      =H_Z(G)-H_Z(g_0)\ge D/2-2U
                 \quad\text{除 }Ce^{-cU}.                         \tag{NRX18}
\]
第二只原场换成可在已知小盒里填的一份无外源样本。

### 2.3　不更改任何耦合的逐边写法

按任意预定次序给 \(G=(G_i)_i,Z=(Z_j)_j\) 编号。用 \(\mathsf P_R\) 并给真前缀 \(G_{<i}=g_{<i},Z_{<j}=z_{<j}\)，其余原边自由。记 \(H_i(u)\) 为在给其余全部原边后 \(G_i\) 在 \(u\) 处的单边归一密度，\(H'_j(v)\) 同理。单位四元数下
\[
 H_i(u)=\frac{e^{\beta s_i\cdot u}}
              {\int e^{\beta s_i\cdot h}\,dh},\qquad |s_i|\le6 .
                                                                    \tag{NRX19}
\]
每个钉由按实际顺序的三边补路径给出。正、反向按半迹循环及取逆处理。两个不同端的被测边不共面，给其余边后独立。记当前前缀下的平均与协方差为 \(E_{ij},\operatorname{Cov}_{ij}\)，则
\[
 \begin{aligned}
 r_{ij}(u,v)&=
 \frac{\operatorname{Cov}_{ij}(H_i(u),H'_j(v))}
          {E_{ij}H_i(u)\ E_{ij}H'_j(v)},\\
 \log Y_{u_*}(g,z)
   &=\sum_{i,j}\log(1+r_{ij}(g_i,z_j))\le\sum_{i,j} r_{ij}(g_i,z_j).
 \end{aligned}                                                     \tag{NRX20}
\]
给前缀后两边的联合密度除以两各自密度恰为 \(1+r_{ij}\)。先逐 \(j\) 望远镜再逐 \(i\) 相乘。这里交叉的点只在真实根处取值，各次前缀在同一自由小盒中给定。未在真根上把其它原边同时固定。

还可把外臂改为正负两臂合读。此时 \(Z_j\) 改指 \(B_j\)，前缀给 \(B_{<j}\)。给全部 \(B\) 的 \(G\) 核在真律和 \(\mathsf P_R\) 下一致，可用平方和避免对许多细格点的微小噪声取绝对值。设给 \(G_{<i}\) 后，\(q_i\) 是自由小盒的第 \(i\) 边密度，\(p_i\) 为该小盒再给两臂后的密度。由 NRX20 的逐步增量，
\[
 \begin{aligned}
 d_i(u)&=p_i(u)-q_i(u)=
 \sum_j\frac{\operatorname{Cov}_{ij}(H_i(u),H'_j(B_j))}
                 {E_{ij}H'_j(B_j)},\\
 L_i&=\log\left(1+\int\frac{d_i(u)^2}{q_i(u)}\,du\right)
        =\log\int p_i(u)^2/q_i(u)\,du .
 \end{aligned}                                                      \tag{NRX21}
\]
保留 \(j\) 间相消，先加再平方。给 \(R,B,H\) 后沿真实缺段依次展开，\(\prod_i (p_i(G_i)/q_i(G_i))e^{-L_i}\) 均值恰一。代 NRX4 的 \(q=u_*^2\)，
\[
 \boxed{\qquad p\{\textstyle\sum_i L_i<D-U\}\le\epsilon+e^{-U}.\qquad}
                                                                    \tag{NRX22}
\]
各 \(L_i\) 只需两臂与这只真段上先见的边。也可用 \(\theta^{-1}\log\int p_i^{1+\theta}q_i^{-\theta}\)，\(\theta>0\)，扣除改为 \(U/\theta\)。这个平方型上端用到了给**两臂**后的真行，不把给正臂的自由行用作真行。


## 三　一张混合核的对数谱上端

### 3.1　删减、未知外权与参考底

以下上端不要求反射比较。固定公共条件，令 \(\mu,\nu_+,\nu_-\) 为 \(G,Z,Z'\) 的真边缘。这里 \(p\) 在两臂上的边缘可任意，给两臂后只要求 NRX4 的 \(k\)。令 \(w=dp/(d\mu\,dp^B)\)，任取三个可测函数 \(a_1(g),a_2(z),a_3(z')\in[0,1]\)，只需在使用某组时总量正。置
\[
 \tau=E_p a_1 a_2 a_3,\qquad
 p^\circ=\tau^{-1}a_1 a_2 a_3 p,\qquad
 w^\circ=\frac{dp^\circ}{dp^{\circ G}\,dp^{\circ B}}
   = w\,\frac{\tau}{E_p(a_2a_3\mid G)\,E_p(a_1\mid B)}
   \ \ge\ \tau w.
                                                                    \tag{NRX23}
\]
给公参后的原低率记为 \(\epsilon_\omega=p\{\log w<D\mid\omega\}\)。取 \(q=\mu\) 读 NRX4 即知其平均不超过 \(\epsilon\)。用 \((-x\log x)_+\le e^{-1}\) 在边缘积底积分，
\[
 I_{p^\circ}(G:B)
    \ \ge\ (D+\log\tau)_+(1-\epsilon_\omega/\tau)_+-e^{-1}.
                                                                    \tag{NRX24}
\]

选任意两个概率底 \(\mu_0,\nu_0\) 和数 \(A_g,A_z\) 满足
\[
 a_1\mu\le A_g\mu_0,\qquad
 (a_2\nu_++a_3\nu_-)/2\le A_z\nu_0,\qquad
 c_g=A_g/\tau,\quad c_z=A_z/\tau,\quad d=\sqrt{c_gc_z}.
                                                                    \tag{NRX25}
\]
可直接用 \(\mu,(\nu_++\nu_-)/2\)，不删减时 \(d=1\)。只用一只正臂时可取 \(a_1=a_2=1,\ a_3=\min(1,d\nu_+/d\nu_-)\)，\(\mu_0=\mu,\nu_0=\nu_+\)，\(A_g=A_z=1\)，这时 \(\tau=1-\operatorname{TV}(\nu_+,\nu_-)\)。有奇异部分时用共同支配底的较小密度。这里 \(\mu_0,\nu_0\) 也可由已知局部模型指定，需另验保留量。

在**积底** \(\mu_0\otimes\nu_0\) 上置
\[
 h(g,z)=\log V_R(g,z),\qquad
 h_c=h-E_{\mu_0}h-E_{\nu_0}h+E_{\mu_0\nu_0}h
          =\sum_{i\ge1} s_i u_i(g)v_i(z).
                                                                    \tag{NRX26}
\]
两族实奇异函数分别正交归一，只写正根。\(h_c\) 正好去掉全部单端可加项。任何 \(V\mapsto c(g)V b(z)\) 的正改权都不影响该表。有限格上 \(h\) 光滑有界，奇异值和有限。例如将紧群用有限张光滑局部图和单位分解铺开，各自延到稍大的周期盒。在每一只物理格先固定维数。按多于维数的阶数作 Fourier 分部积分，绝对可和的系数乘分离的有界函数给有限核范数，常数可依格。复基也可取实部、虚部拆开。若只假定平方可积且谱右端发散，可将下列上端理解为正无穷。

写
\[
 U_i=u_i(G)/\sqrt{c_g},\qquad
 V_i=(v_i(Z)+v_i(Z'))/(2\sqrt{c_z}),\qquad x_i=2d s_i .
                                                                    \tag{NRX27}
\]
本节 \(U_i,V_i\) 只指实坐标。在 \(p^\circ\) 下各自二阶矩至多一，后一项按平方凸性。由 NRX4，\(p^\circ\) 相对于某两个单栏因子的乘积只多 \(\exp[\sum x_i U_i V_i]\)。这是两臂**对数**作用之和。允许 \(B\) 内部任意耦合。有限格的单栏权可收入新的有限底，即使删减后有零格也不必对零密度单独取对数。

### 3.2　用一个高斯坐标吸收一个大奇异值

取有限多个 \(0\le y_i\le x_i\)，其余视为零。附加独立标准高斯 \(N_i\) 并读
\[
 C_i=\sqrt{y_i}\,(U_i+V_i)+N_i,\qquad
 I_{p^\circ}(G,B:C)\le \tfrac12\sum_i\log(1+4y_i).
                                                                    \tag{NRX28}
\]
右式可把每个真条件高斯与 \(\mathcal N(0,1+4y_i)\) 比较后取平均，因为 \(E(U_i+V_i)^2\le4\)。等式中的可观测坐标数仅等于 \(y_i>0\) 的个数。给 \(C\) 后，条件高斯密度乘原权，在指数中正好扣去 \(\sum y_i U_i V_i\)，其它新增项只读单栏。剩余交互为
\[
 \mathcal R=\sum_i(x_i-y_i) U_i V_i .
                                                                    \tag{NRX29}
\]
给 \(C=c\) 后的联合概率记为 \(M\)，取其两边缘积 \(M_\times\)。二者对数比减去 \(\mathcal R\) 仅余可加项。于是
\[
 \begin{aligned}
 I_M(G:B)+D_{\rm KL}(M_\times\Vert M)
   &=E_M\mathcal R-E_{M_\times}\mathcal R,\\
 I_{p^\circ}(G:B)
   &\le I_{p^\circ}(G,B:C)
      +\sum_i(x_i-y_i) E_{p^\circ}\operatorname{Cov}(U_i,V_i\mid C).
 \end{aligned}                                                     \tag{NRX30}
\]
首式把两个方向的相对熵相加，可加项逐一相消。次式用链式，放掉非负项。无穷和按两边缘二阶矩与 Cauchy 绝对可积。更具体地，对每个固定格 \(p^\circ\) 与其两边缘积有有界的正密度比。因交互 \(h\) 在该格有界，乘过删减后仍可取依格的上下界。正根的各奇异函数可按积分方程选有界版本，故给每个有限 \(c\) 后上述 KL 恒等成立。无穷展开在积底的等号由 NRX25 也对原联合和这些条件联合成立。

只用 \(E\operatorname{Cov}(U_i,V_i\mid C)\le1\)，按 \(y_i=0\) 或 \(x_i\) 各取较优，即得到 NRX1 的上端形式。稍强的版本来自
\[
 E\operatorname{Cov}(U_i,V_i\mid C)
 \le \tfrac14 E\operatorname{Var}(U_i+V_i\mid C)
 \le \frac1{1+4y_i}.
                                                                    \tag{NRX31}
\]
前式扣掉差的条件方差。后式在 \(y_i>0\) 时用 \(4\sqrt{y_i}C_i/(1+4y_i)\) 预测和，均方误差至多 \(4/(1+4y_i)\)。\(y_i=0\) 时用零。定义
\[
 \begin{aligned}
 F(x)&=\min_{0\le y\le x}
        \left[\tfrac12\log(1+4y)+\frac{x-y}{1+4y}\right]\\
 &=\begin{cases}
 x,&0\le x\le1/4,\\
 \tfrac12\log((1+4x)/2)+1/4,& x>1/4 .
 \end{cases}
 \end{aligned}                                                     \tag{NRX32}
\]
导数分子的符号为 \(1+8y-4x\)。取 \(y=(4x-1)_+/8\)，只有有限多项用非零 \(y\)。结论为
\[
 \boxed{\quad
 (D+\log\tau)_+(1-\epsilon_\omega/\tau)_+-e^{-1}
 \le I_{p^\circ}(G:B)\le
 \sum_i F(2d s_i)
 \le\sum_i\min\{2d s_i,\tfrac12\log(1+8d s_i)\}.
 \quad}                                                            \tag{NRX33}
\]
前两栏协同产生的小交互直接按核范数付。大根至多付对数，系数 \(1/2\)。公式未将幅度截成低秩，也不要求 \(\log V\) 有正谱。相反，给任一已知正表的分离指数 \(\sum_i x_i U_i V_i\) 与归一二阶矩，NRX28–32 都直接适用。

由 NRX4 的 TV，\(E_{p^\omega}\operatorname{TV}(\nu_+,\nu_-)\le4\epsilon\)。按 Markov 在除 \(Ce^{-c'U}\) 的公共条件外，NRX25 的单臂取法有
\[
 \epsilon_\omega\le Ce^{-c'U},\quad \tau\ge1-Ce^{-c'U},\quad
             \sum_i F(2s_i)\ge D-O(1).
                                                                    \tag{NRX34}
\]
确实 \(F(0)=0\) 且为凹增函数，由 NRX32 直接验得，故 \(F(2s_i/\tau)\le F(2s_i)/\tau\)。\(D\) 为 \(U\) 的固定多项式量级即可。单臂底只需 \(R,G,Z\) 的真边缘。若多处合用，按 \(G\) 全组对正臂全组分栏，\(h\) 为各处 \(\log V\) 之和，中心化必须在相应两组真边缘上做。给定 \(R\) 后不同位置的 \(G\) 无须独立。

### 3.3　怎样把上端用于实测或候选近似

对检验最方便的一项推论是任意 \(m\ge0\) 有
\[
 D-O(1)\ \le\ \frac12\sum_{j\le m}\log(1+8s_j)
                             +2\sum_{j>m}s_j .
                                                                    \tag{NRX35}
\]
例如前 \(o(D/\log D)\) 根都至多为 \(D\) 的固定幂，余项核范数 \(o(D)\)，便排除这条可辨子列。若最小允许 \(a\asymp U^{-1/3}\)，单处 \(D\asymp U^2\)。若固定 \(a\)，任意格距无关的有限上端在 \(U\to\infty\) 时也足够。

可不先求谱。设在 NRX25 的底上
\[
 h=h_g+h_z+\sum_{i=1}^m \lambda_i f_i(g) r_i(z)+E(g,z),\qquad
 \|f_i\|_{L^2(\mu_0)},\,\|r_i\|_{L^2(\nu_0)}\le1,\qquad \lambda_i\ge0 .
                                                                    \tag{NRX36}
\]
各因子不必正交。符号可收入任一侧。NRX28 取 \(y_i=x_i=2d\lambda_i\)。剩余交互为 \(E(G,Z)+E(G,Z')\)。设非负包络 \(|E(g,z)|\le a(g)+b(z)\)，按 NRX30 对真联合和同边缘的积各付一次，得
\[
 I_{p^\circ}(G:B)
 \le \tfrac12\sum_{i=1}^m\log(1+8d\lambda_i)
             +4 c_g E_{\mu_0} a+4 c_z E_{\nu_0} b .
                                                                    \tag{NRX37}
\]
也可只在已保留的边上要求包络，或将最后两项换成 \(2d\|\Pi_{\mu_0}E\Pi_{\nu_0}\|_1\)，\(\Pi\) 投掉常数，下标一表示核范数。后者按 NRX27–30 对中心化的余项逐根用 Cauchy。两种余项可以相加。仅有积底上的均方小量通常不足以替代两种费用，因为真联合可集中在极小积底集上。

在一张普通拼圆上也有入口。取 \(H\) 空、单段。以 \(w\) 为相对时间 \(\pm 2s\) 处完整墙对，\(b=4s\)。按 [NPU5–6、26](../physical-pulse198/README.md)，共同调平的未归一墙底 \(d\nu_{\rm w}=W_b(w)^2dw\)，真桥补内部。限制 \(s\) 使外余弧有规定正隙。由平方改权 \(\int\rho_{\rm w}^2d\nu_{\rm w}\le C_0/W^2\) 可取同一 \(0\le f\le1\)，质量 \(M=c W^2\)，使归一律 \(p_f\le C p\)（在所用窗口）。具体在 \(\rho_{\rm w}\le2C_0/W^2\) 处截，保留至少一半真质量，再乘常数调平。用 NRX13、16、20、22 作单根测试，凡在 \(p\) 下失率指数小的有界事件，同一 \(p_f\) 也指数小。

测谱时不直接替换真边缘。先按 \(p_f\) 的边缘取 \(\mu_f,\nu_{f,\pm}\)，给墙后事件改权不读圈内，仍有 NRX4 的 \(k\)。NRX4 的预测可取 \(q=\mu_f\)。因此有一份 \(f\)，对其典型公共条件，
\[
 \sum_j F(2s^{(f)}_j)\ge D-O(1),\qquad
 s^{(f)}_j=s_j\big(\Pi_{\mu_f}\log V_R\,\Pi_{(\nu_{f,+}+\nu_{f,-})/2}\big).
                                                                    \tag{NRX38}
\]
这里保留两臂边缘的平均，未声称截墙后的单臂边缘仍反射。普通墙底总量为 \(Z_{2b}^{\rm th}\)，没有预先除去该热迹。若对每个同质量 \(f\) 都有固定正比例的公共条件达不到此界，即与 CL2 矛盾。\(W^2\) 和 \(Z_{2b}^{\rm th}\) 可能并不相当。

**大根的必要性。** 在 \(n\) 点等权底令 \(l=1,\ J=1,\ V(i,j)=e^{-2(\log n)(i-j)^2}\)，两臂见到同一 \(i\) 后独立。每行和为 \(1+O(n^{-2})\)（此处暂用计数底），\(G\) 的概率距均匀比为 \(1+O(n^{-2})\)，两臂同时等于 \(G\) 的概率为 \(1-O(n^{-2})\)。信息至少 \(\log n-O(1)\)，可直接在此事件积分条件密度比。中心化后
\[
 h_c(i,j)=4(\log n)(i-E_\mu i)(j-E_\nu j),\quad
 s_1=4\log n\sqrt{\operatorname{Var}_\mu i\,\operatorname{Var}_\nu j}
                   \sim n^2\log n/3,\quad s_{j>1}=0 .
                                                                    \tag{NRX39}
\]
所以半倍对数系数可达，低秩本身不足以给上端。这里是 \(\log V\) 的秩，和 \(V\) 的秩有别。

## 四　用原作用的两端流读谱

对真实单臂边缘 \(\mu,\nu\) 在各自紧致积球上取左乘无穷小速度 \(e_\alpha U\)，三维单位虚四元数 \(e_\alpha\)。它们在有限格上有光滑正密度。取 \(h=\log V_R\)。对正半内积分中触及 \(g\) 的边 \(e\) 及触及 \(z\) 的边 \(f\)，置
\[
 \begin{aligned}
 J_{e\alpha}&=\sum_{p\ni e}\partial_{e\alpha}\Re U_p,\quad
 J_{f\gamma}=\sum_{p\ni f}\partial_{f\gamma}\Re U_p,\\
 {\cal C}_{e\alpha,f\gamma}(g,z)
 &=\partial_{e\alpha}\partial_{f\gamma}\log V_R(g,z)
   =\beta^2\operatorname{Cov}_{V_R(\cdot\mid g,z)}
                         (J_{e\alpha},J_{f\gamma}) .
 \end{aligned}                                                      \tag{NRX40}
\]
负边微分按 \((e^{t e_\alpha}U)^{-1}=U^{-1}e^{-t e_\alpha}\)。两端无共面，故直接二阶项为零。只依已钉边的场在协方差中消失。单臂两端真正的动力学量是给 \(g,z,R\) 后的通流连通响应。

在每个边缘 \(\sigma=\mu,\nu\) 上记 \(D_\sigma\) 为积球梯度，\(L_\sigma=D_\sigma^*D_\sigma\)，伴随按该边缘取。仅在零均值子空间用 \(A_\sigma=D_\sigma L_\sigma^{-1}\)。固定格上密度有正上下界，由积球 Poincaré 后作有界换权可逆，不要求这些常数跨格一致。对任一光滑 \(f\) 与零均值 \(a\) 有
\[
 \langle A_\sigma a,D_\sigma f\rangle_\sigma
        =\langle a,f\rangle_\sigma,\qquad
 \boxed{\qquad S=\Pi_\mu\log V_R\,\Pi_\nu
                  =A_\mu^*\,{\cal C}\,A_\nu .\qquad}
                                                                    \tag{NRX41}
\]
第二式把 \({\cal C}\) 按两边缘积底当积分核，先在 \(z\) 后在 \(g\) 作分部积分。稠密延拓即可。于是 NRX33–35 上端可以只验这张加权混合响应的奇异值。一个可直接用的更粗上端若有分解
\[
 {\cal C}(g,z)=\sum_j X_j(g)\otimes Y_j(z),\qquad
 \|S\|_1\le\sum_j\|A_\mu^*X_j\|_2\ \|A_\nu^*Y_j\|_2 ,
                                                                    \tag{NRX42}
\]
要求等号在相应的算子意义成立且压缩后的和绝对可和。也可拆成若干已知方向付 NRX37 的对数，余项才付 NRX42。此处 \(L_\sigma^{-1}\) 只为恢复两次微分，不把辅助冷却时间当作物理热时间。

**纯规。** 固定 \(R\) 上所有顶点的规。可独立变换 \(G\) 内和 \(Z\) 内其余顶点，未读的内部边相应换元。\(V_R\) 逐端不变。把 \(G\) 内顶点沿各条 \(x\) 线接到左端已给的顶点，\(Z\) 内顶点沿三边接到一侧已给顶点。两组树规各只需变动自己的自由顶点。按树根向外依次换元后，树坐标是积 Haar。余下的每条边在树坐标里用原顺序平移。因而
\[
 {\cal C}(g,z)[D_{\rm gauge}\xi,\cdot]
   ={\cal C}(g,z)[\cdot,D_{\rm gauge}\eta]=0,\qquad
 s_j(S)=s_j(S_{\rm tree})\quad(s_j>0).
                                                                    \tag{NRX43}
\]
第一式的规在 \(R\) 顶点为零。第二式用投影到树规后剩余坐标的 \(L^2\) 等距嵌入，边缘换成各自的像即可。这个等式对任一底成立。NRX19–22 若在各自端点先读树边，树边给定前序时正好为 Haar，后续原边按已知规转回，所有只读树的增量为零。

保持固定 \(R\) 的残余规还须区分。每个连通残段上的非树环积在基点共同限制稳定子。两只有不平行虚部的环已使稳定子为中心。在充分细的真实 \(SU(2)\) 残段上可取两只各有私有边的环，绝对连续性保证几乎必然如此。两个连通段的相对符号可能同时动 \(G,Z\)，NRX43 没有独立抹掉该符号。可另给正负两端选定的符号分组，再用 NRX33，各端一个二元变量只需至多 \(\log 2\) 的链式熵费用。对交换群，残余相对角是连续的，不可照搬二元费用。

## 五　只用正侧边界，甚至不读真实缺段

### 5.1　反射合成后的归一重叠

定义 \(\phi_z=K_z/\|K_z\|_2\)。这是一只半矩形把自己的边界反射到对面以后，给 \(R\) 的中央段密度的正平方根。对任一 NRX9 的参考 \(u\)，设 \(a_z=\langle\phi_z,u\rangle\)。有
\[
 \boxed{\qquad E_{p}\,a_Z\le Ce^{-cU}.
 \qquad}                                                           \tag{NRX44}
\]
例如 \(u=u_*\) 时，所测的只是
\[
 a_z=\frac{Z_R(z,*)}{\sqrt{Z_R(z,z)Z_R(*,*)}},\qquad
 p\{-\log a_Z<c_1 U\}\le Ce^{-c_1 U}.
                                                                    \tag{NRX45}
\]
也可把两处 \(*\) 换成事先指定的 \(z_0(R)\)，或另按给 \(R\) 的任意规则独立抽取 \(z_0\)。这里只读单臂。三只矩形的正配分中，一只取两个相同的钉边，一只只钉一侧，一只两侧自由。未知外核和中央读数都已去掉。

为证明 NRX44，令 \(\ell=D/2-U\)，\(E_z=\{g:Y_u(g,z)<e^\ell\}\)，\(b_z=\langle\phi_z{\bf1}_{E_z},u\rangle\)。好集上 \(u\le e^{-\ell}\phi_z/a_z\)，故 \(a_z\le b_z+e^{-\ell/2}\)。在反射比较律中记
\[
 J_0(z,z')=\|K_z\|_2 J(z,z')\|K_{z'}\|_2,\quad
 \gamma(z,z')=\langle\phi_z,\phi_{z'}\rangle,\quad
 \widehat p(z,z'\mid\omega)=J_0(z,z')\gamma(z,z').
                                                                    \tag{NRX46}
\]
最后的双臂联合是半正定概率核。半正定 Cauchy、\(0\le\gamma\le1\)、\(J_0\) 的 Gram 分解依次给
\[
 \begin{aligned}
  (E_{\widehat p\mid\omega} b_Z)^2
  &\le \int J_0\gamma\, b_z b_{z'}\le\int J_0 b_z b_{z'}\\
  &\le\int J_0
       \langle\phi_z{\bf1}_{E_z},\phi_{z'}{\bf1}_{E_{z'}}\rangle
    \le\widehat p\{G\in E_Z\mid\omega\}.
 \end{aligned}                                                      \tag{NRX47}
\]
第三项到第四项是对每个外向量去掉在 \(u\) 上的投影，最后一项按非负密度积分。按 NRX11 在比较律的版本、Jensen 及有界换律，得 NRX44。不能因真根很少落在 \(E_z\)，直接断言 \(\int_{E_z}\phi_z^2\) 很小。

对固定的 \(R\) 允许挑最有利的 \(u\)，取 \(u\) 为真边缘上 \(E[\phi_Z\mid R]\) 的归一化即可。由同一证明，若 \(Z_1,Z_2\) 在共同残墙下独立各按正臂边缘抽，则
\[
 E_p\frac{Z_R(Z_1,Z_2)}
          {\sqrt{Z_R(Z_1,Z_1) Z_R(Z_2,Z_2)}}
       =E_p\|E_p[\phi_Z\mid R]\|_2^2\le Ce^{-cU}.
                                                                    \tag{NRX48}
\]
该结论的对数门槛只到 \(cU\)，不把指数失率擅自代成 \(e^{-cD}\)。若把 \(u\) 选在关掉外层相互作用的参考臂，记 \(Z(\lambda,\eta)\) 为两侧分别用 \(\lambda,\eta\) 乘 NRX14 的 \(\mathcal B\) 面项后的配分，正负侧都用同一 \(z\)。令 \(B_+,B_-\) 表对应两份面价。则
\[
 -\log \frac{Z(1,0)}{\sqrt{Z(1,1)Z(0,0)}}
       =\frac12\int_0^1\!\int_0^1
          \operatorname{Cov}_{\lambda,\eta}(B_+,B_-)\,d\lambda d\eta .
                                                                    \tag{NRX49}
\]
左端按 NRX44 仍至少 \(cU\) 除指数小。这里两外探针在角上几何相近，但唯一共用的未知中央变量是 \(G\)。给 \(G\) 后两臂独立，右端是给 \(G\) 的两个面价均值的协方差。任何走未给原边传递的路径须经过 \(G\)，长度至少 \(2s-O(1/L)\)。若去掉残墙或重抽共享角边，这一说明就不成立。


## 六　三份半矩形共享边界，端点仍在真密度的常数倍以内

### 6.1　存在一对单端改权

本节用 \(k_0\ge3\) 表整数份数，固定后送物理层。这里另给一种检验，因为把 \(\log V\) 整张中心化可能昂贵。在除 \(Ce^{-cU}\) 的真实公共条件外，存在两只正的单端函数 \(\alpha,\gamma\)，使
\[
 \begin{gathered}
 dQ(g,z)=\alpha(g)\gamma(z)V_R(g,z)^{k_0}\,dg\,dz,\qquad Q(1)=1,\\
 Q^G\le 3\mu,\qquad Q^Z\le 3\nu_+,\qquad
 Q\!\left\{\log\frac{dQ}{dQ^G dQ^Z}
       <\frac{k_0-2}{2(k_0-1)}D-C_{k_0}U\right\}
         \le Ce^{-cU}.
 \end{gathered}                                                     \tag{NRX50}
\]
每份正半矩形照原作用填自己的内部，\(R,g,z\) 共用，纯边界因子可吸收入两只函数。额外权一般为整端上的函数，未声称局部。两端上界约束的是归一后的边缘。令 \(k_0=3\) 得 \(D/4-O(U)\)。该族若有统一的较小信息上端，即足以排支。NRX28–32 例如直接给上端 \(\sum_i F(3k_0s_i)\)，此处 \(s_i\) 用 \(\mu,\nu_+\) 作底。NRX50 也允许按三份内场的实际结构选其它检验，不需给所有外核估计。

**证明。** 先在比较律取同样的公共条件，\(\rho,m,T,M\) 如 NRX5。记 \(d\Lambda=\rho(g)m(z)\,dg\,dz\)，\(dP_1=M_g(z)d\Lambda\)。由 NRX6–7、条件 Markov，典型公共条件上
\[
 E_\Lambda T\le1,\qquad
 P_1\{\log T<D/2-U\ \text{或}\ \log(M/T^2)>U\}\le Ce^{-cU}.
                                                                    \tag{NRX51}
\]
置
\[
 L_*=(k_0-2)D/2-(k_0+1)U,\qquad
 K=e^{-L_*}T^{k_0}.
                                                                    \tag{NRX52}
\]
在 NRX51 的好集上 \(K/M\ge e^{2U}\)。将 \(K\) 行列各只往下缩。取 \(a,b\in(0,1]\) 满足
\[
 a(g)=\min\{1,(\textstyle\int K(g,z)b(z)m(z)\,dz)^{-1}\},\qquad
 b(z)=\min\{1,(\textstyle\int K(g,z)a(g)\rho(g)\,dg)^{-1}\}.
                                                                    \tag{NRX53}
\]
此处的 \(b\) 只为本次行列缩放，与 NRX5 的调边缘解区分。存在性可从 \(a=1\) 开始，先算右式再左式，所得 \(a\) 单调下降、\(b\) 单调上升。有限格上有界正 \(K\) 给正下界，支配收敛给不动点。设 \(\xi=abK,\ dQ_0=\xi\,d\Lambda\)。边缘各不超过 \(\rho,m\)。只要 \(a<1\) 的行就收足该行的质量，\(b<1\) 的列同理。两者均为一的集合在 \(P_1\) 下至多有 NRX51 的低率加 \(e^{-2U}Q_0(1)\)。于是
\[
 2Q_0(1)\ge \rho\{a<1\}+m\{b<1\}\ge1-Ce^{-cU}.
                                                                    \tag{NRX54}
\]
这里用的是各自的边缘，未假设两个条件独立。另一方面 \(\int T\,d\Lambda\le1\)，故
\[
 Q_0\{\log T>\log\xi+U\}\le e^{-U},\qquad
 \log\xi\ge (L_*-k_0U)/(k_0-1)
                      \quad\text{在其余处}.
                                                                    \tag{NRX55}
\]
后一式从 \(\xi\le e^{-L_*}T^{k_0}\) 解出。先留两端质量，再用首式去掉可能的低信息根。

**恢复真边缘。** 再按公共条件的 TV 比较移走指数小的条件，保证 \(\rho,m\) 距实际 \(\mu,\nu_+\) 的 TV 均指数小。以
\[
 f=\min(1,d\mu/d\rho),\qquad h_0=\min(1,d\nu_+/dm),\qquad
 dQ_1=fh_0 dQ_0,\qquad Q=Q_1/Q_1(1)
                                                                    \tag{NRX56}
\]
收窄即可。两次合计损失不超过两份边缘 TV，故 \(Q_1(1)\ge(1-Ce^{-cU})/2\)。相对于 \(\mu\nu_+\)，新未归一密度是 \(\xi\min(1,d\rho/d\mu)\min(1,dm/d\nu_+)\)。两个缩因子在 \(Q_1\) 下各低于 \(e^{-U}\) 的质量至多 \(e^{-U}\)，因为 \(Q_1\) 的两边缘也受 \(\rho,m\) 控。最后对 \(Q\) 自身两边缘的比至少是该未归一密度乘 \(Q_1(1)\)。式 NRX55 给 NRX50。所有对数损失都在概率事件上付，未对微小 TV 例外乘裸格场的振幅。\(T^{k_0}\) 与 \(V^{k_0}\) 只差两个单端因子。若各边缘严格正，这些改权可取正。常数三也可换成任意预定的 \(2+\eta\)。

### 6.2　为什么一、两份不够，以及系数的反查

只检验正半定外核与原概率论假设能给多少。取任意固定整数 \(k_0\ge1\)，记
\[
 c_*=\begin{cases}0,&k_0\le2,\\ (k_0-2)/(2k_0-2),&k_0\ge3.\end{cases}
 \quad D_0=\log n,\quad u=\sqrt{D_0},\quad
               \log q=c_*D_0+8u+o(1).
                                                                    \tag{NRX57}
\]
取递增的素数 \(q\)，解最后一式的实根后取 \(n\) 到最近整数。行 \(g=(i,j)\)、列 \(z=(h,k)\) 各在 \([n]\times\mathbb F_q^2\) 上等权。定义
\[
 \begin{aligned}
 A_{jk}&={\bf1}_{\,j_2=k_2+j_1k_1},\qquad b=q e^{-u},\\
 V(g,z)&=\sqrt n\,{\bf1}_{i=h}+b A_{jk}+e^{-u},\\
 J(z,z')&=n{\bf1}_{h=h'}+e^{-u},\qquad l=1 .
 \end{aligned}                                                      \tag{NRX58}
\]
按 NRX4 末式归一。外核是非负秩一核的和，所有原权严格正。每行每列 \(A\) 都有 \(q\) 个一。给 \(h\) 平均 \(k\) 后 \(V\) 是 \(\sqrt n\,{\bf1}_{i=h}+2e^{-u}\)，两端边缘各严格均匀。\(J\) 的第一项让 \(h=h'\)，双臂都取 \(V\) 的第一项、外核也取第一项的未归一质量为一，总量为
\[
 1+4e^{-u}/\sqrt n+4e^{-2u}
             +e^{-u}(1/\sqrt n+2e^{-u})^2 .
                                                                    \tag{NRX59}
\]
所以除 \(O(e^{-u})\) 的概率，有 \(h=h'=i,\ k\ne k'\)。不同两条线交点至多一个，因此 \(\int V(g,z)V(g,z')dg=1+O(e^{-u})\) 在该事件上成立。真条件密度至少 \(n/(1+O(e^{-u}))\)。故 NRX4 的共同预测版对 \(D=D_0-2u\) 成立，任一预测只需用均匀 \(g\) 处一次上尾。

现在允许任意端点缩放，使 \(Q=\alpha(g)\gamma(z)V^{k_0}\) 为归一表，两个边缘各至多为均匀底的固定 \(C\) 倍。令 \(\eta=e^{-u}\)，从两侧各取最大的 \(\eta\) 质量缩因子，门槛为 \(\alpha_*,\gamma_*\)，可分割平票原子。按 \(i,h\) 平均这两个集合的指示函数得 \(j,k\) 上两个 \([0,1]\) 函数，各均值 \(\eta\)。\(A/q\) 在常数正交补上的算子范数至多 \(q^{-1/2}\)。确实 \(A A^\top\) 的对角为 \(q\)，同第一坐标但不同点为零，不同第一坐标为一。所以两组高集合与 \(A=1\) 的积底交质量至少
\[
 (\eta^2-\eta/\sqrt q)/q\ge\eta^2/(2q),\qquad
                     \alpha_*\gamma_*\le 2q/(\eta^2 b^{k_0}).
                                                                    \tag{NRX60}
\]
后式只用 \(Q\) 的总量。去掉两侧高集合在 \(Q\) 下共损失至多 \(2C\eta\)。在其余格上，利用 \((a+b)^{k_0}\le 2^{k_0-1}(a^{k_0}+b^{k_0})\)，由 \(\sqrt n\) 一项能承担的密度上端的总积分至多
\[
 C_{k_0}\frac{q n^{k_0/2-1}}{\eta^2 b^{k_0}}
           \le C_{k_0}e^{-u},\qquad
 Q\!\left\{\log\frac{dQ}{dQ^GdQ^Z}
                 > c_* D_0+O_{k_0}(u)\right\}\le C' e^{-u}.
                                                                    \tag{NRX61}
\]
具体地，另一项处处至多 \(C_{k_0}q/\eta^2\)。总密度若超过其两倍，至多按第一项上端的两倍积分。再从均匀积底换成自身边缘，任一边缘相对于均匀底小于 \(e^{-u}\) 时在自身下质量至多 \(e^{-u}\)。第一式的指数为 \((k_0/2-1)D_0-(k_0-1)\log q+(k_0+2)u\)，代 NRX57 即得。这个例子排除一、两份的固定正系数，且给出全部 \(k_0\ge3\) 的相同最优系数。若不约束两端边缘，小而特殊的子矩阵可回避此反例。未沿 NRX58 制造物理号或指定 Wilson 历史。


## 七　原单面的一个无条件有限格上端

先给对实际四维 \(SU(2)\) 有效的粗估计，并明确在哪一段裸耦合有用。只在正半矩形的自由内边上做条件热浴。两个边若同面就邻接，允许路径的内点只为未钉边。令 \(d_0\) 是从 \(G\) 至 \(Z\) 的最短邻接步数，\(d_0\ge sL-O(1)\)。设 \(q_b=18\tanh\beta\)。对所有 \(R,g,\tilde g,z,\tilde z\)，在 \(d_0\ge2\) 时
\[
 \boxed{\quad
 \left|\log\frac{V_R(g,z)V_R(\tilde g,\tilde z)}
                   {V_R(g,\tilde z)V_R(\tilde g,z)}\right|
 \ \le\ 36\pi\beta |G|\min(1,q_b^{\,d_0-1}) .
 \quad}                                                            \tag{NRX62}
\]
给其它全部边时，改变一个相邻边，至多改一张面。未归一对数密度差的振幅至多 \(4\beta\)。若归一比在 \([a,b]\)，均值一，弦线界给
\[
 {\rm TV}\le\frac{(1-a)(b-1)}{b-a}
 \le\frac{\sqrt b-\sqrt a}{\sqrt b+\sqrt a}\le\tanh\beta .
                                                                    \tag{NRX63}
\]
相同比值直接取零。中式等价于 \((1-\sqrt{ab})^2\ge0\)，末式用 \(b/a\le e^{4\beta}\)。多边改变依次替换。每边至多六面，每面有其它三边，故最大行和 \(q_b\)。

固定 \(R,g\)，在 \(z,\tilde z\) 的两份正半内场上做同步等概率抽边，用该边条件密度的最大耦合更新。存在平稳耦合，可从两个真边缘的积开始取 Cesàro 弱极限。更新的公共部分是两个紧群密度的较小者，余部分是两个差的积除以 TV。当 TV 趋零时余质量也趋零，故对连续函数的作用连续。记 \(d_i\) 为平稳耦合上内边 \(i\) 不等的概率，对外钉边取实际不等指示。由平稳性
\[
 d_i\le \min\Big\{1,\sum_{j\sim i}(\tanh\beta)d_j\Big\},\qquad
 |\partial_{e,\xi}h(g,z)-\partial_{e,\xi}h(g,\tilde z)|
 \le 2\beta\sum_{p\ni e}\sum_{i\in p\setminus\{e\}} d_i .
                                                                    \tag{NRX64}
\]
\(e\in G,\ |\xi|=1\)。末式用每张面的一次导数绝对值至多一，在该面其它边全部相同处导数相等。靠 \(G\) 的内边至少还隔 \(d_0-1\) 步才能触到 \(Z\)，故第一式展开这许多层即可，不必再乘几何和。沿 \(G\) 各原边的最短球弧从 \(g\) 到 \(\tilde g\)，每根至多 \(\pi\)，得 NRX62。若另有更好的内场耦合，末式仍直接可用，无须用逐边不等指示时还可按弦距逐边替换导数。

例如 \(18\tanh\beta\le1-\delta_0\)，\(\delta_0>0\) 固定，则右端在 NRX3 的加细次序下趋零。这里 \(U=O(\log L)\)，\(d_0\gtrsim L/U^{1/3}\)，\(|G|\le C L^3\)。这是真单面权有用的强耦合上端，不覆盖原历史的弱耦合尾。后者若只用 NRX62 就付了裸边数。

## 八　自由 Maxwell 的同形混合谱

本节单独核算 NRX26–35 的量在一个四维无质量高频模型中的大小。用实非紧一形式和高斯作用，先取一色。保留全部法向联络。对时间 \(0,\ldots,H\)，空间 \(0,\ldots,N\) 的开矩形，\(H=sL+O(1)\)，\(2H-O(1)\le N\le12H+O(1)\)，另两方向是长度 \(L\) 的周期格。\(G,R,Z\) 按 NRX3 的切向边几何，底部 \(G\) 到左右端至少 \(H-O(1)\) 格。取
\[
 S_{\rm M}=\tfrac{\beta}{2}\sum_p |(d_1 A)_p|^2,\qquad
 h_{\rm M}=\log V_{\rm M},\qquad
 \partial_g\partial_z h_{\rm M}=\beta K .
                                                                    \tag{NRX65}
\]
\(d_1\) 为按有向边顺序的面差，\(d_0\) 在本节指顶点差。对任意切向两端数据先钉全部边界，内场除去在边界顶点为零的内规。\(K\) 与边界值无关。若两个独立参考底的原切向边协方差分别满足
\[
 \|\Sigma_G\|_{\rm op},\ \|\Sigma_Z\|_{\rm op}\le C L/\beta ,
 \qquad
 \boxed{\quad
 \|K\|_1\le C H^{-1}(L/H)^2,\qquad
 \sum_i s_i\le C (L/H)^3 .
 \quad}                                                            \tag{NRX66}
\]
这里 \(\|K\|_1\) 是矩阵核范数，\(s_i\) 为 \(h_{\rm M}\) 按 NRX26 中心化的谱。仅需二阶矩，不要求配分归一数有格距一致上、下端。物理高频测试通过的含义是该谱上端在固定比例几何内不因加细而发散。以下给出推导和可用边缘。

### 8.1　相对边界的一形式

\(I\) 是 \(t,x\) 两坐标均严格在内的顶点，\(F\) 是非边界切向的边。内场上加 \(\frac{\beta}{2}\|d_0^* A|_I\|^2\)。所有触 \(I\) 的边均在 \(F\) 内。沿内规 \(A\mapsto A+d_0 f,\ f|_{\partial}=0\)，新增量中的散度可按正定 Dirichlet 标量 Laplace 阵作平移。因此加项后沿每条轨道的积分仅给一个与边界数据无关的正数。对数混合项保持不变。记
\[
 \begin{aligned}
 M&=(d_1^*d_1)_{FF}+(d_0)_{F I}(d_0)_{F I}^*,\\
 B_G&=(d_1^*d_1)_{F G},\qquad B_Z=(d_1^*d_1)_{F Z},\qquad
 K=B_G^*M^{-1}B_Z .
 \end{aligned}                                                      \tag{NRX67}
\]
没有 \(G,Z\) 的同面直接项，正号来自对负作用做高斯积分。只反转切向键的取向时两边至多相差正交行列变换。

横向按两个整数频率 \(n_1,n_2\) 作酉 Fourier 变换。记 \(m^2=4\sum_{\ell=1}^2\sin^2(\pi n_\ell/L)\)。令 \(D_b\) 为区间 \(0,\ldots,b\) 上内顶点的 Dirichlet 二差，\(N_b\) 为 \(b\) 个边中点上的 Neumann 二差，端点对角一，内点对角二，邻项负一。用 \(\boxplus\) 表 Kronecker 和。每一频率上
\[
 \begin{array}{ll}
  M_t=N_H\boxplus D_N+m^2, &M_x=D_H\boxplus N_N+m^2,\\
  M_y=D_H\boxplus D_N+m^2, &M_{z_{\rm ax}}=D_H\boxplus D_N+m^2 .
 \end{array}                                                       \tag{NRX68}
\]
这是逐项消去不同方向的面差交项。比如 \(t\) 分量在两个端面的法向边仍是内变量，故沿 \(t\) 方向是边中点 Neumann 阵，沿 \(x\) 方向去掉两侧切向边后是 Dirichlet 阵。相同的交叉项在两内边相接的顶点处由散度正好相消。在边界上两根自由边若方向不同就不能同在一个边界顶点法向。每个分量至少有一个严格 Dirichlet 方向，零横频同样可逆。

底部一个切向分量 \(j\ne t\) 在 \(B_G\) 中只碰内侧一层的同分量和端层法向 \(t\) 分量的 \(j\) 向差。这由面差 \(A_j(1)-A_j(0)-\partial_j A_t(0)\) 读出。顶部同理。侧壁交换 \(t,x\)。在角点缺少的内场分量作零延拓，任何相邻外切向项在 \(B_G,B_Z\) 中均不保留。特别是上下端面与侧壁相遇处的横向边不会多出第三类内场项。

### 8.2　各分量的核范数

一维中令 \(\theta\ge0,\ 2\cosh\theta=2+\lambda^2\)。Dirichlet 的端点到内顶点 Green 列与 Neumann 的端点到边中点列为
\[
 \begin{aligned}
 r_b(x)&=[(D_b+\lambda^2)^{-1}]_{x,1}
     =\sinh((b-x)\theta)/\sinh(b\theta),\quad 1\le x<b,\\
 w_b(i)&=[(N_b+\lambda^2)^{-1}]_{i,0}
     =\frac{\cosh((b-i-1/2)\theta)}
               {2\sinh(\theta/2)\sinh(b\theta)},\quad 0\le i<b .
 \end{aligned}                                                      \tag{NRX69}
\]
后式只在 \(\lambda>0\) 时用。第一式在零处取 \((b-x)/b\)。代入内点递推和端行即可核算。下文 \(b\asymp H\)、\(\lambda\) 一致有界，所以 \(\theta\asymp\lambda\)。当 \(x,i\ge cH\) 时
\[
 \begin{aligned}
 |r_b(x)|&\le C e^{-c'H\lambda},\\
 |r_b(x+1)-r_b(x)|+\lambda |r_b(x)|
          &\le C(H^{-1}+\lambda)e^{-c'H\lambda},\\
 |w_b(i)|&\le C\lambda^{-1}e^{-c'H\lambda}\qquad(H\lambda\ge c_0>0).
 \end{aligned}                                                      \tag{NRX70}
\]
前两式在 \(H\lambda\le1\) 用双曲函数在有界区间的线性界，其余按指数拆开。\(r_b(b)=0\)。对给定正横频或零横频，沿另一方向用正弦或余弦基，记
\[
 \lambda_j^2=m^2+4\sin^2(\pi j/(2b)),\quad
 \psi_j(x)=\sqrt{2/b}\sin(\pi j x/b),\quad
 \chi_j(i)=c_j\cos(\pi j(i+1/2)/b).
                                                                    \tag{NRX71}
\]
\(D_b\) 取 \(1\le j<b\)，\(N_b\) 取 \(0\le j<b\)，常数 \(c_0=b^{-1/2},\ c_{j>0}=(2/b)^{1/2}\)。\(\lambda_j\asymp m+j/H\)。端点 \(|\psi_j(1)|\le Cj H^{-3/2}\)，\(|\chi_j(0)|\le C H^{-1/2}\)。

**从顶边传到底边。** 对 \(y,z_{\rm ax},x\) 三个分量，在 \(x\) 方向展开，时间 Dirichlet 的穿越系数为 \(r_H(H-1)=\sinh\theta/\sinh(H\theta)\)。其绝对值至多 \(C(H^{-1}+\lambda_j)e^{-cH\lambda_j}\)。两端切向读取中的坐标限制范数均不超过一。对 \(t\) 分量在 \(x\) 方向用 Dirichlet 正弦，时间系数为 \(w_H(H-1)\)。上下端各带一个切向梯度，作用在该 \(x\) 模上范数至多 \(\lambda_j\)，由 \(\|\partial_x\psi_j\|^2=4\sin^2(\pi j/(2N))\) 及两横向差平方和可见。这里 \(j\ge1\)。所以这一秩一项的核范数也至多
\[
 C\lambda_j^2 |w_H(H-1)|
    \le C\lambda_j e^{-cH\lambda_j}.
                                                                    \tag{NRX72}
\]

**从侧壁传到底边。** 左右相同，沿 \(t\) 展开。在横向 \(y,z_{\rm ax}\) 分量上有从 \(x=1\) 至 \(G\) 的 \(r_N(x)\)，故每个时间模的秩一项至多
\[
 C |\psi_j(1)|\sqrt H\, e^{-cH\lambda_j}
       \le C(j/H)e^{-cH\lambda_j}.
                                                                    \tag{NRX73}
\]
在 \(x\) 分量上用 \(w_N(i)\) 替换 \(r_N(x)\)，侧壁的法向项因此多一份沿 \(t,y,z_{\rm ax}\) 的切向梯度，范数至多 \(\lambda_j\)。\(j\ge1\)，恰抵消 \(1/\lambda_j\)，仍得 NRX73。最后在 \(t\) 分量上沿时间用 \(\chi_j\)，从侧壁到内层用 \(r_N\)，底部带 \(x,y,z_{\rm ax}\) 的切向梯度。按 NRX70，每模至多
\[
 C |\chi_j(0)|\sqrt H\,(H^{-1}+\lambda_j)e^{-cH\lambda_j}
       \le C(H^{-1}+\lambda_j)e^{-cH\lambda_j}.
                                                                    \tag{NRX74}
\]
这项包含 \(j=m=0\)，所余为 \(C/H\)。到这里所有法向项都已计算。只按三个或四个独立标量乘系数会遗漏 NRX72 和 NRX74。

把每个频率的各秩一项核范数相加。由 \(\lambda_j\asymp m+j/H\)，各方向的和都至多 \(C H^{-1} e^{-c'Hm}\)。再用 \(\sin(\pi u)\ge2u\ (0\le u\le1/2)\) 把两个整数频率各作几何和。中心化的双线性核与两协方差夹 \(K\) 有相同非零奇异值，故
\[
 \begin{gathered}
 \sum_{n_1,n_2} e^{-c'Hm}\le C(L/H)^2,\qquad
 \sum_i s_i=\beta\,\|\Sigma_G^{1/2} K\Sigma_Z^{1/2}\|_1
                    \le C L\|K\|_1\le C(L/H)^3 .
 \end{gathered}                                                     \tag{NRX75}
\]
协方差夹逼由线性函数子空间的极分解得到，底不需满秩。可同时保留三种独立色，只多固定因子。最小 \(a\) 处为 \(O(U)\)，固定 \(a>0\) 时为 \(O_a(1)\)。这个对照没有用截掉绝大多数高频取得有限值。

### 8.3　明确给出一组可用的高频边缘

在四维边长 \(L\) 的周期盒上取去掉谐和分量的实非紧 Maxwell 高斯，选全局共闭代表。在共闭方向，所有分量的总格差平方和恰为面差平方和，因为周期分部积分后有
\[
 \sum_{e,\alpha}|\partial_\alpha A_e|^2
     =\|d_1 A\|^2+\|d_0^* A\|^2,\qquad
 \sum_e|A_e|^2\le C L^2\sum_{e,\alpha}|\partial_\alpha A_e|^2 .
                                                                    \tag{NRX76}
\]
次式按非零整数频率。沿任一周期格线，把一处值与整线各处相比，望远镜后作 Cauchy，得 \(|f(0)|^2\le(2/L)\sum |f|^2+2L\sum |\partial f|^2\)。对各切向面上一切原边求和，每一面每个方向只用一次。于是
\[
 \|A_G\|^2+\|A_Z\|^2\le C L\|d_1 A\|^2 .
                                                                    \tag{NRX77}
\]
高斯协方差是 \(\beta\) 倍能量矩阵的逆，故 NRX66 的两个算子界成立。对这份全局代表的 \(R\) 作线性条件时协方差只减小。无需让 \(G,Z\) 同时独立于 \(R\)。投掉 NRX43 的线性化纯规方向也只作正交压缩。

此处只在指定边缘上核算 NRX26 的混合谱。全局共闭代表本身有非局部约束，不把它的条件联合当成 NRX4 的正表。非紧的相对常数规、谐和模式、紧致的电磁通量与全局角若要恢复，须另算。它们不由 NRX77 支配。尤其在 Abelian 情形不能独立转动 \(G\) 两端同时保持同一份 \(R,Z\)。本节不把比较模型的高频结论扩展成原 \(SU(2)\) 的全场上端。


## 九　给主控的中间层谱上端和一次双边补足

核对[PA4–11、19–27、29–33](../physical-pairing199/README.md)。PA6 以**原律**的 \(g\) 边缘取 \(v_g\) 算术平均，故对每个 \(z\) 的错配均值恰为一。PA7 是对单位 \(J\) 半范数取凸组合。PA9 的低事件在两侧同发用同一 \(J\) 的正半定性。这里无需把算术平均替换为 NRX5 的调平解。反过来，NRX6 的第二矩不能未经证明改用 PA6 的算术平均。PA20 给端点后先约掉原积分和 \(M\)，再积 \(Q\) 得 \(b(z)\)，最后按原目标边缘积分，因而均值一对中间 \(m\) 的选择成立。PA30 第二行的 \(L_2(w_j,y_j)\) 由改过的行权和对角分母先消去，旧权不满足同一公式。

### 9.1　任一中间开层的谱

有一条更一般的物理谱上端。这里**不假定**两端的联合由 \(M\) 和两个单端因子生成。令 \(P\) 为任一给定公共条件后的两栏真联合，边缘 \(\mu,\nu\)。以 \(M(x,y)>0\) 表一张中间核，\(h=\log M\)，其中心化谱按 NRX26 在 \(\mu\otimes\nu\) 上取。任一单端缩放
\[
 T(x,y)=a(x)M(x,y)b(y),\qquad
                \int T(x,y)d\mu(x)=1\quad(\nu\text{ 几乎处处})
                                                                    \tag{NRX78}
\]
都满足以下上端。令 \(E=\{\log T\ge d_1\},\ \delta_1=P(E)>0\)，则
\[
 \boxed{\qquad
       d_1+\log\delta_1\le\sum_i F_1(s_i/\delta_1),\qquad
       \delta_1(d_1+\log\delta_1)\le\sum_i F_1(s_i).
 \qquad}                                                           \tag{NRX79}
\]
函数 \(F_1\) 见 NRX83。这里的 \(T\) 在每个固定格可取严格正连续。一般只需分离的对数在所用边缘可积。文内应用均在有限格的连续正核与有限矩阵上。

证明时令 \(P_1=P(\cdot\mid E)\)，边缘 \(\mu_1,\nu_1\)。任取与 \(P_1\) 同两边缘的耦合 \(\Gamma\)，用 \(T\mu\nu_1\) 作概率参考，由相对熵非负，
\[
 \begin{aligned}
 d_1\le E_{P_1}\log T
  &\le E_{P_1}h-E_\Gamma h+
       D_{\rm KL}(\Gamma\Vert \mu\nu_1)\\
  &\le E_{P_1}h-E_\Gamma h+ I_\Gamma(X:Y)+\log(1/\delta_1).
 \end{aligned}                                                     \tag{NRX80}
\]
只因 \(\mu_1\le\mu/\delta_1\) 付一次损失。若只知 \(E_{\mu\nu}T\le1\)，末项可付两次。这个式子也可直接用来估任意 \(E_P\log T\)，省去条件事件和对数损失。尤其是 \(P\) 离散集中在对角的情形也适用。

接着在 \(P_1\) 下令 \(U_i=\sqrt{\delta_1}u_i(X),V_i=\sqrt{\delta_1}v_i(Y)\)，二阶矩各至多一。\(x_i=s_i/\delta_1\)。取 NRX28 的高斯读数。令 \(\Gamma\) 为抽 \(C\) 后按 \(P_1\) 的两张条件边缘独立生成的联合。则
\[
 \begin{aligned}
 E_{P_1}h-E_\Gamma h&=\sum_i x_i E\operatorname{Cov}_{P_1}(U_i,V_i\mid C),\\
 I_\Gamma(X:Y)&\le I_{P_1}(X,Y:C).
 \end{aligned}                                                     \tag{NRX81}
\]
这里即使联合集中在积底的零集，NRX81 的积分仍成立。任一边缘受原边缘常数倍支配的联合，对有限分离和的积分按 Cauchy 受同一常数乘核范数控制。NRX26 的有界 Fourier 分解既一致收敛也在核范数下收敛，故积分等于此连续泛函对奇异展开的值。这里没有 NRX29 的高斯抵消项，第一行的系数仍是完整的 \(x_i\)。

对 \(P_1\) 的两边缘，在 \(M\) 上用 PA11 作双边调整，记所得概率 \(Q_*\)，相对 \(\mu_1\nu_1\) 的密度为 \(L_*=a_* M b_*\)。任意 \(P_1\) 与 \(Q_*\) 共享两边缘，所以
\[
 E_{P_1}h-E_{Q_*}h+ I_{Q_*}(X:Y)=E_{P_1}\log L_* .
                                                                    \tag{NRX82}
\]
将左端的 \(Q_*\) 换成任一同边缘 \(\Gamma\)，左端恰多 \(D_{\rm KL}(\Gamma\Vert Q_*)\)，故 NRX81 构造的耦合也给 NRX82 的上端。NRX30 在 \(Q_*\) 下给 \(I_{Q_*}\) 的上端，单独用它不能删掉前面的差。NRX81 直接控制两项的和，代价是使用以下稍宽的函数
\[
 \begin{aligned}
 F_1(x)&=\min_{y\ge0}\big[\tfrac12\log(1+4y)+x/(1+4y)\big]\\
 &=\begin{cases}
    x,&0\le x\le1/2,\\
    (1+\log(2x))/2,& x>1/2 .
   \end{cases}
 \end{aligned}                                                     \tag{NRX83}
\]
在 NRX81 用 NRX31、28 后逐项取 \(y_i=(2x_i-1)_+/4\)，再用 \(F_1\) 的凹性即得 NRX79。\(F\) 的稍小常数需要 NRX30 的真指数相互作用，不能在中间段上无条件代用。

因此 PA19 取 \(m\) 为真 \(x\) 边缘，PA21 在典型公共条件下直接给
\[
 \sum_i F_1\!\left(s_i(\Pi_\mu \log M\,\Pi_\nu)\right)
                      \ge D/2-O(U).
                                                                    \tag{NRX84}
\]
同样可用在 PA26 的几何，候选核只含两截面之间的原面。两端中间变量若是多条切向原边，内场混合流可按 NRX40–43 计算。对 \(M\) 的检验不需要重新构造 PA19 那两只未知单端因子。证明 NRX84 时用的是各公共条件下的 \(E\)，整根换律只在 PA21 的输入处发生。


### 9.2　同一批行的全部已揭层

还可完全改为主控 PA27 的原场实得矩阵。在该式给出的同一份行集 \(I\) 上，任选非空 \(I'\subset I\)，\(n=|I'|\)。对任一经历过的分割 \(\mathcal P\)，每段 \(J\in\mathcal P\) 取矩阵
\[
 S^J=\frac1n P_n\,[\log M_J(x_i,y_j)]_{i,j\in I'}\,P_n,\qquad
                    P_n=I_n-\mathbf1\mathbf1^\top/n .
                                                                    \tag{NRX85}
\]
只有**逐元**对数和普通实奇异值。乘 \(1/n\) 因两底均为均匀概率。无需知道 PA27 用过的正权。其结论推出
\[
 \boxed{\qquad
   \sum_{J\in\mathcal P}
      \left(\log n-\sum_i F_1(s_i(S^J))\right)_+\le e^{-U/3}.
 \qquad}                                                           \tag{NRX86}
\]
证明时在 \(I'\) 上取 \(P(i,j)={\bf1}_{i=j}/n\)。用 PA27 的列归一
\[
 T^J_{ij}=\frac{n C^J_{ij}}{\sum_{k\in I'}C^J_{kj}},\qquad
 E_P\log T^J
    \ge\log n-\frac1n\sum_{k,j\in I',\,k\ne j}C^J_{kj}.
                                                                    \tag{NRX87}
\]
\(T^J\) 和 \(M_J\) 仅差行列因子。NRX80–83 对 \(E_P\log T^J\) 直接给 \(\sum_i F_1(s_i(S^J))\) 上端。按 PA27 对所有段合并即证。可以把 \(I'\) 选在看完原场以后，也不要求先估分割层数。有限矩阵若有一份误差上端，例如各段算出的对数相差逐端可加函数及 \(E^J\)，则 NRX80–81 仍可把每段的右端误差增加 \(2\|E^J\|_\infty\)。在 PA27 只有部分行可保留时，不能擅自把 \(I'\) 换成包括被删行的全表。

### 9.3　保两边缘只多一项，直接调平则可失守

PA11 的告诫确有必要。先给一个正面办法。对 NRX78 设
\[
 r(x)=\int T(x,y)d\nu(y),\quad c(x)=1/\max(1,r(x)),\qquad
 A(x)=1-c(x)r(x),\quad B(y)=1-\int c(x)T(x,y)d\mu(x).
                                                                    \tag{NRX88}
\]
两份差皆非负且同质量 \(s_0=\int A\,d\mu=\int B\,d\nu\)。只多一个非负秩一项即可取得两边缘都准且保住原高分的密度
\[
 L^\dagger(x,y)=c(x)T(x,y)+A(x)B(y)/s_0,\qquad
 P\{\log L^\dagger<d_1-u\}\le P\{\log T<d_1\}+e^{-u}.
                                                                    \tag{NRX89}
\]
若 \(s_0=0\) 省末项。只用 \(\int r\,d\mu=1\) 和真行边缘。按 \(c\) 只缩行已经在不超两边缘的逐行缩小中保留了最多质量。NRX89 的成功概率按实际 \(P\) 读，不保证 \(L^\dagger d\mu d\nu\) 自己在高分区有相同质量。这也是它与 NRX50 的区别。

下面给一个严格正半定外核的有限正表序列，说明若只许两端乘法调整且要求**精确保留两张真边缘**，高分甚至可在实际 \(P\) 下变为大负值。用均匀计数概率底。令
\[
 u\longrightarrow\infty,\qquad D_0=u^2,\qquad
 m=\lceil e^u\rceil+2,\quad N=\lceil e^{D_0}\rceil,\quad
 n=N^{6m},\quad \eta=e^{-u}.
                                                                    \tag{NRX90}
\]
\(G,Z\) 均为 \(m\) 层，每层 \(n\) 个字母。层号 \(0,\ldots,m-1\)。先给有零元的非负表。用 \(A,B\) 表两个从列到行的双随机转移矩阵，每个原字母一列，列和与行和均为一。

* \(A\) 交换第零层和末层，固定其余层。从第零层出发，层内同名位置确定地送达末层。其它起始层把 \(n\) 个字母等分为 \(N\) 组，只在目标层同名组中均匀分布。
* \(B\) 向上移一层，末层回零。自末层出发和 \(A\) 完全相同。其它起始层在目标层全部 \(n\) 个字母中均匀分布。

设
\[
 P_0=(1-\eta)A+\eta B,\qquad
 V(g,z)=\sqrt{(P_0)_{gz}},\quad
 J(z,z')=mn{\bf1}_{z=z'},\quad l=1 .
                                                                    \tag{NRX91}
\]
按 NRX4 归一后两臂相同，\(Z\) 均匀，给 \(Z=z\) 后的 \(G\) 条件概率正是 \(P_0(\cdot,z)\)，\(G\) 亦均匀。来自 \(A\) 的配对相对于均匀 \(G\) 的密度至少 \((1-\eta)mN\)，故任一共同预测在 \(D_0\) 门槛的失率至多 \(\eta+1/[(1-\eta)m]\)。PA6 的 \(T\) 就是沿每列将 \(\sqrt{P_0}\) 归一为对均匀底的密度。它在普通层 \(1,\ldots,m-2\) 来自 \(A\) 的真配对上等于
\[
 T=\frac{mN\,\sqrt{(1-\eta)/N}}
                  {\sqrt{(1-\eta)/N}+\sqrt\eta}
              \ge e^{D_0/2-O(u)}.
                                                                    \tag{NRX92}
\]
这组配对质量至少 \(1-2/m-\eta\)。

同一个 \(V\) 作 PA11 的保两边缘调平。每个层块的非零行和与列和恒相同。第零层至倒数第二层中，\(A\) 块与 \(B\) 块的列和之比分别为 \(\sqrt{(1-\eta)/(\eta n)}\) 和 \(m-2\) 份 \(\sqrt{(1-\eta)/(\eta N)}\)。这 \(m-1\) 个起始层的两种层置换之差组成一个交替圈。调整后每列沿 \(A\) 走的概率必须在圈上为同一个 \(r\)，并有
\[
 \frac r{1-r}
 =\sqrt{\frac{1-\eta}{\eta}}\,
    (n N^{m-2})^{-1/[2(m-1)]}.
                                                                    \tag{NRX93}
\]
确实先只在各层用常数行乘数。令每列的两块和之比调成 \(r/(1-r)\)，沿圈递推正行乘数，绕回的相容条件恰为 NRX93。再逐列归一，行和也为一，末层独立归一。每个块内未改变形状。双边调平的唯一表也可由 PA11 的两方向 KL 和直接验证。在 NRX92 的同一组配对上，所得调整密度满足
\[
                  \log L_*=\log(mN r)\le-2D_0+O(u).
                                                                    \tag{NRX94}
\]
第零层的一次极大行分离足以影响所有普通层。

**严格正版本。** 在每个固定大小的表中给 \(V,J\) 的每个元各加 \(\varepsilon>0\) 后再按 NRX4 归一，外核仍半正定。实际联合、边缘和 PA6 在固定表上趋回原值。PA11 的目标边缘随之移动，不能只令原乘数保持不变。说明调整表的连续性。在有限概率矩阵中它是给两边缘后使
\[
       \sum_{g,z} Q_{gz}\log V_{gz}
                   -\sum_{g,z} Q_{gz}\log Q_{gz}
                                                                    \tag{NRX95}
\]
最大的表，因为与极大值的差为相对熵。零元极限限于 \(V>0\) 的支撑，已有 NRX93 的严格支撑内调整解，最优表唯一。新边缘各差 \(O(\varepsilon)\)，常数可依有限表。可把旧解整体乘 \(1-C\varepsilon\) 后以两侧剩余质量的积补全，新可行解的目标损失趋零，补在旧零格只付 \(O(\varepsilon|\log\varepsilon|)\)。故任一极限点的质量都在旧支撑上，目标上极限不超过该点的旧目标，必须为旧解。逐表取 \(\varepsilon\) 足小，NRX92、94 及真概率精度按常数余量保持。共同预测可继续通过真实均匀参考附近的边缘和一次负尾估计，门槛扣一即可。这里没有给交替圈构造四维 \(SU(2)\) 物理实现。结论仅说明即使同时保留 CL34 的共同正半定外核，也不能把 PA6 或 PA19 的高分无损改成 PA11 的高分。


## 十　中间层只共用它自己的两段底墙

这一步与 PA25–26 的几何相接。可以用 PA18 的**原来那条内外均有余量的中间层**，把里面和外面两截中央墙一并从试验中移掉。无须将内截面延长到原缺段端点。新用的条件是内、外两个反射核都半正定。

### 10.1　先对两边配对，再放开两截余墙

在正半矩形作两条从左残段到右残段的切向截面，分别记 \(x,y\)，从内向外次序固定。选与它们镜像对称的负侧 \(x',y'\)。取 \(s/3,2s/3\) 两个半径的同心半矩形就是一例。每条都绕满横周。记
\[
 X_0=(x,x'),\quad Y_0=(y,y'),\quad
 R=R_1\cup R_0\cup R_2,\quad
            \omega_0=(R_0,H),\quad \omega=(\omega_0,R_1,R_2).
                                                                    \tag{NRX96}
\]
\(R_0\) 只有这两条截面之间的左右两段底墙，含与四截面共用的整条交线切向边。\(R_1\) 位于内侧，\(R_2\) 位于外侧，其余记录不重读 \(R_0\)。给 \(\omega\) 后有 \(G-X_0-Y_0-B\) 的 Markov 链。给 \(\omega_0\) 后有 \(R_1-X_0-Y_0-R_2\) 的链，事实上此时内层所有变量仅经 \(X_0\) 连到中间层，外层所有变量仅经 \(Y_0\) 连到中间层。按闭合的两条整圈分基本面即可。这里没有声称只凭 \(x,y\) 两条正侧截面就有第二条链。

以 \(i\) 暂记原律信息密度。逐点相消给
\[
 \begin{aligned}
 i(X_0:Y_0\mid\omega)-i(G:B\mid\omega)
   &=i(X_0:Y_0\mid G,\omega)+i(G:Y_0\mid B,\omega),\\
 i(X_0:Y_0\mid\omega_0)
   &=i(X_0,R_1:Y_0,R_2\mid\omega_0),\\
 i(X_0:Y_0\mid\omega_0)-i(X_0:Y_0\mid\omega)
   &=i(R_1:R_2\mid\omega_0)+i(R_1:Y_0\mid R_2,\omega_0)\\
   &\quad+i(X_0:R_2\mid R_1,\omega_0).
 \end{aligned}                                                      \tag{NRX97}
\]
第二行直接用第二条链。其余两行右侧各项只付 \(U,e^{-U}\) 负尾。NRX4 取原条件边缘，得到
\[
        p\{i(X_0:Y_0\mid\omega_0)<D-5U\}\le\epsilon+5e^{-U}.
                                                                    \tag{NRX98}
\]

### 10.2　两端同时反射，留下正侧的归一行

记 \(M=M_{R_0}\) 为只用中间层正侧的单面原积分。把 NRX4 的反射比较律按 \(\omega_0\) 给定，积分内外余墙及所有未读变量。得到
\[
 d\widehat p(x,x',y,y'\mid\omega_0)
   = A(x,x')\, M(x,y)M(x',y')\,J_0(y,y')\,dx\,dx'\,dy\,dy'.
                                                                    \tag{NRX99}
\]
\(A,J_0\) 逐点正、对称、半正定。\(A\) 是给 \(R_0\) 后将中央的 \(g,R_1\) 和两只内臂积分得到的 Gram，完全可由**内圈以内**的原作用计算。\(J_0\) 是给中央外段及号以后，将从 \(y\) 到外端 \(f_i\) 的积分和其反射积分相乘，再对同一中央外段（含 \(R_2\)）和号积分。公共归一收入 \(J_0\)。各截面纯切向面可以分给指定一边，相应单端权全部一并取同一规则。各行多室可同时反射。内、外公共条件分开后，\(M\) 的上下两份没有任何未给的共享边。\(A\) 与 \(J_0\) 的半正定性有不同的来源，前者是内面的精确几何，后者才用 CL39–40。即使 \(H\) 与外号相关也完全归入外核。

任选正函数 \(b(x)\)，预先给 \(\omega_0\) 后确定，满足 \(\langle b,A b\rangle=1\)。定义
\[
 q_b(x)=b(x)(A b)(x),\quad
 c(y)=\int M(x,y)(A b)(x)\,dx,\qquad
 T_b(x,y)=\frac{M(x,y)}{b(x)c(y)},\qquad
                    \int T_b(x,y)q_b(x)\,dx=1 .
                                                                    \tag{NRX100}
\]
关键的另一个归一是
\[
 \langle c,J_0 c\rangle
  = \|J_0^{1/2} M^\top A b\|^2
  \le \|A^{1/2} M J_0^{1/2}\|_{\rm HS}^2\|A^{1/2}b\|^2=1.
                                                                    \tag{NRX101}
\]
最后的 HS 平方就是 NRX99 的总质量。也可对每个外 Gram 向量先作内 Gram 的 Cauchy 再积分。不需把 \(J_0\) 放进 \(T_b\) 的算法。

用 \(Q_X=b A b\)、\(Q_Y=c J_0 c\) 作两份单栏参考密度，分别质量一和至多一。NRX98 下将原律两边缘换成这两份参考，各付 \(U,e^{-U}\)，再把联合分子换成比较律，至多付 \(U\) 和指数小例外。末步因为同一 \(\omega_0\) 下条件 TV 在真实公共底上平均至多 \(2\epsilon\)，在 \(\widehat p(\cdot\mid\omega_0)<e^{-U}p(\cdot\mid\omega_0)\) 的集合直接积分差即可。整个有界事件换到比较律。于是
\[
 \log\frac{\widehat p(x,x',y,y'\mid\omega_0)}
               {Q_X(x,x')Q_Y(y,y')}
       =\log T_b(x,y)+\log T_b(x',y')\ge D-8U
                                                                    \tag{NRX102}
\]
除指数小。把 \((x,y)\) 当作一个点，NRX99 的反射联合核是 \(A\otimes J_0\) 两侧乘同一正函数 \(M\)。故两侧同落任何集合的概率至少为单侧概率平方。取两侧低事件，按公共条件 Jensen 再换回真律，便有
\[
 \boxed{\qquad
             p\{\log T_b(x,y)<D/2-4U\}\le Ce^{-cU}.
 \qquad}                                                           \tag{NRX103}
\]
这里可以同时删去 \(R_1,R_2\)。单侧的 \(x,y\) 以及给定两段 \(R_0\) 正好是中间正层的全部切向边界。

有两个特别的选择。

* 取 \(b(x)\) 正比于 \(\int M(x,y)dy\)。则 \(q_b\) 和 \(q_b T_b\) 恰为只固定 \(R_0\)、外截面 \(Y_0\) 自由的**整只外圈内** Wilson 原盒中，内正侧截面 \(x\) 的边缘和给正侧 \(y\) 后的条件边缘。内圈中央缺段和 \(R_1\) 全部积分，负侧 \(y'\) 自由，外圈以外没有任何面。故 NRX13 的局部测试也有中间层版本，抽样仍用真实根。
* 取 \(q_b=\mu_+=p(dx\mid\omega_0)/dx\)。对已知内核 \(A\) 用 CL35 的正调边缘解即可，固定有限格上 \(\mu_+\) 正连续。只需真实 \(x\) 边缘，不需外核。对实际条件行 \(p(x\mid y,\omega_0)\) 比 \(q_bT_b\) 给一次负尾。再给 \(\omega_0\) 后独立抽两对 \((x_i,y_i)\)，两个错配的 \(T_b\) 各有均值一。由此
\[
 \boxed{\begin{aligned}
 p\{\imath_p(x:y\mid R_0,H)<D/2-5U\}&\le Ce^{-cU},\\
 \Pr\!\left\{\log\frac{M(x_1,y_1)M(x_2,y_2)}{M(x_1,y_2)M(x_2,y_1)}
                                     <D-10U\right\}&\le Ce^{-cU}.
 \end{aligned}}                                                     \tag{NRX104}
\]
第二行的条件抽样只共用 \(R_0,H\)，各自的 \(R_1,R_2\) 均无需读取。这里先在双臂联合上放开余墙，再重建单臂的条件行。PA12–17 的抽样与秩检验也可直接使用 NRX103 的 \(T_b\)，取 \(d=D/2-4U\)。PA19–24 可据此继续切入更小的中间层，每次要重新放开底墙时可从 NRX96 的双臂几何直接开始，省去逐层相加的损失。只对事先指定的试验陈述概率界。PA27 那种任意自适应整批的结论仍用其原证明与原公共条件。

### 10.3　更强的中间层谱和共边版本

在 \(\omega_0\) 的原律中，也有 NRX99 的乘积式，仅末端 \(J_0\) 改为不要求正半定的实际外权。故在 NRX98 后，可将两侧的 \(M\) 同时用于 NRX28–32。记 \(\mu_\pm,\nu_\pm\) 为 \(x,x'\) 和 \(y,y'\) 的真边缘。按 CL40 比较，除指数小的公共条件，两组正负边缘的 TV 都是 \(Ce^{-cU}\)。以 \(\min(1,d\mu_+/d\mu_-)(x')\) 和 \(\min(1,d\nu_+/d\nu_-)(y')\) 删减，余质量 \(\tau\ge1-Ce^{-cU}\)。按 NRX23–24，信息下端仍至少 \(D-O(U)\)。

用正侧两边缘为积底，令 \(s_i\) 为 \(\log M\) 的中心化奇异值。对每一 \(i\)，把两份 \(u_i(x)v_i(y)\) 与 \(u_i(x')v_i(y')\) 当作两个独立编号的指数项，函数各乘 \(\sqrt\tau\)，系数 \(s_i/\tau\)。这两组函数在合读时未必正交，NRX28–32 只需要各自二阶矩至多一。于是
\[
       D-O(U)\le 2\sum_i F(s_i/\tau),\qquad
 \boxed{\quad
   \sum_i F\!\left(s_i(\Pi_{\mu_+}\log M\,\Pi_{\nu_+})\right)
                           \ge D/2-O(U).
 \quad}                                                            \tag{NRX105}
\]
比 NRX84 少了两截条件底，且用稍小的 \(F\)。若不方便做比较，可直接用正负两边缘各自的平均作参考，令 \(\tau=1\)。这时在每个奇异项上按正负和、差归一后分别付费，两项二阶矩之和至多二。两侧对应二阶矩开根乘积的和至多二，由 \(F\) 的单调凹性两项合计至多 \(2F(s_i)\)。零二阶矩处直接删项。

NRX50 也成立，把 \(V_R,\mu,\nu_+\) 换成 \(M,\mu_+,\nu_+\)，只共用 \(\omega_0\)。为完整起见，改在比较律取正侧边缘 \(\widehat\mu,\widehat\nu\)，另解
\[
 b(A b)=\widehat\mu,\quad c(J_0 c)=\widehat\nu,\qquad
 T=M/(bc),\qquad
 P_A=b A b/\widehat\mu,\quad P_J=c J_0 c/\widehat\nu
                                                                    \tag{NRX106}
\]
作行归一，最后两分母只在各自首变量。此处 \(c\) 的选择与 NRX100 不同，但两参考总质量均一，NRX102–103 仍成立。令 \(\Lambda=\widehat\mu\otimes\widehat\nu\)，\(P_*=P_A\otimes P_J\)，则
\[
 \frac{d\widehat p^{x,y}}{d\Lambda}=T P_*T,\quad
 \langle T,P_*T\rangle_\Lambda=1,\quad
 E_\Lambda T\le1,\quad E_\Lambda(P_*T)^2\le1 .
                                                                    \tag{NRX107}
\]
第一式的右端是 \(T\) 乘以 \(P_*T\)。半正定 Markov 收缩给末两式。这就恢复 NRX51 的两个矩，单臂阈值改为 \(D/2-4U\)，把 NRX52 的 \(L_*\) 再减 \(3(k_0-2)U\)，余下证明照用。于是 NRX50 的系数在只共用中间层两截底墙的模型中不变。


## 十一　允许同时看两端再删，读两端坐标之和

进一步接 [PA37–49](../physical-pairing199/README.md)。只需给出一个在**本根两端同时读**的量。可以保留左右坐标间的相消。四条平移不再要给两端门槛各自取格，给一条的真实条件联合做任意删减也有新谱界。

### 11.1　任意正权和任意换律

固定公参，双栏为 \(\xi,\eta\)。概率 \(p\) 相对两张单栏底的乘积有密度比例
\[
 \exp\!\left[\sum_j s_j u_j(\xi)v_j(\eta)+E(\xi,\eta)\right],
 \qquad |E|\le e,\qquad s_j>0 .
                                                                    \tag{NRX108}
\]
先取有限分离式，有界坐标，不限大小。单端项收入底。写 \(W_j=u_j+v_j\)。按 PA38 任取 \(0\le y_j\le s_j,\ q_j=1+4y_j\)，定义一份联合代价
\[
 \begin{aligned}
 A_j&=\tfrac12(\log q_j+1/q_j-1)+4y_j(s_j-y_j)/q_j^2,\\
 B_j&=y_j/q_j+(s_j-y_j)/(2q_j^2),\\
 C(\xi,\eta)&=2e+\sum_j\{A_j+(B_j/2)W_j^2\}.
 \end{aligned}                                                      \tag{NRX109}
\]
比 PA38 的两端费用恰少 \(\sum B_j(u_j-v_j)^2/2\)。关键是可以直接联合截取 \(C\)。此时删后的双栏权通常已失去 NRX108 形式。

对任意概率 \(r\ll p\)，有
\[
 \boxed{\qquad I_r(\xi:\eta)\le E_r C+D_{\rm KL}(r\Vert p).\qquad}
                                                                    \tag{NRX110}
\]
证明从有界密度改权开始。依 NRX28，给 \(r,p\) 都按同一条件律附加 \(T_j=\sqrt{y_j}W_j+N_j\)，\(N_j\) 独立标准正态。给 \(T\) 后记两律为 \(r_T,p_T\)，\(r_T^\times\) 为 \(r_T\) 的两边缘积。写 \(\mathcal R=E+\sum(s_j-y_j)u_jv_j\)。注意对数相互作用只取自 \(p_T\)。展开三个相对熵，
\[
 I_{r_T}(\xi:\eta)=D_{\rm KL}(r_T\Vert p_T)
      -D_{\rm KL}(r_T^\times\Vert p_T)
      +E_{r_T}\mathcal R-E_{r_T^\times}\mathcal R .
                                                                    \tag{NRX111}
\]
相对于单栏积底，\(r_T\) 和 \(r_T^\times\) 的熵差正是互信息。\(p_T\) 对数里的单栏项在两者上等均值。放掉右侧第二项，首项按 \(r\) 的 \(T\) 分布积分至多为 \(D_{\rm KL}(r\Vert p)\)，因为附加的条件律相同。按 NRX28、31 只保留和坐标，有
\[
 \begin{aligned}
 I_r(\xi,\eta:T)&\le
   \sum_j [\tfrac12(\log q_j+1/q_j-1)+y_j E_r W_j^2/(2q_j)],\\
 E_r\operatorname{Cov}_r(u_j,v_j\mid T)&\le
                             (E_r W_j^2/4+4y_j)/q_j^2 .
 \end{aligned}                                                      \tag{NRX112}
\]
第一式逐项对比 \(\mathcal N(0,q_j)\)，第二式用 \(4\sqrt{y_j}T_j/q_j\) 预测 \(W_j\)，误差为 \((W_j-4\sqrt{y_j}N_j)/q_j\)。代入链式便得 NRX110。一般改权按密度截断、归一后用互信息下半连续，有限相对熵时截断的相对熵收敛。

更方便的是一条可积尾式。写 \(\imath_p=\log[dp/(dp^\xi dp^\eta)]\)。直接链式给
\[
 \begin{aligned}
 E_r\imath_p&=I_r-D_{\rm KL}(r\Vert p)
              +D_{\rm KL}(r^\xi\Vert p^\xi)
              +D_{\rm KL}(r^\eta\Vert p^\eta)
             \le E_r C+2D_{\rm KL}(r\Vert p),\\
 \boxed{\quad E_p\exp[(\imath_p-C)/2]\le1 .\quad}
 \end{aligned}                                                      \tag{NRX113}
\]
首行对 \(r\) 取密度正比于第二行的指数，代回即得。给任何公参都逐点成立。故 \(\imath_p\ge h\) 除 \(\epsilon\) 时，\(C\ge h-2t\) 除 \(\epsilon+e^{-t}\)。这是对**原信息密度**的比较。原律的真实外权、边缘和归一不进入 \(C\)。

可数展开若是有界分离核的绝对一致收敛和，先在有限和用余项的一致上界再取极限即可。也可在积底或截幅后有限价两侧的支撑上满足 NRX26 的可积要求，且 \(y>0\) 项有限。此时在 NRX111 中按 \(E_r\sum s_j(u_j^2+v_j^2)<\infty\) 取极限即可。为只假设联合代价有限，还可直接用 \(2u_jv_j=W_j^2-u_j^2-v_j^2\) 消去可加项。更具体地，先给每端取 \(\sum s_j u_j^2,\sum s_jv_j^2\le n\) 的两端截幅，按原 \(p\) 在矩形内重新归一，此时 NRX111 合法。若两边平方和各自几乎处处有限，截幅概率趋一，联合与两边缘密度逐点几乎处处收敛，Fatou 给 NRX113。对只有删后支撑上成立的分解，可在两端支撑外将代价设无穷，并直接用支撑内有界改权 \(r\) 证明 NRX111。此时以 \(p_T\) 的原归一算，\(r_T,r_T^\times\) 都在该乘积支撑内。

### 11.2　中间层和一条的直接用法

对 NRX99 的真实版本，把正负两层当作两个交互项，以中间正层 \(\log M\) 的同一分解算 NRX109。由 NRX98、113，有
\[
 p\{C(x,y)+C(x',y')<D-7U\}\le\epsilon+6e^{-U},
 \qquad
 \boxed{\quad p\{C(x,y)<D/2-4U\}\le Ce^{-cU}.\quad}
                                                                    \tag{NRX114}
\]
后一步按 NRX103 先换到反射比较，正负同低的核为正半定，在真公参底上再换回来。允许任一预定的 \(\omega_0=(R_0,H)\) 可测规则。原半矩形 NRX4 直接用同一做法，把 \(x=x'=g\)，\(y=z,y'=z'\)，可取 \(D/2-U\)。

对 PA44 的四条，用本条 \(w\) 选择 NRX109。若改用 PA34 的纯空间积分，原 \(e\) 再加 \(L^{-D_0}\)。NRX113 给四条总费用至少 \(D_1-7U\) 除指数小。四条同低用 [ESL73](../physical-slices199/README.md) 的四次方，故任一预定本条规则有
\[
 \boxed{\qquad
 \Pr_\Sigma\{C(l,r)<D_1/4-2U\}\le Ce^{-cU}.
 \qquad}                                                           \tag{NRX115}
\]
这里 \(w\) 的实际取法、所有平移与反射方向按 PA44、ESL67–73。转置只对换两组坐标。没有把真根的左右坐标传给其它三条。联合费用省掉的差坐标平方可以很大。

### 11.3　按实际联合的和坐标谱付费

这一步甚至允许将联合样本中挑出的特定部分单独拿来做谱。给一条的 \(w\) 后，或给中间正层的 \(\omega_0\) 后，保留概率 \(z\in[0,1]\) 可读两端全部变量。给公参后的质量记作 \(\tau\)，保留并归一后的联合记作 \(\lambda\)。选任意有限维实向量分解
\[
 \log M=F_0(\xi)+G_0(\eta)+\langle f(\xi),g(\eta)\rangle+E,\quad
 |E|\le e,\qquad
 \Gamma=\tfrac14\operatorname{Cov}_\lambda(f(\xi)+g(\eta)).
                                                                    \tag{NRX116}
\]
可用同一预定规则从 \(\lambda\) 选择分解，和 PA48 一样不依赖本次抽中的私有值。先去掉两个向量各自的均值，单端项吸收改变量。再将二者同乘正交矩阵，把 \(\Gamma\) 对角化。对每个正根 \(d_j\) 将两坐标都除以 \(\sqrt{d_j}\)，取 \(s_j=d_j,\ y_j=(4s_j-1)_+/8\)。这样 \(E_\lambda W_j^2=4\)，故 NRX109 各项均值为 \(F(d_j)\)。零根坐标取 \(s_j=1,y_j=0\)，原两坐标之和在保留律下为零，代价均值也为零。

以 \((h_*,k_*)=(D/2,4)\) 或 \((D_1/4,2)\) 分别表示 NRX114 或 115。存在 \(c_1,c_2>0\) 使
\[
 \boxed{\quad
 \Pr\!\left\{\tau\ge e^{-c_1U},\
     2e+\operatorname{Tr} F(\Gamma)<h_*-(k_*+1)U\right\}
                 \le Ce^{-c_2 U}.
 \quad}                                                            \tag{NRX117}
\]
确实先丢指数小的公参，其余公参下 NRX114 或 115 失率至多 \(e^{-2c_1U}\)。保留后失率至多 \(e^{-c_1U}\)。取费用均值即可。允许两向量分别换成 \(Lf,L^{-\top}g\)，\(L\) 任意可逆，式中用换后的 \(\Gamma\)。若用保留律的两真实边缘作中心化奇异分解，取向量为两奇异函数各乘 \(\sqrt{s_j}\)，则 \(\Gamma\preceq\operatorname{diag}(s_j)\)，故这个上端不会比相应的积底谱费用大。这里的联合协方差必须是**同一对分解向量之和**的协方差，任意原场的联合协方差不能代入。可数版本要求两向量在保留律均方可积、待用乘积支撑上几乎处处取值于同一可分实 Hilbert 空间，正交变换取紧正迹类 \(\Gamma\) 的谱基。非零 \(y\) 有限，零根按前述 \(s=1,y=0\) 计，NRX113 的两侧截幅仍可用。可测选基按 PA48 末段。

### 11.4　只在选定的两对上界定正换配

还有一种上端甚至不必给 \(\log M\) 的分解。固定公参，令 \(p\) 为双栏原律，单栏权任意，中间权为 \(M\)。写 \(z=(\xi,\eta)\)，\(z'=(\xi',\eta')\)。两对各按 \(p\) 独立。精确消去给
\[
 \Delta(z,z')=\log\frac{M(\xi,\eta)M(\xi',\eta')}
                           {M(\xi,\eta')M(\xi',\eta)},\qquad
 e^{-\imath_p(z)}=\int e^{-\Delta(z,z')}dp(z').
                                                                    \tag{NRX118}
\]
在任一预定的两端**联合**集合 \(S\) 上，给一个强可测实 Hilbert 空间向量函数 \(f(z)\)，假设只在 \(S\times S\) 上满足
\[
     0\le K(z,z')=\langle f(z),f(z')\rangle\le e^{-\Delta(z,z')}.
                                                                    \tag{NRX119}
\]
则任一单位向量 \(v\) 都有
\[
 \boxed{\quad
 \int_S e^{\imath_p(z)}|\langle f(z),v\rangle|^2\,dp(z)\le1 .
 \quad}                                                            \tag{NRX120}
\]
确实对任意实权 \(\phi\)，\(|\int_S\phi\langle f,v\rangle dp|^2\) 至多为 \(\|\int_S\phi f\,dp\|^2\)。将后者展开，按 \(2\phi\phi'\le\phi^2+(\phi')^2\) 与 NRX118–119 得上端 \(\int_S\phi^2 e^{-\imath_p}dp\)。取 \(\phi=e^{\imath_p}\langle f,v\rangle\) 即得。可先截到所有相关量有界再增大截集。特别取一组正交单位向量时，左边求和至多为维数。两点间核的正半定性和逐点非负在此各用一次。

例如若在 \(S\times S\) 上有任意实值代价 \(a\) 和两端共同决定的坐标 \(W\)，使
\[
 \begin{aligned}
 \Delta(z,z')&\le a(z)+a(z')+\|W(z)-W(z')\|^2/4,\\
 C_0(z)&=2a(z)+\sum_j\left[
  \log\frac{1+b_j}{2\sqrt{b_j}}+
  \frac{b_j}{1+b_j}(W_j(z)-m_j)^2\right],
                           \qquad b_j>0 ,
 \end{aligned}                                                      \tag{NRX121}
\]
就有 \(\int_S\exp(\imath_p-C_0)dp\le1\)。有限维时在实积底上取
\(f(z)(t)=e^{-a(z)}\prod_j\pi^{-1/4}e^{-(t_j-W_j(z))^2/2}\)，
\(v(t)=\prod_j(b_j/\pi)^{1/4}e^{-b_j(t_j-m_j)^2/2}\)。两两内积与对 \(v\) 的投影直接配方给 NRX119–120。若只用有限多个 \(b_j\ne1\)，无限维可改在有限坐标投影上使用公式，将失去的尾项 \(\|(1-P) (W(z)-m)\|^2/2\) 计入 \(a(z)\) 后用 Fatou。最简单的空坐标版本是 \(\Delta\le a(z)+a(z')\)，只付 \(2a(z)\)。不限制 \(-\Delta\) 的大小。尤其可以只对候选保留集里的两个真配对界定其正换配，交叉后的两点无须也在保留集里。

对中间层和四条，要求 NRX119 对每条各自的 \(S\) 成立，使用空间张量积与 \(v\) 的张量积。令 \(C_0=-2\log|\langle f,v\rangle|\)，在 \(S\) 外置正无穷。总换配是分量换配之和，即使每条在双栏中的方向不同也照用。重复 NRX114–115 的转移，失率为 \(Ce^{-cU}\)，其中门槛可用
\[
 C_0(x,y)\ge D/2-3U\quad\text{或}\quad
 C_0(l,r)\ge D_1/4-3U/2 .
                                                                    \tag{NRX122}
\]
两式分别来自 NRX98、PA44 的 \(D-5U,D_1-5U\) 再扣 \(U\)。在每条上都用实际面价换配。若换成 PA34，误差至多 \(4L^{-D_0}\)，将 \(a\) 加 \(2L^{-D_0}\) 即可。NRX121 可由 NRX108 取 \(a=2e,\ W_j=\sqrt{s_j}(u_j+v_j)\) 得到，但其强处在可直接用 NRX16、40 那样的两对实际混合响应作界。NRX113 对小根的均值系数更好。

**把两种上端合起来。** 对保留集上的两对值，只需以下单向不等式，其中 \(H(z)\) 为两端共同决定的任意 Hilbert 空间坐标，
\[
 \begin{aligned}
 \Delta(z,z')&\le
     \sum_j s_j [u_j(\xi)-u_j(\xi')][v_j(\eta)-v_j(\eta')]
     +a(z)+a(z')+\tfrac14\|H(z)-H(z')\|^2,\\
 C_1(z)&=a(z)+\tfrac14\|H(z)-m\|^2+
            \sum_j\{A_j+(B_j/2)(u_j(\xi)+v_j(\eta))^2\},\\
 \boxed{\quad \int_S \exp[(\imath_p-C_1)/2]\,dp\le1 .\quad}
 \end{aligned}                                                      \tag{NRX123}
\]
\(m\) 任意预定。此处先取有限和、有界坐标、\(p\) 在整张表相对单栏底有正的有界上下界，实际每张有限 Wilson 格都成立。可沿用 NRX113 的截幅处理。证明照 NRX111 取 \(r\) 支持在 \(S\) 上。给 \(T\) 后令 \(\mathcal R\) 为 \(p_T\) 相对原单栏底乘积的**完整对数密度**。其在 \(r_T\) 与 \(r_T^\times\) 上的均值之差恰为 \(\frac12 E_{r_T\otimes r_T}\Delta\mathcal R\)。附加的高斯条件密度在换配中恰贡献把各 \(s_j\) 减少 \(y_j\) 的项。因此右端至多为 \(\sum_j(s_j-y_j)\operatorname{Cov}_{r_T}(u_j,v_j)+E_{r_T}a+\frac14 E_{r_T}\|H-m\|^2\)。后两条换配点可以在 \(S\) 外，两条原配对仍在 \(S\) 里。再用 NRX112–113 即得。不能把 \(S\) 的指示乘进 \(p_T\) 再取其对数。

这给直接的原场判据。把一条的实测 \(\Delta\) 中可用少数端点乘积拟合的部分列在第一行，其余只按正方向取两点差的平方上端。对中间层和四条照 NRX114–115 用 \(C_1\)，在各自 \(S\) 外置无穷。若 \(a\ge0\)，NRX117 的均值版本把 \(2e\) 换成 \(E_\lambda a+\tfrac14 E_\lambda\|H-m\|^2\)。特别是零个乘积项时，只需在选出的真实子集上控制一次**正换配的二次上端**。大坐标宜用 NRX121 的对数费用或 NRX123 的可分离项。可分离项没有要求拟合误差在交换两点前后取绝对值都小。

## 十二　物理反查、边界和复算

依 [G §9](../physical-group120/README.md)、[PE §12](../physical-pressure137/README.md)、[NC42](../physical-corridor189/README.md)、[NFC §10](../physical-facet197/README.md)、[NPU §十一](../physical-pulse198/README.md) 用同一标尺交叉核对。

* **紧致 \(U(1)\)。** 先逐形状取物理盒，\(\beta=B_0\log(1/a_{\rm lat})\)，\(B_0>8\)。保留磁分量。若 \(v_j=\coth(\pi j/32)\)，一色或三独立色 \(c=1,3\) 的原三时亲和度满足
\[
  \limsup\frac{K(2)}{\sqrt{K(1)K(3)}}
       \le\left(\frac{4v_1v_3}{(v_1+v_3)^2}\right)^c<1 .
                                                                    \tag{NRX124}
\]
这是 NRX2 的反查，即使平坦角很多也不满足该三时条件。NRX76–77 已明确哪些模不在高频算例内。只用个位或固定形状的紧致群代数不能补足物理历史。
* **三色 Maxwell。** 留整数通量，热长 \(j\rho x\)，空间 \((x,Y,Z_c')\)。固定 \(Z_c'\)，\(x=Y\to\infty\)，通量因子按 \([x/(j\rho Z_c')]^3\) 长，三时比为 \(64/27\)。固定两横长只延长 \(x\)，热秩有界。去谐和后，\(n=Y/a_{\rm lat},N_x=x/a_{\rm lat}\) 的最低纵动量横光子模给
\[
 YE_\gamma=2n\,\operatorname{arsinh}\sin(\pi/N_x)
   \ \longrightarrow\
  \begin{cases}2\pi,&N_x=n\to\infty,\\0,&N_x/n\to\infty.\end{cases}
                                                                    \tag{NRX125}
\]
方盒反动量对 \(4\pi<32\)。NC42 的方盒预测率至多 \(2/3\)，固定横长的长盒则趋一。沿等边正形状得到的 NRX75，不能搬给任意拉长的横纵比。
* **等边共形。** 若首根归零普通正热迹有正有限极限，\(X\) 有界。两味伴随 Dirac 的形式两圈因子 \(2-40u\) 在 \(1/20\) 消失，仍不构成相的证明。热边界 \(\mathcal N=4\) 要分别检查物质权、平坦方向和换轴的反周期自旋结构。周期超迹不提供 NRX38 的正底。两根 \(a,b\) 和重数 \(p,q\) 的反查为
\[
 (pa+qb)(pa^3+qb^3)-(pa^2+qb^2)^2=pqab(a-b)^2 .
                                                                    \tag{NRX126}
\]
* **固定解禁闭宽。** 三维 Ising 型临界盒 \(Z_c=1/T_c\) 固定时 \(Z_c/u_n\to0\)。若固定裸格热层数则 \(N_\tau a_{\rm lat}\to0\)。均非 NRX2 的四边同比限序。开链 \((\tanh\beta)^j>0\) 仍可趋零。不能由有限格严格正的 \(V\) 自动得到开盒的统一物理上端。
* **紫外双模。** \(\beta\asymp\log L\) 时
\[
 4\sin^2(\pi/L)\ll 1/\beta,\qquad
 \sin^2(kx)+\cos^2(kx)=1,\qquad 8\sin^2((\pi/2)/2)=4 .
                                                                    \tag{NRX127}
\]
恢复物理平方单位还要乘 \(a_{\rm lat}^{-2}\)。共同的逐点平方和不能分辨最低频与高频。两时间 \(g(t)=a e^{-vt}+b e^{-wt}\) 满足
\[
       gg''-(g')^2=ab(v-w)^2e^{-(v+w)t}.
                                                                    \tag{NRX128}
\]
保持同一 Gram、同色保和、\(d\chi\)、有序色括号和全部混合项。NRX28 的高斯读数、NRX41 的边缘梯度逆与物理传递时间分别记账。没有从一个裸格质量或固定裸时间的正数推出物理质量。

**正向衔接。** 最直接的实测是 NRX13、16 的单根一侧、NRX33–35 的真实边缘谱，或 NRX104–105 只共用中间底墙的两次配对与一张谱。用 PA27 的自适应分层时可用 NRX86 单次删行后的全段谱费用。NRX89 是同时保两边缘并维持真实根高分的一项补足。NRX90–95 说明只凭两端缩放会遇到什么反向见证。若要求生成表本身高分，NRX50、107 则给共边三份的正结果。上述物理上端都保留相应的真实边缘、原钉位或列出的端点密度预算。不能凭平移对称去掉最后的两截 \(R_0\)，也不靠 \(G,Z\) 的无条件分离估计代替给墙后的响应。

**仍缺的输入。** 在四维 \(SU(2)\) 指定裸历史上，还没有将 NRX16、22、33、42、49、86、105、115、117、122 或 123 的任一足够数量的真实读数估到所需小量。NRX62 的有用耦合范围和 NRX75 的高斯比较均未覆盖这个缺口。尚未排除 CL2，也未处理不可辨号、固定号及零动量低根。未过单尺度 32，未证指定相物理正隙。

**离线复算。** 在本目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~

[check.py](./check.py) 只用 Python、NumPy 和已缓存的 Lean。入口按式号、显示公式、文件链接和定理名核对清单。[Audit.lean](./Audit.lean) 用原 VerifiedCore 中的 Lean 4.32.0 与 Mathlib 编译路径，只查标准公理，警告作错。没有外部采样、网络请求或底座写入。

复算含 80 张正 Gram 表、144720 个交叉格、2000 份参考截面、240 个端点谱和 120 份向下缩放。另有 120 份高斯通道、97281 项一维优化、60 份连续 \(SU(2)\) 两面响应、\(Q_8\) 子群 64 个整数卷积格和 1296 个双参数求积点、24576 个单边条件协方差。36 套四维布局共 173880 个按向基本面。46325 个有限几何表元及 684 份有理联合归一检查 NRX58 的反例。20 个 Maxwell 横频块按 6770 行原面差直接构矩阵，与包含法向分量的 1320 项 Green 分解相较。另算 100 个中间桥、168 张已揭子表、24 套交替圈及 72 次边缘移动、1476480 项余墙消去恒等式。联合删减另算 1280 份指数矩、1280 份后验 KL 恒等式、256 份和坐标协方差谱。另算 41912 个联合保留的换配格、256 份高斯投影和 128 份混合换配上端。数值部分只是有限检查，整数和分数所核的具体项由代码注明，未将浮点误差当成连续极限的证明。

Lean 共 104 条，覆盖有限求和、条件矩、相对熵余项、两个标量极小化、删减与缩放、单面粗上端、双反射归一等代数。连续正核、物理分隔、跨稿调用、比较律、谱收敛与 Maxwell 边界分析依正文。三座冻结底库和原快照只读，本路未开新生产链。

