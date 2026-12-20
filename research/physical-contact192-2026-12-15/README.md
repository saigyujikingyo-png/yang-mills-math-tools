# 第 192 轮　四对缺口与原作用的五组连通响应

2026-12-18 起稿，12-20 续核。主控，式号 CP。三路见[斜切破框 NE](math_tools/handoffs/2026-12-15/physical-elbow192/README.md)、[交叉桥 FCV](math_tools/handoffs/2026-12-15/physical-cavity192/README.md)、[环区中心 DD](math_tools/handoffs/2026-12-15/physical-detour192/README.md)。沿[普通同史归一](math_tools/handoffs/2026-12-15/physical-stride168/INPUT.md)、[SH3–8](math_tools/handoffs/2026-12-15/physical-shield191/README.md) 和 [FXI1–16](math_tools/handoffs/2026-12-15/physical-incline191/README.md)。临界厚度、阿贝尔及共形对照在末节。

## 核心结果

让一个双厚内室被一个较大的方框包住，另两方向都绕满。把两对侧面中段、两对相对角分别当成一组。四组之间和每组到内室都留固定正距离。给定剩余框边和外部两张原片后，按真场记录这四组及整个内室。以实际边界值钉住任意子组，其余积分。五组一共 32 个正配分，作对数的五重交错差 \(\mathcal C\)。

若内室的可辨一次变号权 \(W\to\infty\)，那么在同一根上，**五重交错差为正且至少为 \((1-o(1))\log W\)** 的概率不低于 \(\delta-o(1)\)。这里 \(\delta\) 是固定的辨号 TV 门槛，概率按越线号的一次权抽号，给号抽普通场。只涉及至多四组的全部加性项精确消失。这个检验也可写成五个局部作用差的连通相关在单位立方体上的积分。对数、积分和检测事件都不必读真号。另一种表示只用五个取值 0 或 1 的随机变量。只需真实物理历史中该正尾的**紧性**便能排掉相应的 \(W\) 无界子列。

进一步，在同一根上取成网的横、竖切口，在每个交点钉住横墙上长度与竖墙间距成比例的短段。两组余边不共边，距离至少为常数乘竖墙间距。网有 \(D\) 对横竖墙，在正概率事件上，两组活动记录给公共资料后的真实互信息密度至少为 \((D-1-o(D))\log W\)。可按整组条件秩、逐角重抽或同一根多次闭合来检验。此处不需上一轮的报告压缩假设。固定竖墙数时可留固定正距。若只保留横竖墙中央的小段，要另计同向墙的条件相关，见 CP29。

这些是原场的必要条件。**没有得到五组连通响应的历史一致物理上端。** 本文不从局部性直接推出边缘有效作用仍然局部。

## 1　四个互不接触的缺口

普通四维基本表示 \(SU(2)\)，正向边底为概率 Haar，负边取逆，正向面一次，\(\Re\) 为半迹。固定同一裸历史、原指定相、共同四体积减法、整 Gauss 谱、真实动量和通量。\(u_n=2^nu_0\)，\(K_n\) 为空间 \(u_n(4,8,32)\) 的首根归零热迹。工作方圆四边 \(La_{\rm lat}=16u_n\)，一周计一。沿普通 S1 全尾，
\[
 dP=Z^{-1} e^{\beta\sum_p \Re U_p}\prod_e dU_e,\qquad
 X=K_n(1)^2/K_n(2)\to\infty,\quad
 X\{K_n(1)K_n(3)/K_n(2)^2-1\}=O(1).
 \tag{CP1}
\]
每个有限物理前缀的布局、公倍数、精度先定，再按原史在足够晚外盒上用相容的充分细格，依次加细、扩外盒，再增长物理层。留正余量、用真实整步。未用任意实次幂的逐元正性。

\(T=(Z_0,Z_{1/8})\) 是外部原片，\(F_t=F_t(T)\) 是[等变硬号](math_tools/handoffs/2026-12-15/physical-sheet186/JUMP.md)，\(P_i=P(\cdot\mid F_t=i)\)，\(P_T=P(\cdot\mid T)\)。按[一次变号权](math_tools/handoffs/2026-12-15/physical-sheet186/RATES.md)取中心 \(g\) 和 \(a_i={\bf1}_{gi\ne i}a_{ig}={\bf1}_{gi\ne i}a_{gi,g}\)，\(\sum a_i^2=O(1)\)。外框 \(D\) 为 \(t,x\) 面局部坐标内的 \([-R,R]^2\) 边界乘另两周，\(2R<1/16\)，装入两片之间且各留正距。内室 \(Y\) 在 \([-q,q]^2\) 中，\(q>0,\ 3q+2h<R,\ h>0\)。原边计两端，框取全部切向边。令
\[
 \begin{split}
  S_\delta&=\{i:gi\ne i,\ {\rm TV}(P_i^Y,P_{gi}^Y)\ge\delta\},\quad
  W=\sum_{i\in S_\delta}a_i,\qquad \ell=\log W,\\
  \Sigma&=W^{-1}\sum_{i\in S_\delta}a_iP_i,\qquad
  \mu=\Sigma^T,\qquad \rho_T=P_T^Y .
 \end{split}                                                                  \tag{CP2}
\]
先剔除先验小于 \(c/X\) 的常数个号和搭档，费 \(O(1)\) 权。TV 是事件上确界，\(0<\delta\le1\) 固定。只沿 \(W\to\infty\) 讨论。给定 \(T\) 后，\(\Sigma\) 的原场条件律就是 \(P_T\)。

取 \(u=t,x,t+x,t-x\)，按顺序记四个缺口为 \(B_1,\ldots,B_4\)。在相应的 \(u\) 上，去掉两端都在 \(u\ge q_u+h\) 或都在 \(u\le-q_u-h\) 的框边，余下的框边组成 \(B_j\)，其中 \(q_t=q_x=q,\ q_{t\pm x}=2q\)。因此四组各含两个相对片段。相邻的两个不同缺口间沿框至少隔 \(R-3q-2h\) 减两格，转角均在对应的角组中。记
\[
 B_0=Y,\qquad C=D\setminus\bigcup_{j=1}^4B_j,\qquad Z=(T,C),\qquad
 B_A=(B_j:j\in A).
 \tag{CP3}
\]
令 \(K_D=P(Y\mid D)\)。给 \((T,D)\) 后仍是 \(K_D\)，因为触及内部边的每张面都在框内，见 [WR4–5](math_tools/handoffs/2026-12-15/physical-window189/RIM.md)。由 [NE3–6、25](math_tools/handoffs/2026-12-15/physical-elbow192/README.md) 和 [FXI5](math_tools/handoffs/2026-12-15/physical-incline191/README.md)，
\[
 \begin{split}
  E_\mu\,{\rm TV}(P_T^{Y,D\setminus B_j},
    \rho_T\otimes P_T^{D\setminus B_j})&=o(1),\quad j=1,\ldots,4,\\
 \Sigma\{K_D(Y)/\rho_T(Y)>W e^{-s}\}&\ge\delta-C_* e^{-s/2}-C_*/W .
 \end{split}                                                                  \tag{CP4}
\]
前两种缺口只要普通轴；后两种须用斜切，在普通时间反射后仍用原 \(F_t\)，以 \(t\pm x\) 的真半步和切向缝作比较。若不用 NE 的斜估计，可仅取前两组，角区并入 \(C\)。下文各公式相应降为三组。不存在给定任意固定异常 \(Z=z\) 的统一估计。

## 2　交错对数给出纯五组量

给 \(Z\) 后，令 \(p_A\) 为 \(B_A\) 在实得点的联合密度，\(p_\varnothing=1\)，各组用自身原边 Haar 积底。设 \(I=\{1,2,3,4\},\ I^+=\{0\}\cup I\)。定义
\[
 R_A=\frac{p_{A\cup\{0\}}}{p_A\rho_T(Y)},\qquad
 \mathcal C=\sum_{A\subset I^+}(-1)^{5-|A|}\log p_A
           =\sum_{A\subset I}(-1)^{4-|A|}\log R_A .                             \tag{CP5}
\]
\(p_A\) 可以一律换成给定 \(Z\) 后只钉住 \(A\) 各组的**未归一**原配分。32 项有相同的总归一，符号相消。单组换参考测度的项也消失。密度严格正，未使用平衡号间似然比。

若 \(A\ne I\)，给定 \(Z,B_A\) 用某一 \(j\notin A\) 的第一行 CP4 做边缘化。对任何 \(0<v<1\)，
\[
 \begin{split}
 \Sigma\{|\log R_A|>v\}
 &\le \left[(1-e^{-v})^{-1}+(e^v-1)^{-1}\right]
    E_\mu {\rm TV}(P_T^{Y,C,B_A},\rho_T\otimes P_T^{C,B_A}) .
 \end{split}                                                                  \tag{CP6}
\]
上尾用真律减积律，下尾相反。故所有真子集的 \(\log R_A\) 同时依概率为 \(o(1)\)，整集合的 \(R_I=K_D(Y)/\rho_T(Y)\)。在实得的一根上，
\[
 \mathcal C-\log R_I=o_{\Sigma}(1),\qquad
 \boxed{\quad\Sigma\{\mathcal C\ge \ell-2\sqrt\ell\}\ \ge\ \delta-o(1).\quad}    \tag{CP7}
\]
依概率的小误差不能直接换成均值小误差。这里及后文 \(o_{\Sigma}(1)\) 表依概率。给 \(Z\) 的定义只用完整原记录，每一种删组都用自己的真边缘，尤其不在异常角值上取上确界。以 \(P\) 在内室再抽一份 \(Y^\circ\sim\rho_T\)，给 \(T\) 后独立于整个框，在此对照律下 \(E R_I=1\)，真子集仍由 CP4 控制。故 \(\mathcal C\ge\ell/2\) 在该对照下的概率趋零。五组任意少一组时，两律的 TV 都是 \(o(1)\)，因为未读内室时甚至完全同律。这里两律均先按 \(\mu\) 取 \(T\)。

同一推导也给四个条件后验算子的检验。给 \(C,T\) 及另外三个缺口 \(B_{I\setminus\{j\}}\)，看 \(Y\) 和 \(B_j\) 的联合律，其相对两真条件边缘积的实得密度为
\[
                 R_I/R_{I\setminus\{j\}} .                                    \tag{CP8}
\]
各自到 \(\ell-o(\ell)\) 的对数下端**同时**成立。若将近似条件联合表的实际一范数误差、秩记为 \(e,r\)，[SH20–22](math_tools/handoffs/2026-12-15/physical-shield191/README.md) 给该实验中大于 \(\lambda\) 的对数尾至多 \(E\min(1,e+r e^{-\lambda})\)。所有组分隔距离正，没有原边共读。四个对数不能直接相加成同一非条件秩的四倍。

## 3　消去单组作用，两种精确原作用读法

令 \(\xi\) 为 \(Z\) 及五组以外的所有原边。\(Z=z\) 固定，各个组的实际值记为 \(b_j\)，未钉值为 \(x\)。取所有触及组 \(j\) 的面，写
\[
 S_j(x,\xi)=\beta\sum_{p\ {\rm 触及}\ B_j}\Re U_p,\qquad
 L_j(\xi)=\frac{\exp S_j(b_j,\xi)}{\int\exp S_j(x,\xi)\,dx},\qquad D_j=\log L_j .
 \tag{CP9}
\]
面内读到的固定 \(z\) 省写。各组隔正距，充分细后无共面，给 \(\xi,z\) 后它们独立。以给 \(z\) 而**未给任何一组**时的 \(\xi\) 边缘为 \(\nu_z\)，就有
\[
                      p_A=E_{\nu_z}\prod_{j\in A}L_j .                          \tag{CP10}
\]
若从 \(S_j\) 中删去所有不读 \(\xi\) 的面，分母也变，所以不可在 CP9 里径删。可从 \(D_j\) 减去任意不读 \(\xi\) 的数，包括 \(S_j(b_j,\xi)\) 中与外部无关的部分。若有 \(r_j\) 张面同时读 \(B_j,\xi\)，则
\[
                    {\rm osc}_\xi D_j\le 4\beta r_j.                           \tag{CP11}
\]
这是对给定实得 \(b_j,z\) 的界。内室本身体积项消失。

**连续倾斜。** 给 \(v\in[0,1]^5\) 令 \(Q_v\) 是以 \(\exp(\sum v_jD_j)\) 倾斜并归一的 \(\nu_z\)。设 \(\kappa\) 为联合累积量，即按集合分区 \(\mathcal P\) 以 \((-1)^{|\mathcal P|-1}(|\mathcal P|-1)!\) 乘各块乘积的期望之积求和。则
\[
 \boxed{\quad
     \mathcal C=\int_{[0,1]^5}\kappa_{Q_v}(D_0,D_1,D_2,D_3,D_4)\,dv .
       \quad}                                                                  \tag{CP12}
\]
对 \(\log E_{\nu_z}\exp(\sum_j v_jD_j)\) 逐个变量求一次混合导，再用立方体微积分基本定理。角点由 CP10 识别。五个变量都可在当前 \(Q_v\) 下居中。此时 integrand 只剩五重乘积均值，减去十项二重与三重乘积均值之积。不得漏掉这些项或单独取模后仍声称等号。每格紧群有界，逐格求导成立，没用极限与导数互换。

**五位换钉。** 还有一个不需在路径上算任何分数次幂的公式。对任选常数 \(c_j>0\) 和实 \(v_j\)，先按
\[
   Q_v^\star(d\xi,dN)\ \propto\ 
       \nu_z(d\xi)\prod_j(e^{v_j}c_jL_j(\xi))^{N_j},\qquad N_j\in\{0,1\},       \tag{CP13}
\]
其中五个计数底为计数测度。给计数就按真实 Wilson 条件积分，\(N_j=1\) 钉住本组，\(N_j=0\) 放开。半迹及内部配分都在原底。令 \(G(v)=\log\sum_{A\subset I^+}p_A\prod_{j\in A}c_je^{v_j}\)。则
\[
        \mathcal C=\int_{\mathbb R^5}\kappa_{Q_v^\star}(N_0,\ldots,N_4)\,dv .    \tag{CP14}
\]
先积 \([-R_*,R_*]^5\)，混合导为显示的累积量，角点主项为相应 \(\log p_A\) 加单坐标常数。令 \(R_*\to\infty\) 即得，\(c_j\) 全消。绝对可积性也可直接验证。给其余计数，本位胜算是 \(e^{v_j}c_j p_{A\cup j}/p_A\)，故对每一位，离其符号所选端点的平均偏差至多 \(C_b e^{-|v_j|}\)，其中 \(C_b\) 可取所有 80 个 \(c_j p_{A\cup j}/p_A\) 及其倒数的最大值。分区公式将最大 \(|v_j|\) 的位减去该端点，得绝对值至多 \(150 C_b e^{-\|v\|_\infty}\)。此常数可随原格发散，未将 5 位换钉说成统一采样成本。以 CP9 的 \(L_j\) 极值夹上述胜算，取 \(c_j\) 使两极的对数关于零对称，可取 \(C_b\le e^{2\beta\max r_j}\)。另一方向每个居中后的一位绝对值至多 1，因此粗略均一上端为 11。大 \(\mathcal C\) 要求真实转换区足够宽或出现多个相隔的转换区，单一有限个 \(O(1)\) 体积的箱不能支付全部积分。

## 4　五次独立扫一位，读有界的成功概率

CP14 的五维积分可避开。对 \(j\in I^+\)，置 \(I_j=I^+\setminus\{j\}\)，其余四位按 \(A\subseteq I_j\) **固定**。写
\[
 \theta_{jA}=\log(p_{A\cup\{j\}}/p_A),\quad
 d_0=\theta_{0\varnothing},\quad d_j=\theta_{j,I\setminus\{j\}}\quad(j>0),
 \qquad \sigma(v)=1/(1+e^{-v}).                                               \tag{CP15}
\]
在 CP13 取 \(c_j=e^{-d_j}\)。固定其余四位后第 \(j\) 位为 1 的真实概率是 \(\sigma(v+\theta_{jA}-d_j)\)。只改变这一位的权。注意 \(d_j\) 依实际记录而变，需用配分比或等价的真实条件积分计算。令
\[
 B_j(v)=\sum_{A\subseteq I_j}(-1)^{4-|A|}\sigma(v+\theta_{jA}-d_j),\qquad
        \mathcal C=\int_{\mathbb R} B_j(v)\,dv .                                \tag{CP16}
\]
本节用 \(B_j(v)\) 指有符号和，缺口本身不带自变量。两条平移的 logistic 曲线之差有常号，绝对可积，积分等于两平移量之差。这给出 CP16，也给出按正、负号分别升序排列平移量后的上端
\[
 |\mathcal C|\le\int |B_j(v)|\,dv
   \le\sum_{r=1}^8|\theta^+_{j(r)}-\theta^-_{j(r)}|
   \le 8(\max_A\theta_{jA}-\min_A\theta_{jA}).
 \tag{CP17}
\]
排序的配对费用最小，因为交叉配对可逐次拉直。绝对值上界无需五个方向相乘。

更重要的是**同一段**实参数上五个 \(B_j\) 都趋近 1。以 \(s=\sqrt\ell\) 为例，置
\[
 I_\ell=[-\ell+3s,-s],\quad
 \mathscr V=\max_{A\subsetneq I}|\log R_A| .
\]
在 \(\log R_I>\ell-s,\ \mathscr V\le v_0\le1\) 上有
\[
 \begin{split}
  \sup_{v\in I_\ell}|B_0(v)-1|&\le e^{-2s+v_0}+15e^{-s+2v_0},\\
  \sup_{v\in I_\ell}|B_j(v)-1|&\le e^{-2s+v_0}+e^{-s}+7v_0/2,\quad 1\le j\le4 .
 \end{split}                                                                  \tag{CP18}
\]
确实 \(j=0\) 的 16 个偏移为 \(\log R_A-\log R_\varnothing\)。\(j>0\) 时，给每个 \(A\subseteq I\setminus\{j\}\) 配 \(A\cup\{0\}\)，则
\[
          \theta_{j,A\cup\{0\}}-\theta_{j,A}
             =\log R_{A\cup\{j\}}-\log R_A .                                    \tag{CP19}
\]
七对相差至多 \(2v_0\)，用 \(\sup|\sigma'|=1/4\)。余对含完整集的项为正号，另一项的偏移为零。这里各对的共同平移**完全不需要上端**。CP4、6 保证可取 \(v_0\downarrow0\) 使上述好事件概率至少 \(\delta-o(1)\)。改在 CP7 的对照律下，\(\log R_I\le s/2\) 以概率趋一成立，真子集仍好，故五条曲线在同一段一致趋零。即使只在 \(-\ell/2\) 检测，仍只需一对特殊开关。在 \(j>0\) 时，其余七对用来确认确为五重响应，未假设任一点五阶累积量必有常数下端。

**无需判别硬号的单条观测。** 在 \(j=0\) 取 \(I,\varnothing\) 两臂作校准差，二者在 CP16 内同为正号；在 \(j>0\) 取 \(I_j,I\setminus\{j\}\) 这对正负臂。按同一 \(d_j\) 计算概率之差 \(b_j(v)\)，含完整集的在前。则 \(b_j\in[-1,1]\)。可在计算前**固定** \(s_0>0\)，在 \(v=-s_0\) 对五个 \(j\) 同测。对任何 \(\epsilon>0\) 及充分大固定 \(s_0\)，
\[
 \liminf_{W\to\infty}\Sigma\{\min_j b_j(-s_0)>1-\epsilon\}\ge\delta,\qquad
 \limsup_{W\to\infty}\Sigma^\circ\{\max_j b_j(-s_0)>\epsilon\}
      \le 2e^{-s_0}/\epsilon .                                                  \tag{CP20}
\]
这里 \(\Sigma^\circ=\mu\rho_T P_T^D\)，在真样本上五个特殊差均为
\(\sigma(v+\log R_I-\log R_{A(j)})-\sigma(v)\)，其中 \(A(0)=\varnothing,\ A(j)=I\setminus\{j\}\)。对照上只需 \(\min_j R_{A(j)}\ge1/2\) 和 \(E_{\Sigma^\circ} R_I=1\)。\(s_0\) 不读 \(W\)，但校准 \(d_j\) 仍需知道删组的真实积分。不能用壳内单次任意初值更新冒充平衡开关。

接 [FC18](math_tools/handoffs/2026-12-15/physical-cap190/README.md) 时，在五个开关事件上应先在 FC18 的完整四片差上取正部，再将所得正测度投影出所需变量。若真实一次变号正测度在事件上的总质量有统一常数上端，且其到全部移号权之和的变差范数为 \(O(1)\)，则 CP20 与正性给 \(W=O(1)\)。这里只需排除无界子列。只在普通圆下得到概率 \(o(1)\) 一般不够。

## 5　先钉交点短段，再看成网的两向余边

这一步改用一组外框。以下的 \(A_j,B_l,C\) 是网格记号。\(T,Y,\rho_T,\Sigma,\ell\) 都不变。取两种几何之一，
\[
 \begin{array}{c|c|c|c}
    (u,v)&m&p& D\\ \hline
    (t,x)&\lfloor c_1\ell^{1/3}\rfloor&\lfloor c_2\log\ell\rfloor&mp\\
    (t,t\pm x)&\lfloor c_1\ell^{1/3}\rfloor&\lfloor c_2\ell^{1/5}\rfloor&mp .
 \end{array}                                                                  \tag{CP21}
\]
允许固定较小的任一墙数，含 1。第一种沿 [SH5](math_tools/handoffs/2026-12-15/physical-shield191/README.md)，第二种沿 [NE7、29–30](math_tools/handoffs/2026-12-15/physical-elbow192/README.md)。外框装在各自允许的公共窗内。中心对称的两串半宽 \(r_j,s_l\) 由内而外增长，最内框包住 \(Y\) 且留固定余隙，同向间距至少 \(a/m,a/p\)，常数充分小。\(H_j\) 在 \(u=\pm r_j\) 上延至最外 \(v\) 墙，\(V_l\) 在 \(v=\pm s_l\) 上延至最外 \(u\) 墙。斜围法严格按 NE7 用两端最大值，收进入层的原边。墙仍绕满另两周。\(D\) 是墙**对**的组合数，每对有四处相接。每个几何分别在自己的根上证明。

在 \(H_j\) 上取 \(C_{jl}\)，收两端至少一端满足
\(\big||v|-s_l\big|\le a/(8p)\) 的全部边。取足够细格，故各交点的所有共边都被收下。设置
\[
 \begin{split}
 C&=\bigcup_{j,l}C_{jl},\quad S=(T,C),\\
 A_j&=H_j\setminus C,\quad B_l=V_l\setminus C,\qquad
 A=(A_j)_j,\quad B=(B_l)_l .
 \end{split}                                                                  \tag{CP22}
\]
剩下 \(A\) 与 \(B\) 的实际距离至少 \(c_3/p\)，用 \(v\) 的 Lipschitz 常数并扣两格即可。两向没有重合边，没有共同面。若 \(p=1\)，可以把 \(H_j\) 的两头一直公开到任何仍同 \(Y\) 隔正距的固定 \(v\) 内界，\(B\) 保留除共边外的整组竖墙。这样 \(m\) 增长时两向仍有**固定**最短距离。

令 \(C_{j\bullet}\) 和 \(C_{\bullet l}\) 为公开边按行和列取的并。两种选择分别有
\[
 \begin{split}
 {\rm TV}\left(\Sigma^{T,Y,A,C},
   \mu\rho_T\prod_j P_T^{A_j,C_{j\bullet}}\right)&=o(1),\\
 {\rm TV}\left(\Sigma^{T,Y,B,C},
   \mu\rho_T\prod_l P_T^{B_l,C_{\bullet l}}\right)&=o(1).
 \end{split}                                                                  \tag{CP23}
\]
第一行是整 \(H\) 墙的 [FXI15](math_tools/handoffs/2026-12-15/physical-incline191/README.md) 或 NE30。第二行把竖墙拓宽到足以收下所钉短段的带。拓宽后邻带正隙仍至少 \(a/(2p)\)，内室仍在中央留固定余隙的槽内。普通轴用 FXI16，斜向按 NE30 沿 \(v\) 顺次剥离，\(C p^3-c\ell/p^2\) 仍趋负无穷。分别预选小 \(c_1,c_2\)，同一比较内没有对贴在一起的边断开。两次比较中 \(C\) 分别按行、按列分组，**没有**要求各 \(C_{jl}\) 相互独立。

取归一参考核
\[
  \alpha_j=P_T^{A_j\mid C_{j\bullet}},\qquad
  \zeta_l=P_T^{B_l\mid C_{\bullet l}} .
\]
将 CP23 右侧各自的 \(T,C\) 边缘换成同一 \(\Sigma^S\)，TV 至多加倍。记
\[
 \begin{gathered}
 L_A=\log\frac{P(A\mid S)}{\prod_j\alpha_j(A_j)},\qquad
 L_B=\log\frac{P(B\mid S)}{\prod_l\zeta_l(B_l)},\\
 r_A=\log\frac{P(Y\mid S,A)}{\rho_T(Y)},\qquad
 r_B=\log\frac{P(Y\mid S,B)}{\rho_T(Y)},\qquad r_C=\log\frac{P(Y\mid S)}{\rho_T(Y)} .
 \end{gathered}                                                               \tag{CP24}
\]
由 CP6 的密度比较，先看 \(L_A,L_B\)，再看 \(L_A+r_A,L_B+r_B,r_C\)，以上五量同时为 \(o_\Sigma(1)\)。这是先联合、再取边缘的论证。直接往同向近积式上增加任意公共条件，通常会使它失效。

令 \(K_{jl}\) 为该框的真内核，置
\[
 h_{jl}=\log\frac{P(Y\mid S,A_j,B_l)}{\rho_T(Y)},\qquad
 h=\log\frac{P(Y\mid S,A,B)}{\rho_T(Y)}=h_{11} .                                \tag{CP25}
\]
最后等式由内框分隔。给 \(S,A_j,B_l\) 至少读尽本对墙。更内的公开短段可能还在本框内部，故一般**不能**令 \(h_{jl}=\log(K_{jl}/\rho_T)\)。但
\[
 E_\Sigma\frac{K_{mp}(Y)}{P(Y\mid S,A_j,B_l)}=1 .
\]
确实，给 \(S,A_j,B_l\) 后 \(K_{mp}\) 作为随机密度未必可测，此时先补给最外墙。新增部分在本框外，只通过已给的整框与内部相连，故分母不变。再对 \(Y\) 积分。由 FXI5 或 NE26，取 \(s=\sqrt\ell\)，同根概率至少 \(\delta-o(1)\) 有全部 \(h_{jl}\ge\ell-2s\)。这里使用的是最外框的高密度事件和 \(D e^{-s}=o(1)\)。

记 \(J_0,J_1\) 是 \(A,B\) 的联合律对两边缘积的实得对数密度，分别给 \(S\)、给 \(S,Y\)。条件核都用原普通圆。下面给出**逐样本**结论，
\[
 \boxed{\qquad
 J_0\ge(D-1)(\ell-2s)-Ds-O(D),\qquad J_1\ge D(\ell-3s)-O(D)
 \qquad}                                                                       \tag{CP26}
\]
两式同时成立的概率至少 \(\delta-o(1)\)。其中 \(D-1\) 精确保留，只损一个组合。特别在斜向 \(D\asymp\ell^{8/15}\)，任意固定相对余量后，给公共资料的有符号条件秩要在正质量上付 \(\Omega(\ell^{23/15})\) 的对数，前提是平均一范误差严格低于 \(\delta\) 并留余量，见 SH20–22。这一次保留相隔的**全部原记录**，无需压缩后预测的误差假设。

### 一条保留同向相关的概率不等式

设 \(G\) 是 \(S,Y,A,B\) 的任意事件，\(\pi=\Sigma(G)>0\)。用 \(Q=\Sigma(\cdot\mid G)\) 与参考
\(\mathcal R=\Sigma^S\rho_T\prod_j\alpha_j\prod_l\zeta_l\)，写 \(d_{\cdot}\) 为对应投影的 KL，\(Z'=(S,Y)\)。每个 \(e^{h_{jl}}\) 对参考在 \(Y\) 上积分为 1。参考下给 \(Z'\) 后是乘积，按 [SH13](math_tools/handoffs/2026-12-15/physical-shield191/README.md) 两次条件熵次可加有
\[
 \begin{split}
 E_Q\sum_{jl} h_{jl}
 &\le \sum_{jl}d_{Z'A_jB_l}\\
 &\le d_{Z'AB}+(p-1)d_{Z'A}+(m-1)d_{Z'B}+(m-1)(p-1)d_{Z'}\\
 &\le E_Q\left[J_0+h+pL_A+mL_B+
 (p-1)r_A+(m-1)r_B+(m-1)(p-1)r_C\right]+D\log(1/\pi).
 \end{split}                                                                 \tag{CP27}
\]
最后一行逐个用限制事件的投影密度至多 \(1/\pi\) 乘原投影密度。每一有限裸格上真密度严格正且有界，所用参考取真实条件核。令 \(G\) 为方括号小于 \(\sum h_{jl}-Ds\) 的事件，则 \(\pi\le e^{-s}\)。还可按 EX 的独核作无截尾加强。将方括号记为 \(F\)，换 \(Q\) 为任意相对原投影 \(\Sigma^{S,Y,A,B}\) 绝对连续的概率，CP27 最后用数据加工将每次投影费换作 \(D_{\rm KL}(Q\Vert\Sigma^{S,Y,A,B})\)。取最优指数倾斜即得
\[
           E_\Sigma\exp\{(\textstyle\sum_{jl}h_{jl}-F)/D\}\le1.
\]
利用
\[
                      J_1=J_0+h-r_A-r_B+r_C                                   \tag{CP28}
\]
并在第一式中**精确消去** \(h_{11}\)，即得 CP26。

若横、竖都只留中央小段，所有延长段都给 \(C\)，此时改取
\(\alpha_j=P(A_j\mid S),\ \zeta_l=P(B_l\mid S)\)。
给 \(T\) 后 \(Y\) 同 \((A,C)\) 沿 \(t\) 分开，同 \((B,C)\) 沿 \(v\) 分开，故仍有 \(r_A,r_B,r_C=o_\Sigma(1)\)。这里中央段须各比 \(Y\) 的相应投影宽固定余量，窄于最内对墙之间的开口。CP25–28 的证明保留，给出
\[
 \boxed{\quad
 J_0+pL_A+mL_B\ge (D-1)\ell-O(D\sqrt\ell),\qquad
 J_1+pL_A+mL_B\ge D\ell-O(D\sqrt\ell).
 \quad}                                                                       \tag{CP29}
\]
此处 \(L_A,L_B\) 是同向条件联合表相对本向真条件边缘积的对数密度。条件已增加，两者不再由 CP23 保证小。单独仍有 \(J_1\ge\ell-O(\sqrt\ell)\)，用 \(J_0\ge-s\) 除去至多 \(e^{-s}\)，再用 CP28 即得。取固定个或多项式个预定布局，若共用最外框且各近积误差之和趋零，概率结论可在同一根上使用。

## 6　有限边界检验

以下各例只检验概率步骤，不是 Wilson 实现。

* **五组同余。** 在模 \(q_0\) 上，四个独立均匀数，加一个使五数和为零的数，以小概率 \(\epsilon\) 整表改取独立均匀。任意四组是独立均匀，满足校验时 \(\mathcal C=\log[(1-\epsilon)q_0+\epsilon]\)。五组有效作用的阶数不能从其真子集联合边缘读回。给前四数的真值后，剩一数的条件分布仍严格正。
* **一个组合的损失可达。** 取 \(Y\) 和 \(U_{jl}\) 独立均匀模 \(q_0\)，横墙给第 \(j\) 行 \(U\)，竖墙给第 \(l\) 列 \(Y-U\)。任一对恢复 \(Y\)，单向各为独立乘积且不读 \(Y\)。给空公共记录时 \(J_0=(mp-1)\log q_0,\ J_1=mp\log q_0\)。可给各交点另加独立公共变量。
* **为何要保留 CP29 的两项。** 取 \(Y,a_j,b_l,c_{jl}\) 全部独立均匀，\(d_{jl}=Y-a_j-b_l-c_{jl}\)。横墙给 \(a_j\) 和 \(c\) 的本行，竖墙给 \(b_l\) 和 \(d\) 的本列。单向整墙满足完全乘积，任一对仍恢复 \(Y\)。把所有 \(c,d\) 公开，只留 \(a,b\)，则给公开资料后知道所有 \(a_j-a_1,\ b_l-b_1,\ Y-a_1-b_1\)。\(a_1,b_1\) 仍独立均匀。故 \(J_0=0,\ J_1=\log q_0\)，\(L_A=(m-1)\log q_0,\ L_B=(p-1)\log q_0\)。连 \(Y\) 对给定公共资料的每一整向独立都不变。对每个有限表混入任意小独立噪声可得严格正表，原支持上的密度比连续回到所列值。不宜把精确恢复和严格正性同时写成假设。

## 7　离物理上端还缺什么

CP7 和 CP26 把可辨的一次变号权无界，分别压到固定分离的五组有效作用正尾、给已知短段后两组不交的原墙信息密度。前者需在 \(\Sigma\) 下正尾紧，或接 CP20 在 FC18 正测度上控制总质量。后者只需对正概率的读数作上端，例如在给 \(S\) 的条件联合表上一范误差小于 \(\delta\) 且有余量、对数秩为 \(o(D\ell)\) 的真实构造。若不知 \(W\)，两处可预排布局和阈值菜单，再沿反证子列选择。两个条件是可分别尝试的充分输入。没有证出其中任何一个在原提取上成立；即使某个 \(Y,\delta\) 上 \(W\) 有界，也不能将不辨号的权、全零动量重数或其它 S1 分支一并划掉。

* 概率部分允许任意正表，不能靠它把紧致 \(U(1)\) 或三色 Maxwell 排除。三色中的人为叉积不等于真实伴随运输。方盒 \(x=Y_{\rm box}\) 的自由纵模 \(Y_{\rm box}E=2\pi\) 与固定横宽后 \(x\to\infty\) 的 \(Y_{\rm box}E\to0\) 分开。
* 斜切比较使用原单面转移与读号条件。没有给出纯规范作用独有且排除伴随 Banks–Zaks 或热边界 \(\mathcal N=4\) 共形行为的反向估计。中心扭转只提供一个实验。固定有限物理盒临近 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界点也没有被这一实验排除。
* 一切积分在原格先取，给公共值后按真条件律计费。CP11 随裸面积发散，不能把它当成红外上端。没有用 \(O(1/\beta)\) 的裸格伪质量、辅助扩散或自由双模替代物理谱隙。三座冻结底座及原七件未动。

## 8　复算与交叉审计

[check.py](math_tools/handoffs/2026-12-15/physical-contact192/check.py) 按 24 个正混合表独立对照五维积分与角点和，逐项生成 52 种分区。在 124 张真子集表、19,800 个开关读数、28,468 个公开延长段反例原子、288 张非独立公共条件表、478,824 个投影基本面情形及 10,416 根框边上复算。浮点求积只作交叉检验，正文积分等式由微积分给出。[Audit.lean](math_tools/handoffs/2026-12-15/physical-contact192/Audit.lean) 有 25 条有限代数引理。从项目根分别对四目录的 check.py 运行以下命令，末项要求已有 Lean 4.32 和只读 Mathlib 缓存。

~~~bash
for route in contact cavity detour elbow
do
    OPENBLAS_NUM_THREADS=1 python3 -IB "math_tools/handoffs/2026-12-15/physical-${route}192/check.py" --lean
done
~~~

四路分别为 25、65、56、82 条，共 228 条，警告作错，只许可标准公理。Lean 没有覆盖谱前提、TV 极限、复延拓、DLR 或四维物理解。诺特核查 FCV 双桥和 CP 拓宽，EX 核查 DD 同根增量和 CP 条件计数，狄拉克核查 NE 延拓与 CP 开关，主控复查上述各路和几何限序。定稿分别补上 NE 的入层时间键、FCV 的补抽端、DD 的普通与筛选分母、CP 的同号校准与同向相关。未开新生产链。

2026-12-20 的 11 路候选核对含 [OpenAI 原仓 25d68c0 变更表](https://github.com/openai/math/blob/25d68c071b4859f800ddbe07a3d51f37830104d2/history.md)、SDPB 8524206、Anthropic 与 DeepMind 的平台记录、INSPIRE 和 arXiv。新增数学稿未提供本轮 Wilson 输入。[Tsuneo Suzuki 的作者稿](https://arxiv.org/abs/2612.28122) 讨论平滑定规和粗粒化后的单极流，给出数值尺度行为。若取作 DD 的候选记录，最小检验是同一端框的中心翻转前后读数是否能改变，以及给记录后对真实方向的剩余误差。只有尺度拟合或读中性密度，不足以控制 DD 的中心奇条件转移或 CP20 的上尾。没有把这些候选列为证明前提。
