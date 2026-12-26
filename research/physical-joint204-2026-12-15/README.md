# 第 204 轮　同一热列、任意正宽缺口和多口联合重抽

2026-12-26。接 [第 203 轮 SL](math_tools/handoffs/2026-12-15/physical-slit203/README.md)。[限序和分工](math_tools/handoffs/2026-12-15/physical-joint204/INPUT.md)　[原片得分 NS](math_tools/handoffs/2026-12-15/physical-score204/README.md)　[换轴开段 EA](math_tools/handoffs/2026-12-15/physical-arms204/README.md)　[真外场 DG](math_tools/handoffs/2026-12-15/physical-global204/README.md)。

本轮分开两个问题。第一，原四维场沿狭长区演化时，能否保住一枚可从单片读出的高熵编号？第二，先把片外积分、只让片上缺口演化时，如果同一热列丢失，哪些原场量必须同时异常？

* 在第 203 轮的消失分支，沿长轴删去事前任选的**正**物理宽度，哪怕随管长比任何指数还小，余片也几乎不能猜中编号。若辅助时间乘活动宽度之和为 \(o(1/T)\)，全四维场上同一编号的失配趋零。编号可选到热熵率，允许按已读边选择最后不读的一口。这里先定宽，后细化。
* 对只在原片上的单位系数更新，给出另一个检验。以 \(g\) 为口宽，\(q\asymp T/g\)。若失配为正且每口边际得分二矩有界，在**真实四维条件律**里随机重抽 \(O(g)\) 比例的口，就必须看到有指定符号的热列差与电面力差交叉配对。两项各自的阶还需联合二矩上端。低于 \(c/g\) 阶的联合项解释不了这笔配对。可让外部试验完全避开第一项中的条件预测。精确式见 JM12–24。
* 不预设得分二矩有界时，给出自适应截断和可失败的替代检验。NS 另给必要的低窗、可用噪声精度和积分协方差。DG 处理一次打开许多口的全场问题。三种动力学的反向都没有在原物理提取上闭合。

## 1　限序、几何、同一张片

沿 [WN §1](math_tools/handoffs/2026-12-15/physical-window202/README.md)、[SL §1](math_tools/handoffs/2026-12-15/physical-slit203/README.md) 和 EA §1 的同一历史。基本表示 \(SU(2)\)，原四维各向同性 Wilson，正边概率 Haar，正面实半迹，真时间键和 Gauss 约束完整保留。普通全尾 S1、标准空间 \((4,8,32)\) 的 \(X_m\) 有界、压力沿共同提取有正峰。除非只写有限格恒等式，采用 EA §1 的首分量单片消失分支。用 \(u_m=2^mu_0\) 作长度单位，工作圆 \((t,x,y,z)=(4,T,8,32)\)，时间周有 \(N\) 步。先给定 \(T\) 下有限物理菜单、余量和精度，取原充分晚外盒与其中充分细的相容格，再增层，最后增 \(T\)。\(o_*(1)\) 在每个固定菜单的前述内限和层限消失。整格时空坐标按正余量内取整。任意预定正宽都不能解释成始终只剩一根裸边。

设 \(S\) 是沿 \(t\) 首根归一的一步转移，\(S\phi_i=z_i\phi_i\)，\(K_j=\operatorname{Tr}S^j,\ K=K_N,\ R=K_{N/2}/K\)。原圆律为 \({\bf P}\)，真片 \(U=X_0\) 的边缘为 \(\pi\)。记
\[
 \pi(u)=d_N(u)^2/K,\quad d_N(u)^2=S^N(u,u),\quad
 F_i(u)=z_i^{N/2}\phi_i(u)/d_N(u),\qquad p_i=z_i^N/K.
 \tag{JM1}
\]
取整重根。等距后 \(F(u)(v)=\sqrt K S^{N/2}(u,v)/(d_N(u)d_N(v))\ge0\) 在 \(L^2(\pi)\) 上逐 \(u\) 单位化。沿用 DAP32–38、SL2，
\[
 E_\pi F\otimes F=\operatorname{diag}p,\quad \gamma T\le\log K\le CT,\quad
 \log R\le CT,\qquad
 E\|F(U)-F(X_j)\|^2\le12\delta_j,\quad
 \delta_j=K_{N-j}/K-1\le e^{2j\log R/N}-1\quad(0\le j\le N/2).
 \tag{JM2}
\]
下文的时间 \(cN^2\) 或 \(sN\) 都在生成元含 \(\beta^{-1}\) 的辅助过程中计。物理格距始终由上述 \(N\) 给出。

## 2　全场更新的活动宽度

先在原四维律上做任意事前规定次序的有限串。第 \(i\) 次用固定的逐边速率 \(0\le v_{i,e}\le1\)，其支撑沿 \(x\) 投影在总宽 \(w_i\) 内，允许多段并。时间 \(c_iN^2\)，每段生成元为 \(\beta^{-1}d_{\bf P}^*v_i d\)。跨界边另多算常数栏。以 \(\Lambda=\sum_i c_i w_i\)，\(U'\) 为全串后的原片。取 \(0<\nu\le 1/T,\ l=\lfloor\nu N\rfloor\)。用 WN13 的同一个平滑列 \(B_l\)，由 \(x\) 平移等变，
\[
 E\|F(U)-B_l\|^2\le36\delta_l,\qquad
 \sum_i c_iN^2\beta^{-1}E\|\sqrt{v_i}\,dB_l\|^2
 \le \frac{192N^2\delta_1}{lT}\sum_i c_i(w_i+O_i(N^{-1})).
 \tag{JM3}
\]
这里的右端只按无条件平移分摊。WN48 用同一个 \(B_l\) 对这串正自伴收缩作望远镜，故始末平方差至多为 JM3 第二项的四倍。两端都取 \({\bf P}\)，换回 \(F\) 得
\[
 D_{\rm full}=E\|F(U')-F(U)\|^2
   \le C(T\nu+\Lambda/\nu)+o_*(1)
   \le C'\min(1,\sqrt{T\Lambda})+o_*(1).                \tag{JM4}
\]
最后一步只在 \(0<T\Lambda\le1\) 选 \(\nu=\sqrt{\Lambda/T}\)，其余用平凡界，零速单独取极限。若最后再平移真实时间 \(a\)（周长 4 作单位换算），再付 \(O(T|a|)\) 的平方差，只要求 \(T|a|\le1\)。证明用 JM2 和更新后的平稳性。没有给状态依赖的随机更新次序这个结论。

## 3　一枚硬编号，任意多种保留口

这是把 EA7–15 用在 JM4 所需的量词。取 \(s=4\)。让 \(A\) 是在 \(U\) 上读出的整个记录。允许独立币。事前给定有限组缺口 \(G_i\)，宽在 \((0,T/8]\)，留出正的内余量。按已读边选下一批，最终至少一个口未读，取第一个未读口并把该口外的全部原片补给。即对每个私币值，报口 \(i\) 和记录落在任一集合这一事件只看该口的余片。这不是看完全片后再删去最便宜的一口。

令 \(V=X_d\) 距 \(U\) 真时间 \(d>0\)，可按 \(T\) 任意小地先定。**存在至多 \(r\) 份次概率 \(\sigma_j\) 在 \(V\) 上，总和不超过 \(\pi\)，与读法无关**，使得每种上述读法都有概率 \(Q_{j,A}\) 满足
\[
 \left\|{\cal L}(A,V)-\sum_{j=1}^r Q_{j,A}\otimes\sigma_j\right\|_{\ell^1}
       \le C e^{-cT}+o_*(1).                                     \tag{JM5}
\]
对连续测度用总变差范数，概率间 TV 为其一半。理由是 EA10 在两片作同一小移动后，用同一墙标记 \(J\) 给出每口在每非零类中的真实乘积逼近。只需移动第一片，另一片仍在外部。把第一片的比较底换成给 \(J=j\) 的**完整第一片**律再投到各口的余片，边缘误差至多原误差。于是可以在该完整律上实施整套自适应读法。只对最终 \(i\) 求和，精度先除以候选数，零标记只丢一次。取 \(\sigma_j={\cal L}(V,J=j)\)。最后按 EA12 把无条件真两片移回，误差由正隙之间的核差控制。有限精度版本可要求总额外误差任意小。若以一列菜单取极限，按 EA §2 的反证取子列。没有把一个固定的 \(e^{-cT}\) 在候选数上求和。

记 \({\cal R}_\theta=-\log\sum p_i^{1+\theta}/\theta\)，其中分子为 \(-\log(\sum p_i^{1+\theta})\)。按 NG59–61 选慢对角，\(m_0\to\infty,\ m_0\le T^{1/8},\ w=2C_0T/m_0,\ \theta\asymp m_0^{-1/2}\)，\(C_0 T\) 上控热 Shannon 熵。取
\[
 k={\cal R}_\theta-2w/\theta,\quad
 M=\lfloor\exp(k-4w-m_0\log2)\rfloor,\qquad
 \log M=(h_*+o(1))T,\quad h_*=A(4)-4A'_+(4).
 \tag{JM6}
\]
\(A(s)\) 为 NG60 的换轴首指数。固定精细有限分割逼近 \(F^2\) 的格概率，用 \(m_0\) 张独立指数时钟表取赢家元组、独立均匀散到 \(M\) 个编号，见 NG62–69。选择一张确定的整表，记输出为 \(I\)。可令
\[
 \sup_{\rm 读法}\operatorname{TV}({\cal L}(A,I(U)),{\cal L}(A)\otimes{\rm Unif}_M)
                 \le C_r(e^{-w}+e^{-cT})+o_*(1).
 \tag{JM7}
\]
这里允许看过已公布的编号规则后再选读法。具体核查如下。对每份 \(\sigma_j\) 留 NG62 好集，损失总质量 \(\le e^{-w}\)。在好集上用 NG63，条件于两输入的共同赢家概率至多 \(F\) 两列内积的 \(m_0\) 次幂，加可任意小的有限分割误差。由于 \(\sigma_j\le\pi\)，低谱协方差的平方迹至多 \(e^{-k}\)。因此散号前留下的次概率碰撞率，平均至多
\[
           2^{m_0-1}(e^{-k}+e^{-m_0w})+o_*(1).                   \tag{JM8}
\]
乘 \(M\) 再开方，付 \(O(e^{-2w})\)。求和仅有 \(r\) 次。JM2 和 NG69 给 \(E_{\rm 表}\Pr(I(U)\ne I(V))\le C m_0\sqrt{Td}+o_*(1)\)。事先选 \(d\) 使这一项 \(\le e^{-2w}+o_*(1)\)。这些都与读法无关。选表后在 JM5 先代 \(I(V)\)，再在真两片上代 \(I(U)\) 即可。

同一表还能对至多 \(e^{\kappa T}\) 条预定平稳更新同时满足
\[
 \Pr\{I(U')\ne I(U)\}
       \le C m_0 (T\Lambda)^{1/4}+e^{-\kappa T}+o_*(1).
 \tag{JM9}
\]
这里 \(\kappa>0\) 充分小。确实 NG69 的期望界和 DR19–21 的跨组换钟给失率方差至多 \(8m_0/K+o_*(1)\)。三倍 \(\kappa<\gamma\) 即可与 JM7 的 Markov 选表相交。若预定更新的 \(T\Lambda=o(1)\) 一致成立，取 \(m_0\) 增长得足够慢。例 \(c_1=e^T,\ w_1=e^{-3T}\)，活动区可贯通整个真时间圆。若只需一条预定链，直接用两种误差的期望选表亦可。JM7–9 给
\[
 \Pr\{\widehat I(A)=I(U)\}\le M^{-1}+o(1),\qquad
 I_{\rm Shannon}(I(U);I(U')\mid A)\ge (h_*-o(1))T                 \tag{JM10}
\]
（第二式用 Fano 和有限字母熵连续性）。这里给的是初片的余片，**没有给完整四维外场**。也没有说给 \(A\) 后的转移核是片边缘扩散。若要以辅助轨迹记录帮选缺口，须重新验证 JM5 的可读性。对于 \(g\asymp T^{-1/3}\)、时长 \(cN^2\) 且 \(c\) 固定，JM4 不给小失配。

## 4　先积分外场时的交叉配对

下面是每个有限原格上的式子。只用 JM2 的最后一式和真分部积分，不用 EA。选 \(q\) 个缺口 \(G_i\) 在 \(U\) 上，要求**没有一个作用面同时读两个口**，如 \(q=\lfloor T/(3g)\rfloor\) 个宽 \(g\) 的等移口，细格后跨界边均收入口内。给定全部未删原边的 \(\sigma\) 代数 \(\mathcal E\)，缺口内部按原 Wilson 条件独立。各口内部允许一切磁相互作用。单个口在片上按 \(\pi\) 的边缘更新一般并不具此独立性。

按 SL18–19 取有限热谱 \(I_0=\{i:-N\log z_i\le2\log R+2T\}\)。写
\[
 Z=F_{I_0}(U),\qquad Y=F_{I_0}(X_1),\qquad B=E[Y\mid U].
\]
于是 \(\|Z-Y\|_2^2\le12\delta_1,\ \|Z-B\|_2^2\le12\delta_1\)。\(Y\) 是 \(\mathcal E\) 可读。用 SL23、NS2 的同一个 \(T_i,J_i,\eta\)，\(s>0\) 固定，
\[
 L_i=(N/\beta)d_i^*d_i,\quad T_i=(1+sL_i)^{-1},\qquad
 J_i=\sqrt{sN/\beta}\,d_i T_i B,\quad
 \eta=q^{-1}\sum_i\langle B,(I-T_i)B\rangle.                    \tag{JM11}
\]
\(d_i^*\) 按 \(\pi\) 取，内积含期望与全部热列。每口单独跑 \(e^{-sL_i}\) 的平均热列失配平方根至多 \(2\sqrt\eta+2\sqrt{12\delta_1+e^{-T}}\)（SL26）。这些量不取决于是否选用 JM6 的散号。

对 \(J_i\) 用全场加权伴随 \(\delta_{\bf P}\)，沿 \(G_i\) 收缩，得输出向量
\[
 D_i=\beta^{-1/2}\delta_{\bf P}J_i
      =\frac{B-T_iB}{\sqrt{sN}}-C_i,\qquad
 C_i=\beta^{-1/2}J_i(s_{\bf P}-\bar s),\qquad
 \bar s=E[s_{\bf P}\mid U].                                       \tag{JM12}
\]
\(s_{\bf P}\) 是含真实时间键的原作用负梯度在片内的分量，第二项中同片磁力逐点消去。\(C_i\) 是 NS3 所用的两侧电面力波动经流收缩。定义
\[
 D=q^{-1}\sum_iD_i,\quad C=q^{-1}\sum_i C_i,\quad
 M=q^{-1}\sum_i\|D_i\|_2^2,\quad M_* =T\|D\|_2^2 .
\]
这里和下文的 \(M\) 为二矩，与 §3 的编号数分开。由 \(E[C_i\mid U]=0\)，
\[
 M\le q^{-1}\sum_i\|C_i\|_2^2+(sN)^{-1},\quad
 M_*\le T\|C\|_2^2+T/(sN),\qquad M_*\le TM .                      \tag{JM13}
\]
原始 \(D_i\) 在给口外全部变量后均值为零。令 \(\Pi_i\) 为据此单口重抽的条件投影，则
\[
 \Pi_iD_i=0,\qquad
 \sqrt{sN}\langle B-Y,D\rangle=\eta,\qquad
 \left|\sqrt{sN}\langle Z-Y,D\rangle-\eta\right|\le\sqrt{12\delta_1}.
 \tag{JM14}
\]
最后一式要先条件到 \(U\)，以 \(B-T_i B\) 与 \(Z-B\) 配对，不能直接乘可能很大的 \(\sqrt{sN}\|D\|_2\)。将 \(D\) 换成 \(-C\) 后再损至多 \(\sqrt{12\delta_1}\)。

## 5　哪些联合项不可缺

给 \(\mathcal E\) 后的乘积结构使 \(\Pi_i\) 两两交换。**全场**中取正交分解
\[
 P_S=\prod_{i\in S}(1-\Pi_i)\prod_{i\notin S}\Pi_i,\quad
 f=\sqrt{N/T}\,(Z-Y),\quad
 e_k=\sum_{|S|=k}\|P_S f\|_2^2,\quad
 m_k=q^{-1}\sum_i\sum_{|S|=k}\|P_SD_i\|_2^2 .
 \tag{JM15}
\]
这里 \(S\) 为指标子集，与 JM1 的转移算子分开。令 \(C_0'\) 满足 \(\sum e_k\le12N\delta_1/T\le C_0'\)，\(\sum m_k=M\)。因 \(P_SD_i=0\) 除非 \(i\in S\)，保留同一子集上的**全部**交叉项有
\[
 \sum_{|S|=k}\|P_S D\|_2^2\le(k/q)m_k,\quad
 \left|\eta-\sqrt{sT}\sum_{S\ne\varnothing}\langle P_S f,P_S D\rangle\right|
 \le\sqrt{12\delta_1},\qquad
 \eta\le\sqrt{sT/q}\sum_{k=1}^q\sqrt{k e_k m_k}+\sqrt{12\delta_1}.
 \tag{JM16}
\]
第一式是在每个 \(S\) 上至多有 \(k\) 个向量，未假定各 \(D_i\) 独立。特别若 \(\eta\ge\eta_0>0\)，在 \(M\le M_0<\infty\) 时，所有 \(k\le \lfloor c q/T\rfloor\) 的总配对绝对值（乘 \(\sqrt{sT}\) 后）至多 \(\sqrt{s c C_0'M_0}\)。选 \(c>0\) 使它小于 \(\eta_0/4\)。在 \(q\asymp T/g,\ g\to0\) 时，这排除了靠固定阶或 \(o(1/g)\) 阶的联合项支付失配。无 \(M_0\) 时可用 \(c q/(T M)\) 为阶数，\(M=0\) 时原配对已为零。

该结论不要求真的枚举子集。把每个口以概率 \(h\in(0,1]\) 独立标出，标出的按真实外部条件完全重抽；同一试验中两份读数用同一批新边。转移为
\[
 R_h=\prod_i((1-h)I+h\Pi_i)=\sum_S(1-h)^{|S|}P_S .
 \tag{JM17}
\]
对 \(k\ge1,\ k(1-h)^{2k}\le1/(2h)\)。由 JM16，
\[
 \left|\sqrt{sT}\langle f,R_h D\rangle\right|
 \le \sqrt{\frac{s C_0'T M}{2 q h}}.                              \tag{JM18}
\]
\(h=1\) 时左端为零。以 \(U',C_i'\) 表该次重抽后在同一原场上重新算出的量。新旧两端都是真平衡。由自伴性与 \(\|(I-R_h)(D+C)\|_2\le1/\sqrt{sN}\)，得到
\[
 \boxed{\left|\eta+
    \frac{\sqrt{sN}}{2}E\,\langle Z-Z', C-C'\rangle\right|
        \le \sqrt{12\delta_1}+\sqrt{s C_0'T M/(2qh)}+\sqrt{12\delta_1}.}
                                                                    \tag{JM19}
\]
这里 \(C'\) 的 \(J_i\) 和 \(\bar s\) 均用新片重算，原 \(\mathcal E\) 不变，\(Y\) 在差中精确消去。JM19 左边直接读热列 \(Z\)，无需读 \(B-Y\)。构造 \(J_i\) 仍需解 JM11，不能把真实条件场替成另一个独立无条件场。

令 \(h=\min(1,H T M_0/q)\)，\(H\) 充分大。若 \(M_0=0\) 无须检验。对 \(h<1\) 用 JM18，\(h=1\) 用其精确值。若 \(\eta\ge\eta_0\)，则
\[
 -\sqrt{sN}\,E\langle Z-Z',C-C'\rangle\ge\eta_0,\qquad
 N E\|Z-Z'\|^2\, E\|C-C'\|^2\ge\eta_0^2/s .                        \tag{JM20}
\]
取足够细格。于是每口二矩有界时，期望仅需重抽 \(O(T)\) 个口，在巨大菜单中只占 \(O(g)\)。可把 \(M_0\) 换成任意事前二矩上包，或逐有限格按确定性真二矩选 \(h\)。不可按本次样本的得分选币。

两种分量分别有
\[
 E\|Z-Z'\|^2\le 2 C_0'T/N,\qquad
 E\|C-C'\|^2\le2M_*/T.                                            \tag{JM21}
\]
第二式用给 \(U\) 后中心化及 JM12 的正交。**仅当 \(M_*\) 也有统一上端**时，JM20 才直接迫使这两项分别为 \(\asymp T/N,\asymp 1/T\)。第一项的下端可改为整列 \(F\)，投影截短只会使差变小。于是可先只测完全重抽造成的热列变化，若归一后很小，则正失配须付出很大的跨口力二矩。没有把每口的上端当成 \(M_*\) 的上端。

## 6　联合重抽和低精度电场可同时使用

在新旧两片上共用一份 NS5 对齐的 \(X=\sqrt\beta(V_++V_-)\)。时间键属于 \(\mathcal E\)，所以 \(X\) 不动。独立给一份 \(R_v=vX+\sqrt v G\)，标准高斯 \(G\)。以 \(\widehat X=E[X\mid U,R_v]\) 代 \(X\)，定义
\[
 \widehat C=q^{-1}\sum_i J_i(\widehat X-E[X\mid U]),\qquad
 E\|C-\widehat C\|^2\le 1/(4qv).                                  \tag{JM22}
\]
各 \(J_i\) 在口外补零，并预投到球切空间。给 \(U\) 后以 \(R_v/v\) 作线性试预测，NS23 和 \(\|\sum_i J_i\|_2^2\le q/4\) 即可。给新片后照算，保留同一 \(R_v\)，因为重抽用的私币与高斯独立。不是先给高斯改权再改变原电场。在增广空间，\(R_h\) 不动高斯，仍为同一正收缩。JM19 同时替换两端的额外绝对误差至多
\[
 \sqrt{sN}|\langle Z-Y,(I-R_h)(C-\widehat C)\rangle|
     \le \sqrt{s C_0'T/(4qv)} .                                   \tag{JM23}
\]
故 \(h=H T/q,\ v=H T/q\)，\(H\) 充分大固定，若 \(M\le M_0,\ q/T\to\infty,\ \eta\ge\eta_0\)，则
\[
 \boxed{\quad -\sqrt{sN}\,E\langle Z-Z',\widehat C-\widehat C'\rangle
                                      \ \ge\eta_0 .\quad}          \tag{JM24}
\]
只给整组读数一个很低的**逐坐标**精度，坐标数仍可发散。新旧片上的真后验不同。条件于 \(U\) 的均值项不能因 \(X\) 不动而消去。JM22–24 并未消掉 JM11 的原片求解。若 \(M\) 无统一上端，取 \(h\le1\) 使 \(TM/(qh)\) 足够小，或取 \(h=1\) 并用 JM18 的零值，\(v\) 仍只需 \(H T/q\)。

### 6.1　避免把二矩上端当成前提

\(M\) 无统一上端时，还可在同一试验按尺度反推它。写
\(G(h,v)=-\sqrt{sN}\,E\langle Z-Z',\widehat C-\widehat C'\rangle/2\)。
只要 \(0<h<1\)，JM19、23 给
\[
  M\ \ge\ \frac{2qh}{s C_0'T}
    \left[|\eta-G(h,v)|-2\sqrt{12\delta_1}
                 -\sqrt{s C_0'T/(4qv)}\right]_+^2 .               \tag{JM25}
\]
若 \(h\) 预定为 \(g^\alpha,\ 0<\alpha<1,\ q\asymp T/g\)，低精度配对又趋零，固定正失配迫使 \(M\gtrsim g^{\alpha-1}\)（\(v=H T/q\)，常数按失配选）。更强的是任取 \(0<h_1<\cdots<h_b<1\)，令
\(A(h)=\sqrt{sT}\langle f,R_hD\rangle\)。对任何实系数 \(a_\ell\) 有
\[
 \left|\sum_\ell a_\ell A(h_\ell)\right|^2
 \le \frac{s C_0'T M}{q}
       \max_{1\le k\le q} k\left|\sum_\ell a_\ell(1-h_\ell)^k\right|^2 .
                                                                    \tag{JM26}
\]
逐阶用 JM16 再 Cauchy。\(A(0)\) 和 \(G\) 的关系由 JM14、23 给出，替换误差按绝对系数和付。此式允许预先针对一组可实现的重抽率选多项式，不能把各次的同一 \(M\) 当作独立资源。

## 7　界限和反查

* 给 \(q\) 个独立符号，取随机均匀 \(k\) 子集作外部，\(f\) 取子集符号积，子集内 \(D_i=\sqrt{q/k} f\)，其余零。则 \(\Pi_iD_i=0,\ M=1,\ D=\sqrt{k/q}f\)。JM16 第一式、第二个上界和 JM26 都能在单阶取等。\(k\asymp q/T\) 时 \(h=o(T/q)\) 看不到固定份额。取 \(k=q\) 则 \(M_*=T\)，只给 \(M=1\) 确实不够。此例仅测投影代数，没有给 Wilson 的流方程或相容热谱。
* 真四维只有 \(\mathcal E\) 条件下的各口重抽是乘积。先积分外场，两个不共面的口也可经其它边相关。单片单位速度、完整四维动力学和另给整个带的压缩动力学不能互换。EA 消失假设用于 JM5–10，JM11–26 无需该假设。
* 热列由正传递给出，有限格分部与正交分解不区分紧致 \(U(1)\)、三色 Maxwell 或共形红外通道。未给无质量理论违反的物理上端。保留有限短边可能穿过 Ising 临界的情形，未假设全区一致混合。方盒 \(x=Y\) 的自由纵模乘 \(Y\) 为 \(2\pi\)，固定 \(Y\) 增 \(x\) 则趋零。辅助时间、裸格高频变慢和真实物理正隙分开。这里未用上述比较排掉任一物理相。
* [NS](math_tools/handoffs/2026-12-15/physical-score204/README.md) 的必要低窗在双邻片上，权可随细化消失。[EA](math_tools/handoffs/2026-12-15/physical-arms204/README.md) 的任意小口在内限以前选，不能随裸格缩到一根边。[DG](math_tools/handoffs/2026-12-15/physical-global204/README.md) 从全管消失迫出同时打开许多口时的正损失，单口 JM4 不与之冲突。
* 复算用同目录 `python3 -IB check.py --lean`，四份程序分别在各自目录运行。Lean 只核列出的标量及有限和。GitHub 本次对照的六条 Astra Pro 支线与 [第 200 轮记录](math_tools/handoffs/2026-12-15/physical-memory200/ASTRA.md) 的固定头相同。工具源复查见 [记录](math_tools/handoffs/2026-12-15/physical-joint204/WATCH.md)。未开新链，未改冻结库。尚需原场给 JM24 的上端或 NS 方向的统一限制，以及全场长滞后的正判别。未证低温费用或有限纵长 32 门槛。
