# 第 269 轮　全部横长共用一个非负热向量

2026-12-28，式号 ALV。[支配率](math_tools/handoffs/2026-12-15/physical-alcove269/Rate.md) · [接缝](math_tools/handoffs/2026-12-15/physical-alcove269/Seam.md) · [复算](math_tools/handoffs/2026-12-15/physical-alcove269/check.py) · [有限引理](math_tools/handoffs/2026-12-15/physical-alcove269/Audit.lean) · [口径](math_tools/handoffs/2026-12-15/physical-alcove269/INPUT.md)

**必要条件。** 第 268 轮把单底漏列限制到一张有限候选表。现在每一条仍有可能的候选，须由同一条非负单位向量支付所有长度和读数的支配。比较可逐点做，允许再由一端真墙挑选子事件。向量在横首部内，能量至多为普通压力的左切线截距。这里先证明每一条弧上最大的支配核真实存在，再用所有长度的核反复作用于同一个端点。没有把相邻两段假定成相互独立。

## 1　同一份普通记录

原四维各向同性基本表示 \(SU(2)\) Wilson 格。正键概率 Haar，反向取逆，每张正面一次 \(\beta(1-\operatorname{ReTr}U_p/2)\)，真实时间键全积，保留 Gauss 全迹、整数动量、通量和重数。沿 [CNY1–2、9、16](math_tools/handoffs/2026-12-15/physical-canopy268/README.md) 与 [SH1–7](math_tools/handoffs/2026-12-15/physical-canopy268/Column.md) 的同一裸史、指定相与共同四体积扣除。普通全尾 S1 在标准空间 \(4,8,32\) 的热概率有 \(X=(\sum p_i^2)^{-1}=O(1)\)、\(X\sum p_i(Xp_i-1)^2=O(1)\)。加 [GLR1–3](math_tools/handoffs/2026-12-15/physical-gallery266/README.md) 的 DAP10 正峰和全部横首分量 BU28。量长单位 \(2^j u_0\)，\((t,x,y,z)=(4,T,8,32)\)。有限正长菜单及相容整格先定，取晚外盒中各自充分细格的原限，再升物理层，合记星限 \(*\)。可用共同保尾超滤。采样数、网密、缩宽、增横长均在相应星限后另取。下文不把真时间轴与横轴两套归首互换。

沿 \(x\) 的正热空间为 \(\mathcal H_4\)。\(B_b=e^{-bH}\) 已沿 \(x\) 归首，\(H\ge0\)，\(Z_T^x=\operatorname{Tr}B_T\)。在每个不交理想 \(H_j\) 中有非负单位首列 \(\xi_j\)，\(H\xi_j=a_j\xi_j\)，该理想内首值简单。[LZG3–10](math_tools/handoffs/2026-12-15/physical-lozenge265/README.md) 给分解。令 \(R=R_4\) 为 [RFL1–3](math_tools/handoffs/2026-12-15/physical-glide264/README.md) 的首部，它是保正正交投影，约化热步与全部物理平移。活动指 \(R\xi_j\ne0\)。固定任意 \(a_i=0\) 的列。漏列指 \(P\xi_i\ne\xi_i\)，\(P\) 是 [S17、24](math_tools/handoffs/2026-12-15/physical-ribbon267/Single.md) 的单底高分投影。**仅在调用 CNY17、19 时使用漏列。**

横段 \(I=(0,b)\)，读严格位于段内部的任意有限个互异时刻上的空间行。每次有固定正余量，菜单加密时不要求余量一致。允许行内所有原键及所有行的任意联合词 \(0\le G\le1\)，可逐格变化。写 \(V_G\) 为横开核压到热空间，沿横首根计价。参考 \(Q_{i,b}\) 是 [EA3](math_tools/handoffs/2026-12-15/physical-arms204/README.md) 的同一行律的独立乘积。此处行没有绕满 \(x\)。有
\[
 0\le V_G\le B_b,\qquad
    V_G|_{H_i}=Q_{i,b}(G) B_b|_{H_i} .                            \tag{ALV1}
\]
本文两个核的大小均按非负输入和非负输出配对，即逐点核序。两次插入间有固定正隙才可直接在热空间相乘。由 [PVT47](math_tools/handoffs/2026-12-15/physical-pivot263/README.md)，有限个时刻在 \(t\) 留有正缺口，故所有 \(V_G\) 都与 \(R\) 对易。它们保持每个 \(H_j\)。取热空间的正函数表示，\(|V_G|\) 逐点受 \(B_b\) 核控制，是二范核。也可先在不交正分箱按矩阵元支配，细分后由二范有界取极限。

## 2　最大的共同下界

取 \(T=b+g,\ g>0\)。沿普通时间用 \(T_d=e^{-dH_T}\) 归首，\(K_T=\operatorname{Tr}T_4\)。令 \(F\) 为 \(I_{\mathcal H}\) 或首部，分两轴写 \(F_T,F_4\)。\(E_I\) 是 [SEC11](math_tools/handoffs/2026-12-15/physical-sectors238/README.md) 只用本横段内全部单行乘子、目标为第 \(i\) 条参考时所得的共同投影。每个乘子限制在普通热空间后是乘法算子，\(E_I\) 为支集投影，与 \(R_T\) 对易。\(H_{T,J}\) 是将 \(H_T\) 的闭型限制到 \(J\) 像内再在有限型域的 Hilbert 闭包取算子，热步在补空间取零，允许空域。

存在唯一最大核
\[
 \boxed{\displaystyle
 0\le D_b\le B_b,\qquad Q_{i,b}(G)D_b\le V_G\ \ (\text{全部 }G).
 \ }                                                             \tag{ALV2}
\]
它自伴、保正、紧，与 \(R\) 对易，且
\[
 \boxed{\displaystyle
 \frac{\operatorname{Tr}(F_4D_b B_g)}{Z_T^x}
 =\frac{\operatorname{Tr}\exp(-4H_{T,F_TE_I})}{K_T}
 =:\beta_F(I).\ }                                                \tag{ALV3}
\]
\(D_b\) 只用本段和参考 \(i\)，不依赖余段 \(g\)。普通时间做单片限制的确切代价就等于这一横核的回程质量。

**先取一只检验表。** 用 \(F_4\) 时按 SH4 把 [PVT60 后的保正实现](math_tools/handoffs/2026-12-15/physical-pivot263/README.md) 放在横补弧内，时间位置避开所有实得行。用恒等时无需插入。归一都按原普通圆。由 SH4–6，有限实得行上
\[
 \nu_F(G)={\operatorname{Tr}(F_4 V_G B_g)\over Z_T^x}
        \ge\beta_F(I)\, Q_{i,b}(G).                              \tag{ALV4}
\]
具体地，先在各行两侧留正距插入 \(E_I\)，逼近它的原乘子全在 \([0,1]\)，用沿普通时间的样本均值及连续帐篷。取星限后再缩两侧距离，按 SH6，滤后质量至少为限制热迹比。因每个测试词都可逐格选择，\(E_I\) 内任意两向量的乘积在本段行上还原为内积乘目标行律，误差按 TV 消失。相邻行的热核先各截到固定有限秩，截尾按循环二范估计，不要求 \(G\) 为行乘积。

反过来，对任意有限批 \(F,g\)，存在一列同段词 \(W_n\in[0,1]\)，
\[
       Q_{i,b}(W_n)\longrightarrow1,\qquad
       \nu_F(W_n)\longrightarrow\beta_F(I).                       \tag{ALV5}
\]
按 SEC8–13 取有限批单行词，在各网点附近用互异时刻的均值逼近压缩乘子，再用连续帐篷和乘积取共同值域，最后加密等分网。每批的时刻避开 \(F_T\) 所在点。在普通时间迹中读，有限乘子各取投影极限，有 \(F_T\) 时可将其并入每一处 \(E_I\)，因它与热步、\(E_I\) 都对易。密网极限由 SEC13 取限制型。所有帐篷在目标值取一，独立行律下每批采样数够大就使乘积均值任意近一。按任意给定的精度逐层选有限菜单即可。不同 \(g\) 所需菜单可直接相乘，所收的每份质量只减小，ALV4 将其从下方夹住。此处不必让各菜单的实得时刻互异，相乘的损失在参考下按并界。

**由迹最小得到核最大。** 先只用恒等及一个 \(g\)。取 \(V_{W_n}\) 的弱算子聚点 \(D\)，于是
\[
        0\le D\le B_b,\qquad
        \operatorname{Tr}(D B_g)= Z_T^x\beta_{\rm id}(I).
                                                                    \tag{ALV6}
\]
任意一列 \(0\le Y_n\le1,\ Q_i(Y_n)\to1\)，均有 \(V_{W_n}-V_{W_nY_n}\) 弱趋零。确实差为非负核，普通迹由 ALV4–5 趋零。若有非零聚点，在某理想上有非零非负二范核，而该理想内 \(B_g\) 的核按 [LCT §4](math_tools/handoffs/2026-12-15/physical-contiguity242/README.md) 几乎处处严格正，迹不可能为零。正距热步的迹类性保证弱极限可配对。此推论也用于先沿一条子列选定聚点的情形。

对给定 \(G\) 作任意多次整体时间微移，全部实得时刻互异。取 \(Y_n\) 为这些副本均值不小于 \(Q_i(G)-\epsilon\) 的事件，副本数趋无穷。由独立参考有 \(Q_i(Y_n)\to1\)。于是
\[
       (Q_i(G)-\epsilon)V_{W_nY_n}
          \le N_n^{-1}\sum_{k=1}^{N_n} U_{z_k} V_G U_{z_k}^* .
\]
先在星限挑固定副本数，后令其增加且微移范围趋零。由 [RFL36](math_tools/handoffs/2026-12-15/physical-glide264/README.md) 强连续性，右边趋 \(V_G\)。令 \(\epsilon\downarrow0\) 即 ALV2。任一别的可行 \(D'\) 由 \(Q_i(W_n)D'\le V_{W_n}\) 得 \(D'\le D\)。唯一性使 \(D=D_b\) 与 \(g\) 无关。任意其它 \(F,g\) 与原菜单合取，复用 ALV5–6 即证 ALV3。横向镜像保持 \(Q_i\)（按同一 \(\xi_i\) 夹两头），给自伴。对易性及平移不变性由有限词取极限及唯一性。

于是有以下另外三个等价的读法。用 \(\operatorname{spr}\) 表谱半径。

* 令 \(\mu_{j,b}(G)=e^{ba_j}\langle\xi_j,V_G\xi_j\rangle\)。则
\[
 c_j(b):=\inf_{G:\ Q_{i,b}(G)>0}
          \frac{\mu_{j,b}(G)}{Q_{i,b}(G)}
       = e^{ba_j}\langle\xi_j,D_b\xi_j\rangle .                       \tag{ALV7}
\]
一边由 ALV2，另一边取 ALV5。再设 \(W_n\) 达到恒等和某一正 \(g\) 的 ALV5。每批有限菜单的时刻可避开之前所有批次，故与任何固定 \(G\) 最终没有同一名义时刻采用不同格步的冲突。对任意固定联合检验 \(0\le G\le1\)，有
\[
 Q_i(W_nG)D_b\le V_{W_nG}\le V_{W_n}-Q_i(W_n(1-G))D_b .
\]
上下端都弱趋 \(Q_i(G)D_b\)，故中项也趋于它。
* 允许把检验做成实事件。取 \(Y_n=1_{\{W_n\ge1/2\}}\)，则
\[
 Q_i(Y_n)\longrightarrow1,\qquad V_{Y_n}\longrightarrow D_b
                      \quad\text{弱算子拓扑}.                        \tag{ALV8}
\]
剩余正泛函下 \(Y_n\le2 W_n\)，参考下 \(1-Y_n\le2(1-W_n)\)，仍满足 ALV5。
* 两段长 \(b,c\)，中间余量 \(g\ge0\)，有
\[
 D_{b+g+c}\le D_b B_g D_c,\qquad
 D_{b+g}\le D_b B_g,\qquad D_{b+g}\le B_g D_b .                   \tag{ALV9}
\]
把两段的 ALV8 事件同时放入长段，参考下按并界仍趋一。固定每次实际使用的菜单后，插入离各段两端有正余量，故即使 \(g=0\) 也能按真实热步的热尾压缩，开核就是两段压缩核的乘积，中间有隙则加 \(B_g\)。对两列逼近按先后次序取弱极限，用 ALV2 得所述方向，未令两只弱算子同时相乘。单段式同理。若未读的中缝宽度趋零，另有
\[
 B_hD_{b-2h}B_h\ \downarrow\ D_b\quad(h\downarrow0)              \tag{ALV10}
\]
按核序和二范。单调性由 ALV9，所有严格内部检验最终都能放入，极限必满足 ALV2，按最大性取等。核受 \(B_b\) 支配，故二范收敛。关于在一处真正接缝处何时取等，见 [JMS](math_tools/handoffs/2026-12-15/physical-alcove269/Seam.md)。

## 3　一个向量同时满足全部端点不等式

固定一个理想 \(H_j\)，\(\Pi_j\) 为其投影。采用 [JRT4](math_tools/handoffs/2026-12-15/physical-alcove269/Rate.md) 的精确率
\[
 \lambda_j=a_j+\delta_j
 =\lim_{b\to\infty}-{1\over b}\log\langle\xi_j,D_b\xi_j\rangle
 =\sup_{b>0}-{1\over b}\log\|D_b|_{H_j}\| .                      \tag{ALV11}
\]
允许 \(+\infty\)。以下是逐端点的等价式，**最优有限指数可达**。对任意有限 \(\Lambda\)，
\[
 \boxed{\begin{split}
 \lambda_j\le\Lambda\quad\Longleftrightarrow\quad
 &\exists f\in H_j,\ f\ge0,\ \|f\|=1,\
 U_z f=f\ \ (\forall z),\\
 & D_b f\ge e^{-\Lambda b}f\qquad(\forall b>0).
 \end{split}}                                                       \tag{ALV12}
\]
\(U_z\) 是沿 \(t\) 的物理平移，还可同时要求沿 \(y,z\) 方向上保持参考的物理平移不变。活动 \(j\) 时可要求
\(f\in J_j V_{B(j)}\)，即归一的首部在该理想上的复制，见 LZG8–10。可将此 \(f\) 送回 \(V_{B(j)}\) 后在整组继续使用同一组不等式。特别
\[
 \begin{split}
 \mathfrak h(f)&=\langle f,H f\rangle_{\rm form}\le\Lambda,\\
       V_G f&\ge Q_{i,b}(G)e^{-\Lambda b} f
                      \quad(\text{每个 ALV1 检验}),\\
 \langle w,V_G f\rangle&\ge Q_{i,b}(G)e^{-\Lambda b}\langle w,f\rangle
                   \qquad(w\in\mathcal H_4,\ w\ge0).
 \end{split}                                                       \tag{ALV13}
\]
反向只须 ALV13 的最后一项对全部检验及 \(w\ge0\) 成立，代入 ALV8。这是同一向量及任意非负端词的比较。若按 \(\langle w,B_b f\rangle\) 作分母，要保留右边 \(\langle w,f\rangle\) 与它的比。

**证明。** 充分性直接取范数。设 \(\lambda=\lambda_j<\infty\)。种子 \(v=\xi_j\)，活动时改取 \(v=\Pi_j R\xi_j=w_j\xi_j\)，\(w_j>0\) 为 LZG4 权。\(D_b\) 与 \(R,\Pi_j\) 对易，故从这只种子出发会留在所要求的闭子空间。令 \(D_0=I\)，\(\Delta_n=1/n!\)，\(\gamma_n=\lambda+1/n\)，
\[
       F_n=\sum_{k=0}^{N_n}e^{\gamma_n k\Delta_n}D_{k\Delta_n}v.
                                                                    \tag{ALV14}
\]
对每个固定 \(n\) 由 ALV11，与 \(\xi_j\) 的配对随 \(N_n\) 增到无穷。可使时长 \(\le n\) 的整段前缀范数不超过 \(\|F_n\|/n\)。记 \(f_n=F_n/\|F_n\|\)。固定正有理 \(d\)，最终 \(d=m\Delta_n\le n\)。由 ALV9，
\[
 D_d f_n\ \ge\
     e^{-\gamma_n d}\left(f_n-
       \frac{\sum_{k<m}e^{\gamma_n k\Delta_n}D_{k\Delta_n}v}{\|F_n\|}\right).
                                                                    \tag{ALV15}
\]
将和的下标移后 \(m\) 项，最末新增项只按非负舍去。这一步正是需要的拼接方向。沿弱聚点 \(f\)，固定 \(d\) 先用
\[
 \langle f_n,B_d f_n\rangle\ge
      e^{-\gamma_n d}(1-1/n).
\]
正时 \(B_d\) 紧，故 \(\|f\|^2\ge e^{-\lambda d}\)。再送 \(d\downarrow0\) 得范数一，亦得强收敛。ALV15 在弱闭正锥中过限。任意 \(b\) 取有理 \(d\downarrow b\)，由 \(D_d\le D_b B_{d-b}\) 和强连续性得同一结论。从 \(\langle f,B_d f\rangle\ge e^{-\lambda d}\) 和谱展开读出型值上界。沿 \(t\) 的平移固定 \(\xi_j\)，因为各重根空间中平移连续且保持有限个不交正首列。参考由 \(\xi_i\) 夹两头，也在这些平移下不变。LZG9 给 \(J_j\) 的正互逆对应，反送用 \(w_j^{-1/2}R f\) 即可。没有把 \((I-R)\) 当成保持非负。

**有限条反查。** 取 \(\Lambda\ge0,H_*>0\)（负预算时型值球已空）。对固定理想，在有限型值球内取非负、单位且平移不变的 \(f\)，活动时还可限于 \(J_j V_{B(j)}\)。这集合由正时热紧性在二范下紧。所有 ALV13 的线性约束在其中闭。若 \(\lambda_j>\Lambda\)，则已存在有限个真实行布局、联合读数和端词使之无解。更可全用严格余量的有限谱表检验。对每一条不等式，把系数向量 \(u=V_G^*w-Q_i(G)e^{-\Lambda b}w\) 截到能量 \(\le H_*\)，若 \(f\) 有型值 \(\le\Lambda\)，其尾部配对的绝对值至多
\[
              \|u\|\sqrt{\Lambda/H_*}.                          \tag{ALV16}
\]
非负性也可用有限条 \(\langle w,f\rangle\ge0\) 逐步施加。若任意扩张菜单及任意大截断仍有可行解，取范数在 \([\sqrt{(1-\Lambda/H_*)_+},1]\)、型值至多 \(\Lambda\) 的截断解，紧性与有限交给全表解。对近似系数须把系数范数误差另加进去。有限可反驳性没有给出如何从原 Wilson 格统一计算这批矩阵元。

## 4　缩到一堵墙，所有横截面读数的共同支集

令 \(f\) 满足 ALV12，置 \(e=\mathfrak h(f)\)。有一份余量可同时支付任意菜单。对 \(b>0\)，写
\[
  L_b=B_b f-D_b f,\qquad
 0\le V_G f-Q_{i,b}(G)D_b f\le L_b\le B_b f-e^{-\Lambda b}f .
                                                                  \tag{ALV17}
\]
第二个不等号用 \(1-G\)。因而对任意 \(0\le G\le1\) 有
\[
 \begin{split}
 \|V_G f-Q_{i,b}(G)B_b f\|&\le\|L_b\|=o(\sqrt b),\\
 \left|\frac{\langle f,V_G f\rangle}{\langle f,B_b f\rangle}
                      -Q_{i,b}(G)\right|
 &\le 1-\frac{e^{-\Lambda b}}{\langle f,B_b f\rangle}
       = b(\Lambda-e)+o(b).
 \end{split}                                                       \tag{ALV18}
\]
第一行用谱上 \((1-e^{-bE})^2/b\le E\) 与有限型值。第二行按两端同一 \(f\) 作概率，未给任意两堵固定原墙断言同样的条件误差。误差不随行数、时刻表和词而变，每套仍先取星限。

在 \(x\) 墙上选有限批不同 \(t\)，读它们的全部 \(y,z\) 交面，记 \(0\le\varphi\le1\) 为其任意联合词，可逐原格选取。只给各交面内的键。记 \(M_\varphi\) 为墙乘子的热压缩。把同一读数放在横段的正中，开核为
\(B_{b/2}M_\varphi B_{b/2}\)，两边正距，参考值为 \(q(\varphi)=\langle\xi_i,M_\varphi\xi_i\rangle\)，与 \(b\) 无关。送 \(b\downarrow0\) 得
\[
                 M_\varphi f=q(\varphi) f
                    \qquad(\text{全部上述 }\varphi).              \tag{ALV19}
\]
按 ALV1 这套参考在互异时刻取独立联合律。每套固定交面上，两根实格代表的平方边缘实际在一范数中重合至 \(o_*(1)\)，因为 TV 的最优事件也允许逐格选。ALV19 还把乘子钉在 \(f\) 的整个支集上。与普通时间轴相同，\(0\le M_\varphi v\le v\) 对非负 \(v\) 成立，故它在物理空间是乘法算子。

令 \(E_0\) 为 ALV19 的共同本征投影。每批时刻有正缺口，故 \(M_\varphi\) 与 \(R\) 对易。取活动 \(j\) 的 \(f\) 并送回相应 \(V_{B(j)}\)，仍为单位、仍满足 ALV17–19。因此
\[
 P\xi_i\ne\xi_i\quad\Longrightarrow\quad
 d_{R,0}:=\inf_{\substack{\|v\|=1\\R E_0 v=v}}\mathfrak h(v)
       \le\Gamma,\qquad
     \operatorname{Tr}\exp(-b H_{R E_0})\ge e^{-b\Gamma}
                       \quad(b>0).                              \tag{ALV20}
\]
空域的下确界按正无穷。\(H_{R E_0}\) 取横型限制，未作普通时间和横向的首能互换。可先对有限个乘子施加约束。若所有有限菜单的型值下端都至多为 \(\Gamma\)，由同一紧性，全菜单的下端也至多为 \(\Gamma\)。仅检查一个横向速度或一条总热迹会漏掉 ALV19 的公共向量要求。

## 5　结论边界

漏列时由 CNY17、[JRT7–10](math_tools/handoffs/2026-12-15/physical-alcove269/Rate.md) 有一条活动 \(j\) 使 \(\lambda_j\le\Gamma=A(4)-4A'_-(4)\)。故 ALV12–20 都适用，候选数至多 \(e^\Gamma Z_1^x\)。若逐个证明均不相容，则可排掉这条漏列。若已在 ALV20 发现严格反向，则一次排尽本参考 \(i\) 的候选。只检零指数可用 [JRT11–14](math_tools/handoffs/2026-12-15/physical-alcove269/Rate.md)，保留正指数时要继续支付 \(a_j\) 与 \(\delta_j\)。[JMS3、10–11](math_tools/handoffs/2026-12-15/physical-alcove269/Seam.md) 分开结算真接缝和正隙，不能把近零空程直接抹掉。

这些是同一有界支、正峰和横首列输入下的必要条件。没有证明真实活动横列超出这份预算。固定交面的原键不包含连接相邻交面的时间键，有限个交面的联合律不自动等于整墙律。没有作正隙、刚度下降或原四维统一费用上界的断言。交换群、三色 Maxwell、共形热表或临界盒单独符合算子比较时，本轮算子步骤亦适用，尚不能区分这些动力学情形。固定方盒与增大一边的纵向极限分开，未在解禁闭临界盒使用远离临界的估计。
