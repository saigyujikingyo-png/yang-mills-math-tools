# 第 283 轮　只追踪一个穿面，或沿未改键走到第一次降幅

2026-12-29。普通四维各向同性基本表示 \(SU(2)\) Wilson 格。 [原格配对 R1–17](math_tools/handoffs/2026-12-15/physical-orbit283/Wilson.md) · [尺度](math_tools/handoffs/2026-12-15/physical-orbit283/Scale.md) · [后选控制 C1–9](math_tools/handoffs/2026-12-15/physical-orbit283/Control.md) · [角与轴 O1–9](math_tools/handoffs/2026-12-15/physical-orbit283/Axes.md) · [隔开两段 O10–15](math_tools/handoffs/2026-12-15/physical-orbit283/External.md) · [正负号 O16–23](math_tools/handoffs/2026-12-15/physical-orbit283/Signs.md) · [四点估计 Q5–13](math_tools/handoffs/2026-12-15/physical-orbit283/Four.md) · [下端反查 Q1–4、17–19](math_tools/handoffs/2026-12-15/physical-orbit283/Choice.md) · [真实配对 Q14–16](math_tools/handoffs/2026-12-15/physical-orbit283/Review.md) · [边界与复算](math_tools/handoffs/2026-12-15/physical-orbit283/INPUT.md)

将一整层的每根键左乘一个四元数。问题是允许这张表根据原片调整时，它能否仍在两个固定正热窗间产生非中心元。

* 预定表的指数代价可按每条横边的角差与两个非中心模相乘的对数累加，见 R1。向未改键询问整张表时，可只向选出的**一根横边**收信息费。四点独立轴给 Q5，充分条件是该边所带的原片信息为 \(o(\beta)\)。两条正隙隔开的外段可承载任意连续角表，见 O10–16。
* 本页 **OR1** 在更宽的轴律上只用二阶矩。沿下端平行搬运，在正弦模首次降到起点四分之一时停止。停止后的全部误差由确定界支付。这将 Q6 的 \(\mu^{1/6}\) 改为 \(\mu^{1/4}\)，允许非居中、长程相关的轴。OR8 还可按实际幅度和给定信息收费。
* **单层真实反查** Q1–4 只读下端切向原键，点规不变且平移协变，抽边却携带 \(\Theta(\beta)\) 的信息，看到不趋零的面损失。故上述检验是充分条件。它是否保留正热窗间的非中心元仍需另判。

## 1　条件二阶矩

沿 [O1–3](math_tools/handoffs/2026-12-15/physical-orbit283/Axes.md)。测谱单片记 \(q\)，在其中选择法向的若干整层，点 \(i\) 的穿层键为 \(a_i\)。每层有两个横向周期，较短者至少 \(k_*\asymp k\)。各层每条正横边 \(e=ij\) 计一次。下、上横键分别为 \(V_e,W_e\)。记 \(P_e=a_i W_e a_j^{-1}V_e^{-1}\)，面损失 \(v(P)=1-\Re P\)。左乘 \(S_g\) 固定所有未改键，实得次概率表只读未改键。一般非负 Haar 二范收缩要先做 [SKT6](math_tools/handoffs/2026-12-15/physical-socket261/README.md) 的共同上端点规平均，该步要保留控制域及层间距的前提，见 Q14。

写 \(g_i=r_i+b_i n_i,\ r_i=\cos\theta_i,\ b_i=\sin\theta_i\)，主角在 \([0,\pi]\)。仍用
\[
 D=\beta\sum_{\ell}\min_{z=\pm1}\sum_{i\in\ell}\arccos^2(z r_i),
 \quad u_e=2-2r_i r_j,\quad U=\sum_e u_e,\quad
 M=\sum_e u_e v(P_e),\qquad S=\sum_i b_i^2 .
\]
\(K_>\) 限于 \(D>(\log k)/10\)，此支积分均按原律次概率，\(\mu=E_>(M/U)\)。取 \(\beta\to\infty,\ \beta\le B\log k\)。于是 \(U\ge c_B>0\)，见 O1。\(H=e^{mE/k}\operatorname{Tr}T^m\) 沿 R1，用一只共同正窗 \(\Pi\) 覆盖两只待估热窗。

只在估计两端的原律概率时进行 [O2](math_tools/handoffs/2026-12-15/physical-orbit283/Axes.md) 的回拉。给定原片、所有角及任选的辅助资料，对非中心点的回拉轴 \(N_i\) 假设
\[
 E_N\left|\sum c_i\cdot N_i\right|^2\le A\sum |c_i|^2
 \quad\text{对一切实三向量表 }c,\qquad A\ge1 .
\]
用未减均值的二阶矩。两点张量交叉为零时可取 \(A=1\)。若每至多 \(A\) 个位置共用一枚符号而各组符号两两独立公平，条件也成立。更一般地，\(A\) 是该实二阶矩矩阵算子范的任一上端，放宽到至少一。则
\[
 \boxed{\ \|\Pi K_>\Pi\|
       \le \min\{1,C_B\sqrt{HA}\,(\mu^{1/4}+k_*^{-1})\} .\ }       \tag{OR1}
\]
实际正表可再带模至多一的掩膜，用两端绝对值被积式直接舍掩膜。轴条件在舍掩膜后的操作上核对。轨道平均后的角表可整体依赖原场。

## 2　一次判决与停步判决

恒等式 \(U=4S+\sum_{ij}(r_i-r_j)^2\) 用了每点四邻。若 \(S<U/16\)，取 \(r_i r_j\le0\) 的全部边。其余边 \((r_i-r_j)^2\le b_i^2+b_j^2\)，故所取边上
\[
       \sum d_e^2\ge U-8S> U/2,\qquad
 d_e=|G_i-V_eG_jV_e^{-1}|,\quad G_i=r_i+b_iN_i .
\]
在此集合上用 [Q7](math_tools/handoffs/2026-12-15/physical-orbit283/Four.md) 无权判决。任一端误判都需 \(U/2<8\sum v(P_e)\le4 M\)。给定原片及角后，误判概率至多 \(8M/U\)。

余下 \(S\ge U/16\)。固定整数 \(1\le R\le k_*\)。每个 \(b_i>0\) 点和每个偏移 \(h\in\{0,\ldots,R-1\}^2\) 取先第一轴、再第二轴的正向下端路径。在首次抵达 \(b_j<b_i/4\) 的点停下，若一直未发生则走到终点。两者分别称停步和走完，在终点首次降幅也归停步。偏移零允许空路。沿路径 \(\gamma\) 记
\[
 P_\gamma=a_i W_\gamma a_j^{-1}V_\gamma^{-1},\quad
 \widetilde N_{\gamma j}=\operatorname{Ad}_{V_\gamma}N_j,\qquad
 P_\gamma(S_G q)=G_i P_\gamma(q)(r_j-b_j\widetilde N_{\gamma j}).
                                                               \tag{OR2}
\]
记 \(\overline{\sum}\) 为对起点求和、对每起点偏移取平均。对两端共同用的实读数为
\[
      Z(q,G)= -\overline{\sum} b_i N_i\cdot
                        \Im(G_i^{-1}P_\gamma(q)).
\]
当 \(Z\ge S/2\) 判为未改。实际在原坐标以 \(g,n\) 计算。各项同时共轭保持内积，且路径和停步选择只读角，故在 O2 的回拉后得到上式。

矩形环是逐边穿面同向搬运的有序积。弦三角及 Cauchy 给
\(v(P_\gamma)\le2R\sum_{e\in\gamma}v(P_e)\)。
每条经过的边首点 \(l\) 有 \(b_i^2\le16 b_l^2\le16 u_e\)。固定偏移及步序时，未停路径的起点到该边首点是平移的限制，故不重数。加总至多 \(2R\) 步，
\[
           W=\overline{\sum} b_i^2 v(P_\gamma)
                         \le64 R^2 M.                            \tag{OR3}
\]

## 3　起点的同一只线性测量

原样和移动后的判决精确为
\[
\begin{split}
 Z(q,G)&=S-W-\overline{\sum} b_i r_i N_i\cdot\Im P_\gamma,\\
 Z(S_Gq,G)&=-\overline{\sum} b_i r_j N_i\cdot\Im P_\gamma
       +\overline{\sum} b_i b_j
            N_i\cdot\Im(P_\gamma\widetilde N_{\gamma j}).
\end{split}                                                       \tag{OR4}
\]
两条线性和先合并同一起点的系数，各自的二阶矩至多 \(2AW\)，因为 \(|\Im P|^2\le2v(P)\) 且可对偏移用 Jensen。第二行的二次项在停步路径上的**总绝对值**至多 \(S/4\)。走完的部分按起点写成 \(\sum_i b_i N_i\cdot Z_i\)，其中
\[
 Z_i=R^{-2}\sum_{h:\ {\rm 走完}} b_{i+h}
                  \Im(P_\gamma\operatorname{Ad}_{V_\gamma}N_{i+h}).
\]
给定原片和角后，所乘实矩阵的算子范至多一，三个行向量的长度平方和至多三。每个和的终点互异。于是
\[
 E_N\sum_i |Z_i|^2\le 3A R^{-4}\sum_{i,h} b_{i+h}^2
       =3A S/R^2,\qquad
 E_N\left|\sum_i b_i N_i\cdot Z_i\right|^2
          \le 3A S^2/R^2.                                       \tag{OR5}
\]
最后一步只是逐表 Cauchy，不要求起点轴与终点轴分离。停步路径可能有任意多相同终点，将它们并入 OR5 会破坏该估计。

当 \(W\le S/4\) 时，第一类错误要求一只线性和的模至少 \(S/4\)。第二类要求一只线性和或走完的二次和的模至少 \(S/8\)。对 \(W>S/4\) 直接收 \(4W/S\)。由 OR3–5，两端错误概率之和至多
\[
 C\left(R^2 M/S+ A R^2 M/S^2+A/R^2\right).                       \tag{OR6}
\]
若用平凡界，错误之和至多二，常数可统一放大。两端都在同一原场的普通圆律估，分别以 \(q\) 计算 \(Z(q,G)\) 和 \(Z(S_Gq,G)\)。这并不要求 \(P_\gamma\) 与角表独立。

按 [O4](math_tools/handoffs/2026-12-15/physical-orbit283/Axes.md) 在目标端实际判为未改或已改分开矩阵元。换元不变的是积 Haar 乘次概率表。两端的平方律各由原墙边缘支配，故
\[
 \|\Pi K_>\Pi\|^2\le
     C_B H A \left(R^2\mu+R^{-2}\right).                           \tag{OR7}
\]
当 \(0<\mu<1\) 取 \(R=\min(k_*,\lceil\mu^{-1/4}\rceil)\)，零时取 \(k_*\)，大时用收缩，即 OR1。取 \(I_1\) 为 O8 的单边信息，若 \(H=O(1),\ A^2(1+I_1)=o(\beta)\)，必有两窗趋零。Q5 的四点版本在 \(\mu\) 小时更精确。

还可按表调节长度。给定角，\(R\) 可为角的可测函数。若按 \(V\) 等未改键选长，要求在实际判决与点规回拉中对应，且在给轴二阶矩条件的资料中已定。令 \(A\) 也随条件资料变化。保留 \(U\) 得
\[
 \boxed{\ \|\Pi K_>\Pi\|^2\le C H E_>\min\left\{1,\
       (1+A/U)R^2 M/U + A/R^2\right\}.\ }                          \tag{OR8}
\]
\(S<U/16\) 的分支也由此覆盖。\(R\) 不得按实见 \(P_e\) 后调节，否则两端的判决可能不同。只按角表选时，可用 \(\nu=E(M/U\mid\theta)\) 预置。设 \(A\) 有只读角的上端，令 \(d=(1+A/U)\nu\)。用凹截断 Jensen 和 \(R=\min(k_*,\lceil(A/d)^{1/4}\rceil)\)，\(d=0\) 时仍取 \(k_*\)，即得上端
\(C H E_>\min(1,\sqrt{Ad}+A/k_*^2)\)。当 \(d>A\) 直接用一。这里用的是事先按原律定义的条件均值，实际积分仍用同一张表。

## 4　能删去哪类操作

在 [SKT §1–3](math_tools/handoffs/2026-12-15/physical-socket261/README.md) 允许的时间带、余量和共同形状上，先作 Q14 所需的真配对平均。高 \(D\) 部分若有 OR1、OR8、Q5、O12、O16、C3 或 R1 的任一消失上端，低 \(D\) 部分按 R12 统一换回原场短词。两个系数分别对应保留与共同中心翻转，非负且和至多一。不同分支按不交划分，各次概率预算相加。这里只推出对指定操作的非中心矩阵元消失。不能由此认定原有限列只剩一条中心轨道，或将有界 S1 扩到任意历史。

**轴律的检验。** 令 \(n=2^j\)，将一组 \(n\) 个位置一一标以 \(\mathbb F_2^j\) 的元 \(i\)，取均匀 \(v,c\)，符号为 \((-1)^{c+v\cdot i}\)。可逐点乘任意已知无向轴的代表，二阶矩上端为一。平行四边形四点乘积恒为一。若整块平坦、共轴、等角，全体同向的概率 \(1/n\)，说明有限偏移平均的二阶损失可以实际出现。另将 \(b\) 个位置共用同一符号，二阶上端变为 \(b\)，容许 \(b^2(1+I_1)=o(\beta)\)。沿两色分别共用一枚独立公平符号时，任意相邻两轴仍不相关，却有一半概率整层同向。平坦共轴情形 \(D_V=0\) 的该事件不随格长减小。它否证仅凭邻边二阶矩的去抵消步骤，未声称真实四维 Wilson 上保留该概率。
