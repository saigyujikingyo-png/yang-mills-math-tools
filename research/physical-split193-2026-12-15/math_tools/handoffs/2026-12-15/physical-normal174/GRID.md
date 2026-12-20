# 真正规元概率与二维交界

NR45–63。以 [NR31–33](TRIAL.md) 的区 \(\Omega\) 和大盒 \(P\) 为起点，每区 \(n\asymp V/\beta^4\)。两提升两份的共同网及联合接受。记
\[
 H_E=\sum_{e\in E}F_e,\qquad
 K=\exp(C B^{2/3}(1+\log B)),\qquad
 t=\lceil\beta^{0.36}\rceil .
 \tag{NR45}
\]
本页 \(t\) 为二维面内小格的边长。\(r,d,p,l=l_-\) 分别见 [NR2](FLOW.md) 和 [NR31](TRIAL.md)，\(K\) 不指核。下文所有累计上端可增大 \(K\) 中的常数。首壁点规已经按 NR43 后的全格首壁 Gibbs 确定。此后每只 \(P\) 的实验只读它自己的闭盒，条件于原场和首壁后独立。

## 1　二维、三维和四维共用的散度实验

取 \(k\) 维盒 \(C\)，各边长在 \([s,2s]\)，\(k=2,3,4,\ 2\le s\le r\)。只读其切向边，按该维数分切向壁 \(W\) 及其余 \(I\)。\(\delta\) 是严格内点的切向散度。令
\[
 \lambda=s^{4-k},\qquad
 w_e=\begin{cases}s/\rho_e& k=4,\\ 1& k=2,3,\end{cases}\qquad
 H_C^w=\sum_{e\subset C}w_e F_e,\quad
 T_C=\min_{g_I} H_C^w(g)+{\bf1}_{k<4}\,s H_{\partial C}(g).
 \tag{NR46}
\]
\(g_I\) 在点规下标中只指严格内点。对 \(k<4\) 加项与内点无关。给任意试验 \(h\) 和指定壁值 \(g\)，
\[
 T_C\le C B^2\Big(H_C^w(h)+s\big[H_{\partial C}(g)+H_{\partial C}(h)\big]\Big).
 \tag{NR47}
\]
四、三维由 [XF3–6](../physical-fold173/CHART.md)。二维用相同的欧氏延拓，壁边一维望远镜及四次 Hölder 给
\({\rm osc}_{\partial C}(g h^{-1})^4\le Cs^3\sum_{\partial C}|\partial(g h^{-1})|^4\)。
距中心外半带的每层，插值系数差项用 \(Cs\cdot s^{-4}\) 乘振幅四次，投影在该层的每条壁边重数有界。求层和并按 XF5 投回三球，得上式。

设 \(Z=\log U^g\) 为主角，\({\cal N}(Z)^4=\lambda\sum w_e |Z_e|^4,\ \varepsilon=B^{-20}\)。给定内点左规速度 \(f\) 的对数速度
\(B_Z f=-\partial f+E_Z f,\ M_Z=-\delta B_Z,\ \Delta=\delta\partial\)，
\(|(E_Z f)_e|\le C|Z_e|(|f_x|+|f_y|)\)。在 \(\lambda^{1/4}\|Z_I\|_4\le c_0\) 的无权小域，\(g_I\mapsto u=\delta Z_I\) 单射、\(\det M_Z>0\) 且
\[
 \left|\log\frac{\det M_Z}{\det\Delta}\right|
                      \le C B\|Z_I\|_2^2 .
 \tag{NR48}
\]
\(\Delta\) 已含三色。四、三维用 XF7–11。二维还需如下核查。给零边界点列乘上两条长 \(s\) 的零端帐篷，四维 Sobolev 及零端 Poincaré 给
\(\|f\|_4\le C s^{1/2}\|\partial f\|_2\)。因此
\(\|\Delta^{-1/2}(M_Z-\Delta)\Delta^{-1/2}\|\le C s^{1/2}\|Z_I\|_4\)。
对同壁两个小代表沿 [ES6](../physical-spin172/FRAME.md) 的相对规差方程与 \(\partial(h-1)\) 配对，散度相同消首项，余项由同一嵌入吸收，得单射。二维正弦谱给 \(\max_x(\Delta^{-1})_{xx}\le CB\)。一次颜色迹仍为零，二阶迹及 Hilbert–Schmidt 平方用该对角上端，如 [NV45](../physical-stable172/FOUR.md)，所以允许 \(B\) 倍。对给定散度 \(u\)，若有同壁小代表 \(Z^0\)，则
\[
 {\cal N}(Z^0)+{\cal N}(\partial\Delta^{-1}u)
           \le c B^{-3}\varepsilon
 \ \Longrightarrow\
 \exists Z:\ \delta Z_I=u,\quad
 {\cal N}(Z)\le C B^2({\cal N}(Z^0)+{\cal N}(\partial\Delta^{-1}u)).
 \tag{NR49}
\]
在二维 \(\|f\|_\infty\le Cs^{1/2}\|\partial f\|_4\) 由逐代二等分矩形的均值差得到。投影 \(\partial\Delta^{-1}\delta\) 的核由双奇延拓和两次差的频带和给 \(C(1+\operatorname{dist})^{-2}\)，故四范算子上端 \(CB\)。这两条代入沿散度直线的 XF12，且 \(\|E_Z f\|_{4}\le C\|Z\|_4\|f\|_\infty\)，即得 NR49。三、四维已由 XF12。收缩与单射只在给定壁值下使用。

令 \(a\) 为四块严格内点的总数，\(h_0=(2\pi^2)^{-1}\)。取光滑 \(0\le\zeta\le1\)，在 \([0,1/16]\) 为一，\([1,\infty)\) 为零，定义相对点规概率 Haar 的密度及失败质量
\[
 q_C^1=\zeta({\cal N}(Z)^4/\varepsilon^4)\,
   h_0^{-a}\det M_Z\,(\beta/2\pi)^{3a/2}e^{-\beta\|u\|^2/2},
 \qquad q_C^0=1-\int q_C^1\,dg_I .
 \tag{NR50}
\]
图外延零。NR48 给 \(0\le q_C^0\le1\)。失败后用这个质量乘下一项完整概率实验。成功后本盒停止，在壁上已经给出的点规不改。无须除 \(q_C^0\)。

仅为概率估计，可先取独立 \(u\sim N(0,\beta^{-1}I)\)，有图内逆时按 \(\zeta\) 接受。记
\[
 A_C=\min\left(\beta^2\|\partial\Delta^{-1}u\|_{4,w}^4,
                          \beta^2/\lambda\right).
\]
由 NR49、弦距与小角可比，
\[
 \begin{array}{ll}
 \text{拒绝}&T_C+A_C\ge B^{-C}\beta^2/\lambda,\\
 \text{接受}&H_C^w(g)\le B^C(T_C+A_C),\\
 & EA_C\le C B^3 s^k .
 \end{array}                                                      \tag{NR51}
\]
第三式由正弦基 \(|\partial\phi_j(e)|^2\le C s^{-k}\lambda_j\) 和 \(\sum \lambda_j^{-1}\le C B s^k\)，\(\sum w_e\le CB s^k\)。批次在固定此前历史下对不同局部高斯独立，每个 \(A_C\le\beta^2\)。用 \(e^x\le1+(e-1)x\) 于 \([0,1]\)，每批 \(\sum A_C\le C\sum EA_C+n/\beta^4\)，尾至多 \(e^{-cn/\beta^6}\)。只对截过的量作此估计。高斯和临时规都不作为换元时保留的标记。

## 2　先钉一维网

每只 \(P\) 固定首壁后按下文 NR53 的 \(\exp(-{\cal T}'_P(h))\) 在内点取临时规 \(h\)，分母归一。按各轴先近等分、再将全部内分点共同平移均匀 \(\le r/8\) 的整数取四维子网，边长皆在 \([r,2r]\)。记以下新物件，各面封闭，旧壁上的规值保留。

* \(C\) 为四维子盒，\(F\) 为每张**新增**三维平面按其余轴切出的三维闭面。一个三维面只列一次。
* \(G\) 为两张新增平面相交的二维矩形，仍按其余轴切分，含边界。两个或三个以上新分坐标的点分别在这些二维面或其交线。若是新增面与旧壁相交，值早已给定。
* 在每张 \(G\) 内再沿两轴用同样规则及尺度 \(t\) 独立切为闭矩形 \(H\)，长度在 \([t,2t]\)。所有 \(H\) 的一维边界点合并，排除旧点，形成 \(V_1\)。网的内线在公共边的分点可不相合，公共边全部属于已定或本批点，不影响二维内部的归属。所有 \(H\) 的角点并集除旧点后为 \(P_1\)，重复点只取一个值。

新增的一维边集 \(E_1\) 是一维网上的边除去已在旧壁者。各 \(H\) 剩余边至少有一端在 \(H\) 的严格内部。三维 \(F\) 和四维 \(C\) 再各分配自己的非壁边。这样分配只依几何和维数，与场无关。

用 \({\cal L}_F(h)\) 表沿 \(F\) 三个切向轴、仅读完整内区平均的 NR32 第二项。可使实际选网支撑满足
\[
 \begin{aligned}
 &\sum_C H_C^w(h)+r\sum_F\big(H_F(h)+{\cal L}_F(h)\big)
       +r^2\sum_F H_{\partial F}(h)
       + r^2\sum_G\big(H_G(h)+t H_{\partial G}(h)\big)\\
 &\hspace{32mm}\le C B\big({\cal T}_P(h)+p H_{\partial P}(h)\big),\\
 &\sum_{H\subset G}\big(H_H(h)+t H_{\partial H}(h)\big)
                     \le C\big(H_G(h)+t H_{\partial G}(h)\big)
                     \qquad(\text{每个 }G).
 \end{aligned}                                                     \tag{NR52}
\]
\(H_E\) 无上标时为普通四次价。第一行先对四维偏移取均值。读一张新面固定轴的概率 \(O(1/r)\)，切向平均的输入起点及方向已在 NR32 枚举。新新交界用两轴独立命中，三条新分点用三轴。若交界含旧壁，\(r^2 H_{\partial F}\) 至少命中一轴，\(r^2t H_{\partial G}\) 至少命中两轴，分别只剩 \(r,t\le p\) 倍旧壁费。新网距离的加权和用 \(\sum_{j\le2r}(r/(1+j))O(1/r)\)。**对距旧壁的项**，另须在临时规费用中加入下面的权。第二行用二维偏移的单轴命中率。对每次选网取阈值内为一、两倍外为零的光滑函数，除以偏移均值。阈值放大使均值至少 \(1/2\)，相对均匀偏移密度至多二，支撑在放大常数后的 NR52。

具体处理旧壁层。临时规密度的实际能量和 NR52 右端的 \({\cal T}_P(h)\) 均取
\[
 {\cal T}'_P(h)={\cal T}_P(h)+
       \sum_{e\subset P}\frac{r}{1+\operatorname{dist}(e,\partial P)} F_e(h).
 \tag{NR53}
\]
这里 \(\operatorname{dist}\) 为两端最小值。以下给出这一加权版的首批上端，避免对距旧壁一两层的边直接假设通常四次价。取 [NR43](TRIAL.md) 的同一帽证明，把每区每只 \(P\) 的附加权并入 NV39 的期望。每区总附加权 \(\le C B (r/p)n\)。每条坏帽边仍至多 \(C p\) 倍。可要求
\(\sum_{P}\sum (r/\rho_{e,P})F_e(g_*)\le CB^C n\)。
对 \(g_1\) 用 XF3 的加权版，延拓差在插值的外半区每层四次和至多 \(C E\)，\(E=\sum_{\partial P}|\partial(g^0g_*^{-1})|^4\)，内半区为常值。权求和只多 \(CrB\le CpB\)。故 \(g_1\) 同有此上端。现在对 NR44 的插值系数作小改动。距壁 \(\le \lceil\sqrt\beta\rceil\) 直接取 \(g_1\)，随后用同宽一层过渡到 NR42 的 \(h\)。过渡区和更深处的附加权 \(O(1)\)，故不需对 \(h\) 假设任何带权矩。投影保持一切已在球面上的点。NR44 的低频界不变，于是
\[
       \sum_{P\subset\Omega}\min_{g|_{\partial P}=g^0}{\cal T}'_P(g)
                      \le CB^C n.                                 \tag{NR54}
\]
NR52 第一行的旧壁邻层按 \(r/\rho_{e,P}\) 控制。实际只使用 NR53 这一种临时实验。

网给定后，在 \(x\in P_1\) 逐点给四块各自 \(h_x\) 附近半径 \(\beta^{-4}\) 的归一径向光滑帽。给全部新旧钉值，再按
\[
 \kappa_E(g)=
 \exp[-H_E(g)]\Big/\int \exp[-H_E(g')]\,dg'_{\rm 新自由点}
 \tag{NR55}
\]
在 \(E=E_1\) 上抽其余 \(V_1\) 点。分母保留接钉值的边。实际把临时 \(h\) 积掉，只保留四维偏移、各 \(G\) 的偏移及钉值的联合密度。给定首壁，它相对偏移概率底和钉点 Haar 底满足
\[
 \alpha_P\le 2^{1+\#G}(C\beta^{48})^{\#P_1},\qquad
       1+\#G+\#P_1\le C p^4/(r^2 t^2).
 \tag{NR56}
\]
因为 \(\#G\le C(p/r)^4\)，每 \(G\) 至多 \(C(r/t)^2\) 个角。首壁值、旧壁值及钉点都给定后，NR55 只读本批新旧点及 \(E_1\)。

## 3　逐批预算和后续细分

以后每处使用 NR55，若新自由点数为 \(N_0\)，试验价为 \(m\)，则除 \(e^{-c n/\beta^5}\) 外该批总价 \(\le C(m+B N_0+n/\beta^5)\)。在试验点的 \(\beta^{-4}\) 帽中，每点至多有固定数目的边，对数变化 \(O(1)\)，帽费用 \(CB\)。对 \(P\) 的 NR53 和以后各父盒的临时费用，同理每点有多项式导数，权至多 \(p\)，平均项用正权列和有界，帽内变化 \(O(1)\)。分子留半指数给所述界。已钉点与试验值间的 \(\beta^{-4}\) 误差可按同样方式吸收。临时 \(h\) 只在生成顺序下用于估算，取平均后概率结论仍成立。

由 NR52–55、NR47、51，二维 \(H\) 都用 NR50，拒绝直接在 \(H\) 的非壁边上取 NR55。随后三维 \(F\) 先用 NR50，若拒绝按下文的细分规则处理。四维首盒 \(C\) 的 NR50 在全部壁给定后最后生成。分别有
\[
 \begin{gathered}
 \sum_P{\cal T}'_P(h)\le CB^C n,\qquad
 \sum_{H}H_{\partial H}(g)\le CB^C n/(r^2 t),\\
 \sum_H(T_H+H_H(g))\le CB^C n/r^2,\qquad
 \#\{\text{拒绝的二维 }H\}\le CB^C n\, t^2/(r^2\beta^2),\\
 \sum_F T_F\le CB^C n/r,\qquad \sum_C T_C\le K n .
 \tag{NR57}
 \end{gathered}
\]
首式和一维网用 \(N_0\le C n/(r^2 t)\)，旧壁上重复的边由 NR52 已付。二维、三维的试验均用同一 \(h\)。二维拒绝盒内点数至多拒绝数乘 \(C t^2\)，实际 Gibbs 用本盒最小值 \(T_H\) 即可。三维 \(F\) 的外边界上，已定旧壁加全部二维实际价给 \(C B^C n/r^2\)。最后一式还用下一段的完整三维面递推。

令 \(b=\exp(B^{2/3})\)。下级尺度 \(s'=\lceil s/b\rceil\)，到首次 \(s\le b^2\) 改为直接在非壁边上取 NR55，称末盒。非末盒的拒绝质量乘完整细分。三维拒绝盒先按本盒 NR46 的价取归一临时规，光滑选三轴新网使
\[
  \sum_{C'\ {\rm 子}}\big(H_{C'}(h)+s'H_{\partial C'}(h)\big)
       \le C\big(H_C(h)+s H_{\partial C}(h)\big),
 \tag{NR58}
\]
给新增二维壁点以 NR55，然后各儿子重新作三维实验。偏移仍用共同轴移，临时值积分掉。由单轴命中及已付旧壁项，均值满足此界的固定倍。若最初的三维面属四维尺度 \(s_i\)，总三体积 \(\le Cn/s_i\)，且最初的 \(T_F\) 和 \(\le K n/s_i\)，则每代 \(q\) 的总 \(T\) 和、最终所有三维面实际普通四次和都 \(\le K n/s_i\)，拒绝数
\[
                      N^{(3)}_{i,q}\le K n q/(s_i\beta^2).
 \tag{NR59}
\]
更具体，每代常数只乘 \(CB^C\)，因为新点数 \(\le C n/(s_i q')\)，新边试验价同阶乘当代常数，NR55 后用 NR47 给下一代。NR51 及 \(q^{4-3}=q\) 给拒绝界。末盒由相同 Gibbs 直接支付。

四维拒绝盒按 [XF18–23](../physical-fold173/GRID.md) 取四维新网。明确地，若父盒尺度 \(s\)，子尺度 \(s'\)，给临时 \(H_C^w\) 的归一负指数试验，选取
\[
 \sum_{C'\ {\rm 子}} H_{C'}^w(h)+s'\sum_{F'} H_{F'}(h)
        +(s')^2\sum_{F'}H_{\partial F'}(h)
             \le CB H_C^w(h).                                  \tag{NR60}
\]
旧壁邻层本已带权，新旧相交至少命中一轴。此时全部新增二维交界点直接取 NR55，随后各三维面用 NR58–59 的完整实验，再到各四维子盒。该层新增二维点至多 \(C n/(s')^2\)。给定父批最小价和 \(\le K n\)，临时价同阶，新增二维实际价 \(\le K n/(s')^2\)，NR47 给最初的三维 \(T\) 和 \(\le K n/s'\)。三维递推后以原临时 \(h\) 为四维试验，再用 NR47 即把 \(\le K n\) 传给下一代。\(n/\beta^4,n/\beta^5\) 的批次附加量即使乘 \(s^2\) 也有余量。层数 \(O(B^{1/3})\)，每四维层内至多 \(O(B^{1/3})\) 个三维层，累计只损 \(B^{O(B^{2/3})}\)。没有在每次传递时乘分割比。上述各批失败率与 NR33 合并至多 \(C e^{-c V/\beta^{40}}\)。

四维尺度 \(s_0=r,s_1,\ldots\) 上，给新壁边集 \(W_i\)（只计首次分配，本层三维实验生成的全部切向边均包括），令 \(A_0=1,\ A_i=s_i^4/\beta^2\ (i>0)\)。由 NR51、57–60 有
\[
 \begin{split}
 &\sum_{e\subset\Omega}F_e(g)\le K n,\qquad
 \sum_{C\ {\rm 四维成功}} H_C^w(g)\le K n,\qquad
 \sum_{W_i} F_e(g)\le K n/s_i,\\
 &N_i^{(4),{\rm 拒}}\le K n/\beta^2,\qquad
 \#\{\text{该代四维盒}\}\le K n A_i/s_i^4,\qquad
                   |W_i|\le K n A_i/s_i .
 \end{split}                                                    \tag{NR61}
\]
后两式中 \(s_{i-1}/s_i\le b\) 的四次只在当代计数乘一次，吸入 \(K\)。末盒的非壁边数 \(\le K n/\beta^2\)。首壁另有 \(H\le K n/p\)。区与区可重复计首壁。

## 4　反向积分真正需要的个数

令 \(G_0\) 为采用 NR55 或首壁 Gibbs 的新自由点总集，钉点另计。设 \(\mathcal C\) 包含全部二维 \(H\)、三维盒、四维盒及其实际访问后代，均不含 \(P\)。则每区
\[
 |G_0|\le K n\left[\frac1p+\frac1{r^2t}
         +\frac{t^4}{r^2\beta^2}+\frac{r^2}{\beta^2}\right]
          \le K n\,\beta^{-1.050},\qquad
 \#\mathcal C\le K n\left(\frac1{r^2t^2}+\frac1{\beta^2}\right).
 \tag{NR62}
\]
首项和次项是首壁及一维网，第三项是拒绝的二维点。第 \(i>0\) 的四维新交界点至多 \(K n s_i^2/\beta^2\)。每代 \(q\) 的三维拒绝至多带来 \(K q^2\) 个 Gibbs 点每盒，末盒若前一层拒绝也仅把 \(q\) 的固定次幂吸入 \(K\)，因为此时 \(q\le b^3+O(1)\)。按 NR59，合计 \(\le K n q^3/(s_i\beta^2)\le K n r^2/\beta^2\)。若该代一开始就末盒，用四维父盒数。记录数用每个二维面 \(O((r/t)^2)\) 只 \(H\)，四维首盒及首面 \(O(n/r^4)\)，各失败只带来 \(\le K\) 个子盒，NR59、61 即得。

最后记 \(\mathcal W\) 为首壁、各 \(W_i\) 及全部末级四维盒的非壁边。其并包含所有不触及四维成功非壁边的面之四根边。用弦距 \(v_e=|U_e^g-1|\)，
\[
 \sum_{e\in\mathcal W}\beta(\beta^{-1}+v_e^2)^{3/2}
    \le K n\left(\frac1{\sqrt\beta\,p}
       +\sum_i\frac{A_i^{1/4}}{\sqrt\beta\,s_i}+\frac1\beta\right)
            \le K n\beta^{-0.973}.
 \tag{NR63}
\]
按 NR61 对各批分别用 Hölder，末盒用粗价 \(C\beta\)。可重叠的旧壁只在第一次取规时分配。下游把 NR63 只在实际切带上支付。没有把所有二维 Gibbs 化，也没有把某个先验好规逐点硬钉在实际真场上。
