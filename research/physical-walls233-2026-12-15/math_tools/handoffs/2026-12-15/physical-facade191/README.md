# 第 191 轮　一个闭外框里，多间内室怎样一起付信息量

2026-12-18，诺特，式号 NF。沿[共同输入](../physical-stride168/INPUT.md)、[SS12–18](../physical-sheet186/JUMP.md)、[SS21–27](../physical-sheet186/RATES.md)、[NC4、36–41](../physical-corridor189/README.md)、[NP1–4、26–45](../physical-perimeter190/README.md) 和 [IW1–17](../physical-interface190/README.md)。全页只用普通四维基本表示 \(SU(2)\) Wilson。这里的 \(W\) 是有向号的**可辨一次变号权**。

## 一　结果

* 同一时间带里横排 \(p\) 份隔开的厚记录，在 IW5 的检验中，时间宽 \(w\) 可改为 \(w/p\)。每份可绕满另两轴，宽高皆可固定为正。横排只需把**当前格同它前面的格**分开一次。估计中没有前缀长度乘横排换律误差。对两边都在缩短的正方形，若边长为 \(q\)，还得 \(\log(1+W)=O_\delta((\log X)^{1/3}+q^2\log X)\)。这些说法沿用 IW 的矩形首指数。
* **同一闭外框** \(D\) 围住有正余量的 \(m\) 间内室，任意一间都达到变差精度 \(\delta\)，按下述方式允许少量换位误差。\(Y\) 是 \(m\) 间内室的联合记录。只要 \(W\to\infty\)，对任意固定 \(0<\epsilon<\delta/10\)，真实原核满足
  \[
  \Pr\left\{
    \log\frac{dP^{Y\mid D}}{dP^{Y\mid C}}(Y)
           >(\delta-4\epsilon)m\log W\quad\text{横、竖两种 }C\text{ 都成立}
      \right\}
      \ge 1-C_\epsilon e^{-m\epsilon^2/2}-o(1).                  \tag{NF1}
  \]
  \(C\) 是外框的一对平行墙，分母可换成任意只看该对墙的预测。两处条件概率可直接用普通原圆，不输入真号。抽样概率用越线权抽一次号，再按该号的普通条件律抽**一根**。对间距许可的细网，\(m\) 可随层增长。即使 \(m\) 很小，仍有下文 NF23 的正概率检验。未把 \(m\) 间内室各包一张独立外框。
* 将分母换成给真号后的内室行，保留近 \(\delta m\) 系数，误率只多 \(C_\epsilon H(\pi)/(m(\log W)^2)\)。不加熵条件也得到任意固定信度的正系数和相应的条件秩下端。证法用事件限制后的原内核，对每一格作同一个双窗检验。单把 NP4 的高密度概率逐格取交无法给 NF1。

这些是上端和必要条件。固定双厚室、\(W\) 比任何正幂慢而仍无界的情形没有排除。尚无对整张闭框的真实四维条件秩上端。

## 二　口径、真行和网格

正边以概率 Haar 为底，反边取逆，正面各计一次，\(\Re\) 为半迹。\(P\) 密度正比于 \(\exp[-\beta\sum_p(1-\Re U_p)]\)。保留同一裸历史、提取、指定相、共同四体积扣除、完整 Gauss 热迹、整数重数、动量、通量和尾。\(u_n=2^nu_0\)，在空间 \(u_n(4,8,32)\) 取首根归零迹 \(K_n\)，普通 S1 全尾，
\[
 X=K_n(1)^2/K_n(2)\to\infty,\qquad
 X\{K_n(1)K_n(3)/K_n(2)^2-1\}=O(1),\qquad S=\log(2+X).
                                                                    \tag{NF2}
\]
工作方圆四周长 \(16u_n\)，一周作一。每次先指定有限物理前缀、布局、精度、长度及公倍数，再在足够晚的参考外盒上取相容细格，先加细再扩外盒，最后增长物理层。实际平移取偶格步，半步另取倍数。各宽、隙内外留舍入余量。可预排每层所有需用的整数网格和前缀长度，至多按 \(S\) 的固定次幂取，事后择一。\(X\) 不由格边数任意指定。

\(F_t\) 用 SS12 的两片等变普通号，放在窗外，\(P_i=P(\cdot\mid F_t=i)\)。\(g=y\) 或 \(z\) 的中心截口用同一标架，\(C_g\) 在报告上是对合。\(a_i=a_{ig}=a_{gi,g}\) 用 SS21、27，固定处置零，\(\sum a_i^2\le C\)。先验小于 \(c/X\) 的常数个号连搭档可单列付常数，以下在正先验上作条件计算。取一间内室的全原边记录 \(Y_0\)，两个端点都计入，时间与 \(x\) 向宽分别至多 \(q_t,q_x\)，可绕满 \(y,z\)。令
\[
 \sigma_i=P_i^{Y_0},\quad d_i={\rm TV}(\sigma_i,\sigma_{gi}),\quad
 B=\{i:gi\ne i,\ d_i\ge\delta\},\quad W=\sum_B a_i,\quad
 \pi_i=\mathbf1_B(i)a_i/W,\quad U=\log W .                         \tag{NF3}
\]
TV 取事件上确界，变差范数取绝对质量。\(0<\delta\le1\)。下文涉及 \(U\) 时取 \(W>1\)。同一张完整原报告上证明即可涵盖任意更小读数。

将内室平移到 \(m\) 个位置，按原坐标反读 \(Y=(Y_1,\ldots,Y_m)\)，令 \(\nu_i=P_i^Y\)。外框问题中整个报告和闭外框放在 \(t,x\) 宽均小于 \(1/16\) 的固定窗内，内室总包络到外框四边留固定正距。只问 IW 时总时间宽可取任意固定 \(w<1\)，\(x\) 方向留固定开口，\(0<r<1/2\) 取在开口内。写
\[
 E=\sum_i\pi_i {\rm TV}(\nu_i,\sigma_i^{\otimes m}),\qquad
 E_C=\sum_i\pi_i {\rm TV}(P_i^{C,Y},P_i^C\otimes\sigma_i^{\otimes m}).
                                                                    \tag{NF4}
\]
\(E\le E_C\)。\(C\) 为空时相等。以下 \(\Pr\) 未另标时用 NF3 抽 \(i\)，再抽 \(P_i\)。两个量都是**给号**的费用。辅助实验里只重复采样整张 \(\nu_i\)，整张表的各格仍按真联合律。

**可用布局。** 横纵各固定有限个位置，同行有两道正空间隙，各行之间有正时间隙。给 \(i\) 先按 [XD67](../physical-diagonal176/MULTI.md) 分行，再按 NC4 逐格分列，按 [XD9](../physical-diagonal176/CUTS.md) 改回原位。NC39 的重排可以限于 \(B\)，故 \(E=o(1)\) 只需 \(W\to\infty\)。给横墙按 XD67，竖墙可绕回程弧包成一条带与整个内室包络分开，按 NC4；这里两套比较都用固定几何，所以 \(E_C\le E+o(1)\)。不能同时给两个方向。

还可在固定小方窗内排 \(n\times n\)，\(m=n^2\)。令 \(q=\max(q_t,q_x)\)，\(d>0\) 为固定可用长度，取 \(n\ge2\)，
\[
     q\le d/(4n),\qquad n\le c U^{1/3}.                           \tag{NF5}
\]
同列、同行各按 \(d/n\) 等距。用 [NT7](../physical-transfer188/README.md) 只给整行的两端，行宽可加到 \(d/(4n)\)。参考号可留在固定外隙。给比较端点后各行整桥独立，用 Hellinger 控 TV 及三角改回真实行边缘。于是分行 TV 的无权平方和至多 \((n+1)^2\exp(C_d n^3)\)。按 \(\sum a_i^2\le C\) 及 NC37–39 在每行取 \(g_0=d/(4n)\)，行时宽至多 \(g_0\)，得
\[
   E\le C_d(n+1)^2 e^{C_d n^3}(W^{-1}+W^{-2\alpha_0}),\qquad
       \alpha_0=\tfrac12(8/13)^{4+2^{180}} .                      \tag{NF6}
\]
真位移的误差可由 XD9、NT4 按每处无权一次和常数另付，已并入上式。若用固定格距外包时调整了 \(g_0\)，可先将时间外包再缩小固定倍数。取 \(c\) 充分小，则 \(U\le S/2+O(1)\) 保证热尾许可，且 NF6 为 \(o(1)\)。这不会给两边都固定的方窗无限多个位置。

## 三　逐格揭示同一真实横排

记 \(A_*\) 为 [IW2](../physical-interface190/README.md) 的共同减法矩形首指数上端，
\[
 a=(w+2\eta) A_*,\qquad B_j=C_{\eta,w,r}(1+j)e^{aj},\qquad
 \left\|\sum_i a_i\tau_i^{\otimes j}\otimes
          (\rho_i-\rho_{gi})^{\otimes2}\right\|_{\rm var}\le B_j.   \tag{NF7}
\]
\(\eta>0\) 固定。这里 \(\tau_i,\rho_i\) 可分别是同一窗完整报告的两个投影，直接投影 IW14。包括所有用到的原边，截口在同一开口。先完整后投影，可对末两份单独选同一测度核。常数只计外包窗。

**核对 IW。** IW6 只用正根的实 Taylor。若共同指数为 \(s\)，\(T\ge2\)，余项由 \(\sum s^2e^s=O(1)\) 乘 \(e^{(T-1)A_q}\) 控，带收缩的割线在 1 到 2 有界。IW7 的奇空间须是磁行，沿 \(x\) 的正迹上用共同首项抵消。长段按正核算子范数计算，余下长度 \(1-r\) 的指数仍需计。IW10 可逐点用 \(|W_\eta-P_i|\le W_\eta-H_i+|H_i-P_i|\)，故对 \(f_i\) 的误差可平方求和。IW11 递推中右边先取总核，左边固定短窗，避免每个递推再乘单份质量。IW12 的两种摆法中 \((1+h,1)\) 减 \((1,1+h)\) 给 \(MD_hNW_1C_g-MW_1ND_hC_g\)。将 \(D_h\) 换成 \(K\Lambda K\) 前，另一隙的误差用两 HS；迹范数误差须先拆秩一再分别取向量绝对值。对末份作奇投影，倒数第二份再作差，主项差一个整体负号，不影响 NF7。IW17 的第二项为预测行的 JS，因为轨道给定后公平翻动下一格恰抹去符号。它的线性上端不能擅自平方。未在无缝普通律上翻一块。

现在以 \(I\sim\pi\) 取号，条件于它独立取 \(k\) 份真网 \(\nu_i\)。第 \(j+1\) 网第 \(l\) 格之前的历史为 \(H_{jl}\)，含前 \(j\) 张整网和本网前 \(l-1\) 格。令 \(Z_{jl}\) 是当前格，\(O_{jl}=[Z_{jl}]_{C_g}\)，\(J(\mu)={\rm JS}(\mu,C_{g*}\mu)\)。用条件互信息写
\[
 \begin{split}
 R_{jl}&=I(I;Z_{jl}\mid H_{jl})-I(I;O_{jl}\mid H_{jl})\\
 &=\mathbb E J({\cal L}(Z_{jl}\mid I,H_{jl}))
               -\mathbb E J({\cal L}(Z_{jl}\mid H_{jl})).
 \end{split}                                                       \tag{NF8}
\]
这里 \(I(\cdot;\cdot\mid\cdot)\) 表互信息。等式由给历史作一次公平翻转得到，不要求本网各格独立。第一项由 JS 的联合凸性下控为 \(\sum\pi_i J(P_i^{Y_l})\)，再用 IW17 的 \(J\ge\phi({\rm TV})\) 及 Jensen，下端为 \(\phi((\delta-2E)_+)\)。因为每格边缘距 \(\sigma_i\) 的平均 TV 至多 \(E\)。\(\phi(v)=((1+v)\log(1+v)+(1-v)\log(1-v))/2\)。

第二项先取真实历史底，改为按后验混合 \(P_i^{Y_l}\) 的预测，记该预测的中心 TV 为 \(r(H_{jl})\)。其与实际预测之间的平均 TV 至多 \(3E\)。确实只把当前格同本网前缀分开，联合和两边缘各付一次 NF4，给号后所有旧网保持原样。用 NF7 取 \(j+1\) 个前缀，最后一张只保留前 \(l-1\) 格，尾两份投到第 \(l\) 格。按历史选预测和其中心像的正差事件，尾两份试同一事件。逐号平方后可删到 \(B\)，给历史用 Jensen，故
\[
 W\mathbb E r(H_{jl})^2\le B_{j+1},\qquad
 \mathbb E J({\cal L}(Z_{jl}\mid H_{jl}))
       \le(\log2)(\sqrt{B_{j+1}/W}+6E).                            \tag{NF9}
\]
此处没有把 \(k\) 张网全部换成独立单格。用链式求和得
\[
 \boxed{\quad \phi((\delta-2E)_+)
    \le\frac{H(\pi)-\sum_{j,l}I(I;O_{jl}\mid H_{jl})}{km}
            +(\log2)(\sqrt{B_k/W}+6E).\quad}                       \tag{NF10}
\]
若要保留原始 JS，可将左侧换成 \(m^{-1}\sum_l\sum_i\pi_i J(P_i^{Y_l})\)。

对固定横排 \(p\) 格，\(p q_x<1-r\) 并有舍入余量，任取 \(w>q_t\)。若 \(W\to\infty\)，令 \(k=\max(1,\lceil H(\pi)/(p(\phi(\delta)-\xi))\rceil)\)，固定 \(0<\xi<\phi(\delta)\)。则 \(W\le C_\xi B_k\)。用 \(H(\pi)\le\log(X+O(1))\)，最后依次送 \(\eta,\xi,w-q_t\) 到零，有
\[
 \limsup\frac{\log(1+W)}{\log X}
    \le \min\left\{\tfrac12,\frac{q_t\limsup A_*}{p\phi(\delta)}\right\}.
                                                                    \tag{NF11}
\]
本式也覆盖有界子列。

### 3.1　按权重次序分档，横纵网格各取自己的间距

只问上端时，网格不用受 NF5 的 \(U^{1/3}\) 限制。令 \(q=\max(q_t,q_x)\)，取同一固定小外包窗、同一开口。定义
\[
 \begin{split}
 L_s&=s^{1/3}+q^2s,\qquad
 \boxed{\quad W\le C_\delta L_S\exp(C_\delta A_* L_S).\quad}
 \end{split}                                                       \tag{NF12}
\]
若 \(q_t\le q_x\)，还可取 \(L_s=s(q_t+s^{-1/3})(q_x+s^{-1/3})\)。时间比空间厚时，后一式只用 \(q\) 替代两边。时间带过厚会降低 NC36 的空间指数。

**证明。** 将 \(B\) 按 \(a_i\) 递减排序，并列可任意分。取尺度 \(s=S_0,S_0/4,\ldots\)，\(S_0=2S\)，只到固定充分大的 \(s_*\) 为止。每档取
\(e^{s/4}<\operatorname{rank}(i)\le e^s\)，
故其总权 \(W_s\) 的归一先验熵至多 \(s\)，且
\(\max_{\text{本档}}a_i\le C e^{-s/8}\)，由 SS27 即得。最后未分的号只有常数个。NF8–10 不需要先验在中心下对称，逐号平方仍准许只取一档。\(W_s<1\) 时本档直接付一。

本档 \(W_s\ge1\) 时，取 \(n_t,n_x\) 分别与
\(\max(1,\min(d/(4q_\nu),c s^{1/3}))\)
同阶并向下取整，\(\nu=t,x\)，\(q_\nu=0\) 时相应限制去掉。等边上端给两方向都用 \(q\)。在 \(q_t\le q_x\) 的加宽式中，取相同的 \(d,c\)，故 \(n_t\ge n_x\)。两方向各只有一个位置时相应的分离费用为零。每档固定表的 \(m_s=n_t n_x\)，网位与 NF5 相同，\(s/m_s\le C L_s\)。各档可从头选各自布局，所有检验沿同一史。若 \(n_x\ge2\)，一行的时间宽可取 \(d/(4n_t)\le d/(4n_x)\)，所以分列仍用固定的 \(\alpha_0\)。

令 \(e_i={\rm TV}(\nu_i,\sigma_i^{\otimes m_s})\) 为本档网误差。在任意 \(R\) 个号上取无权平均，NF6 的证明在加权前给
\[
    R^{-1}\sum e_i
         \le C (1+s)^2 \exp(C c^3 s) R^{-\alpha_0}.
\]
这里分行 Hellinger 费用开根用 \(R^{-1/2}\)，分列用 NC37 第一式。把本档 \(e_i\) 递减排列。前 \(\lceil e^{s/16}\rceil\) 项在本档先验下总质量至多 \(Ce^{-s/16}\)，余下各项至多
\(C(1+s)^2\exp(C c^3 s-\alpha_0s/16)\)。
先取 \(c\) 充分小，使热尾许可且 \(C c^3<\alpha_0/32\)，再取 \(s_*\) 大，本档 NF4 误差便小于预定的 \(\delta\) 所需常数。此处只要求本档的误差小。不能对每一档套整表的 \(W\) 后再改称本档的后验。

在 NF10 用本档先验，取 \(k=\lceil C_\delta s/m_s\rceil\)，常数足够大，得 \(W_s\le C_\delta B_k\le C'_\delta L_s\exp(C'_\delta A_* L_s)\)。两种 \(L_s\) 均有 \(L_{s/4}\le4^{-1/3}L_s,\ L_{2S}\le2L_S\)，所以各档相加不用再付档数，得 NF12。用固定有理外包和 \(S_0\) 的预定上界可同时对齐每档布局；网格在确定 \(a_i\) 以前就可以放好。特别 \(A_* L_S=O(1)\) 时 \(W=O_\delta(L_S)\)。若只有 \(A_*=O(1)\)，则 \(\log(1+W)=O_\delta(L_S)\)。NP3 已有常数上端的薄区仍用原来更强的结论。

## 四　对同一个低密度事件限制整个内核

### 4.1　有前缀的双窗试验

\(D\) 为一张包住整网的闭矩形框，含四面所有切向原边，角上 \(y,z\) 边读一次。触及严格内部边的基本面全在闭框内，因而给框后普通内部核 \(K_d(dy)=k(d,y)\,d\lambda^m(y)\) 同时适于全部 \(P_i\)。\(\lambda\) 用一格内的积 Haar，内室分离，推前有共同密度。\(Q_i=P_i^D\)。\(C\) 可取 \(D\) 的任一函数。先取 \(j\) 份辅助历史 \(H\)，给 \(i\) 时律为 \(\tau_i^{\otimes j}\)，其中 \(\tau_i=\nu_i\)，再独立给一根 \(P_i\)。\(j=0\) 就是原试验。也要用交叉试验，即历史来自 \(i\)，当前根来自 \(gi\)。以下 \(\mathbb E_+\) 与 \(\mathbb E_-\) 分别指这两种抽法，均先抽 \(i\sim\pi\)。两种抽法当前根的无条件边缘相同。

取任意共同事件 \(A=A(h,d,y)\)，不准输入 \(i\)。对第 \(l\) 格定义次概率密度
\[
 k^A_{l,h}(d,y_l)=\int \mathbf1_A(h,d,y) k(d,y)\,d\lambda^{m-1}(y_{-l}),
 \qquad 0\le k^A_{l,h}\le k_l .
                                                                    \tag{NF13}
\]
\(k_l\) 为 \(K_d\) 的单格边缘密度。记 \(v_{ilh}(z,t)=\int\mathbf1_{k^A_{l,h}(d,z)>t}(Q_i-Q_{gi})(dd)\)，\(J_{ilh}=\int v_{ilh}^2\,d\lambda(z)dt\)，\(t\ge0\)。在 NF7 尾两份取 \(D\)，试两张次密度的重叠 \(\int\min(k^A_{l,h}(d,z),k^A_{l,h}(d',z))d\lambda(z)\)。这个数在 \([0,1]\)，逐阈值展开即平方。因此
\[
  \sum_i\pi_i\mathbb E_{h\mid i}J_{ilh}\le B_j/W .                 \tag{NF14}
\]
同一 \(h\) 用在两张尾表。虽有 \(\tau_i\ne\tau_{gi}\)，NF14 没有要求将历史一同翻转。

令 \(f_i=\operatorname{sgn}(\sigma_i-\sigma_{gi})\) 取密度的符号，平局取零。中心等变给 \(\sigma_i f_i=d_i,\ \sigma_{gi} f_i=-d_i\)。记 \(F_i=m^{-1}\sum_l f_i(Y_l)\)。在当前根的实际号为 \(b\) 时定义
\[
 N_b(L)=\#\{l:k_l(D,Y_l)> L\sigma_b(Y_l)\},\qquad L>0 .
\]
把 \(\int v_{ilh}(z,t)\,dt\) 在 \(t=L(\sigma_i+\sigma_{gi})(z)\) 分开。前段用 Cauchy 收 \(\sqrt{2LJ_{ilh}}\)。后段将两张正表分别取绝对值，因 \(k^A\le k_l\)，第 \(b\) 张的贡献至多 \(P_b(A, k_l>L\sigma_b\mid h)\)，此处条件符号表示固定外给的 \(h\)。由 NF14，
\[
 \mathbb E_+\mathbf1_A F_i-\mathbb E_-\mathbf1_A F_i
 \le \sqrt{2LB_j/W}
    +\mathbb E_+\mathbf1_A N_i(L)/m
    +\mathbb E_-\mathbf1_A N_{gi}(L)/m .                            \tag{NF15}
\]
若把事件先按真号裁掉，NF14 的逐号平方就不再成立。

### 4.2　不预设墙上不同内室的条件独立

写 \(p_+=\Pr_+(A),p_-=\Pr_-(A)\)。对任意 \(0<\epsilon<\delta/10\)，在单格独立积下有
\(\Pr\{F_i<\delta-\epsilon\}\le e^{-m\epsilon^2/2}\)，另一号反向。可对一个 \([-1,1]\) 值变量的对数矩母函数作二阶 Taylor，二阶导是倾斜后方差，至多一，取参数 \(\epsilon\)。换回真根只付 \(E\)，并且可以保留任意同根事件 \(A\)，因为仅对失败事件丢掉限制。于是 NF15 左边至少
\[
     (\delta-\epsilon)(p_++p_-)-4(e^{-m\epsilon^2/2}+E).           \tag{NF16}
\]
取 \(A\) 为全集时更直接，左边至少 \(2\delta-4E\)。因此
\[
     \mathbb E N_i(L)/m\ge\delta-2E-\sqrt{LB_0/(2W)}
                         \quad(j=0).                              \tag{NF17}
\]

现在 \(q_{h,c}(y)\) 为任意只看 \(h,C\) 的联合概率密度，\(Z=\log(k(D,Y)/q_{H,C}(Y))\)。允许密度为零，此处 \(Z=+\infty\)。令
\[
 L=W^{1-\epsilon},\quad v=\delta-2\epsilon,\quad
       A=\{Z\le (\delta-4\epsilon)mU\}.
\]
对 \(b=i,gi\) 分别有
\[
 \Pr_{\pm}\{A,\ N_b(L)\ge vm\}\le
     E_C+W^{-\epsilon m/2}+(2W^{-\epsilon/2})^m .                  \tag{NF18}
\]
证明时只把 \((C,Y)\) 用 NF4 换到积上，故 \(q_{H,C}(Y)/\sigma_b^{\otimes m}(Y)> W^{\epsilon m/2}\) 的概率至多 \(E_C+W^{-\epsilon m/2}\)，用 Markov 即得。回到真律，在 \(A\) 且没有这次超线时
\(k/\sigma_b^{\otimes m}\le W^{(\delta-7\epsilon/2)m}\)。对每个预定子集 \(J\) 用**归一的**密度
\[
   u_{b,J}(d,y)=\prod_{l\in J}k_l(d,y_l)\prod_{l\notin J}\sigma_b(y_l),
          \qquad E_b[u_{b,J}/k\mid D]\le 1 .                       \tag{NF19}
\]
若 \(J\) 全是高密度格且 \(|J|\ge vm\)，则
\(u_{b,J}/k>W^{\epsilon m/2}\)，因为
\((1-\epsilon)(\delta-2\epsilon)-(\delta-7\epsilon/2)\ge\epsilon/2\)。
对至多 \(2^m\) 个子集取并。这里 \(u_{b,J}\) 只是试验密度，\(Y_l\) 在给 \(D\) 后可以任意相关。改成一开始便对所有子集换律会错收 \(2^m E_C\)。

由 \(\mathbf1_A N_b/m\le v\mathbf1_A+\mathbf1_{A,N_b\ge vm}\)，NF15、16、18 合并得到
\[
 \boxed{
   \epsilon(p_++p_-)\le 4(e^{-m\epsilon^2/2}+E)
        +\sqrt{2 B_j W^{-\epsilon}}
        +2(E_C+W^{-\epsilon m/2}+(2W^{-\epsilon/2})^m).}            \tag{NF20}
\]
用 \(j=0\)，横竖分别取 \(q_c=P^{Y\mid C=c}\)，取并即 NF1。两次可用不同的 \(q_c\)，例如可换成按 \(\pi\) 混合后的实际条件密度。横墙和竖墙都是同一张 \(D\) 上读出的。对任一固定格的条件积分，不要求最大密度在加细时有界。

## 五　分母换回真号行

### 5.1　用预测支付未知分母

在 NF20 中令 \(C\) 为空。对 \(0\le j<k\) 取 \(q_h=\mathcal L(Y\mid H=h)\)，即以 \(\pi\) 抽号、给号独立抽 \(j+1\) 张 \(\nu_i\) 时的下一张预测。正向试验中由熵链式，
\[
 \sum_{j<k}\mathbb E_+\log(\nu_i(Y)/q_H(Y))\le H(\pi).
                                                                    \tag{NF21}
\]
每项负部期望至多一，因给 \(i,h\) 后 \(q_h/\nu_i\) 的均值至多一。只在本步用正向试验。\(0\le j<k\) 均匀取一次，由
\(\log(k(D,Y)/q_H(Y))=\log(k(D,Y)/\nu_i(Y))+\log(\nu_i(Y)/q_H(Y))\)
及 Markov，
\[
 \begin{split}
 \Pr\{\log(k(D,Y)/\nu_i(Y))\le(\delta-5\epsilon)mU\}
 &\le \frac{H(\pi)/k+1}{\epsilon mU}\\
 &\quad+C_\epsilon\big(e^{-m\epsilon^2/2}+E+
        \sqrt{B_{k-1}W^{-\epsilon}}
        +W^{-\epsilon m/2}+(2W^{-\epsilon/2})^m\big).
 \end{split}                                                       \tag{NF22}
\]
虽然 \(k\) 也用于前缀长度，\(k(d,y)\) 始终指原内核密度。取 \(k=\max(1,\lfloor c_\epsilon U\rfloor)\)，\(a\) 有固定上端故可令 \(ac_\epsilon<\epsilon/2\)。当 \(E=o(1)\)，右侧至多 \(C_\epsilon e^{-m\epsilon^2/2}+C_\epsilon H(\pi)/(mU^2)+o(1)\)。允许在 NF22 用更长的前缀，只须保留显示的 \(B_{k-1}\) 和相容真步。

分母若改为 \(P_i^{Y\mid C}\)，则相对 \(\nu_i\) 的密度在真根大于二的概率至多 \(4E_C\)，按真律与两边缘积的 TV 即得。故在 \(E_C=o(1)\) 时，对两方向同根，门槛略降到 \((\delta-6\epsilon)mU\) 即可。保留 \(C\) 后分子仍是 \(K_D\)。这一步没有给完整的 \(D\) 作单墙独立近似。

### 5.2　任意发散速度，固定信度

先给只要正概率的版本。NF17 及 \(0\le N_i/m\le1\) 对 \(0<v<\delta\) 给 \(\Pr(N_i\ge vm)\ge(\delta-v-2E-\sqrt{LB_0/(2W)})/(1-v)\)。在 NF18 的证明中直接取分母 \(\nu_i\)，此时不需要事件限制的 NF14，\(\nu_i/\sigma_i^{\otimes m}\) 在本号下大于 \(W^{\epsilon m/2}\) 的概率按 TV 至多 \(E+W^{-\epsilon m/2}\)。因此对于 \(0<\epsilon<v/3\)，\(L=W^{1-\epsilon}\)，
\[
 \Pr\{\log(k(D,Y)/\nu_i(Y))>(v-2\epsilon)mU\}
             \ge (\delta-v)/(1-v)-o(1),\qquad E=o(1).             \tag{NF23}
\]
这里 \((1-\epsilon)v-(v-2\epsilon)-\epsilon/2\ge\epsilon/2\)。

再给任意固定信度 \(1-\xi\)，\(0<\xi<1\)。取固定 \(b\) 使 \(e^{-b\delta^2/2}\le\xi/8\)。将 \(m\ge 2b\) 格分成 \(M=\lfloor m/b\rfloor\) 组，余格保留但不参与计数。在 NF17 直接以一组为一个报告，参照行用 \(\sigma_i^{\otimes b}\)。其 TV 至少 \(1-e^{-b\delta^2/2}\)，因为单格亲和度至多 \(\sqrt{1-d_i^2}\)，乘积亲和度为其 \(b\) 次幂，重叠不超过亲和度。组的边缘误差仍只付 \(E\)。在 NF19 中余格用 \(\sigma_i\) 填回。以组数 \(M\) 替代 \(m\)，取 \(v=1/2,\epsilon=1/12\)，得
\[
   \Pr\{\log(k(D,Y)/\nu_i(Y))>mU/(6b)\}
                            \ge 1-\xi/4-o(1).                    \tag{NF24}
\]
两种先给墙的给号版本可在同一事件上把门槛降为 \(mU/(7b)\)。\(b\) 固定后才取物理层限。给定小 \(m\) 又要求任意大信度时，不能从此式得出结论。

### 5.3　秩和普通圆上可直接试的上端

给共同资料 \(C\)，以 \(V\) 表 \(D\) 余部。令 \(P_*\) 为 \((Y,V)\) 的条件联合，\(Q_*\) 为相应两边缘积。按 \(\pi\) 抽号后忘号时，可在 NF20 选混合条件边缘；保留号时用 NF22–24。于是 \(Z=\log(dP_*/dQ_*)\)。若在这些条件下以平均 TV 误差 \(e\) 作近似，条件期望算子的平均秩为 \(R\)，由 [NP39](../physical-perimeter190/README.md)，
\[
     R\ge W^{cm}\big[\Pr\{Z>cmU\}-3e\big]_+^2 .                  \tag{NF25}
\]
先在每个条件值用两端各自最大耦合改边缘，误差总共至多三倍，有限秩条件算子的 HS 平方至多其秩。高密度事件的积质量至多 \(W^{-cm}\)，Cauchy 后对条件值用 Jensen。所需选取须可测。给真号与不给真号是两项不同的秩。此处也可用 \(R\) 项非负乘积混合。

对给普通圆分母的 NF1 右边大于 \(1/2\) 的布局，可单取一向，记 \(G_t=\{dK_D/dP^{Y\mid C}>t\}\)。在 \(t\le W^{(\delta-4\epsilon)m}\) 时，有 \(W/2\le\sum_{i\in B} a_i P_i(G_t)\)。正常号的无权和按 NT4 换成 \(X\) 倍普通概率，另按 [NP43–45](../physical-perimeter190/README.md) 的两段差正部 \(\mathcal B\) 可换成真端点测度。故对 \(t\ge1\)，在此布局、同一误差余量内，
\[
 W\le C_{\delta,\epsilon}\left(1+t^{1/((\delta-4\epsilon)m)}+
          \min\left\{\mathcal B(G_t),\sqrt{X P(G_t)}\right\}\right).
                                                                    \tag{NF26}
\]
若 \(t\) 超过上列门槛，直接用第二项。\(\mathcal B\) 要在四张完整原片上先取正部再投影和补桥。\({G_t}\) 本身只看真实内室、闭外框和原作用，不输外号。NF26 没有给普通概率或真实两段差的数值上端。


## 六　有限表反查

把 \(i\) 等权取在 \(\{-1,1\}^N\)，\(gi=-i\)。单格以 \(1-\delta\) 报空白，以 \(\delta\) 抽均匀索引 \(l\in[1,N]\) 并报 \((l,i_l)\)。设 \(0<\delta<1\) 固定。条件于 \(i\) 取 \(m\) 格积律 \(\nu_i\)。以 \(G=\mathbf Z/(2N+1)\) 的零表示空白，\(\pm l\) 表示两个带号结果。抽独立均匀 \(H\in G^m\)，给另墙 \(V=Y-H\)，闭框 \(D=(H,V)\)。中心同时取负。单墙皆与 \(Y\) 独立，给框后 \(Y=H+V\) 为共同的确定核。取 \(W=N/m^2,\ a_i=W/2^N\)，满足平方和界且单格 \(d_i=\delta\)。若 \(m\to\infty,\ \log m=o(\log N)\)，则
\[
 \frac{\log(k(D,Y)/\nu_i(Y))}{m\log W}\ \longrightarrow\ \delta
                              \quad\text{依概率}.                 \tag{NF27}
\]
非空格数 \(B'\) 为二项分布，分子恰为 \(B'\log(N/\delta)-(m-B')\log(1-\delta)\)。相对任一单墙给出的混合预测，分子均不超过该值加 \(B'\log 2\)。相同索引重复时混合只按不同索引数付位费。故 NF1 的 \(\delta\) 系数在这组统计条件上不能普遍增大。

连 NF7 的线性增长对所有 \(j\) 都成立。先固定 \(j+2\) 张网的空白和索引，以及各张的独立均匀掩码。若第一张尾网与其余各网没有共用索引，将 \(i\) 在第一张尾网所用的所有索引上同时翻转，即令第一份差变号，其余不变。对预先固定的掩码，翻转标签只改变该尾网合成的 \(Y\)，两张正负候选都用同一掩码重生成 \(V\)。故平均后完全消去。剩余概率至多 \((j+1)m^2/N\)，两个差的变差质量乘积至多四，所以
\[
 \left\|\sum_i a_i Q_i^{\otimes j}\otimes
                   (Q_i-Q_{gi})^{\otimes2}\right\|_{\rm var}
                        \le 4(1+j) .                             \tag{NF28}
\]
允许在 \(D\) 中并入 \(Y\)，任意取投影。\(m=1\) 时 \(W=N\) 且 \(\log\#i=N\log2\)。若将 \(K_d\) 以极小概率改抽全底均匀，给每一格报告也以极小概率改抽全底均匀再生成掩码，有限表可以全正。此时 NF28 仍由同一消去给出，固定阈值可略降，NF27 取逐表足够小的扰动仍成立。该表不具备四维 Wilson 作用、任意室间的真分隔、同史热迹与真实磁缝。没有用它反驳更强的物理上端。

二乘二周期铺排的四角资料不能无代价地留在条件中。即使在确定核 \(Y=H+V\) 上，也可以在仅给 \(H\) 后独立重抽两份 \(V\)，使两份内读数独立，同时给 \(H,V\) 后每一份都是确定值。把反射后共享一对墙的两份读数当作共享两对墙，会删去整项 NF27。NF19 给出的乘积是用于比较的密度，保留了这个区别。

## 七　物理对照和复算

沿 [PE §12](../physical-pressure137/README.md) 和 [NP §九](../physical-perimeter190/README.md) 复核。

* 紧 \(U(1)\) 在每一固定物理盒先取 \(\beta=B_0\log(1/a_{\rm lat}),B_0>8\) 加细，保留磁分量。令 \(v_s=\coth(\pi s/32)\)，一色或三独立色 \(r=1,3\) 的 \(\limsup K(2)/\sqrt{K(1)K(3)}\le[4v_1v_3/(v_1+v_3)^2]^r<1\)，不通过 NF2。
* 三色自由 Maxwell 取空间 \((x,Y,Z)\)、热长 \(\rho x\)，每个形状先连续化，保留整数电磁通量。固定 \(Z\)，令 \(x=Y\to\infty\)，通量因子按 \([x/(\rho Z)]^3\) 增长，三时比趋 \(64/27\)。固定 \(Y,Z\) 只延长 \(x\) 时热秩有界。去谐和横模取 \(M=x/a_{\rm lat}, n=Y/a_{\rm lat}, 8\mid n, d=4\sin^2(\pi/M)\)，
\[
 YE_\gamma=2n\operatorname{arsinh}\sin(\pi/M),\qquad
 R_\gamma=\frac{2/d}{\sum_{s=0}^{n-1}
       (1+\cos(\pi s/2))/(d+4\sin^2(\pi s/n))}.                   \tag{NF29}
\]
  同比给 \(YE_\gamma\to2\pi,\ R_\gamma\le2/3,\ 4\pi<32\)，固定 \(Y\) 后延长 \(x\) 则 \(YE_\gamma\to0,\ R_\gamma\to1\)。
* 两味伴随 Dirac 形式两圈因子 \(2-40u\) 在 \(u=1/20\) 消失，不能据此认定 Banks–Zaks 相。若给定固定形状有限共形正热表，有真空及正激发则严格对数凸，且同比热秩有限。热 \(\mathcal N=4\) 的时间反周期自旋结构须随换轴搬运，平坦方向与有限热迹另验，不能代以周期超迹。
* 固定解禁闭厚度 \(Z_c=1/T_c\) 给 \(Z_c/u_n\to0\)，三维 Ising 临界形状离开同比布局。固定裸热层数也给 \(N_\tau a_{\rm lat}\to0\)。一维开链 \((\tanh\beta)^j\) 逐项正没有统一远距下端。
* 紫外格上 \(\beta\asymp\log L_{\rm lat}\) 有 \(4\sin^2(\pi/L_{\rm lat})\ll1/\beta\)，化为物理平方单位还要乘 \(a_{\rm lat}^{-2}\)。\(k=\pi/2\) 和最低模的余弦正弦对逐点平方和相同，\(8\sin^2(k/2)=4\) 不能下控首模。两指数 \(f=Ae^{-us}+Be^{-vs}\) 满足 \(ff''-(f')^2=AB(u-v)^2e^{-(u+v)s}\)。保留原共同 Gram、两种时间、同色保和、\(d\chi\)、有序色括号和混合项。未证总移动权有界、普通无界支退出、单尺度 32 或指定相正质量隙。

在项目根与本目录分别运行

~~~sh
python3 -IB math_tools/handoffs/2026-12-15/physical-facade191/check.py --lean
python3 -IB check.py --lean
~~~

[check.py](check.py) 以标准库独立复算带依赖网的预测、共同事件次核、抽样前缀、乘积换律、碰撞表和物理量纲。[Audit.lean](Audit.lean) 用 Lean 4.32.0 单线程和只读 Mathlib 核验有限代数，警告作错、逐条检查公理。原作用、测度与谱论、上游同史估计和限序未形式化。没有新生产链。


