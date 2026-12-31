# 不识别隐号，在一份峰圆样本上核对柱和整片

本页只取 [RCY1](Column.md) 的一条开带，宽 \(0<w<1\)。给每个空间横移和每个细网时刻各放一次同样的三截面。交换分数所需的第二份样本，可直接取给侧壁的条件平均。也可另重抽，但每次给**第一份整场**后的边缘必须是给相应侧壁的未筛选真条件律。不同位置的重抽允许相关。

## 1　读数及次序

用 \(d_0=3/32\)，片上标圆圈表示完整四、六步环。定义
\[
 \mathcal A_j=[i_\mu(x_{ja}^{\circ}:x_{ja+d_0}^{\circ})]_0^L,\qquad
 \mathcal F=[i_\mu(x_0^\circ:x_{T/2}^\circ)]_0^L,\qquad
 \mathcal Y=\left[\frac{\bar{\mathcal A}-\mathcal F}{L}\right]_+ .
\]
横杆取全部 \(n\) 个细网起点的算术平均。空间轴上取 \(B\) 个等距带原点，\(B\ge4\) 为固定二幂，记
\[
 \mathcal S_B=\frac1{nB}\sum_{t=0}^{n-1}\sum_{v=0}^{B-1}
               S_h(t,v/B),\qquad
 \omega_B=\left[1-\frac{\lceil(1-w)B\rceil+1}B\right]_+.
\]
每次沿同一裸格取整。带宽若不能整除，取恰含外带的格段，误差只取在外侧，\(\omega_B\) 可再减 \(1/B\) 取正部。峰列允许的每个固定二幂分母按原前缀选取，无需全体分母同阶的误差界。结论为
\[
 \boxed{\quad E_\mu\left(\omega_B\psi(h)\mathcal Y-\mathcal S_B/L\right)_+
            =o(1),\qquad
             E_\mu\mathcal Y=\mathcal H/(2L)+o(1).\quad}          \tag{TR1}
\]
可将 \(\mathcal S_B\) 换成**所有**横向格点起带的平均 \(\mathcal S\)，系数换为 \(w\)，此时先对一个网格步内的原点求平均，用凸性后令 \(B\to\infty\)。与 RCY2 相比，正部放在测量误差的外面。例如对任意事后事件 \(D\) 同时有
\[
 E_\mu[{\bf1}_D\mathcal S/L]\ge
 w\psi(h) E_\mu[{\bf1}_D\mathcal Y]-o(1).                       \tag{TR2}
\]
不能把右端分解成 \(\mu(D)E_\mu\mathcal Y\)。只取一个起点的短距读数也未经这里证明。

## 2　只用对径一对片消去整圈驻留

沿 [SR4](Time.md)，记 \(S=\sum_{i\in K}G_i\)，\(\Pi\) 为 [LR1 后](Runs.md) 的 \(\log y>1/T\) 投影，\(D=\Pi W_{T/2}\)，\(r=\dim\Pi=O(T^2)\)。有
\[
 \|W_{T/2}-D-S\|_{\rm HS}^2=X^{o(1)},\qquad
 \int |D(x,y)|S(x,y)\,dx\,dy\le\|S\|\operatorname{Tr}D
                          \le C\sqrt{rF(T)}.                    \tag{TR3}
\]
首式先比 \(W_a\)。在 \(-1\le\log y\le1/T\) 用导数和 \(V=O(1)\)，其余低根用短端尾和，去掉 \(\Pi W_a\) 付 \(O(r)\) 平方费。再用
\(\|W_a-S\|_{\rm HS}^2\le F(2a)+\|S\|_{\rm HS}^2-2\sum_{K}\rho_i\)
及 \(|K|=X+O(X^{o(1)})\)、\(\sum_K d_i\le X^{1/2+o(1)}\)。此处若只用这个一范上端，第一式右端应先读为 \(X^{1/2+o(1)}\)，已经够用。要保留所写强式，使用
\(\sum_K \rho_i^2=X+O(X^{o(1)})\) 及 \(\sum_K(1-\rho_i)^2=X^{o(1)}\)（SR4 证明及删号数），故 \(2\sum_K\rho_i=2X+O(X^{o(1)})\)。第二式把 \(D\) 按实谱展开，每个本征函数换绝对值，保留 \(S\) 的算子范数。

写 \(\odot\) 为逐元乘法。对径整片联合律为 \(W_{T/2}^{\odot2}/F(T)\)，由 TR3 一范距
\((D^{\odot2}+S^{\odot2})/F(T)\) 为 \(o(1)\)。其中 \(S^{\odot2}/F(T)\) 与非空号子概率一范距 \(o(1)\)。确实
\[
 \sum_{i\in K}(Q_i^{n/2})^{\odot2}/F(T)
      =\sum_{i\in K}G_i^{\odot2}/F(T)+o_{L^1}(1)
\]
是该子概率，因 \(\sup_K n d_i=o(1)\)。去掉交叉项只付
\(\sum_{i\ne j}\langle g_i,g_j\rangle^2/F(T)\)。故空号支的对径整片对到 \(D^{\odot2}/H,\ H=\operatorname{Tr}D^2\) 的 TV 为 \(o(1)\)。

以 \(\sigma(x)=D(x,x)/\operatorname{Tr}D\) 为概率底，\(D^{\odot2}/H\le r\sigma\otimes\sigma\)。记 \(\pi\) 为未筛选单片律。对 \(P\) 真端下的截断信息密度，先用 \(P\le3\mu\) 的反比计费
\(E_P\log_+(\mu_{xy}/P_{xy})\le1\)，再在误差 \(o(1)\) 的集合外用 \(P_{xy}\le2D^{\odot2}/H\)。并且
\(E_P\log_+(\sigma(x)/\pi(x))\le3\)，第二端同理。因此空号支期望为 \(O(1+\log r)+o(L)=o(L)\)。这里逆比积分只在原支持上进行。非空号支的号概率至多 \(C/X\)，两片分别给号的后验熵均为 \(o(L)\)，由 TR3 后的带号比较和 [AR13 的单片后验界](Halving.md)。对同一号用 RCY7 之前的逐样本恒等式，再按 RCY6 换到未筛选律，得截断信息密度 \(L-o_{L^1}(L)\)。双方改为环读数只付 \(O(1)\)，见 AR13 末段。故
\[
       E_\mu|\mathcal F/L-{\bf1}_{E^c}|=o(1).                    \tag{TR4}
\]
令 \(Y_j\) 为从 \(j\) 开始四弧同号读数。由 AR5、AR13 与 [SR27](Clock.md) 的证明，
\[
 E_P\left|\mathcal Y-\frac1n\sum_j\ell_{Y_j}/L\right|
      +E_P\left|\mathcal Y+\log P(J)/L^2\right|=o(1),
 \qquad E_{P_+}\mathcal Y=o(1).                                 \tag{TR5}
\]
TR1 的均值式已得。整圈驻留的熵 \(L\) 在这一减法里消失，无需在实验中恢复 \(G_f\)。

## 3　不取期望之前的缺口费用

给任一确定的有限字 \(W\)，记 \(J_W=-\log P(W)\)，以及
\(f_j=B^{-1}\sum_v i_P(W:S[v/B,(v+j)/B])\)。带含端墙及内部所有键。从这里到 TR7 以 \(U\lesssim_* V\) 表示 \(E_P(U-V)_+\le C_B(T+L)\)。平移求和在同一份样本上作。则
\[
 f_0\lesssim_* J_W/B,\qquad
 2f_j\lesssim_* f_{j-1}+f_{j+1}\quad (1\le j\le B-2),\qquad
 f_{B-1}\le J_W .                                                 \tag{TR6}
\]
证明用 [LB3–4](Band.md) 中的真余缝上端。将 \(B\) 堵墙的总相关信息密度记为 \(t\)，给 \(W\) 后记为 \(t_W\)。有 \(B f_0=i_P(W:\text{全墙})+t-t_W\)。\(E_P t\le C_B(T+L)\)，\(E_P(t_W)_-\le1\)，\(E_P t_-\le1\)，给第一式。相邻两带的交集 \(C\) 可只含一堵墙，翼为 \(A,B'\)。每个原点的二阶差为
\(i_P(A:B'\mid C)-i_P(A:B'\mid C,W)\)。沿 LB4 的条件积支配给第一项均值上端，两个负部各至多一。该证明只用筛选概率有正下界，**无需** \(W\) 逐点平移不变。末式由 \(W\) 有限直接逐点成立。

离散线性插值（两端弦加 Dirichlet 逆的非负加权差）给 \(f_j\lesssim_* (j+1)J_W/B\)。用 \(j=\lceil B(1-w)\rceil\) 的闭带从外带起点包住每根柱外 \(O_v\)。扩大资料后信息密度的负增量均值至多一。于是
\[
 \omega_B J_W\lesssim_* \frac1B\sum_v[-\log P(W\mid O_v)].        \tag{TR7}
\]
若 \(j\ge B-1\)，零系数直接成立。原点横移任意整格后，常数不变。这给 RCY2 一个免调分色的证明。

在 [RCY4](Column.md) 的稀疏中心上，\(W\) 恰是同一份字，和被揭开哪一根柱无关。用乘积比较分布 \(e^{-\ell_i}/6\) 和星的余量，得 \(E_P(J_W-\sum_j\ell_{W_j})_+\le N\log6+1\)。由 RCY4 两者均值差 \(o(L^2)\)。据此以及 RCY6–7 的逐样本证明，
\[
 \begin{split}
 E_P|J_W-\sum_j\ell_{W_j}|&=o(L^2),\\
 E_P\left(-\log P(W\mid O_v)-\sum_j S_h(t_j,v/B)\right)_+
           &=o(L^2).
 \end{split}                                                      \tag{TR8}
\]
第二式先展开条件字概率。RCY7 对每个字母控制的是自信息减截断得分的**正部**，其中两个译码负对数分别付条件熵，其余比值坏尾、字母上截以及独立交换共付 \(O(1)\)。将 TR7 同 TR8 联用，再除以 \(NL\)。

## 4　全部时间原点

将稀疏中心表作 \(n\) 个循环平移，每次连同切口及空隙一起平移。式中误差对每次平移一致，正部对算术平均用 Jensen 即可。因 \(W_j\) 的规则与网点无关，左端变为
\[
   \omega_B\,\frac1n\sum_t\ell_{W(t)}/L ;
\]
右端为 \(\mathcal S_B/L\)。这里各次登记都由同一份场决定，不能对不同平移相乘成功概率。

对 \(l\ge4\) 令 \(Z_{j,l}=\ell_i/L\) 于 \(H_{j,l}(i)\)，其余置零。对任意固定 \(C\) 及 \(4\le l\le C/\lambda\)，
\[
 E_P\left|\frac1n\sum_j(Z_{j,l}-u^{l-4}Z_{j,4})\right|=o(1).
                                                                    \tag{TR9}
\]
沿 SR7，将 \(n\) 个起点分为 \(m_0\) 长的块。给本块至 \(Y_j\) 的既往时，括号内单个差的条件均值的一范数至多 \(C'\eta+O_\infty\)。具体对既往乘模至多一的测试，在当前四弧同 \(i\) 上，只须读此前原场及 \(i\)。对要求 \(l\) 和只要求四弧的两项都用 SR5，将 \(Q_i^l,Q_i^4\) 换成首项。余量和由 \(\sum_K d_i^4\) 控，系数偏差用 \(\sup_K n d_i\) 及 SR4 对两端平方和的统一界。块内按模 \(l\) 分组，减去各自预测后，同组各差依次正交，因 \(Z_{j,l}\) 至迟由 \(Y_{j+l-4}\) 及以前的记录决定。逐组作二范数界再加，总误差为 \(O(\sqrt{l/m_0}+\eta+m_0/n)+o(1)\)。这也核对了四弧窗口换成增长窗口的条件范围。

平移求和抵消起点差，\(\overline{\ell_W}/L=2\bar Z_{r+8}-\bar Z_{2r+8}-\bar Z_{b+8}\)。由 TR9 及 TR5，右端与 \(d_*\mathcal Y\) 的 \(P\) 下一范差为 \(o(1)\)。先取峰列，再送 \(D_*\to\infty\)。非空支只用 \(E_{P_+}\mathcal Y=o(1)\) 和得分非负。得 TR1–2。若采用 RCY 第四节的环记录，TR8 第二式按同一密度比较逐项换即可。所有结论限于给定读法的必要条件，尚无柱上的物理衰减输入。
