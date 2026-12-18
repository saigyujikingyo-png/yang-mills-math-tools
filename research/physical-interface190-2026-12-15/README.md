# 一道开口的厚窗如何检验中心变号

第 190 轮，2026-12-18。普通四维基本表示 \(SU(2)\) Wilson，沿[同一普通 S1 无界支](math_tools/handoffs/2026-12-15/physical-group120/README.md)。本稿证明一个有条件的上界。对一整块能绕满两个空间方向的原场记录，上一轮只对薄片或少量共同判别函数得到的中心变号限制，现在能用于**每个号各自选择的检验**。代价由时间窗宽、实矩形最大谱指数及待检先验熵决定。这里量的是一次变号权，不能拿作普通标签的个数，也没有得到物理质量隙。

## 1　结论和同史口径

以四边 \(16u_n\) 的工作方圆为单位。\(X=K_n(1)^2/K_n(2)\) 取自 \(u_n(4,8,32)\)。沿 [SS1、SS12–13](math_tools/handoffs/2026-12-15/physical-sheet186/ORBITS.md)、[SS25–27](math_tools/handoffs/2026-12-15/physical-sheet186/RATES.md) 的整格和硬号，\(M=X+O(1)\)。普通单位圆给 \(F_t=i\) 时的原报告 \(Y\) 律为 \(\sigma_i\)。它的时间包络宽 \(0<w<1\)，在 \(x\) 坐标留一段固定正开口。对 \(y,z\) 不限。可加独立种子并作共同的等变后处理。读全边时按同一截口把中心号搬到本窗，\(C=C_g\) 给出 \(\sigma_{gi}=C_*\sigma_i\)。若只读部分信息而不等变，可先对全记录用结论。令
\[
 d_i={1\over2}\|\sigma_i-\sigma_{gi}\|_{\rm var},\qquad
 a_i=a_{ig}{\bf1}_{gi\ne i},\qquad \sum_i a_i^2=O(1).
 \tag{IW1}
\]
变差范数是绝对质量。\(a_{ig}\) 用 [NW5–7](math_tools/handoffs/2026-12-15/physical-weld187/README.md) 在单位圆按一次变号事件定义，无需逆扭迹。若 \(g\) 只沿 \(x\)，在开口放截口后信号为零。

取 \(0<r<1/2\) 小于开口宽度。按共同四体积扣除记
\[
 A_q=\max(0,\log\|W_1^{(q,1,1)}\|),\qquad
 A_*=\max_{q=r,\,3r/2,\,2r,\,1} A_q+(1-r)A_1 .
 \tag{IW2}
\]
\(W\) 是普通实际单片转移，上标为三条空间边长。首指数按整个单位时间计，故用 [G5](math_tools/handoffs/2026-12-15/physical-group120/README.md) 记号是 \(16a_n(16q,16,16)\) 的正部。对固定开口 \(A_*=O_r(1)\)。下文凡取极限，都先指定层号、该层所需的有限矩形和全部整步操作，在同一原历史上按原先外盒再细化的量词取得所需精度，再让层号趋无穷。可用二进有理外包 \(w\) 和内取 \(r\)，长度误差向有余量的一侧放。长圆不是对某一个固定裸格作任意实分数幂。每层内即使取有限个随该层增长的长度，也只用真格整数延长和同史实表的首指数，不假定固定形状余项在所有长圆上一致。

**检验上端。** 取任意 \(0\le b_i\le a_i\)，不要求中心对称。记 \(D=\sum b_i>0,\ \pi_i=b_i/D\)，\(H(\pi)=-\sum\pi_i\log\pi_i\)，并置
\[
 \phi(v)=\tfrac12(1+v)\log(1+v)+\tfrac12(1-v)\log(1-v),\quad
 \bar\phi=\sum_i\pi_i\phi(d_i).
\]
任意固定小 \(\eta>0\)，任意正整数 \(k\)，有
\[
 \boxed{\quad
 \bar\phi\le {H(\pi)\over k}
       +\log\left(1+\sqrt{C_{\eta,w,r}\,k\, e^{(w+2\eta)A_*k}/D}\right).
 \quad} \tag{IW3}
\]
这里及下文常数可依赖原 S1 界，独立于记录维数、先验、\(k,X\)。仅需同一有限表上的 \(k\) 以内各次测试。若 \(\bar\phi>\epsilon>0\)，取 \(k=\max(1,\lceil H(\pi)/(\bar\phi-\epsilon)\rceil)\)，有
\[
 D\le {C_{\eta,w,r}\over(e^\epsilon-1)^2}\,
             k\,e^{(w+2\eta)A_* k}.                              \tag{IW4}
\]
特别令 \(D_\delta=\sum_{d_i\ge\delta} a_i,\ 0<\delta\le1\)，\(\bar A_*=\limsup A_*\)。若有 \(R\) 个候选号，只需付 \(\log R\) 的先验熵。全表有
\[
 \limsup {\log(1+D_\delta)\over\log X}
 \le \min\{1/2,\ w\bar A_*/\phi(\delta)\}.                       \tag{IW5}
\]
先用固定 \(\eta,\epsilon\)，最后才令它们趋零，第一项来自 IW1。在 \(A_*\to0\) 支上，任意固定精度的厚窗可辨权至多 \(X^{o(1)}\)。若 \(A_*\log X=O(1)\)，则为 \(O_\delta(1+\log X)\)。这两个结论不能互换。若移动总权至少 \(X^\theta,\ \theta>0\) 且 \(A_*\to0\)，移动先验下 \(d_i\to0\) 依概率成立，两个假设缺一不可。

## 2　变长热圆如何付磁缝费用

普通转移在共同扣除和 SS1 调平间相差标量。按 [G3](math_tools/handoffs/2026-12-15/physical-group120/README.md)，时长 1、2 的共同迹都是 \(X+O(1)\)，所以每单位时间指数相差 \(O(1/X)\)。下文统一用共同扣除。SS25 的 \(\Pi,\Lambda\) 可仍用 SS1 原窗和原对数，每个固定隙的变换只多 \(O_{\rm tr}(1)\)。长隙另按实际最大根控制，避免把改动重复计入指数。取时间长 \(T\ge 2\)，空间仍为 \(1,1,1\)。电缝 \(tg\) 及磁缝均保留未归一真实正测度。

令 \(\ell=g+g_x x\ne0\)。沿 \(x\) 看静态磁背景 \(t\ell\)，对应无电插入的正迹为 \(M(q;T)\)。对 \(q=r,3r/2,2r\)，换回 \(t\) 为时间即
\[
 M(q;T)=\operatorname{Tr} C_\ell W^{(q,1,1)}_T
      =H_{2,n}+O_r((1+T)^2 e^{A_q T}).                           \tag{IW6}
\]
这里只把 [PE4](math_tools/handoffs/2026-12-15/physical-pressure137/README.md) 用在时间 1、2 的固定矩形。证明时把正根的实指数记作 \(v\)。G3 给 \(\sum v^2e^v=O_r(1)\)，插入是同谱内的收缩。因 \(v\le A_q\)，在 1 处的一阶导数和从 1 到 2 的割线只差常数，所以一阶导数也是 \(O_r(1)\)。从 1 积两次得到 IW6。插值只对已知谱数字做 Taylor，观测本身始终在整数格上。

沿 \(x\) 用 [G7](math_tools/handoffs/2026-12-15/physical-group120/README.md)，在开口中多放或去掉一个 \(C_t\) 或 \(C_\ell\) 的电闭合。它们都是磁行，\(E^-\) 记相应奇空间投影。若 \(S_q\) 为磁转移，则
\[
  2\operatorname{Tr}(S_r E^-)
   \le C_0\{M(r;T)-2M(3r/2;T)+M(2r;T)\}
   \le C_r(1+T)^2 e^{T\max_q A_q}.                              \tag{IW7}
\]
上式只用这三个长度，首个共同项严格消掉。其余 \(x\) 长 \(1-r\) 保留全报告，任意绝对值至多一的联合检测，其积分核的算子范数至多 \(\|S_{1-r}\|\)。由 G6 对任意长 \(x\) 正迹取首指数，静态磁最大指数不超过普通的。再用普通长盒压强按拉长方向递减，空间截面 \(T,1,1\) 的单位 \(x\) 首指数至多 \(T A_1\)。故 IW7 乘 \(e^{(1-r)TA_1}\) 就能付整份记录的未归一变差，指数正好可用 IW2。这一步保留原场的磁面和其余电缝，不要求观测格按时间分解。

在 \(t\) 读法的静态磁背景 \(x\ell\)，其余三轴固定，仍按 [NW8–9](math_tools/handoffs/2026-12-15/physical-weld187/README.md) 在固定正长时间空隙付常数，剩余长段的算子范数至多 \(e^{TA_1}\)。因此对两块时间记录，沿 \(x\) 都留下同一开口，两记录前后都留至少单位时间空隙，记 \(\nu\) 为缝 \(tg\) 下未归一联合律。按 NW11
\[
 tg\longrightarrow t\ell\longrightarrow t\ell+x\ell
                   \longrightarrow x\ell
\]
前两步沿 \(x\)，末步沿 \(t\)。最后在第二块前后加 \(C_\ell\) 并分别消去，反走回去。报告上 \(C_\ell=C_g\)，于是
\[
 \|\nu-C_*^{(2)}\nu\|_{\rm var}
       \le C_r(1+T)^2 e^{T A_*}.                                 \tag{IW8}
\]
第一块可含任意多个短记录。IW8 只翻第二块一次，不对每张短记录重复比较。截口在空隙内移动时带着原报告的局部标架一同移动。若另将闭合缝固定在回程隙，下面的两种摆放取同一位置。

## 3　长弧的记录成为独立重复的精度

在普通单片空间保留 SS13 的共同列 \(V e_i=f_i\ge0,\ P_i=f_i\otimes f_i,\ K=VV^*\)。异常列为零，其余范数为一。以下 \(\|\cdot\|_2\) 对核记 HS，对列向量为 Hilbert 范数。由 SS25–26 与真实谱定理，对固定 \(w>0\) 和所有 \(v\ge w\) 有
\[
 \begin{aligned}
 \|(W_v-I)V\|_2+\|V^*W_v V-I\|_2&\le C_w(1+v)e^{v A_1},\\
 \|W_v\|&\le e^{v A_1}.
 \end{aligned}                                                    \tag{IW9}
\]
确实在 SS25 的窗内，实际共同指数对数矩阵和 \(\Lambda\) 的差为 \(O_{\rm tr}(1)\)，故用 \(|e^{vs}-1|\le v|s|e^{vA_1}\)。窗外用 \(\|(I-\Pi)V\|_2=O(1)\)，再由 \(V^*V-I\) 的 HS 界得第二项。这里 \(\Pi\) 为 SS25 的窗口投影。

在相邻两份 \(Y\) 间放长 \(\eta>0\) 的真空隙。关键是下面的**单侧**估计。竖线表示核逐点取绝对值。设 \(E_i=|W_\eta-P_i|\)，有
\[
       \sup_i\|E_i\|\le C_\eta,\qquad
              \sum_i\|E_i W_w f_i\|_2^2\le C_{\eta,w}.           \tag{IW10}
\]
首项用正核 \(W_\eta+P_i\) 支配。记 \(H_i=W_\eta\circ{\bf1}_{F=i}\)。由于 \(W_\eta-H_i\) 逐点非负，
\[
 \|E_i f_i\|_2\le
 \|(W_\eta-I)f_i\|_2+2\|H_i-P_i\|_2 .
\]
SS13 及 IW9 的固定隙版本给平方和，换入 \(W_w f_i\) 只多首个上端乘固定长 IW9。若去掉掩码，只知道 \(W_\eta\) 的整圈 HS 范数，会多出热秩。

记 \(M_j\) 是 \(j\ge1\) 份记录及其内隙组成的真实转移核值测度，长 \(\ell_j=jw+(j-1)\eta\)，总核 \(W_{\ell_j}\)。记 \(\alpha_{i,j}=\langle f_i,M_j f_i\rangle\)。则
\[
  \left(\sum_i\|\alpha_{i,j}-\sigma_i^{\otimes j}\|_{\rm var}^2\right)^{1/2}
           \le C_{\eta,w}j e^{A_1\ell_j}.                         \tag{IW11}
\]
\(j=1\) 即 [FP10–11 后的两端比较](math_tools/handoffs/2026-12-15/physical-polar189/README.md)。此处只对**单位圆**上的一份报告用该比较，长弧无须再定义一个给号的长圆。对 \(j\ge2\) 在第一个空隙减 \(P_i\)，逐项有
\[
 \begin{split}
 \|\alpha_{i,j}-\sigma_i\otimes\alpha_{i,j-1}\|_{\rm var}
  \le {}&\langle W_w f_i,E_i W_{\ell_{j-1}} f_i\rangle\\
       &+e^{A_1\ell_{j-1}}\|\alpha_{i,1}-\sigma_i\|_{\rm var}.
 \end{split}
\]
右侧取全号二范数时 \(E_i\) 靠左固定短窗，右向量范数直接以上一段的最大根支付。每向右一步，左边乘上的都是概率 \(\sigma_i\)，从不乘第一个对角元的上界。用 IW10 累加即得 IW11。该论证不要求每个号的后验乘积都精确，也没有将给两个端点的真桥换成独立内片。

## 4　互换两个长短空隙

先取 \(j\ge0\) 份记录，再放一份供检验。两者组成第一长弧 \(M=M_{j+1}\)，其后另放一份 \(N=M_1\)。取
\(h=1+j\eta,\ T=\ell_{j+1}+w+2+h=2w+3+j(w+2\eta)\)。
两个空隙按顺序为 \((1,1+h)\) 或 \((1+h,1)\)。回程有 \(C_g\) 缝，变更后搬回报告坐标，记后者减前者的未归一联合差为 \(\Delta\nu\)。则
\[
 {1\over h}\Delta\nu
  =\sum_i a_i\,\sigma_i^{\otimes j}\otimes\sigma_i
                        \otimes(\sigma_{gi}-\sigma_i)
       +O_{\rm var}\big((1+j)e^{TA_1}\big).                      \tag{IW12}
\]
证明如下。记 \(D_h=(W_{1+h}-W_1)/h\)。在 \(\Pi\) 内用 \(e^{(1+h)s}=1+(1+h)s+O((1+h)^2 s^2 e^{(1+h) A_1})\)，窗外用固定时刻 1 的可和热尾。由 SS25–26，
\[
 \|D_h\|_2\le C e^{(1+h)A_1},\qquad
      \|D_h-K\Lambda K\|_{\rm tr}\le C(1+h)e^{(1+h)A_1}.        \tag{IW13}
\]
第一式在窗内用一次导数，在窗外用迹界。第二式中 \(\Lambda-K\Lambda K\) 的迹范数用两件 HS 的乘积控制。于是
\[
 {1\over h}\Delta\nu
       ={\rm Tr}\{M D_h N W_1 C_g-M W_1 N D_h C_g\}.
\]
按 [FP8–10](math_tools/handoffs/2026-12-15/physical-polar189/README.md)，将 \(W_1\) 换成 \(K\) 的变差以 \(\|W_1-K\|_2\|D_h\|_2\) 乘两弧总核的**算子**范数支付。将 \(D_h\) 换成 \(K\Lambda K\) 的余项先拆秩一和，再只对左右向量取逐点绝对值，用 IW13 乘两弧总核范数和 \(\|K\|\)。这对任意联合检测成立。

剩余两弧在 \(V\) 上的矩阵元是正测度，非对角质量矩阵的 HS 范数由 IW9 支付。\(V^*\Lambda V\) 逐项取绝对值后 HS 范数仍有界，另一弧总质量矩阵按算子范数收费。分两次去掉非对角元，费用至多 \(C(1+j)e^{TA_1}\)。只剩
\[
 \sum_{gi\ne i}\langle f_i,\Lambda f_{gi}\rangle\,
           \alpha_{i,j+1}\otimes(\alpha_{gi,1}-\alpha_{i,1}).
\]
先用 SS27 在全号一范数上更换系数，再用 IW11 和 IW1 逐份换回普通独立行。这里每个测试只比较两次摆放，二者的时间长、四体积扣除和电缝都相同。

对 IW12 最后一份用奇投影 \((I-C_*)/2\)。左侧按 IW8 付 \(C(1+T)^2e^{TA_*}/h\)，右侧的主项不变。再对倒数第二份单独用 \(I-C_*\)。令 \(\partial_i=\sigma_i-\sigma_{gi}\)，有
\[
 \boxed{\quad
   \left\|\sum_i a_i\,\sigma_i^{\otimes j}\otimes
             \partial_i\otimes\partial_i\right\|_{\rm var}
     \le C_{\eta,w,r}(1+j)e^{(w+2\eta)A_*j}.
 \quad}                                                          \tag{IW14}
\]
第二次取差只用了测度算子的范数二，不涉及新的磁比较。把 \(h\) 与 \(j\) 一起增长，是将 IW7 的二次代价变成一次的原因。

## 5　只让前缀挑检验，尾两份报平方

现在用一个**辅助统计实验**，不把辅助样本当作 Wilson 圆上已经独立的观测。取 \(I\sim\pi\)，给 \(I=i\) 后抽独立同律的真短窗 \(\sigma_i\)。令 \(H_j=(Y_1,\ldots,Y_j)\)，\(\hat\sigma_j={\cal L}(Y_{j+1}\mid H_j)\)，\(R_j=\tfrac12\|\hat\sigma_j-C_*\hat\sigma_j\|_{\rm var}\)。在 IW14 试
\(f_{H_j}(Y_{j+1})f_{H_j}(Y_{j+2})\)，其中 \(0\le f\le1\) 是给定前缀后预测律和其中心像的最优事件。可取共同的控制测度 \(\sum_i(\sigma_i+C_*\sigma_i)\) 下的密度差正集。给原号和前缀后，两次差分积分正好给平方。因此即便批外诸号任意，改成 \(b_i\le a_i\) 只会降低此测试。给前缀后 Jensen 得
\[
 D\,{\mathbb E}R_j^2
   \le\sum_i b_i\int\left(\int f_h\,d\partial_i\right)^2
                             \sigma_i^{\otimes j}(dh)
   \le C_{\eta,w,r}(1+j)e^{(w+2\eta)A_* j}.                      \tag{IW15}
\]
这里不主张有符号和的变差范数对逐项减权单调。

给原号 \(i\) 取反对称函数 \(l_i\) 为 \(d\partial_i\) 的符号，零处取零。则 \(\int l_i\,d\sigma_i=d_i\)，\(|\int l_i\,d\hat\sigma_j|\le R_j\)。用均值 \(l_i\) 放一枚二元票，条件 KL 的数据加工给
\[
 D_{\rm KL}(\sigma_i\|\hat\sigma_j)
 \ge D_{\rm KL}\left({\rm Bern}\left({1+d_i\over2}\right)
               \middle\| {\rm Bern}\left({1+\int l_i\,d\hat\sigma_j\over2}\right)\right)
 \ge \phi(d_i)-\log(1+R_j).                                       \tag{IW16}
\]
检验 \(l_i\) 可以因 KL 左边的号而变，不用于 IW15 的试探。均值取后验再取前缀，独立重复的链式给
\[
 H(\pi)\ge I(I;H_k)=\sum_{j=0}^{k-1}{\mathbb E}D_{\rm KL}(\sigma_I\|\hat\sigma_j)
       \ge k\bar\phi-\sum_{j<k}\log(1+\sqrt{{\mathbb E}R_j^2}).
\]
结合 IW15 即 IW3–5。取 \(\pi\) 为全部移动权，IW16 还有更直接的用法。定义
\[
 \mathcal I_j=I(I;Y_{j+1}\mid H_j),\qquad
 \mathcal R_j=I(I;Y_{j+1}\mid H_j)-I(I;[Y_{j+1}]_C\mid H_j),
\]
方括号为对合的轨道。因为 \(l_i\) 在对合内变号，用 IW16 时可否把 \(\mathcal I_j\) 直接改成 \(\mathcal R_j\) 取决于预测在轨道内的偏斜。下式给肯定答案。独立公平位翻动下一份读数得到 \(Y'\)，则
\[
 \mathcal R_j=\sum_i\pi_i\,{\rm JS}(\sigma_i,C_*\sigma_i)
          -{\mathbb E}{\rm JS}(\hat\sigma_j,C_*\hat\sigma_j)
 \ge \sum_i\pi_i\,{\rm JS}(\sigma_i,C_*\sigma_i)
          -(\log2)\sqrt{{\mathbb E}R_j^2}.                        \tag{IW17}
\]
等式直接将两个条件互信息相减，给轨道后 \(Y'\) 为均匀，故保留恰好轨道信息。若 \(\nu\) 为任意行，\(m=(\nu+C_*\nu)/2\)，\(s=d(\nu-C_*\nu)/(2dm)\)，则 \({\rm JS}=\int\phi(s)\,dm\)，介于 \(\phi(d)\) 和 \((\log2)d\) 之间，\(d=\int|s|dm\)。这是凸性及端点弦。特别不能用 \((\log2)d^2\) 作一般上界。两行只在概率 \(d\) 上各有互斥的标记即达线性上端。由 \((\log2)r\le\log(1+r)\) 对 \(0\le r\le1\)，IW3 中的 \(\bar\phi\) 实际可换为平均 JS，左边的预算还可从 \(H(\pi)\) 降到 \(I(I;H_k)-\sum_{j<k}I(I;[Y_{j+1}]_C\mid H_j)\)。在有大量与中心无关的观测时，这个扣项有意义。

## 6　适用分支和可证伪点

* [T6](math_tools/handoffs/2026-12-15/physical-torus135/README.md) 的中段提取上，\(n\) 为起层，\(\epsilon=c_n+X_n^{-1}\downarrow0\)，工作层为那里指定的 \(m=n+j\)。每个固定开口有 \(A_*(m)=O_r(\epsilon^{0.48})\)。因此在 \(X_m\to\infty\) 时 IW5 给次幂结论。没有将 \(X_n\) 与 \(X_m\) 直接替换，也没有从 \(c_n\to0\) 推出 \(\epsilon^{0.48}\log X_m=O(1)\)。对 \(A_*\) 仅有界的层，任意 \(\theta>0\) 和固定 \(\delta>0\)，可在 \(x\) 开口固定后，把 \(w\) 预选得足够小使 IW5 右端小于 \(\theta\)。常数依赖 \(w\)，无法由此付任意长厚度。
* 这是原场上的限制，假设 \(D_\delta\ge X^\theta\) 就给矩形首指数的必要下端 \(w\bar A_*\ge\theta\phi(\delta)\)。仍可能整份变号权次幂，或者全部信号只由闭合失去开口的记录看见。两种情形本轮均未排除。将 IW8 误用到**无缝**普通圆会抹去真标签，不能这样做。
* 紧致 \(U(1)\) 也可有二阶中心。论证的动力学前提是 S1 及同史换轴核的定量热表，二元对合本身无法分开三色 Maxwell。三色自由场的一根非零纵动量频率为 \(2\pi/x\)。在 \(x=Y\) 时乘 \(Y\) 得 \(2\pi\)，在固定 \(Y\) 后 \(x\to\infty\) 则趋零。IW5 没有改变这两种极限。对固定形状、普通热迹有限且尺度不变的共形候选，\(X\) 不无界，热表有两档不同能量时严格对数凸。这里没有排除纯规范体系的共形窗口，带伴随物质的候选也要重验 G6 和各轴的自旋结构，不能以周期超迹代替热迹。单一解禁闭临界厚度 \(Z_c\) 没有提供这里沿 \(u_n\) 无界的同史四轴前缀，不能从临界点局部拟合推出 IW5 或统一物理正隙。
* 计算入口为同目录的 check.py，附 --lean 可核标量。计算仅用于检验有限正核、误差记账、中心检验与反例，未对任何生产场估计 \(D_\delta\) 或 \(A_*\)。三份并行工作见[厚度与外框](math_tools/handoffs/2026-12-15/physical-perimeter190/README.md)、[两向墙](math_tools/handoffs/2026-12-15/physical-cap190/README.md)、[共享原边](math_tools/handoffs/2026-12-15/physical-string190/README.md)。
