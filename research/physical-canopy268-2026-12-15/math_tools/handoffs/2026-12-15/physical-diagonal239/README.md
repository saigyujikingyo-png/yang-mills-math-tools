# 第 239 轮　两斜墙切出两个菱形，错位只能由两次反射都变号的部分承担

2026-12-27，EX 爱因斯坦，式号 EDI。[离线复算](check.py) · [Lean 有限引理](Audit.lean) · [单条斜缝 EHX](../physical-helix238/README.md) · [普通开窗热迹 SEC](../physical-sectors238/README.md)

在真实普通正方形上，用 \(p\) 表示一轴首簇全并标记的极限质量，\(q\) 表示两轴同时有标记的极限质量。本文给两种**不需读标记**的检验，给出 \(q\) 的下端。

* 沿一张斜墙，把另一斜率的若干截面各分成两条半墙。每两相邻截面之间只算一个带边界的矩形核。换接两份半墙，得到一个有号对数交比。若 \(q<p\)，在至少 \(2(p-q)\) 的原场质量上，**任意两处**交比之和都须超过任意固定门槛。两种斜率、任意固定有限批基墙要在同一份场上全部通过。给原场后，另抽切面高斯的条件失败率可低于任意预定正值。见 EDI14–18。
* 把普通的两张对径墙用真半圆核配对，截成由 \(L\) 条物理谱列生成的至多 \(L(L+1)/2\) 维表。保留配对根接近一的部分，在一个菱形里作条件平均，然后只留在两条斜墙反射下都变号的部分。记所得映射的算子范数平方按 EDI26 取限为 \(b\)。则 \(q\ge p-2b p(1-p)\)。特别，**\(b\le1/2\) 就给 \(q\ge p^2\)**。见 EDI19–27。

在开窗消失分支，两个下端还必须装进 SEC 的普通受限热迹。EDI32 把斜矩形检验、变号检验、按横轴与纵轴同时分组的普通热迹放在一条不等式里。本文没有在指定 Wilson 历史上证明 \(b\le1/2\) 或矩形检验的紧性。

## 1　一个普通圆上的两个真实切口

取 [EHX1–5](../physical-helix238/README.md) 的几何与同一物理提取。四维各向同性基本表示 \(SU(2)\) Wilson，正边概率 Haar，反行读逆，每张正面权 \(\exp[-\beta(1-\Re U_p)]\) 一次，实部为实半迹。保留所有真实时间键、点规、Gauss 全迹、动量、扇区及整数重数，指定支撑相、裸史及共同体积减法不变。用 \(u_j=2^ju_0\) 量长，\(k=u_jd_N\) 为一单位的格步数，\(\beta\to\infty,\ \beta=O(\log k)\)。以下 \(N\) 专指方形边长的格数。记
\[
 (t,x,y,z)=(4,4,8,32)k,\qquad N=4k,\quad M=N/2,\quad
 u=x-t,\quad v=x+t .                                            \tag{EDI1}
\]
两种斜坐标在提升格上同奇偶。先定有限几何、正物理长度、正余量、谱截断、门槛及相容取整，再于充分晚外盒及各自充分细原格取原二重限，再升物理层，记为星限。标记截断 \(\epsilon\downarrow0\) 在星限后，所得消失量写 \(o_{\rm v}(1)\)。另加的谱列数、门槛或管长各按所述次序在物理限后增长。具体均可在共同细化的子列上做。有界数表必要时按同一提取再细分。没有联合放大格数与菜单。

沿用 [EA1–7](../physical-arms204/README.md)、[STK16](../physical-stack237/README.md) 的普通全尾 S1、标准 \(4,8,32\) 空间的单位热长热秩有界及 DAP10 正峰同一提取。按 [RIB29 前](../physical-ribbon236/README.md) 用整个首簇投影对角与单位热长概率对角的比值作全并标记 \(h_x(j)\)，读 \(x=j\) 墙的全部切向键，\(h_t(j)\) 按换轴定义。该读法在切向平移和切向反射下严格不变。记 \(P\) 为真圆律，以下也用于保持原边边缘的高斯增广。取
\[
 \begin{split}
 H_x&=h_x(0),\qquad H_t=h_t(0),\qquad D=H_x-H_t,\\
 p_k&=E H_x=E H_t\longrightarrow_{\rm v}p>0,\qquad
 q_k=E H_xH_t\longrightarrow_{\rm v}q,\\
 \delta&=\sup_{e=x,t;\ j}P\{h_e(j)\ne H_e\}=o_{\rm v}(1),\qquad
                  P\{D\ne0\}=2(p_k-q_k).
 \end{split}                                                     \tag{EDI2}
\]
\(q\) 取任意共同聚点。§2–4 只用标记的对称、同向一致和普通固定热长迹有界。§5 再要求所有相应首分量都满足 [BU28](../physical-bulk201/README.md) 的固定正开窗消失。标准热概率 \(p_i\) 的 \(X_j=(\sum p_i^2)^{-1}=O(1)\)、\(X_j\sum_i p_i(X_jp_i-1)^2=O(1)\) 和 \(u_j^4P(\infty,u_j,u_j,u_j)\) 正峰均按 EHX 原义保留。

### 1.1　同一张面不会被两个高斯切两次

在任意有限批互异的偶数 \(u\) 层和偶数 \(v\) 层切开。每层给出整层 \(y,z\) 正键。对左下角为 \((x,t)\) 的 \(xt\) 面，中心的斜坐标为 \((x-t,x+t+1)\)，两数奇偶不同。故至多一类切面穿过内部。若有，沿该面的一条对角取两个同起终点的半路积 \(A,B\)，引入单独标准四维高斯 \(\xi\)，用
\[
 e^{-\beta(1-\Re AB^{-1})}
    =\int e^{\sqrt\beta\,\xi\cdot A-\beta}
            e^{\sqrt\beta\,\xi\cdot B-\beta}\,d\gamma(\xi).         \tag{EDI3}
\]
把 \(\xi\) 加入所在切层。给原场后按均值 \(\sqrt\beta(A+B)\)、单位协方差的独立高斯抽。端点换序时两半路读逆，\(\xi\) 作四元数共轭。端点点规的正交作用与 [EHX2](../physical-helix238/README.md) 一致。未使用的切层高斯直接积掉。整面在界内按两半分摊，在交线上的 \(yz\) 面可按四分之一分摊，给定边界后都只贡献常数。没有复制交线上的横键。

先在 \(u=v=0\bmod N\) 作两切，联表记 \(W=(Y_+,Y_-)\)，两交点为 \(O=(0,0), C=(M,M)\)。每条斜墙由 \(O\) 到 \(C\) 的两条半墙组成，绕满 \(y,z\)。把两次反射记为
\[
 r_+(x,t)=(t,x),\qquad r_-(x,t)=(-t,-x).
                                                                    \tag{EDI4}
\]
前者逐点固定 \(Y_+\)，交换 \(Y_-\) 的两半，后者正相反。半墙坐标统一由 \(O\) 指向 \(C\)，包括 EDI3 的端点顺序。两个反射在 \(W\) 上保律，交换且平方为一。以下对函数也记其拉回为 \(r_\pm\)。

### 1.2　菱形内的真积分

用 \(x,t\) 到零的圆距比较给内部归属。圆距 \(d(x,0)<d(t,0)\) 的一侧记为 \(\mathcal B\)，另一侧为 \(\mathcal A\)。沿 \(x,t\) 的边按中点归属，另外两向按所在点归属。等距处只有已给的墙资料。提升到 \(0\le u\le N\) 后这两块就是 \(v\) 长各为 \(N\) 的两个矩形，映回方形是两个菱形。任何未切 \(xt\) 面都不横跨两块，切面已用 EDI3，含一个 \(x,t\) 方向的混合面只投影到一条边，故给 \(W\) 后两块严格独立。

写 \(X_j\) 为 \(x=j\) 的完整普通墙，\(T_j\) 为 \(t=j\) 的完整普通墙，按换轴同构其坐标。除已给的交线外，
\[
            (X_0,T_M)\subset\mathcal B,\qquad
            (T_0,X_M)\subset\mathcal A .
                                                                    \tag{EDI5}
\]
令 \(\pi\) 为 \(X_0\) 的真边缘，\(\mu\) 为 \(W\) 的真边缘。定义从 \(L^2(\pi)\) 到 \(L^2(\mu)\) 的收缩
\[
   \Gamma f=E[f(X_0)\mid W],\qquad
   \Pi_{--}=(I-r_+)(I-r_-)/4 .
                                                                    \tag{EDI6}
\]
\(\Gamma\) 只须在 \(\mathcal B\) 内按真条件作一次归一积分。若两菱形积分为 \(Z_{\mathcal A}(W),Z_{\mathcal B}(W)\)，则 \(\mu\) 的密度正比于二者乘积，边界面按上述约定。绝不能改成一块的平方。由 EDI5 和 \(r_+\) 的对称性，对任意实二范读数有
\[
       E[f(X_0)g(T_0)]=\langle\Gamma f,r_+\Gamma g\rangle_\mu .
                                                                    \tag{EDI7}
\]
这里只在给定**两条**斜墙后用条件独立。单条斜墙不能分隔这两张普通墙。

## 2　错位量的正平方及标记的恢复

以 \(h\) 记 \(H_x=h(X_0)\) 的读法。由 \(h\) 在切向反射下不变，\(r_+r_-\Gamma h=\Gamma h\)，故 \(r_+\) 变号部分已经在 \(r_-\) 下变号。令
\[
       V=E\operatorname{Var}(H_x\mid W),\qquad
       s(W)=E[D\mid W]=2\Pi_{--}\Gamma h .
\]
由 EDI7 和 \(h^2=h\) 得逐格恒等式
\[
 \boxed{\qquad p_k-q_k=V+2\|\Pi_{--}\Gamma h\|_2^2,\qquad
                              0\le 2V\le\delta .\qquad}            \tag{EDI8}
\]
确实给 \(W\) 后 \(H_x\) 与 \(h_x(M)\) 独立，两者平方差的条件平均为两条件方差之和再加条件均值差的平方。平移 \((M,M)\) 保持 \(W\) 生成的完整资料，互换这两个标记，故两条件方差的**期望**相同。用 EDI2 得 \(2V\le\delta\)。交换轴给另一个相同上端。于是 \(E[(D-s)^2]=2V\)。两次反射都变号的部分由两对半墙的**相对顺序**决定。固定各对的无序值和交线后，两个交换各自保律，四种顺序等权，重合轨道按重数计。这个有号部分在只给一对半墙时全部消失。

把交点改为 \(x_*=(a+b)/2,\ t_*=(b-a)/2\)，即沿 \(u=a,\ v=b\bmod N\) 切，\(a,b\) 均偶。记对应联表 \(W_{ab}\) 上的预测为
\[
 s_{ab}=E[h_x(x_*)-h_t(t_*)\mid W_{ab}],\qquad
  \|s_{ab}-D\|_1\le 2\delta+4V\le4\delta .                        \tag{EDI9}
\]
对任意二值 \(H\) 和已给资料 \(\mathcal F\)，有 \(E|H-E(H\mid\mathcal F)|=2E\operatorname{Var}(H\mid\mathcal F)\)，只须按两种取值相加。两次局部预测各付 \(2V\)，平移回根再各付 \(\delta\)。反射变号逐格成立，条件积分可以取对称版本。此结论也适用于只读 \(W_{ab}\) 的函数放回同一份多墙增广原场。下节用 EDI9 消去标记，不需要计算这些预测。

## 3　任意两处换接的有号对数交比

固定 \(u=a\) 一张基墙，选择互异 \(v=b_0,\ldots,b_{m-1}\)，按提升顺序排，\(b_m=b_0+N,\ m\ge2\)。各间隔为固定正物理比例。条件给基墙，暂把其它平行基墙的高斯积掉。沿 \(a\le u\le a+N\) 提升，\(v\bmod 2N\)。上边界使用下边界平移 \(N\) 的实值。对第 \(i\) 个 \(v\) 截面，
\[
 A_i=\text{在 }b_i\text{ 从下向上的半墙},\qquad
 B_i=\text{在 }b_i+N\text{ 从上向下的半墙},\qquad
       (A_m,B_m)=(\mathfrak r B_0,\mathfrak r A_0).               \tag{EDI10}
\]
下、上指 \(u=a,a+N\)。\(\mathfrak r\) 把半墙端点换序并处理 EDI3 的逆向。\(A_i,B_i\) 的两头分别是同一对实交线。最后一步必须既换两半，又反向。

给实得基墙，在 \(a\le u\le a+N,\ b_i\le v\le b_{i+1}\) 内留两侧半墙 \(c,d\)，积分其它未给资料，记为 \(L_i(c,d)>0\)。没有对给定的基墙假设这个核自伴。另一块平移 \(N\) 的矩形由绕基墙的反射
\[
         (u,v)\mapsto(a+N-(u-a),v+N)
\]
取得。它逐点固定实际基墙，在提升坐标交换上下界。按照 EDI10 定向，两块使用同一个 \(L_i\)。所以给基墙后的有序半墙密度及读数为
\[
 \begin{split}
 w&\ \propto\ \prod_{i=0}^{m-1} L_i(A_i,A_{i+1})L_i(B_i,B_{i+1}),\\
 \ell_i&=\log\frac{L_i(A_i,A_{i+1})L_i(B_i,B_{i+1})}
                    {L_i(A_i,B_{i+1})L_i(B_i,A_{i+1})}.
 \end{split}                                                      \tag{EDI11}
\]
底是各半墙内横键 Haar 和切面高斯的积。交线全给，沿中间边界的单列因子在比值里抵消。\(m\) 个矩形的上、下边随位置改变。最后一步仍用 EDI10。

取 \(0\le i<j<m\)，只把编号 \(i+1,\ldots,j\) 上的 \(A,B\) 互换，记为 \(F_{ij}\)。它在报告底上保体积，内部因子仅换名。两头给
\[
 \frac{w(F_{ij}W)}{w(W)}=e^{-\ell_i-\ell_j},\qquad
 s_{a b_i}(F_{ij}W)=s_{a b_i}(W),\qquad
 s_{a b_j}(F_{ij}W)=-s_{a b_j}(W).                               \tag{EDI12}
\]
末两式只用每次预测的两墙边缘。\(F_{ij}\) 在该报告底上操作，没有声称能直接交换一份已给全场内的矩形私键。

简记 \(s_i=s_{a b_i},\ s_j=s_{a b_j}\)。取 \(U=(s_i s_j)_+\)，\(e=|D-s_i|+|D-s_j|\)。因 \(|D|,|s_i|,|s_j|\le1\)，有 \(|D^2-s_i s_j|\le e\)，故
\[
 D^2\le U+e,\qquad U\circ F_{ij}=(-s_i s_j)_+\le e,\qquad
 E e\le8\delta .
                                                                    \tag{EDI13}
\]
令 \(B=\{\ell_i+\ell_j\le v_0\}\)。在 \(B\) 上 \(w(W)\le e^{v_0}w(F_{ij}W)\)。只对报告可读的 \(U\) 换元，得 \(E[1_B U]\le e^{v_0}E[U\circ F_{ij}]\le8e^{v_0}\delta\)。\(e,D\) 始终按未交换的真场计。于是
\[
 \boxed{\qquad P(D\ne0,\ \ell_i+\ell_j\le v_0)
                       \le8(1+e^{v_0})\delta .\qquad}             \tag{EDI14}
\]
这是逐有限格的有号比较，适用于每一对，不能把有号和换成两个绝对值作为同等强度的要求。

取一批偶 \(u\) 墙和偶 \(v\) 墙，均有至少两张。每张任选为基墙，用对面斜率的固定子菜单算 EDI11。换基方向时只须将 \(t\) 反向。可在同一份增广原场上取全部这些检验。记总的两处换接数为 \(J\)，通过事件为 \(\mathcal E(v_0)=\{\text{每一对的和}>v_0\}\)。得
\[
 \begin{split}
 P(\mathcal E(v_0))&\ge2(p_k-q_k)-8J(1+e^{v_0})\delta,\\
 \mathscr T&=\inf_{\text{固定有限布局}}\ \inf_{v_0>0}
                \liminf_*P(\mathcal E(v_0))\ \ge 2(p-q).
 \end{split}                                                      \tag{EDI15}
\]
下极限在选定共同提取内。任一布局中只要一张基墙上最小和次小的 \(\ell\) 的和在上尾紧，便得到 \(q=p\)。用几张基墙的最小值上尾紧也行。若 \(q=0\)，每张基墙都至少有 \(m-1\) 处 \(\ell_i>v_0/2\)，各批同时如此的下端至少 \(2p\)。一处低值若为负，还须由其余**每一处**补偿。这里未给 \(m\) 随裸格增长的结论。

**回到原边。** 给未增广的全体原边 \(U_{\rm raw}\)，记 \(d_{v_0}=P(\mathcal E(v_0)^c\mid U_{\rm raw})\)，只对 EDI3 的真高斯后验取概率。因 \(D\) 只读原边，EDI14 的并界给 \(E[D^2 d_{v_0}]\le 8J(1+e^{v_0})\delta\)。对任意固定 \(0<\zeta<1\)，条件失败率的 Markov 界给
\[
 \begin{split}
  P_{\rm raw}(d_{v_0}\le\zeta)
    &\ge 2(p_k-q_k)-8J(1+e^{v_0})\delta/\zeta,\\
  \mathscr T_0&=\inf_{\text{固定有限布局}}\ \inf_{v_0>0,\ 0<\zeta<1}
      \liminf_*P_{\rm raw}(d_{v_0}\le\zeta),\qquad
  2(p-q)\le\mathscr T_0\le\mathscr T .
 \end{split}                                                      \tag{EDI15a}
\]
末个上端用 \(P(\mathcal E(v_0))\ge(1-\zeta)P_{\rm raw}(d_{v_0}\le\zeta)\)，先固定门槛过星限，再减 \(\zeta\)。即使增广单次通过概率很高，仍可查原边上的条件通过率是否足够集中在一附近。

### 3.1　固定无序半墙后也能检验

只留每对半墙的无序值和基墙，考虑实得顺序及全反序这一类的条件概率 \(R\)。由于每个半墙内有连续高斯，正宽时可忽略相等的零集。其余类别由各处是否切换的偶子集唯一编号。于是
\[
 \begin{split}
 R^{-1}&=\sum_{\substack{I\subset\{0,\ldots,m-1\}\\ |I|\ {\rm even}}}
                \exp\left(-\sum_{i\in I}\ell_i\right)\\
        &=\tfrac12\left\{\prod_i(1+e^{-\ell_i})+
                             \prod_i(1-e^{-\ell_i})\right\}.
 \end{split}                                                      \tag{EDI16}
\]
非空偶子集可两两配对。通过本基墙的全部 EDI14 时，有
\[
          1-R\le(2^{m-1}-1)e^{-v_0}.
                                                                    \tag{EDI17}
\]
反过来，任一两项和 \(\le v_0\) 就有 \(R\le(1+e^{-v_0})^{-1}\)。按相同布局记 \(R_{\min}\) 为所有实得类别概率的最小值，则
\[
       \inf_{\zeta>0}\liminf_*P\{R_{\min}>1-\zeta\}
       =\inf_{v_0>0}\liminf_*P(\mathcal E(v_0))\ge 2(p-q).
                                                                    \tag{EDI18}
\]
这里只保留相对顺序，单张基墙的整体反序始终公平。固定格上的每种相对顺序都有正概率。

## 4　只让普通热谱的有限份乘积去测两次变号

本节试验只用一对交叉斜墙。所有算子均在真实普通物理圆或它的边缘上，没有引入辅助热浴。

### 4.1　普通对径配对的正截断

沿 \(x\) 取普通一步传递 \(S\)，首根归一，底 \(dx\) 为整墙概率积 Haar。格上 \(K_k=\operatorname{Tr}S^N\)，\(\pi(x)=S^N(x,x)/K_k\)。同一 \(dx\) 上的实正交本征列记 \(\phi_i\)，正本征值 \(\exp(-E_{i,k}/k)\) 按从大到小排列，零根略去。由真物理时间的两条臂，
\[
 \begin{split}
  \langle f,A g\rangle_\pi &= E[f(X_0)g(X_M)],\\
  A(x,x')&=\frac{S^M(x,x')^2}{K_k\pi(x)\pi(x')}\quad
             \text{相对于 }d\pi(x)d\pi(x'),\\
  A_L&=\frac1{K_k}\sum_{i,j\le L} e^{-2(E_{i,k}+E_{j,k})}
                    |\psi_{ij}\rangle\langle\psi_{ij}|,\qquad
           \psi_{ij}(x)=\phi_i(x)\phi_j(x)/\pi(x).
 \end{split}                                                      \tag{EDI19}
\]
平方逐元取。紧格上 \(\pi>0\)。每项是一列乘自身，故 \(0\preceq A_L\preceq A\preceq I\)，末项用条件平均收缩。确实有限截断的半圆核在 Hilbert–Schmidt 范数中收敛，平方在一范数中收敛，先对有界读数取限再稠密延拓。设
\[
 \tau_L=K_k^{-1}\sum_{i>L} e^{-4E_{i,k}},\qquad
   0\le\langle f,(A-A_L) f\rangle_\pi\le 2\sqrt{\tau_L}
                   \quad (|f|\le1).                              \tag{EDI20}
\]
对两份半圆核的和与差用 Cauchy 即得。按 [SEC2](../physical-sectors238/README.md) 的同格热尾估计，
\(\tau_L\le (\operatorname{Tr}S^M)^2/[(L+1)K_k]\)，固定方盒先取星限再增 \(L\) 得零。这里无须控制每个极高能裸列的四阶矩。

还可直接用 Bessel 不等式。记 \(a_i=e^{-2E_{i,k}}\)，缺列补零。遗漏的有序对都满足 \(i>L\) 或 \(j>L\)，故对 \(|f|\le1\)
\[
 \begin{split}
 \langle f,(A-A_L)f\rangle_\pi
 &\le \frac{2a_{L+1}}{K_k}\sum_i a_i
              \sum_j |\langle \phi_j,f\phi_i\rangle_{dx}|^2\\
 &\le \frac{2a_{L+1}\operatorname{Tr}S^M}{K_k}
 \le \frac{2(\operatorname{Tr}S^M)^2}{(L+1)K_k}.
 \end{split}                                                      \tag{EDI20a}
\]
内和至多为 \(\|f\phi_i\|^2_{dx}\le1\)，未用正根列在全 Haar 空间完备。下文令 \(r_L=\min\{2\sqrt{\tau_L},2a_{L+1}\operatorname{Tr}S^M/K_k\}\)。

令 \(P_\circ\) 为 \(L^2(\pi)\) 内零均值且切向 \(t\) 反射偶的正交投影。还可同时要求切向平移、点规和切向中心变换不变，因为首簇全并标记在这些变换下不变。下文只用前两项。对固定 \(0<\eta<1\)，令
\[
 \begin{split}
 Q_{\eta,L}&=\mathbf1_{[1-\eta,1]}(P_\circ A_L P_\circ),\\
 b_{\eta,L,k}&=\|\Pi_{--}\Gamma Q_{\eta,L}\|_{\rm op}^2
                       \in[0,1].
 \end{split}                                                      \tag{EDI21}
\]
\(Q_{\eta,L}\) 的秩至多 \(L(L+1)/2\)，为零时 \(b_{\eta,L,k}=0\)。只有普通谱列的乘积需要通过菱形。若 \(e_i\) 为 \(Q_{\eta,L}\) 的实正交基，将
\[
 g_i(W)=\tfrac14\{\Gamma e_i(W)-\Gamma e_i(r_+W)
                     -\Gamma e_i(r_-W)+\Gamma e_i(r_+r_-W)\}
 \quad\Longrightarrow\quad
 b_{\eta,L,k}=\lambda_{\max}\big[E_\mu g_i g_j\big]_{ij}.          \tag{EDI22}
\]
这张有限表保留普通热重数。切在重根内可用任何一组实正交列，或把该重根补齐。阈值是对径配对算子的阈值，既不定义 \(S\) 的能窗，也不定义辅助过程的隙。

### 4.2　为何宁可截普通半圆，也不先截斜墙

置 \(f=h-p_k\)，有 \(|f|\le1\)、\(P_\circ f=f\)、\(\|f\|^2=p_k(1-p_k)\)。注意 \(H_x\) 由整面低根投影的对角比值作阈值，未假定这个非线性函数本身只有低频。利用普通相对两墙，
\[
 \begin{split}
 \langle f,(I-A)f\rangle_\pi
     &=\tfrac12 E[(h(X_0)-h(X_M))^2]\le\delta/2,\\
 \|(I-Q_{\eta,L})f\|^2&\le(\delta/2+r_L)/\eta .
 \end{split}                                                      \tag{EDI23}
\]
第二行用 EDI20、20a 和谱投影。因为常数的两次变号投影为零，EDI8 给
\[
 \boxed{\quad
 p_k-q_k\le\delta/2+
    2\left(\sqrt{b_{\eta,L,k}\,p_k(1-p_k)}
           +\sqrt{(\delta/2+r_L)/\eta}\right)^2 .
 \quad}                                                           \tag{EDI24}
\]
反方向还可用任一正下端。若能找到 \(z\in{\rm ran}\,Q_{\eta,L}\) 满足
\(\|z-f\|\le e\)，则
\[
                p_k-q_k\ge2(\|\Pi_{--}\Gamma z\|-e)_+^2 .        \tag{EDI25}
\]
这一式需要近似标记的一列，单有 EDI22 的大根不够。

在选定共同提取内，取
\[
 b=\inf_{0<\eta<1}\liminf_{L\to\infty}\limsup_* b_{\eta,L,k}.
                                                                    \tag{EDI26}
\]
不要求 \(L\) 增加时谱投影单调。先固定 \(L,\eta\)，在 EDI24 按 EDI2 取标记限，再放大 \(L\)，最后对 \(\eta\) 取下确界。于是
\[
 \boxed{\qquad q\ge p-2b\,p(1-p),\qquad
 q=0\ \Longrightarrow\
      p\le\tfrac12,\quad b\ge\frac{1}{2(1-p)}>\tfrac12 .\qquad}   \tag{EDI27}
\]
\(p\le1/2\) 也由两事件的并得到。若 \(b=0\)，即有 \(q=p\)。若能把 \(b\) 压在 \(1/2\)，则 \(q\ge p^2\)，不必证明变号部分全灭。仅用 \(b\le1\) 给 \(q\ge 2p^2-p\)，弱于直接的并事件下端 \(q\ge\max(0,2p-1)\)。在 \(1/2<p<1\) 时两下端相差 \((2p-1)(1-p)>0\)。

**阈值核查。** 取一枚概率 \(2p\) 的公共开关，\(0<p\le1/2\)，再取两个独立公平符号，分别对应两次反射。开关开时以两符号之积决定 \(H_x,H_t\) 哪一枚为一，关时两者都为零。每枚在相对墙上原样复制。条件给开关和两符号后墙读数确定，条件独立成立。若普通墙只报本方向的位，中心化表只有一维，两次变号的平方范数为 \(p/2\)，总平方范数为 \(p(1-p)\)，恰取 EDI27 的门槛。它仅核几何投影以后的标量常数，未声称有 Wilson 局部实现。与 [NMR1、51](../physical-marker238/README.md) 一样，单凭四轴普通正性不能推出所需的反向上端。

## 5　把交集质量分到 SEC 的开窗受限热迹

加上前述每个横轴首分量的 BU28 开窗消失假设。取 [SEC1–13](../physical-sectors238/README.md) 的 \(T=4\) 版本，令 \(H\) 为沿 \(t\) 的普通物理极限能量，\(K=\operatorname{Tr}e^{-4H}=\lim_*K_k\) 由方盒换轴。这里 \(H\) 是能量算子，\(H_t,H_x\) 是事件。用 \(J_x,J_t\) 表两轴的 EA4 分量标记，按 SEC5 下方的数值表合为类 \(c,d\)，类 \(0\) 专指不在首簇可见并内。在两轴上按反射换轴取同一套读法。EA4 的分量并与 EDI2 全并的极限分歧为零，因两者在每条保留谱列上都强到同一投影，余谱按热尾截去。记
\[
 q_{cd}=\lim_{\rm v}P(J_x=c,J_t=d)=q_{dc},\qquad
 p_c=\sum_d q_{cd},\quad
 p=\sum_{c\ne0}p_c,\quad q=\sum_{c,d\ne0}q_{cd}.                 \tag{EDI28}
\]
取共同细化确定这张有限表。换轴配对只由普通方盒交换确定，未给任何同名类的交集预设正性。

\(P_d\) 为沿 \(t\) 的 EA2 分量支撑投影在类 \(d\ne0\) 内的和，\(P_0=I-\sum_{d\ne0}P_d\)。它们与 \(H\) 交换，也与每个开窗乘子压缩 \(M_A\) 交换。后一项可在有限格直接检验。以 \(h^t_d\) 记相应类的墙事件乘子，先对两条保留谱向量的格代表 \(v_k,w_k\) 写
\(\langle h^t_d w_k,A_k v_k\rangle=\langle w_k,A_k h^t_d v_k\rangle\)。
EA5 的强收敛和 \(\|A_k\|_\infty\le1\) 允许在两边分别换成 \(P_d\)。再密度延拓。这个步骤无需给任意两个不同的 \(M_A\) 假定交换。

对 \(c\ne0\)，沿用 SEC11–15 的
\[
 \begin{split}
 \mathcal V_c&=\bigcap_A\ker(M_A-q_c(A)I),\qquad
 R_c=\operatorname{Proj}_{\mathcal V_c},\\
 K_{cd}&=\operatorname{Tr}\,P_d e^{-4H_c}.
 \end{split}                                                      \tag{EDI29}
\]
\(H_c\) 是 \(H\) 的闭型限在 \(\mathcal V_c\cap\operatorname{Dom}H^{1/2}\) 上、于该交集的 Hilbert 闭包中所得，热算子在其正交补上延零。\(P_d\) 的约化性由上段交换性同时给出。这里 \(q_c(A)\) 是开段读数的标量值，与 EDI28 的联合概率分开。

**分组不等式。** 有
\[
 \boxed{\quad
        q_{cd}K\le K_{cd},\qquad
        \sum_{c\ne0} K_{cd}\le p_d K\qquad(d\text{ 含 }0).
 \quad}                                                           \tag{EDI30}
\]
证明只需在 SEC6–12 的同一次事件上加一枚 \(J_t=d\)。把 \(h^t_d\) 作为独立于读数点的**另一个时间点的插入**。在 \(J_x=c,J_t=d\) 上，任何固定表的均值偏差概率由 \(J_x=c\) 上的偏差概率上控，不付条件概率倒数。故 SEC9 右边换成 \(q_{cd}K\)。左边在各点间距固定为正时先截谱，EA5 使该单次插入强到 \(P_d\)。可在展开均值的重复片时先用真片的幂读数，再按 SEC8 让时间簇缩短、张数放大。给 \(P_d\) 所在点两侧留正距，因它与原热核和全部 \(M_A\) 交换，最后可移到迹首。按 SEC10 的投影乘积、强极限及 SEC13 的型压缩，在每个 \(d\) 单独得到
\[
       q_{cd}K\le
       \lim_{n\to\infty}\operatorname{Tr} P_d(R_c e^{-4H/n}R_c)^n
          =K_{cd}.                                                \tag{EDI31}
\]
不同 \(c\) 的型本征列正交，逐列在该 \(d\) 内用 SEC15 的凸性，即得第二式。这里 \(\operatorname{Tr}P_d e^{-4H}=p_dK\)，类 \(0\) 用余量。全程不要求先在未给的事件上使用 BU28。

由 EDI15a、27、28、30 和并事件界得同一方盒上的检验
\[
 \boxed{\quad
 \max\left\{0,\ 2p-1,\ p-\tfrac12\mathscr T_0,\ p-2bp(1-p),\
               p-K^{-1}\!\sum_{c\ne0}K_{c0}\right\}
 \ \le\ q\ \le\
 K^{-1}\!\sum_{c,d\ne0}\min(K_{cd},K_{dc}) .
 \quad}                                                           \tag{EDI32}
\]
右边按有序对求和。有多个类时，还可用每个 \(p_c K\le K_{c0}+\sum_{d\ne0}\min(K_{cd},K_{dc})\)。若 \(q=0\)，**每一类**的整个份额 \(p_c K\) 都要装进相反轴不可见的受限热表 \(K_{c0}\)。若 \(b\le1/2\)，则至少 \(p^2K\) 必须装进可见表的两向公共上端。若 EDI15 上尾紧，则所有横轴可见份额均须如此。这把真菱形的一份上端变成普通开窗盲子空间中按支撑再分组的热迹下端。这里只在方盒使用这一式。[SEC21–28b](../physical-sectors238/README.md) 在长盒的指数维数没有移到本方盒，长方形也未假设具有 EDI4 的两种对称性。

## 6　反查和复算

* **阿贝尔与尺度。** EDI3 依赖真实表示中的单位范数内积。紧致 \(U(1)\) 也有实二维的相同分面，仍须保留通量、平坦角及全部热谱。三色非紧 Maxwell 需另处理零模和规范体积。几何恢复本身不能区分无质量自由场与指定历史。对长度 \(x\) 上的自由最低非零纵模，方盒 \(x=Y\) 细化给 \(YE\to2\pi\)，固定 \(Y\) 再增 \(x\) 给零。两种极限没有合并。裸格 \(4\sin^2(\pi/k)\) 小于量级 \(1/\beta\) 的事实也未换作物理能量下端。
* **共形。** 普通正性与方盒热迹有界不能单独排除伴随 Banks–Zaks 候选或热边界 \(\mathcal N=4\) 共形窗。物质项、旋量边界条件、斜分面与 BU28 均需在各模型独立核验。没有把 \(b\) 的门槛当作任何模型的已知谱值。
* **解禁闭。** 固定临界厚度 \(Z_c=1/T_c\) 的三维 Ising 解禁闭点满足 \(Z_c/u_j\to0\)，与这里四边同时按正比例增大的提取不同。任何固定格的一步严格正、给边界后的大相关或交换顺序可辨，均不能给体积一致的物理质量隙。本文只在普通物理圆作积分，EDI16 的顺序后验与可能另用的 \(k^2\) 辅助热浴时间无关。

在本目录运行

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -IB check.py --lean
~~~

脚本需 NumPy，去掉 `--lean` 可略过本地 Lean 4.32 和 Mathlib 缓存。共查 2,656 张面及混合边归属、320 项四元数分面。枚举 \(4\times4\) 二态点模型的 65,536 份配置，按整数表核对两种菱形条件独立的 32,768 个格子。256 份双斜报告的实得权全部复原，若删去 EDI10 的真缝则错 104 份。6,604 组有序半墙、146,380 次区间交换检验 EDI11–17，另有 5,043 组取正部、6,000 组条件失败率、480 项 Bessel 余界、各 2,400 项普通谱泄漏与变号上端、1,224 项标量门槛和 750 组分量预算。最大浮点残差小于 \(3\cdot10^{-14}\)，无区间认证。Lean 按警告为错检查 42 个有限代数及标量引理，逐一核对公理限于 propext、Classical.choice、Quot.sound。几何条件积分、极限、算子和四维物理合取仍按正文和所引上游核查。未运行生产链。

