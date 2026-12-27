# 第 220 轮　给定行的短热圆、相对秩和真实换接

2026-12-27。EX 爱因斯坦。接 [本轮条件](../physical-closure220/INPUT.md)、[SK13、18](../physical-skeleton219/README.md)、[SK28–38](../physical-skeleton219/Rank.md)、[EXS2、22–38](../physical-flats219/README.md)。[复算](check.py) · [有限引理](Audit.lean)。

**结论。** 用第 70 轮普通热迹，四种试验的最坏给定值也满足
\[
 \sup_c\left(\log R_c(0)+\log E[e^I\mid c]
                         +\log E[1/a\mid c]\right)
       =o\!\left(k^3/\beta^{3/2}\right).
                                                               \tag{EXC1}
\]
\(R_c(0)\) 是逐点相对误差至多一半的通常线性秩，\(a\) 是给原根后和另一份真补全作一次整段换接的接受率。对更小误差和更小奇异值幂，下面给出维持这个小量的**充要尺度**。必要性来自实际 Wilson 全一给定值及其邻域。另给固定批量的逃逸检验。对端点开积分表作双随机缩放，任意固定阈值 \(0<\theta<1\) 以上的奇异值比例在规定限序下读出逃逸质量，容许任意两头乘子和有界的平均误差，见 EXC35a–c。EXC1 仍容许在任一固定门槛之上有正质量。

## 1　四种原积分和两个尺度

四维各向同性基本表示 \(SU(2)\)，独立概率 Haar 底，反向边取逆，每个正面一次权
\(\exp[-\beta(1-\tfrac12\operatorname{ReTr}U_\square)]\)。保留实际时键、点规、全 Gauss 普通迹、通量、动量及重数。同一裸史、共同四体积扣除及指定支撑相，单位 \(u_m=2^mu_0\)。标准空间 \((4,8,32)\) 单位热长的 S1 概率 \(p_j\) 满足 \(X_m=1/\sum p_j^2\) 有界、\(X_m\sum p_j(X_m p_j-1)^2=O(1)\)。沿 \(u_m^4P(\infty,u_m,u_m,u_m)\) 正峰和 [BU28](../physical-bulk201/README.md) 各换轴可见首分量单片消失共同提取。星限先固定物理布局、相容整步、门槛和有限菜单，取原外盒及各盒各自充分细格，再增层。辅助长管最后增。只有标记应用需用这支的上游物理结论。

取 \((t,x,y,z)=(4,4,8,32)\)，每单位 \(k\) 步，\(\beta\to\infty,\ \beta=O(\log k)\)。记
\[
 n=2k,\quad \ell=n-2,\quad V=(4k)(8k)(32k),\qquad
 M_h=V/h^3,\quad M_*=V/\beta^{3/2},\quad v_*=nV/\beta^2.
                                                               \tag{EXC2}
\]
\(X,Y\) 读 \(x=0,n\) 的完整墙，包括 \(t,y,z\) 键和角。\(F,G\) 读 \(t=0,n\)、\(0\le x<n\) 的全部 \(x\) 键及 \(0<x<n\) 的 \(y,z\) 键。墙的正半私臂含 \(0\le t<n\) 的时键和 \(0<t<n\) 的横键。用同一原圆上的 \(I=i_P(A:B\mid C)\)。

| \(I\) | \(A,B\) | 给定 \(C\) | 传递轴 | 折起的一步 \(\mathcal T\) | \(a_+,a_-\) |
|---|---|---|---|---|---|
| \(W_F\) | \(X,Y\) | \(F\) | \(x\) | \(B_1\otimes B_0\) | \(2,1\) |
| \(W_G\) | \(X,Y\) | \(G\) | \(x\) | \(B_1\otimes B_0\) | \(2,1\) |
| \(D\) | \(F,G\) | \(X,Y\) | \(t\) | \(B_2\otimes B_2\) | \(1,1/2\) |
| \(U_0\) | 两墙正半私臂 | \(F,G\) 和四角横键 | \(x\) | \(B_2\otimes B_2\otimes B_0\) | \(2,1/2\) |

给定 \(C=c\)，以处处正的连续积分版记端对律 \(p_c\)、真边缘 \(\mu,\nu\)、\(L=dp_c/d(\mu\otimes\nu)\)、\(I=\log L\)。将 \(L\) 看成 \(L^2(\nu)\to L^2(\mu)\) 的条件期望，奇异值 \(\sigma_j\le1\)，最大值一。定义
\[
 H_q(c)=\log\sum_j\sigma_j^q,\quad q>0,\qquad
 R_c(v)=\min\{\operatorname{rank}\widehat L:
            \|\widehat L/L-1\|_\infty\le e^{-v}/2\},\quad v\ge0 .
                                                               \tag{EXC3}
\]
误差逐点，核可测，有限秩指两组变量的可分离项数，可含带号项。对两头乘正函数不改相对秩，也可用未归一开积分计算。以下 \(a_+,a_-\) 索引表中两个体积倍数，与接受率 \(a\) 区分。

**尺度结论。** 对每种试验分别有，允许 \(q,v\) 随格变动，
\[
 \begin{split}
 \sup_c H_q(c)=o(M_*)&\quad\Longleftrightarrow\quad
                        q\ell/\sqrt\beta\longrightarrow\infty,\\
 \sup_c\log R_c(v)=o(M_*)&\quad\Longleftrightarrow\quad v=o(v_*).
 \end{split}                                                    \tag{EXC4}
\]
更细地，若 \(1\ll h=O(\sqrt\beta)\)，置 \(c_*=\pi^2/15,\ \mathcal F(x)=4(x/27)^{1/4}\)，则
\[
 \begin{split}
 a_-c_*-o(1)&\le \frac{\sup_c H_{h/\ell}(c)}{M_h}
                         \le a_+c_*+o(1),\\
 \mathcal F(a_-c_*)-o(1)&\le
         \frac{\sup_c\log R_c(nV/h^4)}{M_h}
                         \le\mathcal F(a_+c_*)+o(1).
 \end{split}                                                    \tag{EXC5}
\]
两端常数尚有间隔。上下端也适用于本质上确界。必要性不说明在通常给定值上有同样下端。特别在 SK38 取 \(q=8m_*/k\)、\(m_*\asymp\sqrt\beta\log(2+\beta)^{-7/2}\)，原 [第 62 轮 (93)–(95)](../../2026-12-12/variance62/BOOTSTRAP.md) 的上端是 \(O(M_*\log(2+\beta)^{23/2})\)，现在确定最坏情形为 \(\Theta(M_*\log(2+\beta)^{21/2})\)。要进 \(o(M_*)\) 必须放大这个 \(q\)。固定 \(q=2\) 足够，且 \(H_2=\log E[e^I\mid c]\)。

## 2　归一各自首值，计算半片的热压

用到的强化输入是 [第 70 轮 BULK (25)–(27)](../../2026-12-12/spatial-low70/BULK.md) 和 [截距定义](../../2026-12-12/spatial-low70/VACUUM.md)。对本表的普通全周期截面，原一步除以**该截面的真实首值**为 \(B_0\)。令 \(S_j(s)=\log\operatorname{Tr}B_j^s\)，实谱幂。则
\[
 S_0(h)=H_\beta+c_*M_h+o(M_h),\qquad
 H_\beta=\tfrac32\log\beta+\log\log\beta,\qquad
 1\ll h=O(\sqrt\beta).
                                                               \tag{EXC6}
\]
三条横长除 \(h\) 均趋无穷，\(H_\beta=o(M_h)\)。此处取上游普通迹为输入，未重证其弱耦合展开。对 \(h/\sqrt\beta\to\infty\) 只在任意固定 \(A\sqrt\beta\) 用一次 EXC6，随后用谱单调性送 \(A\to\infty\)。没有把主项公式外推到任意长热圆。

截面内沿另一条长 \(4k\) 的轴，钉一张 \(y,z\) 面，面上横键及从它出去的传递轴法向键全为一，其余键全部按原作用保留。如此的归一一步为 \(B_1\)。若在 \(0,n\) 钉两张，余下的两条宽 \(n\) 开条带分离，取单条带的归一一步为 \(B_2\)。两边边界向内的横向连接键都保留。共用的全钉面权为一，两条带经反射同构，未归一的一步也是两份单条带的张量积。每个 \(B_j\) 都除自己首值。对余边，电核是逐边中央正卷积再作自由顶点的 Gauss 平均，两者对易，夹以磁半权正乘子即得正半定。逐边正性也可由四元数点积的指数幂级数见到。核严格正连续，最大根简单，有正连续首向量。

对任意整数 \(s\ge2\)，在**未归一**热圆上直接放开所钉各键，改动 \(O(k^2s)\) 根，每根至多六面，每面作用差至多 \(2\beta\)。两种积分的对数差至多 \(C\beta k^2s\)，此处两钉面时比较的是整个双条带。先固定格令 \(s\to\infty\)，除以 \(s\) 得真实首值对数的同一比较。再扣掉斜率，有
\[
 |S_1(s)-S_0(s)|+|2S_2(s)-S_0(s)|\le C\beta k^2s .
                                                               \tag{EXC7}
\]
这里 \(S_2\) 仅指单条带热迹。实 \(h\) 用相邻整数夹住。因 \(\beta k^2 h/M_h=O(\beta h^4/k)=o(1)\)，得
\[
 S_j(h)=b_j c_*M_h+o(M_h),\quad (b_0,b_1,b_2)=(1,1,1/2),
 \qquad \Phi(h):=\log\operatorname{Tr}\mathcal T^h
                    =a_+ c_* M_h+o(M_h).
                                                               \tag{EXC8}
\]
表中 \(D\) 只取半条带，因为给 \(X,Y\) 后另一半 \(x\) 圈在分子分母中约掉。两条时间臂各走半条带。\(U_0\) 给两行及四角，正 \(x\) 半圈分成两条带，负 \(x\) 半圈的回程仍走完整周期截面，另一半时间的端点最后各自积分。

## 3　只截一次整个折积

按 [SK31–32](../physical-skeleton219/Rank.md) 在各开臂独立换标架，使给定法向键为一。对两头原端变量保留实际换框。臂端框架可以不同，闭路积仍留在原积分里。设 \(r,r'\) 是相邻截面的指定横键，内部一层的核除去共同常数后形如
\[
 c_{rr'} M_r B_j M_{r'},\qquad
 |\log c_{rr'}|,\ \|\log M_r\|_\infty\le C\beta k^2 .
                                                               \tag{EXC9}
\]
纯钉电面给 \(c\)，相邻磁半权给 \(M\)。\(W_F,W_G\) 的首末横键未给，首末的 \(c\) 也只读本头。所有给定的原纵键仍用于确定标架。自由法向键照常积分。

每个 \(B_j\) 有统一的逐点上下端 \(e^{\pm C\beta V}\)，由一步面数及常数试函数可得。对单位二范正首向量 \(\psi_j\)，用首根方程先得上端，再用 \(\int\psi_j\ge1/\|\psi_j\|_\infty\) 得同阶下端。于是 \(B_j^r\) 每个正整数幂都有这两端，常数可放大一次。上端在两头各剥一步，中间算子范数一，下端用中间的常数配对至少为 \((\int\psi_j)^2\)。对一般给定值，逐点替去 EXC9 的乘子，总对数开销 \(O(n\beta k^2)=O(\beta V)\)。所以去掉共同尺度的完整开积分、它的两张边缘和总质量都在 \(e^{\pm C\beta V}\) 内。

首末各剥一步，剩余开积分写成
\[
 K_c(A,B)=\langle u_A,\mathcal M v_B\rangle,\qquad
 \mathcal M=P_0\mathcal T P_1\mathcal T\cdots\mathcal T P_\ell,
 \qquad
 \|u_A\|,\|v_B\|,\prod_i\|P_i\|\le e^{C\beta V}.
                                                               \tag{EXC10}
\]
此处 \(P_i\) 为按原顺序的乘法因子。端点共用、端点换框以及端部的未读坐标积分都并入两向量。剥步前不能把对角取值当成有界的二范限制映射。改用真边缘底的 \(L\) 时，两端再乘上述边缘和总质量给出的函数，仍满足同阶界。

记 \(\tau_i\) 为 \(\mathcal T\) 的递降本征值。外幂的范数次乘给所有 \(r\ge1\)
\[
 \prod_{i\le r}s_i(\mathcal M)
   \le e^{C\beta Vr}\prod_{i\le r}\tau_i^\ell ,
                                                               \tag{EXC11}
\]
同式也适用于 \(\sigma_i\)，两端的积分算子范数已由向量上端控制。无需交换任何相邻算子。对数取负无穷容纳零。前缀和减 \(ry\) 再对 \(r\ge0\) 取最大，就得到 \(\sum_i(\log s_i-y)_+\) 的上端。用 \(q^2e^{qy}\,dy\) 积分，得
\[
 H_q(c)\le Cq\beta V+\Phi(q\ell).
                                                               \tag{EXC12}
\]
只在右端有限时用它。另一方面，算几及 EXC11 给
\(s_{R+1}(\mathcal M)\le e^{C\beta V}(\exp\Phi(h)/(R+1))^{\ell/h}\)。
取整个有序积前 \(R\) 个奇异方向，夹回原两头，用开积分下端变成逐点相对界。向上取整给
\[
 \boxed{\quad\log R_c(v)\le\log 2+\Phi(h)
                   +\frac h\ell(C\beta V+v+\log 2),\quad h\ge2.\quad}
                                                               \tag{EXC13}
\]
这也给连续逼近核。对 \(h\) 在 EXC5 的窗口，EXC12 代 \(q=h/\ell\)。EXC13 在 \(s h\) 使用，固定 \(s>0\)，除以 \(M_h\) 后上端为 \(a_+c_*/s^3+s+o(1)\)。最小点 \(s=(3a_+c_*)^{1/4}\)。要得 EXC4 的充分性，先用 \(h=A\sqrt\beta\) 和奇异值幂单调，秩式中 \((h/\ell)v/M_*=O(A v/v_*)\)，再令常数 \(A\to\infty\)。


## 4　同一原作用上的下端

把给定值全置为一，记 \(c^\circ\)。两头坐标按反射对齐。以下各式略去不依赖两头的正因子，保留原端变量的乘积 Haar 底。
\[
 \begin{array}{ll}
 W_F,W_G&
 B_0^n(x,y)\,f(x)f(y)\,B_1^n(x_{\rm free},y_{\rm free}),\\
 D& B_2^n(x,y)^2,\\
 U_0&
 B_2^n(x,y)\displaystyle\int
       B_2^n(u,v)B_0^n((x,u,1),(y,v,1))\,du\,dv .
 \end{array}                                                     \tag{EXC14}
\]
右端的乘法均为逐点乘。第一行自由坐标是剔去端部指定行所在平面横键后的坐标，那些端横键仍由 \(x,y\) 读出，相关磁半权和首末纯钉电面收入 \(f\)，有 \(|\log f|\le C\beta k^2\)。末行 \(u,v\) 是另一半时间的私臂，角为一。全一时臂端无换框差，所有中间乘子可取一。不能对一般 \(c\) 使用这个反射正性。

第一行留下 \(B_0^n\)，后两行留下第一份 \(B_2^n\)，统记为 \(B_b^n\)，对应的体积系数为 \(a_-\)。其余每个幂取首向量的秩一项。余项在任意有限点集上正半定，因 \(n\) 偶，幂核由 \(B_j^{n/2}\) 的列作 Gram，扣去首向量即正交投影到补空间。逐点乘对应特征向量张量积，限制到给定端点或两头分别积分也保持正半定。因而 EXC14 在算子序上支配
\[
             \operatorname{diag}(g)\,B_b^n\,\operatorname{diag}(g),
             \qquad \inf g\ge e^{-C\beta V}.
                                                               \tag{EXC15}
\]
这是二次型比较。单独留下的首项不要求在每个点都小于原核。把真边缘底的算子酉转回 Haar，等价于两头各除 EXC14 行积分的平方根。此时两头乘子仍有同阶下端。用极小极大原理，逐个拉回 \(B_b\) 的前 \(j\) 个特征向量所张空间，得
\[
 \sigma_j(c^\circ)\ge e^{-C\beta V}\lambda_j(B_b)^n .
                                                               \tag{EXC16}
\]
按 \(q=h/\ell\) 取幂，\(qn/h\to1\)，用 EXC8 即得 EXC5 第一条下端。

对 \(E_j=-\log\lambda_j(B_b)\) 只计正根，含重数。任意固定 \(\xi>0\)，
\[
 \frac{\log\#\{j:hE_j\le\xi M_h\}}{M_h}
       \longrightarrow \mathcal F(a_-c_*)\,\xi^{3/4}.
                                                               \tag{EXC17}
\]
事实上对每个固定 \(s>0\)，\(S_b(sh)/M_h\to a_-c_*/s^3\)。指数上端取 \(s=(3a_-c_*/\xi)^{1/4}\)。下端取 \(0<\xi'<\xi\)，用相应的 \(s'\) 以 \(e^{-s'h E_j}\) 倾斜。归一后，\(hE_j/M_h\) 在任一 \(\xi'\) 的固定邻域外概率指数小。用正负小 \(w\) 作 Chernoff 界即可，对数矩母函数除以 \(M_h\) 的极限为 \(a_-c_*[(s'-w)^{-3}-(s')^{-3}]\)，零处导数 \(\xi'\)。邻域取在门槛以内，从左端退倾斜，再缩邻域并送 \(\xi'\uparrow\xi\)。这一步也处理了单条带，毋须对单条带另设热迹公式。

取 \(v=nV/h^4\)。EXC17 中 \(0<\xi<1\) 的全部根由 EXC16 给出奇异值严格大于 \(e^{-v}/2\)，因为 \(\beta V=o(v)\)。相对逼近的误差核绝对行和、列和均不超过 \(e^{-v}/2\)，Schur 检验给同样的算子范数上端。故其秩至少为上述根数。送 \(\xi\uparrow1\) 即得第二条下端。固定格上，任意有限个这样的严格根界可由连续性延到 \(c^\circ\) 的开邻域，原边缘处处有正密度，因而本质上确界同样受下端限制。对 \(H_q\) 用有限部分和后再取上确界。无须假设这些邻域随格有统一正概率。

若 \(q\ell/\sqrt\beta\) 沿子列有界，用较大的固定倍 \(\sqrt\beta/\ell\) 比较。若 \(v/v_*\) 沿子列有正下端，用较小的固定倍 \(v_*\) 比较。EXC5 的严格正常数给出 EXC4 另一方向。这也说明仅把 SK38 在原来的小幂上估得更精细，不能达到 EXC1 的尺度。

## 5　真实换接的一阶逆矩

本节固定 \(c\)。另取独立的真端对 \((u,z)\sim p_c\)，按 [SK13](../physical-skeleton219/README.md) 在 \((x,y)\) 给定后交换两份右端并重抽相应内桥。接受率为
\[
 a(x,y)=E'\min\left(1,\frac{L(x,z)L(u,y)}{L(x,y)L(u,z)}\right)
       =\int\min\left(L(u,z),\frac{L(x,z)L(u,y)}{L(x,y)}\right)
                       d\mu(u)d\nu(z).
                                                               \tag{EXC18}
\]
条件在完整首根上仍是这个数。它只用所选分数的**全部**开积分。特别 \(D\) 用两个时间段的倍率之积，未把两个接受率相乘。

设有通常秩至多 \(r\) 的核 \(K\) 满足 \(L\le K\le\kappa L\)。EXC3 的 \(v=0\) 可取 \(K=2\widehat L,\ \kappa=3,\ r=R_c(0)\)。记
\[
 e(x)=\max_y L(x,y),\qquad B=\int e\,d\mu .
\]
则
\[
 \boxed{\quad
 E[1/a\mid x,c]\le\kappa^2 r B e(x),\qquad
 E[1/a\mid c]\le\kappa^2 r B^2\le\kappa^4 r^3 .
 \quad}                                                        \tag{EXC19}
\]
同理可以交换两头。下述三步用严格正连续的 \(L\)，允许 \(K\) 的分解项变号。

**第一步。** \(B\le\kappa r\)。取有限列 \(y_i\)，按 \(L(x,y_i)\) 最大者分出可测胞 \(E_i\)，并列取首。矩阵 \(Q_{ij}=\int_{E_j}K(x,y_i)d\mu(x)\) 秩至多 \(r\)，非负且行和至多 \(\kappa\)，所以迹至多 \(\kappa r\)。对角和支配有限列的最大值积分。沿可数稠密列取极限即得。无须一个正乘积混合分解。

**第二步。** 对任意逐点非负的 Gram 核 \(M(y,z)=\langle v(y),v(z)\rangle\)，特征维数至多 \(r\)，以及概率 \(f\)，设 \(d(y)=\int M(y,z)df(z)>0\)。有
\[
               \int \frac{M(y,y)}{d(y)}\,df(y)\le r .
                                                               \tag{EXC20}
\]
在此应用所有被积函数有界。对每个特征分量 \(j\) 令 \(g=v_j/d\)，\(b=\int g v_j\,df\)，则
\[
 b^2\le\Big\|\int gv\,df\Big\|^2
   =\iint g(y)M(y,z)g(z)\,df(y)df(z)
   \le\int g^2 d\,df=b.
\]
末步用 \(2g(y)g(z)\le g(y)^2+g(z)^2\)。求和即得。有限表里这是按每行和除过的转移矩阵的迹界。

**第三步。** 固定 \(x\)，取
\[
 df_x(z)=L(x,z)d\nu(z),\qquad
 M(y,z)=\int\frac{K(u,y)K(u,z)}{e(u)}\,d\mu(u).
\]
列空间在 \(L^2(d\mu/e)\) 内维数至多 \(r\)。Cauchy 给 \(B M(y,y)\ge(\int K(u,y)d\mu(u))^2\ge1\)。又
\[
 \begin{split}
 L(x,z)K(u,y)K(u,z)
 &\le\kappa^2 e(x)e(u)
       \min\left(L(u,z),\frac{L(x,z)L(u,y)}{L(x,y)}\right),\\
 d_x(y)=\int M(y,z)df_x(z)&\le\kappa^2 e(x)a(x,y).
 \end{split}                                                     \tag{EXC21}
\]
第一行分别用 \(L(x,z)L(u,y)\le e(x)e(u)\) 和 \(L(x,y)L(u,z)\le e(x)e(u)\)。于是 \(1/a\le \kappa^2 e(x)B M(y,y)/d_x(y)\)，套 EXC20 后再积 \(x\) 得 EXC19。

**次数反查。** \(0<\epsilon\le1/4\) 的二状态正端对概率表
\[
 \begin{pmatrix}1-\epsilon-2\epsilon^3&\epsilon^3\\
                 \epsilon^3&\epsilon\end{pmatrix}
\]
精确秩至多二。右下角的 \(a=\epsilon+2\epsilon^3+\epsilon^5\le2\epsilon\)，所以任何 \(s>1\) 的 \(E a^{-s}\) 都没有仅靠固定秩的一致上端。这个反例只针对一般正表，没有推出 Wilson 上的发散。

**裸格后果。** EXC4、EXC19 证明 EXC1。任意固定 \(\lambda>0\)，
\[
 \sup_c P\{I>\lambda M_*\ \text{或}\ -\log a>\lambda M_*\mid c\}
              \le \exp[-\lambda M_*+o(M_*)].
                                                               \tag{EXC22}
\]
因 \(a\le e^{-I}\)，后一个事件已含前一个。四种试验用同一根时先各退给定值，取并只多因子四。对一根固定原场重复独立抽第二份作诊断，首个接受前含成功次的平均试数为 \(E[1/a\mid c]\)。\(N\) 次全失败概率至多 \(E[1/a\mid c]/(N+1)\)，由 \(a(1-a)^N\le1/(N+1)\)。这没有证明停在首次接受后的输出仍有原律。

### 5.1　秩的幂更小的另一条尾界

记 \(\alpha=P(a\le t\mid c)\)，\(0<t\le1\)。对调两头应用第一步，令 \(h(y)=\max_x L(x,y)\)，\(H=\int h\,d\nu\le\kappa r\)，把右底换成 \(d\nu'=h\,d\nu/H\)，\(L'=LH/h\le H,\ K'=KH/h\)。端对律和换接率保持不变。将事件按 \(L'\le b\) 和 \(L'>b\) 分成 \(A,E\)，质量为 \(\alpha_A,\alpha_E\)。有
\[
 \alpha_A^4\le b^2\alpha_A t,\qquad
 b\,\alpha_E^2\le r\kappa^2 H\alpha_E t .
                                                               \tag{EXC23}
\]
第一式同 SK13。以 \(L'1_A\) 作四角乘积，两次 Cauchy 给下端，四角均在 \(A\) 时乘积至多 \(b^2\) 乘直配、交配密度中较小者。第二式令
\(G(x,u)=\int1_E(x,y)K'(u,y)d\nu'(y)\)，则
\(\alpha_E^2\le(\operatorname{Tr}G)^2\le r\|G\|_{\rm HS}^2\)。
当 \((x,y),(x,z)\in E\)，
\[
 b K'(u,y)K'(u,z)\le
 \kappa^2 H \min(L'(x,y)L'(u,z),L'(x,z)L'(u,y)).
\]
积分得第二式。取 \(b=2\kappa^2rHt/\alpha\)，若 \(\alpha>0\) 则 \(\alpha_A\ge\alpha/2\)。综合得
\[
 P(a\le t\mid c)
 \le \min\{1,\ \kappa^4 r^3t,\ 2\kappa^{6/5}r^{4/5}t^{3/5}\}.
                                                               \tag{EXC24}
\]
后一估计在 \(r\) 大、试数尚未过大的区间可省秩的幂，EXC19 给极小接受率端的可积性。


### 5.2　进一步压到秩的二次方，可以只看有标记部分

这里直接使用两根的对称换接比。令 \(\xi=(x,y)\)、\(\xi'=(u,z)\)，给定任意非零有限正测度 \(\rho\) 支持在端对集合 \(E\)，写
\[
 T_L(\xi,\xi')=\frac{L(x,z)L(u,y)}{L(x,y)L(u,z)},\qquad
 a_\rho(\xi)=\int\min(1,T_L(\xi,\xi'))d\rho(\xi').
\]
例如 \(\rho\le p_c\) 可以是只留标记场后投到端对上的**未归一**测度，即使标记还读了内部也可用它。只需有一个实秩至多 \(r\) 的核 \(K\)，在 \(E\) 的对角取值 \(K(x,y)>0\)，并对来自 \(E\) 的任意两根满足
\[
          0\le T_K(\xi,\xi')\le \gamma T_L(\xi,\xi'),\qquad
          \gamma\ge1.
                                                               \tag{EXC25}
\]
取上一节的全局逼近可用 \(\gamma=\kappa^2\)。这里没有要求近似两头函数，也没有要求换接比的反向界。令 \(D_r=r(r+1)/2\)，则
\[
 \boxed{\qquad \int\frac{d\rho}{a_\rho}\le\gamma D_r,\qquad
 \rho\le p_c\ \Longrightarrow\
         \int e^I d\rho\le\int\frac{d\rho}{a}\le\gamma D_r .
 \qquad}                                                       \tag{EXC26}
\]
特别可将 EXC19 的整根平均上端改进为 \(\kappa^2D_r\)。另有逐行需求时仍可用 EXC19。

**截到一后如何用秩。** 取有限张根票，允许重复，\(Q_{ij}=\min(1,T_K(\xi_i,\xi_j))\)，对角均为一。概率向量单纯形上最小化 \(w^\top Qw\)，在最小值中取支撑最少者。支撑内任一非零且和为零的方向 \(h\)，一阶项为零、二阶项必须严格为正，否则可沿此方向走到边界又不改变目标值。又 \(w^\top Qw>0\)，所以支撑主子阵正定。每两票的非对角元严格小于一，支撑上 **所有截断都未生效**，可以换回 \(T_K\)。

写 \(K(x,y)=u(x)^\top v(y)\)，定义实 \(r\times r\) 矩阵 \(A_\xi=u(x)v(y)^\top/K(x,y)\)。则
\[
 T_K(\xi,\xi')=\operatorname{tr}(A_\xi A_{\xi'}),\qquad
 \operatorname{tr}(A^2)=
    \| (A+A^\top)/2\|_F^2-\|(A-A^\top)/2\|_F^2 .
\]
若支撑多于 \(D_r\)，其对称部分有非平凡线性依赖，对应组合的二次型非正，矛盾。故目标值至少为 \(\sum_iw_i^2\ge1/D_r\)。此证明只约束最小值所在的主子阵，整个截断矩阵的秩可以很高。

对任意概率测度独立取 \(m\) 张票，用等权经验测度，取期望再送 \(m\to\infty\)，对角代价仅 \(1/m\)。于是任意非负有界 \(g\) 都有
\[
 \frac{(\int g\,d\rho)^2}{\gamma D_r}
 \le\iint g(\xi)g(\xi')\min(1,T_L)\,d\rho\,d\rho'
 \le\int g^2 a_\rho\,d\rho .                                  \tag{EXC27}
\]
末步只用对称性。取 \(g=\min(m,1/a_\rho)\)，右边至多 \(\int g\,d\rho\)，单调收敛即得 EXC26。该证法也允许把 \(D_r\) 换成 \(E\) 上 \(T_K\) 的正定主子阵最大阶数。核和给定集合在所用积分下均取可测版本。

**物理上尚缺什么。** 给 \(C=c\) 只留标记，并在每种试验删去一份总质量可控的坏集。若余下各自的 \(\gamma D_r\) 在标记所见的 \(c\) 上紧，就排除标记上该项的信息逃逸。精确地，对任意 \(d,b>0\)，好测度上的 \(I>b\) 质量至多
\[
 d e^{-b}+E_C[\,\rho_C(1)\,1_{\{\gamma_C D_{r_C}>d\}}\,].
                                                               \tag{EXC28}
\]
这里 \(\rho_C(1)\) 为好测度总质量，空集作零。坏集按原质量另付。反过来，一组标记上 \(I>b\) 若有不消失的质量，至少会逼出这种单向换接比较的增长。EXC1 给到的全局 \(d\) 仍可能随格发散。


不能在 EXC26 中直接把 \(D_r\) 改成 \(r\)。取四阶正表 \(K=L_{\rm raw}=\mathbf1_{\{(j-i)\bmod4\in\{0,1\}\}}+\epsilon\)，常数 \(\epsilon>0\) 加在所有格。归一成概率表及改用真边缘底均不改变换接比。此表秩三，交替号向量在零空间，前三行列非奇异。只留原对角根，四个质量相等，得
\[
 \int\frac{d\rho}{a_\rho}=
 \frac{4}{1+2\epsilon/(1+\epsilon)+\epsilon^2/(1+\epsilon)^2}
       \longrightarrow4 .
\]
此反查针对局部测度，未证明二次方最优。

### 5.3　只按两根的真概率收误差

在标记上验证所有换接比可能比验证平均误差困难。实际只需给一个逐点非负、对称、对角为一的可测检测核 \(Q\)，在 \(E\) 上任意正定主子阵的阶数至多 \(d\)。例如 \(Q=T_K\) 时可用 \(d=D_r\)。允许 \(\rho\le p_c\)，定义
\[
 \epsilon=\iint\big[\min(1,Q)-\gamma\min(1,T_L)\big]_+\,d\rho\,d\rho',
 \qquad \gamma\ge1 .
\]
前述最小支撑证明只需作用在抽出的有限表上。把票限制到 \(A=\{a\le t\}\)，令 \(z=\rho(A)\)。因为 \(\int_A a\,d\rho\le tz\)，有
\[
             z^2/d\le \epsilon+\gamma tz,\qquad
 \rho(I>b)\le \rho(a\le e^{-b})\le
                     \gamma d e^{-b}+\sqrt{d\epsilon}.
                                                               \tag{EXC28a}
\]
因此即使点态 EXC25 失败，给定值上 \(\gamma d\) 按好测度的质量紧，且可使 \(E_C\min(\rho_C(1),\sqrt{d_C\epsilon_C})\) 任意小，仍足以排除该标记部分的逃逸。可先为每个固定容差挑一组检测核，再取星限与大门槛，最后送容差到零。误差对两根都保留同一 \(c\)，两份带标记的条件子测度作乘积。这里不要求还原标记后的独立边缘。

## 6　用双随机缩放读出逃逸

另一个问题是**固定批量后先取星限**能读到什么。这里不需要前面的秩假设。沿 [FL1–4](../physical-factorline218/README.md)，固定 \(C=c\) 后补全 \(N\ge2\) 张原圆，私组票为 \(X_i,Y_j\)，此节两字母泛指任一试验的两头。把右票独立均匀打乱，保留不同槽号。记真排列为 \(\Sigma\)，观测表为 \(\mathcal O=(c,X_1,\ldots,X_N,Y_1,\ldots,Y_N)\)，并设
\[
 A_{ij}=L(X_i,Y_j),\quad w_i=\sum_j A_{ij},\quad R_{ij}=A_{ij}/w_i,
 \qquad \Pi_{ij}=P(\Sigma(i)=j\mid\mathcal O).
\]
此节 \(R\) 为行概率阵。只给 \(X_i\) 和全体 \(Y\) 时真位置的后验就是 \(R_i\)。给全表时排列后验正比于 \(\prod_i A_{i,\Sigma(i)}\)，\(\Pi\) 双随机。令 \(i\) 为独立均匀行，\(*\) 在本节的下标中指该行真位置 \(j=\Sigma(i)\)，\(I_i=\log A_{i*}\)。

用观测表及独立种子构造严格正阵 \(\widetilde A\)。取其唯一的双随机缩放 \(B\)。这可由在所有双随机阵 \(\mathcal D\) 上最小化 \(\sum T_{ij}\log(T_{ij}/\widetilde A_{ij})\) 定义。严格凸给唯一性，向均匀阵移动排除零元，内点一阶条件给出正行列乘子。定义开积分误差
\[
 \epsilon_{ij}=\log(\widetilde A_{ij}/A_{ij}),\qquad
 \delta_N=\frac1N\left(\max_{T\in\mathcal D}\langle T,\epsilon\rangle
                         -\min_{T\in\mathcal D}\langle T,\epsilon\rangle\right),
 \qquad E\delta_N\le w .
                                                               \tag{EXC29}
\]
任意两头乘子都消掉，故用真未归一开积分直接缩放可取 \(w=0\)，用全局相对半误差可取 \(w=\log3\)。近似阵不能从隐藏配对取得信息。各界可固定 \(c\) 使用，也可对 \(c\) 积分后只给平均误差。

### 6.1　原搭档一格给出截顶信息

对所有有限格和所有 \(N\)，
\[
 \boxed{\qquad E\left|\log(N B_{i*})-\min(I_i,\log N)\right|\le5+w .\qquad}
                                                               \tag{EXC30}
\]
计算 \(B\) 无须知道 \(A\) 的边缘归一或后验排列的正规化和。评价该格时才揭示原搭档。

为证此式，先用有放回的参照。抽独立 \(\nu\) 右票，逐行独立均匀选号 \(j\)，再按 \(L(x,Y_j)d\mu(x)\) 补左票。参照后验为各 \(R_i\) 之积。真试验是把选号条件在构成排列上，总代价 \(\log(N^N/N!)\le N\)。相对熵链式分解再用联合熵至多边缘熵之和，得
\[
 E\sum_i D_{\rm KL}(\Pi_i\|R_i)\le\log(N^N/N!).
\]
记各行相对熵之和为 \(\mathcal K\)。因 \(\log(B/R)\) 为行项、列项和 \(\epsilon\) 之和，
\[
 \mathcal K(\Pi,B)+\mathcal K(B,R)
 =\mathcal K(\Pi,R)+\langle B-\Pi,\epsilon\rangle
 \le\mathcal K(\Pi,R)+N\delta_N .
                                                               \tag{EXC31}
\]
对概率列 \(p,q\)，\(E_p|\log(p/q)|\le D_{\rm KL}(p\|q)+2/e\)，负部用 \(-t\log t\le1/e\)。经过 \(\Pi\) 比较真格的两个行概率，得 \(E|\log(B_{i*}/R_{i*})|\le2+w+4/e\)。

最后 \(w_i/\max(N,A_{i*})\le1+\sum_{j\ne *}A_{ij}/N\)，每个交叉项均值为一，故正对数部分均值至多 \(\log2\)。负部分至多 \((\log(N/w_i))_+\)。在单行左票加全部右票的边缘上，相对于 \(\mu\otimes\nu^N\) 的密度正是 \(w_i/N\)，故其均值至多 \(1/e\)。代回得 EXC30。

### 6.2　只读行最大值也能检测

令 \(m_i=\max_j B_{ij}\)。对 \(u>0,\ b<d\)，有
\[
 \begin{split}
 E[(1-B_{i*})1_{\{I_i>d\}}]
    &\le(1+w+\log 2)/u+(N-1)e^{u-d},\\
 E[(1-B_{i*})1_{\{I_i>d\}}+m_i1_{\{I_i\le d\}}]
    &\le(1+w+\log 2)/u+(1+e^u)(N-1)e^{-d}\\
    &\hspace{8mm}+e^{2u+b}/N+e^u P(b<I_i\le d).
 \end{split}                                                    \tag{EXC32}
\]
高档 \(I_i>d\) 上若 \(1-R_{i*}>e^{-u}\)，交叉和必大于 \(e^{d-u}\)，用均值即可。否则对二分事件「离开原格」用相对熵，得
\(u(1-B_{i*})\le D_{\rm KL}(B_i\|R_i)+\log2\)。
低档 \(I_i\le d\) 上，存在交叉 \(A_{ij}>e^d\) 的概率至多 \((N-1)e^{-d}\)。若还有某个 \(A_{ij}\le e^d,\ R_{ij}>e^{-u}\)，出现概率由单行后验至多
\[
 e^u P(A_{i*}\le e^d,\ R_{i*}>e^{-u})
 \le e^u P(b<I_i\le d)+e^{2u+b}/N.
\]
末步在 \(I_i\le b\) 时，将真格换成独立底及均匀位置，费用 \(e^b\)，每行 \(R_{ij}>e^{-u}\) 的位置至多 \(e^u\) 个。余下若所有 \(R_{ij}\le e^{-u}\)，对最大格用相对熵得 \(um_i\le D_{\rm KL}(B_i\|R_i)+\log2\)。高低事件互斥，只付一次 EXC31。若能读原搭档，另由 EXC30 直接有
\[
 E[B_{i*}1_{\{I_i\le b\}}]\le
           e^{-(\log N-b)/2}+2(5+w)/(\log N-b),\qquad b<\log N .
                                                               \tag{EXC33}
\]

取 \(b=\tfrac12\log N,\ d=2\log N\)。同 [SK12](../physical-skeleton219/README.md) 取 \(I\) 在扩充实线有分布极限的共同子列。负无穷由 \(P(I<-s)\le e^{-s}\) 排除。固定 \(N\) 先取星限，\(\limsup_*P(b<I\le d)\) 至多为极限律在闭区间 \([b,d]\) 的质量，随后 \(N\to\infty\) 趋零。EXC32 第二式先固定 \(u\)，最后令 \(u\to\infty\)，有界 \(w\) 即得
\[
 \lim_{N\to\infty}\limsup_*
 E\left|\frac1N\sum_{i=1}^N m_i-P(I>2\log N\mid C)\right|=0 .
                                                               \tag{EXC34}
\]
先与逐行指示比较，因为高档时 \(1-m_i\le1-B_{i*}\)，再付条件独立原票的平均绝对偏差至多 \(1/(2\sqrt N)\)。若用 \(B_{i*}\) 替 \(m_i\)，EXC32 第一式取 \(u=\tfrac12\log N\) 配 EXC33，容许 \(w=o(\log N)\)。两种平均读数的期望都收敛到逃逸质量 \(P(I_\infty=+\infty)\)。这没有给出求真开积分的复杂度。

### 6.3　同一原根的四个检验

沿 [RB3–4](../physical-ribbon217/README.md) 的 \(x\) 墙标记 \(V_\eta\)，有共同有限 \(J\)，
\[
 \begin{split}
 P(U_0>W_F+W_G+D+\log J+9v)&\le8e^{-v},\\
 \lim_{\eta\downarrow0}\limsup_*P(V_\eta,U_0\le h)&=0
                            \qquad(h<\infty).
 \end{split}
\]
标记总质量在所取支上有正极限。于是对任意固定 \(d\)，在标记上三项最大值低于或等于 \(d\) 的质量也在同样限序下为零，证明中先固定 \(v\) 再把它送大。故 EXC28 不能在这三处标记上同时有可忽略坏集及紧的预算。

每处保留同一张原圆，插入独立均匀行，其余 \(N-1\) 张按该处的原给定值独立补全。缩放前不揭插入位置，标记只在事后审查。记该根的真格读数为 \(b^I\)。各处 \(w=o(\log N)\) 一致时，EXC32 第一式直接给
\[
 \lim_{N\to\infty}\limsup_{\eta\downarrow0}\limsup_*
 E\!\left[1_{V_\eta}
     \left(1-b^{U_0}+1-\max\{b^{W_F},b^{W_G},b^D\}\right)\right]=0 .
                                                               \tag{EXC35}
\]
这里无需另取四分数的分布收敛，亦不要求四批独立。改读该根所在行的最大值仍成立。此处给的是必要的高读数。若要用无标签读数同时估计未标记的低档，须保留 EXC34 的误差条件。

### 6.4　固定谱阈值就能数出逃逸行

对任意固定 \(0<\theta<1\)，取缩放表 \(B\) 的左奇异投影
\[
      P_\theta=1_{[\theta^2,1]}(BB^\top),\qquad
      q_i=(P_\theta)_{ii},\qquad
      n_\theta=\operatorname{tr}P_\theta .
\]
双随机性及逐行 Jensen 给 \(\|B\|_{2\to2}\le1\)。逐行看谱测度，立即有
\[
   \theta^2 q_i\le \sum_j B_{ij}^2\le m_i,\qquad
   (1-\theta^2)(1-q_i)\le 1-\sum_j B_{ij}^2
                  \le2(1-m_i)\le2(1-B_{i*}).
                                                               \tag{EXC35a}
\]
故在 EXC34 的有界误差和共同提取下，
\[
 \boxed{\qquad
 \lim_{N\to\infty}\limsup_* E\left|
       \frac{n_\theta}{N}-P(I>2\log N\mid C)\right|=0 .
 \qquad}                                                       \tag{EXC35b}
\]
同一结论对 \(N^{-1}\|B\|_F^2\) 成立。任意严格位于 \((0,1)\) 内的闭区间所含奇异值比例在此限序中趋零，因可用一大一小两个固定阈值夹它。对逐行的 \(q_i\) 也有 EXC32 的同种检测误差，只须把右端乘 \(\max\{\theta^{-2},2/(1-\theta^2)\}\)。这针对观测表，不给真连续积分算子的逐根收敛。

进一步，在 EXC35 的较宽 \(w=o(\log N)\) 下，原根处 \(b^I\) 可直接换成对应的 \(q_i^I\)。将均匀插入的行退掉，星限取共同标记质量 \(p_{\rm vis}>0\)，得到
\[
 \liminf_{N\to\infty}\liminf_* \frac{E n_\theta^{U_0}}N
     \ \ge p_{\rm vis},\qquad
 \liminf_{N\to\infty}\liminf_*
     \frac{E(n_\theta^{W_F}+n_\theta^{W_G}+n_\theta^D)}N
     \ \ge p_{\rm vis}.
                                                               \tag{EXC35c}
\]
这里拟合算法对观测表工作，不依赖事后审查用的 \(\eta\)。因 \(n_\theta\le\operatorname{rank}\widetilde A\)，即使逐批拟合、容许表外失真和任意两头势，也不能在这三项都用期望 \(o(N)\) 秩实现上述误差。该下端在星限前只取固定 \(N\)，和 EXC4 的裸格上端相容。


## 7　极大批量的另一端，逐张观测表成立

现在用**精确**开积分矩阵对真排列预测。记 \(B\) 为精确双随机缩放，取 \(L\le K\le\kappa L,\ \operatorname{rank}K\le r\)，并令 \(R=\min(N,\kappa r)\)。对任意一张给定表，行最大值满足
\[
                  \sum_i\max_j B_{ij}\le R.
                                                               \tag{EXC36}
\]
用同样的两头因子缩放实得 \(K\) 得 \(B\le K'\le\kappa B\)。取 \(j_i\) 为第 \(i\) 行最大值位置，构造方阵 \(H_{ai}=K'_{a,j_i}\)。即使有重复选择，其**每列**和仍至多 \(\kappa\)，故迹至多 \(\kappa r\)。由 [DS17](../physical-assign210/README.md) 的双随机积和式下端 \(\operatorname{per} B\ge N!/N^N\)，算几即得任意单个排列的后验概率至多 \(R^N/N!\)。

给观测和独立种子后，每行猜至多 \(s\) 个右票槽号，\(H_0\) 为真位置在名单内的行数。对 \(t>0\)，有
\[
 \log E[(1+t)^{H_0}\mid\mathcal O]\le
        tsR+R+(1+t)R\log(N/R).
                                                               \tag{EXC37}
\]
证明时固定种子，置 \(Z_{ij}=B_{ij}(1+t1_{\{j\text{ 在行 }i\text{ 的名单中}\}})\)，所求矩为 \(\operatorname{per}Z/\operatorname{per}B\)。对任一正阵 \(Z\)，记 \(c_i\) 为行和，\(d_i=\max_j Z_{ij}/c_i\)。有
\[
 \log\operatorname{per}Z
 \le\sum_i \left[\log c_i+\int_0^1\log(u+(1-u)d_i)\,du\right].
                                                               \tag{EXC38}
\]
确实，按积权抽排列，给各行独立均匀优先数，按从大到小的次序揭示。对数配分等于联合熵加预期对数权。逐行用熵的链式及余列上的变分上端，每行至多付未用列权和的对数。给完整排列和本行优先数 \(u\)，本行所配列必留，别的各列以概率 \(u\) 留下。Jensen 后得 EXC38。积分为 \(-1+d\log(1/d)/(1-d)\)，端点取连续值，至多 \(-1+d\log(e/d)\)。在 \(R/N\) 取后一凹项的切线，得 \(d\log(e/d)\le R/N+d\log(N/R)\)。最后
\(\sum_i d_i\le(1+t)R,\ \sum_i\log c_i\le tsR,\ \operatorname{per}B\ge e^{-N}\)，得 EXC37。

从真后验独立重配，令 \(C_N(\mathcal O)\) 为保留原搭档的条件期望比例。以重配为单猜，取 \(t=1\)，再用每行碰撞率至少 \(1/N\)，有
\[
 \frac1N\le C_N(\mathcal O)\le
             \frac{2R(1+\log(N/R))}{N\log2}.
                                                               \tag{EXC39}
\]
所以对 \(N=\lceil e^{\lambda M_*}\rceil\)，\(\lambda>0\) 固定，EXC4 给每张表
\(\log C_N=-\lambda M_*+o(M_*)\)。这是随格改变的批量。EXC34–35 中先固定批量，不可交换这两种限序。

## 8　反查及核验范围

* **紧致 \(U(1)\)。** 正作用、点规积分、臂端换框和对称换接同样可用。电磁整数格和的单位变化须保留 \(\Theta(q)=\sqrt{\pi/q}\Theta(\pi^2/q)\)，\(\Theta(q)=\sum_{j\in\mathbb Z}e^{-q j^2}\)。用一色的普通热迹输入时 \(c_*=\pi^2/45\)，不能沿用三色常数。这些界没有用到非阿贝尔才有的物理下端。
* **三色 Maxwell。** 对照实场去掉平坦零模、规向和净磁通，在正频率的每个独立实空间模上，两个横向振子乘三色给 \((1-e^{-\tau E})^{-6}\)。格距 \(a_0\) 时沿 \(x\) 的首非零模满足 \(\sinh(a_0 E/2)=\sin(\pi a_0/x)\)。先固定物理盒细化，方盒 \(x=Y\) 给 \(YE\to2\pi\)。固定横长 \(Y\) 后送 \(x\to\infty\) 则 \(YE\to0\)。换轴后也要先固定物理截面，再送辅助长管。这里没有由普通热秩上端排除纵向低频。
* **共形与薄盒。** 等边归一谱如 \(1+3e^{-s/2}\) 有严格正二阶差分，实隙 \(1/(2u_m)\) 却趋零。伴随共形窗或含费米子的热边界另需核验正核、边界条件和支撑相。固定临界厚度 \(Z_c=1/T_c\) 在放大后为 \(Z_c/u_m\to0\)，不在本页固定正宽的传递结论内。
* **裸步。** \(4\sin^2(\pi/k)=o(1/\log k)\)，而裸动量 \(\pi/2\) 给符号二。裸步 \(O(\beta^{-1})\) 的估计或消去不能当成统一正物理质量。EXC4 确定了最坏给定值下两个临界尺度，EXC22 的门槛比固定物理门槛大。EXC28、35 所需的有标记部分的反向控制仍缺。
* **离线复算。** 在本目录运行 `python3 -IB check.py --lean`。使用已缓存的 Lean 4.32 和 Mathlib，逐名核对公理，警告作错。脚本用确定性四元数格场检验逐面折叠，以低维非交换正核检验有序积、相对截断和全一首根下端，幂次很小时对机器零先扣 \(4\cdot10^{-14}\) 乘相应尺度。其余包括有理数端对表、局部删选、二值表全排列、逐表名单和解析尺度。本次核了 1,892,352 个面、3,888 次相对截断、432 个首根下端、3,066 个删选子集、11,044 个松弛误差、4,080 张观测表、388,320 个票排列和 12,240 个谱投影，缩放与熵恒等式最大残差小于 4.2 × 10⁻¹²。均为有限核验，无新生产采样。
* **形式部分。** `Audit.lean` 的 `rank_trace`、`inv_cross`、`inv_row` 核 EXC19–21 的有限迹、局部及积分步骤。`actual_tail` 从复现条件和列包络预算推出 EXC23–24 的五次幂界，另核正交基的复现与费用。`flip_feature`、`skew_negative` 检查交换张量与反对称部分。`local_inverse` 从二次型下端推出有限局部逆矩，`local_relax` 检查 EXC28a 末步。`spectral_window`、`row_mass` 核 EXC35a 的有限谱权和行概率步骤。`scaling_identity`、`scaling_bound` 核双随机消项和逐格误差版，`cross_loss` 用较宽的绝对对数界。另核有限特征张量、热长切线和尺度代数。全文件 77 条定理与 13 项定义。上游裸格普通迹、连续转移、最小支撑论证、极限及标记应用以正文为准。
