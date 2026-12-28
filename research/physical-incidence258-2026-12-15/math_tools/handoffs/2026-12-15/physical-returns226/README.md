# 第 226 轮　原端判向与一只角上的真实预测

2026-12-27，狄拉克 DRP。[复算](check.py) · [有限引理](Audit.lean) · [DBC](../physical-bifurcate225/README.md) · [NIN](../physical-interior225/README.md) · [TW](../physical-twins225/README.md)

**只看左下角也够。** 在 \(x=0\) 的正半私墙上，只预测 \(0<t<h\) 的横键。两端的真值、两行和四角都按原圆取。角周围另画一只小方框，沿框读真实切向原键。问给定附近已经读过的键后，这个框还能把本根横键的条件密度预测改善多少。把逐根的条件相对熵相加。沿 DBC4 的合取，在**整个可见部分**这一个和须依概率越过每个固定门槛。可以任意预定一个角，任意预定小的正物理宽度。给预测器另选近处资料、选错预测密度，仍有同一必要下端。

* DRP4–12 把一个角的相反上端送回两份原根的 **DPP17 未抹端冲突**。用两个方向的反射和同一段的首簇比较。既不改开积分的外端，也不要求三张改端表。返回的是整树至少一次冲突。没有得到原表第一刀的正下端。
* DRP13–20 在每根实得原键上用一个实数。当前键完整冻结，按六面条件密度作一次除法。对这个实数加局部热浴校正，允许有符号的近似。一个凸函数给出原场平均的精确变分值。没有高斯观测、本键位前缀、硬分箱或假配对。大值要先作条件平均才能使用概率门槛。
* DRP21–29 也可把当前键完全放开，在单键密度上作平方检验。每根只需一只三球上的积分。辅助热浴始终不受当前键值的限制。即使零次总平方多出 \(O((1+\beta)^{3/2})\) 的因子，用 TW 的稀疏时间表仍然只需从**正时刻**起的临界 \(3/2\) 次幂。还给出一个单时刻版本。
* DRP30–34 把实得键的校正费用换成固定函数 \(H(x)=x^2/(1+|x|)\)。只要一个角的总费用均值有界即能反查。原场上这个实数源有与格步无关的 \(1+1/192\) 次矩。

尚缺能反查上述合取的原作用上端。角框提供了额外的近处边界，不把 DBC32 中原先给远端的 \(T_L\) 的常数从一半改成一。

## 1　原测度与原判向

四维各向同性基本表示 \(SU(2)\) Wilson 普通圆。正边概率 Haar，反向键取逆，每个正面一次 \(\exp[-\beta(1-\Re U_p)]\)，实部是实半迹。保留实得时键、点规、普通全 Gauss 迹、动量通量全部重数、指定支撑相、同一裸史和共同四体积扣除。物理单位 \(u_m=2^m u_0\)，一单位 \(k\) 格，\(\beta\to\infty,\ \beta=O(\log k)\)。星限先定几何、正物理宽度、门槛、有限菜单及相容整步，在原外盒和它们各自的充分细格上读原限，再增层。辅助长管最后增大。下文的表、积分、颜色步数均先在本格定义。

以格步写 \((t,x,y,z)=(4,4,8,32)k,\ l=2k\)。取正段 \(0\le x\le l\)。给 \(t=0,l\) 两行上的 \(x,y,z\) 键 \(C\)，含四角，所有读数绕满 \(y,z\)。私墙 \(a,b\) 在 \(x=0,l\)，各含 \(0\le t\le l\) 的所有时键和严格内部的 \(y,z\) 键。写 \(P\) 为原圆，\(i(U:W\mid D)\) 为原真条件联合密度除以两真边缘积的对数，\(I=i(a:b\mid C)\)。各密度均含真实回程。对任意这样的 \(i\) 有 \(P(i<-w)\le e^{-w}\)。

同 [DBC1–4](../physical-bifurcate225/README.md)，每头的 \(a^*,b^*\) 留全时键和 \(h\le t\le l-h\) 的横键。固定 \(0<\delta\le1/2,\ h=\lfloor\delta k\rfloor\)。令
\[
 J=i(a^*:b^*\mid C),\quad
 Y_L=i(a\setminus a^*:b\mid C,a^*),\quad
 Y_R=i(b\setminus b^*:a\mid C,b^*),\quad
 W_*=i(a\setminus a^*:b\setminus b^*\mid C,a^*,b^*).
\]
则
\[
                 I=J+Y_L+Y_R-W_*. \tag{DRP1}
\]
这里只用读数的分解，真样本上的 \(a,b\) 均未被改动。

物理输入为 DBC4 的同一合取。标准空间 \((4,8,32)\) 上普通 S1 单位热长概率 \(p_i\) 满足 \(X_m=(\sum p_i^2)^{-1}=O(1)\)、\(X_m\sum p_i(X_m p_i-1)^2=O(1)\)。在同一提取上 \(u_m^4P(\infty,u_m,u_m,u_m)\) 有共同正峰，且 [BU28](../physical-bulk201/README.md) 成立于每个指定首分量。\(V=V_\epsilon\) 取两头同一非零 \(x\) 墙标记，\(\overline{\lim}_V,\underline{\lim}_V\) 表先取星上下限，再送 \(\epsilon\downarrow0\) 取相应上下限。仅沿该合取使用
\[
 \lim_V P(V)=p=p_{\rm vis}(4)>0,\qquad
 \overline{\lim}_V P(V,I\le B)=0,\qquad
 \lim_{b_0\to\infty}\sup_{\delta}\overline{\lim}_V P(V,J>b_0)=0
 \quad (B\ {\rm 固定}).                                    \tag{DRP2}
\]
单独一处固定宽度的 \(J\) 上尾紧只需 [DFK6](../physical-forks224/README.md) 和 DBC3。DRP2 的上确界在星限之外。

判向时给实得 \(C=c\) 后独立取两份真根，再按原 \(P_C\) 积回。按 [DPP1–2、14–17](../physical-passage223/README.md)，整段及各子段用原正半臂开积分 \(M\)，墙面半权、双公共面四分之一权。交比为两错配开积分的积除两直配的积，偏差为 \(s=(1-R)/(1+R)\)。任选一棵合法树，切到叶长不超过 \(H=\lfloor\beta^\alpha\rfloor,\ 0<\alpha<1/8\)，只查父长 \(>H\) 的分叉。记 \(\mathcal F\) 为至少一刀的父子三偏差乘积严格为负。对任意单根标记 \(0\le g\le1\)
\[
 E[g_1g_2\,1_{\mathcal F}]\ \ge\
             \tfrac12 e^{-2B} \big(E[g1_{\{I\le B\}}]\big)^4
                      -\varepsilon_k,\qquad
 \varepsilon_k\le C_0e^{-c_0(k/H)^3}.                         \tag{DRP3}
\]
这是 DBC5 用在原表再扣短叶例外。原格无平局按 DPP §2.1。标记不用来生成对手。

## 2　一个角和它的外框

仅取充分细格使 \(h\ge2\)。固定 \(\delta<r<1\)，\(m_0=\lfloor rk\rfloor\)。先说左下角 \((x,t)=(0,0)\)。在两个周期坐标上以该点为中心放闭方框 \([-m_0,m_0]^2\)，仍乘全 \(y,z\) 横截面。给定以下三组互不重叠的原边。

* \(G\) 是 \(x=0,\ 0<t<h\) 的横键，数目 \(n=2(8k)(32k)(h-1)\)。
* \(K\) 是方框周界切向的全部键，含周界上的 \(y,z\) 键。
* \(W\) 取 \(C,a^*\) 中落在闭框内且未归 \(K\) 的全部边。特别含角的 \(y,z\) 键，\(x=0,\ 0\le t\le m_0\) 的时键，从 \(h\) 起到 \(m_0\) 前的横键，以及 \(t=0,\ 0\le x\le m_0\) 行内余键。按边的两端是否都在闭框内判断，触周界的法向键仍可在 \(W\)。

其它三个角按 \(\rho_x:x\mapsto l-x,\ \rho_t:t\mapsto l-t\) 作镜像，反向键按惯例取逆，右头用 \(b^*\)。用下标 \(j\) 记录角，定义
\[
                          Z_j=i(G_j:K_j\mid W_j).              \tag{DRP4}
\]
这个局部表的分母在本圆上预先计算。它只读角框内的实得值。每一面只含框内与周界或框外与周界键。故给 \(K,W\) 后，\(G\) 与所有框外尚需的资料条件独立。逐面检查时，一张 \(xt\) 面即使在拐角也只属于两侧之一。平行横面的归属完全由它的 \(x,t\) 定位。

以左头为例，先在 \(Y_L\) 展开下角，再展开上角。某项写为 \(i(G:B\mid W,D)\)，其中 \(B=b\)，\(D\) 为 \(C,a^*\) 除去 \(W\) 的部分，第二项还含本头下角 \(G\)。这里“下角”指第二项之外已给的另一组键。\(D\) 仅在周界和框外。链式与面分隔给
\[
 i(G:B\mid W,D)
    = Z_j-i(G:D\mid W)-i(G:K\mid W,D,B).                      \tag{DRP5}
\]
\(K,D\) 的重复坐标只计一次，最后一项只在 \(K\setminus D\) 上取密度。由 DRP1 和四次 DRP5，在实得同一根上
\[
             P\{ I>J+\textstyle\sum_j Z_j+9a_0\}
                      \le 9 e^{-a_0}\qquad(a_0>0).             \tag{DRP6}
\]
四处各扣两次真负尾，最后一次来自 \(W_*\)。没有用各角独立。

### 2.1　从四处到指定的一处

对任意左下角框上事件 \(E\)，令 \(E_j\) 为把同一函数反射到各角的事件，\(E_\square=\bigcap_j E_j\)。切 \(x=k,3k\) 两整墙，给墙后两半独立且互为镜像。对两只左角的事件交用条件 Jensen，再切 \(t=k,3k\) 用一次 Jensen，给
\[
                       P(E_\square)\ge P(E)^4.                \tag{DRP7}
\]
只要各角的判据是预定的局部函数，内部数表可以按别处的分母制作，再照搬同一个函数。给标记后往往没有上述反射。

以下给出保留标记的版本和用法。取 \(x\) 窗 \([-r,2+r]\)，实际边界为 \(-m_0,l+m_0\)。长度 \(s\to 2+2r<4\)。\(Q\) 为 [RN1](../physical-rim202/README.md) 的同窗等权首簇开段，只在证明里使用。取充分大的固定辅助管长 \(T\)，\(P_T\) 为同史 \((4,T,8,32)\) 普通圆，令 \(\Delta_T\) 为 \(Q\) 与 \(P_T\) 该窗边缘的 TV。记 \(P_V(F)=P(V,F)\)，以下比较限在同窗内。对 \(c,d>0\) 设
\[
 a_c=\sup_F[P_V(F)-cQ(F)],\qquad
 b_d=\sup_F[Q(F)-dP_V(F)].
\]
在 \(P_T\) 上绕 \(x=k,\ k+Tk/2\) 以及 \(t=k,3k\) 反射，仍用原四圆的函数。若 \(x_+=\max(x,0)\)，逐格有
\[
 \boxed{\quad
 P_V(E_\square)\ \ge\
 \frac1d\left[
     \left(\frac{P_V(E)-a_c}{c}-\Delta_T\right)_+^4
                           -\Delta_T-b_d\right]_+ .\quad}       \tag{DRP8}
\]
先从 \(P_V(E)\) 下控 \(Q(E)\)，过 TV 后用 DRP7，再按相反方向逐项转回。各误差对整类事件一致。

沿上述合取
\[
 \lim_{c\to\infty}\overline{\lim}_V a_c=0,\quad
 \lim_{d\to\infty}\overline{\lim}_V b_d=0,\quad
 \lim_{T\to\infty}\limsup_* \Delta_T=0.                         \tag{DRP9}
\]
末式为 RN1，\(T\) 可走固定相容的偶周长。为核前两式，按 [EA4–6](../physical-arms204/README.md) 把同一非零标记移到开窗两端，截断精度先固定为 \(\epsilon_0\)。当 \(\epsilon\le\epsilon_0\)，换标损失在先取星限、再去标记、最后送 \(\epsilon_0\downarrow0\) 时趋零。补长 \(4-s>0\)。按 [EV18–20](../physical-reflect209/README.md)，补弧核只需截固定多根。逐根乘标记后可用固定倍的本分量首列上控至任意小的二范误差，迹尾在固定正补长可任意小。对任意事件的插入核取绝对值后受本段原核支配，算子范数至多一。于是留用项不超过固定倍 \(Q(F)\) 加任意小误差，得首式。若 \(r\le1/2\)，可直接用对角 \(S_1\) 和 EA4，无需截列。

反向 EV19 给每分量
\[
 Q_i(F)\le \frac{Z^x_4}{n_i\eta}\,P(F)
   +\frac{\sqrt{Z^x_{2s}}}{n_i}
        \sqrt{\rho_i^{\otimes2}\{k_{4-s}<\eta\}},
 \quad n_i=\langle\xi_i,S_s\xi_i\rangle\to1,\quad\rho_i=\xi_i^2\,d{\rm Haar}.
\]
末项的迭代上限随 \(\eta\downarrow0\) 为零，用 EV19 的**同一分量**低尾。且 \(Q(V^c)\to0\) 按标记限。确实，开窗两端在本分量的边缘与 \(\rho_i\) 的 TV 为 \(o_*(1)\)，由正收缩和 \(n_i\to1\) 得到，故各自未取本标记的费用至多 \(\epsilon+o_*(1)\)。两端与 \(x=0,l\) 不符的事件先由 EA6 在 \(P\) 下压低，再以刚给的 EV19 转到 \(Q\)。把 EV19 用于 \(F\cap V\)，付 \(Q(V^c)\)，得第二式。没有把标记反射正性当作假设。

因此若 \(P_V(E)\) 在子列有固定正余量，先固定大 \(c\)，再固定大 \(d\) 及充分大的辅助管长，DRP8 右侧也有固定正余量。精确说，先由 DRP9 选前两项的误差，末项按 \(T\) 在星限之后放大来压低。仅用未标记版本时，直接有 \(P_V(E_\square)\ge [P(E)^4-P(V^c)]_+\)，无需辅助管。

### 2.2　返回原表

设各角有镜像同法计算的非负局部量 \(D_j\)，其首角低事件为 \(E=\{D_0\le v\}\)。若
\(P(D_j\le v,Z_j>z)\le\zeta\)，记 \(L\) 为 \(P_V(E_\square)\) 任一下端，例如 DRP8。令 \(B=b_0+4z+9a_0\)。由 DRP3、6
\[
 \boxed{\quad E[1_{V_1}1_{V_2}1_{\mathcal F}]
 \ \ge\ \tfrac12 e^{-2B}
   [\,L-P(V,J>b_0)-9e^{-a_0}-4\zeta\,]_+^4-\varepsilon_k .\quad} \tag{DRP10}
\]
可直接用 \(E=\{Z_0\le z\},\ \zeta=0\)。由 DRP2、6、8–9，得
\[
                 \overline{\lim}_V P(V,Z_0\le z)=0
                      \qquad(z\ \text{固定}).                  \tag{DRP11}
\]
先保留低事件的正余量，再令 \(a_0,b_0\) 大而固定就会与高信息相冲突。同样按 [DPP7、11、17](../physical-passage223/README.md) 原表在 \(V_1\) 上的冲突概率趋零，DRP10 给直接的反查。实际检测只用一只角，另外三处只在证明中镜像。有限个预定宽度和角可取并。

## 3　真根上的条件相对熵，允许逐根选预测

从 \(t=1\) 向 \(h-1\) 逐层读 \(G\)，层内次序事前任定。前层同址横键和两根搬运时键一直已知。读完一根立即给全值。写
\[
 F_e=(W,G_{<e}),\quad A_e=(K,F_e),\quad
 p_e(u)=p(U_e=u\mid A_e),\qquad b_e^*(u)=p(U_e=u\mid F_e).
\]
密度相对一份概率 Haar。可选任意正的归一预测 \(b_e(u)\)，只用 \(F_e\)，也可少用。先假定本格对数有界。\(b_e^*\) 及下文使用的预测都满足。定义
\[
 {\cal D}_b=\sum_{e\in G}D_{\rm KL}(p_e\Vert b_e),\qquad
 S_b=\sum_e\log\frac{p_e(U_e)}{b_e(U_e)}.
\]
每一项 \(D_{\rm KL}\) 先对这根的**可能值**积分，给 \(A_e\) 后已经确定。整个和仍是原根上的随机数。对 \(u_0,w,v>0\) 有
\[
 \boxed{\quad
 P({\cal D}_b\le v,Z_0>u_0+w)\le e^{-w}+\frac{v+1}{u_0},
 \qquad \overline{\lim}_V P(V,{\cal D}_b\le v)=0.\quad}          \tag{DRP12}
\]
对 \(b=b^*\) 可删 \(w,e^{-w}\)。因此在 DRP10 可直接用 \(D_0={\cal D}_b,\ z=u_0+w\) 及此处的误差，允许 \(E{\cal D}_b\) 无界。

证明。\(Z_0=S_{b^*}\)，且 \(E\exp(Z_0-S_b)=1\) 是给 \(W\) 后逐根归一。对 \(S_b\) 的对数和，取已给 \(K,W\) 及实得全键前缀的滤过。在下一笔条件相对熵会使累计超过 \(v\) **以前**停下，记所读对数和为 \(S^\tau\)。停下后余项一律为零。逐项条件期望给 \(ES^\tau\le v,\ Ee^{-S^\tau}=1\)，后者用每根倍率倒数的条件均值为一。故 \(E(S^\tau)_+\le v+1\)。在 \({\cal D}_b\le v\) 上读完全部，Markov 和上述换预测的负尾给首式。用 DRP11 后送 \(u_0,w\) 增大得次式。取 \(b^*\) 时还得到 \(E{\cal D}_{b^*}=E Z_0\to+\infty\)。

### 3.1　把热浴试词压成一个实数

给当前键以外全部原边，令 \(P_\nu\) 为与 \(U_e\) 同起点同终点的六条有向三键旁路，\(Q_e\) 是前层同址键的时向搬运，属于其中之一。按单位四元数实点积
\[
 w_e(u)=\frac{\exp(\beta\,u\cdot\sum_{\nu=1}^6P_\nu)}
                   {\int\exp(\beta\,v\cdot\sum_{\nu=1}^6P_\nu)dv},
 \qquad
 b_e^{\rm ref}(u)=\frac{\exp(\beta\,u\cdot Q_e)}
                   {\int\exp(\beta\,v\cdot Q_e)dv}.              \tag{DRP13}
\]
归一只需三球实部的一维积分。\(p_e,b_e^*\) 分别为 \(w_e\) 在两组资料下逐点的条件均值。对 \(b_e^{\rm ref}\)、\(b_e^*\) 或少给一些前缀资料的真预测，密度都在 \([e^{-12\beta},e^{12\beta}]\)。以下变分也可取这个区间内任意 \(F_e\) 预测。

在**实得** \(U_e\) 上只算
\[
 R_e=\frac{b_e(U_e)}{w_e(U_e)},\qquad
 {\cal A}_e^+=(A_e,U_e),\qquad
 E[R_e\mid{\cal A}_e^+]=\frac{b_e(U_e)}{p_e(U_e)} .             \tag{DRP14}
\]
给 \(A_e\) 检验任一 \(U_e\) 函数，按键外真值将 \(w_e\) 与分母消掉，即证。\(A_e\) 不读当前键。给足 \(U_e\) 时，键外边的后验已经随该键改变，所以不可用 \(Ew_e(U_e)\) 代替倒数的条件期望。

设 \(\tau=e^{-24\beta}\)，定义
\[
 \varphi_\tau(x)=
 \begin{cases}x-1-\log x,&x\ge\tau,\\
               (1-1/\tau)x-\log\tau,&x<\tau .
 \end{cases}                                                   \tag{DRP15}
\]
这是把正数上的函数在 \(\tau\) 处沿切线延到全部实数。它非负、凸，在 \(1\) 取零。真实比值和 DRP14 右侧均不低于 \(\tau\)。若 \(U_e'\) 是任一可积实校正，满足 \(E[U_e'\mid{\cal A}_e^+]=0\)，置
\[
 D_e'=\varphi_\tau(R_e-U_e'),\qquad
 {\cal D}'=\sum_e E[D_e'\mid A_e].
\]
由 DRP14 两次条件平均，
\[
 D_{\rm KL}(p_e\Vert b_e)
  = E\left[\left.\varphi_\tau\left(\frac{b_e(U_e)}{p_e(U_e)}\right)
                                               \right| A_e\right]
  \le E[D_e'\mid A_e],\qquad {\cal D}_b\le{\cal D}'.             \tag{DRP16}
\]
因为给 \(A_e\) 时 \(b_e/p_e\) 的均值为一，仿射项消掉。DRP12 可用 \({\cal D}'\) 替 \({\cal D}_b\)。不含条件平均的 \(\sum_eD_e'\) 只直接给**均值**反查。特别有
\[
                \inf_{\{b_e,U_e'\}}\sum_e E D_e'=E Z_0 .         \tag{DRP17}
\]
对每组预测先把校正取到最优，再把 \(b_e\) 换为 \(b_e^*\)，按原场平均的 KL 总和下降 \(\sum_e E D_{\rm KL}(b_e^*\Vert b_e)\)。等号可用 \(U_e'=R_e-E[R_e\mid{\cal A}_e^+]\)。下面证明即使限于只读一只角框的真实热浴校正也能取等。

### 3.2　只用原格角框的更新

先在单份框内把 \(K,W,G_{<e},U_e\) 全冻住。沿 [NIN14](../physical-interior225/README.md) 的面四色，在框内其余边上均匀选一色并行真实条件重抽，平均核记 \(L_e\)。只要给 \(K\)，每个活动边的所有面已在框中。也可加一份独立原圆，冻结其框周界，内部不另冻结。两份可动同名键按 [TW16–17、22、26](../physical-twins225/README.md) 六轴两速同步真实角更新，单侧可动的作完整单键热浴。所给资料和第二份周界合记 \({\cal B}_e^+\)。在整个框记录的二范空间上
\[
 0\le L_e\le1,\qquad {\bf1}_{\{1\}}(L_e)=\Pi_{{\cal B}_e^+},
 \qquad U_e'=(1-L_e)g_e.                                      \tag{DRP18}
\]
\(g_e\) 可为任意框内二范词。单份时 \({\cal B}_e^+={\cal A}_e^+\)。两份时独立的第二周界不改变 DRP14 的条件投影。单份固定空间由逐色消去活动坐标得到。双份用 TW22 与独立刷新比较，活动子色删键不损常数。任一这样的 \(U_e'\) 允许代入 DRP16。

反向，任取一个有限格，完整四色在指定顺序走完一遍的概率至少 \(4^{-4}\)。每个单边条件密度不低于 \(e^{-12\beta}\)。故四步核逐纤维支配一固定正倍的自由 Haar 积。框内条件密度对该积在本格有统一有限上界。于是四步核也支配一正倍的整纤维重抽，固定空间外有严格隙。双份独立热浴同证，角更新用 TW22。只用逐格严格正，不用随格一致。故 \(1-L_e\) 的像等于固定空间的正交补，DRP17 的等号可在 DRP18 内取到。亦可仅用像闭包和 \(\varphi_\tau\) 本格 Lipschitz，给相同下确界。实际给上端时无需求逆。

若试词只用共面图距本根 \(d+1\) 以内的边，\(d=\lfloor c_1k\rfloor\)，\(0<c_1<r-\delta\)，则充分细格球不碰框周界。冻结 \(W,G_{<e},U_e\) 在球内的那一部分，即可用全圆上的相同色核计算 \(U_e'\)。更新一个试词最多多看一层。若预测也只用球内前缀部分，则算原均值完全不用先给 \(K\)，甚至不读另一头、另一角或框外端。此时 DRP17 给下端，局部受限的下确界可能更大。

### 3.3　真实面矩能付的费用

对显式 \(b=b^{\rm ref},\ g_e=0\) 有
\[
 E\varphi_\tau(R_e)=E D_{\rm KL}(w_e\Vert b_e^{\rm ref})\le C,\qquad
               E R_e^{\,1+\lambda}\le C_\lambda
                  \quad (0<\lambda\le1/48).                   \tag{DRP19}
\]
首式用 \(ER_e=1\)，再用 \(w_e\le C(1+\beta)^{3/2}\) 及 \(b_e^{\rm ref}\ge c(1+\beta)^{3/2}\exp[-\beta(1-u\cdot Q_e)]\)，剩下一张原面。两个球帽界见 DBC11。次式给其余边后积分，用 \(L=(1+\beta)^{3/2}\) 及
\[
 w_e(u)^{-1}\le e^{\beta\sum_\nu(1-u\cdot P_\nu)},\quad
 \sum_\nu(1-u\cdot P_\nu)
       \le12(1-u\cdot Q_e)+2\sum_\nu(1-Q_e\cdot P_\nu).
\]
只用此式会多 \(L^\lambda\)。为去掉它，写 \(r_*=|\sum P_\nu|\)。\(r_*\ge3\) 时归一球帽立即补 \(CL^{-1}\)。\(r_*<3\) 时 \(\sum_\nu(1-Q_e\cdot P_\nu)>3\)，故
\[
 w_e(u)^{-1}\le C L^{-1}
    \exp\big[\beta\sum_\nu(1-u\cdot P_\nu)
                 +\beta\textstyle\sum_\nu(1-Q_e\cdot P_\nu)\big].
\]
代入 \(\int (b_e^{\rm ref})^{1+\lambda} w_e^{-\lambda}du\)，对 \(1-u\cdot Q_e\) 尚余至少 \(1-11\lambda\) 倍系数，故至多
\(C e^{3\lambda\beta \sum_\nu(1-Q_e\cdot P_\nu)}\)。
对实得键有
\(\sum_\nu(1-Q_e\cdot P_\nu)\le12(1-Q_e\cdot U_e)+2\sum_\nu(1-U_e\cdot P_\nu)\)。
单面最大系数为 \(42\lambda<1\)，用 [TRANSFER (3)](../../2026-12-12/variance69/TRANSFER.md) 的原面矩，得 DRP19。该上端只把未校正总价压到 \(O(k^3)\)。

**不能凭平均熵改用未校正的倒数平方。** 取公平隐号 \(H\)，报告 \(U=H\) 概率 \(1-\eta\)，否则反号，\(0<\eta<1/2\)。给 \(H\) 的真核作 \(w\)，给空资料取 \(b=p=1/2\)。则
\[
 E[R\mid U]=1,\quad E\varphi_\tau(R)=\log2-h_2(\eta),\quad
 E(R-1)^2=\frac1{4\eta(1-\eta)}-1.                            \tag{DRP20}
\]
这里 \(\tau\le1/2\)，\(h_2\) 是二元熵。取 \(\eta\downarrow0\) 可见平方发散，真目标为零。还可按概率 \(\eta^{1/4}\) 选这张表，否则取完全独立，两种情况的选择先公开。此时连 \(E R^{1+1/48}\) 也一致有界，平方仍发散。反查针对从 DRP19 直接提升二阶矩的尝试，不是 Wilson 例子。

## 4　当前键完全不冻的平方检验

以下与 DRP13–20 共用同一个 \(Z_0\)。另取一根候选 \(u\in SU(2)\)，按概率 Haar 积分，不加到原场上。给 \(F_e\) 中距本键至多 \(d+2\) 的资料 \(F_e^o\)，其中 \(c_1<r-\delta\) 如上。令
\[
 b_e^{\rm loc}(u)=E[w_e(u)\mid F_e^o],\qquad
 f_e(u)=\frac{w_e(u)-b_e^{\rm loc}(u)}{\sqrt{b_e^{\rm loc}(u)}} .             \tag{DRP21}
\]
注意 \(b_e^{\rm loc}\) 为附近已读资料上的真预测，\(b_e^{\rm ref}\) 才是 DRP13 的单面参考。\(u\) 在辅助更新中一直是同一积分参数。每次只读标量 \(f_e(u)\)。范数取原圆乘一份 Haar，双份更新时再乘独立第二份原圆。条件预测始终只用第一份。此源在 \(F_e^o\) 上逐 \(u\) 均值为零，且有
\[
 \|f_e\|^2
   =E\int\frac{E[w_e(u)^2\mid F_e^o]}{b_e^{\rm loc}(u)}du-1
   \le\Lambda-1,\qquad
 \Lambda=C(1+\beta)^{3/2}.                                    \tag{DRP22}
\]
逐点 \(w_e^2\le\Lambda w_e\)。这里不用任何真后验的统一正下端。若只能提供显式 \(b_e\) 代替 \(b_e^{\rm loc}\)，下节的平方上端仍成立，零次预算要另验。

只冻结第一份 \(F_e^o\)，**当前键自由**。用全圆单份四色，或 TW26 双份六轴两速平均核 \(P_e\)。轴规则只读活动键一阶外场，第二份整圆自由。若将第一份冻结资料扩大到 \(A_e\)，所得核记 \(P_{e,A}\)。对 \(\deg q\le d,\ q(1)=1\)，[TW27](../physical-twins225/README.md) 的一路传播和固定空间给
\[
 q(P_e) f_e=q(P_{e,A}) f_e,\qquad
 E[q(P_e)f_e\mid A_e,u]=\frac{p_e(u)-b_e^{\rm loc}(u)}{\sqrt{b_e^{\rm loc}(u)}} .
                                                                    \tag{DRP23}
\]
确实 \(b_e^{\rm loc}\) 和 \(u\) 全程固定，先只传播 \(w_e(u)\)。未冻结的依赖从一阶旁路起，每次最多再多一层。两种核在这些位置的实际更新相同。这里不能冻结旧场后再把自由键当成实得参数 \(u\)，也没有把整个多项式当正核。

### 4.1　有符号局部校正与零次预算

给每根独立地选 \(q_e\)，系数按位置和格步预定。令
\[
 B_e=\int |q_e(P_e)f_e(u)|^2du,\qquad
 {\cal B}=\sum_e E[B_e\mid A_e].
\]
由 \(\log x\le x-1\)、DRP23 和平方 Jensen，
\[
 \begin{split}
 D_{\rm KL}(p_e\Vert b_e^{\rm loc})&\le
       \int\frac{(p_e-b_e^{\rm loc})^2}{b_e^{\rm loc}}\,du
             \le E[B_e\mid A_e],\\
 \overline{\lim}_V P(V,{\cal B}\le v)&=0,\qquad
 \boxed{\quad \sum_e\inf_{\deg q\le d,\ q(1)=1}
                         \|q(P_e)f_e\|^2\to+\infty .\quad}
 \end{split}                                                     \tag{DRP24}
\]
第一行逐样本成立，第二行分别用 DRP12 及 \(E Z_0\to+\infty\)。拿掉 \(E[\cdot\mid A_e]\) 只能直接保留平均式。等价的均值上端允许在每个 \(q_e(P_e)f_e\) 上减去任一读球内资料的 \((1-P_e)g_e\)，前提是该更新及相关资料不越过 DRP23 的传播范围。此项投到 \(A_e\) 为零。若 \(g_e\) 与 \(u\) 有关也照旧。一个固定宽度下 \(\sum_e E B_e=O(1)\) 已矛盾，不需要在每个实得场都小。

DRP24 也可独立用于 [NIN5](../physical-interior225/README.md) 的两缺口。在那里的 \(H\) 逐根给精确值，取 \(F_e=(D,A,B,H_{<e}),\, A_e=(F_e,T)\)，球内已读部分为 \(F_e^o\)。相同的 DRP21–23 给 \(I(H:T\mid D,A,B)\le\sum_e E B_e\)。两行用相同顺序与局部资料，再按平移分半即可。这个接法无需 DRP4。与 NIN29–33 的区别在于每处不再有任何一位需要条件化，当前根与其它活动根一律同法更新。

### 4.2　一次辅助时刻

记
\[
 C(j)=k^{-3}\sum_{e\in G}\langle f_e,P_e^j f_e\rangle,\qquad
 A(n)=\sqrt{k^3 C(2n)},\qquad D=d^2 .
\]
所有 \(C(j)\) 非负递减，\(C(0)\le C_2(1+\beta)^{3/2}\)，不预设它有统一常数上端。对充分细格取
\[
 n_0=\left\lfloor\frac{(d-1)^2}
               {(3/2)\log k+(3/4)\log(1+\beta)}\right\rfloor .
 \qquad \boxed{\quad k^3 C(2n_0)\to+\infty .\quad}               \tag{DRP25}
\]
例如抽一只均匀位置和一个 Haar 候选值 \(u\)，给同一根全场后沿 \(P_e\) 独立走两支各 \(n_0\) 步，终点两个 \(f_e(u)\) 的积平均为 \(k^3 C(2n_0)/n\)，这里 \(n=|G|\)。只需这个平均 \(O(k^{-3})\) 即可反查。\(u\) 要共用，独立取两个会改变内积。

为核补偿项，照 [TW42–43](../physical-twins225/README.md)，用 \(S\sim{\rm Bin}(2n_0,1/2)-n_0\)，在 \(x=\cos^2\theta\) 写 \(x^{n_0}=E\cos(2S\theta)\)。把 \(|S|\ge d\) 的项都换成一，得到 \(q(1)=1\)、次数至多 \(d-1\) 且
\(\|q-x^{n_0}\|_{\infty,[0,1]}\le4e^{-d^2/n_0}\)。
故
\[
 \left(\sum_e\|q(P_e)f_e\|^2\right)^{1/2}
 \le A(n_0)+4e^{-d^2/n_0}\sqrt{k^3 C(0)}
 \le A(n_0)+O(1).                                             \tag{DRP26}
\]
这里只用末项有界。DRP24 给 DRP25。两项对数之和来自零次预算，取任意固定 \((3/2+\eta)\log k,\ \eta>0\) 也行。

### 4.3　临界幂只查正时刻

把 TW45 的 \(u_0=256,\ u_{j+1}=\exp\sqrt{u_j}\) 记为 \(v_j\)，取
\(n_j'=\lfloor D/v_j\rfloor,\ J_*=\min\{j:n_j'=0\}\)。第一处的 \(n_0'\) 与 DRP25 的 \(n_0\) 不同。则
\[
 \boxed{\qquad H_k:=\max_{0\le j<J_*}
                 (1+2n_j')^{3/2}C(2n_j')\to+\infty .\qquad}    \tag{DRP27}
\]
只需 \(\log^*D+O(1)\) 个时刻。不在最大值内放 \(C(0)\)，否则 DRP22 自己就容许对数发散。

令 \(m_j=\lfloor d v_j^{-1/4}\rfloor\)。对 \(x^{n_j'-n_{j+1}'}\) 作 DRP26 的同一截断，保留次数到 \(m_j\)，得 \(q_j\) 满足
\[
 \|q_j\|_\infty\le1,\quad q_j(1)=1,\quad
 \|q_j-x^{n_j'-n_{j+1}'}\|_\infty\le4/v_{j+1},
 \qquad\sum_{j<J_*}m_j\le d/3 .                              \tag{DRP28}
\]
差次零用常数。因 \((m_j+1)^2/(n_j'-n_{j+1}')\ge\sqrt{v_j}\)，且 \(v_{j+1}\ge v_j^2\)，几何上端给两式。按 TW46 从真幂换成 \(q_j\)，右侧未换的幂恰为 \(x^{n_{j+1}'}\)。对 \(q=\prod q_j\)
\[
 \begin{split}
 \left(\sum_e\|q(P_e)f_e\|^2\right)^{1/2}
 &\le A(n_0')+
     4\sum_{0<j<J_*}v_j^{-1}A(n_j')
       +4v_{J_*}^{-1}A(0)\\
 &\le C_3\sqrt{H_k}+C_4 k^{-1/2}(1+\beta)^{3/4}.               \tag{DRP29}
 \end{split}
\]
确实，正时刻有 \(A(n_j')\le C_5 v_j^{3/4}\sqrt{H_k}\)。最后单独用 \(v_{J_*}>D\asymp k^2\) 以及 DRP22，余项趋零。故 DRP24 迫使 DRP27。此处不从两种热浴的型序推出谱投影的型序。单份完整热浴和合法双份角热浴各自满足传播与投影，论证各自独立。

## 5　实得原键上不随格步变的凸函数

DRP15 的负半线斜率可以很大。下面保留 DRP14 的**单一实数**，改用一个全域 Lipschitz、斜率与格步无关的函数，也不要求倒数比有二阶矩。选 \(b=b^{\rm ref}\) 或 \(b=b^*\)，亦可取 \(b=b^{\rm loc}\)。以下 \(b^{\rm loc}\) 即 DRP21 的局部真预测。设 \(\Lambda=C(1+\beta)^{3/2}\) 同时上控这些密度与六面密度，令
\[
 M_e=1+\log\frac{\Lambda}{b_e(U_e)},\qquad
 f_e^\circ=M_e(R_e-1),\qquad H(x)=\frac{x^2}{1+|x|}.
                                                                  \tag{DRP30}
\]
这里 \(H(x)\) 表函数，前面不带变量的 \(H\) 为短叶格长。\(M_e\ge1\)，只依赖本键已给的资料。\(H''(x)=2/(1+|x|)^3\)，\(H\) 是凸函数，\(|H'|\le1\)。对任意正 \(r_0\) 与 \(M\ge1\) 满足 \(-\log r_0\le M-1\)，有
\[
 r_0-1-\log r_0\ \le\ 6H\big(M(r_0-1)\big).                 \tag{DRP31}
\]
在 \(r_0<1/2\) 时，左边至多 \(M\)，右边至少 \(6M^2/(4+2M)\ge M\)。在 \(r_0\ge1/2\) 时，由 \(\log(1/r_0)\le1/r_0-1\)，左边至多 \((r_0-1)^2/r_0\le3H(r_0-1)\)。取 \(r_0=b_e(U_e)/p_e(U_e)\)，因 \(p_e\le\Lambda\) 满足条件。

按 DRP18 给 \(g_e\) 作任意实校正，设 \(s_e=f_e^\circ-(1-L_e)g_e\)。DRP14 给
\(E[s_e\mid{\cal A}_e^+]=M_e(r_0-1)\)。所以
\[
 \boxed{\quad
 D_{\rm KL}(p_e\Vert b_e)\le 6 E[H(s_e)\mid A_e],\qquad
 \overline{\lim}_V P\left(V,\sum_e E[H(s_e)\mid A_e]\le v\right)=0 .
 \quad}                                                        \tag{DRP32}
\]
第二句用 DRP12。尤其若 \(\sum_e E H(s_e)=O(1)\)，就能反查。可用任意 \(L^1\) 校正，条件均值为零即可。DRP18 中逐格的二范校正已经足够。若 \(b=b^*\)，按 \(F_e,U_e\) 而没有 \(K\) 来投影时 \(E[f_e^\circ\mid F_e,U_e]=0\)。对 \(b=b^{\rm loc}\) 也有 \(E[f_e^\circ\mid F_e^o,U_e]=0\)。这时试词只读实得一键及球内资料，不用 DRP21 的额外 Haar 参数。大幅误差按线性增长，小幅误差按平方计。

### 5.1　局部真预测也有统一源预算

对上述三种 \(b\)，存在共同的常数使
\[
 \boxed{\quad E e^{M_e/2}+E R_e^{\,1+1/96}
                 + E|f_e^\circ|^{\,1+1/192}\le C_6 .\quad}       \tag{DRP33}
\]
以下仅用同格原单面矩、球帽和给定资料含 \(Q_e\)。写 \(D(u,v)=1-u\cdot v,\ L=(1+\beta)^{3/2}\)。先取真预测的两种版本。给预测资料后 \(U_e\) 的密度就是 \(b\)，故
\[
 E e^{M_e/2}
  =\sqrt{e\Lambda}\ E\!\int\sqrt{b(u)}du
  \le\sqrt{e\Lambda}
    \left(E\int b(u)e^{\beta D(u,Q_e)/2}du\right)^{1/2}
    \left(\int e^{-\beta D(u,1)/2}du\right)^{1/2}\le C .
\]
首积分是真面矩，末积分为 \(O(1/L)\)，\(1\) 指单位四元数。对 \(b^{\rm ref}\) 直接用
\(M_e\le C+\beta D(U_e,Q_e)\)。三种预测都满足
\(E\int b(u)e^{s\beta D(u,Q_e)}du\le C_s\) 对 \(0<s<1\)，单面参考用球帽之比。

置 \(a=1/96,\ B_e^\circ=\sum_\nu D(Q_e,P_\nu)\)。给键外值后仍可用 DRP19 证明中的倒数球帽。以 \(b^a\le\Lambda^a\) 消去 \(L^{-a}\)，得
\[
 E R_e^{\,1+a}
 \le C E\left[
  e^{3a\beta B_e^\circ}
      \int b(u)e^{12a\beta D(u,Q_e)}du\right]
 \le C\left(E e^{6a\beta B_e^\circ}\right)^{1/2}
       \left(E\int b(u)e^{24a\beta D(u,Q_e)}du\right)^{1/2}.
                                                                  \tag{DRP34}
\]
首项按 DRP19 用原面，最大系数 \(84a=7/8<1\)。第二项 \(24a=1/4\)。最后对 \(M_e^{1+a/2}|R_e-1|^{1+a/2}\) 用 Hölder，倒数因子取指数 \((1+a)/(1+a/2)\)，另一因子仅需 \(M_e\) 的固定高次矩，故得 DRP33。这里的 \(1/96\) 为方便核算的选择。它仅为单个试词的起始控制，未把 \(O(k^3)\) 个源的费用压到常数。

### 5.2　利用六面共用最小值

交叉复核时对上述三种预测同时得到
\[
      E R_e^{\,1+1/22}+E |f_e^\circ|^{\,1+1/22}\le C.             \tag{DRP35}
\]
写 \(S(u)=\sum_\nu D(u,P_\nu)\)，\(r=|\sum P_\nu|\)，取合力的单位方向 \(v\)，合力为零时任取。令 \(h_*=6-r=\min S\)。因 \(Q=Q_e\) 为六旁路之一，
\[
 S(Q)\le\sum_{\mu<\nu}D(P_\mu,P_\nu)
        =(36-r^2)/2\le6h_*,\qquad rD(v,Q)\le5h_*.
\]
于是 \(S(u)-h_*=rD(u,v)\le(\sqrt{6D(u,Q)}+\sqrt{5h_*})^2\)。用 \(S\ge h_*,D(\cdot,Q)\) 各付 \(1-\varepsilon,\varepsilon\)，球帽积分给
\(\int e^{-\beta S}\le C_\varepsilon L^{-1}e^{-(1-\varepsilon)\beta h_*}\)。
令 \(a=1/22,\ \varepsilon=1/100\)。用 \(M(u)=1+\log(\Lambda/b(u))\) 和
\((b/\Lambda)^a M^{1+a}\le C_a\)，给键外积分，
\[
 E(M_eR_e)^{1+a}\le C E\!\int b(u)
     \exp\{a\beta[(6+\sqrt{30})D(u,Q)+(5+\sqrt{30}+\varepsilon)h_*]\}\,du.
\]
两系数和 \(a(11+2\sqrt{30}+\varepsilon)<1\)，在 \(P(dU)b(u)\,du\) 下用 Hölder。第一项沿用 DRP33 的候选面矩，第二项用 \(h_*\le S(U_e)\) 及 TRANSFER (3) 的六面集上端。再用 \(E e^{M_e/2}\le C\) 即得 DRP35。此改动没有假定同一六面中的钉环独立。

## 6　适用边界与三重反查

* **原场缺口。** DRP11、12 需要 DRP2 的整组前提。只需在一个固定角上把 DRP16 的可预见总量在可见部分的固定正质量上压低，或给 DRP17、24、25、27、32 的任一相反均值上端，便排除该合取。尚未算出这个 Wilson 上端，也未得四维正隙。DRP10 只返回原树至少一刀，未确定原表上固定第一刀的概率。角口依赖已知的两条相交边，不可把 \(W\) 擅自换为无条件、只有一条平直线或对面私墙。横键数仍为 \(O(k^3)\)，降低的是每处热浴条件和试词的维数。DRP19 的 \(L^{1+\lambda}\) 与 DRP22 的 \(L^2\) 是两种不同的源。
* **紧致 \(U(1)\)。** 真 Haar 密度、反射和条件相对熵仍有同型公式。单边球帽幂改为 \(1/2\)，保留谐和角、绕数与整数通量。共轭不改变转轴，不能照搬 \(SU(2)\) 的标架比较或三色磁短叶输入，未由局部热浴得出该群的正隙。
* **三色非紧 Maxwell。** 先规约点规、平坦势与相应零模，每色两横极化。纵长 \(x_b\) 的第一非零模 \(a_{\rm lat}E=2\operatorname{arsinh}\sin(\pi a_{\rm lat}/x_b)\)。先细化的方盒 \(Y_b=x_b\) 给 \(Y_bE\to2\pi\)，固定 \(Y_b\) 各盒先细化后令 \(x_b\to\infty\) 则趋零。单实模六极化热因子 \((1-e^{-Y_bE})^{-6}\)。裸步 \(4\sin^2(\pi/k)=o(1/\beta)\)，物理平方量还须乘 \(a_{\rm lat}^{-2}\)。DRP25 的时钟没有物理能量单位。
* **共形与临界宽度。** \(E_j=c_j/u_m\) 仍可有定形普通热迹上端。伴随 Banks–Zaks 候选与热边界 \(\mathcal N=4\) 的物质、正性、边界与单键条件核要独核，有开窗信号时缺 BU28。三维 Ising 型解禁闭若有固定物理临界厚度 \(Z_c=1/T_c\)，则 \(Z_c/u_m\to0\)，未落在本稿预定正宽的量词中。

## 7　离线复算

在项目根运行

    OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-returns226/check.py --lean

去掉末项只用 Python 标准库。程序读现有 Lean 4.32.0 与 Mathlib 缓存，固定种子 22620261227，无网络、无结果写盘，不开生产链。

| 位置 | 核验 |
|---|---|
| DRP1–10 | 512 个原端信息链状态、96 份加权四格表、1,024 个框内外分解、10,080 张位置与轴对的面分隔、22 个角口、24 份双向反射、216 个可见子概率比较，70 个下界严格为正 |
| DRP12–20、30–34 | 5,120 条可预见停止路径、80 组换预测和停时积分。八元四元数群上 768 处倒数投影与带号校正，729 处确实用到负半线。96 组取等和平方界，40 份二态反查，2,885 组固定凸函数标量 |
| DRP18、21–24 | 非均匀 256 态正环，6,400 项四色细平衡、2,560 项传播及投影、22 次实键冻结迭代。真熵约 \(0.00068844\)，条件平方约 \(0.00138123\)，二次多项式费用约 \(0.02876732\)。越过传播范围时换冻结有实差 |
| DRP25–29 及反查 | 3,887 个二项截断求值，68 组零次补偿及正时刻稀疏菜单，24 组自由色散 |
| [Audit.lean](Audit.lean) | 51 条引理，警告按错，逐名核对公理，仅允许 propext、Classical.choice、Quot.sound |

有限正表的信息交叉乘积、分离、反射与停时归一用有理数。对数、实凸函数、环热浴、谱乘子及色散用浮点对照。Lean 涵盖标量门槛、有限求和、倒数投影、切线延拓的 Jensen、相对熵到平方及 DRP31 的固定费用。紧群条件概率、物理转移、首簇比较、原面矩及星限仍由正文和所引证明承担。
