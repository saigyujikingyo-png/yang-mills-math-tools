# 第 255 轮　有固定秩质量的半墙、相接判决与有限阿贝尔群

2026-12-28。式号 PCH。[两份基 ILC24–29](../physical-interlace254/README.md) · [逐纤维正性 FC](../physical-fibercut248/README.md) · [分离带 STC](../physical-stretch252/README.md) · [两头相接 STN](../physical-stencil253/README.md) · [有限复算](check.py) · [标量证明](Audit.lean)

**一堵墙就够用的两个判据。** 沿 \(x\) 的近首列在时间两半墙上取条件 Schmidt 分解。若某列保留正的固定秩质量，则

* 与它在闭半圈上同律的全部列，对下面这批相接读数都同值。一侧任意联合读各自短于一的两头，另一侧读整个闭半圈，两者取 Hilbert 单位球内积。若把两边都反射对齐到同一臂后还共同漏掉一处正宽内隙，结论覆盖整个开半圈组。例如一刀两旁各读 \([0,a]\)、\([0,b]\)，\(a<1,\ b<2\)，即使 \(a+b>2\) 也合并。这个结论同时限制反射偶分裂。
* 在同一闭半圈组中，至多一个 ILC25 的两基连通分量可以保留正的固定秩质量。实际上两只有质量的列须共用一只同样有质量的正锥原子。只有一列保留正质量时，第一条仍可用。

**不预设任何低秩上端。** 在有贡献的原子上，原墙三次迹给出一份逐项非负的结合乘法。对最高系数取谱投影后，合并权重成比例的行，每个连通部分恰给一张有限阿贝尔群的乘法表。系数为零的原子会被乘法丢掉。在每个固定正横长，交替四边迹先给出带实符号的相位表，再用一次单臂插入消去符号。每两只最高层原子间都有非零的闭臂交叉正型，见 PCH24、32。特别，若某个 ILC25 连通分量中**没有反射固定列**，它在一堵墙和每个固定横长上都没有相应的固定秩质量。真首根条件纯度的扣量见 PCH23。第 11 节的局部正模型说明最高层只覆盖部分原子，甚至有固定列的全部单墙质量分散、反射交换的两列仍各保留一半的情形。

## 1　同史与两种分组

沿 [BU3–8](../physical-bulk201/README.md)、FC1–6、[ALS1](../physical-aliastight249/README.md)、STC1、ILC24–27。原四维各向同性基本表示 \(SU(2)\) Wilson 史，正向键概率 Haar，反向取逆，每张正面计一次 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)。保留真时间键、点规、Gauss 普通全迹、通量动量及整数重数、共同体积扣除和指定相。以 \(u_j=2^ju_0\) 量长，\((t,x,y,z)=(4,L,8,32)\)，每单位 \(k\) 格。标准空间 \((4,8,32)\) 单位热长概率 \(p_n\) 在普通 S1 有界支有 \(X=(\sum p_n^2)^{-1}=O(1)\)、\(X\sum p_n(Xp_n-1)^2=O(1)\)。先定有限物理菜单、相容整步和严格余量，在同一晚外盒及各自充分细格取原限，随后升层，记星限。按所需的读数及反例取共同细化或保尾超滤。增加横距、重复数及固定秩均后置。不用正峰或 BU28。

归首 \(x\) 传递 \(S_l\) 自伴收缩，有限首簇的实不交非负单位列为 \(\xi_i\)，开段两端放同列的归一律为 \(q_i\)。对固定 \(l>0\)，
\[
 S_l\xi_i=\xi_i+o_{L^2,*}(1),\qquad
 \limsup_*\|S_l-\sum_i|\xi_i\rangle\langle\xi_i|\|\le e^{-\kappa l}
 \quad(\kappa>0).                                                     \tag{PCH1}
\]
墙坐标写成 \((s,a,b)\)，\(s\) 为时间 \(0,2\) 两镜面的交线键，\(a,b\) 为反射对齐的私半墙。墙列写作 Hilbert–Schmidt 核 \(X_{i,s}(a,b)=\xi_i(s,a,b)\)，积分二范数为一。两臂沿整段的共同记录为 \(c\)，含端头 \(s,t_1\)。原面权按 FC3 分为两个非负半矩形核 \(M=M_c(a,b')\) 的积，纯面各半、交面四分之一。\(b'\) 指右墙第一臂的私键。归一标量已平分。每个固定横长及实有界半臂词 \(f\) 有
\[
 (S_l H)_s=\int M_c H_{t_1} M_c^*\,dc_{\rm int}\,dt_1,\qquad
 |M_{f,c}|\le \|f\|_\infty M_c \quad\text{逐点}.                    \tag{PCH2}
\]
两臂记录记为 \(U_+,U_-\)，共读 \(c\)。后文同一臂中的两只词均按同一坐标输入。

开半圈严格内部的全部有限横窗同律定义 \(B\)，宽二的**闭**半圈全部有限横窗同律定义 \(C\)。同律均指星限 TV 差消失。\(D\) 专指 ILC27 的 \(D_0\)。记 \(h_\alpha\) 为简单正锥的单位原子，\(U_{i\alpha}\) 为它在原列的系数，\(U\) 酉。\(D\) 是 \(U_{i\alpha}\ne0\) 的二部连通分量，沿用同一字母指两边的指标。时间反射在原列和原子上分别为 \(\sigma,\zeta\)，
\[
 U_{\sigma i,\alpha}=\overline{U_{i\alpha}}=U_{i,\zeta\alpha},\qquad
 m_i(f,g)=\lim_*E_{q_i}\langle f(U_+),g(U_-)\rangle .
\]
读数为逐格可变的实 Hilbert 单位球值。复读数可分别实化。ILC25–27 给出
\[
 \begin{split}
 &Q_{\alpha\beta}(f,g)=\sum_i\overline{U_{i\alpha}}U_{i\beta}m_i(f,g)
                 \quad\text{为正型},\\
 &m_i(f,f)\text{ 在每个 }D\text{ 上常值}
   \ \Longrightarrow\ m_i(f,g)\text{ 在每个 }D\text{ 上常值，任意 }g .
 \end{split}                                                         \tag{PCH3}
\]
第二行由第一行的 Cauchy 得到，非对角位置的 \(Q_{\alpha\beta}(f,f)\) 全为零。取 \(f=1\) 可见 \(D\subset C\subset B\)。还可直接对 \(\alpha\in D\) 求和，得 \(\overline Q_D=|D|^{-1}\sum_{i\in D}m_i\) 是正型，常词一的平方值为一。此处不要求逐列反射正。PCH3 可在每个固定长段、每个固定重复数上对按原格重选的最坏试验使用。

## 2　从一列取共同的乘积端权

定义
\[
 L_i=\lim_*\int\|X_{i,s}\|_{\rm op}^2\,ds,\quad
 A_\alpha=\sum_i U_{i\alpha}X_i,\quad
 Z_\alpha=\left(\frac{A_\alpha+A_\alpha^*}{2}\right)_+,\qquad
 l_\alpha=\lim_*\int\|Z_{\alpha,s}\|_{\rm op}^2\,ds.                \tag{PCH4}
\]
正部按算子取。由 ILC2，\(\|Z_\alpha-A_\alpha\|_2=o_*(1)\)。\(Z_{\zeta\alpha}=\overline{Z_\alpha}\)。\(L_i>0\) 等价于任一预定正秩的最佳平方质量有正极限，因为秩 \(b\) 的量在 \(L_i\) 与 \(bL_i\) 之间。FC16 的平均纯度在 \(L_i^2\) 与 \(L_i\) 之间，均按极限读。

对 \(\alpha\ne\beta\)，逐纤维用 Schatten 指数 \(4,2,4\) 后积分，
\[
 \int\|Z_{\alpha,s}Z_{\beta,s}\|_1 ds
 \le \|Z_\alpha\|_2^{1/2}\|Z_\beta\|_2^{1/2}
        \langle Z_\alpha,Z_\beta\rangle^{1/2}=o_*(1).             \tag{PCH5}
\]
把 \(X_i\) 展为 \(\sum_\alpha\bar U_{i\alpha} Z_\alpha+o_{L^2,*}(1)\)，其左右极根
\[
 B_i=(X_i X_i^*)^{1/2},\quad B_i'=(X_i^* X_i)^{1/2}
 \quad\text{均距}\quad \sum_\alpha |U_{i\alpha}|Z_\alpha
               \quad o_{L^2,*}(1).                               \tag{PCH6}
\]
确实平方后交叉项用 PCH5，二范数误差乘有界二范数付迹范数。对正 \(P,Q\)，以 \(\operatorname{sgn}(P-Q)\) 检验平方差得
\(\|P^2-Q^2\|_1\ge\operatorname{Tr}|P-Q|(P+Q)\ge\|P-Q\|_2^2\)，末步在差的本征基计算。因此 \(L_i>0\) 恰当某个邻点的 \(l_\alpha>0\)，正和的算子范数支配每一项。

设 \(L_i>0\)，令 \(\lambda_s=\|X_{i,s}\|_{\rm op}\)。取达到它的左右非负单位向量 \(p_s,q_s\)，置
\[
 h_s=(p_s+q_s)/2,\quad u_s=\sqrt{\lambda_s}\,h_s,\quad
 \psi_s=u_s\otimes u_s,\qquad
 \|\psi\|_2\le1,\quad \langle\psi,\xi_i\rangle\ge\tfrac14\int\lambda_s^2ds.
                                                                    \tag{PCH7}
\]
零处取零。向量可由 \(X_i^*X_i\) 最大本征投影作用在严格正可测单位向量上归一，再用 \(X_i\) 得另一端。投影是归首正幂的强极限，核逐元非负保证投影后非零。两端同用 \(h_s\) 保证反射后同律。另有算子序
\[
 0\preceq\psi_s\preceq(B_{i,s}+B'_{i,s})/2,\qquad
 b_\alpha=\lim_*\langle\psi,Z_\alpha\rangle\ge0,\quad
 b_\alpha=0\ \text{除非 } U_{i\alpha}\ne0,\ l_\alpha>0 .         \tag{PCH8}
\]
第一式来自两向量平均的平方和最大奇异方向。第二式由 PCH5–6 及
\(\int\langle u_s,Z_{\alpha,s}u_s\rangle ds\le\|\psi\|_2(\int\|Z_{\alpha,s}\|_{\rm op}^2ds)^{1/2}\)。
特别，\(\lim_*\langle\psi,\xi_k\rangle=0\) 对 \(k\notin D(i)\) 成立。只有最大的单墙奇异方向参与此处的选择。

## 3　有一列保留固定秩质量时，相接读数什么时候合并

取 \(m_i(f,f)\) 在每个 \(D\) 内常值的 \(f\)，以及任意 \(g\)。固定 \(i,j\) 且 \(L_i>0,\ m_i(f,f)=m_j(f,f)=c_0\)。假设在每个固定有限横窗内，**在同一臂**读共同记录 \(c\) 和任意有限批横移的 \(f,g\)，所得联合律在两列间的 TV 差消失。则
\[
                         \boxed{m_i(f,g)=m_j(f,g).}               \tag{PCH9}
\]
这里只在 \(i\) 假设固定秩质量，另一列可以完全分散。共同记录包括横窗内两整条镜面行，不能删去这项条件。亦可只核下文 PCH11 的一臂事件。

**两类直接应用。**

1. 对同一 \(C\)，若其中一列 \(L_i>0\)，PCH9 可用于全部 \(m_j(f,f)=m_i(f,f)\) 的列 \(j\)，其中 \(f\) 满足 PCH3 第二行的前提。特别取 \(f\) 读 \([0,a]\cup[2-b,2]\)，\(a,b<1\)，\(g\) 任读整个闭臂。由 STC1，\(m_k(f,f)\) 在 \(B\) 上常值，因为两臂合读 \(f\) 也只用两条分离的窄带。因此若这种接触能在某个 \(C\) 内分列，**该 \(C\) 的全部列**均须 \(L_k=0\)。
2. 若 \(f,g\) 合到同一臂后在其内部有一处共同未读的固定正宽间隙，且 \(m_k(f,f)\) 在 \(B\) 内常值，则 \(L_i>0\) 使与 \(i\) 同一 \(B\) 的全部列都在这项测试合并。因为同一臂的联合记录连同两镜面放进两条分离的宽度严格小于二的带即可。可取 \(f\) 读上述两头，\(g\) 读两条更长的头部。实际 \(f(U_+),g(U_-)\) 则可在两端相接。特别一处相接的两边 \(0<a<1,\ 0<b<2\) 均含在内。按逐格反例取共同细化，结论对这些支撑下逐格最坏的单位球内积也成立。

**证明。** 取 \(n\) 个横向副本，窗间距与两端余量至少为 \(G\)，写 \(\mathbf F,\mathbf G\) 为各词副本直和除以 \(\sqrt n\)。设 \(R\) 为两端放 PCH7 同一 \(\psi\) 的未归一开段律。它给定 \(c\) 后两臂真正独立同律。先过星限再增 \(G\)，其总质量在 \(p^2,1\) 之间，取固定 \(0<p<L_i/4\)。内窗联合律按 PCH1 将各隙换为首簇，得同列独立复制的混合，权为 \(\lim_*|\langle\psi,\xi_k\rangle|^2\)。对这里只用到的一个或两个槽的有界乘积，可直接展开，异列项由无插入核支配，空段的总误差 \(O_n(e^{-\kappa G})+o_*(1)\)。有界对角项也直接按一槽处理。由 PCH3、8，各非零项的两种均值分别为 \(c_0,\ m_i=m_i(f,g)\)，因此
\[
 E_R|\langle\mathbf F(U_+),\mathbf F(U_-)\rangle-c_0|^2,\qquad
 E_R|\langle\mathbf F(U_+),\mathbf G(U_-)\rangle-m_i|^2
                     \quad\text{上限均至多 }1/n .                   \tag{PCH10}
\]
同样的估计在 \(D(j)\) 各 \(q_k\) 上成立，只需把 \(m_i\) 换成 \(m_j\)。

令 \(\mu(c)=E_R[\mathbf F(U_+)\mid c]\)，在零密度处置零。由两次条件 Jensen，对任意 \(t>0\) 定义单臂事件
\[
 A(U)=\{\,|\|\mu\|^2-c_0|,\ 
   |\langle\mu,\mathbf F(U)\rangle-c_0|,\ 
   |\langle\mu,\mathbf G(U)\rangle-m_i|\ \text{均}\le t\,\},
 \qquad \limsup_{G\to\infty}\limsup_* R(A^c)\le 3/(nt^2).         \tag{PCH11}
\]
\(\mu\) 是由原格、固定两端权预先制成的函数，同一只函数用于所有列。

取端墙事件 \(E=\{\xi_i\le H\psi\},\ H=2/p\)。在补集上 \(\int \xi_i\psi\le1/H\)，故 \(\int_E\xi_i^2\ge p^2/4\) 对充分晚格成立。用 PCH1 计算两端都中时的质量，至少 \(p^4/16\) 至消失误差，因为 \(\langle1_E\xi_i,S_l 1_E\xi_i\rangle\) 保留自身首列一项。两端都中时 \(q_i\) 未归一律逐点受 \(H^2 R\) 支配，归一分母趋一。故
\[
 \liminf_{G\to\infty}\liminf_*q_i(A)\ge p^4/16-3H^2/(nt^2).        \tag{PCH12}
\]
选固定 \(t\) 后用足够大 \(n\)，下端至少 \(p^4/32=:d>0\)。由单臂同律，这个下端传给 \(j\)，也传给 \(D(j)\) 内的每一列。

在 \(D(j)\) 的等权混合上，按先星后 \(G\) 的聚点计算。正型 PCH3 给 \(b=\overline Q_{D(j)}(1_A,1_A)\ge d^2\)。对单臂向量
\[
 H_1=1_A(\mathbf F-\mu),\qquad H_2=1_A\mathbf G
\]
用同一正型，省略下标得
\[
 \begin{split}
 0\le\overline Q(H_1,H_1)&\le n^{-1/2}+3tb,\qquad
 0\le\overline Q(H_2,H_2)\le b,\\
 |\overline Q(H_1,H_2)-(m_j-m_i)b|&\le n^{-1/2}+tb,\\
 |m_j-m_i|&\le t+n^{-1/2}/d^2+\sqrt{3t+n^{-1/2}/d^2}.
 \end{split}                                                       \tag{PCH13}
\]
第一行把两臂都在 \(A\) 上的两项交叉均值和一项 \(\mu\) 的自配换成 \(c_0\)，各付 \(tb\)。原内积用 PCH10 在 \(D(j)\) 的版本。第二行同理，末行是正型 Cauchy。令 \(n\to\infty\) 后 \(t\downarrow0\) 得 PCH9。只凭 \(A\) 的概率有正下端，不能在任一单列直接推两臂同时命中。


## 4　同一个闭半圈组中，哪些原子可以保留质量

若 \(i,j\) 同属 \(C\) 且 \(L_i,L_j>0\)，则对 PCH7 的两份端权 \(\psi=u\otimes u,\ \chi=v\otimes v\) 有
\[
 \boxed{\quad
 \sum_\alpha
    \big(\lim_*\langle\psi,Z_\alpha\rangle\big)
    \big(\lim_*\langle\chi,Z_\alpha\rangle\big)>0 .
 \quad}                                                            \tag{PCH14}
\]
由 PCH8 必有共同邻点 \(U_{i\alpha}U_{j\alpha}\ne0\) 且 \(l_\alpha>0\)。因此每个 \(C\) 至多一个 \(D\) 含有 \(L_i>0\) 的列。在这个 \(D\) 内只留下 \(l_\alpha>0\) 的原子及其邻点，若不空就仍连通。

**先证单臂亲和度界。** 取任意一段，左、右墙分别记 \(s,t_1\)。在 \(q_i\) 中只保留左墙事件 \(E_i=\{\xi_i\le H\psi\}\)，在 \(q_j\) 中只保留右墙事件 \(E_j=\{\xi_j\le H\chi\}\)。将两份保留律投到同一整条闭臂，它们的亲和度（密度乘积开根积分）满足
\[
 \mathfrak a\big((1_{E_i}q_i)_{U_+},(1_{E_j}q_j)_{U_+}\big)
   \le \frac{H\,\langle\psi,S_l\chi\rangle^{1/4}}
           {\sqrt{\langle\xi_i,S_l\xi_i\rangle\langle\xi_j,S_l\xi_j\rangle}} .
                                                                    \tag{PCH15}
\]
确实，在第一臂的原面底权上，积掉第二臂后两份未归一密度分别受
\[
 H\,u_s(a)(B^\top M^\top u_s)(b'),\qquad
 H\,v_{t_1}(b')(A M v_{t_1})(a),\qquad
 A=X_{j,s},\quad B=X_{i,t_1}^{\top}
\]
支配。第一臂内部积完就是以 \(M(a,b')\) 为底。逐 \(c\) 用 Cauchy，亲和度的未归一上端为
\[
 H\int \sqrt{(u^\top M v)\, ((A M v)^\top M B^\top M^\top u)}\,dc .
\]
下标略去。写 \(P=(AA^\top)^{1/2},\ P'=(A^\top A)^{1/2}\)，\(Q,Q'\) 是 \(B\) 的同样两根。用 \(A=P^{1/2}V(P')^{1/2}\)、\(B=Q^{1/2}W(Q')^{1/2}\)，其中两只偏等距均收缩。第二括号至多
\[
 \|(P')^{1/2}M v\|\,
 \|P^{1/2} M(Q')^{1/2}\|_2\,\|Q^{1/2}M^\top u\|.
\]
三项的平方积分分别为 \(\langle P',S_l\chi\rangle,\langle P,S_lQ'\rangle,\langle\psi,S_lQ\rangle\)，均不超过一。第一括号的平方积分为 \(\langle\psi,S_l\chi\rangle\)。四个开根因子作 Hölder 即得 PCH15。这里没有把 \(A,B\) 看成算子正核。

**再排除零交。** 反设 PCH14 左边为零，则 PCH1 给
\(\limsup_*\langle\psi,S_l\chi\rangle\le e^{-\kappa l}\)。取同一固定 \(H\) 使两种命中墙各自的本列概率都有正下端，如 PCH12 的单端部分。在一只长窗的左边取 \(n\) 堵候选墙，右边也取 \(n\) 堵。最短左右距及同侧间距至少 \(G\)。给两列整条第一臂的最大共同部分，分别按真条件补另一臂。由 \(i,j\in C\)，共同部分质量趋一。左批在 \(q_i\)、右批在 \(q_j\) 各自全未中的概率在先星后 \(G\) 上限至多 \((1-\delta)^n\)，其中 \(\delta>0\) 固定。这由 PCH1 对 \(n\) 堵墙的有界指示逐隙展开即可。

任一左、右位置同时命中的共同质量至多两份保留律在它们之间闭臂上的亲和度。外段可回投，因为固定长度下 \(S_a\xi_k=\xi_k+o_{L^2,*}(1)\)，所失 TV 消失，亲和度也只差消失误差。由 PCH15 及并界，
\[
 1\le 2(1-\delta)^n+
 \limsup_{G\to\infty} n^2 H e^{-\kappa G/4}.
\]
最后增 \(n\) 矛盾。此处只匹配一条臂，允许两道命中墙完全错位。

## 5　同一墙的非负乘法与正矩形的四边迹

### 5.1　一堵墙

以下均可只取一个两基连通分量 \(D\)。写
\(z_s=\sum_{i\in D}\|X_{i,s}\|_2^2\)，零分母处取零。酉性和取正部压缩给 \(\|Z_{\alpha,s}\|_2^2\le z_s\)。定义
\[
 \begin{split}
 a_\alpha&=\lim_*\int\operatorname{Tr}(Z_{\alpha,s}^3)/\sqrt{z_s}\,ds,\\
 N_{ij,k}&=\lim_*\int\operatorname{Tr}(X_{i,s}^*X_{j,s}^*X_{k,s})/\sqrt{z_s}\,ds
   =\sum_\alpha a_\alpha U_{i\alpha}U_{j\alpha}\overline{U_{k\alpha}}\ \ge0 .
 \end{split}                                                        \tag{PCH16}
\]
非负性用原列逐项非负，等式用 PCH5。具体地，把一只因子换成二范数小误差后，另两只的二范乘积除以 \(\sqrt z\) 至多常数倍 \(\sqrt z\)，积分损失消失。若两个不同原子相邻，第三项的算子范除以 \(\sqrt z\) 至多一。对 \(r_D=|D|\) 有
\[
         l_\alpha^{3/2}/\sqrt{r_D}\le a_\alpha\le\sqrt{l_\alpha}.
\]
下端是 \(\operatorname{Tr} Z^3\ge\|Z\|_{\rm op}^3\) 后的 Hölder，上端用 \(\operatorname{Tr}Z^3\le\|Z\|_{\rm op}\|Z\|_2^2\) 和 Cauchy。

以 \(N_{ij,k}\) 作 \(e_i\star e_j\) 在 \(e_k\) 的系数，这是交换结合、对 \(\sigma\) 保伴随的乘法。直接在正交基 \(\bar U_{\cdot\alpha}\) 上算，异原子乘积为零，同一原子平方为 \(a_\alpha\) 乘原子。由 \(a_{\zeta\alpha}=a_\alpha\)，用 \(U_{\cdot\alpha}\) 也给同式。这里的消失系数不作逆。取矩阵 \(H=N N^*\)，行列索引为有序对，它逐项非负，且
\[
 H_{ij,kt}=\sum_\alpha v_\alpha U_{i\alpha}U_{j\alpha}
                        \overline{U_{k\alpha}U_{t\alpha}},
 \qquad v_\alpha=a_\alpha^2.                                     \tag{PCH17}
\]

### 5.2　每个固定正横长

现在另造同形的 PCH17。取任意固定 \(l>0\) 的 \(M=M_c\)。写 \(E_i=X_i-\sum_\alpha\bar U_{i\alpha}Z_\alpha\)。把全部 \(Z_\alpha\) 及全部 \(E_i\) 的左右算子极根列成正核表 \(\mathcal P\)。对 \(P,Q\) 在表中写
\[
 R_{PQ}(c)=P_s^{1/2}M_c Q_{t_1}^{1/2},\qquad
 z(c)=\sum_{P,Q\in\mathcal P}\|R_{PQ}(c)\|_2^2,\qquad R_\alpha=R_{Z_\alpha Z_\alpha}.
\]
由 PCH2，平方积分为 \(\langle P,S_l Q\rangle\)。凡有一项是误差极根，或两项是不同原子，该项平方积分趋零。每个原子自配的平方积分趋一，故 \(\int z=r_D+o(1)\)。此处对不同原子用近首性 \(S_l Z_\beta=Z_\beta+o_{L^2,*}(1)\)。

取下式的 \(H\) 与 \(v_\alpha\)。
\[
 \begin{split}
 H_{ij,kt}
 &=\lim_*\int\frac{\operatorname{Tr}\big(
 X_{i,s}^* M X_{j,t_1}^* M^* X_{k,s} M X_{t,t_1} M^*\big)}{z(c)}\,dc,\\
 v_\alpha&=\lim_*\int\frac{\operatorname{Tr}((R_\alpha R_\alpha^*)^2)}{z(c)}\,dc,
 \qquad
 b_\alpha(l)=\lim_*\int\|R_\alpha\|_{\rm op}^2\,dc .
 \end{split}                                                       \tag{PCH18}
\]
下标 \(t\) 是第四个列号，\(t_1\) 是右墙交线。按 PCH16 同样约定零分母。仍有 PCH17 的分解和逐项非负，且
\[
 b_\alpha(l)^2/r_D\le v_\alpha\le b_\alpha(l),\qquad
 v_{\zeta\alpha}=v_\alpha .                                       \tag{PCH19}
\]
确实将任一误差因子拆成两侧极根的平方根夹偏等距，正原子也拆成两根，环上四条边均为 \(R_{PQ}\) 或其伴随。迹的绝对值由四个二范数之积控制。若其中一条是上述平方积分消失的边，以其余三条均至多 \(\sqrt z\) 消去分母，再积分作 Cauchy，整项消失。仅留四角同一原子。共轭置换原子并保 \(z\)，上、下界分别用 \(z\ge\|R_\alpha\|_2^2\) 和 \(\operatorname{Tr}((R_\alpha R_\alpha^*)^2)\ge\|R_\alpha\|_{\rm op}^4\)。原列乘积的迹为非负积分，可用有限核截断或逐变量积分。没有声称正横长的 \(v_\alpha\) 与单墙 \(a_\alpha\) 同时非零。

## 6　最高系数处的完整乘法表

取任一 PCH17，若 \(w=\max v_\alpha>0\)，以 \(T_0=\{\alpha:v_\alpha=w\}\) 记最高层。列 \(U_{\cdot\alpha}\otimes U_{\cdot\alpha}\) 正交归一。因此
\[
 P=\lim_{m\to\infty}(H/w)^m,\qquad
 P_{ij,kt}=\sum_{\alpha\in T_0}U_{i\alpha}U_{j\alpha}
                  \overline{U_{k\alpha}U_{t\alpha}}\ \ge0 .         \tag{PCH20}
\]
这次取幂只在已经得到的固定有限矩阵上。考察 \(T_0\) 与其非零相邻行的二部图，每个连通部分记作 \(T,I\)，令 \(n=|T|\)。下式给出其全部相位。
\[
 \boxed{\quad
 U_{i\alpha}=d_i s_\alpha\,g_i(\alpha)
 \quad(i\in I,\ \alpha\in T),\qquad
 s_\alpha\in\{-1,1\},\quad
 \sum_{i:g_i=g}d_i^2=1/n,\quad
 g_{\sigma i}=g_i^{-1} .
 \quad}                                                            \tag{PCH21}
\]
\(d_i>0\)，\(g_i\) 遍历一个 \(n\) 阶有限阿贝尔群 \(G\)，\(T\) 是它的全部角色，\(g(\alpha)\) 表示角色在 \(g\) 的值。若用单墙的 PCH16，可重选群标号使全部 \(s_\alpha=1\)。每个 \(T\) 至少有一个 \(\zeta\) 不动点。若把 \(v_\alpha>0\) 的全部原子及邻点作图，每个连通部分只有一份自己的最高层连通部分。最后这句中的最高值按该部分单独取。

**证明相位表。** 非负正交投影按非零连通部分是秩一。一个分量内若两点有正边相连的路径，取路径长次幂就给这两点的正矩阵元，故整个块严格正。对一个正不动向量和另一个实不动向量，取分量比的最大值，严格正性使所有比相等。于是 PCH20 的 Gram 行
\[
             (U_{i\alpha}U_{j\alpha})_{\alpha\in T_0}
\]
任意两条非零者，或正比，或正交。以 \(j=\sigma i\) 得到 \((|U_{i\alpha}|^2)\) 的非负行。两行只要重叠就正比，由列归一可知同一 \(T\) 上每行模恒为某个 \(d_i\)，并且该行在 \(T_0\setminus T\) 上全零。行、列的共轭置换都保持该部分。

写 \(h_i=(U_{i\alpha}/d_i)_{\alpha\in T}\)。所有 \(h_i h_j\) 逐项相乘后任意两条相等或正交，正比例常数只能为一。固定 \(j\) 知不同 \(h_i\) 正交。它们张满 \(n\) 维，因为原列正交。故恰有 \(n\) 个不同的 \(h_i\)，归一给每个同相位类的 \(d_i^2\) 总和为 \(1/n\)。记其集合 \(S\)。每个 \(S h_j\) 都是同一批 \(n\) 个向量，因为两批并在一起仍两两相等或正交。故 \(G=S/h_0\) 对任意 \(h_0\in S\) 都是逐项乘法群，\(S=h_0G\)。列坐标给出 \(G\) 的 \(n\) 个不同角色，彼此正交。其它角色如有则须与这组基正交，所以这就是全部角色。尤其包含平凡角色。

由 PCH3 前的共轭关系，\(\zeta\) 在这些角色上作取逆，有固定点。把各个不同相位作为行，除以 \(\sqrt n\) 得方酉阵。复共轭等于置换列 \(\zeta\)，也等于置换行 \(h\mapsto\bar h\)，故两置换迹相等。于是存在实相位行 \(s\)，以此行作 \(h_0\) 即得 PCH21。还得到 \(T\) 中的固定原子数等于 \(|G[2]|\)，其中 \(G[2]=\{g:g^2=1\}\)，因为相位行的固定数正是这个数。不能把每个固定相位类当作恰好一列。

为核最后的连通性断言，按全部 \(v_\alpha>0\) 的连通部分单独用 PCH20。若两行 \(i,j\) 共用任一有贡献的原子，则
\(H_{i\,\sigma i,j\,\sigma j}=\sum_\alpha v_\alpha |U_{i\alpha}U_{j\alpha}|^2>0\)。
若 \(i\) 属于最高层，则 \(P_{i\,\sigma i,i\,\sigma i}>0\)。用 \(P H=wP\) 和非负性得 \(P_{i\,\sigma i,j\,\sigma j}>0\)，使 \(j\) 属于同一最高层部分。沿路径归纳。较小正系数的原子可以参加这个连通部分，并没有被证明消失。不同有贡献部分的行集互斥，PCH17 在不同部分的有序对之间没有非零项，所以这里可以按部分单独取最高值。

**单墙的符号。** 取 \(Q_{ik}=\sum_j P_{ij,kj}\)，则 \(Q=\sum_{\alpha\in T_0} U_{\cdot\alpha} U_{\cdot\alpha}^*\) 逐项非负。\(NQ\) 仍逐项非负，其分解恰保留 \(T_0\) 上的项，且该处 \(a_\alpha=\sqrt w\)。所以
\(p_g=n^{-1}\sum_{\alpha\in T}s_\alpha g(\alpha)\ge0\) 对所有 \(g\in G\) 成立。正交性给 \(\sum p_g^2=1\)，\(\sum p_g=s_{\rm triv}=\pm1\)，故只有一个 \(p_g=1\)。反演给 \(s\) 本身是群中一条实相位。将它吸收到每个 \(g_i\) 后仍满足取逆规则，且
\[
          (NQ)_{ij,k}
           =n\sqrt w\, d_i d_j d_k\,\mathbf1_{\{g_i g_j=g_k\}}
                       \qquad(i,j,k\in I).                         \tag{PCH22}
\]
同号行按 \(\sqrt n d_i\) 合成单位列，原式的合成系数就是 \(\sqrt{w/n}\) 乘群乘法表。无须预设群、整数乘法系数或正单位。单墙上结合 PCH14，同一 \(C\) 至多出现一份这样的最高层。

## 7　没有反射固定列的分量

在每个完整 \(D\) 内，原子与原列的置换相似，故固定点数相同。记其为 \(F_D(\sigma)\)。PCH21 要求每个有贡献的部分至少有一个固定原子。因此 \(F_D(\sigma)=0\) 使所有 \(L_i,l_\alpha,b_\alpha(l)\) 在该 \(D\) 内为零，\(l>0\) 任意固定。这包括一个 \(D\) 含多对交换列的情形。

更一般，令 \(\Phi\) 为原格真实归一 Perron 墙核，按 [QD3–5](../physical-quadrant222/README.md) 逐纤维算子正。定义
\[
 R=\Phi_s^{1/2}M_c\Phi_{t_1}^{1/2},\quad
 \bar\gamma_l=\int\frac{\operatorname{Tr}((RR^*)^2)}{\|R\|_2^2}\,dc,
 \qquad
 \theta_0=\sum_{D:F_D(\sigma)=0}\sum_{i\in D}
                       \lim_*|\langle\xi_i,\Phi\rangle|^2 .
\]
则
\[
        \boxed{\quad\limsup_*\bar\gamma_l
        \le\limsup_*\int\|R\|_{\rm op}^2dc\le1-\theta_0.\quad}     \tag{PCH23}
\]
确实 \(\Phi\) 与 \(W=\sum_\alpha c_\alpha Z_\alpha\) 二范数差消失，其中 \(c_\alpha=\lim_*\langle Z_\alpha,\Phi\rangle\ge0,\ \sum c_\alpha^2=1\)。按 FC40 的平方根估计可把 \(R\) 换成 \(W_s^{1/2}M W_{t_1}^{1/2}\)，平方积分误差消失。具体地 \(\|(\sqrt\Phi-\sqrt W)^2\|_2\le\|\Phi-W\|_2\)，逐端替换后以 PCH2 及收缩估计平方积分。取块行 \(B_s=(\sqrt{c_\alpha}Z_{\alpha,s}^{1/2})_\alpha\)，\(B_s B_s^*=W_s\)，故新核与 \(B_s^* M B_{t_1}\) 算子范相同。非对角块平方积分消失。固定点数零的对角块由 PCH19–21 使算子范平方积分消失，余下对角块的二范数平方积分和趋于 \(1-\theta_0\)。这就给出 PCH23。它把 FC44 的扣量从恰好两列的交换组扩到全部无固定列的两基连通分量，允许粗组里同时存在其它列。


## 8　正横长也可去符号，每两只最高层原子都能用双臂读数检出

上面的四边迹只使用未插入的核。现在允许**一条边**有插入。对 PCH21 同一份 \(T\) 的任意 \(\alpha,\beta\)，有
\[
 \boxed{\quad
 \sup_{\|f\|_\infty\le1} Q_{\alpha\beta}(f,f)\ \ge\
 \begin{cases}
 a_\alpha^2/r_D & \text{单墙 PCH16 的最高层},\\
 w^2/r_D & \text{正横长 PCH18 的最高层}.
 \end{cases} \quad}                                                \tag{PCH24}
\]
此处取复 Hilbert 单位球，内积第一位共轭。改用实词，下端可除以四，按实虚分解及正型 Cauchy 即得。单墙词只读一侧私半墙和交线，正横长词可读本臂两端私墙及共同记录，均无须读取本臂的其它私边。两种最高层分别取，不要求原子集合相同。\(D\) 可在第 5 节开始取成一整个 ILC27 连通分量。对只含局部最高值的情形，先把非负矩阵限在有贡献的同一连通部分，沿用原 \(z,r_D\) 的界。

### 8.1　一次插入使整批标量密度相同

在 PCH18 第一个 \(M\) 上插入任意 \(0\le h(c,a,b')\le1\)，即用 \(M_h=hM\)，得到 \(0\le H_h\le H\) 逐项成立。保留原来的 \(z\)。同样的环展开仍然只留四只相同原子，权变成
\[
 v_\alpha(h)=\lim_*\int
  \frac{\operatorname{Tr}\big((Z_{\alpha,s}^{1/2}M_h Z_{\alpha,t_1}^{1/2})
                          R_\alpha^* R_\alpha R_\alpha^*\big)}{z(c)}\,dc .
                                                                    \tag{PCH25}
\]
这里要另核一次误差。测试边 \(P_s^{1/2}M_h Q_{t_1}^{1/2}\) 的二范数平方积分至多 \(\|P\|_2\|Q\|_2\)，由 PCH2 逐点支配开段核得。其余三条边连通全部四个顶点。若四角不全同或有误差角，至少一条未插入边的平方积分消失。余两条各付 \(\sqrt z\)，再以插入边和消失边作 Cauchy 即可。零分母处三条未插入边均零。

因 \(P\) 逐项非负，\(0\le P H_h P\le wP\) 逐项成立。在 \(T,I\) 上将 PCH21 代入，只要 \(g_i g_j\ne g_k g_t\)，右端为零。于是 \(v_\alpha(h)\) 在 \(T\) 上全部非平凡傅里叶系数为零，故是同一标量。把 PCH25 积分写作 \(\int h\,\eta_\alpha\)，\(\eta_\alpha\) 是每个原格上关于 \(dc\,da\,db'\) 的密度，可以带符号或复相位。对任意 \(\alpha,\beta\in T\) 有
\[
 \lim_*\|\eta_\alpha-\eta_\beta\|_1=0,\qquad
 \liminf_*\int\sqrt{|\eta_\alpha\eta_\beta|}\ge w .                \tag{PCH26}
\]
第一项可先选择两密度之差实部及虚部的正负集，再取极限。第二项用点态最小值和 \(\lim_*\int\eta_\alpha=w\)。

单墙使用同样的论证，只须在 PCH16 三因子迹中插入一只乘法算子 \(D_h\)，\(0\le h(s,a)\le1\)。异原子相邻的三个接点中，至少还有一个未被切断，故 PCH5 仍适用。\(0\le N_hQ\le NQ\) 和 PCH22 给相等的权。此时密度是 \(Z_{\alpha,s}^3\) 的对角密度除以 \(\sqrt{z_s}\)，按正谱展开定义，PCH26 的下端换成 \(a_\alpha\)。

### 8.2　从共同密度到两只不同原子的交叉正型

逐 \(c\) 取 \(R_\alpha\) 的奇异值 \(\rho_j\)、左右单位向量 \(x_j,y_j\)，记
\[
 u_j=Z_{\alpha,s}^{1/2}x_j,\qquad v_j=Z_{\alpha,t_1}^{1/2}y_j,\qquad
 \mathcal A_\alpha(a)^2=\sum_j\rho_j^2|u_j(a)|^2/z,\quad
 \mathcal B_\alpha(b')^2=\sum_j\rho_j^2|v_j(b')|^2/z .
\]
本节 \(\mathcal A_\alpha,\mathcal B_\alpha\) 为非负函数。奇异向量按固定可数基在各非零谱空间正交化，零处置零。PCH25 给
\[
 \eta_\alpha(c,a,b')
     =\frac{M_c(a,b')}{z}\sum_j\rho_j^3\overline{u_j(a)}v_j(b'),
 \qquad |\eta_\alpha|\le M_c\sqrt z\, \mathcal A_\alpha(a)\mathcal B_\alpha(b').      \tag{PCH27}
\]
因 \(\sum\rho_j^2\le z\)，最后一步逐点 Cauchy。单墙时取 \(Z_\alpha\) 的本征向量两侧共用，\(\rho_j\) 是其本征值，以对角积分 \(a=b'\) 取代 \(M\,da\,db'\)。此时密度恰为 \(\sqrt{z_s} \mathcal A_\alpha(a)^2\)，且 \(\sum\rho_j^2\le z_s\)。

对第二只原子按同一规则取 \(\lambda_k,\tilde x_k,\tilde y_k,\tilde u_k,\tilde v_k\)。在单臂取 Hilbert 词
\[
 F_{jk}(c,a,b')
 =\frac{\rho_j\lambda_k}{z}
      \frac{u_j(a)\overline{\tilde v_k(b')}}{\mathcal A_\alpha(a)\mathcal B_\beta(b')}.
\]
零分母取零。逐点 \(\sum_{jk}|F_{jk}|^2\le1\)。定义
\(C_{\alpha\beta}(c)=\int M_c(a,b') \mathcal A_\alpha(a)\mathcal B_\beta(b')\,da\,db'\)。
则
\[
 \begin{split}
 C_{\alpha\beta}
 &=\sum_{jk}\frac{\rho_j\lambda_k}{z}\,
    \langle x_j,Z_{\alpha,s}^{1/2} M_{F_{jk}} Z_{\beta,t_1}^{1/2}\tilde y_k\rangle,\\
 \lim_*\int C_{\alpha\beta}^2\,dc
 &\le\lim_*\int\sum_{jk}
     \|Z_{\alpha,s}^{1/2} M_{F_{jk}} Z_{\beta,t_1}^{1/2}\|_2^2dc
   =Q_{\alpha\beta}(\overline F,\overline F).
 \end{split}                                                        \tag{PCH28}
\]
第一行各项按定义展开为非负积分，系数平方和至多一。第二行最后的等式用 PCH2、ILC15 与 PCH4 的二范数替换。核 \(M_{F_{jk}}\,\cdot\, M_{F_{jk}}^*\) 给 \(F_{jk}(U_+)\overline{F_{jk}(U_-)}\)，故此处词带共轭。单墙时 \(M_{F_{jk}}\) 直接是私半墙上的乘法，平方和给同一壁上的期望。所有无限和可先截坐标再放回，测试内积逐点受一支配，原子替换误差统一。积分上端也保证 PCH27 展开的绝对可积性。

由 PCH26–27，先在 \((a,b')\) 后在 \(c\) 作 Cauchy 得
\[
 w\le\limsup_*\int\sqrt z\,\sqrt{C_{\alpha\beta} C_{\beta\alpha}}\,dc
 \le (\lim_*\int z)^{1/2}
 \left(\lim_*\int C_{\alpha\beta}^2\,dc\
       \lim_*\int C_{\beta\alpha}^2\,dc\right)^{1/4}.
\]
两方向的正型上确界相同，由复共轭换词即得。代入 \(\int z=r_D+o(1)\) 证 PCH24。单墙用 \(\int z_s=r_D\)。

### 8.3　去掉实符号，检出单位相位类

固定 \(T\)，把 \(\alpha\) 看成 \(G\) 的角色。记
\[
 m_g^\circ(f,f)= n\sum_{i:g_i=g} d_i^2 m_i(f,f),\qquad
 \widehat m_\delta=\frac1n\sum_g \delta(g)m_g^\circ(f,f).
\]
由 PCH3 及 PCH21，
\(Q_{\alpha,\alpha\delta}(f,f)=s_\alpha s_{\alpha\delta}\widehat m_\delta\ge0\)。
对每一只角色 \(\delta\)，PCH24 保证有词使右端非零。因此 \(s_\alpha s_{\alpha\delta}\) 不依赖 \(\alpha\)。令 \(s_0\) 表平凡角色处的符号，则 \(s_\alpha/s_0\) 是对偶群的实角色，必为某一 \(g_0\in G\) 的评价。吸收到群标号后只剩共同符号 \(s_0\)。

**共同符号为正。** 设相反。则平凡角色那只原子核在二范数下距 \(-K\) 消失，其中 \(K=\sum_{i\in I}d_i X_i\) 逐点非负。先将 \(K\) 换成其对称部分，保持逐点非负，只损消失的二范数。记该正原子代表为 \(Z\)，\(E=Z+K\)，\(\|E\|_2=o_*(1)\)。逐 \(c\) 对 \(Z_s^{1/2}M Z_{t_1}^{1/2}\) 取达到算子范数的右单位向量 \(y\)。置 \(v=Z_{t_1}^{1/2}y,\ x=Mv\)，用半臂词 \(h(a)\) 把 \(x\) 的相位消掉，所以 \(|x|=M_h v\)。由于 \(Z\) 算子正，\(K\) 逐点非负，
\[
 \begin{split}
 \|Z_s^{1/2}M Z_{t_1}^{1/2}\|_{\rm op}^2
 &=\langle x,Z_s x\rangle
 \le |\langle x,E_s x\rangle|+\langle |x|,K_s |x|\rangle\\
 &\le |\langle x,E_s x\rangle|+|\langle |x|,E_s |x|\rangle| .
 \end{split}                                                       \tag{PCH29}
\]
用 \(|E_s|\) 控制两型，逐项均至多
\(\||E_s|^{1/2}M_{h'} Z_{t_1}^{1/2}\|_2^2\)，其中 \(h'=1,h\)。各自的积分至多 \(\|E\|_2\|Z\|_2=o_*(1)\)，与 PCH19 矛盾。故正横长的 PCH21 也可取**全正号**。这个论证中 \(h\) 允许依赖 \(c\) 及第一臂左端私墙。

重选群标号后，所有 \(\widehat m_\delta\) 非负且其上确界不小于 PCH24 的相应下端。对每个 \(g\ne1\)，取使 \(\Re\delta(g)\le0\) 的角色（从任意分开 \(g,1\) 的角色取幂），逆变换给
\[
 \Re(m_1^\circ(f,f)-m_g^\circ(f,f))
    =\sum_\delta (1-\Re\delta(g))\widehat m_\delta
     \ge \widehat m_{\delta_0}
                  \qquad(\Re\delta_0(g)\le0).                     \tag{PCH30}
\]
因此单位类与每个非单位类的**加权列律**在某只完整双臂内积上可分。以 \(n d_i^2\) 在类内加权，两律的 TV 星下限至少为 PCH24 相应下端的一半，直接使用内积的实部即可。由 PCH3，这种见证的自配对不能只在每个 \(D\) 上给常数。没有由此推出单列对单列在任意两类间可分。

## 9　普通圆单墙上可查的量

把前面证明 \(L_i=0\) 的任意批列记为 \(J\)。例如第 3 节第一项应用的两头与整臂测试能在闭半圈组内分列，就可把整个 \(C\) 放入 \(J\)。设 \(p_l(s,a,b)\) 为任一固定物理横长 \(l>0\) 的未标记普通圆的归一单墙密度，
\[
 I_l=\log\frac{p_l(a,b\mid s)}{p_l(a\mid s)p_l(b\mid s)},\qquad
 Z_l^x=\operatorname{Tr}S_l .
\]
任意固定实 \(M\) 和任意预定有限非空热长表 \(\mathcal L\) 满足
\[
 \lim_* q_i(\min_{l\in\mathcal L} I_l\le M)=0 \quad(i\in J),\qquad
 \liminf_* P_h(\min_{l\in\mathcal L}I_l>M)\ge
         |J|/\limsup_* Z_h^x\quad(h>0\text{ 固定}).                 \tag{PCH31}
\]
这里 \(P_h\) 是另一只固定普通圆的概率，所有单墙函数在同一史、同一格上预制。确实取乘积密度的平方根 \(\phi_l=\sqrt{p_l(s)p_l(a\mid s)p_l(b\mid s)}\)。由 PCH4，\(\langle \xi_i,\phi_l\rangle\to0\)。按 Bessel，
\(\sum_i |S_{l/2}\xi_i|^2\le Z_l^x p_l\)，每一项开根与 \(\xi_i\) 的二范数差消失。若横长是奇数步，这里取实对称正传递的谱平方根，只用二范数和 Bessel。故在 \(I_l\le M\) 的集合上，\(\xi_i^2\) 的积分至多
\(e^{M/2}\sqrt{Z_l^x}\langle\xi_i,\phi_l\rangle+o_*(1)\)。开段内墙边缘可换成 \(\xi_i^2\)，有限并给第一条。再在 \(h\) 上用同一 Bessel 界给第二条。这里的私区是**两条完整时间半臂**，与 [NDL9](../physical-needle253/README.md) 使用的两道窄缝不同。


## 10　哪些非最高层原子也有正交叉型

在单墙或正横长的同一有贡献的连通部分，取 \(\alpha\) 为任一有贡献的原子，\(\beta\) 为任一最高层原子，\(0\) 为 PCH21 去符号后的平凡角色。由第 6 节，\(\alpha\) 的所有非零行都在 \(I\)。记
\(C_\alpha=\max_{i\in I}|U_{i\alpha}|/d_i\)。
则有
\[
 \boxed{\quad\sup_{\|f\|_\infty\le1}Q_{\alpha\beta}(f,f)
 \ge
 \begin{cases}
 a_\alpha^2/(r_D C_\alpha^3) &\text{单墙},\\
 v_\alpha^2/(r_D C_\alpha^4)&\text{正横长}.
 \end{cases}\quad}                                                \tag{PCH32}
\]
证明用原列组合 \(A_\alpha\) 代替第 8 节的正代表 \(Z_\alpha\)，在密度式中直接替换三或四个角，不对 \(A_\alpha\) 开算子根。原列非负给 \(|A_\alpha|\le C_\alpha A_0\) 逐项成立。故换过后的密度绝对值受平凡角色密度乘 \(C_\alpha^3\) 或 \(C_\alpha^4\) 支配。换角的一范数损失趋零，单墙用 PCH16 的误差界，正横长用 PCH25 的插入边界，先取密度之差的实虚正负集作插入即可。PCH26 第一项把平凡角色密度换成 \(\beta\) 的密度。因此 PCH26 第二项的下端可分别用 \(a_\alpha/C_\alpha^{3/2}\)、\(v_\alpha/C_\alpha^2\)。具体地，若 \(0\le x\le H y\) 则 \(\sqrt{xy}\ge x/\sqrt H\)，有一范数误差时先把 \(x\) 截为 \(\min(x,Hy)\)。再用 PCH28。

所以按[共同半臂图 CMP](../physical-compass255/README.md) 的读法，同一有贡献的连通部分中，全部有贡献的原子都落在一个图分量内，且每只最高层原子与其中每只原子有边。只用一堵墙或任意一只选定正横长的两端记录来作证。各边可用不同词，未要求同一词使所有边同时为正。

**原 \(SU(2)\) 中心。** 用 FC22、ILC28–29 的时间中心置换 \(\tau\)，\(U_{\tau i,\alpha}=\epsilon_\alpha U_{i\alpha}\)，\(\epsilon_\alpha=\pm1\)。因此每个 \(I\) 和 \(d_i\) 保持。代入去符号后的 PCH21，在 \(T\) 的全部角色上作比较，得一只与 \(i\) 无关的 \(t\in G[2]\) 使
\[
         g_{\tau i}=t g_i,\qquad \epsilon_\alpha=\alpha(t).
                                                                    \tag{PCH32a}
\]
特别若该部分出现一个中心固定原列，则整份 \(T\) 的中心号均为正。对同一张 PCH17 表的各个有贡献部分，ILC29 还给出
\[
 \sum_T |G_T[2]|\le F_D(\sigma),\qquad
 \sum_T \#\{\alpha\in T:\alpha^2=1,\ \alpha(t_T)=-1\}
        \le (F_D(\sigma)-F_D(\sigma\tau))/2 .
\]
这两式不可跨不同横长相加，原子可以重复出现。

## 11　局部正传递反查，固定列可以是唯一失去单墙质量的列

下面的二维有限模型同时保留整步平移、两轴正传递、逐面严格正、全部真时间镜面和局部条件桥。每个固定正**横**热长归首迹趋三，反射交换两列，**这两列的单墙固定秩质量都不消失，唯一固定列反而完全分散**。三列有相同的闭半圈律，一切双臂单位球内积不能辨向。另一轴的普通归首热迹发散，所以这只是对若干步骤的反查。

令 \(p\equiv3\bmod4\) 为趋于无穷的奇素数，\(H\subset\mathbb F_p^\times\) 为平方子群，\(m=|H|=(p-1)/2\)。时间周长 \(N=4k\) 步，横周 \(L\) 步，取 \(\epsilon=k^{-4}\) 和 \(k\ge2\)，每个固定正横长 \(L\asymp k\)。时间边记 \(z\in\mathbb F_p\)，反向取负。横边记 \((a,b)\in H\times\mathbb F_p\)，反向取 \((a^{-1},-a^{-1}b)\)。所有底独立均匀。每个小面从左墙 \(z\) 到右墙 \(z'\)，下上两条横边分别为 \((a,b),(a',b')\)，面权为
\[
        \epsilon+(1-\epsilon)pm\,
          1_{\{a=a',\ z'=a z+b'-b\}} .                          \tag{PCH33}
\]
严格正、对两轴站点反射不变，指定完整切片后两臂独立同律。以下直接验两轴传递谱。

沿 \(x\) 写 \(P=\sum_{t=0}^{N-1} z_t\)，三个轨道为 \(0,H,-H\)。取墙律的条件期望投影 \(P_{\rm orb}\) 到轨道号，常数投影为 \(\Pi\)。一步横传递恰为
\[
 S=(1-\epsilon)^N m P_{\rm orb}
               +(1-(1-\epsilon)^N)\Pi .                          \tag{PCH34}
\]
展开面权，少一个约束就成为若干开链。给两张墙后从每链一端依次求和，每条有约束的边恰给一。约束全在时，给 \(a\) 后初始 \(b\) 任意，其余唯一，且须 \(P'=aP\)。所得核为 \(p\#\{a\in H:P'=aP\}\)，正是 \(m P_{\rm orb}\)。故前簇是三根不交归一轨道指示，最高根对应常数，另两根均为 \(m(1-\epsilon)^N\)。归首后每个固定正横热长迹趋三。全约束开段对同轨道两端的原积分质量为 \((m(1-\epsilon)^N)^L\)，总质量至多 \(\|S\|^L\)，比值趋一，以下在全约束下算即可。

沿时间给一整行 \((a_x,b_x)\)，令 \(A=\prod_x a_x\)。若一层 \(L\) 个约束都在，新旧 \(a\) 行须相等。依次解
\(z_{x+1}=a_x z_x+b_x'-b_x\)。\(A\ne1\) 时初值唯一。\(A=1\) 时需 \(B'=B\)，
\(B=\sum_x b_x\prod_{y>x}a_y\)，初值可任取。对 \((a',b')\) 的均匀底，所得传递是条件期望投影 \(P_{\rm all}\)，保留整行 \(a\)，且恰在 \(A=1\) 时还保留 \(B\)。秩
\(m^L+(p-1)m^{L-1}=3m^L\)。只留真子集 \(J\) 上的约束时，开链积分给条件期望投影到 \(a|_J\)。实际一步 \(T\) 为这些投影的概率混合，正半定、首值一，并有
\[
                \operatorname{Tr} T^N\ge 3m^L(1-\epsilon)^{NL}.
                                                                     \tag{PCH35}
\]
可在 \(P_{\rm all}\) 的像上用最小商界。故固定正形状的时间归首热迹已无统一上端。

**测量与两份基。** 在全约束开段，先均匀取给定轨道的左墙，每横步独立均匀取一只 \(a\) 与整排 \(b_t\)，用 PCH33 更新。任何未读全圈时间边的固定位置集合，左墙上已读的 \(z_t\) 仍独立均匀，更新按各位置只用该处 \(z_t\) 和公共横边。因此全部真子带联合记录同律，甚至可给所有横边。两臂有向和按反射对齐后为 \(u,v\)，则 \(P=u-v\)。给共同镜面行和两只起始和，内部边按两臂各自独立补齐。用计数底正交坐标，三列的非零部分为
\[
 X_0=I/\sqrt p,\qquad X_\pm(u,v)=1_{\{u-v\in\pm H\}}/\sqrt{pm}.
\]
把和的字母等距提回各自均匀纤维，不改变奇异值。于是 \(L_0=0,\ L_\pm=1/2\) 在极限成立，后两项逐格为 \(m/p\)，由行列和给算子范。反射换 \(+,-\)，半周平移保号。

写 \(D(u,v)=\chi(u-v)\)，\(\chi\) 为二次角色，零处取零。\(J_p\) 为全一矩阵。\(D^\top=-D,\ DD^\top=pI-J_p\)。后式在不同行用 \((u-x)/(v-x)\) 随 \(x\ne v\) 遍历除一以外的全部数。三只正原子核可直接取
\[
 Z_0=J_p/p,\qquad
 Z_\pm=(I-J_p/p\pm {\rm i}D/\sqrt p)/(2\sqrt m).
\]
它们是一只秩一投影与两只秩 \(m\) 投影各自作二范归一。由正交性与锥自对偶，已经穷尽三维正锥。两份基的酉阵极限按 \(0,+,-\) 为
\[
 U\longrightarrow
 \begin{pmatrix}
 0&1/\sqrt2&1/\sqrt2\\
 1/\sqrt2&{\rm i}/2&-{\rm i}/2\\
 1/\sqrt2&-{\rm i}/2&{\rm i}/2
 \end{pmatrix}.                                                     \tag{PCH36}
\]
整个 \(D_0\) 连通，只有 \(Z_0\) 对单墙乘法有贡献，最高层群阶一。其相位类是两条互换列的合并。若误把固定相位类直接算作一条固定原列，会与此表冲突。

在全约束开段，给共同记录后，两臂的有向和都按同一仿射变换推进，斜率属于 \(H\)。任意 Hilbert 单位球词可先给起始 \(u,v\) 和共同记录，在各臂取条件均值。因此 \(+,-\) 列的内积差至多
\(\|D\|_{\rm op}/m=\sqrt p/m\)，用两臂向量表的二范数均至多 \(\sqrt p\) 即得。联合读 \(u-v\) 却能完全辨向。固定列上取非平凡加法角色作臂词，其自配值为一，另两列趋零。最后一步也可直接用 \(D\) 的范数和 \(J_p-I\) 的分解。这里有非零的自配差，所以这张表不违反 PCH9。模型采用有限字母、各向异性，且 PCH35 表明其时间热迹不符合原史的紧性要求。


## 12　有限检查、适用界与仍缺的一步

**两张代数对照。** 脚本的正向例取 \(n=1,\ldots,5\) 个循环移位矩阵除以 \(\sqrt n\)，分别张量
\(I_q/\sqrt q,\ (J_q-I_q)/\sqrt{q(q-1)}\)，\(q=3,4,6\)。这是对循环字母作共同平移、另一字母作共同均匀置换所得两点轨道的归一指示。原子是循环角色投影，分别张量 \(J_q/q\) 或 \((I_q-J_q/q)/\sqrt{q-1}\)。三次迹给两层系数 \(1/\sqrt{2n},\ 1/\sqrt{2n(q-1)}\)，最高层每个相位都合并两条不同行。再以一次非平凡置换作半核，直接展开四边迹及 PCH27–28 的交叉词。

反向例将四点傅里叶矩阵各列乘 \(1,1,-1,1\)。仍有两基的反射关系，PCH20 的四次投影逐项非负，但相同系数的三次表出现负数。因而第 8 节消除正横长符号时，用到原格的插入边及两基共同的正型。仅凭四阶投影本身不够。

项目根运行

~~~bash
python3 -IB math_tools/handoffs/2026-12-15/physical-pinch255/check.py --lean
~~~

脚本以单线程 BLAS 运行。原面枚举从整数权开始，取 \(\epsilon=1/3\) 核对两向有限传递恒等式。单臂事件和正型误差用有理数，奇异值、傅里叶矩阵及有限积分的数值对照用双精度。Lean 4.32.0 只读现有 Mathlib 缓存，逐名核验公理且警告作错。它覆盖标量不等式、相位陪集、非负质量的唯一性等有限步骤。原场算子、可测选择、热迹和极限论证由正文给出。

| 位置 | 通过的确定性检查 |
|---|---|
| PCH4–15 | 105 张半墙，300 组单臂事件，675 组中心化正型，270 组单臂亲和度 |
| PCH16–30、32a | 15 份两层表及其二阶中心平移，共 46,992 个四边迹矩阵元，1 份符号反查，116 组混合奇异向量词 |
| PCH33–36 | 1,871 次仿射置换，9,772 个横向传递矩阵元，201,852 个时间传递矩阵元 |
| Audit.lean | 28 条有限引理，只使用 propext、Classical.choice、Quot.sound 范围内的公理 |

PCH9 没有把一般高秩联合函数降成单位球内积。也未证明实际 Wilson 的 \(L_i\) 有正下端。所有 \(L_i\) 与 \(b_\alpha(l)\) 同时消失时，PCH21 可以为空。PCH33–36 说明仅靠局部正性不能去掉这个问题中的所有反射奇方向。

* 紧致 \(U(1)\) 的通量及三色 Maxwell 的无质量对照还须单独核实。方盒 \(x=Y\) 的纵模 \(YE=2\pi\)，固定 \(Y\) 后令 \(x\to\infty\) 得零，限序不同。
* 四维共形窗口（如伴随 Banks–Zaks、热边界 \(\mathcal N=4\)）若保留相应正核和谱假设，也受这里的条件约束。没有给出排除这些窗口的物理输入。
* 固定临界厚度 \(Z_c=1/T_c\) 的三维 Ising 解禁闭几何不随四轴同升。在本稿的升层单位中该厚度趋零。

本稿无生产格样本，未给出正峰矛盾、各相质量隙或对整圈隐号的排除。

