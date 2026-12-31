# 短窗与整圈不等时，原热谱必须付出的三项代价

沿 [第 271 轮 LNR](../physical-lantern271/README.md) 的同一原史、提取和横首参考 \(i\)。先取全部正热列，亦即 [LNC9–11](../physical-lantern271/Capacity.md) 中的 \(F=I\)，§8 另给首部版本。若 \(J<P_4^0\)，则有以下三个必要条件。

* 在同一只通过 \(P_4^0\) 的热理想内，**每个固定整数动量**都携带无穷多条正热列，见 LSP8。
* 对每个短于半圈的正长窗，窗投影可见的跃迁中，能量和与动量差绝对值之比的全局下确界，在任意高动量差处仍可逼近，见 LSP10。
* 用原热核对角线的平方根作输入，单位置限制型的正预解向量在**原热能量**上必须满足 LSP29 的尾下界。即使把原生成元除以一个对数，该向量仍不在其算子域，见 LSP30。

## 1　两套谱表和接近整圈的差额

采用四维各向同性基本表示 \(SU(2)\) Wilson 普通圆，真时间键全积，保留 Gauss 全迹的各扇区、动量和重数。使用 LNR §1 的有界全尾 S1、正峰及横首列 BU28。旁向 \(8,32\) 始终完整，两活动边为 \(4,T\)。每批原格函数、有限位置、正空程和整步先定，按同一相的共同保尾星限读热列，再增加菜单、加密、缩宽。下文所有改变 \(T\)、增加谱截断及趋零位移的极限均在这个次序之后。

除 §3 外取 \(T=4\)，按同一实际步列同向换轴识别两份空间。写
\[
 \begin{gathered}
 B_s=e^{-sH},\quad K=\operatorname{Tr}B_4,\quad
 \varphi(M)=K^{-1}\operatorname{Tr}(M B_4),\quad P=P_4^0,\\
 L_h=L_{[0,h]},\qquad L_{h,t}=X_t L_h X_t^*,\qquad
 H\phi_r=E_r\phi_r,\quad X_t\phi_r=e^{i\omega_{p_r} t}\phi_r,\quad
 \omega_n=\pi n/2,\quad p_r\in\mathbb Z .
 \end{gathered}                                                     \tag{LSP1}
\]
\(X\) 是切向平移，按各自读法沿时间或横向。热基按理想及 \(P\) 同时分，\(E_r\ge0\)。每个正时热迹有限。按 [LNR6–8](../physical-lantern271/README.md) 和 [LNC4、9–10](../physical-lantern271/Capacity.md)，取
\[
 \begin{gathered}
 \mathcal A=\operatorname{Dom}\sqrt H\cap P\mathcal H,\qquad
 C=\mathcal V(0),\qquad C_s=\mathcal V(0,s),\quad 0<s<4,\\
 C_s\subset C\subset\mathcal A,\qquad
 \overline{C_s}^{\,2}=\overline C^{\,2}=P\mathcal H,\qquad
 S(h)=e^{-hH[C]}P,\quad S_s(h)=e^{-hH[C_s]}P .
 \end{gathered}                                                     \tag{LSP2}
\]
两位置的域用同宽交域的并取型闭包。这里只需要它包含每个正宽的交域。两热步在正交补上置零，\(S_s(h)\le S(h)\le B_h\) 按核序成立，由有限网删约束再过极限。\(P\) 约化原热步。压到 \(P\) 上的原型仍记为原型。限制型与原型在相应小域上取值相同。

用 \(g_j,\lambda_j\) 表示 \(H[C]\) 在 \(P\mathcal H\) 上的完整正交单位本征表。确实 \(\mathcal A\) 的型球在二范中相对紧，型闭子空间继承此性，最小最大值还给出每个正时的限制热迹有限。\(g_j\) 不要求是平移本征列。置
\[
 d(h)=\varphi(P-L_h),\quad d(0)=0,\qquad
 b(h)=d(4)-d(h)=\varphi(L_h-J).
\]
通过 LNC5 第一式换轴，再在普通时间的限制热步和原热步之间插入两套基，有
\[
 \begin{split}
 K b(h)
   &=\operatorname{Tr}\big(S(h)B_{4-h}\big)-\operatorname{Tr}S(4)\\
   &=\sum_{j,r} e^{-h\lambda_j-(4-h)E_r}
                 |\langle g_j,\phi_r\rangle|^2-\sum_j e^{-4\lambda_j},\\
 K b''(h)
   &=\sum_{j,r}(\lambda_j-E_r)^2 e^{-h\lambda_j-(4-h)E_r}
                 |\langle g_j,\phi_r\rangle|^2,\qquad 0<h<4 .
 \end{split}                                                       \tag{LSP3}
\]
此处同时用 \(L_4=J\) 及 LNC5 在满长的迹式。\(P^\perp\) 内的原列自动无贡献。两个正余量的热尾使级数在 \(0<\Re h<4\) 内紧集上可逐项求导。\(b\) 在两端连续，由零时强连续和另一端正热尾得到。

以下均假定 \(J<P\)。于是 \(d(4)>0\)，LNC11 给 \(C\subsetneq\mathcal A\)。若每条 \(g_j\) 都属于 \(\operatorname{Dom}H\)，则对 \(v\in C\) 有
\(\langle Hg_j,v\rangle=\lambda_j\langle g_j,v\rangle\)。两边的代表向量都在 \(P\mathcal H\)，故按二范稠密性有 \(Hg_j=\lambda_jg_j\)。这套基完备，有限线性组合在 \(\mathcal A\) 中型稠密，矛盾。因此至少一条 \(g_j\) 的原能量二阶矩无限。LSP3 对此列取有限部分再扩表，给 \(b''(h)>0\) 及 \(b''(4^-)=+\infty\)。

另有 \(K b(4-\epsilon)=\operatorname{Tr}((B_\epsilon-S(\epsilon))S(4-\epsilon))\)。在差算子两侧各留固定长一的 \(S\)，余段取 \(S(2-\epsilon)\)。由 LNC12，\(b(4-\epsilon)=o(\epsilon)\)，故 \(b'(4^-)=0\)。由凸性及端点积分，
\[
 \begin{gathered}
 d'(h)=-b'(h)>0,\qquad
 b(h)=\int_h^4(\ell-h)b''(\ell)\,d\ell\quad(0<h<4),\\
 b(4-\epsilon)=o(\epsilon),\qquad
 \lim_{\epsilon\downarrow0}\epsilon^{-2}b(4-\epsilon)=+\infty .
 \end{gathered}                                                     \tag{LSP4}
\]
最后一式只用 \(b''\) 在充分靠右处高于任意固定常数。与之相对，短窗端有 LNC11 的 \(d(h)/h\to+\infty\)。

## 2　长于半圈的窗给出所有固定动量

在本节固定 \(2<h<4\)。记 \(W_t=L_{h,t}-J\)，它们是一族对易的支集投影。[LNC8](../physical-lantern271/Capacity.md) 先按全部端点细分，再用幂等性消掉重复段，故一批窗的并若为一段或满圈，全部 \(L\) 的积即并窗的 \(L\)。长于半圈时任意两窗都相交，有限非空批总满足这个条件，减去 \(J\) 后积等于原积减 \(J\)。

对任意 \(k\ge1\) 和圆上的 \(t_1,\dots,t_k\)，允许重复，有
\[
 \varphi\left(\prod_{i=1}^k W_{t_i}\right)=
 \int_h^4 b''(\ell)\int_0^4
       \prod_{i=1}^k 1_{\{t_i\in[a,a+\ell-h]\}}\,da\,d\ell .
                                                                    \tag{LSP5}
\]
确实，起点所需最短包弧长为 \(r\)。若 \(r<4-h\)，则 \(r<2\)，包含全部起点的这只最短弧唯一。可从起点间最长的空隙切开，重合起点先合并。并窗长 \(h+r\)，长度 \(\ell-h<2\) 的滑动弧可包住全部起点的左端集合长度为 \((\ell-h-r)_+\)。LSP4 即给等式。若 \(r\ge4-h\)，并窗为整圈，内积分也为零。此论证包含相接端点。

在乘子代数中作强积分，置
\[
 M_n=\tfrac14\int_0^4 e^{-i\omega_n t}W_t\,dt,\qquad A_h=M_0 .
                                                                    \tag{LSP6}
\]
平移强连续保证积分存在。\(0\le A_h\le I\)，且 \(A_h\) 平移不变。任取有限个 \(M_n\) 及其伴随组成的无常数项多项式，按 LSP5 与 Fubini，其热均值等于把 \(W_t\) 换成 \(1_{\{t\in[a,a+\ell-h]\}}\) 后按 \(b''(\ell)\,d\ell\,da\) 积分。该测度有限，质量为 \(4d'(h)\)。对于替换后的标量，\(A_h\) 的值为 \((\ell-h)/4\)，非零频率的积分模为 \(|\sin(\pi n A_h)|/(\pi |n|)\)。从而
\[
 \begin{split}
 \varphi(f(A_h))&=4\int_h^4 f((\ell-h)/4)b''(\ell)\,d\ell
                        \quad(f\in C[0,1],\ f(0)=0),\\
 M_n^*M_n&=\frac{\sin^2(\pi n A_h)}{\pi^2 n^2}\qquad(n\ne0).
 \end{split}                                                       \tag{LSP7}
\]
第一式用无常数项多项式一致逼近。第二式对两边差的平方同样逼近，热均值为零，用 \(B_4\) 单射所得的忠实性。第一式确定 \(A_h\) 在 \((0,1]\) 上的全部谱分布。它非零且无原子，零点另可有质量。特别 \(4d'(h)\le1\)。

选一只热理想 \(\mathcal H_j\) 使 \(\Pi_j1_{\{A_h>0\}}\ne0\)。由 \(W_t\le P-J\) 知它通过 \(P\)。按 [LZG3](../physical-lozenge265/README.md)，其中的首列 \(\xi_j\) 严格正且平移不动。任意正值点的 \(A_h\) 谱投影因热迹为零而为零，所以在 \(\xi_j\) 上的分布于正值部分也无原子，且有正质量。对每个 \(n\ne0\)，LSP7 只删去有限个正值点。对 \(n=0\) 用 \(M_0=A_h\)。因此
\[
 \boxed{\quad
   \dim\operatorname{span}\{ f(A_h)M_n\xi_j:\ f\text{ 有界 Borel}\}
         =\infty,\qquad X_t M_n X_t^*=e^{i\omega_n t}M_n
         \quad(n\in\mathbb Z).\quad}                               \tag{LSP8}
\]
第一式可把有质量的无原子部分分成任意多块，取各块指标函数。第二式由换元。所有这些向量在同一只 \(\mathcal H_j\) 中，且落在 \(P-J\) 上。热步、理想和平移同时分解，每只固定能窗只有有限秩，故这只理想的每个整数动量都有向无穷增高的原热能量。这里没有要求 \(P-J\) 也约化热步，不能把所构造的向量逐个当作原热本征列。[最长空窗的论证](Gaps.md) 另用分离多窗的联合迹处理每只出现差额的理想。

## 3　短于半圈的窗必须看见线性能量的跃迁

现在固定任意 \(0<h<2\)，写 \(L=L_h\)，在 LSP1 的原表上置
\[
 m_n=\inf\{E_r+E_k:\ p_k-p_r=n,\ \langle\phi_r,L\phi_k\rangle\ne0\},
 \qquad \inf\varnothing=+\infty .
                                                                    \tag{LSP9}
\]
自伴性给 \(m_{-n}=m_n\)。当 \(0<t<h\) 时 \(L L_{h,t}=L_{h+t}\)，故
\(\varphi(L)-\varphi(L L_{h,t})=d(h+t)-d(h)>0\)。至少一个非零频率可见。实际有
\[
 \boxed{\quad
   \liminf_{|n|\to\infty}\frac{m_n}{|\omega_n|}
      =\inf_{n\ne0}\frac{m_n}{|\omega_n|}<\infty .
 \quad}                                                           \tag{LSP10}
\]
此式不保证下确界严格正，也不要求实现各高频的理想相同。

**改变横周长。** 对每个固定 \(s>0\) 取 \(T=2s\)。横读仍在 \(\mathcal H_4\) 上，普通时间读改在 \(\mathcal H_T\) 上，记该空间的空热步为 \(T_v\)，横平移为 \(Y_x\)，单位置限制热步为 \(S^{(T)}(h)\)。缩写 \(D=S^{(T)}(h)\)。在 \(h<t<4-h\) 有
\[
 \begin{split}
 F_s(t)&=\frac{\operatorname{Tr}(L B_s L_{h,t}B_s)}{Z^x_{2s}}\\
       &=\frac{\operatorname{Tr}(D\,T_{t-h}\,Y_sD Y_s^* T_{4-t-h})}{K_T}.
 \end{split}                                                       \tag{LSP11}
\]
两窗置于横距 \(s\) 的两位置，先留正横隙和正时间隙。如 [LPT12–13](../physical-lantern271/Point.md) 和 LNC5，在每窗内先实现有限网点的行簇，普通时间端加密后各得一只同宽限制热步，缩宽后按型域上升得各自的 \(D\)。横端两隙可截热尾，得两只 \(L\)。每次可把所需 \(T\) 与辅助周长同时加入有限菜单，故横核与 \(T\) 无关。取 \(s\to\infty\) 只需逐个固定 \(s\) 完成此式，取正整数序列亦足够。

右式对 \(h<\Re z<4-h\) 全纯且
\[
                         |F_s(z)|\le1 .                           \tag{LSP12}
\]
在 \(T_v,Y_s\) 的共同热基展开，\(D\) 自伴，故各项是矩阵元模平方乘两个热权和一个平移相位。取绝对值去掉虚热程及平移相位，得到实部处把 \(Y_s\) 换成恒等的正和。由 \(0\le D\le T_h\) 的核序和正空程，分子至多 \(K_T\)。内紧集上由两份正热尾保证逐项解析。这一步给出的上端对全部 \(s\) 相同。

**沿纯虚方向放大。** 若 LSP10 左侧严格大于右侧，在两者之间取 \(\sigma>0\)，再取 \(\sigma'>\sigma\) 严格低于左侧。横读的级数为
\[
 \frac1{Z^x_{2s}}\sum_{r,k}|L_{rk}|^2 e^{-s(E_r+E_k)}
                         e^{i\omega_{p_k-p_r}z} .                 \tag{LSP13}
\]
当 \(|\Im z|\le\sigma s\)，充分高频率的每个非零项去掉矩阵元后至多
\(e^{-(1-\sigma/\sigma')s(E_r+E_k)}\)，因为这些频率有 \(m_n\ge\sigma'|\omega_n|\)。其和在 \(s\ge1\) 一致有界。有限个剩余频率的各系数由正热尾收敛。换用略大于 \(\sigma\) 而仍小于 \(\sigma'\) 的常数，得到覆盖所用闭带的解析性。故在 \(z=t+i\sigma s\)、\(t\) 取 \((h,4-h)\) 的固定正长闭内段时，LSP13 与 LSP12 的解析延拓相同。

扣除一致有界的高频和，剩余三角多项式在该内段上一致有界。频率集合固定，取此内段的 Gram 矩阵，其最小特征值严格正，故每个系数一致有界。按下确界定义选一对可见跃迁满足 \(E_r+E_k<\sigma|\omega_n|\)，交换两指标使 \(n<0\)。这一频率的所有系数贡献同号，所选一项已达
\[
 \frac{|L_{rk}|^2}{Z^x_{2s}}\exp\{s(\sigma|\omega_n|-E_r-E_k)\}.
                                                                    \tag{LSP14}
\]
\(Z^x_{2s}\le Z^x_2\) 对 \(s\ge1\) 成立，矛盾。这给出 LSP10。证明只对普通时间读数用了全纯延拓，对横读数只在假设频率有严格分隔后才作复位移。

## 4　短框的两次对径估计

回到 \(T=4\)。固定 \(h_0=1/1024\)，也可换成任一更小正数。对 \(0<h\le h_0\)，在 LSP1 的同一套原热列上，存在与 \(h\) 无关的 \(c,C_0>0\) 使
\[
 \boxed{\quad
 \sum_{|p_r-p_k|\ge N} e^{-2(E_r+E_k)}
       |\langle\phi_r,D\phi_k\rangle|^2\le C_0 e^{-cN},
 \qquad D=L_h\ \text{或}\ S(h),\quad N\ge0 .
 \quad}                                                           \tag{LSP15}
\]
下面说明 [MJF7–9](../physical-marquetry270/Frame.md) 的方盒证明在这里所用的范围。必须保留两种读法，\(S(h)\) 作用的基也取原热列，通常它在这套基上不对角。

**先固定一只实格框。** 取两活动跨度各小于 \(4/256\) 的严格内置小框，在里面读 \([0,1]\) 值的原场函数，旁轴完整。对要沿其传递的法向取镜像平均，使开核自伴。记法宽为 \(\alpha\)，切向跨度为 \(\beta\)，法向开核的归首压缩为 \(D_*\)。框内可带完整真实键。把两份同一框沿法向相隔半周，切向相隔 \(w\)。实际半周取邻近整步，两条补程可相差一步。过星限后，按两条正空程分别截原热尾，归首分子是
\[
 M(w)=\operatorname{Tr}\big(D_* B_{2-\alpha}
                   X_w D_* X_w^* B_{2-\alpha}\big),\qquad
 \widehat M(n)=
 \sum_{p_k-p_r=n}e^{-(2-\alpha)(E_r+E_k)}|(D_*)_{rk}|^2 .
                                                                    \tag{LSP16}
\]
强平移识别用 [RFL36](../physical-glide264/README.md)，任意相容整步近似给同一物理位移。两端热权及开核范数上端保证各频率非负且总和有界。

**方盒整步只改补程。** 为证 \(M(w)\) 在零附近的统一解析界，只需 \(|w|\le4/128\) 的实值。先按共同四体积扣除，保持每一只原场函数、参数、相对格点和两旁轴不动。若原边长的格数 \(m\) 不在 \(16\mathbb N\)，取 \(m'\in16\mathbb N\) 且 \(|m'-m|\le16\)。两只框的切向投影在这个位移区间总能放在一条统一短弧内。先按切向读，把外侧正长的空补程增减 \(m'-m\) 步。此时法向整圈仍为 \(m\)，包住两只读数的切向开核逐格相同，核序上端是同宽空核。再按法向读，把两条补程分别改到使总格数为 \(m'\)、两锚点相隔 \(m'/2\) 步。第二次比较的切向整圈始终为 \(m'\)，两只法向开核各自不变。若起初两向的原格数不同而物理长度同趋四，按各自差 \(o(k)\) 步做这两次改动，\(k\) 表单位长度格数。

每次比较的误差都趋零，且与小框函数无关。具体地，正长补程 \(v\) 及其改动后长度在固定正紧段内，同一空间的空热步取共体积扣除，谱写成 \(e^{v\mu_r}\)。在稍外扩的正长两端有统一热迹上端，从而 \(\sum_r|\mu_r|e^{v\mu_r}\) 一致有界，零根在正时置零。改程的迹范差至多为长度差乘此界。其余因子由空核的算子范控制，短开核所需的是单位首根的共同上端。故对径实积分的极限可在 \(m'\times m'\) 方盒求。回到原格的法向归首只乘原盒的同一有界标量，亦可先除原盒共体积配分再乘原归首热迹。没有将不同格数上的插入矩阵元或本征向量逐列认同。

**统一解析界。** 在辅助方盒上，记实际边长为 \(l\to4\)，以法向、切向为坐标，把第二锚点放在 \((l/2+y+z,z)\)，\(|y|,|z|\le l/64\)，\(y\) 取偶步。固定 \(z\) 时只改两条普通法向空程。固定 \(y\) 时沿和坐标移动 \(2z\)，差坐标不变。用 [LMM31–35](../physical-loom263/README.md) 的法宽 \(l/4\) 斜带，\(\alpha+\beta\) 留足内部余量，斜空程 \(l/4\pm(y+2z)\) 为偶步并有统一正距。保留差坐标的回缝。斜插入开核由空斜带逐核控制，其二范平方至多为空斜带双程迹。双程的真周期
\((l/4,l/4),(-l,l)\) 等价于 \((l/4,l/4),(0,2l)\)，用普通时间读、位移缝取酉范，按 \(\mathcal Z(l/4,2l)\) 付费。斜空程的复幂同用此界，普通空程的复幂用固定正热余量。两组复界不依赖框内函数或样本数。

按 MJF8 后的两组实网线正规族及 Chebyshev 估计，限制到 \(y=-w,z=w\) 得同一解析半径和界。奇步 \(w\) 可先把 \(y\) 改到邻偶步，普通法向的 Cauchy 界使该误差随格距消失。因而 LSP16 在原圆上有此局部解析性。由非负 Fourier 系数，按 LMM35 对 \(M\) 在零处作正中心差分，先对有限频率用 Fatou 再用 Cauchy 导数界。若解析半径和模界取为 \(\rho,C_1\)，则
\[
 \sum_n \widehat M(n)\omega_n^{2j}\le C_1(2j)!\rho^{-2j},
 \qquad
 \sum_n\widehat M(n)\cosh(\rho\omega_n/2)\le 4C_1/3 .
                                                                    \tag{LSP17}
\]
这里只用零附近的解析性，补程改动无需控制所有实 \(w\)。也未用 MJF8 中辅助边长严格小于四所作的跨长度比较。

**回到两只极限核。** 按 [LPT12、16](../physical-lantern271/Point.md) 和 LNC1、5，先取 \(b,h\) 固定的矩形，在各有限网点用行簇实现 \(E_b\)，再加密，最后缩 \(b\)。可在外沿留趋零的空程来内置全部读数，框的两跨度始终可取小于 \(4/256\)。沿一向读得到法宽趋零的 \(L_h\)，沿另一向读得到法宽趋 \(h\) 的 \(S(h)\)。对每种读法各作一次法向镜像平均，反射对开核给伴随，两只目标都自伴，弱极限不变。LSP16 中的热权可逐项减到 \(e^{-2(E_r+E_k)}\)。对有限矩阵元先过各次极限，LSP17 的同一上端保留，再扩大表即证 LSP15。整个论证不把 \(h\) 或采样数的后置极限带进任何一格。

## 5　由窗平移的尖点得到两位置限制的对数下界

以下限制 \(h_0/2\le h\le h_0\)，\(0<s<2\)。定义
\[
 \begin{split}
 q_h(s)&=K^{-1}\operatorname{Tr}\big((S(h)-S_s(h))B_{4-h}\big)\\
 &=K^{-1}\big(\operatorname{Tr}(L_h B_4)
                -\operatorname{Tr}(L_h B_s L_h B_{4-s})\big).
 \end{split}                                                       \tag{LSP18}
\]
第二式是 LNC5。为避免对不定号项单独取下界，将 \(K^{-1}\operatorname{Tr}(L_h B_s L_{h,t}B_{4-s})\) 的 \(n,-n\) 系数取平均，记作
\[
 a_n(s)=\frac{1}{2K}\sum_{p_k-p_r=n}|(L_h)_{rk}|^2
 \left(e^{-(4-s)E_r-sE_k}+e^{-sE_r-(4-s)E_k}\right).
                                                                    \tag{LSP19}
\]
按所有带号整数求和。每项非负，端点总质量有限。这里的端点 \(s=0\) 用原热空间恒等。由正指数和的 Hölder 不等式，\(a_n\) 关于 \(s\) 对数凸，且关于 \(2\) 对称。特别
\[
 \begin{gathered}
 a_n(s)\le a_n(0)^{1-s/2}a_n(2)^{s/2}\le a_n(0),\qquad
 a_n(2)\le C_2e^{-c|n|},\\
 q_h(s)=\sum_n(a_n(0)-a_n(s)),\\
 \sum_n(1-\cos(\omega_n t))a_n(0)=d(h+t)-d(h)
          \quad(0<t<h_0/2).
 \end{gathered}                                                     \tag{LSP20}
\]
零质量项直接读零。第一行的指数界由 LSP15。第二行用 \(L_h^2=L_h\)。第三行取 \(s=0\) 的实部，用重叠两窗之积等于并窗。LSP4 给右侧至少为 \(d'(2h_0)t\)。

固定充分大的整数 \(N_0\)，使 \(|n|\ge N_0\) 时 \(C_2e^{-c|n|}\le e^{-3c|n|/4}\)。在
\(\mathcal G_h=\{n\in\mathbb Z: |n|\ge N_0,\ a_n(0)>e^{-c|n|/2}\}\)
上有 \(a_n(s)/a_n(0)\le e^{-cs|n|/8}\)。在其补上，LSP20 末行的贡献至多 \(C_3t^2\)，由 \(1-\cos y\le y^2/2\)、有限低频总质量至多一及其余项的指数尾得到。所有常数与 \(h\) 无关。因此可固定 \(t_0\in(0,h_0/2)\)，使末行只留 \(\mathcal G_h\) 后仍至少为 \(d'(2h_0)t/2\) 对 \(0<t\le t_0\) 成立。乘 \(s/t^2\) 从 \(s\) 积到 \(t_0\)，逐项用
\[
 s\int_s^{t_0}\frac{1-\cos(\omega_n t)}{t^2}\,dt
 \le C_4\min(1,s|n|).
\]
这是分别以 \(2\) 控制分子及换元后用 \(\int_0^\infty(1-\cos v)v^{-2}\,dv<\infty\)。因 LSP20 第二行的全部差均非负，遂有
\[
 \boxed{\quad q_h(s)\ge c_1 s\log(1/s)\quad
       (h_0/2\le h\le h_0,\ 0<s<s_0).\quad}                        \tag{LSP21}
\]
这里先从尖点去掉的是受控的 \(O(t^2)\) 余量，未把任意单个未配对的热差当成正项。

## 6　一条正预解向量的平移费用

写 \(\|v\|_Q^2=\|v\|^2+\|\sqrt H v\|^2\)，\(\|v\|_{Q,\lambda}^2=\lambda\|v\|^2+\|\sqrt H v\|^2\)。按各热理想的首列换底取函数表示，核序和型域不变。平移保持各首列，在此表示中保持常数和乘积。取
\[
 \chi(z)=\left(\sum_r e^{-(4-h_0)E_r}|\phi_r(z)|^2\right)^{1/2},
 \qquad
 \|\chi\|_Q^2\le\sum_r (1+E_r)e^{-(4-h_0)E_r}<\infty,\quad
 X_t\chi=\chi .
                                                                    \tag{LSP22}
\]
平方和的积分为正时热迹。平移对每个 \(\phi_r\) 只乘相位，按有限和再取极限即得不变性。对任意 \(v>0\)，由 \(B_v\) 的非负核及点对点的向量 Cauchy 不等式，
\(\langle\chi,B_v\chi\rangle\ge\sum_r e^{-(4-h_0)E_r}\langle\phi_r,B_v\phi_r\rangle\)。
从平方范数扣除、除以 \(v\) 再送零得型值上界。对 \(0<h\le h_0\)，由原热核的本征展开及同一 Cauchy 界，几乎处处有 \(0\le B_{4-h}(z,w)\le\chi(z)\chi(w)\)。只需二范核代表，不需指定零测集上的对角值。

选固定 \(\lambda\ge1\)，下节再给它一个充分大的下端。令
\[
 R_C=(\lambda+H[C])^{-1}P,\quad
 R_{C_s}=(\lambda+H[C_s])^{-1}P,\qquad
 u=R_C\chi\ge0 .
\]
非负性来自正热步的 Laplace 积分。对同一 \(s\) 积分窗长，由 LSP18 与差核非负得
\[
 \begin{split}
 K\int_0^{h_0}q_h(s)\,dh
 &\le e^{\lambda h_0}\langle\chi,(R_C-R_{C_s})\chi\rangle\\
 &=e^{\lambda h_0}\operatorname{dist}_{Q,\lambda}(u,C_s)^2\\
 &\le e^{\lambda h_0}\|(I-X_s)u\|_{Q,\lambda}^2 .
 \end{split}                                                       \tag{LSP23}
\]
第一步对每个 \(h>0\) 将迹写成两只二范核的配对。用 LSP22 控制回程核，加权后可将非负积分扩到 \(+\infty\)。第二步用变分恒等式
\((u,v)_{Q,\lambda}=\langle\chi,v\rangle\) 对 \(v\in C\) 成立，因此 \(R_{C_s}\chi\) 正是 \(u\) 到 \(C_s\) 的型正交投影。

为核对最后一步，先取 \(u_b\) 为同一输入在 \(\mathcal V_b(0)\) 上的预解向量。它由 LNR7 非负，是 \(u\) 到该域的型正交投影。随 \(b\downarrow0\) 各域上升，\(u_b\to u\) 按型范数成立。于是 \(u_b\wedge X_s u_b\) 落在正宽交域内，且由 [MQR7](../physical-marquetry270/README.md)
\[
 \|u_b-u_b\wedge X_su_b\|_{Q,\lambda}
   =\|(u_b-X_su_b)_+\|_{Q,\lambda}
   \le\|u_b-X_su_b\|_{Q,\lambda}.
\]
对到 \(C_s\) 的距离取极限即可。平移与 \(H\) 对易，保持型范数。此步不需要把取小运算当成两变量的型范数收缩。

在 LSP23 左侧只用 LSP21 的固定子区间。令 \(u_r=\langle\phi_r,u\rangle\)，\(s=1/M\)，用 \(|1-e^{i\omega_n/M}|^2\le C_5\min(1,n^2/M^2)\)。存在常数 \(c_2>0\) 使对所有充分大 \(M\)
\[
 \boxed{\quad
 \sum_r(1+E_r)|u_r|^2\min(1,p_r^2/M^2)
            \ge c_2\,\frac{\log M}{M} .
 \quad}                                                           \tag{LSP24}
\]
常数可依提取、\(h_0,\lambda\)，向量 \(u\) 不随 \(M\) 改变。

## 7　将动量费用换回原热能量

这里只对短限制热步用 LSP15。记 \(\mathfrak p\phi_r=p_r\phi_r\)，以实数 \(N\ge0\) 为尾门槛，定义
\[
 F(N)=\|1_{\{|\mathfrak p|\ge N\}}u\|_Q,\qquad
 A_E(N)=\|1_{\{H\ge N\}}u\|_Q,\qquad
 V(N)=\|1_{\{H\ge N\}}\chi\| .
\]
由同一限制半群的乘法，
\[
 \begin{split}
 u&=D_\lambda\chi+e^{-\lambda h_0}S(h_0)u,\qquad
 D_\lambda=\int_0^{h_0}e^{-\lambda t}S(t)\,dt,\\
 \|D_\lambda\|_{\mathcal H\to Q}&\le1,\qquad
 \|e^{-\lambda h_0} S(h_0)\|_{\mathcal H\to Q}
 \le\theta:=e^{-\lambda h_0}\sup_{v\ge0}\sqrt{1+v}\,e^{-h_0v}<1/4 .
 \end{split}                                                       \tag{LSP25}
\]
最后一个严格界由预先选大 \(\lambda\) 达成。两个范数在输出 \(C\) 上用原型和限制型一致，再用 \(H[C]\) 的标量谱算得，第一项用 \(\sqrt{1+v}/(\lambda+v)\le1\)。

取固定 \(a\in(0,1)\) 足够小使 \(4a<c/2\)，其中 \(c\) 为 LSP15 的指数。输出块取 \(\mathcal O_N=\{|\mathfrak p|\ge N,H<aN\}\)，输入块取 \(\mathcal I_N=\{|\mathfrak p|<N/2,H<aN\}\)。在这两个块间动量差至少 \(N/2\)。对 \(0<t\le h_0\) 有
\[
 \begin{split}
 \|1_{\mathcal O_N}S(t)1_{\mathcal I_N}\|_{\mathcal H\to Q}^2
 &\le \sum_{r\in\mathcal O_N,k\in\mathcal I_N}
                         (1+E_r)|S(t)_{rk}|^2\\
 &\le (1+aN)e^{4aN} C_0 e^{-cN/2}.
 \end{split}                                                       \tag{LSP26}
\]
故两只 LSP25 算子在所列块间的范数都至多为 \(C_6e^{-c_3N}\)，其中 \(c_3>0\)。积分可先在正下端做，估计与下端无关。零时一端没有额外原热插入。

对 \(F(N)\) 先拿出输出 \(H\ge aN\) 的部分，余下用 LSP25–26。因 \(\chi\) 只有零动量，\(N>0\) 时它在 \(\mathcal I_N\) 外的二范至多为 \(V(aN)\)。输入 \(u\) 在该块外的二范至多为 \(A_E(aN)+F(N/2)\)。遂有
\[
 F(N)\le(1+\theta)A_E(aN)+V(aN)+C_7 e^{-c_3N}+\theta F(N/2).
                                                                    \tag{LSP27}
\]
常数已计入两只固定输入的二范。

对任意非负函数 \(f\) 记
\(\mathcal N_M(f)^2=\int_0^M f(N)^2\,2N\,dN/M^2\)。
则 \(\mathcal N_M(F(\cdot/2))\le2\mathcal N_M(F)\)。对 LSP27 取此范数并吸收最后一项。逐根积分有
\[
 \begin{split}
 \mathcal N_M(F)^2
   &=\sum_r(1+E_r)|u_r|^2\min(1,p_r^2/M^2),\\
 \mathcal N_M(A_E(a\,\cdot))^2
   &=\sum_r(1+E_r)|u_r|^2\min(1,E_r^2/(aM)^2),\\
 \mathcal N_M(V(a\,\cdot))^2
   &\le(aM)^{-1}\|\sqrt H\chi\|^2,\qquad
 \mathcal N_M(e^{-c_3\,\cdot})^2=O(M^{-2}).
 \end{split}                                                       \tag{LSP28}
\]
第三式用 \(\min(1,z^2)\le z\)。与 LSP24 合并，右侧后两项的范数都比 \(\sqrt{\log M/M}\) 低阶。由第二式中的 \(\min(1,z^2/a^2)\le a^{-2}\min(1,z^2)\)，对全部充分大的实数 \(M\) 得
\[
 \boxed{\quad
 \sum_r(1+E_r)|u_r|^2\min(1,E_r^2/M^2)
          \ge c_4\,\frac{\log M}{M}\qquad(c_4>0).
 \quad}                                                           \tag{LSP29}
\]
这是带截断权的下端，不能直接改成仅取 \(E_r\ge M\) 的同量级下端。

乘 \(dM/\log^2 M\) 从固定充分大 \(M_0>2\) 积至无穷。右侧发散。对每个 \(E\ge0\)，左侧截断权的积分至多为 \(C_8(1+E)/\log^2(2+E)\)。确实 \(E\) 有界时直接用 \(E^2/M^2\)，大 \(E\) 时在 \(\sqrt E,E\) 处断开，首段至多 \(O(\sqrt E)\)，其后两段各至多 \(O(E/\log^2 E)\)。由非负性换和得
\[
 \boxed{\quad
 u=(\lambda+H[C])^{-1}P\chi\in\operatorname{Dom}H[C],
 \qquad
 \sum_r\frac{(1+E_r)^2}{\log^2(2+E_r)}|u_r|^2=+\infty .
 \quad}                                                           \tag{LSP30}
\]
对每个满足 LSP25 的固定 \(\lambda\) 都成立。若在原提取上对其中一个 \(\lambda\) 证得此和有限，即可推出 \(J=P\)。更一般，沿一列 \(M\to\infty\) 证得 LSP29 左侧为 \(o(\log M/M)\) 也够。这里未将单条 \(g_j\) 的原能量二阶矩发散加强为该条 \(g_j\) 的对数发散，LSP30 检验的是指定预解向量。

## 8　在活动理想上检验

记 [LAC1](README.md) 的活动理想和投影为 \(A\)，首部为 \(R\)。若 \(A(P-J)\ne0\)，可把三项检验限制到首部。这里只跨方向传递 \(R\)。确实，若支集投影 \(E\) 与 \(R\) 对易，且在一只活动理想上非零，则由 [LZG4](../physical-lozenge265/README.md)
\[
       \Pi_j ER\xi_j=w_j E\xi_j\ne0,\qquad w_j>0 .
\]
因 \(R\le A\)，故 \(AE\ne0\) 等价于 \(RE\ne0\)。特别 \(R(P-J)\ne0\)。这不要求给 \(A\) 作换轴实现。

**迹和谱。** 在所有横迹和普通时间迹的分子分别加入 \(R_4,R_T\)，分母仍为原全迹。LNC9–10 给 LSP2、3 的相应域和迹。具体地，把原热表限于 \(R\mathcal H\)，限制热表取 \(H[C]\) 在 \(RP\mathcal H\) 的全部本征列。\(R\) 与热步及各正宽投影对易，在原型范数下仍为正交投影，故保持 LSP2 各域，限制型本征表可以这样取。LSP11 在固定的有限网对两方向各有正隙，按 LNC9 前的同一 [SH4](../physical-canopy268/Column.md) 实现置于共同空处，再过加密及缩宽极限。LSP12 去掉相位后的迹用 \(R_T\) 保正和 \(D\le T_h\) 的核序上控为 \(\operatorname{Tr}R_T T_4\le K_T\)。遂得 LSP10 在首部可见的跃迁上成立。

**同一只活动理想。** LSP7 在 \(R\mathcal H\) 上成立。其正值谱投影总和有非零 \(R\) 像，每个正值单点谱投影的 \(R\) 像为零。这些均是与 \(R\) 对易的支集投影。由上面的等价性，在活动理想和上它们分别非零和为零。因此 LSP8 可选同一只活动理想。这里不要求 \(R\) 本身逐理想保留向量。

**原能量。** LSP15 可先在原表上选同时对角化 \(H,X,R,P\) 的基，再只留 \(R\) 内两端。无需在小框内实现 \(R\)。LSP18–21 按此表求和。LSP22 也只用 \(R\) 内原列构造 \(\chi_R\)。该向量在 \(R\mathcal H\) 中，因为首部像是闭向量格，有限个实部、虚部的欧氏长度可以用有限个实线性组合的最大值二范逼近，再取平方和极限。LSP22 的型值估计仍用全空间的 \(B_v\)。LSP23 中回程改为保正的 \(RB_{4-h}\)，其核由所选表的 \(\chi_R(z)\chi_R(w)\) 控制。正宽预解向量及其平移取小都属于首部像。故 LSP24–30 对 \(u_R=(\lambda+H[C])^{-1}P\chi_R\) 成立，原能量可在 \(R\mathcal H\) 上读，亦可在全表上读。

## 9　对照范围

1. [LNC13](../physical-lantern271/Capacity.md) 的单位圆 \(H=-\partial^2/\pi^2\) 在一点加零值条件，限制热步确实有短时 \(\sqrt h\) 级的首列损失。若切向平移是通常圆平移，参数伸到四周长，原能量为 \(4n^2\)，每个整数动量只有一维。它同时违反 LSP8 和 LSP10，故不能把这个单向型限制连同原热空间当成满足本轮两轴条件的例子。
2. 更一般，若全表有 \(E_r\ge c|p_r|^{1+\eta}-C_9\)，\(c,\eta>0\)，则 \(E_r+E_k\ge c\,2^{-\eta}|p_r-p_k|^{1+\eta}-2C_9\)。这排除 LSP10，包含平坦二维环面上的标准 Laplace 热步和沿固定闭直线的平移。仅知道原热步严格正、紧、解析，不能据此给出这个逐根增长界。
3. 若二维光滑曲面上限制恰为删一点邻域后取 \(H^1\) 型闭包，则在局部半径 \(r\) 上取截断，\(r\le\epsilon^2\) 为零，\(r\ge\epsilon\) 为一，中间为 \(\log(r/\epsilon^2)/\log(1/\epsilon)\)。平面能量为 \(2\pi/\log(1/\epsilon)\)，光滑度量只多有界因子。乘任意光滑函数再用型稠密性，原型域全部恢复。这一容量计算只适用于所述局部几何，原 Wilson 热空间的限制尚无这种表示。

三个检验均为 \(J<P\) 的必要条件。本页没有证明原热谱违反其中一项，也未把整圈投影、局部细分热步和单个正宽的最大支配核互相替换。
