# 整网格的反向熵和两类检验可用同一个高斯混合计算

假设、原网格、记录 \(o\) 和 Haar 积律 \(Q\) 用 [Higher](Higher.md) 及 [D1–3](Information.md)。这里限 \(b/\beta=\tau\to\infty,\ \delta=\tau/n\to0\)，最粗一轴的点数也趋无穷。没有网格体积上限。以下比较的尺度为方环总量 \(I=4\sum_f\rho_f^2\)，不使用六环精度。

## N1　要保留的随机量

对每只无向基本方环，取
\[
 Z_f=2B_f,\quad t_f=2\rho_f,\quad
 v_f(o)=2 C_f(o)\,\mathbf1_{\text{四根边均满足 H3}},
 \qquad \|t\|^2=I .
\]
其中 \(H3\) 只在该记录上读，是 [Spectrum](Spectrum.md) 的全表示好边条件。由 H3 和 [D1](Information.md)，
\[
 |v_f|\le (1+C\delta)t_f,\qquad E\|v-t\|^2\le C\delta I.
 \tag{N1}
\]
在共同欧氏空间用独立标准高斯 \(G\)，其律为 \(\gamma\)。设 \(\nu\) 为整条 \(v\) 的真实联合律，取
\[
 \mathcal L(g)=\int e^{v\cdot g-\|v\|^2/2}d\nu(v),\qquad
 R=\mathcal L\gamma=\operatorname{Law}(G+v)
\]
其中 \(G,v\) 独立。只换观测噪声，均值间所有相关都留下。令 \(L=dP/dQ\) 是无记录原粗边表的密度。

**结论。** 对每个固定 \(T_0<\infty\)，一致有
\[
 \begin{aligned}
 |D(Q\Vert P)-D(\gamma\Vert R)| &\le \epsilon I,\\
 \sup_{|a|\le T_0}|\log E_Q L^a-\log E_\gamma\mathcal L^a|
      &\le C_{T_0}\epsilon I,\\
 \sup_{d>0}\left|\log E_Q\frac{d L}{1+dL}
       -\log E_\gamma\frac{d\mathcal L}{1+d\mathcal L}\right|
      &\le C\epsilon(1+I).
 \end{aligned}                                                     \tag{N2}
\]
可取 \(\epsilon=C(b^{-1/2}+w^{1-o(1)})\to0\)，其中 \(w=\max_e e^{-3g\ell_e/(2\beta)}\)，\(w_{\min}=w^{1+o(1)}\)。特别是 \(I\to\infty\) 时所有赔率下 \(-\log E\min(1,dL)\) 的改变量至多 \(o(I)+\log2\)，因为 \(x/(1+x)\) 与 \(\min(1,x)\) 相差至多两倍。第二行包括双向固定阶矩和亲和度。结论不保证两项各自与 \(I\) 同阶。

## N2　同时坏掉的管

若 \(B(o)\) 为 H3 坏边数，则存在绝对正数 \(c\) 使
\[
 E e^{cb B(o)}\le \exp(CN e^{-cb}).
 \tag{N3}
\]
这里 \(N\) 是粗边总数。证明不能把单管尾概率当作独立事件。

给定一组粗边，先按粗边邻接距离至少五择出常数比例的子族。每根活动管及在 H1 插值中用的辅助原盒都在这根粗边的 \(O(n)\) 邻域，因 \(n=o(b)\)，所择子族支撑互不相交，跨周期按环面计算。对每根 H3 坏边按 H1–3 选失败见证。每边候选数为 \(n^{O(1)}\)。两类见证必有一类占所择子族的至少一半。

* 第一类选定一个横向换路矩形及步长 \(s\)。若 \(\sum_a |1-H_a|^2>C_1 L_e s^{3/2}/\beta\)，其中 \(L_e=\ell_e-O(n)\)，则 [H1](Spectrum.md) 的至多 \(C\sqrt{s}\) 个分组中有一组使 \(\sum_{a\in G}\beta|1-H_a|^2/s>c_1 C_1 L_e\)。对每根选中边只取一组。由 [P8](../physical-perimeter287/Fan.md) 的确定分解及 [S5](../physical-tube288/Twist.md) 的正交列，对此全族先按各自的权抽一项再用 Jensen。每个确定选择都在不交支撑上，跨度、组数、步长不必相同。轴和跨缝按 S5 末段以常数次 Hölder 处理。联合指数矩至多 \(\exp(C\sum_e L_e)\)，故选大 \(C_1\) 后概率至多 \(\exp(-c\sum_e L_e)\)。
* 第二类是 [F1](Frame.md) 中一列电面条件二矩之和超过 \(C_1 L_e/\beta\)。给所择子族活动管的共同外部，每管的条件核仍是单管的，列内各面只用自己管及其邻边。于是总和是原裸电面平方和对这个外部的一次条件期望。以 Jensen 和 [LQ9](../physical-tube288/Long.md) 同得上述尾界。选取子族和见证按有限并集，先固定所选位置再对原场积分，未在选择事件下用条件独立。

几何常数、类的选择及每条的多项式见证数均可吸收。H3 在全部记录上的读数和在单管外部相同，因它只用活动步的真正邻面核。由此任意 \(k\) 根指定边同时坏的概率至多 \(e^{-c' b k}\)。展开 \(\prod_e[1+(e^{cb}-1)\mathbf1_{\text{坏}}]\) 给 N3。

## N3　以原似然和线性试量插值

在 \(Q\) 下按固定顺序揭边。对每个记录置
\[
 \ell_o=\log(dP^o/dQ),\quad
 a_o=v\cdot Z-\|v\|^2/2,\quad R_o=\ell_o-a_o,\qquad
 D_e=\sum_{f:\,\mathrm{last}(f)=e}v_f Z_f .
\]
令 \(\mu\) 为记录的原分布，\(Q\otimes\mu\) 下两者独立。对每个固定 \(A\) 及 \(s\in[0,1]\)，有
\[
 \log E_{Q\otimes\mu} e^{A(a_o+sR_o)}\le C_A I,\quad
 \log E_{Q\otimes\mu} e^{\pm\lambda R_o}\le C I,\qquad
             \lambda=\min(\sqrt b,w^{-1}).                        \tag{N4}
\]
第一式的常数对紧的 \(A\) 区间一致。

证明如下。给定记录，把距坏边至多 20 的粗边均标为例外，其数至多 \(C B(o)\)。在其它边上 [D2 的逐支撑证明](Information.md) 给回答密度 \(p_e^o=1+D_e+R'_e\)，其中 \(|R'_e|\le C w^6\) 且对新边 Haar 积分为零。基本表示四环项必须用同一个 \(C_f(o)\)。在例外边上两边的对数都绝对有界，因为所有管在粗边旋转前后均有一致 \(1+O(e^{-c\tau})\) 控制。由对数的二阶 Taylor，
\[
 R_o=\sum_{e\ {\rm 正常}}R'_e
 -\tfrac12\left(\sum_e D_e^2-\|v\|^2\right)
 +O(Nw^{10}+B(o)).                                                 \tag{N5}
\]
括号内是在 \(Q\) 上居中的随机变量。不同面的交叉只在对整个 \(Q\) 取期望后消失。第一和为有界鞅差，第二和按共用粗边的有限度依赖图作常数色分割，单项模长 \(O(w^8)\)。对每色独立项作有界变量指数估计、各色 Hölder，再对第一和与第二和作 Cauchy，条件对数矩上界为
\[
 C|\lambda|(Nw^{10}+B(o))+C\lambda^2 N(w^{12}+w^{16}).
\]
用 N3 以及 \(I\ge cN w_{\min}^8\) 得 N4 第二式。对 \(a_o\) 用鞅差 \(D_e\) 和 \(\sum_e\|D_e\|_\infty^2\le C I\) 即得其固定阶矩，配合第二式的凸性给第一式。

设 \(l_s(o)=\exp(a_o+sR_o)\)，\(L_s=E_\mu l_s\)（只积记录）。下列三个泛函从 \(L_0\) 换至 \(L_1\) 的改变量均至多 \(C_{T_0} I/\lambda\)：
\[
 E_Q\log L_s,\quad \log E_Q F(L_s),\quad
 F(x)=x^a\ (|a|\le T_0)\ \text{或}\ F(x)=dx/(1+dx)\ (d>0).
 \tag{N6}
\]
第一种泛函取 \(F=1\) 作辅助权。导数均为
\[
 E_{\eta_s}[b_F(L_s) R_o],\qquad
 \frac{d\eta_s}{d(Q\otimes\mu)}
   =\frac{F(L_s)}{E_Q F(L_s)}\frac{l_s}{L_s}.
\]
其中 \(b_F\) 分别为 \(1,a,(1+dx)^{-1}\)。固定有限格的条件密度有正下界，允许微分。

关键是 \(D(\eta_s\Vert Q\otimes\mu)\le C_{T_0} I\)，包括 \(I\downarrow0\)。写 \(G(x)=F(x)/F(1)\)。由 N4 与 Jensen，
\(E_Q L_s^p\le e^{C_p I}\) 对每个固定实指数成立（\(0<p<1\) 先用一阶矩）。\(G\) 为幂时其正负各固定阶矩如此，赔率权时
\[
 1/G(x)=\theta x^{-1}+1-\theta,\quad G(x)\le\theta x+1-\theta,
 \qquad\theta=(1+d)^{-1}.
\]
故 \(G\) 和其倒数的任意固定正整数阶矩仍如此。再以三因子 Hölder 分开 \(G(L_s),l_s,L_s^{-1}\) 控制密度平方，分母用 \(1/E_QG\le E_Q(1/G)\)。取对数即给熵界。

为避免在 \(I\) 很小时付常数，把 N4 的两种符号分别用在 \(b_F\) 上。幂权和常数权直接用熵变分。赔率权下更方便的是另取
\(\widetilde\eta_s\propto b_F(L_s)\eta_s\)。额外的归一化因子
\(b_F(x)/b_F(1)=1/(1-\zeta+\zeta x)\)，\(\zeta=d/(1+d)\)，同样有上述双向矩控制，故新熵仍为 \(O(I)\)。导数是 \(E_{\widetilde\eta_s}R_o\) 乘 \(E_{\eta_s}b_F\le1\)。由
\[
 \pm\lambda E_{\widetilde\eta_s} R_o\le
 D(\widetilde\eta_s\Vert Q\otimes\mu)+\log E_{Q\otimes\mu}e^{\pm\lambda R_o}
\]
可得 N6。这里没有取所有记录上一致的小余项，也没有把 \(E P^o\) 的似然对数换成 \(E\log(dP^o/dQ)\)。

## N4　均值的真实相关不变，观测噪声高斯化

在 \(Q\otimes\gamma\) 上置 \(X_s=\sqrt s Z+\sqrt{1-s}G\)。取
\(\Psi(x)=\log\mathcal L(x)\) 或 \(\Psi(x)=F(\mathcal L(x))\)。前者置 \(W=1\)，后者置 \(W=\Psi\)。对 \(1\le k\le3\) 有
\[
 |\partial_{i_1}\cdots\partial_{i_k}\Psi(x)|
       \le C_{T_0} w^{4k} W(x).
 \tag{N7}
\]
以 \(\mathcal L\) 归一的 \(k\) 阶导数是倾斜后 \(v_{i_1}\cdots v_{i_k}\) 的均值，N1 给界。对 \(\log\mathcal L\) 求导后使用链式，赔率函数在对数坐标为 logistic，前三阶导数与本身之比均有绝对界。所以只改动常数个坐标、各移动有界距离，\(W\) 只改常数倍。

令 \(B_i\) 为第 \(i\) 张面及与它共边的所有面，\(B_{ij}=B_i\cup B_j\)。大小一致有界。记 \(X_s^{D}\) 表示只删掉 \(D\) 内的 \(Z\) 分量，仍保留所有高斯分量。由逐边独立，\(Z_i\) 与 \(X_s^{B_i}\) 独立，\((Z_i,Z_j)\) 与 \(X_s^{B_{ij}}\) 独立。展开一次，
\[
 E Z_i\partial_i\Psi(X_s)
   =\sqrt s \sum_{j\in B_i}E Z_i Z_j\partial_{ij}\Psi(X_s^{B_i})
       +O(s w^{12} E W(X_s)).
\]
把右端的 \(B_i\) 改成 \(B_{ij}\) 只多出同阶余项。此时可以用 \(E Z_i Z_j=\mathbf1_{i=j}\)。将对角二阶导数的自变量换回 \(X_s\) 仍为同阶误差，故
\[
 \left|E Z_i\partial_i\Psi(X_s)-\sqrt s\,E\partial_{ii}\Psi(X_s)\right|
       \le C_{T_0}s w^{12} E W(X_s).
\]
对高斯分量分部积分精确抵消二阶项。因而
\[
 \left|\frac{d}{ds} E\Psi(X_s)\right|\le C_{T_0}\sqrt{s}\,N w^{12} E W(X_s).
 \tag{N8}
\]
在 \(0<s<1\) 计算，端点用固定有限维高斯的指数可积性。第一种积分本式，第二种先除正期望再积分。由 N6–8，N2 三行右端均可取
\[
 C_{T_0}\left(I/\lambda+Nw^{12}\right)
\]
（赔率行同样可去掉 \(1\)）。在 N4–6 还可取
\(\lambda=c_0\min(b,w_{\min}^8/w^{10})\)；因
\(\lambda^2 w^{12}\le w_{\min}^8,\ \lambda w^{10}\le w_{\min}^8\)，并取 \(c_0\) 足够小使 N3 适用。故相对尺度可统一加强到
\[
 \epsilon=C_{T_0}\left(b^{-1}+w^{10}/w_{\min}^8\right).
 \tag{N9}
\]
这一论证针对特定积分泛函，没有声称全体检验均可丢掉原观测，也没有将 \(Z\) 的向量律按总变差逼近高斯律。

## N5　只需检查一次逆向熵

设 \(I\to\infty\)。写
\[
 \begin{gathered}
 \nu_g(dv)=\frac{e^{v\cdot g-\|v\|^2/2}}{\mathcal L(g)}\,\nu(dv),\qquad
 \mathsf R=E_\gamma D(\nu\Vert\nu_G),\\
 \Lambda(a)=\log E_Q L^a,\qquad
 \mathcal E(d)=-\log E_Q\min(1,dL),\\
 h(y)=\sup_{0\le a\le1}\{a(1-a)/2-ay\}
     =\begin{cases}
       -y & y\le-1/2,\\
       (1/2-y)^2/2&-1/2<y<1/2,\\
       0&y\ge1/2 .
      \end{cases}
 \end{gathered}
\]
下列四项等价。
1. \(D(Q\Vert P)=I/2+o(I)\)。
2. \(\mathsf R=o(I)\)。
3. 对 \(a\in[0,1]\) 一致，\(\Lambda(a)=-a(1-a)I/2+o(I)\)。
4. 对一切 \(d>0\) 一致，\(\mathcal E(d)=I h((\log d)/I)+o(I)\)。

前两项用 N2 及下面精确式：
\[
 D(\gamma\Vert R)=\tfrac12 E_\nu\|v\|^2-\mathsf R.
 \tag{N10}
\]
这是先在独立律 \(\gamma\otimes\nu\) 与条件均值为 \(v\) 的联合高斯试验之间计算熵，再减去观察 \(G\) 后的条件熵。罚的是先验到后验，方向不可逆。由 D1，\(E\|v\|^2=I+O(\delta I)\) 且 \(\|\bar v\|^2=I+O(\delta I)\)，\(\bar v=E_\nu v\)。

由 \(|\nabla\log\mathcal L|\le (1+C\delta)\sqrt I\)，对 \(0\le a\le1\)，
\[
 -a E\|v\|^2/2+a^2\|\bar v\|^2/2\ \le\
 \log E_\gamma\mathcal L^a\ \le\
 -aD(\gamma\Vert R)+a^2(1+C\delta)^2 I/2.                           \tag{N11}
\]
左侧直接用 \(\log\mathcal L(g)\ge\bar v\cdot g-E\|v\|^2/2\)。右侧可沿标准布朗运动 \(B\) 取鞅 \(E[\log\mathcal L(B_1)\mid B_s]\)，梯度是热平均，二次变差至多 \((1+C\delta)^2 I\)，用指数鞅即得。故第一项推出第三项，再用 \(\min(1,x)\le x^a\) 给第四项的下界。

第四项的上界无需第一项。由 N2 及上述 Jensen 下界，损失至多 \(o(I)+\log2\) 后可在 \(\gamma\) 上用 \(d\exp(\bar v\cdot G-E\|v\|^2/2)\) 代 \(dL\)。取 \(y=(\log d)/I\)，\(a_*=\min(1,\max(0,1/2-y))\)。限制 \(\bar v\cdot G\) 落在 \([a_* I,a_* I+1]\)，标准正态密度给概率至少 \(\exp(-a_*^2 I/2-o(I))\)，一致于 \(y\)。此处截后值至少
\(\exp(-I(1/2-y-a_*)_+-o(I))\)。两指数相加给 \(Ih(y)\)。

最后若第四项成立，则任取固定 \(0<y<1/2\)，N2 给
\(E_\gamma\min(1,e^{yI}\mathcal L)\to0\)，故 \(\Pr_\gamma\{\log\mathcal L\ge-yI\}\to0\)。由 \(E_\gamma(\log\mathcal L)_+\le1\) 即得 \(\liminf D(\gamma\Vert R)/I\ge y\)。令 \(y\uparrow1/2\)，用 N10 即闭合。第三项只需沿一列 \(a\downarrow0\) 取逐点等价也可直接用 \(D(Q\Vert P)\ge-\Lambda(a)/a\)。

**定量余项。** 从 N9–11，正阶 \(0\le a\le1\) 的两端误差分别至多 \(C(\delta+\epsilon)I\) 和 \(a\mathsf R+C(\delta+\epsilon)I\)。赔率误差至多
\[
 \mathsf R+C(\delta+\epsilon)I+C\log(2+I).                          \tag{N12}
\]
所以即使只有 \(\mathsf R\) 的部分上控，仍能给全部赔率同时付费。N1 的均方端单独不保证 \(\mathsf R=o(I)\)。

## N6　删去高斯变量的充分条件和必要条件

写 \(m=E_\nu v\)，\(D_0=(E\|v\|^2-\|m\|^2)/2=O(\delta I)\)。则
\[
 \log E_\nu e^{(E\|v\|^2-\|v\|^2)/2}
 \le\mathsf R
 \le D_0+\log E_\nu e^{m\cdot(m-v)} .                              \tag{N13}
\]
左式用 log-sum-exp 对 \(G\) 的凸性。右式先在每个指数中减去 \(G\cdot m\)，把 \(E_\gamma\) 移进对数，算正态积分即得。由 D1 和 N1，右端指数可换为 \(I-t\cdot v\)，误差一致为 \(O(\delta I)\)。

在 N13 右端，只需上控**一个标量**的单向指数矩。具体地，若
\[
 \log E_\mu\exp\left(\sum_f 4\rho_f^2
            [1-C_f/\rho_f]\right)=o(I),                           \tag{N14}
\]
则四项全成立。N14 甚至可以直接用未截断的 \(C_f\)。修改坏边只改至多 \(CB(o)\)，用指数矩的 Hölder（把坏边的指数倍数取 \(\sqrt b\)，另一倍数趋一）和 N3 即可。为精确起见，若原指数为 \(U\)，截后为 \(V\)，则 \(V\le C I\)，
\[
 E e^{V}\le (E e^U)^{1-\eta}\,
       (E e^{C I+CB/\eta})^\eta,\qquad \eta=b^{-1/2}.
\]
没有把未截断指数先提高到大于一的幂。

左端说明有大量低模长记录时必须付费。例如 \(I\to\infty\)，均值以概率 \(1-e^{-aI}\) 取 \(t\)，否则取 \(0\)，其中 \(a>0\)。则 \(\mathsf R/I\to(1/2-a)_+\)，因
\(\log\mathcal L(G)=\max(G\cdot t-I/2,-aI)+O(1)\)。取 \(1/2<a<1\) 已有全套赔率结论，但 N14 仍失败。令 \(a=0\) 的极限改用概率 \(e^{-\sqrt I}\) 则逆向熵可以只有 \(o(I)\)。这些是均值混合的反例，未在单一普通 Wilson 测度中实现。沿 \(I\le(2+o(1))\log(1/\delta)\) 的无界序列，[D8](Information.md) 已付第一项，因而全赔率结论在这个范围无须另证 N14。

本页的 N3 用真实有限圆，N5–6 只是条件概率比较。即使在所有体积证出 N14，也只解释这些长裸粗边的分布，未给物理传递低能根的上限。

## N7　等价的后验斜率条件

再将 \(v\) 乘 \(\sqrt{s}\) 得 \(\mathcal L_s\)，令 \(m_s(g)\) 表示按该似然更新后未缩放 \(v\) 的均值，\(0\le s\le1\)。这里每次观察仍取无信号的 \(G\sim\gamma\)。对固定有限维先求导，再用高斯分部，
\[
 -2\partial_s E_\gamma\log\mathcal L_s
 =E_\gamma E_s\|v\|^2-\tfrac1{\sqrt s}E_\gamma\langle G,m_s(G)\rangle
 =E_\gamma\|m_s(G)\|^2.
\]
\(s\downarrow0\) 由有界收敛。故
\[
 D(Q\Vert P)=\tfrac12\int_0^1 E_\gamma\|m_s(G)\|^2\,ds
                      +O\left(I/b+Nw^{10}\right).                 \tag{N15}
\]
最后的显式误差取 N4 中 \(\lambda=c_0\min(b,I/(Nw^{10}))\)，此时 \(\lambda^2 Nw^{12}\le C I\) 由 \(I\le C Nw^8\) 成立。N5 的第一项只需该平均平方达到 \((1-o(1))I\)。这里不需每个坐标的后验均值接近 \(t_f\)，也未使用带真实信号下的估计风险。相同公式可由
\(\log\mathcal L_s(B_s/\sqrt{s})\) 的伊藤分解获得。

[复算](normal.py) 用有理数检查赔率和二次指数，另以 60 点张量积 Gauss–Hermite 计算 N10–11、N13、N15 的离散混合小例。N8 的相关噪声例取三只两两独立但乘积恒为一的符号，测三阶误差。浮点核验不证明无穷体积结论。
