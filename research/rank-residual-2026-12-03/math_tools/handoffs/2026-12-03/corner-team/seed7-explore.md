# 两条长弧的共同能窗与局域切片的矩阵

沿用[实轴递推](../real-crossing/AMPLIFY.md)和[双弧稿](seed6-explore.md)的原格、原周期、真实场和先细化再扩盒的次序。第一节把实轴递推里的热能集中假设去掉。第二至四节给替代最终全热谱增长的**充分条件**，分别使用原热圆的条件分布、固定能差窗内局域源探到的方向和按热端区分的局域像空间。尚未证明原运行满足这些新条件中的任一项。

## 1　递推只需要比较一对外能量

物理周期 \(P=Na\)，\(4\mid N\)，\(T^u=e^{-uH}\)，\(Z=\operatorname{Tr}T^P\)。带核 \(F_X=F_X^*\) 的全宽 w 取偶数格步，必要时等量补宽。X、Y 为固定宏布局下独立同律的内标签。取
\[
 h_u=P/2-u-w,\qquad
 W_u=Z^{-1/2}T^{h_u/2}F_X T^{u-w}F_Y T^{h_u/2}\quad (u>w).
\]
以下 \(K(u)=\mathbb E\|W_u\|_2^2\)。设
\[
 \eta=(\log P)^2/P,\qquad I_b=[b\eta,(b+2)\eta),\quad
 c_b=(b+1)\eta,\qquad \Pi_b={\bf1}_{I_b}(H),\quad b\in\mathbb Z.
\]
每个能量恰落在两窗中。若 \(|E_i-E_k|\le\eta\)，取 \(b=\lfloor\min(E_i,E_k)/\eta\rfloor\)，则 \(i,k\) 同入 \(I_b\)。对任何 Hilbert–Schmidt 核 L，
\[
 \sum_{|E_i-E_k|\le\eta}|L_{ik}|^2
 \le\sum_b\|\Pi_b L\Pi_b\|_2^2\le2\|L\|_2^2.                         \tag{1}
\]
这里包括多重本征空间。可先限制在转移的正谱上。若存在零转移空间，外侧的正长度空弧把它消去。

### 1.1　插窗后仍可在原格穿过零

在 \(-P/4,P/4\) 固定半圆的两个边界。对 \(|u|\le1\) 的**偶格步**，把两个真柱函数 \(F_X,F_Y\) 的中心分别放在 \(-u/2,u/2\)。保持两端片变量自由，在半圆内部积分，带原来 \(Z^{-1/2}\) 的归一，记为 \(\mathcal W_u(X,Y)\)。在 \(u>w\) 上它就是 \(W_u\)，规定核指标从左至右。两带相交时按原柱函数同插入。对好对，跨两带的全部锚在空间有固定间隔，因而这一定义沿正负 u 一致适用。逐配置有
\[
           \mathcal W_{-u}(X,Y)=\mathcal W_u(Y,X).
\]
只在两个固定的半圆边界插入 \(\Pi_b\)。记
\[
 f_b(u,v)=\mathbb E\,{\bf1}_{\rm good}
  \langle\Pi_b\mathcal W_v\Pi_b,\Pi_b\mathcal W_u\Pi_b\rangle_2 ,
 \qquad f=\sum_b f_b .
\]
好事件交换不变，故 \(f(-u,-v)=f(u,v)\)。这一步没有把投影穿过局域场。对于正 \(u,v>w\)，两条实际长空弧的长度均为 \((h_u+h_v)/2\)，所以此式与双弧稿 (1) 的同窗压缩吻合。

设 \(\nabla\) 以 \(2a\) 为 u 的单位步，已除以 \(2a\)。每做一步只使两组真场沿相反方向各移一格，半圆边界、半圆作用和投影都固定。对每个固定 j，
\[
 \mathbb E\,{\bf1}_{\rm good}\|\nabla^j\mathcal W_u\|_2^2\le C_j .
\]
确实，把差商移到半圆内的柱函数上，按离散乘法公式把差留在真实字母上。其平方范数由同一半圆和其时间反射拼成原热圆。半圆内的锚有固定空间分离，镜像之间有 \(P/2-O(1)\) 时间分离。已在词内的格差一并保留。此处用[原族分离矩及其格差](seed6-proof.md)，无需给任何带投影的局域矩另设上界。由 (1) 和 Cauchy，
\[
 \sum_b|\nabla_u^j\nabla_v^l f_b(u,v)|\le 2\sqrt{C_j C_l}.            \tag{2}
\]
若 s 取偶数格步，s 步差由 \(2a\) 步的望远和给出。双弧稿 (4) 的混合奇差遂对 f 有 \(O_m(s^{m+1})\) 上端。即使沿有限窗子集求和，常数也相同。坏对只在 \(u,v>w\) 使用。两端 Cauchy 和 (1) 给全部坏对的窗和绝对值至多 \(2\sqrt{L_uL_v}\)，其中 \(L_u=\mathbb E{\bf1}_{\rm bad}\|W_u\|_2^2\)。

### 1.2　各窗可独立换能量原点

置
\[
 R_{b,h}=Z^{-1/2}\mathbb E_X F_X T^h\Pi_b F_X,\qquad
 B_b(u)=T^{(u-w)/2}R_{b,h_u}T^{(u-w)/2},\quad K_b(u)=\|B_b(u)\|_2^2.
\]
展开平方并用 X、Y 独立同律，可得
\[
 K_b(u)=\mathbb E\|\Pi_b W_u\Pi_b\|_2^2,\qquad
 \sum_b K_b(u)\le2K(u).
\]
不等短弧的完整平均是
\(\|T^{(u-w)/2} R_{b,(h_u+h_v)/2}T^{(v-w)/2}\|_2^2\)。
每个 b 单独换 \(H\mapsto H-c_b\)，同时 \(F_X\mapsto e^{wc_b}F_X,\ Z\mapsto e^{Pc_b}Z\)。在 \(W_u,B_b(u)\) 及不等短弧矩阵中，各半圆长度均为 P/2，全部额外因子相消。此后外能量模至多 \(\eta\)。不同 b 的移位不会进入同一个物理配分或同一次过零差商。

令 \(Q_b={\bf1}_{[c_b-4\eta,\infty)}(H)\)，\(Q_b^-=1-Q_b\)。设 \(V=P/4,\ u,v\in\{s,\ldots,Ms\}\)，\(Ms\le1\)，s 足够大于 w。以下在各自平移后的能量基计算。长外权逐项比较给
\[
 B_b(V)\succeq e^{-(V-u)\eta} T_b^{(V-u)/2} B_b(u)T_b^{(V-u)/2},
 \quad T_b^r=e^{-r(H-c_b)}.
\]
压到 \(Q_b^-\) 后，先用正算子平方迹的单调性，再在能量基逐元比较两侧指数，得到
\[
 \|Q_b^-B_b(u)Q_b^-\|_2\le e^{-3(V-u)\eta}\sqrt{K_b(V)} .
\]
对不等短弧矩阵，左边落在 \(Q_b^-\) 的平方范数用正核 \(R_{b,(h_u+h_v)/2}\) 分成两半作迹 Cauchy。再分别与 u、v 的外权比较，得到
\[
 e^{|u-v|\eta}e^{-3(V-u)\eta}\sqrt{K_b(V)K_b(v)}
\]
这一上端。右遗漏互换 u、v。故对所有 b 求和，两项合计至多
\[
 C e^{-cP\eta}\sqrt{K(V)\max_{j\le M}K(js)} .                         \tag{3}
\]
这里 (1) 已经付掉窗数。取 \(c=1/4\) 即可。\(K(V)\) 由宏距分离矩控制，短弧只需有限的 \(s^{-B}\)。

### 1.3　混合奇差与恢复全读数

对每窗用双弧稿第 2、3 节，其中 \(B=Q_b B_b(s)Q_b\)，\(d_j=(1-e^{-s(E_j-c_b)})_+\)，相应的混合矩记 \(\mu_b\)。**先把各窗的带符号模板相加，之后才用 (2) 的过零消去。** 双弧稿的非对易估计、Young 吸收和整词总导数的二次型估计在每窗完全相同，常数只用到 \(\eta\)。记 \(A_s=1+\max_{j\le M}K(js)\)，\(L_s^*=\max_{j\le M}L_{js}\)，\(\delta=s\eta\)。对 \(n=2q+1,\ q\ge1,\ m\ge q+1,\ M=m+1\) 得
\[
 \sum_b\mu_b\le C_m\left(
 s^{m+1}+L_s^*+e^{-cP\eta}\sqrt{K(V) A_s}
                         +\delta^{2n/3} K(s)\right).                 \tag{4}
\]
总导数 \( \widehat F=i^d[(\tau_a-\tau_{-a})/(2a)]^d F\) 用共同宽带，\(2d\ge n/2\)，\(s\ge4da\)。于是
\[
 \sum_b\|Q_b\widehat B_b(2s)Q_b\|_2^2
 \le C_d s^{-4d}\left(\sum_b\mu_b+\delta^{2d}K(s)\right).             \tag{5}
\]
先在任意有限窗表使用这些不等式，右端的带符号模板由相应的有限窗版 (2) 控制。正项用单调极限，交叉项用 (1) 的绝对 Cauchy，故可过无界窗表。去掉导数词的 \(Q_b\) 再用 (3)，此时输入的全部导数词短距粗界仍是 \(s^{-O(1)}\)。

最后在 \(\widehat W=\widehat W_{2s}\) 的外能量基，令 \(h=P/2-2s-w,\ d_0=P/4,\ U=\widehat F_X T^{2s-w}\widehat F_Y\)。精确有
\[
 \mathbb E\sum_{|E_i-E_k|>\eta}|\widehat W_{ik}|^2
 \le e^{-d_0\eta} Z^{-1}\sum_{\pm}
  \mathbb E\operatorname{Tr}\big[T^{h\pm d_0}U T^{h\mp d_0}U^*\big].
                                                                         \tag{6}
\]
右边两项分别比原权多 \(e^{\pm d_0(E_i-E_k)}\)。两条长弧都还有正宏观余量，时长之和不变，真实插入之间至少隔 s 或固定正距离，故 (6) 是小于任意负幂的量。由 (1) 的左端即恢复 \(\widehat K(2s)\) 全部。需要其它格步时，以相邻两个 \(4a\) 倍点按未截断的凸性夹住。

因此[实轴递推](../real-crossing/AMPLIFY.md)的 (4) 及其后续各级指数不需要热能集中、短圆或任何绝对能量中心。空间反射及布局递推接收的始终是恢复完毕的原圆读数。窗只在一次总导数估计内部出现。此结论仍未控制把短弧平方换回局域二点读数的成本。

## 2　原热圆的条件切片与交叉矩阵

固定一个已经取得指数 \(\mathcal A\) 的最终自伴词 \(A_X\)，总宽 w。设 X 取 L 个标签，概率为 \(\pi_X\)。标签可以是许多盒内的独立位置。固定宏布局后再谈这些标签。令 \(\tau>0\) 固定，\(u=\tau+t/2\)，\(t\sim C\log P,\ C>0\)。各时距取允许的偶格步。由 s 到 \(P/4\) 的未投影对数凸性及宏距原矩上端，对每个 \(\alpha<\mathcal A\)，
\[
               K_A(\tau)+K_A(u)\le O_\alpha(P^{-\alpha}).           \tag{7}
\]
这里及以下幂率均在先细化的意义下。确实，插值时宏距权为 \(O((\log P)/P)\)，可以先给短弧取一个严格较大的指数。

### 2.1　X 是块列，迹只取对角

在物理切面空间 \(\mathcal H\) 上置 \(\gamma=T^P/Z\)，在 \(\bigoplus_X\mathcal H\) 上置 \(\Gamma=\bigoplus_X\gamma\)。对 \(v=\tau,u\) 写
\[
 D_X(v)=Z^{-1/4}T^{(v-w)/2} A_X T^{(P/2-v-w)/2},\qquad
 B_v=(\sqrt{\pi_X}D_X(v))_{X=1}^L .
\]
这里 \(B_v\) 是从直和到 \(\mathcal H\) 的一行块矩阵。令 \(S_v=B_v^* B_v,\ \rho_v=\Gamma^{1/4} S_v \Gamma^{1/4}\)，便有
\[
 \begin{aligned}
 B_vB_v^*&=\sum_X\pi_X D_XD_X^*=R_A(v),\quad
             \operatorname{Tr} S_v^2=K_A(v),\\
 (\rho_v)_{XY}
 &=\frac{\sqrt{\pi_X\pi_Y}}Z
 T^{(P-v-w)/2} A_X T^{v-w} A_Y T^{(P-v-w)/2},\\
 M(v)_{XY}&=\operatorname{Tr}_{\mathcal H}(\rho_v)_{XY},\qquad
 C_A(v)=\operatorname{Tr}\rho_v=\operatorname{tr} M(v).
 \end{aligned}                                                        \tag{8}
\]
两端的 \(\gamma^{1/4}\) 各补 \(P/4\)。\(R_A(v)\) 的每个被平均项都取同一个 X。\(M(v)\) 是两个位置标签的**交叉**矩阵。其迹只用 X 与自身，恰为[谱传递](../real-crossing/SPECTRUM.md)使用的同位置二点读数。归一化后 \(\operatorname{Tr}\Gamma=L\)，一般不会等于一。

对任意自伴测试 Q，先取有界者，平方可积时按截断过极限，Hilbert–Schmidt Cauchy 给
\[
 |\operatorname{Tr}\rho_v Q|^2
 \le K_A(v)\operatorname{Tr}(\Gamma^{1/2}Q\Gamma^{1/2}Q)
 \le K_A(v)\operatorname{Tr}(\Gamma Q^2).                             \tag{9}
\]
末步在 \(\Gamma\) 的谱基上用 \(\sqrt{g_i g_j}\le(g_i+g_j)/2\)。取仅作用于标签的 Q 并对偶，得 \(\|M(v)\|_F^2\le K_A(v)\)。若有 \(0\le Q\le I\) 捕获 \(\rho_u\) 至少 \(P^{-o(1)}\) 比例、且 \(\operatorname{Tr}\Gamma Q^2\le P^{b+o(1)}\)，即得 \(C_A(u)\le P^{-(\mathcal A-b)/2+o(1)}\)，开端点按 (7) 取。以下给通常更有用的带衰减测试。

**对角与非对角的差别。** 令 \(A_1=A,\ A_2=-A\)，等概率。若 A 的同位置二点读数为 c，则
\[
 M=\frac c2\begin{pmatrix}1&-1\\-1&1\end{pmatrix}.
\]
在 \(\operatorname{tr}Q^2\le1\) 下，对角标签测试至多读到 \(c/\sqrt2\)，反对称方向的投影读到 c，常向量投影读到零。将两列预先求平均会丢掉全部信号。

### 2.2　实际端片上的观测量

令 \(K_r(x,y)\) 为时间 r 的普通核，x、y 是完整物理空间片。取原圆对径两片，其联合律为 \(K_{P/2}(x,y)^2\,dx\,dy/Z\)。置
\[
 a_X(v;y,x)=\sqrt{\pi_X}\,
 \frac{[T^{(v-w)/2}A_X T^{(P-v-w)/2}](y,x)}
                  {K_{P/2}(y,x)},\qquad
 M_x(v)_{XY}=\mathbb E[\overline{a_X(v;y,x)}a_Y(v;y,x)\mid x].
                                                                         \tag{10}
\]
分式为单个真实半圆、给定两片后的标签条件均值乘 \(\sqrt{\pi_X}\)。词中心距 y 为 \(v/2\)，距 x 为 \((P-v)/2\)。若分母为零，只需在条件律的支撑上定义。给定两片可用两个独立半圆得到交乘。由核复合，
\[
 M_x(v)_{XY}=\frac{Z\,(\rho_v)_{XY}(x,x)}{K_P(x,x)},\qquad
 \mathbb E_x M_x(v)=M(v),\qquad d\mathbb P(x)=K_P(x,x)\,dx/Z.
\]
任选 x 上可测的统计量 \(\xi\)，也可只保留少量局部环，或取常量。置 \(M_\xi(v)=\mathbb E[M_x(v)\mid\xi]\)。以 \(Q(\xi)\) 为原片上的矩阵乘法算子，在 (9) 中测试，就有
\[
 |\mathbb E_\xi\operatorname{tr} M_\xi(v)Q(\xi)|^2
       \le K_A(v)\,\mathbb E_\xi\operatorname{tr}Q(\xi)^2,\qquad
 \mathbb E_\xi\|M_\xi(v)\|_F^2\le K_A(v).                               \tag{11}
\]
后式用 \(Q=M_\xi(v)\) 的有界截断。若物理 Hilbert 空间已作 Gauss 投影，可把 \(\Gamma,\rho_v,S_v\) 在正交补延零，在完整片空间测试乘法算子。故仍是普通片律。这里保留任意切片统计量后重新计算条件 Gram，未要求保留统计量本身可生成整个物理态。

### 2.3　以短时和长时的相对读数代替纯秩

取 \(\lambda=P^{-\mathcal A/2}/\sqrt L\)。对每个 \(\xi\) 令
\[
 S_\xi^{(0)}=M_\xi(\tau)+\lambda I,\qquad
 Q_\xi=(S_\xi^{(0)})^{-1/2}M_\xi(u)(S_\xi^{(0)})^{-1/2},\qquad
 \mathcal D=\mathbb E_\xi\operatorname{tr}Q_\xi^2 .
\]
根据 (11)，
\[
 \boxed{\displaystyle C_A(u)=\mathbb E_\xi\operatorname{tr} S_\xi^{(0)}Q_\xi
       \le \big(\sqrt{K_A(\tau)}+\lambda\sqrt{L}\big)\sqrt{\mathcal D}.}       \tag{12}
\]
这里没有逐项交换两个不对易矩阵。取实对称部分代替两张 \(M_\xi\) 仍成立。对常量 \(\xi\)，实对称部分满足
\[
                  0\preceq\operatorname{Re} M(u)\preceq
                                  \operatorname{Re} M(\tau).
\]
确实，对任意实系数组成的自伴词，把两能级次序合并后，权为常数乘 \(\cosh((P/2-v)(E_i-E_l))\)。因此这一版本的 \(Q\) 的所有特征值都在 \([0,1]\)。给定片后未用此单调性，(12) 也不需要它。L 只在规定正则化大小时出现，真正支付的是加权方向的平方和。直接用 \(Q=I\) 会支付 L。

若对同一阶段 i 的每个固定基础词及好宏布局，有一套允许的统计量使
\[
       \limsup_a\mathcal D\le P^{b+o(1)},\qquad b<\mathcal A=2i+1,     \tag{13}
\]
则 (12) 和 (7) 给原来的开窗阈值。具体地，\(\nu_\tau\{\omega\le E\}\le e^{tE/2}C_A(u)\)，故每个 \(E<(\mathcal A-b)/C\) 都有该量趋零，包括负能差。按[谱传递第 2–4 节](../real-crossing/SPECTRUM.md)的导数剥离、零原子排除、坏宏布局和开根顺序，得到
\[
           \Delta\ge\frac{2i+1-b}{C\,4^{(i-1)(i+2)/2}}.
\]
若只测同一条固定词，结论只覆盖其相应谱权。常量 \(\xi\) 的版本只要同一原热圆的两张标签交叉矩阵，保留非平凡 \(\xi\) 则还要条件均值。切片本身并不自动省成本。特别地，不能从某个有噪声的样本逆矩阵直接作无偏估计。

**口径限制。** 当 \(i=1,\ L\asymp P^3\) 时，常量 \(\xi\) 的实版本有 \(\mathcal D\le \operatorname{tr}Q\le C_A(u)/\lambda\)。结合 (12)，把条件仅写成“存在某个正幂收益”与要求该词在对数时距有某个正幂衰减相当，允许指数损失。这个特例适合检验方向和谱形，单独使用不能当成独立的动力学证明。

## 3　一个固定能差窗内的局域秩

这里提供另一条不需要对数时距的条件。给定 \(\tau>0\) 和固定 \(E_*>0\)。在 (8) 的 \(\operatorname{Tr}_{\mathcal H}\) 展开中仅保留 \(|E_l-E_i|\le E_*\)，所得矩阵为
\[
 N_{XY}=\frac{\sqrt{\pi_X\pi_Y}}{Z}
  \sum_{i,l:\,|E_l-E_i|\le E_*}
  e^{-(P-\tau-w)E_i-(\tau-w)E_l}
             \overline{(A_X)_{li}}(A_Y)_{li}.                        \tag{14}
\]
故 \(0\preceq N\preceq M(\tau)\)，且 \(\operatorname{tr}N\) 是同位置的窗内平均权。对 \(0<c_0<1\)，记 \(r_{c_0}(N)\) 为捕获至少 \(c_0\operatorname{tr}N\) 的最小投影秩，零矩阵取零。它只数带权的局域交叉方向，容许高度重合的跃迁。取其谱前缀就有
\[
 c_0\operatorname{tr}N
 \le\min\big\{\sqrt{r_{c_0}(N) K_A(\tau)},
                  r_{c_0}(N)\|M(\tau)\|_{\rm op}\big\}.              \tag{15}
\]
固定捕获比例防止在未知窗权时把全部余项直接假定为 \(o(1)\)。按 (7) 的布局，\(r_{c_0}(N)\le P^{\mathcal A-\epsilon}\) 已足够。对每个固定 \(\tau\)，负能差小于 \(-E_*\) 的权在任何极限中为零，因更晚的任意固定时距给 \(O(e^{-vE_*})\) 上端。也可在 (14) 直接选 \(\omega\le E_*\)。读正开窗时不需要窗端点收敛。

**只做两叶的例子。** 取指数 3 的一叶及其空间镜像，独立抽样，保持两盒 x 向宏距。对任意此类两盒积，粗碰撞和实轴递推 (3)、(5) 给未求导指数 2。若指定一个叶碰撞，单次空间反射 Cauchy 的纯支是未条件化的两叶积，坏支只需短距粗幂，故碰撞指数至少 \(3+2/2=4\)。再用 (3)、(5) 把未求导指数提到 3。同一比较遂给碰撞指数 \(3+3/2=9/2\)。施加新总导数即得 \(\mathcal A=9/2\)。单次复制的下端只开平方，若 (15) 给出零窗权，按谱传递的升级前乘积去零步骤，得原叶阈值 \(E_*/2\)。

**使用空间差时的加强。** 已有[多簇秩稿式 (2)、(3)](../../../../scalar/thermal_multicluster_rank.md)给更强的空间估计。对任意固定 \(k=2^j\)，每个叶在三轴各作 \(6k+2\) 阶固定物理步长的空间差。用该稿的 x 向反射下端和 \(\delta\) 分组。去掉 \(O_k(\delta+P^{-1})\) 的横向近邻坏布局后，组内 \(3k\) 个坐标分别取独立网点，组大小 \(L_g\asymp_{k,\delta}P^{3k}\)，取均匀权。可以对每个宏盒用同阶大小的等分格，让剩余窄边并入相邻格。该稿 (3) 对未归一交叉矩阵给
\[
        |\langle V_{\boldsymbol X},V_{\boldsymbol Y}\rangle|
          \le C_{k,\delta,\tau}(1+\|\boldsymbol X-\boldsymbol Y\|_\infty)^{-3k-1}.
\]
最大方向位移上的孤立词保留高阶差，前缀和逆前缀中有一项至少 \(3k+1\) 阶，两个空弧的正转移给这个幂。网格绝对行和有界，所以 \(\|M_g(\tau)\|_{\rm op}=O_{k,\delta,\tau}(P^{-3k})\)。这里 \(M_g\) 是该组局域词的归一交叉 Gram，允许一般时间带词及其反射伴随。原稿用全热空间双端秩，现直接取 (14) 的能差压缩，故只需
\[
            r_{c_0}(N_g)=o_{k,\delta}(P^{3k})                       \tag{16}
\]
对所有固定好组成立。两次原极限后先送 \(\delta\downarrow0\)，再取更晚的时间。坏组原二点矩一致有界，故消失。若保留 \(|\omega|\le E_*\) 的双侧窗，则低于 \(-E_*\) 的余项按前述更晚时刻控制。在固定 v 上先得到 \(|C_Y(\tau+v)|^k\le C_{k,\tau}e^{-vE_*}\)，从而 \(\Delta\ge E_*/k\)。最后一步沿用[空间差的非真空稠密性](../../../../scalar/phase_ir_transfer.md)与[逐相支撑传递](../../../../scalar/phase_support.md)。本段不需第 1 节的混合奇差。

条件 (16) 允许一个总动量有许多内部方向。两叶时若每个 \(O(P^3)\) 总动量分块都只需 \(o(P^3)\) 个方向即可捕获同一正比例，则足够。局部盒一般不平移不变，实际使用分块说法须先给出该分解或在更大平移族上给出覆盖和限制回各组的误差。只有总动量的个数并不控制相对动量。若改用精确秩，低权热跃迁也会被全部计入。

## 4　按每个入端的实际像付费

以下把[原圆序号检验](../rank-shift/RANK.md)的整列上端进一步限制到局域源。用 \(p_i=\gamma(i)>0\)，\(L_i={\bf1}_{(-\infty,E_i+E_*]}(H)\)。在 (8) 的 \(R_A(\tau)\) 中展开外端 i，写成
\[
 \begin{aligned}
 v_{iX}&=e^{(\tau+w)E_i/2}T^{(\tau-w)/2} A_X|i\rangle,\qquad
 C_i=\sum_X\pi_X|v_{iX}\rangle\langle v_{iX}|,\\
 R_A(\tau)&=\sum_i\sqrt{p_i}\,C_i,\qquad
 \nu_\tau\{\omega\le E_*\}=\sum_i p_i\operatorname{Tr}(L_i C_i).
 \end{aligned}
\]
对每个 i 选正交投影 \(P_i\preceq L_i\)。设
\(\sum_i p_i\operatorname{Tr}(P_i C_i)\ge c_0\nu_\tau\{\omega\le E_*\}-\epsilon\)，固定 \(c_0>0\)。若有同一个正 Hilbert–Schmidt 算子 Y 满足 \(Y\succeq\sqrt{p_i}P_i\) 对每个 i 成立，则
\[
 \boxed{\quad c_0\nu_\tau\{\omega\le E_*\}
          \le\epsilon+\operatorname{Tr}(Y R_A(\tau))
          \le\epsilon+\sqrt{K_A(\tau)\operatorname{Tr}Y^2}.\quad}      \tag{17}
\]
第一步逐行在正矩阵 \(C_i\) 上用算子序，第二步才作一次迹 Cauchy。所有投影都可不与 H 对易。取 \(P_i\) 为 \(\operatorname{span}\{L_i v_{iX}:X\}\) 的投影，便有 \(c_0=1,\epsilon=0\)。由正平方根的单调性，
\[
        Y=\left(\sum_i p_i P_i\right)^{1/2}
        \quad\Longrightarrow\quad
        \operatorname{Tr}Y^2=\sum_i p_i\operatorname{rank}P_i\le L .
\]
单调性也可用 \(x^{1/2}=\pi^{-1}\int_0^\infty x(x+t)^{-1}t^{-1/2}\,dt\) 逐项验证。若多个入端反复使用同一像空间，最优共用 Y 的成本可以远低于这个加法上端。只要 \(\epsilon=o(1)\)，且某个可行 Y 的成本有 \(P^{b+o(1)}\) 上端、\(b<\mathcal A\)，便由 (7)、(17) 得到 \(E_*/k_j\) 的原支撑相阈值。所需所有词和几何的量词与第 2 节相同。

若在入端好集 J 上用全部 \(P_i=L_i\)，其它入端取零，坏端按[原四词行估计](../real-crossing/SPECTRUM.md)花 \(C_\tau\sqrt{p(J^c)}\)。此时最优 Y 在能量基取对角，
\[
            Y_{ll}=\sup_{i\in J:E_l\le E_i+E_*}\sqrt{p_i}.
\]
因为每个可行 Y 的对角元已有该下端，而非对角平方只会增加总成本。这恰好恢复序号检验的 \(\mathcal R_J\)。若只保留实际可达方向，(17) 不要求把整个 \(L_i\) 充满。它与 (15) 的区别是先按 i 分离再给一张共用上端，避免把大量热端的独立低秩列直接相加。若某简并子空间有多个基，可在任一能量本征基上给出可行覆盖。

## 5　反例与复算

**不活跃的热态。** 在任一活跃系统外张量一个未被源作用的系统 S，取 \(A_X\mapsto A_X\otimes T_S^w\)。则 \(R_A(v)\) 新增因子 \(\sqrt{\gamma_S}\)，\(K_A,M(v),N\) 全部不变。每个热端的低窗源列只会留在相同的旁观标号内。若原覆盖为 Y，新覆盖用 \(Y\otimes\sqrt{\gamma_S}\)，(17) 的费用不变。取 \(P^3\) 个独立两态旁观子，每个能量为 \(0,1/P\)。可在对称和反对称基上取这两个能量，使构型核全正。此时
\[
 \frac{\log X^{S}_{P/2}}{P^3}
 =\log\frac{(1+e^{-1/2})(1+e^{-3/2})}{(1+e^{-1})^2}
 =0.048966887\ldots
\]
热能的标准差为常数乘 \(\sqrt P\)，由二项分布最大点概率 \(O(P^{-3/2})\) 可知任意宽 \(2\eta\) 的窗至多承载 \(O((\log P)^2P^{-3/2})\) 权。这个旁观系统本身没有空间传播。若改为有空间梯度的三维最近邻自由场，取质量随 \(1/P\) 下降，以下计算给出短时 X 的体积灾难，同时局域检验仍精确不变。前一例针对热能集中，后一例针对对数时增长。

**带空间传播的压力测试。** 在单位格距的普通四维最近邻高斯模型，取整数动量 \(p_\alpha=2\pi n_\alpha/P\)，色散
\[
 \Omega(p)=2\operatorname{arsinh}
  \sqrt{\sinh^2(m/2)+\sum_\alpha\sin^2(p_\alpha/2)} .
\]
这里 m 是零动量传递能量。沿时间 Fourier 变换后每个模的逆协方差为 \(2(\cosh\Omega-\cos p_0)\)。周期求和给两点权
\((e^{-v\Omega}+e^{-(P-v)\Omega})/[2\sinh\Omega(1-e^{-P\Omega})]\)。
加一次整叶时间中心差与共轭反射，谱权乘 \(\sinh^2\Omega\)。在两带不接触的格时距，该源的交叉矩阵 Fourier 本征值为 \(g_p(v)/P^3\)，其中
\[
 g_p(v)=\frac{\sinh\Omega(p)}{2(1-e^{-P\Omega(p)})}
             \big(e^{-v\Omega(p)}+e^{-(P-v)\Omega(p)}\big).
\]
数值表取 \(\tau=4,\ u=\tau+t/2,\ t=2\operatorname{round}(\log P)\)。实际一格中心差的两带因而有正间隔。用 \(\lambda=0\) 或 \(1/P^3\) 时，
\[
 \mathcal D_0=\sum_p[g_p(u)/g_p(\tau)]^2,\qquad
 \mathcal D_1=\sum_p[g_p(u)/(g_p(\tau)+1)]^2.
\]
若固定 \(m>0\)，两者都与 \(P^3 e^{-mt}t^{-3/2}\) 同阶。因为 \(\Omega(p)-m\) 在零点与 \(|p|^2\) 同阶，主球半径为 \(t^{-1/2}\)。若 \(m=1/P\)，则 \(\mathcal D_0\asymp P^3/t^3\)，\(\mathcal D_1\asymp P^3/t^5\)。后一式多出两次小动量幂，来自中心差和单位正则项。在球壳 \(1/t\le |p|\le2/t\) 可取下端，全部其余壳用指数尾。故两者对无质量极限都无法挤出严格的空间幂。对应的普通热谱有
\[
 F(v)=-\sum_p\log(1-e^{-v\Omega(p)}),\qquad
 \log X_t=F(t)+F(2P-t)-2F(P).
\]
固定 \(m=0.7,\ t=2\log P\) 时 \(\log X_t\asymp P^{1.6}/t^{3/2}\)，全局 X 已非多项式，局域 \(\mathcal D_1\) 仍只付 \(P^{1.6+o(1)}\)。这只核对这一族测试源，未覆盖同一模型所有复合词。纯秩在每个动量上都非零，会付满 \(P^3\)。

**两独立种类的乘积。** 给两个独立高斯场各取一个上述源，两位置各遍历全环面。对固定 \(E_*=0.75\)，(14) 的 Fourier 本征值是 \(P^{-6}\) 乘两份 \(g(\tau)\) 中仅保留 \(|\pm\Omega(p)\pm\Omega(q)|\le E_*\) 的交乘。若 \(m=0.7\)，同号全部排除，但两动量在同一小能量壳时，异号贡献严格正。故精确秩仍为 \(\Theta(P^6)\)。异号中一端要付 \(e^{-(P-\tau)\Omega}\)，热端集中在 \(O(P^{-1/2})\) 的动量球，另一端仍有正体积，半质量秩为 \(\Theta(P^{9/2})\)。上端取足够大常数的热球，下端由总权 \(\asymp e^{-mP}P^{-3/2}\) 除以最大单方向权 \(O(e^{-mP}P^{-6})\)。若 \(m=1/P\)，固定小正动量壳内两能量相加仍低于 \(E_*\)，故总权有正下端，每个本征值至多 \(O(P^{-6})\)，半质量秩遂为 \(\Theta(P^6)\)。可见一个总动量标签并不能取代内部方向的计费。这个例子仅检验秩和体积指数，采用完整平移族，无宏盒分组。

运行[独立复算](seed7-explore.py)可得 32 组非对易矩阵和严格正切片核全部通过，(12) 左右比最大 0.73599462。两种质量按上式计算，示例如下。

| P | m | \(\log X_t\) | \(\mathcal D_0\) | \(\mathcal D_1\) |
|---|---|---|---|---|
|32|0.7|2.6921|2.68704|0.000400|
|32|1/32|18.603|17.7789|0.01958|
|128|0.7|3.6277|3.62722|0.000900|
|128|1/128|238.72|221.397|0.33084|

两叶 \(P=40\) 时，固定质量的精确秩为 3,625,472,780，半质量秩 98,858，窗权约 \(7.90\cdot10^{-19}\)。质量 \(1/P\) 时精确秩为 3,511,620,432，半质量秩 5,067，窗权约 \(4.89\cdot10^{-9}\)。固定小盒的秩大小甚至与渐近增长指数的次序不同，不能用绝对秩读数代替极限判据。
