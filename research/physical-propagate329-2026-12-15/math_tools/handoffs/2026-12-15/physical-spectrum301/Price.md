# 第 301 轮独核　有限根覆盖时的同圈读数

沿 [#292 主峰条件与限序](../physical-profile292/Traces.md)，只取同一立方的原时间核。结论在普通 S1、反证计数和 A277.5–11 已经给出主峰后才适用。未给出 Wilson 的额外测量下端或指定相质量隙。

* 固定 \(r\) 根若覆盖渐近全部峰头热权，所有预置宏观时位的短距分数都有至多 \(r\) 个状态的闭圈表示。分数插入在同一基底对角，时间生成元允许与它们不对易。任一固定宏观时差的居中测试协方差秩至多 \(r-1\)，加强了此分支的 TP15。
* 整圈平均的极限必有 **1 至 \(r\) 个原子**。其余部分有有界密度，支撑的每个非退化区间都有端点原子。平均量有连续部分当且仅当相应的宏观两点曲线严格下降。故连续部分本身不能排除两根覆盖。详见 [判据与反演](Inverse.md)。
* 原子数达到 \(r\) 时，固定码本的**一条完整收益曲线**已唯一确定这 \(r\) 个热权及 \(Tw_p\) 的极限。另取两处对径的局部平均即可恢复整个有限矩阵。若状态同分，所有阶分数和整圈均值仍可能看不见额外热根。见 [有限反查](Examples.md)。

## 1　观测与根数

沿 [PI1、PI12–13](../physical-profile292/Profile.md)、[TP10–11](../physical-profile292/Trace.md) 与 [TP12](../physical-profile292/Head.md)。取足够大的固定二幂 \(q\)，细网 \(a=s/q,\ n=T/a,\ d=8a\le 3/32\)。真实整步、完整 Gauss 迹与整数重数、同一裸史和指定支撑相、共同四体积减法、真实换轴、平移及上升输入均保留。先定有限物理前缀的形状、整步分母、片位与精度，在原外盒相容加细、沿同一提取扩原外盒，再升物理层。所有分数用未筛选真律 \(\mu\) 的完整原片算。换四、六步环须保留原 CT15–17 输入。

令 \([x]_0^1=\min(1,\max(0,x))\)，用同一对径判别
\[
 F=[i_\mu(z_0:z_{T/2})/L]_0^1,\qquad
 A_j=\big([i_\mu(z_{ja}:z_{ja+d})/L]_0^1-F\big)_+ .
\]
细网空号支 \(P=\mu(\cdot\mid E)\) 只用于证明。因 \(\mu(E)\to1/2,\ F=\mathbf1_{E^c}+o_{L^1(\mu)}(1)\)，任一预设有界统计量 \(Y\) 的空号均值可读为
\[
 E_PY=2E_\mu[(1-F)Y]+o(1).                                      \tag{SP1}
\]
用这个式子也可读零次矩。极限分布的原子先用连续测试取层限，再将测试支撑收紧到该点。取 \(f:[0,1]\to[-1,1]\) 为固定 Lipschitz 测试，\(\bar f=n^{-1}\sum_j f(A_j)\)，\(V=\overline{\mathrm{id}}\)。按 [IQ48](../physical-regulator291/Fixed.md) 和 PI12，\(V=V_L+o_{L^1(P)}(1)\)。具体地，PI1 截断和对径项只付 \(o(1)\)，PI12 中 \(cd\to0\)，且 \(E_P[-\log P(J)]/L^2=O(1)\)。起段最短长度与 IQ48 取同一个。下文只对有界读数取高阶矩，\(V_L\) 的一范误差只用于弱极限和线性增长的收益。

记
\[
 \Pi=\mathbf1_{w\le c/2},\quad R=\operatorname{rank}\Pi=O(m^2),\quad
 \omega_p=e^{-Tw_p}/Z_h,\quad Z_h=\sum_{\Pi}e^{-Tw_p},\quad
 \Omega=\operatorname{diag}(\omega_p),\quad
 \tau_r=\sum_{p>r,\ p\in\Pi}\omega_p .
\]
\(w_1=0\)，按能量递增逐份计重。固定根数上端 \(R\le r\) 蕴含 \(\tau_r=0\)。以下有限覆盖只需沿所论列 \(\tau_r\to0\)，允许 \(R\to\infty\)。也不能从 \(Z_h=O(1)\) 推出有限覆盖，例如仅在热表代数下，一份权 1 加 \(m\) 份权 \(1/m\) 的未归一总和为 2，归一后任一固定尾都趋向 \(1/2\)。

## 2　任意固定阶与删除热尾的代价

先无覆盖假设。令 \(M_f\) 为 TP12 未去均值的矩阵，\(f(0)\ne0\) 时定义 \(M_f=f(0)I+M_{f-f(0)}\)。可直接使用全空间上的真算子
\[
 \widetilde B_f=f(0)U_d+\sum_{i\in K}[f(\ell_i/L)-f(0)] (uQ_i)^8 .
\]
这里的 \(u,Q_i,\ell_i\) 依 [SR4–6](../physical-relay290/Time.md)。八弧同号事件互斥，故逐点
\[
 |\widetilde B_f|\le U_d,\qquad
 0\le \widetilde B_f\le U_d\quad(0\le f\le1).
\]
压到 \(\Pi\) 后左右乘 \(\operatorname{diag}e^{dw_p/2}\)，与 \(M_f\) 的算子范数差为 \(O_\infty\)，由 SR4 的八次幂误差及 \(\|\sum_K G_i\|=O(1)\)。因此 \(\|M_f\|\le1+o(1)\)。

给固定 \(k\) 个按圆排列的网点，起点间隔占周长的比例为 \(\alpha_j\ge\varepsilon>0,\ \sum_j\alpha_j=1\)。则
\[
 E_P\prod_j f_j(A_{b_j})
   =\operatorname{Tr}\prod_{j=1}^k(M_{f_j}\Omega^{\alpha_j})+o(1).
                                                                    \tag{SP2}
\]
先令所有 \(f_j(0)=0\)。PI1 将每个插入换成八弧标号权，再用 TP10 对全部宏观缝同时插 \(\Pi\)。两侧指数补足被八弧占去的时间，\(Z_h\) 正好被所有 \(\Omega\) 因子吸收。常数项展开后跳过对应时位并合并邻缝即可。没有将带符号的峰头核当作逐点非负核。

对复数 \(z\) 在每个固定紧集一致有
\[
 E_P e^{z\bar f}=\operatorname{Tr}\exp(\log\Omega+zM_f)+o(1).
                                                                    \tag{SP3}
\]
证明。对固定 \(k\) 将均匀独立的 \(k\) 个起点排序，圆周有一隙小于 \(\varepsilon\) 的比例 \(O_k(\varepsilon+1/n)\)。迹积用 Schatten Hölder 和
\(\|\Omega^\alpha\|_{1/\alpha}=1\) 控制，零间隔按单位矩阵计。将连续均匀时位向下取整到细网，远离碰撞区时各指数变动 \(O(1/n)\)，只多插一个距单位阵 \(o(1)\) 的因子，因为
\[
 \|\log\Omega\|/n\le(cT/2+\log Z_h)/n=o(1).
\]
先升层后送 \(\varepsilon\downarrow0\)。连续时位的有序积分恰为右侧 \(z^k\) 系数乘 \(k!\)，由指数的迭代积分公式并在迹内合并首尾两隙即得。两边系数都受 \(2^k/k!\) 控制。此证也允许固定多个测试的线性组合。

若 \(G_r(z)\) 是 SP3 右边只留前 \(\min(r,R)\) 行列、热权不再归一的迹指数，令 \(B=|z|\|M_f\|\)，则
\[
 |E_P e^{z\bar f}-G_r(z)|
 \le (1+B)\tau_r+B^2e^B\,\frac{1-\tau_r}{\log(1/\tau_r)}+o(1).
                                                                    \tag{SP4}
\]
端点连续解释。逐一截短各 \(\Omega^{\alpha_j}\)，Hölder 给第 \(j\) 项误差 \(\|M_f\|^k\tau_r^{\alpha_j}\)。\(k\ge2\) 时，从一个带编号的均匀点算起，其余 \(k-1\) 个相对位置独立均匀，每隙密度为 \((k-1)(1-t)^{k-2}\)。故求和积分只付 \(k(k-1)\int_0^1\tau_r^t dt\)。零、一次项直接计。SP4 允许随层的 \(r\)，不使用下面的定维紧性。

## 3　有限覆盖迫使所有分数插入同时对角

若固定 \(r\) 有 \(\tau_r\to0\)，沿任意子列再抽，使恰有 \(s\le r\) 个 \(\omega_p\to\gamma_p>0\)，\(\sum_{p\le s}\gamma_p=1\)。本节 \(s\) 仅表此维数。于是
\[
 Tw_p\to h_p=\log(\gamma_1/\gamma_p)\quad(p\le s),\qquad
 Tw_{s+1}\longrightarrow\infty .
\]
后式按全谱排列，若第 \(s+1\) 根在 \(\Pi\) 外则由 \(cT\to\infty\) 即得。令 \(V_N:\mathbb R^s\to L^2(dx)\) 的列为这些实正交本征函数，\(N\) 标记层。对任一固定 \(\delta>0\)，真整步 \(t=a\lfloor\delta n\rfloor\) 给
\[
 \limsup_N\|U_t-V_NV_N^*\|\le1-e^{-\delta h_s}.
\]
在前 \(s\) 根逐一比较，补空间用第 \(s+1\) 根。先取层限再令 \(\delta\downarrow0\)，故投影是保非负算子的算子范数渐近极限。此步只用真实整步，未要求有限格的谱投影核非负。

以下给变动空间上的直接证明。与 [RFL51](../physical-glide264/README.md) 用正投影的思路相同。把本征函数行向量写成 \(\theta(x)v(x)\)，其中 \(\theta\) 是长度，\(v\in S^{s-1}\)。将 \(\theta^2 dx\) 由 \(v\) 推到球面并取弱极限 \(\nu\)。有 \(\int vv^*d\nu=I\)。对球面非负连续 \(b,g\)，把 \(\theta b(v),\theta g(v)\) 代入前述投影比较，得
\(\iint b(v)g(w)(v\cdot w)\,d\nu(v)d\nu(w)\ge0\)。故在支撑上 \(K(v,w)=v\cdot w\ge0\)。

置 \(l(v)=\int K(v,w)d\nu(w)>0\)。严格性来自 \(K(v,v)=1\) 和支撑定义。由 \(\int K(v,w)l(w)d\nu(w)=l(v)\) 和 \(\iint K^2=s\)，
\[
 \iint K(v,w)l(v)l(w)
       \left|\frac v{l(v)}-\frac w{l(w)}\right|^2d\nu(v)d\nu(w)
       =2s-2s=0 .
\]
故不同支撑点相互正交。二阶矩恒等式迫使它们为一组正交基 \(u_1,\ldots,u_s\)，各质量 1。令 \(Q\) 以这些向量为列，\(\psi_i=V_Nu_i\)。弱收敛给 \(\|(\psi_i)_-\|_2\to0\)，因为其平方是 \(((u_i\cdot v)_-)^2\) 的积分。

于是对每个 \(t>0\)，真核 \(U_{a\lfloor nt\rfloor}\) 在此基底的极限是逐元非负的 \(e^{tH}\)，其中
\[
 H=Q^*\operatorname{diag}(-h_p)Q,\qquad
 A=H-\log(\operatorname{Tr}e^H)I,\qquad
 \operatorname{spec}(A)=\{\log\gamma_p\}_{p\le s}.
\]
从正时间向零取导，\(A_{ij}=H_{ij}\ge0\) 在 \(i\ne j\) 成立。对 \(0\le f\le1\)，将 \(\psi_i,\psi_j\) 换为正部只付 \(o(1)\)，故
\[
 -o(1)\le\langle\psi_i,\widetilde B_f\psi_j\rangle
       \le\langle\psi_i,U_d\psi_j\rangle+o(1)=\mathbf1_{i=j}+o(1).
\]
补时指数在前 \(s\) 根上一致趋一。利用紧区间概率测度的弱紧性，对每个 \(i\) 用两端的 \((\psi_i)_+\) 夹住八弧试验，成功且报号 \(j\in K\) 时记 \(\ell_j/L\)，失败记 0，总质量趋一。归一后取共同弱极限 \(\rho_i\)。因此在同一子列对所有固定连续测试，
\[
 Q^*M_f[1:s,1:s]Q\ \longrightarrow\
 D_f=\operatorname{diag}\big(\textstyle\int f\,d\rho_i\big)_{i\le s}.
                                                                    \tag{SP5}
\]
这里允许一个状态内仍有随机分数。\(D_f\) 与 \(D_g\) 对易，和 \(A\) 的对易性须另验。

## 4　同圈极限的真实概率表示

在 SP2 逐隙截到前 \(s\) 根，总代价 \(O_k(\tau_s^\varepsilon)\)，和 SP4 一起给出
\[
 \lim E_P\prod_j f_j(A_{b_j})=\operatorname{Tr}\prod_j(D_{f_j}e^{\alpha_j A}),
 \qquad
 \lim E_P e^{z\bar f}=\operatorname{Tr}e^{A+zD_f}.                  \tag{SP6}
\]
起点比例取固定互异的极限。第一式右边定义一个有限状态闭圈。按圆相邻状态 \(i_j,i_{j+1}\) 的权是 \((e^{\alpha_j A})_{i_j i_{j+1}}\)，相乘再求和为 \(\operatorname{Tr}e^A=1\)。给定这些状态，不同时位的分数按 \(\rho_{i_j}\) 独立产生。这个表来自同圈的宏观间隔极限，未断言相邻八弧试验独立。\(A\) 无须行和为零。

特别地对 \(0<\alpha<1\)，居中测试协方差是所有对角向量 \(D_f\) 去掉 \(\pi_i=(e^A)_{ii}\) 加权均值后的 Gram 表，内积
\[
 \operatorname{Tr}(D_f e^{\alpha A}D_g e^{(1-\alpha)A})
\]
正定，因为平方项是 \(\|e^{\alpha A/2}D_f e^{(1-\alpha)A/2}\|_{\rm HS}^2\)。故秩至多 \(s-1\)。若固定有限个测试的实际协方差有第 \(r\) 个特征值沿列保持正余量，则 \(\liminf\tau_r>0\)，否则抽 \(\tau_r\to0\) 的子列产生矛盾。还得到 \(R\ge r+1\) 及 \(Tw_{r+1}\le\log(Cm^2/\tau_r)\)。后者使用逐份重数和 \(\omega_1\le1\)，并未得到 \(Tw_{r+1}=O(1)\)。

更多只用一个分数的检验、极限顺序与防线见 [Inverse.md](Inverse.md) 和 [Examples.md](Examples.md)。复算命令见 [Examples.md 末节](Examples.md)。
