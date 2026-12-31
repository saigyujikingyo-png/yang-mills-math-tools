# 用未筛选的短距分数试探真实峰头

采用[同史主峰前件](Traces.md)和 [TP7–11](Trace.md)。这里的秩指同一立方原热核的峰头 \(R=\operatorname{rank}\Pi\)，\(\Pi=\mathbf1_{\log y\ge c/2}\)，不涉及保留更新。\(w_p=c-\log y_p\)，\(\omega_p=e^{-Tw_p}/Z_h\)，\(Z_h=\sum_{\Pi}e^{-Tw_p}\)。首根归一为 \(w_1=0\)。结论只给这些有限体积热表的必要条件。

## 1　从一对局部读数扣去整圈常数项

用同一对径片的判别 \(F\) 和 [TP11](Trace.md) 的可见读数 \(A_v=A(v,d_*)\)，\(d_*=8a\)。取固定有限个一致 Lipschitz 的实函数 \(f:[0,1]\to[-1,1]\)，\(f(0)=0\)。位置 \(v\) 取细网，分母用未筛选圆。设
\[
 m_f=2E_\mu f(A_0),\qquad
 C_{fg}(s)=2E_\mu[f(A_0)g(A_s)]-m_f m_g,\qquad d_*\le s\le T-d_* .
\]
这里的系数二来自 \(\mu(E)=1/2+o(1)\) 及非空时 \(A_v=o_{L^1}(1)\)。故
\[
 m_f=E_P f(A_v)+o(1)=\sum_{i\in K} p_i f(\ell_i/L)+o(1),\qquad
 C_{fg}(s)=\operatorname{Cov}_P(f(A_0),g(A_s))+o(1).
\]
\(P\) 可取原空号。直接把未去除整圈项的两片分数作协方差会混入二元分支的方差。

为证明，取实正交谱基，记
\[
 B_f=e^{-cd_*}\sum_i f(\ell_i/L)G_i,\qquad
 M_f(p,q)=e^{d_*(w_p+w_q)/2}\langle\xi_p,B_f\xi_q\rangle
                       \quad (p,q\in\Pi),\qquad
 \Omega=\operatorname{diag}(\omega_p) .
\]
两矩阵实对称，\(\|B_f\|\le1+O_\infty\)，\(\|M_f\|\le1+o(1)\)。事实上 \(\sum_i f_i(uQ_i)^8\) 的逐点模受 \(U_{8a}\) 支配，按 SR4 换成 \(B_f\) 的算子范数误差至多
\(C\sup_{K}|\rho_i^8-1|+\sum_i d_i^8=O_\infty\)。
指数修正只在 \(w_p\le c/2\) 内使用。

写 \(\alpha=s/T\)，\(N_f=M_f-\operatorname{Tr}(\Omega M_f)I\)。若
\(c\min(s,T-s)\to\infty\)，则
\[
 \boxed{\quad
 m_f=\operatorname{Tr}(\Omega M_f)+o(1),\qquad
 C_{fg}(s)=\sum_{p,q\in\Pi}
   \omega_p^{1-\alpha}\omega_q^\alpha N_f(p,q)N_g(p,q)+o(1).
 \quad}                                                           \tag{TP12}
\]
这是一个同圈可测的**居中协方差**公式。特别地，\(\alpha\) 不需留出固定正余量。

证明。均值用 TP10 的一段版。由对称性只论 \(d_*\le s\le T/2\)。两段间的短缝 \(r=s-d_*\)，长缝 \(T-s-d_*\)，允许 \(r=0\)。TP10 给未经居中的积均值
\[
 Z_h^{-1}
 \sum_{\substack{p\in\Pi\\q\ \mathrm{任意}}}
 e^{-(T-2d_*-r)w_p-rw_q}
             \langle\xi_p,B_f\xi_q\rangle\langle\xi_p,B_g\xi_q\rangle+o(1).
                                                                    \tag{TP13}
\]
\(r=0\) 时零根的零次幂取一。这里在 TP10 对整表乘两个有界标号函数，PI1 保证可把两个实际分数换到标号。峰头内 \(q\in\Pi\) 恰得 TP12 的未居中项。在 \(q\notin\Pi,\ w_p\le c/4\) 的部分，先按 \(q\) 用 Cauchy 及 \(\|B_f\|\|B_g\|\)，绝对和至多 \(C e^{-cr/4}\)。在 \(c/4<w_p\le c/2\) 的部分，因 \(w_q\ge w_p\)，至多 \(C R e^{-cT/4}=O_\infty\)。从而该余项在所述距离下整体消失。减均值只改峰头对角项，给 TP12。

还有一条涵盖**全时距**的必要条件。对 \(f=g\)，即使 \(cr\) 有界，TP13 的余项也是一组系数非负的 \(e^{-r(w_q-w_p)}\) 之和。峰头内对称配对后，每对 \(p<q\) 贡献
\[
  \omega_p N_f(p,q)^2
   \left[e^{-s(w_q-w_p)}+e^{-(T-s)(w_q-w_p)}\right].
\]
将 \(w_p\) 递增排序。下到 \(s=d_*\)，上到 \(T/2\)，这些函数及余项均非负、非增、凸。各个固定阶数的等距前向差乘 \((-1)^{\rm 阶数}\) 也非负，只要所有用点不超半周。可先对每一对指数作差，再求和。常数项为 \(\sum_p\omega_p N_f(p,p)^2\ge0\)。故 \(C_{ff}\) 以一致 \(o(1)\) 误差满足全部这些检验，差分没有除以趋零的步长。例 \(f(x)=x\) 时，任意不交双短段应满足
\[
 2E_\mu(A_0 A_s)\ge(\mathcal H/L)^2-o(1).
\]
连用 TP11 还得任意两个内部不交、时长 \(d_j\in[8a,T/2]\) 的读数
\[
 2E_\mu\!\left[A(v_1,d_1) A(v_2,d_2)\right]
       \ge e^{-c(d_1+d_2)}(\mathcal H/L)^2-o(1).                    \tag{TP14}
\]
相接或相隔半周均成立。这个下端无需 \(\theta\to1\)。


## 2　矩阵秩和峰头内能差的窗口

对一个允许 TP12 的距离 \(s\)，给 \(b\) 个测试 \(f_a\)。\(C_{f_af_b}(s)\) 在固定维数下距一张半正定矩阵为 \(o(1)\)，后者秩至多
\[
                     R(R+1)/2-1 .                                \tag{TP15}
\]
确实它是实对称矩阵 \(N_{f_a}\) 的加权 Gram 表，另有一条 \(\sum_p\omega_p N_{f_a}(p,p)=0\) 的共同线性关系。因此 \(j\) 个一致大于零的特征值要求 \(R(R+1)/2\ge j+1\)。

若每个测试再附一个网格延时 \(s_a\)，取所有 \(s_a+s_b\) 都在 TP12 范围，矩阵 \(\big(C_{f_af_b}(s_a+s_b)\big)\) 同样距半正定矩阵 \(o(1)\)，秩上端改为 \(R^2-1\)。其 Gram 向量为
\[
    \left(\sqrt{\omega_p}\, e^{-s_a(w_q-w_p)} N_{f_a}(p,q)\right)_{p,q\in\Pi}.
\]
此处 \(p,q\) 按有序对保留。若所有 \(f_a=f\)，对角部分只给一个方向，秩至多 \(R(R-1)+1\)，在 \(R=1\) 时实际为零。若位置从固定比例取整，时间变动 \(O(a)\)，用 \(0\le w_p\le c/2\) 和
\(\sum\omega_p^{1-\alpha}\omega_q^\alpha |N_f(p,q)|^2\le\|N_f\|^2\)
即可统一吸收。末式按有序对用加权算术几何均值不等式。

取固定 \(0<\alpha<\beta\le1/2\)。若有正余量
\(C_{ff}(\alpha T)-C_{ff}(\beta T)\ge\eta>0\)，则必有
\(0<l_\eta<u_\eta<\infty\) 使
\[
 \sum_{\substack{p<q\in\Pi\\ l_\eta\le T(w_q-w_p)\le u_\eta}}
       \omega_p |M_f(p,q)|^2 \ge c_\eta>0 .                      \tag{TP16}
\]
常数可依 \(\alpha,\beta\)。事实上两式相减，对任一有序能差 \(x=T(w_q-w_p)\ge0\) 的系数是
\(e^{-\alpha x}+e^{-(1-\alpha)x}-e^{-\beta x}-e^{-(1-\beta)x}\)。
它非负，在零点与无穷均趋零，总权 \(\sum_{p<q}\omega_p|M_f(p,q)|^2\le\|M_f\|^2\)。去掉两头后至少保留一半差额。固定比例的相关曲线只要确有下降，就要在真实峰头中找到间距为 \(1/T\) 量级的一对能级。两者均为 A277.11 的全零动量根，未要求低者恰为真空。

## 3　排除一根独占峰头同时整圈有正比例波动

记 \(\delta=1-\omega_1=1-e^{cT}/h_T\)，\(h_T=\operatorname{Tr}\Pi W_T\)。
在 TP12 的有序对中，\(p=q=1\) 的贡献至多 \(C\delta^2\)，因为
\(
 |N_f(1,1)|\le 2\|M_f\|\delta .
\)
对 \(p>1\) 和 \(q>1\) 的并集分别求和，以 Hölder 得
\[
 \sum_{p>1,q}\omega_p^{1-\alpha}\omega_q^\alpha |N_f(p,q)|^2
 \le \left(\sum_{p>1,q}\omega_p |N_f(p,q)|^2\right)^{1-\alpha}
      \left(\sum_{p>1,q}\omega_q |N_f(p,q)|^2\right)^\alpha
 \le C\delta^{1-\alpha}.
\]
故对所有 \(d_*\le s\le T-d_*\) 一致有
\[
 C_{ff}(s)
 \le C\left(\delta^\alpha+\delta^{1-\alpha}+\delta^2+
         e^{-c(\min(s,T-s)-d_*)/4}\right)+o(1).                     \tag{TP17}
\]
右边的最后一项来自 TP13。特别是有固定正余量的对径协方差迫使 \(\delta\) 有固定正下端。

写 \(\overline{f(A)}=n^{-1}\sum_{j=0}^{n-1}f(A_{ja})\)。由于同一只对径片判别并非严格平移不变，先在 \(P\) 下把所有 \(A_{ja}\) 换成同一细网的 \(\sum_i(\ell_i/L)\mathbf1_{H_j(i)}\)。每项的均值误差 \(o(1)\) 一致，乘积展开再平均仍为 \(o(1)\)。后者严格平移不变。按位差平均 TP17，不到 \(d_*\) 的位置只占 \(O(1/n)\)，最末指数的平均是 \(O(1/(cT))\)。对 \(0<\delta<1\)，递减函数 \(\delta^x\) 的积分为 \((1-\delta)/\log(1/\delta)\)，左端和误差至多 \(1/n\)。从而
\[
 \boxed{\quad
 \operatorname{Var}_P(\overline{f(A)})
       \le C\frac{1-\delta}{\log(1/\delta)}+o(1).
 \quad}                                                            \tag{TP18}
\]
端点按连续值，\(\delta^2\) 可吸收。左边可只用未筛选圆，改成
\(2E_\mu(\overline{f(A)})^2-(2E_\mu\overline{f(A)})^2\)
并付 \(o(1)\)，其中第一项取平方后再求均值。


因此 \(\delta\to0\) 时，分别在细网空号支和未筛选真律上有
\[
 \begin{split}
 E_P\left|\frac{-\log P(J)}{L^2}-\frac{\mathcal H}{L}\right|&=o(1),\\
 E_\mu\left|\frac{\bar i_d}{L}
       -F-(1-F)e^{-cd}\frac{\mathcal H}{L}\right|&=o(1),
             \qquad 8a\le d\le T/2 .                            \tag{TP19}
 \end{split}
\]
首行的 \(J\) 与 \(P(J)\) 都按 PI12 和 [SR27](../physical-relay290/Clock.md) 的**细网空号**定义。证明取 \(f(x)=x\)。单个 \(A_v\) 在 \(P\) 下与 \(i_\mu(X_v:X_{v+d_*})/L\) 一范差 \(o(1)\)。均值为 \(\mathcal H/L+o(1)\)，方差对平均量由 TP18 消掉。PI12 在 \(cd_*\to0\) 给首行，再在一般 \(d\) 用 PI12、PI1 和 \(F\) 判别，即得第二行。无需让单个起点的实得值集中。首行只用一范，不声称自信息有一致的二阶矩。

反过来，若 TP18 左侧沿一列有固定正下端，则必有某个 \(\epsilon>0\) 满足
\[
 \delta\ge\epsilon,\qquad
 cT\le L+\log(1-\epsilon)+o(1),\qquad
 \exists p\in\Pi,\ p\ne1,\quad
      T w_p\le\log(C m^2/\epsilon).                                \tag{TP20}
\]
用 \(h_T=X(1+o(1))\)、\(Z_h\ge1\)、\(\sum_{p>1}e^{-T w_p}\ge\epsilon\) 和 \(R=O(m^2)\) 即得。若首根可重，末项可能只是另一份零根。若已独立知道 \(cT-L\to0\)，等价于 \(\delta\to0\)，这种波动分支不能出现。仅有 A277.9 的 \(O(1+\log m)\) 余量还不够。

## 4　检验范围

所有插入核和 \(M_f\) 先用实际格。若只将 TP15–16、20 的根数及能差结论交给相容实表，先在固定物理前缀保留正余量，各窗口用闭端点。确实以 \(x=e^{-w}\) 写有限测度 \(\sum x\delta_x\)，所有非负整数矩均由正整数热迹 \(K(j+1)\) 给定，故在 \([0,1]\) 上弱收敛。离开零后以 \(1/x\) 去权，在无边界质量的小窗内重数稳定。保留的有限个根可逐一按重数取极限，落在 \(\log y=c/2\) 也计入实表上端。热权极限里因阈值等号增减的项在整个峰列只占 \(O(m^2 e^{-cT/2})\)。这里没有假定依格变化的 \(M_f\) 或色表本身收敛。

TP12–20 针对时间传递谱。PI62 和 PV12 则针对另给的保平衡更新。把两者的秩直接相等会产生错误结论。这里没有证明 \(R=1\) 或 \(\delta\to0\)，也没有从 Wilson 作用单独导出正波动下端。TP20 的额外小根是有条件的必要性，不能以此断言原理论有或没有指定相质量隙。

