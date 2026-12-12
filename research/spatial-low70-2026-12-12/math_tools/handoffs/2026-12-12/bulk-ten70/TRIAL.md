# 条件高斯及其二次试变换的共同支撑

取 [ASPECT (987)](ASPECT.md) 的角图和真背景精度。保持全部 \(E_L\) 输入，令 \(\eta\sim N(0,I_{E_H})\)，\(x\in E_L,\ |x|\le r_m\)。以下包括两种尺度。

* 在固定 \(A,K_\pm,B\) 下，\(r_m=m^{11/20}\) 或 \(C_r B^{3/2}\sqrt{m\ell}\)。
* 在 [BANDS (991)](BANDS.md) 下，\(B=C_B K^2,\ r_m=C_r B^{3/2}\sqrt{m\ell}\)。

取 [ORDER](../spatial-third69/ORDER.md) 的最大频率二次速度 \(v\)，记 \(A_v=Dv\)。试变量可为纯高斯，或 [INPUT (F7)](../pressure-ghost70/INPUT.md) 任一种速度下的条件变换，
\[
 \begin{split}
    T_x\eta&=\eta+\tau\big(v(\eta)+A_v(\eta)x+\alpha P_H v(x)\big),
                    \qquad \alpha\in\{0,1\},\\
    y_x&=\tau R(x+T_x\eta),\qquad h_x=\tau R T_x\eta.
 \end{split}                                                       \tag{997}
\]
纯高斯取括号为零。每个有高输入的三次顶点都分配到高输出，且 \(A_v(\eta)x=A_v(x)\eta\)。所以 (997) 中的括号在 \(E_H\)。\(P_L y_x=\tau R x\) 逐点精确。

对任意指定 \(D>0\)，先取固定的八次球常数和多层约束常数足够大，再令 \(C_B\) 或固定 \(B\) 足够大，最后 \(m\) 足够大。存在只依 \(\eta\) 的紧支撑 Lipschitz 截断 \(0\le\psi\le1\)，使
\[
 \begin{split}
     \Pr\{\psi\ne1\}+E|\nabla\psi|^2&\le C_D m^{-D},\\
    \eta\in\operatorname{supp}\psi\quad&\Longrightarrow\quad
       \sup_{|x|\le r_m}\tau\|P_H A_v(x+\eta)P_H\|<1/4,\quad
       y_x\text{ 对全低球满足 (994) 的三项场限制，均严格在内部。}
 \end{split}                                                       \tag{998}
\]
固定比例的主情形可同时加入 [JACOBIAN (980)](JACOBIAN.md)。若只使用 (973) 或高低乘积域与 (980)，并按 (989) 取 \(\delta_m>C_{a,A}B\tau r_m\) 以含全部低球，固定比例下 (998) 第一行可取 \(C e^{-c m}\)。本结论仅是试概率的估计，未把该试概率当作真实条件高模概率。

## 1　矩阵速度的基本界

给出 \(B\) 变化时也有效的证明。对任一支撑在 \(\kappa\le C t/m\) 且范数至多一的平移等变乘子 \(F_t\)，\(1\le t\le16m\)，有
\[
 \begin{gathered}
   \|A_v(d)\|\le C_a |d|,\quad
   E\|P_H A_v(\eta)P_H\|\le C_a m/\sqrt B,\qquad
   \|R\|_{2\to4}\le C_a,\qquad
   \|F_t R\|_{2\to\infty}\le C_a t/m,\\
   E v(\eta)=0,\quad E v(\eta)v(\eta)^*\preceq C_a I,\qquad
   \sup_j E\|(F_t R A_v(\eta)P_L)_{j,\cdot}\|_2^2
                                          \le C_a B^2\ell/m^2 .
 \end{gathered}                                                     \tag{999}
\]
\(j\) 表单边单色分量。最后三项即使 \(F_t=I\) 也成立，行范数部分用 \(t\ge 4m\)。以下常数允许依 \(F_t\) 的统一支撑倍数。\(R\) 的界由 (987)、去常值 Sobolev 及有限和 \(N^{-1}\sum_{0<\kappa\le C t/m}\kappa^{-2}\le C_a t^2/m^2\) 得到。

按 [OUTPUT (1)–(4)](../spatial-pressure68/OUTPUT.md)，正交频率坐标中输出 \(p\)、输入 \(q,r\) 的速度系数只在 \(p=q+r,\ \kappa_p\ge\max(\kappa_q,\kappa_r)\) 非零，且至多 \(C_a/(\sqrt N\kappa_q\kappa_r)\)。证明只需每腿 \(R\) 付 \(C_a/\kappa\)，面三次项有一阶差或 \(O(1/m)\) 的背景，故适用于 (987)。两个输入取傅里叶分量绝对值后各除以 \(\kappa\)，在空间取四次范数，输出测试向量取二次范数。去常值 Sobolev 给第一项。固定输出时，行方差上端为
\[
    \frac{C_a}N\sum_{\substack{q+r=p\\
               \kappa_q,\kappa_r\le\kappa_p}}\kappa_q^{-2}\kappa_r^{-2}
    \le \frac{C_a}{N\kappa_p^2}
                  \sum_{0<\kappa_q\le\kappa_p}\kappa_q^{-2}\le C_a.
\]
两输入至少有一项不小于 \(\kappa_p/2\)。中心化由平移等变且无常值模得到，故只需两次交叉配对。删去低输入后同样。动量块有固定重数，左协方差与平移对易，故给出 (999) 的速度方差和相同的导数左方差上端。固定输入 \(q\)，对输出求列方差至多 \(C_a\kappa_q^{-2}\)。对 \(Z=P_H A_v(\eta)P_H\) 取实对称膨胀 \(\mathcal Z\)，则由以上两份方差及 \(\kappa_q\ge B/m\)，
\(\operatorname{Tr}(E\mathcal Z^2)^4\le C_a N(m/B)^4\)。
线性 Gaussian 矩阵分部积分给 \(E\operatorname{Tr}\mathcal Z^8\le7^4\operatorname{Tr}(E\mathcal Z^2)^4\)。确实对 \(\mathcal Z=\sum\eta_j C_j\)，分部积分的七项在 \(\mathcal Z\) 的本征基中按幂次的加权算术平均各由 \(E\operatorname{Tr}(\sum C_j^2)\mathcal Z^6\) 控制，再用迹及概率 Hölder。开八次根给 (999) 第一行的期望。

最后对列方差再插入 \(R\)。按 [INPUT (F9)](../pressure-ghost70/INPUT.md)，每个 \(q\) 块至多
\[
          \frac{C_a}{N\kappa_q^2}
            \sum_{p=q+r,\ p,r\ne0}\kappa_p^{-2}\kappa_r^{-2}
                    \le C_a \ell\,\kappa_q^{-2}.
\]
用两份倒四次和的 Cauchy 即得。对低输入 \(q\) 求和再除以 \(N\)，得到 \(C_a\ell B^2/m^2\)。可除以 \(N\) 的原因是 \(\eta\) 的律及所有投影与扭转平移相容，故逐起点对全部方向和颜色求和后的期望相同。这给 (999) 最后一项，避免对上确界直接付 \(B^2\) 的维数平方根。

## 2　整个低球共用的八次及低通约束

记 \(g_x=M_{4B}y_x,\ u_x=(I-M_{4B})y_x\)。令 \(\rho_m=\tau r_m\)，对固定比例的另一种低球也同样记。由 (999) 及 \(v(x)\) 的输出仅在 \(\kappa\le2B/m\)，有
\[
 \begin{split}
 E\sup_{|x|\le r_m}\|h_x\|_8
   &\le C_a\tau N^{1/8}
       \big(1+\tau+\rho_m B\sqrt\ell/m+
                           \tau B r_m^2/m\big),\\
 E\sup_{|x|\le r_m}\|g_x\|_4
   &\le C_a\big(\rho_m+\tau B+\tau^2 B
                          +\tau^2 r_m B\sqrt\ell+\rho_m^2\big).
 \end{split}                                                       \tag{1000}
\]
第一式逐边取八阶矩，再对位置求和。高斯线性与中心二次式的固定阶矩均由各自二次矩开根控制。对 \(x\) 线性项先取该行低输入的二范数乘 \(r_m\)，用 (999) 末式，对向量高斯先对坐标平方用 \(L^4\) 三角不等式。纯低二次项用
\(\|R P_H v(x)\|_\infty\le C_a B r_m^2/m\)。
第二式对固定 \(x\) 的纯低部分直接用 \(R:2\to4\)，对随机部分取 \(t=4B\)，逐边四阶矩后乘 \(N^{1/4}\le C_A m\)。在 (991) 下，\(\tau B r_m^2/m=O(K^9\ell/m)=o(1)\)，\(\tau B\sqrt\ell=o(1)\)，\(B/r_m=o(1)\)，其余同样较小。固定 \(B,r_m=m^{11/20}\) 时也成立。因此两式上端分别为 \(C_a\tau N^{1/8}, C_a\rho_m\)。对 \(y_x\) 的整八次范数再用 (994) 后的低部分界即可。

对 \(u_x\)，低线性和纯低二次均被 \(I-M_{4B}\) 消去。在所有 \(O_A(N\ell)\) 个位置、方向、颜色及层次上，取 \(F_t=M_{2t}(I-M_{4B})\)，以 (999) 及并集得除去概率至多 \(C_D m^{-D}\) 同时有
\[
 \sup_{|x|\le r_m}
        \|M_{2t}u_x\|_\infty
    \le C_{a,D}\left(
       \tau t\sqrt\ell/m+\tau^2 t\ell/m+
                              \tau^2 r_m B\ell/m\right).            \tag{1001}
\]
线性高斯取 \(C_D\sqrt\ell\) 倍均方根。中心二次式取 \(C_D\ell\) 倍，由对角化为 \(\sum\lambda_j(\eta_j^2-1)\) 后对 \(|s|\le c/\|\lambda\|_2\) 用对数矩母函数上端 \(C s^2\|\lambda\|_2^2\)。高斯向量长度可取 \(C_D\sqrt\ell\) 倍均方根，因各坐标平方和的 \(p\) 次矩开根至多 \(C p\) 倍期望。第三项已计行方差自身的 \(\sqrt\ell\)。对 \(t\le B\) 左边恰为零。对 \(t>B\) 乘 \(m/\sqrt t\)。前两项合计 \(O_{a,D}(\epsilon)\)，第三项除以 \(\epsilon\) 后至多 \(C_{a,D}\rho_m\sqrt B\sqrt{\ell/m}=o(1)\)。故 (994) 最后一项可在任意指定多项式精度下使其严格成立。

固定比例时，(980) 的硬投影也可直接用 (999) 取 \(F_t=\mathbf1_{0<\kappa<B'/m}\)，\(t=B'=m^{1/12}\)。随机项按 (1001) 的三项上端，另加来自低输入的 \(C_a(B\rho_m+B\rho_m^2)/m\)。乘 \(m\) 后总和为 \(o(m^{-1/24})\)。

## 3　截断及其 Fisher 费用

先限制到开凸集
\[
           \mathcal O=\{\tau\|P_H A_v(\eta)P_H\|<1/8\}.
\]
由 (999)，左侧随机量的期望至多 \(C_a K/\sqrt B\)，Lipschitz 常数至多 \(C_a\tau\)。取 \(C_B\) 或固定 \(B\) 足够大，期望小于 \(1/64\)，故超过 \(1/32\) 的概率 \(O(e^{-c_a/\tau^2})\)。使用的高斯集中可按 [TRIAL §1–2](../spatial-pressure68/TRIAL.md) 的对数 Sobolev 和指数测试直接得到。若还需整个 \(\tau\|A_v(\eta)\|\le C_a K\)，同法按 (999) 第一行未去低列的版本加一项即可。对 \(|x|\le r_m\)，\(\tau\|A_v(x)\|\le C_a\rho_m=o(1)\)，故 \(\mathcal O\) 上 \(\|D_\eta T_x-I\|<1/4\)。在这个凸集内 \(T_x\) 单射且逆导数至多 \(4/3\)。

在 \(\mathcal O\) 上，\(\sup_x\|y_x\|_8,\ \sup_x\|h_x\|_8,\ \sup_x\|g_x\|_4\) 的 Lipschitz 常数至多 \(C_a\tau\)，由 (999) 中的 \(2\to4\) 上端。对 \(\sup_x\mathcal M(u_x)\)，逐层用 (999) 的 \(2\to\infty\)，得到 \(C_a\tau\sqrt m\)。对 (980) 左侧则是 \(C_a\tau B'\)。这些函数从 \(\mathcal O\) 作同常数延拓，(1000)、(1001) 及 Markov 保证延拓中位数分别小于所取阈值的四分之一，所需阈值仅需乘固定常数。取每个函数从阈值一半到四分之三的线性过渡截断相乘，另将 \(\mathcal O\) 的定义量从 \(1/32\) 到 \(1/16\) 截断。高斯集中给前三个量的过渡概率至多 \(C e^{-c m}\)，因为阈值与 Lipschitz 常数之比分别至少为 \(c N^{1/8}\) 及 \(c r_m\)。多层量该比至少为 \(c C_*\sqrt\ell\)，可使过渡概率小于任意指定负幂。固定比例时 (980) 的比至少 \(c m^{7/8}\)，费用更小。截断乘积的梯度几乎处处只在过渡带非零，各项梯度由 Lipschitz 常数除以阈值的固定倍控制，均一致有界。这证明 (998) 的概率及梯度项。紧支撑由 \(x=0\) 时 \(|T_0\eta|\ge3|\eta|/4\)、八次范数限制和每个固定格上的 \(R\) 单射得到。

由此可用 \(\psi^2 d\gamma_H/E\psi^2\) 经 \(T_x\) 推前的真实试分布。任一低输入共用同一个截断，未改变低坐标，也没有在不同 \(x\) 上为一次试计算重新抽取高场。若只需固定比例的高斯及二次变换，删去 (994) 的两项平滑限制，只保留 (980) 或更少的限制即得指数小尾版本。
