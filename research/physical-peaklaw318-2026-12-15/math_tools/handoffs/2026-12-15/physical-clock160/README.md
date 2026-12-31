# 第 160 轮　同一批号在所有宽度上的条件 KL

2026-12-17，式号 CF。接 [FO1–24](../physical-fisher159/README.md) 与 [MS20–36](../physical-multiscale149/README.md)。下面给有限格推导。先把尺度作为任意概率权加在费用上，再对每个号单独去掉权重。各号可用不同的最优权重，最后仍组成一张输出表，正号的闭支撑两两不交。

## 1　输入和结论

沿用 [原历史](../../2026-12-12/physical-rg83/INPUT.md)、[普通 S1](../physical-spectra116/RECORDS.md) 无界子列、[B1、B11](../physical-bands140/README.md) 和 [CY23 后切向比较](../physical-cylinder148/README.md)。基本表示 \(SU(2)\) 原各向同性单面 Wilson，正边概率 Haar、反向取逆，\(\rho=Z^{-1}\exp[-\beta\sum_p(1-\operatorname{Re}\operatorname{tr}U_p/2)]\,dU\)，\(\beta>0\)。保留指定相接口、全 Gauss 热迹、共同四体积减法和真实整数时步。\(u=2^nu_0,\ X=K_n(1)^2/K_n(2)\to\infty\) 在空间 \(u(4,8,32)\) 定义，工作圆为同史四边 \(16u\)，\(L=16u/a\) 为整格周长。先固定有限物理前缀、几何与误差，再取充分晚的外盒和各自充分细的相容裸格共同提取，最后增长物理层。

\(A,A'\) 为 FO1 在时间 \((-2u,2u),(6u,10u)\) 两对完整空间片上的同一规不变硬号。对均匀全格平移 \(\tau\)，
\[
 M=X+O(1),\quad \rho(A=j)\in[3/(4M),5/(4M)],\qquad
 \epsilon=\rho(A\ne A')+E_\tau\rho(A\circ\tau\ne A)\le C/X . \tag{CF1}
\]
可取平移多数票 \(I_{\rm vote}\)（并列取最小），或再取 \(I=\min_{\gamma\in\Gamma}I_{\rm vote}\circ\gamma\)，其中 \(\Gamma\) 由四向中心翻转与超立方点群生成，前一种只用平凡群。中心翻转移动割缝只差点规变。\(I\) 对这些变换及平移不变，\(\max_j\rho(I=j)\le C/X\)。不假设换轴逐号恒等。

\(D_R(x)\) 收取两端都在以 \(x\) 为心、最大环距不超过 \(R\) 的立方内的正边。写 \(P_D=E_\rho[\cdot\mid U_{D^c}],\ Q_D=1-P_D,\ d_D(f)=E_\rho[f\log(f/P_D f)]\)，\({\cal F}(f)=E_\rho|\nabla\sqrt f|^2\) 按积单位三球度量。零端按 FO 约定。下面的 \(C,c\) 无宽度种数、\(L,\beta,X\) 依赖。

**一张表。** 存在光滑不变概率向量 \(w=(w_0,\ldots,w_M)\)，平方根光滑，正号 \(j\ge1\) 的闭支撑 \(S_j\) 两两不交。令 \(Y\mid U\sim w(U)\)。有
\[
\boxed{\begin{aligned}
 &\rho(w_I=1)\ge1-C\epsilon,\quad\max_y E_\rho w_y\le C/X,
     \quad I_\rho(Y:U)\ge\log X-O(1),\\
 &\beta^{-1}\sum_y{\cal F}(w_y)+\sum_e I_\rho(Y:U_e\mid U_{e^c})
                   \le C\epsilon/L^2,\\
 &\sum_y d_D(w_y)= I_\rho(Y:U_D\mid U_{D^c})
                \le C\epsilon(R/L)^6
 \qquad (D\subseteq D_R(x),\ 1\le R\le L/16).
\end{aligned}}\tag{CF2}
\]
**同一批。** 至少 \(cX\) 个正号同时满足下式。写 \(\alpha_j=E_\rho w_j,\ f_j=w_j/\alpha_j,\ \xi_j=f_j\rho,\ G_j=\{I=j,w_j=1\}\)。
\[
\boxed{\begin{aligned}
 &\xi_j(S_j)=1,\qquad \rho(G_j)\asymp\alpha_j\asymp\rho(S_j)\asymp X^{-1},
     \qquad \xi_j(G_j)\ge1-C/X,\\
 &0\le f_j\le CX,\qquad D(\xi_j\Vert\rho)=\log X+O(1),\\
 &\beta^{-1}{\cal F}(f_j)+\sum_e d_e(f_j)\le C/(XL^2),\\
 &d_D(f_j)\le (C/X)(R/L)^6\qquad(D\subseteq D_R(x),\ 1\le R\le L/16).
\end{aligned}}\tag{CF3}
\]
两式均同时遍历**全部**整数宽度、位置及子集。平凡群可再给 \(G_j\) 加上 \(A=j\)。因而 FO23 的同一支撑存活检验允许一条路径使用越来越多种宽度。§8 说明严格正版本与反向 KL 的范围。

证明分三步。第一步用有界重叠费用的随机分界控制任意加权方差。第二步让每个号的优化结果都逐点靠近同一线性预测。这样可以既逐号去权，又避免舍弃重叠支撑的代价。第三步利用原墙的读取范围，在任意大盒的条件纤维上保护正号与补号的零端。

## 2　局部平均的一项引理

把起点相同的四根出边合称一室，室距取四轴最大环距。一阶邻接的度有固定上端。给外部后互不相邻的室集条件独立。以下 \(P_B\) 也用于室集，以有限格正密度的积分版本为准。选非空室集 \(C_0\)，\(\theta(x)=\operatorname{dist}(x,C_0)\)，\(B_s=\{\theta\le s\}\)。固定 \(1\ll b<L/100,\ G=B_{2b}\)。对 \(0\le H\le1\) 置
\[
 e=\|Q_G H\|_2^2,\qquad
 {\cal P}H=b^{-1}\int_0^b P_{B_s}H\,ds .                       \tag{CF4}
\]
\(H\) 可读整场，范数含 \(\rho\) 积分。各二幂 \(1\le r\le b/4096\) 取极大 \(r\)-分离室网 \(Z_r\)，\(D_{rz}\) 为以 \(z\in Z_r\) 为心、半径 \(2r\) 的**室盒**。以下缩写 \(D=D_{rz}\)。任给非负 \(\lambda_r,\ \sum_r\lambda_r\le1\)。给定任意固定 \(\eta>0\)，存在 \(0\le K\le1\)，满足
\[
\begin{aligned}
 &\|K-{\cal P}H\|_\infty\le\eta,\qquad \|K-H\|_2^2\le C e,\\
 &K\ \text{不读 }B_0,\qquad
 \operatorname{osc}_J K\le\operatorname{osc}_J H+C R/b
                  \quad(J\text{ 为半径 }R\ge1\text{ 的任意室盒}),\\
 &\sum_{r,z}{\lambda_r\over r^2}\|Q_D K\|_2^2
     \le C\sum_{r,z}{\lambda_r\over r^2}\|Q_D H\|_2^2+C e/b^2 .
\end{aligned}                                                     \tag{CF5}
\]
常数允许依赖 \(\eta,L/b\)，应用时二者固定。振幅差按任意两份仅改该盒的场取上确界。\(K\) 只由 \(P_BH,\ B_0\subseteq B\subseteq B_b\) 作有限平均与连续标量截取，故保持点规不变性。§3–5 证明此引理。右侧保留原输入的费用，是因为这一步只消掉 \(B_0\) 内的读取。

## 3　一个窄带内的随机分界

固定 \(0\le u_*<u_*+d\le b\)。本节 \(u_*\) 是格距单位的分界参数。只用 \(r\le d/4096\) 且 \(\lambda_r>0\) 的网。对 \(i=(r,z,m)\)，\(m\ge0\) 为整数且 \(s_i=2^m r\le d\)，取 \(\phi_i\in[0,1]\)，在 \(D_{rz}\) 上为一，向外经距离 \(s_i\) 线性降到零，支撑在半径 \(3s_i\) 的球。定义
\[
 a_d=a_*(d/L)^4,\quad p_i=a_d\lambda_r 2^{-8m},\qquad
 H_Y(x)=\sum_i s_i Y_i\phi_i(x),\qquad
 B(t,Y)=\{x:\theta(x)\le u_*+t+H_Y(x)\}.                          \tag{CF6}
\]
\(a_*>0\) 为充分小的绝对常数。高起伏的横向支撑也相应放大。下文 \(Y_i\) 是辅助变量，与最终输出 \(Y\) 无关。

### 3.1　下降速度与跃升恒等式

各 \(Y_i\) 独立，是 \(N_i\) 个独立均匀 \([0,1]\) 变量的和，\(\Pr(N_i=n)=(1-p_i)p_i^n\)。任意函数与一阶导数都有界的光滑函数 \(g\) 满足
\[
 E[{\bf1}_{Y_i>0} g'(Y_i)]=p_i E[g(Y_i+1)-g(Y_i)] .             \tag{CF7}
\]
条件于 \(n\ge1\)，对最后一个均匀量积分即得。按 \(s_i\) 从大到小固定排序，同宽任意破同。令 \(n_i\) 为在 \(i\) 以前、支撑球与 \(i\) 的支撑球相交且 \(Y_j>0\) 的项数，\(v_i=2^{-1-n_i}\)。\(v_i\) 不读 \(Y_i\)，且每点
\[
               \sum_i {\bf1}_{Y_i>0} v_i\phi_i(x)\le1 .          \tag{CF8}
\]
因为在该点有贡献的第 \(h\) 项之前，至少有 \(h-1\) 项已被它数到。对任意按包含单增的有界室集函数 \(m(B)\)，有
\[
 \sum_i{p_i\over s_i}E\!\int_0^{d/2} v_i
  [m(B(t,Y+{\bf e}_i))-m(B(t,Y))]\,dt
                     \le\sup m-\inf m .                         \tag{CF9}
\]
把 \(m\) 写成各点阈值 \((u_*+t+H_Y(x)-\theta(x))_x\) 的逐坐标单增函数，先用非负光滑小核卷积，记复合为 \(g(t,Y)\)。CF8 给 \(\sum_i {\bf1}_{Y_i>0}(v_i/s_i)\partial_{Y_i}g\le\partial_tg\)。逐项用 CF7，再积 \(t\)。对每份 \(Y\) 只有有限个阈值时刻，故支配收敛给 CF9。此式用未限制的乘积律。它只算势的单次差，未假设许多独立大钟并开时有一致传播速度。

### 3.2　振幅和重叠的矩

取 \(a_*\) 足够小，则
\[
 \gamma=\Pr(\|H_Y\|_\infty\le d/16)\ge1/2,\quad
 \left\|1+{\operatorname{osc}_{J} H_Y\over R}\right\|_{L^p(Y)}
          \le C_p\quad(1\le p<\infty).                           \tag{CF10}
\]
这里 \(J\) 为任意半径 \(R\ge1\) 的室盒，振幅指函数在盒内的空间极差。还有
\[
 E[2^{p N(z,r)}]\le C_p,\quad
 N(z,r)=\#\{i:s_i\ge r,\ \operatorname{dist}(z,z_i)\le 10s_i,\ Y_i>0\}.
                                                                    \tag{CF11}
\]
确实相应指标的 \(p_i\) 之和至多 \(C a_d\sum_{r',m}\lambda_{r'} 2^{-4m}\le C a_d\)。每个 \(r'\) 网在半径 \(10\cdot 2^m r'\) 内至多 \(C2^{4m}\) 点。由独立性得 CF11。对任一如此计数的指标集，\(\sum_iY_i\) 也有固定小参数的指数矩 \(1+O(a_d)\)，因 \(Y_i\le N_i\)。特别其八次矩为 \(O(a_d)\)。

对 \(s_i\ge R\) 的项，以 Lipschitz 常数 \(1/s_i\) 乘 \(s_iY_i\)，用刚才的局部和即可。对每个 \(s=s_i<R\)，覆盖 \(J\) 只需 \(C(R/s)^4\) 个 \(s\) 球。每球上 \(\sum_{i:s_i=s}Y_i\phi_i\) 的上确界由该球附近的局部和控制。取并并积分指数尾，最大值的 \(L^p\) 范数至多 \(C_p(1+\log(R/s))\)。按二幂对 \(s/R\) 倍的这些数求和即得 CF10 的第二式。全圆上改用八次矩求并，得
\[
 \|\|H_Y\|_\infty\|_{L^8}\le
       C a_d^{1/8}\sum_{s\le d,\ {\rm 二幂}} s(L/s)^{1/2}
                         \le C a_*^{1/8}d .
\]
这证明接纳概率。\(a_d\) 中的四次幂专门照顾很窄的带，费用在 §5 吸收。

### 3.3　只对实际碰到分界的项计费

令 \(E^+\) 表示 CF10 的接纳条件平均，再取 \(t\) 均匀于 \([0,d/2]\)，两者一起记作 \(\mathbb A\)。每个被接纳的 \(B=B(t,Y)\) 都满足 \(B_{u_*}\subseteq B\subseteq B_{u_*+d}\)。称 \(D\) 碰界，如果 \(D\not\subset B\)，且与 \(B\) 相交或相邻，记指示为 \(C_D\)。置
\[
     h=\mathbb A P_B H,\quad
     h_D^{\partial}=\mathbb A [C_D P_BH] .
\]
给任何 \(J\) 如 CF10，若碰界，则 \(t\) 属于由 \(J\) 及一格邻域上 \(\theta-H_Y-u_*\) 的极值夹成的区间。长度至多 \(C R+\operatorname{osc}_{J^+}H_Y\)，故 \(\mathbb A C_J\le C R/d\)。

给 \(0\le a_0(U)\le1\)，要求它只读 \(B_{u_*+2d}\) 外部。在这个带上有
\[
\begin{split}
 \sum_{r\le d/4096,z}{\lambda_r\over r^2}
            E_\rho[a_0|Q_D h_D^\partial|^2]
 &\le {C\over a_d d^2}\,
        E_\rho[a_0|P_{B_{u_*}}H-P_{B_{u_*+2d}}H|^2].             \tag{CF12}
\end{split}
\]
只在碰界时可能有贡献的 \(D\) 均含于 \(B_{u_*+2d}\)。在 CF9 用
\[
 m(B)=E_\rho[a_0|H-P_{B\cap B_{u_*+2d}}H|^2],
\]
并限集合含 \(B_{u_*}\)，必要时先并上 \(B_{u_*}\)。势差上端恰为 CF12 右侧的期望，按加权条件正交。接纳且碰界时，取最小可用 \(m\) 使
\(s_i\ge 10r+\operatorname{osc}_{D^+}H_Y\)，其中 \(i=(r,z,m)\)。右端小于 \(d/2\)，一定有此二幂。跳后 \(B(t,Y+{\bf e}_i)\supset B\cup D\)，所以
\[
       E_\rho[a_0|Q_D P_B H|^2]\le
         m(B(t,Y+{\bf e}_i))-m(B) .                              \tag{CF13}
\]
这是 FO7 的带权版本，跳后无需仍被接纳。

在 \(\mathbb A\) 上对 \(Q_D h_D^\partial\) 作带权 Cauchy，碰界时用刚选的 \(i\)，一因子为
\[
 E\!\int_0^{d/2}{\bf1}_{\rm 接纳} C_D\,{s_i\over p_i v_i}\,dt
                                \le {Cr^2\over a_d\lambda_r}.       \tag{CF14}
\]
因为 \(s_i/r\le C Z,\ Z=1+\operatorname{osc}_{D^+} H_Y/r\)，可用时长至多 \(Cr Z\)，且 \(v_i^{-1}\le 2^{1+N(z,r)}\)。用 CF10–11 控制 \(E[Z^{10}2^{1+N(z,r)}]\)。另一因子为带 \(p_iv_i/s_i\) 的 CF13 增量积分。每个 \(i\) 只属一个 \(D\)，故放回未接纳的项和未被选中的非负增量后，按 CF9 求和即可。平均的平方另带 \(4/(\gamma^2d^2)\)，得 CF12。

## 4　逐层限制与两端条件概率

取 \(N_n=64^n,\ d_n=b/N_n\)，令 \(J\) 为首个满足 \(d_J<4096\) 的指标。划分 \([0,b]\) 为 \(N_n\) 段。\(n<J\) 的第 \(k\) 段取 §3 的 \(u_*=kd_n,\ d=d_n\)，记所得 \(h\) 为 \(h_{nk}\)，\(0\le k<N_n\)。定义
\[
       H_n=N_n^{-1}\sum_k h_{nk},\qquad H_J={\cal P}H .            \tag{CF15}
\]
每段还可作确定平均 \(h^0_{nk}=d_n^{-1}\int_{kd_n}^{(k+1)d_n}P_{B_t}H\,dt\)，其段均值总是 \(H_J\)。

从 \(K_J=H_J\) 倒推，令
\[
 \delta_n=\delta_*4^{-n},\quad 0<\delta_*\le\min(\eta/2,1/8),\qquad
 K_n=\operatorname{med}(K_{n+1}-\delta_n,H_n,K_{n+1}+\delta_n).
                                                                    \tag{CF16}
\]
取 \(K=K_0\)。中位数把 \(H_n\) 截在给定区间内。各步保持 \([0,1]\) 且对两个输入按最大范数为 1-Lipschitz。于是 \(\|K-H_J\|_\infty\le\sum_n\delta_n\le\eta\)。若第 \(n\) 步发生严格截取，必有
\[
 {\cal E}_n=\{|H_n-H_J|> \delta_n/2\},                             \tag{CF17}
\]
因为 \(\sum_{\ell>n}\delta_\ell=\delta_n/3\)。这个判据只看第 \(n\) 级与**同一确定平均**，避免向更细层追溯。

写 \(\mathcal A_t=\sigma(U_{B_t^c})\)。对固定 \(n\)，
\[
 X_k=h_{nk}-h^0_{nk},\quad |X_k|\le1,\quad
 X_k\in\mathcal A_{kd_n},\qquad E[X_k\mid\mathcal A_{(k+1)d_n}]=0,\qquad
             \sum_k\|X_k\|_2^2\le4 e .                           \tag{CF18}
\]
前三项来自嵌套两端，末项用每项减去 \(P_{B_{(k+1)d_n}}H\)，再按两端正交增量求和。沿 \(k\) 递减方向是鞅差。

以下记 \(t_n=N_n\delta_n/8,\ q_n=C\exp(-cN_n\delta_n^2)\)，可统一增大 \(C\)。对任何连续段号集合 \(J'\) 的和 \(S\)，给最外端 \(\mathcal A_{(\max J'+1)d_n}\) 时
\[
             \Pr(|S|\ge t_n\mid\mathcal A_{(\max J'+1)d_n})\le q_n,
       \qquad \Pr(|S|\ge t_n)\le C_{\eta} e\,q_n .                 \tag{CF19}
\]
第一式用 \(E[e^{s X_k}\mid\text{前面}]\le\cosh(s)\le e^{s^2/2}\)，再取 \(s=t_n/N_n\) 及负号。第二式在部分和首次达到模 \(t_n/2\) 时停。由正交与停下平方期望的上界，到达概率至多 \(16e/t_n^2\)。当 \(t_n\ge4\)，此时模至多 \(t_n/2+1\)，还须再走至少 \(t_n/4\)，对剩余段条件使用第一式的证明。小 \(t_n\) 直接用二阶界，并用 \(t_n\ge\delta_*/8\)（可固定 \(\delta_*=\min(\eta/2,1/8)\)）。特别
\[
       \Pr({\cal E}_n)\le C_\eta e\, q_n,\quad
       \sum_n N_n^p q_n<\infty \quad(p\text{ 任意固定}).           \tag{CF20}
\]
后式因 \(N_n\delta_n^2=\delta_*^2 4^n\)。\(H_0\) 与 \(H\) 的均方差至多 \(e\)，第零步没有截取时 \(K=H_0\)，结合 CF20 得 CF5 第一行。

对于室盒 \(J_0\) 半径 \(R\)，若 \(J_0\subset B\)，\(P_BH\) 不读该盒。若不相交也不相邻，给定外部的 \(B\) 条件核不读 \(J_0\)，振幅差至多原值。其余只在碰界时付一。可能碰界的段数至多 \(C(1+R/d_n)\)，每段的平均碰界率至多 \(\min(1,CR/d_n)\)。故每一级 \(H_n\) 都满足 CF5 的振幅差界，确定平均同理。中位数按最大范数收缩，常数不随级数累加。所有平均均不读 \(B_0\)。

## 5　截取后的方差

令 \(U,V\) 为给 \(D^c\) 后条件独立的两根，\(\Delta f=f(U)-f(V)\)。按 CF16 的最大范数收缩，对于任一对场，
\[
 |\Delta K|^2\le \max_{0\le n\le J}
       |\Delta H_n|^2 {\bf1}_{T_n},\quad
 T_0=\Omega,\qquad T_n={\cal E}_{n-1}(U)\cup{\cal E}_{n-1}(V)
                         \quad(n\ge1).                            \tag{CF21}
\]
确实只要某步两端都没截取，就无需再向里追。以下统一用 \(\frac12 E|\Delta f|^2=\|Q_D f\|_2^2\)。

**宽过当前分段的项。** 对 \(r>d_n/4096\) 的项直接用 \(|\Delta H_n|\le1\)。\(n=0\) 不会出现，\(n=J\) 全属此类。每级按 CF20、网点数 \(C(L/r)^4\) 与 \(\sum\lambda_r\le1\)，费用至多
\[
           C e\, q_{n-1} L^4/d_n^6 .                             \tag{CF22}
\]
求和得 \(C e/b^2\)，常数依赖固定 \(L/b,\eta\)。

其余固定 \(n<J,\ r\le d_n/4096\)，写 \(d=d_n,\ N=N_n\)。把 \(H_n\) 对每个 \(D\) 分成三项，按 \(B\supset D\)、\(B\) 远离 \(D\)、碰界分开平均，各项仍用原归一。第一项的变化为零。

**远离的项不能按级重复收费。** 令 \(W=Q_D H\)，\(H_n^{\rm far}\) 表示远离项，\(a=\min_{x\in D^+}\theta(x)\)，其中 \(D^+\) 加一层室。按条件独立 \(Q_D P_B H=P_B W\)。取共同参照
\[
       W^*=b^{-1}\int_0^{\min(a,b)}P_{B_s}W\,ds .
\]
在 \((k+1)d<a\) 的段，远离是必然，随机平均与确定平均的 \(L^2\) 差至多 \(2\|P_{B_{kd}}W-P_{B_{(k+1)d}}W\|_2\)。在 \(kd\ge a\) 的段，远离不可能。剩余至多两段付 \(2\|W\|_2\)。于是
\[
 \|Q_D H_n^{\rm far}-W^*\|_2\le C N^{-1/2}\|W\|_2,\quad
 E\max_{n:\,r\le d_n/4096,\ n<J}|\Delta H_n^{\rm far}|^2
                              \le C\|W\|_2^2 .                    \tag{CF23}
\]
第一式用两端差的平方和正交，第二式在两根上用 \(\Delta Q_D f=\Delta f\)，先保留 \(\Delta W^*\) 再对误差平方求和。空最大值取零。这样 CF5 右侧的原费用只付常数倍。

**碰界项。** 固定 \(D\) 时只有有界多个 \(k\) 可能碰界。故对 \(H_n^\partial\) 的变化平方可用 \(C/N^2\) 乘各段变化平方之和。记 \(J_{kD}=h_{nk,D}^\partial\)，即 §3.3 的部分平均。无 \(T_n\) 限制时，CF12 对 \(a_0=1\) 给出
\[
  \sum_{r\le d/4096,z}{\lambda_r\over r^2}
             \sum_k E|\Delta J_{kD}|^2
                \le C e/(a_d d^2) .                             \tag{CF24}
\]
这是因每段右端跨到 \(kd+2d\)，各单段正交增量至多付两次。第零级用此式已足。

当 \(n\ge1\) 时，取上一级 \(n-1\) 中含第 \(k\) 段的父段。对 CF18 在父级的和去掉该父段及左右各一段，所去的和模至多三。\(T_n\) 要求一根的全和模超过 \(N_{n-1}\delta_{n-1}/2\)。因此除固定有限个小 \(n\) 外，至少一根的更内侧之和或更外侧之和模达到 \(t_{n-1}\)。小 \(n\) 可直接用 CF24，并增大常数。两根对称，以下只写第一根。

* 更外侧事件 \(A^+\) 只读 \(B_{kd+2d}\) 外。由 CF19，\(\rho(A^+)\le C_\eta e q_{n-1}\)。在该段对 CF12 取 \(a_0={\bf1}_{A^+}\)，右侧的加权期望至多 \(\rho(A^+)\)，因为 \(H\in[0,1]\)。且在碰界的盒上 \(A^+\) 由 \(D^c\) 决定，可将 \(E[{\bf1}_{A^+}|\Delta J_{kD}|^2]\) 换成两倍带权方差。所有 \(D\) 共用这一事件。对 \(k\) 相加至多多出 \(N\) 倍。
* 更内侧事件 \(A^-\) 在给 \(\mathcal A_{kd-d}\) 后概率至多 \(q_{n-1}\)，由 CF19 第一式和条件塔式。没有内侧段时取空。碰界时 \(D\) 的一阶邻域与 \(B_{kd-d}\) 不交，因为 \(B\supset B_{kd}\)、\(D\not\subset B\) 且 \(4r+1<d\)。\(J_{kD}\) 不读 \(B_{kd}\)，给 \(U\) 积掉 \(V\) 所得的 \(E[|\Delta J_{kD}|^2\mid U]\) 只读 \(B_{kd-d}\) 外部，条件核也只加一层。因此这一项在 CF24 上乘 \(q_{n-1}\) 即可。

综上，第 \(n\) 级在 CF21 的碰界费用至多
\[
         {C(1+N)q_{n-1}\, e\over N^2 a_d d^2}
               \quad(n\ge1).                                      \tag{CF25}
\]
按 \(a_d^{-1}=a_*^{-1}(L/b)^4N^4\)、\(Nd=b\) 与 CF20 求和。合并 CF22–25 得 CF5。这里外侧与内侧用了相反方向的条件论证，只用截取的无条件小概率乘一个未加权方差一般不合法。

## 6　在原圆上覆盖、逐号去掉权重

令 \(F=e_{\min_{\gamma} A\circ\gamma}\)。它只读各轴在 \(\pm L/8\) 处的整片及至多一格邻域。写 \(I_j={\bf1}_{I=j}\)。有
\[
      \sum_j E_\rho|F_j-I_j|^2\le C\epsilon .                      \tag{CF26}
\]
确实 \(\rho(I_{\rm vote}\ne A)\le2 E_\tau\rho(A\circ\tau\ne A)\)，按有限群求并即可。任一平移的 \(F\) 也有此式。

固定足够大的 \(m_0=2^{24}\)，令 \(b=L/m_0\)。每轴在 \(h b\) 最近的格点布心，\(0\le h<m_0\)。四维网心按四个 \(h\) 模八分 \(g=8^4\) 色。每色的 \(C_0\) 为该色全部半径 \(b\) 室盒的并。CF4 的 \(G\) 含于同色半径 \(3b\) 盒的并，后者互不相邻。每个 CF5 的网盒 \(D_{rz}\) 都完全落在某一色的 \(C_0\) 内。均在 \(L\) 充分大时使用，不需 \(m_0\mid L\)。

对每个半径 \(3b\) 的网心盒 \(B\)，选一个确定平移的 \(F^B\) 只读 \(B^c\)，可令四轴的墙都在离该盒中心至少 \(L/8-O(1)\) 处。记
\[
   e_j= E_\rho|F_j-I_j|^2+\sum_B E_\rho|F^B_j-I_j|^2,\qquad
                   \sum_j e_j\le C\epsilon .                    \tag{CF27}
\]
盒数虽大却为绝对常数。于是对每色 \(G\)
\[
 \|Q_G F_j\|_2^2\le\sum_{B\text{ 同色}}\|Q_B F_j\|_2^2\le C e_j .
\]
第一步按给 \(G^c\) 后的条件积，亦可对可交换的分量投影同时对角化。

固定 \(j\) 与任意尺度概率权 \(\lambda\)，从 \(H=F_j\) 起按色依次作 CF5，取 \(\eta=\eta_0/g\)，\(\eta_0>0\) 为下节选定的小常数。记终值 \(Z_j^\lambda\)。每步有
\(\|Q_G H\|_2\le\|H-F_j\|_2+\|Q_G F_j\|_2\)，按 CF5 第一行和固定色数归纳，步前步后到 \(F_j\) 的均方差均为 \(O(e_j)\)。对于费用，只在已经完整落过某一色 \(C_0\) 的网盒上累积。新落入的网盒费用为零。旧网盒仍可用 CF5 **只在这些盒上求和**，因为 CF23 逐盒成立，CF22、24、25 的非负费用直接放大到全部。故
\[
 \sum_{r,z}{\lambda_r\over r^2}\|Q_{D_{rz}} Z_j^\lambda\|_2^2
              \le C e_j/L^2 .                                     \tag{CF28}
\]
任意半径 \(R\le b/4096\) 的室盒也有完整落入某一色的一步，从该步起用 CF5 的振幅差界。更大的盒直接用一。故 \(\operatorname{osc}_{D_R(x)}Z_j^\lambda\le C R/L\)，这里也允许整个室盒。令
\[
           Z^*={\cal P}_g\cdots{\cal P}_1F .
\]
每个 \({\cal P}\) 为相应颜色的 CF4，保持单纯形。按上确界收缩和 CF5 的第一项，**每个** \(Z_j^\lambda\) 都逐点满足 \(|Z_j^\lambda-Z^*_j|\le\eta_0\)。

还有一个统一的读取范围。一次 \(P_B\) 中 \(B\) 分成各个同色半径 \(2b\) 的盒内部分。它们互不相邻，没碰到原读取集的部分积分掉即可。碰到的部分至多将原读取集向外扩大 \(4b+1\)，其中一格给外邻域。条件核的正密度版本可对每点这样取。所有截取与平均也满足此界。故 \(Z_j^\lambda,Z^*\) 都只读各轴 \(\pm L/8\) 各自 \(1+g(4b+1)\) 的邻域。

**每列单独用凸性。** 把有限个实数
\[
         {\cal E}_r(Z)=r^{-2}\sum_z\|Q_{D_{rz}}Z\|_2^2
\]
排成一向量。CF28 对每个概率权都给一候选。每个 \(\lambda\) 的候选在它的一个开邻域内仍有加权上端 \(2C e_j/L^2\)，先取有限子覆盖。若 \(e_j=0\) 直接取全正权的候选。其余情形，这些费用向量的凸包必碰到所有坐标 \(\le 2C e_j/L^2\) 的下方闭正交域。否则严格分离给一个非负法向，归一后与覆盖矛盾。取同样的有限凸组合于读数，平方凸性给一个 \(Z_j\)，同时有
\[
 \max_r{\cal E}_r(Z_j)\le C e_j/L^2,\quad
 E_\rho|Z_j-I_j|^2\le C e_j,\quad
 |Z_j-Z_j^*|\le\eta_0,\quad
             \operatorname{osc}_{D_R(x)}Z_j\le C R/L .            \tag{CF29}
\]
每个 \(Z_j\in[0,1]\)，无须假定它们的和等于一。这里共同的 \(Z^*\) 和 CF16 负责后面的互斥性。若直接各取 MS35 的预解，例外场上列和可能失控。

按 [FO12–13](../physical-fisher159/README.md) 对每列和 \(Z^*\) 作同一次单边扩散分色扫 \(T\)，得 \(V_j=T Z_j,\ V^*=T Z^*\)。每色各边热时 \(1/\beta\)，至多 \(q=19\) 色。需要的性质是 \(T\) 保 \(\rho\)、保常数和正性，\(Q_D\) 的平方范数与振幅差可回溯到向外扩 \(q+2\) 的盒，且
\[
 E_\rho|\nabla T Z_j|^2\le C\beta\sum_e\|Q_e Z_j\|_2^2 .
\]
这是 FO13 的逐边重置和有界共面度估计。对有界可测输入也成立，先在 \(L^2\) 逼近。每条边恰更新一次，条件单边热核对输入输出与外参数光滑，故整扫有光滑积分核。终值与 \(V^*\) 仍相差至多 \(\eta_0\)，仍只读
\[
       {\cal W}=\bigcup_{\nu=1}^4
          \{\text{起点第 }\nu\text{ 坐标到 }\{\pm L/8\}
                           \text{ 的环距}\le L/256\}.              \tag{CF30}
\]
从 CF29 的 \(r=1\) 和每只小网盒含有界根原边，得 \(\sum_e\|Q_e Z_j\|_2^2\le C e_j/L^2\)。单边核满足 \(\|(1-K_e)Z_j\|_2\le\|Q_e Z_j\|_2\)。同色核可交换且正收缩，\((1-\prod K_e)^2\preceq \sum_e(1-K_e)^2\) 一般不可用，但 \(1-\prod K_e\preceq\sum_e Q_e\) 且平方不大于自身。按色望远镜，得 \(\|V_j-Z_j\|_2^2\le C e_j/L^2\)。于是
\[
\begin{aligned}
 E|V_j-I_j|^2&\le C e_j,\quad E|\nabla V_j|^2\le C\beta e_j/L^2,\qquad
 \operatorname{osc}_{D_R(x)} V_j\le C R/L ,\\
 E_{\tau,\gamma}\|Q_{D_R(x)}(V_j\circ\tau\gamma)\|_2^2
                              &\le C e_j(R/L)^6 .                 \tag{CF31}
\end{aligned}
\]
末式对 \(R+q+3\le b/8192\) 取刚覆盖它的二幂 \(r\le b/4096\)。经平移，扩大的室盒每次落入一个网盒，每网盒至多用 \(Cr^4\) 次，除以 \(L^4\) 后用 CF29。较大的 \(R\) 用 \(\|Q_{D_R(x)}I_j\|_2^2\le C e_j\) 的**平移平均版**即可。为看清这一点，固定 \(x\) 取一份 \(F^B\) 把墙移到各轴与 \(x\) 距至少 \(L/8-O(1)\) 处（能覆盖 \(L/16\)），或取网心最接近 \(x\) 的上文网心盒，事先按这个余量选平移。于是 \(F^B_j\) 只读该盒外部，CF27 甚至给逐点位的均方上端。这里与以下的 \(E\) 未标底律时均含原 \(\rho\) 积分，\(E_{\tau,\gamma}\) 仅指有限群平均。

## 7　避开任意一只大盒的读法

记 \(\mathscr T=\{\tau\gamma\}\) 的均匀作用，规变等价的作用按商理解。设 \(T_x\subset\mathscr T\) 为把 \(x\) 移到各轴坐标与 \(\pm L/8\) 都相距超过 \(L/16+L/256+2\) 处的变换。于是 \(g'\in T_x\) 时 \(V_j\circ g'\) 完全不读 \(D_{\lfloor L/16\rfloor}(x)\)。有绝对常数 \(\kappa>0\)，可取 \(1/64\)，使
\[
          \Pr_{\mathscr T}(T_x\cap T_y)\ge\kappa\quad\text{对所有 }x,y.
                                                                    \tag{CF32}
\]
固定点群像，每条轴最多排掉四段，每段相对长至多 \(2(1/16+1/256)+O(1/L)\)，余长四次方给结论。把变换再右乘平移或群像只置换这些集合，中心割缝按规变取商。

取 \(\eta_0=\kappa/100\)。设
\[
 v_{jx}=\mathop{\rm avg}_{g'\in T_x} V_j\circ g',\qquad
 s_j=\omega^{-1}\log\big(L^{-4}\sum_x e^{\omega v_{jx}}\big),
 \qquad \omega=100\log(L^4)/\kappa .
\]
则 \(\max_x v_{jx}-\kappa/100\le s_j\le\max_x v_{jx}\)。每个 \(s_j\) 光滑且不变。取 \(a_0=1-\kappa/4,\ a_1=1-\kappa/8\)，按 FO16 的平滑阶跃 \(\ell\) 将 \(a_0\) 以下取零，\(a_1\) 以上取一。具体令 \(b_0(x)=e^{-1/x}\) 于 \(x>0\)，其余为零，
\[
 \ell(x)={b_0(x-a_0)^2\over b_0(x-a_0)^2+b_0(a_1-x)^2},
 \qquad w_j=\ell(s_j),\qquad w_0=1-\sum_{j\ge1}w_j .              \tag{CF33}
\]
若 \(j\ne l\) 且 \(s_j,s_l\ge a_0\)，选各自达到最大值的 \(x,y\)。在交集上由单纯形 \(V^*\) 及每列的点态误差，
\[
 (1-2\eta_0)\kappa
 \le E_{g'}[{\bf1}_{T_x\cap T_y}(2-V_j\circ g'-V_l\circ g')]
 \le 2(1-a_0).
\]
矛盾。故正号闭支撑两两不交。任意固定正次幂的 \(\ell\) 及 \(1-\ell\) 都光滑且 Lipschitz，\(w_0^p=1+\sum_j[(1-w_j)^p-1]\) 对 \(p>0\) 成立。

**每个号的可变纤维。** 令 \(\Delta_j(U)=E_{g'}|V_j(g'U)-I_j(U)|^2\)。由不变性与 CF31，\(E_\rho\Delta_j\le C e_j\)。若 \(\sqrt{\Delta_j}\le\kappa^2/100\)，那么对任意 \(x\) 和任意仅在该大盒内不同的 \(U'\)，都有
\[
                  w_j(U')= I_j(U) .                              \tag{CF34}
\]
确实 \(I_j=1\) 时 \(v_{jx}(U')=v_{jx}(U)\ge1-\kappa/100\)。若 \(I_j=0\)，则对所有 \(y\)，在 \(T_x\cap T_y\) 上 \(V_j\) 不受改变，交集上的未归一积分至多 \(\sqrt{\Delta_j}\)。因此 \(v_{jy}(U')\le 1-\kappa+\kappa^2/100<a_0\)。两种情形都有严格余隙，后一种还排除 \(U'\in S_j\)。故对所有允许的 \(D\) 有
\[
  \rho(S_j\triangle\{I=j\})+\rho(I=j,w_j<1)
      +\rho(\text{所在 }D\text{ 条件纤维上 }w_j\text{ 不恒定})\le C e_j .
                                                                    \tag{CF35}
\]
对补号相应的可变纤维概率至多 \(C\sum_j e_j\)。没有对整个纤维的硬号 \(I\) 作不变假设。因为输出连续、场紧且条件权正，可变与否可由外部可测地判断。

**每个号的局部费。** 对任意两场，\(s_j\) 之差至多 \(\kappa^{-1} E_{g'}|V_j(g'U)-V_j(g'U')|\)，梯度亦有相应上端，极大近似中的 \(\omega\) 不出现。由 CF31、Jensen 和两份条件独立根得
\[
 \beta^{-1}E|\nabla s_j|^2\le C e_j/L^2,\qquad
 \|Q_D s_j\|_2^2\le C e_j(R/L)^6,\qquad
 \operatorname{osc}_{D} s_j\le C R/L .                          \tag{CF36}
\]
套给 \(w_j^{1/2}\) 和 \(w_j^{1/8}\) 仍成立。对 \(w_0\) 的这两次幂，梯度每点至多一项非零，两份场的差至多涉及两个正号。因此前两式把 \(e_j\) 换成 \(\sum_j e_j\)，末式仍只有固定常数。

在每条纤维用 [FO17](../physical-fisher159/README.md) 的
\(\operatorname{Ent}(f)\le C\operatorname{Var}(\sqrt f)+C(\operatorname{osc} f^{1/8})^8\)。第一项用 CF36，第二项只在 CF35 的可变纤维支付。于是对每个正号有
\[
   \beta^{-1}{\cal F}(w_j)\le C e_j/L^2,\qquad
             d_D(w_j)\le C e_j(R/L)^6 .                          \tag{CF37}
\]
补号用 \(\sum_j e_j\)。每边按 \(R=1\)，全格 \(4L^4\) 边。按 CF27 求和即得 CF2 的局部结论。其余用 CF35、\(\max_j\rho(I=j)\le C/X\) 和每点至多两项输出非零，故 \(H(Y\mid U)\le\log2\)，\(H(Y)\ge\log X-O(1)\)。把零号合入某一固定号也可用信息的数据加工和平方和开根的梯度界，互斥性仍指原表。

由于 \(\sum_j\rho(G_j)\ge1-C\epsilon\) 且每项至多 \(C/X\)，有至少 \(cX\) 项质量不低于 \(c'/X\)。只删一次 \(e_j>C'/X^2\) 的号，由 CF27 取 \(C'\) 足够大仍剩 \(c''X\) 项。平凡群时 CF27 第一项已包含与 \(A\) 的分歧。CF35–37 和归一给出 CF3，KL 上下端分别由密度上界和支撑质量得到。这里没有对宽度作求并。

## 8　正密度、存活概率和否证条件

令 \(0<\alpha<1/2,\ \zeta=e^{-L^\alpha}\)，作 FO18 的
\[
 w_y^+=(1-\zeta)w_y+\zeta/(M+1),\qquad
 f_j^+=w_j^+/E_\rho w_j^+ .
\]
CF2–3 的正向费用由凸性保持。全局 KL 仍为 \(\log X+O(1)\)，用 \(S_j\) 的二点压缩。严格正版本放弃闭支撑互斥。对每列、每边
\[
 \max\{\operatorname{osc}_e\log w_y^+,\,
                 \beta^{-1/2}\|\nabla_e\log w_y^+\|_\infty\}
     \le C(1+L^\alpha+\log(M+1))^2/L=o(1).                        \tag{CF38}
\]
对正号用 CF36 和 FO19 的阶跃导数界。补号直接对 \(1-\ell\) 用同一式，一次只动一列。若两端活跃正号不同，则两列各有一端为零，可经过补号等于一的值比较两次。梯度用 FO19a 的单边热流与共面邻边积分，扫前每个固定半径的盒已有 CF29 振幅上端。对有界输入，可先以各边独立的球面卷积近似，保持盒振幅界，再用整扫核的光滑性。极限沿本页原限序。

记 \(d_D^\leftarrow(f)=E_\rho[(P_Df)\log(P_D f/f)]\)。由 CF38 和 FO20 得
\[
    4\beta^{-1}{\cal F}(f_j^+)+
       \sum_e [d_e(f_j^+)+d_e^\leftarrow(f_j^+)]\le C/(XL^2).    \tag{CF39}
\]
同一批正号还可在 \(R(1+L^\alpha+\log(M+1))^2/L\le1\) 的全部盒上同时给反向 \(C(R/L)^6/X\)，由 CF36 的盒振幅及对数求导即得。没有把这个反向结论延至任意大宽度。

保留有支撑的 \(f_j\)，给任意预定热浴序列与速度 \(1/\beta\) 的原群扩散，总扩散时间 \(s\)，置 \(B=s/L^2+\sum_{\rm 热浴}(R/L)^6\)。任意不相接的预定盒并可按各盒收费，由条件积的熵张量化。序列用到的宽度种数无限制。以 \(p_j(U)\) 表示从 \(U\) 起在所有指定时刻仍留在 \(S_j\) 的概率，可包括连续扩散的整段。按 FO22 反向递推并用 CF3，
\[
             E_{\xi_j}[-\log p_j(U)]\le C B/X .                 \tag{CF40}
\]
若同一号的正比例 \(G_j\) 真起点上，末端回到 \(S_j\) 的概率至多 \(C/X\)，必有 \(B\ge cX\log X\)。所以若能证明某个预定的混合宽度扫描，按这个命中标准在所有上述对称小集合上只用 \(o(X\log X)\) 费用，便可排除本分支。固定精度的 TV 混合单独不提供这个命中标准。辅助扫描时长与物理热周期分开。

**边界与核查。** 单靠各宽度的总费用上端不足以按号只删一次。给 \(m\) 个号和 \(m\) 个宽度，费用矩阵为单位阵时每列总费用一，每行最大值也一，不能给正比例行同时得到 \(C/m\)。CF29 的逐号优化和共同的 CF4、CF16 预测是为避开这个量词交换。CF9–14 使用带空间支撑的独立高度及下降速度，只是构造随机集合的积分公式，未证明 FO4 的原独立时钟有全尺度一致的前沿速度。

紧致 \(U(1)\) 通量、三色自由 Maxwell 的纵模未被这些条件引理排除。对 \(E=2\pi/x\)，方盒 \(x=Y\) 给 \(YE=2\pi\)，固定 \(Y\) 再令 \(x\to\infty\) 给 \(YE\to0\)。四维 Banks–Zaks 或热边界 \(\mathcal N=4\) 对照没有在此得到 CF1 的同史高秩输入。三维 Ising 型解禁闭临界 \(Z_c=1/T_c\) 固定一条短边，不能外推为四轴同比放大下的快混合。本稿未证 CF1 的反向、物理单尺度 32、\(X_nJ_n=O(1)\)、\(b_n\to0\) 或指定相质量隙。

**离线复算。** 从项目根运行 `python3 -B math_tools/handoffs/2026-12-15/physical-clock160/check.py`，只用 Python 3 和 NumPy，不联网，不读外部数据，不写盘。2026-12-17 通过 2,893,096 项标量比较。其中 CF7 用有理矩，CF8 枚举重叠支撑的活动集合，CF9 用光滑单调指数函数的解析变换和单点阶跃。五个十位有限链检查带外权投影、分段条件中心化、远处分解与两端条件化，计入 13,890 次严格截取。为在小表检查代数，脚本用二分的有限段与带内任意集合，正文求和速率仍用六十四分。四个有限周长逐位移核算 CF32，最小四轴交集比例约 \(0.037005\)。还检验改变一组被遮住的读数后 CF34 的保护、CF37 的零端与 CF39 的两向比较。有限例子没有验证统一常数、完整 Wilson 生产场或连续极限。
