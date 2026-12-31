# 在真实边上叠加提升向量场

2026-12-30。此页是 [HT1 核查](Audit.md) 外的独立推导，供复核。保留 [Sequence305](../physical-sequence305/Sequence.md) 的固定横距、普通四维 \(SU(2)\) Wilson 圆及全部原边。[Projection](../physical-sequence305/Projection.md) 记为 P，以下从 P1–P14 的分部重做有重复横边的步骤。只在小于每根周期的局部嵌入盒中直接沿用 P 的结论。

令 \(a=\lfloor\beta^{1/12}\rfloor,\ R=\lfloor\beta^{63/500}\rfloor,\ s=\lceil\beta^{17/100}\rceil,\ \varepsilon=\beta^{-1/2}\)。横周期 \(N_i\ge16(a+2)\)，纵周期先取 \(N\ge c_0\beta^2\)。若用核查稿第 4 节的加强，本页的局部估计只要求 \(N\ge c_1\beta^{7/40}\)。固定步首在原点，以 \(x\) 表纵向，坐标树先走 \(x\)，再走绕行的 \(y\)，最后走另两轴。令 \(\mathcal E\) 读所有两端的纵向距离均大于 \(3R\) 的原边。令 \(H=\operatorname{Ad}W_{[-4R,0)}\)。本页拟证任一固定 \(p<\infty\) 有
\[
 \|E[H\beta v_0\mid\mathcal E]\|_p=o(\varepsilon).                   \tag{T1}
\]
所有条件投影按原概率取范数。下文 \(O_p\) 表每个固定有限阶的 \(L^p\) 界，可随时使用 Hölder。各常数只依赖固定横距、矩阶和给定下端常数。

## 1　提升的代数与两个小量

记 #305 的两根固定圈为 \(A_\circ,B_\circ\)。在 \(\mathbb Z^4\) 上做 #305 的 (4)，令 \(\rho_0,\rho_B\) 填 \(A_\circ,B_\circ\)，\(\rho_1=\rho_B+(h'/h)\rho_0\)，故 \(\sum\rho_1=0\)。取偶光滑帽 \(\chi\)，在单位盒为一，二倍盒外为零。写
\[
 v_j^{\rm pot}=\chi(\cdot/R)(G_4*\rho_j),\quad
 u_j=d^*v_j^{\rm pot},\quad \psi_j=\rho_j-\Delta v_j^{\rm pot}.
\]
格胞都用起点坐标，\(d\) 为外差。每个提升顶点 \(z\) 的树路 \(T_z\) 按实际周期读取。用 \([g]\) 表提升正边 \(g=(z,z')\) 在真格上的正边，\(g'\sim g\) 指两边读同一根原边。写
\[
 V_g=T_z U_{[g]} T_{z'}^{-1},\quad \xi_g=\varepsilon^{-1}\Im V_g,\quad
 F_p=\varepsilon^{-1}\Im V_{\partial p},\quad
 X_j=\xi(d^*\rho_j),\quad b_j=\xi(d^*\psi_j).
\]
两个固定圈在树中各只有一根非平凡边。因此 \(X_0=\varepsilon^{-1}\Im A_\circ,\ X_1=\varepsilon^{-1}\Im(B_\circ+(h'/h)A_\circ)\) 精确。约定 \(t=1+|z|_\infty,\ m_t=1+t/a,\ B_t=(t m_t)^{1/2},\ m=m_R,\ B=B_R,\ D=(Ra^3)^{-1/2}\)。P5 和 [Joint A6](../physical-tube288/Joint.md) 给
\[
 |u_j|\lesssim t^{-3-j},\quad |du_j|\lesssim t^{-4-j},\quad
 \|\nabla^k\psi_j\|_\infty\lesssim R^{-4-j-k}.
\]
所有提升支撑在 \(2R+O(1)\) 内，\(\psi_j\) 只在外壳上。纵向没有重读。以下余量同时成立
\[
 D^2/R=o(\varepsilon),\qquad mR/s=o(1),\qquad
 a^{-4}/s=o(\varepsilon),\qquad R/a^3=o(1).                    \tag{T2}
\]
前两项的相对指数为 \(-1/500,-1/750\)，故不宜把 \(R\) 随手改为 \(1/8\) 次幂或更高的 \(0.127\) 次幂。

在 \(t\le C R\) 上，
\[
 \|1-V_g\|_p\lesssim_p \varepsilon B_t,\quad
 \|F_p\|_p\lesssim_p 1,\quad \|F_p-(d\xi)_p\|_p\lesssim_p\varepsilon B_t^2.     \tag{T3}
\]
树圈按坐标换序拆成有界个宽一矩形。每条长边按长度至多 \(a\) 切成 \(O(m_t)\) 段，分段用 A4，再以三角及 Cauchy 合并。最后一式是实四元数乘积余项。单面可用 A4 或 G8。若 \(\mu=(0,k_1N_1,k_2N_2,k_3N_3)\)，则由 [HT1](Torus.md)
\[
 S_z(\mu)=\operatorname{Ad}(T_z T_{z+\mu}^{-1}),\qquad
 \|S_z(\mu)-I\|_p\lesssim_p |\mu|/s.                              \tag{T4}
\]
确实走完某轴的 \(z_i\) 后再走 \(k_i\) 个整圈，下一段起点在原格上完全相同。拉回各圈到根时只作共轭，乘积差按每个重复圈付一次。该式没有更换基本表示的中心号。

## 2　平滑电面在多次重读下的矩

有
\[
                     \|b_j\|_p\lesssim_p R^{-j}D.                 \tag{T5}
\]
只需以 \(|c_p|\le C R^{-4}\) 估计提升的 \(xy\) 面线性和 \(F(c)\)。其 \(L^p\) 至多 \(C_p D\) 即足够，因为 \(\varepsilon B^2=o(D)\)，可再用 T3。这里不假定 \(G_4\) 是薄格的逆。

沿 \(x\) 开时间规，支撑两侧有真余步。固定一步，把同一真横边 \(e\) 的各提升以 \(i\) 编号，真权记 \(c_{ei}\)，从轴点到该提升起点的空间路记 \(S_{ei}\)。写 \(C_e=\sum_i|c_{ei}|\)。每一步
\[
 \sum_e C_e\lesssim R^{-1},\qquad
 \sum_e C_e^2\lesssim R^{-5}m^3\lesssim R^{-2}a^{-3}.              \tag{T6}
\]
给相邻两片 \(X,Y\)，记 \(D_e=\sqrt\beta\Im(Y_eX_e^{-1}),\ O_{ei}(X)=\operatorname{Ad}S_{ei}(X)\)。用 P1 的对称化读数
\[
 h_c=\tfrac12\sum_{e,i}c_{ei}\,u\cdot[O_{ei}(X)+O_{ei}(Y)]D_e
\]
测一固定单位色 \(u\)。\(S_{ei}\) 按各轴的直段分为长度 \(\le a\) 的小段，用 A4 和原时间运输得 \(\|S_{ei}(X)-S_{ei}(Y)\|_p\lesssim_p\varepsilon B\)。故在全部 \(O(R)\) 步上对称化的误差为 \(O_p(\varepsilon B)\)。

在 P2 用同一个高斯变量 \(z_e=X_e+Y_e+\xi_e^{\rm G}/\sqrt\beta\) 给同一原边的所有提升。具体特征的线性项为
\[
 l(X,z)=\sqrt\beta\sum_{e,i}c_{ei}\,u\cdot O_{ei}(X)
              \Im((z_e-X_e)X_e^{-1}).
\]
给 \(X,Y\) 后 \(l(X,z)-l(Y,z)\) 的均值为 \(2h_c\)。同侧特征核在参数 \(\lambda\) 下的上端为原未投影 \(T\) 乘
\[
 \exp\!\left[C\lambda^2\sum_e C_e^2+g_c\right],\qquad
 g_c=C|\lambda|\varepsilon B
    \sum_{e,i}|c_{ei}|
       \left(\frac{\beta}{B^2}|S_{ei}(X)-S_{ei}(Y)|^2+
                         \beta|X_e-Y_e|^2\right).
\]
噪声方差先在每根真边内以绝对值相加，再在不同真边间平方求和。条件同侧均值由 \(O_{ei}(X)-O_{ei}(Y)\) 和两项平方控制。

对固定 \(S_{ei}\) 和全部 \(N\) 步，把长路切成 \(O(m)\) 个长度 \(\le a\) 的无重边段，\(\sum_\ell L_\ell\lesssim R\)。各步的整路两片差平方除以 \(B^2\) 至多
\(C\sum_\ell (L_\ell/R)|\Delta S_\ell|^2/L_\ell\)，零长略去。对每段用 [Twist S5](../physical-tube288/Twist.md)，各步只读一对相邻片，步与步的占用列正交。于是各段的 \(\sum_{\rm steps}\beta|\Delta S_\ell|^2/L_\ell\) 在固定正小参数的对数矩至多 \(CN\)。单边同理。先按段权，再按 \(|c_{ei}|\) 归一作 Jensen，权全零的步直接略过，在 \(|\lambda|\le C/D\) 上由 \(|\lambda|\varepsilon B/R=o(1)\) 得
\[
 \log E\exp\sum_{\rm steps}g_c\le CN|\lambda|\varepsilon B\sum_e C_e.
\]
这里只将一步的 \(c\) 固定重放。所有读数都含真时间键的对齐。

\(g_c\) 对共同点规不变，\(h_c\) 只在轴点作伴随旋转。故 P4 的同侧 \(2N\) 次 Schatten 估计、缝旋转乘子 \(e^{-4j/N}\) 的逆补偿及交叉 Jensen 可原样采用。具体地在内缝只给轴点取 Twist 的 \(s=1\)，其余点全 Haar，两端取点规投影。每个同侧 \(2N\) 次幂至多
\(Z\exp[C N(\lambda^2\sum C_e^2+|\lambda|\varepsilon B\sum C_e)+O(1)]\)，因为 \(D_b^{2N}\) 的轴点群密度有常数上端。将第 \(j\) 步系数乘 \(e^{4j/N}\le e^4\) 后，逐缝独立旋转的条件均值恢复原读数。由 \(2N\) 因子的 Hölder 和 T6 得
\[
 \log E\exp\{\lambda\sum_j h_{c_j}\}
       \le C(1+\lambda^2 D^2+|\lambda|\varepsilon B).
\]
轴点根框架与原树根至多差一个共同旋转，取向量范数可消去。用 \(\lambda=\pm1/D\) 给 T5。

## 3　在每根原边上的向量场和散度

以 \(e_\alpha\) 表纯虚单位色。在实际正边 \(e\) 上作左乘，系数为
\[
 Z_j^\alpha(e)=\sum_{g=(z,z'):\,[g]=e}
                         u_j(g)\operatorname{Ad}_{T_z^{-1}}e_\alpha .
\]
以后同一符号表示作用于原函数的向量场。纵向支撑不碰 \(\mathcal E\)。对于
\(U_j(g)=\sum_{h\sim g}|u_j(h)|\)，有
\[
 U_j(g)\lesssim 1,\qquad
 \sum_{h\sim g,\ h\ne g}|u_j(h)|
 \lesssim a^{-3-j}\log(2R)\quad (|z|_\infty\le 2a).                \tag{T7}
\]
给定物理边，在提升半径 \(l\) 内至多 \(C(1+l/a)^3\) 份，半径 \(4a\) 以内至多一份。按二进壳求和即得。沿长度 \(O(t)\) 的树路把每个 \(U_j\) 相加至多 \(Cm_t\)。每段沿一轴，将其它坐标的物理距离略去，以该轴到最近周期点的距离 \(d\) 给 \(C(1+d)^{-3}+Ca^{-3}\log(2R)\)，再分段求和即可。

与 P7 的局部场不同，散度需保留。对每根 \(g=(z,z')\)，\(T_z\) 可能在到 \(z\) 前就读到 \([g]\)。一个命中对应的前缀 \(T_y\) 取正读之前或逆读之后，是到同一物理起点的提升坐标路。沿原边左不变导数求散度，此次贡献是把
\(\sum_{\lambda=1}^3 e_\lambda\cdot[\operatorname{Ad}(T_z^{-1}T_y)e_\lambda,\operatorname{Ad}(T_z^{-1})e_\alpha]\)
乘 \(\pm u_j(g)\)。把第一项的伴随阵换成 \(I\) 后严格为零。每路命中次数 \(\le Cm\)，由 T4 和 \(\sum|u_0|\lesssim R,\ \sum |u_1|\lesssim\log(2R)\)，
\[
 \|\operatorname{div}Z_0^\alpha\|_p\lesssim_p (mR/s)R,\qquad
 \|\operatorname{div}Z_1^\alpha\|_p\lesssim_p (mR/s)\log(2R)=o(1).
\]
所以原律上的分部为
\[
 E[(\varepsilon^{-1}Z_j^\alpha S)U\mid\mathcal E]
 =\varepsilon E[Z_j^\alpha U+U\operatorname{div}Z_j^\alpha
                                                   \mid\mathcal E].       \tag{T8}
\]
条件式由任意有界外部测试函数得到。对 \(H\) 求导一律用 P7 后的收缩延拓，再用局部 A4 的任意高阶尾恢复原值。延拓仅用于微分，改动概率为任意负幂。

冻结当前场的各份树框架，原作用导数可按提升的 \(g\) 和邻面求和。每份 \(g\) 的六个邻面恰与该原边的六个邻面对应，合并到各提升面时仍用 \(u_j(g)\) 本身。故有 P8–9 的同一多项式 \(Q_j^\alpha\)
\[
 \begin{split}
 \varepsilon^{-1}Z_j^\alpha S
      &=X_j^\alpha-b_j^\alpha+\varepsilon Q_j^\alpha+
                                    O_p(\varepsilon^2 R^{1-j} B^2),\\
 Q_j^\alpha&=\sum_p(du_j)(p)q_p^\alpha+
 2\sum_{p,g\subset\partial p}\eta_{pg}u_j(g)
                 (d\xi)_p\cdot(L_{pg}\times e_\alpha),
 \qquad \|Q_j^\alpha\|_p\lesssim_p R^{1-j}B .                      \tag{T9}
 \end{split}
\]
此处 \(q_p\) 为有向面上四个 \(\xi\) 顺序两两叉积之和，\(L_{pg}\) 为插色前有向 \(\xi\) 之和，逆读在该逆边之后插色，\(\eta_{pg}\) 为有向号。验证时用 T3，面值和前缀伴随的泰勒余项分别为 \(O_p(\varepsilon^2 B_t^3)\)、\(O_p(\varepsilon^2 B_t^2)\)。第 \(t\) 壳有 \(O(t^3)\) 张面。对 \(Q_j\) 逐壳加
\(C(t^{-1-j}B_t^2+t^{-j} B_t)\)，对余项加
\(C\varepsilon^2(t^{-1-j}B_t^3+t^{-j}B_t^2)\)。最后主项恒等式 \(d^*du_j=d^*(\rho_j-\psi_j)\) 全在提升格上，无缝项。

## 4　重复运输求导与唯一需要反向配对的项

对每个提升边定义矩阵
\[
 C_{j,g}=\sum_{\mu}u_j(g+\mu)S_z(\mu),\quad
 C^0_{j,g}=\sum_\mu u_j(g+\mu)\,I,\quad
 P_{j,z}e_\alpha=(Z_j^\alpha T_z)T_z^{-1}.
\]
\(\mu\) 取三向全部周期平移。沿树求 \(P_{j,z}\) 是各有向命中直接项 \(C_{j,h}\) 带号之和，逆读用逆边之后的前缀。以 \(C^0\) 代替后记 \(P^0_{j,z}\)，这是确定标量阵。由 T4、T7，
\[
 \begin{split}
 &\|C_{j,g}-C^0_{j,g}\|_p\lesssim_p (R/s)U_j(g),\qquad
 |P_{j,z}|+|P^0_{j,z}|\lesssim m_t,\quad
 \|P_{j,z}-P^0_{j,z}\|_p\lesssim_p m_t R/s,\\
 &\varepsilon Z_j^\alpha\xi_g
   =(C_{j,g}+P_{j,z}-P_{j,z'})e_\alpha+O_p(\varepsilon B_t m_t).  \tag{T10}
 \end{split}
\]
最后一式的准确左侧为
\(\Im\{[(C_{j,g}+P_{j,z})e_\alpha]V_g-V_g[P_{j,z'}e_\alpha]\}\)。
故在固定邻域内，余项可精写为 \(\varepsilon\) 乘 \(\xi_g\) 的确定有界线性式加 \(o_{L^p}(\varepsilon)\)，由 T4、T7 和 \(1-\Re V_g=|1-V_g|^2/2\) 即得。对 \(d\xi\) 求导时，\(P_{j,z}-P_{j,z'}\) 精确相消，保留 \(dC_j\)。对 \(\xi(d^*\eta)\) 也完全相消。

在 \(Z_0\) 求导 \(b_1\) 时，\(C^0\) 主项为标量阵，叉积中精确为零。误差在任一固定阶范数为
\[
 C\left[\varepsilon Bm R^{-2}
    + R^{-6}(R/s)m^3\sum_h|u_0(h)|\right]
 \lesssim \varepsilon B m R^{-2}+(R a^3 s)^{-1}=o(\varepsilon).    \tag{T11}
\]
这里 \(d^*\psi_1\) 的一范、最大范数分别为 \(O(R^{-2}),O(R^{-6})\)，同一真边在壳中的提升数至多 \(Cm^3\)。没有把 \(P\) 本身乘上整个壳的一范当误差。

在 \(Z_1\) 求导 \(X_0\) 时，需要对固定边证明
\[
                         \|\operatorname{skew} C_{1,g}\|_p=o(\varepsilon).
                                                                         \tag{T12}
\]
只需反对称部分，因为 \(\sum_{\alpha,\gamma}L_{\alpha\gamma}
(e_\alpha\times e_\gamma)\) 消去所有对称矩阵。以下把 \(\mu\) 和 \(-\mu\) 配对，\(l=|\mu|_\infty>0\)。

* 对固定边，\(|u_1(g+\mu)-u_1(g-\mu)|\lesssim l^{-5}\)。事实上 \(f=\chi(\cdot/R)(G_4*\rho_1)\)，\(u_1\) 每个非零方向是 \(f\) 的一次有向差。因 \(\rho_1\) 零和，\(G_4\) 与帽均为偶，\(f(z)+f(-z)\) 的 \(k=0,1\) 次差分为 \(O(l^{-4-k})\)。将 \(G_4(z-h)+G_4(z+h)-2G_4(z)\) 按固定 \(h\) 展为有限二差，再用 A6 即得。对奇部作一次有向差后反射只改一个格点的平移。把反射中心从原点移到该固定边也只改固定距离，按 \(\nabla u_1=O(l^{-5})\) 控制。
* \(\|S_z(-\mu)-S_z(\mu)^*\|_p\lesssim_p\varepsilon l^2\)。确实 \(T_z T_{z-\mu}^{-1}\) 和 \(T_{z+\mu} T_z^{-1}\) 都能从原点提升到 \(\mu\)。两条长 \(O(l)\) 的路向同一坐标路排序，至多交换 \(Cl^2\) 次，每次付一张真实面的伴随偏差 \(O_p(\varepsilon)\)。同一张面被反复使用时照付。这一步无需假定三个横圈可交换。

故每对的反对称部分至多
\(C_p(l^{-5}l/s+l^{-4}\varepsilon l^2)\)。二进 \(l\) 壳有至多 \(C(l/a)^3\) 份，从 \(l\gtrsim a\) 至 \(CR\) 求和得
\[
          C_p\{a^{-4}/s+\varepsilon R/a^3\}=o(\varepsilon)
\]
如 T2。直接用完整矩阵的 \(O((l/s)^2)\) 二阶偏差会给 \(R/(a^3 s^2)\)，当前指数下不足。此处必须先保留反对称部分或另证更强抵消。

## 5　真实前缀和一次余项

沿 \(Z_j\) 微分 \(H\) 仍有
\[
 |Z_j^\alpha H|\lesssim1,\qquad Z_j^\alpha H=H D_{j,\alpha}+o_{L^p}(1)   \tag{T13}
\]
其中 \(D_{j,\alpha}\) 是确定有界矩阵。确实前缀仅用横坐标有界的路，每步有界多次插色。在原纵向步 \(x\) 的每根路边上，除本提升外的系数绝对和至多 \(Ca^{-3}\log(2R)\)，因为所有非零横移都至少 \(16a\)，纵向无重读。全段付 \(O(Ra^{-3}\log(2R))=o(1)\)。本提升的插色系数一范沿纵向有界。照 P11 冻结本树规，未求导因子换为单位，每步付 \(O_p(\varepsilon)\)，总误差 \(O_p(\varepsilon R)=o(1)\)。恢复原框架给 T13。

对每张提升面，有
\[
 \|E[H_{\ell k}(d\xi)_p^\alpha\mid\mathcal E]\|_q
 \lesssim_q L,\qquad L=a^{-2}+\varepsilon(a^{3/2}+R+B^2),\qquad
                       m\log(2R)\,L=o(1).                              \tag{T14}
\]
先按 T3 换成 \(F_p\)。在本面另起一棵树，按半径 \(\lfloor a/16\rfloor\) 应用**嵌入**版 P8，源为该单面。该盒的每条轴远短于原周期，可交换轴使源成电面。新支撑不碰 \(\mathcal E\)。测试系数为 \(H_{\ell k}\) 乘原 \(T_{z_p}\) 伴随的分量，每根原边导数上端 \(Cm\)，因这条提升路每轴至多 \(O(m)\) 次重读。分部求导付 \(C\varepsilon m a\lesssim \varepsilon R\)。新盒平滑项给 \(O_q(a^{-2})\)，P8 其余项给 \(O_q(\varepsilon a^{3/2})\)，故得 T14。此处用的是 P1–8 可交换轴后的局部证明，纵轴替换成奇周期也只需相邻片与正转移。由固定树圈填面，任一固定邻域的确定有界线性式 \(P_1(\xi)\) 满足
\[
 E[H_{\ell k}P_1(\xi)\mid\mathcal E]=o_{L^q}(1).
\]
任一确定有界齐次三次式 \(P_3(X_0,X_1)\) 也满足该式。在一个因子上用 T8–9，T5 的边界和 \(\varepsilon Q_j\) 均为 \(o(1)\)，散度乘 \(\varepsilon\) 也是 \(o(1)\)。微分落在另两因子用 T10，固定邻域的头项为确定标量阵加 \(o_{L^p}(1)\)。余下线性式用上式。微分落在 \(H\) 时直接用 T13。

接着证明
\[
                 E[H_{\ell k} X_0^\alpha Q_1^\gamma\mid\mathcal E]
                                                  =o_{L^q}(1).         \tag{T15}
\]
对 \(X_0\) 用 T8–9。乘 \(Q_1\) 的未分部项和散度共付
\[
 O_q\!\left(B[D+\varepsilon RB+\varepsilon^2 RB^2
                            +\varepsilon R(mR/s)]\right)=o(1).
\]
导数落在 \(H\) 时付 \(O_q(\varepsilon B)\)。余下 \(H_{\ell k}\varepsilon Z_0^\alpha Q_1^\gamma\) 中的三个位置逐一处理。下文每壳的 \(C\) 可依矩阶。

1. 对 \(q_p\) 求导。T10 的精确式给 \(|\varepsilon Z_0^\alpha\xi_g|\lesssim m_t\)。第 \(t\) 壳至多 \(Ct^{-2}B_t m_t\)。\(t\le a\) 部分有可和上端 \(Ct^{-3/2}\)，\(t>a\) 的总量粗上端为 \(O(R/a^{3/2})\)。由于 \(R/a^{3/2}\asymp\beta^{1/1000}\)，这份上端**不趋零**，须改用下述较细估计。
2. 对 \(d\xi\) 求导。T10 的非梯度项只用 \(U_0\) 的局部和。第 \(t\) 壳的泰勒余项至多 \(C\varepsilon t^{-1}B_t^2m_t\)，合计 \(O(\varepsilon Rm^2)=o(1)\)。其余项的绝对权为 \(|u_1|B_t\) 乘邻边的 \(U_0\)。
3. 对 \(L_{pg}\) 求导。把 T10 的主项全部换成确定标量阵。费用至多
\(C\log(2R)(\varepsilon Bm+mR/s)=o(1)\)。余下 \(d\xi\) 的系数一范至多 \(Cm\log(2R)\)，T14 给所需消失。

为完成前两项，只需控制远壳上路径经过近原点所产生的重复系数。以下给出两种求和。对第 2 项，\(t\le a\) 时 T7 给 \(U_0\le C(t^{-3}+a^{-3}\log(2R))\)，可先截固定壳再用线性式消失。\(t>a\) 上按二进 \(l\le t<2l\)，同一真边的提升数至多 \(C(l/a)^3\)。真边上 \(U_0\) 的二范至多常数。事实上原提升半径 \(d\le t<2d\) 的 \(u_0\) 二范至多 \(C/d\)，合并到真边最多乘 \(C(1+d/a)^{3/2}\)，按二进相加至多 \(C(1+\sqrt R/a^{3/2})\)。故第 2 项每个远壳的 Cauchy 上端为
\[
 C l^{-2} B_l(l/a)^{3/2}\lesssim \sqrt l/a^2 .
\]
总量趋零。固定壳上 \(C_{0,g}\) 的非标量误差用 T10，余线性式前面已处理。

对第 1 项，不能简单按 \(m_t\) 估两端树段。定义
\(A_g=C_{0,g}+P_{0,z}-P_{0,z'}\)。在二进壳 \(l>a\) 上，令 \(d_x=1+|x|\)，利用纵轴先走。树路共同的纵轴前缀严格相消，若 \(g\) 沿纵轴，两前缀只差单步。所有横向树段都在各自的纵层上，纵坐标为 \(x\) 或 \(x+1\)。其每个提升命中的 \(U_0\) 至多
\[
 C\{(d_x+\operatorname{dist}_{N_i}(z_i,0))^{-3}
                             +a^{-3}\log(2R)\}
\]
对该段方向 \(i\) 成立。沿一根长 \(\le Cl\) 的直段按最近周期点求和，因此
\[
 |A_g|\lesssim d_x^{-3}+(1+l/a)d_x^{-2}+l a^{-3}\log(2R).
\]
对纵向差单步或直接项，可保留同一个上端。这里完全不需要路径矩阵近似为标量。二进壳中每个纵层至多 \(Cl^3\) 条边，故第 1 项主部总量在此壳至多
\[
 C l^{-5} B_l l^3\{1+l/a+l^2a^{-3}\log(2R)\}
 \lesssim a^{-3/2}+ l a^{-7/2}\log(2R).
\]
按二进求和趋零。T10 的余项逐壳按 \(C\varepsilon t^{-2}B_t^2m_t\) 合计 \(o(1)\)。在 \(t\le a\) 的固定壳上 T10 化为确定线性式，截尾用 \(Ct^{-3/2}\)。这补齐第 1 项，证明 T15。

## 6　两次分部和回到 #305 的量词

把 \(X_0\times X_1\) 按 \(e_\alpha\times e_\gamma\) 展开。先对 \(X_1^\gamma\) 应用 T8–9。T15 控制 \(\varepsilon Q_1\)，余项 \(O_p(\varepsilon^2B^2)=o_{L^p}(\varepsilon)\)。散度因 \(mR/s\) 的负幂余量付 \(o_{L^p}(\varepsilon)\)。导数落在 \(H\) 时由 T13 和固定线性条件估计只付 \(o_{L^p}(\varepsilon)\)。导数落在 \(X_0^\alpha\) 时，T10 的 \(P\) 梯度相消，主项的反对称部分由 T12 给 \(o_{L^p}(\varepsilon)\)，其次是固定线性式乘 \(\varepsilon\)，投影后同阶消失。故可把 \(X_1\) 换为 \(b_1\)。

继而对 \(X_0^\alpha\) 分部。乘 \(b_1\) 后，\(Q_0\) 和散度的系数总量至多
\(C(D/R)[RB+R(mR/s)]=o(1)\)。余项相对于 \(\varepsilon\) 为 \(O_q(\varepsilon D B^2)=o(1)\)。导数落在 \(H\) 时直接用 T13，落在 \(b_1\) 时用 T11。因此
\[
 E[H(X_0\times X_1)\mid\mathcal E]
 =E[H(b_0\times b_1)\mid\mathcal E]+o_{L^q}(\varepsilon)
 =o_{L^q}(\varepsilon),
\]
最后用了 T5 和 \(D^2/R=o(\varepsilon)\)。真实 \(\beta v_0\) 还在右侧乘 \(((A_\circ B_\circ+B_\circ A_\circ)/|A_\circ B_\circ+B_\circ A_\circ|)^{-1}\)。如 P14 后，展开到一阶，修正是确定齐次三次式乘 \(\varepsilon\)，上节已证条件投影为 \(o_{L^q}(\varepsilon)\)。固定原路的高阶矩保证余项 \(O_q(\varepsilon^2)\)，得到 T1。

这一估计可直接回到 #305 的二阶量。对 \(N\ge c_0\beta^2\) 无需再放宽 HT1。若使用本核查给出的 \(N\ge c_1\beta^{7/40}\) 版本，以下推理可用于 \(N/\beta\to\infty\) 的所有子列。保持 [Sequence305 §2](../physical-sequence305/Sequence.md) 的临时共同前缀 \(F_b\) 与历史 \(\mathcal P_t\)。子段长 \(k\le A_0\beta\)，前后缓冲不绕纵周。由 T1 和塔性质，
\[
 \|E[F_b\mid\mathcal P_{b-4R}]\|_p=o(\varepsilon),\qquad
 \|E[F_b\mid\mathcal P_{b-j}]\|_p\lesssim_p
       (1+\min(j,a))^{-5}+\varepsilon\quad(0\le j\le4R).
\]
第二式只用嵌入版 P，半径取 \(\min(\lfloor j/4\rfloor,\lfloor a/16\rfloor)\)，有界小半径直接用单步矩。前一段前缀在相应历史可测。令 \(D_b'=F_b-E[F_b\mid\mathcal P_{b-4R}]\)。相距至少 \(4R+1\) 的 \(D_b'\) 正交，其余每对可换成 \(F\)，代价 \(o(\varepsilon)\)。固定滞后按主稿 (3)，大于固定截点 \(L_0\) 的近滞后绝对和至多
\(C(L_0^{-4}+R a^{-5}+R\varepsilon)\)。末投影全段二范 \(k\,o(\varepsilon)=o(\sqrt k)\)。因此对全部预定 \(|s_b|\le1\) 一致，
\[
 E\left|\sum_{b<k}s_b f_b\right|^2=6\mathcal D_k(s)+o(k).          \tag{T16}
\]
同一二幂分列鞅差估计给主稿 (9)，因为
\(\sum_{j\text{ 二幂}\le4R}\sqrt j[(1+\min(j,a))^{-5}+\varepsilon]\)
一致有界，末投影亦可用任意固定阶。取 \(k=\lfloor\beta\rfloor,s_b=1\) 给 [Spectral §4 (29)](../physical-sequence305/Spectral.md)，这里限 \(N\ge c_0\beta^2\)。这个应用明确保留了真实外部、全部重复读取和前缀。

本页新增部分止于 T1、T16 和主稿 (9) 的输入。主稿针对固定横距的后续有序积拼接、表示截尾和密度反演各有原量词，使用时仍须保留。例如两种密度需要异号步数除以 \(\beta^2\) 有正下端，\(N=O(\beta)\) 的子列不可套该密度结论，也不需要 T1。文中没有对可读外部后定码、任意强外钉、变动横距或一般的多词联合密度作结论。
