# 不同尺度的同根方环与给定真实环迹后的轴

用 [第 288 轮记号](../physical-tube288/README.md)。先取原格局部提升，\(x,y\) 为两根坐标，\(z,w\) 为另外两根。原场的每张正面只计一次，正键为概率 Haar，实部为基本表示半迹。所有期望含普通原场。\(d_i\) 为充分大整数，
\[
           d_{i+1}\ge4d_i,\qquad N_{\min}\ge16d_m .
\]
数目 \(m\) 可随格增长。允许同时读两种不同的回根路径，但以下概率比较每次只挑一份表。

## 1　消去重边后的实际观测

取原点为根，\(H_b\) 是 \([0,b]^2\) 先沿正 \(x\) 方向的有序方环，\(X_b\) 是其首边。恒有
\[
 H_{2d}H_d^{-1}=X_d W_d X_d^{-1},\quad
 W_d\ \text{从 }(d,0)\text{ 开始，按下列顶点行进},
\]
\[
 (d,0),(2d,0),(2d,d),(2d,2d),(d,2d),(0,2d),(0,d),(d,d),(d,0).
                                                                    \tag{S1}
\]
这只周长 \(8d\) 的折线包围三只边长 \(d\) 的面。两方环共用的首段在相乘后留下共轭，共用的末段相消。不得将它们算成两次独立读数。

每个 \(d=d_i\) 令 \(n\) 为不超过 \(d^{1/12}\) 的最大奇数，\(L=\lfloor n/32\rfloor\)，在 S1 每条长 \(d\) 的边按 [第 288 轮宽管](../physical-tube288/Mesh.md) 放开纵键。端部各保留 \(2L+4\) 根，管半宽 \(L\)。所有这种管的并记 \(D_i\)，其余原键给 \(\mathcal O\)。同一只折线的各段没有共面活动键，各局部树、锚键与角部原路均可读。不同 \(i\) 的管分在平面最大半径 \([d_i-L_i,2d_i+L_i]\) 内，间隙足够保留所需扩大一格。故 \(W_{d_i}\) 给 \(\mathcal O\) 后独立，条件密度记 \(p_i\)。每个 \(i\) 额外放开同一 \(2\times2\) 格网的其它边管不改变这些条件核。这仅在使用真实积分时需要，\(\mathcal O\) 仍给那些额外边的实值。

对每个 \(i\) 可以取下列任一实际运输 \(T_i\)，记
\[
 K_i=T_i W_{d_i}T_i^{-1}=\cos\theta_i+N_i\sin\theta_i .
\]
本页 \(K_i\) 表和乐，[Angular](Angular.md) 中的同名字母只在那里表示重抽。

* 若 \(T_i\) 只读 \(\mathcal O\)，给定 \(B=(\mathcal O,\theta_1,\ldots,\theta_m)\) 后，各 \(N_i\) 仍独立。允许路径依据 \(\mathcal O\) 选取。一个固定方案是先沿 \(z\) 到 \(3L_i+4\)，再走 \(d_i\) 步 \(x\)，最后沿 \(z\) 回平面。竖直边均不在任何管内，水平段避开本档及所有前档，后档的平面半径足够大。
* 直接取 \(T_i=X_{d_i}\) 得自然相邻方环差。它可能读到较小尺度的 \(D_j\)，只读 \(\mathcal O,D_1,\ldots,D_{i-1}\)。给 \(B\) 后各组原键仍独立，\(N_i\) 是自己那组的方向经先前组决定的旋转。**这些已搬回的方向未必条件独立。** 以下联合密度与整体重抽结论也允许更一般的先前组可测共轭。Angular A3 逐坐标迭代只对第一种表直接使用。

## 2　单档条件密度的角向振幅

置 \(s_i^2=d_i/\beta,\ \sigma_i=\min(1,s_i)\)，\(w(t)=2\sin^2t/\pi\)。设
\[
 \bar p_i(t)=\int p_i(\cos t+n\sin t)\,d\nu(n),\qquad
 a_i=\int_0^\pi w(t)\sup_n|p_i(\cos t+n\sin t)-\bar p_i(t)|\,dt .
\]
这里 \(a_i\) 只依赖 \(\mathcal O\)。由于 \(w(t)\bar p_i(t)\) 恰是条件角度密度，
\(a_i=E[\sup_n|r_i(n)-1|\mid\mathcal O]\)，其中 \(r_i\) 用重抽前、在 \((d_i,0)\) 原框架内的轴，见 [Angular §1](Angular.md)。

对固定 \(A\ge1\)，首先证明
\[
 \boxed{\quad \|a_i\|_2\le C_A d_i^{-1/32}\quad(d_i\le A\beta),\qquad
         a_i\le C e^{-c d_i/(1+\beta)}\quad(d_i\ge 4(1+\beta)).\quad} \tag{S2}
\]
后一项直接用 [LD6](../physical-perimeter287/Law.md) 于一根边的至少 \(d_i/2\) 个活动中心键。下面先处理前一项并建立跨档所需的联合上端。

### 2.1　保留八段的共同有序积

以下暂略 \(i\)，\(d\le A\beta\)。用 [Rows R4–7](../physical-tube288/Rows.md) 的中心 \(m_e\) 代替每条边，未放开的端段照旧，写 \(M\) 为 S1 的中心积。对三只小面各用 [Reset C1](../physical-tube288/Reset.md) 的中心缺口，得
\[
                  E|1-M|^2\le C_A s^2/n .                            \tag{S3}
\]
每只小面可用统一的端部留白、树规和锚边。额外边的中心只是临时用于分解。沿三只小面先拼相邻对再拼入第三只，公共边逆读相消，闭路的共轭不改弦距。二范三角付常数次。这里没有使用较大方环与较小方环的独立性。

设 \(t_D\) 是八条边的所有活动步的三维截面格林核对角元除以 \(\beta\) 之和，\(g=G_3(0)\) 取原稿常数。\(t_D=8g s^2+O(s^2/n)\)。取 \(\lambda_j=j(j+2)\)，\(\rho_j=(1+\lambda_j/(6\beta))^{-1/2}\)。在 Fourier 系数中由 [Conjugate S5](../physical-tube288/Conjugate.md) 的单点版，每换掉一项，其余至少 \(4d-1\) 项仍各有范数上端 \(\rho_j\)，端部乘因子是酉。由 R4、\(n^6\le\sqrt d\)，
\[
 E\|\widehat p_j-e^{-\lambda_jt_D/2}\pi_j(M)\|_{\rm op}
      \le C_A(js)^3 n^{-1}\rho_j^{\,4d-1}.                           \tag{S4}
\]
当 \(j\le\sqrt\beta\)，误差先是 \(Cj^3d n^5\beta^{-3/2}\rho_j^{4d-1}\)。更高时用 \(2\rho_j^{4d}\) 且 \(js>\sqrt d\)。按 [Density D1](../physical-tube288/Density.md) 对最后幂用任意固定阶多项式衰减，取 \(h\) 阶时上端为 \(C_h(1+js)^{-h}\)。用 \((j+1)^2\) 作反演权即有
\[
 E\left[\sigma^3\|p-k_{t_D}(M^{-1}\cdot)\|_\infty\right]\le C_A/n.
\]
真实密度乘 \(\sigma^3\) 的上端由单行 LD3 给出，热核由同样 Fourier 求和有一致上端。因而上式方括号内量的**平方**期望仍至多 \(C_A/n\)。又有
\(\sigma^3\|\nabla k_{t_D}\|_\infty\le C_A/s\)。将 \(M\) 移回一，平方费用由 S3 支付。以第一个热核为径向对照，得到
\[
 \alpha=\sigma^3\sup_{\theta,h:\theta(h)=\theta}|p(h)-\bar p(\theta)|,
 \qquad E\alpha^2\le C_A/n.                                        \tag{S5}
\]
若仅用原 [Polygon](../physical-tube288/Polygon.md) 的 H2 和单行上端，也有 \(E\alpha^2\le C_A d^{-1/96}\)，以下 \(1/32\) 均可换成 \(1/256\)。

### 2.2　联合尾不按最大档的盒计费

对任意子集 \(I\)，有与 \(A\) 无关的数值常数 \(c,C>0\) 使
\[
                     E\exp(c\sum_{i\in I}\theta_i^2/\sigma_i^2)
                                  \le C^{|I|}.                        \tag{S6}
\]
把 S1 的弦距按三只小面支付。依小面在各档的相同位置分三组，不同档的任一小面都在平面最大半径 \([d_i,2d_i]\) 内，故 [Fan P1](../physical-perimeter287/Fan.md) 的扩盒在每组两两不交。对 \(d_i\le\beta/40\) 用 P2，按 [Twist S5–7](../physical-tube288/Twist.md) 的同轴不交情形去掉周期比例假设。即在 Fan P8 的一次抽样中每行至多属一只检验，归一 Gram 范至多一，分轴仅损失固定因子。其它 \(d_i\) 用 \(\theta_i\le\pi\)。最后三组 Hölder。此处不把同一档的三块边界当作互异盒。

取 \(u>0\) 足够小，令 \(M_i'=E[\exp(u\theta_i^2/\sigma_i^2)\mid\mathcal O]\)。在以任意 \(h\) 为心、半径 \(\sigma_i\) 的帽内积分 [LD3](../physical-perimeter287/Law.md) 下端，得
\[
 p_i(h)\le C\sigma_i^{-3}(M_i')^{1/2}
                     e^{-c'\theta(h)^2/\sigma_i^2}.                   \tag{S7}
\]
确实帽概率至少 \(c_1\sigma_i^6p_i(h)^2\)，上端用条件 Markov 及 \((r-1)_+^2\ge r^2/2-1\)。这一步没有给任意记录断言 \(M_i'\) 有确定上端。

由 S7，\(1+a_i\le C(M_i')^{1/2}\)。给定 \(\mathcal O\) 后各 \(\theta_i\) 独立，故 S6 给普适 \(C_0\ge1\)
\[
              \left\|\prod_{i\in I}(1+a_i)\right\|_2\le C_0^{|I|}.
                                                                    \tag{S8}
\]
在 \(t\le R\sigma_i\) 的积分用 S5，余部用 S7，得到
\(\|a_i\|_2\le C_A R^3d_i^{-1/24}+C e^{-c''R^2}\)。取 \(R^2\) 为 \(\log d_i\) 的充分大倍数，得 S2。

## 3　给定全部环迹后的联合轴密度

把 \(N=(N_i)_i\) 的 \(B\) 条件密度写成 \(r_B(N)\)，底为 \(\nu^m\)。令
\[
 \delta_i=\sup_n|r_i(n)-1|,\qquad \ell_B=\prod_i (1-\delta_i)_+ .
\]
给 \(B\) 及所有先前组的完整原键后，当前 \(N_i\) 密度是 \(r_i\) 的旋转，条件下界与上界分别为 \((1-\delta_i)_+\) 和 \(1+\delta_i\)。混合回仅给先前的轴，界仍在。因而
\[
 \ell_B\le r_B(N)\le\prod_i(1+\delta_i),\qquad
 \|r_B-1\|_\infty\le\prod_i(1+\delta_i)-1.                              \tag{S9}
\]
这覆盖 S1 的两种回根路径。后一不等式用 \(1-\ell_B\le\sum_i\delta_i\)。

先设 \(d_m\le A\beta\)。任意四倍分隔表均有
\[
 E(1-\ell_B)\le\sum_i Ea_i\le C_A d_1^{-1/32}.                         \tag{S10}
\]
所以 \(E\,{\rm TV}(\mathcal L(N\mid B),\nu^m)\) 有相同上端。对 \(B\) 可测地挑选任何 \(|F(B,N)|\le1\) 的读数，同一上端的二倍控制真条件均值与均匀轴平均之差的平均绝对值。此处的可测挑选不能预读轴。

进一步，给 \(\mathcal O\) 后 \(\delta_i\) 只依赖 \(\theta_i\)，由条件独立和 S8 得
\[
 \begin{split}
 \epsilon=E\|r_B-1\|_\infty
 &\le E\{\prod_i(1+a_i)-1\}
   =\sum_i E\{a_i\prod_{j<i}(1+a_j)\}\\
 &\le C_A\sum_i C_0^{i-1} d_i^{-1/32}.                               \tag{S11}
 \end{split}
\]
若 \(d_{i+1}\ge \Lambda d_i,\ \Lambda\ge4,\ C_0\Lambda^{-1/32}\le1/2\)，则
\[
                          \epsilon\le C_A' d_1^{-1/32}.              \tag{S12}
\]
无需知道 \(C_0\) 的数值就可用 \(m=o(\log d_1)\) 和四倍间隔，得到 \(d_1^{-1/32+o(1)}\)。S10 不要求这样的稀疏性。

现在不再限制最大格长与 \(\beta\) 的比。先定 \(A\ge8\)，对 \(d_i\le A\beta\) 用上述估计，较长各项的 \(a_i\) 由 S2 逐记录支付，和至多 \(Ce^{-cA}\)。因此 S10 的上端，以及在 S12 间隔下的 \(\epsilon\)，都有
\[
                C_A' d_1^{-1/32}+C e^{-cA}.                          \tag{S13}
\]
在 \(d_1,\beta\to\infty\) 后再送 \(A\to\infty\)，允许 \(d_m\) 达到固定正物理长度。未对 \(C_A'\) 断言统一上端。大尺度部分完全由裸周界噪声支付。

## 4　原场条件重抽，含所有平方可积轴函数

设 \(\epsilon<1\) 为 S11 左侧实际值。令 \(\lambda\) 是 \(B\) 的律，
\(w_0(n)=\int r_B(n)d\lambda(B)\)，\(\mu_N=w_0\nu^m\) 为真轴律。由 S11，
\(1-\epsilon\le w_0\le1+\epsilon\)，且 \(l(B)=\inf_n r_B(n)\) 满足
\(\int l\,d\lambda\ge1-\epsilon\)。用可测本质下确界即可。给 \(N\) 后的真实反向核
\[
 Q(n,dB)=r_B(n)d\lambda(B)/w_0(n)
       \ \ge\ (1-q)\xi(dB),\quad
 q=\frac{2\epsilon}{1+\epsilon},\quad
 \xi(dB)=\frac{l(B)d\lambda(B)}{\int l\,d\lambda}.                      \tag{S14}
\]
零测处可取满足同一下界的版本。故任意两输入律 \(P,P'\) 均有
\[
 D(PQ\Vert P'Q)\le q D(P\Vert P'),\qquad
 \chi^2(PQ\Vert P'Q)\le q \chi^2(P\Vert P').
\]
证明是保留是否使用公共分量的独立币，公共分支在两侧相同，另一分支用数据处理，最后删掉币。再以 \(dP/d\mu_N=1+t f\) 代入第二式，先取有界中心 \(f\)，用截断延拓，于是
\[
 \boxed{\quad
 {\rm Var}\{E[f(N)\mid B]\}\le q\,{\rm Var}\,f(N),\qquad
 {\rm Var}\{E[g(B)\mid N]\}\le q\,{\rm Var}\,g(B).\quad}              \tag{S15}
\]
后式由两条件投影在中心空间互为伴随。没有把 \(N\to B\) 的相对熵收缩无条件倒向 \(B\to N\)。对任一非负 \(E f(N)=1\) 也有
\[
          {\rm Ent}_\lambda E[f(N)\mid B]\le q\,{\rm Ent}_{\mu_N} f .
\]
这给**真正逐管重抽一遍**的总费用，因为给环迹后各组原变量条件独立。S15 允许任意平方可积的全轴函数，包含罕见轴事件和共同旋转不变量。它没有允许 \(f\) 再依赖完整 \(B\)。

若把条件重抽后的 \(N'\) 作为下一轮轴，下一轮先按新轴重抽**其余原场**，再应用上述步骤，轴转移 \(K=Q\mathcal L(N\mid B)\) 是保 \(\mu_N\) 的正自伴核。直接由 S14 及 Jensen，
\[
 \frac{K(n,dn')}{\mu_N(dn')}=
 \int\frac{r_B(n)r_B(n')}{w_0(n)w_0(n')}\,d\lambda(B)
                    \ge(1-q)^2.                                    \tag{S16}
\]
由 S15 或两步复合的相对熵收缩，每轮中心算子范和熵系数至多 \(q\)。这一步的额外重抽是辅助 Gibbs 操作，没有把它识别成物理时间一步。
