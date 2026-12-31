# 两端自由补齐与过去墙上的二次极小值

沿 [WI1–4](Boxes.md)。本页先给逐场几何界，真实作用的一阶导数放在 [Score.md](Score.md)。记 \(0<\gamma<1/8\)，允许角尾
\[
 h_i=2\theta_i\mathbf1_{\{\theta_i>\gamma\}},\qquad
 \mu=\rho\sum_{i\in Q}h_i^2,\qquad
 A_i=\operatorname{pr}_{\gamma}(\operatorname{Im}g_i).
 \tag{IA1}
\]
其中 \(\operatorname{pr}_\gamma\) 为虚四元数球的正交投影。两端实际转动仍是原 \(g\)。当 WI4 限制 \(\Theta\le\delta\) 时，可取 \(\gamma=\delta,\ \mu=0\)。更一般地，以下只需 \(\rho E+\mu+\gamma+\rho m/D^2\) 足够小。所有式中的常数允许依形状、\(C_0\) 及事先给定的失效幂，均与选表及本次选出的见证无关。

## 1　真实两端和小盒总面价

令 \(P\) 为沿 \(x\) 余程固定正长的普通圆，\(P^\partial\) 为 \(x=0\) 的墙边缘。在
\[
 d\nu=|u(q)v(S_gq)|\,dq\,d\Lambda_c(g)
\]
上按各自的 \(P(dU\mid q)\)、\(P(dU\mid S_gq)\) 独立补齐两个全场，记为 \(U^0,U^1\)，联合正测度记为 \(\widehat\nu\)。直接表若另有掩膜，先用未掩膜支配。按 [ST4](../physical-stagger285/Stagger.md)，对任一只依单端全场及 \(g\) 的事件 \(F\)
\[
 \widehat\nu\{F(U^\tau,g)\}\le C\sqrt{\Pr_{P\Lambda}\{F(U,g)\}},
 \qquad \tau=0,1.                                                   \tag{IA2}
\]
即对两端 Haar 范数作 Cauchy，目标端先对 \(dq\,\Lambda_c\) 作 \(q\mapsto S_gq\)。控制及本次 \(g\) 不变。然后才用热列平方受普通圆墙边缘支配，并积回本端全场。普通圆无须在这个左乘下不变。

若积分中 \(v\) 用未校正的原表值 \(g^{\rm raw}\)，先按 \(S_{g^{\rm raw}}q\) 补齐。目标端在全圆将需要校正的所有时间层作同时整体翻号。给 \(c,g^{\rm raw}\) 后这些号已固定，且翻号保持 \(c\)。因此在上述 Cauchy 和 ST4 之后，可用该翻号在 \(P(dU\mid c)\) 上保测的事实，仍得 IA2。以下 \(U^1\) 是如此校正的目标场，\(g\) 也取校正值。这样不要求 \(|v|\) 是中心偶函数。

以下在见证层用法向坐标 \((j,t)\)，\(j=|x|\ge0\)，每侧分别处理，首墙是 \(j=0\)。令 \(H_p^\tau=|1-U^\tau_{\partial p}|\)，\(S(U)=\frac12\sum_p H_p^2\)。取两侧 \(|x|\le 100D+20,\, |t|\le 20D+20\) 及 \(Q\) 扩两格中的全部面，包含所需的一个邻域。记
\[
                  \mathcal S=\rho\sum_{p,\tau}(H_p^\tau)^2 .       \tag{IA3}
\]
两份场都取本来的未改面价。每盒面数至多 \(C D^2 n^2\le C_{C_0} L\)。[DX6](../physical-defect159/README.md) 或 [GP6](../physical-fourpath286/Gaussian.md) 的单面分向估计和 \(k^{O(1)}\) 个几何盒的并界给
\[
          \mathcal S\le C_p
\]
除 \(\widehat\nu\) 质量 \(O_p(k^{-p})\) 外成立，后者用 IA2 预先加倍尾幂。可以只在指定时间带内检查所用面。这里外扩只用于证明普通圆的概率。特别，真实的 \(O(L)\) 体积界是本证明对选址范围的约束。

下文假设 \(\mathcal S\le C_p,\ \rho E+\mu\le1\)。二维切向正边 \(e=il\) 只取两头在 \(Q\) 的边。对于切向键表 \(Y\) 与点场 \(Z\)，定义实线性映射
\[
       (\partial_Y Z)_e=Z_i Y_e-Y_e Z_l .
\]
点、边二范均是计数二范。\(Z\) 可为任意四元数，右乘 \(Y_e^{-1}\) 后的实虚部分量正交。沿法向路 \(P\) 搬运时，若该路在点 \(i\) 上的积为 \(P_i\)，则点场搬为 \(P_i^{-1}Z_iP_i\)，键表搬为 \(P_i^{-1}Y_e P_l\)，分别记 \(\mathcal T_P Z,\mathcal T_PY\)。这两种搬运与 \(\partial\) 相容且等距。法向步 \(l\) 平移切向键的弦差就是一张混合面的 \(H_p\)。

## 2　离墙半圆与面积误差

在 \((j,t-1/2)\) 平面，半径为 \(u\) 的半圆盘选中全部中心 \((j+1/2,t)\) 模长小于 \(u\) 的格面，\(j\ge0\)。记 \(u_r=((1/2)^2+r^2)^{1/2}\)。对 \(u_r<u<u_{r+1}\)，选中格面的边界去掉首墙直段，余下是一条有向弧 \(P_u\)，从 \((0,-r)\) 到 \((0,r+1)\)，方向使圆盘在左侧。取 \(u\ge u_1\)，端点等号按零测忽略。按每行的连续前缀和其长度先升后降，弧长 \(\le C r\)，弧全在距半径 \(u\) 至多两格的壳。每条法向边在一侧至多被总长一的 \(u\) 区间经过，因为它分隔的两个面心相距一。以下积 \(du/u\) 与逐整数半径的权 \(1/r\) 可比，因 \(u_{r+1}-u_r\asymp1\)。

设 \(Y_r\) 是过去墙 \(t=-r\) 的切向键，\(Y_r^+\) 为 \(t=r+1\) 的切向键。记 \(H_{-,r}\) 为 \(-r\to0\) 的墙时键积，\(W_r^\tau\) 为 \(-r\to r+1\) 的墙时键积，\(C_u^\tau\) 为 \(P_u\) 的积。短弧所需的 \(r\le 8D\)，故不遇其余改层。两端有共同的 \(Y_r,Y_r^+,H_{-,r}\)，并且
\[
 \begin{aligned}
 W_r^1&=G_r W_r^0,\quad G_r=\operatorname{Ad}_{H_{-,r}}g,\quad
 A_r=\operatorname{Ad}_{H_{-,r}} A,\qquad
 B_u=C_u^1(C_u^0)^{-1},\\
 (Z_u^\tau)_e&=C_u^\tau(i)Y_r^+(e)C_u^\tau(l)^{-1},\qquad
 Z_u^1(e)=B_u(i)Z_u^0(e)B_u(l)^{-1}.
 \end{aligned}                                                     \tag{IA4}
\]
此处终点取 \(r+1\) 使半圆关于接缝中点对称。WA1 只读 \(-r\)，因而未改变它的时间参数。

在 \(u_1<u<u_{8D}\) 上有
\[
 \rho\int\frac{du}{u}\left\{\sum_\tau\|Z_u^\tau-Y_r\|_2^2
               +\|\partial_{Y_r}B_u\|_2^2
               +r^{-2}\|B_u-G_r\|_2^2\right\}\le C\mathcal S .      \tag{IA5}
\]
前项逐步望远镜后用弧长 \(C r\) 作 Cauchy，再用每根法向边的覆盖长度至多一。第二项由 IA4 与前项的三角。末项逐点以两个端点的 \(|C_u^\tau-W_r^\tau|\) 相加，按盘内面填充。这一项不能每个半径重新付整盒。对任意法向面弦距 \(H_p\) 和半径 \(s\) 写
\[
 N_s(i)=\sum_{p\parallel jt,\;\mathrm{dist}(p)\le C s} H_p(i).
\]
对固定 \(C\) 使用 IA3 覆盖已用的范围。内盘可换成该盘中任一固定重数的子集，有
\[
                \rho\sum_{s\ {\rm 二幂}}\frac{\|N_s\|_2^2}{s^2}
                                      \le C'\mathcal S .          \tag{IA6}
\]
按距原点 \(a\asymp 2^h\) 的壳，至多 \(C a^2\) 张面，首壳含原点。由 Cauchy，每壳贡献除 \(s\) 后至多 \(C(a/s)\) 倍该壳二范。再用 \(\sum_{h\ge0}2^{-h}<\infty\) 的二范卷积即得。按二幂分组完成 IA5。后文若一条法向闭路由固定只数坐标线段及半圆的一段围成，同样可用 \(C N_s\)。例如先沿每条路的端点作水平射线到外侧公共竖线，再沿竖线闭合，将每个竖步与射线之间的面逐行填入。半圆的竖向步单调，固定只数的线段重复每一行至多固定次。水平段沿同一行相消。这个填充只用非交换积的弦三角，不把非交换环积写成有向面积和。

## 3　由两端共同过去墙决定的平滑角场

令
\[
 \begin{aligned}
 Q_r(X)&=\rho\|\partial_{Y_r}X\|_2^2+\rho r^{-2}\|X-A_r\|_2^2,\qquad
 X_r=\arg\min_{X:Q\to\operatorname{Im}\mathbb H}Q_r(X),\\
 K_r&=Q_r(X_r),\qquad M_r=\rho r^{-2}\|X_r-A_r\|_2^2 .
 \end{aligned}                                                      \tag{IA7}
\]
只取 \(Q\) 的内边，不施加边界值。有限维严格凸性给唯一解，投影到半径 \(\gamma\) 的球不扩张且与共轭相容，所以 \(|X_r(i)|\le\gamma\)。由正规方程取 \(P=X_r\) 得 \(\|X_r\|_2\le\|A_r\|_2\le\sqrt m\)。对任意虚场 \(P\)
\[
 \rho\langle\partial_{Y_r} P,\partial_{Y_r} X_r\rangle
       =\rho r^{-2}\langle P,A_r-X_r\rangle,\qquad
 \rho\|\partial_{Y_r}(P-X_r)\|_2^2\le Q_r(P)-K_r.                 \tag{IA8}
\]
用 \(P=\operatorname{Im}B_u\) 作竞争者，IA1 给
\(\|P-A_r\|_2\le \|B_u-G_r\|_2+\|h\|_2\)。由 IA5，逐二幂 \(s\) 记 \(\bar K_s,\bar M_s\) 为 \(r\in I_s=[s,2s)\) 的整数均值，有
\[
                        \sum_{s\le4D}\bar K_s\le C_p .           \tag{IA9}
\]
这一步真正用到两端存在低价补齐。仅拿一端的离墙弧不能代入同一竞争者。

### 跨档少付的量

取 \(a\) 均匀于 \(I_s\)，\(r\) 均匀于 \(I_{4s}\)，\(b\) 均匀于 \([4s,5s)\)，三者独立。按三段
\[
          (0,-a)\longrightarrow (b,-a)\longrightarrow
                 (b,-r)\longrightarrow(0,-r)
\]
在 \(U^0\) 内搬运，记作 \(\mathcal T\)。令
\[
 H=\sqrt\rho\,\|\mathcal T Y_a-Y_r\|_2,\qquad
 J=\frac{\sqrt\rho}{s}\|\mathcal T A_a-A_r\|_2.
\]
对 \(s\le D\) 合计有
\[
                    \sum_s E(H^2+J^2/\gamma^2)\le C\mathcal S.    \tag{IA10}
\]
确实 \(H\) 每路二范平方先付路长 \(C s\) 乘混合面平方和。横段所在的 \(-a,-r\) 和时段所在的 \(b\) 分别有最大原子 \(\le 1/s\)，路径都在 \(c s\le\max(j,|t|)\le C s\) 上，故相邻壳只有固定次重数。\(J\) 用真过去墙路径闭合，按共轭弦差上端 \(2\gamma\) 倍环弦距及 IA6。后者不需要位置平均。

将 \(\mathcal T X_a\) 代入 \(Q_r\)。梯度范增量至多 \(2\gamma H\)，这里梯度已乘 \(\sqrt\rho\)。质量项的平方根至多 \((a/r)\sqrt{M_a}+J\)，且 \(a/r\le1/2\)。于是
\[
 K_r\le K_a-\tfrac12 M_a+
     C\{\gamma H\sqrt{K_a}+\gamma^2 H^2+J^2\}.
\]
平均后在 \(s,4s,\ldots\) 上望远镜。两条序列的起点 \(\bar K_1,\bar K_2\) 均至多 \(C(\rho E+\gamma^2\mathcal S)\)，因为 \(A\) 在下端的梯度由 \(E\) 控制，前四步的真实时面加上三角即可。由 IA9–10 和 Cauchy
\[
 \boxed{\quad
 \sum_{s\le D}\bar M_s+\sup_{s\le4D}\bar K_s
       \le C_p(\rho E+\gamma).
 \quad}                                                             \tag{IA11}
\]
后文若需 \(\sum_{s\le2D}\bar M_s\)，只在外侧多取一档即可。也可按下页将角向截断支撑放在 \(D/2\) 内，保持原界。IA9 仅给有界总量，IA11 则使质量误差的总量很小。两者不能互换。

## 4　同档的比较规则

记 \(b_*=\rho E+\mu+\gamma\)。考虑以下各项中使用的路组。各尺度 \(s\le D\) 有总质量至多常数的非负权，两个过去半径 \(a,r\asymp s\) 的边缘权都至多 \(C/s\)，每个半径只出现在固定几个邻档内，且都小于 \(2D\)。设路的搬运 \(\mathcal T\) 从 \((0,-a)\) 到 \((0,-r)\)，在某一端 \(\tau\) 取值。要求 IA10 的总界仍成立。记 \(\mathbb E_s\) 表这些非负权积分，允许同一半径多条路，权不必归一。则
\[
 \sum_s\mathbb E_s\,\rho\|\partial_{Y_r}(\mathcal T X_a-X_r)\|_2^2
                                                 \le C_p b_* .      \tag{IA12}
\]
证明对这一路和逆路分别用 IA8 第二式。把
\(Q_r(\mathcal T X_a)-K_r\) 与 \(Q_a(\mathcal T^{-1} X_r)-K_a\) 相加。梯度的总差至多
\(C\{\gamma H(\sqrt{K_a}+\sqrt{K_r})+\gamma^2 H^2\}\)，两个新质量项至多 \(C(M_a+M_r+J^2)\)。再用 IA9–11，边缘权上端保证每个均值只支付固定次。只要一个方向就可用非负性丢去另一个。

若路经过同一法向点 \(p\)，写 \(P_a,P_r\) 为分别从 \(a,r\) 到这一点的两条路。\(Y(p)\) 是该点的切向键。设另有
\[
 \sum_s\mathbb E_s\,\rho
       \{\|\mathcal T_{P_a}Y_a-Y(p)\|_2^2+
          \|\mathcal T_{P_r}Y_r-Y(p)\|_2^2\}\le C_p .               \tag{IA13}
\]
则 IA12 左边也可换成
\(\sum_s\mathbb E_s\rho\|\partial_{Y(p)}(\mathcal T_{P_a}X_a-
\mathcal T_{P_r}X_r)\|_2^2\)。把 \(Y_r\) 搬到 \(p\) 后，替换成 \(Y(p)\) 只多 \(C\gamma^2\) 倍 IA13。后面用的路均在离根壳上，IA10 的 \(H\) 项已由 IA13 给出，\(J\) 项仍按 IA6。
