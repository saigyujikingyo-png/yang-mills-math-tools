# 一只盒中的变角速度

NR1–18。这里暂不取概率。一步从同一起点构造整个映射，参数 \(\tau\in[0,1]\) 用于定义矩阵指数。实际刀每走一点的时间另计。全页计数测度，三色及四块直和。

## 1　边、面、星

在 [ND1–3](../physical-nodal173/HARMONIC.md) 的四维整盒 \(C\) 上，边长在 \([r,2r]\)，固定切向壁边 \(W\)，余边 \(I\)。写 \(z=(z_I,z_W)\)，\(J_I\) 为非壁边的延零。为免和群大小混淆，下面 \(B_\alpha\) 的 \(\alpha=2,0\) 分别表示面和内点星，
\[
 B_2=D,\quad B_0=\delta,\quad b_\alpha=B_\alpha J_I,\quad
 T=b_2^*b_2+b_0^*b_0,\quad G=(T+\mu^2)^{-1}.
 \tag{NR1}
\]
\(D\) 含壁值，只读至少接一条非壁边的面。内点星只读非壁边，\(\partial=\delta_I^*,\ \Delta=\delta_I\partial\)。正边梯度末减首，星是它的伴随。矩阵 \(T\) 正定，\(b_2 b_0^*=0\)，每方向分量的本轴是 Neumann，横轴是 Dirichlet。故 \(b_2 G b_0^*=0,\ G\partial=\partial(\Delta+\mu^2)^{-1}\)。下文用
\[
 \begin{gathered}
 r=\lceil\beta^{0.473}\rceil,\quad
 d=\lceil\beta^{0.464}\rceil,\quad \omega=d^{-1},\quad
 h=\lceil\beta^{0.182}\rceil,\quad \mu=h^{-1},\quad
 l=\lceil\beta^{0.127}\rceil,\qquad B=1+\log\beta .
 \tag{NR2}
 \end{gathered}
\]
只需充分大 \(\beta\)，\(1\ll l\ll h\ll d\ll r\)。均为裸格长度。\(h\) 在本页专指逆质量长度。本页的 \(l\) 大于 [NR31](TRIAL.md) 的试验平均宽度，二者并用时分别记为 \(l_+,l_-\)。

在每一提升的两份上先取和、差正交坐标，令 \(J\) 在两提升的份差平面上为标准反对称生成元，两个和方向取零，颜色上为恒等。\(e^{\pi J}\) 为同时交换。以同一排序在边、面、星基点置 \(\Theta,\Theta_2,\Theta_0\)，值为 \(\sigma J\theta_x\)，\(\sigma=\pm1\) 在全盒恒定，\(0\le\theta_x\le\pi\)。边和面用正向起点。假定全部一阶相邻差绝对值 \(\le C\omega\)，二阶相邻差 \(\le C\omega^2\)。设
\[
 C_\alpha=B_\alpha\Theta-\Theta_\alpha B_\alpha,\quad
 c_\alpha=C_\alpha J_I,\quad Q_\alpha=1-b_\alpha G b_\alpha^*,\quad
 L=\Theta-J_I\sum_\alpha G b_\alpha^* C_\alpha,\quad A_t=e^{t L}.
 \tag{NR3}
\]
本页 \(L\) 为生成元，非格长。记 \(R_t=e^{t\Theta}\)，\(R_{\alpha,t}=e^{t\Theta_\alpha}\)，省略 \(t\) 表 \(t=1\)。\(C_\alpha\) 固定邻接数，每项为符号乘 \((\theta_e-\theta_j)\sigma J\)，绝对值 \(O(\omega)\)，同类平移一步变化 \(O(\omega^2)\)。每种 \(\ell^p\) 算子范数均 \(O(\omega)\)。

零壁子空间不变，\((A_t z)_W=(R_tz)_W\)，\(\operatorname{tr}L_{II}=0\)，因为空间矩阵在份上标量，各项均带一份迹零的 \(J\)。所以
\[
 \det(A_t)_{II}=1,\quad
 B_\alpha L=\Theta_\alpha B_\alpha+Q_\alpha C_\alpha,\qquad
 B_\alpha A_t-R_{\alpha,t}B_\alpha
 =\int_0^t R_{\alpha,t-s}Q_\alpha C_\alpha A_s\,ds .
 \tag{NR4}
\]
第二式用两个互消的异类块，不要求 \(z_W=0\)。有 \(\|Q_\alpha\|_{2\to2}\le1,\ \|G b_\alpha^*\|\le h\)。由有界扰动的积分式，在 \(|t|\le1\)
\[
 \|A_t-R_t\|_{2\to2}\le Ch\omega,\qquad
 \|B_\alpha A_t-R_{\alpha,t}B_\alpha\|_{2\to2}\le C\omega .
 \tag{NR5}
\]
不带下标的线性算子界取二范。

## 2　输入低频量

对边方向逐组延零到 \(\mathbb Z^4\)，\(\mathcal A_l\) 为向正向 \(\{0,\ldots,l-1\}^4\) 平移的算术平均，二范取全部输出。令 \(W_a\) 为离几何壁至多 \(a\) 的闭盒边，定义
\[
 M(z)=\|\mathcal A_l z_I\|_2+\|z\|_{2,W_{20l}}+
                 (l/h+h\omega)\|z\|_2,\qquad
 N(z)= M(z)+h\|z_W\|_2 .
 \tag{NR6}
\]
有 \(M(A_tz)\le CM(z)\) 及 \(N(A_tz)\le C N(z)\)，因 \(R_t\) 逐组正交，与平均的交换子范数至多 \(Cl\omega\)，再用 NR5。注意 \(W_{20l}\) 含壁，\(h\) 只乘字面壁。

给 \(I\) 上测试列 \(f\)，用 \(\nabla f\) 表同类相邻边差，只读两项皆在 \(I\) 的差。若
\(\|f\|_2\le1,\ \|\nabla f\|_2\le C/h\)，则
\[
                   |\langle z_I,f\rangle|\le C M(z).
 \tag{NR7}
\]
将 \(f\) 延零，减去 \(\mathcal A_l^* f\)。在 \(W_{20l}\) 外每个差沿至多 \(4l\) 步分解，内区二范至多 \(Cl\|\nabla f\|_2\)。余边用二范收缩。平均项移到 \(z_I\) 即得。

沿本轴余弦、横轴正弦分解，若 \(u=Gv\)，则
\[
 \|\nabla u\|_2\le\|T^{1/2}u\|_2,\quad
 \sum_\alpha\|\nabla(b_\alpha u)\|_2\le C\|T u\|_2 .
 \tag{NR8}
\]
后式也只取同类相邻输出。具体将边列沿本轴绕端外半点偶延，横轴绕端点奇延到双倍周期盒。周期二阶差的符号绝对值至多 \(\sum_j|e^{i\xi_j}-1|^2\)，延拓二范损失为固定倍。非壁面及内点星上所读的 \(b_\alpha\) 与该周期差一致，切向零壁即奇延的零值。故第二式成立。由 NR7 对偶，
\[
 \|\mu G^{1/2} z_I\|\le C M(z),\qquad
       \mu\|G b_\alpha^* C_\alpha z\|\le C\omega M(z).
 \tag{NR9}
\]
首式的测试列 \(\mu G^{1/2}v\)，\(\|v\|\le1\)，一阶差至多 \(C\mu\)。次式对 \(v\) 用 \(\mu b_\alpha Gv\)，二范至多一，差至多 \(C\mu\)。左乘 \(C_\alpha^*/\omega\) 后二范仍有界，远离一格边界的差至多 \(C(\mu+\omega)\)，用 NR3 中的系数差。NR7 的内区路径均离这一格有余量，其余以及壁分量直接用 \(W_{20l}\) 项。这里需二阶角差，一阶 Lipschitz 条件单独不够。

## 3　各自的能量变化

设 \(P_\alpha=Q_\alpha B_\alpha\)。直接分列得到
\[
 P_\alpha z = H_\alpha z_I+Q_\alpha B_{\alpha,W}z_W,\quad
 H_\alpha=\mu^2 b_\alpha G,\quad
 \|P_\alpha z\|\le C\mu N(z).
 \tag{NR10}
\]
\(B_{\alpha,W}\) 为壁列。主估计是
\[
 \|(P_\alpha L-\Theta_\alpha P_\alpha)z\|\le C\omega N(z),
 \qquad
 \|(C_\alpha L-\Theta_\alpha C_\alpha)z\|\le C h\omega^2\|z\|.
 \tag{NR11}
\]
逐项验证如下。令 \(\Theta_I\) 为非壁块，
\[
 T\Theta_I-\Theta_I T=\sum_\lambda(b_\lambda^*c_\lambda+c_\lambda^*b_\lambda),\qquad
 G\Theta_I-\Theta_I G=-G(T\Theta_I-\Theta_I T)G .
\]
于是
\[
 (H_\alpha\Theta_I-\Theta_\alpha H_\alpha)z_I
 =\mu^2 c_\alpha G z_I
 -\mu^2 b_\alpha G \sum_\lambda(b_\lambda^*c_\lambda+c_\lambda^*b_\lambda)G z_I .
\]
各项合计以 \(C\omega(\mu^2\|G z_I\|+\mu\|T^{1/2}G z_I\|)\le C\omega M(z)\) 支付，用 \(\|b_\alpha G b_\lambda^*\|\le1\)。同一展开应用到 \(Q_\alpha\) 的交换子，外侧两差给
\(\|[Q_\alpha,\Theta_\alpha]\|\le Ch\omega\)。
故字面壁贡献 \(Q_\alpha C_{\alpha,W}+[Q_\alpha,\Theta_\alpha]B_{\alpha,W}\) 的范数至多 \(Ch\omega\)。再收
\(\sum_\lambda H_\alpha G b_\lambda^* C_\lambda z\)，因 \(\|H_\alpha\|\le C\mu\) 与 NR9 得 \(C\omega M(z)\)。这证首式。次式中 \(C_\alpha\Theta-\Theta_\alpha C_\alpha\) 每项多一次同一角差，其余用 \(\|L-\Theta\|\le Ch\omega\)。

写 \(z_t=A_t z\)。由 NR4，
\[
 \frac{d}{dt}\tfrac12\|B_\alpha z_t\|^2
       =\langle P_\alpha z_t,C_\alpha z_t\rangle .
\]
再导一次，两列共同的 \(\Theta_\alpha\) 因斜对称相消。NR10–11、\(\mu h=1\) 及 NR6 给二阶上端 \(C\omega^2 N(z)\|z\|\)。故
\[
 \boxed{
 \left|\tfrac12(\|B_\alpha A z\|^2-\|B_\alpha z\|^2)
               -\langle P_\alpha z,C_\alpha z\rangle\right|
       \le C\omega^2 N(z)\|z\| .
 }
 \tag{NR12}
\]
保留的一阶项关于粗符号 \(\sigma\) 为奇。两列各有此式，后面原总作用补偿只读面列。若将 \(Q_\alpha B_\alpha z\) 直接按 \(C\|B_\alpha z\|\) 估计，二次增益即失。

## 4　面矩阵的对偶方向

记 \(E=D A-R_2D\)，\(E_I=E J_I,\ K_\mu=G b_2^*\)。定义实面矩阵 \(S\)，用其转置给公式，
\[
             S^*= R_2^*(I-E_I K_\mu R_2^*).
 \tag{NR13}
\]
\(S\) 在颜色上仍为标量。NR5 给 \(\|S-R_2\|\le Ch\omega\)。下面的乘积恒等式保留余项的方向，
\[
 S^*D A-D=R_2^* E(I-J_I K_\mu D)
                          -R_2^* E_I K_\mu R_2^* E .
 \tag{NR14}
\]
第二项范数至多 \(Ch\omega^2\)。第一项括号的非壁输出为
\[
 \mu^2G z_I+\partial f-K_\mu D_W z_W,\qquad
 f=(\Delta+\mu^2)^{-1}\delta z_I .
\]
首末项受 \(C N(z)\) 控制，壁输出仍为 \(z_W\)。有 \(\|\partial f\|\le\|z\|\)，\(\mu\|f\|\le C M(z)\)，后者由 \((\Delta+\mu^2)^{-1}\delta=\delta G\) 与 NR9。

纵向 \(\partial f\) 必须另算。对零边界点列 \(u\)，
\[
 \|Q_2 C_2 J_I\partial u\|
 =\|Q_2 b_2(\Theta_I\partial u-\partial\Theta_0 u)\|
                   \le C\mu\omega\|u\| .
 \tag{NR15}
\]
此处 \(C_2\) 指 NR3 的面交换子。用了 \(b_2\partial=0,\ \|Q_2 b_2\|=\|\mu^2 b_2G\|\le C\mu\)。同样的逐边积差给
\(\|A_t J_I\partial f-J_I\partial(R_{0,t}f)\|\le C\omega(h\|\partial f\|+\|f\|)\)。
代入 NR4 的 \(E\) 积分，用 NR15 及 \(M\) 中的 \(h\omega\) 项得到
\[
 \boxed{\qquad
 \|(S^*D A-D)z\|\le C\omega N(z).
 \qquad}                                                        \tag{NR16}
\]
这一步不用 \(\partial f\) 本身小。只把 \(D A-R_2 D\) 按 NR5 估计会使真曲率的二次部分与角差相乘后损掉一个幂。

## 5　绝对核与包含壁的截断

令 \(\rho_x=1+\min_{y\in x}\operatorname{dist}(y,\partial C)\) 用于边、面、点，\(w_x=r/\rho_x\)。写 \(\|f\|_{p,w}^p=\sum_x w_x|f_x|^p\)。有
\[
 |G(e,e')|\le C(1+a)^{-2}(1+a/h)^{-4},
                     \qquad a=\operatorname{dist}(e,e') .
 \tag{NR17}
\]
按 [ND5](../physical-nodal173/HARMONIC.md) 的双倍周期像，分频取最低球 \(O(\mu)\) 和二进档 \(b\gtrsim\mu\)，符号 \((\sum|e^{it_j}-1|^2+\mu^2)^{-1}\) 每一档的 \(k\) 阶导数至多 \(C_k b^{-2-k}\)，最低球取 \(b=\mu\)。各档作八次离散求和分部得 \(C b^2(1+ba)^{-8}\)。最低球含零频，\(\mu r\gg1\) 保证同一计数上界。级数求和给 NR17，反射像距离至少为原距离减固定常数。

对半径 \(s\ge1\) 有 \(\sum_{a\le s}w_x\le CB s^4 w_{e'}\)，见 [ND12](../physical-nodal173/NORMAL.md)。故 NR17 绝对核的行和、列和、加权列和除以输入权均至多 \(CBh^2\)。用行 Hölder，\(G\) 和其转置在普通及带权 \(1\le p\le\infty\) 范数下都可用这一粗界。所有局部差分及转置权可比。还须多用一次差分。对 \(G b_\alpha^*\) 及转置，沿被差轴的乘子在每档多因子 \(O(b)\)，其第 \(j\) 阶导数相对代价仍为 \(O(b^{-j})\)。在边列上先作上述延拓，再在星或非壁面取差即为 \(b_\alpha G\)。若一面上只剩一个同向非壁输入，缺的那条正是横向奇延的零值。反射差可在相同镜像上直接读周期一阶差。于是绝对核有
\[
       |(b_\alpha G)(x,e)|\le C(1+a)^{-3}(1+a/h)^{-4}.
\]
相应行、列与两方向加权界为 \(CBh\)。这个一次差不能只用差分两端各自的 NR17。按 NR3–4、13 展开，
\[
 \begin{split}
 \|A_t-R_t\|_{p,w}+\|(A_t-R_t)^*\|_{p,w}&\le C B^C h\omega,\\
 \|E\|_{p,w}+\|E^*\|_{p,w}&\le C B^C h\omega,\\
 \|S-R_2\|_{p,w}+\|(S-R_2)^*\|_{p,w}&\le C B^C h^2\omega .
 \end{split}                                                     \tag{NR18}
\]
此处是算子范数，亦适用于无权。第一式在 \(|t|\le1\) 用 \(L-\Theta\) 的积分扰动，\(B^C h\omega=o(1)\)。第二式直接差分第一式再加逐面角差。末式的粗损失仍满足 \(h^2/d=O(\beta^{-0.100})\)。上文 NR9–16 的二范估计用精确乘子，不能在那里把 \(h\) 换成 \(h^2\)。
