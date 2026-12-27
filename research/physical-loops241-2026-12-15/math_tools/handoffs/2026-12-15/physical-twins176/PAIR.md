# 两份同时带速度时的总作用校准

2026-12-17，TD57–73。沿 [TD1–12](LOCAL.md)。本页给任意分层的光滑试验一个等式和一致上端。只改动两份的时间边，故两个硬号都不变。新增的分摊依赖两个场，目的是让密度的代价可由任一份支付。下一页 [MARK.md](MARK.md) 将分别用在两种速度项上。

## 1　用一张原面构造速度

在每份的每胞只取 \(e=4x,\ p=e+\hat1\) 两个起点的正时间边。沿 TD4，令
\[
 S_x=A_e/|A_e|_{\rm HS}^2,\quad
 b_{e,i}=\delta_p(S_x)_{i\bullet},\quad v_p=S_x^\top f_e,
 \qquad f_e\cdot b_e=1+\delta_p v_p . \tag{TD57}
\]
末式由乘法公式，\(\delta_p\) 只在私边的三个缩放方向取伴随。没有除单边力。所有未写的速度分量为零。记
\[
 B_0=b/\sqrt B,\quad c_0=Dy\cdot B_0
           =1+B^{-1}\sum_x\delta_p v_p,\quad d_0=\delta B_0 .
 \tag{TD58}
\]
正向作用速度的单位为 \(y=Y/\sqrt B\)。固定任意大的常数 \(A_0\)。在 \(Y\le A_0 B\) 上有
\[
 \begin{split}
 &|B_0|+|c_0|\le C,\quad |d_0|\le C\sqrt B,\qquad
    \|D B_0\|_{\rm op}\le C/\sqrt B,\\
 &|D^j B_0|+\sqrt B|D^j c_0|+|D^j d_0|\le C_j\quad(j\ge1).
 \end{split}\tag{TD59}
\]
正阶张量均取全部槽平方和的根，除明列的算子范数。确实 \(D^j S_x=O_j(\beta^{-j/2})\)，\(|b_e|+|v_p|\le C(1+|f_e|+|f_p|)\)，其正阶指定导数有界，用 \(\sup |f_i|\le C\sqrt\beta\)。对 \(\delta_e b_e,\delta_p v_p\) 的每个正阶指定导数上端为 \(C_j(1+|f_e|+|f_p|)\)。每项仅含固定邻域，每个非空导数字只命中有界个胞。故各自和的正阶全张量范数至多 \(C_j(\sum_x[1+|f_e|^2+|f_p|^2])^{1/2}\)，用 \(|f|^2\le CY\)。空字由同一和去掉平方根支付。矩阵 \(D B_0\) 逐行逐列只有固定个非零元。联络或右架换算只补本根上的 \(O(\beta^{-1/2})\) 系数。

取光滑截断 \(\theta(Y/B)\)，在 \(Y\le A_0B\) 上为一，在 \(Y\ge (A_0+1)B\) 上为零，\(0\le\theta\le1\)。取光滑 \(r(c)\ge1/4\)，在 \(c\ge1/2\) 时等于 \(c\)。定义全局单份的
\[
 R=\theta B_0/r(c_0),\qquad d=\delta R,\qquad
 \|DR\|_{\rm op}\le C/\sqrt B,\qquad
 |R|+|D^jR|+|D^j d|\le C_j\quad(j\ge1).
 \tag{TD60}
\]
因为 \(Y/B\) 和 \(c_0\) 的每一阶正阶导数在支撑上都为 \(O_j(1/\sqrt B)\)，\(d\) 中乘 \(d_0\) 的系数被微分时仍满足所需上界。在 \(\theta=1,\ c_0\ge1/2\) 上，\(Dy\cdot R=1\)。

有小常数 \(a_*>0\) 使
\[
 E e^{a_*d^2}\le C,\qquad
 \Pr\{Y>A_0B/2\text{ 或 }c_0<3/4\}\le C e^{-c B}.
 \tag{TD61}
\]
第一式对 \(d=\delta R\) 分部，\(E d e^{td}=tE e^{td}R\cdot Dd\)，正负 \(t\) 分别积分。第二式的高作用部分取 \(A_0\) 足够大用 [SH34](../physical-shell169/SHELL.md)。对 \(\delta(\theta v/\sqrt B)\) 同样分部，其正阶导数由 TD59 的同一证明有界，在 \(Y\le A_0B/2\) 上等于 \(\sqrt B(c_0-1)\)。故有指数上端。两式均为原律结论。

还有一项空间乘子。对依赖两份的任意光滑张量 \(w\)，
\[
 E |w|^2\mathscr G(R)\le C E(|w|^2+|Dw|^2).
 \tag{TD62}
\]
因为 \(K_*\mathbf1=0\)，去掉逐场有界的共同因子 \(\theta/r(c_0)\) 后，空间输出第 \(a\) 行等于
\(B^{-1/2}\sum_x K_*(a,x)\delta_p v_p\)。
把 \(w\) 移入散度。按 [OD7](../physical-order166/README.md) 一次散度上端，平方费用逐行至多
\[
 C B^{-1}\sum_x |K_*(a,x)|^2
 E[|w|^2+(|w|^2+|Dw|^2)|f_e|^2].
\]
将所有行相加时，\(\sum_a|K_*(a,x)|^2\le C\)。这里若在全空间直接用此式，再对 \(f_e Dw\) 用 SH12，需要两阶。为保留 TD62 的一阶，先用 \(\theta w\) 代替 \(w\)，把 \(\theta\) 也移入散度，\(1/r(c_0)\) 留在外面。此时 \(|f|^2/B\le C\) 在所需支撑上，\(D\theta\) 也有界，即得 TD62。没有假定空间低频平坦。

## 2　按两份较小的散度控制代价

在乘积空间写 \(y_+=y_1+y_2\)，\(d_i,R_i,c_{0i}\) 为相应单份量。随场分摊
\[
 \theta_1=\frac{1+d_2^2}{2+d_1^2+d_2^2},\quad
 \theta_2=1-\theta_1,\qquad
 \mathcal R=(\theta_1 R_1,\theta_2 R_2),\quad \mathfrak d=\delta\mathcal R .
 \tag{TD63}
\]
于是
\[
 \begin{split}
 &|\mathfrak d|\le C+\min(|d_1|,|d_2|)\,C,\qquad
 |\mathcal R|+|D^j\mathcal R|+|D^j\mathfrak d|\le C_j\ (j\ge1),\\
 &D y_+\cdot\mathcal R=1
 \qquad (Y_i\le A_0 B,\ c_{0i}\ge1/2,\ i=1,2).
 \end{split}\tag{TD64}
\]
在 \(\mathfrak d=\sum(\theta_i d_i-D_i\theta_i\cdot R_i)\) 中，假定 \(|d_1|\ge|d_2|\)，则 \(|d_1|\theta_1\le\sqrt{1+d_2^2}\)。各阶 \(\partial^j_{d_1,d_2}\theta_i\) 为 \(O_j((2+d_1^2+d_2^2)^{-j/2})\)。这既控制大散度被微分后的项，也说明不能再把 \(D\mathcal R\) 的算子范数当成 \(O(B^{-1/2})\)。

令 \(\Phi_s\) 是 \(\mathcal R\) 的流，\(\phi_{i,t}\) 为 \(R_i\) 的单份流。\(J_s(X)\) 是把 \(X\) 送到 \(\Phi_s X\) 的相对原律正向雅可比。对任意 \(\varepsilon>0\)，输入点 \(X=\Phi_s X'\)，有
\[
 \begin{split}
 &\Phi_s(X')_i=\phi_{i,\tau_i}(X_i'),\qquad
   \tau_i=\int_0^s\theta_i(\Phi_v X')\,dv,\quad |\tau_i|\le|s|,\\
 &J_s(X')=\exp(-\int_0^s\mathfrak d(\Phi_v X')\,dv)
 \le C_\varepsilon\exp(C_\varepsilon s^2+
                         \varepsilon\min_i|d_i(X_i)|^2).
 \end{split}\tag{TD65}
\]
用 TD64 从积分终点往回估计。雅可比的任意固定阶导数至多为自身乘 \(C_j e^{C_j|s|}\)。在随流平行架或右架下，\(D\Phi_s\) 的算子范数至多 \(e^{C|s|}\)，\(D^j\Phi_s\ (j\ge2)\) 和 \(D^j\tau_i\ (j\ge1)\) 的全张量范数至多 \(C_j e^{C_j|s|}\)。具体在右架下，一阶变分满足 \(\dot J=(D\mathcal R+\mathrm{ad}_{\mathcal R}/\sqrt\beta)J\)，括号符号按右架约定。括号矩阵逐球，Hilbert–Schmidt 范数至多 \(C|\mathcal R|/\sqrt\beta\)。一阶保留算子范数，微分其方程后每个非齐次项至少有一份正阶系数导数或高阶变分，按 TD64 用全槽范数，余下一阶变分按算子范数。逐阶积分即可。\(D^j\Phi_s\) 在此指一阶变分矩阵的 \(j-1\) 阶架导数。由积分式同样控制 \(\tau_i,\log J_s\)。**不把恒等矩阵计入全槽范数。**

在固定输入点 \(X\) 以固定时间 \(-s\) 求导，输出为 \(X'=\Phi_{-s}X\)。有
\[
 (D\Phi_{-s} A)_i=
       (D\phi_{i,\tau_i(-s,X)})_{\rm 固定时长} A_i
                       +R_i(X_i') D\tau_i(-s,X) A .
 \tag{TD66}
\]
单份第一项的矩阵与恒等之差按算子范数至多
\(C|s|e^{C|s|}/\sqrt B\)。这里用 TD60，另用 \(R_{i,e}=O((1+\sqrt\beta)/\sqrt B)\) 上控右架括号。因此在右架下
\[
 \begin{split}
 &\left|K_* a_\Sigma\left(
 ((D\phi_{i,\tau_i})_{\rm 固定时长} A_i)_i\,;\ X'\right)\right|\\
 &\hspace{8mm}\le |K_* a_\Sigma(A;X)|
     + C e^{C|s|}\,|A| .
 \end{split}\tag{TD67}
\]
确实每个力分量变化至多 \(C |s|\sqrt{\beta/B}\)，用其固定邻接和单根速度。原力上确界 \(C\sqrt\beta\)，空间算子范数 \(O(L)\)，故新增系数至多 \(C |s|e^{C|s|} L\sqrt{\beta/B}\)。在原历史上 \(L\sqrt{\beta/B}\) 有界。TD66 的第二项稍后用 TD62。

## 3　把整层送到同一总和

取固定小 \(\alpha>0\)，有限多个整数 \(l\)。给光滑速度 \(A_l\) 和 \(q_l=\sqrt m\,\delta A_l\)，支撑于
\[
    Y_i\le 3A_0 B/4,\quad c_{0i}\ge 2/3\quad(i=1,2),
        \qquad |y_+-l|\le 2\alpha\sqrt B .\tag{TD68}
\]
给 \(\eta\) 为支撑在 \((-1,1)\) 的非负单位光滑密度。对给定输入 \(X\) 与 \(r\) 取
\[
 s=y_+(X)-l-r,\qquad X'=\Phi_{-s} X .
 \tag{TD69}
\]
由 TD59、60、64，所经每点仍在 TD64 末行的区域。具体沿流 \(c_{0i},Y_i/B\) 的导数均为 \(O(1/\sqrt B)\)，先取 \(\alpha\) 小再取格长大。故 \(y_+(X')=l+r\)。对光滑 \(w\) 把 \(w(X')\) 作试验，固定 \(r\) 求导。得到速度
\[
  A_l'(X',s)=D\Phi_{-s}(X) A_l(X)
                    -\mathcal R(X') (D y_+(X) A_l(X)),
 \qquad D y_+(X') A_l'(X',s)=0 .
 \tag{TD70}
\]
第一项固定时间求导，第二项是时间变动。写 \(X=\Phi_s X'\)，对 \(r\) 用 \(\eta(r)dr\) 平均，先把 \(r\) 换成 \(s\)，再**固定 \(s\)** 把 \(X\) 换成 \(X'\)。
\[
 \begin{split}
 \widehat A&=\sum_l\eta(y_+(X')-l)
          \int_{\mathbb R}J_s(X') A_l'(X',s)\,ds,\\
 \widehat q&=\sum_l\eta(y_+(X')-l)
          \int_{\mathbb R}J_s(X') q_l(\Phi_s X')\,ds,\qquad
 \sqrt m\,\delta\widehat A=\widehat q .
 \end{split}\tag{TD71}
\]
两处积分均限制在 \(|s|\le 2\alpha\sqrt B+1\)。在此区间对所有支撑内的输入均有 \(y_+(\Phi_{-s}X)=y_+(X)-s\)，故无需扩到更大时间。固定 \(r\) 的映射降维，不能直接求它的逆雅可比。两份只动时间边，所以任意有界的两份空间读数 \(b\) 满足
\[
 \langle b,\widehat q\rangle=\sum_l\langle b,q_l\rangle .
 \tag{TD72}
\]

对任意小的 \(\varepsilon>0\)，有常数 \(C_\varepsilon\) 使
\[
 \boxed{\begin{split}
 &\|\widehat q\|^2+\mathcal N(\widehat A)+\mathcal G_\Sigma(\widehat A)\\
 &\ \le C_\varepsilon\sum_l E e^{C_\varepsilon(y_+-l)^2+
                        \varepsilon\min(d_1^2,d_2^2)}
  \left(|q_l|^2+\sum_{j=0}^{d'} |D^j A_l|^2+|K_*a_\Sigma(A_l)|^2\right).
 \end{split}}\tag{TD73}
\]
\(d'\ge\max(1,d)\) 固定充分大。证明中 \(l\) 在输出端的重叠有界。对 \(s\) 积分用 \(e^{-s^2}ds\) 的 Cauchy，平方后回到输入，两个雅可比消去一个。正阶导数用 TD65 之后的变分界、TD59 和支撑上的 \(D^j y_+=O_j(1)\)，余下 \(e^{C(1+s^2)}J_s\) 由 TD65、\(|s|\le |y_+-l|+1\) 支付。空间项对 TD66 第一项用 TD67。其余皆为 \(R_i(X_i')\) 乘一只标量，在输出端先对这只标量用 TD62，它的一阶导数按同样的换元界支付。没有要求 \(A_l\) 与参与校准的任何边独立。结合 TD12，这是原固定两份的估计。
