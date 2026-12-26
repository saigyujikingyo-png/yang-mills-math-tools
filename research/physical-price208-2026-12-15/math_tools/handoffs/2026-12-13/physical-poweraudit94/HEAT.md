# 配置热流的远距乘积界

令 \(A=D^*D,\ Y=A/a^2,\ P_t=e^{-tY}\)，原圆与 [POWER §5](../physical-speed94/POWER.md) 相同。
本页的 \(t,T\) 是配置热流参数。所有距离按原链接中点的欧氏物理圆距。

## 1　积分系数核查

原稿 17 时 36 分版 (25) 写成 \(y'\le72(y+x),\ y(0)=0\)，
其中 \(x=\|DP_t f\|_2^2\)，\(y=\|B DP_t f\|_2^2\)。
直接积分给
\[
   \int_0^T y(t)\,dt
    \le \int_0^T (e^{72(T-s)}-1)x(s)\,ds
    \le (e^{72T}-1)\frac{a^2}{2}\|f\|_2^2 .                       \tag{H1}
\]
卷积中的 72 在积分时已经消去。故原稿 (26) 分母多出的 72
及后文再除 \(\sqrt{72}\) 并无这一步支持。
例如取 \(x=1,\ y=e^{72t}-1,\ T=1/72\)，(25) 型微分式取等，
\(\int_0^T y=(e-2)/72\) 大于 \((e-1)\int_0^T x/72\)。
该对照只否证从微分式推出更小常数的推理，未对 Wilson 热流本身构造反例。
去掉分母 72 后原稿 (24) 的书面上端仍由时空 Cauchy 得到。

## 2　任意原格上的改进

设各周期格步至少四。取任意 \(q>0\)，令
\[
 c(a,q)=\frac{2}{a^2}\left[6(\cosh(qa)-1)
                        +12(\cosh(qa/\sqrt2)-1)\right].
\]
任意有界 \(f_i\) 和 \(D_{ij}\) 不超过两两支架距离时，有
\[
\begin{split}
 &\left\|P_T\prod_i f_i-\prod_iP_Tf_i\right\|_1\\
 &\qquad\le\sum_{i<j} \|f_i\|_2\|f_j\|_2\prod_{\ell\ne i,j}\|f_\ell\|_\infty
          \inf_{q>0}e^{c(a,q)T}\operatorname{sech}^2(qD_{ij}/2).
                                                                    \tag{H2}
\end{split}
\]
无需规范不变。每对可单独选择参数。空支架常数可先移出乘积。
在 \(a\to0\) 且距离固定时，\(c(a,q)\to12q^2\)，
选 \(q=D_{ij}/(24T)\) 给该因子上端 \(4e^{-D_{ij}^2/(48T)}\)。
取 \(q\downarrow0\) 总可用一。

令 \(X(t)=DP_t f,\ x=\|X\|_2^2,\ d_e=\operatorname{dist}(e,\operatorname{supp}f)\)，
\(h_e=\sinh(qd_e),\ K_e=\cosh(qd_e),\ y=\|hX\|_2^2\)。
光滑初值下 \(hX(0)=0,\ X'=-W X/a^2\)，带权积分分部得
\[
 y'\le a^{-2}\mathbb E\sum_{e,f'\sim e}
           \|W_{ef'}\|(h_e-h_{f'})^2 |X_e|\,|X_{f'}|.
\]
和式计有向对，删去的是非正项 \(-2\langle hX,W hX\rangle/a^2\)。
对任意实数 \(u,v\) 都有
\[
 (\sinh u-\sinh v)^2
      =2(\cosh(u-v)-1)\cosh^2((u+v)/2)
      \le 2(\cosh(u-v)-1)\cosh u\cosh v .
\]
每行六个平行共面邻居中点距 \(a\)，十二个转向邻居距 \(a/\sqrt2\)，
块范数至多一。对 \(K_e|X_e|K_{f'}|X_{f'}|\) 用平方均值，
得 \(y'\le c(a,q)(x+y)\)。由 (H1) 的计算及标量谱定理，
\[
 \int_0^T\|K X(t)\|_2^2\,dt\le\frac{a^2}2 e^{c(a,q)T}\|f\|_2^2,
\qquad
 \|K X(t)\|_2^2
 \le\frac{a^2}2\left[\frac1{e t}+c(a,q)e^{c(a,q)t}\right]\|f\|_2^2 .
                                                                    \tag{H3}
\]
第二式只用 \(t>0\) 和 \(x(t)\le a^2\|f\|_2^2/(2et)\)。
初值按所用链接卷积逼近，可由有界收缩和 \(t>0\) 的谱平滑去掉光滑性。

沿 \(P_{T-t}\prod_i P_t f_i\) 求导，剩余逐对的梯度内积模上端是
\[
     \frac2{a^2}\int_0^T\mathbb E\sum_e|X^i_e(t)|\,|X^j_e(t)|\,dt    \tag{H4}
\]
乘其余上确界。\(K^i_e K^j_e\ge\cosh^2(qD_{ij}/2)\) 源于距离三角不等式和
\(\log\cosh\) 的凸性。用 (H3) 两次和时空 Cauchy 得 (H2)。

另一种直接替换 (26) 的读法是用 (H1) 里的 \(y\) 换成双曲正弦权的平方。
当 \(q=1,\ a\le1\)，有 \(c(a,1)\le24(\cosh 1-1)<14\)。
因 \((e^b-1)/\sinh b\le2\) 及 \(4(e^{14T}-1)\le e^{56T}-1\)，可得
\[
 \int_0^T\|\mathbf1_{d_e\ge b}X(t)\|_2^2dt
       \le \frac{a^2}2\|f\|_2^2\frac{e^{56T}-1}{(e^b-1)^2}.          \tag{H5}
\]

## 3　规范不变局部输入的单位速度版

以下只在 [SPEED](../physical-speed94/SPEED.md) 的细化条件下使用。
\(f_i\) 规范不变、模至多一，允许依赖格，支架距离下极限至少 \(D_{ij}>0\)。
固定物理盒后细化，(H2) 的对应因子可改成
\[
       \inf_{q>0} e^{2q^2T}\operatorname{sech}^2(qD_{ij}/2)
                      \le 4e^{-D_{ij}^2/(8T)} .                     \tag{H6}
\]
右端前的二范数、上确界乘积取同列上极限即可。

用 SPEED 的修正一形式算子 \(L=W+d_Ud_U^*\)，它在真梯度上仍满足
\(X'=-L X/a^2\)。对局部支架距离减 \(2\delta\)、截零、卷积，
上截断取大于环面直径的固定数。沿用 SPEED 的 (7)，令 \(\rho_e=a\phi_e\)，
则逐场
\[
     0\le\rho_e\le d_e,\qquad \rho_e\ge d_e-3\delta-aJ,\qquad
     |\nabla^{\rm conf}\rho_e|\le C_{J,\epsilon}a .
\]
取 \(h=\sinh(q\rho),\ K=\cosh(q\rho)\)，初值仍有 \(hX(0)=0\)。
此时除邻接对误差，还要加
\[
       \frac{2}{\beta a^2}\mathbb E\sum_e
              |\nabla^{\rm conf}h_e|^2 |X_e|^2
           \le \frac{C_{J,\epsilon,q}}{\beta}(x+y).
\]
对好事件，按 SPEED (9) 和双曲函数不等式得 \(y'\) 的上端系数
\(2q^2[(1+2\epsilon)^2+6\epsilon(1+\epsilon)^2]+o(1)\)。
坏事件的粗系数有界，需控制的是时间积分后的加权梯度。

为此用与 SPEED (6) 相同的候选面截断 \(\eta\)，记 \(v(t)=P_t f\)。
以 \(\eta^2 v\) 测试热方程并积分，得
\[
  \int_0^T\mathbb E\eta^2 |X|^2\,dt
      \le a^2\mathbb E\eta^2|f|^2
           +4T\|f\|_\infty^2\mathbb E|D\eta|^2 .
\]
在每一候选集上用棋盘尾及固定步数的导数上端，再对 \(O_R(a^{-4})\)
个中心求和，选 \(c\,t_*m/768>6\)。这里 \(\beta\ge c\log(1/a)\)，
\(t_*=\epsilon^2/(4d)\) 是面价阈值。得到
\(\int_0^T\mathbb E\mathbf1_{\mathcal B}|X|^2dt=o(a^2)\)。
固定盒上 \(K\) 由直径给共同上端，故坏事件可在 (H1) 的卷积中吸收为
\(o(a^2)\)。沿 (H2) 的证明，\(K^i K^j\) 用
\((D_{ij}-6\delta-2aJ)_+\) 的下端。先细化，再令 \(\epsilon,\delta\) 趋零
即证 (H6)。最后取 \(q=D_{ij}/(4T)\)。没有要求 \(J\) 或任一配置梯度常数
在空间平滑参数趋零时仍有一致上端。

## 4　从正弦传播再省去一个远距因子

写 \(z=D_{ij}/\sqrt{8T}>0\)，
\(E_1(x)=\int_x^\infty e^{-s}\,ds/s\)。
在第 3 节的条件下，(H4) 除以两端二范数的对应上端还可以用
\[
                   1-\operatorname{erf}(z)^2+\frac2\pi E_1(2z^2).
                                                                    \tag{H7}
\]
严格表述是 (H4) 的上极限至多 (H7) 乘两端二范数积的上极限。
这包括某一端范数可能趋零的列。对 \(z\to\infty\) 式中主项为
\(2e^{-z^2}/(\sqrt\pi z)\)，近距可另用 (H2) 的一。

令 \(U_a=D A^{-1/2}\) 在核上为零，\(\|U_a\|\le1\)。
取任意二范数至多一的原格一形式 \(h_a\)，仅允许在离 \(f\) 支架至少 \(b\)
的边上有非零分量，系数可读全场。固定 \(u\ge2\)，在 SPEED (10)
之后保留未用的标量余量，取 \(\lambda=u-1,\ r_0<b\)。
好集的余量可保留为 \((u^2-\lambda^2)a^2/2\)。
由于该远端的距离权为平台，得到
\[
  \limsup_a\left|\left\langle h_a,U_a
                   \frac{\sqrt{Y}}{Y+u^2}f\right\rangle\right|
       \le \frac{\sqrt2\,e^{-(u-1)r_0}}{\sqrt{u^2-(u-1)^2}}
                  \limsup_a\|f\|_2 .
\]
左边等于与 \(aD(A+u^2a^2)^{-1}f\) 配对的上极限。
令 \(r_0\uparrow b\)。对交叉测度
\(\langle h_a,U_a\mathbf1_{dx}(Y)f\rangle\) 在单点紧化上取任一弱极限。
实预解乘子在无穷点为零。有限部分的正弦变换 \(S(s)\) 满足
\(\int_0^\infty e^{-us}S(s)\,ds=O_b(e^{-ub})\)。
由 [实轴矩法](../../2026-12-12/bulk-seven67/WAVE.md) 得 \(S(s)=0\) 于 \(0<s<b\)。
忽略有限个低次矩不改变 Laurent 级数在所用圆外的收敛。
对有界区间 \(I\subset[0,b)\) 及 \(\psi\in L^1(I)\)，于是
\[
 \lim_a\left\|\mathbf1_{d_e\ge b}\,U_a
               \int_I\psi(s)\sin(s\sqrt Y)f\,ds\right\|_2=0.         \tag{H8}
\]
确实积分后的乘子在无穷点消失，且 \(h_a\) 可取该投影向量的单位方向。
这一步只给积分后的正弦波结论，未令格上的单个正弦乘子在无穷点连续。

对固定 \(t>0\)，有
\[
  a^{-1}X(t)= U_a\int_0^\infty p_t(s)\sin(s\sqrt Y)f\,ds,\qquad
  p_t(s)=\frac{s\,e^{-s^2/(4t)}}{2\sqrt\pi\,t^{3/2}} .
\]
由半轴高斯余弦变换分部积分即得。把两端正弦积分分成有限小区间及远尾。
若两个小区间 \(I,J\) 的上端之和小于 \(D_{ij}\)，
可给两边各留正余量，用 (H8) 使边标号上的两支架不相交，误差趋零。
其它区间用 Cauchy 和 \(\|U_a\|\le1\)。
放开远尾，细分区间，得到固定 \(t\) 的 (H4) 被积函数上极限至多
\[
             2\left(\limsup_a\|f_i\|_2\|f_j\|_2\right)
                   \int_{s+r\ge D_{ij}}p_t(s)p_t(r)\,ds\,dr .
\]
在 \(t\ge\delta>0\) 可用 \(2/(\pi t)\) 支配。
在 \(0<t<\delta\) 用 (H2) 证明中的 (H4) 估计，
先取固定 \(q=D_{ij}/(24\delta)\) 后细化，费用至多
\(4e^{-D_{ij}^2/(48\delta)}\)，因此可令 \(\delta\downarrow0\)。

最后 \(p_t\) 总质量为 \(1/\sqrt{\pi t}\)，相应概率密度为
\(s e^{-s^2/(4t)}/(2t)\)。两份独立积分变量和超过 \(D\) 的积分为
\[
 e^{-D^2/(4t)}+\int_0^D\frac{s}{2t}
                  e^{-(s^2+(D-s)^2)/(4t)}ds
       =e^{-2u^2}+\sqrt\pi\,u e^{-u^2}\operatorname{erf}(u),
             \qquad u=D/\sqrt{8t}.
\]
再按 \(2\,dt/(\pi t)\) 从零到 \(T\) 积分即为 (H7)。
此处独立的只是积分变量，原 Wilson 场始终只有一份。

## 5　再用波前的端点相消

第 4 节只按绝对值积分正弦权。一侧可利用端点本身的零矩，
使 (H7) 在远距的渐近首项再减半。写
\[
 \Psi_t(b)=\min\left(1,\tfrac12+\frac{8t}{e^2 b^2}\right)\quad (b>0),
 \qquad \Psi_t(0)=1 .
\]
在 (H8) 同样的支架条件下，有
\[
 \limsup_a a^{-1}\|\mathbf1_{d_e\ge b}X(t)\|_2
     \le \frac{e^{-b^2/(4t)}}{\sqrt{\pi t}}\Psi_t(b)\,
                                                   \limsup_a\|f\|_2 . \tag{H9}
\]
\(b=0\) 时由谱定理还可把 \(\Psi_t(0)\) 换成
\(c_s=\sqrt{\pi/(2e)}\)。

证明时以该向量的单位方向配对，沿实现上极限的子列取第 4 节的弱极限测度，
记它的有限部分为 \(\nu\)，总变差不超过 \(\limsup\|f\|_2\)。
对 \(b>0\) 有
\[
      S(s)=\int\sin(s\sqrt x)\,d\nu(x)=0\qquad (0\le s\le b).
\]
端点 \(s=b\) 由**有限部分**的连续性给出。
热梯度乘子在无穷点消失，故相应极限为
\(\int_b^\infty p_t(s)S(s)\,ds\)。
可从其内层正弦乘子中减去 \(\tfrac12\sin(b\sqrt x)\)，
无需把有限格未积分的正弦波当作连续乘子。

条件在 \(s\ge b\) 后，把 \(p_t\) 除以该段总质量
\(e^{-b^2/(4t)}/\sqrt{\pi t}\)。令 \(y=b(s-b)/(2t)\)，
\(\alpha=t/b^2\)，其归一密度为
\[
             q_\alpha(y)=(1+2\alpha y)e^{-y-\alpha y^2},\quad y\ge0.
\]
它与 \(e^{-y}\) 只在半轴内部交叉一次，
因为 \(\log(1+2\alpha y)-\alpha y^2\) 严格凹，
零点处导数为正且在无穷处趋于负无穷。
由两者尾分布的差得
\[
  \int_0^\infty|q_\alpha(y)-e^{-y}|\,dy
        =2\sup_{y\ge0}e^{-y}(1-e^{-\alpha y^2})
        \le 8\alpha/e^2 .
\]
对任意实数 \(\omega\)，有
\(\left|(1-i\omega)^{-1}-1/2\right|=1/2\)。
取 \(\omega=2t\sqrt x/b\)，把此式乘 \(e^{ib\sqrt x}\) 再取虚部，
即得扣除端点半份正弦后乘子的绝对值至多 \(1/2+8\alpha/e^2\)。
也可完全不扣，直接用一。由 \(\nu\) 的总变差即得 (H9)。

令 \(D=D_{ij}>0\)，则 (H4) 在与 (H7) 相同的意义下还可用
\[
 \boxed{\displaystyle
 \frac2\pi\int_0^T\frac{dt}{t}
    \left[c_s e^{-D^2/(4t)}
      +\int_0^D\frac{s}{2t}\,
         e^{-(s^2+(D-s)^2)/(4t)}\Psi_t(D-s)\,ds\right].}             \tag{H10}
\]
只把第一端的正弦积分分成小区间。由 (H8)，对于区间上端 \(s<D\)，
它的边分量在离第一端 \(s+\epsilon\) 外的二范数趋零，
剩下的边距第二端至少 \(D-s-\epsilon-o(1)\)。
对第二端直接使用 (H9)，再细分区间、让余量趋零。
若 \(s\ge D\) 则用第二端的无截断谱界 \(c_s\)。
可先沿子列令两端二范数分别收敛，以保留乘积的上极限。
其余时间积分的支配和近零截断完全同于第 4 节。

令 \(z=D/\sqrt{8T}\to\infty\)。
在 \(s\le3D/4\) 上，\(\Psi_t(D-s)=1/2+O(T/D^2)\) 一致成立。
在 \(3D/4\le s\le D\) 上指数至多 \(-5D^2/(32t)\)，
首项指数至多 \(-D^2/(4t)\)。
故 (H10) 的渐近值为
\[
                   (1+O(z^{-2}))\,\frac{e^{-z^2}}{\sqrt\pi z}.
\]
这给出 (H7) 主项的一半。这里比较的是推导出的上端，
没有给出真实 Wilson 读数的匹配下端。
