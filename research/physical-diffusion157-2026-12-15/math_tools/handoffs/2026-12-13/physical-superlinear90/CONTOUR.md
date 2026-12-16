# 由放大误差反求解析检验函数

设 \(L=\log m\)，本页单独处理一个实谱比较。数字写成有限小数时取精确有理值。
\[
                 b=1.9374,\qquad p=1.06251 .
\]
存在**固定** \(0<a<10^{-5}\)、\(.3333<\gamma<1/3\)，满足下述结论。
设 \(B\ge m\)，\(P(x)=\sum_i\exp(L x\lambda_i)\) 是实谱的正和，
\(Q(x)=\sum_j\chi_j\exp(L x\nu_j)\)，\(|\chi_j|\le1\)。
在 \(m\to\infty\) 时，假设
\[
 \begin{split}
 \lambda_i&\le p,\qquad \sup_j\nu_j\le o(L^{-2}),\qquad
             \sum_j e^{aL\nu_j}=o(B),\qquad P(a)<\infty,\\
 |P(x)-Q(x)|&\le4B\exp[-L b(x^{-\gamma}-1)]\qquad (a\le x\le1),\\
 P(x)+\sum_j e^{L x\nu_j}&\le2e^{pLx}\qquad(x\ge1).
 \end{split}                                                       \tag{C1}
\]
则
\[
                 \sum_{\lambda_i\ge1/2} e^{L\lambda_i}=o(B).
                                                                    \tag{C2}
\]
同一函数作用于全部重数，不用给定谱点的间距。检验方向的构造不需要知道两列的实际位置。应用见 [RAISE](RAISE.md)。

## 1　从一条实边界构造复域

若某条积分线横坐标为 \(S\)，(C1) 给逆变换所允许的指数上端
\[
  J_\gamma(S)=\min_{x>0}\{b(x^{-\gamma}-1)+xS\}
             =b[(1+\gamma)(S/(b\gamma))^{\gamma/(1+\gamma)}-1].
\]
先令 \(\gamma_0=1/3\)，取
\[
  \alpha=(1-\gamma_0)/2,\quad
  B_0=\int_0^1 r^{\alpha-1}(1-r)^{-1/2}\,dr,\quad
  t_0=(\pi/B_0)^{1/\gamma_0},\quad H=\gamma_0 t_0^{-1-\gamma_0}.
\]
设计一个解析函数，使其在边界上满足
\(\Re F=J_{\gamma_0}(\Re z)\)，并且导数在那里是实数。
把导数设成 \(t_0/\sqrt v\)，由 \(J_{\gamma_0}'\) 可读出应有的边界横坐标
\(b H v^{1-\alpha}\)。给定实部后，用以下不完全 Beta 积分补上虚部。
在 \(\mathbb C\setminus[1,\infty)\) 取
\[
 Z(v)=\frac{H}{B_0}\,v\int_0^1 r^{\alpha-1}(1-vr)^{-1/2}\,dr,
                      \qquad z=b Z(v),                           \tag{C3}
\]
平方根在正实取正。因 \(\arg(1-vr)\) 在 \((\arg v-\pi,0)\) 内，
上半平面的像仍在上半平面。实 \(v<1\) 时导数严格正，
因为 \(v(1-vr)^{-1/2}\) 的导数为
\((1-vr/2)(1-vr)^{-3/2}\)。沿上沿 \(v=u+i0,\ u\ge1\)，有
\[
       Z(u+i0)=H u^{1-\alpha}\left[
           1+\frac{i}{B_0}\int_1^u r^{\alpha-1}(r-1)^{-1/2}\,dr
                              \right].                           \tag{C4}
\]
实、虚部都严格增加。下沿取共轭。端点处的可积根奇性给连续延拓，
也可从 \(Z(v)=(H/B_0)v^{1-\alpha}\int_0^v r^{\alpha-1}/\sqrt{1-r}\,dr\)
在 1 附近逐项积分看出。

这里需要全局单射。沿任一射线令 \(w=-v\)，由 (C3)
\[
 Z(v)=-\frac{H}{B_0}w^{1-\alpha}
       \left[\int_0^\infty r^{\alpha-1}(1+r)^{-1/2}\,dr
                      +O(|w|^{\alpha-1/2})\right].
\]
确实沿 \(w\) 射线的积分可旋至正实轴，大圆积分为
\(O(|w|^{\alpha-1/2})\)，小圆为 \(O(|w|^\alpha)\)。
半径大于 2 的余项由 \(|1+r|\ge |r|/2\) 估，故对切口两侧一致。
选择任一实数 \(c>H\)，\(1/(Z(v)-c)\) 在割面上全纯。
先用 \(\sqrt{1-v}\) 映到右半平面再转成圆盘，所得函数连续到闭圆盘，
在无穷点取 0，沿边界为单射，由 (C4) 可知。
对不在边界的值用辩值原理，Jordan 曲线绕数的绝对值为一或零。
内点也不能映到边界，因为开映射将同时覆盖外侧。
故 (C3) 是单叶映射，像为 (C4) 两支**左侧**的区域，含负实轴。
下文在这个区域内用逆函数 \(v=v(z)\)。

## 2　边界费用和实谱收益

定义
\[
 F(z)=\frac{1+\gamma_0}{\gamma_0}\frac{t_0 z}{\sqrt v}
                       -\frac{2b}{\pi}\arcsin\sqrt v .            \tag{C5}
\]
先去掉负实轴，根和反正弦从 \(0<v<1\) 延续。跨负实轴两项同时变号。
\(F\) 为零点处平方根的奇解析函数，\(\cosh(LF)\) 在整个区域全纯。
由
\(Z'=(1-\alpha)Z/v+(H/B_0)/\sqrt{1-v}\) 及 \(t_0 H/B_0=\gamma_0/\pi\)
直接得 \(F'(z)=t_0/\sqrt v\)。在正实区间 \(0<z<bH\) 上 \(F\) 严格凹且 \(F(0)=0\)。
在 (C4) 的上沿或下沿，\(\Re\arcsin\sqrt v=\pi/2\)，故
\[
 \Re F(z) = J_{\gamma_0}(\Re z)>0 .
\]
无穷远时在整个区域及两沿有
\[
              |F(z)|\le C(1+|z|^{1/4}+\log(2+|z|)).
\]
这是因为 \(|z|\asymp |v|^{2/3}\) 而反正弦至多对数增长。

在 \(v_*=6423/10000\)，[端点有理复算](beta_map.py) 给
\[
  1.071<H<1.072,\quad bZ(v_*)>1.06279,\quad
             F(bZ(v_*))-bZ(v_*)>.00015 .
\]
对 \(1/2\le z\le p\)，凹性因而给 \(F(z)-z>.00006\)。

## 3　使整条积分路径有严格余量

为避免在无穷远付正幂，令 \(0<\eta=10^{-6}\)，
\[
  \mathcal D_L(z)=
   \frac{\exp[L(az-\eta\sqrt{3-z})]}{(1-z/3)^2}[1+\cosh(LF(z))].
                                                                    \tag{C6}
\]
\(2<bH<3\)，故新增的实切口在右侧。负实 \(F\) 纯虚，
\(\mathcal D_L(\lambda)\ge0\) 对每个 \(\lambda\le p\) 成立。
在 \(1/2\le\lambda\le p\) 上
\(\mathcal D_L(\lambda)\ge e^{L(\lambda+.00005)}/2\)。
对 \(\nu\le o(L^{-2})\)，
\(|\mathcal D_L(\nu)|\le3e^{aL\nu}\)，所用的是 \(F(z)=O(\sqrt z)\) 在原点附近的行为。

由 (C4)，边界为 \(z=S(y)+iy\)，\(S(0)=bH\)，
\(S(y)\asymp |y|\) 于无穷远，因为积分收敛到严格正常数。
在边界及整个左域、\(|z|\) 充分大时，\(\Re\sqrt{3-z}\ge c_0\sqrt{|z|}\)。
故可先取充分大的 \(Y>0\)，使 \(|y|\ge Y\) 时该域内
\[
             |\Re F(z)|-\eta\Re\sqrt{3-z}<-1.
\]
积分线 \(\Gamma\) 在 \(|y|\le Y\) 用 (C4)，外侧用 \(S(Y)+iy\)。
其有限部分弧长有限。紧段上 \(\Re\sqrt{3-z}\) 的最小值严格为正。
先取小的 \(a>0\)，使 \(a S(Y)\) 小于该最小值乘 \(\eta/4\) 且小于 \(1/4\)。
再取固定 \(\gamma\in(.3333,1/3)\) 充分靠近 \(1/3\)，由紧段一致连续性有某个固定 \(\epsilon>0\) 使整条线上
\[
 a S+|\Re F(z)|-\eta\Re\sqrt{3-z}
     \le \min\{J_\gamma(S),\,S-p+1\}-\epsilon,\qquad S=\Re z.      \tag{C7}
\]
第二个费用可用 \(x=1/2\) 看出，
\(J_\gamma(S)\le b(2^{1/3}-1)+S/2<S-p+1\)，因为 \(S>2\)。
即使更小地选 \(a\)，同一比较仍成立。

## 4　带符号列只用一次

从下向上取
\[
              k(x)=\frac L{2\pi i}\int_\Gamma
                              \mathcal D_L(z)e^{-Lxz}\,dz .
\]
在 \(x<a\) 时向左闭合得零。的确，除指数 \(e^{L(a-x)z}\) 外，
整个左域上的被积函数以 \(|z|^{-2}\) 或更快衰减，
取矩形外框即可。曲线的边界值可以先在紧段向内逼近再取极限。
对 \(\lambda\le p<bH\) 交换积分并用同样的闭合，得
\[
   \int_a^\infty k(x)e^{Lx\lambda}\,dx
     =\frac{1}{2\pi i}\int_\Gamma
        \frac{\mathcal D_L(z)e^{aL(\lambda-z)}}{z-\lambda}\,dz
     =\mathcal D_L(\lambda).
\]
对每个 \(m\)，\([a,1]\) 上各列绝对和由端点和控制。
\(x\ge1\) 时 \(S>p\) 和 (C1) 给绝对可积。
(C7) 在前段用 \(J_\gamma(S)\le b(x^{-\gamma}-1)+xS\)，
在后段用 \(S-p+1\)，分别得
\[
 \left|\sum_i\mathcal D_L(\lambda_i)-\sum_j\chi_j\mathcal D_L(\nu_j)\right|
        \le C L B e^{-\epsilon L}+ C e^{(1-\epsilon)L}=o(B).
\]
第二列本身的模为 \(o(B)\)，第一列逐项非负。只留 \(1/2\) 以上即证 (C2)。

这个构造来自先满足边界的压力等式，再给无穷远单独加衰减。
没有证明在任意可用的解析检验函数中最优。
