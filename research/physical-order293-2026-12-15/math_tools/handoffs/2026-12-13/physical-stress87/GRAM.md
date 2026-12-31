# 固定时间区间内逆 Gram 的多项式尺度与精确常数

本节的读数与[第 86 轮 MUNTZ (57)、(58)](../physical-shear86/MUNTZ.md) 完全相同。令 \(C>0\) 为十月混合或任一支撑相的 \(D,D\) 正时间函数。固定 \(0<l<u<\infty\)。每阶 \(n\) 任取互异 \(t_i\in[l,u]\)，不要求嵌套，不要求最小间距。记
\[
 L_n=2\sum_{i=1}^n t_i,\qquad
 D_n=\inf_{\sum c_i=1}
   \frac{\sum_{ij}\overline c_i c_j C(t_i+t_j)}{C(2l)} .
\]
四个结论如下。

* 若 \(H(t)=t^6C(t)\) 在无穷远慢变，包括 [LONGITUDINAL (54)](LONGITUDINAL.md) 的全部情况，则
\[
                 \boxed{D_n\sim 720\, C(L_n)/C(2l).}             \tag{73}
\]
* 无论是否有隙、是否有任何幂律，原来的纵向光锥系数都等于
\[
             \boxed{c=\frac{\pi^2 C(2l)}{5760}
                           \lim_{n\to\infty}L_n^6 D_n.}          \tag{74}
\]
* 任给 \(p>0\)，有
\[
 \boxed{\displaystyle
    \sum_{n\ge1} n^{p-1}D_n<\infty
      \quad\Longleftrightarrow\quad
    \int_1^\infty t^{p-1} C(t)\,dt<\infty .}                     \tag{75}
\]
当 \(p>6\)，又等价于 \(c=0\) 且 \(\int_{(0,1]}s^{-2-(p-6)/2}(d\sigma+d\rho)<\infty\)。特别当 \(c=0\) 时，(75) 的临界上确界为 \(6+2\eta_*\)，含无穷的可能。
* 因而在实际混合表上，若 \(\limsup\mathcal V\le V(6)\)，则**任一**下述现象足以推出同一提取全相的共同正隙。其一是 (73) 的比值不趋 1。其二是某个 \(p>6\) 通过 (75) 左侧。其三是 \(L_n^6D_n\) 在某个无界子列上小于 \(n^{-\delta}\)，其中 \(\delta>0\) 固定。最后一条由 (73) 和正慢变函数 \(H(t)=t^{o(1)}\) 得到。没有在这些陈述中证明实际方差上界。

## 1　小能量的密度

写 \(C(t)=\int_0^\infty e^{-tE}w(E)dE\)，\(w\) 非负非降，见 [READER (50)](../physical-shear86/READER.md)。这也由 [LIFT (5)](LIFT.md) 的求角前壳直接给出。对 \(E>0\)，由积分从 \(E\) 至无穷有
\[
          w(E)\le e C(1/E)/E \lesssim E^5+E^7 .                 \tag{76}
\]
后式用了 (6) 的长距界和原 UV 首项。若 \(H\) 慢变，令 \(L\to\infty\)，则
\[
       w_L(x):=\frac{w(x/L)}{L C(L)}
             \ \longrightarrow\ x^5/120,\qquad
       w_L(x)\lesssim 1+x^7 \quad(x\ge0).                        \tag{77}
\]
第一式在每个紧区间上一致。事实上概率测度 \(e^{-x}w_L(x)dx\) 的 \(\int e^{-jx}\) 为 \(C((1+j)L)/C(L)\to(1+j)^{-6}\)。推到 \(e^{-x}\in[0,1]\) 上用多项式稠密性得测度收敛，极限为 \(e^{-x}x^5 dx/120\)。在任一点左右用小区间平均夹住单调密度，再利用极限连续性，得一致结论。原点取右极限。对第二式，\(x\le1\) 用单调，\(1\le x\le L/T\) 用 \(C(L/x)/C(L)\lesssim x^7\)，这是由 \(C(t/2)/C(t)\to64<128\) 在 \(t\ge T\) 逐次二分得到。除以 \(x\) 即足够。\(x>L/T\) 时用 (76) 和 \(L^2H(L)\to\infty\)。正慢变的幂下界也可在二倍点逐次比较，中间用 \(C\) 非增。

## 2　指数空间的缩放极限

下文略写 \(L=L_n\)。在 \(x\ge0\) 取空间
\(\mathcal P_n=\mathrm{span}\{e^{-t_i x/L}\}\)，以 \(dx\) 作底测度。评价核记为 \(K_n(x,y)\)。由 [MUNTZ (52)–(53)](../physical-shear86/MUNTZ.md) 的正交系 \(f_j\) 有
\[
 K_n(x,y)=L^{-1}\sum_{j\le n} f_j(x/L) f_j(y/L),\qquad
                         K_n(x,x)\le1 .
\]
在每个固定紧集上一致有
\[
 K_n(x,y)\to K(x,y)=\int_0^1
                   J_0(2\sqrt{vx})J_0(2\sqrt{vy})\,dv .           \tag{78}
\]
事实上令 \(v_j=2\sum_{i\le j} t_i/L\)，对 (52) 中 \(f_j(-x)\) 的系数生成函数用 \(z/L\) 代入。其对数在每个固定复圆盘上为 \(v_j z+O(1/n)\)，误差对 \(j\le n\) 一致。Cauchy 系数界和再除一次 \(k!\) 得
\[
        \frac{f_j(x/L)}{\sqrt{2t_j}}
          =\sum_{k\ge0}\frac{(-v_j x)^k}{(k!)^2}+o(1)
          =J_0(2\sqrt{v_jx})+o(1).
\]
用网格增量 \(2t_j/L\) 作 Riemann 和即得 (78)。

对 \(g\in L^2(0,1)\)，零延拓到正半轴，记
\[
           (\mathscr H g)(x)=\int_0^1 J_0(2\sqrt{vx})g(v)dv .
\]
这是平面径向 Fourier 变换的一种单位归一表示。确实取 \(F(y)=g(|y|^2)\)，用 \((2\pi)^{-1}\int e^{-ik\cdot y}F(y)d^2y\) 作 Fourier 变换，角积分给 \(\widehat F(k)=\frac12(\mathscr H g)(|k|^2/4)\)。角积分公式从指数的幂级数逐项积分也得。Plancherel 即给 \(\|\mathscr H g\|_2=\|g\|_2\)。

任何 \(q_n\in\mathcal P_n,\ q_n(0)=1\) 若 \(\|q_n\|_2\) 有界，有子列在每个紧集上一致趋于 \(q=\mathscr H g,\ \int_0^1g=1\)。事实上把 \(q_n\) 在基 \(f_j(x/L)/\sqrt L\) 上的系数除以 \(\sqrt{2t_j/L}\)，置于区间 \((v_{j-1},v_j]\)，取 \(v_0=0\)。所得分段常数函数的 \(L^2\) 范数恰为 \(\|q_n\|_2\)。取弱收敛子列后，由上面的逐基一致估计和 \(J_0(2\sqrt{vx})\) 关于紧段参数 \(x\) 在 \(L^2(0,1)\) 中的连续性即得。

## 3　极限空间的最小值

对 \(q=\mathscr H g,\ q(0)=1\)，有
\[
                 \int_0^\infty x^5 |q(x)|^2 dx
                  \ \ge\ 6(5!)^2 .                              \tag{79}
\]
只需考虑左侧有限的情形。由上面的平面表示，\(F\in H^5(\mathbb R^2)\)。对 \(D=\partial_1+i\partial_2\)，有 \(D(y_1+i y_2)=0\)，故在原点外
\[
 D^5 F=2^5(y_1+i y_2)^5 g^{(5)}(|y|^2).
\]
这在每个环带上也按弱导数成立，可先将径向函数作平滑径向卷积再取极限。Plancherel 给
\[
               \int_0^\infty x^5 |q(x)|^2 dx
                       =\int_0^1 v^5 |g^{(5)}(v)|^2dv .
\]
\(g\) 在零外局部 \(H^5\)，且在 1 以右为零，故到 4 阶为止的左迹在 1 为零。对 \(v>0\) 由 1 向左积分五次，继而对 \(v\in(0,1)\) 积分得
\[
       1=\int_0^1 g(v)dv=-\frac1{5!}\int_0^1 v^5 g^{(5)}(v)dv.
\]
绝对可积由上式的加权平方和 Cauchy–Schwarz 保证。再用同一不等式即 (79)，等号由 \(g(v)=6(1-v)^5\) 在 \([0,1]\) 上取得。

现在有 (73) 的下界。若归一后的最小值 \(D_n C(2l)/C(L)=\int |q_n|^2 w_L dx\) 沿某子列有界，则因 \(K_n(x,x)\le1\)，
\[
   \int_0^{1/2}|q_n|^2dx\le\tfrac12\|q_n\|_2^2,\qquad
   w_L(x)\ge w_L(1/2)\gtrsim1\quad(x\ge1/2).
\]
所以 \(\|q_n\|_2\) 有界。应用第 2 节的紧性和 (77)、Fatou、(79)，最小值的下极限至少为 \(6(5!)^2/120=720\)。

## 4　任意实际节点上的试验函数

下述步骤控制大能量端。只用 (78) 在紧段的极限不足以得到需要的上界。

固定正整数 \(j\)，取奇数 \(m\ge j\)，整数 \(N\ge j\)。以 \(d\mu(\theta)\) 表示 \([0,1]\) 上正比于 \(\theta^N(1-\theta)^j d\theta\) 的概率。置 \(r_i=t_i/L\)，对有理函数定义 \([\,\cdot\,]_-\) 为去掉无穷处的多项式部分。令
\[
 A_\theta(z)=\prod_{i=1}^n\left(1-\frac{2\theta r_i}{z+r_i}\right),\qquad
 P_n(z)=\left[z^m \int_0^1 A_\theta(z)\,d\mu(\theta)\right]_- .
\]
\(P_n\) 只有可能出现在 \(-r_i\) 的简单极点，故是 \(\mathcal P_n\) 中某个 \(p_n\) 的 Laplace 变换。下面有
\[
 \begin{split}
 &p_n\longrightarrow p=\mathscr H g\quad\text{在各紧段上一致},\\
 &g(v)=\frac1{m!}\int_0^1(\theta-v)_+^m\,d\mu(\theta),\qquad
   p_n(0)\longrightarrow\int_0^1\frac{\theta^{m+1}}{(m+1)!}d\mu(\theta)>0,\\
 &\sup_n\int_0^\infty(1+x^{2j})|p_n(x)|^2dx<\infty .             \tag{80}
 \end{split}
\]
前两式从固定 \(|z|=1\) 上 \(A_\theta(z)\to e^{-\theta/z}\) 一致成立得到，因 \(\sum r_i=1/2,\ \max r_i=O(1/n)\)。\(P_n\) 中 \(z^{-1-k}\) 的系数为 \(p_n^{(k)}(0)\)，它们在全部 \(k,n\) 上有界，极限为 \((-1)^k\int\theta^{m+1+k}d\mu/(m+1+k)!\)。用 \(J_0\) 的幂级数和 \(\int_0^\theta v^k(\theta-v)^m dv=\theta^{m+k+1}k!m!/(m+k+1)!\) 即得所写的 \(g\)。

证明最后一式只须在虚轴上对 \(P_n\) 和 \(P_n^{(j)}\) 估 \(L^2\) 范数。对 \(|y|\ge2\)，前述 Laurent 系数界给 \(P_n^{(a)}(iy)=O_a(|y|^{-1-a})\)。余下用一次复变形。设 \(y\ge0\)，把 \(\theta\) 积分沿
\[
             \theta=v+i v(1-v),\qquad 0\le v\le1
\]
进行，因权重为多项式而合法。\(y<0\) 用共轭路径。令 \(b=v(1-v)\)。对每个 \(i\)，在 \(z=iy\) 处分母模平方减分子模平方为
\[
  |iy+r_i|^2-|iy+(1-2\theta)r_i|^2
                       =4r_i b\,[\,|y|+(1-b)r_i\,].
\]
移动 \(z\) 至多 \(\varepsilon b (|y|+L^{-1})\)，上式改动至多 \(4r_i|\theta|\,\varepsilon b(|y|+L^{-1})\)。由于 \(r_i\ge l/L\)，固定足够小的 \(\varepsilon>0\) 就能使该圆盘无极点且每个因子模至多 1。由 Cauchy 估计，在 \(0\le a\le j\) 时
\[
 \left|\frac{d^a}{dz^a}\int A_\theta(z)d\mu(\theta)
                                  \Big|_{z=iy}\right|
            \lesssim (|y|+L^{-1})^{-a}.
\]
这里沿弧的密度绝对值至多常数乘 \(b^j\)，足以吸收 \(b^{-a}\)。再乘 \(z^m\) 并求至多 \(j\) 次导，因 \(m\ge j\)，在 \(|y|\le2\) 上一致有界。去掉的多项式部分次数固定、系数有界。Fourier 的 Plancherel 即给 (80)。

## 5　精确上界和光锥读数

在 (80) 取 \(j=4,m=5\)，再令 \(q_n=p_n/p_n(0)\)，只取充分大的 \(n\)。由 (77) 的增长上界及 (80) 的八次矩，\(\int_{x>A}|q_n|^2 w_L dx=O(1/A)\) 对 \(A>1\) 一致。于是
\[
       \limsup_n \frac{D_n C(2l)}{C(L)}
           \le\frac1{120}
              \frac{\int_0^1 v^5 \mu([v,1])^2dv}
                   {(\int_0^1\theta^6 d\mu/6!)^2}.
\]
确实，(80) 的 \(g^{(5)}(v)=-\mu([v,1])\)，可直接应用第 3 节的平面公式。其零延拓在 \(v=1\) 至少四阶连续，在 \(v=0\) 处从右光滑。最后令 \(N\to\infty\)，\(\mu\) 趋于 \(\delta_1\)，故上界趋于 \((6!)^2/(120\cdot6)=720\)，与下界相等。这证明 (73)。

若 \(c>0\)，由 [LIFT (6)](LIFT.md) 有 \(H(t)\to8c/\pi^2\)，代入 (73) 即得 (74)。若 \(c=0\)，改用 \(L^5w(x/L)\)，由 (76) 它逐点趋于零且受 \(O(x^5+x^7)\) 控制。上述相同的固定 \(N\) 试验函数即给 \(L^6D_n\to0\)。这个推导不要求 \(H\) 在 \(c=0\) 时慢变。

## 6　精确可和阶数

从第 3 节的前半区估计和 \(q_n(0)=1\) 得
\[
       D_n C(2l)\ge\frac{w(1/(2L))}{2L}.
\]
于是若 (75) 左侧成立，\(\sum n^{p-2}w(1/(4un))<\infty\)。在相邻倒数点之间用单调性，得 \(\int_0^1 E^{-p}w(E)dE<\infty\)，等价于 (75) 右侧。后一等价只须对 \(t\ge1\) 用 Tonelli，令 \(x=tE\)，高端由固定正时间阻尼吸收。

反向取 \(2j+1>\max\{8,p\}\)，在 (80) 用任意固定的奇数 \(m\ge j\)。在 \(0\le x\le1\) 用 \(w(x/L)/L\le e C(L)\)，在 \(2^k\le x\le2^{k+1}\) 用 (76) 的第一步和 (80)，得
\[
     D_n C(2l)\ \lesssim\
        C(L)+\sum_{k\ge0}2^{-(2j+1)k} C(L/2^{k+1}).
\]
只估大 \(n\) 即足够。将 \(L\) 下界换为 \(2ln\)。若 (75) 右侧成立，按相邻整数区间比较正递减 \(C\)，有
\[
 \sum_{n\ge1} n^{p-1} C(ln/2^k)
    \lesssim 2^{pk}\int_{l/2^{k+1}}^\infty t^{p-1}C(t)dt
    \lesssim (1+k)\,2^{\max\{p,8\}k}.
\]
其中零端用 \(C(t)=O(t^{-8})\)。从而对 \(k\) 可和。最后若 \(p>6\)，(30) 的两项尾积分在 \(t^{p-1}dt\) 权中由 \(W\) 的同阶矩控制，常数分别可取 \((2/3)/(p-6)\) 和 \((4/3)/(p-4)\)。光锥常数项须为零。由 [LONGITUDINAL (53)](LONGITUDINAL.md) 完成逆矩识别。临界 \(p=6\) 时第一项增加对数权，故不把 \(p>6\) 的逆矩等价式直接外推到等号。

