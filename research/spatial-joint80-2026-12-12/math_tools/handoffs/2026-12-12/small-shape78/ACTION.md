# 有限格的单色轴势对抛物线变量严格凸

本页与 [ENTRY](ENTRY.md) 的横截面论证互相独立。使用 [SHAPE (1224)](../small-shape76/SHAPE.md) 中任意轴 \(i\) 的单色势 \(\Phi_i\)，\(n=L_i\ge4\)。不取 \(n\) 或其他周期的极限。

## 1　固定横向频率

设 \(\ell(t)=2-2\cos t\)，固定任意横向符号 \(a\ge0\)。写
\[
 \begin{split}
  y&=\pi-\theta,\quad 0<\theta<\pi,\qquad
          z=\theta(2\pi-\theta)=\pi^2-y^2,\quad c=\cos y,\\
  P_n(v)&=\cosh(n\omega(v)),\qquad
  f_a(t)=(P_n(a+\ell(t))+c)^{-1},\\
  \Phi_{n,a}(\theta)&=\frac1\pi\int_0^\pi
           \log\frac{P_n(a+\ell(t))+c}{P_n(a+\ell(t))-1}\,dt .
 \end{split}                                                       \tag{1343}
\]
则每项 \(\Phi_{n,a}\) 作为 \(z\in[0,\pi^2]\) 的函数严格递增、严格凸。两个端点取连续延拓；另一半角由反射给出。因此有限格完整单色势也有这一性质。

确实 \(d\Phi_{n,a}/dz=(\sin y)/(2\pi y)\int f_a\)，严格正。再对 \(y\) 求其对数导数，因 \(z\) 随 \(y\) 递减，严格凸性的充分条件为
\[
  R_a=\frac{\int_0^\pi f_a(t)^2\,dt}{\int_0^\pi f_a(t)\,dt}
                   <r=\frac{1/y-\cot y}{\sin y}.
                                                                    \tag{1344}
\]
先消去横向符号。\(P_n(v)=T_n(1+v/2)\) 是 Chebyshev 多项式。方程 \(P_n(v)+c=0\) 有 \(n\) 个负根
\(-\ell((2\pi j+\pi-y)/n),\ 0\le j<n\)，因为 \(0<y<\pi\)。故
\(F(v)=(P_n(v)+c)^{-1}\) 严格递减而 \((\log F)'\) 递增。用 \(f_a\,dt\) 归一的概率取期望，微分给
\[
          \partial_a R_a
             =\mathbb E F'(a+\ell)+
                 \operatorname{Cov}(F(a+\ell),(\log F)'(a+\ell))<0 .
\]
协方差非正由取两个独立样本的差乘积立即得到。只需证零横标。

## 2　无限直线的两份精确矩

对 \(f(u)=(\cosh u+c)^{-1}\)，有
\[
 \begin{split}
   I=\int_0^\infty f(u)\,du=\frac y{\sin y},
     &\qquad \int_0^\infty f(u)^2\,du=r I,\\
   \int_0^\infty u^2 f(u)\,du=\frac{\pi^2-y^2}3 I,
     &\qquad \int_0^\infty u^2 f(u)(r-f(u))\,du=\frac23 I^2.
 \end{split}                                                       \tag{1345}
\]
第一式可取 \(x=\tanh(u/2)\) 作有理积分。对 \(c=\cos y\) 微分给第二式。为得第三式，展开
\[
 f(u)=\frac{2}{\sin y}
       \sum_{j=1}^\infty (-1)^{j+1}\sin(j y)e^{-ju},\qquad u>0 .
\]
乘 \(u^2\) 后可逐项积分，所得和用
\(\sum_{j\ge1}(-1)^{j+1}\sin(jy)/j^3=(\pi^2-y^2)y/12\)。
末式直接计算右侧在 \([0,\pi]\) 上的 Fourier 正弦系数得到，系数绝对可和。最后对 \(\int u^2 f/I\) 关于 \(c\) 微分即证第四式。

所以 \(r\) 是以 \(f\,du\) 作权的平均。令 \(F_*(u)=f(u)(r-f(u))\)，其积分是零，且只在一点 \(u_*\) 由负转正。由
\[
 \frac13\le r,\qquad
 \frac r{I^2}=\frac{\sin y-y\cos y}{y^3}\le\frac13
\]
得 \(\cosh u_*=1/r-c\le4\)，故 \(u_*<3\)。两界都由
\(\sin y-y\cos y=\int_0^y v\sin v\,dv\)
配合 \(v\sin y/y\le\sin v\le v\) 给出。

## 3　有限频域的切尾严格小于体内增益

在 (1343) 取 \(a=0\)，换 \(u=n\omega(\ell(t))\)，则
\[
   n\,dt=g_n(u)\,du,\qquad
 g_n(u)=\frac{\cosh(u/(2n))}{\sqrt{1-\sinh^2(u/(2n))}},\qquad
                  0\le u<B=2n\operatorname{arsinh}1 .
\]
有 \(5n/3<B<2n\)，下端用
\((1+t^2)^{-1/2}\ge1-t^2/2\) 在 \([0,1]\) 上积分。
如 [SHAPE (1228)](../small-shape76/SHAPE.md) 的初等密度比较，
\(G_n(u)=g_n(u)-1-u^2/(4n^2)\) 非负递增。确实写
\(x=\sinh^2(u/(2n))\)，则
\(g_n=(1+x)(1-x^2)^{-1/2}\)，其与 \(1+x\) 的差递增，
\(x-u^2/(4n^2)\) 也递增。特别
\(1+G_n(u_*)\le g_n(3)<2\)。

在 \(\int_0^B G_n F_*\) 中用 \(G_n(u_*)\) 代替 \(G_n\) 得下端。结合 (1345)，
\[
 \begin{split}
 \int_0^B g_n F_*\,du
 &\ge\frac{I^2}{6n^2}
    -\int_B^\infty\left(1+G_n(u_*)+\frac{u^2}{4n^2}\right) F_*(u)\,du\\
 &\ge I^2\left(\frac1{6n^2}-4 e^{-B}\right)>0 .
 \end{split}                                                       \tag{1346}
\]
第二行因为 \(u\ge B>6\) 时
\(0\le F_*\le r f\le3r e^{-u}\le I^2 e^{-u}\)，且
\(2+(B^2+2B+2)/(4n^2)<4\)。
末尾 \(24n^2 e^{-5n/3}\le384e^{-20/3}<1\)，可用正指数部分和核实。故 (1344) 成立。不能把有限上端 \(B\) 直接延长到无穷再只用单调性。

## 4　全能量的时间与作用

用 \(SU(2)\) 基本度量，令 \(U(t)=2\Phi_i(2t),\ 0\le t\le\pi\)，
\(\ell_i=\sqrt V/L_i,\ U_{\max}=U(\pi/2)\)。定义
\[
 \begin{split}
 {\cal S}_i(e)&=\ell_i\int_0^\pi\sqrt{2(U(t)-e)_+}\,dt,\\
 {\cal T}_i(e)&=\ell_i\int_{\{U>e\}}\frac{dt}{\sqrt{2(U(t)-e)}},
      \qquad S_i={\cal S}_i(0),\quad T_i={\cal T}_i(0).
 \end{split}                                                       \tag{1347}
\]
这就是 [第 77 轮 ACTION](../small-shape77/ACTION.md) 换到群元角坐标后的归一。置
\(v=4t(\pi-t)/\pi^2\)，则 \(U(t)=B_i(v)\)。以上证明表明 \(B_i\) 严格凸递增。\(B_i'(0)=\pi/L_i\)，由 (1288) 和 \(t=\pi s\) 得到。\(B_i'(1)>0\) 有限，由 (1343) 中的角导数和 \(\sin y/y\to1\) 得到。故 \(B_i'\) 在整个区间有 \(1/P(L)\) 正下端和 \(P(L)\) 上端，后者只需在 \(y=0\) 对有限横向频标求和。

对 \(0\le e<U_{\max}\)，令 \(v_0=B_i^{-1}(e)\)，以
\(v=v_0+(1-v_0)u\) 换元得
\[
 {\cal T}_i(e)
 =\frac{\pi\ell_i}{2\sqrt 2}
    \int_0^1\frac{du}{\sqrt{1-u}}\,
      \left(\int_0^u B_i'(v_0+(1-v_0)q)\,dq\right)^{-1/2}.
                                                                    \tag{1348}
\]
当 \(e\) 增大，内积分对每个 \(u>0\) 严格增大。故 \(\mathcal T_i(e)\) 连续严格下降到正的左极限
\(\pi^2\ell_i/(2\sqrt{2B_i'(1)})\)。在 \(e\ge U_{\max}\) 上时间按 (1347) 取零。由非负积分换序，
\[
 \boxed{\quad
 {\cal S}_i(e) = S_i-\int_0^e\mathcal T_i(v)\,dv
             \ \ge\ (S_i-eT_i)_+,\qquad e\ge0 .
 \quad}                                                            \tag{1349}
\]
特别 \(\mathcal S_i\) 在全非负轴凸，最初的切线是全局下端。这一性质仅用真实有限周期的扭转势，不能单靠端点的线性增长推出。
