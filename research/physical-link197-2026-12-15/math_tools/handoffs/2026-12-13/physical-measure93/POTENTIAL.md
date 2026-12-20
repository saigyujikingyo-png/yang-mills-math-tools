# 在竖边布置零点，控制负空间谱

本页给出[主文](README.md)用的解析构造。记
\[
 A(r)=\mathrm B(1/2,r)/\pi,\qquad L=\log m,\qquad
 3<j<p_* A(1/4),\qquad p_*<p_0<p_1<p<3.
\]
所有参数均固定，随后令 \(m\) 充分大。写 \(a=jL,\ b=pL,\ w=z^{1/4}\)，
在割去负半轴的平面取主值。目标是构造实对称的
\[
          J(z)=\frac{e^{a(1-w)}F(w)}{z-1}.                           \tag{P1}
\]
需要同时满足两项估计。

1. 存在 \(\omega<1,\ \delta>0\)，使 \(F\) 在整个半平面 \(\Re w>\omega\) 全纯，且
   \[
          |F(w)-1|\le C e^{-\delta L}(1+|w|)^{-3}.                 \tag{P2}
   \]
   这里包含原扇形之外的点。它们只用于[正时间反演](THERMAL.md)。
2. 在原扇形 \(|\arg w|<\pi/4\) 上 \(F\) 全纯，\(J\) 在原点附近有界，在无穷远一致趋零。
   负割线两侧除有限点外有连续边值，且
   \[
          \pi^{-1}|\Im J(-k+i0)|\le C m^{p_0}/(1+k),\qquad k>0.     \tag{P3}
   \]
   在固定充分大的 \(k\) 以上，右边还可改成 \(C e^{-c L k^{1/4}}/(1+k)\)。

## 1　反用三角形

在 \(r>1/4\) 充分接近 \(1/4\) 时，\(p_* A(r)>j\)。取 \(\omega<1\) 充分接近 1，
使 \(p_*+j(1-\omega)<p_0\)。在三角形
\[
          0<\Re w<1,\qquad |\arg w|<\pi r
\]
上记竖边的调和测度为 \(h(w)\)。由[第 92 轮 LIMIT 第 1 节](../physical-spectral92/LIMIT.md)，
在竖边内部
\[
        \partial_x h(1-,y)=A(r)(1-\xi^2)^{r-1/2}\ge A(r),
        \qquad -1<\xi<1,\quad w=x+iy .
\]
其中 \(\xi\) 是[三角形映射 (T14)](../physical-spectral92/TRIANGLE.md)的逆边界参数。
本页只用 \(|y|\le1<\tan(\pi r)\) 上的闭段，故导数光滑有界。

在单连通域 \(\Omega=\{x>|y|\}\cup\{x>\omega\}\) 定义
\[
 u(w)=
 \begin{cases}
       j(x-\omega)+p_*[1-h(w/\omega)],& x<\omega,\\
       0,&x\ge\omega .
 \end{cases}                                                       \tag{P4}
\]
单连通性也可由两凸域对交集内任一点星形看出。函数连续且分片调和，在开竖缝上的
\( (2\pi)^{-1}\Delta u\) 是如下正密度乘线元
\[
      \nu(t)=\frac{p_* \partial_x h(1-,t/\omega)/\omega-j}{2\pi},
                   \qquad |t|\le\omega.
\]
确实从左向右取法导数之差即得此式。密度有一致正下端和有限上端。
于是可取固定小 \(\tau>0\)，使 \(j(1-\omega+\tau)<p_0\)，且在
\(\omega-\tau\le x\le\omega-\tau/2,\ |y|<x\) 上 \(u\ge 4\delta>0\)。
这个严格下端来自竖边左导数严格为负。用稍宽的三角形是为了让端部也有这个性质。

## 2　将线密度离散成复零点

设 \(M=\int_{-\omega}^\omega\nu(t)\,dt\)，
\[
        V(w)=\int_{-\omega}^{\omega}\log|w-\omega-it|\,\nu(t)\,dt .
\]
由 \(\Delta\log|w|=2\pi\delta_0\)，\(u-V\) 在 \(\Omega\) 调和。
取实对称全纯函数 \(H\) 使 \(\Re H=u-V\)，虚部在正实轴定为零。
取 \(n=\lfloor LM\rfloor\)，把线段按密度分成 \(n\) 份等质量小段，
取每段的质量中点 \(t_\ell\)，从而零点共轭成对。置
\[
        E(w)=e^{L H(w)}\prod_{\ell=1}^n(w-\omega-it_\ell).
\]
有
\[
 \begin{split}
     &\log |E(w)|\le L u(w)+O(\log(2+L))\quad(w\in\Omega),\\
     &\log |E(w)|= L u(w)+O(1)
        \quad(\omega-\tau\le x\le\omega-\tau/2,\ |y|<x).            \tag{P5}
 \end{split}
\]
逐项说明误差。小段长度在 \(c/n,C/n\) 之间。对数核从距 \(y\) 最近的段向两侧数，
除固定个相邻段外，第 \(k\) 段的一点值与其平均之差的模至多 \(C/k\)，
用对 \(t\) 的导数即可。相邻段上一点值超出平均至多固定常数。
若 \(|x-\omega|\le C'/n\)，将该段放大 \(n\) 倍，用有界密度下
\(\int_0^1|\log v|\,dv=1\) 即得，反之直接用导数。
所以离散和与 \((n/M)V\) 的差从上方是 \(O(\log(2+n))\)，
在与线段分离的有界区域两面均为 \(O(1)\)。
由密度上界 \(V\) 在全域有固定下界，且无穷远为 \(M\log|w|+o(1)\)。
故把 \(n/M\) 换成 \(L\) 保留全域的单侧上端。这也是取下整的用处。

## 3　局部截断后的解析修正

选沿 \(x\) 变化的实光滑函数 \(\chi\)，在 \(x\le\omega-\tau\) 为 0，
在 \(x\ge\omega-\tau/2\) 为 1，介于 0 和 1 之间。记 \(dA\) 为平面面积。
取
\[
     R(w)=\frac1\pi\int_\Omega
           \frac{(1+v)^2\,\bar\partial\chi(v)}{E(v)(w-v)}\,dA(v),
             \qquad F(w)=\chi(w)-\frac{E(w)}{(1+w)^2}R(w).         \tag{P6}
\]
在 \(\bar\partial\chi\) 支撑上，(P5) 给 \(|E|\ge e^{3\delta L}\)。
面积积分只在固定有界集上，\(1/|w|\) 局部可积，故
\(|R(w)|\le C e^{-3\delta L}/(1+|w|)\)。
由 \(\bar\partial_w(1/(\pi(w-v)))=\delta_v\) 得 \(F\) 在 \(\Omega\) 全纯。
这里可将被积密度以零延至全平面，先按分布取导。
这个 Cauchy 积分连续，因删掉半径 \(r_0\) 邻域至多花 \(O(r_0)\) 乘密度上界，
其余部分用连续性即可。(P6) 的实对称性由共轭换元得到。

在 \(x>\omega\)，(P5) 立即给 (P2)。在 \(x\le\omega\)，
\[
       j(1-x)+u(w)
          =j(1-\omega)+p_*[1-h(w/\omega)]\le j(1-\omega)+p_*<p_0.
\]
截断项 \(\chi\) 只在 \(j(1-x)\le j(1-\omega+\tau)<p_0\) 处可非零。
因此 \(e^{a(1-w)}F(w)\) 在这部分的模至多 \(C m^{p_0}\)。
两斜边除顶点和竖缝端点外，调和函数可局部延拓，(P6) 有连续边值。
在原扇形无穷远，\(x\ge |w|/\sqrt2\)，(P2) 给所需的衰减。
以上证明了 (P1)–(P3)。

## 4　负实轴的符号

令
\[
            \sigma(k)=-\frac{1}{\pi F(1)}\Im J(-k+i0).
\]
因 \(F(1)=1+O(e^{-\delta L})>0\)，割线积分给
\[
     \frac{J(z)}{F(1)}
        =\frac1{z-1}+\int_0^\infty\frac{\sigma(k)}{z+k}\,dk .
\]
大圆、小圆和围绕两侧例外点的小半圆都可丢掉，分别用上面的一致衰减与有界性。
负号可以把核 \(1/(z+k)\) 的上沿虚部对照负 Poisson 核复核。
于是空间反演为
\[
              D(y)=e^{by}+\int_0^\infty e^{-b k y}\sigma(k)\,dk,\qquad
     b\int_0^\infty e^{-bzy}D(y)\,dy=\frac{J(z)}{F(1)}
                   \quad(\Re z>1).                                \tag{P7}
\]
特别有
\[
   \int_0^\infty |\sigma(k)|\,dk
   +\sup_{k>0}\big[(1+k)|\sigma(k)|\big]\le C m^{p_0}.
\]
在有限例外点可将密度定为零。此处只得到有符号的空间尾。
正时间反演和空间侧补足成两个正测度的步骤分别见 [THERMAL](THERMAL.md) 与[主文](README.md)。

