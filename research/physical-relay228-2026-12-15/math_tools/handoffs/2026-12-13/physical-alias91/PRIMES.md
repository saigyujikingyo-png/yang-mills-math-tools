# 供两段独立选模数用的素数下端

这里只需对数宽度至少 \(1/(30\log m)\) 的素数窗口。以下给自足的弱下端，避免让证明依赖未定量的素数渐近式。

记 \(L=\log m\)，当 \(m\) 充分大，
\[
    |y-L|\le 2,\qquad \frac1{30L}\le r\le\frac1{10}
    \quad\Longrightarrow\quad
    \sum_{\substack{p\ {\rm prime}\\ |\log p-y|\le r}}\log p
                                    \gg m r .                   \tag{P1}
\]
隐常数绝对。证明只用直线 \(\Re s=1\) 上至二阶导数的对数幂上端。

## 一、对数导数

取 \(\zeta(s)=\sum_{n\ge1}n^{-s}\) 于 \(\Re s>1\)。按整数 \(N\ge1\) 分部求和，
\[
 \zeta(s)=\sum_{n\le N}n^{-s}
             +\frac{N^{1-s}}{s-1}
             -s\int_N^\infty\{v\}v^{-s-1}\,dv .
\]
这给 \(\Re s>0\) 上除去 \(s=1\) 的全纯延拓，极点留数为一。对 \(1\le|t|\le2T,\ 1\le\sigma\le2,\ T\ge16\)，取 \(N=\lceil T^2\rceil\) 并逐项求导得
\[
         |\zeta^{(j)}(\sigma+it)|\ll_j(\log T)^{j+1}
                      \qquad(0\le j\le3).
\]
有限和按 \(n^{-1}\log^j n\) 求和，第二项分母模至少一，积分项至多 \(O_j((1+T)N^{-1}(1+\log N)^j)\)。

在 \(\sigma>1\) 的绝对收敛 Euler 乘积上用
\(3+4\cos v+\cos(2v)=2(1+\cos v)^2\ge0\)，得
\[
 \zeta(\sigma)^3\,|\zeta(\sigma+it)|^4\,|\zeta(\sigma+2it)|\ge1 .
\]
固定 \(t\ne0\) 后，若 \(\zeta(1+it)=0\)，左端随 \(\sigma\downarrow1\) 趋零，矛盾。更定量地，对 \(1\le|t|\le T\)，取 \(b=(\log T)^{-12}\)，由 \(\zeta(1+b)\ll1/b\) 得
\[
 |\zeta(1+b+it)|\gg b^{3/4}(\log T)^{-1/4}=(\log T)^{-37/4}.
\]
移至 \(1+it\) 的绝对误差不超过 \(O(b\log^2 T)=O((\log T)^{-10})\)。故直线上的倒数模为 \(O((\log T)^{10})\)。写
\[
              G(s)=-\frac{\zeta'(s)}{\zeta(s)}-\frac1{s-1}.
\]
在 1 的奇点可去，余下有界段用连续性，两次求导后在整段上有
\[
       \max_{|t|\le T,\ 0\le j\le2}|G^{(j)}(1+it)|
                                  \ll(\log(3+T))^{36}.            \tag{P2}
\]

## 二、用一个有符号核局限窗口

令 \(\Lambda(n)=\log p\) 当 \(n=p^k,\ k\ge1\)，其余为零。写
\[
                 \nu=\sum_{n\ge2}\frac{\Lambda(n)}n\delta_{\log n}.
\]
[LINEAR (9) 的初等上端](../physical-seed89/LINEAR.md) 给 \(\sum_{p\le X}\log p\ll X\)，高次素数幂另占 \(O(\sqrt X\log^2 X)\)。所以 \(\nu\) 在任何单位区间的质量一致有界。

取非零实偶 Schwartz 函数 \(\psi\)，其 Fourier 变换光滑且紧支撑，例如从一个实偶光滑紧支撑函数作逆变换。固定充分大的绝对 \(B\)，使
\[
 \varphi(x)=(1-x^2)\psi(Bx)^2,\qquad c=\int_{\mathbb R}\varphi(x)\,dx>0 .
\]
这由换元后括号为 \(1-u^2/B^2\) 得到。\(\varphi\) 的 Fourier 变换仍光滑紧支撑，\(|x|\ge1\) 时 \(\varphi(x)\le0\)。定义 \(\varphi_r(x)=\varphi(x/r)\)，用 \(e^{-itx}\) 的变换约定，\(\widehat\varphi_r(t)=r\widehat\varphi(rt)\)。

对测度差先乘上 \(e^{-b x}\)，其中 \(b>0\)。Euler 乘积求对数导数给
\[
 \int_0^\infty e^{-bx-itx}\,(d\nu(x)-dx)=G(1+b+it).
\]
以 \(\varphi_r(x-y)\) 测试，Fourier 反演再令 \(b\downarrow0\)，得
\[
 \int_0^\infty\varphi_r(x-y)(d\nu(x)-dx)
     =\frac1{2\pi}\int_{\mathbb R}
          e^{-ity}\widehat\varphi_r(t)G(1-it)\,dt .
\]
左端用单位区间质量界，右端先固定 \(r,y\)，在 Fourier 紧支撑上取极限。右式分部积分两次，\(\|\partial_t^j\widehat\varphi_r\|_1=O_j(r^j)\)，由 (P2) 得
\[
     O\big(y^{-2}\log^{36}(3+1/r)\big)=o(r)
\]
在 (P1) 的范围内一致。普通 \(dx\) 的积分为 \(cr+o(r)\)。因窗口外测试函数非正、内部有共同上端，窗口内 \(\nu\) 至少为 \(c' r\)。去掉 \(O(m^{-1/2}\log^2 m)\) 的高次素数幂质量，其余各点乘回 \(p\asymp m\)，即得 (P1)。

此处的导数估计只求充分大时的严格量级。没有为具体数值的 \(m\) 给出起始阈值。
