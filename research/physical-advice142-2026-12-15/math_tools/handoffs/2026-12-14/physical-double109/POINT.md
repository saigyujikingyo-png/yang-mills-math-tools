# 精确单动量格点的谱、除数权和真实阈值

在[单轴高温读数 (D2)](README.md)及[谱表示 (D15)–(D18)](THRESHOLD.md)下假定无严格初值。设 \(S=(x,Y,Z)\in I\Subset(0,\infty)^3\)，令
\[
   N_{S,m}(T)=\#\{i:1\le E_i(S)\le T,\ m_{i,1}=m\},\qquad
                         p_{T,m}=\frac{2\pi m}{xT}.
\]
则对任意 \(0<\delta<1\) 有
\[
 \boxed{\begin{array}{ll}
  N_{S,m}(T)\asymp_{I,\delta}T^5,& |p_{T,m}|\le 1-\delta,\\[2mm]
  N_{S,m}(T)=o_I(T^5),&
      \liminf_{T\to\infty}|p_{T,m}|\ge1 .
 \end{array}}                                                     \tag{D25}
\]
第二行指满足所示条件的任意序列，允许 \(m,S,G\) 随 \(T\) 变。特别对全部 \(|p_{T,m}|\ge1\) 的 \(m\) 同时成立。可在任一指定空间轴使用。下面的局部谱公式还给出贴近锥边的二次厚度。以上根数均计正整数重数。

## 1　单点的全部有理中心

令 \(\omega\) 是 (D15) 沿 \(T\to\infty\) 某一列提取的质量测度。它在同一列的所有正紧空间中相同，由 \(C_*\) 唯一确定。按 (D17)，写
\[
    f_\omega(p,t)=2\int \big(r_a(p)+1/t\big)e^{-t r_a(p)}
                              \,d\omega(a).
\]
这是极限测度在固定真实动量 \(p\) 上的热密度，对实 \(p\) 连续。设 \(p_{T,m}\to p\)。将该列再取稀，使对每个正整数 \(d\)，\(m\bmod d\) 最终固定。记 \(\mathcal R\) 为最终整除 \(m\) 的正整数集，记
\[
        c_d=\sum_{r\mid d,\ r\in\mathcal R}r\,\mu_{\rm M}(d/r),
\]
其中 \(\mu_{\rm M}\) 是 Möbius 函数。写 \(S_d\omega\) 为 \(a\mapsto d^2a\) 的推前测度。定义
\[
   \omega_{\mathcal R}
        =\sum_{d\ge1}\frac{c_d}{d^4}S_d\omega,\qquad
   \omega_{\rm prim}
        =\sum_{d\ge1}\frac{\mu_{\rm M}(d)}{d^4}S_d\omega .       \tag{D26}
\]
因 \(|c_d|\le d\) 且 \(\omega([0,b])\le C b^2\)，两式在各紧段按总变差绝对收敛，带任意固定正热因子也一样。

在该列上有局部极限
\[
 \boxed{\displaystyle
 \eta_{T,m}=\frac{x}{2\pi V^2T^5}
            \sum_{\substack{E_i\ge1\\m_{i,1}=m}}\delta_{E_i/T}
      \longrightarrow
     2\int\left[{\bf1}_{E\ge r_a(p)}\,dE+
                      r_a(p)\delta_{r_a(p)}(dE)\right]
                                  d\omega_{\mathcal R}(a).}       \tag{D27}
\]
证明从[局部热和 (W53)–(W55)、(W58)](../physical-winding108/LOCAL.md)出发。零角局部热变换按该页约定，实际位移是 \(s=x\xi\)，所以
\[
     \rho_{S,0}(u,t)=\frac{2\pi}{x}
                             f_\omega(2\pi u/x,t).
\]
若 \(S\) 取变化列，此式读在极限形状。对一个最简分母 \(d\) 的角，(W58) 给
\[
   \rho_{S,a/d}(u,t)=d^{-4}\rho_{(x/d,Y,Z),0}(u/d^2,dt)
                   =\frac{2\pi}{x}d^{-3} f_\omega(2\pi u/(dx),dt).
\]
又 \(d\,r_a(p/d)=r_{d^2a}(p)\)，所以这等于
\((2\pi/x)d^{-4} f_{S_d\omega}(2\pi u/x,t)\)。同一分母的单位分子相加，其相位和正是 \(c_d\)。由 (W54) 的绝对余尾和 (W55) 的单点一致小量，得到 (D27) 的全部热时间。短时间上端控制远尾，有限能窗弱收敛由 Laplace 唯一性给出。若局部展开还需再取子列，所得右端已由 \(C_*,p,\mathcal R\) 固定，故原所选列本身收敛。

## 2　原始除数项本身是正测度

只由 (D26) 的形式，尚不能断言其中有符号的和是非负的。先保持 \(\omega\) 不动。任给 \(p>0\)，取 \(m\equiv1\) 模前 \(j\) 个整数的最小公倍数，令 \(j\to\infty\) 足够慢，使这个公倍数为 \(o(T)\)。在该等差列中取最近于 \(pxT/(2\pi)\) 的整数，便有 \(p_{T,m}\to p,\ \mathcal R=\{1\}\)。因此 (D27) 以 \(\omega_{\rm prim}\) 代入后的整个右端 \(\eta_{\rm prim,p}\) 对每个 \(p>0\) 都是正测度。

对任意非负连续紧支撑 \(\phi\) 在 \([0,\infty)\)，
\[
 \begin{split}
 0&\le\frac1{2p}\int \phi(E^2-p^2)\,d\eta_{\rm prim,p}(E)\\
  &=\int\left[\frac{r_a(p)}p\phi(a)
       +\frac1{2p}\int_a^\infty
                  \frac{\phi(u)}{\sqrt{p^2+u}}du\right]d\omega_{\rm prim}(a)
       \longrightarrow \int\phi\,d\omega_{\rm prim}\qquad(p\to\infty).
 \end{split}
\]
这里测试只在 \(E\ge p\) 上读取。方括号在 \(\phi\) 的固定支撑上方消失，总变差局部有限。因而 \(\omega_{\rm prim}\ge0\)。除数分解给
\[
    \omega_{\mathcal R}=\sum_{r\in\mathcal R}r^{-3} S_r\omega_{\rm prim}
                                  \ \ge\ \omega_{\rm prim}.       \tag{D28}
\]
不论 \(\mathcal R\) 是否无限，此分解绝对收敛。用 (D18)、(D26) 有
\[
   c' b^2 \le
   \left(1-\sum_{d\ge2}d^{-4}\right)\omega([0,b])
       \le\omega_{\rm prim}([0,b])
       \le\omega_{\mathcal R}([0,b])\le C' b^2.                  \tag{D29}
\]
这里的正性是整个原始质量测度的正性，强于只对其累积函数给下端。

## 3　任意动量阈值与锥边厚度

在 (D27) 的极限上，若 \(B>|p|\)，有
\[
 \eta_{\mathcal R,p}([0,B])=2B\omega_{\mathcal R}([0,B^2-p^2]),
 \qquad
 \eta_{\mathcal R,p}([0,B))=2B\omega_{\mathcal R}([0,B^2-p^2)).
                                                                    \tag{D30}
\]
第二式也可从第一式由下逼近得到。若 \(B\le |p|\)，两式均为零，用到了 (D29) 在零点没有原子。因此在 \(B=1\)、有限极限 \(p\) 时
\[
 c_I (1-p^2)_+^2\le\liminf \frac{N_{S,m}(T)}{T^5}
        \le\limsup \frac{N_{S,m}(T)}{T^5}\le C_I (1-p^2)_+^2 .     \tag{D31}
\]
即使 \(1-p^2>0\) 处有质量原子，开闭端点仍由 (D29) 给同阶界。若 \(|p_{T,m}|\to\infty\)，[线性动量上端](../physical-winding108/CONE.md)使所需计数最终为零。对任何候选反例序列，均可再取 \(p,C_*,\mathcal R\) 所需的共同子列，(D31) 的常数与此提取无关。由此得 (D25)。

(D31) 先固定归一动量的极限，再看其接近锥边时常数如何变化。它没有给 \((1-p_{T,m}^2)\to0\) 的任意移动薄层上匹配该薄层宽度的余项，也没有排除只有 \(o(T^5)\) 个离群根的情形。
