# 壳层内半径可取裸耦合平方根

保留 [BUBBLE](BUBBLE.md) 的原 Wilson 作用、星号通道、开盒和距离。
这里 \(t\) 是协变拉普拉斯上的辅助热时间，和原 Wilson 热圆长度不同。
给任何固定 \(p>0\)，有
\[
 \boxed{\quad
 E_{\rm W}\sum_{y\in\Lambda,\ |x-y|\ge r}
          \|G_{U,*}(x,y)\|_{\rm HS}^2
               \ \le C_p(\sqrt\beta/r)^p,\qquad r\ge\sqrt\beta .\quad} \tag{5}
\]
由此 (2) 在整个 \(r\ge\sqrt\beta\) 范围均成立，随机误差的上端换成 (5)。
例如取 \(r=\lceil\sqrt\beta\rceil\)，
\(R/\sqrt\beta\to\infty,\ R\le L/2\)，得到
\[
     {\mathcal B_{r,R}\over\log(R/\sqrt\beta)}
                \longrightarrow {D_*\over8\pi^2}
                \quad\text{于 }L^1 .
\]
在 \(r/\sqrt\beta\to\infty\) 时，误差才逐壳绝对趋零。
这不证明在更小尺度有相反的传输估计。

## 1　对热时间微分

固定一根颜色单位向量，令
\(u_t=e^{-tH_{U,*}}(\delta_x\otimes v)\)，
\(Y(t)=E_{\rm W}\|u_t\|_2^2\)。
逐路径三角不等式给
\[
  |u_t(y)|\le p_t(x-y),\qquad
  \sum_z p_t(z)^2=p_{2t}(0)\le C(1+t)^{-2}
\]
其中 \(p_t\) 为无限格单位速率每有向边的连续时间热核。
最后一界直接按 Fourier 积分。对任意 \(m>0\)，在 (4) 的证明中
选 \(k>2m\)，得 \(0<q\le1\) 上
\[
 E\sum_{y:s_y^2<q/\beta}|u_t(y)|^2\le C_m q^m(1+t)^{-2}.
\]
此处只使用坏点的一点概率，对 \(u_t\) 与该事件之间无独立要求。
由 (G70) 的零外延证明，取常数 \(c_m>0\)，
\[
 Y'(t)=-2E\langle u_t,H_{U,*}u_t\rangle
       \le -c_m q Y(t)/\beta+C_m' q^{m+1}(1+t)^{-2}/\beta .
\]
对 \(t\ge A\beta\)，取 \(q=A\beta/t\)，使
\(c_m A>2+m\)。乘 \(t^{c_m A}\) 从 \(A\beta\) 积分，
在 \(1\le t<A\beta\) 用自由上端，得到
\[
         Y(t)\le C_m(1+t)^{-2}(1+t/\beta)^{-m}
                           \quad(0\le t<\infty) .                   \tag{6}
\]
各常数与盒、根和足够大裸耦合无关。探针个数按 \(m\) 固定。

## 2　只在所需空间壳积分

自由随机游走在 \(2n\) 次矩有
\(\sum_z p_t(z)|z|^{2n}\le C_n(1+t)^n\)，
可直接对 \(\exp(2t\sum_j(\cosh v_j-1))\) 在零点求导。
又 \(\max_z p_t(z)\le C(1+t)^{-2}\)，所以
\[
 E\sum_{|y-x|\ge r}|u_t(y)|^2
 \le C_n(1+t)^{-2}\min(1,[(1+t)/r^2]^n).
\]
与 (6) 取几何平均，开方。用 Minkowski 积热时间，从 \(0\) 到无穷得
\[
 \left(E\sum_{|y-x|\ge r}|G_{U,*}(y,x)v|^2\right)^{1/2}
 \le C_{m,n}\int_1^\infty
       \min(1,(s/r^2)^{n/4})(1+s/\beta)^{-m/4}\,{ds\over s}
 \le C'_{m,n}(\beta/r^2)^{m/4}
\]
只需取 \(n>m>0\)。平方并遍历有限颜色基即得 (5)。
此法也不要求坏点之间独立。只需每点附近各自能作有限根私边扰动。
探针个数及排列直径依赖于 \(p\)。母格最短周期小于该固定下端时，
由 \(r\le L,\ r\ge\sqrt\beta\) 及自由格林核的一致上界加大 \(C_p\) 即可。

## 3　响应的确是两条路径上的量

把 (5) 代入 (1)，得到的对数是**自由壳减去残留的有色传播**。
若直接读 \(G_{U,*}\) 自身，外壳上反而趋于零。
例如若用颜色 HS 密度作归一，热时间从 \(u\beta\) 到无穷的
\(\int t E\|e^{-tH_{U,*}}\delta_x\|_{\rm HS}^2dt\)
在 \(u\ge1\) 时至多 \(C_m u^{-m}\)。这项在 (6) 直接积分。
第一处的对数不能再作为第二处的对数增益相乘。

同样可给任何固定没有连通分量共同不动向量的正交表示做 (5)。
真正需要紧单群的是对伴随表示选这个通道。对任意阿贝尔群，真实伴随上
\(D_*=0\)。对带电的 \(U(1)\) 字符应用 (6) 不会区分群。
