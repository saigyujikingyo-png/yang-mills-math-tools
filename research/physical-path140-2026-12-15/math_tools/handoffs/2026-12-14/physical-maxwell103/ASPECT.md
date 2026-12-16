# 从固定长宽比到任意长条

本页合用 [STATIC (17)](STATIC.md)、[SHAPE (53)](SHAPE.md)
和 [WINDOW (49)](WINDOW.md)。
空间端路为一直段，长 \(R\to\infty\)，\(R^3\log^{3/2}(2+R)=o(\beta)\)。
各周期至少 \(C_G\beta\)，允许时间真空。取任意时间跨度
\(\ell/R\to\infty,\ \ell\le n\)，在有限时间圆也可走满。
写 \(Q(R,\ell)=-\beta\log W(R,\ell)\)，
\(c=C_\tau g_3,\ k=C_\tau/(4\pi),\ \kappa=1/(4\pi^2)\)。有
\[
 Q(R,\ell)=c(R+\ell)-4\kappa C_\tau\log R
                    -k\ell/R+o(\ell/R).                           \tag{69}
\]
特别地，对非平凡表示，若直接以 \(Q/\ell\) 读静能，
在此范围内误差为 \(o(1/R)\) 的充要条件是 \(\ell/R^2\to\infty\)。
若先扣除 \(cR-4\kappa C_\tau\log R\)，只需 \(\ell/R\to\infty\)。
同一几何中还可消掉未知的线性费用，得到
\[
 -\frac{\beta R^2}{\ell}
 \log\frac{W(R+1,2\ell)W(R,\ell)}
               {W(R,2\ell)W(R+1,\ell)}
       \longrightarrow k,\qquad 2\ell\le n.                       \tag{70}
\]
这里空间只移动一格，时间差用整段 \(\ell\)。

**证明。** 对固定 \(A>1\)，取 \(m=\lfloor AR\rfloor\)。
由 (53) 和单轴导数的收敛，
\[
 Q(R,m)=c(R+m)-4\kappa C_\tau\log R+O_A(1),\qquad
 Q(R,m)-Q(R,m-1)=c+R^{-1}f_y(1,A)+o_A(R^{-1}).
\]
其中 \(f_y(1,A)\to-k\)，直接对 (53) 的 \(\Psi\) 求导即可。
沿时间凹性从 \(m\) 按左斜率外推，给 (69) 的上端，最后令 \(A\to\infty\)。

有限圆的下端用 \(m\) 与 \(n\) 的弦。
(17) 直接给 \(Q(R,n)\ge cn-kn/R+o(n/R)\)，
这里 \(g(Re_1)=(4\pi R)^{-1}+O(R^{-3})\)。
将 \(\ell\) 在两点间线性插值。\(m\) 处若添入 \(-km/R\)，
只多 \(O_A(1)=o(\ell/R)\)。
\(n\) 处缺少的整条 \(cR-4\kappa C_\tau\log R\) 乘插值权后
至多 \(C R\ell/n=o(\ell/R)\)，因为 \(R^2/n\to0\)。
故直到 \(\ell=n\) 下端都成立。
在时间真空，所有带荷谱能量至少是 \(V_\beta(R)\)，
直接用 (8) 给 \(m\) 以后每步的下端即可。

最后对任意固定 \(t>0\)，取 \(j=\lfloor Rt\rfloor\)，(69) 给
\[
  \frac{R}{\ell}\{Q(j,\ell)-c(j+\ell)+4\kappa C_\tau\log R\}
                    \ \longrightarrow\ -k/t .
\]
左侧按网格作线性插值是凹函数，因 \(Q\) 关于空间长度也凹。
由两侧割线夹住 \(t=1\) 的右导，
\[
       \frac{R^2}{\ell}\{Q(R+1,\ell)-Q(R,\ell)-c\}\to k .
\]
对 \(2\ell,\ell\) 各用一次再相减即得 (70)。
若时间跨度满足 \(\ell\le(1-\delta)n\) 或在真空，
还可沿时间对 (69) 同样取割线，得
\(R[Q(R,\ell+1)-Q(R,\ell)-c]\to-k\)。
最后这个单位时间差要求右侧仍有固定比例的可用时间。

