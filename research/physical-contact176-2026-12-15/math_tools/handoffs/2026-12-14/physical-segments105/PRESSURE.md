# 单无限轴压强的第一个矩阵能修正

这里对一个时间方向取真实真空极限，空间仍为 \(u\mathbf a\)。取 [BANDS](BANDS.md)、[TRANSFER](TRANSFER.md) 的群与热表。\(H=\log(1/u)\to\infty,\ V_s=\prod a_i\)。原表的 \(P\) 减去的是同一全无限体积密度。定义
\[
 b_{\mathbf a}(u)=u^4 V_s P(\infty,u\mathbf a),\qquad
 b_{\mathbf a}^{\circ}=\frac{D V_s}{\pi^2}
             \sum_{l\in\mathbb Z^3\setminus0}|\mathbf a l|^{-4}.
\]
固定正有理 \(\mathbf a\)，下式的 \(\lambda_0=\lambda_0(\mathbf a)>0\) 是 (20) 的矩阵基态能。
\[
 \boxed{\displaystyle b_{\mathbf a}(u)=b_{\mathbf a}^{\circ}
           -\frac{\lambda_0(\mathbf a)}{(c_G H)^{1/3}}
           +o(H^{-1/3}).}                                         \tag{25}
\]
所以充分小的每个物理盒都有严格的负向修正。矩阵基态在此以**绝对**能量出现，与热迹 (24) 中的减法不同。

## 1　消去原方体和全无限体积项

把 \(\mathbf a\) 和 \(2\mathbf a\) 包含在同一次 (7) 的运行中，使用相同的 \(L_0,R,N,n,m\)、中间层字典、系数和 \(c_\square\)，在两个空间取相同的时长单位。\(K_N,\lambda,e_0,D_N,B_{n,\beta}\) 均用空间参数区分。令
\[
 L_{n,N}=n\left[B_{n,\beta}(\mathbf a)
                    -\tfrac18 B_{n,\beta}(2\mathbf a)\right] .
\]
由 [矩阵稿 (M3)](../physical-matrixwell105/README.md)，其中两项按同一步数计数，体积比恰为八。Haar 和 \(\log\beta\) 的两项精确抵消。故 \(L_{n,N}\) 只依赖 \(n\) 及该层行平方与直接权的系数，不再含强度。以全行定义 (M3)，截行与它的误差小于任何固定负幂，见 [HEALTH (H1)–(H2)](../physical-matrixwell105/HEALTH.md)。

另由 (8)、(14) 及 \(D_*(\mathbf a)=8D_*(2\mathbf a)\)，消去 \(c_\square\) 与 \(Z_\square^{\rm W}\)，得到精确式
\[
 \begin{split}
 L_{n,N}-D_N(\mathbf a)+\tfrac18D_N(2\mathbf a)
     &= n_N\log\lambda(\mathbf a)
                      -\tfrac18 n_N\log\lambda(2\mathbf a)\\
     &\longrightarrow b_{\mathbf a}(u)-\tfrac1{16}b_{\mathbf a}(2u).
 \end{split}                                                       \tag{26}
\]
极限按固定 \(H\) 后令 \(N\to\infty\) 取。确实在两项各除去同一个全无限压强，第一层为首指数，见 [PRESSURE (P2)](../../2026-12-12/physical-thermal85/PRESSURE.md) 和 [SCALING (R1)](../../2026-12-13/physical-renorm91/SCALING.md)。在单位 \(u\) 中，第二项每段的长度仍为 \(u\)，故 \(b_{2\mathbf a}(u)=b_{\mathbf a}(2u)/2\)。该处若只对换空间读取而仍用八分之一，会少一个因子二。

## 2　无需从有限空间频率直接取得超多项式精度

**换一次裸值，保持同一组行系数。** 按 [FIVE §2](../physical-returnaudit104/FIVE.md) 的量词，预先将 \(A\) 取得使 \(A/2\) 也足够大。保持 \(p,N,m,n\) 不动，另取
\[
                 H_*=\exp(\ell^2),\qquad u_*=\exp(-H_*).
\]
现在 \(n=(\log H_*)^{A/2+o(1)}\)。对两次运行所需的有限个形状、截断和极限，在 \(H\) 后取 \(N\) 同时充分大。这里用 [SUFFIX §2–5](../../2026-12-13/physical-renorm91/SUFFIX.md) 的原截点条件，\(J_m=J_{m+1}\)，截点在两次准入范围内。原时钟中固定 \(N,m\) 的路径及 clip 逐字相同，替换的只有裸值、参考强度、各层活动与实际温度。用未截断的行可见两次 \(L_{n,N}\) 严格相同。若换另一套行系数，本步骤无效。

由 (23)，两份带星号的 \(D_N\) 均为 \(O(H_*^{-1/3})\)。第 104 轮[小盒稿 (78)](../physical-curvature104/README.md)给固定正有理形状上
\(b_{\mathbf a}(u_*)=b_{\mathbf a}^{\circ}+O(H_*^{-\eta})\)，同样适用于 \(2u_*\)，某个 \(\eta>0\)。其证明仅用原先短时幂区间，独立于 (25)。因此从这次 (26) 得
\[
                     L_{n,N}=\tfrac{15}{16} b_{\mathbf a}^{\circ}
                                         +O(\epsilon_\infty).       \tag{27}
\]
准确地说，对预定的任一 \(B>0\) 用 (26) 的真实极限误差 \(\le H^{-B}\) 即可，允许下界 \(N_0(H,B)\)。不需要各项在 \(N\) 上分别收敛，不用在两次运行间比较活动。

## 3　几何递推

对 (20) 作 \(X=V_s^{-1/3}X'\) 的酉伸缩，\(\mathcal H\) 被乘 \(V_s^{-1/3}\)。基态是处处正的不变函数，能量为正，因为零动能的常数不在欧氏 \(L^2\)，且底是本征值，见 [LIMIT §2](../physical-matrixwell105/LIMIT.md)。故 \(\lambda_0(2\mathbf a)=\lambda_0(\mathbf a)/2\)。将 (23)、(27) 用回原 \(H\) 上的 (26)，得到
\[
 b_{\mathbf a}(u)-\tfrac1{16}b_{\mathbf a}(2u)
   =\tfrac{15}{16}\left(b_{\mathbf a}^{\circ}
          -\lambda_0(\mathbf a)(c_G H)^{-1/3}\right)+o(H^{-1/3}).
                                                               \tag{28}
\]
从 \(u\) 到 \(2u\) 将 \(H\) 改为 \(H-\log2\) 时，显式项误差 \(O(H^{-4/3})\)。扣去 (25) 的显式两项，将 (28) 按 \(16^{-j}\) 相加至 \(\lfloor H/(2\log2)\rfloor\)。该范围内最小 \(H'\) 仍趋于无穷，余项由小 \(o\) 的定义统一控制。终项由原 (T1) 的有界性可舍。证毕。

特别对每个固定 \(0<\alpha<1\)，
\[
 b_{\mathbf a}(u)-b_{\mathbf a}(u^\alpha)=
 \lambda_0(\mathbf a)c_G^{-1/3}(\alpha^{-1/3}-1)H^{-1/3}+o(H^{-1/3}).
\]
单靠 (25) 不足以判定 \(u,2u\) 这两个近尺度上的符号。它也不把同一系数送到三条空间边同时趋无穷时的低温端。
