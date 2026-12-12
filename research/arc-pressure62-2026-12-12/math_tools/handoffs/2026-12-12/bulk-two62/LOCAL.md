# 盒内方差上确界和二次首项

用 [WINDOW](WINDOW.md) 的记号，\(t\asymp w^3/K,\ X\Rightarrow\Gamma\)，以及 (381)–(383) 的实际比较。先取 \(w=O(K^{1/3})\)。

## 1　共同旋转后的高斯似然

在任意个 Lie 代数直和的实空间上取标准高斯 \(\varphi\)。对确定向量 \(a\) 写
\[
        L_a(y)=\int_G e^{\langle y,R_h a\rangle-|a|^2/2}\,dh,
           \qquad Q_a=L_a\varphi .
\]
这就是 \(N+R_h a\) 的密度，\(N\) 是相应空间的标准高斯。在对称算子空间写 \({\cal R}M=\int R_h M R_h^*dh\)，按维数明确其作用空间。半单性给 \(\int R_h a\,dh=0\)。对任意固定 \(1\le m<\infty,\ |a|\le1\)，有维数无关的估计
\[
  \bigg\|L_a(y)-1-\frac12\big\langle{\cal R}(aa^*),yy^*-I
                      \big\rangle_{\rm HS}\bigg\|_{L^m(\varphi)}
                    \le C_m |a|^3 .                                \tag{384}
\]
确实沿每个固定 \(R_h a\) 作指数的三阶 Taylor 估计，只出现一维高斯 \(\langle y,R_h a\rangle\)，再用积分三角不等式。另有
\[
 \|L_a-L_b\|_{L^m(\varphi)}
       \le C_m(|a|+|b|)|a-b|\qquad (|a|,|b|\le1).
\]
对 \(a\) 的二次方向导数在单位球中有统一 \(L^m\) 上界，由同一高斯指数乘至多二次的两个一维线性函数得到，且原点的一阶导数为零。相应地，在固定半径 \(M\) 球内也有 \(C_{m,M}|a-b|\) 的通常 Lipschitz 上端。

对小盒 \(t\to0\)，(381) 给出
\[
   \left\|\,\|Q_V-Q_{t{\cal B}X}\|_{\rm TV}\,\right\|_{L^2}
                                                         =o(t^2).
                                                                    \tag{385}
\]
在两位移均不超过一时，取 \(m=1\) 用上面的估计和 Hölder、(381) 四阶矩。其余事件上总变差至多一，概率按任意固定高阶矩为 \(O(t^{10})\)。因此 (381) 只需相对 \(o(t)\) 的位移误差。若 \(t\) 有界而不趋零，用平移高斯的普通 Lipschitz 总变差上端即有 \(o(1)\)。

## 2　上确界的两向比较

若 \(F\) 是任意绝对值不超过一的盒内轨道读数，将 \(\xi\) 分解为
\(\xi={\cal B}N+\xi^\perp\)，其中 \(N\) 标准，正交补独立。定义
\[
 f_F(y)=E_{\xi^\perp} F\!\left(
          [\exp(({\cal B}y+\xi^\perp)/\sqrt\kappa)]_w\right).
\]
其值域在 \([-1,1]\)，对 \(G\) 同时共轭不变。由 (382) 的可任意提高幂次的平均总变差、有界性、(385) 和条件 Jensen，
\[
   \sup_F\big\|E[F([W]_w)\mid U]-{\cal P}f_F(t X)\big\|_2
              =\begin{cases}o(t^2),&t\to0,\\
                                o(1),&t\asymp1.
                \end{cases}                                       \tag{386}
\]
\(E_h{\cal P}f_F(t R_h X)={\cal P}f_F(t X)\) 用了共同旋转不变性。反向，给定任意固定有界 Lipschitz 同时共轭不变 \(f\)，取
\(F([W]_w)=f({\cal Y}(W))\)。由 (383)，右侧同型误差成立，且 \({\cal P}f_F\) 直接换为 \({\cal P}f\)。只要把 (383) 先在高斯比较表上使用，随后对有界 \(f\) 用 (385) 即可，不需把无界读数按总变差转移。

当 \(t\to t_0\in(0,\infty)\)，由 (386)，对所有 \(|f|\le1\) 的上端可用 \(\operatorname{Var}({\cal P}f(t_0\Gamma))\) 的上确界。确实高斯平滑使 \({\cal P}f\) 一致有界且统一 Lipschitz，先截在大紧集再用有限网，弱收敛对这族函数及平方给出一致结论。任意不变 Borel \(f\) 在 \(N+t_0\Gamma\) 的律下用同样有界的 Lipschitz 函数在 \(L^2\) 中逼近，再作 Haar 平均。由条件 Jensen 和 (386) 的反向估计可达任意这一方差，得 (380) 方差式。

当 \(t\to0\)，(384) 给
\[
               {\cal P}f(t X)=E f(N)
                +\tfrac12 t^2\langle H_f,XX^*\rangle_{\rm HS}
                            +O_{L^2}(t^3) .
\]
可直接用三阶高斯平滑导数的全局有界性，在所有 \(X\) 上成立。一次项为零，用了半单性。由 (381) 前的原场矩收敛、\({\cal S}\) 有限维和 \(\sup_f\|H_f\|_{\rm HS}<\infty\)，
\[
  t^{-4}\operatorname{Var}({\cal P}f(t X))
      =\tfrac14\operatorname{Var}(\langle H_f,\Gamma\Gamma^*\rangle_{\rm HS})
                   +o(1)=\frac{v^2}{2}\|H_f\|_{\rm HS}^2+o(1)
\]
对全部这些 \(f\) 一致。最后一步为标准高斯四阶矩的两份交叉收缩。按 (386) 传递中心化二范数，反向用固定 Lipschitz \(f\) 及在标准高斯律下的同类逼近，得到 (379) 方差式。

## 3　超临界的同一原场恢复

当 \(w/K^{1/3}\to\infty\)，先在盒内取同根子盒 \(w'=\lfloor c K^{1/3}\rfloor\)，\(c>0\) 固定。对任意固定有界不变 Lipschitz 函数 \(f\)，在 (386) 反向用
\(f(y/t_{w'})\)，其 Lipschitz 上端在给定 \(c\) 后固定。因而对应真回拉与 \(f(X)\) 的 \(L^2\) 误差上极限至多 \(C_f/(\sqrt{b_0}b c^3)\)。原场 \(X\) 取同根同一截断，独立于子盒大小。先令 \(N\to\infty\) 再放大 \(c\)，取一个增长足够慢的分段常值 \(c\) 即得恢复。用 \(|\Gamma|\) 的中位数两侧的符号函数作固定 Lipschitz 逼近，方差可任意接近一，故 \(V_w\to1\)。
