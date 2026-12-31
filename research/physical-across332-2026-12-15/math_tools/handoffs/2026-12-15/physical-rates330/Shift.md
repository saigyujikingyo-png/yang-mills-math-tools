# 固定平移下每份首簇的变化和压强导数

2026-12-31。接 [Finite](Finite.md) 的同层正支，仍用原表的 \(M,J,\mu,a_s,v_s,Q_t(s)\)。在该页前件上还用 Mass (35) 的 \(g(t)=M+O(\log t/t)\)，以及 [#85 ROOTS §1](../../2026-12-12/physical-thermal85/ROOTS.md) 的 \(B\) 非增、凸。对每个固定 \(H>0\) 成立
\[
 \boxed{\quad
 \sup_{|h|\le H}\max_{i\le J}
 \frac{|d_i(s+h)-e^{-\mu h}d_i(s)|}{B(s)}\longrightarrow0 .
 \quad}                                                            \tag{17}
\]
从而
\[
 \boxed{\quad
 \frac{B(s+h)}{B(s)}\to e^{-\mu h},\qquad
 \frac{b-A'_\pm(s)}{B(s)}\to\mu,\qquad
 \frac{s(b-A'_\pm(s))}{B(s)\log(1/B(s))}\to1 .
 \quad}                                                            \tag{18}
\]
首式局部一致，后两式分别对两侧导数成立。这里短边 \(s\) 本身在同一层趋无穷。未把最后一个常数一转给 [第 327 轮 (P1)](../physical-secondlog327/Pressure.md) 逐层移动的正紧短边。

## 1　平方和的相邻比值

我们先证对于每个固定 \(H\)，一致于 \(|h|\le H\)，
\[
           v_{s+h}/v_s=e^{-2\mu h}+o(1).                            \tag{19}
\]
当 \(\mu<M\)，Finite (7) 的证明给整数相邻差趋于 \(-2\mu\)，并给每个单位段的线性插值误差趋零。由 (8) 撤去严格较小的指数，结论即得。下面处理 \(\mu=M\)。此时不能仅凭指数率略去一次项。

置
\[
    V(s)=e^{2Ms}v_s,\qquad U(s)=e^{Ms}a_s>0 .
\]
由 Finite §3–4，\(|\log V(s)|+|\log U(s)|\le C\log s\)。还成立
\[
        |\log U(s+y)-\log U(s)|\le C(1+y)\log s/s,
                   \qquad 0\le y\le s/2 .                          \tag{20}
\]
事实上第 3 节对 \(\log a_s\) 的应用说明，整数点的 \(\log U(n)\) 加 \(C'e^{-cn}\) 后是一阶差分递增到零的序列。用 \(\lfloor n/2\rfloor,n\) 间的割线下控其相邻差，得该差在 \([-C\log n/n,0]\)。再用 (7) 证明中的单位段割线界即得 (20)。

**固定一步，先获得共同上端。** 取任意 \(0<h\le H\)，\(L=\lfloor s^{1/4}\rfloor\)，\(0\le j\le4L+2\)。定义
\[
  R_j=e^{Mjh}\frac{v_{s+jh}}{v_s},\quad
  t=\frac{u}{\sqrt{v_s}},\quad
  Y_j(u)=e^{Mjh}\frac{Q_t(s+jh)}{u^2},\qquad s^{-1/4}\le u\le u_0 .
\]
其中 \(u_0>0\) 固定充分小。由 (6) 及 \(B\) 非增，\(t D_{s+jh}\le C u\)。由 (5) 得
\[
 Y_j(u)=\frac{a_s}{u\sqrt{v_s}}\frac{U(s+jh)}{U(s)}
            + R_j(1+O(u))+O(e^{-c't}).                            \tag{21}
\]
末项吸收了 \(e^{Mjh}/u^2\)，因为 \(t=e^{Ms+O(\log s)}\)。此外，对 \(0\le j\le k\le4L+2\)，
\[
  Y_k(u)\le e^{(M-g(t))(k-j)h}Y_j(u)
               \le(1+O(e^{-c''s}))Y_j(u).
\]
\(Y_0(u)=O(1/u)\)，因 \(a_s/\sqrt{v_s}\le\sqrt{2J}\)。先取 \(u=u_0\) 使 (21) 中 \(R_j\) 的系数至少 \(1/2\)。一次项为正，故所有 \(R_j\le C\)。

**用一个远点去掉一次项。** 再取 \(u=s^{-1/4}\)，令 \(\varepsilon=s^{-1/4}\)。由 (20) 和刚得的上端，
\[
 Y_j(u)=C_s+R_j+O(\varepsilon),\qquad
 C_s=\frac{a_s}{u\sqrt{v_s}},\qquad
 R_k\le R_j+O(\varepsilon)\quad(j\le k).
                                                                    \tag{22}
\]
这里 \(C_s=O(s^{1/4})\)，乘 (20) 的相对误差仍为 \(O(s^{-1/2}\log s)\)。对 \(L\le N\le2L\) 的 \(R_N-R_{N+1}\) 求和，得某个 \(N\) 满足 \(|R_N-R_{N+1}|\le C\varepsilon\)。下侧由 (22) 保证。

按 \(Y_j(u)\) 的定义，它是非负幂和，底数为 \(e^{h(M-d_i(t))}\)。故矩阵 \((Y_{p+q})_{p,q\in\{0,1,N\}}\) 半正定。代入系数向量 \((-R_1,1,R_1-1)\)，其和为零，(22) 的常数项精确消失。用 \(R_0=1\) 得
\[
 0\le R_2-R_1^2
       +(R_1-1)^2(R_{2N}-2R_N)
       +2(R_1-1)(R_{N+1}-R_N)+O(\varepsilon).
\]
后两项合计至多 \(C\varepsilon\)，因 \(R_{2N}\le R_N+C\varepsilon\) 且 \(R_N\ge0\)。因此
\[
 \frac{V(s+2h)}{V(s)}
      \ge \left(\frac{V(s+h)}{V(s)}\right)^2-C_H s^{-1/4}.         \tag{23}
\]
不需要估计 \(V(s+h)\) 的相对下端。

**用多项式上下端收尾。** 写 \(r(s)=V(s+h)/V(s)\)，暂时保持同一步长。若 \(r(s)\ge1+\delta\)，\(0<\delta<1/2\) 固定，则由 (23) 除以 \(r(s)\) 逐步向前，在接下来的 \(D\log s\) 步均有 \(r\ge1+\delta/2\)。若 \(r(s)\le1-\delta\)，则逐步向后均有 \(r\le1-\delta/2\)。确实前一比值在 \(1/2\) 以上时它至多比后一比值多 \(C'_H s^{-1/4}\)，否则直接合格。任意固定 \(D\) 下总误差趋零，所有长度均在 \([s/2,2s]\)。选择充分大的固定 \(D\)，两种情形的连乘都违反 \(|\log V|\le C\log s\)。故 \(r(s)\to1\)，一致于 \(0<h\le H\)。这给 (19) 的正步长情形，反向取倒数即可。

## 2　半正定矩阵逐阶消去已知项

先取任意 \(s_n\to\infty\)，\(1\le h_n\le H'\)，沿子列使 \(h_n\to h_*>0\)。由 (19) 对每个固定有理 \(q\)，可再共同提取使
\[
 c_i(q)=\lim_n\frac{-d_i(s_n+q h_n)}{\sqrt{v_{s_n}}},\qquad
 \sum_{i\le J} c_i(q)^2=2e^{-2\lambda q},\qquad
 \lambda=\mu h_*>0.
\]
这里 \(i\le J\)，每个 \(q\) 只用充分晚的正长度。取任意 \(z>0\)，令 \(t_n=z/\sqrt{v_{s_n}}\)。直接用 Finite (5) **之前**的两向交换，不作小参数截断，得到
\[
   H_z(q)=\lim_n Q_{t_n}(s_n+q h_n)
           =\sum_{i\le J}(e^{z c_i(q)}-1).
\]
对任意有限有理点列 \(q_a\)，矩阵 \([H_z(q_a+q_b)]_{a,b}\) 半正定，因为取限前它是以 \(e^{-s_n d_i(t_n)}\) 为权、以 \(e^{-q_a h_n d_i(t_n)}\) 为坐标的向量外积之和。下称这种函数具有正的 Hankel 矩阵，允许半正定。

记 \(p_k(q)=\sum_{i\le J} c_i(q)^k\)。归纳证明
\[
                   p_k(q)=p_k(0)e^{-k\lambda q},\qquad p_k(0)\ge0
                       \quad(k\ge1).                              \tag{24}
\]
归纳时假设
\[
 H_{z,k}(q)=H_z(q)-\sum_{j=1}^{k-1}\frac{z^j}{j!}p_j(q)
\]
对每个 \(z>0\) 具有正的 Hankel 矩阵。\(k=1\) 已证。乘 \(k!/z^k\) 再令 \(z\downarrow0\)，得 \(p_k\) 也有此性质。按行列各乘 \(e^{k\lambda q_a}\)，知 \(f(q)=e^{k\lambda q}p_k(q)\) 同样有此性质。由平方和恒等式，\(f\) 在整个有理轴有界。对 \(a/2,b/2\) 两点取向量 \((1,-1)\)，得到 \(2f((a+b)/2)\le f(a)+f(b)\)。每条双向等差数列上有界的凸序列恒定，故 \(f\) 为常数，且由对角项非负。这给 (24)。

还须把这一项从所有 \(H_{z,k}\) 中减去。固定 \(z\)，记 \(C=z^k p_k(0)/k!\)。若 \(C=0\) 无事可做。若 \(C>0\)，由平方和给的逐份界，在 \(q\to+\infty\) 时
\[
       H_{z,k}(q)=Ce^{-k\lambda q}+O_z(e^{-(k+1)\lambda q}).
\]
给任意固定点列加一个正整数点 \(N\)，对其对角项 \(H_{z,k}(2N)>0\) 取 Schur 补。所减矩阵的元素为
\[
 \frac{H_{z,k}(q_a+N)H_{z,k}(q_b+N)}{H_{z,k}(2N)}
             \longrightarrow Ce^{-k\lambda(q_a+q_b)} .
\]
令 \(N\to\infty\)，补矩阵仍半正定，这正是 \(H_{z,k+1}\) 的要求。归纳完成。

取前 \(J\) 个幂和，由 Newton 恒等式及实根有序计重，得到 \(c_i(q)=e^{-\lambda q}c_i(0)\)，包括所有碰撞。取 \(q=1\)，用 \(\sqrt{v_s}\asymp B(s)\)，任意子列均可如此提取，故 (17) 在 \([1,H']\) 上一致成立。一般 \(|h|\le H\)，从共同起点 \(s-H-1\) 分别前进 \(H+1\) 和 \(H+1+h\)，两步均在 \([1,2H+1]\)。由 (19)、(6) 起点的 \(B\) 与 \(B(s)\) 可比，故 (17) 全部成立。

对任意固定 \(a>0\)，凸性把 \(B'_\pm(s)/B(s)\) 夹在
\[
   \frac{1-B(s-a)/B(s)}a,\qquad
   \frac{B(s+a)/B(s)-1}a
\]
之间。先送 \(s\to\infty\) 再送 \(a\downarrow0\)，两侧均趋 \(-\mu\)。联用 (1)，得 (18)。

## 3　按热时匹配后的离散极限和每个偶数倍的计数

任取 \(s_n\to\infty\) 使所有 \(-d_i(s_n)/B(s_n)\to x_i\)，由 (6) 总能提取。上节取 \(h_n=1\)，在 \(q=0\) 用 (24) 并把公分母从 \(\sqrt{v_{s_n}}\) 改到 \(B(s_n)\)，得
\[
 x_1=1\ge x_2\ge\cdots\ge x_J,\qquad
       P_k=\sum_{i\le J}x_i^k\ge0\quad(k\ge1).
\]
若 \(x_J<-1\)，取足够大的奇数 \(k\) 即矛盾。故 \(|x_i|\le1\)，且 \(x_i=-1\) 的重数至多为 \(x_i=1\) 的重数。特别地
\[
      D_s/B(s)\to1,\qquad
      d_J(s)/B(s)\le1+o(1) .                                       \tag{25}
\]
当 \(\mu<M\)，这改进 (2) 的上端，此时还必有 \(P_1=0\)。

对充分大的实空间 \(t\)，取 \(s=s(t)\) 使 \(t B(s)=1\)。由连续性、正性和趋零可取，且 \(s=(1/\mu+o(1))\log t\)。在空间 \(t\) 只取首簇外的正测度
\[
       \Pi_t=\sum_{i>J}e^{-s d_i(t)}\,\delta_{d_i(t)} .
\]
对任意 \(t\to\infty\) 的序列，沿子列在 \(s(t)\) 取上面的 \(x_i\)。则
\[
    \boxed{\qquad \Pi_t\ \Longrightarrow               \sum_{k\ge1}\frac{P_k}{k!}\,\delta_{k\mu}.\qquad}      \tag{26}
\]
事实上，对每个固定实数 \(h\) 由 (17) 和 (5) 之前的换轴，
\[
 \int e^{-hE}d\Pi_t(E)=Q_t(s+h)
 \ \longrightarrow\ \sum_{i\le J}(\exp(x_i e^{-\mu h})-1)
       =\sum_{k\ge1}\frac{P_k}{k!}e^{-k\mu h}.
\]
对晚端 \(d_i(t)\ge M/2\) 于 \(i>J\) 成立。取 \(h=0\) 给总质量的界，\(h=-1\) 给无穷端一致尾界，其他非负整数 \(h\) 给变量 \(e^{-E}\in[0,1]\) 的各阶矩收敛。用多项式一致逼近连续函数，再撤去无穷端便得 (26)。\(P_k\) 可以依赖子列，不先断言每个系数全程收敛。

**所有正偶数倍。** 对任意固定正偶数 \(k\)，有 \(1\le P_k\le J\)。故对任何 \(0<\delta<\mu/2\)，
\[
 \liminf_{t\to\infty}\Pi_t((k\mu-\delta,k\mu+\delta))\ge1/k!.
\]
若失败，在违反列取 (26) 的共同子列即可矛盾。取 \(\delta=1/n\) 分段并逐次推迟起点，得某个 \(\delta_k(t)\downarrow0\)，在相应开窗中仍有至少 \(1/(2k!)\) 的权。由于总质量有界且窗中每份恰有权 \(t^{-k+o(1)}\)，
\[
    \boxed{\quad
   \#\{i>J:|d_i(t)-k\mu|<\delta_k(t)\}=t^{k+o(1)}
                   \qquad(k=2,4,6,\ldots).
    \quad}                                                         \tag{27}
\]
其中 \(k=2\) 覆盖 \(\mu=M\) 端点。以不同 \(k\) 的可数前缀同时选起点也可共用一只窗。此处数的是有重数的份，未断言它们属于不同平移整数。

特别地，若 \(N_t(E)=\#\{i>J:d_i(t)\le E\}\)，则 \(N_t(E)\le e^{s(t)E}Q_t(s(t))\le t^{E/\mu+o(1)}\) 对固定 \(E>0\) 成立。另一方面，对每个 \(E>k\mu\)，(27) 给 \(N_t(E)\ge t^{k-o(1)}\)。因此
\[
 k\mu=\inf\left\{E>0:\liminf_{t\to\infty}
       \frac{\log(1+N_t(E))}{\log t}\ge k\right\}
                   \qquad(k\text{ 为正偶数}).
                                                                    \tag{28}
\]
式中把下极限改成上极限仍成立。能量恰在端点时未把右窗的份数归入左闭区间。
