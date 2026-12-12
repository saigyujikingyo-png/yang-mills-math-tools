# 一根低窗如何迫使任意阶的热浴低谱

令 \({\cal L},H_T\) 如 [RUN (685)](RUN.md)，\(g,w_\ell,\rho_{w_\ell}\) 如 [MOMENTS](MOMENTS.md)。本页结论对下列二种输入均成立。统一写
\[
      \operatorname{Tr}\rho_{w_\ell}^2
              \le (C\ell^\nu/R^4)^\ell,\qquad
        \sup_p\operatorname{Tr}\Pi_p\rho_{w_\ell}\le C R^{-4}.    \tag{707}
\]
普通四轴差取 \(\nu=4\)。[局部条件创新 (706)](MOMENTS.md) 取 \(\nu=1\)。无论哪种，都要求存在原位置 Fourier 截断及内部实单位方向给出的收缩 \(J\)，和固定 \(K,b_*>0,\ \lambda>0\)，使 \(h=Jg\) 逐场只有 \(|p|\le K\) 的位置频率，且
\[
      \|{\bf1}_{(0,\lambda]}({\cal L})h\|_{L^2}^2\ge b_* .         \tag{708}
\]
\(J\) 与位置平移交换。对普通代理由 [RUN (691)](RUN.md) 得 (708)，\(\lambda=\lambda_{g_2}=g_2^2/2\)。\(J\) 可以先对内部向量取 (688) 的方向，再作对称频率投影。位移协变和 Parseval 说明 (708) 恰是 (691) 的写法。\(h\) 仍为实向量，逐场范数至多一。若使用条件创新，(708) 须另证。

## 1　正核和偶张量

以下 \(\ell\ge2\) 为任意偶数。设 \(D\) 为全空间投影 \(I\)，或为零四动量 \(\Pi_0\)。对应记 \(b_D=0\) 或 \(4\)。有
\[
 \boxed{\qquad
   \|H_t D V_{w_\ell}\|_{\rm HS}^2
         \ge c_K R^{-b_D}(b_*/2)^\ell e^{-2\lambda\ell t}
                       \quad (t\ge0) .
       \qquad}                                                     \tag{709}
\]
这里 \(D\) 作用在函数上。\(H_t\) 是真实原场 Markov 核。先在右侧乘 \(J^{*\otimes\ell}\)，左端只会减小。记 \(v_t=H_t h\)，取 \(X\sim\omega\)，给定 \(X\) 后令 \(X',X''\) 为自 \(X\) 出发的两条独立的 \(H_t\) 末态。在 \(D=\Pi_0\) 时有
\[
 \begin{split}
 \|H_t D V_{h^{\otimes\ell}}\|_{\rm HS}^2
   &=E\operatorname{avg}_{z\in\mathbb T_a}
                 \langle h(X'),\sigma_z h(X'')\rangle^\ell\\
   &\ge E\operatorname{avg}_{z\in\mathbb T_a}
                 \langle v_t(X),\sigma_z v_t(X)\rangle^\ell .
 \end{split}                                                       \tag{710}
\]
\(\sigma_z\) 表示位置下标的平移。第一行按 \(D^*=D^2=D\)、与 \(H_t\) 对易及逐场位移协变得出，第二行仅是条件 Jensen，指数为实偶数。全空间时两处只取 \(z=0\)。此处独立的是在同一原平衡起点给定以后重新抽的两条动力学轨迹，不是 Wilson 圆上原来相接的两条物理时间弧。

因 \(v_t\) 的位置频率也仅有 \(|p|\le K\)，对 \(|z|\le1/(1+K)\) 有
\(\langle v_t,\sigma_z v_t\rangle\ge\|v_t\|^2/2\)，由 Parseval 取各余弦的下端即得。此球在原周期的细格比例至少 \(c_K R^{-4}\)。其余平移贡献非负。最后由 \(E\|v_t\|^{2\ell}\ge(E\|v_t\|^2)^\ell\) 及 (708) 得 (709)。全空间情况可去掉 \(c_K\) 和 \(1/2\)。

## 2　把时间指数取回低谱

任意固定 \(\lambda'>\lambda\)。令 \(F_\ell={\bf1}_{[0,\lambda'\ell]}({\cal L})\)。由 (707) 或 \(E\|g\|^2\le1\)，有
\[
  \|H_t(I-F_\ell)D V_{w_\ell}\|_{\rm HS}^2
                 \le C R^{-b_D} e^{-2\lambda'\ell t}.
\]
固定一个足够大的 \(t_0\) 使全部偶数 \(\ell\ge2\) 上此项至多为 (709) 的一半。于是存在 \(c_1>0\)，与 \(\ell,a,R\) 无关，使
\[
                  \|F_\ell D V_{w_\ell}\|_{\rm HS}^2
                              \ge R^{-b_D} c_1^\ell .              \tag{711}
\]
由 (705) 的证明及 (707) 立刻有
\[
 \boxed{\qquad
  1+\dim D\,{\bf1}_{(0,\lambda'\ell]}({\cal L})
       \ \ge\ R^{-2b_D}
                \left(\frac{c_2 R^4}{\ell^\nu}\right)^\ell .
       \qquad}                                                     \tag{712}
\]
维数写投影的像维数。此式中先保留常数，故 \(\ell=2\) 且 \(b_D=4\) 的右端未必超过一。对于所有偶数 \(4\le\ell\le c_3 R^{4/\nu}\)，取 \(c_3\) 充分小，则相同形式在左侧删掉一后仍成立，可相应减小 \(c_2\)。确实 (707) 给常数投影的迹至多 \((C\ell^\nu/R^4)^{\ell/2}\)。它与 (711) 的比至多 \(R^4(C'\ell^\nu/R^4)^{\ell/2}\)，对所给整段趋零。取对数后这是 \(\ell\) 的凸函数，检查两端即可。由此可在该范围内把 (711) 改成
\[
      \|{\bf1}_{(0,\lambda'\ell]}({\cal L})D V_{w_\ell}\|_{\rm HS}^2
                       \ge \tfrac12 R^{-b_D} c_1^\ell .            \tag{713}
\]
全空间时同样可保留 \(\ell=2\)。一次谱阈值严格余量只需在固定 \(t_0\) 上处理，不需 \(t_0\) 随 \(R\) 增长。特别在零四动量，任意固定偶数 \(\ell\ge4\) 都强制正低谱维数至少 \(c_\ell R^{4\ell-8}\)。[GOOD (724)](GOOD.md) 把固定阶幂次进一步提高到 \(4\ell-4\)。这包含可删去任意固定物理体积多项式数的方向。没有给出可删任意裸格幂数的结论。

## 3　由计数检验指定相

对 [RUN](RUN.md) 版本令 \(N_D(\Lambda)=\dim D{\bf1}_{(0,\Lambda]}({\cal L})\)。若在指定的原提取上，对某个偶数 \(\ell\ge4\) 及 \(u>0\) 有
\[
       \liminf_{R\to\infty}\liminf_{a\to0}
                 \frac{N_D(u\ell)}{R^{4\ell-2 b_D}}=0 ,
       \qquad\text{则}\qquad
                      \Delta_\xi\ge \sqrt{2u} .                    \tag{714}
\]
若某支撑相在 \(0<E<\sqrt{2u}\) 有谱，(708) 可取 \(\lambda<u\)，再在二者间取 \(\lambda'\)，与 (712) 矛盾。可以只数规范不变扇区，因 (686) 取规范平均版本，热浴与规范群对易。可进一步限制见证所在的任何共同闭不变扇区，须核对张量乘积后仍落在其中。

对于任意给定 \(s<\infty\)，取一个偶数 \(\ell>(s+8)/4\) 且 \(\ell\ge4\)。若只数零四动量，(714) 允许 \(N_{\Pi_0}(u\ell)=O(R^s)\)。阈值随张量次数线性增长是实质条件。若只知道 \(N_{\Pi_0}(\Lambda)=O(R^s)\) 于一个固定 \(\Lambda>0\)，可取 \(u=\Lambda/\ell\)，得到
\[
                    \Delta_\xi\ge\sqrt{2\Lambda/\ell}.             \tag{715}
\]
只用有限 \(\ell\) 也已经足以定正隙。[SWEEP](SWEEP.md) 给紧更新和真实轨迹迹的对应形式。[ACTIVE](ACTIVE.md) 则不要求控制整个动力学谱。
