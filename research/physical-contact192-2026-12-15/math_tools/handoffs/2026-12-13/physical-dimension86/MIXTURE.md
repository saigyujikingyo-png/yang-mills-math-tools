# 把指数密度分成一族带动量的热核

这是加强反例的第一步。目标是给 [TABLE (D17)](TABLE.md) 中 \(A(t/V)\) 的同一组离散能量分配动量。它贡献了整项 \(\pi/t\)。先在连续密度下做带动量的分解，并证明即使动量只能取物理格点，未平移的计数密度变化也能小于任何固定负指数。转回整数谱在 [MATCH](MATCH.md)，正核与平移迹在 [BOOST](BOOST.md)。

## 1　需要匹配的密度

记
\[
 d=26,\quad k=d/2=13,\quad
 V=L_1L_2L_3,\quad L_*=\min_i L_i,\quad
 p_n=2\pi(n_i/L_i)_{i=1}^3,\quad n\in\mathbb Z^3.
\]
以下取 \(L_*\to\infty\)，其余比例任意。\(V^C\) 表示允许换固定次数的多项式上端。各常数与长宽比无关。令 \(w(E)dE\) 为 [RADIAL §1](RADIAL.md) 中 \(W(x)dx\) 按 \(E=\pi |x|^2/V\) 的推前。用 \(s(E)=2\sqrt{\pi VE}\) 记指数。则
\[
 \begin{split}
 \int_0^\infty w(E)e^{-tE}dE&=(V/t)^k e^{\pi V/t},\\
 \#\{r\in{\cal A}:\pi r^2/V\le E\}
   &=\int_0^E w(v)dv+O((1+VE)^k).                                \tag{M1}
 \end{split}
\]
第一式是高斯配方。第二式也可直接核对。初始球的总误差固定。其后每段离散前的密度与 \(W\) 差至多 \(M+|B_R|+1\)，整段替换不改变质量，截到段中只再付 [RADIAL (D9)](RADIAL.md) 的多项式误差。这里原点也计入，常数可很大。

在 \(V\ge2,E\ge1\) 时
\[
   (VE)^{-C} e^{s(E)}\le w(E)\le (VE)^C e^{s(E)}.                  \tag{M2}
\]
事实上半径积分给出常数乘 \(V^k E^{k-1}\) 再乘球面平均 \(\int e^{s(E)\omega_1}d\sigma_1\)。下端只取 \(1-\omega_1\le 1/s(E)\) 的小帽，代价是 \(s(E)\) 的固定负幂。上端直接用 \(e^{s(E)}\)。

## 2　连续动量时的精确分解

取
\[
 b=k-3/2,\qquad
 \Phi_b(x)=\sum_{\ell\ge0}\frac{x^\ell}{\ell!\Gamma(b+\ell)},\qquad
 \rho(a)=\pi^{3/2} V^{k-1} a^{k-4}\Phi_b(\pi V a),\quad a>0 .
\]
此处 \(k-4=9\) 是非负整数。因为 \(b>1\)，
\[
        |\Phi_b(x)|\le C\sum_{\ell\ge0}|x|^\ell/(\ell!)^2
                        \le C e^{2\sqrt{|x|}}.                   \tag{M3}
\]
最后一式逐项比较偶数项即可。

令 \(\delta=L_*^{-1/2}\)，在 \([1-2\delta,1-\delta]\) 取概率密度 \(\kappa(u)\)，下一节选定。用参数 \(a>0,u\) 定义
\[
 d\Gamma=\rho(a) u^{-3}\kappa(u)\,da\,du,\qquad
             y_p(a,u)=a+\frac{|p|^2}{4a u^2}\ \ge\ |p|/u.          \tag{M4}
\]
\(a\) 是每一族动量抛物线的截距。对固定 \(u\)，动量高斯积分给
\[
 \frac{V}{(2\pi)^3}\int_{\mathbb R^3}\int e^{-t y_p(a,u)}
                      \rho(a)u^{-3}da\,d^3p
   = V^k t^{-3/2}\int_0^\infty a^{b-1}\Phi_b(\pi V a)e^{-ta}da
   =(V/t)^k e^{\pi V/t}.                                          \tag{M5}
\]
末步只用非负级数和 Gamma 积分。更一般地，加入 \(e^{ip\cdot z}\) 后，把右侧积分中的 \(t\) 换成 \(t+u^2|z|^2/t\)，外面的 \(t^{-3/2}\) 保持不变。正是这个换元给出所需的斜周期指数。即使 \(u\) 混合，(M5) 的未平移密度也完全相同。

## 3　动量格点造成的误差

置
\[
 H=(\log(2+L_*))^{1/4},\qquad a_0=V/H,\qquad a_1=VH,\qquad B_*=16a_1 .
\]
取 \(m=\lceil V\rceil\)。把 \(m\) 个 \([0,\delta/m]\) 上均匀分布的和移到 \([1-2\delta,1-\delta]\)，这就是本次用的 \(\kappa\)。微分时每次只微分一个新因子，故对 \(0\le j\le m-2\)
\[
                 \|\kappa^{(j)}\|_\infty\le(m/\delta)(2m/\delta)^j .
\]
每个被微分的因子为端点有符号点质量之差，余下至少两个保证连续。

记 \(g_E(p)\) 为固定 \(p\) 时 \(d\Gamma\) 按 \(y_p\) 推前的能量密度。这里先不截断 \(a\)。在 \(\mathbf x=p/E,\ r=|\mathbf x|\) 下，解出两根
\[
 A_\pm(v)=\frac E2(1\pm\sqrt{1-v^2}),\quad
 Q_E(v)=\frac{\rho(A_+(v))A_+(v)+\rho(A_-(v))A_-(v)}
                        {E\sqrt{1-v^2}},\quad 0\le v<1.
\]
于是
\[
       g_E(E\mathbf x)=F_E(r)
          =\int_{u>r} u^{-3}\kappa(u)\,Q_E(r/u)\,du.              \tag{M6}
\]
\(p=0\) 时由连续性取值，低根的贡献为零。因 \(Q_E\) 在 1 附近至多呈可积平方根奇性，(M6) 有限。下式是我们所需的一致光滑性，\(a_0\le E\le B_*\)，\(N=m-2\)，
\[
   \|F_E^{(j)}\|_\infty
       \le V^C e^{C\sqrt{VE}} (C m/\delta)^j
                 \quad(0\le j\le N).                              \tag{M7}
\]
证明分两段。先在 \(0\le r\le 1/4\) 用原变量 \(u\)，此时 \(u\ge 1/2\)。函数在 \(r\) 附近固定宽度内有偶的解析延拓，由 (M3) 与 \(A_\pm=O(E)\)，上端为 \(V^C e^{C\sqrt{VE}}\)。这里需要 \(\rho\) 在零点解析。Cauchy 估计及 \(j!\le m^j\) 给 (M7)。再在 \(r\ge1/4\) 置 \(v=r/u\)，写成
\[
 F_E(r)=\int_{1/4}^1 r^{-2}v\,\kappa(r/v)Q_E(v)\,dv.
\]
因为 \(\kappa\) 支撑在 1 以下，减掉的小 \(v\) 部分恒为零。微分只落在 \(r^{-2}\kappa(r/v)\) 上，(M3) 使 \(Q_E\) 积分至多 \(V^C e^{C\sqrt{VE}}\)。这证明 (M7)。此外 \(F_E\) 在 \(r=0\) 附近偶，且支撑在 \([0,1]\)。若固定单个 \(u\)，动量接近 \(uE\) 时会遇到平方根奇性，不能直接作下面的高次分部积分。

记 \(G_E(\xi)=\int_{\mathbb R^3}e^{ip\cdot\xi}g_E(p)\,d^3p\)。按三维球面积分将其写成
\[
 \frac{4\pi E^3}{E|\xi|}\int_0^1 r F_E(r)\sin(E|\xi|r)\,dr .
\]
将 \(rF_E(r)\) 奇延拓到实线，利用 (M7) 作 \(N\) 次分部积分，若 \(E|\xi|\ge1\)，得
\[
       |G_E(\xi)|\le V^C e^{C\sqrt{VE}}
                  \left(\frac{C m}{\delta E|\xi|}\right)^N .
\]
在 \(\xi=(L_i j_i)_{i=1}^3,\ j\in\mathbb Z^3\setminus0\) 时，括号至多 \(CH/(\sqrt{L_*}|j|)\)。而 \(C\sqrt{VE}\le 4CV\sqrt H=o(V\log L_*)\)。故非零项绝对可和并有 \(O(e^{-cV\log L_*})\) 上端。Poisson 求和与 (M5) 的密度恒等式于是给
\[
 \boxed{\quad \sum_{n\in\mathbb Z^3}g_E(p_n)
       =\frac{V}{(2\pi)^3}\sum_{j\in\mathbb Z^3}G_E((L_i j_i)_i)
       =w(E)+O(e^{-cV\log L_*}) \quad(a_0\le E\le B_*).\quad}     \tag{M8}
\]
(M5) 的零频密度相等也可由正测度 Laplace 唯一性先得几乎处处，再由 (M6) 的连续积分得处处。此处关心的是绝对误差。只给相对于 \(w(E)\) 的小误差会在平移迹中留下指数级项。

## 4　接下来要离散的有限测度

取 \(\Gamma_*\) 为 \(a_0\le a\le a_1\) 的限制。由 (M3)，总质量至多 \(V^C e^{s(a_1)}\)。在任意区间 \(I\subset[a_0,B_*]\)，(M8) 给
\[
  \sum_n\Gamma_*\{y_{p_n}\in I\}\le\int_I w(E)dE+1 .               \tag{M9}
\]
在 \(E\le a_1\) 时，去掉 \(a>a_1\) 没有费用。去掉 \(a<a_0\) 至多损失 \(V^C e^{s(a_0)}=e^{o(V)}\) 的累计质量，因为此时只需 \(|p_n|\le B_*\) 的多项式多个格点。在 \(E<a_0\) 的原累计量也有同样上端。因此在 \(a_0\le E\le a_1\)
\[
 \left|\sum_n\Gamma_*\{y_{p_n}\le E\} -\int_0^E w(v)dv\right|
                  \le V^C e^{s(a_0)} .                            \tag{M10}
\]
(M9)、(M10) 说明如何分别控制局部亏量和累计遗漏。实际分配还要同时保持动量对的能量相等，使用下一节的 (M13)、(M14)。

## 5　把轴上振子并入，让每组动量保持相同能量

一个实平移核要在 \(n,-n\) 上有相同的能量。为不改变 \(A\) 的单重性，取出 [TABLE (D17)](TABLE.md) 里原本就有的三条坐标轴上全部振子，连同 \(A\) 一起重新分配。其它振子保持原来的动量。被取出部分的普通热迹为
\[
 Q(t)=\prod_{i=1}^3\prod_{r\ge1}
              (1-e^{-2\pi rt/L_i})^{-2d}
         =\sum_{\gamma\in\mathbb N_0^3}D_\gamma e^{-t b_\gamma},
 \qquad b_\gamma=2\pi\sum_i \gamma_i/L_i .
\]
\(D_\gamma\) 为普通正整数重数，不合并偶然相等的 \(b_\gamma\)。由对数展开和几何级数
\[
      \log Q(t)\le C\sum_i L_i/t\le C V/(L_*^2 t).
\]
记 \(\Lambda=VH/L_*\)，则 \(\Lambda=o(V/\sqrt H)\)，且
\[
      \sum_{b_\gamma\le B_*+2}D_\gamma\le e^{C\Lambda}.            \tag{M11}
\]
只需用 \(t=1/L_*\) 的指数计数。不同 \(\gamma\) 的个数至多 \(V^C\)，因为 \(\gamma_i\le (B_*+2)L_i/(2\pi)\)。

下一页对如下实际谱及参考参数工作，
\[
 \begin{split}
 {\cal E}&=\{\pi r^2/V+b_\gamma:\ r\in{\cal A},\ \gamma\in\mathbb N_0^3\},
                                          &&\text{各计 }D_\gamma\text{ 次},\\
 d\Gamma^\circ&=\sum_\gamma D_\gamma\,\mathbf1_{\{a\ge a_0,\ a+b_\gamma\le a_1\}}
                                \,d\Gamma\,\delta_\gamma,\\
 A_0&=a+b_\gamma,\qquad Y_n=A_0+|p_n|^2/(4au^2).
 \end{split}                                                       \tag{M12}
\]
\(A_0\) 是此页起使用的总截距。令 \(w(v)=0\) 对 \(v<0\)，置
\[
 w_{\rm all}(E)=\sum_\gamma D_\gamma w(E-b_\gamma),\qquad
 w_{\rm grp}(E)=\sum_\gamma 48\lfloor D_\gamma/48\rfloor w(E-b_\gamma).
\]
实际谱中每个 \((r,\gamma)\) 可以完整取出的大小为 48 的组，称为可用组，其余项仍保留。48 取为三轴反号和置换群的阶。由 (M1)、(M11)，任一区间 \(I\subset[0,B_*+1]\) 内，全部实际态数和可用组所含态数分别等于两密度的积分再加绝对值至多 \(e^{C\Lambda}\) 的误差。由 (M8) 和非负性，对 \(I\subset[a_0,B_*]\)
\[
 \begin{split}
 \sum_n\Gamma^\circ\{Y_n\in I\}&\le\int_I w_{\rm all}(E)dE+e^{C\Lambda},\\
 \sum_{n\ne0}\Gamma^\circ\{Y_n\in I\}&\le\int_I w_{\rm grp}(E)dE+e^{C\Lambda}.
 \end{split}                                                       \tag{M13}
\]
第一式对每个 \(\gamma\) 用 \(E-b_\gamma\ge a_0\) 时的 (M8)，不满足时参考态密度为零。

**第二式的整组余量。** 在 \(v=E-b_\gamma\ge a_0\) 时，即使先拿掉 \(a+b_\gamma\le a_1\) 的限制，去掉 \(n=0\) 仍可从 (M8) 的上端再减
\(\rho(v)\int u^{-3}\kappa(u)du\ge\rho(v)\)。在 \(0\le v<a_0\) 时参考态为零，故从 \(w(v)\) 本身减掉全部。对所有 \(\gamma\) 的舍组损失
\(w_{\rm all}(E)-w_{\rm grp}(E)\le V^C e^{s(E)}\)，用 \(w(v)\le C V^k v^{k-1}e^{s(v)}\) 和 \(\gamma\) 的多项式个数即可。

只取一个 \(\gamma\) 的减量就够。设 \(L_{\max}\) 为最长边，其对应分量取 \(N=\lfloor L_{\max}/(2\pi)\rfloor\)，其余取零。于是 \(b_\gamma\in[1/2,1]\)，且 \(D_\gamma\ge e^{c\sqrt{L_{\max}}}\)。确实在 \(\{2,\ldots,\lfloor\sqrt N/2\rfloor\}\) 任选一组不同整数，用若干个 1 补满 \(N\)，即给不同的占用。对 \(v=E-b_\gamma\) 有
\[
        \min(w(v),\rho(v))\ge V^{-C}e^{s(E)-C\sqrt H}.
\]
第一项用 (M2)，第二项在 (M3) 的级数中只保留 \(\ell=\lfloor\sqrt{\pi Vv}\rfloor\)，用 Stirling 上端估分母即可。又 \(s(E)-s(E-1)\le C\sqrt H\)。从而这一组的减量足够，因为 \(L_{\max}\ge V^{1/3}\)。这也给
\(w_{\rm grp}(E)\ge V^{-C}e^{s(E)}\) 对 \(a_0\le E\le B_*+1\) 成立。这里及以下对所有充分大盒使用，\(C\) 取固定次数即可。

最后，在 \(0\le E\le a_1\) 时，对每个 \(\gamma\) 用 (M10) 或相应小端的上端，得
\[
 \left|\sum_n\Gamma^\circ\{Y_n\le E\}-\int_0^E w_{\rm all}(v)dv\right|
                       \le e^{s(a_0)+C\Lambda}=e^{o(V)}.           \tag{M14}
\]
因此取出三条轴上振子只改变匹配的技术余量，不会在最终压力中添加新项。
