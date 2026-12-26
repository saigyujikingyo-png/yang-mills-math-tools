# 真实原片密度等于局部极限的一列预测量

本页把 [T15](LOCAL.md) 用于原片。沿同一共同聚点保留 \(R^{-3}I(Z_0:Z_s)\) 的极限 \(i(s)\)。所用时间包括整数和各层整格时间的可数并，只取固定正数，所需的原片密度一致上端见 [C1](../physical-codim84/THEOREM.md)。设 \(d(s)=i(s)-i(s+1)\)。以下 \(s\) 取整数且 \(s\ge3\)，\(m\) 充分大。按 [A36–A37](../physical-audit84/DROP.md)，有限圆的 \(I_s\) 是离散凸的、半圆前非增，故 \(i\) 在上述可数稠密时间集合上也是凸的、非增的。由 (A36) 还有
\[
  I_s\le S(2s)+2S(R-s)-2S(R),\qquad
         0\le i(s)\le e_P(2s)\le C/s,\quad 0\le d(s)\le C/s^2.    \tag{T21}
\]
长弧的两项由本轮[热迹界 (P6)](../physical-thermal85/PRESSURE.md) 或[冷却 (11)](../physical-cooling85/COOL.md) 消去。末式用 \((s-\lfloor s/2\rfloor)d(s)\le i(\lfloor s/2\rfloor)\)。

## 1　向外挪动读带，保留整数差分的正下端

选 \(r_m=\lceil C b_m^{550}\rceil/d_m\) 足以覆盖 [C2](../physical-codim84/THEOREM.md) 的两侧加宽，\(\epsilon_m\) 如 [MULTI](MULTI.md)。取
\[
   \eta_m=2(r_m+\epsilon_m)<1/2,\qquad E_m=C e^{-c b_m^2}.
\]
令 \(W\) 为本层时间 \([-2r_m-\epsilon_m,-\epsilon_m]\) 的全边读带，令 \(Y_s\) 为 \([s+\epsilon_m,s+2r_m+\epsilon_m]\) 的全边读带。中点相距 \(s+\eta_m\)。记
\[
 \begin{split}
   \mathcal W_-&=\sigma(W_{P_{\rm lex}}),\qquad
   \mathcal Y_s=\sigma((Y_s)_x:x\in\mathbb Z^3),\\
   b^{\rm pair}_m(s)
       &=d_m^3 I_{\mu_m}(W_0:\mathcal Y_s\mid\mathcal W_-),\\
   j_m(s)
       &=d_m^3 I_{\mu_m}(W_0:\mathcal F_{\ge s+\epsilon_m}
                                                \mid\mathcal W_-).
 \end{split}
\]
\(W_0\) 指**一个空间位置**的本层列。则
\[
 \boxed{\quad
   i(s+\eta_m)-E_m\le b^{\rm pair}_m(s)\le j_m(s)\le i(s).
      \quad}                                                       \tag{T22}
\]
左端在原方体上对两条中点原片用 (C2)，然后用 (T15) 给有限带互信息的极限。中间是资料包含。以下证明右端。

在原圆取宽 \(a,b\) 的两条完整原弧 \(A,B\)，空弧长为 \(u,v>0\)，弧宽可以为零。按 (A36) 的 \(h_l\) 记号，
\[
 \begin{split}
  I(A:B)&=S(R)+h_u+h_v-h_{R-a}-h_{R-b}\\
        &\le I_u+S(v)-S(R).                                     \tag{T23}
 \end{split}
\]
确实，联合律与两边缘相除，弧内正权消去，余下 \(e^{S(R)}\) 乘两条空弧核再除以两条边缘闭合核。取对数时四个端片的 \(\log\pi_R\) 正好配平。上端用 \(S(R)\le h_l\le S(l)\) 和 \(I_u=h_u+h_{R-u}-S(R)\)。

保留左带，将右带任意加厚至固定有限物理时刻。两条读锥分别包含在以 0 为右端点、以 \(s\) 为左端点的原弧内，原弧外的空弧为 \(u=s,\ v=R-O_{m,s,\text{带宽}}(1)\)。数据处理给 (T23) 上端。按 (T15) 过到本层局部极限，长空弧的费用除以 \(R^3\) 趋零。最后用 [T10–T11](LOCAL.md) 让右带宽度趋于无穷，得到 (T22)。特别同一论证把 (T14) 的上端从 \(e_P(s)\) 改进到 \(i(s)\)，左带在 0 以前有任意有限厚度都可以。

由凸性 \(i(s)-i(s+\eta_m)\le\eta_m d(s-1)\)，所以
\[
        i(s)=\lim_{m\to\infty} b^{\rm pair}_m(s)
             =\lim_{m\to\infty} j_m(s).                           \tag{T24}
\]
若各层局部极限 \((\mu_m)_m\) 已经选定，则右端不再用原片聚点。故全部兼容的原片聚点在各个固定 \(s\) 上相同。

## 2　只再给一条带的条件预测

定义
\[
  D_m^{\rm loc}(s)=d_m^3 I_{\mu_m}\big(W_0:\mathcal Y_s
                                  \mid\mathcal W_-\vee\mathcal Y_{s+1}\big).
\]
同一读数的两次预测，远端只用两条本层带。将 \(\mathcal Y_s,\mathcal Y_{s+1}\) 合在一起时，对 \(W_0\) 的增益在 \(b_m^{\rm pair}(s)\) 和 \(j_m(s)\) 之间。再减去 \(b_m^{\rm pair}(s+1)\)，由 (T22) 得
\[
 i(s+\eta_m)-i(s+1)-E_m
         \le D_m^{\rm loc}(s)\le i(s)-i(s+1+\eta_m)+E_m .
\]
取相邻区间割线，得到
\[
 \boxed{\quad
   \max\{(1-\eta_m)d(s+1),\,d(s)-\eta_m d(s-1)\}-E_m
       \le D_m^{\rm loc}(s)\le (1+\eta_m)d(s)+E_m .
       \quad}                                                      \tag{T25}
\]
故 \(d(s)=\lim_{m\to\infty}D_m^{\rm loc}(s)\)。这里每个 \(m,s\) 也可用独立连续次序下的掩码平均代替某个字典序，所用的是 (T10)–(T11) 同样的链式平均。固定 \(m,s\) 后，式中出现的无穷空间条件可按有限立方体穷竭，两个单点条件熵分别收敛。[有限窗估计](WINDOWS.md)给出使该步误差指数小的一组充分窗宽。

取 \(m(s)\) 为第一个足够大且 \(b_{m(s)}\ge\sqrt s\log(2+s)\) 的层。则 \(E_{m(s)}\) 比 \(s\) 的任一固定指数衰减快。尽管 \(\eta_{m(s)}\) 只按次指数趋零，由于两端向外布带，(T25) 的第一种下端把它留在**乘子**中。因此
\[
 \begin{split}
    D_{m(s)}^{\rm loc}(s)&\le C/s^2,\\
 \limsup_{s\to\infty}\frac{-\log D_{m(s)}^{\rm loc}(s)}{2s}
   &=\limsup_{s\to\infty}\frac{-\log d(s)}{2s}
         \ \le\ \Delta_\xi                                      \tag{T26}
 \end{split}
\]
对每个支撑相成立，零值的负对数取正无穷。等号分别由两边的单步移位界得到。具体地，沿一列 \(d(s)\le e^{-2gs}\) 就有 \(D_{m(s)}^{\rm loc}(s)\le C e^{-2gs}\)，反过来沿一列 \(D_{m(s)}^{\rm loc}(s)\le e^{-2gs}\) 就有 \(d(s+1)\le C e^{-2gs}\)。对任意固定 \(g>0\) 使用这两句即可，包括极限为无穷的情况。末项由[原物理低窗 (A34)](../physical-audit84/DROP.md)，若某支撑相在 \((0,g)\) 有谱，则上述每个共同聚点都满足 \(d(s)\ge c_g e^{-2gs}\)。同理，(T22) 给 \(b_{m(s)}^{\rm pair}(s),j_{m(s)}(s)\) 与 \(i(s)\) 具有相同的上指数。

本页把有限原环面的判据改写为实际粗层局部极限的单列条件预测，包含各层列数因子。所得次数上端仍允许 (T26) 的共同指数为零。
