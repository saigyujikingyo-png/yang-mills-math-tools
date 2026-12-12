# 局部高阶动作差与首次可见的阶数

取 [LOCAL (1183)–(1185)](LOCAL.md) 的两份动作和共同二次型，写
\[
  s_1(\exp Y)-s_0(\exp Y)
      =\sum_{m=n}^{M}\Phi_m(Y)+O(|Y|^{2M+2}),\qquad
  n\ge2,\quad \Phi_n\ne0,\qquad M=\lfloor 4n/3\rfloor .
                                                                    \tag{1186}
\]
\(\Phi_m\) 是 \(2m\) 次实齐次不变多项式，允许中间出现零。若只有首项已知，后面的项按实际 Taylor 系数取。下文会区分哪些结论仅依赖 \(\Phi_n\)。

## 1　Gaussian 收缩

令 \(G\) 为 \(\mathfrak g\) 中标准实 Gaussian，慢变量仍用 \(x\)。对每个非零 \(\Phi_m\) 定义
\[
 \begin{split}
   H_{m,j}(y)&=\frac{\mathbb E D^{2j}\Phi_m(G)[y,\ldots,y]}{(2j)!}
              =\frac{\Delta^{m-j}\Phi_m(y)}{2^{m-j}(m-j)!},
                              \qquad 0\le j\le m,\\
   \mu_m&=H_{m,0}=\mathbb E\Phi_m(G),\qquad
   r_m=\min\{j\ge1:H_{m,j}\ne0\},\qquad
   H^{(m)}=H_{m,r_m}.
 \end{split}                                                       \tag{1187}
\]
这是 \(\mathbb E\Phi_m(G+y)\) 的齐次展开，第二个公式由 Gaussian Wick 配对或有限多项式上的 \(e^{\Delta/2}\) 给出。一般方差 \(\lambda I\) 的零均值 Gaussian 把 \(H_{m,j}\) 乘 \(\lambda^{m-j}\)。因 \(H_{m,m}=\Phi_m\)，总有 \(1\le r_m\le m\)。零多项式的 \(\mu_m=0\)，不参加取最小值。

由简单性，不变二次型是度量的倍数。于是
\[
 \begin{gathered}
   H_{m,1}(y)=\tfrac12\rho_m |y|^2,\qquad
   \rho_m=\mathbb E\Delta\Phi_m(G)/d=2m\,\mu_m/d,\\
   \Delta H_{m,j}=2(m-j+1)H_{m,j-1}\qquad (j\ge1).
 \end{gathered}                                                     \tag{1188}
\]
若 \(\mu_m\ne0\) 则 \(r_m=1\)。若 \(\mu_m=0\) 则 \(r_m\ge2\)，首次留下的 \(H^{(m)}\) 是调和多项式，即其全对称系数张量的每个两指标迹均为零。不必预先将 \(\Phi_m\) 按不变多项式生成元分解。

## 2　真实参考律下的单面方差

用 \(p,\ell_i,\ell\) 如 [LOCAL](LOCAL.md)，对 \(p\ne0\) 定义
\[
  g=[\ell(\ell+4)]^{-1/2},\quad t_p=\ell g,\qquad
  u_i=\frac1V\sum_{p\ne0}(\ell-\ell_i)g,\qquad e_i=1-u_i .
                                                                    \tag{1189}
\]
\(e_i\) 为数，方向单位向量不使用该记号。对 \(i<j\)，以 \(k\) 为另一个方向。参考律取 [SERIES (2),(6)](../spatial-shape72/SERIES.md) 的快 Gaussian 平稳一步，快端点为 \(z,z'\in E'\)，独立慢位移 \(\xi\sim N(0,I_{3d})\)，根规变 \(a\) 为独立的标准顶点 Gaussian、协方差 \((D_o^*D_o)^{-1}\)，\(D_o\) 为固定一根后的有向梯度。将某面小对数除以 \(\tau\)，首项为 \(Y_0\)，则
\[
 \begin{array}{c|c|c}
 \text{几何面}&Y_0&\operatorname{Cov}(Y_0)\\ \hline
 \text{空间 }ij &(d_1 z)_{ij}\ \text{或}\ (d_1z')_{ij}&u_k I_d\\
 \text{电 }i&\xi_i/\sqrt V+(z'-z)_{s,i}+(D_o a)_{s,i}&e_i I_d .
 \end{array}                                                       \tag{1190}
\]
取电群字方向使慢位移为正。反向也给相同结论。

证明如下。快端点单边缘在普通非零动量的协方差为 \(g\) 乘横投影 \(P_p^\perp\)，因为 \(2\sinh\omega=\sqrt{\ell(\ell+4)}\)。一张 \(ij\) 面的线性旋度消去纵向，行向量模平方为 \(\ell_i+\ell_j\)。故空间方差为 \(u_k I_d\)。电变量的 \(D_o a\) 协方差为全纵向投影，虽然取固定根，纵向像空间未变。\((z'-z)\) 的协方差为 \((1-t_p)P_p^\perp\) 由 [METRIC (1095)](../small-shape73/METRIC.md)，而 \(\widehat\xi/\sqrt V\) 补足普通零模。故全表电协方差为全部单位减去 \(t_p P_p^\perp\) 的非零块。第 \(i\) 轴的横投影对角为 \(1-\ell_i/\ell\)，得到 (1190)。两种方差都严格正。各参考场在颜色上都是协方差与单位阵的张量积。

## 3　完整的候选矩阵

把各次取出的真空标量和最早能作非标量响应的阶数写为
\[
 \begin{split}
 J_m&=V\mu_m\sum_{i=1}^3(u_i^m+e_i^m),\\
 C_b&=3V\log(z_{s_1}^\flat/z_{s_0}^\flat)+
                                  \sum_{m=n}^M b^{1-m}J_m,\\
 N&=\min_{\Phi_m\ne0}\{3(m-1)+r_m\},\qquad
 \mathcal A=\{m:\Phi_m\ne0,\ 3(m-1)+r_m=N\}.
 \end{split}                                                       \tag{1191}
\]
\(z_s^\flat\) 是 [LOCAL §3](LOCAL.md) 的真实单边积分除 Haar 首项。\(J_m\) 中每张空间面在一个时间步两端各占一半，电面只占一次。\(C_b\) 是与慢能级无关的比较项，未把真空能自身完全减掉。

对每个保留指标，定义作用于慢 Schwartz 域的算子
\[
 \boxed{\begin{split}
 \mathcal L_m={}&\sum_{\substack{i<j\\k\ne i,j}}
                 u_k^{m-r_m} H^{(m)}([x_i,x_j])\\
      &+(-1)^{r_m}\sum_i e_i^{m-r_m}
                                     H^{(m)}(-{\rm i}\nabla_{x_i}),\\
 \mathcal A_b&=\sum_{m\in\mathcal A}
          h^{r_m} b^{1-m} V^{1-r_m}\mathcal L_m
       =h^N\sum_{m\in\mathcal A}V^{m-r_m}\mathcal L_m .
 \end{split}}                                                      \tag{1192}
\]
两种写法因 \(b^{-1}=Vh^3\) 相同。这里 \(H^{(m)}(-{\rm i}\nabla)\) 是常系数微分算子，不与位置相乘。对径向矩不为零的首次差，只有 \(m=n\) 出现，得到
\[
  \mathcal A_b=h b^{1-n}\rho_n
    \left(\sum_{\substack{i<j\\k\ne i,j}}u_k^{n-1}Q_{ij}
                      -\sum_i e_i^{n-1}K_i\right).
                                                                    \tag{1193}
\]
若 \(\mu_n=0\) 且 \(H_{n,2}\ne0\)，仍是只有 \(m=n\)，但首个可能的非标量效应推迟一阶，
\[
  \mathcal A_b=\frac{h^2 b^{1-n}}{V}
     \left(\sum_{\substack{i<j\\k\ne i,j}}
                 u_k^{n-2} H_{n,2}([x_i,x_j])+
                      \sum_i e_i^{n-2}H_{n,2}(-{\rm i}\nabla_{x_i})\right).
                                                                    \tag{1194}
\]
例如 \(n=2\) 的纯调和四次项，两种方差都取零次幂，故没有任何剩余的方向方差权。

(1192) 的系数证明在 [WICK](WICK.md) 和 [BLOCK](BLOCK.md)。若各慢簇上的压缩恰巧消失，它只给相应的更小上端。此处没有假定任意不变调和多项式必在给定的慢能级上可见。

## 4　更高 Taylor 项的竞争

满足 \(N\le3(n-1)+n=4n-3\)。第一个未保留的 Taylor 项在动作指数中最早为 \(u^{6M}\)，且 \(6M\ge2(4n-3)+2\)，已越过 \(2N\)。两个最低动作差乘起来的基阶为 \(12(n-1)\)，满足
\[
      12(n-1)-2N\ge4n-6\ge2 .
\]
所以在 (1192) 的精度上，连同快空间消元都只用一次新动作插入。若 \(r_n\le3\)，更高 Taylor 项的**非标量**部分均晚于 \(3(n-1)+r_n\)。\(r_n=3\) 时，下一项的真空部分可能同阶，已保存在 \(C_b\)。若 \(r_n=4\)，下一项的径向响应可正好同阶。\(r_n\ge5\) 时甚至可能由下一项先出现。因此给出 \(\Phi_n\) 和 \(O(|Y|^{2n+2})\) 一般不足以直接把任意高次颜色谐波认作首个非标量响应。
