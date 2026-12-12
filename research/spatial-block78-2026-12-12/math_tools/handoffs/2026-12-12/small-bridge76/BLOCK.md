# 全边空间上的分段 Gaussian 积分下界

空间有三条任意周期 \(L_i\ge4\)，\(L=\max_i L_i,\ V=\prod_i L_i,\ N=3V\dim G\)。沿用 [第 71 轮 (1002)–(1003)](../small-flat71/TRANSFER.md) 的紧连通群、固定忠实酉表示、归一实迹弦距与概率 Haar。写 \(h=\beta^{-1/2}\)，
\[
 \begin{split}
 |X-Y|^2&=\sum_e|X_e-Y_e|^2,\quad S(X)=\tfrac12\sum_p|I-P_p(X)|^2,\\
 B_h(X,Y)&=z_\beta^{-3V}
   \exp[-(|X-Y|^2+S(X)+S(Y))/(2h^2)],\\
 \omega(u)&=2\operatorname{arsinh}(\sqrt u/2),\quad
 F_0=\operatorname{Tr}\omega(\Delta_I),\quad
 \Lambda=e^{-F_0},\quad
 \mathcal D(X)=\operatorname{Tr}\omega(\Delta_X)-F_0.
 \end{split}
\]
本页用未作 Gauss 平均的 \(B_h\)。平坦指每个面群积均为单位。任取逐时刻平坦的表列 \(\Gamma_0,\ldots,\Gamma_n\)，令
\[
 T=nh,\qquad K=\frac1{2h}\sum_{j=1}^n|\Gamma_j-\Gamma_{j-1}|^2,\qquad
 \ell=\sum_{j=1}^n|\Gamma_j-\Gamma_{j-1}|,\qquad
 R=|X-\Gamma_0|+|Y-\Gamma_n|.
\]
对任一整数 \(m\ge1\)，取 \(A=\sqrt{8m(N+\log(2m))}\)。只要求 \(hA\le c_G\)，则
\[
 \boxed{\begin{aligned}
 -h\log\frac{B_h^n(X,Y)}{\Lambda^n}
   &\le K+h\sum_{j=0}^{n-1}\mathcal D(\Gamma_j)+C\mathcal E,\\
 \mathcal E
   &= (h+T/m)N\log(2m)+hm\sqrt N(\ell+R)+h^2m^3 K+h^2m^2 NT\\
   &\qquad +R^2/h+R\sqrt{K/h}.
 \end{aligned}}                                                     \tag{B1}
\]
如果在原列首、末各添一个相同点再取 \(n+2\) 步，可在新列的右端去掉 \(R\sqrt{K/h}\)，因外面两次原位步的基底位移均为零。若两端为中心平坦场，额外两份 \(\mathcal D\) 恰为零。下界只用每个内部时间层上半径 \(hA\) 的共移欧氏指数图，常数不依 \(m,n,L_i\)、核秩及路径。原表坐标一直包含所有 \(3V\) 根边。

## 1　平坦场与谱迹

记 \(C_U\) 为 \(\exp(x)U\) 的面群积表在 \(x=0\) 的微分，取值于归一实矩阵空间。每个面只碰四根边，每根边只属有界多个面。因此
\[
 \|C_U\|_{\rm op}\le C,\qquad \|C_U-C_{U'}\|_{\rm HS}\le C|U-U'|.
\]
在平坦底场，协变平移两两交换，逐个共同复特征向量上的旋度有两份相同非零奇异值和一个零值，完全零频时三者皆零。由 [第 71 轮 (1017)](../small-flat71/SPECTRAL.md)，
\[
 F(U):=\tfrac12\operatorname{Tr}\omega(C_U^*C_U)=F_0+\mathcal D(U).
\]
对任意两点还有
\[
                   |F(U)-F(U')|\le C\sqrt N |U-U'|.                    \tag{B2}
\]
将 \(C,C^*\) 放在自伴矩阵的两个非对角块上，取函数 \(f(t)=2\operatorname{arsinh}(|t|/2)\) 的迹，所得是 \(4F\)。对两矩阵的正交本征基，把重叠模平方作双随机权。因 \(f\) 为 1-Lipschitz，迹之差绝对值至多总维数平方根乘两矩阵的 Hilbert–Schmidt 差，这直接由加权 Cauchy 得出。无需沿路选择本征基。

若 \(\Gamma\) 是时长 \(T\) 的绝对连续平坦路，按 \(h\) 取样，则 \(K\le\frac12\int|\dot\Gamma|^2\)，并可把 (B1) 的左端点和换成 \(\int_0^T\mathcal D(\Gamma(t))\,dt\)，同时在误差里用路长 \(\int|\dot\Gamma|\) 代 \(\ell\)。由 (B2) 新费用至多 \(C h\sqrt N\int|\dot\Gamma|\)。一般时长可将路径在平坦中心终点停驻至下一个格时。

## 2　有限段两端为零的精确积分

把步分成 \(J=\lceil n/m\rceil\) 段，除最后一段外每段 \(m\) 步。取一段长度 \(b\le m\)，起点 \(a\)，冻结 \(C=C_{\Gamma_a}\)。先置两端 \(w_a=w_{a+b}=0\)，对内部变量在 \(\mathbb R^N\) 中积分
\[
 (2\pi)^{-Nb/2}\exp\left[-\tfrac12\sum_{j=a+1}^{a+b}|w_j-w_{j-1}|^2
                   -\tfrac12\sum_{a<j<a+b}|C w_j|^2\right].
\]
每个 \(C^*C\) 特征值 \(u\) 的积分为
\[
   Z_b(u)=\left(\frac{\sinh\omega(u)}{2\pi\sinh(b\omega(u))}\right)^{1/2}
             \ge (2\pi b)^{-1/2}e^{-b\omega(u)/2}.                    \tag{B3}
\]
在 \(u=0\) 时按极限取 \((2\pi b)^{-1/2}\)。证明是对角元 \(2+u\)、邻项 \(-1\) 的 \(b-1\) 阶三对角行列式递推，结果为 \(\sinh(b\omega)/\sinh\omega\)，至多 \(b e^{(b-1)\omega}\)。\(b=1\) 用空行列式。归一 Gaussian 律在第 \(j=a+k\) 时刻的同一模方差为
\[
 v_k(u)=\frac{\sinh(k\omega)\sinh((b-k)\omega)}
                    {\sinh\omega\,\sinh(b\omega)}
       \le\min\{k(b-k)/b,\ 1/(2\sinh\omega)\}.                         \tag{B4}
\]
这是删去第 \(k\) 行、列的主余子式商。第一上端由逆序，第二个由双曲函数恒等式。特别 \(\sqrt u\,v_k(u)\le1/2\)。

每段独立地以所有内部 \(|w_j|\le A\) 为条件。删去概率至多
\(m\,2^{N/2}e^{-A^2/(4m)}\le1/2\)，这是用协方差至多 \(mI\) 的单时刻 Gaussian 指数矩和并集。条件后有
\[
 \mathbb E w_j=0,\quad \Sigma_j=\mathbb E w_jw_j^*\preceq2m I,\quad
 \|C\Sigma_j\|_{\rm op}\le1,\qquad
                  \mathbb E |w_{j,e}|^4\le C m^2.                    \tag{B5}
\]
第三式需额外注意。固定冻结特征基，单个坐标在全段同时反号仍保留事件，所以条件协方差在该基依然对角，每个方差至多原来的两倍。于是可用 (B4)，即使有任意重数的零模也成立。最后一项按单根边的固定维数取第四矩，不按全维平方收费。

在 \(J-1\) 个共同分点，独立另取 \(w_j\) 在固定正交坐标立方体 \([-1,1]^N\) 上均匀分布。全路径的两端仍为零。这个立方体完全在所需球内。各段积分基准在分点仍以零作端点，实际代入时将分点换成这些独立实值。

## 3　与原电磁价的比较

写 \(G_j=\Gamma_j\) 在内部，\(G_0=X,G_n=Y\)，各层变量为 \(X_j=\exp(h w_j)G_j\)。按上节各段及分点的独立概率律取期望。把真实积分密度除以这份概率密度，使用 Jensen 估对数下端。以下列出全部费用。

**体积与归一。** 设 \(c_0\) 是指数坐标的 Haar 密度在零的值。每内层密度至少
\((c_0h^d)^{3V}\exp[-C h^2|w_j|^2]\)，\(d=\dim G\)。
由 [第 71 轮 (1006)](../small-flat71/TRANSFER.md)，
\(z_\beta\le c_0h^d(2\pi)^{d/2}\exp(C h^2)\)。
相除后得到全部 \((2\pi)^{-Nn/2}\)，余下因子 \((c_0h^d)^{-3V}\ge1\) 可丢。各分点的体积 \(2^N\) 也可丢。归一及密度的平均对数费用乘 \(h\) 后至多 \(C h^2 T m N\)。每段 (B3) 及截断概率再付 \(C h J N\log(2m)\)，另有 \(h\sum_{\rm 段} b F(\Gamma_a)\)。将后者用 (B2) 换成各时刻频率和，误差至多 \(C h m\sqrt N\,\ell\)。去掉 \(T F_0\) 后即是 (B1) 的势能。

**电价。** 每根边令 \(D_j=\exp(h w_j)\)，则
\[
 \begin{split}
 |D_j G_j-D_{j-1}G_{j-1}|^2
   &=|G_j-G_{j-1}|^2+|D_j-D_{j-1}|^2\\
   &\quad+2\langle G_j-G_{j-1},(I-D_j^*D_{j-1})G_{j-1}\rangle .
 \end{split}
\]
第二项由酉指数的积分差公式至多 \(h^2|w_j-w_{j-1}|^2\)。与原两端为零的各段参考电价相比，分点与其他点独立且均值为零，替换分点只另付 \(C h JN\)。这也覆盖长度一的段。末项中的 \(I-D_j^*D_{j-1}\) 的均值模逐边至多 \(C h^2 m\)，因一次项均值为零而二次余项由 (B5) 控制。故末项按速率计至多 \(C hm\sqrt N(\ell+R)\)。第一项总计至多
\(K+C(R^2/h+R\sqrt{K/h})\)。若增添原位两步，交叉代价为零。整个电价估计没有速度总变差假设。

**磁价。** 两端 \(S(X)+S(Y)\le C R^2\)，由平坦端点和每面四边的望远镜估计。每个内部点的真实磁价满足
\[
 \frac{S(X_j)}{h^2}
  \le \tfrac12 |C_{\Gamma_j} w_j|^2+h P_{3,j}(w_j)
                  +C h^2\sum_e |w_{j,e}|^4 .
\]
这里 \(P_{3,j}\) 为三次齐次多项式。每面在群的固定小图里作 Taylor，四次余项按有界重叠逐边求和。分布在全局反号下不变，三次项的期望为零。末项按速率计至多 \(C h^2 m^2 N T\)。分点磁二次项另付 \(C h JN\)。

剩下每段内部的二次型变化。写 \(D=C_{\Gamma_j}-C_{\Gamma_a}\)，\(x=|\Gamma_j-\Gamma_a|\)，由 (B5)
\[
 \mathbb E\left[\tfrac12|C_{\Gamma_j}w_j|^2-\tfrac12|C_{\Gamma_a}w_j|^2\right]
 =\langle D,C\Sigma_j\rangle_{\rm HS}+\tfrac12\operatorname{Tr}(D\Sigma_jD^*)
 \le C_G(\sqrt N\,x+m x^2).
\]
总和用 \(\sum_j x\le m\ell,\ \sum_j x^2\le m^2\sum_j|\Gamma_j-\Gamma_{j-1}|^2\)。因此额外费用为 \(C(hm\sqrt N\,\ell+h^2m^3K)\)。合并即证 (B1)。切换分段没有对任何商空间或随点基底的 Jacobian 收费。

## 4　允许的尺度

对 \(T,\ell\le C L,\ K\le C L^2\) 取 \(m=\lceil\sqrt{L/h}\rceil\)，则在 \(L\le h^{-a}\) 且任一固定 \(a<1/7\) 时 \(hA=o(1)\)。若 \(R=0\)，误差为
\[
 O\left(\sqrt h\,L^{7/2}\log(2L/h)+hL^5\right)
       =O\left(\sqrt h\,L^{7/2}\log(2L/h)\right)=o(1).                \tag{B6}
\]
即使 \(m>n\) 仍按一段处理。对非零 \(R\) 再加 (B1) 的显式端点项。若 \(K=O(1)\) 且 \(R=o(\sqrt h)\)，端点费用趋零。若只知 \(R=O(\sqrt h)\)，真实磁端价 \(S/(2h)\) 可能保持正值，不可直接从此式删去。

