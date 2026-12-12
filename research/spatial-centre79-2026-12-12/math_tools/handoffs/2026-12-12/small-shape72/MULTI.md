# 非交换三轴的协变标量迹

取 [AXIS (1049)](AXIS.md) 的 \(F,\ X_i=-{\rm i}\operatorname{ad}q_i\)，三个周期写成 \(n,n/a,n/b\)，\(A^{-1}\le a,b\le A\)。\(L=\max L_i,\ V=\prod_i L_i\)，\(|q|^2=\sum_i|q_i|^2\)。任意 \(c_G>0\) 充分小，\(|q|\le c_G/L\) 时
\[
 \begin{split}
 F(q)-F(0)
  ={}&-C_{\rm Ad}\sum_i D_i |q_i|^2
      +\sum_i A_i^{\mathbf L}\operatorname{tr}X_i^4
      +\sum_{i<j} A_{ij}^{\mathbf L}\operatorname{tr}X_i^2 X_j^2\\
    &+ C_{\rm Ad}\sum_{i<j} c_{ij}^{\mathbf L}|[q_i,q_j]|^2
                         +O_{A,G}(L^5|q|^6).
 \end{split}                                                       \tag{1073}
\]
\[
 \begin{split}
 A_i^{\mathbf L}
  ={}&\frac1{24}\sum_{p\ne0}\partial_i^4 f(p),\qquad
 A_{ij}^{\mathbf L}=\frac14\sum_{p\ne0}\partial_i^2\partial_j^2 f(p),\\
 c_{ij}^{\mathbf L}
  ={}&-\frac23\sum_{p\ne0}\omega^{(4)}(u(p))\sin^2p_i\sin^2p_j>0 .
 \end{split}                                                       \tag{1074}
\]
这里 \(\operatorname{tr}X_i^2X_j^2\) 表示连续四个因子的迹。由 [PERIODIC (1068)](PERIODIC.md)，
\[
 \begin{split}
     A_i^{\mathbf L}&=n^3 A_i+O_A(n),\qquad
     A_{ij}^{\mathbf L}=n^3 A_{ij}+O_A(n),\\
     c_{ij}^{\mathbf L}
       &=\frac{V\log L}{48\pi^2}+O_A(V).
 \end{split}                                                        \tag{1075}
\]
第一行的 \(A_i,A_{ij}\) 为 (1072) 所用的形状系数，若还留 \(W_2\) 的对应四阶 Taylor 系数乘 \(n\)，余项为 \(O_A(n^{-1})\)。交换部分没有 \(V\log L\) 次项。一般非交换标量迹的四次余项确有对数，故对它不能一概套用单轴 (1051) 的 \(O(L^3|q|^4)\)。

## 1　矩阵 Taylor 的系数与余项

记 \(u=u(p)>0\)，角块写成 \(uI+Y(p,q)\)。按次数有
\[
 Y=\sum_i\left(
       2\sin(p_i)X_i+\cos(p_i) X_i^2
       -\tfrac13\sin(p_i)X_i^3-\tfrac1{12}\cos(p_i)X_i^4
                      \right)+O_G(|q|^5).
\]
\(\sin p_i=O(\sqrt u)\)，\(u\le12\)。将 \(q\) 改成复参数 \(z q\)，在 \(|z||q|\le c_G'\sqrt u\) 有 \(\|Y\|\le u/2\)。因 \(\omega\) 在 \(\operatorname{Re}s>0\) 取全纯分支，\(|\omega(s)|\le C\sqrt u\) 对 \(|s-u|\le3u/4\) 成立，围道积分得 \(\|\omega(uI+Y)\|\le C'\sqrt u\)。取 \(c_G\) 小到实 \(z=1\) 处于上述圆盘的半径一半以内，用 Cauchy 估计，删去五次及以下项后的余项至多 \(C_G u^{-5/2}|q|^6\)。按居中整数动量 \(p\) 有 \(u\ge c|m|^2/L^2\)。三维上 \(\sum_{m\ne0}|m|^{-5}<\infty\)，故求和余项至多 \(C_G L^5 |q|^6\)。这一步本身无比例限制。

每轴可独立作 \(p_i\mapsto-p_i,\ q_i\mapsto-q_i\)，故最终每轴的次数都为偶数。二次及单轴四次项立即等于相应标量 Taylor 系数乘颜色迹。对跨两轴的四次项，先形式地把 \(X_i^2X_j^2\) 作为所有排法的标量代表。迹的循环性表明只有交错词 \(X_iX_jX_iX_j\) 不在这一类中。交错只来自 \(\omega^{(4)}(u)Y^4/24\)，六种词有两种交错。由于 \(X_i,X_j\) Hermitian，
\[
  \operatorname{tr}X_i X_j X_i X_j-\operatorname{tr}X_i^2X_j^2
         =-\tfrac12\|[X_i,X_j]\|_{\rm HS}^2
         =-\tfrac12 C_{\rm Ad}|[q_i,q_j]|^2 .
\]
于是改正量的系数是 \(2\cdot(-1/2)\cdot16/24=-2/3\)，得 (1073)–(1074)。\(\omega^{(4)}(u)<0\) 可直接由
\(\omega'(u)=\int_0^4 (u+s)^{-1}ds/(\pi\sqrt{s(4-s)})\)
求导，见 [SPECTRAL](../small-flat71/SPECTRAL.md)。因各周期至少为 4，存在两轴正弦都非零的格动量，故为严格正。

## 2　交错系数的对数

在 \(0<|p|\le c\) 上
\[
  -\tfrac23\omega^{(4)}(u(p))\sin^2p_i\sin^2p_j
         =\tfrac58\,\frac{p_i^2p_j^2}{|p|^7}+O(|p|^{-1}).
\]
这是 \(\omega(s)=\sqrt{s}+O(s^{3/2})\) 的可微展开，主项的四阶导为 \(-15 s^{-7/2}/16\)。误差及远离零的项总计 \(O_A(V)\)，可按二进环计数。对主项把动量中心格与体积积分比较。半径 \(C_A/L\) 内只有 \(O_A(1)\) 个非零点，各项至多 \(C L^3=O_A(V)\)。其余每格使用一次导数上端 \(C|p|^{-4}\) 乘格直径 \(O_A(L^{-1})\)。按壳求和差至多 \(C_A V\)，端点圆壳变化也不超过这一级。球面上 \(\int_{\mathbb S^2}\theta_i^2\theta_j^2\,d\theta=4\pi/15\) 对 \(i\ne j\) 成立，可由四次单坐标积分及旋转对称求得。因此主项为
\[
       \frac58\,\frac{V}{(2\pi)^3}\frac{4\pi}{15}\log L
                    +O_A(V)=\frac{V\log L}{48\pi^2}+O_A(V).
\]
这证明 (1075)。沿至少一对不交换的固定单位三元组 \(q=\epsilon Q\)，取 \(\epsilon L\to0\)，二次项之后除以 \(V\epsilon^4\) 仍有严格正的对数发散，故不能把该项并入 \(O_A(V|q|^4)\)。

## 3　慢变量尺度

用 [第 71 轮 FAST (1)–(2)](../spatial-well71/FAST.md) 的 \(q=\kappa x,\ \kappa=(\beta V)^{-1/3}\)，对有固定上界的 \(|x|\)，比例紧集内有
\[
 F(\kappa x)-F(0)
   =-C_{\rm Ad}\kappa^2 \sum_i D_i |x_i|^2
           +O_{A,G}\left(\kappa^4 V\left[
              |x|^4+\log L\sum_{i<j}|[x_i,x_j]|^2\right]
                                  +L^5\kappa^6 |x|^6\right).
                                                                    \tag{1076}
\]
若 \(\log L=o(\beta^{2/3})\)，余项相对 \(\kappa^2 L\) 趋零。若各轴相互交换，只需 \(\beta\to\infty\)。这里的相对尺度即使某一轴 \(D_i=0\) 也指 \(\kappa^2L\)，不主张相对抵消后的系数有界。上述结论只展开 (1049)。在非平坦原 Wilson 转移上，还有自旋与曲率的耦合、磁势高次项、切片商度量和跨步相邻波函数的变化。本页的标量对数不能用作真实杨–米尔斯耦合的对数系数。
