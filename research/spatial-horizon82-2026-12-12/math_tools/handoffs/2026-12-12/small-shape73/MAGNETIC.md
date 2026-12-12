# 非交换常边下原磁 Hessian 的四次对数

本页证明 [FRAME (1090)](FRAME.md) 中真实冻结快能满足
\[
       \boxed{\quad
       V_4(x)=\frac{5}{24} C_{\rm Ad}\mathcal S_L
                      \sum_{i<j}|[x_i,x_j]|^2+O_{A,G}(V|x|^4)
             =\frac{5}{12} C_{\rm Ad}\mathcal S_L Q(x)
                                      +O_{A,G}(V|x|^4).
        \quad}                                                       \tag{1117}
\]
\(\mathcal S_L\) 见 [KINETIC (1111)](KINETIC.md)，比例在固定紧集内。余项是四次齐次多项式，故也控制其系数。除原标量协变频率的交错项外，还需完整的曲率项，及实际固定横向切片与协变横向之间的差。

## 1　单个小动量的主符号

取 \(0<r=|p|\le r_0,\ \theta=p/r,\ |x|=1\)。为求四次 Taylor 系数，令 \(q=r t x\)。在颜色复化空间置
\[
 \begin{gathered}
    X_i=-{\rm i}\operatorname{ad}x_i,\qquad
    k_i=\theta_i I+t X_i,\qquad
    \mathcal L=\sum_i k_i^2,\qquad
    C_{ij}=[k_i,k_j],\\
    k:\phi\mapsto(k_i\phi)_i,\qquad
    P_k=I-k\mathcal L^{-1}k^*,\qquad
    \mathsf H_{ij}=\delta_{ij}\mathcal L-k_i k_j+2 C_{ij}.
 \end{gathered}                                                       \tag{1118}
\]
\(t\) 先取实数，\(k^*\) 表行 \((k_1,k_2,k_3)\)。令 \(S\) 是到固定 \(\theta\) 横平面 \(E_\theta=\{v:\sum_i\theta_i v_i=0\}\) 的等距嵌入，即从抽象 \(2d\) 维复空间等距满射到该平面。置
\[
         g=S^*P_k S,\qquad
         Y_c=g^{-1/2} S^*\mathsf H S g^{-1/2}.
\]
在 \(t=0\) 有 \(g=Y_c=I\)。真实单动量的迹满足
\[
  [s^4]\ \tfrac12\operatorname{Tr}_{E_p}\omega(Y(sx;p))
       =r^{-3}[t^4]\ \tfrac12\operatorname{Tr}\sqrt{Y_c(t)}
                       +O_G(r^{-2}).                               \tag{1119}
\]
右侧误差对单位 \(x,\theta\) 一致。

以下验证 (1119)，特别说明为何使用原磁 Hessian。单面按 \(i,j,-i,-j\) 顺序。在平移不变背景 \(\widehat q\) 处，面差为
\(r^2t^2[x_i,x_j]+O_G(r^3)\)。对波 \(v e^{{\rm i}p\cdot s}\) 的一次面微分的符号为
\[
         {\rm i}r(k_i v_j-k_j v_i)+O_G(r^2)|v|.
\]
其中零背景项由 \(e^{{\rm i}p_i}-1\) 和 \(1-e^{{\rm i}p_j}\) 得到，\(q\) 的线性项在 \(p=0\) 即是常边括号的一阶微分。混合项至少 \(r^2\)。面价是面差的模平方一半，故 Hessian 还有第二份贡献，即面差与面二阶微分的配对。其主项可在 \(p=q=0\) 取二阶微分，按实场是 \(2[v_i,v_j]\)。余项为 \(O_G(r^3)|v|^2\)。所有这些比较从一张面的四个指数作 Taylor 即得，符号是有限位移和，不随 \(V\) 增大。复化时先把实二次型极化成实对称双线性型，再逐动量取 Hermitian 形式，故不会把单个复 Fourier 向量误作实场。

第一份贡献除 \(r^2\) 后是 \(\sum_{i<j}\|k_i v_j-k_j v_i\|^2\)，矩阵元为 \(\delta_{ij}\mathcal L-k_j k_i\)。第二份的非对角元是
\(-t^2\operatorname{ad}[x_i,x_j]=C_{ij}\)，由 \(\langle F,[v_i,v_j]\rangle=\langle v_i,-\operatorname{ad}F\,v_j\rangle\)。两者合并正好为 (1118) 的 \(\mathsf H\)。保留这一项和 \(k_j k_i\) 的顺序都影响对数。

规方向的符号为 \(I-e^{{\rm i}p_i}e^{\operatorname{ad}q_i}=-{\rm i}r k_i+O_G(r^2)\)，\(J_{\widehat q}=I+O_G(r)\)。原 \(E_p\) 的正交投影与 \(SS^*\) 相差 \(O(r)\)，可将 \(S\) 投到 \(E_p\) 后用 Gram 逆平方根再正交化，得到差 \(O(r)\) 的等距嵌入。因而原 \(g_h(q;p)=g+O_G(r)\)，且 \(Y(q;p)=r^2(Y_c(t)+O_G(r))\)。此处及以下的 \(O_G(r^j)\) 也控制在 \(t=0\) 的前四次导数。可直接在小复圆盘上用实解析式的全纯延拓，对共轭转置先在实轴写成显式的指数反号与系数共轭，再延拓参数 \(t\)。\(\mathcal L\)、规方向 Gram 除 \(r^2\)、\(g\)、\(Y_c\) 在 0 都是单位，故可取群常数控制的同一圆盘做 Neumann 及平方根展开。由 \(\omega(r^2 Z)=r\sqrt Z+O_G(r^3)\) 对单位邻域成立，取 \(t^4\) 并除 \(r^4\) 得 (1119)。对 \(|p|\ge r_0\) 直接由一致正定性得每个系数 \(O_G(1)\)。

## 2　加入规方向后的全迹

记
\[
 \mathsf T=\mathsf H+kk^*=\mathcal L^{\oplus3}+2C,\qquad
 R_i=\sum_j[k_j,[k_j,k_i]],\qquad
 \mathcal C=\sum_{i<j}\|[X_i,X_j]\|_{\rm HS}^2
                  =C_{\rm Ad}\sum_{i<j}|[x_i,x_j]|^2 .
\]
这里 \(C\) 表空间块矩阵 \((C_{ij})\)。有精确恒等
\[
   (\mathsf H k)_i=R_i=t^3 R_i^0,\qquad
   R_i^0=\sum_j[X_j,[X_j,X_i]],\qquad
           \operatorname{tr}\sum_i X_i R_i^0=2\mathcal C .          \tag{1120}
\]
第一式把 \([\mathcal L,k_i]+2\sum_j[k_i,k_j]k_j\) 展开即可。末式用 Hermitian 矩阵交换子的 Hilbert–Schmidt 配对。特别，规方向与真横方向在 \(\mathsf T\) 的耦合从三次起，不能将 \(R_i\) 直接置零。

全迹有
\[
    \tfrac12\operatorname{Tr}\sqrt{\mathsf T}
      =\tfrac32\operatorname{tr}\sqrt{\mathcal L}
                      -\tfrac12 t^4\mathcal C+O_G(t^5).            \tag{1121}
\]
含一个 \(C\) 的词对角块为零，全部消失。两个 \(C\) 已是四次，只需在 \(I\) 处取平方根的二次系数 \(-1/8\)，用
\(\operatorname{Tr}(2C)^2=8t^4\mathcal C\) 即得。\(C\) 的空间块反对称，但每个颜色交换子也反 Hermitian，故这个整矩阵是 Hermitian，平方迹为正。

置 \(U=P_k Sg^{-1/2}\)，\(V_k=k\mathcal L^{-1/2}\)。这是全空间的两组互相正交的等距列。记
\[
      A=U^*\mathsf H U,\qquad
      D=V_k^*\mathsf T V_k
                =\mathcal L+\mathcal L^{-1/2}k^* R\mathcal L^{-1/2}.
\]
两块间的项为 \(O_G(t^3)\)，因为 (1120)。在 \(\operatorname{Tr}\sqrt{\mathsf T}\) 中它至少出现两次才影响对角，故至四次全迹为 \(\operatorname{Tr}\sqrt A+\operatorname{tr}\sqrt D\)。对 \(D\) 在 \(\mathcal L\) 处取一次迹导，余项 \(O_G(t^6)\)，
\[
 \begin{split}
   \tfrac12\operatorname{tr}\sqrt D
        &=\tfrac12\operatorname{tr}\sqrt{\mathcal L}
                       +\tfrac14\operatorname{tr}(\mathcal L^{-3/2}k^* R)
                       +O_G(t^6),\\
   [t^4]\,\tfrac14\operatorname{tr}(\mathcal L^{-3/2}k^* R)
        &=\tfrac14\sum_{i,j}(\delta_{ij}-3\theta_i\theta_j)
                                  \operatorname{tr}(X_i R_j^0).
 \end{split}                                                        \tag{1122}
\]
后一项球均值为零。这里是迹导才允许把 \(\mathcal L^{-3/2}\) 合到一边，不需假设 \(k^*R\) 与 \(\mathcal L\) 对易。

## 3　固定横向切片的改正

在 (1119) 要计算的是 \(Y_c\)，不是 \(A\)。固定坐标有
\[
            Sg^{-1/2}=U+kW,\qquad
            W=\mathcal L^{-1}k^* Sg^{-1/2}=t X^* S+O_G(t^2),
\]
其中 \(X\) 为块列。用 (1120)，
\[
  Y_c-A=U^*R W+W^*R^* U+W^*k^*R W
        =t^4(S^*R^0 X^* S+S^*X(R^0)^* S)+O_G(t^5).
\]
由 \(SS^*=I-\theta\theta^*\) 得到
\[
    [t^4]\tfrac12\operatorname{Tr}(\sqrt{Y_c}-\sqrt A)
        =\tfrac12\sum_{i,j}(\delta_{ij}-\theta_i\theta_j)
                               \operatorname{tr}(X_i R_j^0).
                                                                    \tag{1123}
\]
其球均值为 \(2\mathcal C/3\)。这源自常值非交换背景一般并非原作用的驻点。若直接使用协变横切的压缩 \(A\)，会漏掉这个四次项。

最后的标量部分是 \(\operatorname{tr}\sqrt{\mathcal L}\)。其四次球均值为 \(\mathcal C/24\)。可直接写
\(\mathcal L=I+2t Z+t^2 B,\ Z=\sum\theta_iX_i,\ B=\sum X_i^2\)。
平方根的四次迹为
\[
    -\tfrac18\operatorname{tr}B^2+\tfrac34\operatorname{tr}Z^2B
                                   -\tfrac58\operatorname{tr}Z^4 .
\]
球均值 \(\mathbb E Z^2=B/3\)，
\(\mathbb E\operatorname{tr} Z^4=(3\operatorname{tr}B^2-\mathcal C)/15\)，由球面四阶矩和交错词迹恒等式 [MULTI (1073)–(1074)](../small-shape72/MULTI.md) 得出。代入即证。

所以 (1119) 右侧四次迹的球面均值为
\[
    \underbrace{\tfrac1{24}\mathcal C}_{\text{标量}}
      -\underbrace{\tfrac12\mathcal C}_{\text{曲率}}
      +\underbrace{0}_{\text{纵向平均}}
      +\underbrace{\tfrac23\mathcal C}_{\text{固定切片}}
                         =\tfrac5{24}\mathcal C .                    \tag{1124}
\]
由 (1111) 以及 (1119) 的可积余项求和，即得 (1117)。
